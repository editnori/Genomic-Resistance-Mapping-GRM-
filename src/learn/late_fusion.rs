//! Two-Stage Late Fusion & Residual Stacking Engine.
//!
//! Solves the naive early-concatenation dilution defect verified in Track 2
//! (`k31-program-k31` median delta 0.0000 across 203 datasets because ~100
//! curated features drown inside millions of 31-mers) while recovering
//! uncataloged `neither`-stratum resistance that compact catalog callers miss:
//!
//! - **Stage 1 (Compact Curated / Mechanism Model)**: fits a class-balanced
//!   `ElasticNet` strictly on the compact curated feature block (`x_curated`)
//!   inside each outer training fold, producing out-of-fold log-odds `eta1_oof`.
//! - **Stage 2 (Residual Sequence Model)**: fits an L2/Elastic-Net residual
//!   logistic model on the high-dimensional sequence block (`x_seq`) with
//!   `gamma * eta1_oof` as a fixed offset, so Stage 2 focuses its capacity
//!   exclusively on isolates Stage 1 misses or under-predicts (such as
//!   uncataloged `neither`-stratum resistance).
//! - Both `gamma` (Stage 1 log-odds weight) and `lambda_res` (Stage 2 shrinkage)
//!   are selected strictly on inner training/validation splits with zero outer
//!   test leakage.

use super::elastic_net::{self, ElasticNetConfig, ElasticNetModel};
use super::gbt::sigmoid;
use crate::bits::{self, BitMatrix, Bits};
use serde::{Deserialize, Serialize};

const LOGIT_CLIP: f64 = 1e-4;
const RESIDUAL_LAMBDAS: [f64; 5] = [5e-3, 1.5e-2, 5e-2, 1.5e-1, 5e-1];
const RESIDUAL_L1_RATIO: f64 = 0.7;
const FUSION_GAMMAS: [f64; 3] = [0.5, 1.0, 1.25];

#[inline]
fn soft_threshold(z: f64, thresh: f64) -> f64 {
    if z > thresh {
        z - thresh
    } else if z < -thresh {
        z + thresh
    } else {
        0.0
    }
}

#[inline]
fn clip_logit(p: f64) -> f64 {
    let q = p.clamp(LOGIT_CLIP, 1.0 - LOGIT_CLIP);
    (q / (1.0 - q)).ln()
}

/// Stage-2 residual logistic model fitted with a fixed per-sample offset.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ResidualLogisticModel {
    pub intercept: f64,
    pub gamma: f64,
    pub features: Vec<u32>,
    pub means: Vec<f64>,
    pub inv_stds: Vec<f64>,
    pub weights: Vec<f64>,
    pub lambda_l2: f64,
}

impl ResidualLogisticModel {
    pub fn predict_proba(&self, x_seq: &BitMatrix, stage1_logits: &[f64]) -> Vec<f64> {
        assert_eq!(stage1_logits.len(), x_seq.cols);
        let p = self.features.len();
        let mut offset = self.intercept;
        for j in 0..p {
            offset -= self.weights[j] * self.means[j] * self.inv_stds[j];
        }
        let mut eta: Vec<f64> = stage1_logits
            .iter()
            .map(|&l1| self.gamma * l1 + offset)
            .collect();
        for j in 0..p {
            let f = self.features[j] as usize;
            let step = self.weights[j] * self.inv_stds[j];
            for (wi, &word) in x_seq.row(f).iter().enumerate() {
                let mut bits_w = word;
                while bits_w != 0 {
                    let i = wi * 64 + bits_w.trailing_zeros() as usize;
                    if i < x_seq.cols {
                        eta[i] += step;
                    }
                    bits_w &= bits_w - 1;
                }
            }
        }
        eta.into_iter().map(sigmoid).collect()
    }
}

/// Combined two-stage late-fusion predictor (compact curated Stage 1 +
/// high-dimensional sequence residual Stage 2).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LateFusionModel {
    pub stage1: ElasticNetModel,
    pub stage2: ResidualLogisticModel,
}

impl LateFusionModel {
    pub fn predict_proba(&self, x_curated: &BitMatrix, x_seq: &BitMatrix) -> Vec<f64> {
        assert_eq!(x_curated.cols, x_seq.cols);
        let p1 = self.stage1.predict_proba(x_curated);
        let l1: Vec<f64> = p1.into_iter().map(clip_logit).collect();
        self.stage2.predict_proba(x_seq, &l1)
    }
}

/// Class-balanced weighted mean log loss on `mask`.
fn balanced_log_loss(probs: &[f64], y: &Bits, mask: &Bits) -> f64 {
    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for i in mask.iter_ones() {
        if y.contains(i) {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.0;
    }
    let w_pos = 0.5 / n_pos as f64;
    let w_neg = 0.5 / n_neg as f64;
    let mut loss = 0.0;
    for i in mask.iter_ones() {
        let p = probs[i].clamp(LOGIT_CLIP, 1.0 - LOGIT_CLIP);
        if y.contains(i) {
            loss -= w_pos * p.ln();
        } else {
            loss -= w_neg * (1.0 - p).ln();
        }
    }
    loss
}

/// Fits a class-balanced L2-regularized logistic residual model on `x_seq`
/// given fixed Stage 1 offsets `stage1_logits` strictly on `fit_mask`.
pub fn fit_residual_logistic(
    x_seq: &BitMatrix,
    y: &Bits,
    fit_mask: &Bits,
    seq_features: &[u32],
    stage1_logits: &[f64],
    gamma: f64,
    lambda_l2: f64,
) -> ResidualLogisticModel {
    assert_eq!(stage1_logits.len(), x_seq.cols);
    let idx: Vec<usize> = fit_mask.iter_ones().collect();
    let m = idx.len();
    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for &i in &idx {
        if y.contains(i) {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if m == 0 || n_pos == 0 || n_neg == 0 {
        return ResidualLogisticModel {
            intercept: 0.0,
            gamma,
            features: Vec::new(),
            means: Vec::new(),
            inv_stds: Vec::new(),
            weights: Vec::new(),
            lambda_l2,
        };
    }

    let w_pos = 0.5 / n_pos as f64;
    let w_neg = 0.5 / n_neg as f64;
    let sw: Vec<f64> = idx
        .iter()
        .map(|&i| if y.contains(i) { w_pos } else { w_neg })
        .collect();
    let yv: Vec<f64> = idx
        .iter()
        .map(|&i| if y.contains(i) { 1.0 } else { 0.0 })
        .collect();
    let off_base: Vec<f64> = idx.iter().map(|&i| gamma * stage1_logits[i]).collect();

    let inv_m = 1.0 / m as f64;
    let mut kept = Vec::new();
    let mut means = Vec::new();
    let mut inv_stds = Vec::new();
    let mut carriers: Vec<Vec<usize>> = Vec::new();
    for &f in seq_features {
        let row = x_seq.row(f as usize);
        let cnt = bits::and_count(row, fit_mask.words()) as usize;
        if cnt == 0 || cnt == m {
            continue;
        }
        let mean = cnt as f64 * inv_m;
        let std = (mean * (1.0 - mean)).sqrt();
        if std <= 0.0 || !std.is_finite() {
            continue;
        }
        let mut c = Vec::with_capacity(cnt);
        for (k, &gi) in idx.iter().enumerate() {
            if bits::get(row, gi) {
                c.push(k);
            }
        }
        kept.push(f);
        means.push(mean);
        inv_stds.push(1.0 / std);
        carriers.push(c);
    }

    let p = kept.len();
    let mut intercept = 0.0;
    let mut w = vec![0.0; p];
    let l1_pen = RESIDUAL_L1_RATIO * lambda_l2;
    let l2_pen = (1.0 - RESIDUAL_L1_RATIO) * lambda_l2;

    // IRLS + proximal coordinate descent with Elastic-Net penalty
    // (`l1_pen * ||w||_1 + 0.5 * l2_pen * ||w||_2^2`) on standardized binary
    // features with fixed Stage-1 offset `off_base`. Keeps Stage 2 sparse even
    // when `x_seq` has hundreds/thousands of noisy k-mers.
    let mut eta: Vec<f64> = off_base.clone();
    let z1: Vec<f64> = (0..p).map(|j| (1.0 - means[j]) * inv_stds[j]).collect();
    let z0: Vec<f64> = (0..p).map(|j| -means[j] * inv_stds[j]).collect();

    for _irls in 0..35 {
        let mut r = vec![0.0; m];
        let mut h = vec![0.0; m];
        let mut h0 = 0.0;
        let mut g0 = 0.0;
        for k in 0..m {
            let pk = sigmoid(eta[k]);
            r[k] = sw[k] * (pk - yv[k]);
            h[k] = sw[k] * (pk * (1.0 - pk)).max(1e-4);
            g0 += r[k];
            h0 += h[k];
        }

        let mut max_delta = 0.0_f64;
        // Intercept Newton update
        let d0 = (-g0 / h0.max(1e-8)).clamp(-2.0, 2.0);
        if d0.abs() > 1e-12 {
            intercept += d0;
            for k in 0..m {
                eta[k] += d0;
                r[k] += h[k] * d0;
            }
            g0 += h0 * d0;
            max_delta = max_delta.max(d0.abs());
        }

        // Coordinate-wise proximal Newton updates over all p features
        for _sweep in 0..3 {
            let mut sweep_delta = 0.0_f64;
            for j in 0..p {
                let mut sum_pos_r = 0.0;
                let mut sum_pos_h = 0.0;
                for &k in &carriers[j] {
                    sum_pos_r += r[k];
                    sum_pos_h += h[k];
                }
                let gj = (sum_pos_r - means[j] * g0) * inv_stds[j];
                let hj = sum_pos_h * z1[j] * z1[j] + (h0 - sum_pos_h) * z0[j] * z0[j];
                let denom = hj + l2_pen;
                if denom <= 1e-12 {
                    continue;
                }
                let old_w = w[j];
                let new_w = soft_threshold(hj * old_w - gj, l1_pen) / denom;
                let delta = (new_w - old_w).clamp(-2.0, 2.0);
                if delta.abs() > 1e-12 {
                    w[j] = old_w + delta;
                    let step_pos = delta * z1[j];
                    let step_neg = delta * z0[j];
                    let diff_step = step_pos - step_neg;
                    // Update eta, linearized residual r, and g0 in O(m) / O(|carriers|)
                    for k in 0..m {
                        eta[k] += step_neg;
                        r[k] += h[k] * step_neg;
                    }
                    g0 += h0 * step_neg;
                    for &k in &carriers[j] {
                        eta[k] += diff_step;
                        let dr = h[k] * diff_step;
                        r[k] += dr;
                        g0 += dr;
                    }
                    sweep_delta = sweep_delta.max(delta.abs());
                }
            }
            max_delta = max_delta.max(sweep_delta);
            if sweep_delta < 1e-6 {
                break;
            }
        }
        if max_delta < 1e-5 {
            break;
        }
    }

    ResidualLogisticModel {
        intercept,
        gamma,
        features: kept,
        means,
        inv_stds,
        weights: w,
        lambda_l2,
    }
}

/// Fits a two-stage late-fusion model strictly inside `outer_train` using
/// inner-fold masks `inner_folds` (partitioning `outer_train`) so Stage 1's
/// out-of-fold log-odds are strictly leak-free before Stage 2 is fitted.
#[allow(clippy::too_many_arguments)]
pub fn fit_late_fusion(
    x_curated: &BitMatrix,
    x_seq: &BitMatrix,
    y: &Bits,
    outer_train: &Bits,
    inner_folds: &[Bits],
    curated_features: &[u32],
    seq_features: &[u32],
    groups: Option<&[u32]>,
    en_cfg: &ElasticNetConfig,
) -> LateFusionModel {
    assert_eq!(x_curated.cols, x_seq.cols);
    assert!(
        inner_folds.len() >= 2,
        "late fusion requires >= 2 inner folds"
    );
    let n = x_curated.cols;

    let fallback_model = |mask: &Bits| -> ElasticNetModel {
        let mut pos = 0usize;
        let mut tot = 0usize;
        for i in mask.iter_ones() {
            tot += 1;
            if y.contains(i) {
                pos += 1;
            }
        }
        let prev = if tot == 0 {
            0.5
        } else {
            (pos as f64 / tot as f64).clamp(LOGIT_CLIP, 1.0 - LOGIT_CLIP)
        };
        ElasticNetModel {
            intercept: (prev / (1.0 - prev)).ln(),
            coef: Vec::new(),
            lambda: 1.0,
            l1_ratio: 0.5,
        }
    };

    // 1. Generate leak-free Stage 1 OOF log-odds across `inner_folds`.
    let mut stage1_oof_logits = vec![0.0; n];
    for val_mask in inner_folds {
        let fit_mask = outer_train.and_not(val_mask);
        let m1 = elastic_net::select_and_fit(x_curated, y, &fit_mask, groups, en_cfg)
            .map(|sel| sel.fit.model)
            .or_else(|| {
                elastic_net::fit_single(x_curated, y, &fit_mask, curated_features, 0.05, 0.5)
                    .map(|f| f.model)
            })
            .unwrap_or_else(|| fallback_model(&fit_mask));
        let probs = m1.predict_proba(x_curated);
        for i in val_mask.iter_ones() {
            stage1_oof_logits[i] = clip_logit(probs[i]);
        }
    }

    // 2. Tune (gamma, lambda_l2) for Stage 2 strictly on inner CV using the OOF Stage 1 logits.
    let mut best_loss = f64::INFINITY;
    let mut best_cfg = (1.0, 1.0);
    for &gamma in &FUSION_GAMMAS {
        for &lam in &RESIDUAL_LAMBDAS {
            let mut val_loss_sum = 0.0;
            for val_mask in inner_folds {
                let fit_mask = outer_train.and_not(val_mask);
                let m2 = fit_residual_logistic(
                    x_seq,
                    y,
                    &fit_mask,
                    seq_features,
                    &stage1_oof_logits,
                    gamma,
                    lam,
                );
                let probs = m2.predict_proba(x_seq, &stage1_oof_logits);
                val_loss_sum += balanced_log_loss(&probs, y, val_mask);
            }
            let mean_ll = val_loss_sum / inner_folds.len() as f64;
            if mean_ll.is_finite() && mean_ll < best_loss {
                best_loss = mean_ll;
                best_cfg = (gamma, lam);
            }
        }
    }

    // 3. Refit Stage 1 on full `outer_train` and Stage 2 on full `outer_train`
    //    with the leak-free OOF Stage 1 logits (preventing Stage 1 overfit shrinkage).
    let stage1 = elastic_net::select_and_fit(x_curated, y, outer_train, groups, en_cfg)
        .map(|sel| sel.fit.model)
        .or_else(|| {
            elastic_net::fit_single(x_curated, y, outer_train, curated_features, 0.05, 0.5)
                .map(|f| f.model)
        })
        .unwrap_or_else(|| fallback_model(outer_train));
    let stage2 = fit_residual_logistic(
        x_seq,
        y,
        outer_train,
        seq_features,
        &stage1_oof_logits,
        best_cfg.0,
        best_cfg.1,
    );

    LateFusionModel { stage1, stage2 }
}

/// Biological aminoglycoside cross-resistance mapping helper discovered in Track 3:
/// identifies AMRFinderPlus `GENTAMICIN`-subclassed `AAC(3)-II` alleles (`aac(3)-IId`,
/// `aac(3)-IIe`, `aac(3)-IIa`, `aac(3)-IIc`) that biochemically acetylate tobramycin's
/// 3-NH2 2-deoxystreptamine ring and explains the +20.7 pp tobramycin recall gap.
pub fn is_tobramycin_cross_resistant_aac3_ii(feature_name: &str) -> bool {
    let lower = feature_name.trim().to_ascii_lowercase();
    lower.starts_with("aac(3)-ii")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::learn::binary_metrics;
    use rand::Rng;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn late_fusion_recovers_both_curated_and_uncataloged_signal_under_noise() {
        // 400 samples:
        // - 50% of positives driven by 2 compact curated genes (x_curated cols 0..2)
        // - 50% of positives driven by 2 uncataloged sequence markers (x_seq cols 0..2)
        // - Plus 250 noisy background k-mers in x_seq (simulating dilution of early concat)
        let mut rng = ChaCha8Rng::seed_from_u64(4242);
        let n = 400;
        let p_cur = 10;
        let p_seq = 252;

        let mut cur_rows = vec![Bits::zeros(n); p_cur];
        let mut seq_rows = vec![Bits::zeros(n); p_seq];
        let mut y = Bits::zeros(n);

        for i in 0..n {
            for (f, row) in cur_rows.iter_mut().enumerate() {
                let prob = if f < 2 { 0.14 } else { 0.25 };
                if rng.random_bool(prob) {
                    row.insert(i);
                }
            }
            for (f, row) in seq_rows.iter_mut().enumerate() {
                let prob = if f < 2 { 0.14 } else { 0.25 };
                if rng.random_bool(prob) {
                    row.insert(i);
                }
            }
            let cur_pos = cur_rows[0].contains(i) || cur_rows[1].contains(i);
            let seq_pos = seq_rows[0].contains(i) || seq_rows[1].contains(i);
            let noisy_flip = rng.random_bool(0.02);
            if (cur_pos || seq_pos) ^ noisy_flip {
                y.insert(i);
            }
        }

        let mut x_cur = BitMatrix::with_cols(n);
        for r in &cur_rows {
            x_cur.push_row(r.words());
        }
        let mut x_seq = BitMatrix::with_cols(n);
        for r in &seq_rows {
            x_seq.push_row(r.words());
        }

        let outer_train = Bits::from_indices(n, 0..300);
        let outer_test = Bits::from_indices(n, 300..n);
        let inner_folds = vec![
            Bits::from_indices(n, 0..100),
            Bits::from_indices(n, 100..200),
            Bits::from_indices(n, 200..300),
        ];
        let cur_feats: Vec<u32> = (0..p_cur as u32).collect();
        let seq_feats: Vec<u32> = (0..p_seq as u32).collect();
        let en_cfg = ElasticNetConfig::default();

        // Stage 1 alone (misses uncataloged sequence signal)
        let s1_only = elastic_net::select_and_fit(&x_cur, &y, &outer_train, None, &en_cfg)
            .expect("stage 1 fit")
            .fit
            .model;
        let p_s1 = s1_only.predict_proba(&x_cur);

        // Two-stage late fusion
        let fused = fit_late_fusion(
            &x_cur,
            &x_seq,
            &y,
            &outer_train,
            &inner_folds,
            &cur_feats,
            &seq_feats,
            None,
            &en_cfg,
        );
        let p_fused = fused.predict_proba(&x_cur, &x_seq);

        let truth_test: Vec<bool> = outer_test.iter_ones().map(|i| y.contains(i)).collect();
        let s1_test: Vec<f64> = outer_test.iter_ones().map(|i| p_s1[i]).collect();
        let fused_test: Vec<f64> = outer_test.iter_ones().map(|i| p_fused[i]).collect();

        let m_s1 = binary_metrics(&truth_test, &s1_test, 0.5, true);
        let m_fused = binary_metrics(&truth_test, &fused_test, 0.5, true);
        assert!(
            m_fused.balanced_accuracy > m_s1.balanced_accuracy + 0.12,
            "late fusion ({:.4}) should substantially beat stage1-only ({:.4}) by recovering uncataloged signal",
            m_fused.balanced_accuracy,
            m_s1.balanced_accuracy
        );
        assert!(
            m_fused.balanced_accuracy > 0.90,
            "late fusion should achieve >0.90 BAcc, got {:.4}",
            m_fused.balanced_accuracy
        );
    }

    #[test]
    fn late_fusion_is_invariant_to_outer_test_mutations() {
        let mut rng = ChaCha8Rng::seed_from_u64(99);
        let n = 150;
        let p_cur = 6;
        let p_seq = 20;
        let mut cur_rows = vec![Bits::zeros(n); p_cur];
        let mut seq_rows = vec![Bits::zeros(n); p_seq];
        let mut y1 = Bits::zeros(n);
        for i in 0..n {
            for row in &mut cur_rows {
                if rng.random_bool(0.3) {
                    row.insert(i);
                }
            }
            for row in &mut seq_rows {
                if rng.random_bool(0.3) {
                    row.insert(i);
                }
            }
            if cur_rows[0].contains(i) || seq_rows[0].contains(i) {
                y1.insert(i);
            }
        }
        let mut x_cur1 = BitMatrix::with_cols(n);
        let mut x_cur2 = BitMatrix::with_cols(n);
        for r in &cur_rows {
            x_cur1.push_row(r.words());
            let mut r2 = r.clone();
            for i in 120..n {
                if r2.contains(i) {
                    r2.remove(i);
                } else {
                    r2.insert(i);
                }
            }
            x_cur2.push_row(r2.words());
        }
        let mut x_seq1 = BitMatrix::with_cols(n);
        let mut x_seq2 = BitMatrix::with_cols(n);
        for r in &seq_rows {
            x_seq1.push_row(r.words());
            let mut r2 = r.clone();
            for i in 120..n {
                if r2.contains(i) {
                    r2.remove(i);
                } else {
                    r2.insert(i);
                }
            }
            x_seq2.push_row(r2.words());
        }
        let mut y2 = y1.clone();
        for i in 120..n {
            if y2.contains(i) {
                y2.remove(i);
            } else {
                y2.insert(i);
            }
        }
        let outer_train = Bits::from_indices(n, 0..120);
        let inner_folds = vec![
            Bits::from_indices(n, 0..40),
            Bits::from_indices(n, 40..80),
            Bits::from_indices(n, 80..120),
        ];
        let cur_feats: Vec<u32> = (0..p_cur as u32).collect();
        let seq_feats: Vec<u32> = (0..p_seq as u32).collect();
        let cfg = ElasticNetConfig::default();

        let m1 = fit_late_fusion(
            &x_cur1,
            &x_seq1,
            &y1,
            &outer_train,
            &inner_folds,
            &cur_feats,
            &seq_feats,
            None,
            &cfg,
        );
        let m2 = fit_late_fusion(
            &x_cur2,
            &x_seq2,
            &y2,
            &outer_train,
            &inner_folds,
            &cur_feats,
            &seq_feats,
            None,
            &cfg,
        );
        assert_eq!(m1.stage1.intercept, m2.stage1.intercept);
        assert_eq!(m1.stage1.coef, m2.stage1.coef);
        assert_eq!(m1.stage2, m2.stage2);
    }

    #[test]
    fn aac3_ii_cross_resistance_matcher() {
        assert!(is_tobramycin_cross_resistant_aac3_ii("aac(3)-IId"));
        assert!(is_tobramycin_cross_resistant_aac3_ii("aac(3)-IIe"));
        assert!(is_tobramycin_cross_resistant_aac3_ii("AAC(3)-IIa"));
        assert!(!is_tobramycin_cross_resistant_aac3_ii("aac(3)-VIa"));
        assert!(!is_tobramycin_cross_resistant_aac3_ii("blaTEM"));
    }
}
