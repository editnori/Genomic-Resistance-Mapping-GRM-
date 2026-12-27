//! Learners and the evaluation that compares them.
//!
//! Every learner reads the same inputs: a feature x sample bit matrix, a
//! label bitset (resistant = 1), and a training mask. Nothing a learner does
//! may look at samples outside its training mask; that includes feature
//! screening, which is why `screen` takes the mask.

pub mod bundle_report;
pub mod burden_neighborhood;
pub mod combiner;
pub mod delta_mic_sister;
pub mod elastic_net;
pub mod eval;
pub mod exp_engine;
pub mod foldfile;
pub mod gbt;
pub mod inner_pick;
pub mod lasso;
pub mod late_fusion;
pub mod mic_aft_hetero;
pub mod mic_aft_linear;
pub mod micplan;
pub mod null_refit;
pub mod phylogeny;
pub mod planned;
pub mod scm;
pub mod screen_arm;
pub mod selective;
pub mod settings;
pub mod staged_resid;
pub mod tie;
pub mod tobit_mic;
pub mod tree;

use crate::bits::{self, BitMatrix, Bits};
use crate::curate::Censor;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// Binary-classification agreement, in the clinical vocabulary.
/// VME (very major error) = resistant called susceptible, over all resistant.
/// ME (major error) = susceptible called resistant, over all susceptible.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct BinaryMetrics {
    pub n: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    #[serde(rename = "fn")]
    pub fn_: usize,
    pub accuracy: f64,
    pub balanced_accuracy: f64,
    pub sensitivity: f64,
    pub specificity: f64,
    pub precision: f64,
    pub f1: f64,
    pub mcc: f64,
    pub vme: f64,
    pub me: f64,
    pub auroc: Option<f64>,
    pub auprc: Option<f64>,
}

/// Samples without a fitted model's call, by reported class. On a probe
/// panel these are the isolates the probes give no call for, and the
/// metrics beside it cover the rest. On a learner row they are the samples
/// of folds whose fit was null; from evaluation revision 14 those samples
/// are scored at their fold's training prevalence and counted in the
/// metrics (`called_metrics` keeps the figure over the rest), while earlier
/// rows left them out of the metrics.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct NoCall {
    pub resistant: usize,
    pub susceptible: usize,
}

fn ratio(a: usize, b: usize) -> f64 {
    if b == 0 { 0.0 } else { a as f64 / b as f64 }
}

/// Metrics for `scores` >= `threshold` predicted resistant. Scores that
/// carry ranking information also get AUROC and AUPRC.
pub fn binary_metrics(
    truth: &[bool],
    scores: &[f64],
    threshold: f64,
    ranked: bool,
) -> BinaryMetrics {
    assert_eq!(
        truth.len(),
        scores.len(),
        "one score is required per sample"
    );
    assert!(
        scores.iter().all(|s| s.is_finite()),
        "scores must be finite"
    );
    assert!(threshold.is_finite(), "threshold must be finite");
    let (mut tp, mut fp, mut tn, mut fn_) = (0, 0, 0, 0);
    for (&t, &s) in truth.iter().zip(scores) {
        match (t, s >= threshold) {
            (true, true) => tp += 1,
            (false, true) => fp += 1,
            (false, false) => tn += 1,
            (true, false) => fn_ += 1,
        }
    }
    let sensitivity = ratio(tp, tp + fn_);
    let specificity = ratio(tn, tn + fp);
    let precision = ratio(tp, tp + fp);
    let denom =
        ((tp + fp) as f64 * (tp + fn_) as f64 * (tn + fp) as f64 * (tn + fn_) as f64).sqrt();
    BinaryMetrics {
        n: truth.len(),
        tp,
        fp,
        tn,
        fn_,
        accuracy: ratio(tp + tn, truth.len()),
        balanced_accuracy: (sensitivity + specificity) / 2.0,
        sensitivity,
        specificity,
        precision,
        f1: if precision + sensitivity == 0.0 {
            0.0
        } else {
            2.0 * precision * sensitivity / (precision + sensitivity)
        },
        mcc: if denom == 0.0 {
            0.0
        } else {
            (tp as f64 * tn as f64 - fp as f64 * fn_ as f64) / denom
        },
        vme: ratio(fn_, tp + fn_),
        me: ratio(fp, fp + tn),
        auroc: ranked.then(|| auroc(truth, scores)).flatten(),
        auprc: ranked.then(|| auprc(truth, scores)).flatten(),
    }
}

/// Area under the ROC curve via the rank-sum statistic (ties get half credit).
pub fn auroc(truth: &[bool], scores: &[f64]) -> Option<f64> {
    if truth.len() != scores.len() || scores.iter().any(|s| !s.is_finite()) {
        return None;
    }
    let mut idx: Vec<usize> = (0..scores.len()).collect();
    idx.sort_by(|&a, &b| scores[a].total_cmp(&scores[b]));
    let n_pos = truth.iter().filter(|&&t| t).count();
    let n_neg = truth.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return None;
    }
    let mut rank_sum = 0.0;
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && scores[idx[j + 1]] == scores[idx[i]] {
            j += 1;
        }
        let avg_rank = (i + j) as f64 / 2.0 + 1.0;
        rank_sum += idx[i..=j].iter().filter(|&&k| truth[k]).count() as f64 * avg_rank;
        i = j + 1;
    }
    Some((rank_sum - (n_pos * (n_pos + 1)) as f64 / 2.0) / (n_pos as f64 * n_neg as f64))
}

/// Average precision (area under the precision-recall step curve).
pub fn auprc(truth: &[bool], scores: &[f64]) -> Option<f64> {
    if truth.len() != scores.len() || scores.iter().any(|s| !s.is_finite()) {
        return None;
    }
    let n_pos = truth.iter().filter(|&&t| t).count();
    if n_pos == 0 {
        return None;
    }
    let mut idx: Vec<usize> = (0..scores.len()).collect();
    idx.sort_by(|&a, &b| scores[b].total_cmp(&scores[a]));
    let (mut tp, mut seen, mut ap) = (0usize, 0usize, 0.0);
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && scores[idx[j + 1]] == scores[idx[i]] {
            j += 1;
        }
        let block_tp = idx[i..=j].iter().filter(|&&k| truth[k]).count();
        seen += j - i + 1;
        if block_tp > 0 {
            tp += block_tp;
            ap += block_tp as f64 / n_pos as f64 * (tp as f64 / seen as f64);
        }
        i = j + 1;
    }
    Some(ap)
}

/// ROC curve points (fpr, tpr), thinned to at most `max_points`.
pub fn roc_curve(truth: &[bool], scores: &[f64], max_points: usize) -> Vec<(f64, f64)> {
    if max_points < 2
        || truth.len() != scores.len()
        || scores.iter().any(|s| !s.is_finite())
        || !truth.iter().any(|&v| v)
        || !truth.iter().any(|&v| !v)
    {
        return vec![];
    }
    let n_pos = truth.iter().filter(|&&t| t).count().max(1) as f64;
    let n_neg = truth.iter().filter(|&&t| !t).count().max(1) as f64;
    let mut idx: Vec<usize> = (0..scores.len()).collect();
    idx.sort_by(|&a, &b| scores[b].total_cmp(&scores[a]));
    let mut pts = vec![(0.0, 0.0)];
    let (mut tp, mut fp) = (0.0, 0.0);
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && scores[idx[j + 1]] == scores[idx[i]] {
            j += 1;
        }
        for &k in &idx[i..=j] {
            if truth[k] { tp += 1.0 } else { fp += 1.0 }
        }
        pts.push((fp / n_neg, tp / n_pos));
        i = j + 1;
    }
    if pts.len() > max_points {
        pts = (0..max_points)
            .map(|i| pts[i * (pts.len() - 1) / (max_points - 1)])
            .collect();
    }
    pts
}

/// Assigns each sample to one of `k` folds, stratified by class.
pub fn stratified_folds(y: &Bits, k: usize, seed: u64) -> Vec<usize> {
    assert!(k >= 2, "cross-validation needs at least two folds");
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut fold = vec![0; y.len()];
    for class in [true, false] {
        let mut members: Vec<usize> = (0..y.len()).filter(|&i| y.contains(i) == class).collect();
        members.shuffle(&mut rng);
        for (j, i) in members.into_iter().enumerate() {
            fold[i] = j % k;
        }
    }
    fold
}

/// Assigns whole groups (lineage clusters) to folds so no group spans
/// train and test. Groups are placed largest first into the fold that is
/// minimizes the increase in squared class imbalance across all folds.
pub fn grouped_folds(y: &Bits, groups: &[u32], k: usize, seed: u64) -> Vec<usize> {
    assert!(k >= 2, "cross-validation needs at least two folds");
    assert_eq!(y.len(), groups.len());
    let mut members: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
    for (i, &g) in groups.iter().enumerate() {
        members.entry(g).or_default().push(i);
    }
    let mut order: Vec<(u32, Vec<usize>)> = members.into_iter().collect();
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    order.shuffle(&mut rng);
    order.sort_by_key(|(_, m)| std::cmp::Reverse(m.len()));
    let total_r = y.count() as f64;
    let total_s = y.len() as f64 - total_r;
    let mut load = vec![(0.0f64, 0.0f64); k];
    let mut fold = vec![0; y.len()];
    for (_, m) in order {
        let r = m.iter().filter(|&&i| y.contains(i)).count() as f64;
        let s = m.len() as f64 - r;
        let best = (0..k)
            .min_by(|&a, &b| {
                let cost = |f: usize| {
                    let (lr, ls) = load[f];
                    // Compare the change in the global objective, not this
                    // fold's absolute load. An existing large R-only group
                    // must not deter adding S-only groups to the same fold.
                    ((lr + r).powi(2) - lr.powi(2)) / total_r.max(1.0).powi(2)
                        + ((ls + s).powi(2) - ls.powi(2)) / total_s.max(1.0).powi(2)
                };
                cost(a).total_cmp(&cost(b))
            })
            .unwrap();
        load[best].0 += r;
        load[best].1 += s;
        for i in m {
            fold[i] = best;
        }
    }
    fold
}

/// Moves each of `groups` whole into one of `k` folds: the fold holding most
/// of its members, a tie going to the fold of its lowest-index member among
/// the tied folds. Every other sample keeps its fold. Groups are disjoint and
/// list their members in ascending order. A tie broken by the lowest fold
/// index would pile split pairs into fold 0; a member's own fold is spread
/// evenly by the shuffle that assigned it.
pub fn isolate_groups(folds: &[usize], groups: &[Vec<usize>], k: usize) -> Vec<usize> {
    let mut isolated = folds.to_vec();
    for members in groups {
        let mut count = vec![0usize; k];
        for &i in members {
            count[folds[i]] += 1;
        }
        let top = count.iter().copied().max().unwrap_or(0);
        if let Some(anchor) = members.iter().map(|&i| folds[i]).find(|&f| count[f] == top) {
            for &i in members {
                isolated[i] = anchor;
            }
        }
    }
    isolated
}

pub fn fold_masks(folds: &[usize], k: usize) -> Vec<(Bits, Bits)> {
    (0..k)
        .map(|f| {
            let test = Bits::from_indices(folds.len(), (0..folds.len()).filter(|&i| folds[i] == f));
            (test.not(), test)
        })
        .collect()
}

/// The resistant share of `train`: the score of a null fit, which predicts
/// its training prevalence for every sample. The evaluation's pooled scores
/// and the input comparison's prediction rows both use this one definition.
pub fn train_prevalence(y: &Bits, train: &Bits) -> f64 {
    train.and(y).count() as f64 / train.count() as f64
}

/// Build inner folds from training samples only. Outside samples receive a
/// sentinel and cannot change the shuffle, class balance, or group allocation.
pub fn training_folds(
    y: &Bits,
    train: &Bits,
    groups: Option<&[u32]>,
    k: usize,
    seed: u64,
) -> Vec<usize> {
    assert_eq!(y.len(), train.len());
    let members: Vec<usize> = train.iter_ones().collect();
    let local_y = Bits::from_indices(
        members.len(),
        members
            .iter()
            .enumerate()
            .filter_map(|(j, &i)| y.contains(i).then_some(j)),
    );
    let local_folds = if let Some(groups) = groups {
        assert_eq!(y.len(), groups.len());
        let local_groups: Vec<u32> = members.iter().map(|&i| groups[i]).collect();
        grouped_folds(&local_y, &local_groups, k, seed)
    } else {
        stratified_folds(&local_y, k, seed)
    };
    let mut folds = vec![usize::MAX; y.len()];
    for (&i, f) in members.iter().zip(local_folds) {
        folds[i] = f;
    }
    folds
}

/// Reject partitions whose balanced classification scores are undefined.
pub fn validate_folds(y: &Bits, train: &Bits, folds: &[usize], k: usize) -> anyhow::Result<()> {
    anyhow::ensure!(k >= 2, "cross-validation needs at least two folds");
    anyhow::ensure!(
        folds.len() == y.len() && train.len() == y.len(),
        "fold dimensions differ"
    );
    anyhow::ensure!(
        train.iter_ones().all(|i| folds[i] < k),
        "a sample has no test fold"
    );
    for (f, (fit, val)) in fold_masks(folds, k).into_iter().enumerate() {
        for (name, mask) in [("training", fit.and(train)), ("validation", val.and(train))] {
            let pos = mask.and(y).count();
            anyhow::ensure!(
                pos > 0 && pos < mask.count(),
                "fold {f} {name} lacks one or both classes"
            );
        }
    }
    Ok(())
}

/// Hold out whole groups for tuning when `groups` is given: lineages, or the
/// random split's duplicate groups. The holdout is then the grouped fold, of
/// round(1 / frac), closest to `frac` of `train` that keeps both classes on
/// both sides. Without groups, it is `frac` of each class (`holdout`).
/// Errors name a group by `unit`: "lineage", or "group" for duplicate groups.
pub fn tuning_holdout(
    train: &Bits,
    y: &Bits,
    groups: Option<&[u32]>,
    unit: &str,
    frac: f64,
    seed: u64,
) -> anyhow::Result<(Bits, Bits)> {
    let (fit, val) = if let Some(groups) = groups {
        let n_groups = train
            .iter_ones()
            .map(|i| groups[i])
            .collect::<std::collections::BTreeSet<_>>()
            .len();
        anyhow::ensure!(n_groups >= 2, "tuning needs at least two training {unit}s");
        let k = ((1.0 / frac).round() as usize).max(2).min(n_groups);
        let folds = training_folds(y, train, Some(groups), k, seed);
        fold_masks(&folds, k)
            .into_iter()
            .map(|(fit, val)| (fit.and(train), val.and(train)))
            .filter(|(fit, val)| {
                [fit, val].iter().all(|m| {
                    let pos = m.and(y).count();
                    pos > 0 && pos < m.count()
                })
            })
            .min_by(|a, b| {
                let target = train.count() as f64 * frac;
                (a.1.count() as f64 - target)
                    .abs()
                    .total_cmp(&(b.1.count() as f64 - target).abs())
            })
            .ok_or_else(|| anyhow::anyhow!("no {unit} tuning partition contains both classes"))?
    } else {
        holdout(train, y, frac, seed)
    };
    for mask in [&fit, &val] {
        let pos = mask.and(y).count();
        anyhow::ensure!(
            pos > 0 && pos < mask.count(),
            "tuning partition lacks one or both classes"
        );
    }
    Ok((fit, val))
}

/// Splits `train` into (fit, validation) with `frac` of each class held out.
pub fn holdout(train: &Bits, y: &Bits, frac: f64, seed: u64) -> (Bits, Bits) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut val = Bits::zeros(train.len());
    for class in [true, false] {
        let mut members: Vec<usize> = train
            .iter_ones()
            .filter(|&i| y.contains(i) == class)
            .collect();
        members.shuffle(&mut rng);
        let take = ((members.len() as f64 * frac).round() as usize)
            .max(1)
            .min(members.len().saturating_sub(1));
        for &i in &members[..take] {
            val.insert(i);
        }
    }
    (train.and_not(&val), val)
}

/// The features a learner may use when fitting on `train`: rows of `x` whose
/// support among training samples lies in [min_support, |train| - min_support],
/// one row per distinct training pattern (the lowest index). Returns the
/// candidate matrix over every column, so held-out samples can be scored, and
/// the source row of each candidate.
///
/// Held-out columns cannot add, drop, or duplicate a candidate. The dataset
/// matrix is a safe superset: it applies the same `min_support` to all
/// samples, which every training subset implies, and its rows are ordered by
/// smallest k-mer, so the lowest-index representative does not depend on
/// held-out presence either.
pub fn training_candidates(x: &BitMatrix, train: &Bits, min_support: u32) -> (BitMatrix, Vec<u32>) {
    assert_eq!(x.cols, train.len());
    let max = train.count().saturating_sub(min_support);
    let mut seen = crate::matrix::RowInterner::new(train.words().len());
    let mut sub = BitMatrix::with_cols(x.cols);
    let mut rows = Vec::new();
    let mut masked = vec![0u64; train.words().len()];
    for f in 0..x.rows {
        let row = x.row(f);
        for ((m, &r), &t) in masked.iter_mut().zip(row).zip(train.words()) {
            *m = r & t;
        }
        let s = bits::count(&masked);
        if s < min_support || s > max || !seen.insert(&masked) {
            continue;
        }
        sub.push_row(row);
        rows.push(f as u32);
    }
    (sub, rows)
}

/// Whether `training_candidates` keeps any row of `x` for `train`: some
/// row's support among training samples lies in
/// [min_support, |train| - min_support].
pub fn any_training_candidate(x: &BitMatrix, train: &Bits, min_support: u32) -> bool {
    assert_eq!(x.cols, train.len());
    let max = train.count().saturating_sub(min_support);
    (0..x.rows).any(|f| {
        let s = bits::and_count(x.row(f), train.words());
        s >= min_support && s <= max
    })
}

/// Ranks features by the chi-square statistic of the 2x2 presence-by-class
/// table on the training samples, and returns the top `k` feature indices.
pub fn screen(x: &BitMatrix, y: &Bits, train: &Bits, k: usize) -> Vec<u32> {
    let pos = train.and(y);
    let neg = train.and_not(y);
    let (np, nn) = (pos.count() as f64, neg.count() as f64);
    let n = np + nn;
    let mut scored: Vec<(f64, u32)> = (0..x.rows)
        .into_par_iter()
        .map(|f| {
            let row = x.row(f);
            let a = bits::and_count(row, pos.words()) as f64; // present, resistant
            let b = bits::and_count(row, neg.words()) as f64; // present, susceptible
            let (c, d) = (np - a, nn - b);
            let denom = (a + b) * (c + d) * np * nn;
            let chi = if denom == 0.0 {
                0.0
            } else {
                n * (a * d - b * c).powi(2) / denom
            };
            (chi, f as u32)
        })
        .collect();
    let k = k.min(scored.len());
    if k < scored.len() {
        scored.select_nth_unstable_by(k, |a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        scored.truncate(k);
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    scored.into_iter().map(|(_, f)| f).collect()
}

/// Ranks features for MIC regression by the between-group sum of squares of
/// log2 MIC (carriers vs non-carriers) over fitting samples. Censored values
/// enter at their bound, which is enough for ranking.
pub fn screen_regression(x: &BitMatrix, value: &[f64], fit: &Bits, k: usize) -> Vec<u32> {
    let n = fit.count() as f64;
    let total: f64 = fit.iter_ones().map(|i| value[i]).sum();
    let mut scored: Vec<(f64, u32)> = (0..x.rows)
        .into_par_iter()
        .map(|f| {
            let (mut sum, mut cnt) = (0.0, 0.0);
            for (wi, (&r, &m)) in x.row(f).iter().zip(fit.words()).enumerate() {
                let mut w = r & m;
                while w != 0 {
                    sum += value[wi * 64 + w.trailing_zeros() as usize];
                    cnt += 1.0;
                    w &= w - 1;
                }
            }
            let rest = n - cnt;
            let score = if cnt == 0.0 || rest == 0.0 {
                0.0
            } else {
                let diff = sum / cnt - (total - sum) / rest;
                diff * diff * cnt * rest / n
            };
            (score, f as u32)
        })
        .collect();
    let k = k.min(scored.len());
    if k < scored.len() {
        scored.select_nth_unstable_by(k, |a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        scored.truncate(k);
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    scored.into_iter().map(|(_, f)| f).collect()
}

/// Summary of censored-aware MIC feature screening (`screen_mic_censored`).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct CensoredScreenStats {
    pub fit_samples: usize,
    pub comparable_samples: usize,
    pub comparable_pairs: u64,
    /// Predeclared fallback reason when censor-comparable support was too small
    /// and screening fell back to `screen_regression`; absent otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fallback: Option<String>,
}

/// Latent log2-MIC interval `(lo, hi)` for rounded dilution bin `v` (`Exact`:
/// `[v - 0.5, v + 0.5]`, `AtMost`: `(-inf, v + 0.5]`, `Above`: `(v + 0.5, +inf)`).
/// Observation `i` strictly dominates `j` iff `lo(i) >= hi(j)` (both finite);
/// overlapping and unbounded intervals contribute 0 (no invented midpoints).
fn mic_interval_bounds(value: f64, censor: Censor) -> (Option<f64>, Option<f64>) {
    match censor {
        Censor::Exact => (Some(value - 0.5), Some(value + 0.5)),
        Censor::AtMost => (None, Some(value + 0.5)),
        Censor::Above => (Some(value + 0.5), None),
    }
}

/// Generalized Gehan-Wilcoxon pairwise dominance scores on `fit` in `O(m log m)`:
/// `s_i = sum_{j in fit} (I(i strictly > j) - I(j strictly > i))`, with `0`
/// outside `fit` and exact integer `sum_{i in fit} s_i == 0`.
pub fn gehan_wilcoxon_scores(
    value: &[f64],
    censor: &[Censor],
    fit: &Bits,
) -> (Vec<i64>, usize, u64) {
    assert_eq!(value.len(), censor.len());
    assert_eq!(value.len(), fit.len());
    let (mut los, mut his) = (Vec::new(), Vec::new());
    for i in fit.iter_ones() {
        let (lo, hi) = mic_interval_bounds(value[i], censor[i]);
        if let Some(l) = lo {
            los.push(l);
        }
        if let Some(h) = hi {
            his.push(h);
        }
    }
    los.sort_by(f64::total_cmp);
    his.sort_by(f64::total_cmp);
    let mut scores = vec![0i64; value.len()];
    let (mut comparable_samples, mut comparable_pairs) = (0usize, 0u64);
    for i in fit.iter_ones() {
        let (lo, hi) = mic_interval_bounds(value[i], censor[i]);
        let n_below = lo.map_or(0, |li| his.partition_point(|&hj| hj <= li));
        let n_above = hi.map_or(0, |hi| los.len() - los.partition_point(|&lj| lj < hi));
        comparable_samples += usize::from(n_below > 0 || n_above > 0);
        comparable_pairs += n_below as u64;
        scores[i] = n_below as i64 - n_above as i64;
    }
    (scores, comparable_samples, comparable_pairs)
}

/// Ranks features on `fit` by the generalized Gehan-Wilcoxon two-sample
/// permutation chi-square `n*(n - 1)*T_f^2 / (n1*n0*sum s_i^2)` (ties by lowest
/// feature index), falling back to `screen_regression` with a logged reason
/// when `fit` has `< 2` samples, zero score variance, or `< min_comparable`
/// comparable samples.
pub fn screen_mic_censored(
    x: &BitMatrix,
    value: &[f64],
    censor: &[Censor],
    fit: &Bits,
    k: usize,
    min_comparable: usize,
) -> (Vec<u32>, CensoredScreenStats) {
    assert_eq!(x.cols, fit.len());
    assert_eq!(value.len(), fit.len());
    assert_eq!(censor.len(), fit.len());
    let fit_samples = fit.count() as usize;
    let (scores, comparable_samples, comparable_pairs) = gehan_wilcoxon_scores(value, censor, fit);
    let s2: u128 = fit
        .iter_ones()
        .map(|i| (scores[i] as i128).unsigned_abs().pow(2))
        .sum();
    let fallback = if fit_samples < 2 || s2 == 0 {
        Some(format!(
            "zero_gehan_variance_{comparable_samples}_comparable_fallback_raw"
        ))
    } else if comparable_samples < min_comparable {
        Some(format!(
            "low_comparable_support_{comparable_samples}_below_{min_comparable}_fallback_raw"
        ))
    } else {
        None
    };
    if let Some(reason) = fallback {
        return (
            screen_regression(x, value, fit, k),
            CensoredScreenStats {
                fit_samples,
                comparable_samples,
                comparable_pairs,
                fallback: Some(reason),
            },
        );
    }
    let (n, s2_f64) = (fit_samples as f64, s2 as f64);
    let mut scored: Vec<(f64, u32)> = (0..x.rows)
        .into_par_iter()
        .map(|f| {
            let (mut sum, mut cnt) = (0i64, 0usize);
            for (wi, (&r, &m)) in x.row(f).iter().zip(fit.words()).enumerate() {
                let mut w = r & m;
                while w != 0 {
                    sum += scores[wi * 64 + w.trailing_zeros() as usize];
                    cnt += 1;
                    w &= w - 1;
                }
            }
            let rest = fit_samples - cnt;
            let score = if cnt == 0 || rest == 0 {
                0.0
            } else {
                let t = sum as f64;
                (n * (n - 1.0) * t * t) / (cnt as f64 * rest as f64 * s2_f64)
            };
            (score, f as u32)
        })
        .collect();
    let k = k.min(scored.len());
    if k < scored.len() {
        scored.select_nth_unstable_by(k, |a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        scored.truncate(k);
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let feats = scored.into_iter().map(|(_, f)| f).collect();
    (
        feats,
        CensoredScreenStats {
            fit_samples,
            comparable_samples,
            comparable_pairs,
            fallback: None,
        },
    )
}

/// A random subset of `k` of `n` indices.
pub fn sample_indices(n: usize, k: usize, rng: &mut impl Rng) -> Vec<u32> {
    if k >= n {
        return (0..n as u32).collect();
    }
    rand::seq::index::sample(rng, n, k)
        .into_iter()
        .map(|i| i as u32)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Exact 0 and exact 1 sit in the touching bins [-0.5, 0.5] and
    /// [0.5, 1.5], so 1 is above 0: 1 comparable pair, scores -1 and 1.
    #[test]
    fn an_exact_mic_is_the_bin_of_width_one_around_it() {
        let fit = Bits::ones(2);
        let (scores, samples, pairs) =
            gehan_wilcoxon_scores(&[0.0, 1.0], &[Censor::Exact, Censor::Exact], &fit);
        assert_eq!((scores, samples, pairs), (vec![-1, 1], 2, 1));
    }

    /// 6 made-up exact MICs 0 to 5 give scores -5, -3, -1, 1, 3, 5 and a sum
    /// of squares of 70. Carriers {4, 5} give 6*5*8^2 / (2*4*70) = 3.43 and
    /// carriers {3, 4, 5} give 6*5*9^2 / (3*3*70) = 3.86, so the second ranks
    /// first: the statistic divides by both group sizes.
    #[test]
    fn the_censored_screen_divides_by_carriers_and_non_carriers() {
        let n = 6;
        let mut x = BitMatrix::with_cols(n);
        x.push_row(Bits::from_indices(n, [4, 5]).words());
        x.push_row(Bits::from_indices(n, [3, 4, 5]).words());
        let value: Vec<f64> = (0..n).map(|v| v as f64).collect();
        let censor = vec![Censor::Exact; n];
        let (ranked, stats) = screen_mic_censored(&x, &value, &censor, &Bits::ones(n), 2, 2);
        assert_eq!(stats.fallback, None);
        assert_eq!(ranked, vec![1, 0]);
    }

    /// The floor is a minimum: 6 comparable genomes meet a floor of 6 and
    /// fall short of 7. Made-up exact MICs 0 to 5.
    #[test]
    fn the_censored_screen_floor_admits_exactly_the_floor() {
        let n = 6;
        let mut x = BitMatrix::with_cols(n);
        x.push_row(Bits::from_indices(n, [3, 4, 5]).words());
        let value: Vec<f64> = (0..n).map(|v| v as f64).collect();
        let censor = vec![Censor::Exact; n];
        let at = |floor| screen_mic_censored(&x, &value, &censor, &Bits::ones(n), 1, floor).1;
        assert_eq!(at(6).comparable_samples, 6);
        assert_eq!(at(6).fallback, None);
        assert_eq!(
            at(7).fallback.as_deref(),
            Some("low_comparable_support_6_below_7_fallback_raw")
        );
    }

    #[test]
    fn isolated_groups_move_whole_to_their_majority_fold_and_tie_on_a_member_fold() {
        let folds = [3, 1, 1, 2, 4, 0, 0, 2, 4];
        let groups = [
            // Two of three members sit in fold 1.
            vec![0, 1, 2],
            // Folds 2 and 0 tie, and the lowest-index member (3) is in fold
            // 2. A lowest-fold-index rule would have picked fold 0.
            vec![3, 5],
            // Folds 4 and 2 tie and sample 4 is in fold 4.
            vec![4, 7],
        ];
        // Samples 6 and 8 are in no group and keep their folds.
        assert_eq!(
            isolate_groups(&folds, &groups, 5),
            [1, 1, 1, 2, 4, 2, 0, 4, 4]
        );
        assert_eq!(isolate_groups(&folds, &[], 5), folds);
    }

    #[test]
    fn a_large_single_class_group_does_not_exclude_the_other_class() {
        let y = Bits::from_indices(200, 0..100);
        let groups: Vec<u32> = (0..200)
            .map(|i| if i < 80 { 0 } else { i as u32 })
            .collect();
        let folds = grouped_folds(&y, &groups, 5, 42);
        validate_folds(&y, &Bits::ones(200), &folds, 5).unwrap();
        assert!(folds[..80].iter().all(|&f| f == folds[0]));
        for (_, test) in fold_masks(&folds, 5) {
            assert_eq!(test.and_not(&y).count(), 20);
        }
    }

    #[test]
    fn inner_partitions_ignore_outer_test_labels_and_groups() {
        let y = Bits::from_indices(24, (0..24).filter(|i| i % 2 == 0));
        let train = Bits::from_indices(24, 0..16);
        let changed_y = Bits::from_indices(24, (0..16).filter(|i| i % 2 == 0));
        let groups: Vec<u32> = (0..24).map(|i| i / 2).collect();
        let mut changed_groups = groups.clone();
        changed_groups[16..].fill(0);
        for grouped in [false, true] {
            let a = training_folds(&y, &train, grouped.then_some(groups.as_slice()), 2, 42);
            let b = training_folds(
                &changed_y,
                &train,
                grouped.then_some(changed_groups.as_slice()),
                2,
                42,
            );
            assert_eq!(a, b);
            assert!(a[16..].iter().all(|&f| f == usize::MAX));
            validate_folds(&y, &train, &a, 2).unwrap();
        }
    }

    #[test]
    fn lineage_tuning_keeps_whole_groups_inside_outer_training() {
        let y = Bits::from_indices(40, (0..40).filter(|i| i % 2 == 0));
        let groups: Vec<u32> = (0..40).map(|i| i / 4).collect();
        let train = Bits::from_indices(40, 0..32);
        let (fit, val) = tuning_holdout(&train, &y, Some(&groups), "lineage", 0.2, 42).unwrap();
        assert_eq!(fit.and(&val).count(), 0);
        assert_eq!(fit.count() + val.count(), train.count());
        assert_eq!(fit.and_not(&train).count() + val.and_not(&train).count(), 0);
        let fit_groups: std::collections::BTreeSet<_> =
            fit.iter_ones().map(|i| groups[i]).collect();
        assert!(val.iter_ones().all(|i| !fit_groups.contains(&groups[i])));
    }

    #[test]
    fn invalid_folds_cannot_produce_balanced_scores() {
        let y = Bits::from_indices(4, [0, 1]);
        let all = Bits::ones(4);
        assert!(validate_folds(&y, &all, &[0, 0, 1, 1], 2).is_err());
        assert!(validate_folds(&y, &all, &[0, 0, 0, 0], 2).is_err());
        assert!(validate_folds(&y, &all, &[0, 1, 0, usize::MAX], 2).is_err());
        assert!(validate_folds(&y, &all, &[0, 1, 0, 1], 2).is_ok());
    }

    #[test]
    #[should_panic(expected = "one score is required")]
    fn missing_scores_are_not_silently_dropped() {
        binary_metrics(&[true, false], &[0.9], 0.5, true);
    }

    #[test]
    #[should_panic(expected = "scores must be finite")]
    fn nonfinite_scores_are_not_susceptible_calls() {
        binary_metrics(&[true, false], &[f64::NAN, 0.2], 0.5, true);
    }

    #[test]
    fn ranking_metrics_handle_ties_and_reject_invalid_inputs() {
        assert_eq!(auroc(&[true, false], &[0.5, 0.5]), Some(0.5));
        assert_eq!(auprc(&[true, false], &[0.5, 0.5]), Some(0.5));
        assert_eq!(auroc(&[true, false], &[0.5]), None);
        assert_eq!(auprc(&[true, false], &[0.5, f64::NAN]), None);
        let truth = [true, false, true, false];
        let scores = [0.9, 0.7, 0.6, 0.1];
        let points = roc_curve(&truth, &scores, 3);
        assert_eq!(points.len(), 3);
        assert_eq!(points[0], (0.0, 0.0));
        assert_eq!(points[2], (1.0, 1.0));
        assert!(roc_curve(&truth, &scores, 0).is_empty());
        assert!(roc_curve(&[true, true], &[0.9, 0.6], 3).is_empty());
    }

    #[test]
    fn metrics_follow_clinical_definitions() {
        let truth = [
            true, true, true, true, false, false, false, false, false, false,
        ];
        let scores = [0.9, 0.8, 0.7, 0.1, 0.6, 0.2, 0.2, 0.1, 0.05, 0.0];
        let m = binary_metrics(&truth, &scores, 0.5, true);
        assert_eq!((m.tp, m.fn_, m.fp, m.tn), (3, 1, 1, 5));
        assert!((m.vme - 0.25).abs() < 1e-12); // 1 of 4 resistant missed
        assert!((m.me - 1.0 / 6.0).abs() < 1e-12); // 1 of 6 susceptible over-called
        assert!((m.balanced_accuracy - (0.75 + 5.0 / 6.0) / 2.0).abs() < 1e-12);
        // 20 of 24 positive-negative pairs ordered correctly, one tie at 0.1.
        assert!((m.auroc.unwrap() - 20.5 / 24.0).abs() < 1e-12);
    }

    #[test]
    fn auprc_is_one_for_perfect_ranking() {
        let truth = [true, true, false, false];
        assert_eq!(auprc(&truth, &[0.9, 0.8, 0.2, 0.1]), Some(1.0));
        assert_eq!(auroc(&truth, &[0.9, 0.8, 0.2, 0.1]), Some(1.0));
    }

    #[test]
    fn grouped_folds_never_split_a_group() {
        let y = Bits::from_indices(12, [0, 1, 2, 6, 7, 8]);
        let groups = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5];
        let folds = grouped_folds(&y, &groups, 3, 1);
        for pair in groups.chunks(2).enumerate() {
            let i = pair.0 * 2;
            assert_eq!(folds[i], folds[i + 1]);
        }
        let used: std::collections::BTreeSet<_> = folds.iter().collect();
        assert_eq!(used.len(), 3);
    }

    #[test]
    fn training_candidates_filter_and_collapse_on_training_samples_only() {
        // Samples 0..6 train, 6..8 held out.
        let train = Bits::from_indices(8, 0..6);
        let mut x = BitMatrix::with_cols(8);
        x.push_row(Bits::from_indices(8, [0, 1, 6]).words()); // kept
        x.push_row(Bits::from_indices(8, [0, 1, 7]).words()); // same training pattern
        x.push_row(Bits::from_indices(8, [0, 6, 7]).words()); // training support 1
        x.push_row(Bits::from_indices(8, [0, 1, 2, 3, 4]).words()); // training absence 1
        x.push_row(Bits::from_indices(8, [2, 3, 7]).words()); // kept
        let (sub, rows) = training_candidates(&x, &train, 2);
        assert_eq!(rows, vec![0, 4]);
        assert_eq!(sub.cols, 8);
        assert_eq!(sub.row(0), x.row(0));
        assert_eq!(sub.row(1), x.row(4));
    }

    #[test]
    fn training_candidates_matches_hashset_oracle() {
        let mut rng = ChaCha8Rng::seed_from_u64(0x0074_7261_696e);
        for (cols, n_rows) in [(48usize, 600usize), (300, 1_500)] {
            let train = Bits::from_indices(cols, (0..cols).filter(|_| rng.random_bool(0.75)));
            let words = bits::words_for(cols);
            let tail = if cols.is_multiple_of(64) {
                u64::MAX
            } else {
                (1u64 << (cols % 64)) - 1
            };
            // Pool of base training patterns repeated with varying held-out bits.
            let pool: Vec<Vec<u64>> = (0..120)
                .map(|_| {
                    let mut w: Vec<u64> = (0..words).map(|_| rng.random::<u64>()).collect();
                    *w.last_mut().unwrap() &= tail;
                    w
                })
                .collect();
            let mut x = BitMatrix::with_cols(cols);
            for _ in 0..n_rows {
                let mut r = pool[rng.random_range(0..pool.len())].clone();
                // Flip held-out bits randomly so identical training rows differ on test cols.
                for (wi, w) in r.iter_mut().enumerate() {
                    let held_out =
                        !train.words()[wi] & if wi + 1 == words { tail } else { u64::MAX };
                    *w ^= rng.random::<u64>() & held_out;
                }
                x.push_row(&r);
            }
            let min_support = 3;
            let (got_sub, got_rows) = training_candidates(&x, &train, min_support);
            let max = train.count().saturating_sub(min_support);
            let mut seen: rustc_hash::FxHashSet<Box<[u64]>> = Default::default();
            let mut want_sub = BitMatrix::with_cols(cols);
            let mut want_rows = Vec::new();
            let mut masked = vec![0u64; words];
            for f in 0..x.rows {
                let row = x.row(f);
                for ((m, &r), &t) in masked.iter_mut().zip(row).zip(train.words()) {
                    *m = r & t;
                }
                let s = bits::count(&masked);
                if s < min_support || s > max || !seen.insert(masked.as_slice().into()) {
                    continue;
                }
                want_sub.push_row(row);
                want_rows.push(f as u32);
            }
            assert_eq!(got_rows, want_rows, "cols={cols}");
            assert_eq!(got_sub.data, want_sub.data, "cols={cols}");
        }
    }

    #[test]
    fn screening_ranks_the_separating_feature_first() {
        let y = Bits::from_indices(8, [0, 1, 2, 3]);
        let mut x = BitMatrix::with_cols(8);
        x.push_row(Bits::from_indices(8, [0, 4]).words()); // uninformative
        x.push_row(Bits::from_indices(8, [0, 1, 2, 3]).words()); // perfect
        x.push_row(Bits::from_indices(8, [0, 1, 4]).words()); // weak
        let train = Bits::ones(8);
        assert_eq!(screen(&x, &y, &train, 2), vec![1, 2]);
    }

    #[test]
    fn gehan_wilcoxon_scores_match_pairwise_interval_dominance_and_sum_to_zero() {
        // Mixed Exact, AtMost, Above, overlapping, and off-grid values, plus
        // two trailing samples outside `fit` that must not be read.
        let value = [-4.0, -2.0, -2.0, 0.0, 0.3, 1.0, 2.0, 2.0, 3.0, 50.0, -50.0];
        let censor = [
            Censor::AtMost,
            Censor::AtMost,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::Above,
            Censor::AtMost,
            Censor::Above,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
        ];
        let fit = Bits::from_indices(value.len(), 0..9);
        let (scores, comparable_samples, comparable_pairs) =
            gehan_wilcoxon_scores(&value, &censor, &fit);

        let strictly_gt = |i: usize, j: usize| -> bool {
            let (li, _) = mic_interval_bounds(value[i], censor[i]);
            let (_, hj) = mic_interval_bounds(value[j], censor[j]);
            matches!((li, hj), (Some(l), Some(h)) if l >= h)
        };
        let mut expected = vec![0i64; value.len()];
        let mut exp_comp_samples = 0usize;
        let mut exp_comp_pairs = 0u64;
        for (i, slot) in expected.iter_mut().enumerate().take(9) {
            let mut nb = 0i64;
            let mut na = 0i64;
            for j in 0..9 {
                if strictly_gt(i, j) {
                    nb += 1;
                }
                if strictly_gt(j, i) {
                    na += 1;
                }
            }
            if nb > 0 || na > 0 {
                exp_comp_samples += 1;
            }
            exp_comp_pairs += nb as u64;
            *slot = nb - na;
        }
        assert_eq!(scores, expected);
        assert_eq!(comparable_samples, exp_comp_samples);
        assert_eq!(comparable_pairs, exp_comp_pairs);
        assert_eq!(scores[9], 0);
        assert_eq!(scores[10], 0);
        assert_eq!(scores[..9].iter().sum::<i64>(), 0);
    }

    #[test]
    fn screen_mic_censored_ranks_true_mic_shift_above_panel_ceiling_artifact() {
        // Planted-fault sanity fixture: two lab panels mixed in `fit`.
        // Panel A (0..35): 30 susceptible recorded as AtMost(2) and 5 resistant
        // recorded as Above(2). Panel B (35..70): 30 susceptible recorded as
        // AtMost(-4) and 5 resistant recorded as Above(2).
        // Feature 0 is a pure panel-censoring artifact (Panel A only).
        // Feature 1 is the true MIC shift (all 10 Above(2) isolates).
        // Feature 2 is uninformative alternating noise.
        let n = 70;
        let mut value = vec![0.0; n];
        let mut censor = vec![Censor::Exact; n];
        let mut f_panel = Vec::new();
        let mut f_true = Vec::new();
        let mut f_noise = Vec::new();
        for i in 0..n {
            let panel_a = i < 35;
            let local = i % 35;
            let resistant = local >= 30;
            if panel_a {
                f_panel.push(i);
            }
            if resistant {
                f_true.push(i);
                value[i] = 2.0;
                censor[i] = Censor::Above;
            } else {
                value[i] = if panel_a { 2.0 } else { -4.0 };
                censor[i] = Censor::AtMost;
            }
            if i % 2 == 0 {
                f_noise.push(i);
            }
        }
        let mut x = BitMatrix::with_cols(n);
        for row in [&f_panel, &f_true, &f_noise] {
            x.push_row(Bits::from_indices(n, row.iter().copied()).words());
        }
        let fit = Bits::ones(n);
        // Raw screen_regression is fooled by the AtMost(2) vs AtMost(-4) panel shift.
        let raw_ranked = screen_regression(&x, &value, &fit, 3);
        assert_eq!(
            raw_ranked[0], 0,
            "expected raw screen to be fooled by panel artifact"
        );
        // Censored Gehan-Wilcoxon screen ranks the true shift first and runs without fallback.
        let (censored_ranked, stats) = screen_mic_censored(&x, &value, &censor, &fit, 3, 6);
        assert_eq!(stats.fallback, None);
        assert_eq!(stats.comparable_samples, n);
        assert_eq!(stats.comparable_pairs, 600);
        assert_eq!(
            censored_ranked[0], 1,
            "expected censored screen to rank true shift first"
        );
    }

    #[test]
    fn screen_mic_censored_logs_predeclared_fallbacks_and_ignores_outside_samples() {
        let n = 24;
        let mut x = BitMatrix::with_cols(n);
        x.push_row(Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0)).words());
        x.push_row(Bits::from_indices(n, (0..n).filter(|i| i % 3 == 0)).words());
        let fit = Bits::from_indices(n, 0..16);

        // All-AtMost fold: zero comparable pairs -> zero_gehan_variance fallback.
        let val_atmost = vec![-2.0; n];
        let cen_atmost = vec![Censor::AtMost; n];
        let (feats_a, stats_a) = screen_mic_censored(&x, &val_atmost, &cen_atmost, &fit, 2, 4);
        assert_eq!(feats_a, vec![0, 1]);
        assert_eq!(stats_a.comparable_samples, 0);
        assert_eq!(stats_a.comparable_pairs, 0);
        assert!(
            stats_a
                .fallback
                .as_deref()
                .is_some_and(|s| s.starts_with("zero_gehan_variance_"))
        );

        // All-Above fold: zero comparable pairs -> zero_gehan_variance fallback.
        let cen_above = vec![Censor::Above; n];
        let (_, stats_b) = screen_mic_censored(&x, &val_atmost, &cen_above, &fit, 2, 4);
        assert_eq!(stats_b.comparable_samples, 0);
        assert!(
            stats_b
                .fallback
                .as_deref()
                .is_some_and(|s| s.starts_with("zero_gehan_variance_"))
        );

        // Low comparable support: only 2 of 16 samples comparable, below min_comparable = 6.
        let mut val_low = vec![4.0; n];
        let mut cen_low = vec![Censor::AtMost; n];
        val_low[0] = -2.0;
        cen_low[0] = Censor::AtMost;
        val_low[1] = 0.0;
        cen_low[1] = Censor::Exact;
        let (_, stats_low) = screen_mic_censored(&x, &val_low, &cen_low, &fit, 2, 6);
        assert_eq!(stats_low.comparable_samples, 2);
        assert_eq!(stats_low.comparable_pairs, 1);
        assert!(
            stats_low
                .fallback
                .as_deref()
                .is_some_and(|s| s.starts_with("low_comparable_support_"))
        );

        // Mutating targets and features outside `fit` changes neither candidates nor screen.
        let mut val_mixed = vec![0.0; n];
        let mut cen_mixed = vec![Censor::Exact; n];
        for i in 0..16 {
            val_mixed[i] = if i % 2 == 0 { 3.0 } else { -2.0 };
            cen_mixed[i] = if i % 2 == 0 {
                Censor::Above
            } else {
                Censor::AtMost
            };
        }
        let (cx1, rows1) = training_candidates(&x, &fit, 2);
        let (f1, s1) = screen_mic_censored(&cx1, &val_mixed, &cen_mixed, &fit, 2, 4);

        let mut x2 = BitMatrix::with_cols(n);
        x2.push_row(Bits::from_indices(n, (0..16).filter(|i| i % 2 == 0).chain(16..n)).words());
        x2.push_row(Bits::from_indices(n, (0..16).filter(|i| i % 3 == 0)).words());
        let mut val2 = val_mixed.clone();
        let mut cen2 = cen_mixed.clone();
        for i in 16..n {
            val2[i] = 50.0;
            cen2[i] = Censor::Exact;
        }
        let (cx2, rows2) = training_candidates(&x2, &fit, 2);
        let (f2, s2) = screen_mic_censored(&cx2, &val2, &cen2, &fit, 2, 4);
        assert_eq!(rows1, rows2);
        assert_eq!(f1, f2);
        assert_eq!(s1, s2);
    }
}
