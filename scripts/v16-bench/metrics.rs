//! Shared metric engine for binary classification, quantitative MIC regression,
//! and zero-retraining breakpoint portability across shifted clinical cutoffs.

use crate::bundle::{CohortBundle, FoldPlan, mic_truth_at_breakpoint};
use grm::curate::Censor;
use grm::learn::binary_metrics;
use grm::learn::eval::Role;
use grm::learn::gbt::aft_interval_nll;
use grm::learn::tobit_mic;
use serde::Serialize;

/// Standardized out-of-fold binary predictions returned by any arm (rev14 or v16).
#[derive(Clone, Debug)]
pub struct BinaryArmOutput {
    pub arm_name: String,
    pub family: String,
    pub feature_block: String,
    /// `true` for continuous/probabilistic scores (CART, RF, GBT, Lasso, v16),
    /// `false` for hard 0/1 calls (SCM) matching rev14 `eval.rs`.
    pub ranked: bool,
    /// Whether to evaluate these frozen binary probabilities across
    /// `shift_breakpoints_log2` against quantitative MIC models.
    pub eval_at_shift_breakpoints: bool,
    /// Out-of-fold resistant probability/score per sample (`0..n_samples`).
    pub oof_scores: Vec<Option<f64>>,
    /// Whether each outer fold fell back to training prevalence (null fit).
    pub fold_null: Vec<bool>,
    /// Per-fold model complexity (rules, leaves, trees, non-zero weights).
    pub fold_complexity: Vec<f64>,
    /// Per-fold fit duration in milliseconds.
    pub fold_fit_ms: Vec<f64>,
    pub unavailable_reason: Option<String>,
}

impl BinaryArmOutput {
    pub fn unavailable(
        arm_name: impl Into<String>,
        family: impl Into<String>,
        feature_block: impl Into<String>,
        n_samples: usize,
        reason: impl Into<String>,
    ) -> Self {
        Self {
            arm_name: arm_name.into(),
            family: family.into(),
            feature_block: feature_block.into(),
            ranked: true,
            eval_at_shift_breakpoints: false,
            oof_scores: vec![None; n_samples],
            fold_null: Vec::new(),
            fold_complexity: Vec::new(),
            fold_fit_ms: Vec::new(),
            unavailable_reason: Some(reason.into()),
        }
    }
}

/// Standardized out-of-fold quantitative MIC predictions returned by any arm (rev14 or v16).
#[derive(Clone, Debug)]
pub struct MicArmOutput {
    pub arm_name: String,
    pub family: String,
    pub feature_block: String,
    /// Out-of-fold predicted continuous log2 MIC per sample (`0..n_samples`).
    pub oof_pred_log2: Vec<Option<f64>>,
    /// Optional per-sample residual scale `sigma` (supports both fold-level
    /// homoscedastic AFT and heteroscedastic per-isolate Tobit/AFT).
    pub oof_sigma: Vec<Option<f64>>,
    /// Latent decision offset so `P(MIC > bp) = sigmoid((pred - (bp + cutoff_offset)) / sigma)`.
    /// `0.5` for GRM's centered dilution-bin models (`[v - 0.5, v + 0.5]`),
    /// `0.0` for models calibrated directly to upper-edge `(c/2, c]` cutoffs.
    pub cutoff_offset: f64,
    /// When true, evaluate breakpoint survival probabilities with exact Gaussian
    /// `tobit_mic::prob_ge` and interval NLL with exact Gaussian interval Tobit
    /// over `(sample.mic_lo, sample.mic_hi)` (when available); when false, use
    /// Logistic-AFT `sigmoid` and `aft_interval_nll`.
    pub use_normal_cdf: bool,
    /// Per-fold model complexity (trees, active features, etc.).
    pub fold_complexity: Vec<f64>,
    /// Per-fold fit duration in milliseconds.
    pub fold_fit_ms: Vec<f64>,
    /// Optional fold-level diagnostics (sigma, lambda, holdout unit, etc.).
    pub fold_meta: Vec<serde_json::Value>,
    pub unavailable_reason: Option<String>,
}

impl MicArmOutput {
    pub fn unavailable(
        arm_name: impl Into<String>,
        family: impl Into<String>,
        feature_block: impl Into<String>,
        n_samples: usize,
        reason: impl Into<String>,
    ) -> Self {
        Self {
            arm_name: arm_name.into(),
            family: family.into(),
            feature_block: feature_block.into(),
            oof_pred_log2: vec![None; n_samples],
            oof_sigma: vec![None; n_samples],
            cutoff_offset: 0.5,
            use_normal_cdf: false,
            fold_complexity: Vec::new(),
            fold_fit_ms: Vec::new(),
            fold_meta: Vec::new(),
            unavailable_reason: Some(reason.into()),
        }
    }
}

/// Combined binary and MIC outputs from an arm family.
#[derive(Clone, Debug, Default)]
pub struct ArmOutputs {
    pub binary: Vec<BinaryArmOutput>,
    pub mic: Vec<MicArmOutput>,
}

impl ArmOutputs {
    pub fn extend(&mut self, other: ArmOutputs) {
        self.binary.extend(other.binary);
        self.mic.extend(other.mic);
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct BinarySummary {
    pub n: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    #[serde(rename = "fn")]
    pub fn_: usize,
    pub ba: f64,
    pub auroc: Option<f64>,
    pub auprc: Option<f64>,
    pub f1: f64,
    pub sensitivity: f64,
    pub specificity: f64,
    pub precision: f64,
    pub vme: f64,
    pub me: f64,
    pub mcc: f64,
    pub accuracy: f64,
    pub log_loss: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct BinaryArmReport {
    pub arm: String,
    pub family: String,
    pub feature_block: String,
    pub status: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unavailable_reason: Option<String>,
    pub metrics: Option<BinarySummary>,
    pub no_call_r: usize,
    pub no_call_s: usize,
    pub fold_ba: Vec<Option<f64>>,
    pub mean_complexity: Option<f64>,
    pub fit_ms: f64,
    pub fold_fit_ms: Vec<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct MicSummary {
    pub n: usize,
    pub n_exact: usize,
    pub n_at_most: usize,
    pub n_above: usize,
    pub rmse_censored: f64,
    pub rmse_exact: Option<f64>,
    pub rmse_right_censored: Option<f64>,
    pub rmse_left_censored: Option<f64>,
    pub ea_exact: Option<f64>,
    pub ea_all: f64,
    pub ea_at_most: Option<f64>,
    pub ea_above: Option<f64>,
    pub interval_nll: Option<f64>,
    pub interval_nll_exact: Option<f64>,
    pub interval_nll_at_most: Option<f64>,
    pub interval_nll_above: Option<f64>,
    pub mean_sigma: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct MicArmReport {
    pub arm: String,
    pub family: String,
    pub feature_block: String,
    pub status: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unavailable_reason: Option<String>,
    pub metrics: Option<MicSummary>,
    pub mean_complexity: Option<f64>,
    pub fit_ms: f64,
    pub fold_fit_ms: Vec<f64>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub fold_meta: Vec<serde_json::Value>,
}

#[derive(Clone, Debug, Serialize)]
pub struct BreakpointModelMetrics {
    pub arm: String,
    pub family: String,
    pub model_type: String,
    pub feature_block: String,
    pub n: usize,
    pub n_resistant: usize,
    pub n_susceptible: usize,
    pub ba: f64,
    pub vme: f64,
    pub me: f64,
    pub f1: f64,
    pub auroc: Option<f64>,
    pub log_loss: f64,
    pub sensitivity: f64,
    pub specificity: f64,
    pub mcc: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct BreakpointShiftTable {
    pub breakpoint_log2: f64,
    pub breakpoint_mg_l: f64,
    pub is_primary: bool,
    pub n_evaluable: usize,
    pub n_resistant: usize,
    pub n_susceptible: usize,
    pub n_ambiguous_censored: usize,
    pub models: Vec<BreakpointModelMetrics>,
}

/// Overflow-safe logistic sigmoid `1 / (1 + exp(-z))`.
pub fn stable_sigmoid(z: f64) -> f64 {
    if z >= 0.0 {
        1.0 / (1.0 + (-z).exp())
    } else {
        let e = z.exp();
        e / (1.0 + e)
    }
}

/// Mean unweighted binary cross-entropy with probability clipping to `[1e-12, 1 - 1e-12]`.
pub fn binary_log_loss(truth: &[bool], probs: &[f64]) -> f64 {
    assert_eq!(truth.len(), probs.len());
    if truth.is_empty() {
        return 0.0;
    }
    let sum: f64 = truth
        .iter()
        .zip(probs)
        .map(|(&y, &p)| {
            let p = p.clamp(1e-12, 1.0 - 1e-12);
            if y { -p.ln() } else { -(1.0 - p).ln() }
        })
        .sum();
    sum / truth.len() as f64
}

fn mean_opt(vals: &[f64]) -> Option<f64> {
    if vals.is_empty() {
        None
    } else {
        Some(vals.iter().sum::<f64>() / vals.len() as f64)
    }
}

fn rmse_opt(sq_errs: &[f64]) -> Option<f64> {
    mean_opt(sq_errs).map(f64::sqrt)
}

/// Evaluates a `BinaryArmOutput` over all tested binary-labeled samples in `plan`.
pub fn evaluate_binary_arm(
    output: &BinaryArmOutput,
    bundle: &CohortBundle,
    plan: &FoldPlan,
) -> BinaryArmReport {
    let fit_ms: f64 = output.fold_fit_ms.iter().sum();
    if let Some(why) = &output.unavailable_reason {
        return BinaryArmReport {
            arm: output.arm_name.clone(),
            family: output.family.clone(),
            feature_block: output.feature_block.clone(),
            status: "unavailable".to_string(),
            unavailable_reason: Some(why.clone()),
            metrics: None,
            no_call_r: 0,
            no_call_s: 0,
            fold_ba: Vec::new(),
            mean_complexity: None,
            fit_ms,
            fold_fit_ms: output.fold_fit_ms.clone(),
        };
    }

    let mut truth = Vec::new();
    let mut scores = Vec::new();
    let mut no_call_r = 0usize;
    let mut no_call_s = 0usize;
    let mut fold_ba = Vec::with_capacity(plan.binary_folds.len());

    for fold in &plan.binary_folds {
        let is_null = output
            .fold_null
            .get(fold.fold_idx)
            .copied()
            .unwrap_or(false);
        let mut ft = Vec::new();
        let mut fs = Vec::new();
        for i in fold.test.iter_ones() {
            let Some(score) = output.oof_scores[i] else {
                continue;
            };
            if !score.is_finite() {
                continue;
            }
            let y = bundle.samples[i].y_binary.expect("in binary_folds.test");
            if is_null {
                if y {
                    no_call_r += 1;
                } else {
                    no_call_s += 1;
                }
            }
            ft.push(y);
            fs.push(score);
            truth.push(y);
            scores.push(score);
        }
        fold_ba
            .push((!ft.is_empty()).then(|| binary_metrics(&ft, &fs, 0.5, false).balanced_accuracy));
    }

    let metrics = (!truth.is_empty()).then(|| {
        let bm = binary_metrics(&truth, &scores, 0.5, output.ranked);
        BinarySummary {
            n: bm.n,
            tp: bm.tp,
            fp: bm.fp,
            tn: bm.tn,
            fn_: bm.fn_,
            ba: bm.balanced_accuracy,
            auroc: bm.auroc,
            auprc: bm.auprc,
            f1: bm.f1,
            sensitivity: bm.sensitivity,
            specificity: bm.specificity,
            precision: bm.precision,
            vme: bm.vme,
            me: bm.me,
            mcc: bm.mcc,
            accuracy: bm.accuracy,
            log_loss: output.ranked.then(|| binary_log_loss(&truth, &scores)),
        }
    });

    BinaryArmReport {
        arm: output.arm_name.clone(),
        family: output.family.clone(),
        feature_block: output.feature_block.clone(),
        status: if metrics.is_some() {
            "ok".to_string()
        } else {
            "unavailable".to_string()
        },
        unavailable_reason: if metrics.is_none() {
            Some("no finite out-of-fold binary predictions".to_string())
        } else {
            None
        },
        metrics,
        no_call_r,
        no_call_s,
        fold_ba,
        mean_complexity: mean_opt(&output.fold_complexity),
        fit_ms,
        fold_fit_ms: output.fold_fit_ms.clone(),
    }
}

/// Evaluates a `MicArmOutput` over all tested MIC-labeled samples in `plan`.
pub fn evaluate_mic_arm(
    output: &MicArmOutput,
    bundle: &CohortBundle,
    plan: &FoldPlan,
) -> MicArmReport {
    let fit_ms: f64 = output.fold_fit_ms.iter().sum();
    if let Some(why) = &output.unavailable_reason {
        return MicArmReport {
            arm: output.arm_name.clone(),
            family: output.family.clone(),
            feature_block: output.feature_block.clone(),
            status: "unavailable".to_string(),
            unavailable_reason: Some(why.clone()),
            metrics: None,
            mean_complexity: None,
            fit_ms,
            fold_fit_ms: output.fold_fit_ms.clone(),
            fold_meta: output.fold_meta.clone(),
        };
    }

    let mut sq_all = Vec::new();
    let mut sq_exact = Vec::new();
    let mut sq_above = Vec::new();
    let mut sq_at_most = Vec::new();

    let (mut n_exact, mut n_at_most, mut n_above) = (0usize, 0usize, 0usize);
    let (mut ea_exact_ok, mut ea_at_most_ok, mut ea_above_ok) = (0usize, 0usize, 0usize);

    let mut nll_all = Vec::new();
    let mut nll_exact = Vec::new();
    let mut nll_at_most = Vec::new();
    let mut nll_above = Vec::new();
    let mut sigmas = Vec::new();
    let mut missing_sigma = false;

    for fold in &plan.mic_folds {
        for i in fold.test.iter_ones() {
            let Some(pred) = output.oof_pred_log2[i] else {
                continue;
            };
            if !pred.is_finite() {
                continue;
            }
            let mic = bundle.samples[i].mic.expect("in mic_folds.test");
            let v = if output.use_normal_cdf {
                match (bundle.samples[i].mic_lo, bundle.samples[i].mic_hi) {
                    (Some(lo), Some(hi)) if lo.is_finite() && hi.is_finite() => 0.5 * (lo + hi),
                    (Some(lo), Some(hi)) if lo.is_finite() && !hi.is_finite() => lo,
                    (Some(lo), Some(hi)) if !lo.is_finite() && hi.is_finite() => hi,
                    _ => bundle.samples[i].mic_log2_cont.unwrap_or(mic.log2 as f64),
                }
            } else {
                mic.log2 as f64
            };
            let p_step = pred.round() as i32;
            let v_step = v.round() as i32;

            // Censoring-aware squared error matching `gbt::Objective::Censored`
            // and Essential Agreement matching `eval::evaluate_mic`.
            match mic.censor {
                Censor::Exact => {
                    n_exact += 1;
                    let d = pred - v;
                    let sq = d * d;
                    sq_all.push(sq);
                    sq_exact.push(sq);
                    if (pred - v).abs() <= 1.0 + 1e-9 || (p_step - v_step).abs() <= 1 {
                        ea_exact_ok += 1;
                    }
                }
                Censor::AtMost => {
                    n_at_most += 1;
                    let d = (pred - v).max(0.0);
                    let sq = d * d;
                    sq_all.push(sq);
                    sq_at_most.push(sq);
                    if pred <= v + 1.0 + 1e-9 || p_step <= v_step + 1 {
                        ea_at_most_ok += 1;
                    }
                }
                Censor::Above => {
                    n_above += 1;
                    let bound = if output.use_normal_cdf { v } else { v + 1.0 };
                    let d = (bound - pred).max(0.0);
                    let sq = d * d;
                    sq_all.push(sq);
                    sq_above.push(sq);
                    if pred >= v - 1.0 - 1e-9 || p_step >= v_step {
                        ea_above_ok += 1;
                    }
                }
            }

            if let Some(sigma) = output.oof_sigma[i].filter(|s| s.is_finite() && *s > 0.0) {
                let nll = if output.use_normal_cdf
                    && let (Some(lo), Some(hi)) =
                        (bundle.samples[i].mic_lo, bundle.samples[i].mic_hi)
                {
                    -tobit_mic::interval_logprob_and_grad(lo, hi, pred, sigma).0
                } else {
                    aft_interval_nll(pred, mic.log2 as f64, mic.censor, sigma)
                };
                nll_all.push(nll);
                sigmas.push(sigma);
                match mic.censor {
                    Censor::Exact => nll_exact.push(nll),
                    Censor::AtMost => nll_at_most.push(nll),
                    Censor::Above => nll_above.push(nll),
                }
            } else {
                missing_sigma = true;
            }
        }
    }

    let n = sq_all.len();
    let metrics = (n > 0).then(|| {
        let ea_all_ok = ea_exact_ok + ea_at_most_ok + ea_above_ok;
        let has_full_nll = !missing_sigma && nll_all.len() == n;
        MicSummary {
            n,
            n_exact,
            n_at_most,
            n_above,
            rmse_censored: rmse_opt(&sq_all).expect("n > 0"),
            rmse_exact: rmse_opt(&sq_exact),
            rmse_right_censored: rmse_opt(&sq_above),
            rmse_left_censored: rmse_opt(&sq_at_most),
            ea_exact: (n_exact > 0).then(|| ea_exact_ok as f64 / n_exact as f64),
            ea_all: ea_all_ok as f64 / n as f64,
            ea_at_most: (n_at_most > 0).then(|| ea_at_most_ok as f64 / n_at_most as f64),
            ea_above: (n_above > 0).then(|| ea_above_ok as f64 / n_above as f64),
            interval_nll: has_full_nll.then(|| mean_opt(&nll_all)).flatten(),
            interval_nll_exact: has_full_nll.then(|| mean_opt(&nll_exact)).flatten(),
            interval_nll_at_most: has_full_nll.then(|| mean_opt(&nll_at_most)).flatten(),
            interval_nll_above: has_full_nll.then(|| mean_opt(&nll_above)).flatten(),
            mean_sigma: has_full_nll.then(|| mean_opt(&sigmas)).flatten(),
        }
    });

    MicArmReport {
        arm: output.arm_name.clone(),
        family: output.family.clone(),
        feature_block: output.feature_block.clone(),
        status: if metrics.is_some() {
            "ok".to_string()
        } else {
            "unavailable".to_string()
        },
        unavailable_reason: if metrics.is_none() {
            Some("no finite out-of-fold MIC predictions".to_string())
        } else {
            None
        },
        metrics,
        mean_complexity: mean_opt(&output.fold_complexity),
        fit_ms,
        fold_fit_ms: output.fold_fit_ms.clone(),
        fold_meta: output.fold_meta.clone(),
    }
}

/// Evaluates zero-retraining breakpoint portability across `shift_breakpoints_log2`,
/// comparing quantitative MIC models directly against frozen binary classifiers.
pub fn evaluate_breakpoint_shifts(
    bundle: &CohortBundle,
    plan: &FoldPlan,
    mic_outputs: &[MicArmOutput],
    binary_outputs: &[BinaryArmOutput],
    shift_breakpoints: &[f64],
) -> Vec<BreakpointShiftTable> {
    let tested_mic_indices: Vec<usize> = (0..bundle.samples.len())
        .filter(|&i| matches!(plan.roles[i], Role::Test(_)) && bundle.samples[i].mic.is_some())
        .collect();

    if tested_mic_indices.is_empty() || shift_breakpoints.is_empty() {
        return Vec::new();
    }

    let mut tables = Vec::with_capacity(shift_breakpoints.len());
    for &bp_log2 in shift_breakpoints {
        let mut eval_pairs: Vec<(usize, bool)> = Vec::new();
        let mut n_ambig = 0usize;
        for &i in &tested_mic_indices {
            match mic_truth_at_breakpoint(&bundle.samples[i], bp_log2) {
                Some(is_r) => eval_pairs.push((i, is_r)),
                None => n_ambig += 1,
            }
        }
        let n_evaluable = eval_pairs.len();
        let n_resistant = eval_pairs.iter().filter(|&&(_, r)| r).count();
        let n_susceptible = n_evaluable - n_resistant;
        let is_primary = bundle
            .manifest
            .breakpoint_log2
            .is_some_and(|p| (p - bp_log2).abs() < 1e-9);

        let mut models = Vec::new();

        // 1. Quantitative MIC arms (zero retraining: shift decision boundary to `bp_log2`).
        for arm in mic_outputs {
            if arm.unavailable_reason.is_some() {
                continue;
            }
            let mut truth = Vec::with_capacity(n_evaluable);
            let mut probs = Vec::with_capacity(n_evaluable);
            for &(i, is_r) in &eval_pairs {
                let Some(pred) = arm.oof_pred_log2[i].filter(|v| v.is_finite()) else {
                    continue;
                };
                let sigma = arm.oof_sigma[i]
                    .filter(|s| s.is_finite() && *s > 0.0)
                    .unwrap_or(1.0);
                let thr = bp_log2 + arm.cutoff_offset;
                let prob = if arm.use_normal_cdf {
                    tobit_mic::prob_ge(pred, sigma, thr)
                } else {
                    stable_sigmoid((pred - thr) / sigma)
                };
                truth.push(is_r);
                probs.push(prob);
            }
            if truth.is_empty() {
                continue;
            }
            let bm = binary_metrics(&truth, &probs, 0.5, true);
            let ll = binary_log_loss(&truth, &probs);
            models.push(BreakpointModelMetrics {
                arm: arm.arm_name.clone(),
                family: arm.family.clone(),
                model_type: "quantitative_mic".to_string(),
                feature_block: arm.feature_block.clone(),
                n: bm.n,
                n_resistant: bm.tp + bm.fn_,
                n_susceptible: bm.tn + bm.fp,
                ba: bm.balanced_accuracy,
                vme: bm.vme,
                me: bm.me,
                f1: bm.f1,
                auroc: bm.auroc,
                log_loss: ll,
                sensitivity: bm.sensitivity,
                specificity: bm.specificity,
                mcc: bm.mcc,
            });
        }

        // 2. Frozen binary arms (trained at original y_binary, scored unchanged at `bp_log2`).
        for arm in binary_outputs {
            if arm.unavailable_reason.is_some() || !arm.eval_at_shift_breakpoints {
                continue;
            }
            let mut truth = Vec::with_capacity(n_evaluable);
            let mut probs = Vec::with_capacity(n_evaluable);
            for &(i, is_r) in &eval_pairs {
                let Some(prob) = arm.oof_scores[i].filter(|v| v.is_finite()) else {
                    continue;
                };
                truth.push(is_r);
                probs.push(prob);
            }
            if truth.is_empty() {
                continue;
            }
            let bm = binary_metrics(&truth, &probs, 0.5, true);
            let ll = binary_log_loss(&truth, &probs);
            models.push(BreakpointModelMetrics {
                arm: arm.arm_name.clone(),
                family: arm.family.clone(),
                model_type: "frozen_binary".to_string(),
                feature_block: arm.feature_block.clone(),
                n: bm.n,
                n_resistant: bm.tp + bm.fn_,
                n_susceptible: bm.tn + bm.fp,
                ba: bm.balanced_accuracy,
                vme: bm.vme,
                me: bm.me,
                f1: bm.f1,
                auroc: bm.auroc,
                log_loss: ll,
                sensitivity: bm.sensitivity,
                specificity: bm.specificity,
                mcc: bm.mcc,
            });
        }

        tables.push(BreakpointShiftTable {
            breakpoint_log2: bp_log2,
            breakpoint_mg_l: 2.0_f64.powf(bp_log2),
            is_primary,
            n_evaluable,
            n_resistant,
            n_susceptible,
            n_ambiguous_censored: n_ambig,
            models,
        });
    }

    tables
}
