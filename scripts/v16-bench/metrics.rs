//! Shared metric engine for binary classification, quantitative MIC regression,
//! and zero-retraining breakpoint portability across shifted clinical cutoffs.

use crate::bundle::{
    CohortBundle, FoldPlan, Sample, breakpoint_threshold, mic_truth_at_breakpoint_with_rule,
};
use grm::curate::Censor;
use grm::learn::binary_metrics;
use grm::learn::eval::Role;
use grm::learn::gbt::aft_interval_nll;
use grm::learn::tobit_mic;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

/// Number of paired stratified-by-fold bootstrap replicates for 95% CIs.
pub const BOOTSTRAP_REPLICATES: usize = 1000;

/// Minimum distinct lineage clusters required before a cluster-bootstrap CI may
/// be declared statistically significant.
pub const MIN_VALID_BOOTSTRAP_CLUSTERS: usize = 10;

/// Standardized out-of-fold binary predictions returned by any arm (rev14 or v16).
#[derive(Clone, Debug)]
pub struct BinaryArmOutput {
    pub arm_name: String,
    pub family: String,
    pub feature_block: String,
    /// Supervision tier: `"binary_only"` or `"mic_assisted"`.
    pub supervision: String,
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
    /// Number of outer folds that failed with an explicit error (never silently swallowed).
    pub failed_folds: usize,
    /// Number of outer folds that fell back to an auxiliary component or simpler model.
    pub fallback_folds: usize,
    /// Optional fold-level diagnostics (selected markers, bundles, burden units, errors).
    pub fold_meta: Vec<serde_json::Value>,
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
            supervision: "binary_only".to_string(),
            ranked: true,
            eval_at_shift_breakpoints: false,
            oof_scores: vec![None; n_samples],
            fold_null: Vec::new(),
            fold_complexity: Vec::new(),
            fold_fit_ms: Vec::new(),
            failed_folds: 0,
            fallback_folds: 0,
            fold_meta: Vec::new(),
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
    /// Number of outer folds that failed or produced no finite validation NLL.
    pub failed_folds: usize,
    /// Number of outer folds that fell back to an auxiliary baseline (e.g., concept Tobit).
    pub fallback_folds: usize,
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
            failed_folds: 0,
            fallback_folds: 0,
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
    pub supervision: String,
    pub status: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unavailable_reason: Option<String>,
    pub metrics: Option<BinarySummary>,
    /// For iterative binary arms tracking convergence (e.g. `silencing_converged`
    /// or `converged` in `fold_meta`), `Some(true)` iff every outer fold converged
    /// and `Some(false)` if any fold failed to converge; `None` otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub all_folds_converged: Option<bool>,
    pub no_call_r: usize,
    pub no_call_s: usize,
    pub no_call_total: usize,
    pub failed_folds: usize,
    pub fallback_folds: usize,
    pub fold_ba: Vec<Option<f64>>,
    pub mean_complexity: Option<f64>,
    pub fit_ms: f64,
    pub fold_fit_ms: Vec<f64>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub fold_meta: Vec<serde_json::Value>,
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
    /// Censored RMSE scored against the rounded integer `mic.log2` grid
    /// (populated on non-dyadic plates alongside the plate-aligned continuous metrics).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rmse_censored_integer_grid: Option<f64>,
    /// Overall Essential Agreement scored against the rounded integer `mic.log2` grid
    /// (populated on non-dyadic plates alongside the plate-aligned continuous metrics).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ea_all_integer_grid: Option<f64>,
    pub interval_nll: Option<f64>,
    /// Likelihood family for `interval_nll`: `"gaussian_continuous"` vs `"logistic_integer"`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub interval_nll_family: Option<String>,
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
    /// For iterative EM arms (e.g. `v16_tobit_re`), `Some(true)` iff every outer
    /// fold converged and `Some(false)` if any fold failed to converge; `None`
    /// for arms without EM convergence tracking.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub all_folds_converged: Option<bool>,
    pub failed_folds: usize,
    pub fallback_folds: usize,
    pub mean_complexity: Option<f64>,
    pub fit_ms: f64,
    pub fold_fit_ms: Vec<f64>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub fold_meta: Vec<serde_json::Value>,
}

#[derive(Clone, Debug, Serialize)]
pub struct PairedDeltaReport {
    pub metric: String,
    pub v16_arm: String,
    pub rev14_arm: String,
    pub n_paired: usize,
    pub n_folds: usize,
    pub n_bootstrap: usize,
    /// Number of distinct lineage clusters resampled across evaluated folds
    /// (0 or 1 when isolate-level fallback occurred).
    pub n_clusters: usize,
    /// Bootstrap resampling unit: `"lineage_cluster"` when every evaluated fold
    /// uses lineage clusters and `n_clusters >= 10`, `"lineage_cluster_low_k"`
    /// when clustered with `< 10` distinct clusters, or `"isolate_unclustered"`
    /// when any evaluated fold fell back to isolate-level resampling.
    pub resampling_unit: String,
    /// `true` iff `resampling_unit == "lineage_cluster" && n_clusters >= 10`.
    pub cluster_inference_valid: bool,
    /// Whether the bootstrap CI re-selected winning arms inside each replicate to
    /// account for post-selection winner's curse.
    pub post_selection_adjusted: bool,
    pub v16_value: f64,
    pub rev14_value: f64,
    /// `v16_value - rev14_value` (positive favors v16 for `ba`; negative favors
    /// v16 for `rmse_censored`).
    pub delta: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    /// Unconditional interval check: `true` when `[ci95_low, ci95_high]` strictly
    /// excludes `0.0`, before gating on cluster validity.
    pub ci_excludes_zero_raw: bool,
    /// Gated significance indicator: `true` iff `cluster_inference_valid && ci_excludes_zero_raw`.
    /// Isolate-resampled and `< 10`-cluster intervals are never called significant.
    pub excludes_zero: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub v16_all_folds_converged: Option<bool>,
    pub fold_deltas: Vec<Option<f64>>,
}

#[allow(dead_code)]
pub type PairedBootstrapComparison = PairedDeltaReport;

#[derive(Clone, Debug, Default, Serialize)]
pub struct PairedComparisons {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub best_v16_binary_vs_best_rev14: Option<PairedDeltaReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub best_mic_assisted_binary_vs_rev14_mic_plus_binary: Option<PairedDeltaReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub best_mic_assisted_binary_vs_rev14_aft: Option<PairedDeltaReport>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub binary_vs_best_rev14: Vec<PairedDeltaReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub best_v16_mic_vs_best_rev14: Option<PairedDeltaReport>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub mic_vs_best_rev14: Vec<PairedDeltaReport>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub disqualified_non_converged_mic_arms: Vec<String>,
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

/// Aligns a quantitative MIC prediction from its latent model coordinate onto
/// the printed `log2(c)` well scale (`0 = 1 mg/L`).
///
/// - Centered-bin models (`[v - 0.5, v + 0.5]`, `cutoff_offset = 0.5`) already
///   predict on the printed well scale (`shift = 0.0`).
/// - Upper-edge broth-dilution models (`(v - 1.0, v]`, `cutoff_offset = 0.0`)
///   predict latent centers at `v - 0.5` and shift by `+0.5` onto the exact
///   same printed well coordinate `v`.
#[inline]
pub fn align_mic_pred_to_well(pred: f64, cutoff_offset: f64) -> f64 {
    pred + (0.5 - cutoff_offset)
}

/// Identical censoring-aware squared error and symmetric continuous Essential
/// Agreement (`±1.0` log2 dilution on `target_log2`) used for BOTH rev14 and v16
/// quantitative MIC models.
#[inline]
fn censored_mic_error_and_ea_at(
    censor: Censor,
    target_log2: f64,
    pred: f64,
    cutoff_offset: f64,
) -> (f64, bool) {
    let pred_aligned = align_mic_pred_to_well(pred, cutoff_offset);
    match censor {
        Censor::Exact => {
            let d = pred_aligned - target_log2;
            (d * d, d.abs() <= 1.0 + 1e-9)
        }
        Censor::AtMost => {
            let d = (pred_aligned - target_log2).max(0.0);
            (d * d, d <= 1.0 + 1e-9)
        }
        Censor::Above => {
            let bound = target_log2 + 1.0;
            let d = (bound - pred_aligned).max(0.0);
            (d * d, d <= 1.0 + 1e-9)
        }
    }
}

/// Identical censoring-aware squared error and symmetric continuous Essential
/// Agreement (`±1.0` log2 dilution on the printed well coordinate `v`) used for
/// BOTH rev14 and v16 quantitative MIC models.
#[inline]
fn censored_mic_error_and_ea(sample: &Sample, pred: f64, cutoff_offset: f64) -> (f64, bool) {
    let mic = sample.mic.expect("in mic_folds.test");
    let v = sample.mic_log2_cont.unwrap_or(f64::from(mic.log2));
    censored_mic_error_and_ea_at(mic.censor, v, pred, cutoff_offset)
}

fn all_folds_converged_from_meta(fold_meta: &[serde_json::Value]) -> Option<bool> {
    let mut seen = false;
    let mut all_ok = true;
    for m in fold_meta {
        for key in ["converged", "silencing_converged"] {
            if let Some(flag) = m.get(key).and_then(serde_json::Value::as_bool) {
                seen = true;
                if !flag {
                    all_ok = false;
                }
            }
        }
    }
    seen.then_some(all_ok)
}

/// Evaluates a `BinaryArmOutput` over all tested binary-labeled samples in `plan`.
pub fn evaluate_binary_arm(
    output: &BinaryArmOutput,
    bundle: &CohortBundle,
    plan: &FoldPlan,
) -> BinaryArmReport {
    let fit_ms: f64 = output.fold_fit_ms.iter().sum();
    let all_folds_converged = all_folds_converged_from_meta(&output.fold_meta);
    if output.failed_folds == 0
        && let Some(why) = &output.unavailable_reason
    {
        return BinaryArmReport {
            arm: output.arm_name.clone(),
            family: output.family.clone(),
            feature_block: output.feature_block.clone(),
            supervision: output.supervision.clone(),
            status: "unavailable".to_string(),
            unavailable_reason: Some(why.clone()),
            metrics: None,
            all_folds_converged,
            no_call_r: 0,
            no_call_s: 0,
            no_call_total: 0,
            failed_folds: 0,
            fallback_folds: output.fallback_folds,
            fold_ba: Vec::new(),
            mean_complexity: None,
            fit_ms,
            fold_fit_ms: output.fold_fit_ms.clone(),
            fold_meta: output.fold_meta.clone(),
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

    if output.failed_folds > 0 {
        let reason = output.unavailable_reason.clone().unwrap_or_else(|| {
            format!(
                "{}/{} outer fold(s) failed with an error",
                output.failed_folds,
                plan.binary_folds.len()
            )
        });
        return BinaryArmReport {
            arm: output.arm_name.clone(),
            family: output.family.clone(),
            feature_block: output.feature_block.clone(),
            supervision: output.supervision.clone(),
            status: "error".to_string(),
            unavailable_reason: Some(reason),
            metrics: None,
            all_folds_converged,
            no_call_r,
            no_call_s,
            no_call_total: no_call_r + no_call_s,
            failed_folds: output.failed_folds,
            fallback_folds: output.fallback_folds,
            fold_ba,
            mean_complexity: mean_opt(&output.fold_complexity),
            fit_ms,
            fold_fit_ms: output.fold_fit_ms.clone(),
            fold_meta: output.fold_meta.clone(),
        };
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

    let all_no_call = !truth.is_empty() && (no_call_r + no_call_s) >= truth.len();
    let all_fallback =
        !plan.binary_folds.is_empty() && output.fallback_folds >= plan.binary_folds.len();
    let status = if metrics.is_none() {
        "unavailable".to_string()
    } else if all_no_call {
        "no_call".to_string()
    } else if output.fallback_folds > 0 {
        if all_fallback {
            "fallback".to_string()
        } else {
            "partial_fallback".to_string()
        }
    } else if all_folds_converged == Some(false) {
        "unconverged".to_string()
    } else {
        "ok".to_string()
    };

    BinaryArmReport {
        arm: output.arm_name.clone(),
        family: output.family.clone(),
        feature_block: output.feature_block.clone(),
        supervision: output.supervision.clone(),
        status,
        unavailable_reason: if metrics.is_none() {
            Some("no finite out-of-fold binary predictions".to_string())
        } else {
            None
        },
        metrics,
        all_folds_converged,
        no_call_r,
        no_call_s,
        no_call_total: no_call_r + no_call_s,
        failed_folds: 0,
        fallback_folds: output.fallback_folds,
        fold_ba,
        mean_complexity: mean_opt(&output.fold_complexity),
        fit_ms,
        fold_fit_ms: output.fold_fit_ms.clone(),
        fold_meta: output.fold_meta.clone(),
    }
}

/// Evaluates a `MicArmOutput` over all tested MIC-labeled samples in `plan`.
pub fn evaluate_mic_arm(
    output: &MicArmOutput,
    bundle: &CohortBundle,
    plan: &FoldPlan,
) -> MicArmReport {
    let fit_ms: f64 = output.fold_fit_ms.iter().sum();
    let all_folds_converged = all_folds_converged_from_meta(&output.fold_meta);
    if output.failed_folds == 0
        && let Some(why) = &output.unavailable_reason
    {
        return MicArmReport {
            arm: output.arm_name.clone(),
            family: output.family.clone(),
            feature_block: output.feature_block.clone(),
            status: "unavailable".to_string(),
            unavailable_reason: Some(why.clone()),
            metrics: None,
            all_folds_converged,
            failed_folds: 0,
            fallback_folds: output.fallback_folds,
            mean_complexity: None,
            fit_ms,
            fold_fit_ms: output.fold_fit_ms.clone(),
            fold_meta: output.fold_meta.clone(),
        };
    }

    if output.failed_folds > 0 {
        let reason = output.unavailable_reason.clone().unwrap_or_else(|| {
            format!(
                "{}/{} outer fold(s) failed with an error",
                output.failed_folds,
                plan.mic_folds.len()
            )
        });
        return MicArmReport {
            arm: output.arm_name.clone(),
            family: output.family.clone(),
            feature_block: output.feature_block.clone(),
            status: "error".to_string(),
            unavailable_reason: Some(reason),
            metrics: None,
            all_folds_converged,
            failed_folds: output.failed_folds,
            fallback_folds: output.fallback_folds,
            mean_complexity: mean_opt(&output.fold_complexity),
            fit_ms,
            fold_fit_ms: output.fold_fit_ms.clone(),
            fold_meta: output.fold_meta.clone(),
        };
    }

    let mut sq_all = Vec::new();
    let mut sq_exact = Vec::new();
    let mut sq_above = Vec::new();
    let mut sq_at_most = Vec::new();
    let mut sq_int_all = Vec::new();

    let (mut n_exact, mut n_at_most, mut n_above) = (0usize, 0usize, 0usize);
    let (mut ea_exact_ok, mut ea_at_most_ok, mut ea_above_ok) = (0usize, 0usize, 0usize);
    let mut ea_int_ok = 0usize;
    let mut has_non_dyadic = false;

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
            let sample = &bundle.samples[i];
            let mic = sample.mic.expect("in mic_folds.test");
            let int_v = f64::from(mic.log2);
            let cont_v = sample.mic_log2_cont.unwrap_or(int_v);
            if (cont_v - int_v).abs() > 1e-4 {
                has_non_dyadic = true;
            }
            let (sq, ea_ok) =
                censored_mic_error_and_ea_at(mic.censor, cont_v, pred, output.cutoff_offset);
            sq_all.push(sq);

            let (sq_int, ea_int) =
                censored_mic_error_and_ea_at(mic.censor, int_v, pred, output.cutoff_offset);
            sq_int_all.push(sq_int);
            if ea_int {
                ea_int_ok += 1;
            }

            match mic.censor {
                Censor::Exact => {
                    n_exact += 1;
                    sq_exact.push(sq);
                    if ea_ok {
                        ea_exact_ok += 1;
                    }
                }
                Censor::AtMost => {
                    n_at_most += 1;
                    sq_at_most.push(sq);
                    if ea_ok {
                        ea_at_most_ok += 1;
                    }
                }
                Censor::Above => {
                    n_above += 1;
                    sq_above.push(sq);
                    if ea_ok {
                        ea_above_ok += 1;
                    }
                }
            }

            if let Some(sigma) = output.oof_sigma[i].filter(|s| s.is_finite() && *s > 0.0) {
                let nll = if output.use_normal_cdf
                    && let (Some(lo), Some(hi)) = (sample.mic_lo, sample.mic_hi)
                {
                    -tobit_mic::interval_logprob_and_grad(lo, hi, pred, sigma).0
                } else {
                    aft_interval_nll(pred, cont_v, mic.censor, sigma)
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
            rmse_censored_integer_grid: has_non_dyadic.then(|| rmse_opt(&sq_int_all)).flatten(),
            ea_all_integer_grid: has_non_dyadic.then(|| ea_int_ok as f64 / n as f64),
            interval_nll: has_full_nll.then(|| mean_opt(&nll_all)).flatten(),
            interval_nll_family: has_full_nll.then(|| {
                if output.use_normal_cdf {
                    "gaussian_continuous".to_string()
                } else {
                    "logistic_integer".to_string()
                }
            }),
            interval_nll_exact: has_full_nll.then(|| mean_opt(&nll_exact)).flatten(),
            interval_nll_at_most: has_full_nll.then(|| mean_opt(&nll_at_most)).flatten(),
            interval_nll_above: has_full_nll.then(|| mean_opt(&nll_above)).flatten(),
            mean_sigma: has_full_nll.then(|| mean_opt(&sigmas)).flatten(),
        }
    });

    let all_fallback = !plan.mic_folds.is_empty() && output.fallback_folds >= plan.mic_folds.len();
    let status = if metrics.is_none() {
        "unavailable".to_string()
    } else if output.fallback_folds > 0 {
        if all_fallback {
            "fallback".to_string()
        } else {
            "partial_fallback".to_string()
        }
    } else if all_folds_converged == Some(false) {
        "unconverged".to_string()
    } else {
        "ok".to_string()
    };

    MicArmReport {
        arm: output.arm_name.clone(),
        family: output.family.clone(),
        feature_block: output.feature_block.clone(),
        status,
        unavailable_reason: if metrics.is_none() {
            Some("no finite out-of-fold MIC predictions".to_string())
        } else {
            None
        },
        metrics,
        all_folds_converged,
        failed_folds: 0,
        fallback_folds: output.fallback_folds,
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
            match mic_truth_at_breakpoint_with_rule(
                &bundle.samples[i],
                bp_log2,
                bundle.breakpoint_inclusive,
            ) {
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
            if arm.unavailable_reason.is_some() || arm.failed_folds > 0 {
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
                let thr =
                    breakpoint_threshold(bp_log2, arm.cutoff_offset, bundle.breakpoint_inclusive);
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
            if arm.unavailable_reason.is_some()
                || arm.failed_folds > 0
                || !arm.eval_at_shift_breakpoints
            {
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

fn quantile_sorted(sorted: &[f64], p: f64) -> f64 {
    debug_assert!(!sorted.is_empty());
    if sorted.len() == 1 {
        return sorted[0];
    }
    let pos = p.clamp(0.0, 1.0) * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let frac = pos - lo as f64;
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

#[inline]
fn balanced_accuracy_from_counts(tp: usize, fp: usize, tn: usize, fn_: usize) -> f64 {
    let sens = if tp + fn_ == 0 {
        0.0
    } else {
        tp as f64 / (tp + fn_) as f64
    };
    let spec = if tn + fp == 0 {
        0.0
    } else {
        tn as f64 / (tn + fp) as f64
    };
    0.5 * (sens + spec)
}

#[derive(Clone, Copy, Default)]
struct ConfCounts {
    tp: usize,
    fp: usize,
    tn: usize,
    fn_: usize,
}

impl ConfCounts {
    #[inline]
    fn record(&mut self, y: bool, pred: bool) {
        match (y, pred) {
            (true, true) => self.tp += 1,
            (false, true) => self.fp += 1,
            (false, false) => self.tn += 1,
            (true, false) => self.fn_ += 1,
        }
    }

    #[inline]
    fn merge(&mut self, other: Self) {
        self.tp += other.tp;
        self.fp += other.fp;
        self.tn += other.tn;
        self.fn_ += other.fn_;
    }

    #[inline]
    fn ba(self) -> f64 {
        balanced_accuracy_from_counts(self.tp, self.fp, self.tn, self.fn_)
    }
}

#[derive(Clone, Copy, Default)]
struct SqErrAccum {
    sum_sq: f64,
    n: usize,
}

impl SqErrAccum {
    #[inline]
    fn record(&mut self, sq: f64) {
        self.sum_sq += sq;
        self.n += 1;
    }

    #[inline]
    fn merge(&mut self, other: Self) {
        self.sum_sq += other.sum_sq;
        self.n += other.n;
    }

    #[inline]
    fn rmse(self) -> f64 {
        if self.n == 0 {
            0.0
        } else {
            (self.sum_sq / self.n as f64).sqrt()
        }
    }
}

struct FoldResamplePlan {
    units: Vec<Vec<usize>>,
    is_cluster: bool,
}

/// Groups a fold's evaluated sample indices into lineage clusters whenever the fold
/// contains at least 2 distinct `lineage_id`s, falling back to isolate-level units
/// only when no lineage grouping exists in the fold.
fn build_fold_resample_plan(indices: &[usize], lineage_ids: &[u32]) -> FoldResamplePlan {
    let mut by_lin: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for &i in indices {
        by_lin.entry(lineage_ids[i]).or_default().push(i);
    }
    if by_lin.len() >= 2 {
        FoldResamplePlan {
            units: by_lin.into_values().collect(),
            is_cluster: true,
        }
    } else {
        FoldResamplePlan {
            units: indices.iter().map(|&i| vec![i]).collect(),
            is_cluster: false,
        }
    }
}

/// Classifies bootstrap clustering validity across all non-empty evaluated folds:
/// - `"lineage_cluster"` when every evaluated fold used lineage clusters AND at least
///   `MIN_VALID_BOOTSTRAP_CLUSTERS` (10) distinct lineages were resampled.
/// - `"lineage_cluster_low_k"` when every evaluated fold used lineage clusters but
///   fewer than 10 distinct lineages were present across evaluated samples.
/// - `"isolate_unclustered"` when any evaluated fold fell back to isolate resampling.
fn classify_bootstrap_clustering(
    all_folds_clustered: bool,
    distinct_lineages: usize,
) -> (&'static str, usize, bool) {
    if !all_folds_clustered {
        let n_clusters = if distinct_lineages <= 1 {
            distinct_lineages
        } else {
            0
        };
        ("isolate_unclustered", n_clusters, false)
    } else if distinct_lineages >= MIN_VALID_BOOTSTRAP_CLUSTERS {
        ("lineage_cluster", distinct_lineages, true)
    } else {
        ("lineage_cluster_low_k", distinct_lineages, false)
    }
}

/// Computes a deterministic paired stratified-by-fold bootstrap 95% CI for
/// `ΔBA = BA(v16) - BA(rev14)` over all tested isolates scored by both arms,
/// resampling by `lineage_id` cluster within each fold whenever >= 2 distinct
/// lineages are present (falling back to isolate-level otherwise).
pub fn paired_binary_ba_bootstrap(
    v16: &BinaryArmOutput,
    rev14: &BinaryArmOutput,
    bundle: &CohortBundle,
    plan: &FoldPlan,
    seed: u64,
) -> Option<PairedDeltaReport> {
    let mut fold_units: Vec<Vec<(ConfCounts, ConfCounts)>> =
        Vec::with_capacity(plan.binary_folds.len());
    let mut fold_deltas: Vec<Option<f64>> = Vec::with_capacity(plan.binary_folds.len());
    let mut tot_v = ConfCounts::default();
    let mut tot_r = ConfCounts::default();
    let mut n_paired = 0usize;
    let mut all_folds_clustered = true;
    let mut distinct_lineages: BTreeSet<u32> = BTreeSet::new();

    for fold in &plan.binary_folds {
        let mut f_indices = Vec::new();
        let mut fv = ConfCounts::default();
        let mut fr = ConfCounts::default();
        for i in fold.test.iter_ones() {
            let (Some(sv), Some(sr)) = (
                v16.oof_scores[i].filter(|s| s.is_finite()),
                rev14.oof_scores[i].filter(|s| s.is_finite()),
            ) else {
                continue;
            };
            let y = bundle.samples[i].y_binary.expect("in binary_folds.test");
            let pv = sv >= 0.5;
            let pr = sr >= 0.5;
            tot_v.record(y, pv);
            fv.record(y, pv);
            tot_r.record(y, pr);
            fr.record(y, pr);
            f_indices.push(i);
            n_paired += 1;
        }
        fold_deltas.push((!f_indices.is_empty()).then(|| fv.ba() - fr.ba()));
        if !f_indices.is_empty() {
            for &i in &f_indices {
                distinct_lineages.insert(bundle.lineage_ids[i]);
            }
            let rplan = build_fold_resample_plan(&f_indices, &bundle.lineage_ids);
            if !rplan.is_cluster {
                all_folds_clustered = false;
            }
            let units: Vec<(ConfCounts, ConfCounts)> = rplan
                .units
                .iter()
                .map(|unit| {
                    let mut uv = ConfCounts::default();
                    let mut ur = ConfCounts::default();
                    for &i in unit {
                        let y = bundle.samples[i].y_binary.expect("in binary_folds.test");
                        let pv = v16.oof_scores[i].expect("checked") >= 0.5;
                        let pr = rev14.oof_scores[i].expect("checked") >= 0.5;
                        uv.record(y, pv);
                        ur.record(y, pr);
                    }
                    (uv, ur)
                })
                .collect();
            fold_units.push(units);
        }
    }

    if n_paired == 0 {
        return None;
    }

    let v16_ba = tot_v.ba();
    let rev14_ba = tot_r.ba();
    let delta = v16_ba - rev14_ba;

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut boot_deltas = Vec::with_capacity(BOOTSTRAP_REPLICATES);
    for _ in 0..BOOTSTRAP_REPLICATES {
        let mut bv = ConfCounts::default();
        let mut br = ConfCounts::default();
        for units in &fold_units {
            let m = units.len();
            for _ in 0..m {
                let (uv, ur) = units[rng.random_range(0..m)];
                bv.merge(uv);
                br.merge(ur);
            }
        }
        boot_deltas.push(bv.ba() - br.ba());
    }
    boot_deltas.sort_by(f64::total_cmp);
    let ci95_low = quantile_sorted(&boot_deltas, 0.025);
    let ci95_high = quantile_sorted(&boot_deltas, 0.975);
    let (resampling_unit, n_clusters, cluster_inference_valid) =
        classify_bootstrap_clustering(all_folds_clustered, distinct_lineages.len());
    let ci_excludes_zero_raw = ci95_low > 0.0 || ci95_high < 0.0;
    let excludes_zero = cluster_inference_valid && ci_excludes_zero_raw;

    Some(PairedDeltaReport {
        metric: "ba".to_string(),
        v16_arm: v16.arm_name.clone(),
        rev14_arm: rev14.arm_name.clone(),
        n_paired,
        n_folds: fold_units.len(),
        n_bootstrap: BOOTSTRAP_REPLICATES,
        n_clusters,
        resampling_unit: resampling_unit.to_string(),
        cluster_inference_valid,
        post_selection_adjusted: false,
        v16_value: v16_ba,
        rev14_value: rev14_ba,
        delta,
        ci95_low,
        ci95_high,
        ci_excludes_zero_raw,
        excludes_zero,
        v16_all_folds_converged: None,
        fold_deltas,
    })
}

/// Post-selection adjusted lineage-cluster bootstrap for `max_v16(BA) - max_rev14(BA)`,
/// applying identical cluster draws across all eligible candidate arms and re-selecting
/// the winning v16 and rev14 arm inside every bootstrap replicate.
fn post_selection_binary_ba_bootstrap(
    v16_cands: &[&BinaryArmOutput],
    best_v16_pos: usize,
    rev14_cands: &[&BinaryArmOutput],
    best_rev14_pos: usize,
    bundle: &CohortBundle,
    plan: &FoldPlan,
    seed: u64,
) -> Option<PairedDeltaReport> {
    let best_v = v16_cands[best_v16_pos];
    let best_r = rev14_cands[best_rev14_pos];

    struct MultiBinUnit {
        v: Vec<ConfCounts>,
        r: Vec<ConfCounts>,
    }

    let mut fold_units: Vec<Vec<MultiBinUnit>> = Vec::with_capacity(plan.binary_folds.len());
    let mut fold_deltas: Vec<Option<f64>> = Vec::with_capacity(plan.binary_folds.len());
    let mut tot_v = ConfCounts::default();
    let mut tot_r = ConfCounts::default();
    let mut n_paired = 0usize;
    let mut all_folds_clustered = true;
    let mut distinct_lineages: BTreeSet<u32> = BTreeSet::new();

    for fold in &plan.binary_folds {
        let mut f_indices = Vec::new();
        let mut fv = ConfCounts::default();
        let mut fr = ConfCounts::default();
        for i in fold.test.iter_ones() {
            let (Some(sv), Some(sr)) = (
                best_v.oof_scores[i].filter(|s| s.is_finite()),
                best_r.oof_scores[i].filter(|s| s.is_finite()),
            ) else {
                continue;
            };
            let y = bundle.samples[i].y_binary.expect("in binary_folds.test");
            let pv = sv >= 0.5;
            let pr = sr >= 0.5;
            tot_v.record(y, pv);
            fv.record(y, pv);
            tot_r.record(y, pr);
            fr.record(y, pr);
            f_indices.push(i);
            n_paired += 1;
        }
        fold_deltas.push((!f_indices.is_empty()).then(|| fv.ba() - fr.ba()));
        if !f_indices.is_empty() {
            for &i in &f_indices {
                distinct_lineages.insert(bundle.lineage_ids[i]);
            }
            let rplan = build_fold_resample_plan(&f_indices, &bundle.lineage_ids);
            if !rplan.is_cluster {
                all_folds_clustered = false;
            }
            let units: Vec<MultiBinUnit> = rplan
                .units
                .iter()
                .map(|unit| {
                    let mut v_counts = vec![ConfCounts::default(); v16_cands.len()];
                    let mut r_counts = vec![ConfCounts::default(); rev14_cands.len()];
                    for &i in unit {
                        let y = bundle.samples[i].y_binary.expect("in binary_folds.test");
                        for (a, arm) in v16_cands.iter().enumerate() {
                            if let Some(s) = arm.oof_scores[i].filter(|v| v.is_finite()) {
                                v_counts[a].record(y, s >= 0.5);
                            }
                        }
                        for (a, arm) in rev14_cands.iter().enumerate() {
                            if let Some(s) = arm.oof_scores[i].filter(|v| v.is_finite()) {
                                r_counts[a].record(y, s >= 0.5);
                            }
                        }
                    }
                    MultiBinUnit {
                        v: v_counts,
                        r: r_counts,
                    }
                })
                .collect();
            fold_units.push(units);
        }
    }

    if n_paired == 0 {
        return None;
    }

    let v16_ba = tot_v.ba();
    let rev14_ba = tot_r.ba();
    let delta = v16_ba - rev14_ba;

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut boot_deltas = Vec::with_capacity(BOOTSTRAP_REPLICATES);
    let mut v_acc = vec![ConfCounts::default(); v16_cands.len()];
    let mut r_acc = vec![ConfCounts::default(); rev14_cands.len()];

    for _ in 0..BOOTSTRAP_REPLICATES {
        v_acc.fill(ConfCounts::default());
        r_acc.fill(ConfCounts::default());
        for units in &fold_units {
            let m = units.len();
            for _ in 0..m {
                let unit = &units[rng.random_range(0..m)];
                for (dst, &src) in v_acc.iter_mut().zip(&unit.v) {
                    dst.merge(src);
                }
                for (dst, &src) in r_acc.iter_mut().zip(&unit.r) {
                    dst.merge(src);
                }
            }
        }
        let max_v = v_acc
            .iter()
            .map(|c| c.ba())
            .fold(f64::NEG_INFINITY, f64::max);
        let max_r = r_acc
            .iter()
            .map(|c| c.ba())
            .fold(f64::NEG_INFINITY, f64::max);
        boot_deltas.push(max_v - max_r);
    }
    boot_deltas.sort_by(f64::total_cmp);
    let ci95_low = quantile_sorted(&boot_deltas, 0.025);
    let ci95_high = quantile_sorted(&boot_deltas, 0.975);
    let (resampling_unit, n_clusters, cluster_inference_valid) =
        classify_bootstrap_clustering(all_folds_clustered, distinct_lineages.len());
    let ci_excludes_zero_raw = ci95_low > 0.0 || ci95_high < 0.0;
    let excludes_zero = cluster_inference_valid && ci_excludes_zero_raw;

    Some(PairedDeltaReport {
        metric: "ba".to_string(),
        v16_arm: best_v.arm_name.clone(),
        rev14_arm: best_r.arm_name.clone(),
        n_paired,
        n_folds: fold_units.len(),
        n_bootstrap: BOOTSTRAP_REPLICATES,
        n_clusters,
        resampling_unit: resampling_unit.to_string(),
        cluster_inference_valid,
        post_selection_adjusted: true,
        v16_value: v16_ba,
        rev14_value: rev14_ba,
        delta,
        ci95_low,
        ci95_high,
        ci_excludes_zero_raw,
        excludes_zero,
        v16_all_folds_converged: None,
        fold_deltas,
    })
}

/// Computes a deterministic paired stratified-by-fold bootstrap 95% CI for
/// `ΔRMSE(c) = RMSE_c(v16) - RMSE_c(rev14)` over all tested MIC isolates
/// scored by both arms on the identical aligned well coordinate, resampling
/// by `lineage_id` cluster within each fold whenever >= 2 distinct lineages
/// are present (falling back to isolate-level otherwise).
pub fn paired_mic_rmse_bootstrap(
    v16: &MicArmOutput,
    rev14: &MicArmOutput,
    v16_all_folds_converged: Option<bool>,
    bundle: &CohortBundle,
    plan: &FoldPlan,
    seed: u64,
) -> Option<PairedDeltaReport> {
    let mut fold_units: Vec<Vec<(SqErrAccum, SqErrAccum)>> =
        Vec::with_capacity(plan.mic_folds.len());
    let mut fold_deltas: Vec<Option<f64>> = Vec::with_capacity(plan.mic_folds.len());
    let mut tot_v = SqErrAccum::default();
    let mut tot_r = SqErrAccum::default();
    let mut all_folds_clustered = true;
    let mut distinct_lineages: BTreeSet<u32> = BTreeSet::new();

    for fold in &plan.mic_folds {
        let mut f_indices = Vec::new();
        let mut fv = SqErrAccum::default();
        let mut fr = SqErrAccum::default();
        for i in fold.test.iter_ones() {
            let (Some(pv), Some(pr)) = (
                v16.oof_pred_log2[i].filter(|p| p.is_finite()),
                rev14.oof_pred_log2[i].filter(|p| p.is_finite()),
            ) else {
                continue;
            };
            let sample = &bundle.samples[i];
            let sq_v = censored_mic_error_and_ea(sample, pv, v16.cutoff_offset).0;
            let sq_r = censored_mic_error_and_ea(sample, pr, rev14.cutoff_offset).0;
            fv.record(sq_v);
            fr.record(sq_r);
            tot_v.record(sq_v);
            tot_r.record(sq_r);
            f_indices.push(i);
        }
        fold_deltas.push((!f_indices.is_empty()).then(|| fv.rmse() - fr.rmse()));
        if !f_indices.is_empty() {
            for &i in &f_indices {
                distinct_lineages.insert(bundle.lineage_ids[i]);
            }
            let rplan = build_fold_resample_plan(&f_indices, &bundle.lineage_ids);
            if !rplan.is_cluster {
                all_folds_clustered = false;
            }
            let units: Vec<(SqErrAccum, SqErrAccum)> = rplan
                .units
                .iter()
                .map(|unit| {
                    let mut uv = SqErrAccum::default();
                    let mut ur = SqErrAccum::default();
                    for &i in unit {
                        let sample = &bundle.samples[i];
                        let pv = v16.oof_pred_log2[i].expect("checked");
                        let pr = rev14.oof_pred_log2[i].expect("checked");
                        let sq_v = censored_mic_error_and_ea(sample, pv, v16.cutoff_offset).0;
                        let sq_r = censored_mic_error_and_ea(sample, pr, rev14.cutoff_offset).0;
                        uv.record(sq_v);
                        ur.record(sq_r);
                    }
                    (uv, ur)
                })
                .collect();
            fold_units.push(units);
        }
    }

    if tot_v.n == 0 {
        return None;
    }

    let v16_rmse = tot_v.rmse();
    let rev14_rmse = tot_r.rmse();
    let delta = v16_rmse - rev14_rmse;

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut boot_deltas = Vec::with_capacity(BOOTSTRAP_REPLICATES);
    for _ in 0..BOOTSTRAP_REPLICATES {
        let mut bv = SqErrAccum::default();
        let mut br = SqErrAccum::default();
        for units in &fold_units {
            let m = units.len();
            for _ in 0..m {
                let (uv, ur) = units[rng.random_range(0..m)];
                bv.merge(uv);
                br.merge(ur);
            }
        }
        boot_deltas.push(bv.rmse() - br.rmse());
    }
    boot_deltas.sort_by(f64::total_cmp);
    let ci95_low = quantile_sorted(&boot_deltas, 0.025);
    let ci95_high = quantile_sorted(&boot_deltas, 0.975);
    let (resampling_unit, n_clusters, cluster_inference_valid) =
        classify_bootstrap_clustering(all_folds_clustered, distinct_lineages.len());
    let ci_excludes_zero_raw = ci95_low > 0.0 || ci95_high < 0.0;
    let excludes_zero = cluster_inference_valid && ci_excludes_zero_raw;

    Some(PairedDeltaReport {
        metric: "rmse_censored".to_string(),
        v16_arm: v16.arm_name.clone(),
        rev14_arm: rev14.arm_name.clone(),
        n_paired: tot_v.n,
        n_folds: fold_units.len(),
        n_bootstrap: BOOTSTRAP_REPLICATES,
        n_clusters,
        resampling_unit: resampling_unit.to_string(),
        cluster_inference_valid,
        post_selection_adjusted: false,
        v16_value: v16_rmse,
        rev14_value: rev14_rmse,
        delta,
        ci95_low,
        ci95_high,
        ci_excludes_zero_raw,
        excludes_zero,
        v16_all_folds_converged,
        fold_deltas,
    })
}

/// Post-selection adjusted lineage-cluster bootstrap for `min_v16(RMSE_c) - min_rev14(RMSE_c)`,
/// applying identical cluster draws across all eligible candidate arms and re-selecting
/// the winning v16 and rev14 arm inside every bootstrap replicate.
fn post_selection_mic_rmse_bootstrap(
    v16_cands: &[&MicArmOutput],
    best_v16_pos: usize,
    rev14_cands: &[&MicArmOutput],
    best_rev14_pos: usize,
    bundle: &CohortBundle,
    plan: &FoldPlan,
    seed: u64,
) -> Option<PairedDeltaReport> {
    let best_v = v16_cands[best_v16_pos];
    let best_r = rev14_cands[best_rev14_pos];

    struct MultiMicUnit {
        v: Vec<SqErrAccum>,
        r: Vec<SqErrAccum>,
    }

    let mut fold_units: Vec<Vec<MultiMicUnit>> = Vec::with_capacity(plan.mic_folds.len());
    let mut fold_deltas: Vec<Option<f64>> = Vec::with_capacity(plan.mic_folds.len());
    let mut tot_v = SqErrAccum::default();
    let mut tot_r = SqErrAccum::default();
    let mut all_folds_clustered = true;
    let mut distinct_lineages: BTreeSet<u32> = BTreeSet::new();

    for fold in &plan.mic_folds {
        let mut f_indices = Vec::new();
        let mut fv = SqErrAccum::default();
        let mut fr = SqErrAccum::default();
        for i in fold.test.iter_ones() {
            let (Some(pv), Some(pr)) = (
                best_v.oof_pred_log2[i].filter(|p| p.is_finite()),
                best_r.oof_pred_log2[i].filter(|p| p.is_finite()),
            ) else {
                continue;
            };
            let sample = &bundle.samples[i];
            let sq_v = censored_mic_error_and_ea(sample, pv, best_v.cutoff_offset).0;
            let sq_r = censored_mic_error_and_ea(sample, pr, best_r.cutoff_offset).0;
            fv.record(sq_v);
            fr.record(sq_r);
            tot_v.record(sq_v);
            tot_r.record(sq_r);
            f_indices.push(i);
        }
        fold_deltas.push((!f_indices.is_empty()).then(|| fv.rmse() - fr.rmse()));
        if !f_indices.is_empty() {
            for &i in &f_indices {
                distinct_lineages.insert(bundle.lineage_ids[i]);
            }
            let rplan = build_fold_resample_plan(&f_indices, &bundle.lineage_ids);
            if !rplan.is_cluster {
                all_folds_clustered = false;
            }
            let units: Vec<MultiMicUnit> = rplan
                .units
                .iter()
                .map(|unit| {
                    let mut v_errs = vec![SqErrAccum::default(); v16_cands.len()];
                    let mut r_errs = vec![SqErrAccum::default(); rev14_cands.len()];
                    for &i in unit {
                        let sample = &bundle.samples[i];
                        for (a, arm) in v16_cands.iter().enumerate() {
                            if let Some(p) = arm.oof_pred_log2[i].filter(|v| v.is_finite()) {
                                let sq = censored_mic_error_and_ea(sample, p, arm.cutoff_offset).0;
                                v_errs[a].record(sq);
                            }
                        }
                        for (a, arm) in rev14_cands.iter().enumerate() {
                            if let Some(p) = arm.oof_pred_log2[i].filter(|v| v.is_finite()) {
                                let sq = censored_mic_error_and_ea(sample, p, arm.cutoff_offset).0;
                                r_errs[a].record(sq);
                            }
                        }
                    }
                    MultiMicUnit {
                        v: v_errs,
                        r: r_errs,
                    }
                })
                .collect();
            fold_units.push(units);
        }
    }

    if tot_v.n == 0 {
        return None;
    }

    let v16_rmse = tot_v.rmse();
    let rev14_rmse = tot_r.rmse();
    let delta = v16_rmse - rev14_rmse;

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut boot_deltas = Vec::with_capacity(BOOTSTRAP_REPLICATES);
    let mut v_acc = vec![SqErrAccum::default(); v16_cands.len()];
    let mut r_acc = vec![SqErrAccum::default(); rev14_cands.len()];

    for _ in 0..BOOTSTRAP_REPLICATES {
        v_acc.fill(SqErrAccum::default());
        r_acc.fill(SqErrAccum::default());
        for units in &fold_units {
            let m = units.len();
            for _ in 0..m {
                let unit = &units[rng.random_range(0..m)];
                for (dst, &src) in v_acc.iter_mut().zip(&unit.v) {
                    dst.merge(src);
                }
                for (dst, &src) in r_acc.iter_mut().zip(&unit.r) {
                    dst.merge(src);
                }
            }
        }
        let min_v = v_acc
            .iter()
            .filter(|a| a.n > 0)
            .map(|a| a.rmse())
            .fold(f64::INFINITY, f64::min);
        let min_r = r_acc
            .iter()
            .filter(|a| a.n > 0)
            .map(|a| a.rmse())
            .fold(f64::INFINITY, f64::min);
        boot_deltas.push(min_v - min_r);
    }
    boot_deltas.sort_by(f64::total_cmp);
    let ci95_low = quantile_sorted(&boot_deltas, 0.025);
    let ci95_high = quantile_sorted(&boot_deltas, 0.975);
    let (resampling_unit, n_clusters, cluster_inference_valid) =
        classify_bootstrap_clustering(all_folds_clustered, distinct_lineages.len());
    let ci_excludes_zero_raw = ci95_low > 0.0 || ci95_high < 0.0;
    let excludes_zero = cluster_inference_valid && ci_excludes_zero_raw;

    Some(PairedDeltaReport {
        metric: "rmse_censored".to_string(),
        v16_arm: best_v.arm_name.clone(),
        rev14_arm: best_r.arm_name.clone(),
        n_paired: tot_v.n,
        n_folds: fold_units.len(),
        n_bootstrap: BOOTSTRAP_REPLICATES,
        n_clusters,
        resampling_unit: resampling_unit.to_string(),
        cluster_inference_valid,
        post_selection_adjusted: true,
        v16_value: v16_rmse,
        rev14_value: rev14_rmse,
        delta,
        ci95_low,
        ci95_high,
        ci_excludes_zero_raw,
        excludes_zero,
        v16_all_folds_converged: None,
        fold_deltas,
    })
}

/// Converts a rev14 AFT MIC arm (`rev14_mic_aft` / `rev14_mic_linear_aft`) into
/// primary-breakpoint resistance probabilities via the exact logistic CDF
/// `1 / (1 + exp(-(pred - thr) / sigma))` matching `evaluate_breakpoint_shifts`.
fn rev14_aft_breakpoint_binary_output(
    mic_arm: &MicArmOutput,
    bp_log2: f64,
    inclusive: bool,
) -> BinaryArmOutput {
    let thr = breakpoint_threshold(bp_log2, mic_arm.cutoff_offset, inclusive);
    let oof_scores: Vec<Option<f64>> = mic_arm
        .oof_pred_log2
        .iter()
        .zip(&mic_arm.oof_sigma)
        .map(|(pred_opt, sig_opt)| {
            let pred = (*pred_opt).filter(|p| p.is_finite())?;
            let sigma = (*sig_opt)
                .filter(|s| s.is_finite() && *s > 0.0)
                .unwrap_or(1.0);
            Some(stable_sigmoid((pred - thr) / sigma))
        })
        .collect();
    BinaryArmOutput {
        arm_name: mic_arm.arm_name.clone(),
        family: mic_arm.family.clone(),
        feature_block: mic_arm.feature_block.clone(),
        supervision: "mic_assisted".to_string(),
        ranked: true,
        eval_at_shift_breakpoints: false,
        oof_scores,
        fold_null: vec![false; mic_arm.fold_fit_ms.len()],
        fold_complexity: mic_arm.fold_complexity.clone(),
        fold_fit_ms: mic_arm.fold_fit_ms.clone(),
        failed_folds: mic_arm.failed_folds,
        fallback_folds: mic_arm.fallback_folds,
        fold_meta: Vec::new(),
        unavailable_reason: mic_arm.unavailable_reason.clone(),
    }
}

/// Builds an apples-to-apples `rev14_mic_plus_binary` composite baseline blending
/// a ranked `rev14` binary arm's OOF probabilities with a `rev14` AFT primary-breakpoint
/// probability via the exact same `0.5 * p_bin + 0.5 * p_mic` blend as `v16_unified_binary`.
fn rev14_mic_plus_binary_output(
    bin_arm: &BinaryArmOutput,
    aft_bin_arm: &BinaryArmOutput,
) -> BinaryArmOutput {
    let oof_scores: Vec<Option<f64>> = bin_arm
        .oof_scores
        .iter()
        .zip(&aft_bin_arm.oof_scores)
        .map(|(pb_opt, pm_opt)| {
            let pb = (*pb_opt).filter(|p| p.is_finite());
            let pm = (*pm_opt).filter(|p| p.is_finite());
            match (pb, pm) {
                (Some(a), Some(b)) => Some(0.5 * (a + b)),
                (Some(a), None) => Some(a),
                (None, Some(b)) => Some(b),
                (None, None) => None,
            }
        })
        .collect();
    let fold_fit_ms: Vec<f64> = bin_arm
        .fold_fit_ms
        .iter()
        .enumerate()
        .map(|(k, &ms)| ms + aft_bin_arm.fold_fit_ms.get(k).copied().unwrap_or(0.0))
        .collect();
    BinaryArmOutput {
        arm_name: format!(
            "rev14_mic_plus_binary({}+{})",
            bin_arm.arm_name, aft_bin_arm.arm_name
        ),
        family: "rev14".to_string(),
        feature_block: format!("{}+{}", bin_arm.feature_block, aft_bin_arm.feature_block),
        supervision: "mic_assisted".to_string(),
        ranked: true,
        eval_at_shift_breakpoints: false,
        oof_scores,
        fold_null: vec![false; bin_arm.fold_null.len()],
        fold_complexity: bin_arm.fold_complexity.clone(),
        fold_fit_ms,
        failed_folds: bin_arm.failed_folds.max(aft_bin_arm.failed_folds),
        fallback_folds: bin_arm.fallback_folds.max(aft_bin_arm.fallback_folds),
        fold_meta: Vec::new(),
        unavailable_reason: None,
    }
}

fn argmax_pos(vals: impl Iterator<Item = f64>) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (pos, v) in vals.enumerate() {
        if !v.is_finite() {
            continue;
        }
        if best.is_none_or(|(_, bv)| v > bv) {
            best = Some((pos, v));
        }
    }
    best.map(|(pos, _)| pos)
}

fn argmin_pos(vals: impl Iterator<Item = f64>) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (pos, v) in vals.enumerate() {
        if !v.is_finite() {
            continue;
        }
        if best.is_none_or(|(_, bv)| v < bv) {
            best = Some((pos, v));
        }
    }
    best.map(|(pos, _)| pos)
}

/// Computes paired v16 vs rev14 lineage-cluster bootstrap 95% CIs for `ΔBA`
/// (binary-only and MIC-assisted vs rev14 AFT separately) and `ΔRMSE(c)`.
///
/// Errored/fallback arms (`status != "ok"`) and non-converged EM MIC fits
/// (`all_folds_converged == Some(false)`) are strictly excluded from "Best v16"
/// headline selection, and headline comparisons adjust for post-selection
/// winner's curse by re-selecting winners inside each bootstrap replicate.
pub fn evaluate_paired_comparisons(
    bundle: &CohortBundle,
    plan: &FoldPlan,
    binary_outputs: &[BinaryArmOutput],
    binary_reports: &[BinaryArmReport],
    mic_outputs: &[MicArmOutput],
    mic_reports: &[MicArmReport],
    seed: u64,
) -> PairedComparisons {
    let mut out = PairedComparisons::default();

    // 1. Binary-only ΔBA comparisons (strictly `supervision == "binary_only"`).
    let rev14_bin_cands: Vec<(usize, f64)> = binary_reports
        .iter()
        .enumerate()
        .filter(|(_, r)| r.family == "rev14" && r.status == "ok" && r.supervision == "binary_only")
        .filter_map(|(i, r)| r.metrics.as_ref().map(|m| (i, m.ba)))
        .collect();

    let v16_bin_cands: Vec<(usize, f64)> = binary_reports
        .iter()
        .enumerate()
        .filter(|(_, r)| r.family == "v16" && r.status == "ok" && r.supervision == "binary_only")
        .filter_map(|(i, r)| r.metrics.as_ref().map(|m| (i, m.ba)))
        .collect();

    let best_rev14_bin_pos = argmax_pos(rev14_bin_cands.iter().map(|&(_, ba)| ba));
    let best_v16_bin_pos = argmax_pos(v16_bin_cands.iter().map(|&(_, ba)| ba));

    if let Some(r_pos) = best_rev14_bin_pos {
        let r_idx = rev14_bin_cands[r_pos].0;
        for &(v_idx, _) in &v16_bin_cands {
            let comp_seed = seed
                .wrapping_add(0xBA00_0001)
                .wrapping_add((v_idx as u64).wrapping_mul(1_000_003));
            if let Some(delta_rep) = paired_binary_ba_bootstrap(
                &binary_outputs[v_idx],
                &binary_outputs[r_idx],
                bundle,
                plan,
                comp_seed,
            ) {
                out.binary_vs_best_rev14.push(delta_rep);
            }
        }
        if let Some(v_pos) = best_v16_bin_pos {
            let v_refs: Vec<&BinaryArmOutput> = v16_bin_cands
                .iter()
                .map(|&(i, _)| &binary_outputs[i])
                .collect();
            let r_refs: Vec<&BinaryArmOutput> = rev14_bin_cands
                .iter()
                .map(|&(i, _)| &binary_outputs[i])
                .collect();
            out.best_v16_binary_vs_best_rev14 = post_selection_binary_ba_bootstrap(
                &v_refs,
                v_pos,
                &r_refs,
                r_pos,
                bundle,
                plan,
                seed.wrapping_add(0xBA00_F001),
            );
        }
    }

    // 2. MIC-assisted binary ΔBA comparison (`v16_unified_binary` vs apples-to-apples
    // `rev14_mic_plus_binary` S/R+MIC blend AND MIC-only `rev14_mic_aft` / `rev14_mic_linear_aft`).
    // Exclude any arm with fallback folds or a null S/R half from headline selection.
    let has_null_sr_half = |r: &BinaryArmReport| -> bool {
        r.fold_meta
            .iter()
            .any(|fm| fm.get("sr_half_null").and_then(serde_json::Value::as_bool) == Some(true))
    };
    let v16_ma_cands: Vec<(usize, f64)> = binary_reports
        .iter()
        .enumerate()
        .filter(|(_, r)| {
            r.family == "v16"
                && r.status == "ok"
                && r.fallback_folds == 0
                && !has_null_sr_half(r)
                && r.supervision == "mic_assisted"
        })
        .filter_map(|(i, r)| r.metrics.as_ref().map(|m| (i, m.ba)))
        .collect();

    if let Some(bp) = bundle.manifest.breakpoint_log2
        && !v16_ma_cands.is_empty()
    {
        let mut rev14_aft_bin_outputs: Vec<BinaryArmOutput> = Vec::new();
        let mut rev14_aft_bas: Vec<f64> = Vec::new();
        for (i, rep) in mic_reports.iter().enumerate() {
            if rep.family != "rev14"
                || rep.status != "ok"
                || !matches!(rep.arm.as_str(), "rev14_mic_aft" | "rev14_mic_linear_aft")
            {
                continue;
            }
            let bin_out = rev14_aft_breakpoint_binary_output(
                &mic_outputs[i],
                bp,
                bundle.breakpoint_inclusive,
            );
            let bin_rep = evaluate_binary_arm(&bin_out, bundle, plan);
            if bin_rep.status == "ok"
                && let Some(m) = bin_rep.metrics
            {
                rev14_aft_bin_outputs.push(bin_out);
                rev14_aft_bas.push(m.ba);
            }
        }
        let best_v16_ma_pos = argmax_pos(v16_ma_cands.iter().map(|&(_, ba)| ba));
        let best_rev14_aft_pos = argmax_pos(rev14_aft_bas.iter().copied());
        let v_refs: Vec<&BinaryArmOutput> = v16_ma_cands
            .iter()
            .map(|&(i, _)| &binary_outputs[i])
            .collect();

        if let (Some(v_pos), Some(r_pos)) = (best_v16_ma_pos, best_rev14_aft_pos) {
            let r_refs: Vec<&BinaryArmOutput> = rev14_aft_bin_outputs.iter().collect();
            out.best_mic_assisted_binary_vs_rev14_aft = post_selection_binary_ba_bootstrap(
                &v_refs,
                v_pos,
                &r_refs,
                r_pos,
                bundle,
                plan,
                seed.wrapping_add(0xBA00_F002),
            );
        }

        // Apples-to-apples S/R+MIC baseline: blend the best ranked `rev14` binary_only arm
        // with each `rev14` AFT primary-breakpoint probability via `0.5 * p_bin + 0.5 * p_mic`.
        let rev14_ranked_bin_cands: Vec<(usize, f64)> = binary_reports
            .iter()
            .enumerate()
            .filter(|(i, r)| {
                r.family == "rev14"
                    && r.status == "ok"
                    && r.supervision == "binary_only"
                    && binary_outputs[*i].ranked
            })
            .filter_map(|(i, r)| r.metrics.as_ref().map(|m| (i, m.ba)))
            .collect();
        if let Some(rb_pos) = argmax_pos(rev14_ranked_bin_cands.iter().map(|&(_, ba)| ba)) {
            let best_ranked_bin = &binary_outputs[rev14_ranked_bin_cands[rb_pos].0];
            let mut rev14_mpb_outputs: Vec<BinaryArmOutput> = Vec::new();
            let mut rev14_mpb_bas: Vec<f64> = Vec::new();
            for aft_bin in &rev14_aft_bin_outputs {
                let mpb_out = rev14_mic_plus_binary_output(best_ranked_bin, aft_bin);
                let mpb_rep = evaluate_binary_arm(&mpb_out, bundle, plan);
                if mpb_rep.status == "ok"
                    && let Some(m) = mpb_rep.metrics
                {
                    rev14_mpb_outputs.push(mpb_out);
                    rev14_mpb_bas.push(m.ba);
                }
            }
            let best_mpb_pos = argmax_pos(rev14_mpb_bas.iter().copied());
            if let (Some(v_pos), Some(mpb_pos)) = (best_v16_ma_pos, best_mpb_pos) {
                let mpb_refs: Vec<&BinaryArmOutput> = rev14_mpb_outputs.iter().collect();
                out.best_mic_assisted_binary_vs_rev14_mic_plus_binary =
                    post_selection_binary_ba_bootstrap(
                        &v_refs,
                        v_pos,
                        &mpb_refs,
                        mpb_pos,
                        bundle,
                        plan,
                        seed.wrapping_add(0xBA00_F003),
                    );
            }
        }
    }

    // 3. Quantitative MIC ΔRMSE(c) comparisons (converged `status == "ok"` v16 vs best rev14).
    for rep in mic_reports {
        if rep.family == "v16"
            && matches!(rep.status.as_str(), "ok" | "unconverged")
            && rep.all_folds_converged == Some(false)
        {
            out.disqualified_non_converged_mic_arms
                .push(rep.arm.clone());
        }
    }

    let rev14_mic_cands: Vec<(usize, f64)> = mic_reports
        .iter()
        .enumerate()
        .filter(|(_, r)| r.family == "rev14" && r.status == "ok")
        .filter_map(|(i, r)| {
            r.metrics
                .as_ref()
                .filter(|m| m.rmse_censored.is_finite())
                .map(|m| (i, m.rmse_censored))
        })
        .collect();

    // Strictly exclude non-converged EM fits (`all_folds_converged == Some(false)`) and
    // fallback/errored arms (`status != "ok"`) from Best v16.
    let v16_mic_cands: Vec<(usize, f64)> = mic_reports
        .iter()
        .enumerate()
        .filter(|(_, r)| {
            r.family == "v16" && r.status == "ok" && r.all_folds_converged != Some(false)
        })
        .filter_map(|(i, r)| {
            r.metrics
                .as_ref()
                .filter(|m| m.rmse_censored.is_finite())
                .map(|m| (i, m.rmse_censored))
        })
        .collect();

    let best_rev14_mic_pos = argmin_pos(rev14_mic_cands.iter().map(|&(_, rmse)| rmse));
    let best_v16_mic_pos = argmin_pos(v16_mic_cands.iter().map(|&(_, rmse)| rmse));

    if let Some(r_pos) = best_rev14_mic_pos {
        let r_idx = rev14_mic_cands[r_pos].0;
        for (v_idx, rep) in mic_reports.iter().enumerate() {
            if rep.family != "v16" || rep.status != "ok" || rep.metrics.is_none() {
                continue;
            }
            let comp_seed = seed
                .wrapping_add(0xC300_0001)
                .wrapping_add((v_idx as u64).wrapping_mul(1_000_033));
            if let Some(delta_rep) = paired_mic_rmse_bootstrap(
                &mic_outputs[v_idx],
                &mic_outputs[r_idx],
                rep.all_folds_converged,
                bundle,
                plan,
                comp_seed,
            ) {
                out.mic_vs_best_rev14.push(delta_rep);
            }
        }
        if let Some(v_pos) = best_v16_mic_pos {
            let v_refs: Vec<&MicArmOutput> = v16_mic_cands
                .iter()
                .map(|&(i, _)| &mic_outputs[i])
                .collect();
            let r_refs: Vec<&MicArmOutput> = rev14_mic_cands
                .iter()
                .map(|&(i, _)| &mic_outputs[i])
                .collect();
            let best_v_idx = v16_mic_cands[v_pos].0;
            out.best_v16_mic_vs_best_rev14 = post_selection_mic_rmse_bootstrap(
                &v_refs,
                v_pos,
                &r_refs,
                r_pos,
                bundle,
                plan,
                seed.wrapping_add(0xC300_F001),
            )
            .map(|mut rep| {
                rep.v16_all_folds_converged = mic_reports[best_v_idx].all_folds_converged;
                rep
            });
        }
    }

    out
}
