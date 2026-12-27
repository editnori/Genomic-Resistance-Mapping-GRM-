//! Experiment, off by default (`grm learn --exp-mic`): MIC models scored on a
//! fold plan the caller supplies, in place of the MIC regression's own folds
//! (docs/mic-plan.md).
//!
//! The released model's MIC regression (`eval::evaluate_mic`) draws its own
//! stratified folds over the genomes with an MIC, so a copy or a relative of
//! a test genome may train its fold. Here the folds come from a plan: the
//! lineage split `grm learn --seed` draws, or a fold file. Eight arms can be
//! fitted on it, and a median baseline is always computed:
//!
//! - `released`: `evaluate_mic`'s computation, fold for fold, on the plan's
//!   folds: candidates, holdout, screen and censored boosting as there. On
//!   the folds `evaluate_mic` draws it gives its predictions bit for bit.
//! - `ordered`: one logistic boosted fit per dilution threshold the training
//!   genomes hold, a censored value entering only the thresholds it decides,
//!   each probability put back on its training prior, made non-increasing by
//!   pool-adjacent-violators and read off at one half.
//! - `grouped-holdout`: control arm isolating split-before-screening and
//!   copy-connected grouped holdout (`fit_m` vs `val` split first on
//!   copy-connected lineage or study groups, then `training_candidates` and
//!   `screen_regression` strictly on `fit_m`), keeping `Objective::Censored`.
//! - `censored-screen`: same grouped holdout and split-before-screening,
//!   replacing `screen_regression` with `screen_mic_censored` (generalized
//!   Gehan-Wilcoxon interval-dominance screening on `fit_m`), keeping
//!   `Objective::Censored`.
//! - `aft`: same grouped holdout, split-before-screening, and
//!   `screen_mic_censored`, fitting `Objective::AftInterval` on rounded integer
//!   log2 dilution bins with `sigma` tuned in `{0.5, 1.0, 1.5}` on `val` by
//!   validation interval NLL.
//! - `aft-amr`: same grouped holdout, split-before-screening,
//!   `screen_mic_censored`, and `Objective::AftInterval` tuning as `aft`, on
//!   AMRFinderPlus program features (`--exp-mic-program-tables`).
//! - `linear-aft-amr`: additive L2-regularized Logistic-AFT linear model
//!   (`learn::mic_aft_linear`) on AMRFinderPlus program features, grid-tuning
//!   `(sigma, lambda)` strictly on grouped `val` by validation interval NLL.
//! - `amr-plus-k31-resid`: two-stage residual hybrid — frozen Stage-1
//!   `aft-amr` margin and `sigma` plus Stage-2 K31 residual GBT screened on
//!   `fit_m` by `gbt::screen_aft_residuals` and early-stopped from 0 trees via
//!   `gbt::fit_with_init_margin` (bit-for-bit identical to `aft-amr` when 0
//!   residual trees are kept). The screen reads `fit_m` alone, but against the
//!   Stage-1 margin whose `sigma` and tree count `val` picked, so `val` labels
//!   reach the K31 feature pick through Stage 1. No test genome reaches it.
//! - `median`: the lower median of the training genomes' exact MICs, the
//!   constant a model has to beat.
//!
//! Each fold also gets the breakpoint `infer_breakpoint` fits on its training
//! genomes. Every fit and every breakpoint reads only the fold's training
//! genomes with an MIC; a test genome is only scored. No arm is compared here
//! and nothing is written to a dataset report.

use super::eval::{EvalConfig, Role, draw_seed};
use super::gbt::{self, GbtParams, Objective};
use super::mic_aft_hetero;
use super::mic_aft_linear::{self, AFT_LINEAR_LAMBDAS};
use super::tobit_mic::{
    self, BREAKPOINT_SHIFTS, BreakpointShiftMetrics, CrossedReConfig, TOBIT_LAMBDAS,
};
use super::{
    CensoredScreenStats, fold_masks, holdout, screen, screen_mic_censored, screen_regression,
    training_candidates, training_folds, tuning_holdout,
};
use crate::bits::{BitMatrix, Bits};
use crate::curate::{Breakpoint, Call, Censor, Mic, infer_breakpoint};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

/// The `format` of every result `grm learn --exp-mic` writes.
pub const FORMAT: &str = "grm-mic-plan-result-v1";

/// The release's gate for an MIC model (`evaluate_mic`): at least this many
/// genomes with an MIC, and `MIN_EXACT` of them exact.
pub const MIN_MIC: usize = 100;
pub const MIN_EXACT: usize = 50;

/// Seed offset between the ordered model's thresholds: threshold j's
/// holdout and boosting draws are seeded `seed + fold + 1000 * (j + 1)`.
pub const THRESHOLD_SEED_STEP: u64 = 1000;

/// Candidate residual scale values tuned on the grouped validation holdout
/// for the `aft` arm, in ascending deterministic tie-break order.
pub const AFT_SIGMAS: [f64; 3] = [0.5, 1.0, 1.5];

/// Maximum number of screened fixed-effect features offered to `Arm::TobitRe`
/// so each fold's SPD Cholesky in Laplace-EM stays fast on large K31 cohorts.
pub const TOBIT_RE_MAX_FIXED: usize = 64;

/// Default maximum number of grouped inner-OOF folds used to calibrate exact-row
/// predictive scale `sigma` for Area 4B-v2 `oof-auglag-b1`.
pub const OOF_INNER_FOLDS: usize = 5;

/// Censored-violation weight in Wave 12B exact-anchored validation selection:
/// `exact_mae(val_exact) + ENS_CENSORED_VIOLATION_WEIGHT * cens_violation_mae(val_cens)`.
pub const ENS_CENSORED_VIOLATION_WEIGHT: f64 = 0.25;

/// Minimum bounded weight per head in Wave 12B 3-head ensemble `oof-auglag-ens-b1`.
pub const ENS_HEAD_WEIGHT_MIN: f64 = 0.15;

/// Maximum bounded weight per head in Wave 12B 3-head ensemble `oof-auglag-ens-b1`.
pub const ENS_HEAD_WEIGHT_MAX: f64 = 0.60;

/// A model `grm learn --exp-mic` can fit.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Arm {
    Released,
    Ordered,
    GroupedHoldout,
    CensoredScreen,
    Aft,
    AftAmr,
    LinearAftAmr,
    HeteroAftAmr,
    AmrPlusK31Resid,
    Tobit,
    TobitAmr,
    TobitRe,
    /// Opt-in Wave 9A dual-head breakpoint-guarded plate-clamped Logistic-AFT (`sigma <= 1.5`).
    #[serde(rename = "plate-clamped-sigma15-clip")]
    PlateClampedSigma15Clip,
    /// Opt-in Wave 9A exact-anchored augmented-Lagrangian censored MIC GBT.
    #[serde(rename = "censoradmet-auglag")]
    CensorAdmetAugLag,
    /// Opt-in Area 4B-v2 winning MIC engine (`oof__auglag__b1`): exact-anchored
    /// `Objective::AugLagCensored` on Block 1 features + study/lineage grouped
    /// inner-OOF exact-row `sigma` calibration + breakpoint-guarded dual-head clamping.
    #[serde(rename = "oof-auglag-b1")]
    OofAugLagB1,
    /// Opt-in Wave 12B multi-head MIC ensemble (`oof-auglag-ens-b1`): exact-anchored
    /// `lambda_cens` selection + 3-head censored GBT ensemble (`AugLagCensored` +
    /// `PseudoHuberCensored` + `L1Censored`) + study/lineage grouped inner-OOF
    /// exact-row `sigma` calibration + breakpoint-guarded dual-head clamping.
    #[serde(rename = "oof-auglag-ens-b1")]
    OofAugLagEnsB1,
    #[serde(rename = "oof-auglag-ens-b01-origval")]
    OofAugLagEnsB01OrigVal,
    #[serde(rename = "oof-auglag-ens-b01")]
    OofAugLagEnsB01,
    #[serde(rename = "oof-auglag-ens-b01-k31-guarded")]
    OofAugLagEnsB01K31Guarded,
    #[serde(rename = "oof-auglag-ens-b01-k31-shuffled")]
    OofAugLagEnsB01K31Shuffled,
}

impl Arm {
    /// Whether this arm requires per-genome AMRFinderPlus program tables.
    pub fn requires_program_tables(self) -> bool {
        matches!(
            self,
            Arm::AftAmr
                | Arm::LinearAftAmr
                | Arm::HeteroAftAmr
                | Arm::AmrPlusK31Resid
                | Arm::TobitAmr
        )
    }

    /// Whether this arm accepts optional AMRFinderPlus program tables
    /// (`TobitRe`, `PlateClampedSigma15Clip`, `CensorAdmetAugLag`,
    /// `OofAugLagB1`, and `OofAugLagEnsB1` use them when supplied, else fall
    /// back to K31 features).
    pub fn accepts_program_tables(self) -> bool {
        self.requires_program_tables()
            || matches!(
                self,
                Arm::TobitRe
                    | Arm::PlateClampedSigma15Clip
                    | Arm::CensorAdmetAugLag
                    | Arm::OofAugLagB1
                    | Arm::OofAugLagEnsB1
                    | Arm::OofAugLagEnsB01OrigVal
                    | Arm::OofAugLagEnsB01
                    | Arm::OofAugLagEnsB01K31Guarded
                    | Arm::OofAugLagEnsB01K31Shuffled
            )
    }
}

/// Optional site/plate, lineage, and assay quality inputs for `Arm::TobitRe`.
#[derive(Clone, Copy, Debug, Default)]
pub struct TobitReInputs<'a> {
    pub site_ids: Option<&'a [usize]>,
    pub lineage_ids: Option<&'a [usize]>,
    pub quality_codes: Option<&'a [usize]>,
}

/// Grouping context for the grouped inner holdout of `grouped-holdout`,
/// `censored-screen`, and `aft`.
#[derive(Clone, Copy, Debug)]
pub struct HoldoutGrouping<'a> {
    pub primary: &'a [u32],
    pub primary_unit: &'a str,
    pub primary_note: Option<&'a str>,
    pub lineages: Option<&'a [u32]>,
    pub duplicates: &'a [Vec<usize>],
}

/// How an inner `(fit_m, val)` holdout was formed for one outer fold.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct HoldoutInfo {
    pub unit: String,
    pub groups: usize,
    pub fit_mic: usize,
    pub val_mic: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fallback: Option<String>,
}

/// One fold's summary for `grouped-holdout`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct GroupedFold {
    pub trees: usize,
    pub candidates: usize,
    pub holdout: HoldoutInfo,
}

/// One fold's summary for `censored-screen`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct CensoredScreenFold {
    pub trees: usize,
    pub candidates: usize,
    pub holdout: HoldoutInfo,
    pub screen: CensoredScreenStats,
}

/// One fold's summary for `aft` (interval-censored Logistic-AFT GBT).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct AftFold {
    pub trees: usize,
    pub candidates: usize,
    pub sigma: f64,
    pub val_nll: f64,
    pub test_nll: f64,
    pub holdout: HoldoutInfo,
    pub screen: CensoredScreenStats,
}

/// One fold's summary for `aft-amr` (interval-censored Logistic-AFT GBT on
/// AMRFinderPlus program features).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct AftAmrFold {
    pub trees: usize,
    pub candidates: usize,
    pub sigma: f64,
    pub val_nll: f64,
    pub test_nll: f64,
    pub holdout: HoldoutInfo,
    pub screen: CensoredScreenStats,
}

/// One fold's summary for `linear-aft-amr` (additive L2 Logistic-AFT linear
/// model on AMRFinderPlus program features).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct LinearAftAmrFold {
    pub candidates: usize,
    pub features_used: usize,
    pub sigma: f64,
    pub lambda: f64,
    pub iterations: usize,
    pub val_nll: f64,
    pub test_nll: f64,
    pub holdout: HoldoutInfo,
}

/// One fold's summary for `hetero-aft-amr` (heteroscedastic L2 Logistic-AFT
/// linear model on AMRFinderPlus program features).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct HeteroAftAmrFold {
    pub candidates: usize,
    pub features_used: usize,
    pub lambda_mu: f64,
    pub lambda_sigma: f64,
    pub iterations: usize,
    pub val_nll: f64,
    pub test_nll: f64,
    pub mean_test_sigma: f64,
    pub holdout: HoldoutInfo,
}

/// One fold's summary for `amr-plus-k31-resid` (two-stage residual hybrid:
/// frozen Stage-1 `aft-amr` margin plus Stage-2 K31 residual GBT).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct ResidualAftFold {
    pub base_arm: String,
    pub base_trees: usize,
    pub residual_trees: usize,
    pub base_candidates: usize,
    pub k31_candidates: usize,
    pub sigma: f64,
    pub base_val_nll: f64,
    pub val_nll: f64,
    pub test_nll: f64,
    pub holdout: HoldoutInfo,
    pub base_screen: CensoredScreenStats,
}

/// One fold's summary for `tobit` or `tobit-amr` (L2-regularized
/// interval-censored Tobit MLE with jointly optimized residual scale).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct TobitFold {
    pub candidates: usize,
    pub features_used: usize,
    pub lambda: f64,
    pub sigma: f64,
    pub iterations: usize,
    pub converged: bool,
    pub val_nll: f64,
    pub test_nll: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ea_1dil: Option<f64>,
    pub censored_rmse: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breakpoint_portability: Vec<BreakpointShiftMetrics>,
    pub holdout: HoldoutInfo,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub screen: Option<CensoredScreenStats>,
}

/// One fold's summary for `tobit-re` (Laplace-EM crossed site/plate + lineage
/// random-effects interval-censored Tobit).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct TobitReFold {
    pub candidates: usize,
    pub features_used: usize,
    pub lambda: f64,
    pub sigma: f64,
    pub sigma_site: f64,
    pub sigma_lineage: f64,
    #[serde(default)]
    pub site_at_boundary: bool,
    #[serde(default)]
    pub lineage_at_boundary: bool,
    pub sigma_resid: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub quality_counts: Vec<usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub quality_pooled: Vec<bool>,
    pub site_icc: f64,
    pub lineage_icc: f64,
    pub n_sites_fit: usize,
    pub n_lineages_fit: usize,
    pub iterations: usize,
    pub converged: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aliasing_warning: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub collinear_fixed_warning: Option<String>,
    pub val_nll: f64,
    pub test_nll: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ea_1dil: Option<f64>,
    pub censored_rmse: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breakpoint_portability: Vec<BreakpointShiftMetrics>,
    pub holdout: HoldoutInfo,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub screen: Option<CensoredScreenStats>,
}

/// One fold's summary for Wave 9A dual-head `plate-clamped-sigma15-clip`.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct PlateClampedFold {
    pub trees: usize,
    pub candidates: usize,
    pub sigma: f64,
    pub l_plate: f64,
    pub u_plate: f64,
    pub val_nll_latent: f64,
    pub test_nll_latent: f64,
    /// Number of test isolates where clamped point head disagrees with unclamped
    /// latent head at the training clinical breakpoint (mathematically 0).
    pub clinical_disagreements_vs_latent: usize,
    pub holdout: HoldoutInfo,
    pub screen: CensoredScreenStats,
}

/// One fold's summary for Wave 9A exact-anchored `censoradmet-auglag`.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct AugLagFold {
    pub trees: usize,
    pub candidates: usize,
    pub w_exact: f64,
    pub lambda_cens: f64,
    pub val_censored_mae: f64,
    pub holdout: HoldoutInfo,
    pub screen: CensoredScreenStats,
}

/// How grouped inner-OOF folds were formed inside one outer training fold for
/// `oof-auglag-b1` exact-row `sigma` calibration.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct InnerOofGroupingInfo {
    pub unit: String,
    pub groups: usize,
    pub folds: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fallback: Option<String>,
}

/// One fold's summary for Area 4B-v2 `oof-auglag-b1`: exact-anchored `AugLag`
/// on Block 1 features + study/lineage grouped inner-OOF exact-row `sigma` +
/// breakpoint-guarded dual-head clamping (`0` clinical flips vs latent head).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct OofAugLagB1Fold {
    pub trees: usize,
    pub candidates: usize,
    pub feature_source: String,
    pub w_exact: f64,
    pub lambda_cens: f64,
    pub val_censored_mae: f64,
    pub sigma: f64,
    pub oof_exact_rows: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_exact_nll: Option<f64>,
    pub oof_grouping: InnerOofGroupingInfo,
    pub l_plate: f64,
    pub u_plate: f64,
    pub test_nll_latent: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_nll_exact_latent: Option<f64>,
    /// Number of test isolates where clamped point head disagrees with unclamped
    /// latent head at the training clinical breakpoint (mathematically 0).
    pub clinical_disagreements_vs_latent: usize,
    pub holdout: HoldoutInfo,
    pub screen: CensoredScreenStats,
}

/// One fold's summary for Wave 12B `oof-auglag-ens-b1`: exact-anchored
/// `lambda_cens` selection + 3-head censored GBT ensemble (`AugLagCensored` +
/// `PseudoHuberCensored` + `L1Censored`) + study/lineage grouped inner-OOF
/// exact-row `sigma` + breakpoint-guarded dual-head clamping (`0` clinical flips).
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct OofAugLagEnsB1Fold {
    /// Trees kept by each head: `[auglag, pseudo_huber, l1]`.
    pub head_trees: [usize; 3],
    /// Total trees across all 3 heads (`head_trees.iter().sum()`).
    pub trees: usize,
    /// Exact-anchored inverse-val-loss head weights in `[0.15, 0.60]` summing to 1:
    /// `[auglag, pseudo_huber, l1]`.
    pub head_weights: [f64; 3],
    pub candidates: usize,
    pub feature_source: String,
    pub w_exact: f64,
    pub pseudo_huber_delta: f64,
    pub l1_eps: f64,
    pub lambda_cens: f64,
    /// Minimized exact-anchored validation objective on `val`:
    /// `val_exact_mae + 0.25 * val_cens_violation` (or `val_cens_violation`
    /// fallback ONLY when `val` holds 0 exact rows).
    pub val_exact_anchored_loss: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub val_exact_mae: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub val_cens_violation: Option<f64>,
    /// Study/lineage grouped inner-OOF exact-row calibrated predictive scale `sigma`.
    pub oof_sigma: f64,
    pub oof_exact_rows: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_exact_nll: Option<f64>,
    pub oof_grouping: InnerOofGroupingInfo,
    pub l_plate: f64,
    pub u_plate: f64,
    pub test_nll_latent: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_nll_exact_latent: Option<f64>,
    /// Number of test isolates where clamped point head disagrees with unclamped
    /// latent head at the training clinical breakpoint (mathematically 0).
    pub clinical_disagreements_vs_latent: usize,
    pub holdout: HoldoutInfo,
    pub screen: CensoredScreenStats,
}

/// One fold of a plan as the MIC arms see it.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct FoldFit {
    /// Training genomes with an MIC, and the exact ones among them.
    pub train_mic: usize,
    pub train_exact: usize,
    /// Test genomes with an MIC, the exact ones, and the resistant ones.
    pub test_mic: usize,
    pub test_exact: usize,
    pub test_resistant: usize,
    /// `infer_breakpoint` on the training genomes' MICs and reported calls.
    pub breakpoint: Option<Breakpoint>,
    /// The training median, when the training genomes hold an exact MIC.
    pub median: Option<i32>,
    /// Trees the released arm's fit kept.
    pub released_trees: Option<usize>,
    pub ordered: Option<OrderedFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grouped_holdout: Option<GroupedFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub censored_screen: Option<CensoredScreenFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aft: Option<AftFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aft_amr: Option<AftAmrFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub linear_aft_amr: Option<LinearAftAmrFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hetero_aft_amr: Option<HeteroAftAmrFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub amr_plus_k31_resid: Option<ResidualAftFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit: Option<TobitFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_amr: Option<TobitFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_re: Option<TobitReFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plate_clamped_sigma15_clip: Option<PlateClampedFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub censoradmet_auglag: Option<AugLagFold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_b1: Option<OofAugLagB1Fold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b1: Option<OofAugLagEnsB1Fold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_origval: Option<OofAugLagEnsB1Fold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01: Option<OofAugLagEnsB1Fold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_k31_guarded: Option<OofAugLagEnsB01K31Fold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_k31_shuffled: Option<OofAugLagEnsB01K31Fold>,
}

/// One fold's summary for Wave 2B Upgrade 1 `oof-auglag-ens-b01-k31-guarded`
/// (and its shuffled-K31 negative control): Stage-1 `b01` 3-head ensemble +
/// 1-SE guarded lineage-stratified CMH K31 residual strictly inside outer train.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct OofAugLagEnsB01K31Fold {
    pub k31_admitted: bool,
    pub k31_shuffled: bool,
    pub k31_residual_trees: usize,
    pub k31_candidates: usize,
    pub guard_valid_folds: usize,
    pub guard_mean_delta_cmae: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub guard_se_delta_cmae: Option<f64>,
    pub guard_base_oof_cmae: f64,
    pub guard_aug_oof_cmae: f64,
    pub guard_base_oof_exact_mae: f64,
    pub guard_aug_oof_exact_mae: f64,
    pub base_head_trees: [usize; 3],
    pub base_head_weights: [f64; 3],
    pub lambda_cens: f64,
    pub oof_sigma: f64,
    pub l_plate: f64,
    pub u_plate: f64,
    pub test_nll_latent: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_nll_exact_latent: Option<f64>,
    pub clinical_disagreements_vs_latent: usize,
}

/// The ordered model in one fold.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct OrderedFold {
    /// Least and greatest step of the training genomes.
    pub lo: i32,
    pub hi: i32,
    /// hi - lo thresholds, each fitted, held constant at its prior (one
    /// class, or a holdout part without one), or decided by no training
    /// genome.
    pub thresholds: usize,
    pub fitted: usize,
    pub constant: usize,
    pub undecided: usize,
    /// Fitted thresholds whose model kept no tree, so q is the prior.
    pub null_fits: usize,
    /// Test genomes whose probabilities pool-adjacent-violators changed.
    pub pav_changed: usize,
}

/// One test genome with an MIC, in sample order, with no genome id. It
/// stays on the machine that ran the fit; only counts leave it.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct TestedMic {
    pub fold: usize,
    pub log2: i32,
    pub censor: Censor,
    pub resistant: bool,
    /// The released arm's margin, a predicted log2 MIC.
    pub released: Option<f64>,
    /// The ordered arm's predicted step.
    pub ordered: Option<i32>,
    /// The fold's training median.
    pub median: Option<i32>,
    /// The grouped-holdout control arm's predicted log2 MIC.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grouped_holdout: Option<f64>,
    /// The censored-screen arm's predicted log2 MIC.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub censored_screen: Option<f64>,
    /// The interval-censored Logistic-AFT arm's predicted log2 MIC.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aft: Option<f64>,
    /// The AMRFinderPlus-backed interval-censored Logistic-AFT GBT prediction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aft_amr: Option<f64>,
    /// The AMRFinderPlus-backed additive L2 Logistic-AFT linear prediction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub linear_aft_amr: Option<f64>,
    /// The AMRFinderPlus-backed heteroscedastic Logistic-AFT location prediction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hetero_aft_amr: Option<f64>,
    /// The AMRFinderPlus-backed heteroscedastic Logistic-AFT per-isolate scale.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hetero_aft_amr_sigma: Option<f64>,
    /// The two-stage `aft-amr` + K31 residual AFT hybrid prediction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub amr_plus_k31_resid: Option<f64>,
    /// The interval-censored Tobit L2 MLE prediction (K31 features).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit: Option<f64>,
    /// The interval-censored Tobit L2 MLE prediction (AMRFinderPlus features).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_amr: Option<f64>,
    /// The Laplace-EM crossed random-effects Tobit population prediction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_re: Option<f64>,
    /// Wave 9A dual-head `plate-clamped-sigma15-clip` on-plate point dilution estimate.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plate_clamped_sigma15_clip: Option<f64>,
    /// Wave 9A dual-head `plate-clamped-sigma15-clip` unclamped latent survival head
    /// (for interval NLL & clinical breakpoint calls; 0 clinical disagreements vs `aft-amr`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plate_clamped_sigma15_latent: Option<f64>,
    /// Wave 9A exact-anchored augmented-Lagrangian censored MIC prediction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub censoradmet_auglag: Option<f64>,
    /// Area 4B-v2 `oof-auglag-b1` breakpoint-guarded on-plate point dilution estimate.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_b1: Option<f64>,
    /// Area 4B-v2 `oof-auglag-b1` unclamped latent head (for interval NLL & clinical calls).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_b1_latent: Option<f64>,
    /// Wave 12B `oof-auglag-ens-b1` breakpoint-guarded on-plate point dilution estimate.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b1: Option<f64>,
    /// Wave 12B `oof-auglag-ens-b1` unclamped latent head (for interval NLL & clinical calls).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b1_latent: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_origval: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_origval_latent: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_latent: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_k31_guarded: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_k31_guarded_latent: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_k31_shuffled: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oof_auglag_ens_b01_k31_shuffled_latent: Option<f64>,
}

/// The arms on one plan. Per-sample vectors are in sample order; None for a
/// sample no fold tests, without an MIC, or of an arm that is unavailable.
#[derive(Clone, Debug, PartialEq)]
pub struct PlanFit {
    pub arms: Vec<Arm>,
    /// Why no arm was fitted (the MIC gate, or the plan's own fault).
    pub unavailable: Option<String>,
    pub released_unavailable: Option<String>,
    pub ordered_unavailable: Option<String>,
    pub median_unavailable: Option<String>,
    pub grouped_holdout_unavailable: Option<String>,
    pub censored_screen_unavailable: Option<String>,
    pub aft_unavailable: Option<String>,
    pub aft_amr_unavailable: Option<String>,
    pub linear_aft_amr_unavailable: Option<String>,
    pub hetero_aft_amr_unavailable: Option<String>,
    pub amr_plus_k31_resid_unavailable: Option<String>,
    pub tobit_unavailable: Option<String>,
    pub tobit_amr_unavailable: Option<String>,
    pub tobit_re_unavailable: Option<String>,
    pub plate_clamped_sigma15_clip_unavailable: Option<String>,
    pub censoradmet_auglag_unavailable: Option<String>,
    pub oof_auglag_b1_unavailable: Option<String>,
    pub oof_auglag_ens_b1_unavailable: Option<String>,
    pub oof_auglag_ens_b01_origval_unavailable: Option<String>,
    pub oof_auglag_ens_b01_unavailable: Option<String>,
    pub oof_auglag_ens_b01_k31_guarded_unavailable: Option<String>,
    pub oof_auglag_ens_b01_k31_shuffled_unavailable: Option<String>,
    /// Genomes with an MIC that the plan tests or trains, and exact ones.
    pub n_mic: usize,
    pub n_exact: usize,
    pub folds: Vec<FoldFit>,
    pub fold_of: Vec<Option<usize>>,
    pub released: Vec<Option<f64>>,
    pub ordered: Vec<Option<i32>>,
    pub median: Vec<Option<i32>>,
    pub grouped_holdout: Vec<Option<f64>>,
    pub censored_screen: Vec<Option<f64>>,
    pub aft: Vec<Option<f64>>,
    pub aft_amr: Vec<Option<f64>>,
    pub linear_aft_amr: Vec<Option<f64>>,
    pub hetero_aft_amr: Vec<Option<f64>>,
    pub hetero_aft_amr_sigma: Vec<Option<f64>>,
    pub amr_plus_k31_resid: Vec<Option<f64>>,
    pub tobit: Vec<Option<f64>>,
    pub tobit_amr: Vec<Option<f64>>,
    pub tobit_re: Vec<Option<f64>>,
    pub plate_clamped_sigma15_clip: Vec<Option<f64>>,
    pub plate_clamped_sigma15_latent: Vec<Option<f64>>,
    pub censoradmet_auglag: Vec<Option<f64>>,
    pub oof_auglag_b1: Vec<Option<f64>>,
    pub oof_auglag_b1_latent: Vec<Option<f64>>,
    pub oof_auglag_ens_b1: Vec<Option<f64>>,
    pub oof_auglag_ens_b1_latent: Vec<Option<f64>>,
    pub oof_auglag_ens_b01_origval: Vec<Option<f64>>,
    pub oof_auglag_ens_b01_origval_latent: Vec<Option<f64>>,
    pub oof_auglag_ens_b01: Vec<Option<f64>>,
    pub oof_auglag_ens_b01_latent: Vec<Option<f64>>,
    pub oof_auglag_ens_b01_k31_guarded: Vec<Option<f64>>,
    pub oof_auglag_ens_b01_k31_guarded_latent: Vec<Option<f64>>,
    pub oof_auglag_ens_b01_k31_shuffled: Vec<Option<f64>>,
    pub oof_auglag_ens_b01_k31_shuffled_latent: Vec<Option<f64>>,
}

impl PlanFit {
    /// Each tested genome with an MIC, in sample order.
    pub fn tested(&self, mic: &[Option<Mic>], y: &Bits) -> Vec<TestedMic> {
        (0..mic.len())
            .filter_map(|i| {
                let (fold, m) = (self.fold_of[i]?, mic[i]?);
                Some(TestedMic {
                    fold,
                    log2: m.log2,
                    censor: m.censor,
                    resistant: y.contains(i),
                    released: self.released[i],
                    ordered: self.ordered[i],
                    median: self.median[i],
                    grouped_holdout: self.grouped_holdout[i],
                    censored_screen: self.censored_screen[i],
                    aft: self.aft[i],
                    aft_amr: self.aft_amr[i],
                    linear_aft_amr: self.linear_aft_amr[i],
                    hetero_aft_amr: self.hetero_aft_amr[i],
                    hetero_aft_amr_sigma: self.hetero_aft_amr_sigma[i],
                    amr_plus_k31_resid: self.amr_plus_k31_resid[i],
                    tobit: self.tobit[i],
                    tobit_amr: self.tobit_amr[i],
                    tobit_re: self.tobit_re[i],
                    plate_clamped_sigma15_clip: self.plate_clamped_sigma15_clip[i],
                    plate_clamped_sigma15_latent: self.plate_clamped_sigma15_latent[i],
                    censoradmet_auglag: self.censoradmet_auglag[i],
                    oof_auglag_b1: self.oof_auglag_b1[i],
                    oof_auglag_b1_latent: self.oof_auglag_b1_latent[i],
                    oof_auglag_ens_b1: self.oof_auglag_ens_b1[i],
                    oof_auglag_ens_b1_latent: self.oof_auglag_ens_b1_latent[i],
                    oof_auglag_ens_b01_origval: self.oof_auglag_ens_b01_origval[i],
                    oof_auglag_ens_b01_origval_latent: self.oof_auglag_ens_b01_origval_latent[i],
                    oof_auglag_ens_b01: self.oof_auglag_ens_b01[i],
                    oof_auglag_ens_b01_latent: self.oof_auglag_ens_b01_latent[i],
                    oof_auglag_ens_b01_k31_guarded: self.oof_auglag_ens_b01_k31_guarded[i],
                    oof_auglag_ens_b01_k31_guarded_latent: self
                        .oof_auglag_ens_b01_k31_guarded_latent[i],
                    oof_auglag_ens_b01_k31_shuffled: self.oof_auglag_ens_b01_k31_shuffled[i],
                    oof_auglag_ens_b01_k31_shuffled_latent: self
                        .oof_auglag_ens_b01_k31_shuffled_latent[i],
                })
            })
            .collect()
    }
}

/// The lineage plan at `cfg.seed`: the outer folds of the lineage split
/// `evaluate` draws (`grouped_folds` over the cohort's lineages), every
/// sample tested in one fold.
pub fn lineage_roles(y: &Bits, groups: &[u32], cfg: &EvalConfig) -> Vec<Role> {
    super::grouped_folds(y, groups, cfg.folds, cfg.seed)
        .into_iter()
        .map(Role::Test)
        .collect()
}

/// None when every fold's test genomes and training genomes hold both
/// classes, else the first fold that does not. A fold plan is not refused
/// for it: the MIC arms read the calls only through the breakpoint.
pub fn class_check(y: &Bits, roles: &[Role], folds: usize) -> Option<String> {
    (0..folds).find_map(|f| {
        let (mut test, mut train) = ([0usize; 2], [0usize; 2]);
        for (i, r) in roles.iter().enumerate() {
            let side = match r {
                Role::Test(g) if *g == f => &mut test,
                Role::Test(_) | Role::Train => &mut train,
                Role::Unused => continue,
            };
            side[y.contains(i) as usize] += 1;
        }
        [("test", test), ("training", train)]
            .into_iter()
            .find(|(_, c)| c[0] == 0 || c[1] == 0)
            .map(|(name, _)| format!("fold {f}'s {name} genomes lack one or both classes"))
    })
}

/// A plan no arm is fitted on, for `why`.
pub fn refused(why: String, arms: &[Arm], mic: &[Option<Mic>], roles: &[Role]) -> PlanFit {
    let n = mic.len();
    let used = |i: &usize| mic[*i].is_some() && roles[*i] != Role::Unused;
    let mut arms = arms.to_vec();
    arms.sort();
    arms.dedup();
    PlanFit {
        arms,
        unavailable: Some(why),
        released_unavailable: None,
        ordered_unavailable: None,
        median_unavailable: None,
        grouped_holdout_unavailable: None,
        censored_screen_unavailable: None,
        aft_unavailable: None,
        aft_amr_unavailable: None,
        linear_aft_amr_unavailable: None,
        hetero_aft_amr_unavailable: None,
        amr_plus_k31_resid_unavailable: None,
        tobit_unavailable: None,
        tobit_amr_unavailable: None,
        tobit_re_unavailable: None,
        plate_clamped_sigma15_clip_unavailable: None,
        censoradmet_auglag_unavailable: None,
        oof_auglag_b1_unavailable: None,
        oof_auglag_ens_b1_unavailable: None,
        oof_auglag_ens_b01_origval_unavailable: None,
        oof_auglag_ens_b01_unavailable: None,
        oof_auglag_ens_b01_k31_guarded_unavailable: None,
        oof_auglag_ens_b01_k31_shuffled_unavailable: None,
        n_mic: (0..n).filter(used).count(),
        n_exact: (0..n)
            .filter(used)
            .filter(|&i| mic[i].unwrap().censor == Censor::Exact)
            .count(),
        folds: Vec::new(),
        fold_of: vec![None; n],
        released: vec![None; n],
        ordered: vec![None; n],
        median: vec![None; n],
        grouped_holdout: vec![None; n],
        censored_screen: vec![None; n],
        aft: vec![None; n],
        aft_amr: vec![None; n],
        linear_aft_amr: vec![None; n],
        hetero_aft_amr: vec![None; n],
        hetero_aft_amr_sigma: vec![None; n],
        amr_plus_k31_resid: vec![None; n],
        tobit: vec![None; n],
        tobit_amr: vec![None; n],
        tobit_re: vec![None; n],
        plate_clamped_sigma15_clip: vec![None; n],
        plate_clamped_sigma15_latent: vec![None; n],
        censoradmet_auglag: vec![None; n],
        oof_auglag_b1: vec![None; n],
        oof_auglag_b1_latent: vec![None; n],
        oof_auglag_ens_b1: vec![None; n],
        oof_auglag_ens_b1_latent: vec![None; n],
        oof_auglag_ens_b01_origval: vec![None; n],
        oof_auglag_ens_b01_origval_latent: vec![None; n],
        oof_auglag_ens_b01: vec![None; n],
        oof_auglag_ens_b01_latent: vec![None; n],
        oof_auglag_ens_b01_k31_guarded: vec![None; n],
        oof_auglag_ens_b01_k31_guarded_latent: vec![None; n],
        oof_auglag_ens_b01_k31_shuffled: vec![None; n],
        oof_auglag_ens_b01_k31_shuffled_latent: vec![None; n],
    }
}

/// A genome's dilution step: v for an exact MIC or one at most v, v + 1 for
/// one above v.
pub fn step(m: Mic) -> i32 {
    match m.censor {
        Censor::Exact | Censor::AtMost => m.log2,
        Censor::Above => m.log2 + 1,
    }
}

/// Whether `m` decides "MIC above t", and how: Some(true) when it is above,
/// Some(false) when not, None when its censoring leaves it open.
pub fn decides(m: Mic, t: i32) -> Option<bool> {
    match m.censor {
        Censor::Exact => Some(m.log2 > t),
        Censor::AtMost => (t >= m.log2).then_some(false),
        Censor::Above => (t <= m.log2).then_some(true),
    }
}

/// Bridges a curated [`Mic`] into a [`super::delta_mic_sister::MicInterval`]
/// using the broth microdilution half-open well convention `(lo, hi]`
/// (`Exact(v) -> (v - 1, v]`, `AtMost(v) -> (-inf, v]`, `Above(v) -> (v, +inf)`),
/// which aligns with [`decides`] and is shift-equivalent (`-0.5` uniformly
/// across all three censoring modes) to `AftInterval`'s centered bins for every
/// ΔMIC contrast.
pub fn mic_to_interval(m: Mic) -> super::delta_mic_sister::MicInterval {
    super::delta_mic_sister::MicInterval::from_mic(m)
}

/// Pool-adjacent-violators with equal weights: the non-increasing sequence
/// nearest to `q` in squared error, and whether it differs from `q`.
pub fn non_increasing(q: &[f64]) -> (Vec<f64>, bool) {
    let mut blocks: Vec<(f64, usize)> = Vec::with_capacity(q.len());
    let mut merged = false;
    for &v in q {
        blocks.push((v, 1));
        while blocks.len() > 1 {
            let (s1, c1) = blocks[blocks.len() - 1];
            let (s0, c0) = blocks[blocks.len() - 2];
            if s0 / c0 as f64 >= s1 / c1 as f64 {
                break;
            }
            blocks.pop();
            *blocks.last_mut().unwrap() = (s0 + s1, c0 + c1);
            merged = true;
        }
    }
    let out = blocks
        .into_iter()
        .flat_map(|(s, c)| std::iter::repeat_n(s / c as f64, c))
        .collect();
    (out, merged)
}

/// The ordered model's predicted step for one genome: lo plus the number of
/// thresholds whose monotone probability of "above" is one half or more,
/// and whether making it monotone changed `q`.
pub fn read_off(lo: i32, q: &[f64]) -> (i32, bool) {
    let (m, changed) = non_increasing(q);
    (lo + m.iter().filter(|&&p| p >= 0.5).count() as i32, changed)
}

/// The lower median of `values`: with m values sorted, the one at position
/// ceil(m / 2), counting from 1 (lane micbase's B2).
pub fn lower_median(values: &mut [i32]) -> Option<i32> {
    values.sort_unstable();
    (!values.is_empty()).then(|| values[values.len().div_ceil(2) - 1])
}

fn logit(p: f64) -> f64 {
    (p / (1.0 - p)).ln()
}

/// What a threshold of the ordered model gives a fold's test genomes.
enum Threshold {
    /// No training genome decides it.
    Undecided,
    /// Held at the deciding genomes' share above it.
    Constant(f64),
    /// Fitted: each sample's probability, prior corrected.
    Fitted(Vec<f64>),
}

/// Connected components over samples inside `mask` obtained by merging
/// `base_groups` (lineage or BioProject/study ids) with k-mer-identical
/// `duplicates`. Samples outside `mask` are never read and cannot bridge
/// training components. Each component receives a deterministic canonical `u32`
/// id equal to its lowest sample index.
pub fn connected_components_on_mask(
    mask: &Bits,
    base_groups: &[u32],
    duplicates: &[Vec<usize>],
) -> Vec<u32> {
    let n = mask.len();
    assert_eq!(base_groups.len(), n);
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let unite = |p: &mut [usize], a: usize, b: usize| {
        let (ra, rb) = (find(p, a), find(p, b));
        if ra < rb {
            p[rb] = ra;
        } else if rb < ra {
            p[ra] = rb;
        }
    };
    let mut first_by_group: BTreeMap<u32, usize> = BTreeMap::new();
    for i in mask.iter_ones() {
        let a = *first_by_group.entry(base_groups[i]).or_insert(i);
        unite(&mut parent, a, i);
    }
    for dup in duplicates {
        let mut anchor = None;
        for &i in dup {
            if mask.contains(i) {
                let a = *anchor.get_or_insert(i);
                unite(&mut parent, a, i);
            }
        }
    }
    (0..n).map(|i| find(&mut parent, i) as u32).collect()
}

/// Attempts a grouped `(fit_m, val)` split on `train` keeping `cc_groups` whole:
/// strict two-class `tuning_holdout` first, else the grouped fold closest to
/// `frac * |train|` among those with a non-empty fit and val side. When
/// `training_folds` leaves no such fold (it puts 2 groups that share no class
/// in one fold), val is the one group whose size is nearest `frac * |train|`,
/// the lowest id on a tie, and fit is the rest. Returns
/// `(fit_m, val, n_groups, strict)`; None with fewer than 2 groups.
fn try_grouped_split(
    train: &Bits,
    y: &Bits,
    cc_groups: &[u32],
    unit: &str,
    frac: f64,
    seed: u64,
) -> Option<(Bits, Bits, usize, bool)> {
    let n_groups = train
        .iter_ones()
        .map(|i| cc_groups[i])
        .collect::<BTreeSet<_>>()
        .len();
    if n_groups < 2 {
        return None;
    }
    if let Ok((fit_m, val)) = tuning_holdout(train, y, Some(cc_groups), unit, frac, seed) {
        return Some((fit_m, val, n_groups, true));
    }
    let k = ((1.0 / frac).round() as usize).max(2).min(n_groups);
    let folds = training_folds(y, train, Some(cc_groups), k, seed);
    let target = train.count() as f64 * frac;
    let from_folds = fold_masks(&folds, k)
        .into_iter()
        .map(|(fit, val)| (fit.and(train), val.and(train)))
        .filter(|(fit, val)| fit.count() > 0 && val.count() > 0)
        .min_by(|a, b| {
            (a.1.count() as f64 - target)
                .abs()
                .total_cmp(&(b.1.count() as f64 - target).abs())
        });
    if let Some((fit_m, val)) = from_folds {
        return Some((fit_m, val, n_groups, false));
    }
    let mut sizes: BTreeMap<u32, u64> = BTreeMap::new();
    for i in train.iter_ones() {
        *sizes.entry(cc_groups[i]).or_default() += 1;
    }
    let (&group, _) = sizes.iter().min_by(|a, b| {
        (*a.1 as f64 - target)
            .abs()
            .total_cmp(&(*b.1 as f64 - target).abs())
    })?;
    let val = Bits::from_indices(
        train.len(),
        train.iter_ones().filter(|&i| cc_groups[i] == group),
    );
    let fit_m = train.and_not(&val);
    Some((fit_m, val, n_groups, false))
}

fn holdout_info(
    unit: &str,
    groups: usize,
    fit_m: &Bits,
    val: &Bits,
    fallback: Option<String>,
) -> HoldoutInfo {
    HoldoutInfo {
        unit: unit.to_string(),
        groups,
        fit_mic: fit_m.count() as usize,
        val_mic: val.count() as usize,
        fallback,
    }
}

/// Predeclared grouped holdout and fallback ladder for `grouped-holdout`,
/// `censored-screen`, and `aft`: copy-connected primary (`lineage`/`study`/
/// `outer-fold`), copy-connected `lineage`, copy-only (`duplicates`), then
/// sample `holdout`. Every fallback logs its reason in `HoldoutInfo::fallback`.
pub fn mic_grouped_holdout(
    train: &Bits,
    y: &Bits,
    grouping: Option<&HoldoutGrouping<'_>>,
    frac: f64,
    seed: u64,
) -> Result<(Bits, Bits, HoldoutInfo), String> {
    let n = train.len();
    if train.count() < 2 {
        return Err(format!(
            "fold's training genomes ({}) cannot form a non-empty fitting and holdout part",
            train.count()
        ));
    }
    if let Some(g) = grouping {
        let singletons: Vec<u32> = (0..n as u32).collect();
        let tiers = [
            (
                Some(g.primary),
                g.primary_unit,
                g.primary_note.map(str::to_string),
                match g.primary_note {
                    Some(note) => {
                        format!("{note};{}_no_two_class_split_kept_groups", g.primary_unit)
                    }
                    None => format!("{}_no_two_class_split_kept_groups", g.primary_unit),
                },
            ),
            (
                g.lineages.filter(|_| g.primary_unit != "lineage"),
                "lineage",
                Some("primary_single_group_fallback_lineage".into()),
                "primary_single_group_fallback_lineage_any_class".into(),
            ),
            (
                Some(singletons.as_slice()),
                "copy",
                Some("few_groups_fallback_copy_groups".into()),
                "few_groups_fallback_copy_groups_any_class".into(),
            ),
        ];
        for (base, unit, strict_fb, loose_fb) in tiers {
            let Some(base) = base else { continue };
            let cc = connected_components_on_mask(train, base, g.duplicates);
            if let Some((fit_m, val, ng, strict)) =
                try_grouped_split(train, y, &cc, unit, frac, seed)
            {
                let fb = if strict { strict_fb } else { Some(loose_fb) };
                let info = holdout_info(unit, ng, &fit_m, &val, fb);
                return Ok((fit_m, val, info));
            }
        }
    }
    let (mut fit_m, mut val) = holdout(train, y, frac, seed);
    if fit_m.count() == 0 || val.count() == 0 {
        val = Bits::from_indices(n, [train.iter_ones().last().unwrap()]);
        fit_m = train.and_not(&val);
    }
    let fb = if grouping.is_some() {
        "single_copy_group_fallback_sample_holdout"
    } else {
        "no_grouping_provided_fallback_sample_holdout"
    };
    let info = holdout_info(
        "sample",
        train.count() as usize,
        &fit_m,
        &val,
        Some(fb.into()),
    );
    Ok((fit_m, val, info))
}

fn partition_cc_into_k_folds(
    train: &Bits,
    y: &Bits,
    cc_groups: &[u32],
    k: usize,
    seed: u64,
) -> Vec<Bits> {
    let n = train.len();
    let raw = training_folds(y, train, Some(cc_groups), k, seed);
    let from_tf: Vec<Bits> = fold_masks(&raw, k)
        .into_iter()
        .map(|(_, val)| val.and(train))
        .filter(|val| val.count() > 0)
        .collect();
    let covered: u32 = from_tf.iter().map(Bits::count).sum();
    let intact = from_tf.len() >= 2 && covered == train.count() && {
        let mut seen = BTreeSet::new();
        from_tf.iter().all(|val| {
            let fold_comps: BTreeSet<u32> = val.iter_ones().map(|i| cc_groups[i]).collect();
            let ok = fold_comps.is_disjoint(&seen);
            seen.extend(fold_comps);
            ok
        })
    };
    if intact {
        return from_tf;
    }
    let mut by_comp: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for i in train.iter_ones() {
        by_comp.entry(cc_groups[i]).or_default().push(i);
    }
    let mut comps: Vec<(u32, Vec<usize>)> = by_comp.into_iter().collect();
    comps.sort_by(|a, b| b.1.len().cmp(&a.1.len()).then_with(|| a.0.cmp(&b.0)));
    let actual_k = k.min(comps.len()).max(1);
    let mut bins: Vec<Vec<usize>> = vec![Vec::new(); actual_k];
    for (_, members) in comps {
        let dst = bins
            .iter()
            .enumerate()
            .min_by_key(|&(idx, b)| (b.len(), idx))
            .map(|(idx, _)| idx)
            .unwrap();
        bins[dst].extend(members);
    }
    bins.into_iter()
        .filter(|b| !b.is_empty())
        .map(|b| Bits::from_indices(n, b))
        .collect()
}

/// Builds a copy-connected grouped inner-OOF partition of `train` into
/// `2..=max_folds` disjoint non-empty folds for exact-row `sigma` calibration.
///
/// Follows the study -> lineage -> copy -> sample fallback ladder strictly on
/// `train`:
/// 1. When study/BioProject groups are provided (`grouping.primary_unit == "study"`)
///    and form `>= 2` copy-connected groups on `train`, keeps every study whole;
/// 2. When primary groups are singleton (or absent), falls back cleanly to
///    copy-connected `lineage` groups (`grouping.lineages`), then copy-only
///    groups, then sample-level folds.
///
/// Reads ONLY samples inside `train` (outer-label poisoning invariant).
pub fn resolve_inner_oof_folds(
    train: &Bits,
    y: &Bits,
    grouping: Option<&HoldoutGrouping<'_>>,
    max_folds: usize,
    seed: u64,
) -> Result<(Vec<Bits>, InnerOofGroupingInfo), String> {
    let n = train.len();
    let n_train = train.count() as usize;
    if n_train < 2 {
        return Err(format!(
            "fold's training genomes ({n_train}) cannot form grouped inner-OOF folds"
        ));
    }
    let max_k = max_folds.max(2);
    if let Some(g) = grouping {
        let singletons: Vec<u32> = (0..n as u32).collect();
        let tiers = [
            (
                Some(g.primary),
                g.primary_unit,
                g.primary_note.map(str::to_string),
            ),
            (
                g.lineages.filter(|_| g.primary_unit != "lineage"),
                "lineage",
                Some("primary_single_group_fallback_lineage".into()),
            ),
            (
                Some(singletons.as_slice()),
                "copy",
                Some("few_groups_fallback_copy_groups".into()),
            ),
        ];
        for (base, unit, fallback) in tiers {
            let Some(base) = base else { continue };
            let cc = connected_components_on_mask(train, base, g.duplicates);
            let n_groups = train
                .iter_ones()
                .map(|i| cc[i])
                .collect::<BTreeSet<_>>()
                .len();
            if n_groups >= 2 {
                let k = max_k.min(n_groups);
                let folds = partition_cc_into_k_folds(train, y, &cc, k, seed);
                if folds.len() >= 2 {
                    let info = InnerOofGroupingInfo {
                        unit: unit.to_string(),
                        groups: n_groups,
                        folds: folds.len(),
                        fallback,
                    };
                    return Ok((folds, info));
                }
            }
        }
    }
    let k = max_k.min(n_train);
    let sample_ids: Vec<u32> = (0..n as u32).collect();
    let folds = partition_cc_into_k_folds(train, y, &sample_ids, k, seed);
    let fb = if grouping.is_some() {
        "single_copy_group_fallback_sample_oof"
    } else {
        "no_grouping_provided_fallback_sample_oof"
    };
    let info = InnerOofGroupingInfo {
        unit: "sample".to_string(),
        groups: n_train,
        folds: folds.len(),
        fallback: Some(fb.into()),
    };
    Ok((folds, info))
}

/// Calibrates the Logistic predictive scale `sigma` for `Objective::AugLagCensored`
/// strictly via grouped inner-OOF exact-row interval NLL inside `train`
/// (NEVER in-sample, NEVER touching outer test labels/MICs).
///
/// Returns `(sigma, oof_exact_rows, oof_exact_nll, oof_pred, oof_grouping)`.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn calibrate_auglag_inner_oof_sigma(
    raw_x: &BitMatrix,
    y: &Bits,
    value: &[f64],
    censor: &[Censor],
    train: &Bits,
    min_support: u32,
    cfg: &EvalConfig,
    grouping: Option<&HoldoutGrouping<'_>>,
    params: &GbtParams,
    w_exact: f64,
    lambda_cens: f64,
    seed: u64,
) -> Result<(f64, usize, f64, Vec<f64>, InnerOofGroupingInfo), String> {
    let (inner_folds, oof_grouping) =
        resolve_inner_oof_folds(train, y, grouping, OOF_INNER_FOLDS, seed)?;
    let min_comp = (2 * min_support as usize).max(2);
    let mut oof_pred = vec![f64::NAN; raw_x.cols];
    for (j, inner_val) in inner_folds.iter().enumerate() {
        let inner_tr_all = train.and_not(inner_val);
        if inner_tr_all.count() < 2 {
            let base =
                gbt::auglag_censored_base(value, censor, w_exact, lambda_cens, &inner_tr_all);
            for i in inner_val.iter_ones() {
                oof_pred[i] = base;
            }
            continue;
        }
        let split_seed = seed.wrapping_add((j as u64 + 1).wrapping_mul(1009));
        let (inner_fit, inner_es, _) =
            mic_grouped_holdout(&inner_tr_all, y, grouping, 0.15, split_seed)?;
        let cx_j = training_candidates(raw_x, &inner_fit, min_support).0;
        let (feats_j, _) = screen_mic_censored(
            &cx_j,
            value,
            censor,
            &inner_fit,
            cfg.screened_features,
            min_comp,
        );
        let obj = Objective::AugLagCensored {
            value,
            censor,
            w_exact,
            lambda_cens,
        };
        let inner_params = GbtParams {
            seed: params
                .seed
                .wrapping_add(500_009)
                .wrapping_add((j as u64 + 1).wrapping_mul(997)),
            ..*params
        };
        let m_j = gbt::fit(&cx_j, &obj, &inner_fit, &inner_es, &feats_j, &inner_params);
        let pred_j = m_j.margin(&cx_j);
        for i in inner_val.iter_ones() {
            oof_pred[i] = pred_j[i];
        }
    }
    let (sigma, oof_exact_rows, oof_exact_nll) =
        gbt::calibrate_exact_row_sigma(&oof_pred, value, censor, train);
    Ok((sigma, oof_exact_rows, oof_exact_nll, oof_pred, oof_grouping))
}

/// Exact-anchored validation loss for Wave 12B `oof-auglag-ens-b1`:
/// `exact_mae(val_exact) + 0.25 * censored_violation_mae(val_censored)`,
/// falling back to `censored_violation_mae(val_censored)` ONLY when `mask`
/// contains 0 exact rows.
///
/// Returns `(score, val_exact_mae, val_cens_violation)`. Reads ONLY indices
/// inside `mask` (outer-label poisoning invariant).
pub fn exact_anchored_val_loss(
    pred: &[f64],
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
) -> (f64, Option<f64>, Option<f64>) {
    assert_eq!(pred.len(), value.len());
    assert_eq!(pred.len(), censor.len());
    let (mut exact_sum, mut exact_n) = (0.0, 0usize);
    let (mut cens_sum, mut cens_n) = (0.0, 0usize);
    for i in mask.iter_ones() {
        match censor[i] {
            Censor::Exact => {
                exact_sum += (pred[i] - value[i]).abs();
                exact_n += 1;
            }
            Censor::AtMost => {
                cens_sum += (pred[i] - value[i]).max(0.0);
                cens_n += 1;
            }
            Censor::Above => {
                cens_sum += ((value[i] + 1.0) - pred[i]).max(0.0);
                cens_n += 1;
            }
        }
    }
    let val_exact_mae = (exact_n > 0).then(|| exact_sum / exact_n as f64);
    let val_cens_violation = (cens_n > 0).then(|| cens_sum / cens_n as f64);
    let score = match (val_exact_mae, val_cens_violation) {
        (Some(ex), Some(ce)) => ex + ENS_CENSORED_VIOLATION_WEIGHT * ce,
        (Some(ex), None) => ex,
        (None, Some(ce)) => ce,
        (None, None) => f64::INFINITY,
    };
    (score, val_exact_mae, val_cens_violation)
}

/// Computes bounded inverse-validation-loss head weights in
/// `[ENS_HEAD_WEIGHT_MIN, ENS_HEAD_WEIGHT_MAX]` (`[0.15, 0.60]`) summing to `1.0`
/// via exact Euclidean projection onto the capped simplex.
///
/// Falls back deterministically to equal weights `[1/3, 1/3, 1/3]` if any head
/// loss is non-finite or negative.
pub fn bounded_inverse_loss_weights(losses: [f64; 3]) -> [f64; 3] {
    const EPS: f64 = 1e-3;
    if !losses.iter().all(|v| v.is_finite() && *v >= 0.0) {
        return [1.0 / 3.0; 3];
    }
    let raw = [
        1.0 / (losses[0] + EPS),
        1.0 / (losses[1] + EPS),
        1.0 / (losses[2] + EPS),
    ];
    let sum: f64 = raw.iter().sum();
    if !sum.is_finite() || sum <= 0.0 {
        return [1.0 / 3.0; 3];
    }
    let mut w = [raw[0] / sum, raw[1] / sum, raw[2] / sum];
    let mut lo = -1.0_f64;
    let mut hi = 1.0_f64;
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        let s: f64 = w
            .iter()
            .map(|&wk| (wk + mid).clamp(ENS_HEAD_WEIGHT_MIN, ENS_HEAD_WEIGHT_MAX))
            .sum();
        if s < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let tau = 0.5 * (lo + hi);
    for wk in &mut w {
        *wk = (*wk + tau).clamp(ENS_HEAD_WEIGHT_MIN, ENS_HEAD_WEIGHT_MAX);
    }
    w
}

struct ThreeHeadEnsembleFit {
    pred: Vec<f64>,
    head_weights: [f64; 3],
    head_trees: [usize; 3],
    val_score: f64,
    val_exact_mae: Option<f64>,
    val_cens_violation: Option<f64>,
}

/// Fits the 3-head Wave 12B censored GBT ensemble (`AugLagCensored` +
/// `PseudoHuberCensored` + `L1Censored`) strictly on `fit_m` with `val` early
/// stopping, computes bounded inverse-val-loss weights strictly on `val`, and
/// returns the combined latent log2 MIC predictions and validation diagnostics.
#[allow(clippy::too_many_arguments)]
fn fit_three_head_ensemble(
    cx: &BitMatrix,
    value: &[f64],
    censor: &[Censor],
    fit_m: &Bits,
    val: &Bits,
    feats: &[u32],
    params: &GbtParams,
    lambda_cens: f64,
) -> ThreeHeadEnsembleFit {
    let p_al = *params;
    let p_ph = GbtParams {
        seed: params.seed.wrapping_add(10_007),
        ..*params
    };
    let p_l1 = GbtParams {
        seed: params.seed.wrapping_add(20_011),
        ..*params
    };
    let m_al = gbt::fit(
        cx,
        &Objective::AugLagCensored {
            value,
            censor,
            w_exact: gbt::AUGLAG_W_EXACT,
            lambda_cens,
        },
        fit_m,
        val,
        feats,
        &p_al,
    );
    let m_ph = gbt::fit(
        cx,
        &Objective::PseudoHuberCensored {
            value,
            censor,
            delta: gbt::PSEUDO_HUBER_DELTA,
            lambda_cens,
        },
        fit_m,
        val,
        feats,
        &p_ph,
    );
    let m_l1 = gbt::fit(
        cx,
        &Objective::L1Censored {
            value,
            censor,
            eps: gbt::L1_CENSORED_EPS,
            lambda_cens,
        },
        fit_m,
        val,
        feats,
        &p_l1,
    );
    let pred_al = m_al.margin(cx);
    let pred_ph = m_ph.margin(cx);
    let pred_l1 = m_l1.margin(cx);

    let l_al = exact_anchored_val_loss(&pred_al, value, censor, val).0;
    let l_ph = exact_anchored_val_loss(&pred_ph, value, censor, val).0;
    let l_l1 = exact_anchored_val_loss(&pred_l1, value, censor, val).0;
    let head_weights = bounded_inverse_loss_weights([l_al, l_ph, l_l1]);

    let pred: Vec<f64> = (0..cx.cols)
        .map(|i| {
            head_weights[0] * pred_al[i]
                + head_weights[1] * pred_ph[i]
                + head_weights[2] * pred_l1[i]
        })
        .collect();
    let (val_score, val_exact_mae, val_cens_violation) =
        exact_anchored_val_loss(&pred, value, censor, val);
    ThreeHeadEnsembleFit {
        pred,
        head_weights,
        head_trees: [m_al.trees.len(), m_ph.trees.len(), m_l1.trees.len()],
        val_score,
        val_exact_mae,
        val_cens_violation,
    }
}

/// Calibrates the Logistic predictive scale `sigma` for the Wave 12B 3-head
/// ensemble (`oof-auglag-ens-b1`) strictly via study/lineage grouped inner-OOF
/// exact-row interval NLL inside `train` (exact parity with the outer 3-head
/// ensemble; NEVER in-sample, NEVER touching outer test labels/MICs).
///
/// Returns `(sigma, oof_exact_rows, oof_exact_nll, oof_pred, oof_grouping)`.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn calibrate_auglag_ens_inner_oof_sigma(
    raw_x: &BitMatrix,
    y: &Bits,
    value: &[f64],
    censor: &[Censor],
    train: &Bits,
    min_support: u32,
    cfg: &EvalConfig,
    grouping: Option<&HoldoutGrouping<'_>>,
    params: &GbtParams,
    lambda_cens: f64,
    seed: u64,
) -> Result<(f64, usize, f64, Vec<f64>, InnerOofGroupingInfo), String> {
    let (inner_folds, oof_grouping) =
        resolve_inner_oof_folds(train, y, grouping, OOF_INNER_FOLDS, seed)?;
    let min_comp = (2 * min_support as usize).max(2);
    let mut oof_pred = vec![f64::NAN; raw_x.cols];
    for (j, inner_val) in inner_folds.iter().enumerate() {
        let inner_tr_all = train.and_not(inner_val);
        if inner_tr_all.count() < 2 {
            let b0 = gbt::auglag_censored_base(
                value,
                censor,
                gbt::AUGLAG_W_EXACT,
                lambda_cens,
                &inner_tr_all,
            );
            let b1 = gbt::pseudo_huber_censored_base(
                value,
                censor,
                gbt::PSEUDO_HUBER_DELTA,
                lambda_cens,
                &inner_tr_all,
            );
            let b2 = gbt::l1_censored_base(
                value,
                censor,
                gbt::L1_CENSORED_EPS,
                lambda_cens,
                &inner_tr_all,
            );
            let base = (b0 + b1 + b2) / 3.0;
            for i in inner_val.iter_ones() {
                oof_pred[i] = base;
            }
            continue;
        }
        let split_seed = seed.wrapping_add((j as u64 + 1).wrapping_mul(1009));
        let (inner_fit, inner_es, _) =
            mic_grouped_holdout(&inner_tr_all, y, grouping, 0.15, split_seed)?;
        let cx_j = training_candidates(raw_x, &inner_fit, min_support).0;
        let (feats_j, _) = screen_mic_censored(
            &cx_j,
            value,
            censor,
            &inner_fit,
            cfg.screened_features,
            min_comp,
        );
        let inner_params = GbtParams {
            seed: params
                .seed
                .wrapping_add(500_009)
                .wrapping_add((j as u64 + 1).wrapping_mul(997)),
            ..*params
        };
        let ens_j = fit_three_head_ensemble(
            &cx_j,
            value,
            censor,
            &inner_fit,
            &inner_es,
            &feats_j,
            &inner_params,
            lambda_cens,
        );
        for i in inner_val.iter_ones() {
            oof_pred[i] = ens_j.pred[i];
        }
    }
    let (sigma, oof_exact_rows, oof_exact_nll) =
        gbt::calibrate_exact_row_sigma(&oof_pred, value, censor, train);
    Ok((sigma, oof_exact_rows, oof_exact_nll, oof_pred, oof_grouping))
}

fn mean_interval_nll(
    pred: &[f64],
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
    sigma: f64,
) -> f64 {
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        sum += gbt::aft_interval_nll(pred[i], value[i], censor[i], sigma);
        count += 1;
    }
    if count == 0 { 0.0 } else { sum / count as f64 }
}

fn mean_exact_interval_nll(
    pred: &[f64],
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
    sigma: f64,
) -> Option<f64> {
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        if censor[i] == Censor::Exact {
            sum += gbt::aft_interval_nll(pred[i], value[i], Censor::Exact, sigma);
            count += 1;
        }
    }
    (count > 0).then(|| sum / count as f64)
}

/// Row-prevalence-weighted censored-tail-balanced validation loss:
/// exact empirical mean censored MAE across ALL rows in `mask`
/// (`(exact_sum + cens_sum) / (exact_n + cens_n)`), automatically weighting
/// censored tails by their empirical cohort prevalence while preserving exact
/// row accuracy on predominantly exact cohorts (e.g. nalidixic acid).
fn tail_balanced_val_loss(
    pred: &[f64],
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
) -> (f64, Option<f64>, Option<f64>) {
    let (mut exact_sum, mut exact_n) = (0.0, 0usize);
    let (mut cens_sum, mut cens_n) = (0.0, 0usize);
    for i in mask.iter_ones() {
        match censor[i] {
            Censor::Exact => {
                exact_sum += (pred[i] - value[i]).abs();
                exact_n += 1;
            }
            Censor::AtMost => {
                cens_sum += (pred[i] - value[i]).max(0.0);
                cens_n += 1;
            }
            Censor::Above => {
                cens_sum += ((value[i] + 1.0) - pred[i]).max(0.0);
                cens_n += 1;
            }
        }
    }
    let val_exact_mae = (exact_n > 0).then(|| exact_sum / exact_n as f64);
    let val_cens_violation = (cens_n > 0).then(|| cens_sum / cens_n as f64);
    let tot_n = exact_n + cens_n;
    let all_cmae = if tot_n == 0 {
        f64::INFINITY
    } else {
        (exact_sum + cens_sum) / tot_n as f64
    };
    let score = match (val_exact_mae, val_cens_violation) {
        (Some(ex), Some(_)) => 0.5 * ex + 0.5 * all_cmae,
        (Some(ex), None) => ex,
        (None, Some(_)) => all_cmae,
        (None, None) => f64::INFINITY,
    };
    (score, val_exact_mae, val_cens_violation)
}

/// Optimal 0-feature scalar offset `delta_0` minimizing `AugLagCensored` loss
/// on `fit_m` around `base_margin`, so Stage-2 K31 residual trees cannot gain
/// spurious lift from noise splits merely re-centering Stage-1's intercept.
fn fit_auglag_scalar_offset(
    base_margin: &[f64],
    value: &[f64],
    censor: &[Censor],
    fit_m: &Bits,
    w_exact: f64,
    lambda_cens: f64,
) -> f64 {
    let eval = |delta: f64| -> f64 {
        let mut s = 0.0;
        for i in fit_m.iter_ones() {
            let p = base_margin[i] + delta;
            match censor[i] {
                Censor::Exact => {
                    let r = p - value[i];
                    s += 0.5 * w_exact * r * r;
                }
                Censor::AtMost => {
                    let v = (p - value[i]).max(0.0);
                    s += 0.5 * lambda_cens * v * v;
                }
                Censor::Above => {
                    let v = ((value[i] + 1.0) - p).max(0.0);
                    s += 0.5 * lambda_cens * v * v;
                }
            }
        }
        s
    };
    let mut a = -4.0_f64;
    let mut b = 4.0_f64;
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut c = b - phi * (b - a);
    let mut d = a + phi * (b - a);
    let mut fc = eval(c);
    let mut fd = eval(d);
    for _ in 0..48 {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - phi * (b - a);
            fc = eval(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + phi * (b - a);
            fd = eval(d);
        }
    }
    if fc < fd { c } else { d }
}

fn all_row_censored_mae(pred: &[f64], value: &[f64], censor: &[Censor], mask: &Bits) -> f64 {
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        if !pred[i].is_finite() {
            continue;
        }
        let err = match censor[i] {
            Censor::Exact => (pred[i] - value[i]).abs(),
            Censor::AtMost => (pred[i] - value[i]).max(0.0),
            Censor::Above => ((value[i] + 1.0) - pred[i]).max(0.0),
        };
        sum += err;
        count += 1;
    }
    if count == 0 {
        f64::INFINITY
    } else {
        sum / count as f64
    }
}

fn exact_only_mae(pred: &[f64], value: &[f64], censor: &[Censor], mask: &Bits) -> f64 {
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        if censor[i] == Censor::Exact && pred[i].is_finite() {
            sum += (pred[i] - value[i]).abs();
            count += 1;
        }
    }
    if count == 0 {
        f64::INFINITY
    } else {
        sum / count as f64
    }
}

/// Calibrate predictive scale `sigma` on ALL inner-OOF rows (exact + censored interval NLL)
/// over `[OOF_SIGMA_MIN, OOF_SIGMA_MAX]` via golden-section search in log-sigma space.
fn calibrate_all_row_oof_sigma(
    oof_pred: &[f64],
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
) -> (f64, usize, f64) {
    let exact_n = mask
        .iter_ones()
        .filter(|&i| censor[i] == Censor::Exact && oof_pred[i].is_finite())
        .count();
    let any_n = mask
        .iter_ones()
        .filter(|&i| oof_pred[i].is_finite())
        .count();
    if any_n == 0 {
        return (1.0_f64, exact_n, f64::NAN);
    }
    let eval = |log_s: f64| -> f64 {
        let s = log_s.exp();
        let (mut sum, mut cnt) = (0.0, 0usize);
        for i in mask.iter_ones() {
            if oof_pred[i].is_finite() {
                sum += gbt::aft_interval_nll(oof_pred[i], value[i], censor[i], s);
                cnt += 1;
            }
        }
        if cnt == 0 {
            f64::INFINITY
        } else {
            sum / cnt as f64
        }
    };
    let mut a = gbt::OOF_SIGMA_MIN.ln();
    let mut b = gbt::OOF_SIGMA_MAX.ln();
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut c = b - phi * (b - a);
    let mut d = a + phi * (b - a);
    let mut fc = eval(c);
    let mut fd = eval(d);
    for _ in 0..48 {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - phi * (b - a);
            fc = eval(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + phi * (b - a);
            fd = eval(d);
        }
    }
    let best_log = if fc < fd { c } else { d };
    let sigma = best_log.exp().clamp(gbt::OOF_SIGMA_MIN, gbt::OOF_SIGMA_MAX);
    let exact_nll =
        mean_exact_interval_nll(oof_pred, value, censor, mask, sigma).unwrap_or(f64::NAN);
    (sigma, exact_n, exact_nll)
}

/// Fits the 3-head censored GBT ensemble using symmetric `tail_balanced_val_loss`
/// (`val_exact_mae + 1.0 * val_cens_violation`) for head weighting and validation scoring.
#[allow(clippy::too_many_arguments)]
fn fit_three_head_ensemble_tail_balanced(
    cx: &BitMatrix,
    value: &[f64],
    censor: &[Censor],
    fit_m: &Bits,
    val: &Bits,
    feats: &[u32],
    params: &GbtParams,
    lambda_cens: f64,
) -> ThreeHeadEnsembleFit {
    let p_al = *params;
    let p_ph = GbtParams {
        seed: params.seed.wrapping_add(10_007),
        ..*params
    };
    let p_l1 = GbtParams {
        seed: params.seed.wrapping_add(20_011),
        ..*params
    };
    let m_al = gbt::fit(
        cx,
        &Objective::AugLagCensored {
            value,
            censor,
            w_exact: gbt::AUGLAG_W_EXACT,
            lambda_cens,
        },
        fit_m,
        val,
        feats,
        &p_al,
    );
    let m_ph = gbt::fit(
        cx,
        &Objective::PseudoHuberCensored {
            value,
            censor,
            delta: gbt::PSEUDO_HUBER_DELTA,
            lambda_cens,
        },
        fit_m,
        val,
        feats,
        &p_ph,
    );
    let m_l1 = gbt::fit(
        cx,
        &Objective::L1Censored {
            value,
            censor,
            eps: gbt::L1_CENSORED_EPS,
            lambda_cens,
        },
        fit_m,
        val,
        feats,
        &p_l1,
    );
    let pred_al = m_al.margin(cx);
    let pred_ph = m_ph.margin(cx);
    let pred_l1 = m_l1.margin(cx);

    let l_al = tail_balanced_val_loss(&pred_al, value, censor, val).0;
    let l_ph = tail_balanced_val_loss(&pred_ph, value, censor, val).0;
    let l_l1 = tail_balanced_val_loss(&pred_l1, value, censor, val).0;
    let head_weights = bounded_inverse_loss_weights([l_al, l_ph, l_l1]);

    let pred: Vec<f64> = (0..cx.cols)
        .map(|i| {
            head_weights[0] * pred_al[i]
                + head_weights[1] * pred_ph[i]
                + head_weights[2] * pred_l1[i]
        })
        .collect();
    let (val_score, val_exact_mae, val_cens_violation) =
        tail_balanced_val_loss(&pred, value, censor, val);
    ThreeHeadEnsembleFit {
        pred,
        head_weights,
        head_trees: [m_al.trees.len(), m_ph.trees.len(), m_l1.trees.len()],
        val_score,
        val_exact_mae,
        val_cens_violation,
    }
}

/// Lineage-stratified CMH screening of K31 features strictly on `fit_m`:
/// unions top `budget/2` K31 features ranked by CMH(K31, y | lineage) and
/// top `budget/2` K31 features ranked by CMH(K31, underpredicted_tail | lineage)
/// where `underpredicted_tail` flags training isolates whose MIC (exact or right-censored)
/// exceeds Stage-1 `base_margin` by > 0.5 dilutions. Zero leakage outside `fit_m`.
#[allow(clippy::too_many_arguments)]
fn screen_k31_cmh_for_mic_residual(
    k31_cx: &BitMatrix,
    y: &Bits,
    value: &[f64],
    censor: &[Censor],
    base_margin: &[f64],
    fit_m: &Bits,
    lineage: &[u32],
    budget: usize,
) -> Vec<u32> {
    if k31_cx.rows <= budget {
        return (0..k31_cx.rows as u32).collect();
    }
    let half = (budget / 2).max(1);
    let s_y = crate::learn::screen_arm::cmh_screen(k31_cx, y, fit_m, lineage, half);
    // Residual-positive target strictly on `fit_m`: underpredicted Exact or Above rows.
    let mut resid_pos = Bits::zeros(k31_cx.cols);
    let mut n_pos = 0usize;
    let mut n_tot = 0usize;
    for i in fit_m.iter_ones() {
        n_tot += 1;
        let under = match censor[i] {
            Censor::Exact => (value[i] - base_margin[i]) > 0.5,
            Censor::Above => ((value[i] + 1.0) - base_margin[i]) > 0.5,
            Censor::AtMost => false,
        };
        if under {
            resid_pos.insert(i);
            n_pos += 1;
        }
    }
    let mut kept: Vec<u32> = Vec::with_capacity(budget);
    let mut seen: std::collections::HashSet<u32> =
        std::collections::HashSet::with_capacity(budget * 2);
    if n_pos > 0 && n_pos < n_tot {
        let s_r = crate::learn::screen_arm::cmh_screen(k31_cx, &resid_pos, fit_m, lineage, half);
        // Interleave y-CMH and residual-CMH up to budget
        let max_len = s_y.feats.len().max(s_r.feats.len());
        for idx in 0..max_len {
            if idx < s_y.feats.len() {
                let f = s_y.feats[idx];
                if seen.insert(f) {
                    kept.push(f);
                    if kept.len() >= budget {
                        break;
                    }
                }
            }
            if idx < s_r.feats.len() {
                let f = s_r.feats[idx];
                if seen.insert(f) {
                    kept.push(f);
                    if kept.len() >= budget {
                        break;
                    }
                }
            }
        }
    } else {
        let s_full = crate::learn::screen_arm::cmh_screen(k31_cx, y, fit_m, lineage, budget);
        kept = s_full.feats;
    }
    kept
}

/// Deterministically permute sample columns of `x` independently within `train`
/// and within `test` (for the shuffled-K31 negative control).
fn permute_bitmatrix_columns_within_split(
    x: &BitMatrix,
    train: &Bits,
    test: &Bits,
    seed: u64,
) -> BitMatrix {
    use rand::SeedableRng;
    use rand::seq::SliceRandom;
    use rand_chacha::ChaCha8Rng;
    use rayon::prelude::*;
    let n = x.cols;
    let mut perm: Vec<usize> = (0..n).collect();
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let tr_idx: Vec<usize> = train.iter_ones().collect();
    let mut tr_shuf = tr_idx.clone();
    tr_shuf.shuffle(&mut rng);
    for (&orig, &src) in tr_idx.iter().zip(tr_shuf.iter()) {
        perm[orig] = src;
    }
    let te_idx: Vec<usize> = test.iter_ones().collect();
    let mut te_shuf = te_idx.clone();
    te_shuf.shuffle(&mut rng);
    for (&orig, &src) in te_idx.iter().zip(te_shuf.iter()) {
        perm[orig] = src;
    }
    let words = x.words;
    let mut data = vec![0u64; x.rows * words];
    data.par_chunks_mut(words)
        .enumerate()
        .for_each(|(r, dst_row)| {
            let src_row = x.row(r);
            for (dst_c, &src_c) in perm.iter().enumerate() {
                if crate::bits::get(src_row, src_c) {
                    dst_row[dst_c >> 6] |= 1u64 << (dst_c & 63);
                }
            }
        });
    BitMatrix {
        rows: x.rows,
        cols: n,
        words,
        data,
    }
}

/// One inner-CV Stage-1 `b01` fit cached for guarded K31 residual screening:
/// `(inner_fit, inner_es, inner_val, base_margin)`.
type InnerStage1Fit = (Bits, Bits, Bits, Vec<f64>);

struct FoldCtx<'a> {
    x: &'a BitMatrix,
    program_x: Option<&'a BitMatrix>,
    program_b01_x: Option<&'a BitMatrix>,
    y: &'a Bits,
    value: &'a [f64],
    censor: &'a [Censor],
    lo: &'a [f64],
    hi: &'a [f64],
    min_support: u32,
    cfg: &'a EvalConfig,
    grouping: Option<&'a HoldoutGrouping<'a>>,
    tobit_re: Option<&'a TobitReInputs<'a>>,
}

#[derive(Clone, Copy)]
struct GroupedWant {
    grouped_holdout: bool,
    censored_screen: bool,
    aft: bool,
    aft_amr: bool,
    linear_aft_amr: bool,
    hetero_aft_amr: bool,
    amr_plus_k31_resid: bool,
    tobit: bool,
    tobit_amr: bool,
    tobit_re: bool,
    plate_clamped_sigma15_clip: bool,
    censoradmet_auglag: bool,
    oof_auglag_b1: bool,
    oof_auglag_ens_b1: bool,
    oof_auglag_ens_b01_origval: bool,
    oof_auglag_ens_b01: bool,
    oof_auglag_ens_b01_k31_guarded: bool,
    oof_auglag_ens_b01_k31_shuffled: bool,
}

impl GroupedWant {
    fn any(self) -> bool {
        self.grouped_holdout
            || self.censored_screen
            || self.aft
            || self.aft_amr
            || self.linear_aft_amr
            || self.hetero_aft_amr
            || self.amr_plus_k31_resid
            || self.tobit
            || self.tobit_amr
            || self.tobit_re
            || self.plate_clamped_sigma15_clip
            || self.censoradmet_auglag
            || self.oof_auglag_b1
            || self.oof_auglag_ens_b1
            || self.oof_auglag_ens_b01_origval
            || self.oof_auglag_ens_b01
            || self.oof_auglag_ens_b01_k31_guarded
            || self.oof_auglag_ens_b01_k31_shuffled
    }
}

/// Builds a dense fixed-effect design matrix `[1.0, x_std_1, ..., x_std_p]`
/// from binary rows `feats` of `cx`, computing standardization statistics
/// strictly on `fit_m` and dropping features constant on `fit_m`.
fn build_standardized_fixed_matrix(
    cx: &BitMatrix,
    fit_m: &Bits,
    feats: &[u32],
) -> (Vec<Vec<f64>>, usize) {
    let m_len = fit_m.count() as usize;
    let inv_m = if m_len == 0 { 0.0 } else { 1.0 / m_len as f64 };
    let mut kept: Vec<(u32, f64, f64)> = Vec::new();
    for &f in feats {
        let row = cx.row(f as usize);
        let count = crate::bits::and_count(row, fit_m.words()) as usize;
        if count == 0 || count == m_len {
            continue;
        }
        let mean = count as f64 * inv_m;
        let std = (mean * (1.0 - mean)).sqrt();
        if std <= 0.0 || !std.is_finite() {
            continue;
        }
        kept.push((f, mean, 1.0 / std));
    }
    let p = kept.len();
    let mut x_fixed = vec![vec![0.0; 1 + p]; cx.cols];
    for row_out in &mut x_fixed {
        row_out[0] = 1.0;
    }
    for (j, &(f, mean, inv_std)) in kept.iter().enumerate() {
        let row = cx.row(f as usize);
        let v0 = -mean * inv_std;
        let v1 = (1.0 - mean) * inv_std;
        for (i, row_out) in x_fixed.iter_mut().enumerate() {
            row_out[1 + j] = if crate::bits::get(row, i) { v1 } else { v0 };
        }
    }
    (x_fixed, p)
}

fn is_valid_tobit_l2(model: &tobit_mic::TobitL2Model) -> bool {
    model.converged
        && model.intercept.is_finite()
        && model.log_sigma.is_finite()
        && model.sigma.is_finite()
        && model.sigma > 0.0
        && model.weights.iter().all(|v| v.is_finite())
        && model.means.iter().all(|v| v.is_finite())
        && model.inv_stds.iter().all(|v| v.is_finite())
}

fn is_valid_tobit_re(model: &tobit_mic::CrossedReTobitModel) -> bool {
    let marginal = model.marginal_sigma();
    let s_res = &model.sigma_resid;
    model.converged
        && model.beta.iter().all(|v| v.is_finite())
        && model.u_site.iter().all(|v| v.is_finite())
        && model.v_lin.iter().all(|v| v.is_finite())
        && model.sigma_site.is_finite()
        && model.sigma_site >= 0.0
        && model.sigma_lineage.is_finite()
        && model.sigma_lineage >= 0.0
        && model.sigma_resid_pooled.is_finite()
        && model.sigma_resid_pooled > 0.0
        && !s_res.is_empty()
        && s_res.iter().all(|&s| s.is_finite() && s > 0.0)
        && marginal.is_finite()
        && marginal > 0.0
}

fn finite_on_mask(pred: &[f64], mask: &Bits) -> bool {
    mask.iter_ones().all(|i| pred[i].is_finite())
}

impl FoldCtx<'_> {
    fn fit_censored(
        &self,
        cx: &BitMatrix,
        fit_m: &Bits,
        val: &Bits,
        feats: &[u32],
        p: &GbtParams,
    ) -> (usize, Vec<f64>) {
        let obj = Objective::Censored {
            value: self.value,
            censor: self.censor,
        };
        let m = gbt::fit(cx, &obj, fit_m, val, feats, p);
        (m.trees.len(), m.margin(cx))
    }

    #[allow(clippy::too_many_arguments)]
    fn fit_grouped_arms(
        &self,
        train: &Bits,
        test: &Bits,
        f: usize,
        p: &GbtParams,
        want: GroupedWant,
        fold: &mut FoldFit,
        out: &mut PlanFit,
    ) {
        let (fit_m, val, holdout_info) = match mic_grouped_holdout(
            train,
            self.y,
            self.grouping,
            0.15,
            self.cfg.seed.wrapping_add(f as u64),
        ) {
            Ok(split) => split,
            Err(why) => {
                let msg = format!("fold {f}: {why}");
                if want.grouped_holdout {
                    out.grouped_holdout_unavailable = Some(msg.clone());
                }
                if want.censored_screen {
                    out.censored_screen_unavailable = Some(msg.clone());
                }
                if want.aft {
                    out.aft_unavailable = Some(msg.clone());
                }
                if want.aft_amr {
                    out.aft_amr_unavailable = Some(msg.clone());
                }
                if want.linear_aft_amr {
                    out.linear_aft_amr_unavailable = Some(msg.clone());
                }
                if want.hetero_aft_amr {
                    out.hetero_aft_amr_unavailable = Some(msg.clone());
                }
                if want.amr_plus_k31_resid {
                    out.amr_plus_k31_resid_unavailable = Some(msg.clone());
                }
                if want.tobit {
                    out.tobit_unavailable = Some(msg.clone());
                }
                if want.tobit_amr {
                    out.tobit_amr_unavailable = Some(msg.clone());
                }
                if want.tobit_re {
                    out.tobit_re_unavailable = Some(msg.clone());
                }
                if want.plate_clamped_sigma15_clip {
                    out.plate_clamped_sigma15_clip_unavailable = Some(msg.clone());
                }
                if want.censoradmet_auglag {
                    out.censoradmet_auglag_unavailable = Some(msg.clone());
                }
                if want.oof_auglag_b1 {
                    out.oof_auglag_b1_unavailable = Some(msg.clone());
                }
                if want.oof_auglag_ens_b1 {
                    out.oof_auglag_ens_b1_unavailable = Some(msg.clone());
                }
                if want.oof_auglag_ens_b01_origval {
                    out.oof_auglag_ens_b01_origval_unavailable = Some(msg.clone());
                }
                if want.oof_auglag_ens_b01 {
                    out.oof_auglag_ens_b01_unavailable = Some(msg.clone());
                }
                if want.oof_auglag_ens_b01_k31_guarded {
                    out.oof_auglag_ens_b01_k31_guarded_unavailable = Some(msg.clone());
                }
                if want.oof_auglag_ens_b01_k31_shuffled {
                    out.oof_auglag_ens_b01_k31_shuffled_unavailable = Some(msg);
                }
                return;
            }
        };
        let min_comp = (2 * self.min_support as usize).max(2);
        let tobit_re_uses_amr = want.tobit_re && self.program_x.is_some();
        let tobit_re_uses_k31 = want.tobit_re && self.program_x.is_none();
        let wave9a_or_v2 = want.plate_clamped_sigma15_clip
            || want.censoradmet_auglag
            || want.oof_auglag_b1
            || want.oof_auglag_ens_b1;
        let wave9a_uses_amr = wave9a_or_v2 && self.program_x.is_some();
        let wave9a_uses_k31 = wave9a_or_v2 && self.program_x.is_none();
        // Split BEFORE screening: candidates and feature screening read strictly `fit_m`.
        let fit_cx = (want.grouped_holdout
            || want.censored_screen
            || want.aft
            || want.amr_plus_k31_resid
            || want.tobit
            || tobit_re_uses_k31
            || wave9a_uses_k31)
            .then(|| training_candidates(self.x, &fit_m, self.min_support).0);
        if want.grouped_holdout {
            let cx = fit_cx.as_ref().unwrap();
            let feats = screen_regression(cx, self.value, &fit_m, self.cfg.screened_features);
            let (trees, pred) = self.fit_censored(cx, &fit_m, &val, &feats, p);
            fold.grouped_holdout = Some(GroupedFold {
                trees,
                candidates: cx.rows,
                holdout: holdout_info.clone(),
            });
            test.iter_ones()
                .for_each(|i| out.grouped_holdout[i] = Some(pred[i]));
        }
        let k31_screen = (want.censored_screen
            || want.aft
            || want.tobit
            || tobit_re_uses_k31
            || wave9a_uses_k31)
            .then(|| {
                let cx = fit_cx.as_ref().unwrap();
                screen_mic_censored(
                    cx,
                    self.value,
                    self.censor,
                    &fit_m,
                    self.cfg.screened_features,
                    min_comp,
                )
            });
        if want.censored_screen || want.aft {
            let cx = fit_cx.as_ref().unwrap();
            let (feats, screen_stats) = k31_screen.as_ref().unwrap();
            if want.censored_screen {
                let (trees, pred) = self.fit_censored(cx, &fit_m, &val, feats, p);
                fold.censored_screen = Some(CensoredScreenFold {
                    trees,
                    candidates: cx.rows,
                    holdout: holdout_info.clone(),
                    screen: screen_stats.clone(),
                });
                test.iter_ones()
                    .for_each(|i| out.censored_screen[i] = Some(pred[i]));
            }
            if want.aft {
                let mut best: Option<(f64, f64, usize, Vec<f64>)> = None;
                for &sigma in &AFT_SIGMAS {
                    let obj = Objective::AftInterval {
                        value: self.value,
                        censor: self.censor,
                        sigma,
                    };
                    let m = gbt::fit(cx, &obj, &fit_m, &val, feats, p);
                    let pred = m.margin(cx);
                    let val_nll = mean_interval_nll(&pred, self.value, self.censor, &val, sigma);
                    if val_nll.is_finite() && best.as_ref().is_none_or(|b| val_nll < b.1) {
                        best = Some((sigma, val_nll, m.trees.len(), pred));
                    }
                }
                match best {
                    Some((sigma, val_nll, trees, pred)) => {
                        let test_nll =
                            mean_interval_nll(&pred, self.value, self.censor, test, sigma);
                        fold.aft = Some(AftFold {
                            trees,
                            candidates: cx.rows,
                            sigma,
                            val_nll,
                            test_nll,
                            holdout: holdout_info.clone(),
                            screen: screen_stats.clone(),
                        });
                        test.iter_ones().for_each(|i| out.aft[i] = Some(pred[i]));
                    }
                    None => {
                        out.aft_unavailable = Some(format!(
                            "fold {f}'s AFT fits produced no finite validation NLL"
                        ));
                    }
                }
            }
        }
        if want.tobit {
            let cx = fit_cx.as_ref().unwrap();
            let (feats, screen_stats) = k31_screen.as_ref().unwrap();
            type TobitCandidate = (f64, f64, f64, usize, usize, bool, Vec<f64>);
            let mut best_tobit: Option<TobitCandidate> = None;
            for &lambda in &TOBIT_LAMBDAS {
                let model = tobit_mic::fit_tobit_l2(cx, self.lo, self.hi, &fit_m, feats, lambda);
                if !is_valid_tobit_l2(&model) {
                    continue;
                }
                let pred = model.predict_mu(cx);
                if !finite_on_mask(&pred, &val) {
                    continue;
                }
                let val_nll = model.mean_censored_nll(self.lo, self.hi, &pred, &val);
                if val_nll.is_finite() && best_tobit.as_ref().is_none_or(|b| val_nll < b.2) {
                    best_tobit = Some((
                        lambda,
                        model.sigma,
                        val_nll,
                        model.features.len(),
                        model.iterations,
                        model.converged,
                        pred,
                    ));
                }
            }
            match best_tobit {
                Some((lambda, sigma, val_nll, features_used, iterations, converged, pred)) => {
                    let test_finite = finite_on_mask(&pred, test);
                    let test_nll = if test_finite {
                        tobit_mic::mean_censored_nll(self.lo, self.hi, &pred, sigma, test)
                    } else {
                        f64::NAN
                    };
                    if !test_finite || !test_nll.is_finite() {
                        out.tobit_unavailable = Some(format!(
                            "fold {f}'s Tobit fit produced non-finite test output"
                        ));
                    } else {
                        let ea_1dil = tobit_mic::essential_agreement_1dil(
                            &pred,
                            self.value,
                            self.censor,
                            test,
                        );
                        let censored_rmse =
                            tobit_mic::censored_rmse_mic(&pred, self.value, self.censor, test);
                        let breakpoint_portability = fold.breakpoint.map_or_else(Vec::new, |bp| {
                            tobit_mic::evaluate_breakpoint_portability(
                                &pred,
                                sigma,
                                self.value,
                                self.censor,
                                test,
                                bp.r_above,
                                &BREAKPOINT_SHIFTS,
                            )
                        });
                        fold.tobit = Some(TobitFold {
                            candidates: cx.rows,
                            features_used,
                            lambda,
                            sigma,
                            iterations,
                            converged,
                            val_nll,
                            test_nll,
                            ea_1dil,
                            censored_rmse,
                            breakpoint_portability,
                            holdout: holdout_info.clone(),
                            screen: Some(screen_stats.clone()),
                        });
                        test.iter_ones().for_each(|i| out.tobit[i] = Some(pred[i]));
                    }
                }
                None => {
                    out.tobit_unavailable = Some(format!(
                        "fold {f}'s Tobit fits produced no converged finite model"
                    ));
                }
            }
        }
        let need_amr = want.aft_amr
            || want.linear_aft_amr
            || want.hetero_aft_amr
            || want.amr_plus_k31_resid
            || want.tobit_amr
            || tobit_re_uses_amr
            || wave9a_uses_amr;
        let amr_cx_opt = if need_amr {
            self.program_x
                .map(|px| training_candidates(px, &fit_m, self.min_support).0)
        } else {
            None
        };
        let re_fixed_cap = TOBIT_RE_MAX_FIXED.min(self.cfg.screened_features);
        let amr_screen = amr_cx_opt.as_ref().and_then(|amr_cx| {
            let need_amr_screen = want.aft_amr
                || want.amr_plus_k31_resid
                || wave9a_uses_amr
                || ((want.linear_aft_amr || want.hetero_aft_amr)
                    && amr_cx.rows > self.cfg.screened_features)
                || (want.tobit_amr && amr_cx.rows > self.cfg.screened_features)
                || (tobit_re_uses_amr && amr_cx.rows > re_fixed_cap);
            need_amr_screen.then(|| {
                screen_mic_censored(
                    amr_cx,
                    self.value,
                    self.censor,
                    &fit_m,
                    self.cfg.screened_features,
                    min_comp,
                )
            })
        });
        if let Some(amr_cx) = amr_cx_opt.as_ref() {
            if want.aft_amr || want.amr_plus_k31_resid {
                let (amr_feats, amr_screen_stats) = amr_screen.as_ref().unwrap();
                let mut best_amr: Option<(f64, f64, usize, Vec<f64>)> = None;
                for &sigma in &AFT_SIGMAS {
                    let obj = Objective::AftInterval {
                        value: self.value,
                        censor: self.censor,
                        sigma,
                    };
                    let m = gbt::fit(amr_cx, &obj, &fit_m, &val, amr_feats, p);
                    let pred = m.margin(amr_cx);
                    let val_nll = mean_interval_nll(&pred, self.value, self.censor, &val, sigma);
                    if val_nll.is_finite() && best_amr.as_ref().is_none_or(|b| val_nll < b.1) {
                        best_amr = Some((sigma, val_nll, m.trees.len(), pred));
                    }
                }
                if want.aft_amr {
                    match &best_amr {
                        Some((sigma, val_nll, trees, pred)) => {
                            let test_nll =
                                mean_interval_nll(pred, self.value, self.censor, test, *sigma);
                            fold.aft_amr = Some(AftAmrFold {
                                trees: *trees,
                                candidates: amr_cx.rows,
                                sigma: *sigma,
                                val_nll: *val_nll,
                                test_nll,
                                holdout: holdout_info.clone(),
                                screen: amr_screen_stats.clone(),
                            });
                            test.iter_ones()
                                .for_each(|i| out.aft_amr[i] = Some(pred[i]));
                        }
                        None => {
                            out.aft_amr_unavailable = Some(format!(
                                "fold {f}'s AFT-AMR fits produced no finite validation NLL"
                            ));
                        }
                    }
                }
                if want.amr_plus_k31_resid {
                    match best_amr {
                        Some((base_sigma, base_val_nll, base_trees, base_margin)) => {
                            // Freeze Stage-1 `base_margin` and `base_sigma` before touching K31.
                            let k31_cx = fit_cx.as_ref().unwrap();
                            let k31_feats = gbt::screen_aft_residuals(
                                k31_cx,
                                self.value,
                                self.censor,
                                &base_margin,
                                base_sigma,
                                &fit_m,
                                p.lambda,
                                p.min_child_weight,
                                self.cfg.screened_features,
                            );
                            let resid_params = GbtParams {
                                seed: p.seed.wrapping_add(1_000_003),
                                ..*p
                            };
                            let resid_obj = Objective::AftInterval {
                                value: self.value,
                                censor: self.censor,
                                sigma: base_sigma,
                            };
                            let m_resid = gbt::fit_with_init_margin(
                                k31_cx,
                                &resid_obj,
                                &fit_m,
                                &val,
                                &k31_feats,
                                &resid_params,
                                &base_margin,
                            );
                            let pred = m_resid.margin_from(k31_cx, &base_margin);
                            let val_nll =
                                mean_interval_nll(&pred, self.value, self.censor, &val, base_sigma);
                            if val_nll.is_finite() {
                                let test_nll = mean_interval_nll(
                                    &pred,
                                    self.value,
                                    self.censor,
                                    test,
                                    base_sigma,
                                );
                                fold.amr_plus_k31_resid = Some(ResidualAftFold {
                                    base_arm: "aft-amr".to_string(),
                                    base_trees,
                                    residual_trees: m_resid.trees.len(),
                                    base_candidates: amr_cx.rows,
                                    k31_candidates: k31_cx.rows,
                                    sigma: base_sigma,
                                    base_val_nll,
                                    val_nll,
                                    test_nll,
                                    holdout: holdout_info.clone(),
                                    base_screen: amr_screen_stats.clone(),
                                });
                                test.iter_ones()
                                    .for_each(|i| out.amr_plus_k31_resid[i] = Some(pred[i]));
                            } else {
                                out.amr_plus_k31_resid_unavailable = Some(format!(
                                    "fold {f}'s residual AFT fit produced non-finite validation NLL"
                                ));
                            }
                        }
                        None => {
                            out.amr_plus_k31_resid_unavailable = Some(format!(
                                "fold {f}'s Stage-1 AFT-AMR fits produced no finite validation NLL"
                            ));
                        }
                    }
                }
            }
            if want.linear_aft_amr {
                let lin_feats: Vec<u32> = if amr_cx.rows > self.cfg.screened_features {
                    amr_screen.as_ref().unwrap().0.clone()
                } else {
                    (0..amr_cx.rows as u32).collect()
                };
                let mut best_lin: Option<(f64, f64, f64, usize, usize, Vec<f64>)> = None;
                for &sigma in &AFT_SIGMAS {
                    for &lambda in &AFT_LINEAR_LAMBDAS {
                        let model = mic_aft_linear::fit_linear_aft(
                            amr_cx,
                            self.value,
                            self.censor,
                            &fit_m,
                            &lin_feats,
                            sigma,
                            lambda,
                        );
                        let pred = model.predict(amr_cx);
                        let val_nll =
                            mean_interval_nll(&pred, self.value, self.censor, &val, sigma);
                        if val_nll.is_finite() && best_lin.as_ref().is_none_or(|b| val_nll < b.2) {
                            best_lin = Some((
                                sigma,
                                lambda,
                                val_nll,
                                model.features.len(),
                                model.iterations,
                                pred,
                            ));
                        }
                    }
                }
                match best_lin {
                    Some((sigma, lambda, val_nll, features_used, iterations, pred)) => {
                        let test_nll =
                            mean_interval_nll(&pred, self.value, self.censor, test, sigma);
                        fold.linear_aft_amr = Some(LinearAftAmrFold {
                            candidates: amr_cx.rows,
                            features_used,
                            sigma,
                            lambda,
                            iterations,
                            val_nll,
                            test_nll,
                            holdout: holdout_info.clone(),
                        });
                        test.iter_ones()
                            .for_each(|i| out.linear_aft_amr[i] = Some(pred[i]));
                    }
                    None => {
                        out.linear_aft_amr_unavailable = Some(format!(
                            "fold {f}'s linear AFT-AMR fits produced no finite validation NLL"
                        ));
                    }
                }
            }
            if want.tobit_amr {
                let (amr_feats, amr_screen_stats): (Vec<u32>, Option<CensoredScreenStats>) =
                    if amr_cx.rows > self.cfg.screened_features {
                        let (fs, st) = amr_screen.as_ref().unwrap();
                        (fs.clone(), Some(st.clone()))
                    } else {
                        ((0..amr_cx.rows as u32).collect(), None)
                    };
                type TobitAmrCandidate = (f64, f64, f64, usize, usize, bool, Vec<f64>);
                let mut best_tobit_amr: Option<TobitAmrCandidate> = None;
                for &lambda in &TOBIT_LAMBDAS {
                    let model = tobit_mic::fit_tobit_l2(
                        amr_cx, self.lo, self.hi, &fit_m, &amr_feats, lambda,
                    );
                    if !is_valid_tobit_l2(&model) {
                        continue;
                    }
                    let pred = model.predict_mu(amr_cx);
                    if !finite_on_mask(&pred, &val) {
                        continue;
                    }
                    let val_nll = model.mean_censored_nll(self.lo, self.hi, &pred, &val);
                    if val_nll.is_finite() && best_tobit_amr.as_ref().is_none_or(|b| val_nll < b.2)
                    {
                        best_tobit_amr = Some((
                            lambda,
                            model.sigma,
                            val_nll,
                            model.features.len(),
                            model.iterations,
                            model.converged,
                            pred,
                        ));
                    }
                }
                match best_tobit_amr {
                    Some((lambda, sigma, val_nll, features_used, iterations, converged, pred)) => {
                        let test_finite = finite_on_mask(&pred, test);
                        let test_nll = if test_finite {
                            tobit_mic::mean_censored_nll(self.lo, self.hi, &pred, sigma, test)
                        } else {
                            f64::NAN
                        };
                        if !test_finite || !test_nll.is_finite() {
                            out.tobit_amr_unavailable = Some(format!(
                                "fold {f}'s Tobit-AMR fit produced non-finite test output"
                            ));
                        } else {
                            let ea_1dil = tobit_mic::essential_agreement_1dil(
                                &pred,
                                self.value,
                                self.censor,
                                test,
                            );
                            let censored_rmse =
                                tobit_mic::censored_rmse_mic(&pred, self.value, self.censor, test);
                            let breakpoint_portability =
                                fold.breakpoint.map_or_else(Vec::new, |bp| {
                                    tobit_mic::evaluate_breakpoint_portability(
                                        &pred,
                                        sigma,
                                        self.value,
                                        self.censor,
                                        test,
                                        bp.r_above,
                                        &BREAKPOINT_SHIFTS,
                                    )
                                });
                            fold.tobit_amr = Some(TobitFold {
                                candidates: amr_cx.rows,
                                features_used,
                                lambda,
                                sigma,
                                iterations,
                                converged,
                                val_nll,
                                test_nll,
                                ea_1dil,
                                censored_rmse,
                                breakpoint_portability,
                                holdout: holdout_info.clone(),
                                screen: amr_screen_stats,
                            });
                            test.iter_ones()
                                .for_each(|i| out.tobit_amr[i] = Some(pred[i]));
                        }
                    }
                    None => {
                        out.tobit_amr_unavailable = Some(format!(
                            "fold {f}'s Tobit-AMR fits produced no converged finite model"
                        ));
                    }
                }
            }
            if want.hetero_aft_amr {
                let het_feats: Vec<u32> = if amr_cx.rows > self.cfg.screened_features {
                    amr_screen.as_ref().unwrap().0.clone()
                } else {
                    (0..amr_cx.rows as u32).collect()
                };
                let (model, val_nll) = mic_aft_hetero::select_and_fit_hetero_aft(
                    amr_cx,
                    self.value,
                    self.censor,
                    train,
                    &fit_m,
                    &val,
                    &het_feats,
                );
                let test_nll = model.mean_nll(amr_cx, self.value, self.censor, test);
                let (pred_mu, pred_sig) = model.predict_mu_sigma(amr_cx);
                let preds_valid = val_nll.is_finite()
                    && test_nll.is_finite()
                    && test.iter_ones().all(|i| {
                        pred_mu[i].is_finite() && pred_sig[i].is_finite() && pred_sig[i] > 0.0
                    });
                if preds_valid {
                    let mut sig_sum = 0.0;
                    let mut sig_n = 0usize;
                    for i in test.iter_ones() {
                        out.hetero_aft_amr[i] = Some(pred_mu[i]);
                        out.hetero_aft_amr_sigma[i] = Some(pred_sig[i]);
                        sig_sum += pred_sig[i];
                        sig_n += 1;
                    }
                    fold.hetero_aft_amr = Some(HeteroAftAmrFold {
                        candidates: amr_cx.rows,
                        features_used: model.features.len(),
                        lambda_mu: model.lambda_mu,
                        lambda_sigma: model.lambda_sigma,
                        iterations: model.iterations,
                        val_nll,
                        test_nll,
                        mean_test_sigma: if sig_n == 0 {
                            0.0
                        } else {
                            sig_sum / sig_n as f64
                        },
                        holdout: holdout_info.clone(),
                    });
                } else {
                    out.hetero_aft_amr_unavailable = Some(format!(
                        "fold {f}'s hetero AFT-AMR fit produced non-finite NLL or non-positive scale"
                    ));
                }
            }
        }
        if want.tobit_re {
            let (src_cx, re_feats, re_screen_stats): (
                &BitMatrix,
                Vec<u32>,
                Option<CensoredScreenStats>,
            ) = if let Some(amr_cx) = amr_cx_opt.as_ref() {
                if amr_cx.rows > re_fixed_cap {
                    let (fs, st) = amr_screen.as_ref().unwrap();
                    let k = fs.len().min(re_fixed_cap);
                    (amr_cx, fs[..k].to_vec(), Some(st.clone()))
                } else {
                    (amr_cx, (0..amr_cx.rows as u32).collect(), None)
                }
            } else {
                let cx = fit_cx.as_ref().unwrap();
                let (fs, st) = k31_screen.as_ref().unwrap();
                let k = fs.len().min(re_fixed_cap);
                (cx, fs[..k].to_vec(), Some(st.clone()))
            };

            let (x_fixed, features_used) =
                build_standardized_fixed_matrix(src_cx, &fit_m, &re_feats);
            let n = self.x.cols;
            let site_ids: Vec<usize> = if let Some(s) = self.tobit_re.and_then(|r| r.site_ids) {
                s.to_vec()
            } else if let Some(g) = self.grouping.filter(|g| g.primary_unit == "study") {
                g.primary.iter().map(|&id| id as usize).collect()
            } else {
                vec![0; n]
            };
            let lineage_ids: Vec<usize> = if let Some(l) = self.tobit_re.and_then(|r| r.lineage_ids)
            {
                l.to_vec()
            } else if let Some(g) = self.grouping {
                if let Some(lin) = g.lineages {
                    lin.iter().map(|&id| id as usize).collect()
                } else if g.primary_unit == "lineage" {
                    g.primary.iter().map(|&id| id as usize).collect()
                } else {
                    vec![0; n]
                }
            } else {
                vec![0; n]
            };
            let quality_codes: Vec<usize> =
                if let Some(q) = self.tobit_re.and_then(|r| r.quality_codes) {
                    q.to_vec()
                } else {
                    vec![0; n]
                };

            let m_fit = fit_m.count().max(1) as f64;
            let mut best_re: Option<(f64, f64, tobit_mic::CrossedReTobitModel, Vec<f64>)> = None;
            for &lambda in &TOBIT_LAMBDAS {
                let re_cfg = CrossedReConfig {
                    fixed_ridge: lambda * m_fit,
                    unpenalized_intercept: true,
                    collinear_ridge: false,
                    ..Default::default()
                };
                let model = tobit_mic::fit_tobit_re_crossed_with_config(
                    &x_fixed,
                    self.lo,
                    self.hi,
                    &site_ids,
                    &lineage_ids,
                    &quality_codes,
                    &fit_m,
                    &re_cfg,
                );
                if !is_valid_tobit_re(&model) {
                    continue;
                }
                let pred = model.predict_population_mu(&x_fixed);
                if !finite_on_mask(&pred, &val) {
                    continue;
                }
                let val_nll = if model.sigma_resid.len() > 1 {
                    let sigmas: Vec<f64> = quality_codes
                        .iter()
                        .map(|&q| model.marginal_sigma_for_quality(q))
                        .collect();
                    tobit_mic::mean_censored_nll_heteroskedastic(
                        self.lo, self.hi, &pred, &sigmas, &val,
                    )
                } else {
                    tobit_mic::mean_censored_nll(
                        self.lo,
                        self.hi,
                        &pred,
                        model.marginal_sigma(),
                        &val,
                    )
                };
                if val_nll.is_finite() && best_re.as_ref().is_none_or(|b| val_nll < b.1) {
                    best_re = Some((lambda, val_nll, model, pred));
                }
            }
            match best_re {
                Some((lambda, val_nll, model, pred)) => {
                    let sigma_marg = model.marginal_sigma();
                    let test_finite = finite_on_mask(&pred, test);
                    let test_nll = if !test_finite {
                        f64::NAN
                    } else if model.sigma_resid.len() > 1 {
                        let sigmas: Vec<f64> = quality_codes
                            .iter()
                            .map(|&q| model.marginal_sigma_for_quality(q))
                            .collect();
                        tobit_mic::mean_censored_nll_heteroskedastic(
                            self.lo, self.hi, &pred, &sigmas, test,
                        )
                    } else {
                        tobit_mic::mean_censored_nll(self.lo, self.hi, &pred, sigma_marg, test)
                    };
                    if !test_finite || !test_nll.is_finite() {
                        out.tobit_re_unavailable = Some(format!(
                            "fold {f}'s Tobit-RE fit produced non-finite test output"
                        ));
                    } else {
                        let ea_1dil = tobit_mic::essential_agreement_1dil(
                            &pred,
                            self.value,
                            self.censor,
                            test,
                        );
                        let censored_rmse =
                            tobit_mic::censored_rmse_mic(&pred, self.value, self.censor, test);
                        let breakpoint_portability = fold.breakpoint.map_or_else(Vec::new, |bp| {
                            tobit_mic::evaluate_breakpoint_portability(
                                &pred,
                                sigma_marg,
                                self.value,
                                self.censor,
                                test,
                                bp.r_above,
                                &BREAKPOINT_SHIFTS,
                            )
                        });
                        fold.tobit_re = Some(TobitReFold {
                            candidates: src_cx.rows,
                            features_used,
                            lambda,
                            sigma: sigma_marg,
                            sigma_site: model.sigma_site,
                            sigma_lineage: model.sigma_lineage,
                            site_at_boundary: model.site_at_boundary,
                            lineage_at_boundary: model.lineage_at_boundary,
                            sigma_resid: model.sigma_resid,
                            quality_counts: model.quality_counts,
                            quality_pooled: model.quality_pooled,
                            site_icc: model.site_icc,
                            lineage_icc: model.lineage_icc,
                            n_sites_fit: model.site_levels.len(),
                            n_lineages_fit: model.lineage_levels.len(),
                            iterations: model.iters,
                            converged: model.converged,
                            aliasing_warning: model.aliasing_warning,
                            collinear_fixed_warning: model.collinear_fixed_warning,
                            val_nll,
                            test_nll,
                            ea_1dil,
                            censored_rmse,
                            breakpoint_portability,
                            holdout: holdout_info.clone(),
                            screen: re_screen_stats,
                        });
                        test.iter_ones()
                            .for_each(|i| out.tobit_re[i] = Some(pred[i]));
                    }
                }
                None => {
                    out.tobit_re_unavailable = Some(format!(
                        "fold {f}'s Tobit-RE fits produced no converged finite model"
                    ));
                }
            }
        }
        // Wave 9A & Area 4B-v2 opt-in arms: Dual-Head `plate-clamped-sigma15-clip`,
        // `censoradmet-auglag`, and `oof-auglag-b1`.
        if wave9a_or_v2 {
            let (src_cx, src_feats, src_screen_stats) = if wave9a_uses_amr {
                let cx = amr_cx_opt.as_ref().unwrap();
                let (fs, st) = amr_screen.as_ref().unwrap();
                (cx, fs.as_slice(), st.clone())
            } else {
                let cx = fit_cx.as_ref().unwrap();
                let (fs, st) = k31_screen.as_ref().unwrap();
                (cx, fs.as_slice(), st.clone())
            };
            if want.plate_clamped_sigma15_clip {
                let mut best_pc: Option<(f64, f64, usize, Vec<f64>)> = None;
                for &sigma in &AFT_SIGMAS {
                    let obj = Objective::AftInterval {
                        value: self.value,
                        censor: self.censor,
                        sigma,
                    };
                    let m = gbt::fit(src_cx, &obj, &fit_m, &val, src_feats, p);
                    let pred = m.margin(src_cx);
                    let val_nll = mean_interval_nll(&pred, self.value, self.censor, &val, sigma);
                    if val_nll.is_finite() && best_pc.as_ref().is_none_or(|b| val_nll < b.1) {
                        best_pc = Some((sigma, val_nll, m.trees.len(), pred));
                    }
                }
                match best_pc {
                    Some((sigma, val_nll_latent, trees, pred_latent)) => {
                        let bounds = gbt::compute_guarded_plate_bounds(
                            self.value,
                            self.censor,
                            train,
                            fold.breakpoint.map(|b| b.r_above),
                        );
                        let test_nll_latent =
                            mean_interval_nll(&pred_latent, self.value, self.censor, test, sigma);
                        if !test_nll_latent.is_finite() {
                            out.plate_clamped_sigma15_clip_unavailable = Some(format!(
                                "fold {f}'s dual-head plate-clamped AFT fit produced a non-finite test interval NLL"
                            ));
                        } else {
                            let mut disagreements = 0usize;
                            for i in test.iter_ones() {
                                let dh = bounds.dual_head_predict(pred_latent[i], sigma);
                                if let Some(bp) = fold.breakpoint
                                    && dh.clinical_resistant(bp.r_above)
                                        != dh.clamped_clinical_resistant(bp.r_above)
                                {
                                    disagreements += 1;
                                }
                                out.plate_clamped_sigma15_latent[i] = Some(dh.mu_latent);
                                out.plate_clamped_sigma15_clip[i] = Some(dh.mu_point_clamped);
                            }
                            fold.plate_clamped_sigma15_clip = Some(PlateClampedFold {
                                trees,
                                candidates: src_cx.rows,
                                sigma,
                                l_plate: bounds.l_plate,
                                u_plate: bounds.u_plate,
                                val_nll_latent,
                                test_nll_latent,
                                clinical_disagreements_vs_latent: disagreements,
                                holdout: holdout_info.clone(),
                                screen: src_screen_stats.clone(),
                            });
                        }
                    }
                    None => {
                        out.plate_clamped_sigma15_clip_unavailable = Some(format!(
                            "fold {f}'s dual-head plate-clamped AFT fits produced no finite validation NLL"
                        ));
                    }
                }
            }
            if want.censoradmet_auglag || want.oof_auglag_b1 {
                let censored_mae = |pred: &[f64], mask: &Bits| -> f64 {
                    let (mut sum, mut count) = (0.0, 0usize);
                    for i in mask.iter_ones() {
                        let err = match self.censor[i] {
                            Censor::Exact => (pred[i] - self.value[i]).abs(),
                            Censor::AtMost => (pred[i] - self.value[i]).max(0.0),
                            Censor::Above => ((self.value[i] + 1.0) - pred[i]).max(0.0),
                        };
                        sum += err;
                        count += 1;
                    }
                    if count == 0 {
                        f64::INFINITY
                    } else {
                        sum / count as f64
                    }
                };
                let mut best_al: Option<(f64, f64, usize, Vec<f64>)> = None;
                for &lambda_cens in &gbt::AUGLAG_LAMBDAS {
                    let obj = Objective::AugLagCensored {
                        value: self.value,
                        censor: self.censor,
                        w_exact: gbt::AUGLAG_W_EXACT,
                        lambda_cens,
                    };
                    let m = gbt::fit(src_cx, &obj, &fit_m, &val, src_feats, p);
                    let pred = m.margin(src_cx);
                    let val_cmae = censored_mae(&pred, &val);
                    if val_cmae.is_finite() && best_al.as_ref().is_none_or(|b| val_cmae < b.1) {
                        best_al = Some((lambda_cens, val_cmae, m.trees.len(), pred));
                    }
                }
                if want.censoradmet_auglag {
                    match &best_al {
                        Some((lambda_cens, val_censored_mae, trees, pred)) => {
                            fold.censoradmet_auglag = Some(AugLagFold {
                                trees: *trees,
                                candidates: src_cx.rows,
                                w_exact: gbt::AUGLAG_W_EXACT,
                                lambda_cens: *lambda_cens,
                                val_censored_mae: *val_censored_mae,
                                holdout: holdout_info.clone(),
                                screen: src_screen_stats.clone(),
                            });
                            test.iter_ones()
                                .for_each(|i| out.censoradmet_auglag[i] = Some(pred[i]));
                        }
                        None => {
                            out.censoradmet_auglag_unavailable = Some(format!(
                                "fold {f}'s censoradmet-auglag fits produced no finite validation error"
                            ));
                        }
                    }
                }
                if want.oof_auglag_b1 {
                    match best_al {
                        Some((lambda_cens, val_censored_mae, trees, pred_latent)) => {
                            let raw_x = self.program_x.unwrap_or(self.x);
                            let feature_source = if self.program_x.is_some() {
                                "block1_program"
                            } else {
                                "k31_fallback"
                            };
                            let oof_seed =
                                self.cfg.seed.wrapping_add(f as u64).wrapping_add(70_003);
                            match calibrate_auglag_inner_oof_sigma(
                                raw_x,
                                self.y,
                                self.value,
                                self.censor,
                                train,
                                self.min_support,
                                self.cfg,
                                self.grouping,
                                p,
                                gbt::AUGLAG_W_EXACT,
                                lambda_cens,
                                oof_seed,
                            ) {
                                Ok((sigma, oof_exact_rows, oof_exact_nll, _, oof_grouping)) => {
                                    let bounds = gbt::compute_guarded_plate_bounds(
                                        self.value,
                                        self.censor,
                                        train,
                                        fold.breakpoint.map(|b| b.r_above),
                                    );
                                    let test_nll_latent = mean_interval_nll(
                                        &pred_latent,
                                        self.value,
                                        self.censor,
                                        test,
                                        sigma,
                                    );
                                    let test_nll_exact_latent = mean_exact_interval_nll(
                                        &pred_latent,
                                        self.value,
                                        self.censor,
                                        test,
                                        sigma,
                                    );
                                    if !test_nll_latent.is_finite() || !sigma.is_finite() {
                                        out.oof_auglag_b1_unavailable = Some(format!(
                                            "fold {f}'s oof-auglag-b1 fit produced a non-finite sigma or test interval NLL"
                                        ));
                                    } else {
                                        let mut disagreements = 0usize;
                                        for i in test.iter_ones() {
                                            let dh =
                                                bounds.dual_head_predict(pred_latent[i], sigma);
                                            if let Some(bp) = fold.breakpoint
                                                && dh.clinical_resistant(bp.r_above)
                                                    != dh.clamped_clinical_resistant(bp.r_above)
                                            {
                                                disagreements += 1;
                                            }
                                            out.oof_auglag_b1_latent[i] = Some(dh.mu_latent);
                                            out.oof_auglag_b1[i] = Some(dh.mu_point_clamped);
                                        }
                                        fold.oof_auglag_b1 = Some(OofAugLagB1Fold {
                                            trees,
                                            candidates: src_cx.rows,
                                            feature_source: feature_source.to_string(),
                                            w_exact: gbt::AUGLAG_W_EXACT,
                                            lambda_cens,
                                            val_censored_mae,
                                            sigma,
                                            oof_exact_rows,
                                            oof_exact_nll: oof_exact_nll
                                                .is_finite()
                                                .then_some(oof_exact_nll),
                                            oof_grouping,
                                            l_plate: bounds.l_plate,
                                            u_plate: bounds.u_plate,
                                            test_nll_latent,
                                            test_nll_exact_latent,
                                            clinical_disagreements_vs_latent: disagreements,
                                            holdout: holdout_info.clone(),
                                            screen: src_screen_stats.clone(),
                                        });
                                    }
                                }
                                Err(why) => {
                                    out.oof_auglag_b1_unavailable = Some(format!(
                                        "fold {f}'s oof-auglag-b1 inner-OOF calibration failed: {why}"
                                    ));
                                }
                            }
                        }
                        None => {
                            out.oof_auglag_b1_unavailable = Some(format!(
                                "fold {f}'s oof-auglag-b1 fits produced no finite validation error"
                            ));
                        }
                    }
                }
            }
            if want.oof_auglag_ens_b1 {
                let mut best_ens: Option<(f64, ThreeHeadEnsembleFit)> = None;
                for &lambda_cens in &gbt::AUGLAG_LAMBDAS {
                    let ens = fit_three_head_ensemble(
                        src_cx,
                        self.value,
                        self.censor,
                        &fit_m,
                        &val,
                        src_feats,
                        p,
                        lambda_cens,
                    );
                    if ens.val_score.is_finite()
                        && best_ens
                            .as_ref()
                            .is_none_or(|b| ens.val_score < b.1.val_score)
                    {
                        best_ens = Some((lambda_cens, ens));
                    }
                }
                match best_ens {
                    Some((lambda_cens, ens)) => {
                        let raw_x = self.program_x.unwrap_or(self.x);
                        let feature_source = if self.program_x.is_some() {
                            "block1_program"
                        } else {
                            "k31_fallback"
                        };
                        let oof_seed = self.cfg.seed.wrapping_add(f as u64).wrapping_add(70_003);
                        match calibrate_auglag_ens_inner_oof_sigma(
                            raw_x,
                            self.y,
                            self.value,
                            self.censor,
                            train,
                            self.min_support,
                            self.cfg,
                            self.grouping,
                            p,
                            lambda_cens,
                            oof_seed,
                        ) {
                            Ok((oof_sigma, oof_exact_rows, oof_exact_nll, _, oof_grouping)) => {
                                let bounds = gbt::compute_guarded_plate_bounds(
                                    self.value,
                                    self.censor,
                                    train,
                                    fold.breakpoint.map(|b| b.r_above),
                                );
                                let test_nll_latent = mean_interval_nll(
                                    &ens.pred,
                                    self.value,
                                    self.censor,
                                    test,
                                    oof_sigma,
                                );
                                let test_nll_exact_latent = mean_exact_interval_nll(
                                    &ens.pred,
                                    self.value,
                                    self.censor,
                                    test,
                                    oof_sigma,
                                );
                                if !test_nll_latent.is_finite() || !oof_sigma.is_finite() {
                                    out.oof_auglag_ens_b1_unavailable = Some(format!(
                                        "fold {f}'s oof-auglag-ens-b1 fit produced a non-finite sigma or test interval NLL"
                                    ));
                                } else {
                                    let mut disagreements = 0usize;
                                    for i in test.iter_ones() {
                                        let dh = bounds.dual_head_predict(ens.pred[i], oof_sigma);
                                        if let Some(bp) = fold.breakpoint
                                            && dh.clinical_resistant(bp.r_above)
                                                != dh.clamped_clinical_resistant(bp.r_above)
                                        {
                                            disagreements += 1;
                                        }
                                        out.oof_auglag_ens_b1_latent[i] = Some(dh.mu_latent);
                                        out.oof_auglag_ens_b1[i] = Some(dh.mu_point_clamped);
                                    }
                                    let trees: usize = ens.head_trees.iter().sum();
                                    fold.oof_auglag_ens_b1 = Some(OofAugLagEnsB1Fold {
                                        head_trees: ens.head_trees,
                                        trees,
                                        head_weights: ens.head_weights,
                                        candidates: src_cx.rows,
                                        feature_source: feature_source.to_string(),
                                        w_exact: gbt::AUGLAG_W_EXACT,
                                        pseudo_huber_delta: gbt::PSEUDO_HUBER_DELTA,
                                        l1_eps: gbt::L1_CENSORED_EPS,
                                        lambda_cens,
                                        val_exact_anchored_loss: ens.val_score,
                                        val_exact_mae: ens.val_exact_mae,
                                        val_cens_violation: ens.val_cens_violation,
                                        oof_sigma,
                                        oof_exact_rows,
                                        oof_exact_nll: oof_exact_nll
                                            .is_finite()
                                            .then_some(oof_exact_nll),
                                        oof_grouping,
                                        l_plate: bounds.l_plate,
                                        u_plate: bounds.u_plate,
                                        test_nll_latent,
                                        test_nll_exact_latent,
                                        clinical_disagreements_vs_latent: disagreements,
                                        holdout: holdout_info.clone(),
                                        screen: src_screen_stats,
                                    });
                                }
                            }
                            Err(why) => {
                                out.oof_auglag_ens_b1_unavailable = Some(format!(
                                    "fold {f}'s oof-auglag-ens-b1 inner-OOF calibration failed: {why}"
                                ));
                            }
                        }
                    }
                    None => {
                        out.oof_auglag_ens_b1_unavailable = Some(format!(
                            "fold {f}'s oof-auglag-ens-b1 fits produced no finite validation error"
                        ));
                    }
                }
            }
        }
        // Wave 2B Upgrade 1: Block-0 + Block-1 (`b01`) and 1-SE guarded CMH K31 residual
        let want_b01_any = want.oof_auglag_ens_b01_origval
            || want.oof_auglag_ens_b01
            || want.oof_auglag_ens_b01_k31_guarded
            || want.oof_auglag_ens_b01_k31_shuffled;
        if want_b01_any {
            let b01_raw_x = self.program_b01_x.or(self.program_x).unwrap_or(self.x);
            let b01_source = if self.program_b01_x.is_some() {
                "block0_block1_program"
            } else if self.program_x.is_some() {
                "block1_program_fallback"
            } else {
                "k31_fallback"
            };
            let b01_cx = training_candidates(b01_raw_x, &fit_m, self.min_support).0;
            let (b01_feats, b01_screen_stats) = screen_mic_censored(
                &b01_cx,
                self.value,
                self.censor,
                &fit_m,
                self.cfg.screened_features,
                min_comp,
            );
            let bounds = gbt::compute_guarded_plate_bounds(
                self.value,
                self.censor,
                train,
                fold.breakpoint.map(|b| b.r_above),
            );
            let oof_seed = self.cfg.seed.wrapping_add(f as u64).wrapping_add(70_003);

            // (c0) Ablation: b01 features with original 0.25 censored validation weight & exact-only sigma
            if want.oof_auglag_ens_b01_origval {
                let mut best_ov: Option<(f64, ThreeHeadEnsembleFit)> = None;
                for &lambda_cens in &gbt::AUGLAG_LAMBDAS {
                    let ens = fit_three_head_ensemble(
                        &b01_cx,
                        self.value,
                        self.censor,
                        &fit_m,
                        &val,
                        &b01_feats,
                        p,
                        lambda_cens,
                    );
                    if ens.val_score.is_finite()
                        && best_ov
                            .as_ref()
                            .is_none_or(|b| ens.val_score < b.1.val_score)
                    {
                        best_ov = Some((lambda_cens, ens));
                    }
                }
                if let Some((lambda_cens, ens)) = best_ov {
                    match calibrate_auglag_ens_inner_oof_sigma(
                        b01_raw_x,
                        self.y,
                        self.value,
                        self.censor,
                        train,
                        self.min_support,
                        self.cfg,
                        self.grouping,
                        p,
                        lambda_cens,
                        oof_seed,
                    ) {
                        Ok((oof_sigma, oof_exact_rows, oof_exact_nll, _, oof_grouping)) => {
                            let test_nll_latent = mean_interval_nll(
                                &ens.pred,
                                self.value,
                                self.censor,
                                test,
                                oof_sigma,
                            );
                            let test_nll_exact_latent = mean_exact_interval_nll(
                                &ens.pred,
                                self.value,
                                self.censor,
                                test,
                                oof_sigma,
                            );
                            let mut disagreements = 0usize;
                            for i in test.iter_ones() {
                                let dh = bounds.dual_head_predict(ens.pred[i], oof_sigma);
                                if let Some(bp) = fold.breakpoint
                                    && dh.clinical_resistant(bp.r_above)
                                        != dh.clamped_clinical_resistant(bp.r_above)
                                {
                                    disagreements += 1;
                                }
                                out.oof_auglag_ens_b01_origval_latent[i] = Some(dh.mu_latent);
                                out.oof_auglag_ens_b01_origval[i] = Some(dh.mu_point_clamped);
                            }
                            fold.oof_auglag_ens_b01_origval = Some(OofAugLagEnsB1Fold {
                                head_trees: ens.head_trees,
                                trees: ens.head_trees.iter().sum(),
                                head_weights: ens.head_weights,
                                candidates: b01_cx.rows,
                                feature_source: b01_source.to_string(),
                                w_exact: gbt::AUGLAG_W_EXACT,
                                pseudo_huber_delta: gbt::PSEUDO_HUBER_DELTA,
                                l1_eps: gbt::L1_CENSORED_EPS,
                                lambda_cens,
                                val_exact_anchored_loss: ens.val_score,
                                val_exact_mae: ens.val_exact_mae,
                                val_cens_violation: ens.val_cens_violation,
                                oof_sigma,
                                oof_exact_rows,
                                oof_exact_nll: oof_exact_nll.is_finite().then_some(oof_exact_nll),
                                oof_grouping,
                                l_plate: bounds.l_plate,
                                u_plate: bounds.u_plate,
                                test_nll_latent,
                                test_nll_exact_latent,
                                clinical_disagreements_vs_latent: disagreements,
                                holdout: holdout_info.clone(),
                                screen: b01_screen_stats.clone(),
                            });
                        }
                        Err(why) => {
                            out.oof_auglag_ens_b01_origval_unavailable = Some(why);
                        }
                    }
                } else {
                    out.oof_auglag_ens_b01_origval_unavailable = Some("no finite fit".into());
                }
            }

            // (c) Upgrade 1 Stage-1 `oof-auglag-ens-b01` (shared by `b01`, `k31-guarded`, `k31-shuffled`)
            let want_stage1 = want.oof_auglag_ens_b01
                || want.oof_auglag_ens_b01_k31_guarded
                || want.oof_auglag_ens_b01_k31_shuffled;
            if want_stage1 {
                let mut best_b01: Option<(f64, ThreeHeadEnsembleFit)> = None;
                for &lambda_cens in &gbt::AUGLAG_LAMBDAS {
                    let ens = fit_three_head_ensemble_tail_balanced(
                        &b01_cx,
                        self.value,
                        self.censor,
                        &fit_m,
                        &val,
                        &b01_feats,
                        p,
                        lambda_cens,
                    );
                    if ens.val_score.is_finite()
                        && best_b01
                            .as_ref()
                            .is_none_or(|b| ens.val_score < b.1.val_score)
                    {
                        best_b01 = Some((lambda_cens, ens));
                    }
                }
                if let Some((lambda_cens, ens_b01)) = best_b01 {
                    // Build grouped inner-OOF folds ONCE for `b01` sigma AND K31 1-SE guard!
                    match resolve_inner_oof_folds(
                        train,
                        self.y,
                        self.grouping,
                        OOF_INNER_FOLDS,
                        oof_seed,
                    ) {
                        Ok((inner_folds, oof_grouping)) => {
                            let n_cols = self.x.cols;
                            let mut base_oof = vec![f64::NAN; n_cols];
                            let mut inner_stage1_fits: Vec<Option<InnerStage1Fit>> =
                                Vec::with_capacity(inner_folds.len());

                            for (j, inner_val) in inner_folds.iter().enumerate() {
                                let inner_tr_all = train.and_not(inner_val);
                                if inner_tr_all.count() < 2 {
                                    let b0 = gbt::auglag_censored_base(
                                        self.value,
                                        self.censor,
                                        gbt::AUGLAG_W_EXACT,
                                        lambda_cens,
                                        &inner_tr_all,
                                    );
                                    for i in inner_val.iter_ones() {
                                        base_oof[i] = b0;
                                    }
                                    inner_stage1_fits.push(None);
                                    continue;
                                }
                                let split_seed =
                                    oof_seed.wrapping_add((j as u64 + 1).wrapping_mul(1009));
                                match mic_grouped_holdout(
                                    &inner_tr_all,
                                    self.y,
                                    self.grouping,
                                    0.15,
                                    split_seed,
                                ) {
                                    Ok((inner_fit, inner_es, _)) => {
                                        let cx_j = training_candidates(
                                            b01_raw_x,
                                            &inner_fit,
                                            self.min_support,
                                        )
                                        .0;
                                        let (feats_j, _) = screen_mic_censored(
                                            &cx_j,
                                            self.value,
                                            self.censor,
                                            &inner_fit,
                                            self.cfg.screened_features,
                                            min_comp,
                                        );
                                        let inner_params = GbtParams {
                                            seed: p
                                                .seed
                                                .wrapping_add(500_009)
                                                .wrapping_add((j as u64 + 1).wrapping_mul(997)),
                                            ..*p
                                        };
                                        let ens_j = fit_three_head_ensemble_tail_balanced(
                                            &cx_j,
                                            self.value,
                                            self.censor,
                                            &inner_fit,
                                            &inner_es,
                                            &feats_j,
                                            &inner_params,
                                            lambda_cens,
                                        );
                                        for i in inner_val.iter_ones() {
                                            base_oof[i] = ens_j.pred[i];
                                        }
                                        inner_stage1_fits.push(Some((
                                            inner_fit,
                                            inner_es,
                                            inner_val.clone(),
                                            ens_j.pred,
                                        )));
                                    }
                                    Err(_) => {
                                        let b0 = gbt::auglag_censored_base(
                                            self.value,
                                            self.censor,
                                            gbt::AUGLAG_W_EXACT,
                                            lambda_cens,
                                            &inner_tr_all,
                                        );
                                        for i in inner_val.iter_ones() {
                                            base_oof[i] = b0;
                                        }
                                        inner_stage1_fits.push(None);
                                    }
                                }
                            }

                            let (b01_sigma, b01_exact_rows, b01_exact_nll) =
                                calibrate_all_row_oof_sigma(
                                    &base_oof,
                                    self.value,
                                    self.censor,
                                    train,
                                );

                            if want.oof_auglag_ens_b01 {
                                let test_nll_latent = mean_interval_nll(
                                    &ens_b01.pred,
                                    self.value,
                                    self.censor,
                                    test,
                                    b01_sigma,
                                );
                                let test_nll_exact_latent = mean_exact_interval_nll(
                                    &ens_b01.pred,
                                    self.value,
                                    self.censor,
                                    test,
                                    b01_sigma,
                                );
                                let mut disagreements = 0usize;
                                for i in test.iter_ones() {
                                    let dh = bounds.dual_head_predict(ens_b01.pred[i], b01_sigma);
                                    if let Some(bp) = fold.breakpoint
                                        && dh.clinical_resistant(bp.r_above)
                                            != dh.clamped_clinical_resistant(bp.r_above)
                                    {
                                        disagreements += 1;
                                    }
                                    out.oof_auglag_ens_b01_latent[i] = Some(dh.mu_latent);
                                    out.oof_auglag_ens_b01[i] = Some(dh.mu_point_clamped);
                                }
                                fold.oof_auglag_ens_b01 = Some(OofAugLagEnsB1Fold {
                                    head_trees: ens_b01.head_trees,
                                    trees: ens_b01.head_trees.iter().sum(),
                                    head_weights: ens_b01.head_weights,
                                    candidates: b01_cx.rows,
                                    feature_source: b01_source.to_string(),
                                    w_exact: gbt::AUGLAG_W_EXACT,
                                    pseudo_huber_delta: gbt::PSEUDO_HUBER_DELTA,
                                    l1_eps: gbt::L1_CENSORED_EPS,
                                    lambda_cens,
                                    val_exact_anchored_loss: ens_b01.val_score,
                                    val_exact_mae: ens_b01.val_exact_mae,
                                    val_cens_violation: ens_b01.val_cens_violation,
                                    oof_sigma: b01_sigma,
                                    oof_exact_rows: b01_exact_rows,
                                    oof_exact_nll: b01_exact_nll
                                        .is_finite()
                                        .then_some(b01_exact_nll),
                                    oof_grouping: oof_grouping.clone(),
                                    l_plate: bounds.l_plate,
                                    u_plate: bounds.u_plate,
                                    test_nll_latent,
                                    test_nll_exact_latent,
                                    clinical_disagreements_vs_latent: disagreements,
                                    holdout: holdout_info.clone(),
                                    screen: b01_screen_stats.clone(),
                                });
                            }

                            // Helper closure for (d) real K31 guarded & (e) shuffled K31 negative control
                            let default_lin = vec![0u32; n_cols];
                            let lineage_slice: &[u32] = self
                                .grouping
                                .map(|g| g.lineages.unwrap_or(g.primary))
                                .unwrap_or(&default_lin);

                            let run_k31_guarded = |k31_mat: &BitMatrix, is_shuffled: bool| -> (Vec<f64>, f64, OofAugLagEnsB01K31Fold) {
                                // Center each inner Stage-1 margin with optimal 0-feature scalar offset
                                // so noise K31 splits cannot cheat by merely shifting Stage-1's intercept!
                                let mut base_ctr_oof = base_oof.clone();
                                let mut aug_oof = base_oof.clone();
                                let mut fold_diffs: Vec<f64> = Vec::new();
                                for (j, slot) in inner_stage1_fits.iter().enumerate() {
                                    let Some((inner_fit, inner_es, inner_val, base_j)) = slot else {
                                        continue;
                                    };
                                    let delta0_j = fit_auglag_scalar_offset(
                                        base_j, self.value, self.censor, inner_fit,
                                        gbt::AUGLAG_W_EXACT, lambda_cens,
                                    );
                                    let base_j_ctr: Vec<f64> = base_j.iter().map(|&v| v + delta0_j).collect();
                                    for i in inner_val.iter_ones() {
                                        base_ctr_oof[i] = base_j_ctr[i];
                                        aug_oof[i] = base_j_ctr[i];
                                    }
                                    let k31_cx_j = training_candidates(k31_mat, inner_fit, self.min_support).0;
                                    if k31_cx_j.rows > 0 {
                                        let k31_feats_j = screen_k31_cmh_for_mic_residual(
                                            &k31_cx_j,
                                            self.y,
                                            self.value,
                                            self.censor,
                                            &base_j_ctr,
                                            inner_fit,
                                            lineage_slice,
                                            self.cfg.screened_features,
                                        );
                                        if !k31_feats_j.is_empty() {
                                            let resid_p = GbtParams {
                                                seed: p.seed.wrapping_add(900_007).wrapping_add((j as u64 + 1).wrapping_mul(1301)),
                                                ..*p
                                            };
                                            let resid_obj = Objective::AugLagCensored {
                                                value: self.value,
                                                censor: self.censor,
                                                w_exact: gbt::AUGLAG_W_EXACT,
                                                lambda_cens,
                                            };
                                            let m_res = gbt::fit_with_init_margin(
                                                &k31_cx_j,
                                                &resid_obj,
                                                inner_fit,
                                                inner_es,
                                                &k31_feats_j,
                                                &resid_p,
                                                &base_j_ctr,
                                            );
                                            if !m_res.trees.is_empty() {
                                                let aug_j = m_res.margin_from(&k31_cx_j, &base_j_ctr);
                                                for i in inner_val.iter_ones() {
                                                    aug_oof[i] = aug_j[i];
                                                }
                                            }
                                        }
                                    }
                                    // Compare aug_oof strictly against BOTH centered base AND uncentered base!
                                    let lb_ctr = all_row_censored_mae(&base_ctr_oof, self.value, self.censor, inner_val);
                                    let lb_raw = all_row_censored_mae(&base_oof, self.value, self.censor, inner_val);
                                    let lb = lb_ctr.min(lb_raw);
                                    let la = all_row_censored_mae(&aug_oof, self.value, self.censor, inner_val);
                                    if lb.is_finite() && la.is_finite() {
                                        fold_diffs.push(lb - la);
                                    }
                                }

                                let base_pool_cmae = all_row_censored_mae(&base_oof, self.value, self.censor, train)
                                    .min(all_row_censored_mae(&base_ctr_oof, self.value, self.censor, train));
                                let aug_pool_cmae = all_row_censored_mae(&aug_oof, self.value, self.censor, train);
                                let base_pool_ex = exact_only_mae(&base_oof, self.value, self.censor, train);
                                let aug_pool_ex = exact_only_mae(&aug_oof, self.value, self.censor, train);
                                let k_valid = fold_diffs.len();
                                let (mean_d, se_d, admitted) = if k_valid >= 2 {
                                    let mean = fold_diffs.iter().sum::<f64>() / k_valid as f64;
                                    let var = fold_diffs
                                        .iter()
                                        .map(|&d| (d - mean) * (d - mean))
                                        .sum::<f64>()
                                        / (k_valid - 1) as f64;
                                    let se = (var / k_valid as f64).sqrt();
                                    // 1-SE guard + min 0.015 dilution pooled cMAE gain against the better of
                                    // raw and 0-feature scalar-recentered Stage-1 (eliminates intercept-shift cheats).
                                    let ok = mean > 1.0 * se + 1e-12
                                        && (base_pool_cmae - aug_pool_cmae) >= 0.015;
                                    (mean, Some(se), ok)
                                } else {
                                    (0.0, None, false)
                                };

                                let (final_pred, final_sigma, resid_trees, k31_cands) = if admitted {
                                    let delta0_o = fit_auglag_scalar_offset(
                                        &ens_b01.pred, self.value, self.censor, &fit_m,
                                        gbt::AUGLAG_W_EXACT, lambda_cens,
                                    );
                                    let outer_base_ctr: Vec<f64> = ens_b01.pred.iter().map(|&v| v + delta0_o).collect();
                                    let k31_cx_o = training_candidates(k31_mat, &fit_m, self.min_support).0;
                                    let k31_cands_o = k31_cx_o.rows;
                                    if k31_cands_o > 0 {
                                        let k31_feats_o = screen_k31_cmh_for_mic_residual(
                                            &k31_cx_o,
                                            self.y,
                                            self.value,
                                            self.censor,
                                            &outer_base_ctr,
                                            &fit_m,
                                            lineage_slice,
                                            self.cfg.screened_features,
                                        );
                                        if !k31_feats_o.is_empty() {
                                            let resid_p = GbtParams {
                                                seed: p.seed.wrapping_add(1_100_003),
                                                ..*p
                                            };
                                            let resid_obj = Objective::AugLagCensored {
                                                value: self.value,
                                                censor: self.censor,
                                                w_exact: gbt::AUGLAG_W_EXACT,
                                                lambda_cens,
                                            };
                                            let m_res = gbt::fit_with_init_margin(
                                                &k31_cx_o,
                                                &resid_obj,
                                                &fit_m,
                                                &val,
                                                &k31_feats_o,
                                                &resid_p,
                                                &outer_base_ctr,
                                            );
                                            if !m_res.trees.is_empty() {
                                                let pred_o = m_res.margin_from(&k31_cx_o, &outer_base_ctr);
                                                let (sig_o, _, _) = calibrate_all_row_oof_sigma(
                                                    &aug_oof, self.value, self.censor, train,
                                                );
                                                (pred_o, sig_o, m_res.trees.len(), k31_cands_o)
                                            } else {
                                                (ens_b01.pred.clone(), b01_sigma, 0, k31_cands_o)
                                            }
                                        } else {
                                            (ens_b01.pred.clone(), b01_sigma, 0, k31_cands_o)
                                        }
                                    } else {
                                        (ens_b01.pred.clone(), b01_sigma, 0, 0)
                                    }
                                } else {
                                    (ens_b01.pred.clone(), b01_sigma, 0, 0)
                                };

                                let test_nll_latent = mean_interval_nll(
                                    &final_pred, self.value, self.censor, test, final_sigma,
                                );
                                let test_nll_exact_latent = mean_exact_interval_nll(
                                    &final_pred, self.value, self.censor, test, final_sigma,
                                );
                                let mut disagreements = 0usize;
                                for i in test.iter_ones() {
                                    let dh = bounds.dual_head_predict(final_pred[i], final_sigma);
                                    if let Some(bp) = fold.breakpoint
                                        && dh.clinical_resistant(bp.r_above)
                                            != dh.clamped_clinical_resistant(bp.r_above)
                                    {
                                        disagreements += 1;
                                    }
                                }
                                let info = OofAugLagEnsB01K31Fold {
                                    k31_admitted: admitted,
                                    k31_shuffled: is_shuffled,
                                    k31_residual_trees: resid_trees,
                                    k31_candidates: k31_cands,
                                    guard_valid_folds: k_valid,
                                    guard_mean_delta_cmae: mean_d,
                                    guard_se_delta_cmae: se_d,
                                    guard_base_oof_cmae: base_pool_cmae,
                                    guard_aug_oof_cmae: aug_pool_cmae,
                                    guard_base_oof_exact_mae: base_pool_ex,
                                    guard_aug_oof_exact_mae: aug_pool_ex,
                                    base_head_trees: ens_b01.head_trees,
                                    base_head_weights: ens_b01.head_weights,
                                    lambda_cens,
                                    oof_sigma: final_sigma,
                                    l_plate: bounds.l_plate,
                                    u_plate: bounds.u_plate,
                                    test_nll_latent,
                                    test_nll_exact_latent,
                                    clinical_disagreements_vs_latent: disagreements,
                                };
                                (final_pred, final_sigma, info)
                            };

                            if want.oof_auglag_ens_b01_k31_guarded {
                                let (pred_g, sig_g, info_g) = run_k31_guarded(self.x, false);
                                for i in test.iter_ones() {
                                    let dh = bounds.dual_head_predict(pred_g[i], sig_g);
                                    out.oof_auglag_ens_b01_k31_guarded_latent[i] =
                                        Some(dh.mu_latent);
                                    out.oof_auglag_ens_b01_k31_guarded[i] =
                                        Some(dh.mu_point_clamped);
                                }
                                fold.oof_auglag_ens_b01_k31_guarded = Some(info_g);
                            }

                            if want.oof_auglag_ens_b01_k31_shuffled {
                                let shuf_seed = self.cfg.seed
                                    ^ 0x51A7_F1ED_u64
                                    ^ (f as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                                let perm_x = permute_bitmatrix_columns_within_split(
                                    self.x, train, test, shuf_seed,
                                );
                                let (pred_s, sig_s, info_s) = run_k31_guarded(&perm_x, true);
                                for i in test.iter_ones() {
                                    let dh = bounds.dual_head_predict(pred_s[i], sig_s);
                                    out.oof_auglag_ens_b01_k31_shuffled_latent[i] =
                                        Some(dh.mu_latent);
                                    out.oof_auglag_ens_b01_k31_shuffled[i] =
                                        Some(dh.mu_point_clamped);
                                }
                                fold.oof_auglag_ens_b01_k31_shuffled = Some(info_s);
                            }
                        }
                        Err(why) => {
                            if want.oof_auglag_ens_b01 {
                                out.oof_auglag_ens_b01_unavailable = Some(why.clone());
                            }
                            if want.oof_auglag_ens_b01_k31_guarded {
                                out.oof_auglag_ens_b01_k31_guarded_unavailable = Some(why.clone());
                            }
                            if want.oof_auglag_ens_b01_k31_shuffled {
                                out.oof_auglag_ens_b01_k31_shuffled_unavailable = Some(why);
                            }
                        }
                    }
                } else {
                    let msg = format!(
                        "fold {f}'s oof-auglag-ens-b01 fits produced no finite validation error"
                    );
                    if want.oof_auglag_ens_b01 {
                        out.oof_auglag_ens_b01_unavailable = Some(msg.clone());
                    }
                    if want.oof_auglag_ens_b01_k31_guarded {
                        out.oof_auglag_ens_b01_k31_guarded_unavailable = Some(msg.clone());
                    }
                    if want.oof_auglag_ens_b01_k31_shuffled {
                        out.oof_auglag_ens_b01_k31_shuffled_unavailable = Some(msg);
                    }
                }
            }
        }
    }
}

/// Fits the arms on the plan `roles` gives over `folds` outer folds.
#[allow(clippy::too_many_arguments)]
pub fn fit_plan(
    x: &BitMatrix,
    y: &Bits,
    mic: &[Option<Mic>],
    roles: &[Role],
    folds: usize,
    min_support: u32,
    cfg: &EvalConfig,
    arms: &[Arm],
) -> PlanFit {
    fit_plan_with_groups(x, y, mic, roles, folds, min_support, cfg, arms, None)
}

/// `fit_plan` with explicit copy-connected `grouping` for `grouped-holdout`,
/// `censored-screen`, and `aft`; `released` and `ordered` stay bit-identical.
#[allow(clippy::too_many_arguments)]
pub fn fit_plan_with_groups(
    x: &BitMatrix,
    y: &Bits,
    mic: &[Option<Mic>],
    roles: &[Role],
    folds: usize,
    min_support: u32,
    cfg: &EvalConfig,
    arms: &[Arm],
    grouping: Option<&HoldoutGrouping<'_>>,
) -> PlanFit {
    fit_plan_with_programs(
        x,
        y,
        mic,
        roles,
        folds,
        min_support,
        cfg,
        arms,
        grouping,
        None,
    )
}

/// `fit_plan_with_groups` with an optional AMRFinderPlus binary feature matrix
/// `program_x` for `aft-amr`, `linear-aft-amr`, `amr-plus-k31-resid`, `tobit-amr`,
/// and `tobit-re`.
#[allow(clippy::too_many_arguments)]
pub fn fit_plan_with_programs(
    x: &BitMatrix,
    y: &Bits,
    mic: &[Option<Mic>],
    roles: &[Role],
    folds: usize,
    min_support: u32,
    cfg: &EvalConfig,
    arms: &[Arm],
    grouping: Option<&HoldoutGrouping<'_>>,
    program_x: Option<&BitMatrix>,
) -> PlanFit {
    fit_plan_with_options(
        x,
        y,
        mic,
        roles,
        folds,
        min_support,
        cfg,
        arms,
        grouping,
        program_x,
        None,
    )
}

/// Full entry point adding optional `tobit_re` site/lineage/quality metadata.
#[allow(clippy::too_many_arguments)]
pub fn fit_plan_with_options(
    x: &BitMatrix,
    y: &Bits,
    mic: &[Option<Mic>],
    roles: &[Role],
    folds: usize,
    min_support: u32,
    cfg: &EvalConfig,
    arms: &[Arm],
    grouping: Option<&HoldoutGrouping<'_>>,
    program_x: Option<&BitMatrix>,
    tobit_re: Option<&TobitReInputs<'_>>,
) -> PlanFit {
    fit_plan_with_b01_options(
        x,
        y,
        mic,
        roles,
        folds,
        min_support,
        cfg,
        arms,
        grouping,
        program_x,
        None,
        tobit_re,
    )
}

/// Full entry point adding optional Block-0 + Block-1 (`program_b01_x`) matrix.
#[allow(clippy::too_many_arguments)]
pub fn fit_plan_with_b01_options(
    x: &BitMatrix,
    y: &Bits,
    mic: &[Option<Mic>],
    roles: &[Role],
    folds: usize,
    min_support: u32,
    cfg: &EvalConfig,
    arms: &[Arm],
    grouping: Option<&HoldoutGrouping<'_>>,
    program_x: Option<&BitMatrix>,
    program_b01_x: Option<&BitMatrix>,
    tobit_re: Option<&TobitReInputs<'_>>,
) -> PlanFit {
    let n = x.cols;
    assert_eq!(y.len(), n);
    assert_eq!(mic.len(), n);
    assert_eq!(roles.len(), n);
    if let Some(px) = program_x {
        assert_eq!(px.cols, n);
    }
    if let Some(g) = grouping {
        assert_eq!(g.primary.len(), n);
        if let Some(lin) = g.lineages {
            assert_eq!(lin.len(), n);
        }
    }
    if let Some(re) = tobit_re {
        if let Some(s) = re.site_ids {
            assert_eq!(s.len(), n);
        }
        if let Some(l) = re.lineage_ids {
            assert_eq!(l.len(), n);
        }
        if let Some(q) = re.quality_codes {
            assert_eq!(q.len(), n);
        }
    }
    let mut arms = arms.to_vec();
    arms.sort();
    arms.dedup();
    let used = |i: usize| mic[i].is_some() && roles[i] != Role::Unused;
    let n_mic = (0..n).filter(|&i| used(i)).count();
    let n_exact = (0..n)
        .filter(|&i| used(i) && mic[i].unwrap().censor == Censor::Exact)
        .count();
    let mut out = PlanFit {
        arms: arms.clone(),
        unavailable: None,
        released_unavailable: None,
        ordered_unavailable: None,
        median_unavailable: None,
        grouped_holdout_unavailable: None,
        censored_screen_unavailable: None,
        aft_unavailable: None,
        aft_amr_unavailable: None,
        linear_aft_amr_unavailable: None,
        hetero_aft_amr_unavailable: None,
        amr_plus_k31_resid_unavailable: None,
        tobit_unavailable: None,
        tobit_amr_unavailable: None,
        tobit_re_unavailable: None,
        plate_clamped_sigma15_clip_unavailable: None,
        censoradmet_auglag_unavailable: None,
        oof_auglag_b1_unavailable: None,
        oof_auglag_ens_b1_unavailable: None,
        oof_auglag_ens_b01_origval_unavailable: None,
        oof_auglag_ens_b01_unavailable: None,
        oof_auglag_ens_b01_k31_guarded_unavailable: None,
        oof_auglag_ens_b01_k31_shuffled_unavailable: None,
        n_mic,
        n_exact,
        folds: Vec::new(),
        fold_of: vec![None; n],
        released: vec![None; n],
        ordered: vec![None; n],
        median: vec![None; n],
        grouped_holdout: vec![None; n],
        censored_screen: vec![None; n],
        aft: vec![None; n],
        aft_amr: vec![None; n],
        linear_aft_amr: vec![None; n],
        hetero_aft_amr: vec![None; n],
        hetero_aft_amr_sigma: vec![None; n],
        amr_plus_k31_resid: vec![None; n],
        tobit: vec![None; n],
        tobit_amr: vec![None; n],
        tobit_re: vec![None; n],
        plate_clamped_sigma15_clip: vec![None; n],
        plate_clamped_sigma15_latent: vec![None; n],
        censoradmet_auglag: vec![None; n],
        oof_auglag_b1: vec![None; n],
        oof_auglag_b1_latent: vec![None; n],
        oof_auglag_ens_b1: vec![None; n],
        oof_auglag_ens_b1_latent: vec![None; n],
        oof_auglag_ens_b01_origval: vec![None; n],
        oof_auglag_ens_b01_origval_latent: vec![None; n],
        oof_auglag_ens_b01: vec![None; n],
        oof_auglag_ens_b01_latent: vec![None; n],
        oof_auglag_ens_b01_k31_guarded: vec![None; n],
        oof_auglag_ens_b01_k31_guarded_latent: vec![None; n],
        oof_auglag_ens_b01_k31_shuffled: vec![None; n],
        oof_auglag_ens_b01_k31_shuffled_latent: vec![None; n],
    };
    if n_mic < MIN_MIC || n_exact < MIN_EXACT {
        out.unavailable = Some(format!(
            "{n_mic} genomes with an MIC and {n_exact} exact, under the gate of {MIN_MIC} and {MIN_EXACT}"
        ));
        return out;
    }
    if program_x.is_none() {
        let msg =
            "AMRFinderPlus program matrix was not provided (--exp-mic-program-tables)".to_string();
        for (arm, slot) in [
            (Arm::AftAmr, &mut out.aft_amr_unavailable),
            (Arm::LinearAftAmr, &mut out.linear_aft_amr_unavailable),
            (Arm::HeteroAftAmr, &mut out.hetero_aft_amr_unavailable),
            (
                Arm::AmrPlusK31Resid,
                &mut out.amr_plus_k31_resid_unavailable,
            ),
            (Arm::TobitAmr, &mut out.tobit_amr_unavailable),
        ] {
            if arms.contains(&arm) {
                *slot = Some(msg.clone());
            }
        }
    }
    let value: Vec<f64> = (0..n)
        .map(|i| mic[i].map_or(0.0, |v| v.log2 as f64))
        .collect();
    let censor: Vec<Censor> = (0..n)
        .map(|i| mic[i].map_or(Censor::Exact, |v| v.censor))
        .collect();
    let need_tobit =
        arms.contains(&Arm::Tobit) || arms.contains(&Arm::TobitAmr) || arms.contains(&Arm::TobitRe);
    let (lo, hi) = if need_tobit {
        tobit_mic::mics_to_intervals(&value, &censor, false)
    } else {
        (Vec::new(), Vec::new())
    };
    let ctx = FoldCtx {
        x,
        program_x,
        program_b01_x,
        y,
        value: &value,
        censor: &censor,
        lo: &lo,
        hi: &hi,
        min_support,
        cfg,
        grouping,
        tobit_re,
    };
    let need_legacy = arms.contains(&Arm::Released) || arms.contains(&Arm::Ordered);
    for f in 0..folds {
        let test = Bits::from_indices(
            n,
            (0..n).filter(|&i| mic[i].is_some() && roles[i] == Role::Test(f)),
        );
        let train = Bits::from_indices(
            n,
            (0..n).filter(|&i| {
                mic[i].is_some()
                    && match roles[i] {
                        Role::Test(g) => g != f,
                        Role::Train => true,
                        Role::Unused => false,
                    }
            }),
        );
        let exact = |m: &Bits| {
            m.iter_ones()
                .filter(|&i| censor[i] == Censor::Exact)
                .count()
        };
        let mut fold = FoldFit {
            train_mic: train.count() as usize,
            train_exact: exact(&train),
            test_mic: test.count() as usize,
            test_exact: exact(&test),
            test_resistant: test.and(y).count() as usize,
            ..Default::default()
        };
        if test.count() == 0 {
            out.folds.push(fold);
            continue;
        }
        test.iter_ones().for_each(|i| out.fold_of[i] = Some(f));
        let pairs: Vec<(Mic, Call)> = train
            .iter_ones()
            .map(|i| {
                (
                    mic[i].unwrap(),
                    if y.contains(i) { Call::R } else { Call::S },
                )
            })
            .collect();
        fold.breakpoint = infer_breakpoint(&pairs);
        let mut exact_train: Vec<i32> = train
            .iter_ones()
            .filter(|&i| censor[i] == Censor::Exact)
            .map(|i| mic[i].unwrap().log2)
            .collect();
        fold.median = lower_median(&mut exact_train);
        match fold.median {
            Some(c) => test.iter_ones().for_each(|i| out.median[i] = Some(c)),
            None => {
                out.median_unavailable.get_or_insert_with(|| {
                    format!("fold {f}'s training genomes hold no exact MIC")
                });
            }
        }
        if train.count() == 0 {
            let why = format!("fold {f} tests genomes with an MIC and trains on none");
            out.released_unavailable.get_or_insert_with(|| why.clone());
            out.ordered_unavailable.get_or_insert_with(|| why.clone());
            for (arm, slot) in [
                (Arm::GroupedHoldout, &mut out.grouped_holdout_unavailable),
                (Arm::CensoredScreen, &mut out.censored_screen_unavailable),
                (Arm::Aft, &mut out.aft_unavailable),
                (Arm::AftAmr, &mut out.aft_amr_unavailable),
                (Arm::LinearAftAmr, &mut out.linear_aft_amr_unavailable),
                (Arm::HeteroAftAmr, &mut out.hetero_aft_amr_unavailable),
                (
                    Arm::AmrPlusK31Resid,
                    &mut out.amr_plus_k31_resid_unavailable,
                ),
                (Arm::Tobit, &mut out.tobit_unavailable),
                (Arm::TobitAmr, &mut out.tobit_amr_unavailable),
                (Arm::TobitRe, &mut out.tobit_re_unavailable),
                (
                    Arm::PlateClampedSigma15Clip,
                    &mut out.plate_clamped_sigma15_clip_unavailable,
                ),
                (
                    Arm::CensorAdmetAugLag,
                    &mut out.censoradmet_auglag_unavailable,
                ),
                (Arm::OofAugLagB1, &mut out.oof_auglag_b1_unavailable),
                (Arm::OofAugLagEnsB1, &mut out.oof_auglag_ens_b1_unavailable),
                (
                    Arm::OofAugLagEnsB01OrigVal,
                    &mut out.oof_auglag_ens_b01_origval_unavailable,
                ),
                (
                    Arm::OofAugLagEnsB01,
                    &mut out.oof_auglag_ens_b01_unavailable,
                ),
                (
                    Arm::OofAugLagEnsB01K31Guarded,
                    &mut out.oof_auglag_ens_b01_k31_guarded_unavailable,
                ),
                (
                    Arm::OofAugLagEnsB01K31Shuffled,
                    &mut out.oof_auglag_ens_b01_k31_shuffled_unavailable,
                ),
            ] {
                if arms.contains(&arm) {
                    slot.get_or_insert_with(|| why.clone());
                }
            }
            out.folds.push(fold);
            continue;
        }
        let gbt_params = GbtParams {
            seed: draw_seed(cfg).wrapping_add(f as u64),
            tie: cfg.tie_rule,
            ..cfg.gbt
        };
        if need_legacy {
            let (cx, _) = training_candidates(x, &train, min_support);
            if arms.contains(&Arm::Released) && out.released_unavailable.is_none() {
                let (fit_m, val) = holdout(&train, y, 0.15, cfg.seed.wrapping_add(f as u64));
                if fit_m.count() == 0 || val.count() == 0 {
                    out.released_unavailable = Some(format!(
                        "fold {f}'s training genomes give an empty fitting or holdout part"
                    ));
                } else {
                    let feats = screen_regression(&cx, &value, &fit_m, cfg.screened_features);
                    let (trees, pred) = ctx.fit_censored(&cx, &fit_m, &val, &feats, &gbt_params);
                    fold.released_trees = Some(trees);
                    test.iter_ones()
                        .for_each(|i| out.released[i] = Some(pred[i]));
                }
            }
            if arms.contains(&Arm::Ordered) && out.ordered_unavailable.is_none() {
                match fit_ordered_fold(&cx, mic, &train, &test, f, cfg) {
                    Ok((summary, steps)) => {
                        for (i, s) in test.iter_ones().zip(steps) {
                            out.ordered[i] = Some(s);
                        }
                        fold.ordered = Some(summary);
                    }
                    Err(why) => out.ordered_unavailable = Some(why),
                }
            }
        }
        let want = GroupedWant {
            grouped_holdout: arms.contains(&Arm::GroupedHoldout)
                && out.grouped_holdout_unavailable.is_none(),
            censored_screen: arms.contains(&Arm::CensoredScreen)
                && out.censored_screen_unavailable.is_none(),
            aft: arms.contains(&Arm::Aft) && out.aft_unavailable.is_none(),
            aft_amr: arms.contains(&Arm::AftAmr) && out.aft_amr_unavailable.is_none(),
            linear_aft_amr: arms.contains(&Arm::LinearAftAmr)
                && out.linear_aft_amr_unavailable.is_none(),
            hetero_aft_amr: arms.contains(&Arm::HeteroAftAmr)
                && out.hetero_aft_amr_unavailable.is_none(),
            amr_plus_k31_resid: arms.contains(&Arm::AmrPlusK31Resid)
                && out.amr_plus_k31_resid_unavailable.is_none(),
            tobit: arms.contains(&Arm::Tobit) && out.tobit_unavailable.is_none(),
            tobit_amr: arms.contains(&Arm::TobitAmr) && out.tobit_amr_unavailable.is_none(),
            tobit_re: arms.contains(&Arm::TobitRe) && out.tobit_re_unavailable.is_none(),
            plate_clamped_sigma15_clip: arms.contains(&Arm::PlateClampedSigma15Clip)
                && out.plate_clamped_sigma15_clip_unavailable.is_none(),
            censoradmet_auglag: arms.contains(&Arm::CensorAdmetAugLag)
                && out.censoradmet_auglag_unavailable.is_none(),
            oof_auglag_b1: arms.contains(&Arm::OofAugLagB1)
                && out.oof_auglag_b1_unavailable.is_none(),
            oof_auglag_ens_b1: arms.contains(&Arm::OofAugLagEnsB1)
                && out.oof_auglag_ens_b1_unavailable.is_none(),
            oof_auglag_ens_b01_origval: arms.contains(&Arm::OofAugLagEnsB01OrigVal)
                && out.oof_auglag_ens_b01_origval_unavailable.is_none(),
            oof_auglag_ens_b01: arms.contains(&Arm::OofAugLagEnsB01)
                && out.oof_auglag_ens_b01_unavailable.is_none(),
            oof_auglag_ens_b01_k31_guarded: arms.contains(&Arm::OofAugLagEnsB01K31Guarded)
                && out.oof_auglag_ens_b01_k31_guarded_unavailable.is_none(),
            oof_auglag_ens_b01_k31_shuffled: arms.contains(&Arm::OofAugLagEnsB01K31Shuffled)
                && out.oof_auglag_ens_b01_k31_shuffled_unavailable.is_none(),
        };
        if want.any() {
            ctx.fit_grouped_arms(&train, &test, f, &gbt_params, want, &mut fold, &mut out);
        }
        out.folds.push(fold);
    }
    let tested: Vec<usize> = (0..n).filter(|&i| out.fold_of[i].is_some()).collect();
    for (arm, slot, preds) in [
        (
            Arm::Released,
            &mut out.released_unavailable,
            &mut out.released,
        ),
        (
            Arm::GroupedHoldout,
            &mut out.grouped_holdout_unavailable,
            &mut out.grouped_holdout,
        ),
        (
            Arm::CensoredScreen,
            &mut out.censored_screen_unavailable,
            &mut out.censored_screen,
        ),
        (Arm::Aft, &mut out.aft_unavailable, &mut out.aft),
        (Arm::AftAmr, &mut out.aft_amr_unavailable, &mut out.aft_amr),
        (
            Arm::LinearAftAmr,
            &mut out.linear_aft_amr_unavailable,
            &mut out.linear_aft_amr,
        ),
        (
            Arm::HeteroAftAmr,
            &mut out.hetero_aft_amr_unavailable,
            &mut out.hetero_aft_amr,
        ),
        (
            Arm::AmrPlusK31Resid,
            &mut out.amr_plus_k31_resid_unavailable,
            &mut out.amr_plus_k31_resid,
        ),
        (Arm::Tobit, &mut out.tobit_unavailable, &mut out.tobit),
        (
            Arm::TobitAmr,
            &mut out.tobit_amr_unavailable,
            &mut out.tobit_amr,
        ),
        (
            Arm::TobitRe,
            &mut out.tobit_re_unavailable,
            &mut out.tobit_re,
        ),
        (
            Arm::PlateClampedSigma15Clip,
            &mut out.plate_clamped_sigma15_clip_unavailable,
            &mut out.plate_clamped_sigma15_clip,
        ),
        (
            Arm::CensorAdmetAugLag,
            &mut out.censoradmet_auglag_unavailable,
            &mut out.censoradmet_auglag,
        ),
        (
            Arm::OofAugLagB1,
            &mut out.oof_auglag_b1_unavailable,
            &mut out.oof_auglag_b1,
        ),
        (
            Arm::OofAugLagEnsB1,
            &mut out.oof_auglag_ens_b1_unavailable,
            &mut out.oof_auglag_ens_b1,
        ),
        (
            Arm::OofAugLagEnsB01OrigVal,
            &mut out.oof_auglag_ens_b01_origval_unavailable,
            &mut out.oof_auglag_ens_b01_origval,
        ),
        (
            Arm::OofAugLagEnsB01,
            &mut out.oof_auglag_ens_b01_unavailable,
            &mut out.oof_auglag_ens_b01,
        ),
        (
            Arm::OofAugLagEnsB01K31Guarded,
            &mut out.oof_auglag_ens_b01_k31_guarded_unavailable,
            &mut out.oof_auglag_ens_b01_k31_guarded,
        ),
        (
            Arm::OofAugLagEnsB01K31Shuffled,
            &mut out.oof_auglag_ens_b01_k31_shuffled_unavailable,
            &mut out.oof_auglag_ens_b01_k31_shuffled,
        ),
    ] {
        if arms.contains(&arm)
            && slot.is_none()
            && tested
                .iter()
                .any(|&i| !preds[i].is_some_and(f64::is_finite))
        {
            *slot = Some("a prediction is not a finite number".into());
        }
        if slot.is_some() {
            preds.iter_mut().for_each(|p| *p = None);
        }
    }
    if arms.contains(&Arm::PlateClampedSigma15Clip)
        && out.plate_clamped_sigma15_clip_unavailable.is_none()
        && tested
            .iter()
            .any(|&i| !out.plate_clamped_sigma15_latent[i].is_some_and(f64::is_finite))
    {
        out.plate_clamped_sigma15_clip_unavailable =
            Some("a latent prediction is not a finite number".into());
        out.plate_clamped_sigma15_clip
            .iter_mut()
            .for_each(|p| *p = None);
    }
    if out.plate_clamped_sigma15_clip_unavailable.is_some() {
        out.plate_clamped_sigma15_latent
            .iter_mut()
            .for_each(|p| *p = None);
    }
    if arms.contains(&Arm::OofAugLagB1)
        && out.oof_auglag_b1_unavailable.is_none()
        && tested
            .iter()
            .any(|&i| !out.oof_auglag_b1_latent[i].is_some_and(f64::is_finite))
    {
        out.oof_auglag_b1_unavailable = Some("a latent prediction is not a finite number".into());
        out.oof_auglag_b1.iter_mut().for_each(|p| *p = None);
    }
    if out.oof_auglag_b1_unavailable.is_some() {
        out.oof_auglag_b1_latent.iter_mut().for_each(|p| *p = None);
    }
    if arms.contains(&Arm::OofAugLagEnsB1)
        && out.oof_auglag_ens_b1_unavailable.is_none()
        && tested
            .iter()
            .any(|&i| !out.oof_auglag_ens_b1_latent[i].is_some_and(f64::is_finite))
    {
        out.oof_auglag_ens_b1_unavailable =
            Some("a latent prediction is not a finite number".into());
        out.oof_auglag_ens_b1.iter_mut().for_each(|p| *p = None);
    }
    if out.oof_auglag_ens_b1_unavailable.is_some() {
        out.oof_auglag_ens_b1_latent
            .iter_mut()
            .for_each(|p| *p = None);
    }
    for (arm, slot, preds, latent) in [
        (
            Arm::OofAugLagEnsB01OrigVal,
            &mut out.oof_auglag_ens_b01_origval_unavailable,
            &mut out.oof_auglag_ens_b01_origval,
            &mut out.oof_auglag_ens_b01_origval_latent,
        ),
        (
            Arm::OofAugLagEnsB01,
            &mut out.oof_auglag_ens_b01_unavailable,
            &mut out.oof_auglag_ens_b01,
            &mut out.oof_auglag_ens_b01_latent,
        ),
        (
            Arm::OofAugLagEnsB01K31Guarded,
            &mut out.oof_auglag_ens_b01_k31_guarded_unavailable,
            &mut out.oof_auglag_ens_b01_k31_guarded,
            &mut out.oof_auglag_ens_b01_k31_guarded_latent,
        ),
        (
            Arm::OofAugLagEnsB01K31Shuffled,
            &mut out.oof_auglag_ens_b01_k31_shuffled_unavailable,
            &mut out.oof_auglag_ens_b01_k31_shuffled,
            &mut out.oof_auglag_ens_b01_k31_shuffled_latent,
        ),
    ] {
        if arms.contains(&arm)
            && slot.is_none()
            && tested
                .iter()
                .any(|&i| !latent[i].is_some_and(f64::is_finite))
        {
            *slot = Some("a latent prediction is not a finite number".into());
            preds.iter_mut().for_each(|p| *p = None);
        }
        if slot.is_some() {
            latent.iter_mut().for_each(|p| *p = None);
        }
    }
    if arms.contains(&Arm::HeteroAftAmr)
        && out.hetero_aft_amr_unavailable.is_none()
        && tested.iter().any(|&i| {
            !out.hetero_aft_amr[i].is_some_and(f64::is_finite)
                || !out.hetero_aft_amr_sigma[i].is_some_and(|s| s.is_finite() && s > 0.0)
        })
    {
        out.hetero_aft_amr_unavailable =
            Some("a hetero AFT-AMR location or positive scale prediction is missing".into());
    }
    if out.hetero_aft_amr_unavailable.is_some() || !arms.contains(&Arm::HeteroAftAmr) {
        out.hetero_aft_amr.iter_mut().for_each(|p| *p = None);
        out.hetero_aft_amr_sigma.iter_mut().for_each(|p| *p = None);
        out.folds.iter_mut().for_each(|fl| fl.hetero_aft_amr = None);
    }
    if tested.is_empty() {
        out.unavailable = Some("the plan tests no genome with an MIC".into());
    }
    if out.median_unavailable.is_some() {
        out.median.iter_mut().for_each(|p| *p = None);
    }
    if out.ordered_unavailable.is_some() {
        out.ordered.iter_mut().for_each(|p| *p = None);
    }
    out
}

/// The ordered model in fold `f`: its summary and each test genome's
/// predicted step, in sample order.
fn fit_ordered_fold(
    cx: &BitMatrix,
    mic: &[Option<Mic>],
    train: &Bits,
    test: &Bits,
    f: usize,
    cfg: &EvalConfig,
) -> Result<(OrderedFold, Vec<i32>), String> {
    let n = cx.cols;
    let steps: Vec<i32> = train.iter_ones().map(|i| step(mic[i].unwrap())).collect();
    let (lo, hi) = (*steps.iter().min().unwrap(), *steps.iter().max().unwrap());
    let mut summary = OrderedFold {
        lo,
        hi,
        thresholds: (hi - lo) as usize,
        ..Default::default()
    };
    let mut fits = Vec::with_capacity(summary.thresholds);
    for (j, t) in (lo..hi).enumerate() {
        let calls: Vec<(usize, bool)> = train
            .iter_ones()
            .filter_map(|i| decides(mic[i].unwrap(), t).map(|a| (i, a)))
            .collect();
        if calls.is_empty() {
            summary.undecided += 1;
            fits.push(Threshold::Undecided);
            continue;
        }
        let deciding = Bits::from_indices(n, calls.iter().map(|&(i, _)| i));
        let target = Bits::from_indices(n, calls.iter().filter(|c| c.1).map(|&(i, _)| i));
        let above = target.count() as usize;
        let share = above as f64 / calls.len() as f64;
        if above == 0 || above == calls.len() {
            summary.constant += 1;
            fits.push(Threshold::Constant(share));
            continue;
        }
        let seed = cfg
            .seed
            .wrapping_add(f as u64)
            .wrapping_add(THRESHOLD_SEED_STEP.wrapping_mul(j as u64 + 1));
        let (fit_m, val) = holdout(&deciding, &target, 0.15, seed);
        let both = |m: &Bits| {
            let a = m.and(&target).count();
            a > 0 && a < m.count()
        };
        if !both(&fit_m) || !both(&val) {
            summary.constant += 1;
            fits.push(Threshold::Constant(share));
            continue;
        }
        let prior = fit_m.and(&target).count() as f64 / fit_m.count() as f64;
        let feats = screen(cx, &target, &fit_m, cfg.screened_features);
        let model = gbt::fit(
            cx,
            &Objective::Logistic { y: &target },
            &fit_m,
            &val,
            &feats,
            &GbtParams {
                seed: draw_seed(cfg)
                    .wrapping_add(f as u64)
                    .wrapping_add(THRESHOLD_SEED_STEP.wrapping_mul(j as u64 + 1)),
                tie: cfg.tie_rule,
                ..cfg.gbt
            },
        );
        summary.fitted += 1;
        let null = model.trees.is_empty();
        summary.null_fits += null as usize;
        let q = if null {
            vec![prior; n]
        } else {
            let shift = logit(prior);
            model
                .margin(cx)
                .into_iter()
                .map(|m| gbt::sigmoid(m + shift))
                .collect()
        };
        fits.push(Threshold::Fitted(q));
    }
    if !fits.is_empty() && fits.iter().all(|t| matches!(t, Threshold::Undecided)) {
        return Err(format!(
            "no threshold of fold {f} is decided by a training genome"
        ));
    }
    // An undecided threshold takes the nearest lower decided one, failing
    // that the nearest higher.
    let source: Vec<usize> = (0..fits.len())
        .map(|j| {
            let decided = |k: &usize| !matches!(fits[*k], Threshold::Undecided);
            (0..=j)
                .rev()
                .find(decided)
                .or_else(|| (j..fits.len()).find(decided))
                .unwrap()
        })
        .collect();
    let mut predicted = Vec::with_capacity(test.count() as usize);
    for i in test.iter_ones() {
        let q: Vec<f64> = source
            .iter()
            .map(|&k| match &fits[k] {
                Threshold::Constant(p) => *p,
                Threshold::Fitted(q) => q[i],
                Threshold::Undecided => unreachable!(),
            })
            .collect();
        let (s, changed) = read_off(lo, &q);
        summary.pav_changed += changed as usize;
        predicted.push(s);
    }
    Ok((summary, predicted))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::learn::grouped_folds;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn mic(log2: i32, censor: Censor) -> Mic {
        Mic { log2, censor }
    }

    /// A synthetic dataset of `n` samples: 24 random features, an MIC that
    /// rises two steps with each of the first two, censored at both ends of
    /// the range, the reported call resistant above 1, and 40 lineages.
    fn fixture(n: usize) -> (BitMatrix, Bits, Vec<Option<Mic>>, Vec<u32>) {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let rows: Vec<Vec<bool>> = (0..24)
            .map(|_| (0..n).map(|_| rng.random_bool(0.4)).collect())
            .collect();
        let mut x = BitMatrix::with_cols(n);
        for r in &rows {
            x.push_row(Bits::from_indices(n, (0..n).filter(|&i| r[i])).words());
        }
        let mut mics = Vec::with_capacity(n);
        for (i, (&a, &b)) in rows[0].iter().zip(&rows[1]).enumerate() {
            let v = -2 + 2 * a as i32 + 3 * b as i32 + rng.random_range(-1..=1);
            let m = if v <= -2 {
                mic(-2, Censor::AtMost)
            } else if v >= 4 {
                mic(3, Censor::Above)
            } else {
                mic(v, Censor::Exact)
            };
            mics.push((i % 9 != 0).then_some(m));
        }
        let y = Bits::from_indices(
            n,
            (0..n).filter(|&i| {
                rows[0][i] && rows[1][i]
                    || (i % 9 == 0 && rows[1][i])
                    || mics[i].is_some_and(|m| step(m) > 1)
            }),
        );
        let groups = (0..n).map(|i| (i % 40) as u32).collect();
        (x, y, mics, groups)
    }

    fn config(seed: u64) -> EvalConfig {
        EvalConfig {
            seed,
            gbt: GbtParams {
                rounds: 30,
                max_depth: 2,
                ..Default::default()
            },
            screened_features: 12,
            ..Default::default()
        }
    }

    fn both() -> Vec<Arm> {
        vec![Arm::Released, Arm::Ordered]
    }

    #[test]
    fn a_censored_value_enters_only_the_thresholds_it_decides() {
        // Exact 1 decides every threshold.
        assert_eq!(decides(mic(1, Censor::Exact), 0), Some(true));
        assert_eq!(decides(mic(1, Censor::Exact), 1), Some(false));
        assert_eq!(decides(mic(1, Censor::Exact), 5), Some(false));
        // At most 1: not above 1 or higher, open below.
        assert_eq!(decides(mic(1, Censor::AtMost), 0), None);
        assert_eq!(decides(mic(1, Censor::AtMost), 1), Some(false));
        assert_eq!(decides(mic(1, Censor::AtMost), 3), Some(false));
        // Above 1: above 1 and lower, open from 2.
        assert_eq!(decides(mic(1, Censor::Above), -3), Some(true));
        assert_eq!(decides(mic(1, Censor::Above), 1), Some(true));
        assert_eq!(decides(mic(1, Censor::Above), 2), None);
        assert_eq!(step(mic(1, Censor::Above)), 2);
        assert_eq!(step(mic(1, Censor::AtMost)), 1);
    }

    #[test]
    fn the_read_off_is_the_median_step_of_the_monotone_sequence() {
        let (m, changed) = non_increasing(&[0.9, 0.25, 0.75, 0.1]);
        assert_eq!(m, vec![0.9, 0.5, 0.5, 0.1]);
        assert!(changed);
        // Monotone after: each value is at most the one before it.
        assert!(m.windows(2).all(|w| w[0] >= w[1]));
        assert_eq!(read_off(-1, &[0.9, 0.25, 0.75, 0.1]), (2, true));
        assert_eq!(read_off(-1, &[0.9, 0.6, 0.4, 0.1]), (1, false));
        assert_eq!(read_off(3, &[]), (3, false));
        assert_eq!(read_off(0, &[0.2, 0.8]), (2, true));
    }

    #[test]
    fn the_training_median_is_the_lower_median() {
        assert_eq!(lower_median(&mut [3, 1, 2, 4]), Some(2));
        assert_eq!(lower_median(&mut [5, 1, 3]), Some(3));
        assert_eq!(lower_median(&mut []), None);
    }

    #[test]
    fn the_training_median_reads_exact_mics_only() {
        // Synthetic: three in five genomes at most -4, the others exact 1 or
        // 2. Counted as exact, the censored values would put every fold's
        // median at -4.
        let (x, y, _, groups) = fixture(200);
        let mics: Vec<Option<Mic>> = (0..200)
            .map(|i| {
                Some(match i % 5 {
                    3 => mic(1, Censor::Exact),
                    4 => mic(2, Censor::Exact),
                    _ => mic(-4, Censor::AtMost),
                })
            })
            .collect();
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        let fit = fit_plan(&x, &y, &mics, &roles, 5, 3, &cfg, &[]);
        for (f, fold) in fit.folds.iter().enumerate() {
            let mut exact: Vec<i32> = (0..200)
                .filter(|&i| roles[i] != Role::Test(f) && i % 5 >= 3)
                .map(|i| mics[i].unwrap().log2)
                .collect();
            exact.sort_unstable();
            let want = exact[exact.len().div_ceil(2) - 1];
            assert_eq!(fold.median, Some(want), "fold {f}");
            assert!(want >= 1);
        }
    }

    #[test]
    fn the_released_arm_on_the_released_folds_is_evaluate_mic_bit_for_bit() {
        let (x, y, mics, _) = fixture(220);
        let cfg = config(42);
        let input = super::super::eval::MicInput {
            mic: &mics,
            breakpoint: None,
        };
        let released = super::super::eval::evaluate_mic(&x, &y, 3, &input, &cfg).unwrap();
        let with_mic = Bits::from_indices(220, (0..220).filter(|&i| mics[i].is_some()));
        let folds = super::super::training_folds(&y, &with_mic, None, cfg.folds, cfg.seed);
        let roles: Vec<Role> = folds
            .iter()
            .map(|&f| {
                if f == usize::MAX {
                    Role::Unused
                } else {
                    Role::Test(f)
                }
            })
            .collect();
        let fit = fit_plan(&x, &y, &mics, &roles, cfg.folds, 3, &cfg, &[Arm::Released]);
        assert_eq!(fit.released_unavailable, None);
        for i in 0..220 {
            match fit.released[i] {
                Some(p) => assert_eq!(p.to_bits(), released.predicted[i].to_bits()),
                None => assert!(released.predicted[i].is_nan()),
            }
        }
        let bps: Vec<_> = fit.folds.iter().map(|f| f.breakpoint).collect();
        assert_eq!(bps, released.fold_breakpoints);
    }

    /// The plan fitted twice: as drawn, and with fold 0's test genomes
    /// given another MIC (exact 6) and a resistant call. Fold 0's fits,
    /// breakpoint and median read only the other folds, so none of them may
    /// change.
    fn changed_test_fold() -> (PlanFit, PlanFit, Vec<Role>) {
        let (x, y, mics, groups) = fixture(240);
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        let a = fit_plan(&x, &y, &mics, &roles, 5, 3, &cfg, &both());
        let mut mics2 = mics.clone();
        let mut y2 = y.clone();
        for i in 0..240 {
            if roles[i] == Role::Test(0) && mics[i].is_some() {
                mics2[i] = Some(mic(6, Censor::Exact));
                y2.insert(i);
            }
        }
        let b = fit_plan(&x, &y2, &mics2, &roles, 5, 3, &cfg, &both());
        (a, b, roles)
    }

    #[test]
    fn fold_breakpoints_and_medians_read_no_test_genome() {
        let (a, b, _) = changed_test_fold();
        assert_eq!(a.folds[0].breakpoint, b.folds[0].breakpoint);
        assert_eq!(a.folds[0].median, b.folds[0].median);
        assert!(a.folds[0].breakpoint.is_some());
    }

    #[test]
    fn predictions_read_no_test_genome() {
        let (a, b, roles) = changed_test_fold();
        assert!(a.released_unavailable.is_none() && a.ordered_unavailable.is_none());
        for (i, r) in roles.iter().enumerate() {
            if *r == Role::Test(0) {
                assert_eq!(a.released[i], b.released[i], "sample {i}");
                assert_eq!(a.ordered[i], b.ordered[i], "sample {i}");
            }
        }
    }

    #[test]
    fn the_lineage_plan_keeps_each_lineage_in_one_fold_and_follows_the_seed() {
        let (_, y, _, groups) = fixture(240);
        let at = |s| lineage_roles(&y, &groups, &config(s));
        assert_ne!(at(42), at(43));
        for s in [42, 43] {
            let roles = at(s);
            let want: Vec<Role> = grouped_folds(&y, &groups, 5, s)
                .into_iter()
                .map(Role::Test)
                .collect();
            assert_eq!(roles, want);
            for g in 0..40u32 {
                let f: Vec<Role> = (0..240)
                    .filter(|&i| groups[i] == g)
                    .map(|i| roles[i])
                    .collect();
                assert!(f.windows(2).all(|w| w[0] == w[1]), "lineage {g}");
            }
        }
    }

    #[test]
    fn the_fits_follow_the_seed() {
        let (x, y, mics, groups) = fixture(240);
        let roles = lineage_roles(&y, &groups, &config(42));
        let fit = |s| fit_plan(&x, &y, &mics, &roles, 5, 3, &config(s), &both());
        let (a, b) = (fit(42), fit(43));
        assert_ne!(a.released, b.released);
        assert_ne!(a.ordered, b.ordered);
        assert_eq!(a.median, b.median);
        assert_eq!(fit(42), a);
    }

    #[test]
    fn ordered_predictions_are_steps_inside_the_training_range() {
        let (x, y, mics, groups) = fixture(240);
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        let fit = fit_plan(&x, &y, &mics, &roles, 5, 3, &cfg, &[Arm::Ordered]);
        assert!(fit.ordered_unavailable.is_none());
        assert!(fit.released.iter().all(Option::is_none));
        for (f, fold) in fit.folds.iter().enumerate() {
            let o = fold.ordered.as_ref().unwrap();
            assert_eq!(o.thresholds, o.fitted + o.constant + o.undecided);
            assert_eq!((o.lo, o.hi), (-2, 4));
            for i in 0..240 {
                if fit.fold_of[i] == Some(f) {
                    let s = fit.ordered[i].unwrap();
                    assert!((o.lo..=o.hi).contains(&s));
                }
            }
        }
        // Most exact MICs are read within one step.
        let t = fit.tested(&mics, &y);
        let exact: Vec<_> = t.iter().filter(|r| r.censor == Censor::Exact).collect();
        let hit = exact
            .iter()
            .filter(|r| (r.ordered.unwrap() - r.log2).abs() <= 1)
            .count();
        assert!(hit * 10 >= exact.len() * 8, "{hit} of {}", exact.len());
    }

    #[test]
    fn one_dilution_step_gives_its_step_and_no_threshold() {
        let (x, y, _, groups) = fixture(240);
        let mics: Vec<Option<Mic>> = (0..240).map(|_| Some(mic(2, Censor::Exact))).collect();
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        let fit = fit_plan(&x, &y, &mics, &roles, 5, 3, &cfg, &[Arm::Ordered]);
        assert!(fit.ordered.iter().all(|&p| p == Some(2)));
        assert!(
            fit.folds
                .iter()
                .all(|f| f.ordered.as_ref().unwrap().thresholds == 0)
        );
        assert!(fit.median.iter().all(|&p| p == Some(2)));
    }

    #[test]
    fn a_fold_without_an_mic_test_genome_is_not_fitted_and_the_gate_holds() {
        let (x, y, mut mics, groups) = fixture(240);
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        for i in 0..240 {
            if roles[i] == Role::Test(4) {
                mics[i] = None;
            }
        }
        let fit = fit_plan(&x, &y, &mics, &roles, 5, 3, &cfg, &both());
        assert_eq!(fit.folds[4].test_mic, 0);
        assert!(fit.folds[4].breakpoint.is_none() && fit.folds[4].ordered.is_none());
        assert!(fit.released_unavailable.is_none());
        let few: Vec<Option<Mic>> = (0..240)
            .map(|i| {
                if i < 99 {
                    mics[i].or(Some(mic(1, Censor::Exact)))
                } else {
                    None
                }
            })
            .collect();
        let gated = fit_plan(&x, &y, &few, &roles, 5, 3, &cfg, &both());
        assert!(gated.unavailable.is_some());
        assert!(gated.released.iter().all(Option::is_none));
    }

    #[test]
    fn copy_connected_groups_merge_bridged_groups_and_holdout_keeps_them_intact() {
        // 40 samples across 10 base groups (0..10), with duplicate copies
        // bridging base group 0 <-> 1 and 1 <-> 2 (transitive chain -> one
        // component), plus an outside-mask duplicate bridging 3 <-> 4 that
        // must NOT merge 3 and 4 when sample 12 (in group 3) is outside `train`.
        let n = 40;
        let base: Vec<u32> = (0..n).map(|i| (i / 4) as u32).collect();
        let duplicates = vec![vec![0, 4], vec![5, 8], vec![12, 16]];
        let train = Bits::from_indices(n, (0..n).filter(|&i| i != 12));
        let cc = connected_components_on_mask(&train, &base, &duplicates);
        // Groups 0 (0..4), 1 (4..8), 2 (8..12) all share one component id.
        let root012 = cc[0];
        for (i, &c) in cc.iter().enumerate().take(12) {
            assert_eq!(c, root012, "sample {i} should merge into 0-1-2 component");
        }
        // Group 3 (13..16) and group 4 (16..20) stay distinct because sample 12 is outside train.
        assert_ne!(cc[13], cc[16]);

        // Grouped holdout keeps every copy-connected component whole.
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let grouping = HoldoutGrouping {
            primary: &base,
            primary_unit: "study",
            primary_note: None,
            lineages: None,
            duplicates: &duplicates,
        };
        let (fit_m, val, info) =
            mic_grouped_holdout(&train, &y, Some(&grouping), 0.15, 42).unwrap();
        assert_eq!(info.unit, "study");
        assert_eq!(info.fallback, None);
        assert_eq!(fit_m.and(&val).count(), 0);
        assert_eq!(fit_m.count() + val.count(), train.count());
        let fit_comps: BTreeSet<u32> = fit_m.iter_ones().map(|i| cc[i]).collect();
        for i in val.iter_ones() {
            assert!(
                !fit_comps.contains(&cc[i]),
                "component {} split across fit/val",
                cc[i]
            );
        }

        // Predeclared fallback ladder: single primary study group falls back to lineage.
        let one_study = vec![0u32; n];
        let g_lin = HoldoutGrouping {
            primary: &one_study,
            primary_unit: "study",
            primary_note: None,
            lineages: Some(&base),
            duplicates: &duplicates,
        };
        let (_, _, info_lin) = mic_grouped_holdout(&train, &y, Some(&g_lin), 0.15, 42).unwrap();
        assert_eq!(info_lin.unit, "lineage");
        assert_eq!(
            info_lin.fallback.as_deref(),
            Some("primary_single_group_fallback_lineage")
        );

        // Single lineage group falls back to copy-only groups.
        let g_copy = HoldoutGrouping {
            primary: &one_study,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &duplicates,
        };
        let (_, _, info_copy) = mic_grouped_holdout(&train, &y, Some(&g_copy), 0.15, 42).unwrap();
        assert_eq!(info_copy.unit, "copy");
        assert_eq!(
            info_copy.fallback.as_deref(),
            Some("few_groups_fallback_copy_groups")
        );

        // All samples in one copy group falls back to sample holdout.
        let all_one_copy = vec![(0..n).collect::<Vec<_>>()];
        let g_sample = HoldoutGrouping {
            primary: &one_study,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &all_one_copy,
        };
        let (_, _, info_sample) =
            mic_grouped_holdout(&train, &y, Some(&g_sample), 0.15, 42).unwrap();
        assert_eq!(info_sample.unit, "sample");
        assert_eq!(
            info_sample.fallback.as_deref(),
            Some("single_copy_group_fallback_sample_holdout")
        );
    }

    /// Two study groups of one class each, made up: study 0 holds `a`
    /// resistant genomes, study 1 holds `b` susceptible ones, in lineages of
    /// 4. No split holds both classes on both sides, and `training_folds`
    /// puts both groups in fold 0, so the loose step makes the split itself:
    /// each study stays whole, val is the study nearest 15% of the genomes
    /// (study 0 on a tie), and the unit stays `study`.
    #[test]
    fn two_one_class_study_groups_stay_whole_at_every_size() {
        let sizes = [1usize, 2, 3, 5, 10, 50, 300, 2000];
        for &a in &sizes {
            for &b in &sizes {
                let n = a + b;
                let study: Vec<u32> = (0..n).map(|i| u32::from(i >= a)).collect();
                let lineage: Vec<u32> = (0..n)
                    .map(|i| {
                        if i < a {
                            (i / 4) as u32
                        } else {
                            1_000_000 + ((i - a) / 4) as u32
                        }
                    })
                    .collect();
                let y = Bits::from_indices(n, 0..a);
                let train = Bits::from_indices(n, 0..n);
                let grouping = HoldoutGrouping {
                    primary: &study,
                    primary_unit: "study",
                    primary_note: None,
                    lineages: Some(&lineage),
                    duplicates: &[],
                };
                let target = n as f64 * 0.15;
                let val_study = u32::from((b as f64 - target).abs() < (a as f64 - target).abs());
                for seed in 0..5u64 {
                    let (fit_m, val, info) =
                        mic_grouped_holdout(&train, &y, Some(&grouping), 0.15, seed).unwrap();
                    let case = format!("a={a} b={b} seed={seed}");
                    assert_eq!(info.unit, "study", "{case}");
                    assert_eq!(
                        info.fallback.as_deref(),
                        Some("study_no_two_class_split_kept_groups"),
                        "{case}"
                    );
                    assert_eq!(info.groups, 2, "{case}");
                    assert_eq!(fit_m.and(&val).count(), 0, "{case}");
                    assert_eq!(fit_m.count() + val.count(), train.count(), "{case}");
                    assert!(val.iter_ones().all(|i| study[i] == val_study), "{case}");
                    assert!(fit_m.iter_ones().all(|i| study[i] != val_study), "{case}");
                    assert!(fit_m.count() > 0 && val.count() > 0, "{case}");
                }
            }
        }
    }

    /// The loose step reads the training genomes alone, as in an outer fold
    /// where the cohort holds genomes outside them. Made up: study 0 holds 10
    /// resistant genomes, all training, and study 1 holds 30 susceptible
    /// ones, of which 4 are training. Over the training genomes study 1 (4)
    /// is nearest 15% of 14; over the cohort it would be study 0. Fit and val
    /// stay inside the training genomes.
    #[test]
    fn the_loose_step_sizes_groups_and_fits_on_the_training_genomes_alone() {
        let n = 40;
        let study: Vec<u32> = (0..n).map(|i| u32::from(i >= 10)).collect();
        let y = Bits::from_indices(n, 0..10);
        let train = Bits::from_indices(n, (0..10).chain(10..14));
        for seed in 0..5u64 {
            let (fit_m, val, groups, strict) =
                try_grouped_split(&train, &y, &study, "study", 0.15, seed).unwrap();
            assert!(!strict, "seed {seed}");
            assert_eq!(groups, 2, "seed {seed}");
            assert_eq!(
                val.iter_ones().collect::<Vec<_>>(),
                (10..14).collect::<Vec<_>>(),
                "seed {seed}"
            );
            assert_eq!(
                fit_m.iter_ones().collect::<Vec<_>>(),
                (0..10).collect::<Vec<_>>(),
                "seed {seed}"
            );
            assert_eq!(fit_m.and_not(&train).count(), 0, "seed {seed}");
        }
    }

    /// With 8 or more groups and no two-class split, the fold step runs
    /// before the loose step: val is the grouped fold nearest 15%, which here
    /// holds 2 groups. Made up: 12 studies of 5 genomes, study 0 resistant
    /// and the rest susceptible, so no split holds both classes on both
    /// sides. One study (5) is 4 from the target of 9; two (10) are 1 from it.
    #[test]
    fn with_eight_or_more_groups_val_is_the_nearest_fold_not_one_group() {
        let n = 60;
        let study: Vec<u32> = (0..n).map(|i| (i / 5) as u32).collect();
        let y = Bits::from_indices(n, 0..5);
        let train = Bits::from_indices(n, 0..n);
        for seed in 0..5u64 {
            let (fit_m, val, groups, strict) =
                try_grouped_split(&train, &y, &study, "study", 0.15, seed).unwrap();
            assert!(!strict, "seed {seed}");
            assert_eq!(groups, 12, "seed {seed}");
            let val_groups: BTreeSet<u32> = val.iter_ones().map(|i| study[i]).collect();
            let fit_groups: BTreeSet<u32> = fit_m.iter_ones().map(|i| study[i]).collect();
            assert!(val_groups.is_disjoint(&fit_groups), "seed {seed}");
            assert_eq!(fit_m.count() + val.count(), train.count(), "seed {seed}");
            assert!(
                val_groups.len() >= 2,
                "seed {seed}: val holds {} group(s)",
                val_groups.len()
            );
        }
    }

    /// A copy pair through a genome outside the mask joins nothing: genome 2
    /// is outside, so the pairs (0, 2) and (2, 4) leave 0 and 4 apart.
    #[test]
    fn a_copy_pair_through_a_genome_outside_the_mask_joins_nothing() {
        let base: Vec<u32> = (0..6).collect();
        let mask = Bits::from_indices(6, [0, 1, 3, 4, 5]);
        let cc = connected_components_on_mask(&mask, &base, &[vec![0, 2], vec![2, 4]]);
        assert_eq!(cc, vec![0, 1, 2, 3, 4, 5]);
    }

    /// A genome outside the mask that shares a base group gives that group
    /// no id: the group's id is its lowest index inside the mask.
    #[test]
    fn a_component_id_is_its_lowest_index_inside_the_mask() {
        let base = vec![0, 0, 0, 1, 1, 1];
        let mask = Bits::from_indices(6, [1, 2, 4, 5]);
        let cc = connected_components_on_mask(&mask, &base, &[]);
        assert_eq!((cc[1], cc[2]), (1, 1));
        assert_eq!((cc[4], cc[5]), (4, 4));
    }

    /// Made up: 2 to 7 singleton lineages of alternating class, too few for
    /// a split with both classes on both sides, so the loose step decides.
    /// It never returns an empty fit or validation side.
    #[test]
    fn the_loose_split_never_leaves_a_side_empty() {
        for n in 2..=7usize {
            let groups: Vec<u32> = (0..n as u32).collect();
            let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
            let train = Bits::from_indices(n, 0..n);
            let grouping = HoldoutGrouping {
                primary: &groups,
                primary_unit: "lineage",
                primary_note: None,
                lineages: None,
                duplicates: &[],
            };
            for seed in 0..5u64 {
                let (fit_m, val, info) =
                    mic_grouped_holdout(&train, &y, Some(&grouping), 0.15, seed).unwrap();
                assert_eq!(info.unit, "lineage", "n={n} seed={seed}");
                assert!(val.count() > 0, "n={n} seed={seed}: empty validation");
                assert!(fit_m.count() > 0, "n={n} seed={seed}: empty fit");
            }
        }
    }

    /// Fold f draws its grouped holdout with seed + f. Each fold's
    /// grouped-holdout predictions equal a fit rebuilt on the holdout that
    /// `mic_grouped_holdout` gives at seed + f; on the holdout of the plain
    /// seed, some later fold predicts otherwise.
    #[test]
    fn each_fold_draws_its_grouped_holdout_with_seed_plus_fold() {
        let (x, y, mics, groups) = fixture(240);
        let n = x.cols;
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let value: Vec<f64> = mics
            .iter()
            .map(|m| m.map_or(0.0, |v| v.log2 as f64))
            .collect();
        let censor: Vec<Censor> = mics
            .iter()
            .map(|m| m.map_or(Censor::Exact, |v| v.censor))
            .collect();
        let obj = Objective::Censored {
            value: &value,
            censor: &censor,
        };
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        let fit = fit_plan_with_groups(
            &x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &[Arm::GroupedHoldout],
            Some(&grouping),
        );
        let mut plain_seed_differs = false;
        for f in 0..5 {
            let in_fold = |i: usize| matches!(roles[i], Role::Test(g) if g == f);
            let train = Bits::from_indices(n, (0..n).filter(|&i| mics[i].is_some() && !in_fold(i)));
            let test = Bits::from_indices(n, (0..n).filter(|&i| mics[i].is_some() && in_fold(i)));
            let params = GbtParams {
                seed: draw_seed(&cfg).wrapping_add(f as u64),
                tie: cfg.tie_rule,
                ..cfg.gbt
            };
            let predict = |holdout_seed: u64| {
                let (fit_m, val, _) =
                    mic_grouped_holdout(&train, &y, Some(&grouping), 0.15, holdout_seed).unwrap();
                let cx = training_candidates(&x, &fit_m, 3).0;
                let feats = screen_regression(&cx, &value, &fit_m, cfg.screened_features);
                gbt::fit(&cx, &obj, &fit_m, &val, &feats, &params).margin(&cx)
            };
            let want = predict(cfg.seed.wrapping_add(f as u64));
            for i in test.iter_ones() {
                assert_eq!(fit.grouped_holdout[i], Some(want[i]), "fold {f} genome {i}");
            }
            if f > 0 {
                let plain = predict(cfg.seed);
                plain_seed_differs |= test.iter_ones().any(|i| plain[i] != want[i]);
            }
        }
        assert!(plain_seed_differs);
    }

    /// A made-up plan of 1 fold: 200 genomes, the first 60 tested, lineages
    /// of 5, the reported call alternating, and 6 random features (seed 224).
    /// Returns it with fold 0's grouped holdout at `config(42)`.
    fn one_fold_plan() -> (BitMatrix, Bits, Vec<Role>, Vec<u32>, Bits, Bits) {
        let n = 200;
        let mut rng = ChaCha8Rng::seed_from_u64(224);
        let mut x = BitMatrix::with_cols(n);
        for _ in 0..6 {
            let row: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.4)).collect();
            x.push_row(Bits::from_indices(n, row).words());
        }
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let roles: Vec<Role> = (0..n)
            .map(|i| if i < 60 { Role::Test(0) } else { Role::Train })
            .collect();
        let groups: Vec<u32> = (0..n).map(|i| (i / 5) as u32).collect();
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let train = Bits::from_indices(n, 60..n);
        let (fit_m, val, _) =
            mic_grouped_holdout(&train, &y, Some(&grouping), 0.15, config(42).seed).unwrap();
        (x, y, roles, groups, fit_m, val)
    }

    fn lineage_grouping(groups: &[u32]) -> HoldoutGrouping<'_> {
        HoldoutGrouping {
            primary: groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        }
    }

    /// Every validation genome is at most 2^2000, so its NLL is exactly 0 at
    /// every sigma: the 3 sigmas tie, and the first is kept.
    #[test]
    fn aft_keeps_the_first_sigma_on_an_exact_validation_tie() {
        let (x, y, roles, groups, _, val) = one_fold_plan();
        let mics: Vec<Option<Mic>> = (0..x.cols)
            .map(|i| {
                Some(if val.contains(i) {
                    mic(2000, Censor::AtMost)
                } else {
                    mic((i % 5) as i32 - 2, Censor::Exact)
                })
            })
            .collect();
        let fit = fit_plan_with_groups(
            &x,
            &y,
            &mics,
            &roles,
            1,
            5,
            &config(42),
            &[Arm::Aft],
            Some(&lineage_grouping(&groups)),
        );
        let aft = fit.folds[0].aft.as_ref().unwrap();
        assert_eq!(aft.val_nll, 0.0);
        assert_eq!(aft.sigma, AFT_SIGMAS[0]);
    }

    /// At min_support 3 the censored screen needs 6 comparable fit genomes.
    /// Made up: 4 fit genomes are exact at 1 to 4 and the other training
    /// genomes are at most 2^5, so 4 are comparable and the screen falls back.
    #[test]
    fn the_censored_screen_needs_twice_min_support_comparable_genomes() {
        let (x, y, roles, groups, fit_m, _) = one_fold_plan();
        let mut mics: Vec<Option<Mic>> = (0..x.cols)
            .map(|i| {
                Some(if i < 60 {
                    mic((i % 5) as i32 - 2, Censor::Exact)
                } else {
                    mic(5, Censor::AtMost)
                })
            })
            .collect();
        for (k, i) in fit_m.iter_ones().take(4).enumerate() {
            mics[i] = Some(mic(k as i32 + 1, Censor::Exact));
        }
        let fit = fit_plan_with_groups(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &config(42),
            &[Arm::CensoredScreen],
            Some(&lineage_grouping(&groups)),
        );
        let screen = &fit.folds[0].censored_screen.as_ref().unwrap().screen;
        assert_eq!(screen.comparable_samples, 4);
        assert_eq!(
            screen.fallback.as_deref(),
            Some("low_comparable_support_4_below_6_fallback_raw")
        );
    }

    /// The grouped-holdout arm stops early on its validation genomes. Made up:
    /// MICs follow feature 0 on fit; validation genomes follow it or run
    /// against it, and the 2 runs keep different numbers of trees.
    #[test]
    fn the_grouped_holdout_arm_stops_early_on_validation_genomes() {
        let (x, y, roles, groups, _, val) = one_fold_plan();
        let follows = |i: usize| crate::bits::get(x.row(0), i);
        let run = |against: bool| {
            let mics: Vec<Option<Mic>> = (0..x.cols)
                .map(|i| {
                    let up = follows(i) != (against && val.contains(i));
                    Some(mic(if up { 2 } else { -1 }, Censor::Exact))
                })
                .collect();
            let fit = fit_plan_with_groups(
                &x,
                &y,
                &mics,
                &roles,
                1,
                5,
                &config(42),
                &[Arm::GroupedHoldout],
                Some(&lineage_grouping(&groups)),
            );
            fit.folds[0].grouped_holdout.as_ref().unwrap().trees
        };
        let (with, against) = (run(false), run(true));
        assert!(with > against, "trees {with} and {against}");
    }

    #[test]
    fn grouped_arms_split_before_screening_and_keep_released_and_ordered_bit_identical() {
        let (x, y, mics, groups) = fixture(240);
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let all_arms = [
            Arm::Released,
            Arm::Ordered,
            Arm::GroupedHoldout,
            Arm::CensoredScreen,
            Arm::Aft,
        ];
        let legacy = fit_plan(&x, &y, &mics, &roles, 5, 3, &cfg, &both());
        let combined = fit_plan_with_groups(
            &x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &all_arms,
            Some(&grouping),
        );
        // Released and ordered outputs are bit-for-bit identical whether new arms run or not.
        assert_eq!(legacy.released, combined.released);
        assert_eq!(legacy.ordered, combined.ordered);
        assert_eq!(legacy.median, combined.median);
        assert_eq!(combined.grouped_holdout_unavailable, None);
        assert_eq!(combined.censored_screen_unavailable, None);
        assert_eq!(combined.aft_unavailable, None);

        // Mutating outer test fold 0 changes nothing in fold 0's predictions or metadata.
        let mut mics2 = mics.clone();
        let mut y2 = y.clone();
        for i in 0..240 {
            if roles[i] == Role::Test(0) && mics[i].is_some() {
                mics2[i] = Some(mic(6, Censor::Exact));
                y2.insert(i);
            }
        }
        let combined2 = fit_plan_with_groups(
            &x,
            &y2,
            &mics2,
            &roles,
            5,
            3,
            &cfg,
            &all_arms,
            Some(&grouping),
        );
        for (i, &role) in roles.iter().enumerate() {
            if role == Role::Test(0) {
                assert_eq!(combined.grouped_holdout[i], combined2.grouped_holdout[i]);
                assert_eq!(combined.censored_screen[i], combined2.censored_screen[i]);
                assert_eq!(combined.aft[i], combined2.aft[i]);
            }
        }
        assert_eq!(
            combined.folds[0].grouped_holdout,
            combined2.folds[0].grouped_holdout
        );
        assert_eq!(
            combined.folds[0].censored_screen,
            combined2.folds[0].censored_screen
        );
        let aft0 = combined.folds[0].aft.as_ref().unwrap();
        let aft0_b = combined2.folds[0].aft.as_ref().unwrap();
        assert_eq!(aft0.sigma, aft0_b.sigma);
        assert_eq!(aft0.val_nll.to_bits(), aft0_b.val_nll.to_bits());
        assert_eq!(aft0.trees, aft0_b.trees);

        // Check split-before-screening explicitly on fold 0's (fit_m, val):
        // mutating `val`'s targets and features cannot change `training_candidates`
        // or `screen_mic_censored` on `fit_m`.
        let train0 = Bits::from_indices(
            240,
            (0..240).filter(|&i| mics[i].is_some() && roles[i] != Role::Test(0)),
        );
        let (fit_m, val, _) =
            mic_grouped_holdout(&train0, &y, Some(&grouping), 0.15, cfg.seed).unwrap();
        let value: Vec<f64> = (0..240)
            .map(|i| mics[i].map_or(0.0, |m| m.log2 as f64))
            .collect();
        let censor: Vec<Censor> = (0..240)
            .map(|i| mics[i].map_or(Censor::Exact, |m| m.censor))
            .collect();
        let (cx_a, rows_a) = training_candidates(&x, &fit_m, 3);
        let (scr_a, st_a) = screen_mic_censored(&cx_a, &value, &censor, &fit_m, 12, 6);

        let mut x_mut = BitMatrix::with_cols(240);
        for f in 0..x.rows {
            let mut b = Bits::from_indices(
                240,
                (0..240).filter(|&i| (x.row(f)[i / 64] >> (i % 64)) & 1 == 1),
            );
            for i in val.iter_ones() {
                if b.contains(i) {
                    b = b.and_not(&Bits::from_indices(240, [i]));
                } else {
                    b.insert(i);
                }
            }
            x_mut.push_row(b.words());
        }
        let mut val_mut = value.clone();
        let mut cen_mut = censor.clone();
        for i in val.iter_ones() {
            val_mut[i] = 42.0;
            cen_mut[i] = Censor::Above;
        }
        let (cx_b, rows_b) = training_candidates(&x_mut, &fit_m, 3);
        let (scr_b, st_b) = screen_mic_censored(&cx_b, &val_mut, &cen_mut, &fit_m, 12, 6);
        assert_eq!(rows_a, rows_b);
        assert_eq!(scr_a, scr_b);
        assert_eq!(st_a, st_b);
    }

    #[test]
    fn aft_tunes_sigma_emits_nlls_and_survives_all_one_sided_training_folds() {
        let (x, y, mics, groups) = fixture(240);
        let cfg = config(42);
        let roles = lineage_roles(&y, &groups, &cfg);
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let fit = fit_plan_with_groups(
            &x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &[Arm::GroupedHoldout, Arm::CensoredScreen, Arm::Aft],
            Some(&grouping),
        );
        assert_eq!(fit.aft_unavailable, None);
        for fold in &fit.folds {
            let aft = fold.aft.as_ref().unwrap();
            assert!(AFT_SIGMAS.contains(&aft.sigma));
            assert!(aft.val_nll.is_finite() && aft.val_nll >= 0.0);
            assert!(aft.test_nll.is_finite() && aft.test_nll >= 0.0);
            assert_eq!(aft.holdout.unit, "lineage");
            assert_eq!(aft.holdout.fallback, None);
            assert_eq!(aft.screen.fallback, None);
        }
        // Most exact MICs are within one dilution step on the synthetic fixture.
        let tested = fit.tested(&mics, &y);
        let exact: Vec<_> = tested
            .iter()
            .filter(|r| r.censor == Censor::Exact)
            .collect();
        let hit = exact
            .iter()
            .filter(|r| (r.aft.unwrap().round() as i32 - r.log2).abs() <= 1)
            .count();
        assert!(
            hit * 10 >= exact.len() * 8,
            "aft EA-exact {hit} of {}",
            exact.len()
        );

        // One-sided training fold: fold 0 tests 60 Exact MICs (clearing the
        // MIN_EXACT=50 gate) while training strictly on 100 AtMost(-2) MICs.
        let n = 160;
        let (x2, y2, _, g2) = fixture(n);
        let roles2: Vec<Role> = (0..n)
            .map(|i| if i < 60 { Role::Test(0) } else { Role::Train })
            .collect();
        let mics2: Vec<Option<Mic>> = (0..n)
            .map(|i| {
                Some(if i < 60 {
                    mic((i % 4) as i32 - 1, Censor::Exact)
                } else {
                    mic(-2, Censor::AtMost)
                })
            })
            .collect();
        let grouping2 = HoldoutGrouping {
            primary: &g2,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let one_sided = fit_plan_with_groups(
            &x2,
            &y2,
            &mics2,
            &roles2,
            1,
            3,
            &cfg,
            &[Arm::GroupedHoldout, Arm::CensoredScreen, Arm::Aft],
            Some(&grouping2),
        );
        assert_eq!(one_sided.unavailable, None);
        assert_eq!(one_sided.grouped_holdout_unavailable, None);
        assert_eq!(one_sided.censored_screen_unavailable, None);
        assert_eq!(one_sided.aft_unavailable, None);
        let aft_f = one_sided.folds[0].aft.as_ref().unwrap();
        assert!(aft_f.val_nll.is_finite() && aft_f.test_nll.is_finite());
        assert!(
            aft_f
                .screen
                .fallback
                .as_deref()
                .is_some_and(|s| s.starts_with("zero_gehan_variance_"))
        );
        for i in 0..60 {
            assert!(one_sided.grouped_holdout[i].unwrap().is_finite());
            assert!(one_sided.censored_screen[i].unwrap().is_finite());
            assert!(one_sided.aft[i].unwrap().is_finite());
        }
    }

    #[test]
    fn grouped_arms_end_to_end_kill_val_candidate_screen_and_sigma_leaks() {
        let n = 160;
        let roles: Vec<Role> = (0..n)
            .map(|i| if i < 50 { Role::Test(0) } else { Role::Train })
            .collect();
        let groups: Vec<u32> = (0..n).map(|i| (i / 10) as u32).collect();
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let train0 = Bits::from_indices(n, 50..n);
        let mut cfg = config(42);
        cfg.screened_features = 1;
        let (fit_m, val, info0) =
            mic_grouped_holdout(&train0, &y, Some(&grouping), 0.15, cfg.seed).unwrap();
        assert_eq!(info0.unit, "lineage");
        assert_eq!(info0.fallback, None);
        let fit_list: Vec<usize> = fit_m.iter_ones().collect();
        let val_list: Vec<usize> = val.iter_ones().collect();
        let m4 = (fit_list.len() / 4) * 4;
        let v4 = (val_list.len() / 4) * 4;
        assert!(m4 >= 80 && v4 >= 8, "fit={m4} val={v4}");

        // Feature 0: genuine signal on fit_m (and gentle signal on val).
        // Feature 1: strictly orthogonal to MIC on fit_m, strongly correlated on val_mut.
        // Feature 2: support 4 (< min_support=5) on fit_m; 0 in val_base, 5 in val_mut
        // (crosses min_support on train ONLY via val).
        let mut f0 = Bits::zeros(n);
        let mut f1 = Bits::zeros(n);
        let mut f2_base = Bits::zeros(n);
        let mut f2_mut = Bits::zeros(n);
        for i in 0..50 {
            if i % 2 == 0 {
                f0.insert(i);
            }
            if (i / 2) % 2 == 0 {
                f1.insert(i);
            }
        }
        for (k, &i) in fit_list[..m4].iter().enumerate() {
            if k % 2 == 0 {
                f0.insert(i);
            }
            if (k / 2) % 2 == 0 {
                f1.insert(i);
            }
        }
        for (k, &i) in val_list[..v4].iter().enumerate() {
            if k % 2 == 0 {
                f0.insert(i);
            }
            if (k / 2) % 2 == 0 {
                f1.insert(i);
            }
        }
        for &i in &fit_list[..4] {
            f2_base.insert(i);
            f2_mut.insert(i);
        }
        for &i in &val_list[..5] {
            f2_mut.insert(i);
        }

        let make_matrix = |f2: &Bits| {
            let mut x = BitMatrix::with_cols(n);
            x.push_row(f0.words());
            x.push_row(f1.words());
            x.push_row(f2.words());
            x
        };
        let x_base = make_matrix(&f2_base);
        let x_mut = make_matrix(&f2_mut);

        // On fit_m: first 8 balanced rows carry +-1 for f0 (perfectly balanced across f1),
        // remaining fit_m rows are Exact(0). Thus f1 has exact 0 signal on fit_m.
        let mut mics_base = vec![Some(mic(0, Censor::Exact)); n];
        for (i, slot) in mics_base.iter_mut().enumerate().take(50) {
            *slot = Some(mic(if f0.contains(i) { 1 } else { -1 }, Censor::Exact));
        }
        for (k, &i) in fit_list[..8].iter().enumerate() {
            mics_base[i] = Some(mic(if k % 2 == 0 { 1 } else { -1 }, Censor::Exact));
        }
        let mut mics_mut = mics_base.clone();
        for &i in &val_list[..v4] {
            mics_base[i] = Some(mic(if f0.contains(i) { 1 } else { -1 }, Censor::Exact));
            let v = match (f1.contains(i), f0.contains(i)) {
                (true, true) => 4,
                (true, false) => 3,
                (false, true) => -3,
                (false, false) => -4,
            };
            mics_mut[i] = Some(mic(v, Censor::Exact));
        }

        let arms = [Arm::GroupedHoldout, Arm::CensoredScreen, Arm::Aft];
        let base_fit = fit_plan_with_groups(
            &x_base,
            &y,
            &mics_base,
            &roles,
            1,
            5,
            &cfg,
            &arms,
            Some(&grouping),
        );
        let mut_fit = fit_plan_with_groups(
            &x_mut,
            &y,
            &mics_mut,
            &roles,
            1,
            5,
            &cfg,
            &arms,
            Some(&grouping),
        );

        let (bf, mf) = (&base_fit.folds[0], &mut_fit.folds[0]);
        let (bg, mg) = (
            bf.grouped_holdout.as_ref().unwrap(),
            mf.grouped_holdout.as_ref().unwrap(),
        );
        let (bc, mc) = (
            bf.censored_screen.as_ref().unwrap(),
            mf.censored_screen.as_ref().unwrap(),
        );
        let (ba, ma) = (bf.aft.as_ref().unwrap(), mf.aft.as_ref().unwrap());

        // Candidate count ignores val-only support boost (f2 dropped in both).
        assert_eq!(bg.candidates, 2);
        assert_eq!(mg.candidates, 2);
        assert_eq!(bc.candidates, 2);
        assert_eq!(mc.candidates, 2);
        assert_eq!(ba.candidates, 2);
        assert_eq!(ma.candidates, 2);

        // Censored screening reads strictly fit_m (bit-identical under val mutation).
        assert_eq!(bc.screen, mc.screen);
        assert_eq!(ba.screen, ma.screen);
        assert_eq!(bc.screen.fit_samples, bc.holdout.fit_mic);
        assert_eq!(ba.screen.fit_samples, ba.holdout.fit_mic);

        // Even under strong val-only correlation on f1, all three arms screen f0 on fit_m
        // (trees >= 1 and strictly separate test f0 carriers from non-carriers).
        assert!(mg.trees >= 1 && mc.trees >= 1 && ma.trees >= 1);
        assert!(mut_fit.grouped_holdout[0].unwrap() > mut_fit.grouped_holdout[1].unwrap());
        assert!(mut_fit.censored_screen[0].unwrap() > mut_fit.censored_screen[1].unwrap());
        assert!(mut_fit.aft[0].unwrap() > mut_fit.aft[1].unwrap());

        // Sigma selection must minimize interval NLL on val, not fit_m:
        // noiseless fit_m (+2/-2) prefers sigma=0.5, while high-spread val (+-4 around +-2)
        // strictly prefers sigma=1.5.
        let mut x_sig = BitMatrix::with_cols(n);
        x_sig.push_row(f0.words());
        let mut mics_sig = vec![Some(mic(0, Censor::Exact)); n];
        for (i, slot) in mics_sig.iter_mut().enumerate().take(50) {
            *slot = Some(mic(if f0.contains(i) { 2 } else { -2 }, Censor::Exact));
        }
        for &i in &fit_list {
            mics_sig[i] = Some(mic(if f0.contains(i) { 2 } else { -2 }, Censor::Exact));
        }
        for (k, &i) in val_list.iter().enumerate() {
            let base_v = if f0.contains(i) { 2 } else { -2 };
            let jitter = if (k / 2) % 2 == 0 { 4 } else { -4 };
            mics_sig[i] = Some(mic(base_v + jitter, Censor::Exact));
        }
        let sig_fit = fit_plan_with_groups(
            &x_sig,
            &y,
            &mics_sig,
            &roles,
            1,
            5,
            &cfg,
            &[Arm::Aft],
            Some(&grouping),
        );
        let aft_sig = sig_fit.folds[0].aft.as_ref().unwrap();
        assert_eq!(aft_sig.sigma, 1.5);
        assert!(
            aft_sig.val_nll > 2.0,
            "val_nll={} should reflect high-spread val, not noiseless fit_m",
            aft_sig.val_nll
        );
    }

    #[test]
    fn amr_plus_k31_resid_exact_zero_tree_control_matches_aft_amr_bit_for_bit() {
        // AMR features perfectly determine exact MIC; K31 features are pure
        // independent noise. Stage 2 must keep 0 residual trees and reproduce
        // aft-amr bit-for-bit before rounding.
        let n = 240;
        let mut rng = ChaCha8Rng::seed_from_u64(101);
        let a0: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let a1: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let mut amr_x = BitMatrix::with_cols(n);
        for r in [&a0, &a1] {
            amr_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| r[i])).words());
        }
        let mut k31_x = BitMatrix::with_cols(n);
        for _ in 0..20 {
            let bits: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.4)).collect();
            k31_x.push_row(Bits::from_indices(n, bits).words());
        }
        let mics: Vec<Option<Mic>> = (0..n)
            .map(|i| {
                let v = -2 + 3 * a0[i] as i32 + 2 * a1[i] as i32;
                Some(mic(v, Censor::Exact))
            })
            .collect();
        let y = Bits::from_indices(n, (0..n).filter(|&i| mics[i].unwrap().log2 > 0));
        let groups: Vec<u32> = (0..n).map(|i| (i % 40) as u32).collect();
        let cfg = EvalConfig {
            seed: 42,
            gbt: GbtParams {
                rounds: 250,
                max_depth: 2,
                colsample: 1.0,
                patience: 25,
                ..Default::default()
            },
            screened_features: 12,
            ..Default::default()
        };
        let roles = lineage_roles(&y, &groups, &cfg);
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let arms = [
            Arm::Aft,
            Arm::AftAmr,
            Arm::LinearAftAmr,
            Arm::AmrPlusK31Resid,
        ];
        let fit = fit_plan_with_programs(
            &k31_x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &arms,
            Some(&grouping),
            Some(&amr_x),
        );
        assert_eq!(fit.aft_unavailable, None);
        assert_eq!(fit.aft_amr_unavailable, None);
        assert_eq!(fit.linear_aft_amr_unavailable, None);
        assert_eq!(fit.amr_plus_k31_resid_unavailable, None);

        for (f, fold) in fit.folds.iter().enumerate() {
            let aft = fold.aft.as_ref().unwrap();
            let amr = fold.aft_amr.as_ref().unwrap();
            let lin = fold.linear_aft_amr.as_ref().unwrap();
            let res = fold.amr_plus_k31_resid.as_ref().unwrap();
            // All four arms share the exact same grouped holdout.
            assert_eq!(amr.holdout, aft.holdout, "fold {f}");
            assert_eq!(lin.holdout, aft.holdout, "fold {f}");
            assert_eq!(res.holdout, aft.holdout, "fold {f}");
            assert_eq!(res.base_arm, "aft-amr");
            assert_eq!(res.base_trees, amr.trees);
            assert_eq!(
                res.residual_trees, 0,
                "fold {f} grew spurious residual trees"
            );
            assert_eq!(res.sigma, amr.sigma);
            assert_eq!(res.base_val_nll.to_bits(), amr.val_nll.to_bits());
            assert_eq!(res.val_nll.to_bits(), amr.val_nll.to_bits());
            assert_eq!(res.test_nll.to_bits(), amr.test_nll.to_bits());
        }
        // Every tested prediction matches aft-amr bit-for-bit before rounding.
        for i in 0..n {
            assert!(fit.fold_of[i].is_some());
            assert_eq!(
                fit.amr_plus_k31_resid[i].unwrap().to_bits(),
                fit.aft_amr[i].unwrap().to_bits(),
                "sample {i}"
            );
        }

        // Running amr-plus-k31-resid without aft-amr produces the exact same predictions.
        let resid_only = fit_plan_with_programs(
            &k31_x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &[Arm::AmrPlusK31Resid],
            Some(&grouping),
            Some(&amr_x),
        );
        for i in 0..n {
            assert_eq!(
                resid_only.amr_plus_k31_resid[i].unwrap().to_bits(),
                fit.amr_plus_k31_resid[i].unwrap().to_bits(),
                "standalone resid sample {i}"
            );
        }

        // Missing program matrix marks AMR arms unavailable cleanly.
        let missing = fit_plan_with_programs(
            &k31_x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &[Arm::AftAmr, Arm::LinearAftAmr, Arm::AmrPlusK31Resid],
            Some(&grouping),
            None,
        );
        assert!(missing.aft_amr_unavailable.is_some());
        assert!(missing.linear_aft_amr_unavailable.is_some());
        assert!(missing.amr_plus_k31_resid_unavailable.is_some());
        assert!(missing.aft_amr.iter().all(Option::is_none));
    }

    #[test]
    fn amr_plus_k31_resid_recovers_k31_residual_signal_and_beats_aft_amr() {
        // AMR explains primary shift (+2 on a0); K31 row 0 explains orthogonal
        // residual shift (+3 on k0) absent from AMR.
        let n = 240;
        let mut rng = ChaCha8Rng::seed_from_u64(202);
        let a0: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let a_noise: Vec<bool> = (0..n).map(|_| rng.random_bool(0.4)).collect();
        let k0: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let mut amr_x = BitMatrix::with_cols(n);
        for r in [&a0, &a_noise] {
            amr_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| r[i])).words());
        }
        let mut k31_x = BitMatrix::with_cols(n);
        k31_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| k0[i])).words());
        for _ in 0..15 {
            let bits: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.4)).collect();
            k31_x.push_row(Bits::from_indices(n, bits).words());
        }
        let mics: Vec<Option<Mic>> = (0..n)
            .map(|i| {
                let v = -2 + 2 * a0[i] as i32 + 3 * k0[i] as i32;
                let m = if v <= -2 && i % 5 == 0 {
                    mic(-2, Censor::AtMost)
                } else if v >= 3 && i % 5 == 1 {
                    mic(2, Censor::Above)
                } else {
                    mic(v, Censor::Exact)
                };
                Some(m)
            })
            .collect();
        let y = Bits::from_indices(n, (0..n).filter(|&i| step(mics[i].unwrap()) > 0));
        let groups: Vec<u32> = (0..n).map(|i| (i % 40) as u32).collect();
        let cfg = EvalConfig {
            seed: 42,
            gbt: GbtParams {
                rounds: 100,
                max_depth: 2,
                colsample: 1.0,
                patience: 20,
                ..Default::default()
            },
            screened_features: 12,
            ..Default::default()
        };
        let roles = lineage_roles(&y, &groups, &cfg);
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let fit = fit_plan_with_programs(
            &k31_x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &[Arm::AftAmr, Arm::LinearAftAmr, Arm::AmrPlusK31Resid],
            Some(&grouping),
            Some(&amr_x),
        );
        assert_eq!(fit.aft_amr_unavailable, None);
        assert_eq!(fit.linear_aft_amr_unavailable, None);
        assert_eq!(fit.amr_plus_k31_resid_unavailable, None);

        for (f, fold) in fit.folds.iter().enumerate() {
            let amr = fold.aft_amr.as_ref().unwrap();
            let res = fold.amr_plus_k31_resid.as_ref().unwrap();
            assert!(res.residual_trees > 0, "fold {f} kept no residual trees");
            assert!(
                res.val_nll < amr.val_nll - 0.2,
                "fold {f}: res val_nll={} did not beat amr {}",
                res.val_nll,
                amr.val_nll
            );
            assert!(
                res.test_nll < amr.test_nll - 0.2,
                "fold {f}: res test_nll={} did not beat amr {}",
                res.test_nll,
                amr.test_nll
            );
        }
    }

    #[test]
    fn amr_and_residual_arms_block_val_and_test_leakage() {
        let n = 160;
        let roles: Vec<Role> = (0..n)
            .map(|i| if i < 50 { Role::Test(0) } else { Role::Train })
            .collect();
        let groups: Vec<u32> = (0..n).map(|i| (i / 10) as u32).collect();
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let train0 = Bits::from_indices(n, 50..n);
        let mut cfg = config(42);
        cfg.screened_features = 1;
        let (fit_m, val, _) =
            mic_grouped_holdout(&train0, &y, Some(&grouping), 0.15, cfg.seed).unwrap();
        let fit_list: Vec<usize> = fit_m.iter_ones().collect();
        let val_list: Vec<usize> = val.iter_ones().collect();
        let m4 = (fit_list.len() / 4) * 4;
        let v4 = (val_list.len() / 4) * 4;

        // Build AMR matrix and K31 matrix with:
        // - row 0: true fit_m signal
        // - row 1: orthogonal on fit_m, correlated on val_mut
        // - row 2: support 4 on fit_m (< min_support=5), boosted on val_mut
        let mut a0 = Bits::zeros(n);
        let mut a1 = Bits::zeros(n);
        let mut a2_base = Bits::zeros(n);
        let mut a2_mut = Bits::zeros(n);
        let mut k0 = Bits::zeros(n);
        let mut k1 = Bits::zeros(n);
        let mut k2_base = Bits::zeros(n);
        let mut k2_mut = Bits::zeros(n);
        for i in 0..50 {
            if i % 2 == 0 {
                a0.insert(i);
            }
            if (i / 2) % 2 == 0 {
                a1.insert(i);
                k0.insert(i);
            }
            if (i / 4) % 2 == 0 {
                k1.insert(i);
            }
        }
        for (k, &i) in fit_list[..m4].iter().enumerate() {
            if k % 2 == 0 {
                a0.insert(i);
            }
            if (k / 2) % 2 == 0 {
                a1.insert(i);
                k0.insert(i);
            }
            if (k / 4) % 2 == 0 {
                k1.insert(i);
            }
        }
        for (k, &i) in val_list[..v4].iter().enumerate() {
            if k % 2 == 0 {
                a0.insert(i);
            }
            if (k / 2) % 2 == 0 {
                a1.insert(i);
                k0.insert(i);
            }
            if (k / 4) % 2 == 0 {
                k1.insert(i);
            }
        }
        for &i in &fit_list[..4] {
            a2_base.insert(i);
            a2_mut.insert(i);
            k2_base.insert(i);
            k2_mut.insert(i);
        }
        for &i in &val_list[..5] {
            a2_mut.insert(i);
            k2_mut.insert(i);
        }

        let make3 = |r0: &Bits, r1: &Bits, r2: &Bits| {
            let mut m = BitMatrix::with_cols(n);
            m.push_row(r0.words());
            m.push_row(r1.words());
            m.push_row(r2.words());
            m
        };
        let amr_base = make3(&a0, &a1, &a2_base);
        let amr_val_mut = make3(&a0, &a1, &a2_mut);
        let k31_base = make3(&k0, &k1, &k2_base);
        let k31_val_mut = make3(&k0, &k1, &k2_mut);

        let mut mics_base = vec![Some(mic(0, Censor::Exact)); n];
        for (i, slot) in mics_base.iter_mut().enumerate().take(50) {
            *slot = Some(mic(
                if a0.contains(i) { 2 } else { -2 } + if k0.contains(i) { 1 } else { 0 },
                Censor::Exact,
            ));
        }
        for &i in &fit_list[..m4] {
            let v = if a0.contains(i) { 2 } else { -2 } + if k0.contains(i) { 1 } else { 0 };
            mics_base[i] = Some(mic(v, Censor::Exact));
        }
        for &i in &val_list[..v4] {
            let v = if a0.contains(i) { 2 } else { -2 } + if k0.contains(i) { 1 } else { 0 };
            mics_base[i] = Some(mic(v, Censor::Exact));
        }

        // 1. Mutate outer test MICs and labels: must not affect fold 0 predictions or metadata.
        let mut mics_test_mut = mics_base.clone();
        let mut y_test_mut = y.clone();
        for (i, slot) in mics_test_mut.iter_mut().enumerate().take(50) {
            *slot = Some(mic(9, Censor::Above));
            y_test_mut.insert(i);
        }
        let arms = [Arm::AftAmr, Arm::LinearAftAmr, Arm::AmrPlusK31Resid];
        let base_fit = fit_plan_with_programs(
            &k31_base,
            &y,
            &mics_base,
            &roles,
            1,
            5,
            &cfg,
            &arms,
            Some(&grouping),
            Some(&amr_base),
        );
        let test_mut_fit = fit_plan_with_programs(
            &k31_base,
            &y_test_mut,
            &mics_test_mut,
            &roles,
            1,
            5,
            &cfg,
            &arms,
            Some(&grouping),
            Some(&amr_base),
        );
        for i in 0..50 {
            assert_eq!(
                base_fit.aft_amr[i].unwrap().to_bits(),
                test_mut_fit.aft_amr[i].unwrap().to_bits()
            );
            assert_eq!(
                base_fit.linear_aft_amr[i].unwrap().to_bits(),
                test_mut_fit.linear_aft_amr[i].unwrap().to_bits()
            );
            assert_eq!(
                base_fit.amr_plus_k31_resid[i].unwrap().to_bits(),
                test_mut_fit.amr_plus_k31_resid[i].unwrap().to_bits()
            );
        }
        assert_eq!(
            base_fit.folds[0]
                .aft_amr
                .as_ref()
                .unwrap()
                .val_nll
                .to_bits(),
            test_mut_fit.folds[0]
                .aft_amr
                .as_ref()
                .unwrap()
                .val_nll
                .to_bits()
        );
        assert_eq!(
            base_fit.folds[0]
                .linear_aft_amr
                .as_ref()
                .unwrap()
                .val_nll
                .to_bits(),
            test_mut_fit.folds[0]
                .linear_aft_amr
                .as_ref()
                .unwrap()
                .val_nll
                .to_bits()
        );
        assert_eq!(
            base_fit.folds[0]
                .amr_plus_k31_resid
                .as_ref()
                .unwrap()
                .val_nll
                .to_bits(),
            test_mut_fit.folds[0]
                .amr_plus_k31_resid
                .as_ref()
                .unwrap()
                .val_nll
                .to_bits()
        );

        // 2. Mutate val features (a2/k2 support boost in val only) and val MICs
        // (strong val-only correlation on a1 while preserving gentle a0 signal):
        // candidate counts and fit_m screening stats stay identical, and with
        // screened_features = 1 both aft-amr and linear-aft-amr still select a0
        // strictly from fit_m and separate test a0 carriers from non-carriers.
        let mut mics_val_mut = mics_base.clone();
        for &i in &val_list[..v4] {
            let v = match (a1.contains(i), a0.contains(i)) {
                (true, true) => 4,
                (true, false) => 3,
                (false, true) => -3,
                (false, false) => -4,
            };
            mics_val_mut[i] = Some(mic(v, Censor::Exact));
        }
        let val_mut_fit = fit_plan_with_programs(
            &k31_val_mut,
            &y,
            &mics_val_mut,
            &roles,
            1,
            5,
            &cfg,
            &arms,
            Some(&grouping),
            Some(&amr_val_mut),
        );
        let bf = &base_fit.folds[0];
        let vf = &val_mut_fit.folds[0];
        assert_eq!(bf.aft_amr.as_ref().unwrap().candidates, 2);
        assert_eq!(vf.aft_amr.as_ref().unwrap().candidates, 2);
        assert_eq!(
            bf.aft_amr.as_ref().unwrap().screen,
            vf.aft_amr.as_ref().unwrap().screen
        );
        assert_eq!(bf.linear_aft_amr.as_ref().unwrap().candidates, 2);
        assert_eq!(vf.linear_aft_amr.as_ref().unwrap().candidates, 2);
        assert_eq!(vf.linear_aft_amr.as_ref().unwrap().features_used, 1);
        assert_eq!(bf.amr_plus_k31_resid.as_ref().unwrap().base_candidates, 2);
        assert_eq!(vf.amr_plus_k31_resid.as_ref().unwrap().base_candidates, 2);
        assert_eq!(bf.amr_plus_k31_resid.as_ref().unwrap().k31_candidates, 2);
        assert_eq!(vf.amr_plus_k31_resid.as_ref().unwrap().k31_candidates, 2);
        assert_eq!(
            bf.amr_plus_k31_resid.as_ref().unwrap().base_screen,
            vf.amr_plus_k31_resid.as_ref().unwrap().base_screen
        );
        assert!(val_mut_fit.aft_amr[0].unwrap() > val_mut_fit.aft_amr[1].unwrap());
        assert!(val_mut_fit.linear_aft_amr[0].unwrap() > val_mut_fit.linear_aft_amr[1].unwrap());
    }

    /// A made-up residual-arm plan of 5 folds: 240 genomes; AMR row 0 moves
    /// the MIC by +2 and K31 row 0 by +3, apart from AMR; AMR row 1 and K31
    /// rows 1 to 15 are noise (seed 202). Lineages are i % 40. At colsample
    /// 0.5 the residual fit's seed picks the K31 rows each tree may use.
    struct ResidualPlan {
        amr_x: BitMatrix,
        k31_x: BitMatrix,
        y: Bits,
        mics: Vec<Option<Mic>>,
        groups: Vec<u32>,
        roles: Vec<Role>,
        cfg: EvalConfig,
    }

    fn residual_plan() -> ResidualPlan {
        let n = 240;
        let mut rng = ChaCha8Rng::seed_from_u64(202);
        let a0: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let a_noise: Vec<bool> = (0..n).map(|_| rng.random_bool(0.4)).collect();
        let k0: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let mut amr_x = BitMatrix::with_cols(n);
        for r in [&a0, &a_noise] {
            amr_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| r[i])).words());
        }
        let mut k31_x = BitMatrix::with_cols(n);
        k31_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| k0[i])).words());
        for _ in 0..15 {
            let bits: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.4)).collect();
            k31_x.push_row(Bits::from_indices(n, bits).words());
        }
        let mics: Vec<Option<Mic>> = (0..n)
            .map(|i| {
                let v = -2 + 2 * a0[i] as i32 + 3 * k0[i] as i32;
                Some(if v <= -2 && i % 5 == 0 {
                    mic(-2, Censor::AtMost)
                } else if v >= 3 && i % 5 == 1 {
                    mic(2, Censor::Above)
                } else {
                    mic(v, Censor::Exact)
                })
            })
            .collect();
        let y = Bits::from_indices(n, (0..n).filter(|&i| step(mics[i].unwrap()) > 0));
        let groups: Vec<u32> = (0..n).map(|i| (i % 40) as u32).collect();
        let cfg = EvalConfig {
            seed: 42,
            gbt: GbtParams {
                rounds: 100,
                max_depth: 2,
                colsample: 0.5,
                patience: 20,
                ..Default::default()
            },
            screened_features: 12,
            ..Default::default()
        };
        let roles = lineage_roles(&y, &groups, &cfg);
        ResidualPlan {
            amr_x,
            k31_x,
            y,
            mics,
            groups,
            roles,
            cfg,
        }
    }

    impl ResidualPlan {
        fn grouping(&self) -> HoldoutGrouping<'_> {
            HoldoutGrouping {
                primary: &self.groups,
                primary_unit: "lineage",
                primary_note: None,
                lineages: None,
                duplicates: &[],
            }
        }

        fn fit(&self, arms: &[Arm], mics: &[Option<Mic>]) -> PlanFit {
            fit_plan_with_programs(
                &self.k31_x,
                &self.y,
                mics,
                &self.roles,
                5,
                3,
                &self.cfg,
                arms,
                Some(&self.grouping()),
                Some(&self.amr_x),
            )
        }

        fn test_genomes(&self, f: usize) -> Vec<usize> {
            (0..self.roles.len())
                .filter(|&i| self.roles[i] == Role::Test(f))
                .collect()
        }

        /// Fold `f`'s residual predictions, rebuilt from the arm's steps at
        /// the sigma the fold chose: stage 1 on the screened AMR rows, the
        /// K31 screen against its margin on the fit genomes (and on the
        /// validation genomes too if `screen_val_too`), then the residual
        /// fit at `resid_seed`, early-stopping on the validation genomes.
        fn rebuild_residual(
            &self,
            fit: &PlanFit,
            f: usize,
            resid_seed: u64,
            screen_val_too: bool,
        ) -> Vec<f64> {
            let n = self.roles.len();
            let value: Vec<f64> = self.mics.iter().map(|m| m.unwrap().log2 as f64).collect();
            let censor: Vec<Censor> = self.mics.iter().map(|m| m.unwrap().censor).collect();
            let train = Bits::from_indices(n, (0..n).filter(|&i| self.roles[i] != Role::Test(f)));
            let (fit_m, val, _) = mic_grouped_holdout(
                &train,
                &self.y,
                Some(&self.grouping()),
                0.15,
                self.cfg.seed.wrapping_add(f as u64),
            )
            .unwrap();
            let p = GbtParams {
                seed: draw_seed(&self.cfg).wrapping_add(f as u64),
                tie: self.cfg.tie_rule,
                ..self.cfg.gbt
            };
            let sigma = fit.folds[f].amr_plus_k31_resid.as_ref().unwrap().sigma;
            let obj = Objective::AftInterval {
                value: &value,
                censor: &censor,
                sigma,
            };
            let amr_cx = training_candidates(&self.amr_x, &fit_m, 3).0;
            let amr_feats = screen_mic_censored(
                &amr_cx,
                &value,
                &censor,
                &fit_m,
                self.cfg.screened_features,
                6,
            )
            .0;
            let base_margin = gbt::fit(&amr_cx, &obj, &fit_m, &val, &amr_feats, &p).margin(&amr_cx);
            let k31_cx = training_candidates(&self.k31_x, &fit_m, 3).0;
            let screened_on = if screen_val_too {
                fit_m.or(&val)
            } else {
                fit_m.clone()
            };
            let k31_feats = gbt::screen_aft_residuals(
                &k31_cx,
                &value,
                &censor,
                &base_margin,
                sigma,
                &screened_on,
                p.lambda,
                p.min_child_weight,
                self.cfg.screened_features,
            );
            let resid_p = GbtParams {
                seed: resid_seed,
                ..p
            };
            gbt::fit_with_init_margin(
                &k31_cx,
                &obj,
                &fit_m,
                &val,
                &k31_feats,
                &resid_p,
                &base_margin,
            )
            .margin_from(&k31_cx, &base_margin)
        }
    }

    /// A fold that keeps residual trees writes the residual predictions, not
    /// stage 1's: in every fold some test genome's `amr-plus-k31-resid`
    /// differs from its `aft-amr`.
    #[test]
    fn the_residual_arm_writes_its_own_predictions() {
        let plan = residual_plan();
        let fit = plan.fit(&[Arm::AftAmr, Arm::AmrPlusK31Resid], &plan.mics);
        for f in 0..5 {
            let res = fit.folds[f].amr_plus_k31_resid.as_ref().unwrap();
            assert!(res.residual_trees > 0, "fold {f}");
            assert!(
                plan.test_genomes(f)
                    .iter()
                    .any(|&i| fit.amr_plus_k31_resid[i] != fit.aft_amr[i]),
                "fold {f}"
            );
        }
    }

    /// Test MICs reach no choice of the residual fit: with fold 0's test
    /// MICs set against the K31 signal, fold 0 keeps the same residual trees
    /// and writes the same predictions, bit for bit.
    #[test]
    fn test_mics_leave_the_residual_fit_as_it_was() {
        let plan = residual_plan();
        let arms = [Arm::AftAmr, Arm::AmrPlusK31Resid];
        let base = plan.fit(&arms, &plan.mics);
        let mut moved = plan.mics.clone();
        for i in plan.test_genomes(0) {
            let carrier = crate::bits::get(plan.k31_x.row(0), i);
            moved[i] = Some(if carrier {
                mic(-2, Censor::AtMost)
            } else {
                mic(2, Censor::Above)
            });
        }
        let other = plan.fit(&arms, &moved);
        let trees = |fit: &PlanFit| {
            fit.folds[0]
                .amr_plus_k31_resid
                .as_ref()
                .unwrap()
                .residual_trees
        };
        assert!(trees(&base) > 0);
        assert_eq!(trees(&other), trees(&base));
        for i in plan.test_genomes(0) {
            assert_eq!(
                other.amr_plus_k31_resid[i].map(f64::to_bits),
                base.amr_plus_k31_resid[i].map(f64::to_bits),
                "genome {i}"
            );
        }
    }

    /// The residual fit draws with its own seed, the fold's seed plus
    /// 1,000,003: each fold's predictions equal a rebuild at that seed, and
    /// a rebuild at the stage-1 seed gives others in some fold.
    #[test]
    fn the_residual_fit_draws_with_its_own_seed() {
        let plan = residual_plan();
        let fit = plan.fit(&[Arm::AftAmr, Arm::AmrPlusK31Resid], &plan.mics);
        let mut stage_1_seed_differs = false;
        for f in 0..5 {
            let seed = draw_seed(&plan.cfg).wrapping_add(f as u64);
            let own = plan.rebuild_residual(&fit, f, seed.wrapping_add(1_000_003), false);
            let shared = plan.rebuild_residual(&fit, f, seed, false);
            for i in plan.test_genomes(f) {
                assert_eq!(
                    fit.amr_plus_k31_resid[i],
                    Some(own[i]),
                    "fold {f} genome {i}"
                );
                stage_1_seed_differs |= shared[i] != own[i];
            }
        }
        assert!(stage_1_seed_differs);
    }

    /// The K31 screen reads the fit genomes alone: each fold's predictions
    /// equal a rebuild that screens on the fit genomes, and a rebuild that
    /// also screens on the validation genomes gives others in some fold.
    #[test]
    fn the_residual_screen_reads_fit_genomes_alone() {
        let plan = residual_plan();
        let fit = plan.fit(&[Arm::AftAmr, Arm::AmrPlusK31Resid], &plan.mics);
        let mut val_screen_differs = false;
        for f in 0..5 {
            let seed = draw_seed(&plan.cfg)
                .wrapping_add(f as u64)
                .wrapping_add(1_000_003);
            let fit_only = plan.rebuild_residual(&fit, f, seed, false);
            let with_val = plan.rebuild_residual(&fit, f, seed, true);
            for i in plan.test_genomes(f) {
                assert_eq!(
                    fit.amr_plus_k31_resid[i],
                    Some(fit_only[i]),
                    "fold {f} genome {i}"
                );
                val_screen_differs |= with_val[i] != fit_only[i];
            }
        }
        assert!(val_screen_differs);
    }

    /// `linear-aft-amr` alone, with as many AMR candidates as the screen
    /// keeps (2), fits on every candidate in every fold; no screen is made.
    #[test]
    fn the_linear_arm_alone_fits_every_candidate_when_they_fit_the_screen() {
        let mut plan = residual_plan();
        plan.cfg.screened_features = 2;
        let fit = plan.fit(&[Arm::LinearAftAmr], &plan.mics);
        assert_eq!(fit.linear_aft_amr_unavailable, None);
        for (f, fold) in fit.folds.iter().enumerate() {
            assert_eq!(
                fold.linear_aft_amr.as_ref().unwrap().candidates,
                2,
                "fold {f}"
            );
        }
    }

    #[test]
    fn mic_to_interval_aligns_with_decides_across_censoring_modes() {
        for v in [-3, 0, 2, 5] {
            let exact = mic_to_interval(Mic {
                log2: v,
                censor: Censor::Exact,
            });
            assert_eq!((exact.lo, exact.hi), (f64::from(v) - 1.0, f64::from(v)));
            let at_most = mic_to_interval(Mic {
                log2: v,
                censor: Censor::AtMost,
            });
            assert_eq!((at_most.lo, at_most.hi), (f64::NEG_INFINITY, f64::from(v)));
            let above = mic_to_interval(Mic {
                log2: v,
                censor: Censor::Above,
            });
            assert_eq!((above.lo, above.hi), (f64::from(v), f64::INFINITY));

            // Every curated threshold decision matches interval inclusion:
            // `lo >= t` <-> strictly above `t`, `hi <= t` <-> at most `t`.
            for t in -4..=6 {
                for m in [
                    Mic {
                        log2: v,
                        censor: Censor::Exact,
                    },
                    Mic {
                        log2: v,
                        censor: Censor::AtMost,
                    },
                    Mic {
                        log2: v,
                        censor: Censor::Above,
                    },
                ] {
                    let iv = mic_to_interval(m);
                    let from_iv = if iv.lo >= f64::from(t) {
                        Some(true)
                    } else if iv.hi <= f64::from(t) {
                        Some(false)
                    } else {
                        None
                    };
                    assert_eq!(decides(m, t), from_iv, "mic={m:?} t={t}");
                }
            }
        }
    }

    #[test]
    fn tobit_tobit_amr_and_tobit_re_integrate_with_micplan_and_report_portability() {
        let n = 240;
        let mut rng = ChaCha8Rng::seed_from_u64(515);
        let a0: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let a1: Vec<bool> = (0..n).map(|_| rng.random_bool(0.40)).collect();
        let a_noise: Vec<bool> = (0..n).map(|_| rng.random_bool(0.35)).collect();

        let mut amr_x = BitMatrix::with_cols(n);
        for r in [&a0, &a1, &a_noise] {
            amr_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| r[i])).words());
        }
        let mut k31_x = BitMatrix::with_cols(n);
        k31_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| a0[i])).words());
        k31_x.push_row(Bits::from_indices(n, (0..n).filter(|&i| a1[i])).words());
        for _ in 0..10 {
            let bits: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.4)).collect();
            k31_x.push_row(Bits::from_indices(n, bits).words());
        }

        let site_ids: Vec<usize> = (0..n).map(|i| i % 8).collect();
        let lin_ids: Vec<u32> = (0..n).map(|i| (i % 30) as u32).collect();
        let lin_usize: Vec<usize> = lin_ids.iter().map(|&g| g as usize).collect();
        let quality_codes: Vec<usize> = (0..n).map(|i| i % 2).collect();

        let mics: Vec<Option<Mic>> = (0..n)
            .map(|i| {
                let site_shift = if site_ids[i] < 4 { -1 } else { 1 };
                let v = -2 + 2 * a0[i] as i32 + 3 * a1[i] as i32 + site_shift;
                Some(if v <= -2 {
                    mic(-2, Censor::AtMost)
                } else if v >= 4 {
                    mic(3, Censor::Above)
                } else {
                    mic(v, Censor::Exact)
                })
            })
            .collect();
        let y = Bits::from_indices(n, (0..n).filter(|&i| step(mics[i].unwrap()) > 0));
        let cfg = config(42);
        let roles = lineage_roles(&y, &lin_ids, &cfg);
        let grouping = HoldoutGrouping {
            primary: &lin_ids,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let re_inputs = TobitReInputs {
            site_ids: Some(&site_ids),
            lineage_ids: Some(&lin_usize),
            quality_codes: Some(&quality_codes),
        };

        let fit = fit_plan_with_options(
            &k31_x,
            &y,
            &mics,
            &roles,
            5,
            3,
            &cfg,
            &[Arm::Tobit, Arm::TobitAmr, Arm::TobitRe],
            Some(&grouping),
            Some(&amr_x),
            Some(&re_inputs),
        );
        assert_eq!(fit.unavailable, None);
        assert_eq!(fit.tobit_unavailable, None);
        assert_eq!(fit.tobit_amr_unavailable, None);
        assert_eq!(fit.tobit_re_unavailable, None);

        for (f, fold) in fit.folds.iter().enumerate() {
            let t = fold.tobit.as_ref().expect("tobit fold present");
            let ta = fold.tobit_amr.as_ref().expect("tobit_amr fold present");
            let tr = fold.tobit_re.as_ref().expect("tobit_re fold present");

            for (name, sigma, val_nll, test_nll, ea, rmse, bp) in [
                (
                    "tobit",
                    t.sigma,
                    t.val_nll,
                    t.test_nll,
                    t.ea_1dil,
                    t.censored_rmse,
                    &t.breakpoint_portability,
                ),
                (
                    "tobit-amr",
                    ta.sigma,
                    ta.val_nll,
                    ta.test_nll,
                    ta.ea_1dil,
                    ta.censored_rmse,
                    &ta.breakpoint_portability,
                ),
                (
                    "tobit-re",
                    tr.sigma,
                    tr.val_nll,
                    tr.test_nll,
                    tr.ea_1dil,
                    tr.censored_rmse,
                    &tr.breakpoint_portability,
                ),
            ] {
                assert!(
                    sigma.is_finite() && sigma > 0.0,
                    "fold {f} {name} sigma={sigma}"
                );
                assert!(val_nll.is_finite(), "fold {f} {name} val_nll");
                assert!(test_nll.is_finite(), "fold {f} {name} test_nll");
                assert!(rmse.is_finite() && rmse >= 0.0, "fold {f} {name} rmse");
                if fold.test_exact > 0 {
                    let ea_val = ea.expect("ea_1dil present when exact test rows exist");
                    assert!((0.0..=1.0).contains(&ea_val), "fold {f} {name} ea={ea_val}");
                }
                if fold.breakpoint.is_some() {
                    let shifts: Vec<i32> = bp.iter().map(|m| m.shift_dilutions).collect();
                    assert_eq!(shifts, vec![-2, -1, 0, 1], "fold {f} {name} shifts");
                }
            }
            assert!(
                tr.n_sites_fit >= 2,
                "fold {f}: n_sites_fit={}",
                tr.n_sites_fit
            );
            assert!(
                tr.n_lineages_fit >= 2,
                "fold {f}: n_lineages_fit={}",
                tr.n_lineages_fit
            );
            assert_eq!(tr.sigma_resid.len(), 2);
            assert!(tr.sigma_site > 0.0 && tr.site_icc > 0.0);
        }

        // Tested rows carry finite predictions for all three Tobit arms.
        let tested = fit.tested(&mics, &y);
        assert_eq!(tested.len(), n);
        for row in &tested {
            assert!(row.tobit.is_some_and(f64::is_finite));
            assert!(row.tobit_amr.is_some_and(f64::is_finite));
            assert!(row.tobit_re.is_some_and(f64::is_finite));
        }

        // Legacy arms emit none of the new JSON keys.
        let legacy = fit_plan(&k31_x, &y, &mics, &roles, 5, 3, &cfg, &both());
        let json = serde_json::to_string(&legacy.folds).unwrap();
        assert!(!json.contains("tobit"));
        let tested_json = serde_json::to_string(&legacy.tested(&mics, &y)).unwrap();
        assert!(!tested_json.contains("tobit"));
    }

    #[test]
    fn tobit_arms_block_test_leakage_bit_for_bit() {
        let plan = residual_plan();
        let n = plan.roles.len();
        let site_base: Vec<usize> = (0..n).map(|i| i % 6).collect();
        let lin_base: Vec<usize> = plan.groups.iter().map(|&g| g as usize).collect();
        let qual_base: Vec<usize> = (0..n).map(|i| i % 2).collect();

        // Mutate fold 0's test MICs, reported labels, site IDs, lineage IDs, and quality codes.
        let mut mics_mut = plan.mics.clone();
        let mut y_mut = plan.y.clone();
        let mut site_mut = site_base.clone();
        let mut lin_mut = lin_base.clone();
        let mut qual_mut = qual_base.clone();
        for i in plan.test_genomes(0) {
            mics_mut[i] = Some(mic(9, Censor::Above));
            y_mut.insert(i);
            site_mut[i] = 999;
            lin_mut[i] = 888;
            qual_mut[i] = 77;
        }

        let arms = [Arm::Tobit, Arm::TobitAmr, Arm::TobitRe];
        let re_base = TobitReInputs {
            site_ids: Some(&site_base),
            lineage_ids: Some(&lin_base),
            quality_codes: Some(&qual_base),
        };
        let re_mut = TobitReInputs {
            site_ids: Some(&site_mut),
            lineage_ids: Some(&lin_mut),
            quality_codes: Some(&qual_mut),
        };
        let fit_a = fit_plan_with_options(
            &plan.k31_x,
            &plan.y,
            &plan.mics,
            &plan.roles,
            5,
            3,
            &plan.cfg,
            &arms,
            Some(&plan.grouping()),
            Some(&plan.amr_x),
            Some(&re_base),
        );
        let fit_b = fit_plan_with_options(
            &plan.k31_x,
            &y_mut,
            &mics_mut,
            &plan.roles,
            5,
            3,
            &plan.cfg,
            &arms,
            Some(&plan.grouping()),
            Some(&plan.amr_x),
            Some(&re_mut),
        );

        for i in plan.test_genomes(0) {
            assert_eq!(
                fit_a.tobit[i].unwrap().to_bits(),
                fit_b.tobit[i].unwrap().to_bits(),
                "tobit leaked on test genome {i}"
            );
            assert_eq!(
                fit_a.tobit_amr[i].unwrap().to_bits(),
                fit_b.tobit_amr[i].unwrap().to_bits(),
                "tobit_amr leaked on test genome {i}"
            );
            assert_eq!(
                fit_a.tobit_re[i].unwrap().to_bits(),
                fit_b.tobit_re[i].unwrap().to_bits(),
                "tobit_re leaked on test genome {i}"
            );
        }
        let fa = &fit_a.folds[0];
        let fb = &fit_b.folds[0];
        assert_eq!(
            fa.tobit.as_ref().unwrap().sigma.to_bits(),
            fb.tobit.as_ref().unwrap().sigma.to_bits()
        );
        assert_eq!(
            fa.tobit.as_ref().unwrap().val_nll.to_bits(),
            fb.tobit.as_ref().unwrap().val_nll.to_bits()
        );
        assert_eq!(
            fa.tobit_amr.as_ref().unwrap().sigma.to_bits(),
            fb.tobit_amr.as_ref().unwrap().sigma.to_bits()
        );
        assert_eq!(
            fa.tobit_re.as_ref().unwrap().sigma_site.to_bits(),
            fb.tobit_re.as_ref().unwrap().sigma_site.to_bits()
        );
        assert_eq!(
            fa.tobit_re.as_ref().unwrap().sigma_lineage.to_bits(),
            fb.tobit_re.as_ref().unwrap().sigma_lineage.to_bits()
        );
        assert_eq!(
            fa.tobit_re.as_ref().unwrap().val_nll.to_bits(),
            fb.tobit_re.as_ref().unwrap().val_nll.to_bits()
        );
    }

    #[test]
    fn tobit_arms_mark_degenerate_and_non_converged_fits_unavailable_and_report_boundary() {
        // 1. Degenerate all-one-sided training fold (60 Exact test rows clear MIN_EXACT=50,
        // 100 AtMost(-2) training rows have no finite Tobit MLE) must mark tobit, tobit-amr,
        // and tobit-re unavailable instead of scoring invalid predictions.
        let n = 160usize;
        let (x, y, _, g) = fixture(n);
        let roles: Vec<Role> = (0..n)
            .map(|i| if i < 60 { Role::Test(0) } else { Role::Train })
            .collect();
        let mics: Vec<Option<Mic>> = (0..n)
            .map(|i| {
                Some(if i < 60 {
                    mic((i % 4) as i32 - 1, Censor::Exact)
                } else {
                    mic(-2, Censor::AtMost)
                })
            })
            .collect();
        let grouping = HoldoutGrouping {
            primary: &g,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let site_ids: Vec<usize> = (0..n).map(|i| i % 5).collect();
        let lin_usize: Vec<usize> = g.iter().map(|&v| v as usize).collect();
        let re_inputs = TobitReInputs {
            site_ids: Some(&site_ids),
            lineage_ids: Some(&lin_usize),
            quality_codes: None,
        };
        let deg_fit = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &config(42),
            &[Arm::Tobit, Arm::TobitAmr, Arm::TobitRe],
            Some(&grouping),
            Some(&x),
            Some(&re_inputs),
        );
        assert_eq!(deg_fit.unavailable, None);
        assert!(deg_fit.tobit_unavailable.is_some());
        assert!(deg_fit.tobit_amr_unavailable.is_some());
        assert!(deg_fit.tobit_re_unavailable.is_some());
        assert!(deg_fit.folds[0].tobit.is_none());
        assert!(deg_fit.folds[0].tobit_amr.is_none());
        assert!(deg_fit.folds[0].tobit_re.is_none());
        assert!(deg_fit.tobit.iter().all(Option::is_none));
        assert!(deg_fit.tobit_amr.iter().all(Option::is_none));
        assert!(deg_fit.tobit_re.iter().all(Option::is_none));

        // 2. Direct validator checks reject non-converged and non-finite models.
        let mut l2 = tobit_mic::TobitL2Model {
            intercept: 0.0,
            features: vec![0],
            means: vec![0.5],
            inv_stds: vec![2.0],
            weights: vec![1.0],
            log_sigma: 0.0,
            sigma: 1.0,
            lambda: 0.1,
            iterations: 10,
            converged: true,
        };
        assert!(is_valid_tobit_l2(&l2));
        l2.converged = false;
        assert!(!is_valid_tobit_l2(&l2));
        l2.converged = true;
        l2.sigma = f64::NAN;
        assert!(!is_valid_tobit_l2(&l2));
        l2.sigma = 1.0;
        l2.weights[0] = f64::INFINITY;
        assert!(!is_valid_tobit_l2(&l2));

        let mut re = tobit_mic::CrossedReTobitModel {
            beta: vec![0.0, 1.0],
            site_levels: vec![0, 1],
            u_site: vec![0.1, -0.1],
            lineage_levels: vec![0, 1],
            v_lin: vec![0.2, -0.2],
            quality_levels: vec![0],
            quality_counts: vec![100],
            quality_pooled: vec![false],
            sigma_site: 0.5,
            sigma_lineage: 0.5,
            site_at_boundary: false,
            lineage_at_boundary: false,
            sigma_resid: vec![0.7],
            sigma_resid_pooled: 0.7,
            site_icc: 0.25,
            lineage_icc: 0.25,
            iters: 10,
            converged: true,
            aliasing_warning: None,
            collinear_fixed_warning: None,
        };
        assert!(is_valid_tobit_re(&re));
        re.converged = false;
        assert!(!is_valid_tobit_re(&re));
        re.converged = true;
        re.beta[1] = f64::NAN;
        assert!(!is_valid_tobit_re(&re));
        re.beta[1] = 1.0;
        re.sigma_resid[0] = f64::NAN;
        assert!(!is_valid_tobit_re(&re));

        // 3. Variance-floor boundary metadata propagates through TobitReFold.
        // 12 lineages x 4 reps x 6 sites = 288 samples with zero site variance and strong
        // lineage variance; keeping whole lineages in fit_m preserves exact zero site spread.
        let n_b = 288usize;
        let v_lin = [-2, -2, -2, -1, -1, -1, 1, 1, 1, 2, 2, 2];
        let mut lin_b = Vec::with_capacity(n_b);
        let mut site_b = Vec::with_capacity(n_b);
        let mut x1_idx = Vec::new();
        let mut mics_b = Vec::with_capacity(n_b);
        let mut y_idx = Vec::new();
        let mut roles_b = Vec::with_capacity(n_b);
        let mut idx = 0usize;
        for (l, &vl) in v_lin.iter().enumerate() {
            for rep in 0..4usize {
                let x1 = rep % 2 == 0;
                let eps = if rep < 2 { -1 } else { 0 };
                for s in 0..6usize {
                    let v = if x1 { 2 } else { 0 } + vl + eps;
                    lin_b.push(l as u32);
                    site_b.push(s);
                    if x1 {
                        x1_idx.push(idx);
                    }
                    if v > 0 {
                        y_idx.push(idx);
                    }
                    mics_b.push(Some(mic(v, Censor::Exact)));
                    roles_b.push(if l < 2 { Role::Test(0) } else { Role::Train });
                    idx += 1;
                }
            }
        }
        let mut x_b = BitMatrix::with_cols(n_b);
        x_b.push_row(Bits::from_indices(n_b, x1_idx).words());
        let y_b = Bits::from_indices(n_b, y_idx);
        let lin_b_usize: Vec<usize> = lin_b.iter().map(|&l| l as usize).collect();
        let grouping_b = HoldoutGrouping {
            primary: &lin_b,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let re_inputs_b = TobitReInputs {
            site_ids: Some(&site_b),
            lineage_ids: Some(&lin_b_usize),
            quality_codes: None,
        };
        let bnd_fit = fit_plan_with_options(
            &x_b,
            &y_b,
            &mics_b,
            &roles_b,
            1,
            3,
            &config(42),
            &[Arm::TobitRe],
            Some(&grouping_b),
            Some(&x_b),
            Some(&re_inputs_b),
        );
        assert_eq!(bnd_fit.tobit_re_unavailable, None);
        let tr = bnd_fit.folds[0]
            .tobit_re
            .as_ref()
            .expect("tobit_re fold present");
        assert!(tr.converged);
        assert!(tr.site_at_boundary, "expected site_at_boundary=true");
        assert!(!tr.lineage_at_boundary, "expected lineage off boundary");
        let fold_json = serde_json::to_string(tr).unwrap();
        assert!(fold_json.contains("\"site_at_boundary\":true"));
        assert!(fold_json.contains("\"lineage_at_boundary\":false"));
    }

    #[test]
    fn wave9a_dual_head_plate_clamped_and_auglag_zero_disagreement_and_outer_poisoning_parity() {
        // Synthetic 140-sample cohort across 10 lineages with mixed exact, left, and right censoring.
        let n = 140usize;
        let groups: Vec<u32> = (0..n).map(|i| (i % 10) as u32).collect();
        let roles: Vec<Role> = (0..n)
            .map(|i| {
                if groups[i] < 2 {
                    Role::Test(0)
                } else {
                    Role::Train
                }
            })
            .collect();
        let mut x = BitMatrix::with_cols(n);
        let f0_idx: Vec<usize> = (0..n).filter(|&i| (i / 10) % 2 == 0).collect();
        let f1_idx: Vec<usize> = (0..n).filter(|&i| i % 4 == 0).collect();
        let f2_idx: Vec<usize> = (0..n).filter(|&i| i % 5 == 0).collect();
        x.push_row(Bits::from_indices(n, f0_idx.iter().copied()).words());
        x.push_row(Bits::from_indices(n, f1_idx.iter().copied()).words());
        x.push_row(Bits::from_indices(n, f2_idx.iter().copied()).words());

        let mut mics = Vec::with_capacity(n);
        let mut y_idx = Vec::new();
        for i in 0..n {
            let has0 = (i / 10) % 2 == 0;
            let has1 = i % 4 == 0;
            let (log2, censor, res) = if has0 && has1 {
                (4, Censor::Above, true)
            } else if has0 {
                (3, Censor::Exact, true)
            } else if has1 {
                (0, Censor::Exact, false)
            } else {
                (-2, Censor::AtMost, false)
            };
            mics.push(Some(Mic { log2, censor }));
            if res {
                y_idx.push(i);
            }
        }
        let y = Bits::from_indices(n, y_idx);
        let grouping = HoldoutGrouping {
            primary: &groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };

        // 1. Run AftAmr alongside both Wave 9A arms on identical program matrix `x`.
        let fit_a = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &config(42),
            &[
                Arm::AftAmr,
                Arm::PlateClampedSigma15Clip,
                Arm::CensorAdmetAugLag,
            ],
            Some(&grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_a.aft_amr_unavailable, None);
        assert_eq!(fit_a.plate_clamped_sigma15_clip_unavailable, None);
        assert_eq!(fit_a.censoradmet_auglag_unavailable, None);

        let pc = fit_a.folds[0]
            .plate_clamped_sigma15_clip
            .as_ref()
            .expect("plate_clamped fold present");
        let al = fit_a.folds[0]
            .censoradmet_auglag
            .as_ref()
            .expect("auglag fold present");
        // Mathematically ZERO clinical breakpoint disagreements between unclamped latent and clamped point head!
        assert_eq!(pc.clinical_disagreements_vs_latent, 0);
        assert!(gbt::AUGLAG_LAMBDAS.contains(&al.lambda_cens));
        assert_eq!(al.w_exact, gbt::AUGLAG_W_EXACT);

        // Unclamped latent head matches `aft-amr` bit-for-bit (`max_abs_diff == 0.0`),
        // while clamped point head stays strictly inside `[l_plate, u_plate]`.
        let mut max_latent_vs_aft_amr = 0.0f64;
        for (i, &role) in roles.iter().enumerate() {
            if role == Role::Test(0) {
                let mu_aft = fit_a.aft_amr[i].unwrap();
                let mu_lat = fit_a.plate_clamped_sigma15_latent[i].unwrap();
                let mu_clp = fit_a.plate_clamped_sigma15_clip[i].unwrap();
                let mu_al = fit_a.censoradmet_auglag[i].unwrap();
                max_latent_vs_aft_amr = max_latent_vs_aft_amr.max((mu_aft - mu_lat).abs());
                assert!(mu_clp >= pc.l_plate && mu_clp <= pc.u_plate);
                assert!(mu_al.is_finite());
            }
        }
        assert_eq!(max_latent_vs_aft_amr, 0.0);

        // 2. Gate 4 Outer-Label Poisoning Proof: poisoning outer test MIC values (`log2 = 999`)
        // and outer test binary labels leaves ALL predictions and fold parameters bit-for-bit identical!
        let mut mics_poison = mics.clone();
        let mut y_poison_idx = Vec::new();
        for i in 0..n {
            if roles[i] == Role::Test(0) {
                mics_poison[i] = Some(Mic {
                    log2: 999,
                    censor: Censor::Above,
                });
                if !y.contains(i) {
                    y_poison_idx.push(i);
                }
            } else if y.contains(i) {
                y_poison_idx.push(i);
            }
        }
        let y_poison = Bits::from_indices(n, y_poison_idx);
        let fit_b = fit_plan_with_options(
            &x,
            &y_poison,
            &mics_poison,
            &roles,
            1,
            3,
            &config(42),
            &[
                Arm::AftAmr,
                Arm::PlateClampedSigma15Clip,
                Arm::CensorAdmetAugLag,
            ],
            Some(&grouping),
            Some(&x),
            None,
        );
        assert_eq!(
            fit_a.plate_clamped_sigma15_clip,
            fit_b.plate_clamped_sigma15_clip
        );
        assert_eq!(
            fit_a.plate_clamped_sigma15_latent,
            fit_b.plate_clamped_sigma15_latent
        );
        assert_eq!(fit_a.censoradmet_auglag, fit_b.censoradmet_auglag);
        let pc_b = fit_b.folds[0].plate_clamped_sigma15_clip.as_ref().unwrap();
        let al_b = fit_b.folds[0].censoradmet_auglag.as_ref().unwrap();
        assert_eq!(
            (pc.sigma, pc.l_plate, pc.u_plate),
            (pc_b.sigma, pc_b.l_plate, pc_b.u_plate)
        );
        assert_eq!(al.lambda_cens, al_b.lambda_cens);

        // 3. Rev14 / existing golden JSON parity: running `[Arm::Released, Arm::Aft]` emits ZERO Wave 9A JSON keys.
        let fit_legacy = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &config(42),
            &[Arm::Released, Arm::Aft],
            Some(&grouping),
            None,
            None,
        );
        let fold_json = serde_json::to_string(&fit_legacy.folds).unwrap();
        let tested_json = serde_json::to_string(&fit_legacy.tested(&mics, &y)).unwrap();
        for key in [
            "plate_clamped_sigma15_clip",
            "plate_clamped_sigma15_latent",
            "censoradmet_auglag",
            "oof_auglag_b1",
            "oof_auglag_b1_latent",
        ] {
            assert!(!fold_json.contains(key), "legacy fold JSON leaked {key}");
            assert!(
                !tested_json.contains(key),
                "legacy tested JSON leaked {key}"
            );
        }
    }

    #[test]
    fn oof_auglag_b1_study_and_lineage_grouped_sigma_prevents_insample_underdispersion_and_poisoning()
     {
        // Synthetic 180-sample cohort across 6 studies and 18 lineages with mixed exact,
        // left-censored, and right-censored MICs. Features 0..2 are causal; features 2..20
        // are random/study-confounded noise features that a GBT overfits in-sample.
        // Crucially, each study carries an unmodeled +/- 1 dilution plate shift and random
        // residual noise, so in-sample residuals are artificially compressed whereas grouped
        // inner-OOF exact-row sigma captures true out-of-group dispersion.
        let n = 180usize;
        let mut rng = ChaCha8Rng::seed_from_u64(20261219);
        let studies: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let lineages: Vec<u32> = (0..n).map(|i| (i / 10) as u32).collect();
        // Outer fold 0 tests study 0 (first 30 genomes); studies 1..6 (150 genomes) train.
        let roles: Vec<Role> = (0..n)
            .map(|i| {
                if studies[i] == 0 {
                    Role::Test(0)
                } else {
                    Role::Train
                }
            })
            .collect();

        let mut rows: Vec<Vec<bool>> = Vec::with_capacity(20);
        // Causal features 0 and 1.
        rows.push((0..n).map(|_| rng.random_bool(0.45)).collect());
        rows.push((0..n).map(|_| rng.random_bool(0.35)).collect());
        // 6 study-indicator-like features + 12 lineage/random noise features that enable in-sample overfitting.
        for s in 0..6u32 {
            rows.push(
                (0..n)
                    .map(|i| (studies[i] == s) ^ rng.random_bool(0.05))
                    .collect(),
            );
        }
        for _ in 0..12 {
            rows.push((0..n).map(|_| rng.random_bool(0.30)).collect());
        }
        let mut x = BitMatrix::with_cols(n);
        for r in &rows {
            x.push_row(Bits::from_indices(n, (0..n).filter(|&i| r[i])).words());
        }

        let study_shift = [-1, 1, -2, 2, -1, 1];
        let mut mics = Vec::with_capacity(n);
        let mut y_idx = Vec::new();
        for i in 0..n {
            let s = studies[i] as usize;
            let base = -1
                + 2 * i32::from(rows[0][i])
                + 2 * i32::from(rows[1][i])
                + study_shift[s]
                + rng.random_range(-1..=1);
            let (log2, censor) = if i % 7 == 0 && base <= -1 {
                (-1, Censor::AtMost)
            } else if i % 7 == 1 && base >= 3 {
                (3, Censor::Above)
            } else {
                (base, Censor::Exact)
            };
            let res = step(Mic { log2, censor }) > 1;
            mics.push(Some(Mic { log2, censor }));
            if res {
                y_idx.push(i);
            }
        }
        let y = Bits::from_indices(n, y_idx);
        let cfg = EvalConfig {
            seed: 42,
            gbt: GbtParams {
                rounds: 80,
                max_depth: 4,
                min_child_weight: 1.0,
                colsample: 1.0,
                patience: 25,
                ..Default::default()
            },
            screened_features: 20,
            ..Default::default()
        };
        let train = Bits::from_indices(n, (0..n).filter(|&i| roles[i] == Role::Train));
        let value: Vec<f64> = mics.iter().map(|m| m.unwrap().log2 as f64).collect();
        let censor: Vec<Censor> = mics.iter().map(|m| m.unwrap().censor).collect();

        // 1. Study-grouped inner-OOF keeps every study intact and prevents in-sample under-dispersion.
        let study_grouping = HoldoutGrouping {
            primary: &studies,
            primary_unit: "study",
            primary_note: None,
            lineages: Some(&lineages),
            duplicates: &[],
        };
        let (inner_study_folds, inner_study_info) =
            resolve_inner_oof_folds(&train, &y, Some(&study_grouping), OOF_INNER_FOLDS, 123)
                .unwrap();
        assert_eq!(inner_study_info.unit, "study");
        assert_eq!(inner_study_info.groups, 5);
        assert_eq!(inner_study_info.folds, 5);
        assert_eq!(inner_study_info.fallback, None);
        let mut seen_studies = BTreeSet::new();
        for fmask in &inner_study_folds {
            let fold_studies: BTreeSet<u32> = fmask.iter_ones().map(|i| studies[i]).collect();
            assert!(
                fold_studies.is_disjoint(&seen_studies),
                "study split across inner-OOF folds"
            );
            seen_studies.extend(fold_studies);
        }

        let fit_study = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagB1],
            Some(&study_grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_study.oof_auglag_b1_unavailable, None);
        let f_study = fit_study.folds[0]
            .oof_auglag_b1
            .as_ref()
            .expect("oof_auglag_b1 study fold present");
        assert_eq!(f_study.feature_source, "block1_program");
        assert_eq!(f_study.oof_grouping.unit, "study");
        assert_eq!(f_study.oof_grouping.fallback, None);
        assert_eq!(f_study.clinical_disagreements_vs_latent, 0);
        assert!(f_study.oof_exact_rows > 0);
        assert!(f_study.sigma.is_finite() && f_study.sigma > 0.0);
        assert!(f_study.test_nll_latent.is_finite());
        assert!(f_study.test_nll_exact_latent.is_some_and(f64::is_finite));

        // Compute in-sample sigma of the exact same AugLag model fitted on `train` (using fit_m/val).
        let (fit_m, val, _) =
            mic_grouped_holdout(&train, &y, Some(&study_grouping), 0.15, cfg.seed).unwrap();
        let cx_all = training_candidates(&x, &fit_m, 3).0;
        let feats_all: Vec<u32> = (0..cx_all.rows as u32).collect();
        let gbt_params = GbtParams {
            seed: draw_seed(&cfg),
            tie: cfg.tie_rule,
            ..cfg.gbt
        };
        let insample_model = gbt::fit(
            &cx_all,
            &Objective::AugLagCensored {
                value: &value,
                censor: &censor,
                w_exact: gbt::AUGLAG_W_EXACT,
                lambda_cens: f_study.lambda_cens,
            },
            &fit_m,
            &val,
            &feats_all,
            &gbt_params,
        );
        let insample_pred = insample_model.margin(&cx_all);
        let (sigma_insample, _, _) =
            gbt::calibrate_exact_row_sigma(&insample_pred, &value, &censor, &fit_m);
        assert!(
            f_study.sigma > sigma_insample,
            "study-grouped inner-OOF sigma ({}) must strictly exceed in-sample sigma ({}) to prevent under-dispersion",
            f_study.sigma,
            sigma_insample
        );

        // Verify dual-head clamping bounds and 0 clinical flips on every test isolate.
        let bp = fit_study.folds[0].breakpoint.unwrap();
        for (i, &role) in roles.iter().enumerate() {
            if role == Role::Test(0) {
                let lat = fit_study.oof_auglag_b1_latent[i].unwrap();
                let clp = fit_study.oof_auglag_b1[i].unwrap();
                assert!(clp >= f_study.l_plate && clp <= f_study.u_plate);
                assert_eq!(lat > bp.r_above as f64 + 0.5, clp > bp.r_above as f64 + 0.5);
            }
        }

        // 2. Singleton study falls back cleanly to lineage-grouped inner-OOF, and also exceeds in-sample sigma.
        let one_study = vec![0u32; n];
        let singleton_study_grouping = HoldoutGrouping {
            primary: &one_study,
            primary_unit: "study",
            primary_note: None,
            lineages: Some(&lineages),
            duplicates: &[],
        };
        let fit_lin_fb = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagB1],
            Some(&singleton_study_grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_lin_fb.oof_auglag_b1_unavailable, None);
        let f_lin_fb = fit_lin_fb.folds[0].oof_auglag_b1.as_ref().unwrap();
        assert_eq!(f_lin_fb.oof_grouping.unit, "lineage");
        assert_eq!(
            f_lin_fb.oof_grouping.fallback.as_deref(),
            Some("primary_single_group_fallback_lineage")
        );
        assert_eq!(f_lin_fb.clinical_disagreements_vs_latent, 0);
        assert!(
            f_lin_fb.sigma > sigma_insample,
            "lineage-fallback inner-OOF sigma ({}) must exceed in-sample sigma ({})",
            f_lin_fb.sigma,
            sigma_insample
        );

        // Direct lineage-grouped run (study absent).
        let lin_grouping = HoldoutGrouping {
            primary: &lineages,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &[],
        };
        let fit_lin = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagB1],
            Some(&lin_grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_lin.oof_auglag_b1_unavailable, None);
        let f_lin = fit_lin.folds[0].oof_auglag_b1.as_ref().unwrap();
        assert_eq!(f_lin.oof_grouping.unit, "lineage");
        assert_eq!(f_lin.oof_grouping.fallback, None);
        assert_eq!(f_lin.clinical_disagreements_vs_latent, 0);
        assert!(
            f_lin.sigma > sigma_insample,
            "direct lineage-grouped inner-OOF sigma ({}) must exceed in-sample sigma ({})",
            f_lin.sigma,
            sigma_insample
        );

        // 3. Bit-for-bit outer-label poisoning invariance (`max_abs_diff == 0.0`).
        let mut mics_poison = mics.clone();
        let mut y_poison_idx = Vec::new();
        for i in 0..n {
            if roles[i] == Role::Test(0) {
                mics_poison[i] = Some(Mic {
                    log2: 999,
                    censor: Censor::Above,
                });
                if !y.contains(i) {
                    y_poison_idx.push(i);
                }
            } else if y.contains(i) {
                y_poison_idx.push(i);
            }
        }
        let y_poison = Bits::from_indices(n, y_poison_idx);
        let fit_study_poison = fit_plan_with_options(
            &x,
            &y_poison,
            &mics_poison,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagB1],
            Some(&study_grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_study.oof_auglag_b1, fit_study_poison.oof_auglag_b1);
        assert_eq!(
            fit_study.oof_auglag_b1_latent,
            fit_study_poison.oof_auglag_b1_latent
        );
        let mut max_abs_diff = 0.0f64;
        for (i, &role) in roles.iter().enumerate() {
            if role == Role::Test(0) {
                let d1 = (fit_study.oof_auglag_b1[i].unwrap()
                    - fit_study_poison.oof_auglag_b1[i].unwrap())
                .abs();
                let d2 = (fit_study.oof_auglag_b1_latent[i].unwrap()
                    - fit_study_poison.oof_auglag_b1_latent[i].unwrap())
                .abs();
                max_abs_diff = max_abs_diff.max(d1).max(d2);
            }
        }
        assert_eq!(max_abs_diff, 0.0);
        let f_study_p = fit_study_poison.folds[0].oof_auglag_b1.as_ref().unwrap();
        assert_eq!(f_study.sigma.to_bits(), f_study_p.sigma.to_bits());
        assert_eq!(f_study.lambda_cens, f_study_p.lambda_cens);
        assert_eq!(f_study.l_plate.to_bits(), f_study_p.l_plate.to_bits());
        assert_eq!(f_study.u_plate.to_bits(), f_study_p.u_plate.to_bits());
        assert_eq!(f_study.oof_exact_rows, f_study_p.oof_exact_rows);
        assert_eq!(f_study.oof_exact_nll, f_study_p.oof_exact_nll);
        assert_eq!(f_study.oof_grouping, f_study_p.oof_grouping);
    }

    #[test]
    fn oof_auglag_ens_b1_exact_anchored_selection_heavy_censoring_poison_invariance_and_b1_parity()
    {
        // (1) Unit check on `exact_anchored_val_loss` under heavy censoring (80% censored, 20% exact)
        // plus fallback to censored violation ONLY when `val` has 0 exact rows.
        {
            let value = [
                1.0, 2.0, // 2 exact rows
                -2.0, -2.0, -2.0, -2.0, 3.0, 3.0, 3.0, 3.0, // 8 censored rows
            ];
            let censor = [
                Censor::Exact,
                Censor::Exact,
                Censor::AtMost,
                Censor::AtMost,
                Censor::AtMost,
                Censor::AtMost,
                Censor::Above,
                Censor::Above,
                Censor::Above,
                Censor::Above,
            ];
            let mask = Bits::ones(10);
            // Candidate A: exact MAE = 0.1, censored violation MAE = 0.8 -> anchored = 0.1 + 0.25*0.8 = 0.30.
            // (Pooled censored_mae would be (0.2 + 6.4)/10 = 0.66.)
            let pred_exact_good = [1.1, 1.9, -1.2, -1.2, -1.2, -1.2, 3.2, 3.2, 3.2, 3.2];
            // Candidate B: exact MAE = 1.0, censored violation MAE = 0.0 -> anchored = 1.0 + 0.0 = 1.00.
            // (Pooled censored_mae would be (2.0 + 0.0)/10 = 0.20, drowning out exact rows!)
            let pred_cens_good = [2.0, 3.0, -2.5, -2.5, -2.5, -2.5, 4.5, 4.5, 4.5, 4.5];
            let (s_a, ex_a, ce_a) =
                exact_anchored_val_loss(&pred_exact_good, &value, &censor, &mask);
            let (s_b, ex_b, ce_b) =
                exact_anchored_val_loss(&pred_cens_good, &value, &censor, &mask);
            assert!((ex_a.unwrap() - 0.1).abs() < 1e-12);
            assert!((ce_a.unwrap() - 0.8).abs() < 1e-12);
            assert!((s_a - 0.3).abs() < 1e-12);
            assert!((ex_b.unwrap() - 1.0).abs() < 1e-12);
            assert!((ce_b.unwrap() - 0.0).abs() < 1e-12);
            assert!((s_b - 1.0).abs() < 1e-12);
            assert!(
                s_a < s_b,
                "exact-anchored selection must prefer exact accuracy ({s_a}) over drowned-out exact rows ({s_b})"
            );

            // Censored-only mask (0 exact rows) gracefully falls back to censored_violation_mae.
            let cens_only = Bits::from_indices(10, 2..10);
            let (s_co, ex_co, ce_co) =
                exact_anchored_val_loss(&pred_exact_good, &value, &censor, &cens_only);
            assert_eq!(ex_co, None);
            assert!((ce_co.unwrap() - 0.8).abs() < 1e-12);
            assert!((s_co - 0.8).abs() < 1e-12);

            // Bounded inverse-val-loss weights stay strictly in [0.15, 0.60] and sum to 1.0.
            for losses in [
                [1.0, 1.0, 1.0],
                [0.01, 1.5, 2.0],
                [0.2, 0.2, 50.0],
                [0.0, 0.5, 1.0],
            ] {
                let w = bounded_inverse_loss_weights(losses);
                assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-12);
                for &wk in &w {
                    assert!(
                        (ENS_HEAD_WEIGHT_MIN - 1e-12..=ENS_HEAD_WEIGHT_MAX + 1e-12).contains(&wk),
                        "weight {wk} out of bounds for losses {losses:?}"
                    );
                }
            }
        }

        // (2) End-to-end heavily censored synthetic cohort (200 isolates across 5 studies and
        // 20 lineages, 65% censored, 35% exact -> 70 exact rows >= MIN_EXACT=50, heavy-tailed
        // noise on exact rows).
        let n = 200usize;
        let mut rng = ChaCha8Rng::seed_from_u64(20261220);
        let studies: Vec<u32> = (0..n).map(|i| (i / 40) as u32).collect();
        let lineages: Vec<u32> = (0..n).map(|i| (i / 10) as u32).collect();
        let roles: Vec<Role> = (0..n)
            .map(|i| {
                if studies[i] == 0 {
                    Role::Test(0)
                } else {
                    Role::Train
                }
            })
            .collect();

        let mut rows: Vec<Vec<bool>> = Vec::with_capacity(14);
        rows.push((0..n).map(|_| rng.random_bool(0.45)).collect());
        rows.push((0..n).map(|_| rng.random_bool(0.35)).collect());
        for _ in 0..12 {
            rows.push((0..n).map(|_| rng.random_bool(0.30)).collect());
        }
        let mut x = BitMatrix::with_cols(n);
        for r in &rows {
            x.push_row(Bits::from_indices(n, (0..n).filter(|&i| r[i])).words());
        }

        let mut mics = Vec::with_capacity(n);
        let mut y_idx = Vec::new();
        for (i, (&r0, &r1)) in rows[0].iter().zip(&rows[1]).enumerate().take(n) {
            let sig = -2 + 3 * i32::from(r0) + 2 * i32::from(r1);
            let heavy = if i % 23 == 0 {
                4
            } else {
                rng.random_range(-1..=1)
            };
            let raw = sig + heavy;
            // ~35% exact (i % 20 < 7), ~65% left/right censored.
            let (log2, censor) = if i % 20 < 7 {
                (raw, Censor::Exact)
            } else if raw <= 0 {
                (0, Censor::AtMost)
            } else {
                (2, Censor::Above)
            };
            let res = step(Mic { log2, censor }) > 1;
            mics.push(Some(Mic { log2, censor }));
            if res {
                y_idx.push(i);
            }
        }
        let y = Bits::from_indices(n, y_idx);
        let cfg = EvalConfig {
            seed: 42,
            gbt: GbtParams {
                rounds: 60,
                max_depth: 3,
                min_child_weight: 1.0,
                colsample: 0.8,
                patience: 20,
                ..Default::default()
            },
            screened_features: 14,
            ..Default::default()
        };
        let study_grouping = HoldoutGrouping {
            primary: &studies,
            primary_unit: "study",
            primary_note: None,
            lineages: Some(&lineages),
            duplicates: &[],
        };

        // Determinism + finiteness + diagnostics.
        let fit_ens_1 = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagEnsB1],
            Some(&study_grouping),
            Some(&x),
            None,
        );
        let fit_ens_2 = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagEnsB1],
            Some(&study_grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_ens_1.oof_auglag_ens_b1_unavailable, None);
        assert_eq!(fit_ens_1.oof_auglag_ens_b1, fit_ens_2.oof_auglag_ens_b1);
        assert_eq!(
            fit_ens_1.oof_auglag_ens_b1_latent,
            fit_ens_2.oof_auglag_ens_b1_latent
        );
        let f_ens = fit_ens_1.folds[0]
            .oof_auglag_ens_b1
            .as_ref()
            .expect("oof_auglag_ens_b1 fold present");
        assert_eq!(
            f_ens,
            fit_ens_2.folds[0].oof_auglag_ens_b1.as_ref().unwrap()
        );
        assert_eq!(f_ens.feature_source, "block1_program");
        assert!(gbt::AUGLAG_LAMBDAS.contains(&f_ens.lambda_cens));
        assert_eq!(f_ens.trees, f_ens.head_trees.iter().sum::<usize>());
        assert!((f_ens.head_weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        for &w in &f_ens.head_weights {
            assert!((ENS_HEAD_WEIGHT_MIN - 1e-12..=ENS_HEAD_WEIGHT_MAX + 1e-12).contains(&w));
        }
        assert!((gbt::OOF_SIGMA_MIN..=gbt::OOF_SIGMA_MAX).contains(&f_ens.oof_sigma));
        assert_eq!(f_ens.oof_grouping.unit, "study");
        assert_eq!(f_ens.clinical_disagreements_vs_latent, 0);
        assert!(f_ens.val_exact_anchored_loss.is_finite());
        assert!(f_ens.test_nll_latent.is_finite());
        if let (Some(ex), Some(ce)) = (f_ens.val_exact_mae, f_ens.val_cens_violation) {
            assert!(
                (f_ens.val_exact_anchored_loss - (ex + ENS_CENSORED_VIOLATION_WEIGHT * ce)).abs()
                    < 1e-12
            );
        }
        let bp = fit_ens_1.folds[0].breakpoint.unwrap();
        for (i, &role) in roles.iter().enumerate() {
            if role == Role::Test(0) {
                let lat = fit_ens_1.oof_auglag_ens_b1_latent[i].unwrap();
                let clp = fit_ens_1.oof_auglag_ens_b1[i].unwrap();
                assert!(lat.is_finite() && clp.is_finite());
                assert!(clp >= f_ens.l_plate && clp <= f_ens.u_plate);
                assert_eq!(lat > bp.r_above as f64 + 0.5, clp > bp.r_above as f64 + 0.5);
            }
        }

        // (3) Outer-label poisoning invariance (`max_abs_diff == 0.0` bit-for-bit).
        let mut mics_poison = mics.clone();
        let mut y_poison_idx = Vec::new();
        for i in 0..n {
            if roles[i] == Role::Test(0) {
                mics_poison[i] = Some(Mic {
                    log2: 999,
                    censor: Censor::Above,
                });
                if !y.contains(i) {
                    y_poison_idx.push(i);
                }
            } else if y.contains(i) {
                y_poison_idx.push(i);
            }
        }
        let y_poison = Bits::from_indices(n, y_poison_idx);
        let fit_ens_poison = fit_plan_with_options(
            &x,
            &y_poison,
            &mics_poison,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagEnsB1],
            Some(&study_grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_ens_poison.oof_auglag_ens_b1_unavailable, None);
        let mut max_abs_diff = 0.0_f64;
        for (i, &role) in roles.iter().enumerate() {
            if role == Role::Test(0) {
                let a_c = fit_ens_1.oof_auglag_ens_b1[i].unwrap();
                let b_c = fit_ens_poison.oof_auglag_ens_b1[i].unwrap();
                let a_l = fit_ens_1.oof_auglag_ens_b1_latent[i].unwrap();
                let b_l = fit_ens_poison.oof_auglag_ens_b1_latent[i].unwrap();
                assert_eq!(a_c.to_bits(), b_c.to_bits());
                assert_eq!(a_l.to_bits(), b_l.to_bits());
                max_abs_diff = max_abs_diff.max((a_c - b_c).abs()).max((a_l - b_l).abs());
            }
        }
        assert_eq!(max_abs_diff, 0.0);
        let f_ens_p = fit_ens_poison.folds[0].oof_auglag_ens_b1.as_ref().unwrap();
        assert_eq!(f_ens.lambda_cens, f_ens_p.lambda_cens);
        assert_eq!(f_ens.head_trees, f_ens_p.head_trees);
        assert_eq!(f_ens.head_weights, f_ens_p.head_weights);
        assert_eq!(f_ens.oof_sigma.to_bits(), f_ens_p.oof_sigma.to_bits());
        assert_eq!(f_ens.l_plate.to_bits(), f_ens_p.l_plate.to_bits());
        assert_eq!(f_ens.u_plate.to_bits(), f_ens_p.u_plate.to_bits());
        assert_eq!(f_ens.oof_exact_rows, f_ens_p.oof_exact_rows);
        assert_eq!(f_ens.oof_exact_nll, f_ens_p.oof_exact_nll);
        assert_eq!(f_ens.oof_grouping, f_ens_p.oof_grouping);

        // (4) Backward compatibility of `oof-auglag-b1` & zero schema leakage when omitted.
        let fit_b1_alone = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagB1],
            Some(&study_grouping),
            Some(&x),
            None,
        );
        let fit_both = fit_plan_with_options(
            &x,
            &y,
            &mics,
            &roles,
            1,
            3,
            &cfg,
            &[Arm::OofAugLagB1, Arm::OofAugLagEnsB1],
            Some(&study_grouping),
            Some(&x),
            None,
        );
        assert_eq!(fit_b1_alone.oof_auglag_b1, fit_both.oof_auglag_b1);
        assert_eq!(
            fit_b1_alone.oof_auglag_b1_latent,
            fit_both.oof_auglag_b1_latent
        );
        assert_eq!(
            fit_b1_alone.folds[0].oof_auglag_b1,
            fit_both.folds[0].oof_auglag_b1
        );
        assert_eq!(fit_ens_1.oof_auglag_ens_b1, fit_both.oof_auglag_ens_b1);
        assert_eq!(
            fit_ens_1.oof_auglag_ens_b1_latent,
            fit_both.oof_auglag_ens_b1_latent
        );

        let b1_fold_json = serde_json::to_string(&fit_b1_alone.folds).unwrap();
        let b1_tested_json = serde_json::to_string(&fit_b1_alone.tested(&mics, &y)).unwrap();
        for key in ["oof_auglag_ens_b1", "oof_auglag_ens_b1_latent"] {
            assert!(!b1_fold_json.contains(key), "b1 fold JSON leaked {key}");
            assert!(!b1_tested_json.contains(key), "b1 tested JSON leaked {key}");
        }
    }

    /// `hetero-aft-amr` emits finite per-sample location (`hetero_aft_amr`)
    /// and positive scale (`hetero_aft_amr_sigma`) predictions whose per-row
    /// recomputed interval NLL matches each fold's reported `test_nll`.
    #[test]
    fn hetero_aft_amr_fits_per_sample_sigma_and_matches_recomputed_nll() {
        let plan = residual_plan();
        let fit = plan.fit(&[Arm::HeteroAftAmr], &plan.mics);
        assert_eq!(fit.hetero_aft_amr_unavailable, None);
        let tested = fit.tested(&plan.mics, &plan.y);
        assert!(!tested.is_empty());
        for (f, fold) in fit.folds.iter().enumerate() {
            let hf = fold
                .hetero_aft_amr
                .as_ref()
                .expect("hetero_aft_amr fold metadata");
            assert!(hf.lambda_mu > 0.0 && hf.lambda_sigma > 0.0);
            assert!(hf.val_nll.is_finite() && hf.val_nll > 0.0);
            assert!(hf.mean_test_sigma > 0.0 && hf.test_nll.is_finite());
            let mine: Vec<&TestedMic> = tested.iter().filter(|r| r.fold == f).collect();
            let mut nll_sum = 0.0;
            for r in &mine {
                let mu = r.hetero_aft_amr.expect("hetero_aft_amr mu");
                let sig = r.hetero_aft_amr_sigma.expect("hetero_aft_amr_sigma");
                assert!(mu.is_finite() && sig.is_finite() && sig > 0.0);
                nll_sum += gbt::aft_interval_nll(mu, r.log2 as f64, r.censor, sig);
            }
            let recomputed = nll_sum / mine.len() as f64;
            assert!(
                (recomputed - hf.test_nll).abs() < 1e-10,
                "fold {f}: recomputed={recomputed} vs reported={}",
                hf.test_nll
            );
        }
    }

    /// Legacy `--exp-mic` arms omit `hetero_aft_amr` and `hetero_aft_amr_sigma`
    /// from serialized fold and tested JSON records.
    #[test]
    fn legacy_micplan_json_omits_hetero_arm_fields() {
        let plan = residual_plan();
        let fit = plan.fit(&[Arm::LinearAftAmr], &plan.mics);
        assert_eq!(fit.hetero_aft_amr_unavailable, None);
        assert!(fit.hetero_aft_amr.iter().all(Option::is_none));
        assert!(fit.hetero_aft_amr_sigma.iter().all(Option::is_none));
        assert!(fit.folds.iter().all(|f| f.hetero_aft_amr.is_none()));
        let folds_val: serde_json::Value =
            serde_json::to_value(&fit.folds).expect("serialize folds");
        let tested_val: serde_json::Value =
            serde_json::to_value(fit.tested(&plan.mics, &plan.y)).expect("serialize tested");
        for fl in folds_val.as_array().unwrap() {
            assert!(fl.get("hetero_aft_amr").is_none());
        }
        for row in tested_val.as_array().unwrap() {
            assert!(row.get("hetero_aft_amr").is_none());
            assert!(row.get("hetero_aft_amr_sigma").is_none());
        }
    }

    /// A late fold failure in `hetero-aft-amr` clears BOTH location and scale
    /// vectors and every fold's `hetero_aft_amr` diagnostic so no orphan scale
    /// values or partial fold diagnostics survive into serialized output.
    #[test]
    fn hetero_aft_amr_late_failure_clears_location_scale_and_fold_diagnostics() {
        let plan = residual_plan();
        // First verify the missing-program unavailability path leaves location,
        // scale, and per-fold diagnostics uniformly absent.
        let no_prog_fit = fit_plan_with_programs(
            &plan.k31_x,
            &plan.y,
            &plan.mics,
            &plan.roles,
            5,
            3,
            &plan.cfg,
            &[Arm::HeteroAftAmr],
            Some(&plan.grouping()),
            None,
        );
        assert!(no_prog_fit.hetero_aft_amr_unavailable.is_some());
        assert!(no_prog_fit.hetero_aft_amr.iter().all(Option::is_none));
        assert!(no_prog_fit.hetero_aft_amr_sigma.iter().all(Option::is_none));
        assert!(no_prog_fit.folds.iter().all(|f| f.hetero_aft_amr.is_none()));
        for row in no_prog_fit.tested(&plan.mics, &plan.y) {
            assert_eq!(row.hetero_aft_amr, None);
            assert_eq!(row.hetero_aft_amr_sigma, None);
        }

        // Also test genuine late-fold failure: fold 0 has test={0} and train={1..n}
        // (populates location, scale, and fold 0 diagnostics), while fold 1 has
        // test={1..n} and train={0} (only 1 training MIC genome, so grouped
        // holdout fails late on fold 1). First confirm fold 0 alone succeeds and
        // populates all three outputs, then run the 2-fold plan and verify late
        // failure clears location, scale, and fold 0 diagnostics together.
        let n = plan.k31_x.cols;
        assert!(n >= 10);
        let mut fold0_only_roles = vec![Role::Train; n];
        fold0_only_roles[0] = Role::Test(0);
        let fold0_ok = fit_plan_with_programs(
            &plan.k31_x,
            &plan.y,
            &plan.mics,
            &fold0_only_roles,
            1,
            3,
            &plan.cfg,
            &[Arm::HeteroAftAmr],
            Some(&plan.grouping()),
            Some(&plan.amr_x),
        );
        assert!(fold0_ok.hetero_aft_amr_unavailable.is_none());
        assert!(fold0_ok.hetero_aft_amr[0].is_some());
        assert!(fold0_ok.hetero_aft_amr_sigma[0].is_some());
        assert!(fold0_ok.folds[0].hetero_aft_amr.is_some());

        let mut late_fail_roles = vec![Role::Test(1); n];
        late_fail_roles[0] = Role::Test(0);
        let late_fit = fit_plan_with_programs(
            &plan.k31_x,
            &plan.y,
            &plan.mics,
            &late_fail_roles,
            2,
            3,
            &plan.cfg,
            &[Arm::HeteroAftAmr],
            Some(&plan.grouping()),
            Some(&plan.amr_x),
        );
        assert!(
            late_fit.hetero_aft_amr_unavailable.is_some(),
            "fold 1 with a single training MIC genome must mark hetero-aft-amr unavailable"
        );
        assert!(late_fit.hetero_aft_amr.iter().all(Option::is_none));
        assert!(late_fit.hetero_aft_amr_sigma.iter().all(Option::is_none));
        assert!(late_fit.folds.iter().all(|f| f.hetero_aft_amr.is_none()));
        for row in late_fit.tested(&plan.mics, &plan.y) {
            assert_eq!(row.hetero_aft_amr, None);
            assert_eq!(row.hetero_aft_amr_sigma, None);
        }
    }
}
