//! Staged binary residual learning with causal/invariance gating, pairwise
//! interaction rescue, non-regression guardrails, and honest 4-bucket
//! equivalence-bundle attribution.
//!
//! # Motivation
//! Flat feature concatenation (`k31-program`, `src/input_arms.rs`) lets
//! thousands of clonal 31-mers drown known AMR concepts in marginal screening,
//! column subsampling, and greedy tree splits (`src/learn/eval.rs`). Meanwhile,
//! GRM's MIC pipeline (`src/learn/micplan.rs`) already proves that freezing
//! Stage-1 concept margins and boosting residuals via `gbt::fit_with_init_margin`
//! prevents distractor drowning.
//!
//! This module brings that staged residual architecture to binary resistance
//! (`Objective::Logistic`) with four structural upgrades:
//! 1. **Stage 1 (Frozen Concept Bottleneck):** Fits `Objective::Logistic` GBT
//!    and/or L2-regularized logistic regression on the concept `BitMatrix`
//!    alone, producing frozen log-odds `base_margin` with zero distractor
//!    drowning.
//! 2. **Stage 2 (Gated Residual + Pairwise Interaction Rescue):** Screens
//!    residual candidates strictly on `fit_mask` residuals `y - sigmoid(base_margin)`
//!    through three explicit gates before invoking `gbt::fit_with_init_margin`:
//!    - *Within-cluster/clade conditioning*: exact finite-sample permutation
//!      variance stratified residual score (continuous generalization of CMH).
//!      A column whose minor carrier count is at most 30, under a tenth of
//!      the fit rows, on a cohort with fewer than 25 cases or controls, or
//!      with minimum expected 2x2 cell count under 10 also has to pass an exact
//!      stratified hypergeometric tail at the same family-wise level, because
//!      the score's normal cut passes such null columns far above its nominal
//!      rate.
//!    - *Collider explaining-away check*: when Stage 1 separates resistant
//!      isolates, checks that `corr(x, base_margin | y = 1)` has opposite sign
//!      to a positive residual effect (blocking pure post-outcome stamps
//!      `C -> Y -> P` and concept hitchhikers `C -> H`).
//!    - *Multi-study non-concentration gate*: requires concordant within-study
//!      residual support across multiple studies, bounded single-study signal
//!      share, and positive Leave-One-Study-Out residual z-score (quarantining
//!      single-study mirages).
//!    - *Pairwise 2-feature interaction rescue*: addresses `src/learn/gbt.rs`'s
//!      single-split zero-gain null fit on pure XOR interactions by evaluating
//!      exact 4-cell Newton gains over a label-blind polymorphic pool and
//!      routing surviving interaction indicators through the exact same gates.
//!
//!    Early stopping starts from 0 residual trees on a grouped validation
//!    holdout and enforces a strict non-regression guardrail (validation log-loss
//!    gain, zero recall drop, zero balanced-accuracy drop).
//! 3. **Stage 3 (Honest 4-Bucket Attribution + Equivalence-Bundle Reporter):**
//!    Scans the un-deduplicated residual `BitMatrix` on `fit_mask` to surface
//!    exact and near-exact tied feature bundles (fixing arbitrary tie-breaking
//!    in `gbt.rs`/`tree.rs`), refusing false single-locus identifiability when
//!    co-segregating passengers exist, and emits structured JSON attributing
//!    features and samples into four explicit buckets: `known_concept`,
//!    `candidate_bundle`, `ambiguous_abstention`, and `quarantined`. Each
//!    candidate bundle lists every other column at Jaccard 0.80 or more to
//!    it, most similar first, with counts at 0.975, 0.95, 0.90, 0.85 and
//!    0.80, and claims a single locus only when that list is empty.
//!
//! `grm learn` reaches this module only through a settings trial that names
//! `staged_resid` (`settings`, `eval::fit_staged_resid`).
//!
//! Nothing in fitting, screening, gating, interaction discovery, early
//! stopping, guardrail checking, or equivalence-bundle detection ever reads
//! samples outside `train`.

use super::gbt::{self, GNode, GTree, Gbt, GbtParams, Objective, sigmoid};
use super::tie::{self, TieRule, same_partition};
use super::{BinaryMetrics, binary_metrics, holdout, sample_indices, tuning_holdout};
use crate::bits::{self, BitMatrix, Bits};
use anyhow::{Result, ensure};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Format version for serialized `StagedResidReport` JSON payloads.
pub const FORMAT: &str = "grm-staged-resid-v3";

/// The Jaccard levels a bundle's near-tie counts are reported at, high first
/// (`EquivalenceBundle::near_tie_bands`).
pub const NEAR_TIE_BANDS: [f64; 5] = [0.975, 0.95, 0.90, 0.85, 0.80];

/// Absolute minor-support ceiling at or below which the exact stratified
/// hypergeometric tail is always enforced (when `rare_minor_support_frac > 0`).
const RARE_EXACT_TAIL_MAX_MINOR_SUPPORT: u32 = 30;

/// Minimum case/control count in `fit_mask` below which the exact stratified
/// hypergeometric tail is enforced (when `rare_minor_support_frac > 0`).
const RARE_EXACT_TAIL_MIN_CLASS_COUNT: usize = 25;

/// Minimum expected 2x2 cell count (`min(n_c, n - n_c) * min(n_r, n - n_r) / n`)
/// below which the exact stratified hypergeometric tail is enforced
/// (when `rare_minor_support_frac > 0`).
const RARE_EXACT_TAIL_MIN_EXPECTED_CELL: f64 = 10.0;

/// Minimum excess of the largest-signal study's chi-square share over its
/// fit-sample share required to flag disproportionate concentration when
/// `max_study_signal_share > cfg.max_study_signal_share`.
const SINGLE_STUDY_DISPROPORTIONATE_SHARE_GAP: f64 = 0.15;

/// Minimum combined carrier and non-carrier counts outside the largest-signal
/// study required to flag zero/opposite-sign outside-study discordance.
const SINGLE_STUDY_OUTSIDE_MIN_SUPPORT: usize = 5;

/// Learner choice for the Stage-1 frozen concept bottleneck.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage1ModelKind {
    /// Class-balanced `Objective::Logistic` GBT on concepts only.
    #[default]
    Gbt,
    /// Class-balanced L2-regularized logistic regression (IRLS Newton) on concepts only.
    L2Logistic,
    /// Fits both GBT and L2Logistic on concepts and selects lower grouped validation log-loss.
    Auto,
}

impl Stage1ModelKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Stage1ModelKind::Gbt => "gbt",
            Stage1ModelKind::L2Logistic => "l2_logistic",
            Stage1ModelKind::Auto => "auto",
        }
    }
}

/// Binary pairwise interaction operator rescued before Stage-2 residual boosting.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PairOp {
    Xor,
    And,
    AndNot,
    NotAnd,
}

impl PairOp {
    pub fn symbol(self) -> &'static str {
        match self {
            PairOp::Xor => "XOR",
            PairOp::And => "AND",
            PairOp::AndNot => "AND_NOT",
            PairOp::NotAnd => "NOT_AND",
        }
    }

    #[inline]
    fn apply_word(self, a: u64, b: u64) -> u64 {
        match self {
            PairOp::Xor => a ^ b,
            PairOp::And => a & b,
            PairOp::AndNot => a & !b,
            PairOp::NotAnd => !a & b,
        }
    }
}

/// The four honest attribution buckets emitted at dataset and sample granularity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AttributionBucket {
    KnownConcept,
    CandidateBundle,
    AmbiguousAbstention,
    Quarantined,
}

/// Explicit causal or invariance reason a candidate residual feature was blocked.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum QuarantineReason {
    /// Failed within-cluster/clade stratified residual test (clonal confounding).
    CladeConfounded,
    /// Failed collider explaining-away check (`corr(x, base_margin | y)` not
    /// opposite sign to residual effect: post-outcome stamp or concept hitchhiker).
    ColliderExplainingAwayFailed,
    /// Failed multi-study non-concentration gate (single-study mirage).
    SingleStudyMirage,
    /// Passed screening gates but Stage 2 failed grouped validation non-regression guardrail.
    GuardrailRollback,
    /// A rare column whose normal z passed the floor and whose exact stratified
    /// hypergeometric tail did not (`ResidualGateContext::exact_stratified_tail`).
    RareColumnExactTail,
}

/// Classification of an equivalence bundle detected on `fit_mask`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BundleKind {
    Singleton,
    ExactTieBundle,
    NearTieBundle,
    InteractionBundle,
}

/// Non-regression guardrail policy governing Stage-2 (and Stage-1.5) acceptance on grouped `val_mask`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GuardrailPolicy {
    /// Strict clinical-safety policy (default): requires validation log-loss gain,
    /// zero validation recall regression (`max_recall_drop = 0.0` by default), zero BA
    /// regression, and bounded AUROC drop. Protects against VME inflation while admitting
    /// missed-mechanism rescues; explicitly declines specificity-only FP trades that lose
    /// resistant catches.
    #[default]
    ZeroRecallRegression,
    /// Balanced-utility / specificity-correction policy: allows a bounded validation
    /// recall drop (up to `max_recall_drop`) ONLY when compensated by a large specificity
    /// and net balanced-accuracy gain (`d_spec >= min_spec_to_recall_ratio * recall_drop`
    /// and `d_bacc >= min_bacc_gain`), while still enforcing log-loss gain and AUROC
    /// non-regression.
    BalancedUtility {
        max_recall_drop: f64,
        min_spec_to_recall_ratio: f64,
        min_bacc_gain: f64,
    },
}

impl GuardrailPolicy {
    /// Standard balanced-utility policy allowing up to 15% validation recall trade
    /// ONLY when compensated by >= 2x specificity gain and >= +0.015 net BA gain
    /// (plus validated log-loss reduction and AUROC non-regression).
    pub fn balanced_default() -> Self {
        GuardrailPolicy::BalancedUtility {
            max_recall_drop: 0.15,
            min_spec_to_recall_ratio: 2.0,
            min_bacc_gain: 0.015,
        }
    }

    pub fn name(&self) -> String {
        match self {
            GuardrailPolicy::ZeroRecallRegression => "zero_recall_regression".to_string(),
            GuardrailPolicy::BalancedUtility {
                max_recall_drop,
                min_spec_to_recall_ratio,
                min_bacc_gain,
            } => format!(
                "balanced_utility(max_rdrop={max_recall_drop:.3},ratio={min_spec_to_recall_ratio:.1},min_dba={min_bacc_gain:.3})"
            ),
        }
    }
}

/// The columns that vote for one side of a pair at inference, each as
/// `(residual row, complemented)`.
pub type SideMembers = Vec<(u32, bool)>;

/// Compact inference-time equivalence bundle mapping a Stage-2 split feature ID to its
/// training exact/near-tie equivalence class for LD-drift-resilient consensus voting.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct InferenceBundle {
    pub split_feature_id: u32,
    /// `(raw_residual_row_id, is_complement)` pairs discovered strictly on `fit_mask`.
    pub members: Vec<(u32, bool)>,
}

/// Configuration for Stage-1 concept fitting, Stage-2 residual gating,
/// pairwise interaction rescue, non-regression guardrails, and Stage-3 bundles.
#[derive(Clone, Debug, Serialize)]
pub struct StagedResidConfig {
    pub stage1_kind: Stage1ModelKind,
    pub stage1_gbt: GbtParams,
    pub stage2_gbt: GbtParams,
    /// Ridge regularization grid for `Stage1ModelKind::L2Logistic` / `Auto`.
    pub stage1_l2_grid: Vec<f64>,
    /// Grouped validation holdout fraction inside `train`.
    pub val_frac: f64,
    /// Minimum carrier support inside `fit_mask` for a residual candidate.
    pub min_support: u32,
    /// Maximum number of gated residual features passed to Stage-2 GBT.
    pub residual_screen_limit: usize,

    // --- Stage-1 Null-Fit Gate, Temperature Damping & Fixed-Rule Re-Calibration ---
    /// Reference grouped validation log-loss decrease vs 0-margin prior at 50%
    /// prevalence required to accept a non-null Stage-1 concept fit (scaled
    /// proportionally to the unweighted null label entropy `H(p) / ln(2)` on
    /// rare-prevalence cohorts so low-prevalence drugs do not collapse Stage 1
    /// to zero complexity).
    pub min_stage1_val_loss_gain: f64,
    /// Fit a single positive damping temperature `alpha in [0.02, 1.0]` strictly on
    /// `fit_mask` when Stage 1 is overconfident/saturated (preserves every Stage-1
    /// binary call and AUROC identically while curing extreme-margin Hessian collapse).
    pub enable_stage1_temp_calibration: bool,
    /// When fitting from a fixed external Stage-1 margin (`fit_from_fixed_stage1`),
    /// allow Stage-1.5 residual recalibration strictly on `x_concepts` BEFORE touching
    /// `x_residual` (cures over-calling rules without ever re-introducing clonal drowning).
    pub allow_fixed_stage1_concept_recalibration: bool,

    // --- Stage-2 Logistic Hessian Stabilization (Cures Hessian Veto at |M| >= 6) ---
    /// Strictly positive convex-majorizer floor on per-sample logistic curvature
    /// `p * (1 - p)` during Stage-2 residual boosting (analogous to GRM's
    /// `aft_working_hessian_floor` in `src/learn/gbt.rs`). Exact Newton whenever
    /// `p*(1-p) >= floor` (`|margin| <= 2.94` at `0.05`); prevents split veto at `|M| = 8`.
    pub stage2_logistic_hessian_floor: f64,
    /// Minimum sample count required in each child leaf during Stage-2 tree growth.
    pub stage2_min_child_samples: u32,

    // --- Stage-2 Gate (a1): Within-cluster / clade conditioning ---
    /// Minimum |z_cluster| on Stage-1 residuals within clusters.
    pub min_cluster_z: f64,
    /// Apply FWER multiple-testing z-floor `sqrt(2 * ln(2*M / fwer_alpha))` across
    /// `M` unique Stage-2 residual patterns to suppress false-positive noise leaks.
    pub enable_multiple_testing_correction: bool,
    /// Family-wise error rate target for Stage-2 single-feature z-floor.
    pub fwer_alpha: f64,
    /// Minimum informative clusters (0 < m_c < n_c) when multi-sample clusters exist.
    pub min_informative_clusters: usize,
    /// Minimum fraction of informative clusters concordant with global residual sign.
    pub min_concordant_cluster_frac: f64,
    /// A column whose minor carrier count is at most 30, fewer than this share
    /// of fit rows, on a cohort with fewer than 25 cases or controls, or with
    /// minimum expected 2x2 cell count below 10 is rare: its residual z normal
    /// cut understates its tail, so it also has to pass the exact stratified
    /// hypergeometric tail at the level the z floor stands for.
    /// 0 turns the exact check off.
    pub rare_minor_support_frac: f64,

    // --- Stage-2 Gate (a2): Multiplicity-Safe Dual-Sided Collider Explaining-Away ---
    /// Enforce explaining-away check (`corr(x, base_margin | y)`) when Stage 1 is active.
    pub enable_explaining_away_gate: bool,
    /// Check BOTH `Y = 1` (OR/additive independent causes) AND `Y = 0` (AND/synergistic
    /// concept amplifiers), with 2-sided Bonferroni adjustment so `C -> Y -> P` stays blocked.
    pub enable_dual_sided_explaining_away: bool,
    /// Apply exact Student-t FWER multiplicity correction (`p_dual <= collider_fwer_alpha / M`)
    /// across candidate features so large retrospective stamp banks (`M = 1,000+`) cannot leak.
    pub enable_collider_multiplicity_correction: bool,
    /// FWER alpha budget for the multiplicity-adjusted collider explaining-away test.
    pub collider_fwer_alpha: f64,
    /// Minimum `sd(base_margin | y_cond)` below which Stage 1 has no concept spread
    /// and the collider test is marked not applicable.
    pub explaining_away_min_base_sd: f64,
    /// Minimum opposite-sign Pearson correlation magnitude on conditioned class.
    pub min_explaining_away_corr: f64,
    /// Minimum one-sided Student-t magnitude floor for explaining-away correlation.
    pub min_explaining_away_t: f64,

    // --- Stage-2 Gate (b): Multi-study non-concentration gate ---
    /// Minimum studies in which candidate is polymorphic (clamped to available studies).
    pub min_studies: usize,
    /// Minimum studies with concordant within-study residual z >= `min_study_z`.
    pub min_concordant_studies: usize,
    /// Minimum signed per-study residual z-score to count as concordant.
    pub min_study_z: f64,
    /// Share of positive residual chi-square above which single-study
    /// concentration checks trigger (comparing against the study's sample share
    /// and combined outside-study concordance so imbalanced multi-study cohorts
    /// with equal-rate signals are not falsely quarantined).
    pub max_study_signal_share: f64,
    /// Minimum Leave-One-Study-Out residual z-score after dropping the strongest study.
    pub min_loso_z: f64,

    // --- Stage-2 Pairwise Interaction Rescue (gbt.rs:16-22 pure XOR wall) ---
    /// Enable gated 2-feature interaction search on Stage-1 residuals.
    pub enable_interaction_rescue: bool,
    /// Max deduplicated polymorphic features scanned pairwise (packed byte-LUT scanner).
    pub interaction_max_features: usize,
    /// Max gated interaction features materialized into Stage-2 candidate matrix.
    pub interaction_max_pairs: usize,
    /// Minimum 1-df non-additive quadratic interaction gain `Q_int` above the additive
    /// model `a + b` required before exact post-additive IRLS verification.
    pub min_interaction_excess_gain: f64,

    // --- Stage-2 Non-Regression Guardrail ---
    /// Guardrail acceptance policy (`ZeroRecallRegression` vs `BalancedUtility`).
    pub guardrail_policy: GuardrailPolicy,
    /// Minimum class-balanced validation log-loss reduction to accept Stage 2.
    pub min_val_loss_gain: f64,
    /// Maximum tolerated validation recall drop under `ZeroRecallRegression` (`0.0` = none).
    pub max_recall_drop: f64,
    /// Maximum tolerated validation balanced-accuracy drop relative to Stage 1.
    pub max_bacc_drop: f64,
    /// Maximum tolerated validation AUROC drop relative to Stage 1.
    pub max_auroc_drop: f64,

    // --- Stage-3 Equivalence Bundles, Consensus Inference & 4-Bucket Attribution ---
    /// Use exact/near-tie bundle majority-vote consensus at test/inference time instead
    /// of scoring only the single lowest-index representative (resilient to external LD drift).
    pub enable_bundle_consensus_inference: bool,
    /// Minimum Jaccard similarity on `fit_mask` for near-tie bundle membership.
    pub bundle_jaccard_threshold: f64,
    /// A candidate bundle lists every other column whose carriers on
    /// `fit_mask` have at least this Jaccard similarity to its
    /// representative's (`EquivalenceBundle::near_tie_neighbors`).
    pub near_tie_report_floor: f64,
    /// A bundle with another column at or above this Jaccard similarity makes
    /// no single-locus claim.
    pub near_tie_threshold: f64,
    /// Minimum naive |z_naive| for a blocked feature to be reported in `quarantined`.
    pub min_naive_z_for_quarantine_audit: f64,
    /// Minimum `|final_margin|` for a confident sample call; below this abstains.
    pub abstention_log_odds_threshold: f64,
    /// Deterministic seed for grouped holdout and GBT fits.
    pub seed: u64,
}

impl Default for StagedResidConfig {
    fn default() -> Self {
        StagedResidConfig {
            stage1_kind: Stage1ModelKind::Gbt,
            stage1_gbt: GbtParams {
                rounds: 250,
                learning_rate: 0.1,
                max_depth: 3,
                lambda: 1.0,
                min_child_weight: 1.0,
                colsample: 1.0,
                patience: 25,
                seed: 23,
                tie: TieRule::Exact,
            },
            stage2_gbt: GbtParams {
                rounds: 250,
                learning_rate: 0.1,
                max_depth: 3,
                lambda: 1.5,
                min_child_weight: 2.0,
                colsample: 0.8,
                patience: 25,
                seed: 1_000_026,
                tie: TieRule::Exact,
            },
            stage1_l2_grid: vec![0.01, 0.05, 0.2, 1.0, 5.0],
            val_frac: 0.20,
            min_support: 5,
            residual_screen_limit: 512,
            min_stage1_val_loss_gain: 0.015,
            enable_stage1_temp_calibration: true,
            allow_fixed_stage1_concept_recalibration: true,
            stage2_logistic_hessian_floor: 0.05,
            stage2_min_child_samples: 5,

            min_cluster_z: 2.5,
            enable_multiple_testing_correction: true,
            fwer_alpha: 0.05,
            min_informative_clusters: 2,
            min_concordant_cluster_frac: 0.50,
            rare_minor_support_frac: 0.10,

            enable_explaining_away_gate: true,
            enable_dual_sided_explaining_away: true,
            enable_collider_multiplicity_correction: true,
            collider_fwer_alpha: 0.005,
            explaining_away_min_base_sd: 0.10,
            min_explaining_away_corr: 0.15,
            min_explaining_away_t: 2.326,

            min_studies: 2,
            min_concordant_studies: 2,
            min_study_z: 1.0,
            max_study_signal_share: 0.78,
            min_loso_z: 2.0,

            enable_interaction_rescue: true,
            interaction_max_features: 2048,
            interaction_max_pairs: 16,
            min_interaction_excess_gain: 2.0,

            guardrail_policy: GuardrailPolicy::ZeroRecallRegression,
            min_val_loss_gain: 0.005,
            max_recall_drop: 0.0,
            max_bacc_drop: 0.0,
            max_auroc_drop: 0.005,

            enable_bundle_consensus_inference: true,
            bundle_jaccard_threshold: 0.95,
            near_tie_report_floor: 0.80,
            near_tie_threshold: 0.80,
            min_naive_z_for_quarantine_audit: 2.5,
            abstention_log_odds_threshold: 0.40,
            seed: 42,
        }
    }
}

/// Fitted L2-regularized class-balanced logistic model for Stage 1.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct L2LogisticModel {
    pub intercept: f64,
    /// `(feature_row, weight)` pairs for non-zero concept features.
    pub weights: Vec<(u32, f64)>,
    pub lambda: f64,
}

impl L2LogisticModel {
    pub fn margin(&self, x: &BitMatrix) -> Vec<f64> {
        let mut eta = vec![self.intercept; x.cols];
        for &(f, w) in &self.weights {
            let row = x.row(f as usize);
            for (wi, &word) in row.iter().enumerate() {
                let mut m = word;
                while m != 0 {
                    eta[wi * 64 + m.trailing_zeros() as usize] += w;
                    m &= m - 1;
                }
            }
        }
        eta
    }

    pub fn is_null(&self) -> bool {
        self.weights.is_empty()
    }
}

/// Fitted frozen Stage-1 concept bottleneck model.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum Stage1Model {
    Gbt(Gbt),
    L2Logistic(L2LogisticModel),
    /// Fixed external Stage-1 margin (e.g., rule engine / AMRFinderPlus), optionally
    /// temperature-damped (`temp_scale`) and concept-recalibrated (`concept_recalib`)
    /// strictly on `x_concepts` before touching `x_residual`.
    FixedExternal {
        temp_scale: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        concept_recalib: Option<Gbt>,
    },
}

impl Stage1Model {
    pub fn margin(&self, x_concepts: &BitMatrix) -> Vec<f64> {
        match self {
            Stage1Model::Gbt(m) => m.margin(x_concepts),
            Stage1Model::L2Logistic(m) => m.margin(x_concepts),
            Stage1Model::FixedExternal { .. } => vec![0.0; x_concepts.cols],
        }
    }

    pub fn margin_from_fixed(&self, x_concepts: &BitMatrix, fixed_margin: &[f64]) -> Vec<f64> {
        assert_eq!(x_concepts.cols, fixed_margin.len());
        match self {
            Stage1Model::FixedExternal {
                temp_scale,
                concept_recalib,
            } => {
                let damped: Vec<f64> = fixed_margin.iter().map(|&v| v * *temp_scale).collect();
                if let Some(recalib) = concept_recalib {
                    recalib.margin_from(x_concepts, &damped)
                } else {
                    damped
                }
            }
            _ => self.margin(x_concepts),
        }
    }

    pub fn kind_name(&self) -> &'static str {
        match self {
            Stage1Model::Gbt(_) => "gbt",
            Stage1Model::L2Logistic(_) => "l2_logistic",
            Stage1Model::FixedExternal {
                concept_recalib: Some(_),
                ..
            } => "fixed_external_concept_recalib",
            Stage1Model::FixedExternal {
                concept_recalib: None,
                ..
            } => "fixed_external",
        }
    }

    pub fn complexity(&self) -> usize {
        match self {
            Stage1Model::Gbt(m) => m.trees.len(),
            Stage1Model::L2Logistic(m) => m.weights.len(),
            Stage1Model::FixedExternal {
                concept_recalib, ..
            } => 1 + concept_recalib.as_ref().map_or(0, |g| g.trees.len()),
        }
    }

    pub fn importance(&self) -> BTreeMap<u32, f64> {
        match self {
            Stage1Model::Gbt(m) => m.importance().into_iter().collect(),
            Stage1Model::L2Logistic(m) => m.weights.iter().map(|&(f, w)| (f, w.abs())).collect(),
            Stage1Model::FixedExternal {
                concept_recalib, ..
            } => concept_recalib
                .as_ref()
                .map(|g| g.importance().into_iter().collect())
                .unwrap_or_default(),
        }
    }
}

/// Specification of a materialized pairwise interaction row appended to `x_residual`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct InteractionSpec {
    pub left: u32,
    pub right: u32,
    pub op: PairOp,
}

impl InteractionSpec {
    fn materialize_row(&self, x: &BitMatrix) -> Vec<u64> {
        let ra = x.row(self.left as usize);
        let rb = x.row(self.right as usize);
        let mut out: Vec<u64> = ra
            .iter()
            .zip(rb)
            .map(|(&a, &b)| self.op.apply_word(a, b))
            .collect();
        let rem = x.cols % 64;
        if rem != 0
            && let Some(last) = out.last_mut()
        {
            *last &= (1u64 << rem) - 1;
        }
        out
    }
}

/// Audit metadata for a pairwise interaction feature.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct InteractionAudit {
    pub left: u32,
    pub left_name: String,
    pub right: u32,
    pub right_name: String,
    pub op: PairOp,
    pub excess_newton_gain: f64,
    pub left_bundle_size: usize,
    pub right_bundle_size: usize,
    pub left_bundle_members: Vec<u32>,
    pub right_bundle_members: Vec<u32>,
}

/// Full Stage-2 causal and study-invariance gate audit for one candidate pattern.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GateAudit {
    pub feature_id: u32,
    pub name: String,
    pub support_fit: u32,
    pub naive_resid_z: f64,
    pub within_cluster_z: f64,
    pub informative_clusters: usize,
    pub concordant_cluster_frac: f64,
    /// `true` when `fit_mask` contained zero multi-sample clusters (`n_c >= 2`),
    /// so no within-cluster stratification was possible (`informative_clusters == 0`).
    #[serde(default, skip_serializing_if = "is_false")]
    pub unstratified_clusters: bool,
    /// A rare column whose z passed the floor: the exact probability, with
    /// the column's carriers shuffled inside each lineage, of at least as
    /// many carriers among the rows stage 1 calls wrong in the column's
    /// direction. Absent on any other column.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exact_tail_p: Option<f64>,
    /// The level `exact_tail_p` had to be at or under (`floor_level` of the z
    /// floor the column was held to).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exact_tail_cut: Option<f64>,
    pub explaining_away_applicable: bool,
    pub explaining_away_corr_y1: Option<f64>,
    pub explaining_away_t_y1: Option<f64>,
    pub explaining_away_corr_y0: Option<f64>,
    pub explaining_away_t_y0: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub explaining_away_p: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub explaining_away_side: Option<String>,
    pub carrier_studies: usize,
    pub concordant_studies: usize,
    pub max_study_abs_z: f64,
    pub max_study_signal_share: f64,
    pub loso_min_z: f64,
    pub passed: bool,
    pub quarantine_reasons: Vec<QuarantineReason>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interaction: Option<InteractionAudit>,
}

/// Active Stage-1 known concept feature summary.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ConceptAttribution {
    pub feature_id: u32,
    pub name: String,
    pub importance: f64,
}

/// One member feature inside a Stage-3 exact/near-exact equivalence bundle.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BundleMember {
    pub feature_id: u32,
    pub name: String,
    pub jaccard_to_rep: f64,
    pub agreement_on_fit: f64,
    pub hamming_on_fit: u32,
    pub exact_tie: bool,
    pub complement: bool,
}

/// A bundle's near ties at one Jaccard level.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NearTieBand {
    pub min_jaccard: f64,
    /// Other columns at or above `min_jaccard` on `fit_mask`.
    pub neighbors: usize,
    pub identifiable_single_locus: bool,
}

/// Stage-3 candidate equivalence bundle accepted into Stage 2.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct EquivalenceBundle {
    pub bundle_id: usize,
    pub representative: u32,
    pub representative_name: String,
    pub bundle_kind: BundleKind,
    /// `true` only when the split is not a multi-locus interaction and no
    /// other column reaches `StagedResidConfig::near_tie_threshold` on
    /// `fit_mask`.
    pub identifiable_single_locus: bool,
    /// Every other column at or above `StagedResidConfig::near_tie_report_floor`,
    /// most similar first: the members above the bundle threshold and the
    /// columns under it.
    pub near_tie_neighbors: Vec<BundleMember>,
    /// Per level of `NEAR_TIE_BANDS`: how many neighbours reach it, and
    /// whether a single-locus claim would stand with the threshold there.
    pub near_tie_bands: Vec<NearTieBand>,
    pub total_members: usize,
    pub exact_tie_count: usize,
    pub near_tie_count: usize,
    pub total_gain: f64,
    pub members: Vec<BundleMember>,
    pub gate_audit: GateAudit,
}

/// High-naive-signal candidate bundle explicitly quarantined by Stage-2 gates.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct QuarantinedBundle {
    pub representative: u32,
    pub representative_name: String,
    pub total_members: usize,
    pub exact_tie_count: usize,
    pub members: Vec<BundleMember>,
    pub gate_audit: GateAudit,
}

/// Validation guardrail record comparing Stage 1 vs Stage 2 on grouped `val_mask`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GuardrailAudit {
    #[serde(default)]
    pub policy: String,
    pub stage1_val_loss: f64,
    pub stage2_val_loss: f64,
    pub val_loss_gain: f64,
    pub stage1_val_recall: f64,
    pub stage2_val_recall: f64,
    #[serde(default)]
    pub stage1_val_spec: f64,
    #[serde(default)]
    pub stage2_val_spec: f64,
    pub stage1_val_bacc: f64,
    pub stage2_val_bacc: f64,
    pub stage1_val_auroc: Option<f64>,
    pub stage2_val_auroc: Option<f64>,
    pub stage2_raw_trees: usize,
    pub accepted: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rollback_reason: Option<String>,
}

/// Summary of the `ambiguous_abstention` bucket at dataset level.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct AmbiguousSummary {
    pub abstained_samples_all: usize,
    pub abstained_samples_test: usize,
    pub guardrail_rolled_back: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rollback_reason: Option<String>,
}

/// Per-sample counts across the 4 attribution buckets.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct BucketCounts {
    pub known_concept: usize,
    pub candidate_bundle: usize,
    pub ambiguous_abstention: usize,
    pub quarantined: usize,
}

impl BucketCounts {
    fn bump(&mut self, b: AttributionBucket) {
        match b {
            AttributionBucket::KnownConcept => self.known_concept += 1,
            AttributionBucket::CandidateBundle => self.candidate_bundle += 1,
            AttributionBucket::AmbiguousAbstention => self.ambiguous_abstention += 1,
            AttributionBucket::Quarantined => self.quarantined += 1,
        }
    }

    pub fn total(&self) -> usize {
        self.known_concept + self.candidate_bundle + self.ambiguous_abstention + self.quarantined
    }
}

/// Per-sample honest attribution record.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SampleAttribution {
    pub sample_index: usize,
    pub in_train: bool,
    pub bucket: AttributionBucket,
    pub stage1_margin: f64,
    pub stage2_delta: f64,
    pub final_margin: f64,
    pub probability: f64,
    /// `None` when the sample lands in `AmbiguousAbstention` or `Quarantined`.
    pub predicted_resistant: Option<bool>,
    pub active_concepts: Vec<u32>,
    pub active_bundles: Vec<usize>,
    pub active_quarantined: Vec<u32>,
}

/// Structured dataset-level 4-bucket attribution and audit report.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DatasetAttributionReport {
    pub format: String,
    /// The Jaccard similarity at or above which another column blocks a
    /// bundle's single-locus claim (`StagedResidConfig::near_tie_threshold`).
    pub near_tie_threshold: f64,
    pub stage1_model_kind: String,
    pub stage1_complexity: usize,
    /// `true` when Stage 1 produced zero complexity (`stage1_complexity == 0`),
    /// either because no concepts were informative or the null-fit gate collapsed it.
    #[serde(default)]
    pub stage1_collapsed: bool,
    #[serde(default)]
    pub stage1_temp_scale: f64,
    #[serde(default)]
    pub stage1_recalib_trees: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stage1_recalib_guardrail: Option<GuardrailAudit>,
    pub stage2_trees: usize,
    #[serde(default)]
    pub bundle_consensus_enabled: bool,
    pub fit_samples: usize,
    pub val_samples: usize,
    pub test_samples: usize,
    /// Internal validation split mode inside `train`:
    /// `"grouped_lineage"`, `"grouped_study_fallback"`, or `"stratified_ungrouped_fallback"`.
    #[serde(default)]
    pub holdout_mode: String,
    pub stage2_unique_patterns: usize,
    pub stage2_gated_candidates: usize,
    pub stage2_interaction_candidates: usize,
    pub stage2_quarantined_patterns: usize,
    pub known_concept: Vec<ConceptAttribution>,
    pub candidate_bundle: Vec<EquivalenceBundle>,
    pub ambiguous_abstention: AmbiguousSummary,
    pub quarantined: Vec<QuarantinedBundle>,
    pub guardrail: GuardrailAudit,
    pub sample_bucket_counts_all: BucketCounts,
    pub sample_bucket_counts_test: BucketCounts,
    /// Warning recorded when `fit_mask` contains zero multi-sample clusters
    /// (`n_c >= 2`, all singletons), so within-cluster stratification could
    /// not run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cluster_stratification_warning: Option<String>,
}

impl DatasetAttributionReport {
    /// Renames every column the report lists as a row of one matrix that
    /// holds the concept block first and the residual block after it:
    /// concept row c stays c, residual row r becomes `residual_offset + r`,
    /// and each is named `row_<n>`. A pair has no row of its own, so it
    /// takes its left column's row and the name
    /// `(row_<left> <OP> row_<right>)`; `GateAudit::interaction` holds both
    /// columns.
    pub fn renumber(&mut self, residual_offset: u32) {
        let row = |f: u32| residual_offset + f;
        let members = |list: &mut [BundleMember]| {
            for m in list {
                m.feature_id = row(m.feature_id);
                m.name = format!("row_{}", m.feature_id);
            }
        };
        let audit = |a: &mut GateAudit| {
            if let Some(pair) = &mut a.interaction {
                pair.left = row(pair.left);
                pair.right = row(pair.right);
                pair.left_name = format!("row_{}", pair.left);
                pair.right_name = format!("row_{}", pair.right);
                for m in pair
                    .left_bundle_members
                    .iter_mut()
                    .chain(&mut pair.right_bundle_members)
                {
                    *m = row(*m);
                }
                a.feature_id = pair.left;
                a.name = format!(
                    "({} {} {})",
                    pair.left_name,
                    pair.op.symbol(),
                    pair.right_name
                );
            } else {
                a.feature_id = row(a.feature_id);
                a.name = format!("row_{}", a.feature_id);
            }
        };
        for c in &mut self.known_concept {
            c.name = format!("row_{}", c.feature_id);
        }
        for b in &mut self.candidate_bundle {
            audit(&mut b.gate_audit);
            b.representative = b.gate_audit.feature_id;
            b.representative_name = b.gate_audit.name.clone();
            members(&mut b.members);
            members(&mut b.near_tie_neighbors);
        }
        for q in &mut self.quarantined {
            audit(&mut q.gate_audit);
            q.representative = q.gate_audit.feature_id;
            q.representative_name = q.gate_audit.name.clone();
            members(&mut q.members);
        }
    }
}

/// Complete fitted staged residual model, predictions, and structured reports.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct StagedResidFit {
    pub stage1: Stage1Model,
    #[serde(default = "default_one")]
    pub stage1_temp_scale: f64,
    pub stage2: Gbt,
    pub interactions: Vec<InteractionSpec>,
    #[serde(default)]
    pub stage2_bundles: Vec<InferenceBundle>,
    #[serde(default)]
    pub interaction_bundles: Vec<(SideMembers, SideMembers)>,
    #[serde(default)]
    pub bundle_consensus_enabled: bool,
    pub stage1_margin: Vec<f64>,
    pub final_margin: Vec<f64>,
    pub final_proba: Vec<f64>,
    pub report: DatasetAttributionReport,
    pub samples: Vec<SampleAttribution>,
}

fn default_one() -> f64 {
    1.0
}

fn is_false(v: &bool) -> bool {
    !*v
}

impl StagedResidFit {
    fn score_stage2_from_base(
        &self,
        x_residual: &BitMatrix,
        base: &[f64],
        consensus: bool,
    ) -> Vec<f64> {
        if self.stage2.trees.is_empty() {
            return base.to_vec();
        }
        if consensus
            && self.bundle_consensus_enabled
            && (!self.stage2_bundles.is_empty() || !self.interactions.is_empty())
        {
            return eval_gbt_with_consensus(
                &self.stage2,
                x_residual,
                base,
                &self.stage2_bundles,
                &self.interactions,
                &self.interaction_bundles,
            );
        }
        if self.interactions.is_empty() {
            self.stage2.margin_from(x_residual, base)
        } else {
            margin_from_with_interactions(&self.stage2, x_residual, &self.interactions, base)
        }
    }

    /// Evaluates the frozen Stage-1 + gated Stage-2 model on arbitrary concept
    /// and residual matrices (using exact/near-tie bundle consensus when enabled).
    pub fn predict_margins(&self, x_concepts: &BitMatrix, x_residual: &BitMatrix) -> Vec<f64> {
        assert_eq!(x_concepts.cols, x_residual.cols);
        let mut base = self.stage1.margin(x_concepts);
        if (self.stage1_temp_scale - 1.0).abs() > 1e-12 {
            for v in &mut base {
                *v *= self.stage1_temp_scale;
            }
        }
        self.score_stage2_from_base(x_residual, &base, true)
    }

    /// Evaluates Stage-1 + Stage-2 scoring ONLY single lowest-index representatives
    /// (legacy v1 inference behavior, exposed for LD-drift ablation).
    pub fn predict_margins_rep_only(
        &self,
        x_concepts: &BitMatrix,
        x_residual: &BitMatrix,
    ) -> Vec<f64> {
        assert_eq!(x_concepts.cols, x_residual.cols);
        let mut base = self.stage1.margin(x_concepts);
        if (self.stage1_temp_scale - 1.0).abs() > 1e-12 {
            for v in &mut base {
                *v *= self.stage1_temp_scale;
            }
        }
        self.score_stage2_from_base(x_residual, &base, false)
    }

    /// Evaluates a fixed-external Stage-1 model (with temperature damping and optional
    /// Stage-1.5 concept recalibration) + gated Stage-2 bundle-consensus residual model.
    pub fn predict_margins_from_fixed(
        &self,
        x_concepts: &BitMatrix,
        x_residual: &BitMatrix,
        fixed_stage1_margin: &[f64],
    ) -> Vec<f64> {
        assert_eq!(x_concepts.cols, x_residual.cols);
        assert_eq!(x_concepts.cols, fixed_stage1_margin.len());
        let base = self
            .stage1
            .margin_from_fixed(x_concepts, fixed_stage1_margin);
        self.score_stage2_from_base(x_residual, &base, true)
    }

    /// Per-sample maximum bundle discordance `min(f_b, 1 - f_b) in [0, 0.5]` across
    /// active multi-member Stage-2 bundles (0.0 = intact LD; near 0.5 = fractured LD).
    pub fn bundle_discordance_rates(&self, x_residual: &BitMatrix) -> Vec<f64> {
        let n = x_residual.cols;
        let mut max_disc = vec![0.0f64; n];
        for b in &self.stage2_bundles {
            let k = b.members.len();
            if k <= 1 {
                continue;
            }
            for (i, worst) in max_disc.iter_mut().enumerate() {
                let mut votes = 0usize;
                for &(m_row, comp) in &b.members {
                    if x_residual.get(m_row as usize, i) ^ comp {
                        votes += 1;
                    }
                }
                let f = votes as f64 / k as f64;
                let disc = f.min(1.0 - f);
                if disc > *worst {
                    *worst = disc;
                }
            }
        }
        max_disc
    }

    pub fn predict_proba(&self, x_concepts: &BitMatrix, x_residual: &BitMatrix) -> Vec<f64> {
        self.predict_margins(x_concepts, x_residual)
            .into_iter()
            .map(sigmoid)
            .collect()
    }

    /// Serializes the dataset report + per-sample attribution to pretty JSON.
    pub fn to_json_pretty(&self) -> Result<String> {
        #[derive(Serialize)]
        struct FullPayload<'a> {
            report: &'a DatasetAttributionReport,
            samples: &'a [SampleAttribution],
        }
        let payload = FullPayload {
            report: &self.report,
            samples: &self.samples,
        };
        Ok(serde_json::to_string_pretty(&payload)?)
    }
}

// ============================================================================
// Stage-1 Helpers: Class-Balanced Logistic Loss & L2 Logistic IRLS
// ============================================================================

fn softplus(u: f64) -> f64 {
    if u > 0.0 {
        u + (-u).exp().ln_1p()
    } else {
        u.exp().ln_1p()
    }
}

/// Class-balanced logistic loss matching `gbt::loss` on `mask` with `weight`.
pub fn weighted_logistic_loss(y: &Bits, margin: &[f64], mask: &Bits, weight: &[f64]) -> f64 {
    let mut total = 0.0;
    let mut wsum = 0.0;
    for i in mask.iter_ones() {
        let p = sigmoid(margin[i]).clamp(1e-12, 1.0 - 1e-12);
        let l = if y.contains(i) {
            -p.ln()
        } else {
            -(1.0 - p).ln()
        };
        total += l * weight[i];
        wsum += weight[i];
    }
    total / wsum.max(1e-12)
}

// ============================================================================
// Exact Student-t Tail p-Value (Pure Rust Incomplete Beta)
// ============================================================================

fn ln_gamma(z: f64) -> f64 {
    // 9-term Lanczos approximation (g = 7), accurate to ~1e-14 for z > 0.
    const P: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0;
    let mut x = P[0];
    for (i, &c) in P.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    const MAX_IT: usize = 200;
    const EPS: f64 = 3e-13;
    const FPMIN: f64 = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=MAX_IT {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

fn reg_incomplete_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let log_bt = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln();
    let use_direct = x < (a + 1.0) / (a + b + 2.0);
    if log_bt < -740.0 {
        return if use_direct { 0.0 } else { 1.0 };
    }
    let bt = log_bt.exp();
    let val = if use_direct {
        bt * betacf(a, b, x) / a
    } else {
        1.0 - bt * betacf(b, a, 1.0 - x) / b
    };
    val.clamp(0.0, 1.0)
}

/// Exact one-sided Student-t upper-tail probability `P(T_df >= abs_t)` for `abs_t >= 0, df >= 1`.
pub fn student_t_one_sided_p(abs_t: f64, df: f64) -> f64 {
    if !abs_t.is_finite() || !df.is_finite() || df < 1.0 {
        return 1.0;
    }
    if abs_t <= 0.0 {
        return 0.5;
    }
    let x = df / (df + abs_t * abs_t);
    (0.5 * reg_incomplete_beta(0.5 * df, 0.5, x)).clamp(0.0, 0.5)
}

// ============================================================================
// Stage-1 Positive Temperature Damping & Stage-2 Stabilized Logistic GBT
// ============================================================================

/// Fits a single positive damping temperature `alpha in [0.02, 1.0]` strictly on
/// `fit_mask` minimizing weighted logistic loss `L(alpha * base_margin)`.
///
/// Because `alpha > 0`, every Stage-1 binary call (`margin > 0`) and AUROC ranking
/// are preserved identically. Returns `1.0` unchanged whenever uncalibrated `alpha = 1`
/// is already optimal (or improves loss by less than `1e-4`).
pub fn fit_stage1_temperature(
    base_margin: &[f64],
    y: &Bits,
    fit_mask: &Bits,
    weight: &[f64],
) -> f64 {
    let samples: Vec<usize> = fit_mask.iter_ones().collect();
    if samples.is_empty() {
        return 1.0;
    }
    if samples.iter().any(|&i| !base_margin[i].is_finite()) {
        return 1.0;
    }
    let max_abs = samples
        .iter()
        .map(|&i| base_margin[i].abs())
        .fold(0.0f64, f64::max);
    if !max_abs.is_finite() || max_abs < 1e-9 {
        return 1.0;
    }
    let w_sum: f64 = samples.iter().map(|&i| weight[i]).sum::<f64>().max(1e-12);
    let loss_at = |a: f64| -> f64 {
        let mut s = 0.0;
        for &i in &samples {
            let eta = a * base_margin[i];
            let yi = y.contains(i) as u8 as f64;
            s += weight[i] * (softplus(eta) - yi * eta);
        }
        s / w_sum
    };
    let grad_at = |a: f64| -> f64 {
        let mut g = 0.0;
        for &i in &samples {
            let m = base_margin[i];
            let p = sigmoid(a * m);
            let yi = y.contains(i) as u8 as f64;
            g += weight[i] * (p - yi) * m;
        }
        g / w_sum
    };

    // Strict convexity in alpha: if derivative at 1.0 is <= 0, minimum on [0.02, 1.0] is 1.0.
    if grad_at(1.0) <= 0.0 {
        return 1.0;
    }
    let lo_bound = 0.02f64;
    let alpha = if grad_at(lo_bound) >= 0.0 {
        lo_bound
    } else {
        let (mut lo, mut hi) = (lo_bound, 1.0);
        for _ in 0..48 {
            let mid = 0.5 * (lo + hi);
            if grad_at(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    if loss_at(alpha) < loss_at(1.0) - 1e-4 {
        alpha
    } else {
        1.0
    }
}

struct Stage2Grad {
    g: Vec<f64>,
    h: Vec<f64>,
}

#[inline]
fn stage2_masked_sums(mask: &[u64], row: &[u64], grad: &Stage2Grad) -> (f64, f64, u32) {
    let (mut gs, mut hs, mut cnt) = (0.0, 0.0, 0u32);
    for (wi, (&m, &r)) in mask.iter().zip(row).enumerate() {
        let mut w = m & r;
        cnt += w.count_ones();
        while w != 0 {
            let i = wi * 64 + w.trailing_zeros() as usize;
            gs += grad.g[i];
            hs += grad.h[i];
            w &= w - 1;
        }
    }
    (gs, hs, cnt)
}

#[allow(clippy::too_many_arguments)]
fn grow_stage2_tree(
    x: &BitMatrix,
    fit: &Bits,
    grad: &Stage2Grad,
    candidates: &[u32],
    orig_ids: Option<&[u32]>,
    p: &GbtParams,
    min_child_samples: u32,
) -> GTree {
    let mut nodes = Vec::new();
    let mut stack = vec![(0usize, fit.clone(), 0u32)];
    nodes.push(GNode {
        feature: None,
        absent: 0,
        present: 0,
        value: 0.0,
        gain: 0.0,
    });
    let orig_of = |c: u32| orig_ids.map_or(c, |m| m[c as usize]);
    while let Some((id, mask, depth)) = stack.pop() {
        let mut gt = 0.0;
        let mut ht = 0.0;
        let mut cnt = 0u32;
        for i in mask.iter_ones() {
            gt += grad.g[i];
            ht += grad.h[i];
            cnt += 1;
        }
        nodes[id].value = -gt / (ht + p.lambda) * p.learning_rate;
        if depth >= p.max_depth
            || ht < 2.0 * p.min_child_weight
            || cnt < min_child_samples.saturating_mul(2)
        {
            continue;
        }
        let parent_score = gt * gt / (ht + p.lambda);
        let best = candidates
            .par_iter()
            .filter_map(|&f| {
                let (gl, hl, cl) = stage2_masked_sums(mask.words(), x.row(f as usize), grad);
                let (gr, hr, cr) = (gt - gl, ht - hl, cnt - cl);
                if hl < p.min_child_weight
                    || hr < p.min_child_weight
                    || cl < min_child_samples
                    || cr < min_child_samples
                {
                    return None;
                }
                let gain =
                    0.5 * (gl * gl / (hl + p.lambda) + gr * gr / (hr + p.lambda) - parent_score);
                (gain > 1e-9).then_some((gain, f))
            })
            .reduce_with(|a, b| {
                if a.0 > b.0 || (a.0 == b.0 && orig_of(a.1) < orig_of(b.1)) {
                    a
                } else {
                    b
                }
            });
        let best = if p.tie.is_float() {
            best
        } else {
            let lowest = best.map(|(_, f)| {
                if let Some(map) = orig_ids {
                    let pick_orig = map[f as usize];
                    let present = mask.and_slice(x.row(f as usize));
                    let m_words = mask.words();
                    let p_words = present.words();
                    candidates
                        .iter()
                        .copied()
                        .filter(|&g| {
                            map[g as usize] < pick_orig
                                && same_partition(m_words, x.row(g as usize), p_words)
                        })
                        .min_by_key(|&g| map[g as usize])
                        .unwrap_or(f)
                } else {
                    tie::lowest_same_partition(&mask, |g| x.row(g as usize), candidates, f)
                }
            });
            match (p.tie, best, lowest) {
                (TieRule::Exact, Some((_, f)), Some(g)) if g != f => {
                    let (gl, hl, _) = stage2_masked_sums(mask.words(), x.row(g as usize), grad);
                    let (gr, hr) = (gt - gl, ht - hl);
                    let gain = 0.5
                        * (gl * gl / (hl + p.lambda) + gr * gr / (hr + p.lambda) - parent_score);
                    Some((gain, g))
                }
                _ => best,
            }
        };
        let Some((gain, f)) = best else { continue };
        let row = x.row(f as usize);
        let absent = nodes.len();
        nodes.push(GNode {
            feature: None,
            absent: 0,
            present: 0,
            value: 0.0,
            gain: 0.0,
        });
        let present = nodes.len();
        nodes.push(GNode {
            feature: None,
            absent: 0,
            present: 0,
            value: 0.0,
            gain: 0.0,
        });
        nodes[id].feature = Some(f);
        nodes[id].absent = absent as u32;
        nodes[id].present = present as u32;
        nodes[id].gain = gain;
        stack.push((absent, mask.and_not_slice(row), depth + 1));
        stack.push((present, mask.and_slice(row), depth + 1));
    }
    GTree { nodes }
}

fn add_tree_to_margin(tree: &GTree, x: &BitMatrix, out: &mut [f64]) {
    let mut stack = vec![(0usize, Bits::ones(x.cols))];
    while let Some((id, mask)) = stack.pop() {
        let node = &tree.nodes[id];
        match node.feature {
            Some(f) => {
                let row = x.row(f as usize);
                stack.push((node.absent as usize, mask.and_not_slice(row)));
                stack.push((node.present as usize, mask.and_slice(row)));
            }
            None => {
                for i in mask.iter_ones() {
                    out[i] += node.value;
                }
            }
        }
    }
}

fn remap_gbt_features(model: &mut Gbt, row_to_orig: &[u32]) {
    for tree in &mut model.trees {
        for node in &mut tree.nodes {
            if let Some(f) = &mut node.feature {
                *f = row_to_orig[*f as usize];
            }
        }
    }
}

fn margin_from_with_interactions(
    model: &Gbt,
    x_residual: &BitMatrix,
    interactions: &[InteractionSpec],
    init_margin: &[f64],
) -> Vec<f64> {
    assert_eq!(
        init_margin.len(),
        x_residual.cols,
        "init_margin length must match sample count"
    );
    let mut out = init_margin.to_vec();
    if model.trees.is_empty() {
        return out;
    }
    let base_rows = x_residual.rows;
    let mut inter_rows: Vec<Option<Vec<u64>>> = vec![None; interactions.len()];
    for tree in &model.trees {
        for node in &tree.nodes {
            let feat = node.feature;
            if let Some(k) = feat.and_then(|f| (f as usize).checked_sub(base_rows)) {
                let spec = interactions[k];
                inter_rows[k].get_or_insert_with(|| spec.materialize_row(x_residual));
            }
        }
    }
    for tree in &model.trees {
        let mut stack = vec![(0usize, Bits::ones(x_residual.cols))];
        while let Some((id, mask)) = stack.pop() {
            let node = &tree.nodes[id];
            match node.feature {
                Some(f) => {
                    let idx = f as usize;
                    let row = if idx < base_rows {
                        x_residual.row(idx)
                    } else {
                        inter_rows[idx - base_rows].as_deref().expect("row")
                    };
                    stack.push((node.absent as usize, mask.and_not_slice(row)));
                    stack.push((node.present as usize, mask.and_slice(row)));
                }
                None => {
                    for i in mask.iter_ones() {
                        out[i] += node.value;
                    }
                }
            }
        }
    }
    out
}

/// Stabilized residual logistic GBT booster starting from `init_margin` with a
/// strictly positive working Hessian floor `hessian_floor` (convex majorizer
/// analogous to GRM's `aft_working_hessian_floor`) and explicit `min_child_samples`.
///
/// Leaves `src/learn/gbt.rs` completely unmodified while eliminating the logistic
/// Hessian veto when frozen margins saturate (`|M| >= 6`).
#[allow(clippy::too_many_arguments)]
pub fn fit_stage2_stabilized_gbt(
    x: &BitMatrix,
    y: &Bits,
    fit_mask: &Bits,
    valid: &Bits,
    features: &[u32],
    params: &GbtParams,
    init_margin: &[f64],
    hessian_floor: f64,
    min_child_samples: u32,
) -> Gbt {
    fit_stage2_stabilized_gbt_mapped(
        x,
        y,
        fit_mask,
        valid,
        features,
        None,
        params,
        init_margin,
        hessian_floor,
        min_child_samples,
    )
}

#[allow(clippy::too_many_arguments)]
fn fit_stage2_stabilized_gbt_mapped(
    x: &BitMatrix,
    y: &Bits,
    fit_mask: &Bits,
    valid: &Bits,
    features: &[u32],
    orig_ids: Option<&[u32]>,
    params: &GbtParams,
    init_margin: &[f64],
    hessian_floor: f64,
    min_child_samples: u32,
) -> Gbt {
    assert_eq!(init_margin.len(), x.cols);
    let h_floor = hessian_floor.clamp(1e-6, 0.25);
    if features.is_empty() {
        return Gbt {
            base: 0.0,
            trees: Vec::new(),
            logistic: true,
        };
    }
    let obj = Objective::Logistic { y };
    let weight = gbt::sample_weights(&obj, fit_mask);
    let mut f = init_margin.to_vec();
    let mut trees = Vec::new();
    let mut best_loss = weighted_logistic_loss(y, &f, valid, &weight);
    let mut best_len = 0usize;
    let mut since_best = 0usize;

    let mut rng = ChaCha8Rng::seed_from_u64(params.seed);
    let per_tree = ((features.len() as f64 * params.colsample).ceil() as usize).max(1);
    let n = x.cols;
    let mut g = vec![0.0; n];
    let mut h = vec![0.0; n];

    for _ in 0..params.rounds {
        for i in 0..n {
            let p = sigmoid(f[i]);
            let yi = y.contains(i) as u8 as f64;
            g[i] = weight[i] * (p - yi);
            h[i] = weight[i] * (p * (1.0 - p)).max(h_floor);
        }
        let grad = Stage2Grad {
            g: g.clone(),
            h: h.clone(),
        };
        let candidates: Vec<u32> = sample_indices(features.len(), per_tree, &mut rng)
            .into_iter()
            .map(|i| features[i as usize])
            .collect();
        let tree = grow_stage2_tree(
            x,
            fit_mask,
            &grad,
            &candidates,
            orig_ids,
            params,
            min_child_samples,
        );
        if tree.nodes[0].feature.is_none() {
            since_best += 1;
            if since_best >= params.patience {
                break;
            }
            continue;
        }
        add_tree_to_margin(&tree, x, &mut f);
        trees.push(tree);
        let l = weighted_logistic_loss(y, &f, valid, &weight);
        if l < best_loss - 1e-9 {
            best_loss = l;
            best_len = trees.len();
            since_best = 0;
        } else {
            since_best += 1;
            if since_best >= params.patience {
                break;
            }
        }
    }
    trees.truncate(best_len);
    Gbt {
        base: 0.0,
        trees,
        logistic: true,
    }
}

// ============================================================================
// Stage-3 Bundle-Consensus Tree Evaluation (LD-Drift Resilience)
// ============================================================================

fn member_majority_prob(
    x: &BitMatrix,
    members: &[(u32, bool)],
    fallback_row: u32,
    sample: usize,
) -> f64 {
    if members.len() <= 1 {
        let (row_id, comp) = members.first().copied().unwrap_or((fallback_row, false));
        return if x.get(row_id as usize, sample) ^ comp {
            1.0
        } else {
            0.0
        };
    }
    let mut votes = 0usize;
    for &(row_id, comp) in members {
        if x.get(row_id as usize, sample) ^ comp {
            votes += 1;
        }
    }
    let k = members.len();
    match (votes * 2).cmp(&k) {
        std::cmp::Ordering::Greater => 1.0,
        std::cmp::Ordering::Less => 0.0,
        std::cmp::Ordering::Equal => 0.5,
    }
}

fn eval_tree_node_consensus(
    tree: &GTree,
    node_id: usize,
    sample: usize,
    probs: &FxHashMap<u32, Vec<f64>>,
) -> f64 {
    let node = &tree.nodes[node_id];
    match node.feature {
        None => node.value,
        Some(f) => {
            let p = probs[&f][sample];
            if p >= 1.0 - 1e-12 {
                eval_tree_node_consensus(tree, node.present as usize, sample, probs)
            } else if p <= 1e-12 {
                eval_tree_node_consensus(tree, node.absent as usize, sample, probs)
            } else {
                p * eval_tree_node_consensus(tree, node.present as usize, sample, probs)
                    + (1.0 - p)
                        * eval_tree_node_consensus(tree, node.absent as usize, sample, probs)
            }
        }
    }
}

fn eval_gbt_with_consensus(
    gbt_model: &Gbt,
    x_residual: &BitMatrix,
    init_margin: &[f64],
    stage2_bundles: &[InferenceBundle],
    interactions: &[InteractionSpec],
    interaction_bundles: &[(SideMembers, SideMembers)],
) -> Vec<f64> {
    let n = x_residual.cols;
    assert_eq!(init_margin.len(), n);
    let mut out = init_margin.to_vec();
    if gbt_model.trees.is_empty() {
        return out;
    }

    let bundle_map: FxHashMap<u32, &[(u32, bool)]> = stage2_bundles
        .iter()
        .map(|b| (b.split_feature_id, b.members.as_slice()))
        .collect();
    let mut used_fids: FxHashSet<u32> = FxHashSet::default();
    for t in &gbt_model.trees {
        for node in &t.nodes {
            if let Some(f) = node.feature {
                used_fids.insert(f);
            }
        }
    }

    let base_rows = x_residual.rows as u32;
    let mut probs: FxHashMap<u32, Vec<f64>> = FxHashMap::default();
    for fid in used_fids {
        let mut v = vec![0.0; n];
        if fid < base_rows {
            if let Some(members) = bundle_map.get(&fid) {
                for (i, p) in v.iter_mut().enumerate() {
                    *p = member_majority_prob(x_residual, members, fid, i);
                }
            } else {
                for (i, p) in v.iter_mut().enumerate() {
                    *p = if x_residual.get(fid as usize, i) {
                        1.0
                    } else {
                        0.0
                    };
                }
            }
        } else {
            let idx = (fid - base_rows) as usize;
            let spec = interactions[idx];
            let (lm, rm) = interaction_bundles
                .get(idx)
                .map(|(a, b)| (a.as_slice(), b.as_slice()))
                .unwrap_or((&[], &[]));
            for (i, p) in v.iter_mut().enumerate() {
                let pl = member_majority_prob(x_residual, lm, spec.left, i);
                let pr = member_majority_prob(x_residual, rm, spec.right, i);
                *p = match spec.op {
                    PairOp::Xor => pl * (1.0 - pr) + (1.0 - pl) * pr,
                    PairOp::And => pl * pr,
                    PairOp::AndNot => pl * (1.0 - pr),
                    PairOp::NotAnd => (1.0 - pl) * pr,
                };
            }
        }
        probs.insert(fid, v);
    }

    for t in &gbt_model.trees {
        for (i, margin) in out.iter_mut().enumerate() {
            *margin += eval_tree_node_consensus(t, 0, i, &probs);
        }
    }
    out
}

/// Evaluates the configured non-regression guardrail on grouped validation metrics.
#[allow(clippy::too_many_arguments)]
fn evaluate_guardrail(
    stage1_active: bool,
    stage1_val_loss: f64,
    stage2_val_loss: f64,
    val_s1_metrics: &BinaryMetrics,
    val_s2_metrics: &BinaryMetrics,
    raw_trees: usize,
    cfg: &StagedResidConfig,
) -> (GuardrailAudit, bool) {
    let val_loss_gain = stage1_val_loss - stage2_val_loss;
    let rollback_reason: Option<String> = if raw_trees == 0 {
        None
    } else if !stage2_val_loss.is_finite() || val_loss_gain < cfg.min_val_loss_gain {
        Some(format!(
            "insufficient validation log-loss gain ({val_loss_gain:.6} < {:.6})",
            cfg.min_val_loss_gain
        ))
    } else if let (Some(a1), Some(a2)) = (val_s1_metrics.auroc, val_s2_metrics.auroc)
        && a2 < a1 - cfg.max_auroc_drop - 1e-12
    {
        Some(format!("validation AUROC regressed ({a1:.4} -> {a2:.4})"))
    } else {
        match cfg.guardrail_policy {
            GuardrailPolicy::ZeroRecallRegression => {
                if stage1_active
                    && val_s2_metrics.sensitivity
                        < val_s1_metrics.sensitivity - cfg.max_recall_drop - 1e-12
                {
                    Some(format!(
                        "validation recall regressed ({:.4} -> {:.4}, allowed drop {:.4})",
                        val_s1_metrics.sensitivity, val_s2_metrics.sensitivity, cfg.max_recall_drop
                    ))
                } else if val_s2_metrics.balanced_accuracy
                    < val_s1_metrics.balanced_accuracy - cfg.max_bacc_drop - 1e-12
                {
                    Some(format!(
                        "validation balanced accuracy regressed ({:.4} -> {:.4})",
                        val_s1_metrics.balanced_accuracy, val_s2_metrics.balanced_accuracy
                    ))
                } else {
                    None
                }
            }
            GuardrailPolicy::BalancedUtility {
                max_recall_drop,
                min_spec_to_recall_ratio,
                min_bacc_gain,
            } => {
                let recall_drop =
                    (val_s1_metrics.sensitivity - val_s2_metrics.sensitivity).max(0.0);
                let spec_gain = val_s2_metrics.specificity - val_s1_metrics.specificity;
                let bacc_gain = val_s2_metrics.balanced_accuracy - val_s1_metrics.balanced_accuracy;
                if stage1_active && recall_drop > 1e-12 {
                    if recall_drop > max_recall_drop + 1e-12 {
                        Some(format!(
                            "validation recall drop exceeded balanced budget ({recall_drop:.4} > {max_recall_drop:.4})"
                        ))
                    } else if spec_gain < min_spec_to_recall_ratio * recall_drop - 1e-12 {
                        Some(format!(
                            "specificity gain ({spec_gain:.4}) did not cover {:.1}x recall drop ({recall_drop:.4})",
                            min_spec_to_recall_ratio
                        ))
                    } else if bacc_gain < min_bacc_gain - 1e-12 {
                        Some(format!(
                            "net validation BA gain ({bacc_gain:.4}) below balanced threshold ({min_bacc_gain:.4})"
                        ))
                    } else {
                        None
                    }
                } else if val_s2_metrics.balanced_accuracy
                    < val_s1_metrics.balanced_accuracy - cfg.max_bacc_drop - 1e-12
                {
                    Some(format!(
                        "validation balanced accuracy regressed ({:.4} -> {:.4})",
                        val_s1_metrics.balanced_accuracy, val_s2_metrics.balanced_accuracy
                    ))
                } else {
                    None
                }
            }
        }
    };
    let accepted = raw_trees > 0 && rollback_reason.is_none();
    let audit = GuardrailAudit {
        policy: cfg.guardrail_policy.name(),
        stage1_val_loss,
        stage2_val_loss,
        val_loss_gain,
        stage1_val_recall: val_s1_metrics.sensitivity,
        stage2_val_recall: val_s2_metrics.sensitivity,
        stage1_val_spec: val_s1_metrics.specificity,
        stage2_val_spec: val_s2_metrics.specificity,
        stage1_val_bacc: val_s1_metrics.balanced_accuracy,
        stage2_val_bacc: val_s2_metrics.balanced_accuracy,
        stage1_val_auroc: val_s1_metrics.auroc,
        stage2_val_auroc: val_s2_metrics.auroc,
        stage2_raw_trees: raw_trees,
        accepted,
        rollback_reason,
    };
    (audit, accepted)
}

/// Solves a small symmetric positive-definite system `A x = b` via Cholesky.
fn cholesky_solve(a: &[f64], b: &[f64], d: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; d * d];
    for i in 0..d {
        for j in 0..=i {
            let mut sum = a[i * d + j];
            for k in 0..j {
                sum -= l[i * d + k] * l[j * d + k];
            }
            if i == j {
                if !sum.is_finite() || sum <= 1e-14 {
                    return None;
                }
                l[i * d + j] = sum.sqrt();
            } else {
                l[i * d + j] = sum / l[j * d + j];
            }
        }
    }
    let mut y = vec![0.0; d];
    for i in 0..d {
        let mut sum = b[i];
        for k in 0..i {
            sum -= l[i * d + k] * y[k];
        }
        y[i] = sum / l[i * d + i];
    }
    let mut x = vec![0.0; d];
    for i in (0..d).rev() {
        let mut sum = y[i];
        for k in (i + 1)..d {
            sum -= l[k * d + i] * x[k];
        }
        x[i] = sum / l[i * d + i];
    }
    Some(x)
}

fn fit_l2_logistic_single(
    x: &BitMatrix,
    y: &Bits,
    fit_mask: &Bits,
    features: &[u32],
    weight: &[f64],
    lambda: f64,
) -> L2LogisticModel {
    let samples: Vec<usize> = fit_mask.iter_ones().collect();
    let n = samples.len();
    let p = features.len();
    if n == 0 || p == 0 {
        return L2LogisticModel {
            intercept: 0.0,
            weights: Vec::new(),
            lambda,
        };
    }
    let d = p + 1;
    let w_sum: f64 = samples.iter().map(|&i| weight[i]).sum::<f64>().max(1e-12);

    // Precompute sample-indexed sparse active columns (only fitting samples).
    let mut active_rows: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (col_j, &f) in features.iter().enumerate() {
        let row = x.row(f as usize);
        for (si, &i) in samples.iter().enumerate() {
            if bits::get(row, i) {
                active_rows[si].push(col_j);
            }
        }
    }

    let mut beta = vec![0.0; d];
    let objective = |b: &[f64]| -> f64 {
        let mut loss = 0.0;
        for (si, &i) in samples.iter().enumerate() {
            let mut eta = b[0];
            for &j in &active_rows[si] {
                eta += b[1 + j];
            }
            let yi = y.contains(i) as u8 as f64;
            loss += weight[i] * (softplus(eta) - yi * eta);
        }
        loss /= w_sum;
        let reg: f64 = b[1..].iter().map(|v| v * v).sum();
        loss + 0.5 * lambda * reg
    };

    let mut cur_obj = objective(&beta);
    for _iter in 0..40 {
        let mut grad = vec![0.0; d];
        let mut hess = vec![0.0; d * d];
        for (si, &i) in samples.iter().enumerate() {
            let mut eta = beta[0];
            for &j in &active_rows[si] {
                eta += beta[1 + j];
            }
            let prob = sigmoid(eta);
            let yi = y.contains(i) as u8 as f64;
            let wi = weight[i] / w_sum;
            let g_i = wi * (prob - yi);
            let h_i = wi * (prob * (1.0 - prob)).max(1e-6);

            grad[0] += g_i;
            hess[0] += h_i;
            let cols = &active_rows[si];
            for (idx_a, &ja) in cols.iter().enumerate() {
                let ra = 1 + ja;
                grad[ra] += g_i;
                hess[ra * d] += h_i;
                hess[ra] += h_i;
                for &jb in &cols[idx_a..] {
                    let rb = 1 + jb;
                    hess[ra * d + rb] += h_i;
                    if ra != rb {
                        hess[rb * d + ra] += h_i;
                    }
                }
            }
        }
        hess[0] += 1e-8;
        for j in 1..d {
            grad[j] += lambda * beta[j];
            hess[j * d + j] += lambda + 1e-8;
        }
        let max_g = grad.iter().map(|g| g.abs()).fold(0.0f64, f64::max);
        if max_g < 1e-7 {
            break;
        }
        let neg_grad: Vec<f64> = grad.iter().map(|g| -g).collect();
        let Some(step) = cholesky_solve(&hess, &neg_grad, d) else {
            break;
        };
        let mut alpha = 1.0;
        let mut accepted = false;
        let mut trial = vec![0.0; d];
        for _ in 0..20 {
            for k in 0..d {
                trial[k] = beta[k] + alpha * step[k];
            }
            let next_obj = objective(&trial);
            if next_obj.is_finite() && next_obj <= cur_obj + 1e-12 {
                beta = trial;
                cur_obj = next_obj;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    let weights: Vec<(u32, f64)> = features
        .iter()
        .enumerate()
        .filter_map(|(j, &f)| {
            let w = beta[1 + j];
            (w.is_finite() && w.abs() > 1e-7).then_some((f, w))
        })
        .collect();
    L2LogisticModel {
        intercept: if beta[0].is_finite() { beta[0] } else { 0.0 },
        weights,
        lambda,
    }
}

fn fit_stage1_l2(
    x_concepts: &BitMatrix,
    y: &Bits,
    fit_mask: &Bits,
    val_mask: &Bits,
    concept_feats: &[u32],
    weight: &[f64],
    cfg: &StagedResidConfig,
) -> (L2LogisticModel, f64) {
    let null_margin = vec![0.0; x_concepts.cols];
    let null_loss = weighted_logistic_loss(y, &null_margin, val_mask, weight);
    if concept_feats.is_empty() {
        return (
            L2LogisticModel {
                intercept: 0.0,
                weights: Vec::new(),
                lambda: 1.0,
            },
            null_loss,
        );
    }
    // Cap dense Cholesky solve cleanly if a huge concept bank is passed.
    let active_feats: Vec<u32> = if concept_feats.len() > 256 {
        let ranked = super::screen(x_concepts, y, fit_mask, 256);
        let allowed: FxHashSet<u32> = concept_feats.iter().copied().collect();
        ranked.into_iter().filter(|f| allowed.contains(f)).collect()
    } else {
        concept_feats.to_vec()
    };

    let mut best_model = L2LogisticModel {
        intercept: 0.0,
        weights: Vec::new(),
        lambda: 1.0,
    };
    let mut best_loss = null_loss;
    for &lam in &cfg.stage1_l2_grid {
        if !lam.is_finite() || lam <= 0.0 {
            continue;
        }
        let m = fit_l2_logistic_single(x_concepts, y, fit_mask, &active_feats, weight, lam);
        if m.is_null() {
            continue;
        }
        let margins = m.margin(x_concepts);
        let l = weighted_logistic_loss(y, &margins, val_mask, weight);
        if l.is_finite() && l < best_loss - 1e-9 {
            best_loss = l;
            best_model = m;
        }
    }
    (best_model, best_loss)
}

fn fit_stage1(
    x_concepts: &BitMatrix,
    y: &Bits,
    fit_mask: &Bits,
    val_mask: &Bits,
    weight: &[f64],
    cfg: &StagedResidConfig,
) -> (Stage1Model, Vec<f64>, f64) {
    let n_fit = fit_mask.count();
    let concept_floor = 1u32.min(n_fit / 2);
    let concept_feats: Vec<u32> = (0..x_concepts.rows as u32)
        .filter(|&f| {
            let c = bits::and_count(x_concepts.row(f as usize), fit_mask.words());
            c >= concept_floor && c <= n_fit.saturating_sub(concept_floor) && c > 0 && c < n_fit
        })
        .collect();

    let fit_gbt_stage1 = || -> (Gbt, Vec<f64>, f64) {
        if concept_feats.is_empty() {
            let m = Gbt {
                base: 0.0,
                trees: Vec::new(),
                logistic: true,
            };
            let margin = vec![0.0; x_concepts.cols];
            let l = weighted_logistic_loss(y, &margin, val_mask, weight);
            return (m, margin, l);
        }
        let params = GbtParams {
            seed: cfg.seed.wrapping_add(101),
            ..cfg.stage1_gbt
        };
        let m = gbt::fit(
            x_concepts,
            &Objective::Logistic { y },
            fit_mask,
            val_mask,
            &concept_feats,
            &params,
        );
        let margin = m.margin(x_concepts);
        let l = weighted_logistic_loss(y, &margin, val_mask, weight);
        (m, margin, l)
    };

    let prior_margin = vec![0.0; x_concepts.cols];
    let prior_loss = weighted_logistic_loss(y, &prior_margin, val_mask, weight);

    let (model, margin, val_loss) = match cfg.stage1_kind {
        Stage1ModelKind::Gbt => {
            let (m, margin, l) = fit_gbt_stage1();
            (Stage1Model::Gbt(m), margin, l)
        }
        Stage1ModelKind::L2Logistic => {
            let (m, l) = fit_stage1_l2(
                x_concepts,
                y,
                fit_mask,
                val_mask,
                &concept_feats,
                weight,
                cfg,
            );
            let margin = m.margin(x_concepts);
            (Stage1Model::L2Logistic(m), margin, l)
        }
        Stage1ModelKind::Auto => {
            let (gm, g_margin, g_loss) = fit_gbt_stage1();
            let (lm, l_loss) = fit_stage1_l2(
                x_concepts,
                y,
                fit_mask,
                val_mask,
                &concept_feats,
                weight,
                cfg,
            );
            if l_loss < g_loss - 1e-6 && !lm.is_null() {
                let l_margin = lm.margin(x_concepts);
                (Stage1Model::L2Logistic(lm), l_margin, l_loss)
            } else {
                (Stage1Model::Gbt(gm), g_margin, g_loss)
            }
        }
    };

    // Guard against Stage-1 overfitting random/null concepts: scale the required
    // grouped validation log-loss reduction proportionally to the unweighted null
    // prevalence entropy `base_loss = H(p)`. At 50% prevalence `base_loss == ln(2)`
    // so `min_gain == cfg.min_stage1_val_loss_gain` (0.015 by default), while on
    // rare-prevalence cohorts (1-2% resistant) it scales down proportionally to
    // the available entropy instead of collapsing Stage 1 to zero complexity.
    let val_n = val_mask.count();
    let val_pos = val_mask.and(y).count();
    let base_loss = {
        let (pos, total) = if val_n > 0 && val_pos > 0 && val_pos < val_n {
            (val_pos as f64, val_n as f64)
        } else {
            let fit_pos = fit_mask.and(y).count();
            (fit_pos as f64, n_fit as f64)
        };
        if total > 0.0 && pos > 0.0 && pos < total {
            let p = pos / total;
            -(p * p.ln() + (1.0 - p) * (1.0 - p).ln())
        } else {
            0.0
        }
    };
    let min_gain = if cfg.min_stage1_val_loss_gain <= 0.0 {
        0.0
    } else if !cfg.min_stage1_val_loss_gain.is_finite() {
        cfg.min_stage1_val_loss_gain
    } else {
        let floor = 1e-4_f64.min(cfg.min_stage1_val_loss_gain);
        (cfg.min_stage1_val_loss_gain * base_loss / std::f64::consts::LN_2)
            .clamp(floor, cfg.min_stage1_val_loss_gain)
    };

    if !val_loss.is_finite() || (prior_loss - val_loss) < min_gain {
        let null_model = match model {
            Stage1Model::Gbt(_) => Stage1Model::Gbt(Gbt {
                base: 0.0,
                trees: Vec::new(),
                logistic: true,
            }),
            Stage1Model::L2Logistic(m) => Stage1Model::L2Logistic(L2LogisticModel {
                intercept: 0.0,
                weights: Vec::new(),
                lambda: m.lambda,
            }),
            Stage1Model::FixedExternal { .. } => unreachable!(),
        };
        (null_model, prior_margin, prior_loss)
    } else {
        (model, margin, val_loss)
    }
}

// ============================================================================
// Exact Tail for Rare Columns
// ============================================================================

/// The hypergeometric distribution of how many of `m` rows drawn without
/// replacement from `n` are among `k` marked ones, as `(lowest count,
/// probability of each count from it up)`. It is built from the ratio of
/// neighbouring terms, so it needs no factorial.
fn hypergeometric_pmf(n: usize, k: usize, m: usize) -> (usize, Vec<f64>) {
    let lo = (m + k).saturating_sub(n);
    let hi = m.min(k);
    let mut ln = Vec::with_capacity(hi - lo + 1);
    let mut cur = 0.0f64;
    ln.push(cur);
    for j in lo..hi {
        let num = ((k - j) as f64) * ((m - j) as f64);
        let den = ((j + 1) as f64) * ((n + j + 1 - k - m) as f64);
        cur += (num / den).ln();
        ln.push(cur);
    }
    let top = ln.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut pmf: Vec<f64> = ln.iter().map(|&v| (v - top).exp()).collect();
    let total: f64 = pmf.iter().sum();
    for v in &mut pmf {
        *v /= total;
    }
    (lo, pmf)
}

/// The one-sided level a z floor stands for, `exp(-z^2 / 2)`: the
/// family-wise floor `sqrt(2 ln(2M / alpha))` is that bound solved for z, so
/// at it the level is `alpha / (2M)`. An exact test held to it over `M`
/// columns and two directions keeps the family-wise rate at or under `alpha`.
fn floor_level(z: f64) -> f64 {
    (-0.5 * z * z).exp()
}

// ============================================================================
// Stage-2 Context: Within-Cluster Conditioning, Collider Check & Study Gate
// ============================================================================

struct StratumInfo {
    samples: Vec<usize>,
    sum_e: f64,
    sum_u2: f64,
}

struct StudyInfo {
    /// Strata inside this study (either `(study, cluster)` when multi-sample
    /// clusters exist in this study, else one stratum holding the whole study).
    strata: Vec<StratumInfo>,
    samples: Vec<usize>,
}

struct StudyScore {
    n: usize,
    carriers: usize,
    s: f64,
    v: f64,
    informative: bool,
}

struct ResidualGateContext {
    y: Bits,
    weight: Vec<f64>,
    fit_mask: Bits,
    fit_samples: Vec<usize>,
    /// Class-balanced signed residual `e_i = w_i * (y_i - sigmoid(base_margin_i))`
    /// (`> 0` for unexplained resistant, `< 0` for over-predicted susceptible).
    resid_e: Vec<f64>,
    /// Exact logistic gradient `g_i = -e_i` and stabilized working Hessian `h_i`.
    grad_g: Vec<f64>,
    hess_h: Vec<f64>,
    gt_fit: f64,
    ht_fit: f64,
    global_mean_e: f64,
    global_sum_u2: f64,
    /// Multi-sample clusters inside `fit_mask` (`n_c >= 2`).
    clusters: Vec<StratumInfo>,
    has_multi_sample_clusters: bool,
    /// Per-study structure inside `fit_mask`.
    studies: Vec<StudyInfo>,
    /// Stage-1 `base_margin` statistics conditioned on `y = 1` and `y = 0` inside `fit_mask`.
    y1_samples: Vec<usize>,
    y1_base_mean: f64,
    y1_base_sd: f64,
    y1_base_ss: f64,
    y0_samples: Vec<usize>,
    y0_base_mean: f64,
    y0_base_sd: f64,
    y0_base_ss: f64,
    stage1_fit_sep: f64,
    stage1_active: bool,
    base_margin: Vec<f64>,
}

impl ResidualGateContext {
    #[allow(clippy::too_many_arguments)]
    fn new(
        y: &Bits,
        fit_mask: &Bits,
        clusters: &[u32],
        studies: &[u32],
        base_margin: &[f64],
        weight: &[f64],
        stage1_active: bool,
        hessian_floor: f64,
    ) -> Self {
        let n = y.len();
        let h_floor = hessian_floor.clamp(1e-6, 0.25);
        let fit_samples: Vec<usize> = fit_mask.iter_ones().collect();
        let mut resid_e = vec![0.0; n];
        let mut grad_g = vec![0.0; n];
        let mut hess_h = vec![0.0; n];
        let (mut gt_fit, mut ht_fit) = (0.0, 0.0);
        for &i in &fit_samples {
            let p = sigmoid(base_margin[i]);
            let yi = y.contains(i) as u8 as f64;
            let gi = weight[i] * (p - yi);
            let hi = weight[i] * (p * (1.0 - p)).max(h_floor);
            resid_e[i] = -gi;
            grad_g[i] = gi;
            hess_h[i] = hi;
            gt_fit += gi;
            ht_fit += hi;
        }
        let n_fit = fit_samples.len().max(1) as f64;
        let global_mean_e: f64 = fit_samples.iter().map(|&i| resid_e[i]).sum::<f64>() / n_fit;
        let global_sum_u2: f64 = fit_samples
            .iter()
            .map(|&i| {
                let u = resid_e[i] - global_mean_e;
                u * u
            })
            .sum();

        let make_stratum = |members: Vec<usize>| -> StratumInfo {
            let m_len = members.len() as f64;
            let sum_e: f64 = members.iter().map(|&i| resid_e[i]).sum();
            let mean = sum_e / m_len.max(1.0);
            let sum_u2: f64 = members
                .iter()
                .map(|&i| {
                    let u = resid_e[i] - mean;
                    u * u
                })
                .sum();
            StratumInfo {
                samples: members,
                sum_e,
                sum_u2,
            }
        };

        // Group fit samples by cluster.
        let mut by_cluster: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for &i in &fit_samples {
            by_cluster.entry(clusters[i]).or_default().push(i);
        }
        let cluster_strata: Vec<StratumInfo> = by_cluster
            .into_values()
            .filter(|v| v.len() >= 2)
            .map(&make_stratum)
            .collect();
        let has_multi_sample_clusters = !cluster_strata.is_empty();

        // Group fit samples by study, and inside each study by `(study, cluster)`.
        let mut by_study: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for &i in &fit_samples {
            by_study.entry(studies[i]).or_default().push(i);
        }
        let study_infos: Vec<StudyInfo> = by_study
            .into_values()
            .filter(|v| v.len() >= 2)
            .map(|s_samples| {
                let mut sub_clusters: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
                for &i in &s_samples {
                    sub_clusters.entry(clusters[i]).or_default().push(i);
                }
                let multi: Vec<StratumInfo> = sub_clusters
                    .into_values()
                    .filter(|v| v.len() >= 2)
                    .map(&make_stratum)
                    .collect();
                let strata = if multi.iter().any(|st| st.sum_u2 > 1e-12) {
                    multi
                } else {
                    vec![make_stratum(s_samples.clone())]
                };
                StudyInfo {
                    strata,
                    samples: s_samples,
                }
            })
            .collect();

        // Conditioned Stage-1 base_margin distributions on `y = 1` and `y = 0` inside `fit_mask`.
        let class_stats = |target: bool| -> (Vec<usize>, f64, f64, f64) {
            let idx: Vec<usize> = fit_samples
                .iter()
                .copied()
                .filter(|&i| y.contains(i) == target)
                .collect();
            if idx.len() < 3 {
                return (idx, 0.0, 0.0, 0.0);
            }
            let mean = idx.iter().map(|&i| base_margin[i]).sum::<f64>() / idx.len() as f64;
            let ss: f64 = idx
                .iter()
                .map(|&i| {
                    let d = base_margin[i] - mean;
                    d * d
                })
                .sum();
            let sd = (ss / idx.len() as f64).sqrt();
            (idx, mean, sd, ss)
        };
        let (y1_samples, y1_base_mean, y1_base_sd, y1_base_ss) = class_stats(true);
        let (y0_samples, y0_base_mean, y0_base_sd, y0_base_ss) = class_stats(false);

        ResidualGateContext {
            y: y.clone(),
            weight: weight.to_vec(),
            fit_mask: fit_mask.clone(),
            fit_samples,
            resid_e,
            grad_g,
            hess_h,
            gt_fit,
            ht_fit,
            global_mean_e,
            global_sum_u2,
            clusters: cluster_strata,
            has_multi_sample_clusters,
            studies: study_infos,
            y1_samples,
            y1_base_mean,
            y1_base_sd,
            y1_base_ss,
            y0_samples,
            y0_base_mean,
            y0_base_sd,
            y0_base_ss,
            stage1_fit_sep: (y1_base_mean - y0_base_mean).abs(),
            stage1_active,
            base_margin: base_margin.to_vec(),
        }
    }

    /// Exact finite-sample permutation-variance score `(S, V)` for `row` against
    /// an arbitrary residual vector `custom_e` in one sample stratum.
    #[inline]
    fn stratum_score_custom(
        row: &[u64],
        samples: &[usize],
        custom_e: &[f64],
    ) -> Option<(f64, f64)> {
        let n = samples.len();
        if n < 2 {
            return None;
        }
        let mut m = 0usize;
        let mut sum_e = 0.0;
        let mut sum_present = 0.0;
        for &i in samples {
            let ei = custom_e[i];
            sum_e += ei;
            if bits::get(row, i) {
                m += 1;
                sum_present += ei;
            }
        }
        if m == 0 || m == n {
            return None;
        }
        let nf = n as f64;
        let mean = sum_e / nf;
        let mut sum_u2 = 0.0;
        for &i in samples {
            let u = custom_e[i] - mean;
            sum_u2 += u * u;
        }
        if sum_u2 <= 1e-12 {
            return None;
        }
        let mf = m as f64;
        let s = sum_present - mf * mean;
        let v = (mf * (nf - mf)) / (nf * (nf - 1.0)) * sum_u2;
        if v > 1e-15 { Some((s, v)) } else { None }
    }

    /// Evaluates within-cluster z, concordant studies, and LOSO min-z of `row`
    /// against an arbitrary residual vector `custom_e` (used for post-additive
    /// interaction non-additivity verification).
    fn stratified_and_loso_on_custom(
        &self,
        row: &[u64],
        custom_e: &[f64],
        cfg: &StagedResidConfig,
    ) -> (f64, usize, f64) {
        let cluster_z = if self.has_multi_sample_clusters {
            let mut s_tot = 0.0;
            let mut v_tot = 0.0;
            for st in &self.clusters {
                if let Some((s, v)) = Self::stratum_score_custom(row, &st.samples, custom_e) {
                    s_tot += s;
                    v_tot += v;
                }
            }
            if v_tot > 1e-15 {
                s_tot / v_tot.sqrt()
            } else {
                0.0
            }
        } else if cfg.min_informative_clusters == 0 {
            Self::stratum_score_custom(row, &self.fit_samples, custom_e)
                .map(|(s, v)| s / v.sqrt())
                .unwrap_or(0.0)
        } else {
            0.0
        };
        let sign = if cluster_z >= 0.0 { 1.0 } else { -1.0 };

        let mut per_study_sv = Vec::new();
        for st in &self.studies {
            let mut s_study = 0.0;
            let mut v_study = 0.0;
            for sub in &st.strata {
                if let Some((s, v)) = Self::stratum_score_custom(row, &sub.samples, custom_e) {
                    s_study += s;
                    v_study += v;
                }
            }
            if v_study > 1e-15 {
                per_study_sv.push((s_study, v_study, s_study / v_study.sqrt()));
            }
        }
        let conc_studies = per_study_sv
            .iter()
            .filter(|&&(_, _, z_s)| z_s * sign >= cfg.min_study_z)
            .count();
        let loso_min_z = if per_study_sv.len() >= 2 {
            let total_s: f64 = per_study_sv.iter().map(|&(s, _, _)| s).sum();
            let total_v: f64 = per_study_sv.iter().map(|&(_, v, _)| v).sum();
            let mut worst = f64::INFINITY;
            for &(s_k, v_k, _) in &per_study_sv {
                let rem_v = total_v - v_k;
                let z_rem = if rem_v > 1e-15 {
                    ((total_s - s_k) * sign) / rem_v.sqrt()
                } else {
                    0.0
                };
                if z_rem < worst {
                    worst = z_rem;
                }
            }
            if worst.is_finite() { worst } else { 0.0 }
        } else {
            0.0
        };
        (cluster_z, conc_studies, loso_min_z)
    }

    /// Exact finite-sample permutation-variance score `(S, V)` for `row` in one stratum.
    #[inline]
    fn stratum_score(&self, row: &[u64], st: &StratumInfo) -> Option<(f64, f64)> {
        let n = st.samples.len();
        if n < 2 || st.sum_u2 <= 1e-12 {
            return None;
        }
        let mut m = 0usize;
        let mut sum_present = 0.0;
        for &i in &st.samples {
            if bits::get(row, i) {
                m += 1;
                sum_present += self.resid_e[i];
            }
        }
        if m == 0 || m == n {
            return None;
        }
        let nf = n as f64;
        let mf = m as f64;
        let s = sum_present - mf * (st.sum_e / nf);
        let v = (mf * (nf - mf)) / (nf * (nf - 1.0)) * st.sum_u2;
        if v > 1e-15 { Some((s, v)) } else { None }
    }

    /// The exact tail a rare column is held to. A fit row is marked when
    /// stage 1 calls it wrong in the column's direction: resistant with a
    /// stage-1 margin at or under 0 for a column that raises resistance
    /// (`raises`), susceptible with a margin at or over 0 for one that
    /// lowers it. With a null stage 1 every margin is 0, so the marked rows
    /// are one whole class.
    ///
    /// Returns the probability that the column's carriers hold at least as
    /// many marked rows as they do when the carriers are placed at random
    /// inside each stratum, the strata being those of the z it backs
    /// (`within_cluster_z_only`). Each stratum's count is hypergeometric and
    /// the strata are independent, so the sum's distribution is their
    /// convolution: no normal approximation and no sampling. The marks read
    /// the labels and stage 1 only, never the column, so the probability is
    /// exact for a column that is exchangeable inside each lineage. A column
    /// with no stratum that can tell gets 1.
    ///
    /// To preserve exact bit-complement invariance (`(row, raises)` vs
    /// `(!row, !raises)`), the strictly minor allele orientation is tested
    /// when `support_fit != neg_support`; on an exact 50/50 split
    /// (`support_fit == neg_support`), both orientations are evaluated and the
    /// minimum tail is returned.
    fn exact_stratified_tail(&self, row: &[u64], raises: bool) -> f64 {
        use std::cmp::Ordering;
        let support_fit = bits::and_count(row, self.fit_mask.words());
        let neg_support = (self.fit_samples.len() as u32).saturating_sub(support_fit);
        match support_fit.cmp(&neg_support) {
            Ordering::Less => self.exact_stratified_tail_oriented(row, false, raises),
            Ordering::Greater => self.exact_stratified_tail_oriented(row, true, !raises),
            Ordering::Equal => {
                let p_dir = self.exact_stratified_tail_oriented(row, false, raises);
                let p_flip = self.exact_stratified_tail_oriented(row, true, !raises);
                p_dir.min(p_flip)
            }
        }
    }

    /// Evaluates the exact stratified hypergeometric tail for one explicit
    /// `(flip_row, mark_unexplained_r)` orientation.
    fn exact_stratified_tail_oriented(
        &self,
        row: &[u64],
        flip_row: bool,
        mark_unexplained_r: bool,
    ) -> f64 {
        let marked = |i: usize| {
            if mark_unexplained_r {
                self.y.contains(i) && self.base_margin[i] <= 0.0
            } else {
                !self.y.contains(i) && self.base_margin[i] >= 0.0
            }
        };
        let whole = [self.fit_samples.as_slice()];
        let strata: Vec<&[usize]> = if self.has_multi_sample_clusters {
            self.clusters
                .iter()
                .map(|st| st.samples.as_slice())
                .collect()
        } else {
            whole.to_vec()
        };
        // `dist[d]` is the probability that the informative strata so far
        // hold `d` marked carriers above their lowest possible count.
        let mut dist = vec![1.0f64];
        let mut observed = 0usize;
        let mut informative = false;
        for samples in strata {
            let n = samples.len();
            let (mut k, mut m, mut t) = (0usize, 0usize, 0usize);
            for &i in samples {
                let (mark, carried) = (marked(i), bits::get(row, i) ^ flip_row);
                k += mark as usize;
                m += carried as usize;
                t += (mark && carried) as usize;
            }
            if m == 0 || m == n || k == 0 || k == n {
                continue;
            }
            informative = true;
            let (lo, pmf) = hypergeometric_pmf(n, k, m);
            observed += t - lo;
            let mut next = vec![0.0f64; dist.len() + pmf.len() - 1];
            for (a, &pa) in dist.iter().enumerate() {
                for (b, &pb) in pmf.iter().enumerate() {
                    next[a + b] += pa * pb;
                }
            }
            dist = next;
        }
        if !informative {
            return 1.0;
        }
        dist[observed..].iter().sum::<f64>().min(1.0)
    }

    /// Pearson correlation and Student-t of binary `row` vs `base_margin` within `samples`.
    fn binary_margin_corr(
        &self,
        row: &[u64],
        samples: &[usize],
        base_mean: f64,
        base_ss: f64,
    ) -> Option<(f64, f64)> {
        let n = samples.len();
        if n < 4 || base_ss <= 1e-12 {
            return None;
        }
        let mut m = 0usize;
        let mut sum_present_base = 0.0;
        for &i in samples {
            if bits::get(row, i) {
                m += 1;
                sum_present_base += self.base_margin[i];
            }
        }
        if m == 0 || m == n {
            return None;
        }
        let nf = n as f64;
        let mf = m as f64;
        let cov_num = sum_present_base - mf * base_mean;
        let x_ss = mf * (nf - mf) / nf;
        let denom = (x_ss * base_ss).sqrt();
        if denom <= 1e-12 {
            return None;
        }
        let r = (cov_num / denom).clamp(-1.0, 1.0);
        let t = r * ((nf - 2.0) / (1.0 - r * r).max(1e-12)).sqrt();
        Some((r, t))
    }

    /// Computes only the within-cluster stratified residual z-score (used for
    /// 2-stage residual-active collider multiplicity counting).
    fn within_cluster_z_only(&self, row: &[u64]) -> f64 {
        if self.has_multi_sample_clusters {
            let mut s_tot = 0.0;
            let mut v_tot = 0.0;
            for st in &self.clusters {
                if let Some((s, v)) = self.stratum_score(row, st) {
                    s_tot += s;
                    v_tot += v;
                }
            }
            if v_tot > 1e-15 {
                s_tot / v_tot.sqrt()
            } else {
                0.0
            }
        } else {
            Self::stratum_score_custom(row, &self.fit_samples, &self.resid_e)
                .map(|(s, v)| s / v.sqrt())
                .unwrap_or(0.0)
        }
    }

    /// Evaluates all Stage-2 gates on `row` strictly inside `fit_mask`.
    #[allow(clippy::too_many_arguments)]
    fn evaluate_gate(
        &self,
        feature_id: u32,
        name: String,
        row: &[u64],
        min_cluster_z_override: Option<f64>,
        collider_m_tests: usize,
        interaction: Option<InteractionAudit>,
        cfg: &StagedResidConfig,
    ) -> GateAudit {
        let n_fit = self.fit_samples.len();
        let support_fit = bits::and_count(row, self.fit_mask.words());

        // 0. Naive (unstratified) residual z-score on fit_mask (for quarantine audit).
        let naive_resid_z = if support_fit > 0
            && (support_fit as usize) < n_fit
            && self.global_sum_u2 > 1e-12
            && n_fit >= 2
        {
            let mut sum_present = 0.0;
            for &i in &self.fit_samples {
                if bits::get(row, i) {
                    sum_present += self.resid_e[i];
                }
            }
            let nf = n_fit as f64;
            let mf = support_fit as f64;
            let s = sum_present - mf * self.global_mean_e;
            let v = (mf * (nf - mf)) / (nf * (nf - 1.0)) * self.global_sum_u2;
            if v > 1e-15 { s / v.sqrt() } else { 0.0 }
        } else {
            0.0
        };

        // 1. Gate (a1): Within-cluster / clade conditioned residual score.
        let z_req = min_cluster_z_override.unwrap_or(cfg.min_cluster_z);
        let unstratified_clusters = !self.has_multi_sample_clusters;
        let (within_cluster_z, informative_clusters, concordant_cluster_frac, cluster_ok) = if self
            .has_multi_sample_clusters
        {
            let mut s_tot = 0.0;
            let mut v_tot = 0.0;
            let mut per_cluster_s = Vec::new();
            for st in &self.clusters {
                if let Some((s, v)) = self.stratum_score(row, st) {
                    s_tot += s;
                    v_tot += v;
                    per_cluster_s.push(s);
                }
            }
            let inf = per_cluster_s.len();
            let z = if v_tot > 1e-15 {
                s_tot / v_tot.sqrt()
            } else {
                0.0
            };
            let sign = if z >= 0.0 { 1.0 } else { -1.0 };
            let conc = per_cluster_s.iter().filter(|&&s| s * sign > 1e-12).count();
            let conc_frac = if inf == 0 {
                0.0
            } else {
                conc as f64 / inf as f64
            };
            let min_inf = cfg.min_informative_clusters.min(self.clusters.len());
            let ok =
                z.abs() >= z_req && inf >= min_inf && conc_frac >= cfg.min_concordant_cluster_frac;
            (z, inf, conc_frac, ok)
        } else {
            // Zero multi-sample clusters (n_c >= 2) exist in `fit_mask` (all singletons):
            // never claim `informative_clusters = 1` or silently pass unstratified z as
            // cluster-controlled. Only allow unstratified admission if the caller
            // explicitly set `min_informative_clusters == 0`, while still reporting 0
            // informative clusters and marking the audit as unstratified.
            let ok = cfg.min_informative_clusters == 0 && naive_resid_z.abs() >= z_req;
            (0.0, 0, 0.0, ok)
        };

        let resid_sign = if within_cluster_z.abs() > 1e-12 {
            within_cluster_z.signum()
        } else if naive_resid_z.abs() > 1e-12 {
            naive_resid_z.signum()
        } else {
            1.0
        };

        // 1x. A rare column or rare-prevalence cohort has a small expected 2x2
        // cell count, and after a boosted stage 1 a few rows hold nearly all
        // the residual, so its normal cut passes null columns far above the
        // nominal rate. Such a column also has to pass the exact tail, at the
        // level its z floor stands for. Trigger whenever minor carrier support
        // <= 30, minor carrier fraction < rare_minor_support_frac, minor class
        // count < 25, or minimum expected 2x2 cell count < 10.0 (while
        // rare_minor_support_frac == 0 disables the exact check).
        let minor_support = support_fit.min((n_fit as u32).saturating_sub(support_fit));
        let n_r = self.y1_samples.len();
        let n_s = self.y0_samples.len();
        let minor_class = n_r.min(n_s);
        let min_expected_cell = if n_fit > 0 {
            (minor_support as f64) * (minor_class as f64) / (n_fit as f64)
        } else {
            0.0
        };
        let rare = cfg.rare_minor_support_frac > 0.0
            && (minor_support <= RARE_EXACT_TAIL_MAX_MINOR_SUPPORT
                || (minor_support as f64) < cfg.rare_minor_support_frac * n_fit as f64
                || minor_class < RARE_EXACT_TAIL_MIN_CLASS_COUNT
                || min_expected_cell < RARE_EXACT_TAIL_MIN_EXPECTED_CELL);
        let (exact_tail_p, exact_tail_cut) = if rare && cluster_ok {
            (
                Some(self.exact_stratified_tail(row, resid_sign > 0.0)),
                Some(floor_level(z_req)),
            )
        } else {
            (None, None)
        };
        let exact_tail_ok = match (exact_tail_p, exact_tail_cut) {
            (Some(p), Some(cut)) => p <= cut,
            _ => true,
        };

        // 2. Gate (a2): Multiplicity-safe dual-sided collider explaining-away check.
        // - For positive residual effect (`resid_sign > 0`, predicting unexplained Y = 1):
        //   * Independent/OR cause (`C -> Y <- U`): NEGATIVE `corr(U, base_margin | Y = 1)`.
        //   * Synergistic/AND amplifier (`C AND U -> Y`): NEGATIVE `corr(U, base_margin | Y = 0)`
        //     (among susceptibles Y = 0, carrying C = 1 explains away U = 1).
        //   * Pure post-outcome stamp (`C -> Y -> P`): `P _|_ C | Y`, so corr = 0 on BOTH Y=1 and Y=0!
        // - For negative residual effect (`resid_sign < 0`): symmetric POSITIVE correlation on
        //   Y = 1 (complement `!U`) or Y = 0 (protective suppressor `Y = C AND !S`).
        // Multiplicity control: exact Student-t one-sided p-value with 2-sided Bonferroni across
        // active class sides and FWER adjustment across `collider_m_tests` candidates.
        let y1_stat =
            self.binary_margin_corr(row, &self.y1_samples, self.y1_base_mean, self.y1_base_ss);
        let y0_stat =
            self.binary_margin_corr(row, &self.y0_samples, self.y0_base_mean, self.y0_base_ss);

        let active_y1 =
            self.y1_base_sd >= cfg.explaining_away_min_base_sd && self.y1_samples.len() >= 4;
        let active_y0 = (cfg.enable_dual_sided_explaining_away || resid_sign < 0.0)
            && self.y0_base_sd >= cfg.explaining_away_min_base_sd
            && self.y0_samples.len() >= 4;
        let n_sides = (active_y1 as usize) + (active_y0 as usize);

        let (
            explaining_away_applicable,
            explaining_away_ok,
            explaining_away_p,
            explaining_away_side,
        ) = if !cfg.enable_explaining_away_gate
            || !self.stage1_active
            || self.stage1_fit_sep < 0.40
            || n_sides == 0
        {
            (false, true, None, None)
        } else {
            let eval_side =
                |active: bool, stat: Option<(f64, f64)>, n_side: usize| -> Option<f64> {
                    if !active {
                        return None;
                    }
                    let (r, t) = stat?;
                    let signed_r = if resid_sign > 0.0 { -r } else { r };
                    let signed_t = if resid_sign > 0.0 { -t } else { t };
                    if signed_r >= cfg.min_explaining_away_corr
                        && signed_t >= cfg.min_explaining_away_t
                    {
                        let df = (n_side.saturating_sub(2)).max(1) as f64;
                        Some(student_t_one_sided_p(signed_t, df))
                    } else {
                        None
                    }
                };

            let p_y1 = eval_side(active_y1, y1_stat, self.y1_samples.len());
            let p_y0 = eval_side(active_y0, y0_stat, self.y0_samples.len());
            let (best_p, best_side) = match (p_y1, p_y0) {
                (Some(a), Some(b)) => {
                    if a <= b {
                        (Some(a), Some("y1".to_string()))
                    } else {
                        (Some(b), Some("y0".to_string()))
                    }
                }
                (Some(a), None) => (Some(a), Some("y1".to_string())),
                (None, Some(b)) => (Some(b), Some("y0".to_string())),
                (None, None) => (None, None),
            };
            let m_tests = collider_m_tests.max(1) as f64;
            let p_dual = best_p.map(|p| (p * n_sides as f64).min(1.0));
            let p_fwer = p_dual.map(|p| (p * m_tests).min(1.0));
            let ok = if cfg.enable_collider_multiplicity_correction {
                let alpha_col = cfg.collider_fwer_alpha.clamp(1e-12, 0.5);
                p_fwer.is_some_and(|pf| pf <= alpha_col)
            } else {
                p_dual.is_some()
            };
            (true, ok, p_fwer, best_side)
        };

        // 3. Gate (b): Multi-study non-concentration gate (within-cluster-within-study + LOSO).
        let n_studies_avail = self.studies.len();
        let mut carrier_studies = 0usize;
        let mut study_scores: Vec<StudyScore> = Vec::with_capacity(n_studies_avail);
        let mut per_study_sv: Vec<(f64, f64, f64)> = Vec::new(); // (S_s, V_s, z_s)
        let mut total_study_samples = 0usize;
        for st in &self.studies {
            let n_st = st.samples.len();
            total_study_samples += n_st;
            let mut m_study = 0usize;
            for &i in &st.samples {
                if bits::get(row, i) {
                    m_study += 1;
                }
            }
            if m_study > 0 && m_study < n_st {
                carrier_studies += 1;
            }
            let mut s_study = 0.0;
            let mut v_study = 0.0;
            for sub in &st.strata {
                if let Some((s, v)) = self.stratum_score(row, sub) {
                    s_study += s;
                    v_study += v;
                }
            }
            if v_study > 1e-15 {
                let z_s = s_study / v_study.sqrt();
                per_study_sv.push((s_study, v_study, z_s));
                study_scores.push(StudyScore {
                    n: n_st,
                    carriers: m_study,
                    s: s_study,
                    v: v_study,
                    informative: true,
                });
            } else {
                study_scores.push(StudyScore {
                    n: n_st,
                    carriers: m_study,
                    s: 0.0,
                    v: 0.0,
                    informative: false,
                });
            }
        }

        let concordant_studies = per_study_sv
            .iter()
            .filter(|&&(_, _, z_s)| z_s * resid_sign >= cfg.min_study_z)
            .count();
        let max_study_abs_z = per_study_sv
            .iter()
            .map(|&(_, _, z_s)| z_s.abs())
            .fold(0.0f64, f64::max);

        let pos_chis: Vec<f64> = study_scores
            .iter()
            .map(|st| {
                if st.informative && st.s * resid_sign > 0.0 {
                    (st.s * st.s) / st.v
                } else {
                    0.0
                }
            })
            .collect();
        let total_pos_chi: f64 = pos_chis.iter().sum();
        let (max_study_signal_share, signal_share_ok) = if total_pos_chi > 1e-12 {
            let mut max_idx = 0usize;
            let mut max_chi = -1.0f64;
            for (idx, &chi) in pos_chis.iter().enumerate() {
                if chi > max_chi {
                    max_chi = chi;
                    max_idx = idx;
                }
            }
            let share = max_chi / total_pos_chi;
            if share <= cfg.max_study_signal_share {
                (share, true)
            } else {
                // Allow imbalanced multi-study cohorts where the largest study's
                // signal share tracks its sample share and outside studies remain
                // directionally concordant; still quarantine disproportionate
                // concentration or outside-study zero/opposite-sign discordance.
                let max_study_sample_share = if total_study_samples > 0 {
                    study_scores[max_idx].n as f64 / total_study_samples as f64
                } else {
                    0.0
                };
                let mut outside_carriers = 0usize;
                let mut outside_non_carriers = 0usize;
                let mut outside_s = 0.0f64;
                for (idx, st) in study_scores.iter().enumerate() {
                    if idx == max_idx {
                        continue;
                    }
                    outside_carriers += st.carriers;
                    outside_non_carriers += st.n.saturating_sub(st.carriers);
                    if st.informative {
                        outside_s += st.s;
                    }
                }
                let disproportionate_share = (share - max_study_sample_share)
                    >= SINGLE_STUDY_DISPROPORTIONATE_SHARE_GAP - 1e-12;
                let outside_discordant = outside_carriers >= SINGLE_STUDY_OUTSIDE_MIN_SUPPORT
                    && outside_non_carriers >= SINGLE_STUDY_OUTSIDE_MIN_SUPPORT
                    && (outside_s * resid_sign) <= 0.0;
                (share, !(disproportionate_share || outside_discordant))
            }
        } else {
            (1.0, false)
        };

        // Leave-One-Study-Out residual z-score after removing the single strongest concordant study.
        let loso_min_z = if per_study_sv.len() >= 2 {
            let total_s: f64 = per_study_sv.iter().map(|&(s, _, _)| s).sum();
            let total_v: f64 = per_study_sv.iter().map(|&(_, v, _)| v).sum();
            let mut worst_loso = f64::INFINITY;
            for &(s_k, v_k, _) in &per_study_sv {
                let rem_v = total_v - v_k;
                let z_rem = if rem_v > 1e-15 {
                    ((total_s - s_k) * resid_sign) / rem_v.sqrt()
                } else {
                    0.0
                };
                if z_rem < worst_loso {
                    worst_loso = z_rem;
                }
            }
            if worst_loso.is_finite() {
                worst_loso
            } else {
                0.0
            }
        } else {
            0.0
        };

        let multi_study_ok = if n_studies_avail < 2 {
            true
        } else {
            let req_studies = cfg.min_studies.min(n_studies_avail);
            let req_conc = cfg.min_concordant_studies.min(n_studies_avail);
            carrier_studies >= req_studies
                && concordant_studies >= req_conc
                && signal_share_ok
                && loso_min_z >= cfg.min_loso_z
        };

        let mut quarantine_reasons = Vec::new();
        if !cluster_ok {
            quarantine_reasons.push(QuarantineReason::CladeConfounded);
        }
        if !exact_tail_ok {
            quarantine_reasons.push(QuarantineReason::RareColumnExactTail);
        }
        if !explaining_away_ok {
            quarantine_reasons.push(QuarantineReason::ColliderExplainingAwayFailed);
        }
        if !multi_study_ok {
            quarantine_reasons.push(QuarantineReason::SingleStudyMirage);
        }
        let passed = quarantine_reasons.is_empty();

        GateAudit {
            feature_id,
            name,
            support_fit,
            naive_resid_z,
            within_cluster_z,
            informative_clusters,
            concordant_cluster_frac,
            unstratified_clusters,
            exact_tail_p,
            exact_tail_cut,
            explaining_away_applicable,
            explaining_away_corr_y1: y1_stat.map(|(r, _)| r),
            explaining_away_t_y1: y1_stat.map(|(_, t)| t),
            explaining_away_corr_y0: y0_stat.map(|(r, _)| r),
            explaining_away_t_y0: y0_stat.map(|(_, t)| t),
            explaining_away_p,
            explaining_away_side,
            carrier_studies,
            concordant_studies,
            max_study_abs_z,
            max_study_signal_share,
            loso_min_z,
            passed,
            quarantine_reasons,
            interaction,
        }
    }
}

// ============================================================================
// Pairwise 2-Feature Interaction Rescue (Addressing gbt.rs:16-22 Pure XOR Wall)
// ============================================================================

#[inline]
fn masked_pair_gh(
    mask: &[u64],
    row_a: &[u64],
    row_b: &[u64],
    grad_g: &[f64],
    hess_h: &[f64],
) -> (f64, f64, u32) {
    let (mut gs, mut hs, mut cnt) = (0.0, 0.0, 0u32);
    for (wi, ((&m, &a), &b)) in mask.iter().zip(row_a).zip(row_b).enumerate() {
        let mut w = m & a & b;
        cnt += w.count_ones();
        while w != 0 {
            let i = wi * 64 + w.trailing_zeros() as usize;
            gs += grad_g[i];
            hs += hess_h[i];
            w &= w - 1;
        }
    }
    (gs, hs, cnt)
}

#[inline]
fn masked_single_gh(mask: &[u64], row: &[u64], grad_g: &[f64], hess_h: &[f64]) -> (f64, f64) {
    let (mut gs, mut hs) = (0.0, 0.0);
    for (wi, (&m, &r)) in mask.iter().zip(row).enumerate() {
        let mut w = m & r;
        while w != 0 {
            let i = wi * 64 + w.trailing_zeros() as usize;
            gs += grad_g[i];
            hs += hess_h[i];
            w &= w - 1;
        }
    }
    (gs, hs)
}

#[inline]
fn split_gain(
    gl: f64,
    hl: f64,
    gt: f64,
    ht: f64,
    parent_score: f64,
    lambda: f64,
    min_child_weight: f64,
) -> f64 {
    let gr = gt - gl;
    let hr = ht - hl;
    if hl < min_child_weight || hr < min_child_weight {
        return f64::NEG_INFINITY;
    }
    0.5 * (gl * gl / (hl + lambda) + gr * gr / (hr + lambda) - parent_score)
}

/// Fits the 3-parameter additive logistic model `eta_i = base_margin[i] + b0 + b1*a_i + b2*b_i`
/// strictly on `fit_mask` via regularized Newton-IRLS and returns the post-additive
/// class-balanced residuals `e_add[i] = weight[i] * (y_i - sigmoid(eta_i))`.
fn fit_additive_pair_residuals(
    row_a: &[u64],
    row_b: &[u64],
    ctx: &ResidualGateContext,
) -> Vec<f64> {
    let n = ctx.y.len();
    let samples = &ctx.fit_samples;
    if samples.is_empty() {
        return vec![0.0; n];
    }
    let w_sum: f64 = samples
        .iter()
        .map(|&i| ctx.weight[i])
        .sum::<f64>()
        .max(1e-12);
    let ridge = 1e-2;
    let mut beta = [0.0f64; 3];

    let obj = |b: &[f64; 3]| -> f64 {
        let mut s = 0.0;
        for &i in samples {
            let a = bits::get(row_a, i) as u8 as f64;
            let b_v = bits::get(row_b, i) as u8 as f64;
            let eta = ctx.base_margin[i] + b[0] + b[1] * a + b[2] * b_v;
            let yi = ctx.y.contains(i) as u8 as f64;
            s += ctx.weight[i] * (softplus(eta) - yi * eta);
        }
        s / w_sum + 0.5 * ridge * (b[1] * b[1] + b[2] * b[2])
    };

    let mut cur_obj = obj(&beta);
    for _ in 0..16 {
        let mut g = [0.0f64; 3];
        let mut h = [0.0f64; 9];
        for &i in samples {
            let a = bits::get(row_a, i) as u8 as f64;
            let b_v = bits::get(row_b, i) as u8 as f64;
            let eta = ctx.base_margin[i] + beta[0] + beta[1] * a + beta[2] * b_v;
            let p = sigmoid(eta);
            let yi = ctx.y.contains(i) as u8 as f64;
            let wi = ctx.weight[i] / w_sum;
            let gi = wi * (p - yi);
            let hi = wi * (p * (1.0 - p)).max(1e-6);
            let x = [1.0, a, b_v];
            for r in 0..3 {
                g[r] += gi * x[r];
                for c in 0..3 {
                    h[r * 3 + c] += hi * x[r] * x[c];
                }
            }
        }
        h[0] += 1e-6;
        g[1] += ridge * beta[1];
        g[2] += ridge * beta[2];
        h[4] += ridge + 1e-6;
        h[8] += ridge + 1e-6;
        if g.iter().map(|v| v.abs()).fold(0.0f64, f64::max) < 1e-7 {
            break;
        }
        let neg_g = [-g[0], -g[1], -g[2]];
        let Some(step) = cholesky_solve(&h, &neg_g, 3) else {
            break;
        };
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..12 {
            let trial = [
                beta[0] + alpha * step[0],
                beta[1] + alpha * step[1],
                beta[2] + alpha * step[2],
            ];
            let next_obj = obj(&trial);
            if next_obj.is_finite() && next_obj <= cur_obj + 1e-12 {
                beta = trial;
                cur_obj = next_obj;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    let mut e_add = vec![0.0; n];
    for &i in samples {
        let a = bits::get(row_a, i) as u8 as f64;
        let b_v = bits::get(row_b, i) as u8 as f64;
        let eta = ctx.base_margin[i] + beta[0] + beta[1] * a + beta[2] * b_v;
        let p = sigmoid(eta);
        let yi = ctx.y.contains(i) as u8 as f64;
        e_add[i] = ctx.weight[i] * (yi - p);
    }
    e_add
}

/// Discovers gated 2-feature non-additive interactions (XOR, AND, AND_NOT, NOT_AND)
/// using a packed byte-LUT parallel scanner (no 256-feature truncation up to `2048`),
/// exact 1-df non-additive quadratic score `Q_int` above `a + b`, and exact 3-parameter
/// post-additive logistic IRLS verification on `e_add` (eliminating additive false
/// discoveries while preserving balanced and skewed XOR rescue behind 2,000+ noise cols).
#[allow(clippy::too_many_arguments)]
fn discover_gated_interactions(
    x_residual: &BitMatrix,
    unique_reps: &[u32],
    single_abs_z: &FxHashMap<u32, f64>,
    exact_groups: &FxHashMap<u32, Vec<u32>>,
    ctx: &ResidualGateContext,
    residual_names: Option<&[String]>,
    cfg: &StagedResidConfig,
) -> Vec<(InteractionSpec, Vec<u64>, GateAudit)> {
    if !cfg.enable_interaction_rescue || cfg.interaction_max_pairs == 0 || unique_reps.len() < 2 {
        return Vec::new();
    }
    if !ctx.has_multi_sample_clusters && cfg.min_informative_clusters > 0 {
        return Vec::new();
    }

    // Step 1: Polymorphism filter (eliminates clonal distractors and single-study
    // features BEFORE pairwise search, while keeping pure XOR features that have
    // zero marginal correlation with `y`).
    let req_studies = cfg.min_studies.min(ctx.studies.len()).max(1);
    let req_clusters = if ctx.has_multi_sample_clusters {
        cfg.min_informative_clusters.min(ctx.clusters.len()).max(1)
    } else {
        0
    };
    let n_fit = ctx.fit_samples.len();

    let pool_all: Vec<(usize, f64, f64, u32)> = unique_reps
        .par_iter()
        .filter_map(|&f| {
            let row = x_residual.row(f as usize);
            let sup = bits::and_count(row, ctx.fit_mask.words());
            if sup < cfg.min_support || sup > (n_fit as u32).saturating_sub(cfg.min_support) {
                return None;
            }
            if ctx.studies.len() >= 2 {
                let mut poly_studies = 0usize;
                for st in &ctx.studies {
                    let m = st.samples.iter().filter(|&&i| bits::get(row, i)).count();
                    if m > 0 && m < st.samples.len() {
                        poly_studies += 1;
                    }
                }
                if poly_studies < req_studies {
                    return None;
                }
            }
            let mut poly_clusters = 0usize;
            let mut within_var_sum = 0.0;
            if ctx.has_multi_sample_clusters {
                for st in &ctx.clusters {
                    let m = st.samples.iter().filter(|&&i| bits::get(row, i)).count();
                    if m > 0 && m < st.samples.len() {
                        poly_clusters += 1;
                        let p = m as f64 / st.samples.len() as f64;
                        within_var_sum += p * (1.0 - p);
                    }
                }
                if poly_clusters < req_clusters {
                    return None;
                }
            } else {
                let p = sup as f64 / n_fit.max(1) as f64;
                within_var_sum = p * (1.0 - p);
            }
            let z_abs = single_abs_z.get(&f).copied().unwrap_or(0.0);
            Some((poly_clusters, within_var_sum, z_abs, f))
        })
        .collect();

    if pool_all.len() < 2 {
        return Vec::new();
    }

    // When `pool_all.len() <= interaction_max_features` (default 2048), zero truncation occurs!
    // For huge pangenomes exceeding `interaction_max_features`, reserve 25% for highest
    // marginal |within_cluster_z| (catching asymmetric XORs like p=0.35) and 75% for
    // highest label-blind polymorphism balance (catching zero-marginal p=0.50 XORs).
    let feats: Vec<u32> = if pool_all.len() <= cfg.interaction_max_features {
        let mut sorted = pool_all;
        sorted.sort_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| b.1.total_cmp(&a.1))
                .then_with(|| a.3.cmp(&b.3))
        });
        sorted.into_iter().map(|(_, _, _, f)| f).collect()
    } else {
        let max_f = cfg.interaction_max_features;
        let marginal_quota = (max_f / 4).max(1);
        let mut by_z = pool_all.clone();
        by_z.sort_by(|a, b| b.2.total_cmp(&a.2).then_with(|| a.3.cmp(&b.3)));
        let mut by_poly = pool_all;
        by_poly.sort_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| b.1.total_cmp(&a.1))
                .then_with(|| a.3.cmp(&b.3))
        });
        let mut chosen = Vec::with_capacity(max_f);
        let mut seen = FxHashSet::default();
        for (_, _, _, f) in by_z.into_iter().take(marginal_quota) {
            if seen.insert(f) {
                chosen.push(f);
            }
        }
        for (_, _, _, f) in by_poly {
            if chosen.len() >= max_f {
                break;
            }
            if seen.insert(f) {
                chosen.push(f);
            }
        }
        chosen
    };

    let m = feats.len();
    if m < 2 {
        return Vec::new();
    }
    let n_pairs = m * (m - 1) / 2;
    let lambda = cfg.stage2_gbt.lambda;
    let mcw = cfg.stage2_gbt.min_child_weight;
    let parent_score = if ctx.ht_fit + lambda > 0.0 {
        ctx.gt_fit * ctx.gt_fit / (ctx.ht_fit + lambda)
    } else {
        0.0
    };

    // Step 2: Packed byte-LUT L2-cache-resident parallel scan over ALL pairs (i < j).
    // Precomputes 256-entry `(g, h)` lookup tables per 8 fitting samples so every pair
    // evaluates `(g11, h11)` in `ceil(n_fit / 8)` straight-line branchless LUT adds.
    let n_bytes = n_fit.div_ceil(8);
    let mut lut: Vec<[(f32, f32); 256]> = vec![[(0.0f32, 0.0f32); 256]; n_bytes];
    for (bk, table) in lut.iter_mut().enumerate() {
        let base_s = bk * 8;
        let len = (n_fit - base_s).min(8);
        let mut gs = [0.0f64; 8];
        let mut hs = [0.0f64; 8];
        for bit in 0..len {
            let si = ctx.fit_samples[base_s + bit];
            gs[bit] = ctx.grad_g[si];
            hs[bit] = ctx.hess_h[si];
        }
        for mask_v in 1..256usize {
            let low = mask_v.trailing_zeros() as usize;
            if low < len {
                let prev = mask_v & (mask_v - 1);
                let (pg, ph) = table[prev];
                table[mask_v] = (pg + gs[low] as f32, ph + hs[low] as f32);
            }
        }
    }

    let packed_rows: Vec<Vec<u8>> = feats
        .par_iter()
        .map(|&f| {
            let row = x_residual.row(f as usize);
            let mut bytes = vec![0u8; n_bytes];
            for (si_idx, &si) in ctx.fit_samples.iter().enumerate() {
                if bits::get(row, si) {
                    bytes[si_idx >> 3] |= 1u8 << (si_idx & 7);
                }
            }
            bytes
        })
        .collect();

    let single_gh: Vec<(f64, f64)> = feats
        .par_iter()
        .map(|&f| {
            masked_single_gh(
                ctx.fit_mask.words(),
                x_residual.row(f as usize),
                &ctx.grad_g,
                &ctx.hess_h,
            )
        })
        .collect();

    let gt_fit = ctx.gt_fit;
    let ht_fit = ctx.ht_fit;
    let min_q = cfg.min_interaction_excess_gain;

    // Rank pairs by exact 1-df non-additive quadratic score `Q_int = Q_sat - Q_add`:
    // zero for additive main effects (`a + b`), massive for XOR / epistatic AND!
    let mut top_pairs: Vec<(f64, u32, u32)> = (0..m)
        .into_par_iter()
        .flat_map_iter(|i| {
            let fi = feats[i];
            let ba = &packed_rows[i];
            let (gi, hi) = single_gh[i];
            let mut local_hits = Vec::new();
            for j in (i + 1)..m {
                let bb = &packed_rows[j];
                let mut g11_f = 0.0f32;
                let mut h11_f = 0.0f32;
                for bk in 0..n_bytes {
                    let idx = (ba[bk] & bb[bk]) as usize;
                    let (dg, dh) = lut[bk][idx];
                    g11_f += dg;
                    h11_f += dh;
                }
                let g11 = g11_f as f64;
                let h11 = (h11_f as f64).max(0.0);
                let (gj, hj) = single_gh[j];
                let g10 = gi - g11;
                let h10 = (hi - h11).max(0.0);
                let g01 = gj - g11;
                let h01 = (hj - h11).max(0.0);
                let g00 = gt_fit - gi - gj + g11;
                let h00 = (ht_fit - hi - hj + h11).max(0.0);

                // Require all 4 cells to carry non-trivial curvature so empty disjoint/nested
                // pairs cannot saturate `top_pairs` before Step-3 IRLS runs.
                if h00 <= 1e-6 || h10 <= 1e-6 || h01 <= 1e-6 || h11 <= 1e-6 {
                    continue;
                }
                let hp00 = h00 + lambda;
                let hp10 = h10 + lambda;
                let hp01 = h01 + lambda;
                let hp11 = h11 + lambda;
                let contrast = (g11 / hp11) - (g10 / hp10) - (g01 / hp01) + (g00 / hp00);
                let inv_var = (1.0 / hp11) + (1.0 / hp10) + (1.0 / hp01) + (1.0 / hp00);
                let q_int = 0.5 * (contrast * contrast) / inv_var;
                if q_int.is_finite() && q_int >= min_q {
                    local_hits.push((q_int, fi, feats[j]));
                }
            }
            local_hits
        })
        .collect();

    top_pairs.sort_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    top_pairs.truncate(cfg.interaction_max_pairs.saturating_mul(6).max(32));

    // Step 3: Exact 3-parameter post-additive logistic IRLS verification on `e_add`
    // with exact two-sided x 4-op Bonferroni FWER floor, followed by full Stage-2
    // causal + multi-study gate evaluation on the optimal `PairOp`.
    let alpha = cfg.fwer_alpha.clamp(1e-9, 0.5);
    let bonf_z = (2.0 * (2.0 * 4.0 * (n_pairs.max(1) as f64) / alpha).ln())
        .sqrt()
        .max(cfg.min_cluster_z);
    let collider_m_pair = unique_reps.len().max(top_pairs.len()).max(1);
    let req_conc_studies = cfg.min_concordant_studies.min(ctx.studies.len());

    let mut accepted = Vec::new();
    let mut seen_patterns: FxHashSet<Vec<u64>> = FxHashSet::default();
    let base_id = x_residual.rows as u32;

    for (q_int, left, right) in top_pairs {
        if accepted.len() >= cfg.interaction_max_pairs {
            break;
        }
        let row_a = x_residual.row(left as usize);
        let row_b = x_residual.row(right as usize);

        // 3a. Verify TRUE non-additivity beyond `base_margin + b0 + b1*a + b2*b`:
        // the orthogonal 1-df contrast `(a XOR b)` against post-additive residuals `e_add`
        // must pass Bonferroni within-cluster z AND multi-study LOSO replication!
        let e_add = fit_additive_pair_residuals(row_a, row_b, ctx);
        let xor_row = InteractionSpec {
            left,
            right,
            op: PairOp::Xor,
        }
        .materialize_row(x_residual);
        let (z_add, conc_add, loso_add) = ctx.stratified_and_loso_on_custom(&xor_row, &e_add, cfg);
        if z_add.abs() < bonf_z {
            continue;
        }
        if ctx.studies.len() >= 2 && (conc_add < req_conc_studies || loso_add < cfg.min_loso_z) {
            continue;
        }

        // 3b. Select the best binary representation `op in {Xor, And, AndNot, NotAnd}`
        // by exact f64 Stage-1 split gain on `(grad_g, hess_h)`.
        let (gi, hi) = masked_single_gh(ctx.fit_mask.words(), row_a, &ctx.grad_g, &ctx.hess_h);
        let (gj, hj) = masked_single_gh(ctx.fit_mask.words(), row_b, &ctx.grad_g, &ctx.hess_h);
        let (g11, h11, _) =
            masked_pair_gh(ctx.fit_mask.words(), row_a, row_b, &ctx.grad_g, &ctx.hess_h);
        let g10 = gi - g11;
        let h10 = (hi - h11).max(0.0);
        let g01 = gj - g11;
        let h01 = (hj - h11).max(0.0);
        let ops = [
            (
                PairOp::Xor,
                split_gain(
                    g10 + g01,
                    h10 + h01,
                    gt_fit,
                    ht_fit,
                    parent_score,
                    lambda,
                    mcw,
                ),
            ),
            (
                PairOp::And,
                split_gain(g11, h11, gt_fit, ht_fit, parent_score, lambda, mcw),
            ),
            (
                PairOp::AndNot,
                split_gain(g10, h10, gt_fit, ht_fit, parent_score, lambda, mcw),
            ),
            (
                PairOp::NotAnd,
                split_gain(g01, h01, gt_fit, ht_fit, parent_score, lambda, mcw),
            ),
        ];
        let mut best_op = PairOp::Xor;
        let mut best_gain = f64::NEG_INFINITY;
        for (op, g) in ops {
            if g > best_gain {
                best_gain = g;
                best_op = op;
            }
        }
        if !best_gain.is_finite() || best_gain <= 1e-9 {
            continue;
        }

        // `a OR b` (two independent sufficient causes) is sub-additive on the logit
        // scale, so it passes 3a, and XOR then wins only because the union is not a
        // candidate. When the union splits at least as well as the best pair
        // operator, the pair is two main effects: leave both to the single-column gate.
        let (g_or, h_or) = (g10 + g01 + g11, h10 + h01 + h11);
        if split_gain(g_or, h_or, gt_fit, ht_fit, parent_score, lambda, mcw) >= best_gain {
            continue;
        }

        let spec = InteractionSpec {
            left,
            right,
            op: best_op,
        };
        let row = if best_op == PairOp::Xor {
            xor_row
        } else {
            spec.materialize_row(x_residual)
        };
        let sup = bits::and_count(&row, ctx.fit_mask.words());
        if sup < cfg.min_support || sup > (n_fit as u32).saturating_sub(cfg.min_support) {
            continue;
        }
        let masked: Vec<u64> = row
            .iter()
            .zip(ctx.fit_mask.words())
            .map(|(&r, &m)| r & m)
            .collect();
        if !seen_patterns.insert(masked) {
            continue;
        }
        let left_name = feat_name(residual_names, left, "k31");
        let right_name = feat_name(residual_names, right, "k31");
        let pair_name = format!("({left_name} {} {right_name})", best_op.symbol());
        let left_members = exact_groups
            .get(&left)
            .cloned()
            .unwrap_or_else(|| vec![left]);
        let right_members = exact_groups
            .get(&right)
            .cloned()
            .unwrap_or_else(|| vec![right]);
        let iaudit = InteractionAudit {
            left,
            left_name,
            right,
            right_name,
            op: best_op,
            excess_newton_gain: q_int,
            left_bundle_size: left_members.len(),
            right_bundle_size: right_members.len(),
            left_bundle_members: left_members,
            right_bundle_members: right_members,
        };
        let fid = base_id + accepted.len() as u32;
        let audit = ctx.evaluate_gate(
            fid,
            pair_name,
            &row,
            Some(bonf_z),
            collider_m_pair,
            Some(iaudit),
            cfg,
        );
        if audit.passed {
            accepted.push((spec, row, audit));
        }
    }

    accepted
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Computes a zero-allocation streaming 128-bit fingerprint of `row & mask`
/// using two independent 64-bit accumulators.
#[inline]
fn masked_row_fingerprint(row: &[u64], mask: &[u64]) -> (u64, u64) {
    let mut h1: u64 = 0xcbf2_9ce4_8422_2325;
    let mut h2: u64 = 0x9e37_79b9_7f4a_7c15;
    for (wi, (&r, &m)) in row.iter().zip(mask).enumerate() {
        let w = r & m;
        h1 ^= w.wrapping_add((wi as u64).wrapping_mul(0x517c_c1b7_2722_0a95));
        h1 = h1.wrapping_mul(0x0000_0100_0000_01b3);
        h2 = splitmix64(h2.rotate_left(17) ^ w ^ (wi as u64).wrapping_add(1));
    }
    (splitmix64(h1), splitmix64(h2))
}

/// Exact zero-allocation word-by-word equality of `row_a` and `row_b` inside `mask`.
#[inline]
fn masked_rows_equal(row_a: &[u64], row_b: &[u64], mask: &[u64]) -> bool {
    for ((&a, &b), &m) in row_a.iter().zip(row_b).zip(mask) {
        if (a & m) != (b & m) {
            return false;
        }
    }
    true
}

/// Inline single-representative bucket avoiding a per-pattern `Vec<u32>` heap
/// allocation in the common collision-free case.
enum RepBucket {
    Single(u32),
    Multi(Vec<u32>),
}

impl RepBucket {
    #[inline]
    fn as_slice(&self) -> &[u32] {
        match self {
            RepBucket::Single(r) => std::slice::from_ref(r),
            RepBucket::Multi(v) => v.as_slice(),
        }
    }

    #[inline]
    fn push(&mut self, rep: u32) {
        match self {
            RepBucket::Single(first) => {
                let a = *first;
                *self = RepBucket::Multi(vec![a, rep]);
            }
            RepBucket::Multi(v) => v.push(rep),
        }
    }
}

/// Deduplicates rows of `x_residual` strictly inside `mask_words` using a
/// streaming 128-bit fingerprint and exact word-by-word verification against
/// candidate representatives (zero `Vec<u64>` key allocations).
fn deduplicate_masked_rows(
    x_residual: &BitMatrix,
    mask_words: &[u64],
    min_support: u32,
    max_support: u32,
) -> (Vec<u32>, FxHashMap<u32, Vec<u32>>) {
    deduplicate_masked_rows_with_hash(
        x_residual,
        mask_words,
        min_support,
        max_support,
        masked_row_fingerprint,
    )
}

fn deduplicate_masked_rows_with_hash(
    x_residual: &BitMatrix,
    mask_words: &[u64],
    min_support: u32,
    max_support: u32,
    hash_row: impl Fn(&[u64], &[u64]) -> (u64, u64),
) -> (Vec<u32>, FxHashMap<u32, Vec<u32>>) {
    let mut fp_to_reps: FxHashMap<(u64, u64), RepBucket> = FxHashMap::default();
    let mut exact_groups: FxHashMap<u32, Vec<u32>> = FxHashMap::default();
    let mut unique_reps: Vec<u32> = Vec::new();

    for f in 0..x_residual.rows as u32 {
        let row = x_residual.row(f as usize);
        let sup = bits::and_count(row, mask_words);
        if sup < min_support || sup > max_support {
            continue;
        }
        let fp = hash_row(row, mask_words);
        match fp_to_reps.entry(fp) {
            std::collections::hash_map::Entry::Occupied(mut occ) => {
                let mut matched_rep = None;
                for &rep in occ.get().as_slice() {
                    if masked_rows_equal(row, x_residual.row(rep as usize), mask_words) {
                        matched_rep = Some(rep);
                        break;
                    }
                }
                if let Some(rep) = matched_rep {
                    let grp = exact_groups.entry(rep).or_insert_with(|| vec![rep]);
                    grp.push(f);
                } else {
                    occ.get_mut().push(f);
                    unique_reps.push(f);
                }
            }
            std::collections::hash_map::Entry::Vacant(vac) => {
                vac.insert(RepBucket::Single(f));
                unique_reps.push(f);
            }
        }
    }
    (unique_reps, exact_groups)
}

#[inline]
fn resid_or_interaction_row<'a>(
    x_residual: &'a BitMatrix,
    x_gated: &'a BitMatrix,
    passed_single_count: usize,
    fid: u32,
) -> &'a [u64] {
    let idx = fid as usize;
    if idx < x_residual.rows {
        x_residual.row(idx)
    } else {
        x_gated.row(passed_single_count + (idx - x_residual.rows))
    }
}

fn feat_name(names: Option<&[String]>, idx: u32, prefix: &str) -> String {
    names
        .and_then(|v| v.get(idx as usize))
        .cloned()
        .unwrap_or_else(|| format!("{prefix}_{idx}"))
}

// ============================================================================
// Stage-3 Helpers: Exact & Near-Exact Equivalence-Bundle Detection
// ============================================================================

/// The members of `rep_row`'s bundle: its exact ties and the rows at or above
/// `bundle_jaccard_threshold` on `fit_mask`.
fn find_bundle_members(
    x_residual: &BitMatrix,
    fit_mask: &Bits,
    rep_row: &[u64],
    residual_names: Option<&[String]>,
    cfg: &StagedResidConfig,
) -> Vec<BundleMember> {
    similar_rows(
        x_residual,
        fit_mask,
        rep_row,
        residual_names,
        cfg.bundle_jaccard_threshold,
    )
}

/// Every row of `x_residual` that, strictly inside `fit_mask`, is an exact
/// tie of `rep_row` (Hamming 0, or 0 against its complement) or has a carrier
/// set with Jaccard similarity of at least `min_jaccard` to it, the row taken
/// as it is or complemented, whichever is nearer. Exact ties come first, then
/// rows by Hamming distance, then by row.
fn similar_rows(
    x_residual: &BitMatrix,
    fit_mask: &Bits,
    rep_row: &[u64],
    residual_names: Option<&[String]>,
    min_jaccard: f64,
) -> Vec<BundleMember> {
    let n_fit = fit_mask.count().max(1);
    let rep_present = fit_mask.and_slice(rep_row);
    let rep_cnt = rep_present.count();

    let mut members: Vec<BundleMember> = (0..x_residual.rows as u32)
        .into_par_iter()
        .filter_map(|f| {
            let row = x_residual.row(f as usize);
            let mut both = 0u32;
            let mut only_rep = 0u32;
            let mut only_f = 0u32;
            for ((&m, &a), &b) in fit_mask.words().iter().zip(rep_row).zip(row) {
                let am = a & m;
                let bm = b & m;
                both += (am & bm).count_ones();
                only_rep += (am & !bm).count_ones();
                only_f += (!am & bm).count_ones();
            }
            let direct_hamming = only_rep + only_f;
            let comp_hamming = n_fit - direct_hamming;
            let exact_same = direct_hamming == 0;
            let exact_comp = comp_hamming == 0;
            let exact_tie = exact_same || exact_comp;
            debug_assert_eq!(
                exact_tie,
                same_partition(fit_mask.words(), row, rep_present.words())
            );

            // Compute minority-side Jaccard (`min(J_present, J_absent)`) on the
            // minimum-Hamming orientation so wild-type high-prevalence features
            // cannot absorb unrelated rare features via prevalence inversion.
            let neither = n_fit.saturating_sub(both + only_rep + only_f);
            let (complement, hamming, jaccard) = if direct_hamming <= comp_hamming {
                let union_pos = both + only_rep + only_f;
                let j_pos = if union_pos == 0 {
                    1.0
                } else {
                    both as f64 / union_pos as f64
                };
                let union_neg = neither + only_rep + only_f;
                let j_neg = if union_neg == 0 {
                    1.0
                } else {
                    neither as f64 / union_neg as f64
                };
                (false, direct_hamming, j_pos.min(j_neg))
            } else {
                // Complement orientation: compare `rep` against `!row` inside `fit_mask`.
                let union_pos = only_rep + both + neither;
                let j_pos = if union_pos == 0 {
                    if rep_cnt == 0 { 1.0 } else { 0.0 }
                } else {
                    only_rep as f64 / union_pos as f64
                };
                let union_neg = only_f + both + neither;
                let j_neg = if union_neg == 0 {
                    1.0
                } else {
                    only_f as f64 / union_neg as f64
                };
                (true, comp_hamming, j_pos.min(j_neg))
            };

            let agreement = 1.0 - (hamming as f64 / n_fit as f64);
            if !exact_tie && jaccard < min_jaccard {
                return None;
            }
            Some(BundleMember {
                feature_id: f,
                name: feat_name(residual_names, f, "k31"),
                jaccard_to_rep: jaccard,
                agreement_on_fit: agreement,
                hamming_on_fit: hamming,
                exact_tie,
                complement,
            })
        })
        .collect();

    members.sort_by(|a, b| {
        b.exact_tie
            .cmp(&a.exact_tie)
            .then_with(|| a.hamming_on_fit.cmp(&b.hamming_on_fit))
            .then_with(|| a.feature_id.cmp(&b.feature_id))
    });
    members
}

// ============================================================================
// Public Entry Point: `fit`
// ============================================================================

/// Fits the 3-stage binary residual + equivalence-bundle architecture strictly
/// on `train` (zero leakage from `!train`).
///
/// - `x_concepts`: known AMR concept/annotation `BitMatrix` (`m_c x N`).
/// - `x_residual`: candidate residual/k-mer `BitMatrix` (`m_k x N`), un-deduplicated
///   so Stage 3 reports exact/near-exact tied passenger bundles faithfully.
/// - `y`: binary resistance labels (`N`).
/// - `train`: training sample mask (`N`); samples outside `train` are never
///   read during fitting, screening, gating, interaction discovery, or bundling.
/// - `clusters`: lineage/clade ID per sample (`N`).
/// - `studies`: study/bioproject ID per sample (`N`).
#[allow(clippy::too_many_arguments)]
pub fn fit(
    x_concepts: &BitMatrix,
    x_residual: &BitMatrix,
    y: &Bits,
    train: &Bits,
    clusters: &[u32],
    studies: &[u32],
    concept_names: Option<&[String]>,
    residual_names: Option<&[String]>,
    cfg: &StagedResidConfig,
) -> Result<StagedResidFit> {
    fit_core(
        x_concepts,
        x_residual,
        None,
        y,
        train,
        clusters,
        studies,
        concept_names,
        residual_names,
        cfg,
    )
}

/// Fits the staged binary residual + equivalence-bundle architecture starting from
/// an externally supplied frozen Stage-1 margin vector (e.g., an AMRFinderPlus rule
/// engine or pre-calibrated gene-presence score at arbitrary scale `±M`).
///
/// Applies positive Stage-1 temperature damping strictly on `fit_mask` (preserving
/// every Stage-1 call and AUROC while curing extreme-margin Hessian collapse) and,
/// when `cfg.allow_fixed_stage1_concept_recalibration` is enabled, runs Stage-1.5
/// residual recalibration strictly on `x_concepts` BEFORE touching `x_residual`
/// (curing over-calling rules without ever re-introducing clonal drowning).
#[allow(clippy::too_many_arguments)]
pub fn fit_from_fixed_stage1(
    x_concepts: &BitMatrix,
    x_residual: &BitMatrix,
    fixed_stage1_margin: &[f64],
    y: &Bits,
    train: &Bits,
    clusters: &[u32],
    studies: &[u32],
    concept_names: Option<&[String]>,
    residual_names: Option<&[String]>,
    cfg: &StagedResidConfig,
) -> Result<StagedResidFit> {
    ensure!(
        fixed_stage1_margin.len() == y.len(),
        "fixed_stage1_margin length must match y len"
    );
    ensure!(
        fixed_stage1_margin.iter().all(|v| v.is_finite()),
        "fixed_stage1_margin values must be finite"
    );
    fit_core(
        x_concepts,
        x_residual,
        Some(fixed_stage1_margin),
        y,
        train,
        clusters,
        studies,
        concept_names,
        residual_names,
        cfg,
    )
}

#[allow(clippy::too_many_arguments)]
fn fit_core(
    x_concepts: &BitMatrix,
    x_residual: &BitMatrix,
    fixed_stage1_margin: Option<&[f64]>,
    y: &Bits,
    train: &Bits,
    clusters: &[u32],
    studies: &[u32],
    concept_names: Option<&[String]>,
    residual_names: Option<&[String]>,
    cfg: &StagedResidConfig,
) -> Result<StagedResidFit> {
    let n = y.len();
    ensure!(x_concepts.cols == n, "x_concepts columns must match y len");
    ensure!(x_residual.cols == n, "x_residual columns must match y len");
    ensure!(train.len() == n, "train mask length must match y len");
    ensure!(clusters.len() == n, "clusters length must match y len");
    ensure!(studies.len() == n, "studies length must match y len");
    ensure!(train.count() >= 4, "train mask needs at least 4 samples");
    ensure!(
        cfg.near_tie_report_floor > 0.0
            && cfg.near_tie_report_floor <= cfg.near_tie_threshold
            && cfg.near_tie_threshold <= 1.0,
        "near_tie_threshold {} must lie between near_tie_report_floor {} and 1",
        cfg.near_tie_threshold,
        cfg.near_tie_report_floor
    );

    // 1. Grouped validation holdout strictly inside `train` (never reads `!train`).
    let (fit_mask, val_mask, holdout_mode) =
        match tuning_holdout(train, y, Some(clusters), "cluster", cfg.val_frac, cfg.seed) {
            Ok((f, v)) => (f, v, "grouped_lineage"),
            Err(_) => {
                let study_split =
                    tuning_holdout(train, y, Some(studies), "study", cfg.val_frac, cfg.seed);
                match study_split {
                    Ok((f, v)) => (f, v, "grouped_study_fallback"),
                    Err(_) => {
                        let (f, v) = holdout(train, y, cfg.val_frac, cfg.seed);
                        (f, v, "stratified_ungrouped_fallback")
                    }
                }
            }
        };

    let obj = Objective::Logistic { y };
    let weight = gbt::sample_weights(&obj, &fit_mask);
    let val_indices: Vec<usize> = val_mask.iter_ones().collect();
    let val_truth: Vec<bool> = val_indices.iter().map(|&i| y.contains(i)).collect();

    // 2. STAGE 1 (and Stage 1.5 concept recalibration for fixed external rules).
    let (stage1, stage1_temp_scale, stage1_recalib_trees, stage1_recalib_guardrail, base_margin) =
        if let Some(fixed_m) = fixed_stage1_margin {
            let temp_scale = if cfg.enable_stage1_temp_calibration {
                fit_stage1_temperature(fixed_m, y, &fit_mask, &weight)
            } else {
                1.0
            };
            let damped: Vec<f64> = fixed_m.iter().map(|&v| v * temp_scale).collect();
            let mut recalib_opt: Option<Gbt> = None;
            let mut recalib_ga: Option<GuardrailAudit> = None;
            let mut final_base = damped.clone();

            if cfg.allow_fixed_stage1_concept_recalibration && x_concepts.rows > 0 {
                let n_fit = fit_mask.count();
                let concept_floor = 1u32.min(n_fit / 2);
                let concept_feats: Vec<u32> = (0..x_concepts.rows as u32)
                    .filter(|&f| {
                        let c = bits::and_count(x_concepts.row(f as usize), fit_mask.words());
                        c >= concept_floor
                            && c <= n_fit.saturating_sub(concept_floor)
                            && c > 0
                            && c < n_fit
                    })
                    .collect();
                if !concept_feats.is_empty() {
                    let recalib_params = GbtParams {
                        seed: cfg.seed.wrapping_add(503),
                        ..cfg.stage1_gbt
                    };
                    let raw_recalib = fit_stage2_stabilized_gbt(
                        x_concepts,
                        y,
                        &fit_mask,
                        &val_mask,
                        &concept_feats,
                        &recalib_params,
                        &damped,
                        cfg.stage2_logistic_hessian_floor,
                        cfg.stage2_min_child_samples,
                    );
                    let cand_margin = raw_recalib.margin_from(x_concepts, &damped);
                    let l0 = weighted_logistic_loss(y, &damped, &val_mask, &weight);
                    let l1 = weighted_logistic_loss(y, &cand_margin, &val_mask, &weight);
                    let p0: Vec<f64> = val_indices.iter().map(|&i| sigmoid(damped[i])).collect();
                    let p1: Vec<f64> = val_indices
                        .iter()
                        .map(|&i| sigmoid(cand_margin[i]))
                        .collect();
                    let m0 = binary_metrics(&val_truth, &p0, 0.5, true);
                    let m1 = binary_metrics(&val_truth, &p1, 0.5, true);
                    let (ga, ok) =
                        evaluate_guardrail(true, l0, l1, &m0, &m1, raw_recalib.trees.len(), cfg);
                    recalib_ga = Some(ga);
                    if ok {
                        final_base = cand_margin;
                        recalib_opt = Some(raw_recalib);
                    }
                }
            }
            let rt = recalib_opt.as_ref().map_or(0, |g| g.trees.len());
            (
                Stage1Model::FixedExternal {
                    temp_scale,
                    concept_recalib: recalib_opt,
                },
                temp_scale,
                rt,
                recalib_ga,
                final_base,
            )
        } else {
            let (s1, raw_base, _) = fit_stage1(x_concepts, y, &fit_mask, &val_mask, &weight, cfg);
            let temp_scale = if cfg.enable_stage1_temp_calibration && s1.complexity() > 0 {
                fit_stage1_temperature(&raw_base, y, &fit_mask, &weight)
            } else {
                1.0
            };
            let cal_base = if (temp_scale - 1.0).abs() > 1e-12 {
                raw_base.iter().map(|&v| v * temp_scale).collect()
            } else {
                raw_base
            };
            (s1, temp_scale, 0usize, None, cal_base)
        };

    // Guardrail baseline strictly evaluated on the calibrated frozen Stage-1 margin
    // so Stage 2 cannot claim credit for 1D temperature damping.
    let stage1_val_loss = weighted_logistic_loss(y, &base_margin, &val_mask, &weight);
    let val_s1_proba: Vec<f64> = val_indices
        .iter()
        .map(|&i| sigmoid(base_margin[i]))
        .collect();
    let val_s1_metrics: BinaryMetrics = binary_metrics(&val_truth, &val_s1_proba, 0.5, true);

    // 3. STAGE 2: Deduplicate residual patterns on `fit_mask` (keeping full exact map
    // for Stage 3) and evaluate within-cluster + dual-sided FWER collider + multi-study gates.
    let n_fit = fit_mask.count();
    let max_sup = n_fit.saturating_sub(cfg.min_support);
    let (unique_reps, exact_groups) =
        deduplicate_masked_rows(x_residual, fit_mask.words(), cfg.min_support, max_sup);

    let stage1_active = stage1.complexity() > 0;
    let gate_ctx = ResidualGateContext::new(
        y,
        &fit_mask,
        clusters,
        studies,
        &base_margin,
        &weight,
        stage1_active,
        cfg.stage2_logistic_hessian_floor,
    );

    // Multiple-testing-aware z-floor across M unique Stage-2 residual patterns, and
    // residual-active collider FWER denominator (`|within_cluster_z| >= 2.5`): applies full
    // M-scale multiplicity across large stamp banks (e.g., 1,000 stamps -> M_col = 1,000)
    // without needlessly penalizing genuine additive mechanisms buried in inert noise.
    let z_eff_single = if cfg.enable_multiple_testing_correction && !unique_reps.is_empty() {
        let m_f = unique_reps.len().max(1) as f64;
        let alpha = cfg.fwer_alpha.clamp(1e-9, 0.5);
        let z_mt = (2.0 * (2.0 * m_f / alpha).ln()).sqrt();
        cfg.min_cluster_z.max(z_mt)
    } else {
        cfg.min_cluster_z
    };
    let collider_m_single = unique_reps
        .par_iter()
        .filter(|&&f| {
            gate_ctx
                .within_cluster_z_only(x_residual.row(f as usize))
                .abs()
                >= 2.5
        })
        .count()
        .max(1);

    let single_audits: Vec<GateAudit> = unique_reps
        .par_iter()
        .map(|&f| {
            gate_ctx.evaluate_gate(
                f,
                feat_name(residual_names, f, "k31"),
                x_residual.row(f as usize),
                Some(z_eff_single),
                collider_m_single,
                None,
                cfg,
            )
        })
        .collect();

    let mut single_abs_z: FxHashMap<u32, f64> = FxHashMap::default();
    let mut passed_audits: Vec<GateAudit> = Vec::new();
    let mut quarantined_audits: Vec<GateAudit> = Vec::new();
    let mut audit_by_id: FxHashMap<u32, GateAudit> = FxHashMap::default();

    for audit in single_audits {
        single_abs_z.insert(audit.feature_id, audit.within_cluster_z.abs());
        if audit.passed {
            passed_audits.push(audit);
        } else if audit.naive_resid_z.abs() >= cfg.min_naive_z_for_quarantine_audit
            || audit.max_study_abs_z >= cfg.min_naive_z_for_quarantine_audit
        {
            quarantined_audits.push(audit);
        }
    }

    // Rank passing single residual features by |within_cluster_z| (deterministic tie-break).
    passed_audits.sort_by(|a, b| {
        b.within_cluster_z
            .abs()
            .total_cmp(&a.within_cluster_z.abs())
            .then_with(|| b.naive_resid_z.abs().total_cmp(&a.naive_resid_z.abs()))
            .then_with(|| a.feature_id.cmp(&b.feature_id))
    });
    passed_audits.truncate(cfg.residual_screen_limit);

    // Pairwise 2-feature non-additive interaction rescue (packed byte-LUT + post-additive IRLS).
    let rescued_interactions = discover_gated_interactions(
        x_residual,
        &unique_reps,
        &single_abs_z,
        &exact_groups,
        &gate_ctx,
        residual_names,
        cfg,
    );
    let n_interaction_candidates = rescued_interactions.len();

    let base_rows = x_residual.rows as u32;
    let mut interactions: Vec<InteractionSpec> = Vec::with_capacity(n_interaction_candidates);
    let mut x_gated = BitMatrix::with_cols(n);
    let mut gated_to_orig: Vec<u32> =
        Vec::with_capacity(passed_audits.len() + n_interaction_candidates);

    for audit in passed_audits {
        let orig_fid = audit.feature_id;
        x_gated.push_row(x_residual.row(orig_fid as usize));
        gated_to_orig.push(orig_fid);
        audit_by_id.insert(orig_fid, audit);
    }
    let passed_single_count = x_gated.rows;
    for (spec, row, audit) in rescued_interactions {
        let orig_fid = base_rows + interactions.len() as u32;
        x_gated.push_row(&row);
        gated_to_orig.push(orig_fid);
        interactions.push(spec);
        let mut audit = audit;
        audit.feature_id = orig_fid;
        audit_by_id.insert(orig_fid, audit);
    }

    // 4. STAGE 2 FIT via stabilized logistic residual GBT + Non-Regression Guardrail.
    let stage2_params = GbtParams {
        seed: cfg.seed.wrapping_add(1_000_003),
        ..cfg.stage2_gbt
    };
    let compact_features: Vec<u32> = (0..gated_to_orig.len() as u32).collect();
    let mut raw_stage2 = if compact_features.is_empty() {
        Gbt {
            base: 0.0,
            trees: Vec::new(),
            logistic: true,
        }
    } else {
        fit_stage2_stabilized_gbt_mapped(
            &x_gated,
            y,
            &fit_mask,
            &val_mask,
            &compact_features,
            Some(&gated_to_orig),
            &stage2_params,
            &base_margin,
            cfg.stage2_logistic_hessian_floor,
            cfg.stage2_min_child_samples,
        )
    };
    let raw_stage2_trees = raw_stage2.trees.len();
    let raw_rep_margin = if cfg.enable_bundle_consensus_inference && raw_stage2_trees > 0 {
        None
    } else {
        Some(raw_stage2.margin_from(&x_gated, &base_margin))
    };
    remap_gbt_features(&mut raw_stage2, &gated_to_orig);

    // 5. STAGE 3 PREP (strictly on `fit_mask`) + Guardrail Evaluation:
    // Expand equivalence and inference bundles for `raw_stage2` before running the
    // guardrail so acceptance and reported validation metrics judge the exact same
    // scoring function (bundle-consensus when enabled, rep-only otherwise) that is
    // stored in `final_margin`.
    let raw_s2_imp = raw_stage2.importance();
    let mut selected_s2: Vec<(u32, f64)> = raw_s2_imp
        .iter()
        .filter_map(|(&fid, &gain)| (gain > 0.0).then_some((fid, gain)))
        .collect();
    selected_s2.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut raw_candidate_bundles: Vec<EquivalenceBundle> = Vec::new();
    let mut raw_bundle_row_lookup: Vec<Vec<u64>> = Vec::new();
    let mut assigned_member_to_bundle: FxHashMap<u32, usize> = FxHashMap::default();
    let mut raw_stage2_bundles: Vec<InferenceBundle> = Vec::new();

    for (fid, gain) in selected_s2 {
        let Some(audit) = audit_by_id.get(&fid).cloned() else {
            continue;
        };
        let is_interaction = (fid as usize) >= x_residual.rows;
        let rep_row = resid_or_interaction_row(x_residual, &x_gated, passed_single_count, fid);
        // One scan down to the report floor gives the bundle's members and
        // the near ties under the bundle threshold.
        let similar = similar_rows(
            x_residual,
            &fit_mask,
            rep_row,
            residual_names,
            cfg.near_tie_report_floor.min(cfg.bundle_jaccard_threshold),
        );
        let mut near_tie_neighbors: Vec<BundleMember> = similar
            .iter()
            .filter(|m| m.feature_id != fid && m.jaccard_to_rep >= cfg.near_tie_report_floor)
            .cloned()
            .collect();
        near_tie_neighbors.sort_by(|a, b| {
            b.jaccard_to_rep
                .total_cmp(&a.jaccard_to_rep)
                .then_with(|| a.hamming_on_fit.cmp(&b.hamming_on_fit))
                .then_with(|| a.feature_id.cmp(&b.feature_id))
        });
        let members: Vec<BundleMember> = similar
            .into_iter()
            .filter(|m| m.exact_tie || m.jaccard_to_rep >= cfg.bundle_jaccard_threshold)
            .collect();

        if !is_interaction {
            let inf_members: Vec<(u32, bool)> = if members.is_empty() {
                vec![(fid, false)]
            } else {
                members
                    .iter()
                    .map(|m| (m.feature_id, m.complement))
                    .collect()
            };
            raw_stage2_bundles.push(InferenceBundle {
                split_feature_id: fid,
                members: inf_members,
            });
        }

        if !is_interaction && let Some(&existing_bid) = assigned_member_to_bundle.get(&fid) {
            raw_candidate_bundles[existing_bid].total_gain += gain;
            continue;
        }

        // If any member already belongs to a higher-gain bundle, merge into it.
        if !is_interaction
            && let Some(existing_bid) = members
                .iter()
                .find_map(|m| assigned_member_to_bundle.get(&m.feature_id).copied())
        {
            raw_candidate_bundles[existing_bid].total_gain += gain;
            for m in members {
                if let std::collections::hash_map::Entry::Vacant(unassigned) =
                    assigned_member_to_bundle.entry(m.feature_id)
                {
                    unassigned.insert(existing_bid);
                    if m.exact_tie {
                        raw_candidate_bundles[existing_bid].exact_tie_count += 1;
                    } else {
                        raw_candidate_bundles[existing_bid].near_tie_count += 1;
                    }
                    raw_candidate_bundles[existing_bid].total_members += 1;
                    raw_candidate_bundles[existing_bid].identifiable_single_locus = false;
                    raw_candidate_bundles[existing_bid].members.push(m);
                }
            }
            continue;
        }

        let bid = raw_candidate_bundles.len();
        let exact_tie_count = members.iter().filter(|m| m.exact_tie).count();
        let near_tie_count = members.len().saturating_sub(exact_tie_count);
        let total_members = if is_interaction {
            members.len().max(1)
        } else {
            members.len()
        };
        let bundle_kind = if is_interaction {
            BundleKind::InteractionBundle
        } else if total_members <= 1 {
            BundleKind::Singleton
        } else if exact_tie_count > 1 {
            BundleKind::ExactTieBundle
        } else {
            BundleKind::NearTieBundle
        };
        let at_or_above = |level: f64| {
            near_tie_neighbors
                .iter()
                .filter(|m| m.jaccard_to_rep >= level)
                .count()
        };
        let identifiable_single_locus =
            !is_interaction && total_members == 1 && at_or_above(cfg.near_tie_threshold) == 0;
        let near_tie_bands: Vec<NearTieBand> = NEAR_TIE_BANDS
            .iter()
            .map(|&min_jaccard| NearTieBand {
                min_jaccard,
                neighbors: at_or_above(min_jaccard),
                identifiable_single_locus: !is_interaction && at_or_above(min_jaccard) == 0,
            })
            .collect();

        for m in &members {
            assigned_member_to_bundle.insert(m.feature_id, bid);
        }
        raw_bundle_row_lookup.push(rep_row.to_vec());
        raw_candidate_bundles.push(EquivalenceBundle {
            bundle_id: bid,
            representative: fid,
            representative_name: audit.name.clone(),
            bundle_kind,
            identifiable_single_locus,
            near_tie_neighbors,
            near_tie_bands,
            total_members,
            exact_tie_count,
            near_tie_count,
            total_gain: gain,
            members,
            gate_audit: audit,
        });
    }

    // Build inference bundles for rescued pairwise interactions (left & right endpoints).
    let interaction_bundles: Vec<(SideMembers, SideMembers)> = interactions
        .iter()
        .map(|spec| {
            let lm: Vec<(u32, bool)> = find_bundle_members(
                x_residual,
                &fit_mask,
                x_residual.row(spec.left as usize),
                None,
                cfg,
            )
            .into_iter()
            .map(|m| (m.feature_id, m.complement))
            .collect();
            let rm: Vec<(u32, bool)> = find_bundle_members(
                x_residual,
                &fit_mask,
                x_residual.row(spec.right as usize),
                None,
                cfg,
            )
            .into_iter()
            .map(|m| (m.feature_id, m.complement))
            .collect();
            (
                if lm.is_empty() {
                    vec![(spec.left, false)]
                } else {
                    lm
                },
                if rm.is_empty() {
                    vec![(spec.right, false)]
                } else {
                    rm
                },
            )
        })
        .collect();

    // Evaluate the exact candidate margin that will be stored and deployed if accepted.
    let raw_final_margin = raw_rep_margin.unwrap_or_else(|| {
        eval_gbt_with_consensus(
            &raw_stage2,
            x_residual,
            &base_margin,
            &raw_stage2_bundles,
            &interactions,
            &interaction_bundles,
        )
    });
    let stage2_val_loss = weighted_logistic_loss(y, &raw_final_margin, &val_mask, &weight);
    let val_s2_proba: Vec<f64> = val_indices
        .iter()
        .map(|&i| sigmoid(raw_final_margin[i]))
        .collect();
    let val_s2_metrics = binary_metrics(&val_truth, &val_s2_proba, 0.5, true);

    let (guardrail, guardrail_accepted) = evaluate_guardrail(
        stage1_active,
        stage1_val_loss,
        stage2_val_loss,
        &val_s1_metrics,
        &val_s2_metrics,
        raw_stage2_trees,
        cfg,
    );
    let rollback_reason = guardrail.rollback_reason.clone();

    let (stage2, final_margin, candidate_bundles, bundle_row_lookup, stage2_bundles) =
        if guardrail_accepted {
            (
                raw_stage2,
                raw_final_margin,
                raw_candidate_bundles,
                raw_bundle_row_lookup,
                raw_stage2_bundles,
            )
        } else {
            if rollback_reason.is_some() {
                for (&fid, &gain) in &raw_s2_imp {
                    if gain > 0.0
                        && let Some(mut audit) = audit_by_id.get(&fid).cloned()
                    {
                        audit.passed = false;
                        audit
                            .quarantine_reasons
                            .push(QuarantineReason::GuardrailRollback);
                        quarantined_audits.push(audit);
                    }
                }
            }
            (
                Gbt {
                    base: 0.0,
                    trees: Vec::new(),
                    logistic: true,
                },
                base_margin.clone(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
            )
        };
    let final_proba: Vec<f64> = final_margin.iter().map(|&m| sigmoid(m)).collect();

    // 5a. Known concepts.
    let s1_imp = stage1.importance();
    let mut known_concept: Vec<ConceptAttribution> = s1_imp
        .iter()
        .filter(|&(_, &w)| w > 0.0)
        .map(|(&f, &w)| ConceptAttribution {
            feature_id: f,
            name: feat_name(concept_names, f, "concept"),
            importance: w,
        })
        .collect();
    known_concept.sort_by(|a, b| {
        b.importance
            .total_cmp(&a.importance)
            .then_with(|| a.feature_id.cmp(&b.feature_id))
    });
    let active_concept_ids: Vec<u32> = known_concept.iter().map(|c| c.feature_id).collect();

    // 5c. Quarantined bundles (high naive residual signal blocked by causal/study gates).
    quarantined_audits.sort_by(|a, b| {
        b.naive_resid_z
            .abs()
            .total_cmp(&a.naive_resid_z.abs())
            .then_with(|| a.feature_id.cmp(&b.feature_id))
    });
    // Cap serialized/tracked quarantined bundles to prevent O(N * Q) RAM/JSON
    // blowup on clonal bacterial cohorts while preserving the full count in
    // `stage2_quarantined_patterns`.
    let stage2_quarantined_patterns = quarantined_audits.len();
    quarantined_audits.truncate(128);
    let mut quarantined_bundles: Vec<QuarantinedBundle> = Vec::new();
    let mut seen_quarantined: FxHashSet<u32> = FxHashSet::default();
    let mut quarantined_rep_rows: Vec<(u32, Vec<u64>)> = Vec::new();
    for audit in quarantined_audits {
        let fid = audit.feature_id;
        if (fid as usize) < x_residual.rows && seen_quarantined.contains(&fid) {
            continue;
        }
        let rep_row = resid_or_interaction_row(x_residual, &x_gated, passed_single_count, fid);
        let members = if (fid as usize) < x_residual.rows {
            if quarantined_bundles.len() < 64 {
                find_bundle_members(x_residual, &fit_mask, rep_row, residual_names, cfg)
            } else {
                let grp = if let Some(v) = exact_groups.get(&fid) {
                    v.as_slice()
                } else {
                    std::slice::from_ref(&fid)
                };
                grp.iter()
                    .map(|&m| BundleMember {
                        feature_id: m,
                        name: feat_name(residual_names, m, "k31"),
                        jaccard_to_rep: 1.0,
                        agreement_on_fit: 1.0,
                        hamming_on_fit: 0,
                        exact_tie: true,
                        complement: false,
                    })
                    .collect()
            }
        } else {
            Vec::new()
        };
        for m in &members {
            seen_quarantined.insert(m.feature_id);
        }
        let exact_tie_count = members.iter().filter(|m| m.exact_tie).count();
        let total_members = members.len().max(1);
        quarantined_rep_rows.push((fid, rep_row.to_vec()));
        quarantined_bundles.push(QuarantinedBundle {
            representative: fid,
            representative_name: audit.name.clone(),
            total_members,
            exact_tie_count,
            members,
            gate_audit: audit,
        });
    }

    // 5d. Per-sample 4-bucket attribution.
    let margin_thresh = cfg.abstention_log_odds_threshold;
    let mut samples: Vec<SampleAttribution> = Vec::with_capacity(n);
    let mut counts_all = BucketCounts::default();
    let mut counts_test = BucketCounts::default();

    for i in 0..n {
        let s1 = base_margin[i];
        let fin = final_margin[i];
        let delta = fin - s1;
        let prob = final_proba[i];
        let in_train = train.contains(i);

        let active_concepts: Vec<u32> = active_concept_ids
            .iter()
            .copied()
            .filter(|&c| x_concepts.get(c as usize, i))
            .collect();
        let active_bundles: Vec<usize> = bundle_row_lookup
            .iter()
            .enumerate()
            .filter_map(|(bid, row)| bits::get(row, i).then_some(bid))
            .collect();
        let active_quarantined: Vec<u32> = quarantined_rep_rows
            .iter()
            .filter_map(|(fid, row)| bits::get(row, i).then_some(*fid))
            .collect();

        let bucket = if fin.abs() >= margin_thresh {
            let stage2_drove = delta.abs() > 1e-9
                && (s1.abs() < margin_thresh
                    || s1.signum() != fin.signum()
                    || delta.abs() >= s1.abs());
            if stage2_drove && !candidate_bundles.is_empty() {
                AttributionBucket::CandidateBundle
            } else if s1.abs() >= margin_thresh {
                AttributionBucket::KnownConcept
            } else {
                AttributionBucket::CandidateBundle
            }
        } else if !active_quarantined.is_empty() {
            AttributionBucket::Quarantined
        } else {
            AttributionBucket::AmbiguousAbstention
        };

        let predicted_resistant = match bucket {
            AttributionBucket::KnownConcept | AttributionBucket::CandidateBundle => {
                Some(fin >= 0.0)
            }
            AttributionBucket::AmbiguousAbstention | AttributionBucket::Quarantined => None,
        };

        counts_all.bump(bucket);
        if !in_train {
            counts_test.bump(bucket);
        }

        samples.push(SampleAttribution {
            sample_index: i,
            in_train,
            bucket,
            stage1_margin: s1,
            stage2_delta: delta,
            final_margin: fin,
            probability: prob,
            predicted_resistant,
            active_concepts,
            active_bundles,
            active_quarantined,
        });
    }

    let cluster_stratification_warning = if gate_ctx.has_multi_sample_clusters {
        None
    } else {
        let msg = "zero multi-sample clusters (size >= 2) in fit_mask; unstratified";
        Some(msg.to_string())
    };

    let report = DatasetAttributionReport {
        format: FORMAT.to_string(),
        near_tie_threshold: cfg.near_tie_threshold,
        stage1_model_kind: stage1.kind_name().to_string(),
        stage1_complexity: stage1.complexity(),
        stage1_collapsed: stage1.complexity() == 0,
        stage1_temp_scale,
        stage1_recalib_trees,
        stage1_recalib_guardrail,
        stage2_trees: stage2.trees.len(),
        bundle_consensus_enabled: cfg.enable_bundle_consensus_inference,
        fit_samples: fit_mask.count() as usize,
        val_samples: val_mask.count() as usize,
        test_samples: n - train.count() as usize,
        holdout_mode: holdout_mode.to_string(),
        stage2_unique_patterns: unique_reps.len(),
        stage2_gated_candidates: gated_to_orig.len(),
        stage2_interaction_candidates: n_interaction_candidates,
        stage2_quarantined_patterns,
        known_concept,
        candidate_bundle: candidate_bundles,
        ambiguous_abstention: AmbiguousSummary {
            abstained_samples_all: counts_all.ambiguous_abstention,
            abstained_samples_test: counts_test.ambiguous_abstention,
            guardrail_rolled_back: rollback_reason.is_some(),
            rollback_reason,
        },
        quarantined: quarantined_bundles,
        guardrail,
        sample_bucket_counts_all: counts_all,
        sample_bucket_counts_test: counts_test,
        cluster_stratification_warning,
    };

    Ok(StagedResidFit {
        stage1,
        stage1_temp_scale,
        stage2,
        interactions,
        stage2_bundles,
        interaction_bundles,
        bundle_consensus_enabled: cfg.enable_bundle_consensus_inference,
        stage1_margin: base_margin,
        final_margin,
        final_proba,
        report,
        samples,
    })
}

// ============================================================================
// Unit Tests: Zero Leakage, All 5 Failure Regimes, Post-Outcome Stamp, XOR
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn bits_from_fn(n: usize, mut f: impl FnMut(usize) -> bool) -> Bits {
        let mut b = Bits::zeros(n);
        for i in 0..n {
            if f(i) {
                b.insert(i);
            }
        }
        b
    }

    fn matrix_from_rows(rows: &[Vec<usize>], cols: usize) -> BitMatrix {
        let mut x = BitMatrix::with_cols(cols);
        for r in rows {
            x.push_row(Bits::from_indices(cols, r.iter().copied()).words());
        }
        x
    }

    fn push_bits(x: &mut BitMatrix, b: &Bits) {
        x.push_row(b.words());
    }

    #[test]
    fn the_hypergeometric_terms_are_the_counted_ones() {
        // 3 of 10 rows drawn, 4 marked: C(4,j) C(6,3-j) / C(10,3).
        let (lo, pmf) = hypergeometric_pmf(10, 4, 3);
        assert_eq!(lo, 0);
        for (got, want) in pmf.iter().zip([20.0, 60.0, 36.0, 4.0]) {
            assert!((got - want / 120.0).abs() < 1e-12, "{pmf:?}");
        }
        // 8 of 10 drawn, 7 marked: at least 5 marked rows are drawn.
        let (lo, pmf) = hypergeometric_pmf(10, 7, 8);
        assert_eq!((lo, pmf.len()), (5, 3));
        for (got, want) in pmf.iter().zip([21.0, 21.0, 3.0]) {
            assert!((got - want / 45.0).abs() < 1e-12, "{pmf:?}");
        }
    }

    /// The tail is the share of placements of the column's carriers, each
    /// lineage's carriers kept inside it, that hold at least as many marked
    /// rows: counted here over every placement of two lineages.
    #[test]
    fn the_exact_tail_is_the_share_of_within_lineage_placements() {
        let n = 13;
        let clusters: Vec<u32> = (0..n).map(|i| u32::from(i >= 6)).collect();
        let y = Bits::from_indices(n, [0, 1, 2, 6, 7, 8, 9]);
        // Stage 1 misses resistant rows 0, 1, 6 and 7: its margin there is
        // under 0. Rows 2, 8 and 9 it already calls resistant.
        let margin: Vec<f64> = (0..n)
            .map(|i| if [2, 8, 9].contains(&i) { 2.0 } else { -2.0 })
            .collect();
        let fit_mask = Bits::ones(n);
        let ctx = ResidualGateContext::new(
            &y,
            &fit_mask,
            &clusters,
            &vec![0; n],
            &margin,
            &vec![1.0; n],
            true,
            0.05,
        );
        // Two carriers in lineage 0 (6 rows, 2 marked) and three in lineage
        // 1 (7 rows, 2 marked); the column holds 1 + 2 marked rows.
        let column = Bits::from_indices(n, [0, 3, 6, 7, 10]);
        let marked = [0usize, 1, 6, 7];
        let (mut at_least, mut all) = (0u32, 0u32);
        for a in 0..6 {
            for b in a + 1..6 {
                for c in 6..13 {
                    for d in c + 1..13 {
                        for e in d + 1..13 {
                            let held = [a, b, c, d, e]
                                .iter()
                                .filter(|i| marked.contains(i))
                                .count();
                            all += 1;
                            at_least += u32::from(held >= 3);
                        }
                    }
                }
            }
        }
        assert_eq!(all, 15 * 35);
        let tail = ctx.exact_stratified_tail(column.words(), true);
        assert!(
            (tail - f64::from(at_least) / f64::from(all)).abs() < 1e-12,
            "{tail} against {at_least} of {all}"
        );
        // A column that lowers resistance is read against the susceptible
        // rows stage 1 calls resistant; there are none, so nothing can tell.
        assert_eq!(ctx.exact_stratified_tail(column.words(), false), 1.0);
    }

    /// A cause, one copy of it, and columns that lack 2, 4, 6 and 9 of its
    /// 60 carriers: Jaccard 1, 0.967, 0.933, 0.9 and 0.85 over all rows.
    fn near_tie_fixture(with_ties: bool) -> StagedResidFit {
        let mut rng = ChaCha8Rng::seed_from_u64(909);
        let n = 480;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = clusters.iter().map(|c| c % 4).collect();
        let cause = bits_from_fn(n, |i| i % 8 == 3);
        let y = bits_from_fn(n, |i| cause.contains(i) ^ rng.random_bool(0.03));
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &cause);
        if with_ties {
            push_bits(&mut xr, &cause);
            let carriers: Vec<usize> = cause.iter_ones().collect();
            for dropped in [2usize, 4, 6, 9] {
                let mut near = cause.clone();
                for &i in carriers
                    .iter()
                    .step_by(carriers.len() / dropped)
                    .take(dropped)
                {
                    near.remove(i);
                }
                push_bits(&mut xr, &near);
            }
        }
        for _ in 0..40 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        let cfg = StagedResidConfig {
            enable_interaction_rescue: false,
            ..Default::default()
        };
        fit(
            &xc,
            &xr,
            &y,
            &Bits::ones(n),
            &clusters,
            &studies,
            None,
            None,
            &cfg,
        )
        .unwrap()
    }

    #[test]
    fn near_ties_are_listed_by_similarity_and_block_a_single_locus_claim() {
        let res = near_tie_fixture(true);
        assert_eq!(res.report.near_tie_threshold, 0.80);
        let b = &res.report.candidate_bundle[0];
        assert!(!b.identifiable_single_locus);
        // Every one of the other five tied columns is listed, most similar first.
        let listed: Vec<u32> = b.near_tie_neighbors.iter().map(|m| m.feature_id).collect();
        let mut tied: Vec<u32> = (0..6).filter(|&f| f != b.representative).collect();
        tied.retain(|f| listed.contains(f));
        assert_eq!(tied.len(), 5, "{listed:?}");
        assert!(
            b.near_tie_neighbors
                .windows(2)
                .all(|w| w[0].jaccard_to_rep >= w[1].jaccard_to_rep)
        );
        assert!(
            b.near_tie_neighbors
                .iter()
                .all(|m| m.jaccard_to_rep >= 0.80)
        );
        // The bands count the neighbours at each level and never fall as
        // the level drops.
        let levels: Vec<f64> = b.near_tie_bands.iter().map(|x| x.min_jaccard).collect();
        assert_eq!(levels, NEAR_TIE_BANDS);
        for band in &b.near_tie_bands {
            let at = b
                .near_tie_neighbors
                .iter()
                .filter(|m| m.jaccard_to_rep >= band.min_jaccard)
                .count();
            assert_eq!(band.neighbors, at);
            assert_eq!(band.identifiable_single_locus, at == 0);
        }
        assert_eq!(b.near_tie_bands.last().unwrap().neighbors, 5);
        // Under the bundle threshold a near tie is listed and is no member.
        assert!(b.near_tie_neighbors.len() > b.members.len() - 1);
    }

    #[test]
    fn a_column_with_no_near_tie_keeps_its_single_locus_claim() {
        let res = near_tie_fixture(false);
        let b = &res.report.candidate_bundle[0];
        assert_eq!(b.representative, 0);
        assert!(b.identifiable_single_locus);
        assert!(b.near_tie_neighbors.is_empty());
        assert!(
            b.near_tie_bands
                .iter()
                .all(|x| x.neighbors == 0 && x.identifiable_single_locus)
        );
    }

    #[test]
    fn renumbering_moves_residual_rows_behind_the_concept_block() {
        let mut report = near_tie_fixture(true).report;
        let before: Vec<u32> = report.candidate_bundle[0]
            .near_tie_neighbors
            .iter()
            .map(|m| m.feature_id)
            .collect();
        let rep = report.candidate_bundle[0].representative;
        report.renumber(100);
        let b = &report.candidate_bundle[0];
        assert_eq!(b.representative, 100 + rep);
        assert_eq!(b.representative_name, format!("row_{}", 100 + rep));
        assert_eq!(b.gate_audit.feature_id, b.representative);
        let after: Vec<u32> = b.near_tie_neighbors.iter().map(|m| m.feature_id).collect();
        assert_eq!(after, before.iter().map(|f| 100 + f).collect::<Vec<_>>());
        assert!(
            b.members
                .iter()
                .all(|m| m.name == format!("row_{}", m.feature_id))
        );
    }

    #[test]
    fn zero_leakage_outside_train_mask() {
        let mut rng = ChaCha8Rng::seed_from_u64(777);
        let n = 320;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 20) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 80) as u32).collect();

        let c0 = bits_from_fn(n, |_| rng.random_bool(0.28));
        let u0 = bits_from_fn(n, |_| rng.random_bool(0.28));
        let u0_tie = u0.clone();
        let y = bits_from_fn(n, |i| {
            let r = c0.contains(i) || u0.contains(i);
            if rng.random_bool(0.03) { !r } else { r }
        });

        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &u0);
        push_bits(&mut xr, &u0_tie);
        for _ in 0..30 {
            let noise = bits_from_fn(n, |_| rng.random_bool(0.3));
            push_bits(&mut xr, &noise);
        }

        // Hold out clusters 12..16 as test.
        let train = bits_from_fn(n, |i| clusters[i] < 12);
        let cfg = StagedResidConfig::default();

        let fit_a = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();

        // Mutate EVERYTHING outside `train`: flip y, flip residual bits, alter cluster/study IDs.
        let mut y_corrupt = y.clone();
        let mut clusters_corrupt = clusters.clone();
        let mut studies_corrupt = studies.clone();
        let mut xr_corrupt = xr.clone();
        for i in 0..n {
            if !train.contains(i) {
                if y_corrupt.contains(i) {
                    y_corrupt.remove(i);
                } else {
                    y_corrupt.insert(i);
                }
                clusters_corrupt[i] = 999;
                studies_corrupt[i] = 888;
            }
        }
        // Flip every test bit of residual row 1 (which is an exact tie of row 0 on train!).
        let w = xr_corrupt.words;
        for i in 0..n {
            if !train.contains(i) {
                xr_corrupt.data[w + (i >> 6)] ^= 1u64 << (i & 63);
            }
        }

        let fit_b = fit(
            &xc,
            &xr_corrupt,
            &y_corrupt,
            &train,
            &clusters_corrupt,
            &studies_corrupt,
            None,
            None,
            &cfg,
        )
        .unwrap();

        assert_eq!(fit_a.stage1.complexity(), fit_b.stage1.complexity());
        assert_eq!(fit_a.stage2.trees.len(), fit_b.stage2.trees.len());
        assert_eq!(
            fit_a.report.candidate_bundle.len(),
            fit_b.report.candidate_bundle.len()
        );
        for (ba, bb) in fit_a
            .report
            .candidate_bundle
            .iter()
            .zip(&fit_b.report.candidate_bundle)
        {
            assert_eq!(ba.representative, bb.representative);
            assert_eq!(ba.total_members, bb.total_members);
            assert_eq!(ba.exact_tie_count, bb.exact_tie_count);
            assert!((ba.total_gain - bb.total_gain).abs() < 1e-12);
        }
        for i in train.iter_ones() {
            assert_eq!(
                fit_a.stage1_margin[i].to_bits(),
                fit_b.stage1_margin[i].to_bits()
            );
            assert_eq!(
                fit_a.final_margin[i].to_bits(),
                fit_b.final_margin[i].to_bits()
            );
        }
    }

    #[test]
    fn regime1_known_concept_ceiling_keeps_zero_residual_trees() {
        let mut rng = ChaCha8Rng::seed_from_u64(101);
        let n = 360;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 20) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 90) as u32).collect();

        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let c1 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let y = bits_from_fn(n, |i| {
            let r = c0.contains(i) || c1.contains(i);
            if rng.random_bool(0.03) { !r } else { r }
        });

        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        push_bits(&mut xc, &c1);

        let mut xr = BitMatrix::with_cols(n);
        for _ in 0..120 {
            let noise = bits_from_fn(n, |_| rng.random_bool(0.3));
            push_bits(&mut xr, &noise);
        }

        let train = bits_from_fn(n, |i| clusters[i] < 14);
        let cfg = StagedResidConfig::default();
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();

        assert!(res.stage1.complexity() > 0);
        assert_eq!(res.stage2.trees.len(), 0);
        assert_eq!(res.stage1_margin, res.final_margin);
        assert!(res.report.candidate_bundle.is_empty());
        assert!(res.report.sample_bucket_counts_test.known_concept > 0);
    }

    #[test]
    fn regime2_exact_and_near_tie_passenger_bundle_detected_honestly() {
        let mut rng = ChaCha8Rng::seed_from_u64(202);
        let n = 400;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 25) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 100) as u32).collect();

        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let plasmid = bits_from_fn(n, |_| rng.random_bool(0.28));
        let y = bits_from_fn(n, |i| {
            let r = c0.contains(i) || plasmid.contains(i);
            if rng.random_bool(0.02) { !r } else { r }
        });

        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);

        // 1 causal + 19 exact-tie passengers + 2 near-tie passengers (2 bit flips out of 400).
        let mut xr = BitMatrix::with_cols(n);
        for _ in 0..20 {
            push_bits(&mut xr, &plasmid);
        }
        for flip_base in [10usize, 40usize] {
            let mut near = plasmid.clone();
            for offset in 0..2 {
                let idx = flip_base + offset;
                if near.contains(idx) {
                    near.remove(idx);
                } else {
                    near.insert(idx);
                }
            }
            push_bits(&mut xr, &near);
        }
        for _ in 0..80 {
            let noise = bits_from_fn(n, |_| rng.random_bool(0.25));
            push_bits(&mut xr, &noise);
        }

        let train = bits_from_fn(n, |i| clusters[i] < 12);
        let cfg = StagedResidConfig::default();
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();

        assert!(
            !res.stage2.trees.is_empty(),
            "Stage 2 must rescue the plasmid"
        );
        assert_eq!(res.report.candidate_bundle.len(), 1);
        let b = &res.report.candidate_bundle[0];
        assert!(!b.identifiable_single_locus);
        assert_eq!(b.bundle_kind, BundleKind::ExactTieBundle);
        assert_eq!(b.exact_tie_count, 20);
        assert!(
            b.total_members >= 22,
            "expected 20 exact + 2 near ties, got {}",
            b.total_members
        );
        assert!(res.report.sample_bucket_counts_test.candidate_bundle > 0);
        // Verify JSON serialization round-trip works cleanly.
        let json = res.to_json_pretty().unwrap();
        assert!(json.contains("\"candidate_bundle\""));
        assert!(json.contains("\"known_concept\""));
        assert!(json.contains("\"identifiable_single_locus\": false"));
    }

    #[test]
    fn regime4_quarantines_single_study_mirage_and_post_outcome_stamp() {
        let mut rng = ChaCha8Rng::seed_from_u64(404);
        let n = 480;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 120) as u32).collect();

        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        // Unexplained latent resistance (no generalizable k31 feature in xr).
        let unmodeled = bits_from_fn(n, |_| rng.random_bool(0.22));
        let y = bits_from_fn(n, |i| c0.contains(i) || unmodeled.contains(i));

        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);

        let mut xr = BitMatrix::with_cols(n);
        // Row 0: Single-study mirage in study 0 ONLY (tracks unmodeled resistance in study 0).
        let mirage = bits_from_fn(n, |i| {
            if studies[i] == 0 {
                if unmodeled.contains(i) && !c0.contains(i) {
                    rng.random_bool(0.95)
                } else {
                    rng.random_bool(0.05)
                }
            } else {
                rng.random_bool(0.05)
            }
        });
        push_bits(&mut xr, &mirage);

        // Row 1: Pure post-outcome collider stamp (`C -> Y -> P`), replicated across ALL 4 studies
        // and polymorphic within ALL 16 clades! Only collider explaining-away check blocks it!
        let stamp = bits_from_fn(n, |i| {
            if y.contains(i) {
                rng.random_bool(0.80)
            } else {
                rng.random_bool(0.05)
            }
        });
        push_bits(&mut xr, &stamp);

        // Background noise rows.
        for _ in 0..40 {
            let noise = bits_from_fn(n, |_| rng.random_bool(0.25));
            push_bits(&mut xr, &noise);
        }

        // Train on 3 clusters from each study so all 4 studies are present in training.
        let train = bits_from_fn(n, |i| clusters[i] % 4 != 3);
        let cfg = StagedResidConfig::default();
        let names: Vec<String> = (0..xr.rows)
            .map(|r| match r {
                0 => "single_study_mirage".to_string(),
                1 => "post_outcome_stamp".to_string(),
                _ => format!("noise_{r}"),
            })
            .collect();
        let res = fit(
            &xc,
            &xr,
            &y,
            &train,
            &clusters,
            &studies,
            None,
            Some(&names),
            &cfg,
        )
        .unwrap();

        assert_eq!(
            res.stage2.trees.len(),
            0,
            "neither single-study mirage nor post-outcome stamp may enter Stage 2"
        );
        let q_mirage = res
            .report
            .quarantined
            .iter()
            .find(|q| q.representative == 0)
            .expect("mirage must appear in quarantined audit");
        assert!(
            q_mirage
                .gate_audit
                .quarantine_reasons
                .contains(&QuarantineReason::SingleStudyMirage)
        );
        let q_stamp = res
            .report
            .quarantined
            .iter()
            .find(|q| q.representative == 1)
            .expect("post-outcome stamp must appear in quarantined audit");
        assert!(
            q_stamp
                .gate_audit
                .quarantine_reasons
                .contains(&QuarantineReason::ColliderExplainingAwayFailed)
        );
    }

    #[test]
    fn regime6_rescues_pure_2feature_xor_where_raw_gbt_returns_null() {
        let mut rng = ChaCha8Rng::seed_from_u64(606);
        let n = 480;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 120) as u32).collect();

        // Exactly balanced 4 cells per cluster so marginal single-split gain == 0!
        let mut f0_idx = Vec::new();
        let mut f1_idx = Vec::new();
        let mut y_idx = Vec::new();
        for i in 0..n {
            let cell = i % 4;
            let a = (cell & 1) == 1;
            let b = (cell & 2) == 2;
            if a {
                f0_idx.push(i);
            }
            if b {
                f1_idx.push(i);
            }
            let r = a ^ b;
            let flipped = if rng.random_bool(0.02) { !r } else { r };
            if flipped {
                y_idx.push(i);
            }
        }
        let y = Bits::from_indices(n, y_idx);

        // Uninformative concept matrix.
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &bits_from_fn(n, |_| rng.random_bool(0.3)));

        let mut xr = matrix_from_rows(&[f0_idx, f1_idx], n);
        for _ in 0..40 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }

        let train = bits_from_fn(n, |i| clusters[i] < 12);
        let test = train.not();

        // Confirm raw GRM `gbt::fit` fails / struggles near chance on balanced XOR.
        let (fit_m, val_m) =
            tuning_holdout(&train, &y, Some(&clusters), "cluster", 0.2, 42).unwrap();
        let all_feats: Vec<u32> = (0..xr.rows as u32).collect();
        let raw = gbt::fit(
            &xr,
            &Objective::Logistic { y: &y },
            &fit_m,
            &val_m,
            &all_feats,
            &GbtParams {
                colsample: 1.0,
                ..Default::default()
            },
        );
        let raw_proba = raw.predict_proba(&xr);
        let test_idx: Vec<usize> = test.iter_ones().collect();
        let test_y: Vec<bool> = test_idx.iter().map(|&i| y.contains(i)).collect();
        let raw_test_p: Vec<f64> = test_idx.iter().map(|&i| raw_proba[i]).collect();
        let raw_m = binary_metrics(&test_y, &raw_test_p, 0.5, true);
        assert!(
            raw_m.balanced_accuracy < 0.65,
            "raw GBT should fail balanced XOR, got bacc={}",
            raw_m.balanced_accuracy
        );

        // Now run Staged Binary Residual + Pairwise Interaction Rescue.
        let cfg = StagedResidConfig::default();
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        let staged_test_p: Vec<f64> = test_idx.iter().map(|&i| res.final_proba[i]).collect();
        let staged_m = binary_metrics(&test_y, &staged_test_p, 0.5, true);

        assert!(!res.stage2.trees.is_empty());
        assert!(res.interactions.iter().any(|s| s.op == PairOp::Xor
            && ((s.left == 0 && s.right == 1) || (s.left == 1 && s.right == 0))));
        assert!(
            staged_m.balanced_accuracy >= 0.93,
            "staged XOR rescue must achieve high test balanced accuracy, got {}",
            staged_m.balanced_accuracy
        );
    }

    #[test]
    fn stage1_l2_logistic_and_auto_work_cleanly() {
        let mut rng = ChaCha8Rng::seed_from_u64(808);
        let n = 320;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 20) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 80) as u32).collect();
        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let c1 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let y = bits_from_fn(n, |i| {
            let r = c0.contains(i) || c1.contains(i);
            if rng.random_bool(0.04) { !r } else { r }
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        push_bits(&mut xc, &c1);
        let mut xr = BitMatrix::with_cols(n);
        for _ in 0..20 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        let train = bits_from_fn(n, |i| clusters[i] < 12);

        for kind in [Stage1ModelKind::L2Logistic, Stage1ModelKind::Auto] {
            let cfg = StagedResidConfig {
                stage1_kind: kind,
                ..Default::default()
            };
            let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
            let test_idx: Vec<usize> = train.not().iter_ones().collect();
            let test_y: Vec<bool> = test_idx.iter().map(|&i| y.contains(i)).collect();
            let test_p: Vec<f64> = test_idx.iter().map(|&i| res.final_proba[i]).collect();
            let m = binary_metrics(&test_y, &test_p, 0.5, true);
            assert!(
                m.balanced_accuracy > 0.90,
                "stage1 kind {kind:?} expected >0.90 bacc, got {}",
                m.balanced_accuracy
            );
        }
    }

    #[test]
    fn clonal_distractors_are_quarantined_as_clade_confounded() {
        let mut rng = ChaCha8Rng::seed_from_u64(303);
        let n = 480;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 120) as u32).collect();

        // Clades 0..8 high-R (unexplained by concepts), clades 8..16 low-R.
        // Clonal markers are constant within every clade (up to 1% error), so
        // naive_resid_z is huge (>8) while within_cluster_z ~ 0 -> CladeConfounded!
        let y = bits_from_fn(n, |i| {
            rng.random_bool(if clusters[i] < 8 { 0.80 } else { 0.15 })
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &bits_from_fn(n, |_| rng.random_bool(0.2)));
        let mut xr = BitMatrix::with_cols(n);
        for _ in 0..10 {
            push_bits(
                &mut xr,
                &bits_from_fn(n, |i| (clusters[i] < 8) ^ rng.random_bool(0.01)),
            );
        }
        let train = bits_from_fn(n, |i| clusters[i] % 4 != 3);
        let cfg = StagedResidConfig::default();
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert_eq!(res.stage2.trees.len(), 0);
        assert!(
            res.report.quarantined.iter().any(|q| q
                .gate_audit
                .quarantine_reasons
                .contains(&QuarantineReason::CladeConfounded)),
            "clonal distractors must be quarantined with CladeConfounded"
        );
    }

    #[test]
    fn non_regression_guardrail_rolls_back_when_val_gain_insufficient() {
        let mut rng = ChaCha8Rng::seed_from_u64(909);
        let n = 400;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 25) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 100) as u32).collect();
        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let u0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let y = bits_from_fn(n, |i| c0.contains(i) || u0.contains(i));
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &u0);
        let train = bits_from_fn(n, |i| clusters[i] < 12);

        // Set an impossibly strict min_val_loss_gain so raw Stage 2 fits trees
        // but the guardrail MUST roll back to 0 trees and preserve Stage 1 bit-for-bit!
        let cfg = StagedResidConfig {
            min_val_loss_gain: 10.0,
            ..Default::default()
        };
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert!(res.report.guardrail.stage2_raw_trees > 0);
        assert!(!res.report.guardrail.accepted);
        assert!(res.report.ambiguous_abstention.guardrail_rolled_back);
        assert_eq!(res.stage2.trees.len(), 0);
        assert_eq!(res.stage1_margin, res.final_margin);
        assert!(res.report.quarantined.iter().any(|q| {
            q.gate_audit
                .quarantine_reasons
                .contains(&QuarantineReason::GuardrailRollback)
        }));
    }

    #[test]
    fn residual_xor_on_top_of_active_concept_passes_explaining_away_and_rescues() {
        let mut rng = ChaCha8Rng::seed_from_u64(707);
        let n = 480;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 120) as u32).collect();

        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let mut f0 = Bits::zeros(n);
        let mut f1 = Bits::zeros(n);
        let mut y = Bits::zeros(n);
        for i in 0..n {
            let cell = i % 4;
            let a = (cell & 1) == 1;
            let b = (cell & 2) == 2;
            if a {
                f0.insert(i);
            }
            if b {
                f1.insert(i);
            }
            let r = c0.contains(i) || (a ^ b);
            let label = if rng.random_bool(0.02) { !r } else { r };
            if label {
                y.insert(i);
            }
        }
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &f0);
        push_bits(&mut xr, &f1);
        for _ in 0..30 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.4)));
        }

        let train = bits_from_fn(n, |i| clusters[i] < 12);
        let test = train.not();
        let cfg = StagedResidConfig::default();
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();

        assert!(
            res.stage1.complexity() > 0,
            "Stage 1 must fit known concept c0"
        );
        assert!(
            !res.stage2.trees.is_empty(),
            "Stage 2 must rescue residual XOR on top of c0"
        );
        assert!(res.interactions.iter().any(|s| s.op == PairOp::Xor
            && ((s.left == 0 && s.right == 1) || (s.left == 1 && s.right == 0))));
        let test_idx: Vec<usize> = test.iter_ones().collect();
        let test_y: Vec<bool> = test_idx.iter().map(|&i| y.contains(i)).collect();
        let s1_p: Vec<f64> = test_idx
            .iter()
            .map(|&i| sigmoid(res.stage1_margin[i]))
            .collect();
        let s2_p: Vec<f64> = test_idx.iter().map(|&i| res.final_proba[i]).collect();
        let m1 = binary_metrics(&test_y, &s1_p, 0.5, true);
        let m2 = binary_metrics(&test_y, &s2_p, 0.5, true);
        assert!(
            m2.balanced_accuracy > m1.balanced_accuracy + 0.25 && m2.balanced_accuracy > 0.90,
            "residual XOR must strongly lift test bacc: s1={} s2={}",
            m1.balanced_accuracy,
            m2.balanced_accuracy
        );
    }

    #[test]
    fn student_t_one_sided_p_matches_known_quantiles() {
        // df = 1 (Cauchy): P(T_1 >= 1.0) = 0.25
        let p_c = student_t_one_sided_p(1.0, 1.0);
        assert!((p_c - 0.25).abs() < 1e-10, "Cauchy p={p_c}");
        // df = 2: exact P(T_2 >= t) = 0.5 * (1 - t / sqrt(2 + t^2))
        let t2 = 2.0_f64.sqrt();
        let exact_df2 = 0.5 * (1.0 - t2 / (2.0 + t2 * t2).sqrt());
        let p_2 = student_t_one_sided_p(t2, 2.0);
        assert!(
            (p_2 - exact_df2).abs() < 1e-10,
            "df=2 p={p_2} exact={exact_df2}"
        );
        // Large df normal limit: P(Z >= 1.9599639845) = 0.025
        let p_n = student_t_one_sided_p(1.959_963_984_5, 100_000.0);
        assert!((p_n - 0.025).abs() < 1e-5, "normal limit p={p_n}");
        // Extreme tail stays finite and strictly positive / non-NaN
        let p_ext = student_t_one_sided_p(5.0, 200.0);
        assert!(p_ext > 1e-8 && p_ext < 1e-5, "extreme tail p={p_ext}");
    }

    #[test]
    fn hessian_veto_cured_at_margin_8_and_6() {
        let mut rng = ChaCha8Rng::seed_from_u64(2026);
        let nf = 1200usize;
        let nv = 600usize;
        let nt = 1200usize;
        let n = nf + nv + nt;
        let fit_mask = bits_from_fn(n, |i| i < nf);
        let val_mask = bits_from_fn(n, |i| i >= nf && i < nf + nv);
        let train_mask = bits_from_fn(n, |i| i < nf + nv);
        let test_mask = train_mask.not();
        let clusters: Vec<u32> = (0..n).map(|i| (i % 20) as u32).collect();
        let studies: Vec<u32> = clusters.iter().map(|&c| c % 4).collect();

        let c: Vec<bool> = (0..n).map(|_| rng.random_bool(0.30)).collect();
        let s: Vec<bool> = (0..n)
            .map(|i| rng.random_bool(if c[i] { 0.35 } else { 0.05 }))
            .collect();
        let y = bits_from_fn(n, |i| {
            let p = if c[i] {
                if s[i] { 0.05 } else { 0.95 }
            } else {
                0.05
            };
            rng.random_bool(p)
        });
        let mut xc = BitMatrix::with_cols(n);
        xc.push_row(bits_from_fn(n, |i| c[i]).words());
        let mut xr = BitMatrix::with_cols(n);
        xr.push_row(bits_from_fn(n, |i| s[i]).words());
        for _ in 0..80 {
            xr.push_row(bits_from_fn(n, |_| rng.random_bool(0.25)).words());
        }
        let feats: Vec<u32> = (0..xr.rows as u32).collect();
        let sub_te: Vec<usize> = test_mask.iter_ones().filter(|&i| c[i] && s[i]).collect();

        for &m_val in &[6.0, 8.0] {
            let base: Vec<f64> = (0..n).map(|i| if c[i] { m_val } else { -m_val }).collect();
            let p = StagedResidConfig::default().stage2_gbt;
            // (a) Hessian-floor-only (no temp rescaling) grows trees even at M=8!
            let g_floor = fit_stage2_stabilized_gbt(
                &xr, &y, &fit_mask, &val_mask, &feats, &p, &base, 0.05, 5,
            );
            assert!(
                !g_floor.trees.is_empty(),
                "Hessian-floor booster must not veto at M={m_val}"
            );
            let m_floor = g_floor.margin_from(&xr, &base);
            let fpf_floor = sub_te.iter().filter(|&&i| m_floor[i] <= 0.0).count() as f64
                / sub_te.len().max(1) as f64;
            assert!(
                fpf_floor > 0.65,
                "Hessian-floor booster at M={m_val} should fix >65% FPs, got {fpf_floor}"
            );

            // (b) Full v2 `fit_from_fixed_stage1` (temp damping + Hessian floor, BalancedUtility)
            let cfg = StagedResidConfig {
                allow_fixed_stage1_concept_recalibration: false,
                guardrail_policy: GuardrailPolicy::balanced_default(),
                ..Default::default()
            };
            let fit_v2 = fit_from_fixed_stage1(
                &xc,
                &xr,
                &base,
                &y,
                &train_mask,
                &clusters,
                &studies,
                None,
                None,
                &cfg,
            )
            .unwrap();
            assert!(
                fit_v2.stage1_temp_scale < 0.5,
                "M={m_val} should damp temperature"
            );
            assert!(!fit_v2.stage2.trees.is_empty());
            let fpf_v2 = sub_te
                .iter()
                .filter(|&&i| fit_v2.final_margin[i] <= 0.0)
                .count() as f64
                / sub_te.len().max(1) as f64;
            assert!(
                fpf_v2 > 0.90,
                "full v2 at M={m_val} should fix >90% FPs, got {fpf_v2}"
            );
        }
    }

    #[test]
    fn fixed_overcall_rule_recalibrated_at_m8_without_clonal_drowning() {
        let mut rng = ChaCha8Rng::seed_from_u64(3030);
        let n = 1200usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 40) as u32).collect();
        let studies: Vec<u32> = clusters.iter().map(|&c| c % 4).collect();
        let train = bits_from_fn(n, |i| clusters[i] < 20);
        let test = train.not();

        // 2 causal concepts + 6 non-causal over-calling concepts; 100 clonal distractors.
        let mut xc = BitMatrix::with_cols(n);
        let mut causal = vec![false; n];
        let mut any_c = vec![false; n];
        for j in 0..8 {
            let b = bits_from_fn(n, |_| rng.random_bool(0.15));
            for i in b.iter_ones() {
                any_c[i] = true;
                if j < 2 {
                    causal[i] = true;
                }
            }
            xc.push_row(b.words());
        }
        let y = bits_from_fn(n, |i| causal[i] ^ rng.random_bool(0.03));
        let mut xr = BitMatrix::with_cols(n);
        for k in 0..100 {
            let home_mod = (k % 5) as u32;
            let b = bits_from_fn(n, |i| (clusters[i] % 5 == home_mod) ^ rng.random_bool(0.02));
            xr.push_row(b.words());
        }
        let rule_m8: Vec<f64> = any_c.iter().map(|&a| if a { 8.0 } else { -8.0 }).collect();

        let cfg = StagedResidConfig {
            guardrail_policy: GuardrailPolicy::balanced_default(),
            ..Default::default()
        };
        let fit_v2 = fit_from_fixed_stage1(
            &xc, &xr, &rule_m8, &y, &train, &clusters, &studies, None, None, &cfg,
        )
        .unwrap();
        assert!(
            fit_v2.report.stage1_recalib_trees > 0,
            "Stage-1.5 concept recalibration must fix M=8 over-calling rule; temp={} recalib_ga={:?}",
            fit_v2.stage1_temp_scale,
            fit_v2.report.stage1_recalib_guardrail
        );
        assert_eq!(
            fit_v2.stage2.trees.len(),
            0,
            "Stage 2 must keep 0 clonal distractor trees"
        );
        let test_idx: Vec<usize> = test.iter_ones().collect();
        let ty: Vec<bool> = test_idx.iter().map(|&i| y.contains(i)).collect();
        let p_rule: Vec<f64> = test_idx.iter().map(|&i| sigmoid(rule_m8[i])).collect();
        let p_v2: Vec<f64> = test_idx.iter().map(|&i| fit_v2.final_proba[i]).collect();
        let m_rule = binary_metrics(&ty, &p_rule, 0.5, true);
        let m_v2 = binary_metrics(&ty, &p_v2, 0.5, true);
        assert!(
            m_v2.balanced_accuracy > m_rule.balanced_accuracy + 0.15
                && m_v2.balanced_accuracy > 0.90,
            "rule BA={} -> v2 BA={}",
            m_rule.balanced_accuracy,
            m_v2.balanced_accuracy
        );
    }

    #[test]
    fn additive_control_rejects_false_interactions_while_skewed_xor_rescues() {
        let mut rng = ChaCha8Rng::seed_from_u64(5050);
        let n = 1600usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i % 20) as u32).collect();
        let studies: Vec<u32> = clusters.iter().map(|&c| c % 5).collect();
        let train = bits_from_fn(n, |i| i < 1200);
        let test = train.not();

        // (a) Pure additive log-odds control: must admit 0 false interactions!
        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let f0 = bits_from_fn(n, |_| rng.random_bool(0.50));
        let f1 = bits_from_fn(n, |_| rng.random_bool(0.50));
        let y_add = bits_from_fn(n, |i| {
            let eta = -2.0
                + if c0.contains(i) { 3.0 } else { 0.0 }
                + if f0.contains(i) { 1.5 } else { 0.0 }
                + if f1.contains(i) { 1.5 } else { 0.0 };
            rng.random_bool(sigmoid(eta))
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &f0);
        push_bits(&mut xr, &f1);
        for _ in 0..100 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.4)));
        }
        let cfg = StagedResidConfig::default();
        let res_add = fit(
            &xc, &xr, &y_add, &train, &clusters, &studies, None, None, &cfg,
        )
        .unwrap();
        assert!(
            res_add.interactions.is_empty(),
            "pure additive control must admit 0 false interactions, got {:?}",
            res_add.interactions
        );

        // (b) Skewed residual XOR (p=0.35) behind 500 higher-variance noise cols: must rescue XOR!
        let g0 = bits_from_fn(n, |_| rng.random_bool(0.35));
        let g1 = bits_from_fn(n, |_| rng.random_bool(0.35));
        let y_xor = bits_from_fn(n, |i| {
            let r = c0.contains(i) || (g0.contains(i) ^ g1.contains(i));
            if rng.random_bool(0.04) { !r } else { r }
        });
        let mut xr2 = BitMatrix::with_cols(n);
        push_bits(&mut xr2, &g0);
        push_bits(&mut xr2, &g1);
        for _ in 0..500 {
            push_bits(&mut xr2, &bits_from_fn(n, |_| rng.random_bool(0.50)));
        }
        let res_xor = fit(
            &xc, &xr2, &y_xor, &train, &clusters, &studies, None, None, &cfg,
        )
        .unwrap();
        assert!(
            res_xor.interactions.iter().any(|s| {
                s.op == PairOp::Xor
                    && ((s.left == 0 && s.right == 1) || (s.left == 1 && s.right == 0))
            }),
            "skewed p=0.35 residual XOR behind 500 p=0.50 noise cols must be rescued"
        );
        let test_idx: Vec<usize> = test.iter_ones().collect();
        let ty: Vec<bool> = test_idx.iter().map(|&i| y_xor.contains(i)).collect();
        let tp: Vec<f64> = test_idx.iter().map(|&i| res_xor.final_proba[i]).collect();
        let m = binary_metrics(&ty, &tp, 0.5, true);
        assert!(
            m.balanced_accuracy > 0.90,
            "skewed residual XOR test BA should exceed 0.90, got {}",
            m.balanced_accuracy
        );
    }

    #[test]
    fn collider_multiplicity_blocks_1000_stamps_and_dual_sided_rescues_synergy() {
        let mut rng = ChaCha8Rng::seed_from_u64(8080);
        let n = 600usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 150) as u32).collect();
        let train = bits_from_fn(n, |i| clusters[i] % 5 != 4);

        // (a) 1,000 independent post-outcome stamps -> 0 admitted!
        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let unmod = bits_from_fn(n, |_| rng.random_bool(0.22));
        let y_stamp = bits_from_fn(n, |i| c0.contains(i) || unmod.contains(i));
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr_stamps = BitMatrix::with_cols(n);
        for _ in 0..1000 {
            let row = bits_from_fn(n, |i| {
                rng.random_bool(if y_stamp.contains(i) { 0.80 } else { 0.05 })
            });
            push_bits(&mut xr_stamps, &row);
        }
        let cfg_no_int = StagedResidConfig {
            enable_interaction_rescue: false,
            ..Default::default()
        };
        let res_stamps = fit(
            &xc,
            &xr_stamps,
            &y_stamp,
            &train,
            &clusters,
            &studies,
            None,
            None,
            &cfg_no_int,
        )
        .unwrap();
        assert_eq!(
            res_stamps.report.stage2_gated_candidates, 0,
            "FWER-adjusted dual-sided collider gate must block 1,000 post-outcome stamps"
        );
        assert_eq!(res_stamps.stage2.trees.len(), 0);

        // (b) True synergistic `C AND U` modifier -> rescued via Y=0 explaining-away!
        let c_syn = bits_from_fn(n, |_| rng.random_bool(0.50));
        let u_syn = bits_from_fn(n, |_| rng.random_bool(0.35));
        let y_syn = bits_from_fn(n, |i| {
            let p = if c_syn.contains(i) {
                if u_syn.contains(i) { 0.95 } else { 0.40 }
            } else {
                0.05
            };
            rng.random_bool(p)
        });
        let mut xc_syn = BitMatrix::with_cols(n);
        push_bits(&mut xc_syn, &c_syn);
        let mut xr_syn = BitMatrix::with_cols(n);
        push_bits(&mut xr_syn, &u_syn);
        for _ in 0..40 {
            push_bits(&mut xr_syn, &bits_from_fn(n, |_| rng.random_bool(0.30)));
        }
        let cfg_syn = StagedResidConfig::default();
        let res_syn = fit(
            &xc_syn, &xr_syn, &y_syn, &train, &clusters, &studies, None, None, &cfg_syn,
        )
        .unwrap();
        assert!(
            res_syn.report.candidate_bundle.iter().any(|b| b
                .members
                .iter()
                .any(|m| m.feature_id == 0)
                && b.gate_audit.explaining_away_side.as_deref() == Some("y0")),
            "synergistic C AND U modifier must be admitted via Y=0 explaining-away"
        );
    }

    #[test]
    fn bundle_consensus_recovers_40pct_external_ld_drift() {
        let mut rng = ChaCha8Rng::seed_from_u64(8383);
        let n = 640usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 40) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 160) as u32).collect();
        let train = bits_from_fn(n, |i| clusters[i] % 4 != 3);
        let test = train.not();

        let c0 = bits_from_fn(n, |_| rng.random_bool(0.24));
        let u = bits_from_fn(n, |_| rng.random_bool(0.28));
        let y = bits_from_fn(n, |i| {
            (c0.contains(i) || u.contains(i)) ^ rng.random_bool(0.02)
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr_tr = BitMatrix::with_cols(n);
        let mut xr_40 = BitMatrix::with_cols(n);
        for j in 0..20usize {
            push_bits(&mut xr_tr, &u);
            let drifted = bits_from_fn(n, |i| {
                if train.contains(i) || j >= 8 {
                    u.contains(i)
                } else {
                    rng.random_bool(0.28)
                }
            });
            push_bits(&mut xr_40, &drifted);
        }
        for _ in 0..50 {
            let noise = bits_from_fn(n, |_| rng.random_bool(0.25));
            push_bits(&mut xr_tr, &noise);
            push_bits(&mut xr_40, &noise);
        }

        let cfg = StagedResidConfig::default();
        let res = fit(
            &xc, &xr_tr, &y, &train, &clusters, &studies, None, None, &cfg,
        )
        .unwrap();
        let m_rep = res.predict_margins_rep_only(&xc, &xr_40);
        let m_con = res.predict_margins(&xc, &xr_40);

        let test_idx: Vec<usize> = test.iter_ones().collect();
        let ty: Vec<bool> = test_idx.iter().map(|&i| y.contains(i)).collect();
        let p_rep: Vec<f64> = test_idx.iter().map(|&i| sigmoid(m_rep[i])).collect();
        let p_con: Vec<f64> = test_idx.iter().map(|&i| sigmoid(m_con[i])).collect();
        let ba_rep = binary_metrics(&ty, &p_rep, 0.5, true).balanced_accuracy;
        let ba_con = binary_metrics(&ty, &p_con, 0.5, true).balanced_accuracy;
        assert!(
            ba_con > ba_rep + 0.15 && ba_con > 0.94,
            "bundle consensus must rescue 40% LD drift: rep_only={ba_rep} consensus={ba_con}"
        );
    }

    #[test]
    fn guardrail_policy_zero_recall_vs_balanced_utility() {
        let mut rng = ChaCha8Rng::seed_from_u64(7077);
        let n = 1500usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i % 15) as u32).collect();
        let studies: Vec<u32> = clusters.iter().map(|&c| c % 3).collect();
        let train = bits_from_fn(n, |i| i < 900);
        let c: Vec<bool> = (0..n).map(|_| rng.random_bool(0.45)).collect();
        let z0: Vec<bool> = (0..n)
            .map(|i| rng.random_bool(if c[i] { 0.40 } else { 0.03 }))
            .collect();
        let y = bits_from_fn(n, |i| {
            let p = if c[i] {
                if z0[i] { 0.12 } else { 0.90 }
            } else {
                0.08
            };
            rng.random_bool(p)
        });
        let mut xc = BitMatrix::with_cols(n);
        xc.push_row(bits_from_fn(n, |i| c[i]).words());
        let mut xr = BitMatrix::with_cols(n);
        xr.push_row(bits_from_fn(n, |i| z0[i]).words());
        for _ in 0..10 {
            xr.push_row(bits_from_fn(n, |_| rng.random_bool(0.25)).words());
        }

        let cfg_strict = StagedResidConfig {
            stage1_kind: Stage1ModelKind::L2Logistic,
            guardrail_policy: GuardrailPolicy::ZeroRecallRegression,
            ..Default::default()
        };
        let r_strict = fit(
            &xc,
            &xr,
            &y,
            &train,
            &clusters,
            &studies,
            None,
            None,
            &cfg_strict,
        )
        .unwrap();
        assert!(!r_strict.report.guardrail.accepted);
        assert_eq!(r_strict.stage2.trees.len(), 0);

        let cfg_bal = StagedResidConfig {
            stage1_kind: Stage1ModelKind::L2Logistic,
            guardrail_policy: GuardrailPolicy::balanced_default(),
            ..Default::default()
        };
        let r_bal = fit(
            &xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg_bal,
        )
        .unwrap();
        assert!(r_bal.report.guardrail.accepted);
        assert!(!r_bal.stage2.trees.is_empty());
    }

    #[test]
    fn a_refit_with_the_same_seed_is_bit_identical() {
        let mut rng = ChaCha8Rng::seed_from_u64(9999);
        let n = 480usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 120) as u32).collect();
        let train = bits_from_fn(n, |i| clusters[i] < 12);
        let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let u0 = bits_from_fn(n, |_| rng.random_bool(0.25));
        let y = bits_from_fn(n, |i| {
            (c0.contains(i) || u0.contains(i)) ^ rng.random_bool(0.02)
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        for _ in 0..5 {
            push_bits(&mut xr, &u0);
        }
        for _ in 0..40 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        let cfg = StagedResidConfig::default();
        let a = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        let b = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert_eq!(a.stage1_margin.len(), b.stage1_margin.len());
        for i in 0..n {
            assert_eq!(a.stage1_margin[i].to_bits(), b.stage1_margin[i].to_bits());
            assert_eq!(a.final_margin[i].to_bits(), b.final_margin[i].to_bits());
        }
        assert_eq!(a.to_json_pretty().unwrap(), b.to_json_pretty().unwrap());
    }

    #[test]
    fn two_independent_sufficient_causes_do_not_emit_false_xor() {
        let mut rng = ChaCha8Rng::seed_from_u64(1042);
        let n = 1_200usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 50) as u32).collect();
        let studies: Vec<u32> = (0..n).map(|i| (i / 300) as u32).collect();
        let train = bits_from_fn(n, |i| clusters[i] < 18);
        let c0 = bits_from_fn(n, |_| rng.random_bool(0.20));
        let u0 = bits_from_fn(n, |_| rng.random_bool(0.30));
        let u1 = bits_from_fn(n, |_| rng.random_bool(0.30));
        let y = bits_from_fn(n, |i| {
            let causal = c0.contains(i) || u0.contains(i) || u1.contains(i);
            causal ^ rng.random_bool(0.03)
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &u0);
        push_bits(&mut xr, &u1);
        for _ in 0..80 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.25)));
        }
        let cfg = StagedResidConfig::default();
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert!(res.report.guardrail.accepted);
        let false_xor_on_causes = res.interactions.iter().any(|spec| {
            spec.op == PairOp::Xor
                && ((spec.left == 0 && spec.right == 1) || (spec.left == 1 && spec.right == 0))
        });
        assert!(
            !false_xor_on_causes,
            "independent sufficient causes (u0 OR u1) must not emit a false XOR interaction"
        );
    }

    #[test]
    fn streaming_fingerprint_dedup_handles_duplicates_and_hash_collisions() {
        let n = 192usize;
        let fit_mask = bits_from_fn(n, |i| i < 140);
        let row_a = bits_from_fn(n, |i| i < 140 && i.is_multiple_of(3));
        let row_a_ext = bits_from_fn(n, |i| (i < 140 && i.is_multiple_of(3)) || i >= 140);
        let row_b = bits_from_fn(n, |i| i < 140 && i % 3 == 1);
        let row_c = bits_from_fn(n, |i| i < 140 && i % 3 == 2);
        let row_b_dup = bits_from_fn(n, |i| (i < 140 && i % 3 == 1) || i == 150);
        let row_rare = bits_from_fn(n, |i| i == 0 || i == 1);
        let row_common = bits_from_fn(n, |i| i < 138);
        let mut row_a_one_flip = row_a.clone();
        row_a_one_flip.insert(64);

        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &row_a); // 0: rep A
        push_bits(&mut xr, &row_a_ext); // 1: dup of A on fit_mask
        push_bits(&mut xr, &row_b); // 2: rep B
        push_bits(&mut xr, &row_c); // 3: rep C
        push_bits(&mut xr, &row_b_dup); // 4: dup of B on fit_mask
        push_bits(&mut xr, &row_a); // 5: dup of A
        push_bits(&mut xr, &row_rare); // 6: support 2 < 5 (filtered)
        push_bits(&mut xr, &row_common); // 7: support 138 > 135 (filtered)
        push_bits(&mut xr, &row_a_one_flip); // 8: differs from A by 1 bit in word 1

        let (reps_fp, groups_fp) = deduplicate_masked_rows(&xr, fit_mask.words(), 5, 135);
        assert_eq!(reps_fp, [0, 2, 3, 8]);
        assert_eq!(groups_fp[&0], [0, 1, 5]);
        assert_eq!(groups_fp[&2], [2, 4]);
        assert!(!groups_fp.contains_key(&3));
        assert!(!groups_fp.contains_key(&8));
        let fp0 = masked_row_fingerprint(xr.row(0), fit_mask.words());
        let fp1 = masked_row_fingerprint(xr.row(1), fit_mask.words());
        let fp8 = masked_row_fingerprint(xr.row(8), fit_mask.words());
        assert_eq!(fp0, fp1);
        assert_ne!(fp0, fp8);

        // Force every row into one identical hash bucket so exact word-by-word
        // equality verification inside `RepBucket::Multi` is exercised directly.
        let (reps_col, groups_col) =
            deduplicate_masked_rows_with_hash(&xr, fit_mask.words(), 5, 135, |_, _| {
                (0xdead_beef, 0xcafe_babe)
            });
        assert_eq!(reps_col, reps_fp);
        assert_eq!(groups_col, groups_fp);
    }

    #[test]
    fn compact_x_gated_preserves_residual_and_interaction_ids_and_predictions() {
        let mut rng = ChaCha8Rng::seed_from_u64(2650);
        let n = 640usize;
        let cl: Vec<u32> = (0..n).map(|i| (i / 40) as u32).collect();
        let st: Vec<u32> = cl.iter().map(|&c| c % 4).collect();
        let train = bits_from_fn(n, |i| cl[i] < 12);
        let test = train.not();

        // Part A: single residual feature at offset row 100 + XOR pair at rows 121, 122.
        let u_single = bits_from_fn(n, |i| (i / 4).is_multiple_of(4));
        let a_xor = bits_from_fn(n, |i| (i & 1) == 1);
        let b_xor = bits_from_fn(n, |i| (i & 2) == 2);
        let y_xor = bits_from_fn(n, |i| {
            u_single.contains(i) || (a_xor.contains(i) ^ b_xor.contains(i))
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &bits_from_fn(n, |_| rng.random_bool(0.3)));

        let mut xr = BitMatrix::with_cols(n);
        for _ in 0..100 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        push_bits(&mut xr, &u_single);
        for _ in 0..20 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        push_bits(&mut xr, &a_xor);
        push_bits(&mut xr, &b_xor);
        for _ in 0..20 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        assert_eq!(xr.rows, 143);

        let cfg = StagedResidConfig::default();
        let res = fit(&xc, &xr, &y_xor, &train, &cl, &st, None, None, &cfg).unwrap();
        assert!(res.report.guardrail.accepted);
        let imp = res.stage2.importance();
        assert!(
            imp.contains_key(&100),
            "compact x_gated must remap single residual split back to row 100: {imp:?}"
        );
        let inter_fid = xr.rows as u32;
        assert!(
            imp.keys().any(|&f| f >= inter_fid),
            "compact x_gated must remap XOR interaction split to >= {inter_fid}: {imp:?}"
        );
        let has_xor = res.interactions.iter().any(|s| {
            s.op == PairOp::Xor
                && ((s.left == 121 && s.right == 122) || (s.left == 122 && s.right == 121))
        });
        assert!(has_xor);
        let bundles = &res.report.candidate_bundle;
        assert!(bundles.iter().any(|b| b.representative == 100));
        let is_inter = |b: &EquivalenceBundle| b.bundle_kind == BundleKind::InteractionBundle;
        assert!(bundles.iter().any(is_inter));

        let pred_con = res.predict_margins(&xc, &xr);
        let pred_rep = res.predict_margins_rep_only(&xc, &xr);
        for (&got, &want) in pred_con.iter().zip(&res.final_margin) {
            assert!((got - want).abs() < 1e-12);
        }
        let test_idx: Vec<usize> = test.iter_ones().collect();
        let ty: Vec<bool> = test_idx.iter().map(|&i| y_xor.contains(i)).collect();
        let p_con: Vec<f64> = test_idx.iter().map(|&i| sigmoid(pred_con[i])).collect();
        let p_rep: Vec<f64> = test_idx.iter().map(|&i| sigmoid(pred_rep[i])).collect();
        let ba_con = binary_metrics(&ty, &p_con, 0.5, true).balanced_accuracy;
        let ba_rep = binary_metrics(&ty, &p_rep, 0.5, true).balanced_accuracy;
        assert!(ba_con >= 0.98);
        assert!(ba_rep >= 0.98);

        // Part B: AND interaction at offset rows 20, 21 -> interaction ID >= 22.
        let y_and = bits_from_fn(n, |i| a_xor.contains(i) && b_xor.contains(i));
        let mut xr_and = BitMatrix::with_cols(n);
        for _ in 0..20 {
            push_bits(&mut xr_and, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        push_bits(&mut xr_and, &a_xor);
        push_bits(&mut xr_and, &b_xor);
        assert_eq!(xr_and.rows, 22);

        let res_and = fit(&xc, &xr_and, &y_and, &train, &cl, &st, None, None, &cfg).unwrap();
        assert!(res_and.report.guardrail.accepted);
        let has_and = res_and.interactions.iter().any(|s| {
            s.op == PairOp::And
                && ((s.left == 20 && s.right == 21) || (s.left == 21 && s.right == 20))
        });
        assert!(has_and);
        let imp_and = res_and.stage2.importance();
        assert!(
            imp_and.keys().any(|&f| f >= xr_and.rows as u32),
            "compact x_gated must remap AND interaction split to >= {}: {imp_and:?}",
            xr_and.rows
        );
        let m_and_c = res_and.predict_margins(&xc, &xr_and);
        let m_and_r = res_and.predict_margins_rep_only(&xc, &xr_and);
        let ty_and: Vec<bool> = test_idx.iter().map(|&i| y_and.contains(i)).collect();
        let p_and_c: Vec<f64> = test_idx.iter().map(|&i| sigmoid(m_and_c[i])).collect();
        let p_and_r: Vec<f64> = test_idx.iter().map(|&i| sigmoid(m_and_r[i])).collect();
        let ba_and_c = binary_metrics(&ty_and, &p_and_c, 0.5, true).balanced_accuracy;
        let ba_and_r = binary_metrics(&ty_and, &p_and_r, 0.5, true).balanced_accuracy;
        assert!(ba_and_c >= 0.95);
        assert!(ba_and_r >= 0.95);
    }

    #[test]
    fn all_singleton_clusters_reports_zero_informative_clusters_and_unstratified() {
        let mut rng = ChaCha8Rng::seed_from_u64(2651);
        let n = 240usize;
        let cl: Vec<u32> = (0..n as u32).collect();
        let one_cl: Vec<u32> = vec![0; n];
        let st: Vec<u32> = (0..n).map(|i| (i % 4) as u32).collect();
        let u0 = bits_from_fn(n, |i| i.is_multiple_of(3));
        let y = bits_from_fn(n, |i| u0.contains(i) ^ rng.random_bool(0.02));
        let fit_m = Bits::ones(n);
        let base = vec![0.0; n];
        let w = vec![1.0; n];

        let ctx_sing = ResidualGateContext::new(&y, &fit_m, &cl, &st, &base, &w, false, 0.05);
        let cfg = StagedResidConfig::default();
        let u0_name = || "u0".to_string();
        let a_def = ctx_sing.evaluate_gate(0, u0_name(), u0.words(), None, 1, None, &cfg);
        assert_eq!(a_def.informative_clusters, 0);
        assert_eq!(a_def.within_cluster_z, 0.0);
        assert_eq!(a_def.concordant_cluster_frac, 0.0);
        assert!(a_def.naive_resid_z.abs() > 5.0);
        assert!(a_def.unstratified_clusters);
        assert!(!a_def.passed);
        let reasons = &a_def.quarantine_reasons;
        assert!(reasons.contains(&QuarantineReason::CladeConfounded));

        // Explicit opt-out (`min_informative_clusters == 0`) still reports 0
        // informative clusters and flags the audit as unstratified.
        let cfg_u = StagedResidConfig {
            min_informative_clusters: 0,
            ..Default::default()
        };
        let a_opt = ctx_sing.evaluate_gate(0, u0_name(), u0.words(), None, 1, None, &cfg_u);
        assert_eq!(a_opt.informative_clusters, 0);
        assert!(a_opt.unstratified_clusters);
        assert!(a_opt.passed);

        // Contrast: one real multi-sample cluster (`n_c = n >= 2`) reports 1.
        let ctx_one = ResidualGateContext::new(&y, &fit_m, &one_cl, &st, &base, &w, false, 0.05);
        let a_one = ctx_one.evaluate_gate(0, u0_name(), u0.words(), None, 1, None, &cfg);
        assert_eq!(a_one.informative_clusters, 1);
        assert!(!a_one.unstratified_clusters);

        // End-to-end `fit` with all-singleton clusters refuses to certify Stage 2
        // by default and records both the warning and `informative_clusters == 0`.
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &u0);
        for _ in 0..10 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.3)));
        }
        let train = bits_from_fn(n, |i| i < 200);
        let res = fit(&xc, &xr, &y, &train, &cl, &st, None, None, &cfg).unwrap();
        assert_eq!(res.stage2.trees.len(), 0);
        assert!(res.report.cluster_stratification_warning.is_some());
        let quar = &res.report.quarantined;
        assert!(!quar.is_empty());
        for q in quar {
            assert_eq!(q.gate_audit.informative_clusters, 0);
            assert!(q.gate_audit.unstratified_clusters);
        }
        let json = res.to_json_pretty().unwrap();
        assert!(json.contains("\"unstratified_clusters\": true"));
        assert!(json.contains("\"cluster_stratification_warning\""));
    }

    #[test]
    fn small_cohort_exact_tail_runs_for_ten_to_twelve_carriers_at_n_fit_100() {
        let n = 100usize;
        let cl: Vec<u32> = (0..n).map(|i| (i / 25) as u32).collect();
        let st = vec![0u32; n];
        // 5 resistant samples in each of 4 clusters of 25 (20 resistant total).
        let y = bits_from_fn(n, |i| i % 25 < 5);
        let fit_m = Bits::ones(n);
        let base = vec![0.0; n];
        let w = vec![1.0; n];
        let ctx = ResidualGateContext::new(&y, &fit_m, &cl, &st, &base, &w, false, 0.05);
        let cfg = StagedResidConfig::default();
        let cfg_off = StagedResidConfig {
            rare_minor_support_frac: 0.0,
            ..Default::default()
        };

        for carriers in [10usize, 11, 12] {
            // Spread `carriers` (10%-12% of n_fit=100) across all 4 clusters inside y=1.
            let idx = (0..carriers).map(|k| (k % 4) * 25 + (k / 4));
            let col = Bits::from_indices(n, idx);
            let name = format!("c{carriers}");
            let audit = ctx.evaluate_gate(0, name.clone(), col.words(), None, 1, None, &cfg);
            assert_eq!(audit.support_fit, carriers as u32);
            assert!(
                audit.exact_tail_p.is_some() && audit.exact_tail_cut.is_some(),
                "n_fit=100 with {carriers} carriers must run exact stratified tail"
            );
            let p_val = audit.exact_tail_p.unwrap();
            let p_cut = audit.exact_tail_cut.unwrap();
            assert!(p_val <= p_cut);
            assert!(audit.passed);

            // Complement column (88-90 carriers -> minor_support 10-12) also runs exact tail.
            let comp = col.not();
            let comp_a = ctx.evaluate_gate(1, name.clone(), comp.words(), None, 1, None, &cfg);
            assert!(
                comp_a.exact_tail_p.is_some() && comp_a.exact_tail_cut.is_some(),
                "n_fit=100 complement with minor_support={carriers} must run exact tail"
            );
            let p_comp = comp_a.exact_tail_p.unwrap();
            assert!((p_comp - p_val).abs() < 1e-12);

            // Setting `rare_minor_support_frac: 0.0` still disables the exact check.
            let off_a = ctx.evaluate_gate(2, name, col.words(), None, 1, None, &cfg_off);
            assert!(off_a.exact_tail_p.is_none());
            assert!(off_a.exact_tail_cut.is_none());
        }

        // Large cohort (n_fit=400) with 60 carriers (> 30 and >= 10%) skips the exact tail.
        let n_big = 400usize;
        let cl_big: Vec<u32> = (0..n_big).map(|i| (i / 100) as u32).collect();
        let st_big = vec![0u32; n_big];
        let y_big = bits_from_fn(n_big, |i| i % 100 < 20);
        let fit_big = Bits::ones(n_big);
        let base_big = vec![0.0; n_big];
        let w_big = vec![1.0; n_big];
        let ctx_big = ResidualGateContext::new(
            &y_big, &fit_big, &cl_big, &st_big, &base_big, &w_big, false, 0.05,
        );
        let col_big = Bits::from_indices(n_big, (0..60).map(|k| (k % 4) * 100 + (k / 4)));
        let name60 = "c60".to_string();
        let big_a = ctx_big.evaluate_gate(0, name60, col_big.words(), None, 1, None, &cfg);
        assert_eq!(big_a.support_fit, 60);
        assert!(big_a.exact_tail_p.is_none());
        assert!(big_a.passed);
    }

    #[test]
    fn exact_stratified_tail_is_bit_invariant_on_50_50_split_with_active_stage1() {
        let n = 40usize;
        let cl: Vec<u32> = (0..n).map(|i| (i / 20) as u32).collect();
        let st = vec![0u32; n];
        let fit_m = Bits::ones(n);
        let w = vec![1.0; n];

        // Active Stage 1 with 5 unexplained R per cluster (k in 0..5, y=1, margin=-2.0),
        // 5 explained R per cluster (k in 10..15, y=1, margin=+2.0), and 10 explained S
        // per cluster (y=0, margin=-2.0 -> 0 false-positive S).
        let y_r = bits_from_fn(n, |i| {
            let k = i % 20;
            k < 5 || (10..15).contains(&k)
        });
        let mut base_r = vec![-2.0; n];
        for (i, v) in base_r.iter_mut().enumerate() {
            if (10..15).contains(&(i % 20)) {
                *v = 2.0;
            }
        }
        let ctx_r = ResidualGateContext::new(&y_r, &fit_m, &cl, &st, &base_r, &w, true, 0.05);

        // Exact 50/50 split on fit_mask: 10 carriers/cluster (20 of 40) holding all
        // 5 unexplained R per cluster.
        let row = bits_from_fn(n, |i| i % 20 < 10);
        let comp = row.not();
        assert_eq!(bits::and_count(row.words(), fit_m.words()), 20);
        assert_eq!(bits::and_count(comp.words(), fit_m.words()), 20);

        let p_pos = ctx_r.exact_stratified_tail(row.words(), true);
        let p_neg = ctx_r.exact_stratified_tail(comp.words(), false);
        assert_eq!(p_pos.to_bits(), p_neg.to_bits());
        assert_eq!((p_pos - p_neg).abs(), 0.0);
        assert!(
            (p_pos - 2.641_883e-4).abs() < 1e-6,
            "expected ~2.641883e-4, got {p_pos}"
        );

        // Opposite sign pair `(row, false)` vs `(!row, true)` is also bit-identical.
        let p_opp_pos = ctx_r.exact_stratified_tail(row.words(), false);
        let p_opp_neg = ctx_r.exact_stratified_tail(comp.words(), true);
        assert_eq!(p_opp_pos.to_bits(), p_opp_neg.to_bits());
        assert_eq!(p_opp_pos, 1.0);

        // Full Stage-2 gate evaluation must match across `row` and `!row`.
        let cfg = StagedResidConfig::default();
        let a_pos = ctx_r.evaluate_gate(0, "r".to_string(), row.words(), None, 1, None, &cfg);
        let a_neg = ctx_r.evaluate_gate(1, "c".to_string(), comp.words(), None, 1, None, &cfg);
        assert!(a_pos.passed && a_neg.passed);
        let tp_pos = a_pos.exact_tail_p.unwrap();
        let tp_neg = a_neg.exact_tail_p.unwrap();
        assert_eq!(tp_pos.to_bits(), tp_neg.to_bits());
        assert_eq!(tp_pos.to_bits(), p_pos.to_bits());

        // Symmetric resistance-lowering witness: 5 false-positive S per cluster
        // carried by `row` and 0 unexplained R.
        let y_s = bits_from_fn(n, |i| {
            let k = i % 20;
            (5..10).contains(&k) || k >= 15
        });
        let mut base_s = vec![2.0; n];
        for (i, v) in base_s.iter_mut().enumerate() {
            if (10..15).contains(&(i % 20)) {
                *v = -2.0;
            }
        }
        let ctx_s = ResidualGateContext::new(&y_s, &fit_m, &cl, &st, &base_s, &w, true, 0.05);
        let p_low = ctx_s.exact_stratified_tail(row.words(), false);
        let p_low_comp = ctx_s.exact_stratified_tail(comp.words(), true);
        assert_eq!(p_low.to_bits(), p_low_comp.to_bits());
        assert_eq!((p_low - p_low_comp).abs(), 0.0);
        assert_eq!(p_low.to_bits(), p_pos.to_bits());
    }

    #[test]
    fn imbalanced_multi_study_equal_rate_signal_passes_single_study_mirage() {
        let mut rng = ChaCha8Rng::seed_from_u64(3101);
        // Part A: 85% / 15% two-study cohort with equal-rate biological signal.
        let n = 1_000usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 25) as u32).collect(); // 40 clusters
        let studies: Vec<u32> = clusters.iter().map(|&c| u32::from(c >= 34)).collect();

        let c0 = bits_from_fn(n, |i| i.is_multiple_of(5));
        let u_true = bits_from_fn(n, |i| i % 4 == 1);
        let y = bits_from_fn(n, |i| {
            (c0.contains(i) || u_true.contains(i)) ^ rng.random_bool(0.02)
        });

        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &u_true);
        for _ in 0..30 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.25)));
        }

        let train = Bits::ones(n);
        let cfg = StagedResidConfig {
            enable_interaction_rescue: false,
            ..Default::default()
        };
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert!(res.report.guardrail.accepted);
        assert!(!res.stage2.trees.is_empty());
        let bundle = res
            .report
            .candidate_bundle
            .iter()
            .find(|b| b.representative == 0)
            .expect("equal-rate signal in 85/15 cohort must enter candidate_bundle");
        assert!(
            bundle.gate_audit.max_study_signal_share > cfg.max_study_signal_share,
            "expected signal share > {}, got {}",
            cfg.max_study_signal_share,
            bundle.gate_audit.max_study_signal_share
        );
        assert!(bundle.gate_audit.passed);
        let reasons = &bundle.gate_audit.quarantine_reasons;
        assert!(!reasons.contains(&QuarantineReason::SingleStudyMirage));

        // Part B: 80% / 7.5% / 7.5% / 5% four-study cohort with equal-rate signal.
        let st4: Vec<u32> = clusters
            .iter()
            .map(|&c| {
                if c < 32 {
                    0
                } else if c < 35 {
                    1
                } else if c < 38 {
                    2
                } else {
                    3
                }
            })
            .collect();
        let cl = &clusters;
        let fit_m = Bits::ones(n);
        let base = vec![0.0; n];
        let w = gbt::sample_weights(&Objective::Logistic { y: &u_true }, &fit_m);
        let ctx4 = ResidualGateContext::new(&u_true, &fit_m, cl, &st4, &base, &w, false, 0.05);
        let a4 = ctx4.evaluate_gate(0, "u_eq".to_string(), u_true.words(), None, 1, None, &cfg);
        assert!(
            a4.max_study_signal_share > cfg.max_study_signal_share,
            "expected 80/7.5/7.5/5 signal share > {}, got {}",
            cfg.max_study_signal_share,
            a4.max_study_signal_share
        );
        assert!(a4.passed);
        let reasons4 = &a4.quarantine_reasons;
        assert!(!reasons4.contains(&QuarantineReason::SingleStudyMirage));
    }

    #[test]
    fn single_study_batch_artifact_in_imbalanced_cohort_is_still_quarantined() {
        let mut rng = ChaCha8Rng::seed_from_u64(3102);
        let n = 1_000usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 25) as u32).collect(); // 40 clusters
        let studies: Vec<u32> = clusters.iter().map(|&c| u32::from(c >= 34)).collect();

        // Part A: End-to-end 85/15 cohort with a Study-0-only batch artifact.
        let c0 = bits_from_fn(n, |i| i.is_multiple_of(5));
        let unmod = bits_from_fn(n, |i| i % 4 == 1);
        let y = bits_from_fn(n, |i| c0.contains(i) || unmod.contains(i));
        let mirage = bits_from_fn(n, |i| {
            if studies[i] == 0 {
                if unmod.contains(i) && !c0.contains(i) {
                    rng.random_bool(0.95)
                } else {
                    rng.random_bool(0.03)
                }
            } else {
                rng.random_bool(0.15)
            }
        });
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &mirage);
        for _ in 0..20 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.25)));
        }
        let train = Bits::ones(n);
        let cfg = StagedResidConfig {
            enable_interaction_rescue: false,
            ..Default::default()
        };
        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert_eq!(res.stage2.trees.len(), 0);
        let bundles = &res.report.candidate_bundle;
        assert!(bundles.iter().all(|b| b.representative != 0));
        let q_mirage = res
            .report
            .quarantined
            .iter()
            .find(|q| q.representative == 0)
            .expect("Study-0 batch artifact in 85/15 cohort must be quarantined");
        let q_reasons = &q_mirage.gate_audit.quarantine_reasons;
        assert!(q_reasons.contains(&QuarantineReason::SingleStudyMirage));

        // Part B: Direct gate checks isolating both concentration triggers:
        // (1) Clause (a): disproportionate share (`signal_share - sample_share >= 0.15`)
        //     even when the smaller study is positively concordant and passes LOSO.
        let y_d = bits_from_fn(n, |i| i % 4 == 1);
        let cl = &clusters;
        let fit_m = Bits::ones(n);
        let base = vec![0.0; n];
        let w = gbt::sample_weights(&Objective::Logistic { y: &y_d }, &fit_m);
        let st60: Vec<u32> = clusters.iter().map(|&c| u32::from(c >= 24)).collect();
        let ctx60 = ResidualGateContext::new(&y_d, &fit_m, cl, &st60, &base, &w, false, 0.05);
        let col_a = bits_from_fn(n, |i| clusters[i] <= 24 && y_d.contains(i));
        let a_dis = ctx60.evaluate_gate(0, "d".into(), col_a.words(), None, 1, None, &cfg);
        assert!(a_dis.concordant_studies >= 2);
        assert!(a_dis.loso_min_z >= cfg.min_loso_z);
        assert!(!a_dis.passed);
        assert_eq!(
            a_dis.quarantine_reasons,
            [QuarantineReason::SingleStudyMirage]
        );

        // (2) Clause (b): outside-study discordance (`outside_signal <= 0` with
        //     >= 5 carriers and >= 5 non-carriers) in a 90/10 split where
        //     `signal_share - sample_share = 0.10 < 0.15`.
        let st90: Vec<u32> = clusters.iter().map(|&c| u32::from(c >= 36)).collect();
        let ctx90 = ResidualGateContext::new(&y_d, &fit_m, cl, &st90, &base, &w, false, 0.05);
        let col_b = bits_from_fn(n, |i| {
            if st90[i] == 0 {
                y_d.contains(i)
            } else {
                i % 4 == 2
            }
        });
        let cfg_s = StagedResidConfig {
            min_concordant_studies: 1,
            min_loso_z: -10.0,
            ..Default::default()
        };
        let a_disc = ctx90.evaluate_gate(1, "o".into(), col_b.words(), None, 1, None, &cfg_s);
        assert!(!a_disc.passed);
        assert_eq!(
            a_disc.quarantine_reasons,
            [QuarantineReason::SingleStudyMirage]
        );
    }

    #[test]
    fn joint_expected_cell_exact_tail_controls_fpr_at_1pct_resistant_12pct_carrier() {
        // Part A: 100 deterministic cohorts x 200 null columns at 1% resistant
        // and 12% carriers (60 of 500 > 30 and >= 10%, so only the new
        // rare-class / expected-cell trigger activates the exact tail).
        let n = 500usize;
        let cl: Vec<u32> = (0..n).map(|i| u32::from(i >= 250)).collect();
        let st = vec![0u32; n];
        let y = bits_from_fn(n, |i| i < 3 || (250..252).contains(&i)); // 5 of 500 = 1.0% R
        let fit_m = Bits::ones(n);
        let base = vec![0.0; n];
        let w = gbt::sample_weights(&Objective::Logistic { y: &y }, &fit_m);
        let ctx = ResidualGateContext::new(&y, &fit_m, &cl, &st, &base, &w, false, 0.05);

        let cfg_ex = StagedResidConfig::default();
        let cfg_nm = StagedResidConfig {
            rare_minor_support_frac: 0.0,
            ..Default::default()
        };
        let m_cols = 200usize;
        let zm = Some((2.0 * (2.0 * m_cols as f64 / cfg_ex.fwer_alpha).ln()).sqrt());

        let mut exact_cohorts_with_fp = 0usize;
        let mut normal_cohorts_with_fp = 0usize;
        let mut exact_total_fp = 0usize;
        let mut normal_total_fp = 0usize;

        for seed in 0..100u64 {
            let mut rng = ChaCha8Rng::seed_from_u64(3200 + seed);
            let mut exact_fp = 0usize;
            let mut normal_fp = 0usize;
            for col_id in 0..m_cols {
                let mut col = Bits::zeros(n);
                for idx in sample_indices(250, 30, &mut rng) {
                    col.insert(idx as usize);
                }
                for idx in sample_indices(250, 30, &mut rng) {
                    col.insert(250 + idx as usize);
                }
                let id = col_id as u32;
                let row = col.words();
                let a_ex = ctx.evaluate_gate(id, String::new(), row, zm, 1, None, &cfg_ex);
                if a_ex.passed {
                    exact_fp += 1;
                }
                let a_nm = ctx.evaluate_gate(id, String::new(), row, zm, 1, None, &cfg_nm);
                if a_nm.passed {
                    normal_fp += 1;
                }
            }
            exact_total_fp += exact_fp;
            normal_total_fp += normal_fp;
            if exact_fp > 0 {
                exact_cohorts_with_fp += 1;
            }
            if normal_fp > 0 {
                normal_cohorts_with_fp += 1;
            }
        }
        assert!(
            exact_cohorts_with_fp <= 5,
            "exact tail FWER must stay <= 5%, got {exact_cohorts_with_fp}/100 (fp={exact_total_fp})"
        );
        assert!(
            normal_cohorts_with_fp > 8,
            "normal cut should inflate FPR on 1% R / 12% carrier, got {normal_cohorts_with_fp}/100"
        );
        assert!(exact_total_fp < normal_total_fp);

        // Part B: Pure expected-cell witness where n_r = 30 >= 25, n_c = 360 > 30,
        // and n_c / n = 0.12 >= 0.10, so ONLY min_expected_cell = 3.6 < 10.0 triggers.
        let n_big = 3_000usize;
        let cl_big: Vec<u32> = (0..n_big).map(|i| (i / 500) as u32).collect();
        let st_big = vec![0u32; n_big];
        let y_big = bits_from_fn(n_big, |i| i % 500 < 5); // 30 of 3000 = 1.0% R
        let fit_big = Bits::ones(n_big);
        let base_big = vec![0.0; n_big];
        let w_big = gbt::sample_weights(&Objective::Logistic { y: &y_big }, &fit_big);
        let ctx_big = ResidualGateContext::new(
            &y_big, &fit_big, &cl_big, &st_big, &base_big, &w_big, false, 0.05,
        );
        // 60 carriers per cluster (2 of 5 R + 58 of 495 S) -> z = 4.74 >= 4.60,
        // exact stratified hypergeometric tail ~ 8.5e-5 > floor_level(4.60) = 2.54e-5.
        let col_witness = bits_from_fn(n_big, |i| {
            let k = i % 500;
            k < 2 || (5..63).contains(&k)
        });
        let w_row = col_witness.words();
        let z_cut = Some(4.60);
        let a_wit = ctx_big.evaluate_gate(0, "w".into(), w_row, z_cut, 1, None, &cfg_ex);
        assert_eq!(a_wit.support_fit, 360);
        assert!(a_wit.within_cluster_z >= 4.60);
        let (Some(p_val), Some(p_cut)) = (a_wit.exact_tail_p, a_wit.exact_tail_cut) else {
            panic!("min_expected_cell = 3.6 < 10.0 must trigger exact tail");
        };
        assert!(p_val > p_cut);
        assert!(!a_wit.passed);
        let wit_reasons = &a_wit.quarantine_reasons;
        assert!(wit_reasons.contains(&QuarantineReason::RareColumnExactTail));

        let a_off = ctx_big.evaluate_gate(0, "w".into(), w_row, z_cut, 1, None, &cfg_nm);
        assert!(a_off.exact_tail_p.is_none());
        assert!(a_off.passed);
    }

    #[test]
    fn guardrail_judges_exact_same_consensus_margin_as_stored_final_margin() {
        let mut rng = ChaCha8Rng::seed_from_u64(3303);
        let n = 480usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 30) as u32).collect();
        let studies: Vec<u32> = clusters.iter().map(|&c| c % 4).collect();
        let train = Bits::ones(n);

        let c0 = bits_from_fn(n, |i| i.is_multiple_of(5));
        let u = bits_from_fn(n, |i| i % 4 == 1);
        let y = bits_from_fn(n, |i| {
            (c0.contains(i) || u.contains(i)) ^ rng.random_bool(0.02)
        });

        let cfg = StagedResidConfig {
            enable_interaction_rescue: false,
            ..Default::default()
        };
        let (vf, s) = (cfg.val_frac, cfg.seed);
        let (fit_mask, val_mask) =
            tuning_holdout(&train, &y, Some(&clusters), "cluster", vf, s).unwrap();

        // Row 0 matches rows 1 and 2 identically on `fit_mask` (forming a 3-member
        // exact-tie bundle with representative 0), but drifts on ~14% of `val_mask`
        // so single-representative margin diverges strongly from bundle-consensus.
        let mut rep_drifted = u.clone();
        for (pos, idx) in val_mask.iter_ones().enumerate() {
            if pos.is_multiple_of(7) {
                if rep_drifted.contains(idx) {
                    rep_drifted.remove(idx);
                } else {
                    rep_drifted.insert(idx);
                }
            }
        }

        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let mut xr = BitMatrix::with_cols(n);
        push_bits(&mut xr, &rep_drifted);
        push_bits(&mut xr, &u);
        push_bits(&mut xr, &u);
        for _ in 0..30 {
            push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.25)));
        }

        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert!(res.report.guardrail.accepted);
        assert!(!res.stage2.trees.is_empty());

        let weight = gbt::sample_weights(&Objective::Logistic { y: &y }, &fit_mask);
        let stored_val_loss = weighted_logistic_loss(&y, &res.final_margin, &val_mask, &weight);
        let val_indices: Vec<usize> = val_mask.iter_ones().collect();
        let val_truth: Vec<bool> = val_indices.iter().map(|&i| y.contains(i)).collect();
        let stored_val_proba: Vec<f64> = val_indices
            .iter()
            .map(|&i| sigmoid(res.final_margin[i]))
            .collect();
        let stored_metrics = binary_metrics(&val_truth, &stored_val_proba, 0.5, true);

        // Guardrail metrics must match the stored `final_margin` exactly.
        let g = &res.report.guardrail;
        assert_eq!(g.stage2_val_loss.to_bits(), stored_val_loss.to_bits());
        assert!((g.val_loss_gain - (g.stage1_val_loss - stored_val_loss)).abs() < 1e-12);
        assert!((g.stage2_val_recall - stored_metrics.sensitivity).abs() < 1e-12);
        assert!((g.stage2_val_spec - stored_metrics.specificity).abs() < 1e-12);
        assert!((g.stage2_val_bacc - stored_metrics.balanced_accuracy).abs() < 1e-12);
        assert_eq!(
            g.stage2_val_auroc.map(f64::to_bits),
            stored_metrics.auroc.map(f64::to_bits)
        );

        // Confirm rep-only margin genuinely differed on `val_mask` from consensus.
        let rep_only_margin = res.predict_margins_rep_only(&xc, &xr);
        let rep_only_val_loss = weighted_logistic_loss(&y, &rep_only_margin, &val_mask, &weight);
        assert!(
            (rep_only_val_loss - stored_val_loss).abs() > 0.02,
            "expected rep-only ({rep_only_val_loss}) != consensus ({stored_val_loss}) on val_mask"
        );

        let pred_margin = res.predict_margins(&xc, &xr);
        for (&got, &want) in pred_margin.iter().zip(&res.final_margin) {
            assert_eq!(got.to_bits(), want.to_bits());
        }
    }

    #[test]
    fn holdout_mode_explicitly_reports_grouped_study_and_ungrouped_fallback() {
        let n = 240usize;
        let c0 = bits_from_fn(n, |i| i.is_multiple_of(3));
        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let xr = BitMatrix::with_cols(n);
        let train = Bits::ones(n);
        let cfg = StagedResidConfig::default();

        let cl_m: Vec<u32> = (0..n).map(|i| (i / 20) as u32).collect();
        let st_m: Vec<u32> = (0..n).map(|i| (i / 60) as u32).collect();
        let one = vec![0u32; n];

        let r_lin = fit(&xc, &xr, &c0, &train, &cl_m, &st_m, None, None, &cfg).unwrap();
        assert_eq!(r_lin.report.holdout_mode, "grouped_lineage");

        let r_study = fit(&xc, &xr, &c0, &train, &one, &st_m, None, None, &cfg).unwrap();
        assert_eq!(r_study.report.holdout_mode, "grouped_study_fallback");

        let r_ungrp = fit(&xc, &xr, &c0, &train, &one, &one, None, None, &cfg).unwrap();
        assert_eq!(r_ungrp.report.holdout_mode, "stratified_ungrouped_fallback");

        // Backward-compatible deserialization when newly added fields are absent.
        let mut val = serde_json::to_value(&r_lin.report).unwrap();
        assert_eq!(val["holdout_mode"], "grouped_lineage");
        assert_eq!(val["stage1_collapsed"].as_bool(), Some(false));
        let obj = val.as_object_mut().unwrap();
        obj.remove("holdout_mode");
        obj.remove("stage1_collapsed");
        let back: DatasetAttributionReport = serde_json::from_value(val).unwrap();
        assert_eq!(back.holdout_mode, "");
        assert!(!back.stage1_collapsed);
    }

    #[test]
    fn stage2_quarantined_patterns_counts_before_truncation_to_128() {
        let n = 640usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 20) as u32).collect(); // 32 clusters
        let studies: Vec<u32> = clusters.iter().map(|&c| c % 4).collect();
        let y = bits_from_fn(n, |i| clusters[i] < 16);
        let train = Bits::ones(n);
        let cfg = StagedResidConfig {
            enable_interaction_rescue: false,
            ..Default::default()
        };

        let (vf, s) = (cfg.val_frac, cfg.seed);
        let (fit_mask, _) = tuning_holdout(&train, &y, Some(&clusters), "cluster", vf, s).unwrap();
        let fit_r_clusters: Vec<u32> = (0..16u32)
            .filter(|&c| fit_mask.contains((c as usize) * 20))
            .collect();
        assert!(
            fit_r_clusters.len() >= 10,
            "expected >= 10 resistant clusters in fit_mask, got {}",
            fit_r_clusters.len()
        );

        // Build 160 distinct 5-cluster clade-confounded patterns on `fit_mask`
        // (pairwise Jaccard <= 4/6 = 0.667 < 0.95 so none merge into near-tie bundles).
        let xc = BitMatrix::with_cols(n);
        let mut xr = BitMatrix::with_cols(n);
        let pool = &fit_r_clusters[..10];
        'outer: for (a, &ca) in pool.iter().enumerate() {
            for (b, &cb) in pool.iter().enumerate().skip(a + 1) {
                for (c, &cc) in pool.iter().enumerate().skip(b + 1) {
                    for (d, &cd) in pool.iter().enumerate().skip(c + 1) {
                        for &ce in pool.iter().skip(d + 1) {
                            let chosen = [ca, cb, cc, cd, ce];
                            let row = bits_from_fn(n, |i| chosen.contains(&clusters[i]));
                            push_bits(&mut xr, &row);
                            if xr.rows == 160 {
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(xr.rows, 160);

        let res = fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert_eq!(res.stage2.trees.len(), 0);
        assert!(res.report.stage1_collapsed);
        assert_eq!(res.report.stage2_quarantined_patterns, 160);
        assert_eq!(res.report.quarantined.len(), 128);
    }

    #[test]
    fn stage1_does_not_collapse_at_2pct_prevalence_with_true_concept_marker() {
        // 2.0% resistance prevalence (10 R and 490 S in each of 5 clusters of 500).
        // True concept marker `c0` explains 10% of R (1 R + 15 S per cluster -> OR = 3.5),
        // giving balanced holdout log-loss gain ~0.0103 (below old fixed 0.015, well
        // above entropy-scaled 0.015 * H(0.02) / ln(2) = 0.00212).
        let n = 2_500usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i / 500) as u32).collect();
        let studies: Vec<u32> = clusters.iter().map(|&c| c % 2).collect();
        let y = bits_from_fn(n, |i| i % 500 < 10);
        let c0 = bits_from_fn(n, |i| {
            let k = i % 500;
            k == 0 || (10..25).contains(&k)
        });

        let mut xc = BitMatrix::with_cols(n);
        push_bits(&mut xc, &c0);
        let xr = BitMatrix::with_cols(n);
        let train = Bits::ones(n);
        let cl = &clusters;
        let st = &studies;

        for kind in [Stage1ModelKind::Gbt, Stage1ModelKind::L2Logistic] {
            let cfg = StagedResidConfig {
                stage1_kind: kind,
                enable_interaction_rescue: false,
                ..Default::default()
            };
            let res = fit(&xc, &xr, &y, &train, cl, st, None, None, &cfg).unwrap();
            assert!(
                !res.report.stage1_collapsed,
                "Stage 1 ({kind:?}) must not collapse at 2% prevalence with true concept"
            );
            assert!(res.stage1.complexity() > 0);
            assert_eq!(res.report.stage1_complexity, res.stage1.complexity());
            let kc = &res.report.known_concept;
            assert!(kc.iter().any(|c| c.feature_id == 0));
            assert!(res.report.sample_bucket_counts_all.known_concept > 0);
        }

        // Empty concepts report explicit collapse (`stage1_collapsed == true`).
        let xc0 = BitMatrix::with_cols(n);
        let cfg = StagedResidConfig {
            enable_interaction_rescue: false,
            ..Default::default()
        };
        let res_empty = fit(&xc0, &xr, &y, &train, cl, st, None, None, &cfg).unwrap();
        assert!(res_empty.report.stage1_collapsed);
        assert_eq!(res_empty.report.stage1_complexity, 0);
        assert_eq!(res_empty.stage1.complexity(), 0);

        // Forcing an impossibly high gain threshold still collapses and sets `stage1_collapsed`.
        let cfg_hi = StagedResidConfig {
            min_stage1_val_loss_gain: 0.20,
            enable_interaction_rescue: false,
            ..Default::default()
        };
        let res_force = fit(&xc, &xr, &y, &train, cl, st, None, None, &cfg_hi).unwrap();
        assert!(res_force.report.stage1_collapsed);
        assert_eq!(res_force.report.stage1_complexity, 0);
    }
}
