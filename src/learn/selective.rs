//! Nested selective calling and abstention (`grm learn --exp-selective <DIR>`,
//! docs/selective-calling.md).
//!
//! Off by default: without `--exp-selective`, `enabled()` is false and
//! `grm learn` writes the exact same reports, fold-file results, and fits as
//! before. With it, each evaluated split (`random` and `lineage` on drawn runs,
//! or the supplied split on `--fold-file` runs) calibrates four auditable
//! selection/abstention policies plus class-conditional Mondrian conformal
//! prediction sets strictly inside each outer training fold `T_f`, with zero
//! reads from outer test fold `E_f`.
//!
//! Two evaluation layers are reported separately in `grm-selective-v1` JSON:
//! - `calibrated_operating_point`: applies thresholds `(t_lo, t_hi, tau_d)` and
//!   joint risk-model parameters fit strictly inside `T_f` directly to `E_f`,
//!   where achieved coverage may shift under lineage or study shift.
//! - `matched_coverage`: retains exactly `floor(c * n_f)` of the same `n_f`
//!   outer-fold rows on every outer fold `f` for every policy using only that
//!   policy's outer confidence scores and a frozen deterministic, label-blind
//!   tie-breaking rule (`tie_rank`).
//!
//! Pairwise Mash distances are computed strictly from cached MinHash sketches
//! (`species/<slug>/sketches.bin` when present, else
//! `species-check/sketches/<genome_id>.json`) via `cluster::distance_matrix`,
//! never from `structure.json`'s species-wide `nearest`:
//! - Calibration distance for `i in T_f`:
//!   `d_inner(i) = min_{j in T_f, inner_fold[j] != inner_fold[i]} D[i, j]`.
//! - Outer test distance for `u in E_f`:
//!   `d_outer(u) = min_{j in T_f} D[u, j]`.
//!
//! When sketches are unavailable, score-only policies run and distance-based
//! policies are marked unavailable with a zero-ID reason.
//!
//! Emitted JSON holds aggregate counts, thresholds, rates, intervals, and
//! metadata only: zero genome IDs and zero per-genome predictions.

use super::eval::{
    EvalConfig, LEARNERS, LassoContext, LearnerResult, Role, SplitResult, check_tuning_seeded,
    fit_seeded, tuning_groups,
};
use super::inner_pick::{inner_partition, inner_seed};
use super::{
    any_training_candidate, fold_masks, train_prevalence, training_candidates, training_folds,
    validate_folds,
};
use crate::bits::{BitMatrix, Bits};
use crate::cluster;
use crate::fnv::Fnv;
use crate::intervals::{self, ALPHA as INTERVAL_ALPHA};
use crate::layout::Layout;
use crate::species_check::{self, GenomeSketch};
use anyhow::{Context, Result, ensure};
use ring::digest::{Context as Sha256Context, SHA256};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::time::Instant;

/// Result JSON format identifier.
pub const FORMAT: &str = "grm-selective-v1";
/// Pre-committed primary target coverage for cross-method contrasts.
pub const PRIMARY_COVERAGE: f64 = 0.85;
/// Pre-committed coverage ladder evaluated on every dataset, split, learner, and policy.
pub const COVERAGE_LADDER: [f64; 8] = [1.00, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50];
/// Pre-committed error levels for class-conditional Mondrian conformal calibration.
pub const CONFORMAL_ALPHAS: [f64; 6] = [0.01, 0.02, 0.05, 0.10, 0.15, 0.20];
/// Minimum class-conditional denominator below which rates are flagged sparse.
pub const SPARSE_DENOMINATOR_MIN: usize = 25;
/// Two-sided significance level for exact Clopper-Pearson confidence intervals (95%).
pub const CI_ALPHA: f64 = INTERVAL_ALPHA;
/// L2 penalty for the strictly convex monotone joint margin+distance logistic model.
pub const JOINT_L2_LAMBDA: f64 = 0.05;
/// Mash distance cap: sketches sharing zero hashes take distance `1.0` and are
/// never called by calibrated distance rules.
pub const MASH_DISTANCE_CAP: f64 = 1.0;
/// Deterministic, label-blind tie-breaking rule identifier.
pub const TIE_RULE: &str = "splitmix64(fnv1a64(selective-tie/<seed>/<scheme>/<fold>/<sample_pos>))";
/// The four auditable selection/abstention policies in fixed output order.
pub const POLICIES: [&str; 4] = [
    "outcome_blind",
    "score_margin",
    "mash_distance",
    "margin_plus_distance",
];
/// Binary header for optional `species/<slug>/sketches.bin`.
const SKETCHES_BIN_MAGIC: &[u8; 8] = b"GRMSK001";
/// Wave 8D probability clipping epsilon for stable logit/prior-odds shifts.
pub const PROB_CLIP_EPS: f64 = 1e-6;
/// Wave 8D primary asymmetric clinical error-cost ratio (`C_FN : C_FP = 3:1`, `t* = 0.25`).
pub const PRIMARY_CLINICAL_COST_RATIO: f64 = 3.0;
/// Wave 8D high-acuity asymmetric clinical error-cost ratio (`C_FN : C_FP = 5:1`, `t* = 1/6`).
pub const HIGH_ACUITY_COST_RATIO: f64 = 5.0;
/// Area 4B-v2 default symmetric conformal error level (`alpha_r = alpha_s = 0.10`).
pub const CONFORMAL_V2_DEFAULT_ALPHA: f64 = 0.10;
/// Area 4B-v2 asymmetric clinical risk preset resistant error level (`alpha_r = 0.05`).
pub const CONFORMAL_V2_ASYM_ALPHA_R: f64 = 0.05;
/// Area 4B-v2 asymmetric clinical risk preset susceptible error level (`alpha_s = 0.10`).
pub const CONFORMAL_V2_ASYM_ALPHA_S: f64 = 0.10;

static SINK: OnceLock<PathBuf> = OnceLock::new();
static CLINICAL_CAL: OnceLock<ClinicalCalibrationConfig> = OnceLock::new();
static CONFORMAL_V2_NONEMPTY: OnceLock<bool> = OnceLock::new();

#[cfg(test)]
type Captured = Option<Vec<(String, String)>>;

#[cfg(test)]
thread_local! {
    static CAPTURED: std::cell::RefCell<Captured> = const { std::cell::RefCell::new(None) };
    static TEST_CLINICAL_CAL: std::cell::RefCell<Option<ClinicalCalibrationConfig>> = const { std::cell::RefCell::new(None) };
    static TEST_CONFORMAL_V2_NONEMPTY: std::cell::RefCell<Option<bool>> = const { std::cell::RefCell::new(None) };
}

/// Opt-in Wave 8D clinical probability calibration, Bayes prior-odds shift,
/// asymmetric error-cost thresholding, and fixed-temperature Mondrian + LSWC config.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ClinicalCalibrationConfig {
    /// Optional target deployment resistance prevalence `pi_t` in `(0, 1)`.
    /// When `None`, stays on each fold's training prevalence (`pi_t = pi_s`).
    pub target_prior: Option<f64>,
    /// Asymmetric clinical FN:FP cost ratio (`3.0` primary `t*=0.25`, `5.0` high-acuity `t*=0.167`).
    pub cost_ratio: f64,
    /// Enable fixed-temperature Mondrian + Label-Shift Weighted Conformal (`LSWC`) sets.
    pub fixed_temp_lswc: bool,
}

impl Default for ClinicalCalibrationConfig {
    fn default() -> Self {
        Self {
            target_prior: None,
            cost_ratio: PRIMARY_CLINICAL_COST_RATIO,
            fixed_temp_lswc: true,
        }
    }
}

/// Turns on opt-in Wave 8D clinical calibration & LSWC output alongside `--exp-selective`.
/// Off by default so existing `grm-selective-v1` output stays byte-for-byte unchanged.
pub fn enable_clinical_calibration(cfg: ClinicalCalibrationConfig) -> Result<()> {
    if let Some(pi_t) = cfg.target_prior {
        ensure!(
            pi_t.is_finite() && pi_t > 0.0 && pi_t < 1.0,
            "target_prior must be finite and strictly in (0, 1), got {pi_t}"
        );
    }
    ensure!(
        cfg.cost_ratio.is_finite() && cfg.cost_ratio > 0.0,
        "cost_ratio must be finite and positive, got {}",
        cfg.cost_ratio
    );
    CLINICAL_CAL
        .set(cfg)
        .map_err(|_| anyhow::anyhow!("clinical calibration settings are already set"))
}

/// Active opt-in Wave 8D clinical calibration settings, if enabled.
pub fn clinical_calibration_config() -> Option<ClinicalCalibrationConfig> {
    #[cfg(test)]
    if let Some(cfg) = TEST_CLINICAL_CAL.with(|c| *c.borrow()) {
        return Some(cfg);
    }
    CLINICAL_CAL.get().copied()
}

#[cfg(test)]
pub(crate) fn with_clinical_calibration<R>(
    cfg: ClinicalCalibrationConfig,
    f: impl FnOnce() -> R,
) -> R {
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            TEST_CLINICAL_CAL.with(|c| *c.borrow_mut() = None);
        }
    }
    TEST_CLINICAL_CAL.with(|c| *c.borrow_mut() = Some(cfg));
    let _reset = Reset;
    f()
}

/// Opt-in Area 4B-v2 non-empty Mondrian guard (`{}` -> `{R, S}`).
/// Off by default so all existing rev14 `grm-selective-v1` outputs stay
/// byte-for-byte identical when not explicitly enabled.
pub fn enable_conformal_v2_nonempty() -> Result<()> {
    CONFORMAL_V2_NONEMPTY
        .set(true)
        .map_err(|_| anyhow::anyhow!("conformal v2 non-empty guard is already set"))
}

/// Whether the opt-in Area 4B-v2 non-empty Mondrian guard (`{}` -> `{R, S}`) is active.
pub fn conformal_v2_nonempty_enabled() -> bool {
    #[cfg(test)]
    if let Some(flag) = TEST_CONFORMAL_V2_NONEMPTY.with(|c| *c.borrow()) {
        return flag;
    }
    CONFORMAL_V2_NONEMPTY.get().copied().unwrap_or(false)
}

#[cfg(test)]
pub(crate) fn with_conformal_v2_nonempty<R>(enabled: bool, f: impl FnOnce() -> R) -> R {
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            TEST_CONFORMAL_V2_NONEMPTY.with(|c| *c.borrow_mut() = None);
        }
    }
    TEST_CONFORMAL_V2_NONEMPTY.with(|c| *c.borrow_mut() = Some(enabled));
    let _reset = Reset;
    f()
}

/// Area 4B-v2 non-empty conformal set guard: maps an empty prediction set
/// `(false, false)` (`{}`) to conservative abstention `(true, true)` (`{R, S}`),
/// preserving singletons `(true, false)` / `(false, true)` and `{R, S}` verbatim.
#[inline]
pub fn apply_nonempty_conformal_guard(has_r: bool, has_s: bool) -> (bool, bool) {
    if !has_r && !has_s {
        (true, true)
    } else {
        (has_r, has_s)
    }
}

/// Area 4B-v2 risk presets for opt-in non-empty Mondrian conformal calibration.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum ConformalV2Preset {
    /// Standard symmetric class-conditional risk (`alpha_r = 0.10`, `alpha_s = 0.10`).
    Symmetric,
    /// Asymmetric clinical risk (`alpha_r = 0.05`, `alpha_s = 0.10`).
    AsymmetricClinical,
    /// Explicit class-conditional risk pair `(alpha_r, alpha_s)`.
    Custom { alpha_r: f64, alpha_s: f64 },
}

impl ConformalV2Preset {
    /// Returns `(alpha_r, alpha_s)` after validating both lie strictly in `(0, 1)`.
    pub fn alphas(self) -> Result<(f64, f64)> {
        let (ar, as_) = match self {
            Self::Symmetric => (CONFORMAL_V2_DEFAULT_ALPHA, CONFORMAL_V2_DEFAULT_ALPHA),
            Self::AsymmetricClinical => (CONFORMAL_V2_ASYM_ALPHA_R, CONFORMAL_V2_ASYM_ALPHA_S),
            Self::Custom { alpha_r, alpha_s } => (alpha_r, alpha_s),
        };
        ensure!(
            ar.is_finite() && ar > 0.0 && ar < 1.0,
            "alpha_r must be finite and strictly in (0, 1), got {ar}"
        );
        ensure!(
            as_.is_finite() && as_ > 0.0 && as_ < 1.0,
            "alpha_s must be finite and strictly in (0, 1), got {as_}"
        );
        Ok((ar, as_))
    }
}

/// Turns the selective-calling experiment on for this process. `dir` is created
/// if missing. A second call fails.
pub fn enable(dir: &Path) -> Result<()> {
    std::fs::create_dir_all(dir).with_context(|| format!("create {}", dir.display()))?;
    SINK.set(dir.to_path_buf())
        .map_err(|_| anyhow::anyhow!("the selective-calling output folder is already set"))
}

/// Whether `enable` has run in this process (or, in a unit test, `capture` is
/// active on this thread).
pub fn enabled() -> bool {
    SINK.get().is_some() || capturing()
}

#[cfg(not(test))]
fn capturing() -> bool {
    false
}

#[cfg(test)]
fn capturing() -> bool {
    CAPTURED.with(|c| c.borrow().is_some())
}

#[cfg(test)]
pub(crate) fn capture<R>(f: impl FnOnce() -> R) -> (R, Vec<(String, String)>) {
    CAPTURED.with(|c| *c.borrow_mut() = Some(Vec::new()));
    let result = f();
    let files = CAPTURED.with(|c| c.borrow_mut().take()).unwrap_or_default();
    (result, files)
}

fn write_result(name: &str, text: String) -> Result<()> {
    #[cfg(test)]
    {
        let taken = CAPTURED.with(|c| {
            c.borrow_mut()
                .as_mut()
                .map(|v| v.push((name.to_string(), text.clone())))
                .is_some()
        });
        if taken {
            return Ok(());
        }
    }
    let dir = SINK.get().expect("selective enabled");
    let path = dir.join(name);
    let tmp = dir.join(format!("{name}.tmp"));
    std::fs::write(&tmp, text).with_context(|| format!("write {}", tmp.display()))?;
    std::fs::rename(&tmp, &path).with_context(|| format!("replace {}", path.display()))
}

/// Output filename for one dataset, split scheme, and evaluation seed.
pub fn file_name(dataset: &str, scheme: &str, seed: u64) -> String {
    format!("{dataset}.{scheme}-s{seed}.selective.json")
}

/// Run settings recorded in every `grm-selective-v1` file so stale outputs
/// from a prior run with different settings are detected and rewritten.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SelectiveRunSettings {
    pub folds: usize,
    pub inner_folds: usize,
    pub min_support: u32,
    pub screened_features: usize,
    pub scm_max_rules: usize,
    pub cart_max_depth: u32,
    pub rf_n_trees: usize,
    pub rf_subsample: f64,
    pub rf_max_depth: u32,
    pub rf_min_leaf: u32,
    pub gbt_rounds: usize,
    pub gbt_learning_rate: f64,
    pub gbt_max_depth: u32,
    pub gbt_lambda: f64,
    pub gbt_min_child_weight: f64,
    pub gbt_colsample: f64,
    pub gbt_patience: usize,
    pub lasso_lambdas: usize,
    pub seed: u64,
    pub learners: Vec<String>,
}

impl SelectiveRunSettings {
    pub fn from_eval(cfg: &EvalConfig, min_support: u32) -> Self {
        Self {
            folds: cfg.folds,
            inner_folds: cfg.inner_folds,
            min_support,
            screened_features: cfg.screened_features,
            scm_max_rules: cfg.scm_max_rules,
            cart_max_depth: cfg.cart_max_depth,
            rf_n_trees: cfg.forest.n_trees,
            rf_subsample: cfg.forest.subsample,
            rf_max_depth: cfg.forest.max_depth,
            rf_min_leaf: cfg.forest.min_leaf,
            gbt_rounds: cfg.gbt.rounds,
            gbt_learning_rate: cfg.gbt.learning_rate,
            gbt_max_depth: cfg.gbt.max_depth,
            gbt_lambda: cfg.gbt.lambda,
            gbt_min_child_weight: cfg.gbt.min_child_weight,
            gbt_colsample: cfg.gbt.colsample,
            gbt_patience: cfg.gbt.patience,
            lasso_lambdas: cfg.lasso_lambdas,
            seed: cfg.seed,
            learners: LEARNERS.iter().map(|s| (*s).to_string()).collect(),
        }
    }
}

fn strip_seconds(value: &mut serde_json::Value) {
    match value {
        serde_json::Value::Object(map) => {
            map.remove("seconds");
            for v in map.values_mut() {
                strip_seconds(v);
            }
        }
        serde_json::Value::Array(items) => {
            for v in items {
                strip_seconds(v);
            }
        }
        _ => {}
    }
}

/// Canonical lowercase hex SHA-256 of a JSON report/result after recursively
/// removing every `"seconds"` wall-clock timer key.
pub fn strip_seconds_sha256(value: &serde_json::Value) -> String {
    let mut cloned = value.clone();
    strip_seconds(&mut cloned);
    let bytes = serde_json::to_vec(&cloned).expect("serialize stripped JSON");
    crate::research::sha256(&bytes)
}

/// Pre-committed constants embedded in every `grm-selective-v1` file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SelectiveConstants {
    pub primary_coverage: f64,
    pub coverage_ladder: Vec<f64>,
    pub conformal_alphas: Vec<f64>,
    pub sparse_denominator_min: usize,
    pub ci_alpha: f64,
    pub joint_l2_lambda: f64,
    pub tie_rule: String,
}

impl SelectiveConstants {
    pub fn frozen() -> Self {
        Self {
            primary_coverage: PRIMARY_COVERAGE,
            coverage_ladder: COVERAGE_LADDER.to_vec(),
            conformal_alphas: CONFORMAL_ALPHAS.to_vec(),
            sparse_denominator_min: SPARSE_DENOMINATOR_MIN,
            ci_alpha: CI_ALPHA,
            joint_l2_lambda: JOINT_L2_LAMBDA,
            tie_rule: TIE_RULE.to_string(),
        }
    }
}

// ------------------------------------------------ sketches & Mash distances

/// Symmetric row-major `n x n` Mash distance matrix over cohort sample indices.
/// Inactive samples (e.g. `Role::Unused` in a fold file) store `f32::NAN` so
/// any accidental read outside active folds is caught immediately.
#[derive(Clone, Debug)]
pub struct DistanceMatrix {
    pub n: usize,
    pub k: usize,
    pub sketch_size: usize,
    pub values: Vec<f32>,
}

impl DistanceMatrix {
    /// Builds an `n x n` symmetric Mash distance matrix from per-sample bottom-s sketches.
    pub fn from_sketches(sketches: &[Vec<u64>], sketch_size: usize, k: usize) -> Self {
        let n = sketches.len();
        let values = cluster::distance_matrix(sketches, sketch_size, k);
        Self {
            n,
            k,
            sketch_size,
            values,
        }
    }

    /// Builds a distance matrix directly from a row-major `n x n` slice (for tests).
    pub fn from_dense(n: usize, k: usize, sketch_size: usize, values: Vec<f32>) -> Result<Self> {
        ensure!(
            values.len() == n * n,
            "distance matrix expects {} entries, got {}",
            n * n,
            values.len()
        );
        Ok(Self {
            n,
            k,
            sketch_size,
            values,
        })
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f32 {
        self.values[i * self.n + j]
    }

    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f32) {
        self.values[i * self.n + j] = v;
    }
}

/// Availability and provenance of the cohort Mash distance matrix.
/// Never records any genome ID.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct DistanceStatus {
    pub available: bool,
    pub source: Option<String>,
    pub k: Option<usize>,
    pub sketch_size: Option<usize>,
    pub unavailable_reason: Option<String>,
}

/// Loaded cohort distance matrix together with its zero-ID status metadata
/// and canonical SHA-256 of the sketch inputs inspected for active genomes.
#[derive(Clone, Debug)]
pub struct LoadedDistances {
    pub matrix: Option<DistanceMatrix>,
    pub status: DistanceStatus,
    pub sketch_inputs_sha256: Option<String>,
}

impl LoadedDistances {
    pub fn unavailable(reason: impl Into<String>) -> Self {
        Self {
            matrix: None,
            status: DistanceStatus {
                available: false,
                source: None,
                k: None,
                sketch_size: None,
                unavailable_reason: Some(reason.into()),
            },
            sketch_inputs_sha256: None,
        }
    }

    pub fn from_matrix(matrix: DistanceMatrix, source: impl Into<String>) -> Self {
        let status = DistanceStatus {
            available: true,
            source: Some(source.into()),
            k: Some(matrix.k),
            sketch_size: Some(matrix.sketch_size),
            unavailable_reason: None,
        };
        Self {
            matrix: Some(matrix),
            status,
            sketch_inputs_sha256: None,
        }
    }
}

/// Writes an optional `species/<slug>/sketches.bin` sidecar.
pub fn write_sketches_bin(
    path: &Path,
    k: usize,
    sketch_size: usize,
    sketches: &[(String, Vec<u64>)],
) -> Result<()> {
    ensure!(
        k > 0 && sketch_size > 0,
        "sketches.bin requires positive k and sketch_size"
    );
    let mut buf = Vec::new();
    buf.extend_from_slice(SKETCHES_BIN_MAGIC);
    buf.extend_from_slice(&(u32::try_from(k)?).to_le_bytes());
    buf.extend_from_slice(&(u32::try_from(sketch_size)?).to_le_bytes());
    buf.extend_from_slice(&(u32::try_from(sketches.len())?).to_le_bytes());
    for (id, hashes) in sketches {
        let id_bytes = id.as_bytes();
        buf.extend_from_slice(&(u32::try_from(id_bytes.len())?).to_le_bytes());
        buf.extend_from_slice(id_bytes);
        buf.extend_from_slice(&(u32::try_from(hashes.len())?).to_le_bytes());
        for &h in hashes {
            buf.extend_from_slice(&h.to_le_bytes());
        }
    }
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).with_context(|| format!("create {}", parent.display()))?;
    }
    let tmp = path.with_extension("bin.tmp");
    std::fs::write(&tmp, &buf).with_context(|| format!("write {}", tmp.display()))?;
    std::fs::rename(&tmp, path).with_context(|| format!("replace {}", path.display()))
}

/// Reads an optional `species/<slug>/sketches.bin` sidecar.
pub fn read_sketches_bin(path: &Path) -> Result<(usize, usize, HashMap<String, Vec<u64>>)> {
    let bytes = std::fs::read(path).with_context(|| format!("read {}", path.display()))?;
    parse_sketches_bin(&bytes)
}

fn parse_sketches_bin(bytes: &[u8]) -> Result<(usize, usize, HashMap<String, Vec<u64>>)> {
    ensure!(
        bytes.len() >= 20 && &bytes[..8] == SKETCHES_BIN_MAGIC,
        "sketches sidecar has invalid magic header"
    );
    let mut pos = 8usize;
    let read_u32 = |pos: &mut usize| -> Result<u32> {
        ensure!(*pos + 4 <= bytes.len(), "truncated sketches sidecar");
        let v = u32::from_le_bytes(bytes[*pos..*pos + 4].try_into().unwrap());
        *pos += 4;
        Ok(v)
    };
    let k = read_u32(&mut pos)? as usize;
    let sketch_size = read_u32(&mut pos)? as usize;
    let count = read_u32(&mut pos)? as usize;
    ensure!(
        k > 0 && sketch_size > 0,
        "sketches sidecar has invalid k or sketch_size"
    );
    let mut map = HashMap::with_capacity(count);
    for _ in 0..count {
        let id_len = read_u32(&mut pos)? as usize;
        ensure!(pos + id_len <= bytes.len(), "truncated sketches sidecar id");
        let id = std::str::from_utf8(&bytes[pos..pos + id_len])
            .context("non-UTF-8 genome id in sketches sidecar")?
            .to_string();
        pos += id_len;
        let h_len = read_u32(&mut pos)? as usize;
        let byte_len = h_len
            .checked_mul(8)
            .context("overflow in sketches sidecar length")?;
        ensure!(
            pos + byte_len <= bytes.len(),
            "truncated sketches sidecar hashes"
        );
        let mut hashes = Vec::with_capacity(h_len);
        for &chunk in bytes[pos..pos + byte_len].as_chunks::<8>().0 {
            hashes.push(u64::from_le_bytes(chunk));
        }
        pos += byte_len;
        ensure!(
            hashes.windows(2).all(|w| w[0] < w[1]),
            "sketches sidecar holds unsorted or duplicate hashes"
        );
        map.insert(id, hashes);
    }
    ensure!(pos == bytes.len(), "trailing bytes in sketches sidecar");
    Ok((k, sketch_size, map))
}

fn read_cached_species_check_sketch(layout: &Layout, genome_id: &str) -> Option<Vec<u64>> {
    let path = species_check::sketch_path(layout, genome_id);
    let bytes = std::fs::read(path).ok()?;
    let sketch: GenomeSketch = serde_json::from_slice(&bytes).ok()?;
    if sketch.k == species_check::K
        && sketch.sketch_size == species_check::SKETCH
        && sketch.genome_id == genome_id
        && sketch.sketch.windows(2).all(|w| w[0] < w[1])
    {
        Some(sketch.sketch)
    } else {
        None
    }
}

struct CohortSketchInputs {
    k: usize,
    sketch_size: usize,
    active_indices: Vec<usize>,
    sketches: Vec<Vec<u64>>,
    used_bin: bool,
    used_cache: bool,
    missing: usize,
    malformed_bin: bool,
    sha256: String,
}

fn sha256_hex_finish(ctx: Sha256Context) -> String {
    ctx.finish()
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

fn read_cohort_sketch_inputs(
    layout: &Layout,
    slug: &str,
    sample_ids: &[String],
    active: &Bits,
    collect_sketches: bool,
) -> Result<CohortSketchInputs> {
    let n = sample_ids.len();
    ensure!(
        active.len() == n,
        "active mask length {} differs from cohort size {n}",
        active.len()
    );
    let active_indices: Vec<usize> = active.iter_ones().collect();
    let mut ctx = Sha256Context::new(&SHA256);
    ctx.update(b"grm-selective-sketch-inputs-v1\0");

    let mut k = species_check::K;
    let mut sketch_size = species_check::SKETCH;

    if active_indices.is_empty() {
        ctx.update(&(n as u64).to_le_bytes());
        ctx.update(&0u64.to_le_bytes());
        ctx.update(&(k as u64).to_le_bytes());
        ctx.update(&(sketch_size as u64).to_le_bytes());
        ctx.update(&[0u8]);
        return Ok(CohortSketchInputs {
            k,
            sketch_size,
            active_indices,
            sketches: Vec::new(),
            used_bin: false,
            used_cache: false,
            missing: 0,
            malformed_bin: false,
            sha256: sha256_hex_finish(ctx),
        });
    }

    let sidecar = layout.species_dir(slug).join("sketches.bin");
    let mut bin_map: Option<HashMap<String, Vec<u64>>> = None;
    let mut malformed_bin = false;
    let mut malformed_raw: Option<Vec<u8>> = None;
    let sidecar_state: u8 = match std::fs::read(&sidecar) {
        Ok(raw) => match parse_sketches_bin(&raw) {
            Ok((bk, bs, map)) => {
                k = bk;
                sketch_size = bs;
                bin_map = Some(map);
                1
            }
            Err(_) => {
                malformed_bin = true;
                malformed_raw = Some(raw);
                2
            }
        },
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => 0,
        Err(_) => {
            malformed_bin = true;
            2
        }
    };

    ctx.update(&(n as u64).to_le_bytes());
    ctx.update(&(active_indices.len() as u64).to_le_bytes());
    ctx.update(&(k as u64).to_le_bytes());
    ctx.update(&(sketch_size as u64).to_le_bytes());
    ctx.update(&[sidecar_state]);

    if malformed_bin {
        match &malformed_raw {
            Some(raw) => {
                ctx.update(&[1u8]);
                ctx.update(&(raw.len() as u64).to_le_bytes());
                ctx.update(raw);
            }
            None => {
                ctx.update(&[0u8]);
            }
        }
        for &idx in &active_indices {
            let id = &sample_ids[idx];
            ctx.update(&(idx as u64).to_le_bytes());
            ctx.update(&(id.len() as u64).to_le_bytes());
            ctx.update(id.as_bytes());
            ctx.update(&[0u8]);
        }
        return Ok(CohortSketchInputs {
            k,
            sketch_size,
            active_indices,
            sketches: Vec::new(),
            used_bin: false,
            used_cache: false,
            missing: 0,
            malformed_bin: true,
            sha256: sha256_hex_finish(ctx),
        });
    }

    let can_fallback_cache = k == species_check::K && sketch_size == species_check::SKETCH;
    let mut sketches = if collect_sketches {
        Vec::with_capacity(active_indices.len())
    } else {
        Vec::new()
    };
    let mut used_bin = false;
    let mut used_cache = false;
    let mut missing = 0usize;

    for &idx in &active_indices {
        let id = &sample_ids[idx];
        ctx.update(&(idx as u64).to_le_bytes());
        ctx.update(&(id.len() as u64).to_le_bytes());
        ctx.update(id.as_bytes());
        if let Some(h) = bin_map.as_ref().and_then(|m| m.get(id)) {
            ctx.update(&[1u8]);
            ctx.update(&(h.len() as u64).to_le_bytes());
            for &v in h {
                ctx.update(&v.to_le_bytes());
            }
            if collect_sketches && missing == 0 {
                sketches.push(h.clone());
            }
            used_bin = true;
        } else if can_fallback_cache && let Some(h) = read_cached_species_check_sketch(layout, id) {
            ctx.update(&[2u8]);
            ctx.update(&(h.len() as u64).to_le_bytes());
            for &v in &h {
                ctx.update(&v.to_le_bytes());
            }
            if collect_sketches && missing == 0 {
                sketches.push(h);
            }
            used_cache = true;
        } else {
            ctx.update(&[0u8]);
            missing += 1;
            if collect_sketches {
                sketches.clear();
            }
        }
    }

    Ok(CohortSketchInputs {
        k,
        sketch_size,
        active_indices,
        sketches,
        used_bin,
        used_cache,
        missing,
        malformed_bin: false,
        sha256: sha256_hex_finish(ctx),
    })
}

/// Canonical lowercase hex SHA-256 of the cohort sketch inputs read for active
/// genomes (`species/<slug>/sketches.bin` and fallback cached
/// `species-check/sketches/<genome_id>.json`), hashing each active genome's
/// sketch with its source and any active genomes lacking a sketch.
pub fn cohort_sketch_inputs_sha256(
    layout: &Layout,
    slug: &str,
    sample_ids: &[String],
    active: &Bits,
) -> Result<String> {
    Ok(read_cohort_sketch_inputs(layout, slug, sample_ids, active, false)?.sha256)
}

/// Loads cohort sketches from `species/<slug>/sketches.bin` (if present) or
/// cached `species-check/sketches/<genome_id>.json` (read-only; never sketches
/// FASTAs), and computes the symmetric pairwise Mash distance matrix via
/// `cluster::distance_matrix` over all active cohort genomes (`active`).
/// Missing sketches are handled gracefully by returning `available = false`
/// with a zero-ID reason. Always populates `sketch_inputs_sha256`.
pub fn load_cohort_distances(
    layout: &Layout,
    slug: &str,
    sample_ids: &[String],
    active: &Bits,
) -> Result<LoadedDistances> {
    let n = sample_ids.len();
    let inputs = read_cohort_sketch_inputs(layout, slug, sample_ids, active, true)?;
    let sha = Some(inputs.sha256);

    if inputs.active_indices.is_empty() {
        return Ok(LoadedDistances {
            sketch_inputs_sha256: sha,
            ..LoadedDistances::unavailable("no active cohort genomes")
        });
    }

    if inputs.malformed_bin {
        return Ok(LoadedDistances {
            sketch_inputs_sha256: sha,
            ..LoadedDistances::unavailable(
                "species sketches.bin sidecar is unreadable or malformed",
            )
        });
    }

    if inputs.missing > 0 {
        return Ok(LoadedDistances {
            sketch_inputs_sha256: sha,
            ..LoadedDistances::unavailable(format!(
                "{} of {} active cohort genomes lack a cached MinHash sketch",
                inputs.missing,
                inputs.active_indices.len()
            ))
        });
    }

    let compact = cluster::distance_matrix(&inputs.sketches, inputs.sketch_size, inputs.k);
    let m = inputs.active_indices.len();
    let mut full = vec![f32::NAN; n * n];
    for (ai, &i) in inputs.active_indices.iter().enumerate() {
        for (aj, &j) in inputs.active_indices.iter().enumerate() {
            full[i * n + j] = compact[ai * m + aj];
        }
    }
    let source = match (inputs.used_bin, inputs.used_cache) {
        (true, false) => "species_sketches_bin",
        (false, true) => "species_check_cache",
        (true, true) => "species_sketches_bin+species_check_cache",
        (false, false) => unreachable!(),
    };
    Ok(LoadedDistances {
        sketch_inputs_sha256: sha,
        ..LoadedDistances::from_matrix(
            DistanceMatrix {
                n,
                k: inputs.k,
                sketch_size: inputs.sketch_size,
                values: full,
            },
            source,
        )
    })
}

/// Fold-safe calibration distances inside outer training fold `train`:
/// `d_inner(i) = min_{j in train, inner_fold[j] != inner_fold[i]} D[i, j]`.
/// Strictly never reads any entry involving samples outside `train`.
pub fn inner_nearest_distances(
    dist: &DistanceMatrix,
    train: &Bits,
    inner_fold: &[usize],
) -> Result<Vec<f64>> {
    ensure!(
        dist.n == train.len() && dist.n == inner_fold.len(),
        "distance matrix and fold dimensions differ"
    );
    let train_idx: Vec<usize> = train.iter_ones().collect();
    let mut out = vec![f64::NAN; dist.n];
    for &i in &train_idx {
        let fi = inner_fold[i];
        ensure!(fi != usize::MAX, "training sample lacks an inner fold");
        let mut best = f32::INFINITY;
        for &j in &train_idx {
            if inner_fold[j] != fi {
                let d = dist.get(i, j);
                ensure!(d.is_finite(), "non-finite distance inside training fold");
                if d < best {
                    best = d;
                }
            }
        }
        ensure!(
            best.is_finite(),
            "no out-of-inner-fold training reference for calibration distance"
        );
        out[i] = best as f64;
    }
    Ok(out)
}

/// Fold-safe outer test distances for `u in test` strictly against outer
/// training references `train`:
/// `d_outer(u) = min_{j in train} D[u, j]`.
/// Strictly never reads `D[u, v]` for `v in test` or unused samples.
pub fn outer_nearest_distances(
    dist: &DistanceMatrix,
    train: &Bits,
    test: &Bits,
) -> Result<Vec<f64>> {
    ensure!(
        dist.n == train.len() && dist.n == test.len(),
        "distance matrix and mask dimensions differ"
    );
    ensure!(
        train.and(test).count() == 0,
        "outer test fold overlaps outer training fold"
    );
    let train_idx: Vec<usize> = train.iter_ones().collect();
    ensure!(
        !train_idx.is_empty(),
        "outer training fold is empty for distance calculation"
    );
    let mut out = vec![f64::NAN; dist.n];
    for u in test.iter_ones() {
        let mut best = f32::INFINITY;
        for &j in &train_idx {
            let d = dist.get(u, j);
            ensure!(d.is_finite(), "non-finite distance between test and train");
            if d < best {
                best = d;
            }
        }
        out[u] = best as f64;
    }
    Ok(out)
}

// ------------------------------------------------ tie-breaking & retention

#[inline]
fn splitmix64_mix(mut h: u64) -> u64 {
    h ^= h >> 30;
    h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94d0_49bb_1331_11eb);
    h ^= h >> 31;
    h
}

/// Frozen deterministic, label-blind tie-breaking rank derived solely from
/// `(seed, scheme, fold, sample_pos)`, finalized with SplitMix64 avalanche
/// mixing. Smaller values win ties first.
pub fn tie_rank(seed: u64, scheme: &str, fold: usize, sample_pos: usize) -> u64 {
    let mut h = Fnv::new();
    h.bytes(format!("selective-tie/{seed}/{scheme}/{fold}/{sample_pos}").as_bytes());
    splitmix64_mix(h.0)
}

/// Deterministic label-blind uniform score in `[0.0, 1.0)` derived from
/// `tie_rank`, higher values retained first (`1.0 - u`, matching smaller
/// `tie_rank` retained first).
pub fn blind_confidence(seed: u64, scheme: &str, fold: usize, sample_pos: usize) -> f64 {
    const SCALE: f64 = 1.0 / ((1u64 << 53) as f64);
    let top53 = tie_rank(seed, scheme, fold, sample_pos) >> 11;
    1.0 - (top53 as f64) * SCALE
}

/// Exact integer `floor(c * n)` avoiding floating-point rounding on ladder
/// percentages (e.g. `0.70 * 90 = 62.99999999999999` in IEEE-754 floats,
/// whereas exact integer arithmetic gives `63`, not `62`).
pub fn retention_count(coverage: f64, n: usize) -> usize {
    if coverage >= 1.0 {
        return n;
    }
    if coverage <= 0.0 || n == 0 {
        return 0;
    }
    let pct = (coverage * 100.0).round();
    if (coverage * 100.0 - pct).abs() < 1e-12 && (0.0..=100.0).contains(&pct) {
        ((pct as u128 * n as u128) / 100) as usize
    } else {
        (coverage * n as f64).floor().clamp(0.0, n as f64) as usize
    }
}

/// Selects the exact `floor(c * candidates.len())` kept entries in
/// `matched_coverage` mode using `(confidence DESC, tie_rank ASC, sample_pos ASC)`.
/// Returns a boolean mask aligned with `candidates`.
pub fn select_matched_coverage(
    candidates: &[(usize, f64)], // (sample_pos, confidence)
    target_coverage: f64,
    seed: u64,
    scheme: &str,
    fold: usize,
) -> Vec<bool> {
    let n = candidates.len();
    let keep = retention_count(target_coverage, n);
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        let (pos_a, conf_a) = candidates[a];
        let (pos_b, conf_b) = candidates[b];
        conf_b
            .total_cmp(&conf_a)
            .then_with(|| {
                tie_rank(seed, scheme, fold, pos_a).cmp(&tie_rank(seed, scheme, fold, pos_b))
            })
            .then_with(|| pos_a.cmp(&pos_b))
    });
    let mut kept = vec![false; n];
    for &idx in order.iter().take(keep) {
        kept[idx] = true;
    }
    kept
}

// ------------------------------------------ calibration & joint risk model

/// Threshold calibrated on descending confidence scores over `T_f` to retain
/// `retention_count(c, values.len())` calibration samples.
fn calibrate_confidence_threshold(values: &[f64], target_coverage: f64) -> f64 {
    let m = values.len();
    let k_keep = retention_count(target_coverage, m);
    if m == 0 || k_keep >= m {
        return f64::NEG_INFINITY;
    }
    if k_keep == 0 {
        return f64::INFINITY;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| b.total_cmp(a));
    if sorted[k_keep - 1] > sorted[k_keep] {
        0.5 * (sorted[k_keep - 1] + sorted[k_keep])
    } else {
        sorted[k_keep - 1]
    }
}

/// Midpoint strictly below `hi` given `lo < hi`, falling back to `lo` if
/// floating-point rounding collapses the midpoint onto `hi`.
fn strict_lower_midpoint(lo: f64, hi: f64) -> f64 {
    let mid = 0.5 * (lo + hi);
    if mid < hi { mid } else { lo }
}

/// Midpoint strictly above `lo` given `hi > lo`, falling back to `hi` if
/// floating-point rounding collapses the midpoint onto `lo`.
fn strict_upper_midpoint(hi: f64, lo: f64) -> f64 {
    let mid = 0.5 * (hi + lo);
    if mid > lo { mid } else { hi }
}

/// Threshold `tau_d` calibrated on ascending Mash distances over `T_f` so
/// `d < MASH_DISTANCE_CAP && d <= tau_d` calls at most `retention_count(c, n)`
/// calibration samples, never calls a cap-distance genome (`d >= 1.0`), and
/// declines any tied block spanning across the keep rank.
fn calibrate_distance_threshold(distances: &[f64], target_coverage: f64) -> f64 {
    let k_keep = retention_count(target_coverage, distances.len());
    if k_keep == 0 {
        return -1.0;
    }
    let mut sorted = distances.to_vec();
    sorted.sort_by(f64::total_cmp);
    let m = sorted.partition_point(|&d| d < MASH_DISTANCE_CAP);
    if m == 0 {
        return -1.0;
    }
    if k_keep >= m {
        return strict_lower_midpoint(sorted[m - 1], MASH_DISTANCE_CAP);
    }
    if sorted[k_keep - 1] < sorted[k_keep] {
        strict_lower_midpoint(sorted[k_keep - 1], sorted[k_keep])
    } else {
        let tied_val = sorted[k_keep - 1];
        let mut start = k_keep - 1;
        while start > 0 && sorted[start - 1] == tied_val {
            start -= 1;
        }
        if start == 0 {
            -1.0
        } else {
            strict_lower_midpoint(sorted[start - 1], tied_val)
        }
    }
}

/// Threshold `tau_joint` calibrated on descending joint-model confidences of
/// sub-cap (`d < MASH_DISTANCE_CAP`) training samples over `T_f` so calibrated
/// `margin_plus_distance` never calls a cap-distance genome (`d >= 1.0`), and
/// declines any tied block spanning the keep rank `retention_count(c, n)` for
/// every weight so ties never over-call.
fn calibrate_joint_threshold(joint_confs: &[f64], distances: &[f64], target_coverage: f64) -> f64 {
    let k_keep = retention_count(target_coverage, joint_confs.len());
    let mut callable: Vec<f64> = joint_confs
        .iter()
        .zip(distances)
        .filter_map(|(&conf, &d)| (d < MASH_DISTANCE_CAP).then_some(conf))
        .collect();
    let m = callable.len();
    if k_keep == 0 || m == 0 {
        let max_all = joint_confs
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        return if max_all.is_finite() {
            max_all + 1.0
        } else {
            1.0
        };
    }
    callable.sort_by(|a, b| b.total_cmp(a));
    if target_coverage >= 1.0 {
        return callable[m - 1] - 1.0;
    }
    if k_keep >= m {
        return callable[m - 1];
    }
    if callable[k_keep - 1] > callable[k_keep] {
        strict_upper_midpoint(callable[k_keep - 1], callable[k_keep])
    } else {
        let tied_val = callable[k_keep - 1];
        let mut start = k_keep - 1;
        while start > 0 && callable[start - 1] == tied_val {
            start -= 1;
        }
        if start == 0 {
            tied_val + 1.0
        } else {
            strict_upper_midpoint(callable[start - 1], tied_val)
        }
    }
}

/// Finite-sample Mondrian conformal quantile at significance `alpha` on sorted
/// ascending nonconformity scores. `None` represents `+infinity` (always
/// include the class in the prediction set).
pub fn conformal_quantile(sorted_nc: &[f64], alpha: f64) -> Option<f64> {
    let n = sorted_nc.len();
    if n == 0 {
        return None;
    }
    let rank = (((n + 1) as f64) * (1.0 - alpha)).ceil() as usize;
    if rank == 0 {
        Some(-1.0)
    } else if rank > n {
        None
    } else {
        Some(sorted_nc[rank - 1])
    }
}

/// Clipped log-odds `ln(p / (1 - p))` with numerical guard `PROB_CLIP_EPS`.
pub fn logit_clipped(p: f64) -> f64 {
    let pc = p.clamp(PROB_CLIP_EPS, 1.0 - PROB_CLIP_EPS);
    (pc / (1.0 - pc)).ln()
}

/// Exact Bayes target-prevalence prior-odds shift:
/// `logit(p_t) = logit(p_s) + logit(pi_t) - logit(pi_s)`.
pub fn prior_odds_shift(p_source: f64, pi_source: f64, pi_target: f64) -> f64 {
    let delta = logit_clipped(pi_target) - logit_clipped(pi_source);
    sigmoid(logit_clipped(p_source) + delta)
}

/// Bayes-optimal asymmetric clinical cost threshold `t* = 1 / (1 + w_vme)`
/// for FN:FP cost ratio `w_vme:1` (`3:1` -> `0.25`, `5:1` -> `1/6`).
pub fn asymmetric_cost_threshold(cost_ratio_fn_to_fp: f64) -> f64 {
    assert!(
        cost_ratio_fn_to_fp.is_finite() && cost_ratio_fn_to_fp > 0.0,
        "cost_ratio_fn_to_fp must be finite and positive"
    );
    1.0 / (1.0 + cost_ratio_fn_to_fp)
}

/// Binary clinical call (`true` = resistant) under asymmetric FN:FP cost ratio.
pub fn clinical_decision(p_target: f64, cost_ratio_fn_to_fp: f64) -> bool {
    p_target >= asymmetric_cost_threshold(cost_ratio_fn_to_fp)
}

/// Wave 8D policy guard: Mash-distance deferral is disabled for probabilistic
/// learners (`rf`, `gbt`, `lasso`) whose calibrated probabilities dominate
/// genomic distance heuristics.
pub fn mash_deferral_disabled_for_learner(learner: &str) -> bool {
    matches!(learner, "rf" | "gbt" | "lasso")
}

/// Fold-safe 2-parameter Platt logit scaler (`p_cal = sigmoid(a * logit(p) + b)`,
/// `a >= 0`) fit strictly on out-of-fold training scores `T_f` using
/// Bayes-smoothed targets and tiny L2 stabilization (`reg = 1e-4`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlattScaler {
    pub slope: f64,
    pub intercept: f64,
    pub pi_train: f64,
    pub n_train: usize,
}

impl PlattScaler {
    /// Fit strictly on training-fold `(scores, labels)` without touching test rows.
    pub fn fit(scores: &[f64], labels: &[bool]) -> Self {
        assert_eq!(scores.len(), labels.len(), "PlattScaler length mismatch");
        let n = scores.len();
        if n == 0 {
            return Self {
                slope: 1.0,
                intercept: 0.0,
                pi_train: 0.5,
                n_train: 0,
            };
        }
        let n_pos = labels.iter().filter(|&&y| y).count() as f64;
        let n_neg = n as f64 - n_pos;
        let pi_train = (n_pos / n as f64).clamp(PROB_CLIP_EPS, 1.0 - PROB_CLIP_EPS);
        if n_pos == 0.0 || n_neg == 0.0 {
            return Self {
                slope: 0.0,
                intercept: logit_clipped(pi_train),
                pi_train,
                n_train: n,
            };
        }
        let z: Vec<f64> = scores.iter().map(|&p| logit_clipped(p)).collect();
        let t_pos = (n_pos + 1.0) / (n_pos + 2.0);
        let t_neg = 1.0 / (n_neg + 2.0);
        let targets: Vec<f64> = labels
            .iter()
            .map(|&y| if y { t_pos } else { t_neg })
            .collect();
        let reg = 1e-4;
        let inv_n = 1.0 / n as f64;

        let obj = |a: f64, b: f64| -> f64 {
            let mut sum = 0.0;
            for (&zi, &ti) in z.iter().zip(&targets) {
                let eta = a * zi + b;
                let sp = if eta >= 0.0 {
                    eta + (-eta).exp().ln_1p()
                } else {
                    eta.exp().ln_1p()
                };
                sum += sp - ti * eta;
            }
            sum * inv_n + 0.5 * reg * ((a - 1.0) * (a - 1.0) + b * b)
        };

        let (mut a, mut b) = (1.0f64, 0.0f64);
        for _ in 0..80 {
            let (mut ga, mut gb, mut haa, mut hab, mut hbb) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for (&zi, &ti) in z.iter().zip(&targets) {
                let q = sigmoid(a * zi + b);
                let w = (q * (1.0 - q)).max(1e-12);
                let diff = q - ti;
                ga += diff * zi;
                gb += diff;
                haa += w * zi * zi;
                hab += w * zi;
                hbb += w;
            }
            ga = ga * inv_n + reg * (a - 1.0);
            gb = gb * inv_n + reg * b;
            haa = haa * inv_n + reg;
            hab *= inv_n;
            hbb = hbb * inv_n + reg;
            let det = haa * hbb - hab * hab;
            if det <= 1e-18 || !det.is_finite() {
                break;
            }
            let mut da = -(hbb * ga - hab * gb) / det;
            let mut db = -(-hab * ga + haa * gb) / det;
            if a <= 0.0 && da < 0.0 {
                da = 0.0;
                db = -gb / hbb;
            }
            let cur = obj(a, b);
            let mut step = 1.0;
            let mut accepted = false;
            while step >= 1e-6 {
                let a_try = (a + step * da).max(0.0);
                let b_try = b + step * db;
                if obj(a_try, b_try) <= cur + 1e-12 {
                    a = a_try;
                    b = b_try;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if !accepted || ((step * da).abs() + (step * db).abs() < 1e-10) {
                break;
            }
        }
        Self {
            slope: a.max(0.0),
            intercept: b,
            pi_train,
            n_train: n,
        }
    }

    /// Source-domain Platt-calibrated probability.
    pub fn transform(&self, p_raw: f64) -> f64 {
        sigmoid(self.slope * logit_clipped(p_raw) + self.intercept)
    }

    /// Target-prevalence Bayes prior-odds shifted calibrated probability.
    pub fn transform_target_prior(&self, p_raw: f64, pi_target: f64) -> f64 {
        prior_odds_shift(self.transform(p_raw), self.pi_train, pi_target)
    }

    /// Deterministic SHA-256 fingerprint of the fitted Platt parameters.
    pub fn state_fingerprint(&self) -> String {
        let mut ctx = Sha256Context::new(&SHA256);
        ctx.update(b"grm-platt-v1:");
        ctx.update(&self.slope.to_bits().to_le_bytes());
        ctx.update(&self.intercept.to_bits().to_le_bytes());
        ctx.update(&self.pi_train.to_bits().to_le_bytes());
        ctx.update(&(self.n_train as u64).to_le_bytes());
        let d = ctx.finish();
        d.as_ref().iter().map(|b| format!("{b:02x}")).collect()
    }
}

/// Tibshirani/Podkopaev finite-sample Label-Shift Weighted Conformal (`LSWC`)
/// quantile: smallest score `q` where
/// `sum_{i: s_i <= q} w_i / (sum_i w_i + test_weight) >= 1 - alpha`,
/// or `None` (`+inf`) when target mass exceeds finite calibration mass.
pub fn lswc_conformal_quantile(
    nc_scores: &[f64],
    weights: &[f64],
    alpha: f64,
    test_weight: f64,
) -> Option<f64> {
    if nc_scores.is_empty()
        || nc_scores.len() != weights.len()
        || !(alpha.is_finite() && alpha > 0.0 && alpha < 1.0)
        || !(test_weight.is_finite() && test_weight >= 0.0)
        || !nc_scores.iter().all(|s| s.is_finite())
        || !weights.iter().all(|w| w.is_finite() && *w >= 0.0)
    {
        return None;
    }
    let w_sum: f64 = weights.iter().copied().sum();
    let total = w_sum + test_weight;
    if total <= 0.0 {
        return None;
    }
    let target = (1.0 - alpha) * total;
    if w_sum + 1e-15 < target {
        return None;
    }
    let mut pairs: Vec<(f64, f64)> = nc_scores
        .iter()
        .copied()
        .zip(weights.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut cum = 0.0;
    for (s, w) in pairs {
        cum += w;
        if cum + 1e-15 >= target {
            return Some(s);
        }
    }
    None
}

/// Side-by-side summary of an Area 4B-v2 non-empty Mondrian conformal evaluation
/// (zero test-prevalence dependence, guaranteed `empty_rate == 0.0`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NonEmptyMondrianSummary {
    pub n: usize,
    pub n_r: usize,
    pub n_s: usize,
    pub alpha_r: f64,
    pub alpha_s: f64,
    pub coverage: f64,
    pub cov_r: Option<f64>,
    pub cov_s: Option<f64>,
    pub class_gap: Option<f64>,
    pub empty_rate: f64,
    pub singleton_rate: f64,
    pub abstain_rate: f64,
    pub vme_called: Option<f64>,
    pub me_called: Option<f64>,
    pub vme_all: f64,
    pub me_all: f64,
}

/// Opt-in Area 4B-v2 fold-safe fixed-temperature Platt + non-empty Mondrian
/// conformal predictor (Rust parity mirror of `scripts/selective/calibration.py`).
///
/// Fit strictly on outer training-fold OOF `(scores, labels)` with zero reads from
/// outer test labels or test prevalence. Maps any empty set `{}` to conservative
/// abstention `{R, S}` so `empty_rate == 0.0` identically.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NonEmptyMondrianCalibrator {
    pub platt: PlattScaler,
    pub nc_r: Vec<f64>,
    pub nc_s: Vec<f64>,
}

impl NonEmptyMondrianCalibrator {
    /// Fit strictly on outer training-fold OOF `(oof_scores_train, y_train)`.
    pub fn fit(oof_scores_train: &[f64], y_train: &[bool]) -> Self {
        assert_eq!(
            oof_scores_train.len(),
            y_train.len(),
            "NonEmptyMondrianCalibrator length mismatch"
        );
        let platt = PlattScaler::fit(oof_scores_train, y_train);
        let mut nc_r = Vec::new();
        let mut nc_s = Vec::new();
        for (&s, &y) in oof_scores_train.iter().zip(y_train) {
            let p_cal = platt.transform(s);
            if y {
                nc_r.push(1.0 - p_cal);
            } else {
                nc_s.push(p_cal);
            }
        }
        nc_r.sort_by(f64::total_cmp);
        nc_s.sort_by(f64::total_cmp);
        Self { platt, nc_r, nc_s }
    }

    /// Finite-sample class-conditional Mondrian quantiles `(q_r, q_s)`.
    pub fn thresholds(&self, alpha_r: f64, alpha_s: f64) -> Result<(Option<f64>, Option<f64>)> {
        let (ar, as_) = ConformalV2Preset::Custom { alpha_r, alpha_s }.alphas()?;
        let q_r = conformal_quantile(&self.nc_r, ar);
        let q_s = conformal_quantile(&self.nc_s, as_);
        Ok((q_r, q_s))
    }

    /// Predicts a single non-empty Mondrian set `(has_r, has_s)` with `{}` -> `{R, S}`.
    pub fn predict_set(&self, score_test: f64, alpha_r: f64, alpha_s: f64) -> Result<(bool, bool)> {
        let (q_r, q_s) = self.thresholds(alpha_r, alpha_s)?;
        let p_cal = self.platt.transform(score_test);
        let raw_r = q_r.is_none_or(|q| (1.0 - p_cal) <= q + 1e-15);
        let raw_s = q_s.is_none_or(|q| p_cal <= q + 1e-15);
        Ok(apply_nonempty_conformal_guard(raw_r, raw_s))
    }

    /// Evaluates held-out `(scores_test, y_test)` under `preset` with zero test-label
    /// influence on calibration and guaranteed `empty_rate == 0.0`.
    pub fn evaluate(
        &self,
        scores_test: &[f64],
        y_test: &[bool],
        preset: ConformalV2Preset,
    ) -> Result<NonEmptyMondrianSummary> {
        ensure!(
            !scores_test.is_empty() && scores_test.len() == y_test.len(),
            "scores_test and y_test must be non-empty and equal length"
        );
        let (alpha_r, alpha_s) = preset.alphas()?;
        let (q_r, q_s) = self.thresholds(alpha_r, alpha_s)?;
        let mut tally = CallTally::default();
        let mut cov_r_hits = 0usize;
        let mut cov_s_hits = 0usize;
        for (&s, &truth_r) in scores_test.iter().zip(y_test) {
            let p_cal = self.platt.transform(s);
            let raw_r = q_r.is_none_or(|q| (1.0 - p_cal) <= q + 1e-15);
            let raw_s = q_s.is_none_or(|q| p_cal <= q + 1e-15);
            let (has_r, has_s) = apply_nonempty_conformal_guard(raw_r, raw_s);
            if truth_r && has_r {
                cov_r_hits += 1;
            } else if !truth_r && has_s {
                cov_s_hits += 1;
            }
            tally.record_conformal(truth_r, has_r, has_s);
        }
        let n = y_test.len();
        let called_r = tally.tp + tally.fn_;
        let called_s = tally.tn + tally.fp;
        let called = called_r + called_s;
        let cov_r = (tally.n_r > 0).then(|| cov_r_hits as f64 / tally.n_r as f64);
        let cov_s = (tally.n_s > 0).then(|| cov_s_hits as f64 / tally.n_s as f64);
        let class_gap = match (cov_r, cov_s) {
            (Some(cr), Some(cs)) => Some((cr - cs).abs()),
            _ => None,
        };
        Ok(NonEmptyMondrianSummary {
            n,
            n_r: tally.n_r,
            n_s: tally.n_s,
            alpha_r,
            alpha_s,
            coverage: tally.conformal_covered as f64 / n as f64,
            cov_r,
            cov_s,
            class_gap,
            empty_rate: tally.abstain_reasons.conformal_empty as f64 / n as f64,
            singleton_rate: called as f64 / n as f64,
            abstain_rate: tally.abstain_reasons.conformal_both as f64 / n as f64,
            vme_called: (called_r > 0).then(|| tally.fn_ as f64 / called_r as f64),
            me_called: (called_s > 0).then(|| tally.fp as f64 / called_s as f64),
            vme_all: tally.fn_ as f64 / tally.n_r.max(1) as f64,
            me_all: tally.fp as f64 / tally.n_s.max(1) as f64,
        })
    }

    /// Deterministic SHA-256 fingerprint of the training-only calibration state.
    pub fn state_fingerprint(&self) -> String {
        let mut ctx = Sha256Context::new(&SHA256);
        ctx.update(b"grm-nonempty-mondrian-v2:");
        ctx.update(self.platt.state_fingerprint().as_bytes());
        ctx.update(&(self.nc_r.len() as u64).to_le_bytes());
        for &v in &self.nc_r {
            ctx.update(&v.to_bits().to_le_bytes());
        }
        ctx.update(&(self.nc_s.len() as u64).to_le_bytes());
        for &v in &self.nc_s {
            ctx.update(&v.to_bits().to_le_bytes());
        }
        sha256_hex_finish(ctx)
    }
}

/// Per-fold fixed-temperature Platt + LSWC calibration parameters (fit strictly on `T_f`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FoldClinicalCalibration {
    pub fold: usize,
    pub platt: PlattScaler,
    pub target_prior: f64,
    pub cost_ratio: f64,
    pub decision_threshold: f64,
    pub mash_deferral_disabled: bool,
    pub lswc_thresholds: Vec<ConformalThresholds>,
}

/// Aggregate Wave 8D clinical calibration & fixed-temperature LSWC summary
/// (emitted ONLY when opt-in `--exp-selective-clinical-cal` / `--exp-selective-target-prior` is active).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ClinicalCalibrationSummary {
    pub cost_ratio: f64,
    pub decision_threshold: f64,
    pub target_prior: Option<f64>,
    pub mash_deferral_disabled: bool,
    pub brier_raw: f64,
    pub brier_calibrated_shifted: f64,
    pub folds: Vec<FoldClinicalCalibration>,
    pub fixed_temp_lswc: Vec<ConformalOperatingPoint>,
}

/// Parameters of the strictly convex monotone L2-regularized logistic
/// error-risk model fit strictly on outer training fold `T_f`:
/// `P(error | m, d) = sigmoid(intercept - weight_margin * z_m + weight_distance * z_d)`
/// with `weight_margin >= 0` and `weight_distance >= 0`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct JointModelParams {
    pub intercept: f64,
    pub weight_margin: f64,
    pub weight_distance: f64,
    pub mean_margin: f64,
    pub sd_margin: f64,
    pub mean_distance: f64,
    pub sd_distance: f64,
    pub l2_lambda: f64,
    pub fallback_equal_weights: bool,
}

impl JointModelParams {
    /// Standardized confidence score `-eta(m, d)` (higher = lower predicted
    /// error risk = more confident to call).
    pub fn confidence(&self, margin: f64, distance: f64) -> f64 {
        let z_m = if self.sd_margin > 1e-12 {
            (margin - self.mean_margin) / self.sd_margin
        } else {
            0.0
        };
        let z_d = if self.sd_distance > 1e-12 {
            (distance - self.mean_distance) / self.sd_distance
        } else {
            0.0
        };
        self.weight_margin * z_m - self.weight_distance * z_d - self.intercept
    }

    /// Predicted error probability `sigmoid(-confidence(m, d))`.
    pub fn error_prob(&self, margin: f64, distance: f64) -> f64 {
        sigmoid(-self.confidence(margin, distance))
    }

    fn z_margin(&self, margin: f64) -> f64 {
        if self.sd_margin > 1e-12 {
            (margin - self.mean_margin) / self.sd_margin
        } else {
            0.0
        }
    }

    fn z_distance(&self, distance: f64) -> f64 {
        if self.sd_distance > 1e-12 {
            (distance - self.mean_distance) / self.sd_distance
        } else {
            0.0
        }
    }
}

#[inline]
fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

#[inline]
fn log1p_exp(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

/// Fits the monotone L2-regularized logistic error-risk model strictly on
/// `(errors, margins, distances)` of outer training fold `T_f`.
///
/// Objective:
/// `(1/m) sum_i [ log(1 + exp(eta_i)) - e_i * eta_i ] + (lambda / 2) (w_m^2 + w_d^2)`
/// where `eta_i = b0 - w_m * z_{m,i} + w_d * z_{d,i}`, subject to `w_m >= 0, w_d >= 0`.
pub fn fit_joint_risk_model(
    errors: &[bool],
    margins: &[f64],
    distances: &[f64],
    lambda: f64,
) -> JointModelParams {
    let m = errors.len();
    assert_eq!(m, margins.len());
    assert_eq!(m, distances.len());
    let mf = m.max(1) as f64;

    let mean_margin = margins.iter().sum::<f64>() / mf;
    let var_margin = margins
        .iter()
        .map(|&v| (v - mean_margin).powi(2))
        .sum::<f64>()
        / mf;
    let sd_margin = var_margin.sqrt();

    let mean_distance = distances.iter().sum::<f64>() / mf;
    let var_distance = distances
        .iter()
        .map(|&v| (v - mean_distance).powi(2))
        .sum::<f64>()
        / mf;
    let sd_distance = var_distance.sqrt();

    let has_m = sd_margin > 1e-12;
    let has_d = sd_distance > 1e-12;
    let z_m: Vec<f64> = margins
        .iter()
        .map(|&v| {
            if has_m {
                (v - mean_margin) / sd_margin
            } else {
                0.0
            }
        })
        .collect();
    let z_d: Vec<f64> = distances
        .iter()
        .map(|&v| {
            if has_d {
                (v - mean_distance) / sd_distance
            } else {
                0.0
            }
        })
        .collect();
    let err: Vec<f64> = errors.iter().map(|&e| if e { 1.0 } else { 0.0 }).collect();
    let err_rate = (err.iter().sum::<f64>() / mf).clamp(1e-6, 1.0 - 1e-6);

    let mut b0 = (err_rate / (1.0 - err_rate)).ln();
    let mut w_m = 0.0f64;
    let mut w_d = 0.0f64;

    let objective = |b0: f64, w_m: f64, w_d: f64| -> f64 {
        let mut loss = 0.0;
        for i in 0..m {
            let eta = b0 - w_m * z_m[i] + w_d * z_d[i];
            loss += log1p_exp(eta) - err[i] * eta;
        }
        loss / mf + 0.5 * lambda * (w_m * w_m + w_d * w_d)
    };

    if m > 0 && (has_m || has_d) {
        let mut cur_obj = objective(b0, w_m, w_d);
        for _ in 0..200 {
            let (prev_b0, prev_wm, prev_wd) = (b0, w_m, w_d);

            // 1. Intercept b0 (unconstrained)
            let (mut g0, mut h0) = (0.0, 0.0);
            for i in 0..m {
                let p = sigmoid(b0 - w_m * z_m[i] + w_d * z_d[i]);
                g0 += p - err[i];
                h0 += p * (1.0 - p);
            }
            let step0 = (g0 / mf) / (h0 / mf + 1e-9);
            let mut alpha = 1.0;
            while alpha >= 1e-6 {
                let cand = b0 - alpha * step0;
                let obj = objective(cand, w_m, w_d);
                if obj <= cur_obj + 1e-15 {
                    b0 = cand;
                    cur_obj = obj;
                    break;
                }
                alpha *= 0.5;
            }

            // 2. Margin weight w_m >= 0 (eta decreases with margin)
            if has_m {
                let (mut gm, mut hm) = (0.0, 0.0);
                for i in 0..m {
                    let p = sigmoid(b0 - w_m * z_m[i] + w_d * z_d[i]);
                    gm += -(p - err[i]) * z_m[i];
                    hm += p * (1.0 - p) * z_m[i] * z_m[i];
                }
                let grad = gm / mf + lambda * w_m;
                let hess = hm / mf + lambda;
                let raw_target = (w_m - grad / hess).max(0.0);
                let delta = raw_target - w_m;
                let mut alpha = 1.0;
                while alpha >= 1e-6 {
                    let cand = (w_m + alpha * delta).max(0.0);
                    let obj = objective(b0, cand, w_d);
                    if obj <= cur_obj + 1e-15 {
                        w_m = cand;
                        cur_obj = obj;
                        break;
                    }
                    alpha *= 0.5;
                }
            }

            // 3. Distance weight w_d >= 0 (eta increases with distance)
            if has_d {
                let (mut gd, mut hd) = (0.0, 0.0);
                for i in 0..m {
                    let p = sigmoid(b0 - w_m * z_m[i] + w_d * z_d[i]);
                    gd += (p - err[i]) * z_d[i];
                    hd += p * (1.0 - p) * z_d[i] * z_d[i];
                }
                let grad = gd / mf + lambda * w_d;
                let hess = hd / mf + lambda;
                let raw_target = (w_d - grad / hess).max(0.0);
                let delta = raw_target - w_d;
                let mut alpha = 1.0;
                while alpha >= 1e-6 {
                    let cand = (w_d + alpha * delta).max(0.0);
                    let obj = objective(b0, w_m, cand);
                    if obj <= cur_obj + 1e-15 {
                        w_d = cand;
                        cur_obj = obj;
                        break;
                    }
                    alpha *= 0.5;
                }
            }

            let max_change = (b0 - prev_b0)
                .abs()
                .max((w_m - prev_wm).abs())
                .max((w_d - prev_wd).abs());
            if max_change < 1e-12 {
                break;
            }
        }
    }

    // If neither feature received positive weight (e.g. zero inner errors or
    // purely degenerate inner error labels), fall back deterministically to
    // equal positive standardized weights on whichever features vary on T_f.
    let mut fallback_equal_weights = false;
    if w_m <= 1e-12 && w_d <= 1e-12 && (has_m || has_d) {
        w_m = if has_m { 1.0 } else { 0.0 };
        w_d = if has_d { 1.0 } else { 0.0 };
        fallback_equal_weights = true;
    }

    JointModelParams {
        intercept: b0,
        weight_margin: w_m,
        weight_distance: w_d,
        mean_margin,
        sd_margin,
        mean_distance,
        sd_distance,
        l2_lambda: lambda,
        fallback_equal_weights,
    }
}

// ------------------------------------------------ accounting & JSON schema

/// Proportion `x / n` with exact two-sided 95% Clopper-Pearson confidence
/// interval (`crate::intervals::clopper_pearson`) and sparse-denominator flag.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RateCi {
    pub x: usize,
    pub n: usize,
    pub rate: Option<f64>,
    pub ci_lo: Option<f64>,
    pub ci_hi: Option<f64>,
    pub sparse_denominator: bool,
}

impl RateCi {
    pub fn compute(x: usize, n: usize) -> Self {
        let sparse_denominator = n < SPARSE_DENOMINATOR_MIN;
        if n == 0 {
            return Self {
                x,
                n,
                rate: None,
                ci_lo: None,
                ci_hi: None,
                sparse_denominator,
            };
        }
        let (lo, hi) = intervals::clopper_pearson(x as u64, n as u64, CI_ALPHA)
            .expect("x <= n and n > 0 for Clopper-Pearson interval");
        Self {
            x,
            n,
            rate: Some(x as f64 / n as f64),
            ci_lo: Some(lo),
            ci_hi: Some(hi),
            sparse_denominator,
        }
    }
}

/// Breakdown of why samples were abstained. Always sums to
/// `abstain_r + abstain_s`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct AbstainReasons {
    pub null_fit: usize,
    pub ood_mash_distance: usize,
    pub uncertain_score: usize,
    pub conformal_both: usize,
    pub conformal_empty: usize,
    pub random_thinning: usize,
}

impl AbstainReasons {
    pub fn total(&self) -> usize {
        self.null_fit
            + self.ood_mash_distance
            + self.uncertain_score
            + self.conformal_both
            + self.conformal_empty
            + self.random_thinning
    }

    pub fn add_assign(&mut self, other: &Self) {
        self.null_fit += other.null_fit;
        self.ood_mash_distance += other.ood_mash_distance;
        self.uncertain_score += other.uncertain_score;
        self.conformal_both += other.conformal_both;
        self.conformal_empty += other.conformal_empty;
        self.random_thinning += other.random_thinning;
    }
}

/// Per-100 accounting among all eligible resistant isolates.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Per100R {
    pub caught: Option<f64>,
    pub missed: Option<f64>,
    pub deferred: Option<f64>,
}

/// Per-100 accounting among all eligible susceptible isolates.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Per100S {
    pub cleared: Option<f64>,
    pub overcalled: Option<f64>,
    pub deferred: Option<f64>,
}

/// Complete, zero-ID selective calling accounting over a split's tested rows.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SelectiveAccounting {
    pub n: usize,
    pub n_r: usize,
    pub n_s: usize,
    pub called: usize,
    pub called_r: usize,
    pub called_s: usize,
    pub abstain_r: usize,
    pub abstain_s: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    #[serde(rename = "fn")]
    pub fn_: usize,
    pub abstain_reasons: AbstainReasons,
    pub coverage: Option<f64>,
    pub coverage_r: Option<f64>,
    pub coverage_s: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub set_true_label_coverage: Option<RateCi>,
    pub vme_called: RateCi,
    pub me_called: RateCi,
    pub npv: RateCi,
    pub for_s: RateCi,
    pub ppv: RateCi,
    pub balanced_accuracy_called: Option<f64>,
    pub vme_all: RateCi,
    pub me_all: RateCi,
    pub per_100_r: Per100R,
    pub per_100_s: Per100S,
    /// True when either called-class denominator (`called_r` or `called_s`) is
    /// below `SPARSE_DENOMINATOR_MIN`.
    pub sparse_denominator: bool,
    pub sparse_denominator_r: bool,
    pub sparse_denominator_s: bool,
}

/// Per-fold aggregate counts (zero genome IDs, zero per-genome predictions).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FoldSelectiveCounts {
    pub fold: usize,
    pub n: usize,
    pub n_r: usize,
    pub n_s: usize,
    pub called: usize,
    pub called_r: usize,
    pub called_s: usize,
    pub abstain_r: usize,
    pub abstain_s: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    #[serde(rename = "fn")]
    pub fn_: usize,
    pub abstain_reasons: AbstainReasons,
}

/// Raw accumulator for building `SelectiveAccounting` and `FoldSelectiveCounts`.
#[derive(Clone, Debug, Default)]
pub struct CallTally {
    pub n_r: usize,
    pub n_s: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    pub fn_: usize,
    pub abstain_r: usize,
    pub abstain_s: usize,
    pub abstain_reasons: AbstainReasons,
    pub conformal_covered: usize,
    pub conformal_total: usize,
}

impl CallTally {
    pub fn record_call(&mut self, truth_r: bool, pred_r: bool) {
        if truth_r {
            self.n_r += 1;
            if pred_r {
                self.tp += 1;
            } else {
                self.fn_ += 1;
            }
        } else {
            self.n_s += 1;
            if pred_r {
                self.fp += 1;
            } else {
                self.tn += 1;
            }
        }
    }

    pub fn record_abstain(&mut self, truth_r: bool, reason: AbstainReason) {
        if truth_r {
            self.n_r += 1;
            self.abstain_r += 1;
        } else {
            self.n_s += 1;
            self.abstain_s += 1;
        }
        match reason {
            AbstainReason::NullFit => self.abstain_reasons.null_fit += 1,
            AbstainReason::OodMashDistance => self.abstain_reasons.ood_mash_distance += 1,
            AbstainReason::UncertainScore => self.abstain_reasons.uncertain_score += 1,
            AbstainReason::ConformalBoth => self.abstain_reasons.conformal_both += 1,
            AbstainReason::ConformalEmpty => self.abstain_reasons.conformal_empty += 1,
            AbstainReason::RandomThinning => self.abstain_reasons.random_thinning += 1,
        }
    }

    pub fn record_conformal(&mut self, truth_r: bool, has_r: bool, has_s: bool) {
        self.conformal_total += 1;
        let covered = if truth_r { has_r } else { has_s };
        if covered {
            self.conformal_covered += 1;
        }
        match (has_r, has_s) {
            (true, false) => self.record_call(truth_r, true),
            (false, true) => self.record_call(truth_r, false),
            (true, true) => self.record_abstain(truth_r, AbstainReason::ConformalBoth),
            (false, false) => self.record_abstain(truth_r, AbstainReason::ConformalEmpty),
        }
    }

    /// Area 4B-v2 non-empty conformal tally helper: promotes `(false, false)` (`{}`)
    /// to conservative abstention `(true, true)` (`{R, S}`) so `conformal_empty` is
    /// always zero while preserving singletons verbatim.
    pub fn record_conformal_nonempty(&mut self, truth_r: bool, has_r: bool, has_s: bool) {
        let (nr, ns) = apply_nonempty_conformal_guard(has_r, has_s);
        self.record_conformal(truth_r, nr, ns);
    }

    pub fn add_assign(&mut self, other: &Self) {
        self.n_r += other.n_r;
        self.n_s += other.n_s;
        self.tp += other.tp;
        self.fp += other.fp;
        self.tn += other.tn;
        self.fn_ += other.fn_;
        self.abstain_r += other.abstain_r;
        self.abstain_s += other.abstain_s;
        self.abstain_reasons.add_assign(&other.abstain_reasons);
        self.conformal_covered += other.conformal_covered;
        self.conformal_total += other.conformal_total;
    }

    pub fn fold_counts(&self, fold: usize) -> FoldSelectiveCounts {
        let called_r = self.tp + self.fn_;
        let called_s = self.tn + self.fp;
        FoldSelectiveCounts {
            fold,
            n: self.n_r + self.n_s,
            n_r: self.n_r,
            n_s: self.n_s,
            called: called_r + called_s,
            called_r,
            called_s,
            abstain_r: self.abstain_r,
            abstain_s: self.abstain_s,
            tp: self.tp,
            fp: self.fp,
            tn: self.tn,
            fn_: self.fn_,
            abstain_reasons: self.abstain_reasons,
        }
    }

    pub fn finish(&self, include_conformal: bool) -> SelectiveAccounting {
        let n = self.n_r + self.n_s;
        let called_r = self.tp + self.fn_;
        let called_s = self.tn + self.fp;
        let called = called_r + called_s;
        debug_assert_eq!(called_r + self.abstain_r, self.n_r);
        debug_assert_eq!(called_s + self.abstain_s, self.n_s);
        debug_assert_eq!(
            self.abstain_reasons.total(),
            self.abstain_r + self.abstain_s
        );

        let ratio = |num: usize, den: usize| (den > 0).then(|| num as f64 / den as f64);
        let pct = |num: usize, den: usize| (den > 0).then(|| 100.0 * num as f64 / den as f64);

        let balanced_accuracy_called = (called_r > 0 && called_s > 0)
            .then(|| 0.5 * (self.tp as f64 / called_r as f64 + self.tn as f64 / called_s as f64));
        let set_true_label_coverage = include_conformal
            .then(|| RateCi::compute(self.conformal_covered, self.conformal_total));

        let called_pred_s = self.tn + self.fn_;
        let called_pred_r = self.tp + self.fp;
        let sparse_r = called_r < SPARSE_DENOMINATOR_MIN;
        let sparse_s = called_s < SPARSE_DENOMINATOR_MIN;

        SelectiveAccounting {
            n,
            n_r: self.n_r,
            n_s: self.n_s,
            called,
            called_r,
            called_s,
            abstain_r: self.abstain_r,
            abstain_s: self.abstain_s,
            tp: self.tp,
            fp: self.fp,
            tn: self.tn,
            fn_: self.fn_,
            abstain_reasons: self.abstain_reasons,
            coverage: ratio(called, n),
            coverage_r: ratio(called_r, self.n_r),
            coverage_s: ratio(called_s, self.n_s),
            set_true_label_coverage,
            vme_called: RateCi::compute(self.fn_, called_r),
            me_called: RateCi::compute(self.fp, called_s),
            npv: RateCi::compute(self.tn, called_pred_s),
            for_s: RateCi::compute(self.fn_, called_pred_s),
            ppv: RateCi::compute(self.tp, called_pred_r),
            balanced_accuracy_called,
            vme_all: RateCi::compute(self.fn_, self.n_r),
            me_all: RateCi::compute(self.fp, self.n_s),
            per_100_r: Per100R {
                caught: pct(self.tp, self.n_r),
                missed: pct(self.fn_, self.n_r),
                deferred: pct(self.abstain_r, self.n_r),
            },
            per_100_s: Per100S {
                cleared: pct(self.tn, self.n_s),
                overcalled: pct(self.fp, self.n_s),
                deferred: pct(self.abstain_s, self.n_s),
            },
            sparse_denominator: sparse_r || sparse_s,
            sparse_denominator_r: sparse_r,
            sparse_denominator_s: sparse_s,
        }
    }
}

/// Reason a single sample was deferred/abstained.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AbstainReason {
    NullFit,
    OodMashDistance,
    UncertainScore,
    ConformalBoth,
    ConformalEmpty,
    RandomThinning,
}

/// Thresholds calibrated strictly on outer training fold `T_f` for one target
/// coverage rung.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CoverageThresholds {
    pub target_coverage: f64,
    pub tau_blind: f64,
    pub t_lo: f64,
    pub t_hi: f64,
    pub tau_margin: f64,
    pub tau_distance: Option<f64>,
    pub tau_joint: Option<f64>,
}

/// Class-conditional Mondrian conformal thresholds calibrated strictly on
/// `s_inner[T_f]` at one significance level `alpha`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConformalThresholds {
    pub alpha: f64,
    pub q_r: Option<f64>,
    pub q_s: Option<f64>,
    pub t_lo: Option<f64>,
    pub t_hi: Option<f64>,
}

/// Calibration artifacts fit strictly inside outer training fold `T_f` for one
/// learner. Mutating outer test labels or outer test distances must leave every
/// field bit-for-bit identical.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FoldCalibration {
    pub fold: usize,
    pub train_n: usize,
    pub train_r: usize,
    pub train_s: usize,
    pub inner_folds_run: usize,
    pub inner_grouping: String,
    pub inner_null_fits: usize,
    pub inner_unavailable_reason: Option<String>,
    pub thresholds: Vec<CoverageThresholds>,
    pub conformal: Vec<ConformalThresholds>,
    pub joint_model: Option<JointModelParams>,
}

/// Evaluation of one policy at one target coverage rung.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CoveragePoint {
    pub target_coverage: f64,
    #[serde(flatten)]
    pub accounting: SelectiveAccounting,
    pub folds: Vec<FoldSelectiveCounts>,
}

/// Evaluation of class-conditional Mondrian conformal sets at one error level.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConformalOperatingPoint {
    pub alpha: f64,
    #[serde(flatten)]
    pub accounting: SelectiveAccounting,
    pub folds: Vec<FoldSelectiveCounts>,
}

/// Dual-layer evaluation of one selective calling policy for one learner.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PolicySelective {
    pub policy: String,
    pub available: bool,
    pub unavailable_reason: Option<String>,
    /// Out-of-sample evaluation on `E_f` applying thresholds fit strictly on `T_f`.
    pub calibrated_operating_point: Vec<CoveragePoint>,
    /// Exact label-blind matched-coverage evaluation retaining `floor(c * n_f)`
    /// rows on every outer fold `f`.
    pub matched_coverage: Vec<CoveragePoint>,
}

/// Complete selective calling evaluation for one learner on one split.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LearnerSelective {
    pub learner: String,
    pub outer_null_folds: usize,
    pub calibrations: Vec<FoldCalibration>,
    pub policies: Vec<PolicySelective>,
    pub mondrian_conformal_available: bool,
    pub mondrian_conformal_unavailable_reason: Option<String>,
    pub mondrian_conformal: Vec<ConformalOperatingPoint>,
    /// Opt-in Wave 8D Platt + Bayes prior-odds + asymmetric cost + fixed-temperature
    /// LSWC summary (absent from JSON when default unflagged `--exp-selective` runs).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub clinical_calibration: Option<ClinicalCalibrationSummary>,
}

/// Top-level `grm-selective-v1` output file (zero genome IDs, zero per-genome predictions).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SelectiveResult {
    pub format: String,
    pub evaluation_revision: u32,
    pub dataset: String,
    pub species_slug: String,
    pub antibiotic: String,
    pub scheme: String,
    pub seed: u64,
    pub folds: usize,
    pub inner_folds: usize,
    pub min_support: u32,
    pub samples: usize,
    pub tested: usize,
    pub tested_resistant: usize,
    pub tested_susceptible: usize,
    pub fold_file_sha256: Option<String>,
    pub companion_report_sha256: Option<String>,
    pub sketch_inputs_sha256: Option<String>,
    pub run_settings: SelectiveRunSettings,
    pub unavailable_reason: Option<String>,
    pub constants: SelectiveConstants,
    pub distances: DistanceStatus,
    pub learners: Vec<LearnerSelective>,
}

// ------------------------------------------------ core fold calibration & eval

fn is_null_outer_fold(learner: &str, result: &LearnerResult, fold: usize) -> bool {
    matches!(learner, "gbt" | "lasso")
        && result.fold_complexity.get(fold).is_some_and(|&c| c == 0.0)
}

/// Calibrates every threshold and the joint margin+distance error-risk model
/// strictly on outer training fold `T_f`, reading ZERO data from outer test
/// fold `E_f`.
#[allow(clippy::too_many_arguments)]
fn calibrate_fold(
    fold: usize,
    scheme: &str,
    seed: u64,
    y: &Bits,
    train: &Bits,
    inner_folds_run: usize,
    inner_grouping: &str,
    inner_scores: Option<&[f64]>,
    inner_null_fits: usize,
    inner_error: Option<String>,
    d_inner: Option<&[f64]>,
) -> FoldCalibration {
    let train_idx: Vec<usize> = train.iter_ones().collect();
    let train_n = train_idx.len();
    let train_r = train_idx.iter().filter(|&&i| y.contains(i)).count();
    let train_s = train_n - train_r;

    let blind_vals: Vec<f64> = train_idx
        .iter()
        .map(|&i| blind_confidence(seed, scheme, fold, i))
        .collect();

    let dist_vals: Option<Vec<f64>> = d_inner.map(|d| train_idx.iter().map(|&i| d[i]).collect());

    let margins: Option<Vec<f64>> =
        inner_scores.map(|scores| train_idx.iter().map(|&i| (scores[i] - 0.5).abs()).collect());

    // Joint margin + distance monotone risk model fit strictly on T_f.
    let joint_model = match (inner_scores, &margins, &dist_vals) {
        (Some(scores), Some(m_vals), Some(d_vals)) => {
            let errors: Vec<bool> = train_idx
                .iter()
                .map(|&i| (scores[i] >= 0.5) != y.contains(i))
                .collect();
            Some(fit_joint_risk_model(
                &errors,
                m_vals,
                d_vals,
                JOINT_L2_LAMBDA,
            ))
        }
        _ => None,
    };

    let joint_confs: Option<Vec<f64>> = match (&joint_model, &margins, &dist_vals) {
        (Some(jm), Some(m_vals), Some(d_vals)) => Some(
            m_vals
                .iter()
                .zip(d_vals)
                .map(|(&m, &d)| jm.confidence(m, d))
                .collect(),
        ),
        _ => None,
    };

    let thresholds: Vec<CoverageThresholds> = COVERAGE_LADDER
        .iter()
        .map(|&c| {
            let tau_blind = if c >= 1.0 {
                0.0
            } else {
                let t = calibrate_confidence_threshold(&blind_vals, c);
                if t.is_finite() { t } else { 1.0 }
            };

            let tau_margin = match &margins {
                Some(m_vals) => {
                    if c >= 1.0 {
                        0.0
                    } else {
                        let t = calibrate_confidence_threshold(m_vals, c);
                        if t.is_finite() {
                            t.clamp(0.0, 0.5)
                        } else {
                            0.5
                        }
                    }
                }
                None => 0.0,
            };
            let t_lo = (0.5 - tau_margin).max(0.0);
            let t_hi = (0.5 + tau_margin).min(1.0);

            let tau_distance = dist_vals
                .as_ref()
                .map(|d_vals| calibrate_distance_threshold(d_vals, c));

            let tau_joint = match (&joint_confs, &dist_vals) {
                (Some(j_vals), Some(d_vals)) => Some(calibrate_joint_threshold(j_vals, d_vals, c)),
                _ => None,
            };

            CoverageThresholds {
                target_coverage: c,
                tau_blind,
                t_lo,
                t_hi,
                tau_margin,
                tau_distance,
                tau_joint,
            }
        })
        .collect();

    // Class-conditional Mondrian conformal calibration strictly on s_inner[T_f].
    let conformal = if let Some(scores) = inner_scores {
        let mut nc_r: Vec<f64> = train_idx
            .iter()
            .filter(|&&i| y.contains(i))
            .map(|&i| 1.0 - scores[i])
            .collect();
        let mut nc_s: Vec<f64> = train_idx
            .iter()
            .filter(|&&i| !y.contains(i))
            .map(|&i| scores[i])
            .collect();
        nc_r.sort_by(f64::total_cmp);
        nc_s.sort_by(f64::total_cmp);
        CONFORMAL_ALPHAS
            .iter()
            .map(|&alpha| {
                let q_r = conformal_quantile(&nc_r, alpha);
                let q_s = conformal_quantile(&nc_s, alpha);
                ConformalThresholds {
                    alpha,
                    q_r,
                    q_s,
                    t_lo: q_r.map(|q| 1.0 - q),
                    t_hi: q_s,
                }
            })
            .collect()
    } else {
        vec![]
    };

    FoldCalibration {
        fold,
        train_n,
        train_r,
        train_s,
        inner_folds_run,
        inner_grouping: inner_grouping.to_string(),
        inner_null_fits,
        inner_unavailable_reason: inner_error,
        thresholds,
        conformal,
        joint_model,
    }
}

/// One learner's out-of-inner-fold scores across the `k` inner folds of one
/// outer training set `T_f`. Samples outside `T_f` hold `f64::NAN`.
#[derive(Clone, Debug)]
pub struct InnerLearnerOof {
    /// Release learner name (`scm`, `cart`, `rf`, `gbt`, or `lasso`).
    pub learner: &'static str,
    /// Out-of-inner-fold score per dataset sample (`0..x.cols`), `f64::NAN`
    /// outside `T_f`. A null inner fit records that inner fold's training
    /// prevalence and marks `is_null[i] = true`.
    pub scores: Vec<f64>,
    /// Whether sample `i`'s inner score came from a null inner fit.
    pub is_null: Vec<bool>,
    /// How many inner folds had a null fit before completion (or error).
    pub null_fits: usize,
    /// Error message when an inner fit failed; `None` when all `k` succeeded.
    pub error: Option<String>,
}

/// Out-of-inner-fold predictions collected strictly inside one outer training
/// fold `T_f` without reading any sample outside `T_f`.
#[derive(Clone, Debug)]
pub struct InnerOof {
    /// Inner fold assignment in `0..k` for `i in T_f`, `usize::MAX` outside.
    pub inner_fold: Vec<usize>,
    /// Why the inner partition or candidate/tuning checks failed; `None` when
    /// all learners were run.
    pub reason: Option<String>,
    /// Per learner in `LEARNERS` order (empty when `reason.is_some()`).
    pub learners: Vec<InnerLearnerOof>,
}

/// Draws `k` group-separated inner folds strictly inside outer training set
/// `train` (reusing `inner_pick::inner_partition` when grouped, or stratified
/// `training_folds` when `partition_groups` is `None`).
pub fn inner_partition_with(
    y: &Bits,
    train: &Bits,
    partition_groups: Option<&[u32]>,
    k: usize,
    seed: u64,
    f: usize,
) -> Vec<usize> {
    match partition_groups {
        Some(groups) => inner_partition(y, train, groups, k, seed, f),
        None => training_folds(y, train, None, k, crate::ablate::plan::fold_seed(seed, f)),
    }
}

/// Runs `k` group-separated inner folds strictly inside outer training set
/// `train` (partitioned on `partition_groups`, tuned on `tuning`) and returns
/// raw out-of-inner-fold scores and null-fit flags for every `i in train` and
/// every learner in `LEARNERS`. Reads no sample outside `train`.
#[allow(clippy::too_many_arguments)]
pub fn collect_inner_oof(
    dataset: &str,
    scheme: &str,
    x: &BitMatrix,
    y: &Bits,
    partition_groups: Option<&[u32]>,
    tuning: Option<&[u32]>,
    train: &Bits,
    f: usize,
    k: usize,
    min_support: u32,
    cfg: &EvalConfig,
) -> InnerOof {
    let n = x.cols;
    let inner_fold = inner_partition_with(y, train, partition_groups, k, cfg.seed, f);
    if let Err(e) = validate_folds(y, train, &inner_fold, k) {
        return InnerOof {
            inner_fold,
            reason: Some(format!("the inner folds: {e:#}")),
            learners: vec![],
        };
    }
    let mut parts = Vec::with_capacity(k);
    for j in 0..k {
        let fit = Bits::from_indices(n, train.iter_ones().filter(|&i| inner_fold[i] != j));
        let score = Bits::from_indices(n, train.iter_ones().filter(|&i| inner_fold[i] == j));
        parts.push((fit, score));
    }
    for (j, (fit, _)) in parts.iter().enumerate() {
        if !any_training_candidate(x, fit, min_support) {
            return InnerOof {
                inner_fold,
                reason: Some(format!("inner fit {j} has no candidate feature")),
                learners: vec![],
            };
        }
        if let Err(e) = check_tuning_seeded(scheme, fit, y, tuning, cfg, inner_seed(cfg.seed, f, j))
        {
            return InnerOof {
                inner_fold,
                reason: Some(format!("inner fit {j}: {e:#}")),
                learners: vec![],
            };
        }
    }
    let fitted: Vec<_> = parts
        .iter()
        .enumerate()
        .map(|(j, (fit, _))| (j, training_candidates(x, fit, min_support).0))
        .collect();
    let mut learners = Vec::with_capacity(LEARNERS.len());
    for &learner in LEARNERS.iter() {
        let mut row = InnerLearnerOof {
            learner,
            scores: vec![f64::NAN; n],
            is_null: vec![false; n],
            null_fits: 0,
            error: None,
        };
        for ((j, cx), (fit, score)) in fitted.iter().zip(&parts) {
            let seed = inner_seed(cfg.seed, f, *j);
            let context = LassoContext {
                dataset,
                scheme,
                outer_fold: Some(f),
            };
            match fit_seeded(learner, cx, y, fit, tuning, cfg, seed, seed, context) {
                Ok((scored, _model)) => match &scored.scores {
                    Some(all) => {
                        for i in score.iter_ones() {
                            row.scores[i] = all[i];
                        }
                    }
                    None => {
                        row.null_fits += 1;
                        let prev = train_prevalence(y, fit);
                        for i in score.iter_ones() {
                            row.scores[i] = prev;
                            row.is_null[i] = true;
                        }
                    }
                },
                Err(e) => {
                    row.error = Some(format!("inner fit {j}: {e:#}"));
                    row.scores.fill(f64::NAN);
                    row.is_null.fill(false);
                    break;
                }
            }
        }
        learners.push(row);
    }
    InnerOof {
        inner_fold,
        reason: None,
        learners,
    }
}

fn is_study_scheme(scheme: &str) -> bool {
    scheme == "study-whole" || scheme.starts_with("study-")
}

/// Builds outer study-fold group IDs from `(trains, tested, test_fold)` for
/// `study-whole` / `study-*` splits so inner OOF folds and
/// `inner_nearest_distances` keep whole outer study folds together instead of
/// splitting studies randomly across inner folds. Reads no labels, features,
/// or distances of `E_f`.
fn outer_study_groups(
    n: usize,
    trains: &[Bits],
    tested: &[usize],
    test_fold: &[usize],
) -> Vec<u32> {
    let mut g = vec![u32::MAX; n];
    for (&u, &f) in tested.iter().zip(test_fold) {
        g[u] = f as u32;
    }
    let train_group = trains.len() as u32;
    for train in trains {
        for i in train.iter_ones() {
            if g[i] == u32::MAX {
                g[i] = train_group;
            }
        }
    }
    g
}

#[allow(clippy::too_many_arguments)]
fn select_inner_partition<'a>(
    scheme: &str,
    y: &Bits,
    train: &Bits,
    groups: &'a [u32],
    tuning: Option<&'a [u32]>,
    study_groups: Option<&'a [u32]>,
    f: usize,
    cfg: &EvalConfig,
) -> (Option<&'a [u32]>, usize, &'static str) {
    if let Some(sg) = study_groups {
        for k in (2..=cfg.inner_folds).rev() {
            let fold = inner_partition_with(y, train, Some(sg), k, cfg.seed, f);
            if validate_folds(y, train, &fold, k).is_ok() {
                return (Some(sg), k, "study");
            }
        }
        return (Some(groups), cfg.inner_folds, "lineage");
    }
    if scheme == "lineage" {
        (Some(groups), cfg.inner_folds, "lineage")
    } else if tuning.is_some() {
        (tuning, cfg.inner_folds, "duplicate_group")
    } else {
        (None, cfg.inner_folds, "random")
    }
}

/// Evaluates all four policies + Mondrian conformal calibration on one split,
/// given precomputed outer splits, outer learner results, and optional cohort
/// Mash distance matrix.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_split(
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    scheme: &str,
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    duplicates: &[Vec<usize>],
    trains: &[Bits],
    tested: &[usize],
    test_fold: &[usize],
    learners: &[LearnerResult],
    unavailable_reason: Option<String>,
    fold_file_sha256: Option<String>,
    min_support: u32,
    cfg: &EvalConfig,
    distances: &LoadedDistances,
) -> Result<SelectiveResult> {
    let n = x.cols;
    let mut base = SelectiveResult {
        format: FORMAT.to_string(),
        evaluation_revision: crate::analysis::EVALUATION_REVISION,
        dataset: dataset.to_string(),
        species_slug: species_slug.to_string(),
        antibiotic: antibiotic.to_string(),
        scheme: scheme.to_string(),
        seed: cfg.seed,
        folds: trains.len(),
        inner_folds: cfg.inner_folds,
        min_support,
        samples: n,
        tested: if unavailable_reason.is_some() {
            0
        } else {
            tested.len()
        },
        tested_resistant: if unavailable_reason.is_some() {
            0
        } else {
            tested.iter().filter(|&&i| y.contains(i)).count()
        },
        tested_susceptible: if unavailable_reason.is_some() {
            0
        } else {
            tested.iter().filter(|&&i| !y.contains(i)).count()
        },
        fold_file_sha256,
        companion_report_sha256: None,
        sketch_inputs_sha256: distances.sketch_inputs_sha256.clone(),
        run_settings: SelectiveRunSettings::from_eval(cfg, min_support),
        unavailable_reason,
        constants: SelectiveConstants::frozen(),
        distances: distances.status.clone(),
        learners: vec![],
    };

    if base.unavailable_reason.is_some() {
        return Ok(base);
    }

    ensure!(
        tested.len() == test_fold.len(),
        "selective evaluation requires one outer fold per tested sample"
    );
    ensure!(
        learners.len() >= LEARNERS.len()
            && LEARNERS.iter().zip(learners).all(|(l, r)| r.learner == *l),
        "split learners are not the five release learners in pipeline order"
    );

    let tuning = tuning_groups(scheme, groups, duplicates);
    let study_groups =
        is_study_scheme(scheme).then(|| outer_study_groups(n, trains, tested, test_fold));
    let n_folds = trains.len();

    // Per outer fold: collect test positions, validate disjointness from train,
    // collect inner OOF scores strictly inside T_f, and compute fold-safe Mash
    // distances d_inner (inside T_f only) and d_outer (E_f vs T_f only).
    let mut fold_test_pos: Vec<Vec<usize>> = Vec::with_capacity(n_folds);
    let mut fold_oofs: Vec<InnerOof> = Vec::with_capacity(n_folds);
    let mut fold_inner_meta: Vec<(usize, &'static str)> = Vec::with_capacity(n_folds);
    let mut fold_d_inner: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_folds);
    let mut fold_d_outer: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_folds);
    let mut dist_fold_error: Option<String> = None;

    for (f, train) in trains.iter().enumerate() {
        let positions: Vec<usize> = (0..tested.len()).filter(|&p| test_fold[p] == f).collect();
        let test = Bits::from_indices(n, positions.iter().map(|&p| tested[p]));
        ensure!(
            test.and(train).count() == 0,
            "outer fold {f} trains on a sample it tests"
        );
        let (part_groups, k_inner, inner_grouping) = select_inner_partition(
            scheme,
            y,
            train,
            groups,
            tuning.as_deref(),
            study_groups.as_deref(),
            f,
            cfg,
        );
        fold_inner_meta.push((k_inner, inner_grouping));
        let oof = collect_inner_oof(
            dataset,
            scheme,
            x,
            y,
            part_groups,
            tuning.as_deref(),
            train,
            f,
            k_inner,
            min_support,
            cfg,
        );
        if let Some(dm) = distances.matrix.as_ref() {
            if oof.reason.is_none() {
                match (
                    inner_nearest_distances(dm, train, &oof.inner_fold),
                    outer_nearest_distances(dm, train, &test),
                ) {
                    (Ok(di), Ok(do_)) => {
                        fold_d_inner.push(Some(di));
                        fold_d_outer.push(Some(do_));
                    }
                    (Err(e), _) | (_, Err(e)) => {
                        dist_fold_error.get_or_insert_with(|| format!("fold {f}: {e:#}"));
                        fold_d_inner.push(None);
                        fold_d_outer.push(None);
                    }
                }
            } else {
                // Even if inner fits failed on candidates/tuning, compute d_inner
                // if inner_fold itself is valid for distance-only mash_distance.
                let valid_inner = train.iter_ones().all(|i| oof.inner_fold[i] < k_inner)
                    && (0..k_inner)
                        .filter(|&j| train.iter_ones().any(|i| oof.inner_fold[i] == j))
                        .count()
                        >= 2;
                if valid_inner {
                    match (
                        inner_nearest_distances(dm, train, &oof.inner_fold),
                        outer_nearest_distances(dm, train, &test),
                    ) {
                        (Ok(di), Ok(do_)) => {
                            fold_d_inner.push(Some(di));
                            fold_d_outer.push(Some(do_));
                        }
                        (Err(e), _) | (_, Err(e)) => {
                            dist_fold_error.get_or_insert_with(|| format!("fold {f}: {e:#}"));
                            fold_d_inner.push(None);
                            fold_d_outer.push(None);
                        }
                    }
                } else {
                    dist_fold_error.get_or_insert_with(|| {
                        oof.reason
                            .clone()
                            .unwrap_or_else(|| format!("fold {f}: inner partition invalid"))
                    });
                    fold_d_inner.push(None);
                    fold_d_outer.push(None);
                }
            }
        } else {
            fold_d_inner.push(None);
            fold_d_outer.push(None);
        }
        fold_test_pos.push(positions);
        fold_oofs.push(oof);
    }

    let mut learner_results = Vec::with_capacity(LEARNERS.len());
    for (li, &learner_name) in LEARNERS.iter().enumerate() {
        let outer_res = &learners[li];
        let mut outer_null_folds = 0usize;
        let mut calibrations = Vec::with_capacity(n_folds);
        let mut inner_score_unavailable: Option<String> = None;

        for f in 0..n_folds {
            if is_null_outer_fold(learner_name, outer_res, f) {
                outer_null_folds += 1;
            }
            let oof = &fold_oofs[f];
            let (scores_opt, null_fits, err_opt) = if let Some(ref reason) = oof.reason {
                (None, 0, Some(reason.clone()))
            } else {
                let row = &oof.learners[li];
                if let Some(ref e) = row.error {
                    (None, row.null_fits, Some(e.clone()))
                } else {
                    (Some(row.scores.as_slice()), row.null_fits, None)
                }
            };
            if let Some(ref e) = err_opt {
                inner_score_unavailable.get_or_insert_with(|| format!("fold {f}: {e}"));
            }
            let (inner_folds_run, inner_grouping) = fold_inner_meta[f];
            calibrations.push(calibrate_fold(
                f,
                scheme,
                cfg.seed,
                y,
                &trains[f],
                inner_folds_run,
                inner_grouping,
                scores_opt,
                null_fits,
                err_opt,
                fold_d_inner[f].as_deref(),
            ));
        }

        let distance_unavailable: Option<String> = if !distances.status.available {
            distances.status.unavailable_reason.clone()
        } else {
            dist_fold_error.clone()
        };

        let mut policies = Vec::with_capacity(POLICIES.len());
        for &policy in &POLICIES {
            let unavail_reason = match policy {
                "outcome_blind" => None,
                "score_margin" => inner_score_unavailable.clone(),
                "mash_distance" => distance_unavailable.clone(),
                "margin_plus_distance" => inner_score_unavailable
                    .clone()
                    .or_else(|| distance_unavailable.clone()),
                _ => unreachable!(),
            };
            if let Some(reason) = unavail_reason {
                policies.push(PolicySelective {
                    policy: policy.to_string(),
                    available: false,
                    unavailable_reason: Some(reason),
                    calibrated_operating_point: vec![],
                    matched_coverage: vec![],
                });
                continue;
            }

            let mut cal_points = Vec::with_capacity(COVERAGE_LADDER.len());
            let mut matched_points = Vec::with_capacity(COVERAGE_LADDER.len());

            for (ci, &target_c) in COVERAGE_LADDER.iter().enumerate() {
                let mut cal_total = CallTally::default();
                let mut cal_folds = Vec::with_capacity(n_folds);
                let mut match_total = CallTally::default();
                let mut match_folds = Vec::with_capacity(n_folds);

                for f in 0..n_folds {
                    let positions = &fold_test_pos[f];
                    let outer_null = is_null_outer_fold(learner_name, outer_res, f);
                    let cal = &calibrations[f];
                    let thr = &cal.thresholds[ci];

                    let mut cal_fold = CallTally::default();
                    let mut match_fold = CallTally::default();

                    // Compute label-blind outer confidence per test sample in E_f.
                    let mut candidates: Vec<(usize, f64)> = Vec::with_capacity(positions.len());
                    for &p in positions {
                        let u = tested[p];
                        let s = outer_res.scores[p];
                        let conf = match policy {
                            "outcome_blind" => blind_confidence(cfg.seed, scheme, f, u),
                            "score_margin" => (s - 0.5).abs(),
                            "mash_distance" => {
                                let d = fold_d_outer[f].as_ref().unwrap()[u];
                                -d
                            }
                            "margin_plus_distance" => {
                                let d = fold_d_outer[f].as_ref().unwrap()[u];
                                let jm = cal.joint_model.as_ref().unwrap();
                                jm.confidence((s - 0.5).abs(), d)
                            }
                            _ => unreachable!(),
                        };
                        candidates.push((u, conf));
                    }

                    // Layer 1: calibrated_operating_point (thresholds strictly from T_f).
                    for (local_i, &p) in positions.iter().enumerate() {
                        let u = tested[p];
                        let truth_r = y.contains(u);
                        let s = outer_res.scores[p];
                        let pred_r = s >= 0.5;
                        let (_, conf) = candidates[local_i];

                        match policy {
                            "outcome_blind" => {
                                if target_c >= 1.0 || conf >= thr.tau_blind {
                                    cal_fold.record_call(truth_r, pred_r);
                                } else {
                                    cal_fold.record_abstain(truth_r, AbstainReason::RandomThinning);
                                }
                            }
                            "score_margin" => {
                                if outer_null {
                                    cal_fold.record_abstain(truth_r, AbstainReason::NullFit);
                                } else if target_c >= 1.0 || (s - 0.5).abs() >= thr.tau_margin {
                                    cal_fold.record_call(truth_r, pred_r);
                                } else {
                                    cal_fold.record_abstain(truth_r, AbstainReason::UncertainScore);
                                }
                            }
                            "mash_distance" => {
                                let d = fold_d_outer[f].as_ref().unwrap()[u];
                                let tau_d = thr.tau_distance.unwrap();
                                if d < MASH_DISTANCE_CAP && (target_c >= 1.0 || d <= tau_d) {
                                    cal_fold.record_call(truth_r, pred_r);
                                } else {
                                    cal_fold
                                        .record_abstain(truth_r, AbstainReason::OodMashDistance);
                                }
                            }
                            "margin_plus_distance" => {
                                if outer_null {
                                    cal_fold.record_abstain(truth_r, AbstainReason::NullFit);
                                } else {
                                    let d = fold_d_outer[f].as_ref().unwrap()[u];
                                    let tau_j = thr.tau_joint.unwrap();
                                    if d < MASH_DISTANCE_CAP && (target_c >= 1.0 || conf >= tau_j) {
                                        cal_fold.record_call(truth_r, pred_r);
                                    } else {
                                        let reason = if d >= MASH_DISTANCE_CAP {
                                            AbstainReason::OodMashDistance
                                        } else {
                                            classify_joint_abstain(
                                                (s - 0.5).abs(),
                                                d,
                                                thr.tau_margin,
                                                thr.tau_distance.unwrap(),
                                                cal.joint_model.as_ref().unwrap(),
                                            )
                                        };
                                        cal_fold.record_abstain(truth_r, reason);
                                    }
                                }
                            }
                            _ => unreachable!(),
                        }
                    }

                    // Layer 2: matched_coverage (exact floor(c * n_f) per outer fold).
                    let kept = select_matched_coverage(&candidates, target_c, cfg.seed, scheme, f);
                    for (local_i, &p) in positions.iter().enumerate() {
                        let u = tested[p];
                        let truth_r = y.contains(u);
                        let s = outer_res.scores[p];
                        let pred_r = s >= 0.5;
                        if kept[local_i] {
                            match_fold.record_call(truth_r, pred_r);
                        } else {
                            let reason = match policy {
                                "outcome_blind" => AbstainReason::RandomThinning,
                                "score_margin" => {
                                    if outer_null {
                                        AbstainReason::NullFit
                                    } else {
                                        AbstainReason::UncertainScore
                                    }
                                }
                                "mash_distance" => AbstainReason::OodMashDistance,
                                "margin_plus_distance" => {
                                    if outer_null {
                                        AbstainReason::NullFit
                                    } else {
                                        classify_joint_abstain(
                                            (s - 0.5).abs(),
                                            fold_d_outer[f].as_ref().unwrap()[u],
                                            thr.tau_margin,
                                            thr.tau_distance.unwrap(),
                                            cal.joint_model.as_ref().unwrap(),
                                        )
                                    }
                                }
                                _ => unreachable!(),
                            };
                            match_fold.record_abstain(truth_r, reason);
                        }
                    }

                    cal_total.add_assign(&cal_fold);
                    cal_folds.push(cal_fold.fold_counts(f));
                    match_total.add_assign(&match_fold);
                    match_folds.push(match_fold.fold_counts(f));
                }

                cal_points.push(CoveragePoint {
                    target_coverage: target_c,
                    accounting: cal_total.finish(false),
                    folds: cal_folds,
                });
                matched_points.push(CoveragePoint {
                    target_coverage: target_c,
                    accounting: match_total.finish(false),
                    folds: match_folds,
                });
            }

            policies.push(PolicySelective {
                policy: policy.to_string(),
                available: true,
                unavailable_reason: None,
                calibrated_operating_point: cal_points,
                matched_coverage: matched_points,
            });
        }

        // Class-conditional Mondrian conformal sets calibrated strictly on s_inner[T_f].
        let (mc_avail, mc_unavail, mc_points) = if let Some(reason) = inner_score_unavailable {
            (false, Some(reason), vec![])
        } else {
            let mut pts = Vec::with_capacity(CONFORMAL_ALPHAS.len());
            for (ai, &alpha) in CONFORMAL_ALPHAS.iter().enumerate() {
                let mut total = CallTally::default();
                let mut folds_out = Vec::with_capacity(n_folds);
                for f in 0..n_folds {
                    let positions = &fold_test_pos[f];
                    let outer_null = is_null_outer_fold(learner_name, outer_res, f);
                    let ct = &calibrations[f].conformal[ai];
                    let mut fold_tally = CallTally::default();
                    for &p in positions {
                        let u = tested[p];
                        let truth_r = y.contains(u);
                        if outer_null {
                            fold_tally.record_abstain(truth_r, AbstainReason::NullFit);
                        } else {
                            let s = outer_res.scores[p];
                            let raw_r = ct.q_r.is_none_or(|q| (1.0 - s) <= q);
                            let raw_s = ct.q_s.is_none_or(|q| s <= q);
                            let (has_r, has_s) = if conformal_v2_nonempty_enabled() {
                                apply_nonempty_conformal_guard(raw_r, raw_s)
                            } else {
                                (raw_r, raw_s)
                            };
                            fold_tally.record_conformal(truth_r, has_r, has_s);
                        }
                    }
                    total.add_assign(&fold_tally);
                    folds_out.push(fold_tally.fold_counts(f));
                }
                pts.push(ConformalOperatingPoint {
                    alpha,
                    accounting: total.finish(true),
                    folds: folds_out,
                });
            }
            (true, None, pts)
        };

        // Opt-in Wave 8D clinical calibration + fixed-temperature LSWC (off by default).
        let clinical_calibration = clinical_calibration_config().and_then(|cc| {
            if !mc_avail {
                return None;
            }
            let mash_disabled = mash_deferral_disabled_for_learner(learner_name);
            let dec_thresh = asymmetric_cost_threshold(cc.cost_ratio);
            let mut fold_cals = Vec::with_capacity(n_folds);
            for f in 0..n_folds {
                let train_idx: Vec<usize> = trains[f].iter_ones().collect();
                let scores_slice = fold_oofs[f].learners[li].scores.as_slice();
                let t_scores: Vec<f64> = train_idx.iter().map(|&i| scores_slice[i]).collect();
                let t_labels: Vec<bool> = train_idx.iter().map(|&i| y.contains(i)).collect();
                let platt = PlattScaler::fit(&t_scores, &t_labels);
                let pi_t = cc.target_prior.unwrap_or(platt.pi_train);
                let w1 = pi_t / platt.pi_train;
                let w0 = (1.0 - pi_t) / (1.0 - platt.pi_train);
                let mut nc_all = Vec::with_capacity(train_idx.len());
                let mut weights = Vec::with_capacity(train_idx.len());
                for (&s, &lab) in t_scores.iter().zip(&t_labels) {
                    let p_cal = platt.transform(s);
                    nc_all.push(if lab { 1.0 - p_cal } else { p_cal });
                    weights.push(if lab { w1 } else { w0 });
                }
                let lswc_thresholds: Vec<ConformalThresholds> = CONFORMAL_ALPHAS
                    .iter()
                    .map(|&alpha| {
                        let q_r = lswc_conformal_quantile(&nc_all, &weights, alpha, w1);
                        let q_s = lswc_conformal_quantile(&nc_all, &weights, alpha, w0);
                        ConformalThresholds {
                            alpha,
                            q_r,
                            q_s,
                            t_lo: q_r.map(|q| 1.0 - q),
                            t_hi: q_s,
                        }
                    })
                    .collect();
                fold_cals.push(FoldClinicalCalibration {
                    fold: f,
                    platt,
                    target_prior: pi_t,
                    cost_ratio: cc.cost_ratio,
                    decision_threshold: dec_thresh,
                    mash_deferral_disabled: mash_disabled,
                    lswc_thresholds,
                });
            }
            let (mut brier_raw_sum, mut brier_cal_sum, mut n_eval) = (0.0, 0.0, 0usize);
            for (f, positions) in fold_test_pos.iter().enumerate() {
                let outer_null = is_null_outer_fold(learner_name, outer_res, f);
                if outer_null {
                    continue;
                }
                let fc = &fold_cals[f];
                for &p in positions {
                    let u = tested[p];
                    let truth = if y.contains(u) { 1.0 } else { 0.0 };
                    let s_raw = outer_res.scores[p];
                    let p_shift = fc.platt.transform_target_prior(s_raw, fc.target_prior);
                    brier_raw_sum += (s_raw - truth) * (s_raw - truth);
                    brier_cal_sum += (p_shift - truth) * (p_shift - truth);
                    n_eval += 1;
                }
            }
            let mut lswc_pts = Vec::new();
            if cc.fixed_temp_lswc {
                for (ai, &alpha) in CONFORMAL_ALPHAS.iter().enumerate() {
                    let mut total = CallTally::default();
                    let mut folds_out = Vec::with_capacity(n_folds);
                    for (f, positions) in fold_test_pos.iter().enumerate() {
                        let outer_null = is_null_outer_fold(learner_name, outer_res, f);
                        let fc = &fold_cals[f];
                        let ct = &fc.lswc_thresholds[ai];
                        let mut fold_tally = CallTally::default();
                        for &p in positions {
                            let u = tested[p];
                            let truth_r = y.contains(u);
                            if outer_null {
                                fold_tally.record_abstain(truth_r, AbstainReason::NullFit);
                            } else {
                                let p_cal = fc.platt.transform(outer_res.scores[p]);
                                let raw_r = ct.q_r.is_none_or(|q| (1.0 - p_cal) <= q + 1e-15);
                                let raw_s = ct.q_s.is_none_or(|q| p_cal <= q + 1e-15);
                                let (has_r, has_s) = if conformal_v2_nonempty_enabled() {
                                    apply_nonempty_conformal_guard(raw_r, raw_s)
                                } else {
                                    (raw_r, raw_s)
                                };
                                fold_tally.record_conformal(truth_r, has_r, has_s);
                            }
                        }
                        total.add_assign(&fold_tally);
                        folds_out.push(fold_tally.fold_counts(f));
                    }
                    lswc_pts.push(ConformalOperatingPoint {
                        alpha,
                        accounting: total.finish(true),
                        folds: folds_out,
                    });
                }
            }
            Some(ClinicalCalibrationSummary {
                cost_ratio: cc.cost_ratio,
                decision_threshold: dec_thresh,
                target_prior: cc.target_prior,
                mash_deferral_disabled: mash_disabled,
                brier_raw: if n_eval > 0 {
                    brier_raw_sum / n_eval as f64
                } else {
                    0.0
                },
                brier_calibrated_shifted: if n_eval > 0 {
                    brier_cal_sum / n_eval as f64
                } else {
                    0.0
                },
                folds: fold_cals,
                fixed_temp_lswc: lswc_pts,
            })
        });

        learner_results.push(LearnerSelective {
            learner: learner_name.to_string(),
            outer_null_folds,
            calibrations,
            policies,
            mondrian_conformal_available: mc_avail,
            mondrian_conformal_unavailable_reason: mc_unavail,
            mondrian_conformal: mc_points,
            clinical_calibration,
        });
    }

    base.learners = learner_results;
    Ok(base)
}

/// Attributes an abstention by `margin_plus_distance` to genomic novelty
/// (`OodMashDistance`) vs score uncertainty (`UncertainScore`) using only the
/// `T_f`-calibrated thresholds and joint model weights.
fn classify_joint_abstain(
    margin: f64,
    distance: f64,
    tau_margin: f64,
    tau_distance: f64,
    jm: &JointModelParams,
) -> AbstainReason {
    let ood = distance > tau_distance;
    let low_margin = margin < tau_margin;
    if ood && !low_margin {
        AbstainReason::OodMashDistance
    } else if low_margin && !ood {
        AbstainReason::UncertainScore
    } else {
        // Both or neither individually breached: attribute to whichever
        // standardized risk term contributes more upward risk.
        let dist_risk = jm.weight_distance * jm.z_distance(distance);
        let margin_risk = -jm.weight_margin * jm.z_margin(margin);
        if dist_risk > margin_risk {
            AbstainReason::OodMashDistance
        } else {
            AbstainReason::UncertainScore
        }
    }
}

// ------------------------------------------------ hooks for analysis.rs

/// Hook for drawn splits (`random` and `lineage`): writes one
/// `grm-selective-v1` file per split (`<dataset>.<scheme>-s<seed>.selective.json`).
#[allow(clippy::too_many_arguments)]
pub fn record_drawn(
    layout: &Layout,
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    sample_ids: &[String],
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    duplicates: &[Vec<usize>],
    min_support: u32,
    cfg: &EvalConfig,
    splits: &[SplitResult],
    companion_report_sha256: Option<String>,
) -> Result<()> {
    let n = x.cols;
    let active = Bits::ones(n);
    let distances = load_cohort_distances(layout, species_slug, sample_ids, &active)?;
    let all: Vec<usize> = (0..n).collect();
    for split in splits {
        let started = Instant::now();
        let trains: Vec<Bits> = if split.unavailable_reason.is_none() {
            fold_masks(&split.test_fold, split.folds)
                .into_iter()
                .map(|(train, _)| train)
                .collect()
        } else {
            vec![]
        };
        let mut result = evaluate_split(
            dataset,
            species_slug,
            antibiotic,
            &split.scheme,
            x,
            y,
            groups,
            duplicates,
            &trains,
            &all,
            &split.test_fold,
            &split.learners,
            split.unavailable_reason.clone(),
            None,
            min_support,
            cfg,
            &distances,
        )?;
        result.companion_report_sha256 = companion_report_sha256.clone();
        write_result(
            &file_name(dataset, &split.scheme, cfg.seed),
            serde_json::to_string(&result)?,
        )?;
        if !capturing() {
            eprintln!(
                "    {dataset}.{}: selective done ({:.2}s)",
                split.scheme,
                started.elapsed().as_secs_f64()
            );
        }
    }
    Ok(())
}

/// Hook for `--fold-file` supplied splits (`study-whole`, `time`, etc.): writes
/// `<dataset>.<scheme>-s<seed>.selective.json`.
#[allow(clippy::too_many_arguments)]
pub fn record_assigned(
    layout: &Layout,
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    scheme: &str,
    fold_file_sha256: &str,
    sample_ids: &[String],
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    duplicates: &[Vec<usize>],
    roles: &[Role],
    folds: usize,
    tested: &[usize],
    test_fold: &[usize],
    learners: &[LearnerResult],
    min_support: u32,
    cfg: &EvalConfig,
    companion_report_sha256: Option<String>,
) -> Result<()> {
    let started = Instant::now();
    let n = x.cols;
    let used = |i: usize| roles[i] != Role::Unused;
    let active = Bits::from_indices(n, (0..n).filter(|&i| used(i)));
    let distances = load_cohort_distances(layout, species_slug, sample_ids, &active)?;

    let used_duplicates: Vec<Vec<usize>> = duplicates
        .iter()
        .map(|group| {
            group
                .iter()
                .copied()
                .filter(|&i| used(i))
                .collect::<Vec<_>>()
        })
        .filter(|group| group.len() > 1)
        .collect();

    let mut trains = Vec::with_capacity(folds);
    for f in 0..folds {
        let train = Bits::from_indices(
            n,
            (0..n).filter(|&i| match roles[i] {
                Role::Test(g) => g != f,
                Role::Train => true,
                Role::Unused => false,
            }),
        );
        trains.push(train);
    }

    let mut result = evaluate_split(
        dataset,
        species_slug,
        antibiotic,
        scheme,
        x,
        y,
        groups,
        &used_duplicates,
        &trains,
        tested,
        test_fold,
        learners,
        None,
        Some(fold_file_sha256.to_string()),
        min_support,
        cfg,
        &distances,
    )?;
    result.companion_report_sha256 = companion_report_sha256;
    write_result(
        &file_name(dataset, scheme, cfg.seed),
        serde_json::to_string(&result)?,
    )?;
    if !capturing() {
        eprintln!(
            "    {dataset}.{scheme}: selective done ({:.2}s)",
            started.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

/// Checks whether all drawn split selective outputs (`random` and `lineage`)
/// exist in the enabled sink directory, parse cleanly, and match the current
/// run's settings, companion report SHA-256, and active cohort sketch inputs
/// SHA-256.
pub fn outputs_exist_drawn(
    layout: &Layout,
    dataset: &str,
    slug: &str,
    sample_ids: &[String],
    cfg: &EvalConfig,
    min_support: u32,
    companion_report_sha256: &str,
) -> bool {
    let Some(dir) = SINK.get() else {
        return false;
    };
    let active = Bits::ones(sample_ids.len());
    let Ok(want_sketch_sha) = cohort_sketch_inputs_sha256(layout, slug, sample_ids, &active) else {
        return false;
    };
    let want_settings = SelectiveRunSettings::from_eval(cfg, min_support);
    ["random", "lineage"].iter().all(|scheme| {
        let path = dir.join(file_name(dataset, scheme, cfg.seed));
        let Ok(bytes) = std::fs::read(&path) else {
            return false;
        };
        let Ok(parsed) = serde_json::from_slice::<SelectiveResult>(&bytes) else {
            return false;
        };
        parsed.format == FORMAT
            && parsed.evaluation_revision == crate::analysis::EVALUATION_REVISION
            && parsed.dataset == dataset
            && parsed.scheme == *scheme
            && parsed.run_settings == want_settings
            && parsed.companion_report_sha256.as_deref() == Some(companion_report_sha256)
            && parsed.sketch_inputs_sha256.as_deref() == Some(want_sketch_sha.as_str())
    })
}

/// Removes all `<dataset>.<scheme>-s<seed>.selective.json` files for `dataset`
/// from the enabled selective-calling output directory, returning how many
/// files were removed. Returns `Ok(0)` when selective calling is not enabled.
pub fn remove_dataset_outputs(dataset: &str) -> Result<usize> {
    let Some(dir) = SINK.get() else {
        return Ok(0);
    };
    remove_dataset_outputs_in(dir, dataset)
}

fn remove_dataset_outputs_in(dir: &Path, dataset: &str) -> Result<usize> {
    let entries = match std::fs::read_dir(dir) {
        Ok(entries) => entries,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(0),
        Err(e) => return Err(e).with_context(|| format!("read {}", dir.display())),
    };
    let prefix = format!("{dataset}.");
    let suffix = ".selective.json";
    let mut matches = Vec::new();
    for entry in entries {
        let entry = entry.with_context(|| format!("read {}", dir.display()))?;
        let name = entry.file_name();
        let Some(name_str) = name.to_str() else {
            continue;
        };
        if let Some(rest) = name_str.strip_prefix(&prefix)
            && let Some(middle) = rest.strip_suffix(suffix)
            && !middle.is_empty()
            && !middle.contains('.')
        {
            matches.push(entry.path());
        }
    }
    matches.sort();
    let mut removed = 0usize;
    for path in matches {
        if crate::layout::remove_if_present(&path)
            .with_context(|| format!("remove {}", path.display()))?
        {
            removed += 1;
        }
    }
    Ok(removed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::species_check::GenomeSketch;

    #[test]
    fn retention_count_is_exact_floor_without_float_underflow() {
        // 0.70 * 90 = 63.0 mathematically, though 0.70_f64 * 90.0 = 62.99999999999999.
        assert_eq!(retention_count(0.70, 90), 63);
        assert_eq!(retention_count(0.95, 140), 133);
        assert_eq!(retention_count(0.85, 20), 17);
        assert_eq!(retention_count(0.85, 25), 21);
        assert_eq!(retention_count(0.70, 30), 21);
        assert_eq!(retention_count(1.00, 37), 37);
        assert_eq!(retention_count(0.50, 37), 18);
        assert_eq!(retention_count(0.0, 37), 0);
        assert_eq!(retention_count(0.85, 0), 0);
    }

    #[test]
    fn sketches_bin_round_trips_and_loads_with_cache_fallback() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        // SYNTHETIC made-up genome-shaped ids, no real genome.
        let ids: Vec<String> = (0..4).map(|i| format!("9999.{i}")).collect();
        let sketches = [
            vec![1u64, 2, 3, 4],
            vec![1u64, 2, 3, 5],
            vec![1u64, 2, 6, 7],
            vec![10u64, 20, 30, 40],
        ];
        // Write 3 sketches to sketches.bin and 1 to species-check cache.
        let bin_path = layout.species_dir("sp").join("sketches.bin");
        let bin_entries: Vec<(String, Vec<u64>)> = ids[..3]
            .iter()
            .cloned()
            .zip(sketches[..3].iter().cloned())
            .collect();
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH,
            &bin_entries,
        )
        .unwrap();
        let (bk, bs, map) = read_sketches_bin(&bin_path).unwrap();
        assert_eq!(
            (bk, bs, map.len()),
            (species_check::K, species_check::SKETCH, 3)
        );

        // Without the 4th sketch in cache, distances report unavailable without leaking any ID.
        let all = Bits::ones(4);
        let missing = load_cohort_distances(&layout, "sp", &ids, &all).unwrap();
        assert!(!missing.status.available);
        let reason = missing.status.unavailable_reason.unwrap();
        assert!(reason.contains("1 of 4"), "{reason}");
        for id in &ids {
            assert!(!reason.contains(id), "genome id leaked in reason: {reason}");
        }

        // Adding the 4th sketch to species-check cache completes the cohort cleanly.
        let cache_path = species_check::sketch_path(&layout, &ids[3]);
        std::fs::create_dir_all(cache_path.parent().unwrap()).unwrap();
        let gs = GenomeSketch {
            genome_id: ids[3].clone(),
            k: species_check::K,
            sketch_size: species_check::SKETCH,
            length: 1000,
            gc: 0.5,
            sketch: sketches[3].clone(),
        };
        std::fs::write(&cache_path, serde_json::to_vec(&gs).unwrap()).unwrap();

        let loaded = load_cohort_distances(&layout, "sp", &ids, &all).unwrap();
        assert!(loaded.status.available);
        assert_eq!(
            loaded.status.source.as_deref(),
            Some("species_sketches_bin+species_check_cache")
        );
        let dm = loaded.matrix.unwrap();
        assert_eq!(dm.get(0, 0), 0.0);
        assert_eq!(dm.get(0, 1), dm.get(1, 0));
        assert!(dm.get(0, 1) < dm.get(0, 3));
    }

    #[test]
    fn fold_safe_distances_never_read_outer_test_or_same_inner_fold() {
        // 6 samples: 0..4 in train (inner folds [0, 0, 1, 1]), 4..6 in test.
        let mut dm = DistanceMatrix::from_dense(
            6,
            21,
            1000,
            vec![
                // 0     1     2     3     4     5
                0.00, 0.01, 0.20, 0.30, 0.001, 0.001, // 0 (inner 0)
                0.01, 0.00, 0.25, 0.15, 0.001, 0.001, // 1 (inner 0)
                0.20, 0.25, 0.00, 0.02, 0.001, 0.001, // 2 (inner 1)
                0.30, 0.15, 0.02, 0.00, 0.001, 0.001, // 3 (inner 1)
                0.001, 0.001, 0.001, 0.001, 0.00, 0.0001, // 4 (test)
                0.001, 0.001, 0.001, 0.001, 0.0001, 0.00, // 5 (test)
            ],
        )
        .unwrap();
        let train = Bits::from_indices(6, 0..4);
        let test = Bits::from_indices(6, 4..6);
        let inner_fold = [0, 0, 1, 1, usize::MAX, usize::MAX];

        let d_in = inner_nearest_distances(&dm, &train, &inner_fold).unwrap();
        // Sample 0 (inner 0): nearest in inner 1 is sample 2 (0.20), ignoring sample 1 (0.01) and test (0.001).
        assert!((d_in[0] - 0.20).abs() < 1e-6);
        // Sample 1 (inner 0): nearest in inner 1 is sample 3 (0.15).
        assert!((d_in[1] - 0.15).abs() < 1e-6);
        // Sample 2 (inner 1): nearest in inner 0 is sample 0 (0.20).
        assert!((d_in[2] - 0.20).abs() < 1e-6);
        // Sample 3 (inner 1): nearest in inner 0 is sample 1 (0.15).
        assert!((d_in[3] - 0.15).abs() < 1e-6);
        assert!(d_in[4].is_nan() && d_in[5].is_nan());

        // Overwrite test rows/cols with NaN; inner_nearest_distances must still succeed bit-for-bit!
        for u in 4..6 {
            for j in 0..6 {
                dm.set(u, j, f32::NAN);
                dm.set(j, u, f32::NAN);
            }
        }
        let d_in2 = inner_nearest_distances(&dm, &train, &inner_fold).unwrap();
        for i in 0..4 {
            assert_eq!(d_in[i].to_bits(), d_in2[i].to_bits());
        }

        // For d_outer: test-to-test entry (4,5) = NaN must never be read; only test-to-train.
        dm.set(4, 0, 0.08);
        dm.set(4, 1, 0.12);
        dm.set(4, 2, 0.05);
        dm.set(4, 3, 0.09);
        dm.set(5, 0, 0.40);
        dm.set(5, 1, 0.35);
        dm.set(5, 2, 0.30);
        dm.set(5, 3, 0.25);
        let d_out = outer_nearest_distances(&dm, &train, &test).unwrap();
        assert!((d_out[4] - 0.05).abs() < 1e-6);
        assert!((d_out[5] - 0.25).abs() < 1e-6);
        assert!(d_out[0..4].iter().all(|v| v.is_nan()));
    }

    #[test]
    fn joint_risk_model_is_monotone_and_handles_constant_margin_scm() {
        // Synthetic inner fold: errors occur when margin is small or distance is large.
        let margins = [0.48, 0.45, 0.42, 0.40, 0.05, 0.08, 0.10, 0.45, 0.40, 0.04];
        let dists = [0.01, 0.02, 0.01, 0.03, 0.02, 0.03, 0.09, 0.15, 0.14, 0.16];
        let errors = [
            false, false, false, false, true, true, true, true, true, true,
        ];
        let jm = fit_joint_risk_model(&errors, &margins, &dists, JOINT_L2_LAMBDA);
        assert!(jm.weight_margin > 0.0, "{jm:?}");
        assert!(jm.weight_distance > 0.0, "{jm:?}");
        assert!(!jm.fallback_equal_weights);
        // Higher margin -> higher confidence; higher distance -> lower confidence.
        assert!(jm.confidence(0.45, 0.02) > jm.confidence(0.05, 0.02));
        assert!(jm.confidence(0.45, 0.02) > jm.confidence(0.45, 0.15));

        // Constant margin (binary SCM): sd_margin == 0 => weight_margin == 0, distance still works!
        let scm_margins = [0.5; 10];
        let jm_scm = fit_joint_risk_model(&errors, &scm_margins, &dists, JOINT_L2_LAMBDA);
        assert_eq!(jm_scm.weight_margin, 0.0);
        assert!(jm_scm.weight_distance > 0.0, "{jm_scm:?}");
        assert!(jm_scm.confidence(0.5, 0.01) > jm_scm.confidence(0.5, 0.15));

        // Zero inner errors: triggers deterministic equal-weight fallback without NaN.
        let no_errors = [false; 10];
        let jm_zero = fit_joint_risk_model(&no_errors, &margins, &dists, JOINT_L2_LAMBDA);
        assert!(jm_zero.fallback_equal_weights);
        assert_eq!(jm_zero.weight_margin, 1.0);
        assert_eq!(jm_zero.weight_distance, 1.0);
        assert!(jm_zero.confidence(0.45, 0.01).is_finite());
    }

    #[test]
    fn hand_computed_accounting_and_conformal_both_vs_empty() {
        // Test Case A: conformal_both ({R, S}) vs conformal_empty ({}) separated cleanly.
        // q_r = 0.25 (has_r iff 1-s <= 0.25 <=> s >= 0.75)
        // q_s = 0.30 (has_s iff s <= 0.30)
        // So s in (0.30, 0.75) -> empty {} (conformal_empty, NOT covering true label!).
        let mut t_empty = CallTally::default();
        let samples = [
            (true, 0.90),  // {R} -> TP, covered
            (true, 0.80),  // {R} -> TP, covered
            (true, 0.20),  // {S} -> FN, NOT covered
            (true, 0.50),  // {}  -> conformal_empty (R), NOT covered
            (false, 0.10), // {S} -> TN, covered
            (false, 0.25), // {S} -> TN, covered
            (false, 0.85), // {R} -> FP, NOT covered
            (false, 0.55), // {}  -> conformal_empty (S), NOT covered
        ];
        for (truth_r, s) in samples {
            t_empty.record_conformal(truth_r, (1.0 - s) <= 0.25, s <= 0.30);
        }
        let acc = t_empty.finish(true);
        assert_eq!((acc.n, acc.n_r, acc.n_s), (8, 4, 4));
        assert_eq!((acc.called, acc.called_r, acc.called_s), (6, 3, 3));
        assert_eq!((acc.abstain_r, acc.abstain_s), (1, 1));
        assert_eq!((acc.tp, acc.fp, acc.tn, acc.fn_), (2, 1, 2, 1));
        assert_eq!(acc.abstain_reasons.conformal_empty, 2);
        assert_eq!(acc.abstain_reasons.conformal_both, 0);
        // True label covered: 4 of 8 (2 TP + 2 TN; empty sets do NOT cover true label).
        let cov = acc.set_true_label_coverage.as_ref().unwrap();
        assert_eq!((cov.x, cov.n), (4, 8));
        assert!((cov.rate.unwrap() - 0.5).abs() < 1e-12);
        assert!((acc.coverage.unwrap() - 0.75).abs() < 1e-12);
        assert!((acc.coverage_r.unwrap() - 0.75).abs() < 1e-12);
        assert!((acc.coverage_s.unwrap() - 0.75).abs() < 1e-12);
        assert!((acc.vme_called.rate.unwrap() - 1.0 / 3.0).abs() < 1e-12);
        assert!((acc.vme_all.rate.unwrap() - 1.0 / 4.0).abs() < 1e-12);
        assert!((acc.me_called.rate.unwrap() - 1.0 / 3.0).abs() < 1e-12);
        assert!((acc.me_all.rate.unwrap() - 1.0 / 4.0).abs() < 1e-12);
        assert!((acc.npv.rate.unwrap() - 2.0 / 3.0).abs() < 1e-12);
        assert!((acc.for_s.rate.unwrap() - 1.0 / 3.0).abs() < 1e-12);
        assert!((acc.ppv.rate.unwrap() - 2.0 / 3.0).abs() < 1e-12);
        assert!(acc.sparse_denominator);

        // Test Case B: q_r = 0.70 (s >= 0.30), q_s = 0.65 (s <= 0.65)
        // So s in [0.30, 0.65] -> {R, S} (conformal_both, COVERS true label!).
        let mut t_both = CallTally::default();
        for (truth_r, s) in samples {
            t_both.record_conformal(truth_r, (1.0 - s) <= 0.70, s <= 0.65);
        }
        let acc_b = t_both.finish(true);
        assert_eq!(acc_b.abstain_reasons.conformal_both, 2);
        assert_eq!(acc_b.abstain_reasons.conformal_empty, 0);
        // True label covered: 2 TP + 2 TN + 2 {R, S} = 6 of 8!
        let cov_b = acc_b.set_true_label_coverage.as_ref().unwrap();
        assert_eq!((cov_b.x, cov_b.n), (6, 8));
        assert!((cov_b.rate.unwrap() - 0.75).abs() < 1e-12);
    }

    #[test]
    fn capture_records_drawn_and_assigned_selective_json_files() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let n = 24;
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let groups: Vec<u32> = (0..n as u32).map(|i| i / 2).collect();
        let mut x = BitMatrix::with_cols(n);
        x.push_row(Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0)).words());
        // SYNTHETIC made-up genome-shaped ids, no real genome.
        let sample_ids: Vec<String> = (0..n).map(|i| format!("562.{}", 70000 + i)).collect();
        let cfg = EvalConfig {
            folds: 4,
            inner_folds: 2,
            screened_features: 123,
            scm_max_rules: 7,
            cart_max_depth: 6,
            forest: crate::learn::tree::ForestParams {
                n_trees: 19,
                subsample: 0.75,
                max_depth: 9,
                min_leaf: 4,
                ..Default::default()
            },
            gbt: crate::learn::gbt::GbtParams {
                rounds: 17,
                learning_rate: 0.08,
                max_depth: 5,
                lambda: 2.5,
                min_child_weight: 3.0,
                colsample: 0.6,
                patience: 4,
                ..Default::default()
            },
            lasso_lambdas: 11,
            seed: 42,
            ..Default::default()
        };
        let min_support = 7u32;
        let unavail_split = SplitResult {
            scheme: "lineage".into(),
            folds: 4,
            n_groups: 12,
            test_fold: vec![],
            learners: vec![],
            unavailable_reason: Some("synthetic unavailable".into()),
        };
        let (res, files) = capture(|| {
            assert!(enabled());
            record_drawn(
                &layout,
                "sp__drug",
                "sp",
                "drug",
                &sample_ids,
                &x,
                &y,
                &groups,
                &[],
                min_support,
                &cfg,
                &[unavail_split],
                None,
            )
        });
        res.unwrap();
        assert!(!enabled());
        assert_eq!(files.len(), 1);
        assert_eq!(files[0].0, "sp__drug.lineage-s42.selective.json");
        let parsed: SelectiveResult = serde_json::from_str(&files[0].1).unwrap();
        assert_eq!(parsed.format, FORMAT);
        assert_eq!(
            parsed.unavailable_reason.as_deref(),
            Some("synthetic unavailable")
        );
        assert!(parsed.learners.is_empty());
        // N10, N12-N15: verify every recorded run_settings field matches cfg and min_support.
        assert_eq!(parsed.run_settings.folds, 4);
        assert_eq!(parsed.run_settings.inner_folds, 2);
        assert_eq!(parsed.run_settings.min_support, 7);
        assert_eq!(parsed.run_settings.screened_features, 123);
        assert_eq!(parsed.run_settings.scm_max_rules, 7);
        assert_eq!(parsed.run_settings.cart_max_depth, 6);
        assert_eq!(parsed.run_settings.rf_n_trees, 19);
        assert_eq!(parsed.run_settings.rf_subsample, 0.75);
        assert_eq!(parsed.run_settings.rf_max_depth, 9);
        assert_eq!(parsed.run_settings.rf_min_leaf, 4);
        assert_eq!(parsed.run_settings.gbt_rounds, 17);
        assert_eq!(parsed.run_settings.gbt_learning_rate, 0.08);
        assert_eq!(parsed.run_settings.gbt_max_depth, 5);
        assert_eq!(parsed.run_settings.gbt_lambda, 2.5);
        assert_eq!(parsed.run_settings.gbt_min_child_weight, 3.0);
        assert_eq!(parsed.run_settings.gbt_colsample, 0.6);
        assert_eq!(parsed.run_settings.gbt_patience, 4);
        assert_eq!(parsed.run_settings.lasso_lambdas, 11);
        assert_eq!(parsed.run_settings.seed, 42);
        assert_eq!(
            parsed.run_settings.learners,
            LEARNERS
                .iter()
                .map(|s| (*s).to_string())
                .collect::<Vec<_>>()
        );
        for id in &sample_ids {
            assert!(!files[0].1.contains(id));
        }
        assert!(
            !files[0].1.contains("\"seconds\""),
            "selective JSON must not contain wall-clock seconds"
        );
    }

    #[test]
    fn blind_confidence_uniform_spread_and_matched_coverage_hand_computed_sets() {
        // Finding 1: blind_confidence must be well-mixed across positions 0..500
        // (no clustering by 1-digit or 2-digit position count) on every split kind.
        for scheme in ["random", "lineage", "study-whole", "time"] {
            for fold in [0usize, 1, 2] {
                let vals: Vec<f64> = (0..500)
                    .map(|pos| blind_confidence(42, scheme, fold, pos))
                    .collect();
                assert!(vals.iter().all(|&v| v > 0.0 && v <= 1.0));

                // 1-digit positions (0..10) must be distinct and spread, not clustered.
                let mut d1 = vals[0..10].to_vec();
                d1.sort_by(f64::total_cmp);
                assert!(
                    d1.windows(2).all(|w| (w[1] - w[0]).abs() > 1e-9),
                    "{scheme} fold {fold}: 1-digit blind_confidence collision"
                );
                assert!(
                    d1[9] - d1[0] > 0.40,
                    "{scheme} fold {fold}: 1-digit positions clustered (range={})",
                    d1[9] - d1[0]
                );

                // 2-digit positions (10..100) must span > 0.80 (not within 0.0008).
                let mut d2 = vals[10..100].to_vec();
                d2.sort_by(f64::total_cmp);
                assert!(
                    d2[89] - d2[0] > 0.80,
                    "{scheme} fold {fold}: 2-digit positions clustered (range={})",
                    d2[89] - d2[0]
                );

                // KS distance against Uniform(0, 1) over 0..500 must be < 0.10.
                let mut sorted = vals.clone();
                sorted.sort_by(f64::total_cmp);
                let n = sorted.len() as f64;
                let mut ks = 0.0f64;
                for (i, &u) in sorted.iter().enumerate() {
                    let hi = ((i + 1) as f64 / n - u).abs();
                    let lo = (u - i as f64 / n).abs();
                    ks = ks.max(hi).max(lo);
                }
                assert!(
                    ks < 0.10,
                    "{scheme} fold {fold}: KS distance {ks:.4} >= 0.10"
                );

                // At least 80 of 100 width-0.01 bins occupied over 500 positions.
                let mut bins = [false; 100];
                for &u in &vals {
                    let b = ((u * 100.0).floor() as usize).min(99);
                    bins[b] = true;
                }
                let occupied = bins.iter().filter(|&&b| b).count();
                assert!(
                    occupied >= 80,
                    "{scheme} fold {fold}: only {occupied}/100 bins occupied"
                );
            }
        }

        // N01, N02, N03, N05: pin exact FNV-1a + SplitMix64 tie_rank and
        // blind_confidence reference vectors across seed, scheme, fold, and pos.
        let golden = [
            (
                42u64,
                "random",
                0usize,
                0usize,
                0x5ada_afc1_8c68_f2c4u64,
                0x3fe4_a4aa_07ce_72e2u64,
            ),
            (
                42,
                "lineage",
                0,
                0,
                0x8086_5978_2d6e_0eb6,
                0x3fdf_de69_a1f4_a47e,
            ),
            (
                42,
                "study-whole",
                1,
                7,
                0x16ca_d33d_6142_1984,
                0x3fed_26a5_9853_d7bd,
            ),
            (
                42,
                "time",
                2,
                13,
                0xb8b1_760b_ca38_6ea5,
                0x3fd1_d3a2_7d0d_71e6,
            ),
            (
                7,
                "lineage",
                0,
                0,
                0xa9f5_c7d3_944a_4e3b,
                0x3fd5_828e_0b1a_ed6e,
            ),
        ];
        for (seed, scheme, fold, pos, want_rank, want_conf_bits) in golden {
            assert_eq!(
                tie_rank(seed, scheme, fold, pos),
                want_rank,
                "tie_rank mismatch for ({seed}, {scheme}, {fold}, {pos})"
            );
            assert_eq!(
                blind_confidence(seed, scheme, fold, pos).to_bits(),
                want_conf_bits,
                "blind_confidence mismatch for ({seed}, {scheme}, {fold}, {pos})"
            );
        }
        assert_ne!(
            tie_rank(42, "random", 0, 0),
            tie_rank(42, "lineage", 0, 0),
            "N05: tie_rank must depend on scheme"
        );

        // S06: tie_rank must depend on fold.
        for pos in 0..20 {
            assert_ne!(
                tie_rank(42, "lineage", 0, pos),
                tie_rank(42, "lineage", 1, pos),
                "tie_rank must change with fold (pos={pos})"
            );
        }
        let tied20: Vec<(usize, f64)> = (0..20).map(|p| (p, 0.5)).collect();
        assert_ne!(
            select_matched_coverage(&tied20, 0.50, 42, "lineage", 0),
            select_matched_coverage(&tied20, 0.50, 42, "lineage", 1),
            "tied matched selection must depend on fold"
        );

        // S07: blind_confidence direction matches tie_rank (smaller tie_rank => larger blind_confidence).
        const SCALE: f64 = 1.0 / ((1u64 << 53) as f64);
        for pos in 0..50 {
            let r = tie_rank(42, "lineage", 1, pos);
            let want = 1.0 - ((r >> 11) as f64) * SCALE;
            assert_eq!(
                blind_confidence(42, "lineage", 1, pos).to_bits(),
                want.to_bits()
            );
        }
        let blind_cands: Vec<(usize, f64)> = (0..20)
            .map(|p| (p, blind_confidence(42, "lineage", 1, p)))
            .collect();
        assert_eq!(
            select_matched_coverage(&blind_cands, 0.50, 42, "lineage", 1),
            select_matched_coverage(&tied20, 0.50, 42, "lineage", 1),
            "outcome_blind ordering must match tie_rank tie-breaking"
        );

        // S03: matched coverage keeps the highest confidence entries.
        let distinct = [
            (0, 0.10),
            (1, 0.90),
            (2, 0.40),
            (3, 0.80),
            (4, 0.25),
            (5, 0.95),
        ];
        assert_eq!(
            select_matched_coverage(&distinct, 0.50, 42, "lineage", 0),
            vec![false, true, false, true, false, true]
        );

        // S04: tied confidences broken by smallest tie_rank first.
        let tied_pos = [10usize, 11, 12, 13, 14, 15];
        let tied_cands: Vec<(usize, f64)> = tied_pos.iter().map(|&p| (p, 0.7)).collect();
        let mut by_rank: Vec<(usize, u64)> = tied_pos
            .iter()
            .enumerate()
            .map(|(idx, &p)| (idx, tie_rank(42, "lineage", 2, p)))
            .collect();
        by_rank.sort_by_key(|&(_, r)| r);
        let mut want_mask = vec![false; tied_pos.len()];
        for &(idx, _) in by_rank.iter().take(3) {
            want_mask[idx] = true;
        }
        assert_eq!(
            select_matched_coverage(&tied_cands, 0.50, 42, "lineage", 2),
            want_mask
        );
    }

    #[test]
    fn calibrated_cutoffs_ladder_and_full_coverage_match_hand_computed_reference() {
        // S49: frozen ladder includes 0.70 at index 5.
        assert_eq!(
            COVERAGE_LADDER,
            [1.00, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50]
        );

        // S08 & S09: calibrate_confidence_threshold sorts descending and takes exact midpoint.
        // 20 distinct values 0.05..=1.00 in scrambled order; at c = 0.85, k_keep = 17,
        // descending[16] = 0.20, descending[17] = 0.15 => midpoint = 0.175.
        let vals: Vec<f64> = (0..20)
            .map(|i| (((i * 7 + 3) % 20) + 1) as f64 * 0.05)
            .collect();
        let tau = calibrate_confidence_threshold(&vals, 0.85);
        assert!(
            (tau - 0.175).abs() < 1e-12,
            "expected midpoint 0.175, got {tau}"
        );

        // S10 & S11 & F6: distance cut-off sorts ascending, stays strictly below
        // cap 1.0, and exceeds 0.0 at full coverage (0.5 * (0.25 + 1.0) = 0.625).
        let dists = [0.25, 0.01, 0.12, 0.05];
        assert!(
            (calibrate_distance_threshold(&dists, 1.0) - 0.625).abs() < 1e-12,
            "expected 0.625 at c=1.0, got {}",
            calibrate_distance_threshold(&dists, 1.0)
        );
        assert!(
            (calibrate_distance_threshold(&dists, 0.50) - 0.085).abs() < 1e-12,
            "S10: expected ascending midpoint 0.085 at c=0.50, got {}",
            calibrate_distance_threshold(&dists, 0.50)
        );

        // S33 & S54 via calibrate_fold:
        // Scores at 0.01 and 0.99 give margin 0.49 (> 0.40); clamping at 0.5 keeps 0.49, not 0.40.
        let n = 20;
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let train = Bits::ones(n);
        let scores: Vec<f64> = (0..n)
            .map(|i| {
                if i == 0 {
                    0.01 // intentional error for R so joint model has non-degenerate error label
                } else if y.contains(i) {
                    0.99
                } else {
                    0.01
                }
            })
            .collect();
        let d_inner: Vec<f64> = (0..n).map(|i| 0.01 + 0.01 * i as f64).collect();
        let cal = calibrate_fold(
            0,
            "lineage",
            42,
            &y,
            &train,
            3,
            "lineage",
            Some(&scores),
            0,
            None,
            Some(&d_inner),
        );
        assert_eq!(cal.inner_folds_run, 3);
        assert_eq!(cal.inner_grouping, "lineage");
        // Rung 0 is c = 1.00; rung 3 is c = 0.85.
        // max(d_inner) = 0.20 => midpoint with cap 1.0 is 0.60 (< 1.0, > 0.0).
        assert_eq!(cal.thresholds[0].target_coverage, 1.0);
        assert!((cal.thresholds[0].tau_distance.unwrap() - 0.60).abs() < 1e-12);
        let jm = cal.joint_model.as_ref().unwrap();
        let min_j = (0..n)
            .map(|i| jm.confidence((scores[i] - 0.5).abs(), d_inner[i]))
            .fold(f64::INFINITY, f64::min);
        assert!(
            (cal.thresholds[0].tau_joint.unwrap() - (min_j - 1.0)).abs() < 1e-12,
            "c=1.0 tau_joint must equal min_j - 1.0"
        );

        let t85 = &cal.thresholds[3];
        assert_eq!(t85.target_coverage, 0.85);
        assert!(
            (t85.tau_margin - 0.49).abs() < 1e-12,
            "expected tau_margin=0.49 (clamped at 0.5, not 0.4), got {}",
            t85.tau_margin
        );
        assert!((t85.t_lo - 0.01).abs() < 1e-12);
        assert!((t85.t_hi - 0.99).abs() < 1e-12);
    }

    #[test]
    fn sigmoid_and_joint_risk_fit_match_hand_computed_reference() {
        // S16: sigmoid on negative and positive inputs matches 1 / (1 + exp(-x)).
        for x in [
            -20.0f64, -10.0, -2.5, -1.0, -0.25, 0.0, 0.25, 1.0, 2.5, 10.0,
        ] {
            let want = 1.0 / (1.0 + (-x).exp());
            let got = sigmoid(x);
            assert!(
                (got - want).abs() < 1e-12,
                "sigmoid({x}): got {got}, want {want}"
            );
            assert!(
                (sigmoid(-x) - (1.0 - got)).abs() < 1e-12,
                "sigmoid symmetry failed at {x}"
            );
        }
        assert!(sigmoid(-50.0) > 0.0 && sigmoid(-50.0) < 1e-20);

        // S29 & S30: calibrate_fold centers margins at 0.5 (not 0.4) and marks
        // wrong predictions as error=1 (not flipped), matching KKT optimality
        // and an independent projected-gradient reference fit on a 12-sample fold.
        let n = 12;
        // 9 correct (high margin, low distance), 3 errors (low margin, high distance).
        let truth_r = [
            true, false, true, false, true, false, true, false, true, true, false, true,
        ];
        let scores = [
            0.95, 0.05, 0.90, 0.10, 0.88, 0.12, 0.85, 0.15, 0.82, 0.45, 0.58, 0.42,
        ];
        let d_inner = [
            0.010, 0.020, 0.015, 0.025, 0.020, 0.030, 0.025, 0.020, 0.030, 0.150, 0.180, 0.200,
        ];
        let y = Bits::from_indices(n, (0..n).filter(|&i| truth_r[i]));
        let train = Bits::ones(n);

        let cal = calibrate_fold(
            0,
            "lineage",
            42,
            &y,
            &train,
            3,
            "lineage",
            Some(&scores),
            0,
            None,
            Some(&d_inner),
        );
        let jm = cal.joint_model.as_ref().unwrap();
        assert!(!jm.fallback_equal_weights);

        // Exact hand-computed margin mean and sd centered at 0.5 (catches S29).
        let margins: Vec<f64> = scores.iter().map(|&s| (s - 0.5).abs()).collect();
        let mean_m = margins.iter().sum::<f64>() / n as f64;
        let sd_m = (margins.iter().map(|&v| (v - mean_m).powi(2)).sum::<f64>() / n as f64).sqrt();
        let mean_d = d_inner.iter().sum::<f64>() / n as f64;
        let sd_d = (d_inner.iter().map(|&v| (v - mean_d).powi(2)).sum::<f64>() / n as f64).sqrt();
        assert!((jm.mean_margin - mean_m).abs() < 1e-12);
        assert!((jm.sd_margin - sd_m).abs() < 1e-12);
        assert!((jm.mean_distance - mean_d).abs() < 1e-12);
        assert!((jm.sd_distance - sd_d).abs() < 1e-12);

        // Error indicator: 1 for wrong, 0 for right (3 errors out of 12 => negative intercept, positive weights; catches S30).
        let z_m: Vec<f64> = margins.iter().map(|&v| (v - mean_m) / sd_m).collect();
        let z_d: Vec<f64> = d_inner.iter().map(|&v| (v - mean_d) / sd_d).collect();
        let err: Vec<f64> = (0..n)
            .map(|i| {
                if (scores[i] >= 0.5) != truth_r[i] {
                    1.0
                } else {
                    0.0
                }
            })
            .collect();
        assert!(
            jm.intercept < 0.0,
            "expected negative intercept for 25% error rate, got {}",
            jm.intercept
        );
        assert!(jm.weight_margin > 0.1, "{jm:?}");
        assert!(jm.weight_distance > 0.1, "{jm:?}");

        // Verify KKT stationarity of the convex objective at (b0, w_m, w_d).
        let (mut g0, mut gm, mut gd) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let eta = jm.intercept - jm.weight_margin * z_m[i] + jm.weight_distance * z_d[i];
            let p = 1.0 / (1.0 + (-eta).exp());
            g0 += p - err[i];
            gm += -(p - err[i]) * z_m[i];
            gd += (p - err[i]) * z_d[i];
        }
        let nf = n as f64;
        assert!((g0 / nf).abs() < 1e-8, "g0 KKT residual {}", g0 / nf);
        assert!(
            (gm / nf + JOINT_L2_LAMBDA * jm.weight_margin).abs() < 1e-8,
            "gm KKT residual"
        );
        assert!(
            (gd / nf + JOINT_L2_LAMBDA * jm.weight_distance).abs() < 1e-8,
            "gd KKT residual"
        );

        // Independent projected gradient reference fit must match closely.
        let (mut rb0, mut rwm, mut rwd) = (0.0f64, 0.0f64, 0.0f64);
        let lr = 0.5;
        for _ in 0..5000 {
            let (mut rg0, mut rgm, mut rgd) = (0.0, 0.0, 0.0);
            for i in 0..n {
                let eta = rb0 - rwm * z_m[i] + rwd * z_d[i];
                let p = 1.0 / (1.0 + (-eta).exp());
                rg0 += p - err[i];
                rgm += -(p - err[i]) * z_m[i];
                rgd += (p - err[i]) * z_d[i];
            }
            rb0 -= lr * (rg0 / nf);
            rwm = (rwm - lr * (rgm / nf + JOINT_L2_LAMBDA * rwm)).max(0.0);
            rwd = (rwd - lr * (rgd / nf + JOINT_L2_LAMBDA * rwd)).max(0.0);
        }
        assert!(
            (jm.intercept - rb0).abs() < 1e-6,
            "{} vs {rb0}",
            jm.intercept
        );
        assert!(
            (jm.weight_margin - rwm).abs() < 1e-6,
            "{} vs {rwm}",
            jm.weight_margin
        );
        assert!(
            (jm.weight_distance - rwd).abs() < 1e-6,
            "{} vs {rwd}",
            jm.weight_distance
        );
    }

    #[test]
    fn distance_and_joint_thresholds_exclude_cap_and_decline_spanning_ties() {
        // 1. Study-like tied-at-cap layout: 120 sub-cap in [0.01, 0.248] + 30 at cap 1.0.
        // At c = 0.85, k = retention_count(0.85, 150) = 127 >= m = 120.
        // Threshold must stay strictly below 1.0 and call <= 120 (0 cap genomes), never 150.
        let mut study_dists: Vec<f64> = (0..120).map(|i| 0.01 + 0.002 * i as f64).collect();
        study_dists.extend(std::iter::repeat_n(1.0, 30));
        let max_sub = 0.01 + 0.002 * 119.0;
        let tau_study = calibrate_distance_threshold(&study_dists, 0.85);
        assert!(tau_study < MASH_DISTANCE_CAP, "tau_study={tau_study}");
        assert!(
            (tau_study - 0.5 * (max_sub + MASH_DISTANCE_CAP)).abs() < 1e-12,
            "tau_study={tau_study}"
        );
        let called_study = study_dists
            .iter()
            .filter(|&&d| d < MASH_DISTANCE_CAP && d <= tau_study)
            .count();
        assert_eq!(called_study, 120);

        // 2. Non-cap tied block spanning keep rank:
        // [0.1, 0.2, 0.5, 0.5, 0.5, 0.8], c = 0.50, k = 3 -> decline tied block (call 2, not 5).
        let tied_mid = [0.8, 0.5, 0.1, 0.5, 0.2, 0.5];
        let tau_mid = calibrate_distance_threshold(&tied_mid, 0.50);
        assert!((tau_mid - 0.35).abs() < 1e-12, "tau_mid={tau_mid}");
        assert_eq!(tied_mid.iter().filter(|&&d| d <= tau_mid).count(), 2);

        // 3. Tied block starting at index 0: [0.2, 0.2, 0.2, 0.5], c = 0.50, k = 2 -> call 0, not 3.
        let tied_zero = [0.2, 0.5, 0.2, 0.2];
        let tau_zero = calibrate_distance_threshold(&tied_zero, 0.50);
        assert_eq!(tau_zero, -1.0);
        assert_eq!(tied_zero.iter().filter(|&&d| d <= tau_zero).count(), 0);

        // 4. All-cap distances, k == 0, and empty input all return -1.0 (call 0).
        let all_cap = [1.0, 1.0, 1.0, 1.0];
        assert_eq!(calibrate_distance_threshold(&all_cap, 0.85), -1.0);
        assert_eq!(calibrate_distance_threshold(&all_cap, 1.0), -1.0);
        assert_eq!(calibrate_distance_threshold(&tied_mid, 0.0), -1.0);
        assert_eq!(calibrate_distance_threshold(&[], 0.85), -1.0);

        // 5. ULP adjacency guard in strict_lower_midpoint keeps threshold strictly below hi.
        let just_below_one = f64::from_bits(MASH_DISTANCE_CAP.to_bits() - 1);
        assert!(just_below_one < MASH_DISTANCE_CAP);
        assert_eq!(
            strict_lower_midpoint(just_below_one, MASH_DISTANCE_CAP),
            just_below_one
        );
        assert!(calibrate_distance_threshold(&[just_below_one, 1.0], 0.85) < MASH_DISTANCE_CAP);
        let just_below_half = f64::from_bits(0.5_f64.to_bits() - 1);
        assert_eq!(
            calibrate_distance_threshold(&[just_below_half, 0.5, 0.5, 0.8], 0.50),
            just_below_half
        );

        // 6. Joint threshold: excludes cap genomes even with high confidence, declines
        // spanning ties for every weight, and respects c = 1.0 / k == 0 / empty / all-cap / ULP adjacency.
        // 4 samples: 2 sub-cap (confs 0.8, 0.4) and 2 at cap 1.0 (huge conf 5.0, 4.0).
        // At c = 0.75, k = 3 >= m = 2 => tau_joint = 0.4 (lowest sub-cap conf), calling 2 sub-cap.
        let j_confs = [5.0, 0.4, 4.0, 0.8];
        let j_dists = [1.0, 0.2, 1.0, 0.1];
        let tau_j_cap = calibrate_joint_threshold(&j_confs, &j_dists, 0.75);
        assert!((tau_j_cap - 0.4).abs() < 1e-12, "tau_j_cap={tau_j_cap}");
        let called_j_cap = j_confs
            .iter()
            .zip(&j_dists)
            .filter(|&(&conf, &d)| d < MASH_DISTANCE_CAP && conf >= tau_j_cap)
            .count();
        assert_eq!(called_j_cap, 2);

        // At c = 0.50, k = 2 == m = 2 => still 0.4; at c = 0.25, k = 1 < m = 2 => midpoint 0.6.
        let tau_j_one = calibrate_joint_threshold(&j_confs, &j_dists, 0.25);
        assert!((tau_j_one - 0.6).abs() < 1e-12, "tau_j_one={tau_j_one}");

        // Non-tied case: [0.9, 0.7, 0.5, 0.3], c = 0.50, k = 2 -> midpoint 0.6, calls exact k = 2.
        let j_distinct = [0.5, 0.9, 0.3, 0.7];
        let tau_j_dist = calibrate_joint_threshold(&j_distinct, &[0.1; 4], 0.50);
        assert!((tau_j_dist - 0.6).abs() < 1e-12, "tau_j_dist={tau_j_dist}");
        assert_eq!(j_distinct.iter().filter(|&&c| c >= tau_j_dist).count(), 2);

        // Tied block strictly below keep rank: [0.9, 0.9, 0.9, 0.4, 0.3, 0.2], c = 0.50, k = 3 ->
        // callable[2] = 0.9 > callable[3] = 0.4 => midpoint 0.65, keeps all 3 (called == k).
        let j_below = [0.2, 0.9, 0.4, 0.9, 0.3, 0.9];
        let tau_j_below = calibrate_joint_threshold(&j_below, &[0.1; 6], 0.50);
        assert!(
            (tau_j_below - 0.65).abs() < 1e-12,
            "tau_j_below={tau_j_below}"
        );
        assert_eq!(j_below.iter().filter(|&&c| c >= tau_j_below).count(), 3);

        // Non-cap tied block spanning keep rank: [0.9, 0.8, 0.5, 0.5, 0.5, 0.1], k = 3 ->
        // always declines the tied block (0.65 -> calls 2, never 5).
        let j_tied = [0.1, 0.5, 0.9, 0.5, 0.8, 0.5];
        let j_sub_dists = [0.1; 6];
        let tau_j_mid = calibrate_joint_threshold(&j_tied, &j_sub_dists, 0.50);
        assert!((tau_j_mid - 0.65).abs() < 1e-12, "tau_j_mid={tau_j_mid}");
        assert_eq!(j_tied.iter().filter(|&&c| c >= tau_j_mid).count(), 2);

        // Tied block starting at index 0: [0.5, 0.5, 0.5, 0.1], k = 2 -> 1.5 (calls 0, not 3).
        let j_tied0 = [0.5, 0.1, 0.5, 0.5];
        let tau_j0 = calibrate_joint_threshold(&j_tied0, &[0.1; 4], 0.50);
        assert!((tau_j0 - 1.5).abs() < 1e-12, "tau_j0={tau_j0}");
        assert_eq!(j_tied0.iter().filter(|&&c| c >= tau_j0).count(), 0);

        // All-cap, k == 0, and empty slice return strictly above max_all (or 1.0 when empty).
        assert_eq!(
            calibrate_joint_threshold(&[2.0, 3.0], &[1.0, 1.0], 0.85),
            4.0
        );
        assert_eq!(
            calibrate_joint_threshold(&[2.0, 3.0], &[0.1, 0.2], 0.0),
            4.0
        );
        assert_eq!(calibrate_joint_threshold(&[], &[], 0.85), 1.0);

        // ULP adjacency guard in strict_upper_midpoint keeps threshold strictly above lo.
        let just_above_half = f64::from_bits(0.5_f64.to_bits() + 1);
        assert!(just_above_half > 0.5);
        assert_eq!(strict_upper_midpoint(just_above_half, 0.5), just_above_half);
        assert_eq!(
            calibrate_joint_threshold(&[just_above_half, 0.5, 0.5, 0.1], &[0.1; 4], 0.50),
            just_above_half
        );
    }

    #[test]
    fn calibrate_fold_joint_declines_spanning_ties_for_every_weight() {
        // Ruling 92 Finding 2: calibrate_joint_threshold must decline any tied block
        // spanning k = retention_count(c, n) for EVERY weight combination, including
        // w_d == 0.0 && w_m > 0.0 (both constant and non-constant distances).
        let n = 20usize;
        let train = Bits::ones(n);
        let y = Bits::from_indices(n, 0..n); // all R so error iff score < 0.5

        let count_joint_calls =
            |cal: &FoldCalibration, scores: &[f64], d_in: &[f64], rung: usize| {
                let jm = cal.joint_model.as_ref().unwrap();
                let tau_j = cal.thresholds[rung].tau_joint.unwrap();
                (0..scores.len())
                    .filter(|&i| {
                        d_in[i] < MASH_DISTANCE_CAP
                            && jm.confidence((scores[i] - 0.5).abs(), d_in[i]) >= tau_j
                    })
                    .count()
            };

        // Case 1a: w_d == 0.0 && w_m > 0.0 via constant d_inner; tied margin block [6..14] spans k=10 at c=0.50.
        // 6 high-margin correct (0.98), 8 tied-margin (7 at 0.80 correct, 1 at 0.20 error -> same margin 0.30!),
        // 6 low-margin (5 at 0.45 error, 1 at 0.55 correct -> margin 0.05).
        let scores_mid: Vec<f64> = (0..n)
            .map(|i| match i {
                0..6 => 0.98,
                6..13 => 0.80,
                13 => 0.20,
                14..19 => 0.45,
                _ => 0.55,
            })
            .collect();
        let d_const = vec![0.15; n];
        let cal_1a = calibrate_fold(
            0,
            "lineage",
            42,
            &y,
            &train,
            3,
            "lineage",
            Some(&scores_mid),
            0,
            None,
            Some(&d_const),
        );
        let jm_1a = cal_1a.joint_model.as_ref().unwrap();
        assert_eq!(jm_1a.weight_distance, 0.0, "Case 1a must have w_d == 0");
        assert!(
            jm_1a.weight_margin > 0.1,
            "Case 1a must have w_m > 0: {jm_1a:?}"
        );
        // Rung 7 is c = 0.50 (k = 10): tied block [6..14] spans k = 10 -> must call 6 (< 10), never 14.
        let tied_conf_1a = jm_1a.confidence(0.30, 0.15);
        let high_conf_1a = jm_1a.confidence(0.48, 0.15);
        let tau_1a_50 = cal_1a.thresholds[7].tau_joint.unwrap();
        assert!(
            tau_1a_50 > tied_conf_1a && tau_1a_50 < high_conf_1a,
            "tau_joint={tau_1a_50} must sit strictly above tied_conf={tied_conf_1a}"
        );
        assert_eq!(count_joint_calls(&cal_1a, &scores_mid, &d_const, 7), 6);
        // Rung 5 is c = 0.70 (k = 14): tied block [6..14] ends at index 13 (strictly below k) -> calls exact 14.
        assert_eq!(count_joint_calls(&cal_1a, &scores_mid, &d_const, 5), 14);
        for (rung, thr) in cal_1a.thresholds.iter().enumerate() {
            if thr.target_coverage < 1.0 {
                let k = retention_count(thr.target_coverage, n);
                assert!(count_joint_calls(&cal_1a, &scores_mid, &d_const, rung) <= k);
            }
        }

        // Case 1b: w_d == 0.0 && w_m > 0.0 via non-constant d_inner inversely related to error
        // (smaller distances on errors so non-negative logistic projects w_d = 0.0 while sd_d > 0).
        let d_inv: Vec<f64> = (0..n)
            .map(|i| {
                if i < 6 {
                    0.35
                } else if i < 14 {
                    0.20 + 0.005 * (i - 6) as f64
                } else {
                    0.02
                }
            })
            .collect();
        let cal_1b = calibrate_fold(
            0,
            "lineage",
            42,
            &y,
            &train,
            3,
            "lineage",
            Some(&scores_mid),
            0,
            None,
            Some(&d_inv),
        );
        let jm_1b = cal_1b.joint_model.as_ref().unwrap();
        assert!(jm_1b.sd_distance > 0.01);
        assert_eq!(jm_1b.weight_distance, 0.0, "Case 1b must project w_d == 0");
        assert!(
            jm_1b.weight_margin > 0.1,
            "Case 1b must have w_m > 0: {jm_1b:?}"
        );
        assert_eq!(count_joint_calls(&cal_1b, &scores_mid, &d_inv, 7), 6);
        assert_eq!(count_joint_calls(&cal_1b, &scores_mid, &d_inv, 5), 14);

        // Case 2: w_d == 0.0 && w_m > 0.0 with tied block starting at index 0 ([0..14] at margin 0.45).
        // At c = 0.50 (k = 10) -> declines all (calls 0, never 14); at c = 0.70 (k = 14) -> keeps all 14.
        let scores_zero: Vec<f64> = (0..n)
            .map(|i| match i {
                0..14 => 0.95,
                14..19 => 0.45,
                _ => 0.55,
            })
            .collect();
        let cal_2 = calibrate_fold(
            0,
            "lineage",
            42,
            &y,
            &train,
            3,
            "lineage",
            Some(&scores_zero),
            0,
            None,
            Some(&d_const),
        );
        let jm_2 = cal_2.joint_model.as_ref().unwrap();
        assert_eq!(jm_2.weight_distance, 0.0);
        assert!(jm_2.weight_margin > 0.1);
        assert_eq!(count_joint_calls(&cal_2, &scores_zero, &d_const, 7), 0);
        assert_eq!(count_joint_calls(&cal_2, &scores_zero, &d_const, 5), 14);

        // Case 3: w_d > 0.0 && w_m == 0.0 (SCM-like binary scores with margin 0.50 everywhere, tied distances).
        let scores_scm: Vec<f64> = (0..n)
            .map(|i| if i < 13 || i == 19 { 1.0 } else { 0.0 })
            .collect();
        let d_tied: Vec<f64> = (0..n)
            .map(|i| match i {
                0..6 => 0.02,
                6..14 => 0.15,
                _ => 0.40,
            })
            .collect();
        let cal_3 = calibrate_fold(
            0,
            "lineage",
            42,
            &y,
            &train,
            3,
            "lineage",
            Some(&scores_scm),
            0,
            None,
            Some(&d_tied),
        );
        let jm_3 = cal_3.joint_model.as_ref().unwrap();
        assert_eq!(jm_3.weight_margin, 0.0);
        assert!(jm_3.weight_distance > 0.1);
        assert_eq!(count_joint_calls(&cal_3, &scores_scm, &d_tied, 7), 6);
        assert_eq!(count_joint_calls(&cal_3, &scores_scm, &d_tied, 5), 14);

        // Case 4: w_d > 0.0 && w_m > 0.0 with tied (margin, distance) block spanning k = 10.
        let cal_4 = calibrate_fold(
            0,
            "lineage",
            42,
            &y,
            &train,
            3,
            "lineage",
            Some(&scores_mid),
            0,
            None,
            Some(&d_tied),
        );
        let jm_4 = cal_4.joint_model.as_ref().unwrap();
        assert!(jm_4.weight_margin > 0.1);
        assert!(jm_4.weight_distance > 0.1);
        assert_eq!(count_joint_calls(&cal_4, &scores_mid, &d_tied, 7), 6);
        assert_eq!(count_joint_calls(&cal_4, &scores_mid, &d_tied, 5), 14);
    }

    #[test]
    fn study_inner_partition_records_step_down_and_lineage_fallback() {
        assert!(is_study_scheme("study-whole"));
        assert!(is_study_scheme("study-no-train"));
        assert!(!is_study_scheme("lineage"));
        assert!(!is_study_scheme("random"));
        assert!(!is_study_scheme("time"));

        // 120 samples in 12 lineages of 10, balanced 5 R / 5 S per lineage.
        let n = 120usize;
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let groups: Vec<u32> = (0..n as u32).map(|i| i / 10).collect();
        let cfg = EvalConfig {
            folds: 3,
            inner_folds: 3,
            ..Default::default()
        };

        // Layout 1: study-whole with 3 test folds (lineages 0..9) + train-only studies (lineages 9..12).
        // Every outer train fold has 2 other test study-folds + 1 train-only study group => 3 inner folds, "study".
        let tested1: Vec<usize> = (0..90).collect();
        let test_fold1: Vec<usize> = (0..90).map(|i| i / 30).collect();
        let trains1: Vec<Bits> = (0..3)
            .map(|f| Bits::from_indices(n, (0..n).filter(|&i| i >= 90 || i / 30 != f)))
            .collect();
        let sg1 = outer_study_groups(n, &trains1, &tested1, &test_fold1);
        // N25: train-only samples (90..120) must get group ID 3 (= trains.len()), NEVER 0!
        for (i, &g_id) in sg1.iter().enumerate().skip(90) {
            assert_eq!(g_id, 3, "N25: train-only sample {i} must not join fold 0");
        }
        for (f, train) in trains1.iter().enumerate() {
            let (part, k, grp) = select_inner_partition(
                "study-whole",
                &y,
                train,
                &groups,
                None,
                Some(&sg1),
                f,
                &cfg,
            );
            assert_eq!((k, grp), (3, "study"), "layout 1 fold {f}");
            assert_eq!(part, Some(sg1.as_slice()));
            let inner = inner_partition_with(&y, train, part, k, cfg.seed, f);
            // Verify zero outer study groups are split across inner folds.
            let mut seen_fold = HashMap::new();
            for i in train.iter_ones() {
                let prev = *seen_fold.entry(sg1[i]).or_insert(inner[i]);
                assert_eq!(prev, inner[i], "study group {} split on fold {f}", sg1[i]);
            }
        }

        // Layout 2: study-no-train3 (`study-*`) with 3 test folds and NO train-only study.
        // Every outer train fold has 2 study groups => steps down to k = 2, keeping "study".
        let tested2: Vec<usize> = (0..n).collect();
        let test_fold2: Vec<usize> = (0..n).map(|i| i / 40).collect();
        let trains2: Vec<Bits> = (0..3)
            .map(|f| Bits::from_indices(n, (0..n).filter(|&i| i / 40 != f)))
            .collect();
        let sg2 = outer_study_groups(n, &trains2, &tested2, &test_fold2);
        for (f, train) in trains2.iter().enumerate() {
            let (part, k, grp) = select_inner_partition(
                "study-no-train3",
                &y,
                train,
                &groups,
                None,
                Some(&sg2),
                f,
                &cfg,
            );
            assert_eq!((k, grp), (2, "study"), "layout 2 fold {f}");
            assert_eq!(part, Some(sg2.as_slice()));
        }

        // Layout 3: study-no-train2 (`study-*`) with 2 test folds and NO train-only study.
        // Every outer train fold has only 1 study group => falls back to lineage groups, k = 3, "lineage".
        let tested3: Vec<usize> = (0..n).collect();
        let test_fold3: Vec<usize> = (0..n).map(|i| i / 60).collect();
        let trains3: Vec<Bits> = (0..2)
            .map(|f| Bits::from_indices(n, (0..n).filter(|&i| i / 60 != f)))
            .collect();
        let sg3 = outer_study_groups(n, &trains3, &tested3, &test_fold3);
        for (f, train) in trains3.iter().enumerate() {
            let (part, k, grp) = select_inner_partition(
                "study-no-train2",
                &y,
                train,
                &groups,
                None,
                Some(&sg3),
                f,
                &cfg,
            );
            assert_eq!((k, grp), (3, "lineage"), "layout 3 fold {f}");
            assert_eq!(part, Some(groups.as_slice()));
        }

        // Non-study schemes: lineage -> "lineage", duplicate tuning -> "duplicate_group", ungrouped -> "random".
        let dup_tuning: Vec<u32> = (0..n as u32).map(|i| i / 2).collect();
        let (p_lin, k_lin, g_lin) = select_inner_partition(
            "lineage",
            &y,
            &trains1[0],
            &groups,
            Some(&groups),
            None,
            0,
            &cfg,
        );
        assert_eq!(
            (p_lin, k_lin, g_lin),
            (Some(groups.as_slice()), 3, "lineage")
        );
        let (p_dup, k_dup, g_dup) = select_inner_partition(
            "random",
            &y,
            &trains1[0],
            &groups,
            Some(&dup_tuning),
            None,
            0,
            &cfg,
        );
        assert_eq!(
            (p_dup, k_dup, g_dup),
            (Some(dup_tuning.as_slice()), 3, "duplicate_group")
        );
        let (p_rnd, k_rnd, g_rnd) =
            select_inner_partition("random", &y, &trains1[0], &groups, None, None, 0, &cfg);
        assert_eq!((p_rnd, k_rnd, g_rnd), (None, 3, "random"));
    }

    #[test]
    fn sketch_inputs_sha256_tracks_sources_missing_malformed_and_active_mask() {
        let is_sha256_hex = |s: &str| {
            s.len() == 64
                && s.bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        };
        let write_cache = |layout: &Layout, id: &str, hashes: &[u64]| {
            let p = species_check::sketch_path(layout, id);
            std::fs::create_dir_all(p.parent().unwrap()).unwrap();
            let gs = GenomeSketch {
                genome_id: id.to_string(),
                k: species_check::K,
                sketch_size: species_check::SKETCH,
                length: 1000,
                gc: 0.5,
                sketch: hashes.to_vec(),
            };
            std::fs::write(&p, serde_json::to_vec(&gs).unwrap()).unwrap();
        };

        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        // SYNTHETIC made-up genome-shaped ids, no real genome.
        let ids: Vec<String> = (0..5).map(|i| format!("8888.{i}")).collect();
        let sketches = [
            vec![1u64, 2, 3, 4],
            vec![1u64, 2, 3, 5],
            vec![1u64, 2, 6, 7],
            vec![10u64, 20, 30, 40],
            vec![100u64, 200, 300, 400],
        ];
        let active4 = Bits::from_indices(5, 0..4);
        let empty = Bits::zeros(5);

        // 0. Empty active mask still hashes deterministically and matches load_cohort_distances.
        let h_empty = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &empty).unwrap();
        assert!(is_sha256_hex(&h_empty));
        let d_empty = load_cohort_distances(&layout, "sp", &ids, &empty).unwrap();
        assert!(!d_empty.status.available);
        assert_eq!(
            d_empty.sketch_inputs_sha256.as_deref(),
            Some(h_empty.as_str())
        );

        // 1. Missing active genomes progression: 4 missing -> 2 missing -> 1 missing -> 0 missing.
        let h_miss4 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert!(is_sha256_hex(&h_miss4));
        let d_miss4 = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(!d_miss4.status.available);
        assert_eq!(
            d_miss4.sketch_inputs_sha256.as_deref(),
            Some(h_miss4.as_str())
        );

        write_cache(&layout, &ids[0], &sketches[0]);
        write_cache(&layout, &ids[1], &sketches[1]);
        let h_miss2 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(h_miss2, h_miss4);
        let d_miss2 = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(!d_miss2.status.available);
        assert_eq!(
            d_miss2.sketch_inputs_sha256.as_deref(),
            Some(h_miss2.as_str())
        );

        write_cache(&layout, &ids[2], &sketches[2]);
        let h_miss1_g3 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(h_miss1_g3, h_miss2);
        let d_miss1 = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(!d_miss1.status.available);
        assert_eq!(
            d_miss1.sketch_inputs_sha256.as_deref(),
            Some(h_miss1_g3.as_str())
        );

        // Which active genome is missing also changes the digest (g2 missing vs g3 missing).
        std::fs::remove_file(species_check::sketch_path(&layout, &ids[2])).unwrap();
        write_cache(&layout, &ids[3], &sketches[3]);
        let h_miss1_g2 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(h_miss1_g2, h_miss1_g3);

        write_cache(&layout, &ids[2], &sketches[2]);
        let h_all_cache = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(h_all_cache, h_miss1_g3);
        assert_ne!(h_all_cache, h_miss1_g2);
        let d_all_cache = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(d_all_cache.status.available);
        assert_eq!(
            d_all_cache.status.source.as_deref(),
            Some("species_check_cache")
        );
        assert_eq!(
            d_all_cache.sketch_inputs_sha256.as_deref(),
            Some(h_all_cache.as_str())
        );

        // Changing one cached species-check file's hash values (same genome IDs and sketch
        // length) MUST change the digest (guards F06).
        let mut altered_cache0 = sketches[0].clone();
        altered_cache0[3] = 9;
        write_cache(&layout, &ids[0], &altered_cache0);
        let h_cache_val_changed =
            cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(
            h_cache_val_changed, h_all_cache,
            "changing a cached species-check hash value with identical IDs and length must change digest"
        );
        let d_cache_val_changed = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(d_cache_val_changed.status.available);
        assert_eq!(
            d_cache_val_changed.status.source.as_deref(),
            Some("species_check_cache")
        );
        assert_eq!(
            d_cache_val_changed.sketch_inputs_sha256.as_deref(),
            Some(h_cache_val_changed.as_str())
        );
        write_cache(&layout, &ids[0], &sketches[0]);
        assert_eq!(
            cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap(),
            h_all_cache
        );

        // 2. Inactive genome (`active = 0`, index 4) changes in cache MUST NOT change the digest.
        write_cache(&layout, &ids[4], &sketches[4]);
        assert_eq!(
            cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap(),
            h_all_cache,
            "adding an inactive genome's cached sketch must not change digest"
        );
        write_cache(&layout, &ids[4], &[999u64, 1999, 2999, 3999]);
        assert_eq!(
            cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap(),
            h_all_cache,
            "modifying an inactive genome's cached sketch must not change digest"
        );

        // 3. Source change from species_check_cache to species_sketches_bin with IDENTICAL hashes
        // MUST change the digest, even when sketches.bin already exists for other active genomes.
        let bin_path = layout.species_dir("sp").join("sketches.bin");
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
            ],
        )
        .unwrap();
        let h_mix_2_2 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(h_mix_2_2, h_all_cache);
        let d_mix_2_2 = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert_eq!(
            d_mix_2_2.status.source.as_deref(),
            Some("species_sketches_bin+species_check_cache")
        );
        assert_eq!(
            d_mix_2_2.sketch_inputs_sha256.as_deref(),
            Some(h_mix_2_2.as_str())
        );

        // Move ids[2] from cache to sketches.bin with IDENTICAL hashes (still mixed source, sidecar_state=1).
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
                (ids[2].clone(), sketches[2].clone()),
            ],
        )
        .unwrap();
        let h_mix_3_1 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(
            h_mix_3_1, h_mix_2_2,
            "moving an active genome from cache to sketches.bin with identical hashes must change digest"
        );

        // Move all 4 active genomes into sketches.bin + include inactive ids[4].
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
                (ids[2].clone(), sketches[2].clone()),
                (ids[3].clone(), sketches[3].clone()),
                (ids[4].clone(), sketches[4].clone()),
            ],
        )
        .unwrap();
        let h_all_bin = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(h_all_bin, h_mix_3_1);
        assert_ne!(h_all_bin, h_all_cache);
        let d_all_bin = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert_eq!(
            d_all_bin.status.source.as_deref(),
            Some("species_sketches_bin")
        );
        assert_eq!(
            d_all_bin.sketch_inputs_sha256.as_deref(),
            Some(h_all_bin.as_str())
        );

        // Changing or removing inactive ids[4] inside sketches.bin MUST NOT change the digest.
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
                (ids[2].clone(), sketches[2].clone()),
                (ids[3].clone(), sketches[3].clone()),
                (ids[4].clone(), vec![777u64, 888, 999]),
            ],
        )
        .unwrap();
        assert_eq!(
            cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap(),
            h_all_bin,
            "modifying an inactive genome inside sketches.bin must not change digest"
        );
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
                (ids[2].clone(), sketches[2].clone()),
                (ids[3].clone(), sketches[3].clone()),
            ],
        )
        .unwrap();
        assert_eq!(
            cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap(),
            h_all_bin,
            "removing an inactive genome from sketches.bin must not change digest"
        );

        // Changing ONLY sketches.bin header `k` (same genome IDs, sketch_size, and hashes)
        // MUST change the digest (guards F14).
        write_sketches_bin(
            &bin_path,
            species_check::K + 2,
            species_check::SKETCH,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
                (ids[2].clone(), sketches[2].clone()),
                (ids[3].clone(), sketches[3].clone()),
            ],
        )
        .unwrap();
        let h_diff_k = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(
            h_diff_k, h_all_bin,
            "changing sketches.bin header k with identical IDs, sketch_size, and hashes must change digest"
        );
        let d_diff_k = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(d_diff_k.status.available);
        assert_eq!(d_diff_k.status.k, Some(species_check::K + 2));
        assert_eq!(d_diff_k.status.sketch_size, Some(species_check::SKETCH));
        assert_eq!(
            d_diff_k.sketch_inputs_sha256.as_deref(),
            Some(h_diff_k.as_str())
        );

        // Changing ONLY sketches.bin header `sketch_size` (same genome IDs, k, and hashes)
        // MUST change the digest (guards F15).
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH + 1,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
                (ids[2].clone(), sketches[2].clone()),
                (ids[3].clone(), sketches[3].clone()),
            ],
        )
        .unwrap();
        let h_diff_size = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(
            h_diff_size, h_all_bin,
            "changing sketches.bin header sketch_size with identical IDs, k, and hashes must change digest"
        );
        assert_ne!(h_diff_size, h_diff_k);
        let d_diff_size = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(d_diff_size.status.available);
        assert_eq!(d_diff_size.status.k, Some(species_check::K));
        assert_eq!(
            d_diff_size.status.sketch_size,
            Some(species_check::SKETCH + 1)
        );
        assert_eq!(
            d_diff_size.sketch_inputs_sha256.as_deref(),
            Some(h_diff_size.as_str())
        );

        // 4. Malformed sketches.bin -> distinct digest from absent, different malformed bytes, and valid bin.
        std::fs::write(&bin_path, b"BAD_SKETCH_1").unwrap();
        let h_bad1 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert!(is_sha256_hex(&h_bad1));
        assert_ne!(h_bad1, h_all_bin);
        assert_ne!(h_bad1, h_all_cache);
        assert_ne!(h_bad1, h_miss4);
        let d_bad1 = load_cohort_distances(&layout, "sp", &ids, &active4).unwrap();
        assert!(!d_bad1.status.available);
        assert_eq!(
            d_bad1.sketch_inputs_sha256.as_deref(),
            Some(h_bad1.as_str())
        );

        std::fs::write(&bin_path, b"BAD_SKETCH_2").unwrap();
        let h_bad2 = cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap();
        assert_ne!(h_bad2, h_bad1);

        // Replacing malformed sketches.bin with valid sketches.bin restores valid digest.
        write_sketches_bin(
            &bin_path,
            species_check::K,
            species_check::SKETCH,
            &[
                (ids[0].clone(), sketches[0].clone()),
                (ids[1].clone(), sketches[1].clone()),
                (ids[2].clone(), sketches[2].clone()),
                (ids[3].clone(), sketches[3].clone()),
            ],
        )
        .unwrap();
        assert_eq!(
            cohort_sketch_inputs_sha256(&layout, "sp", &ids, &active4).unwrap(),
            h_all_bin
        );

        // 5. Assigned (study-whole) record_assigned writes sketch_inputs_sha256 over active
        // (non-Unused) genomes only and leaks zero genome IDs into JSON.
        let n = 48usize;
        // SYNTHETIC made-up genome-shaped ids, no real genome.
        let sample_ids: Vec<String> = (0..n).map(|i| format!("7777.{}", 50000 + i)).collect();
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let groups: Vec<u32> = (0..n as u32).map(|i| i / 4).collect();
        let mut x = BitMatrix::with_cols(n);
        for f in 0..4 {
            let row = Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    if f == 0 {
                        y.contains(i)
                    } else {
                        (i + f) % 3 == 0
                    }
                }),
            );
            x.push_row(row.words());
        }
        // 36 active (folds 0, 1 of 12 each + 12 train-only), 12 unused.
        let roles: Vec<Role> = (0..n)
            .map(|i| match i {
                0..12 => Role::Test(0),
                12..24 => Role::Test(1),
                24..36 => Role::Train,
                _ => Role::Unused,
            })
            .collect();
        let active_assigned = Bits::from_indices(n, 0..36);
        let assigned_entries: Vec<(String, Vec<u64>)> = (0..36)
            .map(|i| {
                let base = (i as u64 / 6) * 20 + 1;
                (
                    sample_ids[i].clone(),
                    (0..10).map(|k| base + k * 2).collect(),
                )
            })
            .collect();
        let sp_assigned_bin = layout.species_dir("sp_study").join("sketches.bin");
        write_sketches_bin(
            &sp_assigned_bin,
            species_check::K,
            species_check::SKETCH,
            &assigned_entries,
        )
        .unwrap();
        let want_assigned_sha =
            cohort_sketch_inputs_sha256(&layout, "sp_study", &sample_ids, &active_assigned)
                .unwrap();
        assert!(is_sha256_hex(&want_assigned_sha));

        let cfg = EvalConfig {
            folds: 2,
            inner_folds: 2,
            ..Default::default()
        };
        let assigned_eval = super::super::eval::evaluate_assigned(
            "sp_study__drug",
            "study-whole",
            &x,
            &y,
            &groups,
            &[],
            &roles,
            2,
            &cfg,
        )
        .unwrap();
        let (res, files) = capture(|| {
            record_assigned(
                &layout,
                "sp_study__drug",
                "sp_study",
                "drug",
                "study-whole",
                &"f".repeat(64),
                &sample_ids,
                &x,
                &y,
                &groups,
                &[],
                &roles,
                2,
                &assigned_eval.tested,
                &assigned_eval.result.test_fold,
                &assigned_eval.result.learners,
                assigned_eval.min_support,
                &cfg,
                Some("a".repeat(64)),
            )
        });
        res.unwrap();
        assert_eq!(files.len(), 1);
        assert_eq!(files[0].0, "sp_study__drug.study-whole-s42.selective.json");
        let parsed_assigned: SelectiveResult = serde_json::from_str(&files[0].1).unwrap();
        assert!(parsed_assigned.distances.available);
        assert_eq!(
            parsed_assigned.sketch_inputs_sha256.as_deref(),
            Some(want_assigned_sha.as_str())
        );
        for id in &sample_ids {
            assert!(
                !files[0].1.contains(id),
                "genome id leaked in assigned selective JSON"
            );
        }
    }

    #[test]
    fn remove_dataset_outputs_removes_only_target_dataset_selective_files() {
        let dir = tempfile::tempdir().unwrap();
        let missing_dir = dir.path().join("does-not-exist");
        assert_eq!(
            remove_dataset_outputs_in(&missing_dir, "sp__amp").unwrap(),
            0
        );
        // When SINK is unset, remove_dataset_outputs is a no-op returning 0.
        assert_eq!(remove_dataset_outputs("sp__amp").unwrap(), 0);

        let should_remove = [
            "sp__amp.random-s42.selective.json",
            "sp__amp.lineage-s42.selective.json",
            "sp__amp.study-whole-s7.selective.json",
        ];
        let should_keep = [
            "sp__amp_sulbactam.random-s42.selective.json",
            "sp__amp.extra.random-s42.selective.json",
            "sp__amp..selective.json",
            "sp__amp.random-s42.selective.json.tmp",
            "sp__amp.json",
            "other__drug.random-s42.selective.json",
        ];
        for name in should_remove.iter().chain(should_keep.iter()) {
            std::fs::write(dir.path().join(name), b"{}").unwrap();
        }

        let removed = remove_dataset_outputs_in(dir.path(), "sp__amp").unwrap();
        assert_eq!(removed, should_remove.len());
        for name in &should_remove {
            assert!(
                !dir.path().join(name).exists(),
                "expected {name} to be removed"
            );
        }
        for name in &should_keep {
            assert!(
                dir.path().join(name).exists(),
                "expected unrelated file {name} to stay intact"
            );
        }

        // Calling again with no matching files left returns 0.
        assert_eq!(remove_dataset_outputs_in(dir.path(), "sp__amp").unwrap(), 0);
    }

    /// G22: an output path that is a plain file is an error, not an empty
    /// directory with 0 files removed. Only a missing path reads as 0.
    #[test]
    fn remove_dataset_outputs_errors_when_output_path_is_a_plain_file() {
        let dir = tempfile::tempdir().unwrap();
        let not_a_dir = dir.path().join("sel");
        std::fs::write(&not_a_dir, b"plain file").unwrap();
        let err = remove_dataset_outputs_in(&not_a_dir, "sp__amp")
            .expect_err("a plain file as the output directory must be an error, not Ok(0)");
        let text = format!("{err:#}");
        assert!(
            text.contains(&not_a_dir.display().to_string()),
            "the error must name the path: {text}"
        );
        assert!(not_a_dir.is_file(), "the plain file must be left alone");
    }

    /// G16: files are removed in sorted order and the first failure stops the
    /// run. Entries are created on disk in `z`, `a`, `m` order so neither
    /// creation order nor reverse creation order is sorted (`a`, `m`, `z`).
    /// `a` sorts before the directory `m` named like a selective file, so it
    /// is already gone when the error hits; `z` sorts after it and stays.
    /// Dropping the sort, reversing the order, or skipping the error leaves
    /// the wrong set on disk.
    #[test]
    fn remove_dataset_outputs_removes_in_sorted_order_and_stops_at_the_bad_entry() {
        let dir = tempfile::tempdir().unwrap();
        let first = dir.path().join("sp__amp.a-s1.selective.json");
        let bad = dir.path().join("sp__amp.m-s1.selective.json");
        let last = dir.path().join("sp__amp.z-s1.selective.json");
        std::fs::write(&last, b"{}").unwrap();
        std::fs::write(&first, b"{}").unwrap();
        std::fs::create_dir(&bad).unwrap();

        let err = remove_dataset_outputs_in(dir.path(), "sp__amp")
            .expect_err("a directory named like a selective file must be an error");
        let text = format!("{err:#}");
        assert!(
            text.contains(&bad.display().to_string()),
            "the error must name the bad entry: {text}"
        );
        assert!(
            !first.exists(),
            "the file sorting before the bad entry must already be removed"
        );
        assert!(bad.is_dir(), "the bad entry must be left alone");
        assert!(
            last.exists(),
            "the file sorting after the bad entry must not be reached"
        );
    }

    /// Ruling 144, Finding 1: an unreadable output directory (mode 0300,
    /// write+execute without read) must return an error naming the directory
    /// and leave existing matching selective files intact byte for byte.
    #[cfg(unix)]
    #[test]
    fn remove_dataset_outputs_errors_on_unreadable_mode_0300_directory() {
        use std::os::unix::fs::PermissionsExt;

        struct RestoreMode {
            path: PathBuf,
            mode: u32,
        }
        impl Drop for RestoreMode {
            fn drop(&mut self) {
                let _ = std::fs::set_permissions(
                    &self.path,
                    std::fs::Permissions::from_mode(self.mode),
                );
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let sel = dir.path().join("sel");
        std::fs::create_dir(&sel).unwrap();
        let file_a = sel.join("sp__amp.a-s1.selective.json");
        let file_b = sel.join("sp__amp.b-s1.selective.json");
        let bytes_a = br#"{"file":"a"}"#;
        let bytes_b = br#"{"file":"b"}"#;
        std::fs::write(&file_a, bytes_a).unwrap();
        std::fs::write(&file_b, bytes_b).unwrap();

        let _guard = RestoreMode {
            path: sel.clone(),
            mode: 0o700,
        };
        std::fs::set_permissions(&sel, std::fs::Permissions::from_mode(0o300)).unwrap();

        if std::fs::read_dir(&sel).is_ok() {
            eprintln!("skip: mode 0300 directory is still listable (likely running as root)");
            return;
        }

        let err = remove_dataset_outputs_in(&sel, "sp__amp")
            .expect_err("an unreadable mode 0300 directory must return an error");
        let text = format!("{err:#}");
        assert!(
            text.contains(&sel.display().to_string()),
            "the error must name the unreadable directory: {text}"
        );

        std::fs::set_permissions(&sel, std::fs::Permissions::from_mode(0o700)).unwrap();
        assert_eq!(
            std::fs::read(&file_a).unwrap(),
            bytes_a,
            "first selective file must stay intact byte for byte"
        );
        assert_eq!(
            std::fs::read(&file_b).unwrap(),
            bytes_b,
            "second selective file must stay intact byte for byte"
        );
    }

    /// Ruling 144, Finding 2: symlinks matching a fallen dataset's prefix are
    /// unlinked themselves without touching or removing their target files
    /// (whether outside the output directory or belonging to another dataset).
    #[cfg(unix)]
    #[test]
    fn remove_dataset_outputs_removes_symlinks_without_touching_targets() {
        let dir = tempfile::tempdir().unwrap();
        let sel = dir.path().join("sel");
        std::fs::create_dir(&sel).unwrap();

        let outside_target = dir.path().join("outside.json");
        let outside_bytes = b"outside-sentinel";
        std::fs::write(&outside_target, outside_bytes).unwrap();

        let other_ds_target = sel.join("sp__gen.study-s1.selective.json");
        let other_ds_bytes = b"other-dataset-sentinel";
        std::fs::write(&other_ds_target, other_ds_bytes).unwrap();

        let link_out = sel.join("sp__amp.linkout-s1.selective.json");
        let link_other = sel.join("sp__amp.linkother-s1.selective.json");
        std::os::unix::fs::symlink(&outside_target, &link_out).unwrap();
        std::os::unix::fs::symlink(&other_ds_target, &link_other).unwrap();

        let removed = remove_dataset_outputs_in(&sel, "sp__amp").unwrap();
        assert_eq!(removed, 2);

        assert_eq!(
            std::fs::symlink_metadata(&link_out).unwrap_err().kind(),
            std::io::ErrorKind::NotFound,
            "symlink pointing outside output directory must be removed"
        );
        assert_eq!(
            std::fs::symlink_metadata(&link_other).unwrap_err().kind(),
            std::io::ErrorKind::NotFound,
            "symlink pointing to another dataset must be removed"
        );
        assert_eq!(
            std::fs::read(&outside_target).unwrap(),
            outside_bytes,
            "outside symlink target must stay intact byte for byte"
        );
        assert_eq!(
            std::fs::read(&other_ds_target).unwrap(),
            other_ds_bytes,
            "other dataset symlink target must stay intact byte for byte"
        );
    }

    #[test]
    fn unreadable_sketches_bin_directory_keeps_distances_and_policies_unavailable() {
        // SYNTHETIC made-up cohort, no real genome.
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let n = 40usize;
        let sample_ids: Vec<String> = (0..n).map(|i| format!("syn{i:03}")).collect();
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        let groups: Vec<u32> = (0..n as u32).map(|i| i / 4).collect();
        let mut x = BitMatrix::with_cols(n);
        for f in 0..4 {
            let row = Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    if f == 0 {
                        y.contains(i)
                    } else {
                        (i + f) % 3 == 0
                    }
                }),
            );
            x.push_row(row.words());
        }

        // Populate a valid species-check cached sketch for EVERY active genome.
        for (i, id) in sample_ids.iter().enumerate() {
            let p = species_check::sketch_path(&layout, id);
            std::fs::create_dir_all(p.parent().unwrap()).unwrap();
            let base = (groups[i] as u64) * 100 + (i as u64 % 4) * 3 + 1;
            let gs = GenomeSketch {
                genome_id: id.clone(),
                k: species_check::K,
                sketch_size: species_check::SKETCH,
                length: 1000,
                gc: 0.5,
                sketch: (0..12).map(|j| base + j * 5).collect(),
            };
            std::fs::write(&p, serde_json::to_vec(&gs).unwrap()).unwrap();
        }

        // Sanity check: when sketches.bin is absent (NotFound), the cache makes distances available.
        let all = Bits::ones(n);
        let d_cache = load_cohort_distances(&layout, "sp_unreadable", &sample_ids, &all).unwrap();
        assert!(d_cache.status.available);
        assert_eq!(
            d_cache.status.source.as_deref(),
            Some("species_check_cache")
        );
        let h_cache = d_cache.sketch_inputs_sha256.clone().unwrap();

        // Create a DIRECTORY at species/sp_unreadable/sketches.bin so std::fs::read fails
        // with a non-NotFound I/O error while every active genome still has a valid cache file
        // (guards F12: must NOT silently fall back to cache).
        let sidecar = layout.species_dir("sp_unreadable").join("sketches.bin");
        std::fs::create_dir_all(&sidecar).unwrap();

        let d_unreadable =
            load_cohort_distances(&layout, "sp_unreadable", &sample_ids, &all).unwrap();
        assert!(
            !d_unreadable.status.available,
            "unreadable sketches.bin directory must keep distances unavailable, not fall back to cache"
        );
        assert!(d_unreadable.matrix.is_none());
        assert!(d_unreadable.status.source.is_none());
        let reason = d_unreadable.status.unavailable_reason.as_deref().unwrap();
        assert!(
            reason.contains("unreadable") || reason.contains("malformed"),
            "unexpected unavailable reason: {reason}"
        );
        assert_ne!(
            d_unreadable.sketch_inputs_sha256.as_deref(),
            Some(h_cache.as_str()),
            "unreadable sketches.bin directory must hash differently from cache-only run"
        );

        // Verify at the record/policy level: distance-dependent policies stay unavailable
        // (10 of 20 learner-policy pairs available, not 20 of 20).
        let cfg = EvalConfig {
            folds: 2,
            inner_folds: 2,
            ..Default::default()
        };
        let eval_out = super::super::eval::evaluate(
            "sp_unreadable__drug",
            &x,
            &y,
            &groups,
            &[],
            2,
            None,
            &cfg,
        )
        .unwrap();
        let (res, files) = capture(|| {
            record_drawn(
                &layout,
                "sp_unreadable__drug",
                "sp_unreadable",
                "drug",
                &sample_ids,
                &x,
                &y,
                &groups,
                &[],
                2,
                &cfg,
                &eval_out.splits,
                Some("b".repeat(64)),
            )
        });
        res.unwrap();
        assert_eq!(files.len(), 2);
        for (fname, json_text) in &files {
            let parsed: SelectiveResult = serde_json::from_str(json_text).unwrap();
            assert!(
                !parsed.distances.available,
                "{fname}: distances must stay unavailable when sketches.bin is an unreadable directory"
            );
            assert!(parsed.distances.source.is_none());
            assert_eq!(
                parsed.sketch_inputs_sha256,
                d_unreadable.sketch_inputs_sha256
            );
            assert_eq!(parsed.learners.len(), LEARNERS.len());
            let mut total_policies = 0usize;
            let mut available_policies = 0usize;
            for lr in &parsed.learners {
                for pol in &lr.policies {
                    total_policies += 1;
                    if pol.available {
                        available_policies += 1;
                    }
                    let want_avail =
                        matches!(pol.policy.as_str(), "outcome_blind" | "score_margin");
                    assert_eq!(
                        pol.available, want_avail,
                        "{fname}/{}/{}: unexpected availability",
                        lr.learner, pol.policy
                    );
                }
            }
            assert_eq!(total_policies, 20);
            assert_eq!(
                available_policies, 10,
                "{fname}: expected 10 of 20 policies available (distance policies unavailable)"
            );
            for id in &sample_ids {
                assert!(
                    !json_text.contains(id),
                    "{fname}: genome id leaked into selective JSON"
                );
            }
        }
    }

    #[test]
    fn wave8d_platt_prior_odds_asymmetric_cost_and_lswc_invariants_and_zero_leakage() {
        // 1. Asymmetric cost thresholds: 3:1 -> 0.25, 5:1 -> 1/6.
        assert!((asymmetric_cost_threshold(PRIMARY_CLINICAL_COST_RATIO) - 0.25).abs() < 1e-12);
        assert!((asymmetric_cost_threshold(HIGH_ACUITY_COST_RATIO) - (1.0 / 6.0)).abs() < 1e-12);
        assert!(clinical_decision(0.25, PRIMARY_CLINICAL_COST_RATIO));
        assert!(!clinical_decision(0.249, PRIMARY_CLINICAL_COST_RATIO));
        assert!(clinical_decision(0.17, HIGH_ACUITY_COST_RATIO));
        assert!(mash_deferral_disabled_for_learner("gbt"));
        assert!(mash_deferral_disabled_for_learner("rf"));
        assert!(mash_deferral_disabled_for_learner("lasso"));
        assert!(!mash_deferral_disabled_for_learner("scm"));
        assert_eq!(clinical_calibration_config(), None);
        let cc_cfg = ClinicalCalibrationConfig {
            target_prior: Some(0.15),
            cost_ratio: PRIMARY_CLINICAL_COST_RATIO,
            fixed_temp_lswc: true,
        };
        with_clinical_calibration(cc_cfg, || {
            assert_eq!(clinical_calibration_config(), Some(cc_cfg));
        });
        assert_eq!(clinical_calibration_config(), None);

        // 2. Bayes prior-odds identity & exact formula invariant.
        for &p in &[0.05, 0.25, 0.5, 0.8, 0.95] {
            assert!((prior_odds_shift(p, 0.42, 0.42) - p).abs() < 1e-12);
            let shifted = prior_odds_shift(p, 0.50, 0.10);
            let expected_odds = (p / (1.0 - p)) * (0.10 / 0.90) / (0.50 / 0.50);
            let expected_p = expected_odds / (1.0 + expected_odds);
            assert!((shifted - expected_p).abs() < 1e-12);
            assert!(shifted < p);
        }

        // 3. PlattScaler fit on miscalibrated synthetic logits improves Brier + is fold-isolated.
        let mut train_scores = Vec::new();
        let mut train_labels = Vec::new();
        let mut test_scores = Vec::new();
        let mut test_labels = Vec::new();
        use rand::{Rng, SeedableRng};
        let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(8084);
        for i in 0..800 {
            let z: f64 = rng.random_range(-4.0..4.0);
            let true_p = sigmoid(0.45 * z - 0.30);
            let y = rng.random_bool(true_p);
            let raw_p = sigmoid(z);
            if i < 500 {
                train_scores.push(raw_p);
                train_labels.push(y);
            } else {
                test_scores.push(raw_p);
                test_labels.push(y);
            }
        }
        let scaler_a = PlattScaler::fit(&train_scores, &train_labels);
        assert!(scaler_a.slope > 0.2 && scaler_a.slope < 0.8);
        let brier_raw: f64 = test_scores
            .iter()
            .zip(&test_labels)
            .map(|(&p, &y)| {
                let d = p - (y as u8 as f64);
                d * d
            })
            .sum::<f64>()
            / test_scores.len() as f64;
        let brier_cal: f64 = test_scores
            .iter()
            .zip(&test_labels)
            .map(|(&p, &y)| {
                let d = scaler_a.transform(p) - (y as u8 as f64);
                d * d
            })
            .sum::<f64>()
            / test_scores.len() as f64;
        assert!(brier_cal < brier_raw);

        // 4. LSWC weighted quantile matches unweighted finite-sample quantile when weights = 1.
        let nc = vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9];
        let ones = vec![1.0; nc.len()];
        assert_eq!(
            lswc_conformal_quantile(&nc, &ones, 0.10, 1.0),
            conformal_quantile(&nc, 0.10)
        );
        // Upweighting high-error tail raises or maintains the weighted quantile.
        let heavy_tail = vec![0.2, 0.2, 0.2, 0.2, 0.2, 2.0, 2.0, 2.0, 2.0];
        let q_heavy = lswc_conformal_quantile(&nc, &heavy_tail, 0.20, 1.0).unwrap();
        let q_base = lswc_conformal_quantile(&nc, &ones, 0.20, 1.0).unwrap();
        assert!(q_heavy >= q_base);

        // 5. Gate 4 Outer-Label Poisoning Proof: training-only PlattScaler + LSWC thresholds
        // are bit-for-bit invariant (`max_abs_diff == 0.0`) when test labels/scores are poisoned.
        let mut all_scores = train_scores.clone();
        all_scores.extend_from_slice(&test_scores);
        let mut all_labels = train_labels.clone();
        all_labels.extend_from_slice(&test_labels);
        let mut poisoned_scores = all_scores.clone();
        let mut poisoned_labels = all_labels.clone();
        for i in 500..800 {
            poisoned_scores[i] = 999.0;
            poisoned_labels[i] = !poisoned_labels[i];
        }
        let scaler_b = PlattScaler::fit(&poisoned_scores[..500], &poisoned_labels[..500]);
        assert_eq!(scaler_a.state_fingerprint(), scaler_b.state_fingerprint());
        let max_diff = test_scores
            .iter()
            .map(|&p| {
                (scaler_a.transform_target_prior(p, 0.15)
                    - scaler_b.transform_target_prior(p, 0.15))
                .abs()
            })
            .fold(0.0f64, f64::max);
        assert_eq!(max_diff, 0.0);
    }

    #[test]
    fn area4b_v2_nonempty_mondrian_guard_class_quantiles_and_zero_test_label_dependence() {
        // 1. Opt-in toggle defaults to false so rev14 outputs stay untouched unless enabled.
        assert!(!conformal_v2_nonempty_enabled());
        with_conformal_v2_nonempty(true, || {
            assert!(conformal_v2_nonempty_enabled());
        });
        assert!(!conformal_v2_nonempty_enabled());

        // 2. Pure set guard maps {} -> {R, S} while preserving {R}, {S}, and {R, S} verbatim.
        assert_eq!(apply_nonempty_conformal_guard(false, false), (true, true));
        assert_eq!(apply_nonempty_conformal_guard(true, false), (true, false));
        assert_eq!(apply_nonempty_conformal_guard(false, true), (false, true));
        assert_eq!(apply_nonempty_conformal_guard(true, true), (true, true));

        // 3. CallTally::record_conformal_nonempty converts legacy empty sets into conformal_both
        // and guarantees conformal_empty == 0 under extreme shift where q_r + q_s < 1.
        let mut legacy = CallTally::default();
        let mut guarded = CallTally::default();
        let cases = [
            (true, 0.90),  // {R}
            (false, 0.10), // {S}
            (true, 0.50),  // raw {} under q_r = 0.20, q_s = 0.20
            (false, 0.45), // raw {} under q_r = 0.20, q_s = 0.20
        ];
        for &(truth_r, s) in &cases {
            let raw_r = (1.0 - s) <= 0.20;
            let raw_s = s <= 0.20;
            legacy.record_conformal(truth_r, raw_r, raw_s);
            guarded.record_conformal_nonempty(truth_r, raw_r, raw_s);
        }
        let acc_legacy = legacy.finish(true);
        let acc_guarded = guarded.finish(true);
        assert_eq!(acc_legacy.abstain_reasons.conformal_empty, 2);
        assert_eq!(acc_guarded.abstain_reasons.conformal_empty, 0);
        assert_eq!(acc_guarded.abstain_reasons.conformal_both, 2);
        assert_eq!(acc_guarded.called, acc_legacy.called);
        assert_eq!(acc_guarded.tp, acc_legacy.tp);
        assert_eq!(acc_guarded.tn, acc_legacy.tn);
        // Guarded set coverage strictly improves when empty sets become {R, S}.
        assert!(
            acc_guarded
                .set_true_label_coverage
                .as_ref()
                .unwrap()
                .rate
                .unwrap()
                > acc_legacy
                    .set_true_label_coverage
                    .as_ref()
                    .unwrap()
                    .rate
                    .unwrap()
        );

        // 4. NonEmptyMondrianCalibrator: well-separated training fold gives tight q_r + q_s < 1,
        // forcing empty raw sets on shifted mid-range test scores (0.40..0.60), yet empty_rate == 0.0.
        let mut train_scores = Vec::new();
        let mut train_labels = Vec::new();
        for i in 0..100 {
            // Resistant training scores tightly clustered near [0.85, 0.99]
            train_scores.push(0.85 + 0.0014 * i as f64);
            train_labels.push(true);
            // Susceptible training scores tightly clustered near [0.01, 0.15]
            train_scores.push(0.01 + 0.0014 * i as f64);
            train_labels.push(false);
        }
        let cal = NonEmptyMondrianCalibrator::fit(&train_scores, &train_labels);

        // Verify class-conditional quantiles match exact finite-sample conformal_quantile on nc_r/nc_s.
        let (q_r_sym, q_s_sym) = cal.thresholds(0.10, 0.10).unwrap();
        assert_eq!(q_r_sym, conformal_quantile(&cal.nc_r, 0.10));
        assert_eq!(q_s_sym, conformal_quantile(&cal.nc_s, 0.10));
        assert!(
            q_r_sym.unwrap() + q_s_sym.unwrap() < 0.8,
            "expected tight training quantiles with q_r + q_s < 1 so raw mid-range test scores produce empty sets"
        );

        // Asymmetric clinical preset (alpha_r=0.05, alpha_s=0.10) raises or preserves q_r while keeping q_s equal.
        let (q_r_asym, q_s_asym) = cal
            .thresholds(CONFORMAL_V2_ASYM_ALPHA_R, CONFORMAL_V2_ASYM_ALPHA_S)
            .unwrap();
        assert!(q_r_asym.unwrap() >= q_r_sym.unwrap());
        assert_eq!(q_s_asym, q_s_sym);

        // Extreme shift test batch concentrated in the middle (0.40..0.60) + extremes.
        let test_scores: Vec<f64> = (0..40)
            .map(|i| match i % 4 {
                0 => 0.45,
                1 => 0.50,
                2 => 0.55,
                _ => {
                    if i % 8 == 3 {
                        0.95
                    } else {
                        0.05
                    }
                }
            })
            .collect();
        let test_labels: Vec<bool> = (0..40).map(|i| i % 2 == 0).collect();

        // Confirm raw unguarded sets WOULD have produced empties on this shifted test batch.
        let raw_empties = test_scores
            .iter()
            .filter(|&&s| {
                let p = cal.platt.transform(s);
                let rr = q_r_sym.is_none_or(|q| (1.0 - p) <= q + 1e-15);
                let rs = q_s_sym.is_none_or(|q| p <= q + 1e-15);
                !rr && !rs
            })
            .count();
        assert!(
            raw_empties > 0,
            "expected shifted test scores to trigger raw empty sets"
        );

        let summ_sym = cal
            .evaluate(&test_scores, &test_labels, ConformalV2Preset::Symmetric)
            .unwrap();
        assert_eq!(summ_sym.empty_rate, 0.0);
        assert!((summ_sym.singleton_rate + summ_sym.abstain_rate - 1.0).abs() < 1e-12);
        assert!(summ_sym.abstain_rate >= raw_empties as f64 / test_scores.len() as f64 - 1e-12);

        let summ_asym = cal
            .evaluate(
                &test_scores,
                &test_labels,
                ConformalV2Preset::AsymmetricClinical,
            )
            .unwrap();
        assert_eq!(summ_asym.empty_rate, 0.0);
        assert_eq!(summ_asym.alpha_r, 0.05);
        assert_eq!(summ_asym.alpha_s, 0.10);

        // 5. Zero test-label dependence (bit-for-bit outer-label poisoning proof):
        // Poisoning outer test labels/scores leaves calibrator state and predicted sets bit-for-bit identical.
        let mut all_scores = train_scores.clone();
        all_scores.extend_from_slice(&test_scores);
        let mut all_labels = train_labels.clone();
        all_labels.extend_from_slice(&test_labels);

        let mut poisoned_scores = all_scores.clone();
        let mut poisoned_labels = all_labels.clone();
        for i in train_scores.len()..all_scores.len() {
            poisoned_scores[i] = 999.0;
            poisoned_labels[i] = !poisoned_labels[i];
        }
        let cal_poison = NonEmptyMondrianCalibrator::fit(
            &poisoned_scores[..train_scores.len()],
            &poisoned_labels[..train_labels.len()],
        );
        assert_eq!(cal.state_fingerprint(), cal_poison.state_fingerprint());
        assert_eq!(
            cal.thresholds(0.05, 0.10).unwrap(),
            cal_poison.thresholds(0.05, 0.10).unwrap()
        );
        for &s in &test_scores {
            assert_eq!(
                cal.predict_set(s, 0.10, 0.10).unwrap(),
                cal_poison.predict_set(s, 0.10, 0.10).unwrap()
            );
            assert_eq!(
                cal.predict_set(s, 0.05, 0.10).unwrap(),
                cal_poison.predict_set(s, 0.05, 0.10).unwrap()
            );
        }
    }
}
