//! Opt-in `grm learn --exp-bundle-report` orchestration and standalone
//! `grm bundle-report` CLI execution.
//!
//! Nothing here fits or alters any rev14 model, score, feature order, or
//! dataset report. Every [BundleDictionary] is fixed from the matrix, stable
//! feature names, and reference mask **before** any model display is inspected.

use super::{
    BANDS, BundleDictionary, BundleReport, TieSensitivitySummary, tie_sensitivity_summary,
};
use crate::analysis::EVALUATION_REVISION;
use crate::bits::{self, BitMatrix, Bits};
use crate::dna::KmerSpace;
use crate::layout::{ensure_parent, remove_if_present};
use crate::learn::eval::{
    self, EvalConfig, FinalModels, FoldSplit, LEARNERS, Role, SplitBundleReport, SplitResult,
};
use crate::learn::fold_masks;
use crate::learn::tie::{self, TieRule, TraceSplits};
use crate::matrix::{Dataset, FeatureMatrix};
use anyhow::{Context, Result, bail, ensure};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

/// Top-level JSON format identifier for `grm learn --exp-bundle-report` files.
pub const FORMAT: &str = "grm-bundle-report-v1";

/// Top-level JSON format identifier for standalone `grm bundle-report` outputs.
pub const STANDALONE_FORMAT: &str = "grm-bundle-report-standalone-v1";

/// Default near-tie identifiability band for `--exp-bundle-band` and standalone specs.
pub const DEFAULT_BAND: f64 = 0.95;

/// Upper bound (4096) on prespecified tied partition classes for pairwise
/// near-group clustering inside `grm learn --exp-bundle-report`.
///
/// When `x.rows <= TIED_UNIVERSE_CAP`, all matrix rows enter the tied universe
/// (`tied_universe_policy = "all_features"`, `exact_twin_filter_active = false`).
/// When `x.rows > TIED_UNIVERSE_CAP`, rows without an exact twin are excluded
/// (`exact_twin_filter_active = true`): if at most 4096 exact-twin classes
/// remain they form the tied universe (`"exact_ties_only"`), otherwise the tied
/// universe is left empty (`"empty_above_cap"`). Exact bundles, near peers,
/// neighborhoods, and all-name overlap scores still cover every matrix row.
pub const TIED_UNIVERSE_CAP: usize = 4096;

/// Drawn split schemes written by `grm learn --exp-bundle-report`.
pub const DRAWN_SCHEMES: [&str; 3] = ["random", "lineage", "final"];

/// Settings for an active `grm learn --exp-bundle-report` run.
#[derive(Clone, Debug, PartialEq)]
pub struct LearnBundleConfig {
    pub out_dir: PathBuf,
    pub band: f64,
    pub tie_check: bool,
}

thread_local! {
    static LEARN_CONFIG: RefCell<Option<LearnBundleConfig>> = const { RefCell::new(None) };
    static ACTIVE_SEED: RefCell<Option<u64>> = const { RefCell::new(None) };
}

/// RAII guard that keeps a `grm learn --exp-bundle-report` configuration active
/// on the current thread and restores the previous state on drop.
pub struct LearnBundleGuard {
    prev: Option<LearnBundleConfig>,
    prev_seed: Option<u64>,
}

impl Drop for LearnBundleGuard {
    fn drop(&mut self) {
        LEARN_CONFIG.with(|cell| {
            *cell.borrow_mut() = self.prev.take();
        });
        ACTIVE_SEED.with(|cell| {
            *cell.borrow_mut() = self.prev_seed.take();
        });
    }
}

/// Validates a near-tie band value against [`BANDS`].
pub fn validate_band(band: f64) -> Result<f64> {
    ensure!(
        BANDS.contains(&band),
        "unknown near-tie band {band}; expected one of 0.975, 0.95, 0.90, 0.85"
    );
    Ok(band)
}

/// Activates opt-in bundle reporting on the current thread for `grm learn`.
pub fn install_learn_config(cfg: LearnBundleConfig) -> Result<LearnBundleGuard> {
    validate_band(cfg.band)?;
    std::fs::create_dir_all(&cfg.out_dir)
        .with_context(|| format!("create {}", cfg.out_dir.display()))?;
    let prev = LEARN_CONFIG.with(|cell| cell.borrow_mut().replace(cfg));
    let prev_seed = ACTIVE_SEED.with(|cell| cell.borrow_mut().take());
    Ok(LearnBundleGuard { prev, prev_seed })
}

/// Records the active evaluation seed on this thread for scoped bundle cleanup
/// when a [`LearnBundleConfig`] is installed.
pub fn set_active_seed(seed: u64) {
    if enabled() {
        ACTIVE_SEED.with(|cell| {
            *cell.borrow_mut() = Some(seed);
        });
    }
}

fn active_seed() -> u64 {
    ACTIVE_SEED
        .with(|cell| *cell.borrow())
        .unwrap_or_else(|| EvalConfig::default().seed)
}

/// Active `grm learn --exp-bundle-report` configuration on this thread, if any.
pub fn learn_config() -> Option<LearnBundleConfig> {
    LEARN_CONFIG.with(|cell| cell.borrow().clone())
}

/// Whether `grm learn --exp-bundle-report` is active on this thread.
pub fn enabled() -> bool {
    LEARN_CONFIG.with(|cell| cell.borrow().is_some())
}

/// Output filename for one dataset, split scheme, and evaluation seed.
pub fn file_name(dataset: &str, scheme: &str, seed: u64) -> String {
    format!("{dataset}.{scheme}-s{seed}.bundles.json")
}

/// Output filename for one `--fold-file` split, suffixed with a short prefix of
/// `fold_file_sha256` so two fold files sharing a scheme name (or naming a
/// scheme `random`, `lineage`, or `final`) never overwrite each other.
pub fn assigned_file_name(
    dataset: &str,
    scheme: &str,
    seed: u64,
    fold_file_sha256: &str,
) -> String {
    let tag: String = fold_file_sha256.chars().take(12).collect();
    format!("{dataset}.{scheme}-s{seed}-f{tag}.bundles.json")
}

#[derive(Clone, Copy)]
struct DrawnProvenance<'a> {
    companion_report_sha256: &'a str,
    screened_features: usize,
    min_support: usize,
}

fn check_drawn_outputs(
    dir: &Path,
    dataset: &str,
    seed: u64,
    schemes: &[&str],
    provenance: Option<DrawnProvenance<'_>>,
) -> bool {
    if schemes.is_empty() {
        return false;
    }
    let active_cfg = learn_config();
    schemes.iter().all(|&scheme| {
        let path = dir.join(file_name(dataset, scheme, seed));
        let Ok(bytes) = std::fs::read(&path) else {
            return false;
        };
        let Ok(val) = serde_json::from_slice::<serde_json::Value>(&bytes) else {
            return false;
        };
        let base_ok = val["format"].as_str() == Some(FORMAT)
            && val["evaluation_revision"].as_u64() == Some(u64::from(EVALUATION_REVISION))
            && val["dataset"].as_str() == Some(dataset)
            && val["scheme"].as_str() == Some(scheme)
            && val["seed"].as_u64() == Some(seed)
            && val["learner_seed"].is_null()
            && val["tie_rule"].as_str() == Some("float")
            && val["fold_file_sha256"].is_null()
            && val["learners"].is_array();
        if !base_ok {
            return false;
        }
        if let Some(prov) = provenance
            && (val["companion_report_sha256"].as_str() != Some(prov.companion_report_sha256)
                || val["screened_features"].as_u64() != Some(prov.screened_features as u64)
                || val["min_support"].as_u64() != Some(prov.min_support as u64))
        {
            return false;
        }
        let Some(cfg) = &active_cfg else {
            return true;
        };
        if val["identifiability_band"].as_f64() != Some(cfg.band) {
            return false;
        }
        scheme == "final" || val["tie_sensitivity_summary"].is_object() == cfg.tie_check
    })
}

/// Checks whether drawn split bundle reports for all `schemes` already exist in
/// `dir`, parse as valid [`DatasetBundleReport`] JSON for `(dataset, seed)`,
/// and match the active [`LearnBundleConfig`] (if one is installed on this
/// thread).
///
/// For resume cache validation against a specific companion report and run
/// settings, use [`outputs_exist_drawn_matching`].
pub fn outputs_exist_drawn(dir: &Path, dataset: &str, seed: u64, schemes: &[&str]) -> bool {
    check_drawn_outputs(dir, dataset, seed, schemes, None)
}

/// Checks whether drawn split bundle reports for all `schemes` already exist in
/// `dir`, parse as valid [`DatasetBundleReport`] JSON for `(dataset, seed)`,
/// match the active [`LearnBundleConfig`] (if one is installed on this thread),
/// and match the current run's `companion_report_sha256`, `screened_features`,
/// and `min_support`.
pub fn outputs_exist_drawn_matching(
    dir: &Path,
    dataset: &str,
    seed: u64,
    schemes: &[&str],
    companion_report_sha256: &str,
    screened_features: usize,
    min_support: usize,
) -> bool {
    set_active_seed(seed);
    check_drawn_outputs(
        dir,
        dataset,
        seed,
        schemes,
        Some(DrawnProvenance {
            companion_report_sha256,
            screened_features,
            min_support,
        }),
    )
}

fn is_writer_bundle_report(
    path: &Path,
    dataset: &str,
    scheme: &str,
    seed: u64,
    expected_fold_sha: Option<&str>,
) -> Result<bool> {
    let meta = match std::fs::symlink_metadata(path) {
        Ok(m) => m,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(e) => return Err(e).with_context(|| format!("stat {}", path.display())),
    };
    if !meta.file_type().is_file() {
        return Ok(false);
    }
    let bytes = match std::fs::read(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(e) => return Err(e).with_context(|| format!("read {}", path.display())),
    };
    let Ok(val) = serde_json::from_slice::<serde_json::Value>(&bytes) else {
        return Ok(false);
    };
    let fold_sha_matches = match expected_fold_sha {
        Some(sha) => val["fold_file_sha256"].as_str() == Some(sha),
        None => val["fold_file_sha256"].is_null(),
    };
    Ok(val["format"].as_str() == Some(FORMAT)
        && val["dataset"].as_str() == Some(dataset)
        && val["scheme"].as_str() == Some(scheme)
        && val["seed"].as_u64() == Some(seed)
        && fold_sha_matches)
}

/// Removes only drawn bundle-report files in `dir` matching exact
/// `file_name(dataset, scheme, seed)` for `schemes`, after verifying each file
/// parses as JSON with `format == FORMAT`, matching `(dataset, scheme, seed)`,
/// and a null `fold_file_sha256`.
///
/// Preserves other seeds' bundles, `--fold-file` bundles, standalone outputs,
/// non-matching JSON, and unrelated files.
pub fn remove_dataset_outputs_for(
    dir: &Path,
    dataset: &str,
    seed: u64,
    schemes: &[&str],
) -> Result<usize> {
    match std::fs::metadata(dir) {
        Ok(meta) if meta.is_dir() => {}
        Ok(_) => bail!("{} is not a directory", dir.display()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(0),
        Err(e) => return Err(e).with_context(|| format!("stat {}", dir.display())),
    }
    let unique_schemes: BTreeSet<&str> = schemes.iter().copied().collect();
    let mut removed = 0usize;
    for scheme in unique_schemes {
        let path = dir.join(file_name(dataset, scheme, seed));
        if is_writer_bundle_report(&path, dataset, scheme, seed, None)?
            && remove_if_present(&path).with_context(|| format!("remove {}", path.display()))?
        {
            removed += 1;
        }
    }
    Ok(removed)
}

/// Removes the exact `--fold-file` bundle-report file matching
/// `assigned_file_name(dataset, scheme, seed, fold_file_sha256)` in `dir` only
/// after verifying its JSON has `format == FORMAT` and matching
/// `(dataset, scheme, seed, fold_file_sha256)`.
pub fn remove_assigned_output(
    dir: &Path,
    dataset: &str,
    scheme: &str,
    seed: u64,
    fold_file_sha256: &str,
) -> Result<bool> {
    match std::fs::metadata(dir) {
        Ok(meta) if meta.is_dir() => {}
        Ok(_) => bail!("{} is not a directory", dir.display()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(e) => return Err(e).with_context(|| format!("stat {}", dir.display())),
    }
    let path = dir.join(assigned_file_name(dataset, scheme, seed, fold_file_sha256));
    if is_writer_bundle_report(&path, dataset, scheme, seed, Some(fold_file_sha256))? {
        remove_if_present(&path).with_context(|| format!("remove {}", path.display()))
    } else {
        Ok(false)
    }
}

/// Removes only this run's drawn bundle-report outputs (`random`, `lineage`,
/// `final`) for `(dataset, seed)` from `dir`, verifying `format == FORMAT` and
/// matching metadata before deleting each file.
pub fn remove_dataset_outputs_for_seed(dir: &Path, dataset: &str, seed: u64) -> Result<usize> {
    remove_dataset_outputs_for(dir, dataset, seed, &DRAWN_SCHEMES)
}

/// Removes only this run's drawn bundle-report outputs (`random`, `lineage`,
/// `final`) for `dataset` at the active evaluation seed (defaulting to
/// `EvalConfig::default().seed` when no run seed was recorded) from `dir`,
/// verifying `format == FORMAT` and matching metadata before deleting each
/// file.
pub fn remove_dataset_outputs(dir: &Path, dataset: &str) -> Result<usize> {
    remove_dataset_outputs_for_seed(dir, dataset, active_seed())
}

/// Stable, unique, permutation-invariant canonical k-mer name for each row of
/// `ds`: the lexicographically smallest canonical k-mer among all species
/// patterns collapsed into that dataset feature. Reads no label or model.
pub fn dataset_feature_names(matrix: &FeatureMatrix, ds: &Dataset) -> Result<Vec<String>> {
    let space = KmerSpace::new(matrix.summary.k);
    let mut names = Vec::with_capacity(ds.n_features());
    for f in 0..ds.n_features() {
        let mut min_kmer: Option<u64> = None;
        for &p in ds.patterns_of(f) {
            for &mixed in matrix.kmers_of(p as usize) {
                let canonical = space.unmix(mixed);
                min_kmer = Some(match min_kmer {
                    Some(cur) => cur.min(canonical),
                    None => canonical,
                });
            }
        }
        let kmer = min_kmer
            .with_context(|| format!("dataset feature {f} has no k-mers in the species matrix"))?;
        names.push(space.decode(kmer));
    }
    Ok(names)
}

/// Returns `true` when `tied_universe_policy` indicates the `> TIED_UNIVERSE_CAP`
/// (4096) exact-twin filter excluded rows without an exact twin from the
/// prespecified tied universe.
pub fn is_exact_twin_filter_active(tied_universe_policy: &str) -> bool {
    tied_universe_policy != "all_features"
}

/// Label-free, permutation-invariant tied-universe selection fixed purely from
/// `(x, fit, off_sample)` before any model is fitted or inspected.
///
/// Above [`TIED_UNIVERSE_CAP`] (4096) rows, the exact-twin filter activates and
/// restricts the tied universe to rows belonging to an exact-twin class of size
/// greater than 1 (`"exact_ties_only"`), or an empty universe if more than 4096
/// exact-twin classes exist (`"empty_above_cap"`).
pub fn prespecified_tied_universe(
    x: &BitMatrix,
    fit: &Bits,
    off_sample: usize,
) -> (Vec<u32>, &'static str) {
    if x.rows <= TIED_UNIVERSE_CAP {
        return ((0..x.rows as u32).collect(), "all_features");
    }
    let mut groups: FxHashMap<Bits, Vec<u32>> = FxHashMap::default();
    for i in 0..x.rows {
        let key = tie::oriented_partition(fit, x.row(i), off_sample);
        groups.entry(key).or_default().push(i as u32);
    }
    let tied_groups: Vec<Vec<u32>> = groups.into_values().filter(|g| g.len() > 1).collect();
    if tied_groups.len() <= TIED_UNIVERSE_CAP {
        let mut rows: Vec<u32> = tied_groups.into_iter().flatten().collect();
        rows.sort_unstable();
        (rows, "exact_ties_only")
    } else {
        (Vec::new(), "empty_above_cap")
    }
}

/// Label-free dictionary inputs fixed from the dataset matrix and mask before
/// any learner is fitted or inspected.
pub struct PreparedDictionaryInputs {
    pub names: Vec<String>,
    pub fit: Bits,
    pub off_sample: usize,
    pub tied: Vec<u32>,
    pub tied_universe_policy: &'static str,
    pub exact_twin_filter_active: bool,
    pub tied_universe_cap: usize,
    pub band: f64,
}

impl PreparedDictionaryInputs {
    /// Derives stable canonical k-mer names, the orientation sample, and the
    /// prespecified tied universe strictly from `(matrix, ds, fit, band)`.
    pub fn from_dataset(
        matrix: &FeatureMatrix,
        ds: &Dataset,
        fit: Bits,
        band: f64,
    ) -> Result<Self> {
        validate_band(band)?;
        let off_sample = fit
            .iter_ones()
            .next()
            .context("bundle report requires at least one sample in the reference mask")?;
        let names = dataset_feature_names(matrix, ds)?;
        let (tied, tied_universe_policy) = prespecified_tied_universe(&ds.x, &fit, off_sample);
        let exact_twin_filter_active = is_exact_twin_filter_active(tied_universe_policy);
        Ok(Self {
            names,
            fit,
            off_sample,
            tied,
            tied_universe_policy,
            exact_twin_filter_active,
            tied_universe_cap: TIED_UNIVERSE_CAP,
            band,
        })
    }

    /// Freezes a [`BundleDictionary`] over `x` using these prespecified inputs.
    pub fn dictionary<'a>(&'a self, x: &BitMatrix) -> Result<BundleDictionary<'a>> {
        BundleDictionary::new(
            x,
            &self.fit,
            &self.names,
            self.off_sample,
            &self.tied,
            self.band,
        )
    }
}

/// Top-level JSON companion written by `grm learn --exp-bundle-report` to
/// `<OUT_DIR>/<dataset>.<scheme>-s<seed>.bundles.json`. Holds zero genome IDs.
#[derive(Debug, Serialize)]
pub struct DatasetBundleReport {
    pub format: String,
    pub evaluation_revision: u32,
    pub dataset: String,
    pub species_slug: String,
    pub antibiotic: String,
    pub seed: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub learner_seed: Option<u64>,
    pub tie_rule: TieRule,
    pub identifiability_band: f64,
    pub tied_universe_policy: &'static str,
    /// True when the matrix exceeded `tied_universe_cap` (4096) and rows
    /// without an exact twin were excluded from the prespecified tied universe.
    #[serde(default)]
    pub exact_twin_filter_active: bool,
    /// Partition-class cap (`TIED_UNIVERSE_CAP`, 4096) governing when
    /// `exact_twin_filter_active` triggers.
    #[serde(default)]
    pub tied_universe_cap: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fold_file_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub companion_report_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub screened_features: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_support: Option<usize>,
    #[serde(flatten)]
    pub split: SplitBundleReport,
}

/// Keeps only the five core learners (`LEARNERS`), dropping non-learner rows
/// such as `"catalog"` when present.
fn five_learner_split(split: &SplitResult) -> SplitResult {
    if split.learners.len() == LEARNERS.len()
        && split
            .learners
            .iter()
            .all(|r| LEARNERS.contains(&r.learner.as_str()))
    {
        return split.clone();
    }
    let learners = split
        .learners
        .iter()
        .filter(|r| LEARNERS.contains(&r.learner.as_str()))
        .cloned()
        .collect();
    SplitResult {
        learners,
        ..split.clone()
    }
}

/// Writes `<OUT_DIR>/<dataset>.<scheme>-s<seed>.bundles.json` for every
/// available outer split (`random`, `lineage`) and for the fitted final models
/// (`final`), using a dictionary frozen before model inspection.
#[allow(clippy::too_many_arguments)]
pub fn write_drawn_reports(
    bcfg: &LearnBundleConfig,
    dictionary: &BundleDictionary<'_>,
    tied_universe_policy: &'static str,
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    duplicates: &[Vec<usize>],
    min_support: u32,
    cfg: &EvalConfig,
    splits: &[SplitResult],
    fold_models: &[FoldSplit],
    finals: &FinalModels,
    companion_report_sha256: Option<String>,
) -> Result<Vec<PathBuf>> {
    set_active_seed(cfg.seed);
    std::fs::create_dir_all(&bcfg.out_dir)
        .with_context(|| format!("create {}", bcfg.out_dir.display()))?;
    let mut written = Vec::with_capacity(fold_models.len() + 1);
    let all_tested: Vec<usize> = (0..x.cols).collect();

    for fold_split in fold_models {
        let mut split_report = fold_split.bundle_report(dictionary)?;
        if bcfg.tie_check {
            let orig_raw = splits
                .iter()
                .find(|s| s.scheme == fold_split.scheme && s.unavailable_reason.is_none())
                .with_context(|| {
                    format!(
                        "{dataset}: missing scored split result for scheme {:?}",
                        fold_split.scheme
                    )
                })?;
            let original = five_learner_split(orig_raw);
            let trains: Vec<Bits> = fold_masks(&original.test_fold, original.folds)
                .into_iter()
                .map(|(train, _)| train)
                .collect();
            let tuning = eval::tuning_groups(&original.scheme, groups, duplicates);
            let (exact, traces) = eval::tie_check_split(
                dataset,
                &original,
                x,
                y,
                &trains,
                &all_tested,
                tuning.as_deref(),
                min_support,
                cfg,
            )?;
            split_report = split_report.with_tie_sensitivity(&original, &exact, &traces)?;
        }
        let doc = DatasetBundleReport {
            format: FORMAT.into(),
            evaluation_revision: EVALUATION_REVISION,
            dataset: dataset.to_string(),
            species_slug: species_slug.to_string(),
            antibiotic: antibiotic.to_string(),
            seed: cfg.seed,
            learner_seed: cfg.learner_seed,
            tie_rule: cfg.tie_rule,
            identifiability_band: bcfg.band,
            tied_universe_policy,
            exact_twin_filter_active: is_exact_twin_filter_active(tied_universe_policy),
            tied_universe_cap: TIED_UNIVERSE_CAP,
            fold_file_sha256: None,
            companion_report_sha256: companion_report_sha256.clone(),
            screened_features: Some(cfg.screened_features),
            min_support: Some(min_support as usize),
            split: split_report,
        };
        let path = bcfg
            .out_dir
            .join(file_name(dataset, &fold_split.scheme, cfg.seed));
        write_atomic(&path, &serde_json::to_vec_pretty(&doc)?)?;
        written.push(path);
    }

    let final_learners = finals.bundle_report(dictionary)?;
    let final_doc = DatasetBundleReport {
        format: FORMAT.into(),
        evaluation_revision: EVALUATION_REVISION,
        dataset: dataset.to_string(),
        species_slug: species_slug.to_string(),
        antibiotic: antibiotic.to_string(),
        seed: cfg.seed,
        learner_seed: cfg.learner_seed,
        tie_rule: cfg.tie_rule,
        identifiability_band: bcfg.band,
        tied_universe_policy,
        exact_twin_filter_active: is_exact_twin_filter_active(tied_universe_policy),
        tied_universe_cap: TIED_UNIVERSE_CAP,
        fold_file_sha256: None,
        companion_report_sha256,
        screened_features: Some(cfg.screened_features),
        min_support: Some(min_support as usize),
        split: SplitBundleReport {
            scheme: "final".into(),
            folds: 1,
            learners: final_learners,
            tie_sensitivity_summary: None,
        },
    };
    let final_path = bcfg.out_dir.join(file_name(dataset, "final", cfg.seed));
    write_atomic(&final_path, &serde_json::to_vec_pretty(&final_doc)?)?;
    written.push(final_path);

    Ok(written)
}

/// Writes `<OUT_DIR>/<dataset>.<scheme>-s<seed>-f<sha12>.bundles.json` for a
/// `--fold-file` split, using a dictionary frozen before model inspection.
#[allow(clippy::too_many_arguments)]
pub fn write_assigned_report(
    bcfg: &LearnBundleConfig,
    dictionary: &BundleDictionary<'_>,
    tied_universe_policy: &'static str,
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    fold_file_sha256: &str,
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    duplicates: &[Vec<usize>],
    roles: &[Role],
    fold_models: &FoldSplit,
    split: &SplitResult,
    tested: &[usize],
    min_support: u32,
    cfg: &EvalConfig,
    companion_report_sha256: Option<String>,
) -> Result<PathBuf> {
    set_active_seed(cfg.seed);
    std::fs::create_dir_all(&bcfg.out_dir)
        .with_context(|| format!("create {}", bcfg.out_dir.display()))?;
    let mut split_report = fold_models.bundle_report(dictionary)?;
    if bcfg.tie_check {
        let folds = split.folds;
        let trains: Vec<Bits> = (0..folds)
            .map(|f| {
                Bits::from_indices(
                    x.cols,
                    (0..x.cols).filter(|&i| match roles[i] {
                        Role::Test(g) => g != f,
                        Role::Train => true,
                        Role::Unused => false,
                    }),
                )
            })
            .collect();
        let used_duplicates: Vec<Vec<usize>> = duplicates
            .iter()
            .map(|group| {
                group
                    .iter()
                    .copied()
                    .filter(|&i| roles[i] != Role::Unused)
                    .collect::<Vec<_>>()
            })
            .filter(|group| group.len() > 1)
            .collect();
        let tuning = eval::tuning_groups(&split.scheme, groups, &used_duplicates);
        let original = five_learner_split(split);
        let (exact, traces) = eval::tie_check_split(
            dataset,
            &original,
            x,
            y,
            &trains,
            tested,
            tuning.as_deref(),
            min_support,
            cfg,
        )?;
        split_report = split_report.with_tie_sensitivity(&original, &exact, &traces)?;
    }

    let doc = DatasetBundleReport {
        format: FORMAT.into(),
        evaluation_revision: EVALUATION_REVISION,
        dataset: dataset.to_string(),
        species_slug: species_slug.to_string(),
        antibiotic: antibiotic.to_string(),
        seed: cfg.seed,
        learner_seed: cfg.learner_seed,
        tie_rule: cfg.tie_rule,
        identifiability_band: bcfg.band,
        tied_universe_policy,
        exact_twin_filter_active: is_exact_twin_filter_active(tied_universe_policy),
        tied_universe_cap: TIED_UNIVERSE_CAP,
        fold_file_sha256: Some(fold_file_sha256.to_string()),
        companion_report_sha256,
        screened_features: Some(cfg.screened_features),
        min_support: Some(min_support as usize),
        split: split_report,
    };
    let scheme = &split.scheme;
    let name = assigned_file_name(dataset, scheme, cfg.seed, fold_file_sha256);
    let path = bcfg.out_dir.join(name);
    write_atomic(&path, &serde_json::to_vec_pretty(&doc)?)?;
    Ok(path)
}

// ------------------------------------------------ standalone CLI

fn default_band() -> f64 {
    DEFAULT_BAND
}

fn is_false(v: &bool) -> bool {
    !*v
}

/// One learner's fold displays in a standalone `grm bundle-report` spec.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LearnerDisplaysSpec {
    pub learner: String,
    #[serde(default)]
    pub importance_limit: Option<usize>,
    #[serde(default)]
    pub displays: Option<Vec<Vec<u32>>>,
    #[serde(default)]
    pub display_names: Option<Vec<Vec<String>>>,
}

/// Optional matched Float vs Exact split comparison for `grm bundle-report`.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TieSensitivitySpec {
    pub original: SplitResult,
    pub exact: SplitResult,
    #[serde(default)]
    pub traces: Vec<TraceSplits>,
    /// Optional JSONL files of `TraceSplits` records carrying `split_ties`
    /// counts. Relative paths resolve against the spec file's parent directory.
    #[serde(default)]
    pub trace_files: Vec<PathBuf>,
}

/// Input specification for `grm bundle-report --input <SPEC_JSON> --out <REPORT_JSON>`.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BundleReportSpec {
    /// Number of samples (columns) in the binary matrix.
    pub n_samples: usize,
    /// Unique, non-empty stable feature names (one per matrix row).
    pub names: Vec<String>,
    /// Dense 0/1 matrix rows (`names.len()` x `n_samples`).
    #[serde(default)]
    pub matrix_rows: Option<Vec<Vec<u8>>>,
    /// Sparse active sample indices per row (`names.len()` rows, indices in `0..n_samples`).
    #[serde(default)]
    pub row_indices: Option<Vec<Vec<usize>>>,
    /// Base64-encoded little-endian u64 bitsets per row (as GRM reports write).
    #[serde(default)]
    pub row_bits_base64: Option<Vec<String>>,
    /// Reference mask sample indices (`0..n_samples`); defaults to all samples.
    #[serde(default)]
    pub fit_mask: Option<Vec<usize>>,
    /// Fixed sample index in `fit_mask` that orients complements; defaults to
    /// the smallest sample in `fit_mask`.
    #[serde(default)]
    pub off_sample: Option<usize>,
    /// Prespecified tied-universe row indices (mutually exclusive with
    /// `tied_names`; defaults to all rows when neither is supplied).
    #[serde(default)]
    pub tied: Option<Vec<u32>>,
    /// Prespecified tied-universe feature names (mutually exclusive with `tied`).
    #[serde(default)]
    pub tied_names: Option<Vec<String>>,
    /// Near-tie identifiability band (`0.975`, `0.95`, `0.90`, or `0.85`).
    #[serde(default = "default_band")]
    pub band: f64,
    /// Fold displays as row indices (`Vec<Vec<u32>>`).
    #[serde(default)]
    pub displays: Option<Vec<Vec<u32>>>,
    /// Fold displays as stable feature names (`Vec<Vec<String>>`).
    #[serde(default)]
    pub display_names: Option<Vec<Vec<String>>>,
    /// Multi-learner fold displays.
    #[serde(default)]
    pub learners: Option<Vec<LearnerDisplaysSpec>>,
    /// Optional split scheme label.
    #[serde(default)]
    pub scheme: Option<String>,
    /// Optional matched Float vs Exact split comparison and split-tie traces.
    #[serde(default)]
    pub tie_sensitivity: Option<TieSensitivitySpec>,
    /// Optional total feature count of the full cohort when `names` supplies
    /// only a subset of cohort features (must be `>= names.len()`).
    #[serde(default)]
    pub cohort_feature_count: Option<usize>,
    /// Optional note explaining how a feature subset was constructed.
    #[serde(default)]
    pub subset_note: Option<String>,
}

/// One learner entry in a standalone multi-learner `grm bundle-report` output.
#[derive(Debug, Serialize)]
pub struct StandaloneLearnerBundles {
    pub learner: String,
    pub importance_limit: Option<usize>,
    pub report: BundleReport,
}

/// Output JSON written by `grm bundle-report --input <SPEC_JSON> --out <REPORT_JSON>`.
#[derive(Debug, Serialize)]
pub struct StandaloneBundleReport {
    pub format: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scheme: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cohort_feature_count: Option<usize>,
    #[serde(default, skip_serializing_if = "is_false")]
    pub is_subset: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub subset_note: Option<String>,
    #[serde(flatten)]
    pub report: Option<BundleReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub learners: Option<Vec<StandaloneLearnerBundles>>,
    pub tie_sensitivity_summary: Option<TieSensitivitySummary>,
}

/// Reads `<SPEC_JSON>`, evaluates [`BundleDictionary`] and optional
/// [`tie_sensitivity_summary`], and writes `<REPORT_JSON>` atomically.
pub fn run_standalone(input: &Path, out: &Path) -> Result<StandaloneBundleReport> {
    let bytes =
        std::fs::read(input).with_context(|| format!("read bundle spec {}", input.display()))?;
    let spec: BundleReportSpec = serde_json::from_slice(&bytes)
        .with_context(|| format!("parse bundle spec {}", input.display()))?;
    let base_dir = input.parent();
    let report = run_standalone_spec(spec, base_dir)?;
    ensure_parent(out)?;
    write_atomic(out, &serde_json::to_vec_pretty(&report)?)?;
    Ok(report)
}

/// Evaluates an in-memory [`BundleReportSpec`] without touching disk except for
/// any optional `trace_files`.
pub fn run_standalone_spec(
    spec: BundleReportSpec,
    base_dir: Option<&Path>,
) -> Result<StandaloneBundleReport> {
    ensure!(spec.n_samples > 0, "n_samples must be at least 1");
    validate_band(spec.band)?;
    if let Some(total) = spec.cohort_feature_count {
        ensure!(
            total >= spec.names.len(),
            "cohort_feature_count ({total}) must be at least names length ({})",
            spec.names.len()
        );
    }
    let cohort_feature_count = spec.cohort_feature_count;
    let is_subset = cohort_feature_count.is_some_and(|c| c > spec.names.len());

    let x = build_matrix(&spec)?;
    let fit = match &spec.fit_mask {
        Some(indices) => {
            ensure!(!indices.is_empty(), "fit_mask must not be empty");
            for &i in indices {
                ensure!(
                    i < spec.n_samples,
                    "fit_mask sample index {i} is out of bounds for n_samples={}",
                    spec.n_samples
                );
            }
            Bits::from_indices(spec.n_samples, indices.iter().copied())
        }
        None => Bits::ones(spec.n_samples),
    };
    let off_sample = match spec.off_sample {
        Some(i) => i,
        None => fit
            .iter_ones()
            .next()
            .context("fit_mask must include at least one sample")?,
    };

    let mut name_to_idx: HashMap<&str, u32> = HashMap::with_capacity(spec.names.len());
    for (idx, name) in spec.names.iter().enumerate() {
        ensure!(!name.is_empty(), "feature name at row {idx} is empty");
        ensure!(
            name_to_idx.insert(name.as_str(), idx as u32).is_none(),
            "duplicate feature name {name:?}"
        );
    }

    let tied: Vec<u32> = match (&spec.tied, &spec.tied_names) {
        (Some(_), Some(_)) => bail!("specify at most one of `tied` and `tied_names`"),
        (Some(rows), None) => rows.clone(),
        (None, Some(names)) => resolve_names(names, &name_to_idx, "tied_names")?,
        (None, None) => (0..spec.names.len() as u32).collect(),
    };

    // Freeze the dictionary before inspecting any display list.
    let dictionary = BundleDictionary::new(&x, &fit, &spec.names, off_sample, &tied, spec.band)?;

    let display_modes = usize::from(spec.displays.is_some())
        + usize::from(spec.display_names.is_some())
        + usize::from(spec.learners.is_some());
    ensure!(
        display_modes == 1,
        "specify exactly one of `displays`, `display_names`, or `learners`"
    );

    let (report, learners, display_folds) = if let Some(displays) = &spec.displays {
        let r = dictionary.report(displays)?;
        let folds = r.displays.len();
        (Some(r), None, Some(folds))
    } else if let Some(display_names) = &spec.display_names {
        let resolved: Vec<Vec<u32>> = display_names
            .iter()
            .map(|fold| resolve_names(fold, &name_to_idx, "display_names"))
            .collect::<Result<_>>()?;
        let r = dictionary.report(&resolved)?;
        let folds = r.displays.len();
        (Some(r), None, Some(folds))
    } else if let Some(learner_specs) = &spec.learners {
        ensure!(
            !learner_specs.is_empty(),
            "`learners` must contain at least one learner entry"
        );
        let mut out = Vec::with_capacity(learner_specs.len());
        let mut expected_folds: Option<usize> = None;
        for entry in learner_specs {
            ensure!(!entry.learner.is_empty(), "learner name must be non-empty");
            let folds_idx: Vec<Vec<u32>> = match (&entry.displays, &entry.display_names) {
                (Some(d), None) => d.clone(),
                (None, Some(dn)) => dn
                    .iter()
                    .map(|fold| resolve_names(fold, &name_to_idx, "display_names"))
                    .collect::<Result<_>>()?,
                _ => bail!(
                    "learner {:?} must specify exactly one of `displays` or `display_names`",
                    entry.learner
                ),
            };
            let r = dictionary.report(&folds_idx)?;
            if let Some(prev) = expected_folds {
                ensure!(
                    r.displays.len() == prev,
                    "learner {:?} has {} displays, expected {prev}",
                    entry.learner,
                    r.displays.len()
                );
            } else {
                expected_folds = Some(r.displays.len());
            }
            out.push(StandaloneLearnerBundles {
                learner: entry.learner.clone(),
                importance_limit: entry.importance_limit,
                report: r,
            });
        }
        (None, Some(out), expected_folds)
    } else {
        unreachable!("checked display_modes == 1");
    };

    let (scheme, tie_sensitivity_summary) = match spec.tie_sensitivity {
        Some(ts) => {
            if let Some(s) = &spec.scheme {
                ensure!(
                    s == &ts.original.scheme,
                    "spec scheme {s:?} does not match tie_sensitivity.original.scheme {:?}",
                    ts.original.scheme
                );
            }
            if let Some(folds) = display_folds {
                ensure!(
                    folds == ts.original.folds,
                    "display count ({folds}) does not match tie_sensitivity.original.folds ({})",
                    ts.original.folds
                );
            }
            let mut all_traces = ts.traces;
            for trace_path in &ts.trace_files {
                let resolved = if trace_path.is_absolute() {
                    trace_path.clone()
                } else if let Some(dir) = base_dir {
                    dir.join(trace_path)
                } else {
                    trace_path.clone()
                };
                let text = std::fs::read_to_string(&resolved)
                    .with_context(|| format!("read trace file {}", resolved.display()))?;
                for (line_no, line) in text.lines().enumerate() {
                    let trimmed = line.trim();
                    if trimmed.is_empty() {
                        continue;
                    }
                    let parsed: TraceSplits = serde_json::from_str(trimmed).with_context(|| {
                        format!("parse trace line {} of {}", line_no + 1, resolved.display())
                    })?;
                    all_traces.push(parsed);
                }
            }
            let original = five_learner_split(&ts.original);
            let exact = five_learner_split(&ts.exact);
            let summary = tie_sensitivity_summary(&original, &exact, &all_traces)?;
            (Some(summary.scheme.clone()), Some(summary))
        }
        None => (spec.scheme, None),
    };

    Ok(StandaloneBundleReport {
        format: STANDALONE_FORMAT.into(),
        scheme,
        cohort_feature_count,
        is_subset,
        subset_note: spec.subset_note,
        report,
        learners,
        tie_sensitivity_summary,
    })
}

fn resolve_names(
    names: &[String],
    name_to_idx: &HashMap<&str, u32>,
    field: &str,
) -> Result<Vec<u32>> {
    names
        .iter()
        .map(|name| {
            name_to_idx
                .get(name.as_str())
                .copied()
                .with_context(|| format!("unknown feature name {name:?} in `{field}`"))
        })
        .collect()
}

fn build_matrix(spec: &BundleReportSpec) -> Result<BitMatrix> {
    let modes = usize::from(spec.matrix_rows.is_some())
        + usize::from(spec.row_indices.is_some())
        + usize::from(spec.row_bits_base64.is_some());
    ensure!(
        modes == 1,
        "specify exactly one of `matrix_rows`, `row_indices`, or `row_bits_base64`"
    );

    let mut x = BitMatrix::with_cols(spec.n_samples);
    let words = bits::words_for(spec.n_samples);
    if let Some(rows) = &spec.matrix_rows {
        ensure!(
            rows.len() == spec.names.len(),
            "matrix_rows length ({}) differs from names length ({})",
            rows.len(),
            spec.names.len()
        );
        let mut buf = vec![0u64; words];
        for (r, row) in rows.iter().enumerate() {
            ensure!(
                row.len() == spec.n_samples,
                "matrix_rows[{r}] has length {}, expected n_samples={}",
                row.len(),
                spec.n_samples
            );
            buf.fill(0);
            for (c, &v) in row.iter().enumerate() {
                match v {
                    0 => {}
                    1 => bits::set(&mut buf, c),
                    other => bail!("matrix_rows[{r}][{c}] must be 0 or 1, got {other}"),
                }
            }
            x.push_row(&buf);
        }
    } else if let Some(rows) = &spec.row_indices {
        ensure!(
            rows.len() == spec.names.len(),
            "row_indices length ({}) differs from names length ({})",
            rows.len(),
            spec.names.len()
        );
        let mut buf = vec![0u64; words];
        for (r, indices) in rows.iter().enumerate() {
            buf.fill(0);
            for &c in indices {
                ensure!(
                    c < spec.n_samples,
                    "row_indices[{r}] sample index {c} is out of bounds for n_samples={}",
                    spec.n_samples
                );
                bits::set(&mut buf, c);
            }
            x.push_row(&buf);
        }
    } else if let Some(rows) = &spec.row_bits_base64 {
        ensure!(
            rows.len() == spec.names.len(),
            "row_bits_base64 length ({}) differs from names length ({})",
            rows.len(),
            spec.names.len()
        );
        let tail_mask = if spec.n_samples.is_multiple_of(64) {
            u64::MAX
        } else {
            (1u64 << (spec.n_samples % 64)) - 1
        };
        for (r, encoded) in rows.iter().enumerate() {
            let bytes =
                decode_base64(encoded).with_context(|| format!("decode row_bits_base64[{r}]"))?;
            ensure!(
                bytes.len() == words * 8,
                "row_bits_base64[{r}] decoded to {} bytes, expected {} for n_samples={}",
                bytes.len(),
                words * 8,
                spec.n_samples
            );
            let row_words: Vec<u64> = bytes
                .as_chunks::<8>()
                .0
                .iter()
                .map(|c| u64::from_le_bytes(*c))
                .collect();
            if let Some(&last) = row_words.last() {
                ensure!(
                    last & !tail_mask == 0,
                    "row_bits_base64[{r}] has set bits beyond n_samples={}",
                    spec.n_samples
                );
            }
            x.push_row(&row_words);
        }
    }
    Ok(x)
}

fn decode_base64(s: &str) -> Result<Vec<u8>> {
    let bytes = s.as_bytes();
    ensure!(
        bytes.len().is_multiple_of(4),
        "invalid base64 length {}",
        bytes.len()
    );
    let mut out = Vec::with_capacity(bytes.len() / 4 * 3);
    for (ci, chunk) in bytes.as_chunks::<4>().0.iter().enumerate() {
        let is_last = (ci + 1) * 4 == bytes.len();
        let val = |b: u8| -> Result<u8> {
            match b {
                b'A'..=b'Z' => Ok(b - b'A'),
                b'a'..=b'z' => Ok(b - b'a' + 26),
                b'0'..=b'9' => Ok(b - b'0' + 52),
                b'+' => Ok(62),
                b'/' => Ok(63),
                _ => bail!("invalid base64 byte {b:#x}"),
            }
        };
        let a = val(chunk[0])?;
        let b = val(chunk[1])?;
        match (chunk[2], chunk[3]) {
            (b'=', b'=') => {
                ensure!(is_last, "unexpected base64 padding before end");
                ensure!(b & 0x0f == 0, "non-zero unused base64 padding bits");
                out.push((a << 2) | (b >> 4));
            }
            (c2, b'=') => {
                ensure!(is_last, "unexpected base64 padding before end");
                let c = val(c2)?;
                ensure!(c & 0x03 == 0, "non-zero unused base64 padding bits");
                out.push((a << 2) | (b >> 4));
                out.push((b << 4) | (c >> 2));
            }
            (b'=', _) => bail!("invalid base64 padding"),
            (c2, c3) => {
                let c = val(c2)?;
                let d = val(c3)?;
                out.push((a << 2) | (b >> 4));
                out.push((b << 4) | (c >> 2));
                out.push((c << 6) | d);
            }
        }
    }
    Ok(out)
}

static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

fn write_atomic(path: &Path, bytes: &[u8]) -> Result<()> {
    let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let mut tmp = path.as_os_str().to_os_string();
    tmp.push(format!(".{}.{seq}.tmp", std::process::id()));
    let tmp = PathBuf::from(tmp);
    std::fs::write(&tmp, bytes).with_context(|| format!("write {}", tmp.display()))?;
    if let Err(err) = std::fs::rename(&tmp, path) {
        let _ = std::fs::remove_file(&tmp);
        return Err(err).with_context(|| format!("replace {}", path.display()));
    }
    Ok(())
}
