//! Standardized `CohortBundle` loader and outer fold-plan builder.
//!
//! Reads a benchmark bundle directory containing:
//! - `manifest.json`
//! - `samples.tsv` (with flexible `--fold-col` selection and graceful handling of extra columns)
//! - `features.tsv`
//! - `matrix.coo.gz` (or uncompressed `matrix.coo`) streamed directly into `grm::bits::BitMatrix`
//! - optional `tree.nwk` (Newick tree for phylogeny-aware v16 arms such as `delta_mic`)

use anyhow::{Context, Result, bail, ensure};
use flate2::read::MultiGzDecoder;
use grm::bits::{self, BitMatrix, Bits, words_for};
use grm::curate::{Censor, Mic};
use grm::learn::eval::Role;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Manifest {
    pub species: String,
    pub drug: String,
    pub cohort_name: String,
    #[serde(default)]
    pub breakpoint_log2: Option<f64>,
    /// Whether `breakpoint_log2` (and `shift_breakpoints_log2`) classifies
    /// resistant as `MIC >= 2^bp` (`Some(true)`) vs `MIC > 2^bp` (`Some(false)`).
    /// When omitted in `manifest.json`, inferred and validated against `y_binary`
    /// at load time (defaulting to `false` when `y_binary` is absent).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub breakpoint_inclusive: Option<bool>,
    #[serde(default)]
    pub shift_breakpoints_log2: Vec<f64>,
    #[serde(default)]
    pub concept_rows: usize,
    pub n_samples: usize,
    pub n_features: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cv_scheme: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum FeatureBlock {
    Concept,
    Residual,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Feature {
    pub feature_idx: usize,
    pub name: String,
    pub block: FeatureBlock,
    pub unit_name: String,
    pub variant_class: String,
    pub aa_state: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RawFold {
    Test(usize),
    Train,
    Unused,
}

#[derive(Clone, Debug)]
pub struct Sample {
    pub sample_idx: usize,
    pub sample_id: String,
    pub y_binary: Option<bool>,
    /// Lower bound of the log2 MIC interval (`NEG_INFINITY` when left-censored).
    pub mic_lo: Option<f64>,
    /// Upper bound of the log2 MIC interval (`INFINITY` when right-censored).
    pub mic_hi: Option<f64>,
    /// Raw reported MIC in mg/L when provided.
    #[allow(dead_code)]
    pub mic_val_mg_l: Option<f64>,
    /// Continuous log2 MIC value (snapped to integer step for standard clinical
    /// plate shorthand such as 0.06 -> -4, 0.12 -> -3, while preserving genuine
    /// non-dyadic values).
    pub mic_log2_cont: Option<f64>,
    /// Rounded integer log2 dilution step + censor type, matching `grm::curate::Mic`.
    pub mic: Option<Mic>,
    pub lineage_id: u32,
    pub study_id: u32,
    pub site_id: u32,
    pub quality_id: u32,
    pub raw_fold: RawFold,
}

#[derive(Clone, Debug)]
pub struct CohortBundle {
    pub manifest: Manifest,
    pub samples: Vec<Sample>,
    pub features: Vec<Feature>,
    pub x: BitMatrix,
    pub nnz: u64,
    pub tree_newick: Option<String>,
    pub fold_col: String,
    /// Lineages in sample order (`0..n_samples`), ready for grouped holdouts.
    pub lineage_ids: Vec<u32>,
    /// Studies in sample order (`0..n_samples`).
    pub study_ids: Vec<u32>,
    /// Sites in sample order (`0..n_samples`).
    pub site_ids: Vec<u32>,
    /// Quality strata in sample order (`0..n_samples`).
    pub quality_ids: Vec<u32>,
    /// Row indices belonging to `FeatureBlock::Concept` (sorted ascending).
    pub concept_feature_indices: Vec<usize>,
    /// Resolved breakpoint semantics (`true` for `MIC >= 2^bp`, `false` for `MIC > 2^bp`),
    /// validated against `y_binary` when present.
    pub breakpoint_inclusive: bool,
}

/// One outer fold's train/test masks and deterministic seeds.
#[derive(Clone, Debug)]
pub struct FoldSplitView {
    /// Compact 0-based outer fold index (`0..n_folds`).
    pub fold_idx: usize,
    /// Original fold identifier from `samples.tsv` (e.g. `0..K-1`, or the single `--test-fold` id).
    pub fold_id: usize,
    /// Outer training samples with valid labels for this task.
    pub train: Bits,
    /// Outer test samples with valid labels for this task.
    pub test: Bits,
    /// Rev14-style per-fold support floor (`max(3, n_train / 200)` unless overridden).
    pub min_support: u32,
    /// Partition seed for inner folds and tuning holdouts (`seed + 101 * fold_idx`).
    pub fold_seed: u64,
    /// Learner RNG seed for forest and boosting draws.
    pub draw_seed: u64,
}

/// Outer fold plan resolved from `--fold-col` and optional `--test-fold`.
#[derive(Clone, Debug)]
pub struct FoldPlan {
    pub fold_col: String,
    pub test_fold_filter: Option<usize>,
    /// Role per sample (`0..n_samples`) over all samples before task label filtering.
    pub roles: Vec<Role>,
    /// Original fold ids corresponding to `Role::Test(0..n_folds)`.
    pub fold_ids: Vec<usize>,
    /// Binary classification label bitset (`true` where `y_binary == Some(true)`).
    pub y_binary: Bits,
    /// Mask of samples with a valid binary label (`y_binary.is_some()`).
    #[allow(dead_code)]
    pub has_binary: Bits,
    /// Binary label vector aligned to `0..n_samples` for MIC stratification
    /// (falls back to `breakpoint_log2` when `y_binary` is missing).
    pub y_for_mic: Bits,
    /// Mask of samples with a valid MIC observation (`mic.is_some()`).
    pub has_mic: Bits,
    /// Per-fold train/test masks restricted to binary-labeled samples.
    pub binary_folds: Vec<FoldSplitView>,
    /// Per-fold train/test masks restricted to MIC-labeled samples.
    pub mic_folds: Vec<FoldSplitView>,
}

#[derive(Clone, Debug, Serialize)]
pub struct FoldSummary {
    pub fold_idx: usize,
    pub fold_id: usize,
    pub binary_train: usize,
    pub binary_test: usize,
    pub binary_train_resistant: usize,
    pub binary_test_resistant: usize,
    pub binary_min_support: u32,
    pub mic_train: usize,
    pub mic_test: usize,
    pub mic_test_exact: usize,
    pub mic_min_support: u32,
}

impl CohortBundle {
    /// Loads a `CohortBundle` from `dir`, reading outer folds from `fold_col`.
    pub fn load(dir: &Path, fold_col: &str) -> Result<Self> {
        let manifest_path = dir.join("manifest.json");
        let manifest_bytes = std::fs::read(&manifest_path)
            .with_context(|| format!("read {}", manifest_path.display()))?;
        let manifest: Manifest = serde_json::from_slice(&manifest_bytes)
            .with_context(|| format!("parse {}", manifest_path.display()))?;
        validate_manifest(&manifest)?;

        let samples_path = dir.join("samples.tsv");
        let samples = read_samples_tsv(&samples_path, manifest.n_samples, fold_col)?;
        let breakpoint_inclusive = resolve_breakpoint_inclusive(&manifest, &samples)?;

        let features_path = dir.join("features.tsv");
        let features = read_features_tsv(&features_path, manifest.n_features)?;

        let concept_feature_indices: Vec<usize> = features
            .iter()
            .filter(|f| f.block == FeatureBlock::Concept)
            .map(|f| f.feature_idx)
            .collect();
        ensure!(
            concept_feature_indices.len() == manifest.concept_rows,
            "manifest declares concept_rows={} but features.tsv has {} concept rows",
            manifest.concept_rows,
            concept_feature_indices.len()
        );
        if manifest.concept_rows > 0 {
            ensure!(
                concept_feature_indices
                    .iter()
                    .enumerate()
                    .all(|(i, &idx)| i == idx),
                "concept rows must occupy contiguous prefix 0..{} in features.tsv",
                manifest.concept_rows
            );
        }

        let coo_gz = dir.join("matrix.coo.gz");
        let coo_plain = dir.join("matrix.coo");
        let coo_path = if coo_gz.exists() {
            coo_gz
        } else if coo_plain.exists() {
            coo_plain
        } else {
            bail!(
                "bundle {} lacks matrix.coo.gz and matrix.coo",
                dir.display()
            );
        };
        let (x, nnz) = read_coo_bitmatrix(&coo_path, manifest.n_features, manifest.n_samples)?;

        let tree_path = dir.join("tree.nwk");
        let tree_newick = if tree_path.exists() {
            Some(
                std::fs::read_to_string(&tree_path)
                    .with_context(|| format!("read {}", tree_path.display()))?,
            )
        } else {
            None
        };

        let lineage_ids = samples.iter().map(|s| s.lineage_id).collect();
        let study_ids = samples.iter().map(|s| s.study_id).collect();
        let site_ids = samples.iter().map(|s| s.site_id).collect();
        let quality_ids = samples.iter().map(|s| s.quality_id).collect();

        Ok(CohortBundle {
            manifest,
            samples,
            features,
            x,
            nnz,
            tree_newick,
            fold_col: fold_col.to_string(),
            lineage_ids,
            study_ids,
            site_ids,
            quality_ids,
            concept_feature_indices,
            breakpoint_inclusive,
        })
    }

    /// Extracts the concept-only submatrix (rows `0..concept_rows`).
    pub fn concept_matrix(&self) -> Option<BitMatrix> {
        let rows = self.manifest.concept_rows;
        if rows == 0 {
            return None;
        }
        let mut sub = BitMatrix::with_cols(self.x.cols);
        sub.data.reserve(rows * sub.words);
        for &r in &self.concept_feature_indices {
            sub.push_row(self.x.row(r));
        }
        Some(sub)
    }

    /// Builds the `FoldPlan` for binary and MIC evaluation.
    pub fn build_fold_plan(
        &self,
        test_fold_filter: Option<usize>,
        base_seed: u64,
        learner_seed: Option<u64>,
        min_support_override: Option<u32>,
    ) -> Result<FoldPlan> {
        let n = self.samples.len();
        let (roles, fold_ids) = resolve_roles(&self.samples, test_fold_filter)?;
        let n_folds = fold_ids.len();

        let mut y_binary = Bits::zeros(n);
        let mut has_binary = Bits::zeros(n);
        let mut y_for_mic = Bits::zeros(n);
        let mut has_mic = Bits::zeros(n);

        for (i, s) in self.samples.iter().enumerate() {
            if let Some(yb) = s.y_binary {
                has_binary.insert(i);
                if yb {
                    y_binary.insert(i);
                    y_for_mic.insert(i);
                }
            } else if self
                .manifest
                .breakpoint_log2
                .and_then(|bp| mic_truth_at_breakpoint_with_rule(s, bp, self.breakpoint_inclusive))
                == Some(true)
            {
                y_for_mic.insert(i);
            }
            if s.mic.is_some() {
                has_mic.insert(i);
            }
        }

        let draw_base = learner_seed.unwrap_or(base_seed);
        let mut binary_folds = Vec::with_capacity(n_folds);
        let mut mic_folds = Vec::with_capacity(n_folds);

        for (fold_idx, &fold_id) in fold_ids.iter().enumerate() {
            let fold_seed = base_seed.wrapping_add(101u64.wrapping_mul(fold_idx as u64));
            let draw_seed = draw_base.wrapping_add(101u64.wrapping_mul(fold_idx as u64));

            let test_all =
                Bits::from_indices(n, (0..n).filter(|&i| roles[i] == Role::Test(fold_idx)));
            let train_all = Bits::from_indices(
                n,
                (0..n).filter(|&i| match roles[i] {
                    Role::Test(g) => g != fold_idx,
                    Role::Train => true,
                    Role::Unused => false,
                }),
            );

            let bin_train = train_all.and(&has_binary);
            let bin_test = test_all.and(&has_binary);
            let bin_min_sup =
                min_support_override.unwrap_or_else(|| (bin_train.count() / 200).max(3));
            binary_folds.push(FoldSplitView {
                fold_idx,
                fold_id,
                train: bin_train,
                test: bin_test,
                min_support: bin_min_sup,
                fold_seed,
                draw_seed,
            });

            let m_train = train_all.and(&has_mic);
            let m_test = test_all.and(&has_mic);
            let m_min_sup = min_support_override.unwrap_or_else(|| (m_train.count() / 200).max(3));
            mic_folds.push(FoldSplitView {
                fold_idx,
                fold_id,
                train: m_train,
                test: m_test,
                min_support: m_min_sup,
                fold_seed,
                draw_seed,
            });
        }

        Ok(FoldPlan {
            fold_col: self.fold_col.clone(),
            test_fold_filter,
            roles,
            fold_ids,
            y_binary,
            has_binary,
            y_for_mic,
            has_mic,
            binary_folds,
            mic_folds,
        })
    }

    pub fn fold_summaries(&self, plan: &FoldPlan) -> Vec<FoldSummary> {
        plan.binary_folds
            .iter()
            .zip(&plan.mic_folds)
            .map(|(bf, mf)| {
                let mic_test_exact = mf
                    .test
                    .iter_ones()
                    .filter(|&i| {
                        self.samples[i]
                            .mic
                            .is_some_and(|m| m.censor == Censor::Exact)
                    })
                    .count();
                FoldSummary {
                    fold_idx: bf.fold_idx,
                    fold_id: bf.fold_id,
                    binary_train: bf.train.count() as usize,
                    binary_test: bf.test.count() as usize,
                    binary_train_resistant: bf.train.and(&plan.y_binary).count() as usize,
                    binary_test_resistant: bf.test.and(&plan.y_binary).count() as usize,
                    binary_min_support: bf.min_support,
                    mic_train: mf.train.count() as usize,
                    mic_test: mf.test.count() as usize,
                    mic_test_exact,
                    mic_min_support: mf.min_support,
                }
            })
            .collect()
    }
}

/// Unambiguous binary resistance ground truth at log2 breakpoint `bp_log2`
/// (`S <= bp_log2`, `R > bp_log2`), matching `grm::curate::call_from_mic`.
/// Returns `None` when a sample lacks an MIC or its censoring interval crosses `bp_log2`.
pub fn mic_truth_at_breakpoint(sample: &Sample, bp_log2: f64) -> Option<bool> {
    mic_truth_at_breakpoint_with_rule(sample, bp_log2, false)
}

/// Unambiguous binary resistance ground truth at log2 breakpoint `bp_log2`
/// under either inclusive (`inclusive = true`: `S < 2^bp`, `R >= 2^bp`) or
/// strict (`inclusive = false`: `S <= 2^bp`, `R > 2^bp`) breakpoint semantics.
/// Returns `None` when a sample lacks an MIC or its censoring interval crosses the cutoff.
pub fn mic_truth_at_breakpoint_with_rule(
    sample: &Sample,
    bp_log2: f64,
    inclusive: bool,
) -> Option<bool> {
    let mic = sample.mic?;
    let v = sample.mic_log2_cont.unwrap_or(mic.log2 as f64);
    const EPS: f64 = 1e-9;
    if inclusive {
        match mic.censor {
            Censor::Exact => Some(v >= bp_log2 - EPS),
            Censor::AtMost => (v < bp_log2 - EPS).then_some(false),
            Censor::Above => (v >= bp_log2 - 1.0 - EPS).then_some(true),
        }
    } else {
        match mic.censor {
            Censor::Exact => Some(v > bp_log2 + EPS),
            Censor::AtMost => (v <= bp_log2 + EPS).then_some(false),
            Censor::Above => (v >= bp_log2 - EPS).then_some(true),
        }
    }
}

/// Continuous latent log2 MIC decision threshold separating susceptible from
/// resistant at `bp_log2` for a model with `cutoff_offset` (`0.5` for centered
/// `[v - 0.5, v + 0.5]` bins, `0.0` for upper-edge `(v - 1.0, v]` bins).
pub fn breakpoint_threshold(bp_log2: f64, cutoff_offset: f64, inclusive: bool) -> f64 {
    let effective_r_above = if inclusive { bp_log2 - 1.0 } else { bp_log2 };
    effective_r_above + cutoff_offset
}

fn resolve_breakpoint_inclusive(manifest: &Manifest, samples: &[Sample]) -> Result<bool> {
    let Some(bp) = manifest.breakpoint_log2 else {
        return Ok(manifest.breakpoint_inclusive.unwrap_or(false));
    };

    let mut n_both = 0usize;
    let mut agree_gt = 0usize;
    let mut eval_gt = 0usize;
    let mut agree_ge = 0usize;
    let mut eval_ge = 0usize;

    for s in samples {
        let Some(yb) = s.y_binary else {
            continue;
        };
        if s.mic.is_none() {
            continue;
        }
        n_both += 1;
        if let Some(t) = mic_truth_at_breakpoint(s, bp) {
            eval_gt += 1;
            if t == yb {
                agree_gt += 1;
            }
        }
        if let Some(t) = mic_truth_at_breakpoint_with_rule(s, bp, true) {
            eval_ge += 1;
            if t == yb {
                agree_ge += 1;
            }
        }
    }

    if n_both == 0 {
        return Ok(manifest.breakpoint_inclusive.unwrap_or(false));
    }

    let rate_gt = agree_gt as f64 / n_both as f64;
    let rate_ge = agree_ge as f64 / n_both as f64;

    if let Some(explicit) = manifest.breakpoint_inclusive {
        let (declared_rate, other_rate) = if explicit {
            (rate_ge, rate_gt)
        } else {
            (rate_gt, rate_ge)
        };
        if n_both >= 10 && other_rate >= 0.90 && declared_rate + 0.05 < other_rate {
            bail!(
                "manifest breakpoint_log2={bp} with breakpoint_inclusive={explicit} contradicts \
                 y_binary (declared agreement={declared_rate:.3} vs opposite={other_rate:.3} \
                 across {n_both} samples with both y_binary and MIC)"
            );
        }
        return Ok(explicit);
    }

    if agree_ge > agree_gt {
        return Ok(true);
    }
    if agree_ge == agree_gt && eval_ge > 0 && eval_gt > 0 {
        let cond_ge = agree_ge as f64 / eval_ge as f64;
        let cond_gt = agree_gt as f64 / eval_gt as f64;
        if cond_ge > cond_gt + 1e-12 {
            return Ok(true);
        }
    }
    Ok(false)
}

fn validate_manifest(m: &Manifest) -> Result<()> {
    ensure!(m.n_samples > 0, "manifest n_samples must be > 0");
    ensure!(
        m.concept_rows <= m.n_features,
        "manifest concept_rows ({}) exceeds n_features ({})",
        m.concept_rows,
        m.n_features
    );
    if let Some(bp) = m.breakpoint_log2 {
        ensure!(bp.is_finite(), "manifest breakpoint_log2 must be finite");
    }
    for &bp in &m.shift_breakpoints_log2 {
        ensure!(
            bp.is_finite(),
            "manifest shift_breakpoints_log2 contains non-finite value"
        );
    }
    Ok(())
}

fn resolve_roles(
    samples: &[Sample],
    test_fold_filter: Option<usize>,
) -> Result<(Vec<Role>, Vec<usize>)> {
    if let Some(target_fold) = test_fold_filter {
        let mut roles = Vec::with_capacity(samples.len());
        let mut n_test = 0usize;
        let mut n_train = 0usize;
        for s in samples {
            let role = match s.raw_fold {
                RawFold::Test(f) if f == target_fold => {
                    n_test += 1;
                    Role::Test(0)
                }
                RawFold::Test(_) | RawFold::Train => {
                    n_train += 1;
                    Role::Train
                }
                RawFold::Unused => Role::Unused,
            };
            roles.push(role);
        }
        ensure!(
            n_test > 0,
            "--test-fold {target_fold} matched 0 test samples"
        );
        ensure!(
            n_train > 0,
            "--test-fold {target_fold} left 0 training samples"
        );
        return Ok((roles, vec![target_fold]));
    }

    let fold_ids: Vec<usize> = samples
        .iter()
        .filter_map(|s| match s.raw_fold {
            RawFold::Test(f) => Some(f),
            _ => None,
        })
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    ensure!(
        !fold_ids.is_empty(),
        "no test fold found in fold column (all samples are train or excluded)"
    );
    let fold_to_idx: HashMap<usize, usize> = fold_ids
        .iter()
        .enumerate()
        .map(|(idx, &id)| (id, idx))
        .collect();
    let roles: Vec<Role> = samples
        .iter()
        .map(|s| match s.raw_fold {
            RawFold::Test(f) => Role::Test(fold_to_idx[&f]),
            RawFold::Train => Role::Train,
            RawFold::Unused => Role::Unused,
        })
        .collect();
    Ok((roles, fold_ids))
}

/// Opens a file, transparently decompressing gzip if magic bytes `0x1f 0x8b` are present.
pub fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    let file = File::open(path).with_context(|| format!("reopen {}", path.display()))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, file)))
    }
}

fn is_na(s: &str) -> bool {
    let t = s.trim();
    t.is_empty() || t.eq_ignore_ascii_case("na") || t == "." || t.eq_ignore_ascii_case("null")
}

fn parse_opt_bool(s: &str, ctx: &str) -> Result<Option<bool>> {
    let t = s.trim();
    if is_na(t) {
        return Ok(None);
    }
    match t.to_ascii_lowercase().as_str() {
        "0" | "false" | "s" | "susceptible" => Ok(Some(false)),
        "1" | "true" | "r" | "resistant" => Ok(Some(true)),
        _ => bail!("{ctx}: invalid y_binary {t:?}"),
    }
}

fn parse_opt_bound(s: &str, ctx: &str) -> Result<Option<f64>> {
    let t = s.trim();
    if is_na(t) {
        return Ok(None);
    }
    match t.to_ascii_lowercase().as_str() {
        "-inf" | "-infinity" => Ok(Some(f64::NEG_INFINITY)),
        "inf" | "+inf" | "infinity" | "+infinity" => Ok(Some(f64::INFINITY)),
        _ => {
            let v: f64 = t
                .parse()
                .with_context(|| format!("{ctx}: invalid float bound {t:?}"))?;
            ensure!(!v.is_nan(), "{ctx}: NaN bound");
            Ok(Some(v))
        }
    }
}

fn parse_opt_pos_f64(s: &str, ctx: &str) -> Result<Option<f64>> {
    let t = s.trim();
    if is_na(t) {
        return Ok(None);
    }
    let v: f64 = t
        .parse()
        .with_context(|| format!("{ctx}: invalid mic_val {t:?}"))?;
    ensure!(
        v.is_finite() && v > 0.0,
        "{ctx}: mic_val must be positive finite, got {v}"
    );
    Ok(Some(v))
}

fn parse_opt_censor(s: &str, ctx: &str) -> Result<Option<Censor>> {
    let t = s.trim();
    if is_na(t) {
        return Ok(None);
    }
    match t.to_ascii_lowercase().as_str() {
        "exact" | "=" | "==" => Ok(Some(Censor::Exact)),
        "at_most" | "atmost" | "left" | "<=" | "=<" => Ok(Some(Censor::AtMost)),
        "above" | "right" | ">" => Ok(Some(Censor::Above)),
        _ => bail!("{ctx}: invalid mic_censor {t:?}"),
    }
}

fn parse_u32_or_zero(s: &str, ctx: &str) -> Result<u32> {
    let t = s.trim();
    if is_na(t) {
        return Ok(0);
    }
    t.parse::<u32>()
        .with_context(|| format!("{ctx}: invalid u32 {t:?}"))
}

fn parse_raw_fold(s: &str, ctx: &str) -> Result<RawFold> {
    let t = s.trim();
    if is_na(t) || t.eq_ignore_ascii_case("unused") || t.eq_ignore_ascii_case("exclude") {
        return Ok(RawFold::Unused);
    }
    if t.eq_ignore_ascii_case("train") {
        return Ok(RawFold::Train);
    }
    if t.eq_ignore_ascii_case("test") {
        return Ok(RawFold::Test(0));
    }
    let v: i32 = t
        .parse()
        .with_context(|| format!("{ctx}: invalid fold value {t:?}"))?;
    match v {
        -1 => Ok(RawFold::Unused),
        -2 => Ok(RawFold::Train),
        k if k >= 0 => Ok(RawFold::Test(k as usize)),
        other => bail!("{ctx}: unsupported negative fold value {other}"),
    }
}

/// Reads `samples.tsv` returning samples ordered by `sample_idx` (`0..n_samples`).
pub fn read_samples_tsv(path: &Path, expected_n: usize, fold_col: &str) -> Result<Vec<Sample>> {
    let mut reader = open_maybe_gz(path)?;
    let mut header_line = String::new();
    let nread = reader.read_line(&mut header_line)?;
    ensure!(nread > 0, "{}: empty samples.tsv", path.display());
    let headers: Vec<String> = header_line
        .trim_end_matches(['\r', '\n'])
        .split('\t')
        .map(|h| h.trim().to_string())
        .collect();
    let col_map: HashMap<&str, usize> = headers
        .iter()
        .enumerate()
        .map(|(i, h)| (h.as_str(), i))
        .collect();

    let req = |name: &str| -> Result<usize> {
        col_map.get(name).copied().with_context(|| {
            format!(
                "{}: missing required column {:?} (available: {:?})",
                path.display(),
                name,
                headers
            )
        })
    };
    let c_idx = req("sample_idx")?;
    let c_id = req("sample_id")?;
    let c_fold = req(fold_col)?;
    let c_y = col_map.get("y_binary").copied();
    let c_lo = col_map.get("mic_lo").copied();
    let c_hi = col_map.get("mic_hi").copied();
    let c_val = col_map.get("mic_val").copied();
    let c_cen = col_map.get("mic_censor").copied();
    let c_lin = col_map.get("lineage_id").copied();
    let c_stu = col_map.get("study_id").copied();
    let c_sit = col_map.get("site_id").copied();
    let c_qua = col_map.get("quality_id").copied();

    let mut slots: Vec<Option<Sample>> = vec![None; expected_n];
    let mut line = String::new();
    let mut line_no = 1usize;
    let mut seen_count = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let ctx = format!("{}:{}", path.display(), line_no);
        let cell = |i: usize| -> Result<&str> {
            cols.get(i)
                .copied()
                .with_context(|| format!("{ctx}: row has {} cols, need col {i}", cols.len()))
        };

        let sample_idx: usize = cell(c_idx)?
            .trim()
            .parse()
            .with_context(|| format!("{ctx}: invalid sample_idx"))?;
        ensure!(
            sample_idx < expected_n,
            "{ctx}: sample_idx {sample_idx} out of range 0..{expected_n}"
        );
        ensure!(
            slots[sample_idx].is_none(),
            "{ctx}: duplicate sample_idx {sample_idx}"
        );

        let sample_id = cell(c_id)?.trim().to_string();
        ensure!(!sample_id.is_empty(), "{ctx}: empty sample_id");
        let y_binary = match c_y {
            Some(c) => parse_opt_bool(cell(c)?, &ctx)?,
            None => None,
        };
        let mut mic_lo = match c_lo {
            Some(c) => parse_opt_bound(cell(c)?, &ctx)?,
            None => None,
        };
        let mut mic_hi = match c_hi {
            Some(c) => parse_opt_bound(cell(c)?, &ctx)?,
            None => None,
        };
        let mic_val_mg_l = match c_val {
            Some(c) => parse_opt_pos_f64(cell(c)?, &ctx)?,
            None => None,
        };
        let censor = match c_cen {
            Some(c) => parse_opt_censor(cell(c)?, &ctx)?,
            None => None,
        };

        let (mic, mic_log2_cont) = if let Some(censor) = censor {
            let raw_log2 = if let Some(mg_l) = mic_val_mg_l {
                mg_l.log2()
            } else {
                match censor {
                    Censor::Exact => match (mic_lo, mic_hi) {
                        (Some(lo), Some(hi)) if lo.is_finite() && hi.is_finite() => 0.5 * (lo + hi),
                        (Some(lo), _) if lo.is_finite() => lo,
                        (_, Some(hi)) if hi.is_finite() => hi,
                        _ => bail!("{ctx}: exact MIC requires mic_val or finite mic_lo/mic_hi"),
                    },
                    Censor::AtMost => match mic_hi {
                        Some(hi) if hi.is_finite() => hi,
                        _ => bail!("{ctx}: at_most MIC requires mic_val or finite mic_hi"),
                    },
                    Censor::Above => match mic_lo {
                        Some(lo) if lo.is_finite() => lo,
                        _ => bail!("{ctx}: above MIC requires mic_val or finite mic_lo"),
                    },
                }
            };
            let step = raw_log2.round() as i32;
            // Snap standard clinical plate shorthand (e.g. 0.06 -> -4, 0.12 -> -3,
            // 0.03 -> -5, 0.015 -> -6) to exact integer dilution steps while
            // retaining genuinely non-dyadic MIC values (e.g. 0.75, 1.5).
            let cont = if (raw_log2 - step as f64).abs() < 0.1 {
                step as f64
            } else {
                raw_log2
            };
            if mic_lo.is_none() {
                mic_lo = Some(match censor {
                    Censor::Exact => cont - 0.5,
                    Censor::AtMost => f64::NEG_INFINITY,
                    Censor::Above => cont + 0.5,
                });
            }
            if mic_hi.is_none() {
                mic_hi = Some(match censor {
                    Censor::Exact => cont + 0.5,
                    Censor::AtMost => cont + 0.5,
                    Censor::Above => f64::INFINITY,
                });
            }
            (Some(Mic { log2: step, censor }), Some(cont))
        } else {
            (None, None)
        };

        let lineage_id = match c_lin {
            Some(c) => parse_u32_or_zero(cell(c)?, &ctx)?,
            None => 0,
        };
        let study_id = match c_stu {
            Some(c) => parse_u32_or_zero(cell(c)?, &ctx)?,
            None => 0,
        };
        let site_id = match c_sit {
            Some(c) => parse_u32_or_zero(cell(c)?, &ctx)?,
            None => 0,
        };
        let quality_id = match c_qua {
            Some(c) => parse_u32_or_zero(cell(c)?, &ctx)?,
            None => 0,
        };
        let raw_fold = parse_raw_fold(cell(c_fold)?, &ctx)?;

        slots[sample_idx] = Some(Sample {
            sample_idx,
            sample_id,
            y_binary,
            mic_lo,
            mic_hi,
            mic_val_mg_l,
            mic_log2_cont,
            mic,
            lineage_id,
            study_id,
            site_id,
            quality_id,
            raw_fold,
        });
        seen_count += 1;
    }

    ensure!(
        seen_count == expected_n,
        "{}: expected {expected_n} samples from manifest, read {seen_count}",
        path.display()
    );
    Ok(slots.into_iter().map(|s| s.expect("checked")).collect())
}

/// Reads `features.tsv` returning features ordered by `feature_idx` (`0..n_features`).
pub fn read_features_tsv(path: &Path, expected_n: usize) -> Result<Vec<Feature>> {
    let mut reader = open_maybe_gz(path)?;
    let mut header_line = String::new();
    let nread = reader.read_line(&mut header_line)?;
    ensure!(nread > 0, "{}: empty features.tsv", path.display());
    let headers: Vec<String> = header_line
        .trim_end_matches(['\r', '\n'])
        .split('\t')
        .map(|h| h.trim().to_string())
        .collect();
    let col_map: HashMap<&str, usize> = headers
        .iter()
        .enumerate()
        .map(|(i, h)| (h.as_str(), i))
        .collect();

    let req = |name: &str| -> Result<usize> {
        col_map.get(name).copied().with_context(|| {
            format!(
                "{}: missing required column {:?} (available: {:?})",
                path.display(),
                name,
                headers
            )
        })
    };
    let c_idx = req("feature_idx")?;
    let c_name = req("name")?;
    let c_block = req("block")?;
    let c_unit = col_map.get("unit_name").copied();
    let c_vc = col_map.get("variant_class").copied();
    let c_aa = col_map.get("aa_state").copied();

    let mut slots: Vec<Option<Feature>> = vec![None; expected_n];
    let mut line = String::new();
    let mut line_no = 1usize;
    let mut seen_count = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let ctx = format!("{}:{}", path.display(), line_no);
        let cell = |i: usize| -> Result<&str> {
            cols.get(i)
                .copied()
                .with_context(|| format!("{ctx}: row has {} cols, need col {i}", cols.len()))
        };

        let feature_idx: usize = cell(c_idx)?
            .trim()
            .parse()
            .with_context(|| format!("{ctx}: invalid feature_idx"))?;
        ensure!(
            feature_idx < expected_n,
            "{ctx}: feature_idx {feature_idx} out of range 0..{expected_n}"
        );
        ensure!(
            slots[feature_idx].is_none(),
            "{ctx}: duplicate feature_idx {feature_idx}"
        );

        let name = cell(c_name)?.trim().to_string();
        let block = match cell(c_block)?.trim().to_ascii_lowercase().as_str() {
            "concept" => FeatureBlock::Concept,
            "residual" => FeatureBlock::Residual,
            other => bail!("{ctx}: invalid block {other:?} (expected concept or residual)"),
        };
        let unit_name = match c_unit {
            Some(c) => cell(c)?.trim().to_string(),
            None => "NA".to_string(),
        };
        let variant_class = match c_vc {
            Some(c) => cell(c)?.trim().to_string(),
            None => "other".to_string(),
        };
        let aa_state = match c_aa {
            Some(c) => cell(c)?.trim().to_string(),
            None => "NA".to_string(),
        };

        slots[feature_idx] = Some(Feature {
            feature_idx,
            name,
            block,
            unit_name,
            variant_class,
            aa_state,
        });
        seen_count += 1;
    }

    ensure!(
        seen_count == expected_n,
        "{}: expected {expected_n} features from manifest, read {seen_count}",
        path.display()
    );
    Ok(slots.into_iter().map(|f| f.expect("checked")).collect())
}

/// Streams sparse `feature_idx\tsample_idx` entries from `.coo` or `.coo.gz`
/// directly into a `grm::bits::BitMatrix`.
pub fn read_coo_bitmatrix(
    path: &Path,
    n_features: usize,
    n_samples: usize,
) -> Result<(BitMatrix, u64)> {
    let words = words_for(n_samples);
    let mut data = vec![
        0u64;
        n_features
            .checked_mul(words)
            .context("matrix size overflow")?
    ];
    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut first_data_seen = false;
    let mut nnz = 0u64;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let Some(f_str) = parts.next() else {
            continue;
        };
        let Some(s_str) = parts.next() else {
            bail!(
                "{}:{}: expected two fields (feature_idx, sample_idx)",
                path.display(),
                line_no
            );
        };
        let f_idx: usize = match f_str.parse() {
            Ok(v) => v,
            Err(_) if !first_data_seen => {
                // Allow optional header line such as `feature_idx\tsample_idx`.
                first_data_seen = true;
                continue;
            }
            Err(e) => {
                bail!(
                    "{}:{}: invalid feature_idx {:?}: {e}",
                    path.display(),
                    line_no,
                    f_str
                );
            }
        };
        first_data_seen = true;
        let s_idx: usize = s_str.parse().with_context(|| {
            format!(
                "{}:{}: invalid sample_idx {:?}",
                path.display(),
                line_no,
                s_str
            )
        })?;
        ensure!(
            f_idx < n_features,
            "{}:{}: feature_idx {f_idx} >= n_features {n_features}",
            path.display(),
            line_no
        );
        ensure!(
            s_idx < n_samples,
            "{}:{}: sample_idx {s_idx} >= n_samples {n_samples}",
            path.display(),
            line_no
        );
        let row_offset = f_idx * words;
        let row = &mut data[row_offset..row_offset + words];
        if !bits::get(row, s_idx) {
            bits::set(row, s_idx);
            nnz += 1;
        }
    }

    Ok((
        BitMatrix {
            rows: n_features,
            cols: n_samples,
            words,
            data,
        },
        nnz,
    ))
}
