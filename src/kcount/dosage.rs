//! Modality-verified core-panel depth normalization (`D_core`), target/plasmid
//! dosage extraction, and training-fold core-panel construction.
//!
//! What this module checks in code:
//! - Core-panel schema version (`1`), `k` range (`5..=64`), non-empty unique
//!   canonical k-mers, and mandatory canonical `panel_sha256` computed over
//!   schema version, `k`, `input_type`, tagged length-prefixed `fold_id`, and
//!   sorted canonical k-mers.
//! - Stored `.ktab` header integrity (SHA-256) and stored `InputModality`
//!   (`reads` vs `assembly`) directly against `panel.input_type`, rejecting
//!   `InputModality::Unknown` and any cross-modality mismatch even when a CLI
//!   `--input-type` flag agrees with the panel. If `--input-type` is supplied,
//!   both the flag and the table header modality must match `panel.input_type`.
//! - Optional `--expected-fold-id` equality against `panel.fold_id`.
//! - Exact `k` agreement across table, core panel, and optional target panel.
//! - Core-coverage cutoffs (`d_core >= min_core_depth`, default `10.0`, and
//!   `core_breadth >= min_core_breadth`, default `0.80`), emitting
//!   `dosage_status: "insufficient_core_coverage"` and JSON `null` (`None`)
//!   for every normalized dosage value when coverage is insufficient.
//! - Optional QC vector (`DosageQcVector`) where every field is `Option<...>`,
//!   serializing as JSON `null` when `--qc-json` is omitted or a field is
//!   absent.
//! - In [`build_training_fold_core_panel`], `InputType::Reads` requires
//!   counted `.ktab` inputs, computes baseline depth medians over solid k-mers
//!   (`count >= 2`), and excludes singletons (`count < 2`) from candidate
//!   support; `InputType::Assembly` keeps `count >= 1`.
//!
//! What the caller must supply:
//! - When constructing a training-fold core panel with
//!   [`build_training_fold_core_panel`] (`grm kcount build-core-panel`), the
//!   caller is responsible for excluding held-out test genomes from the
//!   training input list.

use crate::kcount::ensure_no_control_chars;
use crate::kcount::format::{
    AnyTableReader, DEFAULT_SAMPLE_NAME, InputModality, KtabReader, MAX_COUNT, hex_bytes,
};
use crate::kcount::key::{KmerKey, KmerSpace64, KmerSpace128, MAX_K, MAX_K_U64, MIN_K};
use crate::kset::{BUCKET_BITS, BUCKETS};
use crate::matrix::{REVIEWED_COLUMNS, ensure_reviewed};
use anyhow::{Context, Result, bail, ensure};
use ring::digest::{Context as Sha256Context, SHA256};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::de::{self, DeserializeSeed, MapAccess, SeqAccess, Visitor};
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};
use std::fs;
use std::path::{Path, PathBuf};

const CORE_PANEL_SCHEMA_VERSION: u32 = 1;
const CORE_PANEL_DIGEST_DOMAIN: &[u8] = b"GRM-CORE-PANEL-V1\n";

/// Walks one JSON value and fails on the first object that writes the same
/// key twice, at any depth. The ordinary readers keep the last value of a
/// repeated key without a word, so a bad value followed by a good one would
/// read as the good one.
struct NoRepeatedKeys;

impl<'de> DeserializeSeed<'de> for NoRepeatedKeys {
    type Value = ();

    fn deserialize<D: de::Deserializer<'de>>(self, deserializer: D) -> Result<(), D::Error> {
        deserializer.deserialize_any(self)
    }
}

impl<'de> Visitor<'de> for NoRepeatedKeys {
    type Value = ();

    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("any JSON value")
    }

    fn visit_bool<E: de::Error>(self, _: bool) -> Result<(), E> {
        Ok(())
    }

    fn visit_i64<E: de::Error>(self, _: i64) -> Result<(), E> {
        Ok(())
    }

    fn visit_u64<E: de::Error>(self, _: u64) -> Result<(), E> {
        Ok(())
    }

    fn visit_f64<E: de::Error>(self, _: f64) -> Result<(), E> {
        Ok(())
    }

    fn visit_str<E: de::Error>(self, _: &str) -> Result<(), E> {
        Ok(())
    }

    fn visit_unit<E: de::Error>(self) -> Result<(), E> {
        Ok(())
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<(), A::Error> {
        while seq.next_element_seed(NoRepeatedKeys)?.is_some() {}
        Ok(())
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<(), A::Error> {
        let mut seen = FxHashSet::default();
        while let Some(key) = map.next_key::<String>()? {
            if seen.contains(&key) {
                return Err(de::Error::custom(format!(
                    "key {key:?} is written more than once in one object"
                )));
            }
            seen.insert(key);
            map.next_value_seed(NoRepeatedKeys)?;
        }
        Ok(())
    }
}

/// Refuses a JSON document in which any object, at any depth, writes the same
/// key twice. The error names the repeated key.
fn refuse_repeated_keys(bytes: &[u8]) -> Result<()> {
    let mut de = serde_json::Deserializer::from_slice(bytes);
    NoRepeatedKeys.deserialize(&mut de)?;
    de.end()?;
    Ok(())
}

/// Input sequencing modality recorded on a core panel and matched against the
/// `.ktab` header's stored [`InputModality`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InputType {
    Reads,
    Assembly,
}

impl InputType {
    #[inline]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Reads => "reads",
            Self::Assembly => "assembly",
        }
    }

    #[inline]
    pub fn to_modality(self) -> InputModality {
        match self {
            Self::Reads => InputModality::Reads,
            Self::Assembly => InputModality::Assembly,
        }
    }

    pub fn from_modality(modality: InputModality) -> Result<Self> {
        match modality {
            InputModality::Reads => Ok(Self::Reads),
            InputModality::Assembly => Ok(Self::Assembly),
            InputModality::Unknown => {
                bail!("table header records unknown input modality; expected reads or assembly")
            }
        }
    }
}

/// Computes the canonical SHA-256 digest of a core panel over its domain tag,
/// `schema_version`, `k`, `input_type`, tagged length-prefixed `fold_id`, and
/// sorted canonical k-mers.
pub fn compute_panel_sha256(
    schema_version: u32,
    k: usize,
    input_type: InputType,
    fold_id: Option<&str>,
    sorted_canonical_kmers: &[String],
) -> String {
    let mut ctx = Sha256Context::new(&SHA256);
    ctx.update(CORE_PANEL_DIGEST_DOMAIN);
    ctx.update(format!("schema_version={schema_version}\n").as_bytes());
    ctx.update(format!("k={k}\n").as_bytes());
    ctx.update(format!("input_type={}\n", input_type.as_str()).as_bytes());
    match fold_id {
        None => ctx.update(b"fold_id=none\n"),
        Some(id) => {
            ctx.update(format!("fold_id=some:{}:", id.len()).as_bytes());
            ctx.update(id.as_bytes());
            ctx.update(b"\n");
        }
    }
    for s in sorted_canonical_kmers {
        ctx.update(s.as_bytes());
        ctx.update(b"\n");
    }
    hex_bytes(ctx.finish().as_ref())
}

/// Single-copy core k-mer panel with mandatory canonical `panel_sha256`.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct CorePanel {
    pub schema_version: u32,
    pub k: usize,
    pub input_type: InputType,
    pub fold_id: Option<String>,
    pub panel_sha256: String,
    pub kmers: Vec<String>,
}

impl CorePanel {
    /// Builds a validated `CorePanel` with canonicalized, sorted, deduplicated
    /// k-mers and a mandatory canonical SHA-256 digest covering schema
    /// version, `k`, `input_type`, tagged length-prefixed `fold_id`, and
    /// sorted k-mers.
    pub fn new(
        k: usize,
        input_type: InputType,
        fold_id: Option<String>,
        kmers: Vec<String>,
    ) -> Result<Self> {
        ensure!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
        if let Some(id) = &fold_id {
            ensure_no_control_chars("core panel fold_id", id)?;
        }
        ensure!(
            !kmers.is_empty(),
            "core panel must contain at least 1 k-mer"
        );
        let canonical_kmers = canonicalize_panel_strings(k, &kmers)?;
        let panel_sha256 = compute_panel_sha256(
            CORE_PANEL_SCHEMA_VERSION,
            k,
            input_type,
            fold_id.as_deref(),
            &canonical_kmers,
        );
        Ok(Self {
            schema_version: CORE_PANEL_SCHEMA_VERSION,
            k,
            input_type,
            fold_id,
            panel_sha256,
            kmers: canonical_kmers,
        })
    }

    /// Loads and validates a core panel JSON file, rejecting missing, empty,
    /// or mismatched `panel_sha256`.
    pub fn load(path: &Path) -> Result<Self> {
        let bytes =
            fs::read(path).with_context(|| format!("read core panel {}", path.display()))?;
        let panel: Self = serde_json::from_slice(&bytes)
            .with_context(|| format!("parse core panel {}", path.display()))?;
        panel.validate()?;
        Ok(panel)
    }

    /// Validates schema version, `k`, `fold_id` (no control characters),
    /// non-empty unique canonical k-mers, and mandatory `panel_sha256`
    /// (including `fold_id`).
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.schema_version == CORE_PANEL_SCHEMA_VERSION,
            "unsupported core panel schema_version {}",
            self.schema_version
        );
        ensure!(
            (MIN_K..=MAX_K).contains(&self.k),
            "unsupported core panel k {}",
            self.k
        );
        if let Some(id) = &self.fold_id {
            ensure_no_control_chars("core panel fold_id", id)?;
        }
        ensure!(
            !self.kmers.is_empty(),
            "core panel must contain at least 1 k-mer"
        );
        ensure!(
            !self.panel_sha256.trim().is_empty(),
            "core panel requires a non-empty panel_sha256"
        );
        let canonical = canonicalize_panel_strings(self.k, &self.kmers)?;
        ensure!(
            canonical.len() == self.kmers.len(),
            "core panel contains duplicate canonical k-mers"
        );
        ensure!(
            canonical == self.kmers,
            "core panel kmers must be in canonical sorted order"
        );
        let actual_sha = compute_panel_sha256(
            self.schema_version,
            self.k,
            self.input_type,
            self.fold_id.as_deref(),
            &canonical,
        );
        ensure!(
            actual_sha == self.panel_sha256,
            "core panel sha256 mismatch (expected {}, got {actual_sha})",
            self.panel_sha256
        );
        Ok(())
    }
}

/// Named sets of target (plasmid or AMR) k-mers for normalized dosage scoring.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct TargetPanel {
    pub k: usize,
    pub targets: BTreeMap<String, Vec<String>>,
}

impl TargetPanel {
    /// Loads and validates a target panel JSON file. An object that writes
    /// the same key twice, at any depth, is refused and the error names the
    /// key.
    pub fn load(path: &Path) -> Result<Self> {
        let bytes =
            fs::read(path).with_context(|| format!("read target panel {}", path.display()))?;
        refuse_repeated_keys(&bytes)
            .with_context(|| format!("parse target panel {}", path.display()))?;
        let panel: Self = serde_json::from_slice(&bytes)
            .with_context(|| format!("parse target panel {}", path.display()))?;
        panel.validate()?;
        Ok(panel)
    }

    /// Validates `k`, refuses control characters in every target name,
    /// requires every target to contain at least 1 k-mer, validates each DNA
    /// k-mer at `self.k`, and refuses duplicate canonical k-mers within any
    /// single target.
    pub fn validate(&self) -> Result<()> {
        ensure!(
            (MIN_K..=MAX_K).contains(&self.k),
            "unsupported target panel k {}",
            self.k
        );
        for tname in self.targets.keys() {
            ensure_no_control_chars("target name", tname)?;
        }
        if self.k <= MAX_K_U64 {
            let sp = KmerSpace64::new(self.k);
            for (tname, kmers) in &self.targets {
                ensure!(
                    !kmers.is_empty(),
                    "target {tname:?} must contain at least 1 k-mer"
                );
                let mut seen = FxHashSet::default();
                for s in kmers {
                    let canon = sp.canonical(s).with_context(|| {
                        format!("invalid k={} target k-mer in {tname}: {s}", self.k)
                    })?;
                    ensure!(
                        seen.insert(canon),
                        "target {tname:?} lists canonical k-mer {s} more than once"
                    );
                }
            }
        } else {
            let sp = KmerSpace128::new(self.k);
            for (tname, kmers) in &self.targets {
                ensure!(
                    !kmers.is_empty(),
                    "target {tname:?} must contain at least 1 k-mer"
                );
                let mut seen = FxHashSet::default();
                for s in kmers {
                    let canon = sp.canonical(s).with_context(|| {
                        format!("invalid k={} target k-mer in {tname}: {s}", self.k)
                    })?;
                    ensure!(
                        seen.insert(canon),
                        "target {tname:?} lists canonical k-mer {s} more than once"
                    );
                }
            }
        }
        Ok(())
    }
}

/// Dosage callability status; when `InsufficientCoreCoverage`, every
/// normalized dosage field serializes as JSON `null` (`None`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DosageStatus {
    Ok,
    InsufficientCoreCoverage,
}

impl DosageStatus {
    #[inline]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ok => "ok",
            Self::InsufficientCoreCoverage => "insufficient_core_coverage",
        }
    }
}

/// Configuration thresholds and verification options for
/// [`extract_sample_dosage`] and [`evaluate_table_core_coverage`].
#[derive(Clone, Debug)]
pub struct DosageConfig {
    pub sample_name: String,
    /// Optional explicit input modality check in addition to the `.ktab`
    /// header's stored modality. When set, both this value and the `.ktab`
    /// header's stored modality must match `panel.input_type`.
    pub expected_input_type: Option<InputType>,
    /// Optional fold identifier verified against `panel.fold_id`.
    pub expected_fold_id: Option<String>,
    pub min_count: u32,
    pub min_core_depth: f64,
    pub min_core_breadth: f64,
}

impl Default for DosageConfig {
    fn default() -> Self {
        Self {
            sample_name: DEFAULT_SAMPLE_NAME.to_string(),
            expected_input_type: None,
            expected_fold_id: None,
            min_count: 1,
            min_core_depth: 10.0,
            min_core_breadth: 0.80,
        }
    }
}

/// Optional read/contig QC metrics parsed independently from `--qc-json`.
///
/// Every field is `Option<...>` so omitted `--qc-json` or absent fields
/// serialize as JSON `null`, never `0` or `0.0`.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct DosageQcVector {
    #[serde(default)]
    pub total_reads: Option<u64>,
    #[serde(default)]
    pub total_bases: Option<u64>,
    #[serde(default)]
    pub valid_bases: Option<u64>,
    #[serde(default)]
    pub masked_bases: Option<u64>,
    #[serde(default)]
    pub gc_fraction: Option<f64>,
    #[serde(default)]
    pub usable_read_len_median: Option<f64>,
    #[serde(default)]
    pub usable_read_len_mean: Option<f64>,
    #[serde(default)]
    pub usable_read_len_p10: Option<f64>,
    #[serde(default)]
    pub usable_read_len_p90: Option<f64>,
    #[serde(default)]
    pub n50: Option<u64>,
    #[serde(default)]
    pub singleton_fraction: Option<f64>,
}

const COUNT_SUMMARY_KEYS: &[&str] = &[
    "sample",
    "k",
    "key_width_bits",
    "modality",
    "min_count",
    "max_count",
    "distinct_retained",
    "max_count_retained",
    "saturated_counts",
    "presence_only",
    "spilled_to_disk",
    "partitions",
    "minimizer_len",
    "fnv64",
    "keys_sha256",
    "counts_sha256",
    "sketch_hex",
    "histogram",
    "qc",
];

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct QcJsonInput {
    #[serde(default)]
    total_reads: Option<u64>,
    #[serde(default)]
    total_bases: Option<u64>,
    #[serde(default)]
    valid_bases: Option<u64>,
    #[serde(default)]
    masked_bases: Option<u64>,
    #[serde(default)]
    gc_fraction: Option<f64>,
    #[serde(default)]
    usable_read_len_median: Option<f64>,
    #[serde(default)]
    usable_read_len_mean: Option<f64>,
    #[serde(default)]
    usable_read_len_p10: Option<f64>,
    #[serde(default)]
    usable_read_len_p90: Option<f64>,
    #[serde(default)]
    n50: Option<u64>,
    #[serde(default)]
    singleton_fraction: Option<f64>,
    #[serde(default)]
    #[allow(dead_code)]
    is_fastq: Option<bool>,
    #[serde(default)]
    #[allow(dead_code)]
    min_qual_applied: Option<u8>,
}

impl From<QcJsonInput> for DosageQcVector {
    fn from(input: QcJsonInput) -> Self {
        Self {
            total_reads: input.total_reads,
            total_bases: input.total_bases,
            valid_bases: input.valid_bases,
            masked_bases: input.masked_bases,
            gc_fraction: input.gc_fraction,
            usable_read_len_median: input.usable_read_len_median,
            usable_read_len_mean: input.usable_read_len_mean,
            usable_read_len_p10: input.usable_read_len_p10,
            usable_read_len_p90: input.usable_read_len_p90,
            n50: input.n50,
            singleton_fraction: input.singleton_fraction,
        }
    }
}

impl DosageQcVector {
    /// Validates that all present floating-point QC metrics are finite,
    /// fractions lie within `[0.0, 1.0]`, and read lengths are non-negative.
    pub fn validate(&self) -> Result<()> {
        for (name, val) in [
            ("gc_fraction", self.gc_fraction),
            ("singleton_fraction", self.singleton_fraction),
        ] {
            if let Some(v) = val {
                ensure!(v.is_finite(), "QC field {name} must be a finite number");
                ensure!(
                    (0.0..=1.0).contains(&v),
                    "QC field {name} ({v}) must lie within [0.0, 1.0]"
                );
            }
        }
        for (name, val) in [
            ("usable_read_len_median", self.usable_read_len_median),
            ("usable_read_len_mean", self.usable_read_len_mean),
            ("usable_read_len_p10", self.usable_read_len_p10),
            ("usable_read_len_p90", self.usable_read_len_p90),
        ] {
            if let Some(v) = val {
                ensure!(v.is_finite(), "QC field {name} must be a finite number");
                ensure!(
                    v >= 0.0,
                    "QC field {name} ({v}) must be non-negative (>= 0.0)"
                );
            }
        }
        Ok(())
    }
}

/// The 11 QC fields a QC JSON may carry. A `null` in any of them is refused.
const QC_FIELD_KEYS: &[&str] = &[
    "total_reads",
    "total_bases",
    "valid_bases",
    "masked_bases",
    "gc_fraction",
    "usable_read_len_median",
    "usable_read_len_mean",
    "usable_read_len_p10",
    "usable_read_len_p90",
    "n50",
    "singleton_fraction",
];

/// Parses optional QC metrics from a JSON file that is either a bare QC
/// object or a wrapper object holding the QC object under `"qc"`.
///
/// Accepted QC keys: `total_reads`, `total_bases`, `valid_bases`,
/// `masked_bases`, `gc_fraction`, `usable_read_len_median`,
/// `usable_read_len_mean`, `usable_read_len_p10`, `usable_read_len_p90`,
/// `n50`, `singleton_fraction`, plus the metadata keys `is_fastq` and
/// `min_qual_applied`, which are read and dropped. A wrapper may also carry
/// the top-level keys `sample`, `k`, `key_width_bits`, `modality`,
/// `min_count`, `max_count`, `distinct_retained`, `max_count_retained`,
/// `saturated_counts`, `presence_only`, `spilled_to_disk`, `partitions`,
/// `minimizer_len`, `fnv64`, `keys_sha256`, `counts_sha256`, `sketch_hex`, and
/// `histogram`, which are ignored. Any other key, at the top level or inside
/// `"qc"`, is refused, so a count-summary file with extra keys is refused.
///
/// A present field decodes to `Some(...)` and a missing field stays `None`
/// (JSON `null` in the report). A `null` value in one of the 11 QC fields is
/// refused and the error names the field; a missing field is allowed. An object
/// that writes the same key twice, at any depth, is refused and the error names
/// the key. Fractions outside `[0.0, 1.0]`, negative read lengths, and
/// non-finite or non-numeric values are refused.
pub fn load_qc_metrics(path: &Path) -> Result<DosageQcVector> {
    let bytes = fs::read(path).with_context(|| format!("read qc json {}", path.display()))?;
    refuse_repeated_keys(&bytes).with_context(|| format!("parse qc json {}", path.display()))?;
    let val: serde_json::Value = serde_json::from_slice(&bytes)
        .with_context(|| format!("parse qc json {}", path.display()))?;
    let obj = val
        .as_object()
        .with_context(|| format!("qc json {} must be a JSON object", path.display()))?;
    let target = if let Some(inner) = obj.get("qc") {
        for key in obj.keys() {
            ensure!(
                COUNT_SUMMARY_KEYS.contains(&key.as_str()),
                "qc json {} contains unknown top-level key {key:?}",
                path.display()
            );
        }
        ensure!(
            inner.is_object(),
            "qc json {} has non-object \"qc\" field",
            path.display()
        );
        inner.clone()
    } else {
        val
    };
    if let Some(fields) = target.as_object() {
        for name in QC_FIELD_KEYS {
            ensure!(
                !fields.get(*name).is_some_and(serde_json::Value::is_null),
                "qc json {} sets QC field {name} to null; omit the field instead",
                path.display()
            );
        }
    }
    let parsed: QcJsonInput = serde_json::from_value(target)
        .with_context(|| format!("decode qc fields from {}", path.display()))?;
    let qc = DosageQcVector::from(parsed);
    qc.validate()?;
    Ok(qc)
}

/// Per-k-mer raw count and normalized dosage entry.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct KmerDosageEntry {
    pub kmer: String,
    pub raw_count: u32,
    pub dosage: Option<f64>,
}

/// Per-target (e.g. plasmid replicon or AMR locus) dosage summary.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct TargetDosageSummary {
    pub target: String,
    pub n_kmers: usize,
    pub detected_kmers: usize,
    pub breadth: f64,
    pub median_raw_count: f64,
    pub mean_raw_count: f64,
    /// Median raw count across all target k-mers divided by `d_core`; `None`
    /// (JSON `null`) whenever `dosage_status == InsufficientCoreCoverage`.
    pub normalized_dosage: Option<f64>,
    /// Median raw count across detected target k-mers divided by `d_core`;
    /// `None` (JSON `null`) whenever `dosage_status == InsufficientCoreCoverage`
    /// or no target k-mers are detected.
    pub detected_normalized_dosage: Option<f64>,
    pub kmers: Vec<KmerDosageEntry>,
}

/// Complete per-sample dosage and optional QC report. Contains no input paths.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct SampleDosageReport {
    pub sample: String,
    pub k: usize,
    pub input_type: InputType,
    pub table_modality: InputModality,
    pub fold_id: Option<String>,
    pub core_panel_sha256: String,
    pub dosage_status: DosageStatus,
    pub d_core: f64,
    pub d_core_all_median: f64,
    pub core_breadth: f64,
    pub core_panel_size: usize,
    pub core_detected: usize,
    pub min_core_depth: f64,
    pub min_core_breadth: f64,
    pub qc: DosageQcVector,
    pub targets: Vec<TargetDosageSummary>,
}

pub(crate) fn validate_dosage_config(cfg: &DosageConfig) -> Result<()> {
    ensure_no_control_chars("sample name", &cfg.sample_name)?;
    if let Some(expected_fold) = &cfg.expected_fold_id {
        ensure_no_control_chars("expected_fold_id", expected_fold)?;
    }
    ensure!(cfg.min_count >= 1, "min_count must be >= 1");
    ensure!(
        cfg.min_core_depth.is_finite() && cfg.min_core_depth > 0.0,
        "min_core_depth must be finite and > 0.0"
    );
    ensure!(
        cfg.min_core_breadth.is_finite() && (0.0..=1.0).contains(&cfg.min_core_breadth),
        "min_core_breadth must be finite and within [0.0, 1.0]"
    );
    Ok(())
}

fn verify_modality_and_fold(
    table_modality: Option<InputModality>,
    core_panel: &CorePanel,
    cfg: &DosageConfig,
) -> Result<InputModality> {
    if let Some(expected_fold) = &cfg.expected_fold_id {
        ensure!(
            core_panel.fold_id.as_deref() == Some(expected_fold.as_str()),
            "core panel fold_id mismatch: panel has {:?}, expected {:?}",
            core_panel.fold_id,
            expected_fold
        );
    }
    if let Some(flag_type) = cfg.expected_input_type {
        ensure!(
            flag_type == core_panel.input_type,
            "input_type flag mismatch: flag is {}, core panel requires {}",
            flag_type.as_str(),
            core_panel.input_type.as_str()
        );
    }
    let stored = table_modality.context(
        "input table does not record an InputModality header; dosage requires a verified .ktab table with reads or assembly modality",
    )?;
    let stored_type = InputType::from_modality(stored).with_context(|| {
        format!(
            "table header modality must be {} to match core panel",
            core_panel.input_type.as_str()
        )
    })?;
    ensure!(
        stored_type == core_panel.input_type,
        "table modality mismatch: table header records {}, core panel requires {}",
        stored.as_str(),
        core_panel.input_type.as_str()
    );
    Ok(stored)
}

/// Extracts modality-verified `D_core` and optional target/plasmid normalized
/// dosages from a verified counted `.ktab` table.
pub fn extract_sample_dosage(
    table_path: &Path,
    core_panel: &CorePanel,
    targets: Option<&TargetPanel>,
    read_qc: Option<&DosageQcVector>,
    cfg: &DosageConfig,
) -> Result<SampleDosageReport> {
    core_panel.validate()?;
    validate_dosage_config(cfg)?;
    if let Some(q) = read_qc {
        q.validate()?;
    }
    let reader = KtabReader::open_verified(table_path)?;
    #[cfg(test)]
    run_after_dosage_open_hook();
    ensure!(
        reader.k == core_panel.k,
        "k mismatch: table has k={}, core panel has k={}",
        reader.k,
        core_panel.k
    );
    let table_modality = verify_modality_and_fold(Some(reader.modality), core_panel, cfg)?;
    ensure!(
        !(core_panel.input_type == InputType::Reads && reader.presence_only),
        "reads dosage requires a counted (non-presence-only) .ktab table"
    );
    if let Some(tp) = targets {
        ensure!(
            tp.k == reader.k,
            "k mismatch: table has k={}, target panel has k={}",
            reader.k,
            tp.k
        );
        tp.validate()?;
    }

    if reader.k <= MAX_K_U64 {
        verify_ktab_saturated_and_max::<u64>(&reader)?;
    } else {
        verify_ktab_saturated_and_max::<u128>(&reader)?;
    }

    let PanelLookup {
        core_counts,
        target_results,
    } = if reader.k <= MAX_K_U64 {
        lookup_panel_counts::<u64>(&reader, core_panel, targets)?
    } else {
        lookup_panel_counts::<u128>(&reader, core_panel, targets)?
    };
    reader.verify_digest_slot_and_len()?;

    let detected_core: Vec<u32> = core_counts
        .iter()
        .copied()
        .filter(|&c| c >= cfg.min_count)
        .collect();
    let core_detected = detected_core.len();
    let core_panel_size = core_counts.len();
    let core_breadth = core_detected as f64 / core_panel_size as f64;
    let d_core = median_u32(&detected_core);
    let d_core_all_median = median_u32(&core_counts);

    let dosage_status =
        if d_core >= cfg.min_core_depth && core_breadth >= cfg.min_core_breadth && d_core > 0.0 {
            DosageStatus::Ok
        } else {
            DosageStatus::InsufficientCoreCoverage
        };

    let mut target_summaries = Vec::new();
    for (tname, kmer_counts) in target_results {
        let n_kmers = kmer_counts.len();
        let raw_vals: Vec<u32> = kmer_counts.iter().map(|(_, c)| *c).collect();
        let det_vals: Vec<u32> = raw_vals
            .iter()
            .copied()
            .filter(|&c| c >= cfg.min_count)
            .collect();
        let detected_kmers = det_vals.len();
        let breadth = if n_kmers == 0 {
            0.0
        } else {
            detected_kmers as f64 / n_kmers as f64
        };
        let median_raw_count = median_u32(&raw_vals);
        let mean_raw_count = if n_kmers == 0 {
            0.0
        } else {
            raw_vals.iter().map(|&c| c as f64).sum::<f64>() / n_kmers as f64
        };
        let normalized_dosage = if dosage_status == DosageStatus::Ok {
            Some(median_raw_count / d_core)
        } else {
            None
        };
        let detected_normalized_dosage =
            if dosage_status == DosageStatus::Ok && !det_vals.is_empty() {
                Some(median_u32(&det_vals) / d_core)
            } else {
                None
            };
        let kmers = kmer_counts
            .into_iter()
            .map(|(kmer, raw_count)| KmerDosageEntry {
                kmer,
                raw_count,
                dosage: if dosage_status == DosageStatus::Ok {
                    Some(raw_count as f64 / d_core)
                } else {
                    None
                },
            })
            .collect();
        target_summaries.push(TargetDosageSummary {
            target: tname,
            n_kmers,
            detected_kmers,
            breadth,
            median_raw_count,
            mean_raw_count,
            normalized_dosage,
            detected_normalized_dosage,
            kmers,
        });
    }

    let qc = read_qc.cloned().unwrap_or_default();

    Ok(SampleDosageReport {
        sample: cfg.sample_name.clone(),
        k: reader.k,
        input_type: core_panel.input_type,
        table_modality,
        fold_id: core_panel.fold_id.clone(),
        core_panel_sha256: core_panel.panel_sha256.clone(),
        dosage_status,
        d_core,
        d_core_all_median,
        core_breadth,
        core_panel_size,
        core_detected,
        min_core_depth: cfg.min_core_depth,
        min_core_breadth: cfg.min_core_breadth,
        qc,
        targets: target_summaries,
    })
}

/// Evaluates modality-verified `D_core`, `core_breadth`, and [`DosageStatus`]
/// for a counted `.ktab` reader (used by `grm kcount matrix-export --mode
/// dosage`).
pub fn evaluate_table_core_coverage(
    reader: &AnyTableReader,
    core_panel: &CorePanel,
    cfg: &DosageConfig,
) -> Result<(DosageStatus, f64, f64)> {
    core_panel.validate()?;
    validate_dosage_config(cfg)?;
    let tab = match reader {
        AnyTableReader::Tab(t) => t,
        _ => bail!(
            "dosage mode requires counted .ktab inputs (got {})",
            reader.format().magic_label()
        ),
    };
    ensure!(
        tab.k == core_panel.k,
        "k mismatch: table has k={}, core panel has k={}",
        tab.k,
        core_panel.k
    );
    verify_modality_and_fold(Some(tab.modality), core_panel, cfg)?;
    ensure!(
        !(core_panel.input_type == InputType::Reads && tab.presence_only),
        "reads dosage requires a counted (non-presence-only) .ktab table"
    );

    if tab.k <= MAX_K_U64 {
        verify_ktab_saturated_and_max::<u64>(tab)?;
    } else {
        verify_ktab_saturated_and_max::<u128>(tab)?;
    }

    let counts = if tab.k <= MAX_K_U64 {
        lookup_core_counts::<u64>(tab, core_panel)?
    } else {
        lookup_core_counts::<u128>(tab, core_panel)?
    };
    tab.verify_digest_slot_and_len()?;
    let detected: Vec<u32> = counts
        .iter()
        .copied()
        .filter(|&c| c >= cfg.min_count)
        .collect();
    let breadth = detected.len() as f64 / counts.len() as f64;
    let d_core = median_u32(&detected);
    let status = if d_core >= cfg.min_core_depth && breadth >= cfg.min_core_breadth && d_core > 0.0
    {
        DosageStatus::Ok
    } else {
        DosageStatus::InsufficientCoreCoverage
    };
    Ok((status, d_core, breadth))
}

fn verify_ktab_saturated_and_max<K: KmerKey>(reader: &KtabReader) -> Result<()> {
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut keys: Vec<K> = Vec::new();
    let mut counts: Vec<u32> = Vec::new();
    let mut observed_min = u32::MAX;
    let mut observed_max = 0u32;
    let mut at_cap = 0u64;
    for b in 0..BUCKETS {
        keys.clear();
        counts.clear();
        reader.read_bucket(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
        if let Some(&mn) = counts.iter().min() {
            observed_min = observed_min.min(mn);
        }
        if let Some(&m) = counts.iter().max() {
            observed_max = observed_max.max(m);
        }
        at_cap = at_cap
            .checked_add(counts.iter().filter(|&&c| c == MAX_COUNT).count() as u64)
            .context("saturated_counts overflow")?;
    }
    #[cfg(test)]
    run_after_verify_decode_hook();
    if reader.n_kmers > 0 {
        ensure!(
            reader.min_count <= observed_min,
            "ktab header min_count ({}) exceeds decoded minimum count ({observed_min})",
            reader.min_count
        );
    }
    ensure!(
        observed_max == reader.max_count_observed,
        "ktab header max_count_observed ({}) != decoded max ({observed_max})",
        reader.max_count_observed
    );
    ensure!(
        reader.saturated_counts <= at_cap,
        "ktab header saturated_counts ({}) exceeds decoded counts at u32::MAX ({at_cap})",
        reader.saturated_counts
    );
    reader.verify_digest_slot_and_len()?;
    Ok(())
}

struct PanelLookup {
    core_counts: Vec<u32>,
    target_results: Vec<(String, Vec<(String, u32)>)>,
}

fn lookup_panel_counts<K: KmerKey>(
    reader: &KtabReader,
    core_panel: &CorePanel,
    targets: Option<&TargetPanel>,
) -> Result<PanelLookup> {
    let k = reader.k;
    let space = K::new_space(k);

    let mut bucket_queries: BTreeMap<usize, Vec<K>> = BTreeMap::new();
    let mut core_keys = Vec::with_capacity(core_panel.kmers.len());
    for s in &core_panel.kmers {
        let canon = K::canonical(&space, s)
            .with_context(|| format!("invalid k={k} core panel k-mer: {s}"))?;
        let mixed = K::mix(&space, canon);
        core_keys.push(mixed);
        bucket_queries
            .entry(mixed.bucket_of(k, BUCKET_BITS))
            .or_default()
            .push(mixed);
    }

    let mut target_keys: Vec<(String, Vec<(String, K)>)> = Vec::new();
    if let Some(tp) = targets {
        for (tname, kmers) in &tp.targets {
            let mut list = Vec::with_capacity(kmers.len());
            for s in kmers {
                let canon = K::canonical(&space, s)
                    .with_context(|| format!("invalid k={k} target k-mer in {tname}: {s}"))?;
                let mixed = K::mix(&space, canon);
                list.push((s.clone(), mixed));
                bucket_queries
                    .entry(mixed.bucket_of(k, BUCKET_BITS))
                    .or_default()
                    .push(mixed);
            }
            target_keys.push((tname.clone(), list));
        }
    }

    let mut found = FxHashMap::<u128, u32>::default();
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut keys = Vec::new();
    let mut counts = Vec::new();
    for (b, qkeys) in bucket_queries {
        keys.clear();
        counts.clear();
        reader.read_bucket(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
        if let Some(&bmax) = counts.iter().max() {
            ensure!(
                bmax <= reader.max_count_observed,
                "ktab header max_count_observed ({}) < decoded count ({bmax}) in bucket {b}",
                reader.max_count_observed
            );
        }
        for q in qkeys {
            if let Ok(idx) = keys.binary_search(&q) {
                found.insert(q.to_u128(), counts[idx]);
            }
        }
    }
    #[cfg(test)]
    run_after_lookup_decode_hook();
    reader.verify_digest_slot_and_len()?;

    let core_counts: Vec<u32> = core_keys
        .into_iter()
        .map(|key| *found.get(&key.to_u128()).unwrap_or(&0))
        .collect();
    let mut target_out = Vec::with_capacity(target_keys.len());
    for (tname, list) in target_keys {
        let entries = list
            .into_iter()
            .map(|(seq, key)| (seq, *found.get(&key.to_u128()).unwrap_or(&0)))
            .collect();
        target_out.push((tname, entries));
    }
    Ok(PanelLookup {
        core_counts,
        target_results: target_out,
    })
}

fn lookup_core_counts<K: KmerKey>(reader: &KtabReader, core_panel: &CorePanel) -> Result<Vec<u32>> {
    let k = reader.k;
    let space = K::new_space(k);
    let mut bucket_queries: BTreeMap<usize, Vec<K>> = BTreeMap::new();
    let mut core_keys = Vec::with_capacity(core_panel.kmers.len());
    for s in &core_panel.kmers {
        let canon = K::canonical(&space, s)
            .with_context(|| format!("invalid k={k} core panel k-mer: {s}"))?;
        let mixed = K::mix(&space, canon);
        core_keys.push(mixed);
        bucket_queries
            .entry(mixed.bucket_of(k, BUCKET_BITS))
            .or_default()
            .push(mixed);
    }

    let mut found = FxHashMap::<u128, u32>::default();
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut keys = Vec::new();
    let mut counts = Vec::new();
    for (b, qkeys) in bucket_queries {
        keys.clear();
        counts.clear();
        reader.read_bucket(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
        if let Some(&bmax) = counts.iter().max() {
            ensure!(
                bmax <= reader.max_count_observed,
                "ktab header max_count_observed ({}) < decoded count ({bmax}) in bucket {b}",
                reader.max_count_observed
            );
        }
        for q in qkeys {
            if let Ok(idx) = keys.binary_search(&q) {
                found.insert(q.to_u128(), counts[idx]);
            }
        }
    }
    #[cfg(test)]
    run_after_lookup_decode_hook();
    reader.verify_digest_slot_and_len()?;
    Ok(core_keys
        .into_iter()
        .map(|key| *found.get(&key.to_u128()).unwrap_or(&0))
        .collect())
}

fn canonicalize_panel_strings(k: usize, kmers: &[String]) -> Result<Vec<String>> {
    let mut out = Vec::with_capacity(kmers.len());
    if k <= MAX_K_U64 {
        let sp = KmerSpace64::new(k);
        for s in kmers {
            let c = sp
                .canonical(s)
                .with_context(|| format!("invalid k={k} DNA k-mer in core panel: {s}"))?;
            out.push(sp.decode(c));
        }
    } else {
        let sp = KmerSpace128::new(k);
        for s in kmers {
            let c = sp
                .canonical(s)
                .with_context(|| format!("invalid k={k} DNA k-mer in core panel: {s}"))?;
            out.push(sp.decode(c));
        }
    }
    out.sort();
    out.dedup();
    Ok(out)
}

pub(crate) fn median_u32(vals: &[u32]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut sorted = vals.to_vec();
    sorted.sort_unstable();
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2] as f64
    } else {
        (sorted[n / 2 - 1] as f64 + sorted[n / 2] as f64) / 2.0
    }
}

/// Computes the exact baseline single-copy median k-mer count of one table from
/// a sorted count histogram without retaining all k-mer counts in memory.
///
/// For [`InputType::Reads`], only solid k-mers (`count >= 2`) enter the median
/// so sequencing-error singletons (`count == 1`) exceeding 50% of distinct
/// k-mers cannot collapse the baseline depth to `1.0`; returns an error if no
/// solid k-mers exist. For [`InputType::Assembly`], all k-mers (`count >= 1`)
/// enter the median.
fn table_median_count<K: KmerKey>(reader: &AnyTableReader, input_type: InputType) -> Result<f64> {
    let total = reader.n_kmers();
    if total == 0 {
        ensure!(
            input_type != InputType::Reads,
            "reads training table is empty and has no solid k-mers (count >= 2) for depth estimation"
        );
        reader.verify_digest_slot_and_len()?;
        return Ok(0.0);
    }
    match reader {
        AnyTableReader::V1(_) | AnyTableReader::Gr(_) => {
            ensure!(
                input_type != InputType::Reads,
                "reads core-panel construction requires counted .ktab tables (got {})",
                reader.format().magic_label()
            );
            reader.verify_digest_slot_and_len()?;
            return Ok(1.0);
        }
        AnyTableReader::Tab(t) if t.presence_only => {
            ensure!(
                input_type != InputType::Reads,
                "reads core-panel construction requires counted .ktab tables, not presence-only .ktab"
            );
            reader.verify_digest_slot_and_len()?;
            return Ok(1.0);
        }
        AnyTableReader::Tab(_) => {}
    }
    let min_solid = match input_type {
        InputType::Reads => 2u32,
        InputType::Assembly => 1u32,
    };
    let mut hist: BTreeMap<u32, u64> = BTreeMap::new();
    let mut hist_total = 0u64;
    let mut observed_min = u32::MAX;
    let mut observed_max = 0u32;
    let mut at_cap = 0u64;
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut keys: Vec<K> = Vec::new();
    let mut counts: Vec<u32> = Vec::new();
    for b in 0..BUCKETS {
        keys.clear();
        counts.clear();
        reader.read_bucket(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
        for &c in &counts {
            if c < observed_min {
                observed_min = c;
            }
            if c > observed_max {
                observed_max = c;
            }
            if c == MAX_COUNT {
                at_cap = at_cap.checked_add(1).context("saturated_counts overflow")?;
            }
            if c >= min_solid {
                *hist.entry(c).or_insert(0) += 1;
                hist_total = hist_total
                    .checked_add(1)
                    .context("histogram k-mer count overflow")?;
            }
        }
    }
    #[cfg(test)]
    run_after_median_decode_hook();
    if let AnyTableReader::Tab(t) = reader {
        if t.n_kmers > 0 {
            ensure!(
                t.min_count <= observed_min,
                "ktab header min_count ({}) exceeds decoded minimum count ({observed_min})",
                t.min_count
            );
        }
        ensure!(
            observed_max == t.max_count_observed,
            "ktab header max_count_observed ({}) != decoded max ({observed_max})",
            t.max_count_observed
        );
        ensure!(
            t.saturated_counts <= at_cap,
            "ktab header saturated_counts ({}) exceeds decoded counts at u32::MAX ({at_cap})",
            t.saturated_counts
        );
    }
    reader.verify_digest_slot_and_len()?;
    ensure!(
        hist_total > 0,
        "{} training table has no solid k-mers (count >= {min_solid}) for baseline depth estimation",
        input_type.as_str()
    );
    Ok(median_from_histogram(&hist, hist_total))
}

fn median_from_histogram(hist: &BTreeMap<u32, u64>, total: u64) -> f64 {
    if total == 0 {
        return 0.0;
    }
    let lo_rank = (total - 1) / 2;
    let hi_rank = total / 2;
    let mut seen = 0u64;
    let mut lo_val = None;
    let mut hi_val = None;
    for (&val, &freq) in hist {
        let next = seen + freq;
        if lo_val.is_none() && next > lo_rank {
            lo_val = Some(val as f64);
        }
        if hi_val.is_none() && next > hi_rank {
            hi_val = Some(val as f64);
            break;
        }
        seen = next;
    }
    match (lo_val, hi_val) {
        (Some(a), Some(b)) => (a + b) / 2.0,
        _ => 0.0,
    }
}

/// Configuration for [`build_training_fold_core_panel`].
#[derive(Clone, Debug)]
pub struct CorePanelBuildConfig {
    pub k: usize,
    pub input_type: InputType,
    pub min_prevalence: f64,
    pub max_copy_factor: f64,
    pub max_kmers: usize,
    pub fold_id: Option<String>,
}

/// Builds a training-fold single-copy core k-mer panel from 1 to
/// `REVIEWED_COLUMNS` verified training tables.
///
/// For [`InputType::Reads`], every training table must be a counted
/// (non-presence-only) `.ktab` table; baseline depth medians are computed over
/// solid k-mers (`count >= 2`) and only solid occurrences (`count >= 2`) count
/// toward prevalence. For [`InputType::Assembly`], all occurrences
/// (`count >= 1`) enter both the median and prevalence.
///
/// A k-mer is retained when:
/// 1. Its prevalence across the supplied training tables is at least
///    `cfg.min_prevalence`.
/// 2. In every training table carrying that k-mer, its count is at most
///    `sample_median_depth * cfg.max_copy_factor` (excluding multicopy/mobile
///    or plasmid k-mers).
///
/// The caller is responsible for passing only training-fold tables and
/// excluding held-out test genomes.
pub fn build_training_fold_core_panel(
    tables: &[PathBuf],
    cfg: &CorePanelBuildConfig,
) -> Result<CorePanel> {
    ensure!(!tables.is_empty(), "at least one training table required");
    ensure_reviewed(tables.len(), REVIEWED_COLUMNS)?;
    ensure!((MIN_K..=MAX_K).contains(&cfg.k), "unsupported k {}", cfg.k);
    if let Some(id) = &cfg.fold_id {
        ensure_no_control_chars("core panel fold_id", id)?;
    }
    ensure!(
        cfg.min_prevalence.is_finite() && cfg.min_prevalence > 0.0 && cfg.min_prevalence <= 1.0,
        "min_prevalence must be in (0.0, 1.0]"
    );
    ensure!(
        cfg.max_copy_factor.is_finite() && cfg.max_copy_factor >= 1.0,
        "max_copy_factor must be finite and >= 1.0"
    );
    ensure!(cfg.max_kmers >= 1, "max_kmers must be >= 1");

    let want_modality = cfg.input_type.to_modality();
    let mut readers = Vec::with_capacity(tables.len());
    for (idx, p) in tables.iter().enumerate() {
        let r = AnyTableReader::open(p)?;
        ensure!(
            r.k() == cfg.k,
            "k mismatch: training table #{idx} has k={}, expected {}",
            r.k(),
            cfg.k
        );
        let stored = r.modality().with_context(|| {
            format!(
                "training table #{idx} has no InputModality header; expected {}",
                cfg.input_type.as_str()
            )
        })?;
        ensure!(
            stored == want_modality,
            "table modality mismatch: training table #{idx} records {}, expected {}",
            stored.as_str(),
            want_modality.as_str()
        );
        if cfg.input_type == InputType::Reads {
            match &r {
                AnyTableReader::Tab(t) if !t.presence_only => {}
                AnyTableReader::Tab(_) => bail!(
                    "training table #{idx} is presence-only; reads core-panel construction requires counted .ktab tables"
                ),
                _ => bail!(
                    "training table #{idx} has format {}; reads core-panel construction requires counted .ktab tables",
                    r.format().magic_label()
                ),
            }
        }
        readers.push(r);
    }
    #[cfg(test)]
    run_after_panel_open_hook();

    if cfg.k <= MAX_K_U64 {
        build_panel_generic::<u64>(&readers, cfg)
    } else {
        build_panel_generic::<u128>(&readers, cfg)
    }
}

fn build_panel_generic<K: KmerKey>(
    readers: &[AnyTableReader],
    cfg: &CorePanelBuildConfig,
) -> Result<CorePanel> {
    let n_tables = readers.len();
    let space = K::new_space(cfg.k);
    let min_solid = match cfg.input_type {
        InputType::Reads => 2u32,
        InputType::Assembly => 1u32,
    };

    let mut max_allowed = Vec::with_capacity(n_tables);
    for r in readers {
        let med = table_median_count::<K>(r, cfg.input_type)?;
        max_allowed.push(med * cfg.max_copy_factor);
    }

    let mut selected = Vec::new();
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut per_keys: Vec<Vec<K>> = (0..n_tables).map(|_| Vec::new()).collect();
    let mut per_counts: Vec<Vec<u32>> = (0..n_tables).map(|_| Vec::new()).collect();
    let mut cursors = vec![0usize; n_tables];
    let mut heap: BinaryHeap<Reverse<(K, usize)>> = BinaryHeap::with_capacity(n_tables);

    for b in 0..BUCKETS {
        if selected.len() >= cfg.max_kmers {
            break;
        }
        heap.clear();
        for i in 0..n_tables {
            per_keys[i].clear();
            per_counts[i].clear();
            readers[i].read_bucket(
                b,
                &mut kbuf,
                &mut cbuf,
                &mut per_keys[i],
                &mut per_counts[i],
            )?;
            cursors[i] = 0;
            if let Some(&first_key) = per_keys[i].first() {
                heap.push(Reverse((first_key, i)));
            }
        }

        while let Some(Reverse((key, mut idx))) = heap.pop() {
            let mut support = 0usize;
            let mut exceeded_copy_cap = false;

            loop {
                let pos = cursors[idx];
                let c = per_counts[idx][pos];
                cursors[idx] = pos + 1;
                if let Some(&next_key) = per_keys[idx].get(pos + 1) {
                    heap.push(Reverse((next_key, idx)));
                }
                if c >= min_solid {
                    support += 1;
                }
                if (c as f64) > max_allowed[idx] {
                    exceeded_copy_cap = true;
                }

                match heap.peek() {
                    Some(&Reverse((next_k, _))) if next_k == key => {
                        idx = heap.pop().unwrap().0.1;
                    }
                    _ => break,
                }
            }

            let prevalence = support as f64 / n_tables as f64;
            if prevalence >= cfg.min_prevalence && !exceeded_copy_cap {
                selected.push(K::decode(&space, K::unmix(&space, key)));
                if selected.len() >= cfg.max_kmers {
                    break;
                }
            }
        }
    }

    #[cfg(test)]
    run_after_panel_build_decode_hook();
    for r in readers {
        r.verify_digest_slot_and_len()?;
    }

    CorePanel::new(cfg.k, cfg.input_type, cfg.fold_id.clone(), selected)
}

#[cfg(test)]
type DosageHookFn = Box<dyn FnMut()>;

#[cfg(test)]
std::thread_local! {
    static AFTER_DOSAGE_OPEN_HOOK: std::cell::RefCell<Option<DosageHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_VERIFY_DECODE_HOOK: std::cell::RefCell<Option<DosageHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_LOOKUP_DECODE_HOOK: std::cell::RefCell<Option<DosageHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_PANEL_OPEN_HOOK: std::cell::RefCell<Option<DosageHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_MEDIAN_DECODE_HOOK: std::cell::RefCell<Option<DosageHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_PANEL_BUILD_DECODE_HOOK: std::cell::RefCell<Option<DosageHookFn>> =
        std::cell::RefCell::new(None);
}

#[cfg(test)]
fn run_hook_slot(slot: &'static std::thread::LocalKey<std::cell::RefCell<Option<DosageHookFn>>>) {
    slot.with(|cell| {
        if let Some(f) = cell.borrow_mut().as_mut() {
            f();
        }
    });
}

#[cfg(test)]
fn run_after_dosage_open_hook() {
    run_hook_slot(&AFTER_DOSAGE_OPEN_HOOK);
}

#[cfg(test)]
fn run_after_verify_decode_hook() {
    run_hook_slot(&AFTER_VERIFY_DECODE_HOOK);
}

#[cfg(test)]
fn run_after_lookup_decode_hook() {
    run_hook_slot(&AFTER_LOOKUP_DECODE_HOOK);
}

#[cfg(test)]
fn run_after_panel_open_hook() {
    run_hook_slot(&AFTER_PANEL_OPEN_HOOK);
}

#[cfg(test)]
fn run_after_median_decode_hook() {
    run_hook_slot(&AFTER_MEDIAN_DECODE_HOOK);
}

#[cfg(test)]
fn run_after_panel_build_decode_hook() {
    run_hook_slot(&AFTER_PANEL_BUILD_DECODE_HOOK);
}

#[cfg(test)]
struct DosageHookGuard(&'static std::thread::LocalKey<std::cell::RefCell<Option<DosageHookFn>>>);

#[cfg(test)]
impl Drop for DosageHookGuard {
    fn drop(&mut self) {
        self.0.with(|cell| {
            *cell.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_dosage_hook<F: FnMut() + 'static>(
    slot: &'static std::thread::LocalKey<std::cell::RefCell<Option<DosageHookFn>>>,
    hook: F,
) -> DosageHookGuard {
    slot.with(|cell| {
        *cell.borrow_mut() = Some(Box::new(hook));
    });
    DosageHookGuard(slot)
}

#[cfg(test)]
mod tests {
    // All inputs in this unit test module are made up (synthetic).
    use super::*;
    use crate::kcount::format::{write_gr_kset, write_ktab};
    use std::fs::OpenOptions;
    use std::io::{Read, Seek, SeekFrom, Write};

    fn rep_kmer(pattern: &str, k: usize) -> String {
        pattern.chars().cycle().take(k).collect()
    }

    fn xor_byte_in_place(path: &Path, offset: u64, mask: u8) {
        let mut f = OpenOptions::new()
            .read(true)
            .write(true)
            .open(path)
            .unwrap();
        let mut b = [0u8; 1];
        f.seek(SeekFrom::Start(offset)).unwrap();
        f.read_exact(&mut b).unwrap();
        b[0] ^= mask;
        f.seek(SeekFrom::Start(offset)).unwrap();
        f.write_all(&b).unwrap();
        f.sync_data().unwrap();
    }

    fn append_byte_in_place(path: &Path, byte: u8) {
        let mut f = OpenOptions::new().append(true).open(path).unwrap();
        f.write_all(&[byte]).unwrap();
        f.sync_data().unwrap();
    }

    #[test]
    fn median_u32_and_histogram_are_exact_for_even_odd_and_empty() {
        assert_eq!(median_u32(&[]), 0.0);
        assert_eq!(median_u32(&[42]), 42.0);
        assert_eq!(median_u32(&[40, 10, 20]), 20.0);
        assert_eq!(median_u32(&[40, 10, 30, 20]), 25.0);
        assert_eq!(median_u32(&[1, 2, 3, 4]), 2.5);

        let mut hist = BTreeMap::new();
        hist.insert(10, 1);
        hist.insert(20, 1);
        hist.insert(30, 1);
        hist.insert(40, 1);
        assert_eq!(median_from_histogram(&hist, 4), 25.0);

        hist.insert(50, 1);
        assert_eq!(median_from_histogram(&hist, 5), 30.0);
    }

    #[test]
    fn core_panel_requires_valid_mandatory_sha256_over_metadata_and_kmers() {
        let dir = tempfile::tempdir().unwrap();
        let panel = CorePanel::new(
            21,
            InputType::Reads,
            Some("fold-0".to_string()),
            vec![rep_kmer("ACGT", 21), rep_kmer("TGCA", 21)],
        )
        .unwrap();
        assert_eq!(panel.panel_sha256.len(), 64);
        panel.validate().unwrap();

        // Missing panel_sha256 in JSON fails deserialization.
        let mut val = serde_json::to_value(&panel).unwrap();
        val.as_object_mut().unwrap().remove("panel_sha256");
        let missing_path = dir.path().join("missing_sha.json");
        fs::write(&missing_path, serde_json::to_vec(&val).unwrap()).unwrap();
        assert!(CorePanel::load(&missing_path).is_err());

        // Empty panel_sha256 fails validate().
        let mut empty_panel = panel.clone();
        empty_panel.panel_sha256 = String::new();
        assert!(empty_panel.validate().is_err());

        // Tampered panel_sha256 fails validate().
        let mut bad_sha = panel.clone();
        bad_sha.panel_sha256 = "0".repeat(64);
        let err = bad_sha.validate().unwrap_err();
        assert!(format!("{err:#}").contains("sha256 mismatch"));

        // Editing input_type without recomputing panel_sha256 fails validate().
        let mut swapped_mod = panel.clone();
        swapped_mod.input_type = InputType::Assembly;
        let err = swapped_mod.validate().unwrap_err();
        assert!(format!("{err:#}").contains("sha256 mismatch"));

        // Editing or clearing fold_id without recomputing panel_sha256 fails validate().
        let mut tampered_fold = panel.clone();
        tampered_fold.fold_id = Some("fold-TAMPERED".to_string());
        let err = tampered_fold.validate().unwrap_err();
        assert!(format!("{err:#}").contains("sha256 mismatch"));

        let mut cleared_fold = panel.clone();
        cleared_fold.fold_id = None;
        let err = cleared_fold.validate().unwrap_err();
        assert!(format!("{err:#}").contains("sha256 mismatch"));

        // None vs Some("") and embedded newlines produce distinct hashes.
        let h_none = compute_panel_sha256(1, 21, InputType::Reads, None, &panel.kmers);
        let h_empty = compute_panel_sha256(1, 21, InputType::Reads, Some(""), &panel.kmers);
        let h_fold = compute_panel_sha256(1, 21, InputType::Reads, Some("fold-0"), &panel.kmers);
        assert_ne!(h_none, h_empty);
        assert_ne!(h_empty, h_fold);
        assert_ne!(h_none, h_fold);
    }

    #[test]
    fn core_panel_rejects_unsorted_and_non_canonical_kmers() {
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let k0 = rep_kmer("ACGT", k);
        let k1_non_canon = rep_kmer("TGCA", k);
        let panel = CorePanel::new(
            k,
            InputType::Reads,
            Some("fold-0".to_string()),
            vec![k0.clone(), k1_non_canon.clone()],
        )
        .unwrap();
        assert_eq!(panel.kmers, vec![k0, rep_kmer("ATGC", k)]);

        // Unsorted kmers with matching panel_sha256 must fail validate() and load().
        let mut unsorted = panel.clone();
        unsorted.kmers.reverse();
        let err_unsorted = unsorted.validate().unwrap_err();
        assert!(
            format!("{err_unsorted:#}").contains("canonical sorted order"),
            "unsorted kmers unexpected err: {err_unsorted:#}"
        );
        let unsorted_path = dir.path().join("unsorted.json");
        fs::write(&unsorted_path, serde_json::to_vec(&unsorted).unwrap()).unwrap();
        assert!(
            format!("{:#}", CorePanel::load(&unsorted_path).unwrap_err())
                .contains("canonical sorted order")
        );

        // Reverse-complemented (non-canonical) k-mer with matching panel_sha256 must fail.
        let mut non_canon = panel.clone();
        non_canon.kmers[1] = k1_non_canon;
        let err_nc = non_canon.validate().unwrap_err();
        assert!(
            format!("{err_nc:#}").contains("canonical sorted order"),
            "non-canonical kmers unexpected err: {err_nc:#}"
        );
        let nc_path = dir.path().join("non_canon.json");
        fs::write(&nc_path, serde_json::to_vec(&non_canon).unwrap()).unwrap();
        assert!(
            format!("{:#}", CorePanel::load(&nc_path).unwrap_err())
                .contains("canonical sorted order")
        );
    }

    #[test]
    fn panel_sha256_fold_id_domain_separation_and_golden_vectors() {
        let k0 = rep_kmer("ACGT", 21);
        let k1 = rep_kmer("ATGC", 21);
        let kmers = vec![k0.clone(), k1.clone()];

        // Kills M221-07: fold_id=some:{len}: framing separates fold_id from the kmer list.
        let h_some_k0 = compute_panel_sha256(
            1,
            21,
            InputType::Reads,
            Some(&k0),
            std::slice::from_ref(&k1),
        );
        let h_none_both = compute_panel_sha256(1, 21, InputType::Reads, None, &kmers);
        assert_ne!(h_some_k0, h_none_both);

        // Length prefix also separates embedded newlines in fold_id from subsequent k-mers.
        let injected = format!("fold-0\n{k0}");
        let h_injected = compute_panel_sha256(
            1,
            21,
            InputType::Reads,
            Some(&injected),
            std::slice::from_ref(&k1),
        );
        let h_clean = compute_panel_sha256(1, 21, InputType::Reads, Some("fold-0"), &kmers);
        assert_ne!(h_injected, h_clean);

        // Pinned independent SHA-256 golden vectors for Some("fold-0") vs None.
        assert_eq!(
            h_clean,
            "6ed11b1861de29a7d13eac3ad21f3a5a2b8875a551e749fca2ad90694439b729"
        );
        assert_eq!(
            h_none_both,
            "86435a47c5b3d9246ec185e761490a52b9cca55e75029a17b6761d4f5aaf2f14"
        );
    }

    #[test]
    fn assembly_count_zero_training_table_reports_assembly_input_type() {
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let sp = KmerSpace64::new(k);
        let key = sp.mix(sp.canonical(&rep_kmer("ACGT", k)).unwrap());
        let p = dir.path().join("asm_zero.ktab");
        write_ktab(
            &p,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Assembly,
            0,
            0,
            &[(key, 0)],
        )
        .unwrap();

        let err = build_training_fold_core_panel(
            &[p],
            &CorePanelBuildConfig {
                k,
                input_type: InputType::Assembly,
                min_prevalence: 1.0,
                max_copy_factor: 1.5,
                max_kmers: 10,
                fold_id: None,
            },
        )
        .unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains("assembly training table has no solid k-mers"),
            "expected assembly input_type in error message, got: {msg}"
        );
        assert!(
            !msg.contains("reads training table"),
            "error message hardcoded reads for assembly input: {msg}"
        );
    }

    #[test]
    fn post_open_and_post_decode_toctou_rejected_across_dosage_and_panel_build() {
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let sp = KmerSpace64::new(k);
        let s0 = rep_kmer("ACGT", k);
        let s1 = rep_kmer("ATGC", k);
        let k0 = sp.mix(sp.canonical(&s0).unwrap());
        let k1 = sp.mix(sp.canonical(&s1).unwrap());
        let mut keys = vec![k0, k1];
        keys.sort_unstable();

        let panel_reads = CorePanel::new(
            k,
            InputType::Reads,
            Some("fold-0".to_string()),
            vec![s0.clone(), s1.clone()],
        )
        .unwrap();

        let ktab_base = dir.path().join("base_reads.ktab");
        write_ktab(
            &ktab_base,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &[(keys[0], 20), (keys[1], 22)],
        )
        .unwrap();
        let ktab_raw = fs::read(&ktab_base).unwrap();

        let grk_base = dir.path().join("base_asm.grk");
        write_gr_kset(&grk_base, "sample", k, InputModality::Assembly, &keys).unwrap();
        let grk_raw = fs::read(&grk_base).unwrap();

        // 1) extract_sample_dosage: post-open, post-verify-decode, and post-lookup-decode
        //    mutations (both digest slot and trailing-byte append) must all fail.
        for (phase, slot) in [
            ("open", &AFTER_DOSAGE_OPEN_HOOK),
            ("verify_decode", &AFTER_VERIFY_DECODE_HOOK),
            ("lookup_decode", &AFTER_LOOKUP_DECODE_HOOK),
        ] {
            for (kind, expect_err) in [("slot", "digest slot"), ("append", "file length changed")] {
                let p = dir.path().join(format!("dosage_{phase}_{kind}.ktab"));
                fs::write(&p, &ktab_raw).unwrap();
                let p_mut = p.clone();
                let mut fired = false;
                let _g = set_dosage_hook(slot, move || {
                    if !fired {
                        fired = true;
                        if kind == "slot" {
                            xor_byte_in_place(&p_mut, 48, 0x01);
                        } else {
                            append_byte_in_place(&p_mut, 0x00);
                        }
                    }
                });
                let err =
                    extract_sample_dosage(&p, &panel_reads, None, None, &DosageConfig::default())
                        .unwrap_err();
                assert!(
                    format!("{err:#}").contains(expect_err),
                    "extract_sample_dosage {phase} {kind} unexpected err: {err:#}"
                );
            }
        }

        // 2) evaluate_table_core_coverage: post-verify-decode and post-lookup-decode mutations fail.
        for (phase, slot) in [
            ("verify_decode", &AFTER_VERIFY_DECODE_HOOK),
            ("lookup_decode", &AFTER_LOOKUP_DECODE_HOOK),
        ] {
            for (kind, expect_err) in [("slot", "digest slot"), ("append", "file length changed")] {
                let p = dir.path().join(format!("cov_{phase}_{kind}.ktab"));
                fs::write(&p, &ktab_raw).unwrap();
                let reader = AnyTableReader::open(&p).unwrap();
                let p_mut = p.clone();
                let mut fired = false;
                let _g = set_dosage_hook(slot, move || {
                    if !fired {
                        fired = true;
                        if kind == "slot" {
                            xor_byte_in_place(&p_mut, 48, 0x01);
                        } else {
                            append_byte_in_place(&p_mut, 0x00);
                        }
                    }
                });
                let err =
                    evaluate_table_core_coverage(&reader, &panel_reads, &DosageConfig::default())
                        .unwrap_err();
                assert!(
                    format!("{err:#}").contains(expect_err),
                    "evaluate_table_core_coverage {phase} {kind} unexpected err: {err:#}"
                );
            }
        }

        // 3) build_training_fold_core_panel (counted Reads .ktab): post-open, post-median-decode,
        //    and post-panel-build-decode mutations fail.
        let reads_cfg = CorePanelBuildConfig {
            k,
            input_type: InputType::Reads,
            min_prevalence: 1.0,
            max_copy_factor: 1.5,
            max_kmers: 10,
            fold_id: None,
        };
        for (phase, slot) in [
            ("panel_open", &AFTER_PANEL_OPEN_HOOK),
            ("median_decode", &AFTER_MEDIAN_DECODE_HOOK),
            ("panel_build_decode", &AFTER_PANEL_BUILD_DECODE_HOOK),
        ] {
            for (kind, expect_err) in [("slot", "digest slot"), ("append", "file length changed")] {
                let p = dir.path().join(format!("build_reads_{phase}_{kind}.ktab"));
                fs::write(&p, &ktab_raw).unwrap();
                let p_mut = p.clone();
                let mut fired = false;
                let _g = set_dosage_hook(slot, move || {
                    if !fired {
                        fired = true;
                        if kind == "slot" {
                            xor_byte_in_place(&p_mut, 48, 0x01);
                        } else {
                            append_byte_in_place(&p_mut, 0x00);
                        }
                    }
                });
                let err = build_training_fold_core_panel(&[p], &reads_cfg).unwrap_err();
                assert!(
                    format!("{err:#}").contains(expect_err),
                    "build_panel reads {phase} {kind} unexpected err: {err:#}"
                );
            }
        }

        // 4) build_training_fold_core_panel (Assembly .grk): post-open and post-panel-build-decode
        //    mutations fail.
        let asm_cfg = CorePanelBuildConfig {
            k,
            input_type: InputType::Assembly,
            min_prevalence: 1.0,
            max_copy_factor: 1.5,
            max_kmers: 10,
            fold_id: None,
        };
        for (phase, slot) in [
            ("panel_open", &AFTER_PANEL_OPEN_HOOK),
            ("panel_build_decode", &AFTER_PANEL_BUILD_DECODE_HOOK),
        ] {
            for (kind, expect_err) in [("slot", "digest slot"), ("append", "file length changed")] {
                let p = dir.path().join(format!("build_asm_{phase}_{kind}.grk"));
                fs::write(&p, &grk_raw).unwrap();
                let p_mut = p.clone();
                let mut fired = false;
                let _g = set_dosage_hook(slot, move || {
                    if !fired {
                        fired = true;
                        if kind == "slot" {
                            xor_byte_in_place(&p_mut, 40, 0x01);
                        } else {
                            append_byte_in_place(&p_mut, 0x00);
                        }
                    }
                });
                let err = build_training_fold_core_panel(&[p], &asm_cfg).unwrap_err();
                assert!(
                    format!("{err:#}").contains(expect_err),
                    "build_panel asm grk {phase} {kind} unexpected err: {err:#}"
                );
            }
        }
    }

    #[test]
    fn qc_vector_serializes_all_null_when_omitted_and_parses_partial_or_wrapped_json() {
        let dir = tempfile::tempdir().unwrap();

        // Default DosageQcVector must serialize EVERY field as JSON null, zero 0 / 0.0 values.
        let empty = DosageQcVector::default();
        let v = serde_json::to_value(&empty).unwrap();
        let obj = v.as_object().unwrap();
        assert_eq!(obj.len(), 11);
        for (field, fv) in obj {
            assert!(
                fv.is_null(),
                "omitted QC field {field} serialized as {fv}, expected null"
            );
        }

        // Wrapped JSON: {"qc": {...}} beside count-summary keys.
        let wrapped = dir.path().join("wrapped.json");
        fs::write(
            &wrapped,
            r#"{
                "sample": "ignored",
                "k": 31,
                "qc": {
                    "total_reads": 500,
                    "gc_fraction": 0.52,
                    "usable_read_len_median": 150.0,
                    "singleton_fraction": 0.12,
                    "is_fastq": true
                }
            }"#,
        )
        .unwrap();
        let parsed = load_qc_metrics(&wrapped).unwrap();
        assert_eq!(parsed.total_reads, Some(500));
        assert_eq!(parsed.gc_fraction, Some(0.52));
        assert_eq!(parsed.usable_read_len_median, Some(150.0));
        assert_eq!(parsed.singleton_fraction, Some(0.12));
        assert_eq!(parsed.total_bases, None);
        assert_eq!(parsed.n50, None);
        let pv = serde_json::to_value(&parsed).unwrap();
        assert!(pv["total_bases"].is_null());
        assert!(pv["n50"].is_null());

        // Flat JSON: a bare object of QC fields.
        let flat = dir.path().join("flat.json");
        fs::write(&flat, r#"{"total_reads": 42, "n50": 12000}"#).unwrap();
        let parsed_flat = load_qc_metrics(&flat).unwrap();
        assert_eq!(parsed_flat.total_reads, Some(42));
        assert_eq!(parsed_flat.n50, Some(12_000));
        assert_eq!(parsed_flat.gc_fraction, None);
    }

    #[test]
    fn target_panel_load_and_validate_refuse_empty_and_duplicate_kmers() {
        let dir = tempfile::tempdir().unwrap();
        let revcomp = |s: &str| -> String {
            s.bytes()
                .rev()
                .map(|b| match b {
                    b'A' => 'T',
                    b'C' => 'G',
                    b'G' => 'C',
                    b'T' => 'A',
                    _ => unreachable!(),
                })
                .collect()
        };

        let k21 = 21;
        let k0 = rep_kmer("ACGTA", k21);
        let k0_rc = revcomp(&k0);
        assert_ne!(k0, k0_rc);
        let k1 = rep_kmer("CCGGA", k21);

        // Empty target k-mer list is refused and names the offending target.
        let empty_path = dir.path().join("empty_target.json");
        fs::write(
            &empty_path,
            serde_json::to_vec(&serde_json::json!({
                "k": k21,
                "targets": {
                    "ok_locus": [k0],
                    "empty_locus": []
                }
            }))
            .unwrap(),
        )
        .unwrap();
        let err_empty = TargetPanel::load(&empty_path).unwrap_err();
        let msg_empty = format!("{err_empty:#}");
        assert!(
            msg_empty.contains("empty_locus"),
            "empty target error must name offending target, got: {msg_empty}"
        );

        // Exact duplicate k-mer in one target is refused and names the offending target.
        let dup_exact_path = dir.path().join("dup_exact.json");
        fs::write(
            &dup_exact_path,
            serde_json::to_vec(&serde_json::json!({
                "k": k21,
                "targets": {
                    "dup_exact_locus": [k0, k1, k0]
                }
            }))
            .unwrap(),
        )
        .unwrap();
        let err_dup = TargetPanel::load(&dup_exact_path).unwrap_err();
        let msg_dup = format!("{err_dup:#}");
        assert!(
            msg_dup.contains("dup_exact_locus"),
            "exact duplicate error must name offending target, got: {msg_dup}"
        );

        // Reverse-complement duplicate in one target is refused and names the offending target.
        let dup_rc_path = dir.path().join("dup_rc.json");
        fs::write(
            &dup_rc_path,
            serde_json::to_vec(&serde_json::json!({
                "k": k21,
                "targets": {
                    "dup_rc_locus": [k0, k0_rc]
                }
            }))
            .unwrap(),
        )
        .unwrap();
        let err_rc = TargetPanel::load(&dup_rc_path).unwrap_err();
        let msg_rc = format!("{err_rc:#}");
        assert!(
            msg_rc.contains("dup_rc_locus"),
            "revcomp duplicate error must name offending target, got: {msg_rc}"
        );

        // u128 path (k = 45): empty list and reverse-complement duplicate are also refused.
        let k45 = 45;
        let w0 = rep_kmer("ACGTA", k45);
        let w0_rc = revcomp(&w0);
        assert_ne!(w0, w0_rc);
        let u128_empty = TargetPanel {
            k: k45,
            targets: BTreeMap::from([("empty_u128".to_string(), Vec::new())]),
        };
        assert!(format!("{:#}", u128_empty.validate().unwrap_err()).contains("empty_u128"));
        let u128_dup = TargetPanel {
            k: k45,
            targets: BTreeMap::from([("dup_u128".to_string(), vec![w0.clone(), w0_rc])]),
        };
        assert!(format!("{:#}", u128_dup.validate().unwrap_err()).contains("dup_u128"));

        // Same k-mer across two different named targets remains valid.
        let shared_path = dir.path().join("shared_across_targets.json");
        fs::write(
            &shared_path,
            serde_json::to_vec(&serde_json::json!({
                "k": k21,
                "targets": {
                    "locus_a": [k0],
                    "locus_b": [k0, k1]
                }
            }))
            .unwrap(),
        )
        .unwrap();
        TargetPanel::load(&shared_path).unwrap();
    }

    #[test]
    fn qc_vector_validate_and_load_refuse_unknown_keys_bad_ranges_and_non_finite() {
        let dir = tempfile::tempdir().unwrap();

        let bad_files: &[(&str, &str)] = &[
            (
                "misspelled_two",
                r#"{"gc_fractoin": 0.5, "singleton_fractoin": 0.1}"#,
            ),
            ("extra_unknown", r#"{"gc_fraction": 0.5, "extra_key": 1}"#),
            (
                "wrapped_unknown_inner",
                r#"{"sample": "s", "qc": {"gc_fraction": 0.5, "n_readz": 10}}"#,
            ),
            (
                "wrapped_unknown_outer",
                r#"{"qc": {"gc_fraction": 0.5}, "bogus_outer": 1}"#,
            ),
            ("gc_neg", r#"{"gc_fraction": -1.0}"#),
            ("gc_gt_one", r#"{"gc_fraction": 1.01}"#),
            ("singleton_neg", r#"{"singleton_fraction": -0.01}"#),
            ("singleton_gt_one", r#"{"singleton_fraction": 1.5}"#),
            ("len_median_neg", r#"{"usable_read_len_median": -1.0}"#),
            ("len_mean_neg", r#"{"usable_read_len_mean": -0.5}"#),
            ("len_p10_neg", r#"{"usable_read_len_p10": -2.0}"#),
            ("len_p90_neg", r#"{"usable_read_len_p90": -3.0}"#),
            ("gc_string", r#"{"gc_fraction": "0.5"}"#),
            ("gc_bool", r#"{"gc_fraction": true}"#),
            ("gc_overflow", r#"{"gc_fraction": 1e309}"#),
            ("gc_nan_literal", r#"{"gc_fraction": NaN}"#),
            ("gc_inf_literal", r#"{"gc_fraction": Infinity}"#),
            ("reads_neg", r#"{"total_reads": -1}"#),
            ("reads_float", r#"{"total_reads": 10.5}"#),
            ("len_string", r#"{"usable_read_len_median": "150"}"#),
        ];
        for (label, body) in bad_files {
            let p = dir.path().join(format!("bad_qc_{label}.json"));
            fs::write(&p, body).unwrap();
            assert!(
                load_qc_metrics(&p).is_err(),
                "load_qc_metrics unexpectedly accepted {label}: {body}"
            );
        }

        // Direct DosageQcVector deserialization also refuses unknown keys.
        assert!(serde_json::from_str::<DosageQcVector>(r#"{"gc_fractoin": 0.5}"#).is_err());

        // Direct DosageQcVector::validate refuses NaN, +/-Infinity, out-of-range fractions, and negative lengths.
        let bad_vecs: &[(&str, DosageQcVector)] = &[
            (
                "gc_nan",
                DosageQcVector {
                    gc_fraction: Some(f64::NAN),
                    ..Default::default()
                },
            ),
            (
                "gc_inf",
                DosageQcVector {
                    gc_fraction: Some(f64::INFINITY),
                    ..Default::default()
                },
            ),
            (
                "gc_neg",
                DosageQcVector {
                    gc_fraction: Some(-1.0),
                    ..Default::default()
                },
            ),
            (
                "singleton_neg_inf",
                DosageQcVector {
                    singleton_fraction: Some(f64::NEG_INFINITY),
                    ..Default::default()
                },
            ),
            (
                "singleton_gt_one",
                DosageQcVector {
                    singleton_fraction: Some(1.5),
                    ..Default::default()
                },
            ),
            (
                "len_median_nan",
                DosageQcVector {
                    usable_read_len_median: Some(f64::NAN),
                    ..Default::default()
                },
            ),
            (
                "len_mean_inf",
                DosageQcVector {
                    usable_read_len_mean: Some(f64::INFINITY),
                    ..Default::default()
                },
            ),
            (
                "len_p10_neg",
                DosageQcVector {
                    usable_read_len_p10: Some(-0.1),
                    ..Default::default()
                },
            ),
            (
                "len_p90_neg_inf",
                DosageQcVector {
                    usable_read_len_p90: Some(f64::NEG_INFINITY),
                    ..Default::default()
                },
            ),
        ];
        for (label, v) in bad_vecs {
            assert!(
                v.validate().is_err(),
                "DosageQcVector::validate unexpectedly accepted {label}"
            );
        }

        // Valid boundary values (0.0 and 1.0 fractions, 0.0 lengths, the is_fastq and min_qual_applied metadata keys) succeed.
        let ok_path = dir.path().join("ok_boundaries.json");
        fs::write(
            &ok_path,
            r#"{
                "sample": "s",
                "k": 21,
                "qc": {
                    "total_reads": 0,
                    "gc_fraction": 0.0,
                    "singleton_fraction": 1.0,
                    "usable_read_len_median": 0.0,
                    "usable_read_len_mean": 0.0,
                    "usable_read_len_p10": 0.0,
                    "usable_read_len_p90": 0.0,
                    "is_fastq": true,
                    "min_qual_applied": 20
                }
            }"#,
        )
        .unwrap();
        let ok = load_qc_metrics(&ok_path).unwrap();
        assert_eq!(ok.gc_fraction, Some(0.0));
        assert_eq!(ok.singleton_fraction, Some(1.0));
        assert_eq!(ok.usable_read_len_median, Some(0.0));
    }

    #[test]
    fn core_panel_and_build_reject_control_characters_in_fold_id() {
        // Synthetic / made-up inputs only.
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let k0 = rep_kmer("ACGT", k);
        let k1 = rep_kmer("ATGC", k);
        let base = CorePanel::new(k, InputType::Reads, None, vec![k0.clone(), k1.clone()]).unwrap();

        let bad_cases = [
            ("tab", "fold\t_0"),
            ("lf", "fold\n_0"),
            ("cr", "fold\r_0"),
            ("nul", "fold\0_0"),
            ("bel", "fold\x07_0"),
            ("esc", "fold\x1b_0"),
            ("us", "fold\x1f_0"),
            ("del", "fold\x7f_0"),
            ("c1_nel", "fold\u{0085}_0"),
        ];

        let missing = [dir.path().join("missing_train.ktab")];
        for (label, bad) in bad_cases {
            // CorePanel::new refuses control characters in fold_id.
            let err_new = CorePanel::new(
                k,
                InputType::Reads,
                Some(bad.to_string()),
                vec![k0.clone(), k1.clone()],
            )
            .unwrap_err();
            let msg_new = format!("{err_new:#}");
            assert!(
                msg_new.contains("control characters") && msg_new.contains("fold_id"),
                "CorePanel::new {label}: unexpected error: {msg_new}"
            );

            // CorePanel::validate and CorePanel::load refuse control characters even when
            // panel_sha256 matches the mutated fold_id.
            let forged = CorePanel {
                schema_version: 1,
                k,
                input_type: InputType::Reads,
                fold_id: Some(bad.to_string()),
                panel_sha256: compute_panel_sha256(1, k, InputType::Reads, Some(bad), &base.kmers),
                kmers: base.kmers.clone(),
            };
            let err_val = forged.validate().unwrap_err();
            assert!(
                format!("{err_val:#}").contains("control characters"),
                "CorePanel::validate {label}: unexpected error: {err_val:#}"
            );
            let panel_path = dir.path().join(format!("forged_fold_{label}.json"));
            fs::write(&panel_path, serde_json::to_vec(&forged).unwrap()).unwrap();
            let err_load = CorePanel::load(&panel_path).unwrap_err();
            assert!(
                format!("{err_load:#}").contains("control characters"),
                "CorePanel::load {label}: unexpected error: {err_load:#}"
            );

            // build_training_fold_core_panel refuses bad fold_id before opening tables.
            let err_build = build_training_fold_core_panel(
                &missing,
                &CorePanelBuildConfig {
                    k,
                    input_type: InputType::Reads,
                    min_prevalence: 1.0,
                    max_copy_factor: 1.5,
                    max_kmers: 10,
                    fold_id: Some(bad.to_string()),
                },
            )
            .unwrap_err();
            assert!(
                format!("{err_build:#}").contains("control characters"),
                "build_training_fold_core_panel {label}: unexpected error: {err_build:#}"
            );
        }

        // Clean printable ASCII (including space and ~) and non-control UTF-8 succeed.
        for (idx, clean) in ["fold 1_a-b.~", "fold_é"].iter().enumerate() {
            let p = CorePanel::new(
                k,
                InputType::Reads,
                Some((*clean).to_string()),
                vec![k0.clone(), k1.clone()],
            )
            .unwrap();
            p.validate().unwrap();
            let path = dir.path().join(format!("clean_fold_{idx}.json"));
            fs::write(&path, serde_json::to_vec(&p).unwrap()).unwrap();
            let loaded = CorePanel::load(&path).unwrap();
            assert_eq!(loaded.fold_id.as_deref(), Some(*clean));
        }
    }

    #[test]
    fn target_panel_rejects_control_characters_in_target_names() {
        // Synthetic / made-up inputs only.
        let dir = tempfile::tempdir().unwrap();
        let bad_cases = [
            ("tab", "loc\tus"),
            ("lf", "loc\nus"),
            ("cr", "loc\rus"),
            ("nul", "loc\0us"),
            ("bel", "loc\x07us"),
            ("esc", "loc\x1bus"),
            ("us", "loc\x1fus"),
            ("del", "loc\x7fus"),
            ("c1_nel", "loc\u{0085}us"),
        ];

        for k in [21usize, 45usize] {
            let k0 = rep_kmer("ACGTA", k);
            let k1 = rep_kmer("CCGGA", k);

            for (label, bad) in bad_cases {
                let tp = TargetPanel {
                    k,
                    targets: BTreeMap::from([
                        ("ok_locus".to_string(), vec![k0.clone()]),
                        (bad.to_string(), vec![k1.clone()]),
                    ]),
                };
                let err_val = tp.validate().unwrap_err();
                let msg_val = format!("{err_val:#}");
                assert!(
                    msg_val.contains("control characters") && msg_val.contains("target name"),
                    "TargetPanel::validate k={k} {label}: unexpected error: {msg_val}"
                );

                let path = dir.path().join(format!("bad_target_k{k}_{label}.json"));
                fs::write(&path, serde_json::to_vec(&tp).unwrap()).unwrap();
                let err_load = TargetPanel::load(&path).unwrap_err();
                assert!(
                    format!("{err_load:#}").contains("control characters"),
                    "TargetPanel::load k={k} {label}: unexpected error: {err_load:#}"
                );
            }

            // Clean non-control target names succeed.
            let clean_tp = TargetPanel {
                k,
                targets: BTreeMap::from([
                    ("locus 1_a-b.~".to_string(), vec![k0]),
                    ("locus_é".to_string(), vec![k1]),
                ]),
            };
            clean_tp.validate().unwrap();
            let ok_path = dir.path().join(format!("clean_target_k{k}.json"));
            fs::write(&ok_path, serde_json::to_vec(&clean_tp).unwrap()).unwrap();
            let loaded = TargetPanel::load(&ok_path).unwrap();
            assert_eq!(loaded.targets.len(), 2);
        }
    }

    #[test]
    fn dosage_config_rejects_control_characters_in_sample_name_and_expected_fold_id() {
        // Synthetic / made-up inputs only.
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let sp = KmerSpace64::new(k);
        let s0 = rep_kmer("ACGT", k);
        let s1 = rep_kmer("ATGC", k);
        let panel = CorePanel::new(
            k,
            InputType::Reads,
            Some("fold-clean".to_string()),
            vec![s0.clone(), s1.clone()],
        )
        .unwrap();

        let mut entries = vec![
            (sp.mix(sp.canonical(&s0).unwrap()), 20u32),
            (sp.mix(sp.canonical(&s1).unwrap()), 22u32),
        ];
        entries.sort_unstable_by_key(|&(key, _)| key);
        let tab = dir.path().join("reads.ktab");
        write_ktab(&tab, "sample", k, InputModality::Reads, 1, 0, &entries).unwrap();
        let reader = AnyTableReader::open(&tab).unwrap();
        let missing = dir.path().join("does_not_exist.ktab");

        let bad_cases = [
            ("tab", "bad\tname"),
            ("lf", "bad\nname"),
            ("cr", "bad\rname"),
            ("nul", "bad\0name"),
            ("bel", "bad\x07name"),
            ("esc", "bad\x1bname"),
            ("us", "bad\x1fname"),
            ("del", "bad\x7fname"),
            ("c1_nel", "bad\u{0085}name"),
        ];

        for (label, bad) in bad_cases {
            let bad_name_cfg = DosageConfig {
                sample_name: bad.to_string(),
                ..Default::default()
            };
            // Rejects before opening a missing table.
            let err_miss =
                extract_sample_dosage(&missing, &panel, None, None, &bad_name_cfg).unwrap_err();
            assert!(
                format!("{err_miss:#}").contains("control characters"),
                "extract missing name {label}: unexpected error: {err_miss:#}"
            );
            let err_real =
                extract_sample_dosage(&tab, &panel, None, None, &bad_name_cfg).unwrap_err();
            assert!(
                format!("{err_real:#}").contains("control characters"),
                "extract real name {label}: unexpected error: {err_real:#}"
            );
            let err_cov = evaluate_table_core_coverage(&reader, &panel, &bad_name_cfg).unwrap_err();
            assert!(
                format!("{err_cov:#}").contains("control characters"),
                "coverage name {label}: unexpected error: {err_cov:#}"
            );

            let bad_fold_cfg = DosageConfig {
                expected_fold_id: Some(bad.to_string()),
                ..Default::default()
            };
            let err_ef_miss =
                extract_sample_dosage(&missing, &panel, None, None, &bad_fold_cfg).unwrap_err();
            assert!(
                format!("{err_ef_miss:#}").contains("control characters"),
                "extract missing expected_fold_id {label}: unexpected error: {err_ef_miss:#}"
            );
            let err_ef_cov =
                evaluate_table_core_coverage(&reader, &panel, &bad_fold_cfg).unwrap_err();
            assert!(
                format!("{err_ef_cov:#}").contains("control characters"),
                "coverage expected_fold_id {label}: unexpected error: {err_ef_cov:#}"
            );
        }

        // Clean non-control sample names pass and appear in SampleDosageReport.
        for clean in ["sample 1_a-b.~", "sample_é"] {
            let cfg = DosageConfig {
                sample_name: clean.to_string(),
                expected_fold_id: Some("fold-clean".to_string()),
                ..Default::default()
            };
            let rep = extract_sample_dosage(&tab, &panel, None, None, &cfg).unwrap();
            assert_eq!(rep.sample, clean);
            assert_eq!(rep.dosage_status, DosageStatus::Ok);
            let (status, _, _) = evaluate_table_core_coverage(&reader, &panel, &cfg).unwrap();
            assert_eq!(status, DosageStatus::Ok);
        }
    }

    #[test]
    fn core_panel_and_build_reject_all_65_control_chars_at_boundaries() {
        // Synthetic / made-up inputs only.
        let all_65 = crate::kcount::all_65_control_chars();
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let sp = KmerSpace64::new(k);
        let k0 = rep_kmer("ACGT", k);
        let k1 = rep_kmer("ATGC", k);
        let base = CorePanel::new(k, InputType::Reads, None, vec![k0.clone(), k1.clone()]).unwrap();
        let missing = [dir.path().join("missing_train.ktab")];

        let mut entries = vec![
            (sp.mix(sp.canonical(&k0).unwrap()), 20u32),
            (sp.mix(sp.canonical(&k1).unwrap()), 22u32),
        ];
        entries.sort_unstable_by_key(|&(key, _)| key);
        let real_tab = dir.path().join("train.ktab");
        write_ktab(&real_tab, "sample", k, InputModality::Reads, 1, 0, &entries).unwrap();

        let mut checked = 0usize;
        for &c in &all_65 {
            for (pos, bad) in [
                ("start", format!("{c}fold")),
                ("middle", format!("fo{c}ld")),
                ("end", format!("fold{c}")),
            ] {
                let err_new = CorePanel::new(
                    k,
                    InputType::Reads,
                    Some(bad.clone()),
                    vec![k0.clone(), k1.clone()],
                )
                .unwrap_err();
                assert!(
                    format!("{err_new:#}").contains("control characters"),
                    "CorePanel::new U+{:04X} ({pos}): {err_new:#}",
                    c as u32
                );

                let forged = CorePanel {
                    schema_version: 1,
                    k,
                    input_type: InputType::Reads,
                    fold_id: Some(bad.clone()),
                    panel_sha256: compute_panel_sha256(
                        1,
                        k,
                        InputType::Reads,
                        Some(&bad),
                        &base.kmers,
                    ),
                    kmers: base.kmers.clone(),
                };
                let err_val = forged.validate().unwrap_err();
                assert!(
                    format!("{err_val:#}").contains("control characters"),
                    "CorePanel::validate U+{:04X} ({pos}): {err_val:#}",
                    c as u32
                );

                let err_build = build_training_fold_core_panel(
                    &missing,
                    &CorePanelBuildConfig {
                        k,
                        input_type: InputType::Reads,
                        min_prevalence: 1.0,
                        max_copy_factor: 1.5,
                        max_kmers: 10,
                        fold_id: Some(bad),
                    },
                )
                .unwrap_err();
                assert!(
                    format!("{err_build:#}").contains("control characters"),
                    "build_training_fold_core_panel U+{:04X} ({pos}): {err_build:#}",
                    c as u32
                );
                checked += 1;
            }
        }
        assert_eq!(checked, 195);

        // Leading and trailing boundary controls on CorePanel::load (JSON) and
        // build_training_fold_core_panel (real table).
        for (label, c) in [
            ("tab", '\t'),
            ("lf", '\n'),
            ("nel", '\u{0085}'),
            ("nul", '\0'),
            ("us", '\x1f'),
            ("del", '\x7f'),
            ("c1_start", '\u{0080}'),
            ("c1_end", '\u{009f}'),
        ] {
            for (end_lbl, bad) in [
                ("leading", format!("{c}fold")),
                ("trailing", format!("fold{c}")),
            ] {
                let forged = CorePanel {
                    schema_version: 1,
                    k,
                    input_type: InputType::Reads,
                    fold_id: Some(bad.clone()),
                    panel_sha256: compute_panel_sha256(
                        1,
                        k,
                        InputType::Reads,
                        Some(&bad),
                        &base.kmers,
                    ),
                    kmers: base.kmers.clone(),
                };
                let path = dir.path().join(format!("forged_{label}_{end_lbl}.json"));
                fs::write(&path, serde_json::to_vec(&forged).unwrap()).unwrap();
                let err_load = CorePanel::load(&path).unwrap_err();
                assert!(
                    format!("{err_load:#}").contains("control characters"),
                    "CorePanel::load {label} {end_lbl}: {err_load:#}"
                );

                let err_build = build_training_fold_core_panel(
                    std::slice::from_ref(&real_tab),
                    &CorePanelBuildConfig {
                        k,
                        input_type: InputType::Reads,
                        min_prevalence: 1.0,
                        max_copy_factor: 1.5,
                        max_kmers: 10,
                        fold_id: Some(bad),
                    },
                )
                .unwrap_err();
                assert!(
                    format!("{err_build:#}").contains("control characters"),
                    "build_training_fold_core_panel real {label} {end_lbl}: {err_build:#}"
                );
            }
        }

        // Clean fold_id with leading/trailing ASCII spaces still succeeds.
        let clean_fold = " fold-clean ";
        let built = build_training_fold_core_panel(
            std::slice::from_ref(&real_tab),
            &CorePanelBuildConfig {
                k,
                input_type: InputType::Reads,
                min_prevalence: 1.0,
                max_copy_factor: 1.5,
                max_kmers: 10,
                fold_id: Some(clean_fold.to_string()),
            },
        )
        .unwrap();
        assert_eq!(built.fold_id.as_deref(), Some(clean_fold));
        built.validate().unwrap();
        let ok_path = dir.path().join("clean_space_panel.json");
        fs::write(&ok_path, serde_json::to_vec(&built).unwrap()).unwrap();
        assert_eq!(
            CorePanel::load(&ok_path).unwrap().fold_id.as_deref(),
            Some(clean_fold)
        );
    }

    #[test]
    fn target_panel_and_dosage_config_reject_all_65_control_chars_at_boundaries() {
        // Synthetic / made-up inputs only.
        let all_65 = crate::kcount::all_65_control_chars();
        let dir = tempfile::tempdir().unwrap();
        let k21 = 21;
        let sp = KmerSpace64::new(k21);
        let s0 = rep_kmer("ACGT", k21);
        let s1 = rep_kmer("ATGC", k21);
        let t0 = rep_kmer("CCGGA", k21);
        let t0_k45 = rep_kmer("CCGGA", 45);
        let panel = CorePanel::new(
            k21,
            InputType::Reads,
            Some("fold-clean".to_string()),
            vec![s0.clone(), s1.clone()],
        )
        .unwrap();

        let mut entries = vec![
            (sp.mix(sp.canonical(&s0).unwrap()), 20u32),
            (sp.mix(sp.canonical(&s1).unwrap()), 22u32),
            (sp.mix(sp.canonical(&t0).unwrap()), 40u32),
        ];
        entries.sort_unstable_by_key(|&(key, _)| key);
        let tab = dir.path().join("reads.ktab");
        write_ktab(&tab, "sample", k21, InputModality::Reads, 1, 0, &entries).unwrap();
        let reader = AnyTableReader::open(&tab).unwrap();
        let missing = dir.path().join("does_not_exist.ktab");

        // 1) All 65 control chars at start, middle, and end (195 cases) on
        //    TargetPanel::validate (k=21 and k=45) and validate_dosage_config
        //    (both sample_name and expected_fold_id).
        let mut checked = 0usize;
        for &c in &all_65 {
            for (pos, bad) in [
                ("start", format!("{c}clean")),
                ("middle", format!("cl{c}ean")),
                ("end", format!("clean{c}")),
            ] {
                for (k, kmer) in [(k21, &t0), (45usize, &t0_k45)] {
                    let tp = TargetPanel {
                        k,
                        targets: BTreeMap::from([(bad.clone(), vec![kmer.clone()])]),
                    };
                    let err_tp = tp.validate().unwrap_err();
                    assert!(
                        format!("{err_tp:#}").contains("control characters"),
                        "TargetPanel::validate k={k} U+{:04X} ({pos}): {err_tp:#}",
                        c as u32
                    );
                }

                let err_dn = validate_dosage_config(&DosageConfig {
                    sample_name: bad.clone(),
                    ..Default::default()
                })
                .unwrap_err();
                assert!(
                    format!("{err_dn:#}").contains("control characters"),
                    "validate_dosage_config sample_name U+{:04X} ({pos}): {err_dn:#}",
                    c as u32
                );

                let err_ef = validate_dosage_config(&DosageConfig {
                    expected_fold_id: Some(bad),
                    ..Default::default()
                })
                .unwrap_err();
                assert!(
                    format!("{err_ef:#}").contains("control characters"),
                    "validate_dosage_config expected_fold_id U+{:04X} ({pos}): {err_ef:#}",
                    c as u32
                );
                checked += 1;
            }
        }
        assert_eq!(checked, 195);

        // 2) Leading and trailing boundary controls separately across TargetPanel::load,
        //    extract_sample_dosage (missing + real table, sample_name + expected_fold_id + targets),
        //    and evaluate_table_core_coverage (sample_name + expected_fold_id).
        for (label, c) in [
            ("tab", '\t'),
            ("lf", '\n'),
            ("nel", '\u{0085}'),
            ("nul", '\0'),
            ("us", '\x1f'),
            ("del", '\x7f'),
            ("c1_start", '\u{0080}'),
            ("c1_end", '\u{009f}'),
        ] {
            for (end_lbl, bad) in [
                ("leading", format!("{c}name")),
                ("trailing", format!("name{c}")),
            ] {
                let tp = TargetPanel {
                    k: k21,
                    targets: BTreeMap::from([
                        ("ok_locus".to_string(), vec![s0.clone()]),
                        (bad.clone(), vec![t0.clone()]),
                    ]),
                };
                let tp_path = dir.path().join(format!("tp_{label}_{end_lbl}.json"));
                fs::write(&tp_path, serde_json::to_vec(&tp).unwrap()).unwrap();
                let err_tp_load = TargetPanel::load(&tp_path).unwrap_err();
                assert!(
                    format!("{err_tp_load:#}").contains("control characters"),
                    "TargetPanel::load {label} {end_lbl}: {err_tp_load:#}"
                );
                let err_tp_ext =
                    extract_sample_dosage(&tab, &panel, Some(&tp), None, &DosageConfig::default())
                        .unwrap_err();
                assert!(
                    format!("{err_tp_ext:#}").contains("control characters"),
                    "extract_sample_dosage target {label} {end_lbl}: {err_tp_ext:#}"
                );

                let bad_name_cfg = DosageConfig {
                    sample_name: bad.clone(),
                    ..Default::default()
                };
                for (where_lbl, res) in [
                    (
                        "extract missing name",
                        extract_sample_dosage(&missing, &panel, None, None, &bad_name_cfg)
                            .map(|_| ()),
                    ),
                    (
                        "extract real name",
                        extract_sample_dosage(&tab, &panel, None, None, &bad_name_cfg).map(|_| ()),
                    ),
                    (
                        "coverage name",
                        evaluate_table_core_coverage(&reader, &panel, &bad_name_cfg).map(|_| ()),
                    ),
                ] {
                    let err = res.unwrap_err();
                    assert!(
                        format!("{err:#}").contains("control characters"),
                        "{where_lbl} {label} {end_lbl}: {err:#}"
                    );
                }

                let bad_ef_cfg = DosageConfig {
                    expected_fold_id: Some(bad),
                    ..Default::default()
                };
                for (where_lbl, res) in [
                    (
                        "extract missing expected_fold_id",
                        extract_sample_dosage(&missing, &panel, None, None, &bad_ef_cfg)
                            .map(|_| ()),
                    ),
                    (
                        "extract real expected_fold_id",
                        extract_sample_dosage(&tab, &panel, None, None, &bad_ef_cfg).map(|_| ()),
                    ),
                    (
                        "coverage expected_fold_id",
                        evaluate_table_core_coverage(&reader, &panel, &bad_ef_cfg).map(|_| ()),
                    ),
                ] {
                    let err = res.unwrap_err();
                    assert!(
                        format!("{err:#}").contains("control characters"),
                        "{where_lbl} {label} {end_lbl}: {err:#}"
                    );
                }
            }
        }

        // Clean names with leading/trailing ASCII space still pass.
        let clean_tp = TargetPanel {
            k: k21,
            targets: BTreeMap::from([(" locus ".to_string(), vec![t0])]),
        };
        clean_tp.validate().unwrap();
        let clean_cfg = DosageConfig {
            sample_name: " sample ".to_string(),
            expected_fold_id: Some("fold-clean".to_string()),
            ..Default::default()
        };
        validate_dosage_config(&clean_cfg).unwrap();
        let rep = extract_sample_dosage(&tab, &panel, Some(&clean_tp), None, &clean_cfg).unwrap();
        assert_eq!(rep.sample, " sample ");
        assert_eq!(rep.targets[0].target, " locus ");
        assert_eq!(
            evaluate_table_core_coverage(&reader, &panel, &clean_cfg)
                .unwrap()
                .0,
            DosageStatus::Ok
        );
    }
}
