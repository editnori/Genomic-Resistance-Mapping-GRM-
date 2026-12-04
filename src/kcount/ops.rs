//! Streaming bucket-by-bucket set algebra (`union`, `intersect`, `diff`,
//! `symdiff`) and `matrix-export` capped at 4,096 tables (`pa`, `counts`,
//! `dosage`, `sparse`, `dense`) across `.kset` v1 (`GRMKSET1`, unchecked),
//! `.grk` (`GRMKGR1\0`), and `.ktab` (`GRMKTB1\0`) tables.
//!
//! All entry points enforce `crate::matrix::REVIEWED_COLUMNS` (4,096 inputs)
//! before opening any input file, verify input SHA-256 digests when present,
//! enforce output path extensions, refuse silent `u32` count clamping unless
//! `--allow-saturation` is explicitly enabled, and default sample labels to
//! `"sample"` (for set ops) or `"s000001"`.. (for `matrix-export`) so input
//! filenames and paths are never copied into outputs.

use crate::confine;
use crate::fnv::Fnv;
use crate::kcount::dosage::{
    CorePanel, DosageConfig, DosageStatus, evaluate_table_core_coverage, validate_dosage_config,
};
use crate::kcount::format::{
    AnyTableReader, DEFAULT_SAMPLE_NAME, InputModality, KtabWriteMeta, MAX_COUNT, TableFormat,
    check_output_extension, encode_bucket_counts, encode_bucket_keys, hex_bytes,
    write_gr_kset_from_buckets, write_ktab_from_buckets,
};
use crate::kcount::key::{KmerKey, MAX_K_U64};
use crate::kcount::{ensure_no_control_chars, write_json_atomic};
use crate::kset::BUCKETS;
use crate::matrix::{REVIEWED_COLUMNS, ensure_reviewed};
use anyhow::{Context, Result, bail, ensure};
use ring::digest::{Context as Sha256Context, SHA256};
use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Set algebra operation applied across 2 to `REVIEWED_COLUMNS` k-mer tables.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SetOp {
    /// Keys present in at least one input; counts are summed with checked
    /// `u64` arithmetic and capped at `2^32 - 1` only under
    /// `--allow-saturation`.
    Union,
    /// Keys present in every input; counts take the minimum across inputs.
    Intersect,
    /// Keys present in input 0 and absent from all subsequent inputs.
    Diff,
    /// Keys present in an odd number of inputs (exact symmetric difference for
    /// 2 inputs; counts summed across carrying inputs).
    SymDiff,
}

/// Configuration for [`run_set_op`].
#[derive(Clone, Debug)]
pub struct SetOpConfig {
    pub sample_name: String,
    pub presence_only_out: bool,
    pub allow_saturation: bool,
}

impl Default for SetOpConfig {
    fn default() -> Self {
        Self {
            sample_name: DEFAULT_SAMPLE_NAME.to_string(),
            presence_only_out: false,
            allow_saturation: false,
        }
    }
}

/// Summary returned by [`run_set_op`]. Contains no input or output paths.
///
/// `saturated_counts` counts keys whose summed count exceeded `2^32 - 1`
/// during this operation; an input `.ktab` that already carried a saturated
/// `u32::MAX` entry passed through unchanged does not propagate
/// `saturated_counts` because `.ktab` stores no per-key saturation bit.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct SetOpSummary {
    pub op: SetOp,
    pub format: String,
    pub k: usize,
    pub sample: String,
    pub modality: InputModality,
    pub n_inputs: usize,
    pub n_kmers_out: u64,
    pub max_count_out: u32,
    pub saturated_counts: u64,
    pub counts_saturated: bool,
    pub presence_only: bool,
    pub fnv64: String,
    pub keys_sha256: String,
}

/// Feature value encoding mode for [`export_matrix`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MatrixMode {
    Pa,
    Counts,
    Dosage,
}

/// Output matrix file layout for [`export_matrix`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MatrixLayout {
    Sparse,
    Dense,
}

/// Configuration for [`export_matrix`].
#[derive(Clone, Debug)]
pub struct MatrixExportConfig {
    pub mode: MatrixMode,
    pub layout: MatrixLayout,
    pub min_support: usize,
    pub max_support: Option<usize>,
    pub min_prevalence: Option<f64>,
    pub max_prevalence: Option<f64>,
    pub sample_names: Option<Vec<String>>,
    pub core_panel: Option<CorePanel>,
    pub dosage: DosageConfig,
}

impl Default for MatrixExportConfig {
    fn default() -> Self {
        Self {
            mode: MatrixMode::Pa,
            layout: MatrixLayout::Sparse,
            min_support: 1,
            max_support: None,
            min_prevalence: None,
            max_prevalence: None,
            sample_names: None,
            core_panel: None,
            dosage: DosageConfig::default(),
        }
    }
}

/// Per-sample missingness metadata recorded in `missing_mask.tsv` and
/// `manifest.json`.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct SampleMaskEntry {
    pub sample_idx: usize,
    pub sample: String,
    pub missing_core_coverage: bool,
    pub dosage_status: Option<DosageStatus>,
    pub d_core: Option<f64>,
    pub core_breadth: Option<f64>,
}

/// Deterministic manifest written to `<out_dir>/manifest.json`. Contains no
/// input file stems or paths.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct MatrixManifest {
    pub schema_version: u32,
    pub k: usize,
    pub mode: MatrixMode,
    pub layout: MatrixLayout,
    pub n_samples: usize,
    pub n_features: u64,
    pub n_missing_samples: usize,
    pub samples: Vec<SampleMaskEntry>,
    pub sha256_features: String,
    pub sha256_matrix: String,
    pub sha256_missing_mask: String,
}

struct HashedPartWriter {
    path: PathBuf,
    part: PathBuf,
    writer: Option<BufWriter<File>>,
    sha: Sha256Context,
}

impl HashedPartWriter {
    fn create(path: PathBuf) -> Result<Self> {
        confine::regular_or_absent(&path)?;
        let part = confine::suffixed(&path, ".part");
        let file = confine::create_part(&part)?;
        Ok(Self {
            path,
            part,
            writer: Some(BufWriter::new(file)),
            sha: Sha256Context::new(&SHA256),
        })
    }

    fn write_all(&mut self, bytes: &[u8]) -> Result<()> {
        self.writer
            .as_mut()
            .expect("part writer still open")
            .write_all(bytes)?;
        self.sha.update(bytes);
        Ok(())
    }

    fn finish(mut self) -> Result<String> {
        if let Some(mut w) = self.writer.take() {
            w.flush()?;
        }
        confine::replace_with(&self.part, &self.path)?;
        Ok(hex_bytes(self.sha.clone().finish().as_ref()))
    }
}

impl Drop for HashedPartWriter {
    fn drop(&mut self) {
        self.writer.take();
        if confine::regular_or_absent(&self.part).unwrap_or(false) {
            let _ = fs::remove_file(&self.part);
        }
    }
}

/// Propagates `InputModality::Reads` or `InputModality::Assembly` only when
/// every input table agrees on that modality; otherwise returns `Unknown`.
fn resolve_output_modality(readers: &[AnyTableReader]) -> InputModality {
    let mut shared: Option<InputModality> = None;
    for r in readers {
        let m = r.modality().unwrap_or(InputModality::Unknown);
        match m {
            InputModality::Unknown => return InputModality::Unknown,
            InputModality::Assembly | InputModality::Reads => match shared {
                None => shared = Some(m),
                Some(prev) if prev == m => {}
                Some(_) => return InputModality::Unknown,
            },
        }
    }
    shared.unwrap_or(InputModality::Unknown)
}

fn resolve_sample_names(n_samples: usize, supplied: Option<&[String]>) -> Result<Vec<String>> {
    match supplied {
        None => Ok((0..n_samples).map(|i| format!("s{:06}", i + 1)).collect()),
        Some(names) => {
            ensure!(
                names.len() == n_samples,
                "--sample-names provided {} names for {n_samples} inputs",
                names.len()
            );
            let mut seen = FxHashSet::default();
            for name in names {
                ensure!(!name.is_empty(), "sample name must not be empty");
                ensure_no_control_chars("sample name", name)?;
                ensure!(seen.insert(name.as_str()), "duplicate sample name {name:?}");
            }
            Ok(names.to_vec())
        }
    }
}

fn open_and_verify_tables(inputs: &[PathBuf]) -> Result<(Vec<AnyTableReader>, usize)> {
    let mut readers = Vec::with_capacity(inputs.len());
    for p in inputs {
        let r = AnyTableReader::open(p)?;
        readers.push(r);
    }
    let k = readers[0].k();
    for (idx, r) in readers.iter().enumerate().skip(1) {
        ensure!(
            r.k() == k,
            "k mismatch across inputs: input #{idx} has k={}, expected k={k}",
            r.k()
        );
    }
    #[cfg(test)]
    run_after_ops_open_hook();
    Ok((readers, k))
}

fn validate_ktab_input_totals(
    readers: &[AnyTableReader],
    observed_min: &[u32],
    observed_max: &[u32],
    at_cap: &[u64],
) -> Result<()> {
    for (i, reader) in readers.iter().enumerate() {
        if let AnyTableReader::Tab(t) = reader {
            if t.n_kmers > 0 {
                ensure!(
                    t.min_count <= observed_min[i],
                    "input #{i} ktab header min_count ({}) exceeds decoded minimum count ({})",
                    t.min_count,
                    observed_min[i]
                );
            }
            ensure!(
                observed_max[i] == t.max_count_observed,
                "input #{i} ktab header max_count_observed ({}) != decoded max ({})",
                t.max_count_observed,
                observed_max[i]
            );
            ensure!(
                t.saturated_counts <= at_cap[i],
                "input #{i} ktab header saturated_counts ({}) exceeds decoded counts at u32::MAX ({})",
                t.saturated_counts,
                at_cap[i]
            );
        }
        reader.verify_digest_slot_and_len()?;
    }
    Ok(())
}

/// Runs a streaming bucket-by-bucket merge-join set operation (`union`,
/// `intersect`, `diff`, or `symdiff`) across 2 to `REVIEWED_COLUMNS` tables.
pub fn run_set_op(
    op: SetOp,
    inputs: &[PathBuf],
    out_path: &Path,
    cfg: &SetOpConfig,
) -> Result<SetOpSummary> {
    ensure!(
        inputs.len() >= 2,
        "set operation requires at least 2 inputs"
    );
    ensure_reviewed(inputs.len(), REVIEWED_COLUMNS)?;
    ensure_no_control_chars("sample name", &cfg.sample_name)?;
    let out_fmt = if cfg.presence_only_out {
        TableFormat::GrKset
    } else {
        TableFormat::Ktab
    };
    check_output_extension(out_path, out_fmt)?;

    let (readers, k) = open_and_verify_tables(inputs)?;
    let modality = resolve_output_modality(&readers);
    if k <= MAX_K_U64 {
        run_set_op_generic::<u64>(op, &readers, k, modality, out_path, cfg)
    } else {
        run_set_op_generic::<u128>(op, &readers, k, modality, out_path, cfg)
    }
}

fn run_set_op_generic<K: KmerKey>(
    op: SetOp,
    readers: &[AnyTableReader],
    k: usize,
    modality: InputModality,
    out_path: &Path,
    cfg: &SetOpConfig,
) -> Result<SetOpSummary> {
    let n_inputs = readers.len();
    let mut bucket_counts = [0u32; BUCKETS];
    let mut key_payloads = vec![Vec::new(); BUCKETS];
    let mut count_payloads = vec![Vec::new(); BUCKETS];

    let mut fnv = Fnv::new();
    let mut keys_sha = Sha256Context::new(&SHA256);
    let mut n_kmers_out = 0u64;
    let mut min_count_out = u32::MAX;
    let mut max_count_out = 0u32;
    let mut saturated_counts = 0u64;
    let mut all_ones = true;

    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut per_input_keys: Vec<Vec<K>> = (0..n_inputs).map(|_| Vec::new()).collect();
    let mut per_input_counts: Vec<Vec<u32>> = (0..n_inputs).map(|_| Vec::new()).collect();
    let mut in_observed_min = vec![u32::MAX; n_inputs];
    let mut in_observed_max = vec![0u32; n_inputs];
    let mut in_at_cap = vec![0u64; n_inputs];
    let mut cursors = vec![0usize; n_inputs];
    let mut heap: BinaryHeap<Reverse<(K, usize)>> = BinaryHeap::with_capacity(n_inputs);
    let mut out_keys: Vec<K> = Vec::new();
    let mut out_counts: Vec<u32> = Vec::new();

    for b in 0..BUCKETS {
        heap.clear();
        for i in 0..n_inputs {
            per_input_keys[i].clear();
            per_input_counts[i].clear();
            readers[i].read_bucket(
                b,
                &mut kbuf,
                &mut cbuf,
                &mut per_input_keys[i],
                &mut per_input_counts[i],
            )?;
            if let Some(&mn) = per_input_counts[i].iter().min() {
                in_observed_min[i] = in_observed_min[i].min(mn);
            }
            if let Some(&m) = per_input_counts[i].iter().max() {
                in_observed_max[i] = in_observed_max[i].max(m);
            }
            in_at_cap[i] = in_at_cap[i]
                .checked_add(
                    per_input_counts[i]
                        .iter()
                        .filter(|&&c| c == MAX_COUNT)
                        .count() as u64,
                )
                .context("input saturated_counts overflow")?;
            cursors[i] = 0;
            if let Some(&first_key) = per_input_keys[i].first() {
                heap.push(Reverse((first_key, i)));
            }
        }
        out_keys.clear();
        out_counts.clear();

        // Streaming k-way merge-join over sorted keys in bucket b.
        while let Some(Reverse((key, mut idx))) = heap.pop() {
            let mut present_count = 0usize;
            let mut in_first = false;
            let mut first_count = 0u32;
            let mut sum_count_u64 = 0u64;
            let mut min_count = u32::MAX;

            loop {
                let pos = cursors[idx];
                let c = per_input_counts[idx][pos];
                cursors[idx] = pos + 1;
                if let Some(&next_key) = per_input_keys[idx].get(pos + 1) {
                    heap.push(Reverse((next_key, idx)));
                }
                present_count += 1;
                if idx == 0 {
                    in_first = true;
                    first_count = c;
                }
                sum_count_u64 = sum_count_u64
                    .checked_add(c as u64)
                    .context("k-mer count sum overflowed u64")?;
                min_count = min_count.min(c);

                match heap.peek() {
                    Some(&Reverse((next_k, _))) if next_k == key => {
                        idx = heap.pop().unwrap().0.1;
                    }
                    _ => break,
                }
            }

            let emitted_u64: Option<u64> = match op {
                SetOp::Union => Some(sum_count_u64),
                SetOp::Intersect if present_count == n_inputs => Some(min_count as u64),
                SetOp::Diff if in_first && present_count == 1 => Some(first_count as u64),
                SetOp::SymDiff if present_count % 2 == 1 => Some(sum_count_u64),
                _ => None,
            };

            if let Some(raw_c) = emitted_u64 {
                let c_final = if cfg.presence_only_out {
                    1
                } else if raw_c > MAX_COUNT as u64 {
                    if !cfg.allow_saturation {
                        bail!(
                            "k-mer count sum {raw_c} exceeds u32 cap {MAX_COUNT} (2^32 - 1); pass --allow-saturation to clamp counts at 2^32 - 1"
                        );
                    }
                    saturated_counts = saturated_counts
                        .checked_add(1)
                        .context("saturated count overflow")?;
                    MAX_COUNT
                } else {
                    raw_c as u32
                };
                out_keys.push(key);
                out_counts.push(c_final);
                key.with_le_bytes(|bytes| {
                    fnv.bytes(bytes);
                    keys_sha.update(bytes);
                });
                n_kmers_out = n_kmers_out
                    .checked_add(1)
                    .context("output k-mer count overflow")?;
                if c_final < min_count_out {
                    min_count_out = c_final;
                }
                if c_final > max_count_out {
                    max_count_out = c_final;
                }
                if c_final != 1 {
                    all_ones = false;
                }
            }
        }

        bucket_counts[b] = u32::try_from(out_keys.len()).context("bucket count exceeds u32")?;
        encode_bucket_keys(k, b, &out_keys, &mut key_payloads[b]);
        if !cfg.presence_only_out && !out_counts.is_empty() {
            encode_bucket_counts(&out_counts, &mut count_payloads[b]);
        }
    }

    #[cfg(test)]
    run_after_ops_decode_hook();
    validate_ktab_input_totals(readers, &in_observed_min, &in_observed_max, &in_at_cap)?;

    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let out_fmt = if cfg.presence_only_out {
        write_gr_kset_from_buckets(
            out_path,
            &cfg.sample_name,
            k,
            modality,
            &bucket_counts,
            &key_payloads,
        )?;
        TableFormat::GrKset
    } else {
        let presence_only = all_ones;
        let counts_arg = if presence_only {
            vec![Vec::new(); BUCKETS]
        } else {
            count_payloads
        };
        let min_count = if n_kmers_out == 0 {
            1
        } else {
            min_count_out.min(1)
        };
        let meta = KtabWriteMeta {
            name: &cfg.sample_name,
            k,
            modality,
            min_count,
            max_count_observed: max_count_out,
            saturated_counts,
            presence_only,
        };
        write_ktab_from_buckets(out_path, &meta, &bucket_counts, &key_payloads, &counts_arg)?;
        TableFormat::Ktab
    };

    Ok(SetOpSummary {
        op,
        format: out_fmt.magic_label().to_string(),
        k,
        sample: cfg.sample_name.clone(),
        modality,
        n_inputs,
        n_kmers_out,
        max_count_out,
        saturated_counts,
        counts_saturated: saturated_counts > 0,
        presence_only: cfg.presence_only_out || all_ones,
        fnv64: fnv.hex(),
        keys_sha256: hex_bytes(keys_sha.finish().as_ref()),
    })
}

/// Streams a feature matrix capped at 4,096 tables (`pa`, `counts`, or
/// `dosage`; `sparse` or `dense`) plus `features.tsv`, `missing_mask.tsv`, and
/// `manifest.json` under `out_dir`.
///
/// `support` and prevalence filters (`min_support`, `max_support`,
/// `min_prevalence`, `max_prevalence`) reflect raw table presence across all
/// input tables, including samples flagged `missing_core_coverage` in
/// `--mode dosage`. `missing_mask.tsv`, `features.tsv`, and `matrix.tsv` are
/// all staged via `.part` files and finalized only after streaming and input
/// `.ktab` header checks succeed.
///
/// In `--mode dosage`:
/// - Every input must be a verified counted `.ktab` whose stored
///   `InputModality` matches the validated `core_panel.input_type`.
/// - Samples below `min_core_depth` or `min_core_breadth` are recorded with
///   `missing_core_coverage = 1` in `missing_mask.tsv` and `manifest.json`.
/// - In `--layout dense`, missing-coverage columns receive `NA` in every row.
/// - In `--layout sparse`, `matrix.tsv` emits only valid present entries for
///   passing samples (no per-feature `NA` bloat rows); missing samples are
///   read from `missing_mask.tsv` and `manifest.json`.
pub fn export_matrix(
    inputs: &[PathBuf],
    out_dir: &Path,
    cfg: &MatrixExportConfig,
) -> Result<MatrixManifest> {
    ensure!(
        !inputs.is_empty(),
        "matrix-export requires at least 1 input"
    );
    ensure_reviewed(inputs.len(), REVIEWED_COLUMNS)?;
    ensure!(cfg.min_support >= 1, "min_support must be >= 1");
    if let Some(mx) = cfg.max_support {
        ensure!(
            mx >= cfg.min_support,
            "max_support ({mx}) must be >= min_support ({})",
            cfg.min_support
        );
    }
    if let Some(mp) = cfg.min_prevalence {
        ensure!(
            mp.is_finite() && (0.0..=1.0).contains(&mp),
            "min_prevalence must be within [0.0, 1.0]"
        );
    }
    if let Some(mxp) = cfg.max_prevalence {
        ensure!(
            mxp.is_finite() && (0.0..=1.0).contains(&mxp),
            "max_prevalence must be within [0.0, 1.0]"
        );
    }
    if let (Some(mp), Some(mxp)) = (cfg.min_prevalence, cfg.max_prevalence) {
        ensure!(
            mxp >= mp,
            "max_prevalence ({mxp}) must be >= min_prevalence ({mp})"
        );
    }
    if let Some(expected_fold) = &cfg.dosage.expected_fold_id {
        ensure_no_control_chars("expected_fold_id", expected_fold)?;
    }
    if let Some(panel) = &cfg.core_panel {
        panel.validate()?;
    }
    if cfg.mode == MatrixMode::Dosage {
        let _panel = cfg
            .core_panel
            .as_ref()
            .context("--core-panel is required for --mode dosage")?;
        validate_dosage_config(&cfg.dosage)?;
    }
    let sample_names = resolve_sample_names(inputs.len(), cfg.sample_names.as_deref())?;

    let (readers, k) = open_and_verify_tables(inputs)?;
    if k <= MAX_K_U64 {
        export_matrix_generic::<u64>(&readers, &sample_names, k, out_dir, cfg)
    } else {
        export_matrix_generic::<u128>(&readers, &sample_names, k, out_dir, cfg)
    }
}

fn export_matrix_generic<K: KmerKey>(
    readers: &[AnyTableReader],
    sample_names: &[String],
    k: usize,
    out_dir: &Path,
    cfg: &MatrixExportConfig,
) -> Result<MatrixManifest> {
    let n_samples = readers.len();
    let space = K::new_space(k);

    let mut samples = Vec::with_capacity(n_samples);
    for (idx, (r, name)) in readers.iter().zip(sample_names).enumerate() {
        if cfg.mode == MatrixMode::Dosage {
            let panel = cfg.core_panel.as_ref().unwrap();
            let (status, d_core, breadth) = evaluate_table_core_coverage(r, panel, &cfg.dosage)?;
            samples.push(SampleMaskEntry {
                sample_idx: idx,
                sample: name.clone(),
                missing_core_coverage: status == DosageStatus::InsufficientCoreCoverage,
                dosage_status: Some(status),
                d_core: Some(d_core),
                core_breadth: Some(breadth),
            });
        } else {
            samples.push(SampleMaskEntry {
                sample_idx: idx,
                sample: name.clone(),
                missing_core_coverage: false,
                dosage_status: None,
                d_core: None,
                core_breadth: None,
            });
        }
    }
    let n_missing_samples = samples.iter().filter(|s| s.missing_core_coverage).count();

    fs::create_dir_all(out_dir)
        .with_context(|| format!("create matrix export dir {}", out_dir.display()))?;

    let mut mw = HashedPartWriter::create(out_dir.join("missing_mask.tsv"))?;
    mw.write_all(
        b"sample_idx\tsample\tmissing_core_coverage\tdosage_status\td_core\tcore_breadth\n",
    )?;
    for s in &samples {
        let status_str = s.dosage_status.map_or("na", DosageStatus::as_str);
        let d_str = s
            .d_core
            .map_or_else(|| "NA".to_string(), |v| format!("{v:.6}"));
        let b_str = s
            .core_breadth
            .map_or_else(|| "NA".to_string(), |v| format!("{v:.6}"));
        let line = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            s.sample_idx,
            s.sample,
            if s.missing_core_coverage { 1 } else { 0 },
            status_str,
            d_str,
            b_str
        );
        mw.write_all(line.as_bytes())?;
    }

    let mut feat_w = HashedPartWriter::create(out_dir.join("features.tsv"))?;
    let mut mat_w = HashedPartWriter::create(out_dir.join("matrix.tsv"))?;

    feat_w.write_all(b"feature_idx\tmixed_key_hex\tkmer_seq\tsupport\n")?;
    match cfg.layout {
        MatrixLayout::Sparse => {
            mat_w.write_all(b"feature_idx\tsample_idx\tvalue\n")?;
        }
        MatrixLayout::Dense => {
            let mut hdr = String::from("feature_idx");
            for s in &samples {
                hdr.push('\t');
                hdr.push_str(&s.sample);
            }
            hdr.push('\n');
            mat_w.write_all(hdr.as_bytes())?;
        }
    }

    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut per_keys: Vec<Vec<K>> = (0..n_samples).map(|_| Vec::new()).collect();
    let mut per_counts: Vec<Vec<u32>> = (0..n_samples).map(|_| Vec::new()).collect();
    let mut in_observed_min = vec![u32::MAX; n_samples];
    let mut in_observed_max = vec![0u32; n_samples];
    let mut in_at_cap = vec![0u64; n_samples];
    let mut cursors = vec![0usize; n_samples];
    let mut heap: BinaryHeap<Reverse<(K, usize)>> = BinaryHeap::with_capacity(n_samples);
    let mut present_row: Vec<(usize, u32)> = Vec::with_capacity(n_samples);
    let mut dense_row = vec![0u32; n_samples];
    let mut feature_idx = 0u64;

    for b in 0..BUCKETS {
        heap.clear();
        for i in 0..n_samples {
            per_keys[i].clear();
            per_counts[i].clear();
            readers[i].read_bucket(
                b,
                &mut kbuf,
                &mut cbuf,
                &mut per_keys[i],
                &mut per_counts[i],
            )?;
            if let Some(&mn) = per_counts[i].iter().min() {
                in_observed_min[i] = in_observed_min[i].min(mn);
            }
            if let Some(&m) = per_counts[i].iter().max() {
                in_observed_max[i] = in_observed_max[i].max(m);
            }
            in_at_cap[i] = in_at_cap[i]
                .checked_add(per_counts[i].iter().filter(|&&c| c == MAX_COUNT).count() as u64)
                .context("input saturated_counts overflow")?;
            cursors[i] = 0;
            if let Some(&first_key) = per_keys[i].first() {
                heap.push(Reverse((first_key, i)));
            }
        }

        while let Some(Reverse((key, mut idx))) = heap.pop() {
            present_row.clear();
            loop {
                let pos = cursors[idx];
                let c = per_counts[idx][pos];
                cursors[idx] = pos + 1;
                if let Some(&next_key) = per_keys[idx].get(pos + 1) {
                    heap.push(Reverse((next_key, idx)));
                }
                present_row.push((idx, c));

                match heap.peek() {
                    Some(&Reverse((next_k, _))) if next_k == key => {
                        idx = heap.pop().unwrap().0.1;
                    }
                    _ => break,
                }
            }

            let support = present_row.len();
            if support < cfg.min_support || cfg.max_support.is_some_and(|mx| support > mx) {
                continue;
            }
            let prevalence = support as f64 / n_samples as f64;
            if cfg.min_prevalence.is_some_and(|mp| prevalence < mp)
                || cfg.max_prevalence.is_some_and(|mxp| prevalence > mxp)
            {
                continue;
            }

            let seq = K::decode(&space, K::unmix(&space, key));
            let feat_line = format!("{feature_idx}\t{}\t{seq}\t{support}\n", key.to_hex());
            feat_w.write_all(feat_line.as_bytes())?;

            match cfg.layout {
                MatrixLayout::Sparse => {
                    for &(i, c) in &present_row {
                        if samples[i].missing_core_coverage || c == 0 {
                            continue;
                        }
                        let line = match cfg.mode {
                            MatrixMode::Pa => format!("{feature_idx}\t{i}\t1\n"),
                            MatrixMode::Counts => format!("{feature_idx}\t{i}\t{c}\n"),
                            MatrixMode::Dosage => {
                                let d = samples[i].d_core.unwrap();
                                format!("{feature_idx}\t{i}\t{:.6}\n", c as f64 / d)
                            }
                        };
                        mat_w.write_all(line.as_bytes())?;
                    }
                }
                MatrixLayout::Dense => {
                    for &(i, c) in &present_row {
                        dense_row[i] = c;
                    }
                    let mut line = format!("{feature_idx}");
                    for (i, &c) in dense_row.iter().enumerate() {
                        line.push('\t');
                        if samples[i].missing_core_coverage {
                            line.push_str("NA");
                        } else {
                            match cfg.mode {
                                MatrixMode::Pa => line.push(if c > 0 { '1' } else { '0' }),
                                MatrixMode::Counts => line.push_str(&c.to_string()),
                                MatrixMode::Dosage => {
                                    let d = samples[i].d_core.unwrap();
                                    line.push_str(&format!("{:.6}", c as f64 / d));
                                }
                            }
                        }
                    }
                    line.push('\n');
                    mat_w.write_all(line.as_bytes())?;
                    for &(i, _) in &present_row {
                        dense_row[i] = 0;
                    }
                }
            }
            feature_idx = feature_idx
                .checked_add(1)
                .context("feature index overflow")?;
        }
    }

    #[cfg(test)]
    run_after_ops_decode_hook();
    validate_ktab_input_totals(readers, &in_observed_min, &in_observed_max, &in_at_cap)?;

    let sha256_missing_mask = mw.finish()?;
    let sha256_features = feat_w.finish()?;
    let sha256_matrix = mat_w.finish()?;

    let manifest = MatrixManifest {
        schema_version: 1,
        k,
        mode: cfg.mode,
        layout: cfg.layout,
        n_samples,
        n_features: feature_idx,
        n_missing_samples,
        samples,
        sha256_features,
        sha256_matrix,
        sha256_missing_mask,
    };
    write_json_atomic(&out_dir.join("manifest.json"), &manifest)?;
    Ok(manifest)
}

#[cfg(test)]
type OpsHookFn = Box<dyn FnMut()>;

#[cfg(test)]
std::thread_local! {
    static AFTER_OPS_OPEN_HOOK: std::cell::RefCell<Option<OpsHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_OPS_DECODE_HOOK: std::cell::RefCell<Option<OpsHookFn>> =
        std::cell::RefCell::new(None);
}

#[cfg(test)]
fn run_after_ops_open_hook() {
    AFTER_OPS_OPEN_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f();
        }
    });
}

#[cfg(test)]
fn run_after_ops_decode_hook() {
    AFTER_OPS_DECODE_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f();
        }
    });
}

#[cfg(test)]
struct OpsOpenHookGuard;

#[cfg(test)]
impl Drop for OpsOpenHookGuard {
    fn drop(&mut self) {
        AFTER_OPS_OPEN_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_after_ops_open_hook<F: FnMut() + 'static>(hook: F) -> OpsOpenHookGuard {
    AFTER_OPS_OPEN_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    OpsOpenHookGuard
}

#[cfg(test)]
struct OpsDecodeHookGuard;

#[cfg(test)]
impl Drop for OpsDecodeHookGuard {
    fn drop(&mut self) {
        AFTER_OPS_DECODE_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_after_ops_decode_hook<F: FnMut() + 'static>(hook: F) -> OpsDecodeHookGuard {
    AFTER_OPS_DECODE_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    OpsDecodeHookGuard
}

#[cfg(test)]
mod tests {
    // All inputs in this unit test module are made up (synthetic).
    use super::*;
    use crate::kcount::format::{GrKsetReader, KtabReader, write_gr_kset, write_ktab};
    use crate::kcount::key::{KmerSpace64, KmerSpace128};
    use std::fs::OpenOptions;
    use std::io::{Read, Seek, SeekFrom};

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

    fn make_ktab_u64(path: &Path, k: usize, modality: InputModality, items: &[(&str, u32)]) {
        let sp = KmerSpace64::new(k);
        let mut entries: Vec<(u64, u32)> = items
            .iter()
            .map(|&(s, c)| (sp.mix(sp.canonical(s).unwrap()), c))
            .collect();
        entries.sort_unstable_by_key(|&(key, _)| key);
        let sat = entries.iter().filter(|&&(_, c)| c == MAX_COUNT).count() as u64;
        write_ktab(path, DEFAULT_SAMPLE_NAME, k, modality, 1, sat, &entries).unwrap();
    }

    #[test]
    fn union_checked_summation_and_opt_in_saturation() {
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let k1 = rep_kmer("ACGT", k);
        let k2 = rep_kmer("TGCA", k);
        let a = dir.path().join("a.ktab");
        let b = dir.path().join("b.ktab");
        make_ktab_u64(
            &a,
            k,
            InputModality::Reads,
            &[(&k1, 5), (&k2, 3_000_000_000)],
        );
        make_ktab_u64(
            &b,
            k,
            InputModality::Reads,
            &[(&k1, 7), (&k2, 2_000_000_000)],
        );

        // Without --allow-saturation, 3e9 + 2e9 > u32::MAX MUST return an error.
        let out_fail = dir.path().join("u_fail.ktab");
        let err = run_set_op(
            SetOp::Union,
            &[a.clone(), b.clone()],
            &out_fail,
            &SetOpConfig::default(),
        )
        .unwrap_err();
        assert!(
            format!("{err:#}").contains("allow-saturation"),
            "unexpected error: {err:#}"
        );
        assert!(!out_fail.exists());

        // With --allow-saturation, exact sum 5 + 7 = 12 and 3e9 + 2e9 clamps to u32::MAX
        // with saturated_counts recorded in both .ktab header and JSON summary.
        let out_sat = dir.path().join("u_sat.ktab");
        let summary = run_set_op(
            SetOp::Union,
            &[a, b],
            &out_sat,
            &SetOpConfig {
                allow_saturation: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(summary.n_kmers_out, 2);
        assert_eq!(summary.max_count_out, u32::MAX);
        assert_eq!(summary.saturated_counts, 1);
        assert!(summary.counts_saturated);
        assert_eq!(summary.modality, InputModality::Reads);

        let reader = KtabReader::open_verified(&out_sat).unwrap();
        assert_eq!(reader.saturated_counts, 1);
        assert_eq!(reader.max_count_observed, u32::MAX);
        assert_eq!(reader.modality, InputModality::Reads);
        let sp = KmerSpace64::new(k);
        let got: std::collections::HashMap<u64, u32> =
            reader.read_all::<u64>().unwrap().into_iter().collect();
        assert_eq!(got[&sp.mix(sp.canonical(&k1).unwrap())], 12);
        assert_eq!(got[&sp.mix(sp.canonical(&k2).unwrap())], u32::MAX);
    }

    #[test]
    fn reviewed_columns_cap_rejects_before_opening_files() {
        let dir = tempfile::tempdir().unwrap();
        let bogus_inputs: Vec<PathBuf> = (0..=REVIEWED_COLUMNS)
            .map(|i| dir.path().join(format!("does_not_exist_{i}.ktab")))
            .collect();

        for op in [SetOp::Union, SetOp::Intersect, SetOp::Diff, SetOp::SymDiff] {
            let err = run_set_op(
                op,
                &bogus_inputs,
                &dir.path().join("out.ktab"),
                &SetOpConfig::default(),
            )
            .unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("4096"),
                "op {op:?} did not enforce REVIEWED_COLUMNS before opening files: {msg}"
            );
        }

        let err = export_matrix(
            &bogus_inputs,
            &dir.path().join("mat"),
            &MatrixExportConfig::default(),
        )
        .unwrap_err();
        assert!(
            format!("{err:#}").contains("4096"),
            "matrix-export did not enforce REVIEWED_COLUMNS before opening files: {err:#}"
        );
    }

    #[test]
    fn modality_propagation_and_extension_validation() {
        let dir = tempfile::tempdir().unwrap();
        let k = 45;
        let sp = KmerSpace128::new(k);
        let s1 = rep_kmer("ACGT", k);
        let s2 = rep_kmer("TGCA", k);
        let m1 = sp.mix(sp.canonical(&s1).unwrap());
        let m2 = sp.mix(sp.canonical(&s2).unwrap());
        let mut keys = vec![m1, m2];
        keys.sort_unstable();

        let asm_a = dir.path().join("asm_a.grk");
        let asm_b = dir.path().join("asm_b.grk");
        let reads_c = dir.path().join("reads_c.ktab");
        write_gr_kset(&asm_a, "sample", k, InputModality::Assembly, &keys).unwrap();
        write_gr_kset(&asm_b, "sample", k, InputModality::Assembly, &keys[..1]).unwrap();
        write_ktab(
            &reads_c,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &[(keys[0], 4)],
        )
        .unwrap();

        // Matching Assembly inputs -> Assembly output.
        let out_gr = dir.path().join("same_mod.grk");
        let sum_same = run_set_op(
            SetOp::Union,
            &[asm_a.clone(), asm_b],
            &out_gr,
            &SetOpConfig {
                presence_only_out: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(sum_same.modality, InputModality::Assembly);
        assert_eq!(
            GrKsetReader::open_verified(&out_gr).unwrap().modality,
            InputModality::Assembly
        );

        // Mixed Assembly + Reads inputs -> Unknown output.
        let out_mixed = dir.path().join("mixed_mod.ktab");
        let sum_mix = run_set_op(
            SetOp::Union,
            &[asm_a.clone(), reads_c.clone()],
            &out_mixed,
            &SetOpConfig::default(),
        )
        .unwrap();
        assert_eq!(sum_mix.modality, InputModality::Unknown);
        assert_eq!(
            KtabReader::open_verified(&out_mixed).unwrap().modality,
            InputModality::Unknown
        );

        // Extension mismatches refused cleanly.
        assert!(
            run_set_op(
                SetOp::Union,
                &[asm_a.clone(), reads_c.clone()],
                &dir.path().join("wrong.grk"),
                &SetOpConfig::default(),
            )
            .is_err()
        );
        assert!(
            run_set_op(
                SetOp::Union,
                &[asm_a, reads_c],
                &dir.path().join("wrong.ktab"),
                &SetOpConfig {
                    presence_only_out: true,
                    ..Default::default()
                },
            )
            .is_err()
        );
    }

    #[test]
    fn sample_names_reject_all_control_characters() {
        let cases = [
            ("tab", "bad\tname"),
            ("lf", "bad\nname"),
            ("cr", "bad\rname"),
            ("bel", "bad\x07name"),
            ("esc", "bad\x1bname"),
            ("del", "bad\x7fname"),
            ("c1_nel", "bad\u{0085}name"),
            ("nul", "bad\0name"),
        ];
        for (label, bad) in cases {
            let err = resolve_sample_names(1, Some(&[bad.to_string()])).unwrap_err();
            assert!(
                format!("{err:#}").contains("control characters"),
                "{label}: unexpected error: {err:#}"
            );
        }
        let ok = resolve_sample_names(2, Some(&["s_1".to_string(), "s-2".to_string()])).unwrap();
        assert_eq!(ok, vec!["s_1", "s-2"]);
    }

    #[test]
    fn count_zero_ktab_round_trips_through_set_ops() {
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let sp = KmerSpace64::new(k);
        let k1 = sp.mix(sp.canonical(&rep_kmer("ACGT", k)).unwrap());
        let k2 = sp.mix(sp.canonical(&rep_kmer("TGCA", k)).unwrap());
        let mut keys = [k1, k2];
        keys.sort_unstable();

        // All-zero count .ktab (valid under min_count = 0).
        let z_a = dir.path().join("zero_a.ktab");
        let z_b = dir.path().join("zero_b.ktab");
        write_ktab(
            &z_a,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Reads,
            0,
            0,
            &[(keys[0], 0)],
        )
        .unwrap();
        write_ktab(
            &z_b,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Reads,
            0,
            0,
            &[(keys[1], 0)],
        )
        .unwrap();

        let out_all_zero = dir.path().join("union_all_zero.ktab");
        let sum_zero = run_set_op(
            SetOp::Union,
            &[z_a.clone(), z_b],
            &out_all_zero,
            &SetOpConfig::default(),
        )
        .unwrap();
        assert_eq!(sum_zero.n_kmers_out, 2);
        assert_eq!(sum_zero.max_count_out, 0);
        assert!(!sum_zero.presence_only);
        let r_zero = KtabReader::open_verified(&out_all_zero).unwrap();
        assert_eq!(r_zero.min_count, 0);
        assert_eq!(r_zero.max_count_observed, 0);
        assert!(!r_zero.presence_only);
        assert_eq!(
            r_zero.read_all::<u64>().unwrap(),
            vec![(keys[0], 0), (keys[1], 0)]
        );

        // Mixed count-0 + positive count .ktab.
        let pos_b = dir.path().join("pos_b.ktab");
        write_ktab(
            &pos_b,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Reads,
            1,
            0,
            &[(keys[1], 5)],
        )
        .unwrap();
        let out_mixed = dir.path().join("union_mixed_zero.ktab");
        let sum_mix = run_set_op(
            SetOp::Union,
            &[z_a, pos_b],
            &out_mixed,
            &SetOpConfig::default(),
        )
        .unwrap();
        assert_eq!(sum_mix.n_kmers_out, 2);
        assert_eq!(sum_mix.max_count_out, 5);
        assert!(!sum_mix.presence_only);
        let r_mix = KtabReader::open_verified(&out_mixed).unwrap();
        assert_eq!(r_mix.min_count, 0);
        assert_eq!(r_mix.max_count_observed, 5);
        assert_eq!(
            r_mix.read_all::<u64>().unwrap(),
            vec![(keys[0], 0), (keys[1], 5)]
        );
    }

    #[test]
    fn post_open_and_post_decode_toctou_rejected_in_ops_and_matrix_export() {
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let sp = KmerSpace64::new(k);
        let m1 = sp.mix(sp.canonical(&rep_kmer("ACGT", k)).unwrap());
        let m2 = sp.mix(sp.canonical(&rep_kmer("TGCA", k)).unwrap());
        let mut keys = vec![m1, m2];
        keys.sort_unstable();

        let grk_base = dir.path().join("base.grk");
        write_gr_kset(&grk_base, "sample", k, InputModality::Assembly, &keys).unwrap();
        let grk_raw = fs::read(&grk_base).unwrap();

        let ktab_base = dir.path().join("base.ktab");
        write_ktab(
            &ktab_base,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &[(keys[0], 4), (keys[1], 9)],
        )
        .unwrap();
        let ktab_raw = fs::read(&ktab_base).unwrap();

        for (label, raw, slot_off, ext) in [
            ("grk", &grk_raw, 40u64, "grk"),
            ("ktab", &ktab_raw, 48u64, "ktab"),
        ] {
            for (phase, is_decode) in [("post_open", false), ("post_decode", true)] {
                for (kind, expect_err) in
                    [("slot", "digest slot"), ("append", "file length changed")]
                {
                    let target = dir.path().join(format!("op_{label}_{phase}_{kind}.{ext}"));
                    fs::write(&target, raw).unwrap();
                    let peer = dir
                        .path()
                        .join(format!("op_peer_{label}_{phase}_{kind}.ktab"));
                    fs::write(&peer, &ktab_raw).unwrap();
                    let out_op = dir
                        .path()
                        .join(format!("op_out_{label}_{phase}_{kind}.ktab"));

                    let t_mut = target.clone();
                    let err_op = {
                        let mut fired = false;
                        let mutate = move || {
                            if !fired {
                                fired = true;
                                if kind == "slot" {
                                    xor_byte_in_place(&t_mut, slot_off, 0x01);
                                } else {
                                    append_byte_in_place(&t_mut, 0x00);
                                }
                            }
                        };
                        if is_decode {
                            let _g = set_after_ops_decode_hook(mutate);
                            run_set_op(
                                SetOp::Union,
                                &[target.clone(), peer.clone()],
                                &out_op,
                                &SetOpConfig::default(),
                            )
                            .unwrap_err()
                        } else {
                            let _g = set_after_ops_open_hook(mutate);
                            run_set_op(
                                SetOp::Union,
                                &[target.clone(), peer.clone()],
                                &out_op,
                                &SetOpConfig::default(),
                            )
                            .unwrap_err()
                        }
                    };
                    assert!(
                        format!("{err_op:#}").contains(expect_err),
                        "run_set_op {label} {phase} {kind} unexpected err: {err_op:#}"
                    );
                    assert!(
                        !out_op.exists(),
                        "run_set_op wrote output despite {label} {phase} {kind}"
                    );

                    // Same check for export_matrix (leaves zero output or .part files).
                    fs::write(&target, raw).unwrap();
                    let out_dir = dir.path().join(format!("mat_out_{label}_{phase}_{kind}"));
                    let t_mut = target.clone();
                    let err_mat = {
                        let mut fired = false;
                        let mutate = move || {
                            if !fired {
                                fired = true;
                                if kind == "slot" {
                                    xor_byte_in_place(&t_mut, slot_off, 0x01);
                                } else {
                                    append_byte_in_place(&t_mut, 0x00);
                                }
                            }
                        };
                        if is_decode {
                            let _g = set_after_ops_decode_hook(mutate);
                            export_matrix(
                                &[target.clone(), peer],
                                &out_dir,
                                &MatrixExportConfig::default(),
                            )
                            .unwrap_err()
                        } else {
                            let _g = set_after_ops_open_hook(mutate);
                            export_matrix(
                                &[target.clone(), peer],
                                &out_dir,
                                &MatrixExportConfig::default(),
                            )
                            .unwrap_err()
                        }
                    };
                    assert!(
                        format!("{err_mat:#}").contains(expect_err),
                        "export_matrix {label} {phase} {kind} unexpected err: {err_mat:#}"
                    );
                    for fname in [
                        "missing_mask.tsv",
                        "missing_mask.tsv.part",
                        "features.tsv",
                        "features.tsv.part",
                        "matrix.tsv",
                        "matrix.tsv.part",
                        "manifest.json",
                        "manifest.json.part",
                    ] {
                        assert!(
                            !out_dir.join(fname).exists(),
                            "export_matrix left behind {fname} after {label} {phase} {kind}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn set_op_rejects_control_characters_in_sample_name() {
        // Synthetic / made-up inputs only.
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let k1 = rep_kmer("ACGT", k);
        let k2 = rep_kmer("TGCA", k);
        let a = dir.path().join("a.ktab");
        let b = dir.path().join("b.ktab");
        make_ktab_u64(&a, k, InputModality::Reads, &[(&k1, 4), (&k2, 6)]);
        make_ktab_u64(&b, k, InputModality::Reads, &[(&k1, 3)]);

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

        // Reject before opening nonexistent input files across every SetOp.
        let missing = [
            dir.path().join("missing_a.ktab"),
            dir.path().join("missing_b.ktab"),
        ];
        for op in [SetOp::Union, SetOp::Intersect, SetOp::Diff, SetOp::SymDiff] {
            for (label, bad) in bad_cases {
                let out = dir.path().join(format!("miss_{op:?}_{label}.ktab"));
                let err = run_set_op(
                    op,
                    &missing,
                    &out,
                    &SetOpConfig {
                        sample_name: bad.to_string(),
                        ..Default::default()
                    },
                )
                .unwrap_err();
                assert!(
                    format!("{err:#}").contains("control characters"),
                    "{op:?} {label}: unexpected error: {err:#}"
                );
                assert!(!out.exists());
            }
        }

        // Also reject with real synthetic inputs (both .ktab and presence-only .grk).
        for (label, bad) in bad_cases {
            let out_ktab = dir.path().join(format!("real_{label}.ktab"));
            let err_k = run_set_op(
                SetOp::Union,
                &[a.clone(), b.clone()],
                &out_ktab,
                &SetOpConfig {
                    sample_name: bad.to_string(),
                    ..Default::default()
                },
            )
            .unwrap_err();
            assert!(
                format!("{err_k:#}").contains("control characters"),
                "ktab {label}: unexpected error: {err_k:#}"
            );
            assert!(!out_ktab.exists());

            let out_grk = dir.path().join(format!("real_{label}.grk"));
            let err_g = run_set_op(
                SetOp::Union,
                &[a.clone(), b.clone()],
                &out_grk,
                &SetOpConfig {
                    sample_name: bad.to_string(),
                    presence_only_out: true,
                    ..Default::default()
                },
            )
            .unwrap_err();
            assert!(
                format!("{err_g:#}").contains("control characters"),
                "grk {label}: unexpected error: {err_g:#}"
            );
            assert!(!out_grk.exists());
        }

        // Clean printable ASCII (including space and ~) and non-control UTF-8 succeed.
        for (idx, clean) in ["sample 1_a-b.~", "sample_é"].iter().enumerate() {
            let out_ktab = dir.path().join(format!("clean_{idx}.ktab"));
            let sum_k = run_set_op(
                SetOp::Union,
                &[a.clone(), b.clone()],
                &out_ktab,
                &SetOpConfig {
                    sample_name: (*clean).to_string(),
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(sum_k.sample, *clean);
            assert_eq!(KtabReader::open_verified(&out_ktab).unwrap().name, *clean);

            let out_grk = dir.path().join(format!("clean_{idx}.grk"));
            let sum_g = run_set_op(
                SetOp::Union,
                &[a.clone(), b.clone()],
                &out_grk,
                &SetOpConfig {
                    sample_name: (*clean).to_string(),
                    presence_only_out: true,
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(sum_g.sample, *clean);
            assert_eq!(GrKsetReader::open_verified(&out_grk).unwrap().name, *clean);
        }
    }

    #[test]
    fn matrix_export_dosage_rejects_control_characters_before_open() {
        // Synthetic / made-up inputs only.
        use crate::kcount::dosage::{InputType, compute_panel_sha256};

        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let kmers = vec![rep_kmer("ACGT", k), rep_kmer("ATGC", k)];
        let good_panel =
            CorePanel::new(k, InputType::Reads, Some("fold-clean".to_string()), kmers).unwrap();
        let missing = [dir.path().join("missing_sample.ktab")];

        // Control char in expected_fold_id rejected before opening inputs.
        let out_exp = dir.path().join("bad_expected_fold");
        let err_exp = export_matrix(
            &missing,
            &out_exp,
            &MatrixExportConfig {
                mode: MatrixMode::Dosage,
                core_panel: Some(good_panel.clone()),
                dosage: DosageConfig {
                    expected_fold_id: Some("fold\t0".to_string()),
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(format!("{err_exp:#}").contains("control characters"));
        assert!(!out_exp.exists());

        // Control char in dosage.sample_name rejected before opening inputs.
        let out_name = dir.path().join("bad_dosage_name");
        let err_name = export_matrix(
            &missing,
            &out_name,
            &MatrixExportConfig {
                mode: MatrixMode::Dosage,
                core_panel: Some(good_panel.clone()),
                dosage: DosageConfig {
                    sample_name: "bad\0sample".to_string(),
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(format!("{err_name:#}").contains("control characters"));
        assert!(!out_name.exists());

        // Control char in core_panel.fold_id (even with valid sha256) rejected before open.
        let sorted = good_panel.kmers;
        let bad_fold = "fold\n0";
        let forged_panel = CorePanel {
            schema_version: 1,
            k,
            input_type: InputType::Reads,
            fold_id: Some(bad_fold.to_string()),
            panel_sha256: compute_panel_sha256(1, k, InputType::Reads, Some(bad_fold), &sorted),
            kmers: sorted,
        };
        let out_fold = dir.path().join("bad_panel_fold");
        let err_fold = export_matrix(
            &missing,
            &out_fold,
            &MatrixExportConfig {
                mode: MatrixMode::Dosage,
                core_panel: Some(forged_panel),
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(format!("{err_fold:#}").contains("control characters"));
        assert!(!out_fold.exists());
    }

    #[test]
    fn sample_names_and_set_op_reject_all_65_control_chars_at_boundaries() {
        // Synthetic / made-up inputs only.
        let all_65 = crate::kcount::all_65_control_chars();
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let k1 = rep_kmer("ACGT", k);
        let k2 = rep_kmer("TGCA", k);
        let a = dir.path().join("a.ktab");
        let b = dir.path().join("b.ktab");
        make_ktab_u64(&a, k, InputModality::Reads, &[(&k1, 4), (&k2, 6)]);
        make_ktab_u64(&b, k, InputModality::Reads, &[(&k1, 3)]);
        let missing = [
            dir.path().join("missing_a.ktab"),
            dir.path().join("missing_b.ktab"),
        ];

        // 1) All 65 control chars at start, middle, and end (195 cases) on
        //    resolve_sample_names and run_set_op.
        let mut checked = 0usize;
        for &c in &all_65 {
            for (pos, bad) in [
                ("start", format!("{c}clean")),
                ("middle", format!("cl{c}ean")),
                ("end", format!("clean{c}")),
            ] {
                let err_sn = resolve_sample_names(1, Some(std::slice::from_ref(&bad))).unwrap_err();
                assert!(
                    format!("{err_sn:#}").contains("control characters"),
                    "resolve_sample_names U+{:04X} ({pos}): {err_sn:#}",
                    c as u32
                );
                let out = dir.path().join(format!("op_{:04x}_{pos}.ktab", c as u32));
                let err_op = run_set_op(
                    SetOp::Union,
                    &missing,
                    &out,
                    &SetOpConfig {
                        sample_name: bad,
                        ..Default::default()
                    },
                )
                .unwrap_err();
                assert!(
                    format!("{err_op:#}").contains("control characters"),
                    "run_set_op U+{:04X} ({pos}): {err_op:#}",
                    c as u32
                );
                assert!(!out.exists());
                checked += 1;
            }
        }
        assert_eq!(checked, 195);

        // 2) Leading and trailing whitespace/boundary controls (\t, \n, U+0085,
        //    \0, U+001F, U+007F, U+0080, U+009F) separately across all SetOp variants,
        //    real .ktab/.grk outputs, resolve_sample_names (2nd element), and export_matrix.
        let boundary_chars: [(&str, char); 8] = [
            ("tab", '\t'),
            ("lf", '\n'),
            ("nel", '\u{0085}'),
            ("nul", '\0'),
            ("us", '\x1f'),
            ("del", '\x7f'),
            ("c1_start", '\u{0080}'),
            ("c1_end", '\u{009f}'),
        ];
        for (label, c) in boundary_chars {
            for (end_lbl, bad) in [
                ("leading", format!("{c}name")),
                ("trailing", format!("name{c}")),
            ] {
                let err_sn2 =
                    resolve_sample_names(2, Some(&["clean".to_string(), bad.clone()])).unwrap_err();
                assert!(
                    format!("{err_sn2:#}").contains("control characters"),
                    "resolve_sample_names[1] {label} {end_lbl}: {err_sn2:#}"
                );

                for op in [SetOp::Union, SetOp::Intersect, SetOp::Diff, SetOp::SymDiff] {
                    let out = dir.path().join(format!("b_{op:?}_{label}_{end_lbl}.ktab"));
                    let err = run_set_op(
                        op,
                        &missing,
                        &out,
                        &SetOpConfig {
                            sample_name: bad.clone(),
                            ..Default::default()
                        },
                    )
                    .unwrap_err();
                    assert!(
                        format!("{err:#}").contains("control characters"),
                        "run_set_op {op:?} {label} {end_lbl}: {err:#}"
                    );
                    assert!(!out.exists());
                }

                // Real inputs (.ktab and presence-only .grk).
                let out_k = dir.path().join(format!("real_{label}_{end_lbl}.ktab"));
                let err_k = run_set_op(
                    SetOp::Union,
                    &[a.clone(), b.clone()],
                    &out_k,
                    &SetOpConfig {
                        sample_name: bad.clone(),
                        ..Default::default()
                    },
                )
                .unwrap_err();
                assert!(format!("{err_k:#}").contains("control characters"));
                assert!(!out_k.exists());

                let out_g = dir.path().join(format!("real_{label}_{end_lbl}.grk"));
                let err_g = run_set_op(
                    SetOp::Union,
                    &[a.clone(), b.clone()],
                    &out_g,
                    &SetOpConfig {
                        sample_name: bad.clone(),
                        presence_only_out: true,
                        ..Default::default()
                    },
                )
                .unwrap_err();
                assert!(format!("{err_g:#}").contains("control characters"));
                assert!(!out_g.exists());

                // export_matrix with bad sample_names in Pa and Counts modes.
                for mode in [MatrixMode::Pa, MatrixMode::Counts] {
                    let out_m = dir
                        .path()
                        .join(format!("mat_sn_{mode:?}_{label}_{end_lbl}"));
                    let err_m = export_matrix(
                        std::slice::from_ref(&a),
                        &out_m,
                        &MatrixExportConfig {
                            mode,
                            sample_names: Some(vec![bad.clone()]),
                            ..Default::default()
                        },
                    )
                    .unwrap_err();
                    assert!(
                        format!("{err_m:#}").contains("control characters"),
                        "export_matrix sample_names {mode:?} {label} {end_lbl}: {err_m:#}"
                    );
                    assert!(!out_m.exists());
                }
            }
        }

        // Clean names with leading/trailing ASCII space still pass.
        let ok_sn = resolve_sample_names(2, Some(&[" s1".to_string(), "s2 ".to_string()])).unwrap();
        assert_eq!(ok_sn, vec![" s1", "s2 "]);
        let ok_ktab = dir.path().join("space_clean.ktab");
        let sum = run_set_op(
            SetOp::Union,
            &[a, b],
            &ok_ktab,
            &SetOpConfig {
                sample_name: " sample ".to_string(),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(sum.sample, " sample ");
    }

    #[test]
    fn matrix_export_all_modes_reject_control_chars_at_boundaries_before_open() {
        // Synthetic / made-up inputs only.
        use crate::kcount::dosage::{InputType, compute_panel_sha256};

        let all_65 = crate::kcount::all_65_control_chars();
        let dir = tempfile::tempdir().unwrap();
        let k = 21;
        let k1 = rep_kmer("ACGT", k);
        let k2 = rep_kmer("ATGC", k);
        let good_panel = CorePanel::new(
            k,
            InputType::Reads,
            Some("fold-clean".to_string()),
            vec![k1.clone(), k2.clone()],
        )
        .unwrap();
        let tab = dir.path().join("real_sample.ktab");
        make_ktab_u64(&tab, k, InputModality::Reads, &[(&k1, 20), (&k2, 22)]);
        let missing = [dir.path().join("missing_sample.ktab")];

        let forge_panel = |bad_fold: &str| CorePanel {
            schema_version: 1,
            k,
            input_type: InputType::Reads,
            fold_id: Some(bad_fold.to_string()),
            panel_sha256: compute_panel_sha256(
                1,
                k,
                InputType::Reads,
                Some(bad_fold),
                &good_panel.kmers,
            ),
            kmers: good_panel.kmers.clone(),
        };

        // 1) All 65 control chars at start, middle, and end (195 cases) in
        //    expected_fold_id and forged core_panel.fold_id across Pa, Counts, and Dosage.
        let mut checked = 0usize;
        for &c in &all_65 {
            for (pos, bad) in [
                ("start", format!("{c}fold")),
                ("middle", format!("fo{c}ld")),
                ("end", format!("fold{c}")),
            ] {
                let forged = forge_panel(&bad);
                for mode in [MatrixMode::Pa, MatrixMode::Counts, MatrixMode::Dosage] {
                    let out_ef = dir
                        .path()
                        .join(format!("ef_{mode:?}_{:04x}_{pos}", c as u32));
                    let err_ef = export_matrix(
                        &missing,
                        &out_ef,
                        &MatrixExportConfig {
                            mode,
                            core_panel: if mode == MatrixMode::Dosage {
                                Some(good_panel.clone())
                            } else {
                                None
                            },
                            dosage: DosageConfig {
                                expected_fold_id: Some(bad.clone()),
                                ..Default::default()
                            },
                            ..Default::default()
                        },
                    )
                    .unwrap_err();
                    assert!(
                        format!("{err_ef:#}").contains("control characters"),
                        "export_matrix expected_fold_id {mode:?} U+{:04X} ({pos}): {err_ef:#}",
                        c as u32
                    );
                    assert!(!out_ef.exists());

                    let out_cp = dir
                        .path()
                        .join(format!("cp_{mode:?}_{:04x}_{pos}", c as u32));
                    let err_cp = export_matrix(
                        &missing,
                        &out_cp,
                        &MatrixExportConfig {
                            mode,
                            core_panel: Some(forged.clone()),
                            ..Default::default()
                        },
                    )
                    .unwrap_err();
                    assert!(
                        format!("{err_cp:#}").contains("control characters"),
                        "export_matrix core_panel {mode:?} U+{:04X} ({pos}): {err_cp:#}",
                        c as u32
                    );
                    assert!(!out_cp.exists());
                }
                checked += 1;
            }
        }
        assert_eq!(checked, 195);

        // 2) Real synthetic table: leading, middle, and trailing \t, \n, U+0085, \0,
        //    U+001F, U+007F, U+0080, U+009F refused in Pa, Counts, and Dosage modes.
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
            for (pos, bad) in [
                ("leading", format!("{c}fold")),
                ("middle", format!("fo{c}ld")),
                ("trailing", format!("fold{c}")),
            ] {
                let forged = forge_panel(&bad);
                for mode in [MatrixMode::Pa, MatrixMode::Counts, MatrixMode::Dosage] {
                    let out_ef = dir.path().join(format!("real_ef_{mode:?}_{label}_{pos}"));
                    let err_ef = export_matrix(
                        std::slice::from_ref(&tab),
                        &out_ef,
                        &MatrixExportConfig {
                            mode,
                            core_panel: if mode == MatrixMode::Dosage {
                                Some(good_panel.clone())
                            } else {
                                None
                            },
                            dosage: DosageConfig {
                                expected_fold_id: Some(bad.clone()),
                                ..Default::default()
                            },
                            ..Default::default()
                        },
                    )
                    .unwrap_err();
                    assert!(
                        format!("{err_ef:#}").contains("control characters"),
                        "real export_matrix expected_fold_id {mode:?} {label} {pos}: {err_ef:#}"
                    );
                    assert!(!out_ef.exists());

                    let out_cp = dir.path().join(format!("real_cp_{mode:?}_{label}_{pos}"));
                    let err_cp = export_matrix(
                        std::slice::from_ref(&tab),
                        &out_cp,
                        &MatrixExportConfig {
                            mode,
                            core_panel: Some(forged.clone()),
                            ..Default::default()
                        },
                    )
                    .unwrap_err();
                    assert!(
                        format!("{err_cp:#}").contains("control characters"),
                        "real export_matrix core_panel {mode:?} {label} {pos}: {err_cp:#}"
                    );
                    assert!(!out_cp.exists());
                }

                // dosage.sample_name at leading and trailing ends in Dosage mode.
                let out_dn = dir.path().join(format!("real_dn_{label}_{pos}"));
                let err_dn = export_matrix(
                    &missing,
                    &out_dn,
                    &MatrixExportConfig {
                        mode: MatrixMode::Dosage,
                        core_panel: Some(good_panel.clone()),
                        dosage: DosageConfig {
                            sample_name: bad,
                            ..Default::default()
                        },
                        ..Default::default()
                    },
                )
                .unwrap_err();
                assert!(
                    format!("{err_dn:#}").contains("control characters"),
                    "export_matrix dosage.sample_name {label} {pos}: {err_dn:#}"
                );
                assert!(!out_dn.exists());
            }
        }

        // 3) Clean expected_fold_id and clean core_panel succeed in Pa, Counts, and Dosage.
        for mode in [MatrixMode::Pa, MatrixMode::Counts, MatrixMode::Dosage] {
            let out_ok = dir.path().join(format!("ok_{mode:?}"));
            let manifest = export_matrix(
                std::slice::from_ref(&tab),
                &out_ok,
                &MatrixExportConfig {
                    mode,
                    core_panel: Some(good_panel.clone()),
                    dosage: DosageConfig {
                        expected_fold_id: Some("fold-clean".to_string()),
                        ..Default::default()
                    },
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(manifest.mode, mode);
            assert_eq!(manifest.n_samples, 1);
        }
    }
}
