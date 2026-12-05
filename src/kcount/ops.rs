//! Streaming bucket-by-bucket set algebra (`union`, `intersect`, `diff`,
//! `symdiff`) and `matrix-export` capped at 4,096 tables (`pa`, `counts`,
//! `dosage`, `sparse`, `dense`) across `.kset` v1 (`GRMKSET1`), `.grk`
//! (`GRMKGR1\0`), and `.ktab` (`GRMKTB1\0`) tables.
//!
//! All entry points enforce `crate::matrix::REVIEWED_COLUMNS` (4,096 inputs)
//! before opening any input file, verify input SHA-256 digests when present,
//! refuse legacy `.kset` v1 (`GRMKSET1`, no header checksum) inputs unless
//! `--allow-unchecked-kset` (`allow_unchecked_kset = true`) is explicitly
//! enabled (and validate every decoded v1 key per bucket when enabled),
//! enforce output path extensions, stream output buckets one at a time via
//! atomic per-run staging files without buffering all 1,024 output buckets in RAM,
//! refuse silent `u32` count clamping unless `--allow-saturation` is
//! explicitly enabled, and default sample labels to `"sample"` (for set ops)
//! or `"s000001"`.. (for `matrix-export`) so input filenames and paths are
//! never copied into outputs.

use crate::confine;
use crate::fnv::Fnv;
use crate::kcount::dosage::{
    CorePanel, DosageConfig, DosageStatus, evaluate_table_core_coverage, validate_dosage_config,
};
use crate::kcount::format::{
    AnyTableReader, DEFAULT_SAMPLE_NAME, InputModality, MAGIC_GRKSET, MAGIC_KTAB, MAX_COUNT,
    TableFormat, check_output_extension, encode_bucket_counts, encode_bucket_keys, hex_bytes,
};
use crate::kcount::key::{KmerKey, MAX_K, MAX_K_U64, MIN_K};
use crate::kcount::spss::{self, validate_v1_bucket_keys};
use crate::kcount::{ensure_no_control_chars, refuse_output_same_as_inputs, write_json_atomic};
use crate::kset::{BUCKET_BITS, BUCKETS};
use crate::matrix::{REVIEWED_COLUMNS, ensure_reviewed};
use anyhow::{Context, Result, bail, ensure};
use ring::digest::{Context as Sha256Context, SHA256};
use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::{self, File, OpenOptions};
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::os::unix::fs::{FileExt, MetadataExt, OpenOptionsExt};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

const GRK_HEADER_LEN: usize = 72;
const GRK_DIGEST_START: usize = 40;
const GRK_DIGEST_END: usize = 72;

const KTAB_HEADER_LEN: usize = 80;
const KTAB_DIGEST_START: usize = 48;
const KTAB_DIGEST_END: usize = 80;

const FLAG_PRESENCE_ONLY: u8 = 0x01;
const FLAG_SATURATED_COUNTS: u8 = 0x02;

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
    pub allow_unchecked_kset: bool,
}

impl Default for SetOpConfig {
    fn default() -> Self {
        Self {
            sample_name: DEFAULT_SAMPLE_NAME.to_string(),
            presence_only_out: false,
            allow_saturation: false,
            allow_unchecked_kset: false,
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
    pub allow_unchecked_kset: bool,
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
            allow_unchecked_kset: false,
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

fn create_unique_rw_part_with_seq(
    target: &Path,
    pid: u32,
    nanos: u128,
    seq_counter: &AtomicU64,
) -> Result<(PathBuf, File)> {
    for _ in 0..1024 {
        let seq = seq_counter.fetch_add(1, Ordering::Relaxed);
        let part = confine::suffixed(target, &format!(".part.{pid}.{seq}.{nanos}"));
        match OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .mode(0o600)
            .custom_flags(libc::O_NOFOLLOW)
            .open(&part)
        {
            Ok(file) => return Ok((part, file)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e).with_context(|| format!("create {}", part.display())),
        }
    }
    bail!(
        "failed to allocate unique staging file for {}",
        target.display()
    )
}

/// Creates a unique per-run read-write staging file beside `target` using
/// `O_CREAT | O_EXCL | O_NOFOLLOW` (mode `0o600`), retrying on `AlreadyExists`
/// without ever removing any pre-existing file.
fn create_unique_rw_part(target: &Path) -> Result<(PathBuf, File)> {
    static PART_SEQ: AtomicU64 = AtomicU64::new(0);

    let pid = std::process::id();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0u128, |d| d.as_nanos());
    create_unique_rw_part_with_seq(target, pid, nanos, &PART_SEQ)
}

fn remove_owned_part(part: &Path, expected_dev_ino: (u64, u64)) {
    if let Ok(m) = fs::symlink_metadata(part)
        && m.file_type().is_file()
        && (m.dev(), m.ino()) == expected_dev_ino
    {
        let _ = fs::remove_file(part);
    }
}

/// Creates an anonymous (immediately unlinked on Unix) read-write temporary
/// file in `dir` for spilling encoded `.ktab` bucket count payloads without
/// holding all 1,024 count buckets in RAM.
fn create_anonymous_counts_spill(dir: &Path) -> Result<File> {
    static SPILL_SEQ: AtomicU64 = AtomicU64::new(0);

    let parent = if dir.as_os_str().is_empty() {
        Path::new(".")
    } else {
        dir
    };
    let pid = std::process::id();
    for _ in 0..1024 {
        let seq = SPILL_SEQ.fetch_add(1, Ordering::Relaxed);
        let tmp = parent.join(format!(".grm-ops-counts-{pid}-{seq}.tmp"));
        match OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .mode(0o600)
            .custom_flags(libc::O_NOFOLLOW)
            .open(&tmp)
        {
            Ok(file) => {
                let _ = fs::remove_file(&tmp);
                return Ok(file);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                return Err(e).with_context(|| format!("create counts spill {}", tmp.display()));
            }
        }
    }
    bail!(
        "failed to allocate unique counts spill file in {}",
        parent.display()
    )
}

fn hash_file_excluding_slot(file: &File, slot_start: usize, slot_end: usize) -> Result<[u8; 32]> {
    let file_len = file.metadata()?.len();
    ensure!(
        slot_start <= slot_end && (slot_end as u64) <= file_len,
        "output file truncated before digest slot"
    );
    let mut sha = Sha256Context::new(&SHA256);
    let mut buf = [0u8; 64 * 1024];

    let mut pos = 0u64;
    let prefix_end = slot_start as u64;
    while pos < prefix_end {
        let take = (prefix_end - pos).min(buf.len() as u64) as usize;
        file.read_exact_at(&mut buf[..take], pos)?;
        sha.update(&buf[..take]);
        pos += take as u64;
    }

    pos = slot_end as u64;
    while pos < file_len {
        let take = (file_len - pos).min(buf.len() as u64) as usize;
        file.read_exact_at(&mut buf[..take], pos)?;
        sha.update(&buf[..take]);
        pos += take as u64;
    }

    let digest = sha.finish();
    let mut out = [0u8; 32];
    out.copy_from_slice(digest.as_ref());
    Ok(out)
}

struct StreamingGrkWriter {
    target: PathBuf,
    part: PathBuf,
    part_dev_ino: (u64, u64),
    created_dirs: Vec<PathBuf>,
    writer: Option<BufWriter<File>>,
    name: String,
    k: usize,
    modality: InputModality,
    data_start: u64,
    offsets: [u64; BUCKETS + 1],
    bucket_counts: [u32; BUCKETS],
    cur_offset: u64,
    next_bucket: usize,
    finished: bool,
}

impl StreamingGrkWriter {
    fn create(path: &Path, name: &str, k: usize, modality: InputModality) -> Result<Self> {
        ensure!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
        let _ = u32::try_from(name.len()).context("sample name exceeds u32 length")?;
        confine::regular_or_absent(path)?;

        let table_len = ((BUCKETS + 1) as u64)
            .checked_mul(8)
            .and_then(|v| v.checked_add((BUCKETS as u64).checked_mul(4)?))
            .context("grk table length overflow")?;
        let data_start = (GRK_HEADER_LEN as u64)
            .checked_add(name.len() as u64)
            .and_then(|v| v.checked_add(table_len))
            .context("grk header length overflow")?;

        let created_dirs = if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            spss::create_missing_parents(parent)?
        } else {
            Vec::new()
        };
        if let Err(e) = confine::regular_or_absent(path) {
            spss::remove_created_dirs(&created_dirs);
            return Err(e);
        }
        let (part, file) = match create_unique_rw_part(path) {
            Ok(pair) => pair,
            Err(e) => {
                spss::remove_created_dirs(&created_dirs);
                return Err(e);
            }
        };
        let part_dev_ino = match file.metadata() {
            Ok(m) => (m.dev(), m.ino()),
            Err(e) => {
                drop(file);
                let _ = fs::remove_file(&part);
                spss::remove_created_dirs(&created_dirs);
                return Err(e).with_context(|| format!("stat {}", part.display()));
            }
        };
        let mut this = Self {
            target: path.to_path_buf(),
            part,
            part_dev_ino,
            created_dirs,
            writer: Some(BufWriter::with_capacity(128 * 1024, file)),
            name: name.to_string(),
            k,
            modality,
            data_start,
            offsets: [0u64; BUCKETS + 1],
            bucket_counts: [0u32; BUCKETS],
            cur_offset: 0,
            next_bucket: 0,
            finished: false,
        };
        this.writer
            .as_mut()
            .unwrap()
            .seek(SeekFrom::Start(data_start))?;
        Ok(this)
    }

    fn write_bucket(&mut self, bucket: usize, count: u32, key_payload: &[u8]) -> Result<()> {
        ensure!(
            bucket == self.next_bucket && bucket < BUCKETS,
            "streaming grk bucket {bucket} out of order (expected {})",
            self.next_bucket
        );
        if count == 0 {
            ensure!(
                key_payload.is_empty(),
                "empty grk bucket {bucket} carries key payload bytes"
            );
        } else {
            ensure!(
                !key_payload.is_empty(),
                "non-empty grk bucket {bucket} missing key payload bytes"
            );
        }
        self.offsets[bucket] = self.cur_offset;
        self.bucket_counts[bucket] = count;
        if !key_payload.is_empty() {
            self.writer.as_mut().unwrap().write_all(key_payload)?;
            self.cur_offset = self
                .cur_offset
                .checked_add(key_payload.len() as u64)
                .context("grk payload offset overflow")?;
        }
        self.next_bucket += 1;
        Ok(())
    }

    fn finish(mut self) -> Result<()> {
        ensure!(
            self.next_bucket == BUCKETS,
            "incomplete grk bucket stream ({}/{BUCKETS})",
            self.next_bucket
        );
        self.offsets[BUCKETS] = self.cur_offset;
        let n_kmers = self
            .bucket_counts
            .iter()
            .try_fold(0u64, |acc, &c| acc.checked_add(c as u64))
            .context("grk n_kmers overflow")?;
        let name_len = u32::try_from(self.name.len()).context("sample name exceeds u32")?;
        let key_width: u8 = if self.k <= MAX_K_U64 { 8 } else { 16 };

        let mut prefix = [0u8; GRK_DIGEST_START];
        prefix[0..8].copy_from_slice(MAGIC_GRKSET);
        prefix[8] = self.k as u8;
        prefix[9] = BUCKET_BITS as u8;
        prefix[10] = key_width;
        prefix[11] = self.modality.as_byte();
        prefix[16..24].copy_from_slice(&n_kmers.to_le_bytes());
        prefix[24..28].copy_from_slice(&name_len.to_le_bytes());

        let mut w = self.writer.take().expect("grk writer still open");
        w.flush()?;
        w.seek(SeekFrom::Start(0))?;
        w.write_all(&prefix)?;
        w.write_all(&[0u8; 32])?;
        w.write_all(self.name.as_bytes())?;
        for o in self.offsets {
            w.write_all(&o.to_le_bytes())?;
        }
        for c in self.bucket_counts {
            w.write_all(&c.to_le_bytes())?;
        }
        w.flush()?;

        let expected_len = self
            .data_start
            .checked_add(self.cur_offset)
            .context("grk file length overflow")?;
        let actual_len = w.get_ref().metadata()?.len();
        ensure!(
            actual_len == expected_len,
            "grk output length mismatch (expected {expected_len}, got {actual_len})"
        );

        let digest = hash_file_excluding_slot(w.get_ref(), GRK_DIGEST_START, GRK_DIGEST_END)?;
        w.seek(SeekFrom::Start(GRK_DIGEST_START as u64))?;
        w.write_all(&digest)?;
        w.flush()?;
        drop(w);

        confine::replace_with(&self.part, &self.target)?;
        self.finished = true;
        Ok(())
    }
}

impl Drop for StreamingGrkWriter {
    fn drop(&mut self) {
        self.writer = None;
        if !self.finished {
            remove_owned_part(&self.part, self.part_dev_ino);
            spss::remove_created_dirs(&self.created_dirs);
        }
    }
}

struct StreamingKtabWriter {
    target: PathBuf,
    part: PathBuf,
    part_dev_ino: (u64, u64),
    created_dirs: Vec<PathBuf>,
    writer: Option<BufWriter<File>>,
    counts_spill: Option<BufWriter<File>>,
    name: String,
    k: usize,
    modality: InputModality,
    key_data_start: u64,
    key_offsets: [u64; BUCKETS + 1],
    count_offsets: [u64; BUCKETS + 1],
    bucket_counts: [u32; BUCKETS],
    cur_key_offset: u64,
    cur_count_offset: u64,
    next_bucket: usize,
    finished: bool,
}

impl StreamingKtabWriter {
    fn create(path: &Path, name: &str, k: usize, modality: InputModality) -> Result<Self> {
        ensure!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
        let _ = u32::try_from(name.len()).context("sample name exceeds u32 length")?;
        confine::regular_or_absent(path)?;

        let table_len = ((BUCKETS + 1) as u64)
            .checked_mul(16)
            .and_then(|v| v.checked_add((BUCKETS as u64).checked_mul(4)?))
            .context("ktab table length overflow")?;
        let key_data_start = (KTAB_HEADER_LEN as u64)
            .checked_add(name.len() as u64)
            .and_then(|v| v.checked_add(table_len))
            .context("ktab header length overflow")?;

        let created_dirs = if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            spss::create_missing_parents(parent)?
        } else {
            Vec::new()
        };
        if let Err(e) = confine::regular_or_absent(path) {
            spss::remove_created_dirs(&created_dirs);
            return Err(e);
        }
        let (part, file) = match create_unique_rw_part(path) {
            Ok(pair) => pair,
            Err(e) => {
                spss::remove_created_dirs(&created_dirs);
                return Err(e);
            }
        };
        let part_dev_ino = match file.metadata() {
            Ok(m) => (m.dev(), m.ino()),
            Err(e) => {
                drop(file);
                let _ = fs::remove_file(&part);
                spss::remove_created_dirs(&created_dirs);
                return Err(e).with_context(|| format!("stat {}", part.display()));
            }
        };
        let mut this = Self {
            target: path.to_path_buf(),
            part,
            part_dev_ino,
            created_dirs,
            writer: Some(BufWriter::with_capacity(128 * 1024, file)),
            counts_spill: None,
            name: name.to_string(),
            k,
            modality,
            key_data_start,
            key_offsets: [0u64; BUCKETS + 1],
            count_offsets: [0u64; BUCKETS + 1],
            bucket_counts: [0u32; BUCKETS],
            cur_key_offset: 0,
            cur_count_offset: 0,
            next_bucket: 0,
            finished: false,
        };
        this.writer
            .as_mut()
            .unwrap()
            .seek(SeekFrom::Start(key_data_start))?;
        Ok(this)
    }

    fn write_bucket(
        &mut self,
        bucket: usize,
        count: u32,
        key_payload: &[u8],
        counts_needed: bool,
        count_payload: &[u8],
    ) -> Result<()> {
        ensure!(
            bucket == self.next_bucket && bucket < BUCKETS,
            "streaming ktab bucket {bucket} out of order (expected {})",
            self.next_bucket
        );
        if count == 0 {
            ensure!(
                key_payload.is_empty(),
                "empty ktab bucket {bucket} carries key payload bytes"
            );
        } else {
            ensure!(
                !key_payload.is_empty(),
                "non-empty ktab bucket {bucket} missing key payload bytes"
            );
        }
        self.key_offsets[bucket] = self.cur_key_offset;
        self.bucket_counts[bucket] = count;
        if !key_payload.is_empty() {
            self.writer.as_mut().unwrap().write_all(key_payload)?;
            self.cur_key_offset = self
                .cur_key_offset
                .checked_add(key_payload.len() as u64)
                .context("ktab key offset overflow")?;
        }
        if counts_needed {
            if self.counts_spill.is_none() {
                let spill_dir = self.target.parent().unwrap_or_else(|| Path::new("."));
                let spill_file = create_anonymous_counts_spill(spill_dir)?;
                let mut cw = BufWriter::with_capacity(64 * 1024, spill_file);
                let mut all_one_marker = Vec::new();
                encode_bucket_counts(&[1], &mut all_one_marker);
                for prev_b in 0..bucket {
                    self.count_offsets[prev_b] = self.cur_count_offset;
                    if self.bucket_counts[prev_b] > 0 {
                        cw.write_all(&all_one_marker)?;
                        self.cur_count_offset = self
                            .cur_count_offset
                            .checked_add(all_one_marker.len() as u64)
                            .context("ktab count offset overflow")?;
                    }
                }
                self.counts_spill = Some(cw);
            }
            self.count_offsets[bucket] = self.cur_count_offset;
            if count == 0 {
                ensure!(
                    count_payload.is_empty(),
                    "empty ktab bucket {bucket} carries count payload bytes"
                );
            } else {
                ensure!(
                    !count_payload.is_empty(),
                    "non-empty counted ktab bucket {bucket} missing count payload bytes"
                );
                self.counts_spill
                    .as_mut()
                    .unwrap()
                    .write_all(count_payload)?;
                self.cur_count_offset = self
                    .cur_count_offset
                    .checked_add(count_payload.len() as u64)
                    .context("ktab count offset overflow")?;
            }
        }
        self.next_bucket += 1;
        Ok(())
    }

    fn finish(
        mut self,
        min_count: u32,
        max_count_observed: u32,
        saturated_counts: u64,
        presence_only: bool,
    ) -> Result<()> {
        ensure!(
            self.next_bucket == BUCKETS,
            "incomplete ktab bucket stream ({}/{BUCKETS})",
            self.next_bucket
        );
        self.key_offsets[BUCKETS] = self.cur_key_offset;
        let n_kmers = self
            .bucket_counts
            .iter()
            .try_fold(0u64, |acc, &c| acc.checked_add(c as u64))
            .context("ktab n_kmers overflow")?;
        ensure!(
            saturated_counts <= n_kmers,
            "saturated_counts {saturated_counts} exceeds n_kmers {n_kmers}"
        );
        if presence_only {
            let expected_max = u32::from(n_kmers > 0);
            ensure!(
                saturated_counts == 0
                    && max_count_observed == expected_max
                    && self.counts_spill.is_none()
                    && self.cur_count_offset == 0,
                "presence-only ktab cannot carry counts above 1 or saturated counts"
            );
            self.count_offsets = [0u64; BUCKETS + 1];
        } else {
            self.count_offsets[BUCKETS] = self.cur_count_offset;
        }
        if saturated_counts > 0 {
            ensure!(
                max_count_observed == MAX_COUNT,
                "saturated_counts > 0 requires max_count_observed == u32::MAX"
            );
        }
        if n_kmers > 0 {
            ensure!(
                min_count <= max_count_observed,
                "ktab min_count ({min_count}) exceeds max_count_observed ({max_count_observed})"
            );
        }

        let mut w = self.writer.take().expect("ktab writer still open");
        if !presence_only {
            let mut cw = self
                .counts_spill
                .take()
                .context("missing counts spill for counted ktab")?;
            cw.flush()?;
            let mut cf = cw.into_inner().map_err(|e| e.into_error())?;
            cf.seek(SeekFrom::Start(0))?;
            let mut copy_buf = [0u8; 64 * 1024];
            let mut copied = 0u64;
            loop {
                let n = cf.read(&mut copy_buf)?;
                if n == 0 {
                    break;
                }
                w.write_all(&copy_buf[..n])?;
                copied = copied
                    .checked_add(n as u64)
                    .context("ktab copied count byte overflow")?;
            }
            drop(cf);
            ensure!(
                copied == self.cur_count_offset,
                "ktab counts spill copy mismatch (expected {}, copied {copied})",
                self.cur_count_offset
            );
        }

        let name_len = u32::try_from(self.name.len()).context("sample name exceeds u32")?;
        let key_width: u8 = if self.k <= MAX_K_U64 { 8 } else { 16 };
        let mut flags: u8 = 0;
        if presence_only {
            flags |= FLAG_PRESENCE_ONLY;
        }
        if saturated_counts > 0 {
            flags |= FLAG_SATURATED_COUNTS;
        }

        let mut prefix = [0u8; KTAB_DIGEST_START];
        prefix[0..8].copy_from_slice(MAGIC_KTAB);
        prefix[8] = self.k as u8;
        prefix[9] = BUCKET_BITS as u8;
        prefix[10] = key_width;
        prefix[11] = flags;
        prefix[12] = self.modality.as_byte();
        prefix[16..20].copy_from_slice(&min_count.to_le_bytes());
        prefix[20..24].copy_from_slice(&max_count_observed.to_le_bytes());
        prefix[24..32].copy_from_slice(&n_kmers.to_le_bytes());
        prefix[32..40].copy_from_slice(&saturated_counts.to_le_bytes());
        prefix[40..44].copy_from_slice(&name_len.to_le_bytes());

        w.flush()?;
        w.seek(SeekFrom::Start(0))?;
        w.write_all(&prefix)?;
        w.write_all(&[0u8; 32])?;
        w.write_all(self.name.as_bytes())?;
        for o in self.key_offsets {
            w.write_all(&o.to_le_bytes())?;
        }
        for o in self.count_offsets {
            w.write_all(&o.to_le_bytes())?;
        }
        for c in self.bucket_counts {
            w.write_all(&c.to_le_bytes())?;
        }
        w.flush()?;

        let count_bytes = if presence_only {
            0
        } else {
            self.cur_count_offset
        };
        let expected_len = self
            .key_data_start
            .checked_add(self.cur_key_offset)
            .and_then(|v| v.checked_add(count_bytes))
            .context("ktab file length overflow")?;
        let actual_len = w.get_ref().metadata()?.len();
        ensure!(
            actual_len == expected_len,
            "ktab output length mismatch (expected {expected_len}, got {actual_len})"
        );

        let digest = hash_file_excluding_slot(w.get_ref(), KTAB_DIGEST_START, KTAB_DIGEST_END)?;
        w.seek(SeekFrom::Start(KTAB_DIGEST_START as u64))?;
        w.write_all(&digest)?;
        w.flush()?;
        drop(w);

        confine::replace_with(&self.part, &self.target)?;
        self.finished = true;
        Ok(())
    }
}

impl Drop for StreamingKtabWriter {
    fn drop(&mut self) {
        self.writer = None;
        self.counts_spill = None;
        if !self.finished {
            remove_owned_part(&self.part, self.part_dev_ino);
            spss::remove_created_dirs(&self.created_dirs);
        }
    }
}

enum StreamingTableWriter {
    Grk(Box<StreamingGrkWriter>),
    Ktab(Box<StreamingKtabWriter>),
}

impl StreamingTableWriter {
    fn create(
        path: &Path,
        name: &str,
        k: usize,
        modality: InputModality,
        presence_only_out: bool,
    ) -> Result<Self> {
        if presence_only_out {
            Ok(Self::Grk(Box::new(StreamingGrkWriter::create(
                path, name, k, modality,
            )?)))
        } else {
            Ok(Self::Ktab(Box::new(StreamingKtabWriter::create(
                path, name, k, modality,
            )?)))
        }
    }
}

fn open_and_verify_tables(
    inputs: &[PathBuf],
    allow_unchecked_kset: bool,
    action: &str,
) -> Result<(Vec<AnyTableReader>, usize)> {
    let mut readers = Vec::with_capacity(inputs.len());
    for p in inputs {
        let r = AnyTableReader::open(p)?;
        if matches!(r, AnyTableReader::V1(_)) {
            ensure!(
                allow_unchecked_kset,
                "{}: refusing to {action} unchecked .kset v1 (GRMKSET1) without --allow-unchecked-kset; .kset v1 carries no header checksum",
                p.display()
            );
        }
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
/// `intersect`, `diff`, or `symdiff`) across 2 to `REVIEWED_COLUMNS` tables,
/// streaming finished buckets one at a time into a unique per-run staging file
/// beside `out_path` before atomically renaming it into place.
///
/// Refuses legacy `.kset` v1 (`GRMKSET1`, no header checksum) inputs unless
/// `cfg.allow_unchecked_kset` is `true`, and validates every decoded v1 key
/// per bucket when enabled.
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
    let input_refs: Vec<&Path> = inputs.iter().map(PathBuf::as_path).collect();
    refuse_output_same_as_inputs(&input_refs, out_path)?;

    let (readers, k) = open_and_verify_tables(inputs, cfg.allow_unchecked_kset, "combine")?;
    let modality = resolve_output_modality(&readers);
    if k <= MAX_K_U64 {
        run_set_op_generic::<u64>(op, inputs, &readers, k, modality, out_path, cfg)
    } else {
        run_set_op_generic::<u128>(op, inputs, &readers, k, modality, out_path, cfg)
    }
}

fn run_set_op_generic<K: KmerKey>(
    op: SetOp,
    inputs: &[PathBuf],
    readers: &[AnyTableReader],
    k: usize,
    modality: InputModality,
    out_path: &Path,
    cfg: &SetOpConfig,
) -> Result<SetOpSummary> {
    let n_inputs = readers.len();
    if k > MAX_K_U64 {
        for (i, r) in readers.iter().enumerate() {
            ensure!(
                !matches!(r, AnyTableReader::V1(_)),
                "{}: .kset v1 does not support k={k} > {MAX_K_U64}",
                inputs[i].display()
            );
        }
    }
    let v1_space = readers
        .iter()
        .any(|r| matches!(r, AnyTableReader::V1(_)))
        .then(|| K::new_space(k));

    let mut writer = StreamingTableWriter::create(
        out_path,
        &cfg.sample_name,
        k,
        modality,
        cfg.presence_only_out,
    )?;

    let mut fnv = Fnv::new();
    let mut keys_sha = Sha256Context::new(&SHA256);
    let mut n_kmers_out = 0u64;
    let mut min_count_out = u32::MAX;
    let mut max_count_out = 0u32;
    let mut saturated_counts = 0u64;
    let mut all_ones = true;

    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut key_payload = Vec::new();
    let mut count_payload = Vec::new();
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
            if matches!(readers[i], AnyTableReader::V1(_)) {
                let space = v1_space.as_ref().expect("v1 space initialized");
                validate_v1_bucket_keys(&inputs[i], k, b, space, &per_input_keys[i])?;
            }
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

        let b_count = u32::try_from(out_keys.len()).context("bucket count exceeds u32")?;
        key_payload.clear();
        encode_bucket_keys(k, b, &out_keys, &mut key_payload);
        match &mut writer {
            StreamingTableWriter::Grk(gw) => {
                gw.write_bucket(b, b_count, &key_payload)?;
            }
            StreamingTableWriter::Ktab(kw) => {
                count_payload.clear();
                if !all_ones && !out_counts.is_empty() {
                    encode_bucket_counts(&out_counts, &mut count_payload);
                }
                kw.write_bucket(b, b_count, &key_payload, !all_ones, &count_payload)?;
            }
        }
    }

    #[cfg(test)]
    run_after_ops_decode_hook();
    validate_ktab_input_totals(readers, &in_observed_min, &in_observed_max, &in_at_cap)?;

    let out_fmt = match writer {
        StreamingTableWriter::Grk(gw) => {
            gw.finish()?;
            TableFormat::GrKset
        }
        StreamingTableWriter::Ktab(kw) => {
            let presence_only = all_ones;
            let min_count = if n_kmers_out == 0 {
                1
            } else {
                min_count_out.min(1)
            };
            kw.finish(min_count, max_count_out, saturated_counts, presence_only)?;
            TableFormat::Ktab
        }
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
/// Refuses legacy `.kset` v1 (`GRMKSET1`, no header checksum) inputs unless
/// `cfg.allow_unchecked_kset` is `true`, and validates every decoded v1 key
/// per bucket when enabled.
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

    let (readers, k) = open_and_verify_tables(inputs, cfg.allow_unchecked_kset, "export")?;
    if k <= MAX_K_U64 {
        export_matrix_generic::<u64>(inputs, &readers, &sample_names, k, out_dir, cfg)
    } else {
        export_matrix_generic::<u128>(inputs, &readers, &sample_names, k, out_dir, cfg)
    }
}

fn export_matrix_generic<K: KmerKey>(
    inputs: &[PathBuf],
    readers: &[AnyTableReader],
    sample_names: &[String],
    k: usize,
    out_dir: &Path,
    cfg: &MatrixExportConfig,
) -> Result<MatrixManifest> {
    let n_samples = readers.len();
    if k > MAX_K_U64 {
        for (i, r) in readers.iter().enumerate() {
            ensure!(
                !matches!(r, AnyTableReader::V1(_)),
                "{}: .kset v1 does not support k={k} > {MAX_K_U64}",
                inputs[i].display()
            );
        }
    }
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
            if matches!(readers[i], AnyTableReader::V1(_)) {
                validate_v1_bucket_keys(&inputs[i], k, b, &space, &per_keys[i])?;
            }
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

    fn is_staging_name(name: &str) -> bool {
        name.ends_with(".part") || name.contains(".part.") || name.starts_with(".grm-ops-counts-")
    }

    fn assert_no_staging_files(dir: &Path) {
        for entry in fs::read_dir(dir).unwrap() {
            let name = entry.unwrap().file_name().to_string_lossy().into_owned();
            assert!(!is_staging_name(&name), "leftover staging file: {name}");
        }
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
                    assert_no_staging_files(dir.path());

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

    fn write_raw_kset_v1(path: &Path, k: usize, name: &str, bucket_gaps: &[(usize, Vec<u64>)]) {
        let mut by_bucket: Vec<Vec<u64>> = vec![Vec::new(); BUCKETS];
        for (b, gaps) in bucket_gaps {
            by_bucket[*b].extend_from_slice(gaps);
        }
        let mut data = Vec::new();
        let mut offsets = [0u64; BUCKETS + 1];
        let mut counts = [0u32; BUCKETS];
        let mut n_kmers = 0u64;
        for b in 0..BUCKETS {
            offsets[b] = data.len() as u64;
            counts[b] = by_bucket[b].len() as u32;
            n_kmers += counts[b] as u64;
            for &g in &by_bucket[b] {
                let mut v = g;
                while v >= 0x80 {
                    data.push((v as u8) | 0x80);
                    v >>= 7;
                }
                data.push(v as u8);
            }
        }
        offsets[BUCKETS] = data.len() as u64;

        let mut raw = Vec::new();
        raw.extend_from_slice(b"GRMKSET1");
        raw.push(k as u8);
        raw.push(BUCKET_BITS as u8);
        raw.extend_from_slice(&[0u8, 0u8]);
        raw.extend_from_slice(&n_kmers.to_le_bytes());
        raw.extend_from_slice(&(name.len() as u32).to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        for o in offsets {
            raw.extend_from_slice(&o.to_le_bytes());
        }
        for c in counts {
            raw.extend_from_slice(&c.to_le_bytes());
        }
        raw.extend_from_slice(&data);
        fs::write(path, raw).unwrap();
    }

    fn synth_key_in_bucket_u64(k: usize, bucket: usize, offset: u64) -> u64 {
        u64::bucket_floor(bucket, k, BUCKET_BITS) + offset
    }

    fn synth_key_in_bucket_u128(k: usize, bucket: usize, offset: u128) -> u128 {
        u128::bucket_floor(bucket, k, BUCKET_BITS) + offset
    }

    #[test]
    fn streaming_writer_matches_buffered_writers_byte_for_byte() {
        // Synthetic bucketed tables exercising every streaming path against the
        // reference buffered writers (write_gr_kset_from_buckets / write_ktab_from_buckets).
        use crate::kcount::format::{
            KtabWriteMeta, write_gr_kset_from_buckets, write_ktab_from_buckets,
        };

        let dir = tempfile::tempdir().unwrap();
        let k = 21usize;

        // Build two multi-bucket synthetic inputs covering:
        // - empty buckets (0, 2, 100)
        // - early buckets (1, 3, 250) with all counts == 1 before the first non-1 bucket
        // - late non-1 transition at bucket 512 (tiered counts <254, 254..65534, >=65535)
        // - another all-1 bucket at 700 after counts_spill is already open
        // - deep bucket at 900 forcing COUNT_MODE_U16_ESC (many counts in 300..50_000)
        // - saturated count at bucket 1023 (3e9 + 2e9 -> u32::MAX)
        let mut a_entries: Vec<(u64, u32)> = Vec::new();
        let mut b_entries: Vec<(u64, u32)> = Vec::new();

        // Buckets 1, 3, 250: disjoint all-1 keys (so union has count 1 in these buckets).
        for (idx, b) in [1usize, 3, 250].into_iter().enumerate() {
            a_entries.push((synth_key_in_bucket_u64(k, b, 5 + idx as u64), 1));
            b_entries.push((synth_key_in_bucket_u64(k, b, 50 + idx as u64), 1));
        }
        // Bucket 512: mixed tiers (< 254, 254..65534, >= 65535).
        a_entries.push((synth_key_in_bucket_u64(k, 512, 10), 100));
        b_entries.push((synth_key_in_bucket_u64(k, 512, 10), 100)); // sum 200 (<254)
        a_entries.push((synth_key_in_bucket_u64(k, 512, 20), 200));
        b_entries.push((synth_key_in_bucket_u64(k, 512, 20), 100)); // sum 300 (254..65534)
        a_entries.push((synth_key_in_bucket_u64(k, 512, 30), 40_000));
        b_entries.push((synth_key_in_bucket_u64(k, 512, 30), 30_000)); // sum 70_000 (>=65535)
        // Bucket 700: all-1 again after counts_spill opened.
        a_entries.push((synth_key_in_bucket_u64(k, 700, 7), 1));
        b_entries.push((synth_key_in_bucket_u64(k, 700, 9), 1));
        // Bucket 900: 32 keys with counts 1000..40000 -> u16_esc beats tiered.
        for j in 0..32u64 {
            a_entries.push((
                synth_key_in_bucket_u64(k, 900, 10 + j * 3),
                500 + (j as u32) * 100,
            ));
            b_entries.push((
                synth_key_in_bucket_u64(k, 900, 10 + j * 3),
                600 + (j as u32) * 200,
            ));
        }
        // Bucket 1023: saturating sum 3_000_000_000 + 2_000_000_000 -> u32::MAX.
        a_entries.push((synth_key_in_bucket_u64(k, 1023, 100), 3_000_000_000));
        b_entries.push((synth_key_in_bucket_u64(k, 1023, 100), 2_000_000_000));

        a_entries.sort_unstable_by_key(|&(key, _)| key);
        b_entries.sort_unstable_by_key(|&(key, _)| key);

        let a_path = dir.path().join("a.ktab");
        let b_path = dir.path().join("b.ktab");
        write_ktab(&a_path, "sample", k, InputModality::Reads, 1, 0, &a_entries).unwrap();
        write_ktab(&b_path, "sample", k, InputModality::Reads, 1, 0, &b_entries).unwrap();

        let compare_op_with_ref =
            |label: &str, op: SetOp, presence_only_out: bool, allow_sat: bool| {
                let ext = if presence_only_out { "grk" } else { "ktab" };
                let stream_out = dir.path().join(format!("stream_{label}.{ext}"));
                let ref_out = dir.path().join(format!("ref_{label}.{ext}"));
                let sum = run_set_op(
                    op,
                    &[a_path.clone(), b_path.clone()],
                    &stream_out,
                    &SetOpConfig {
                        sample_name: "stream_lbl".to_string(),
                        presence_only_out,
                        allow_saturation: allow_sat,
                        allow_unchecked_kset: false,
                    },
                )
                .unwrap();

                // Rebuild exact expected bytes via buffered reference writer.
                if presence_only_out {
                    let keys = GrKsetReader::open_verified(&stream_out)
                        .unwrap()
                        .read_all::<u64>()
                        .unwrap();
                    let mut bc = [0u32; BUCKETS];
                    let mut kp = vec![Vec::new(); BUCKETS];
                    let mut i = 0;
                    for b in 0..BUCKETS {
                        let s = i;
                        while i < keys.len() && keys[i].bucket_of(k, BUCKET_BITS) == b {
                            i += 1;
                        }
                        bc[b] = (i - s) as u32;
                        encode_bucket_keys(k, b, &keys[s..i], &mut kp[b]);
                    }
                    write_gr_kset_from_buckets(&ref_out, "stream_lbl", k, sum.modality, &bc, &kp)
                        .unwrap();
                } else {
                    let entries = KtabReader::open_verified(&stream_out)
                        .unwrap()
                        .read_all::<u64>()
                        .unwrap();
                    let mut bc = [0u32; BUCKETS];
                    let mut kp = vec![Vec::new(); BUCKETS];
                    let mut cp = vec![Vec::new(); BUCKETS];
                    let presence = entries.iter().all(|&(_, c)| c == 1);
                    let min_c = entries
                        .iter()
                        .map(|&(_, c)| c)
                        .min()
                        .map_or(1, |m| m.min(1));
                    let max_c = entries.iter().map(|&(_, c)| c).max().unwrap_or(0);
                    let mut i = 0;
                    for b in 0..BUCKETS {
                        let mut bk = Vec::new();
                        let mut bv = Vec::new();
                        while i < entries.len() && entries[i].0.bucket_of(k, BUCKET_BITS) == b {
                            bk.push(entries[i].0);
                            bv.push(entries[i].1);
                            i += 1;
                        }
                        bc[b] = bk.len() as u32;
                        encode_bucket_keys(k, b, &bk, &mut kp[b]);
                        if !presence && !bv.is_empty() {
                            encode_bucket_counts(&bv, &mut cp[b]);
                        }
                    }
                    let meta = KtabWriteMeta {
                        name: "stream_lbl",
                        k,
                        modality: sum.modality,
                        min_count: min_c,
                        max_count_observed: max_c,
                        saturated_counts: sum.saturated_counts,
                        presence_only: presence,
                    };
                    write_ktab_from_buckets(&ref_out, &meta, &bc, &kp, &cp).unwrap();
                }
                assert_eq!(
                    fs::read(&stream_out).unwrap(),
                    fs::read(&ref_out).unwrap(),
                    "{label}: streaming bytes differed from buffered reference writer"
                );
                assert_no_staging_files(dir.path());
            };

        compare_op_with_ref("union_ktab", SetOp::Union, false, true);
        compare_op_with_ref("union_grk", SetOp::Union, true, false);
        compare_op_with_ref("intersect_ktab", SetOp::Intersect, false, false);
        compare_op_with_ref("intersect_grk", SetOp::Intersect, true, false);
        compare_op_with_ref("diff_ktab", SetOp::Diff, false, false);
        compare_op_with_ref("symdiff_ktab", SetOp::SymDiff, false, false);

        // Empty output parity (diff of a with itself) for both .ktab and .grk.
        for presence_only_out in [false, true] {
            let ext = if presence_only_out { "grk" } else { "ktab" };
            let empty_stream = dir.path().join(format!("empty_stream.{ext}"));
            let empty_ref = dir.path().join(format!("empty_ref.{ext}"));
            let sum = run_set_op(
                SetOp::Diff,
                &[a_path.clone(), a_path.clone()],
                &empty_stream,
                &SetOpConfig {
                    presence_only_out,
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(sum.n_kmers_out, 0);
            assert!(sum.presence_only);
            if presence_only_out {
                write_gr_kset::<u64>(
                    &empty_ref,
                    DEFAULT_SAMPLE_NAME,
                    k,
                    InputModality::Reads,
                    &[],
                )
                .unwrap();
            } else {
                write_ktab::<u64>(
                    &empty_ref,
                    DEFAULT_SAMPLE_NAME,
                    k,
                    InputModality::Reads,
                    1,
                    0,
                    &[],
                )
                .unwrap();
            }
            assert_eq!(
                fs::read(&empty_stream).unwrap(),
                fs::read(&empty_ref).unwrap(),
                "empty output (po={presence_only_out}) byte parity mismatch"
            );
            assert_no_staging_files(dir.path());
        }

        // All-1 .ktab parity (intersect of two presence-only tables).
        let ones_a = dir.path().join("ones_a.grk");
        let ones_b = dir.path().join("ones_b.grk");
        let keys_ones = vec![
            synth_key_in_bucket_u64(k, 2, 11),
            synth_key_in_bucket_u64(k, 800, 19),
        ];
        write_gr_kset(&ones_a, "sample", k, InputModality::Assembly, &keys_ones).unwrap();
        write_gr_kset(&ones_b, "sample", k, InputModality::Assembly, &keys_ones).unwrap();
        let ones_stream = dir.path().join("ones_stream.ktab");
        let ones_ref = dir.path().join("ones_ref.ktab");
        let sum_ones = run_set_op(
            SetOp::Intersect,
            &[ones_a, ones_b],
            &ones_stream,
            &SetOpConfig::default(),
        )
        .unwrap();
        assert!(sum_ones.presence_only);
        write_ktab(
            &ones_ref,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Assembly,
            1,
            0,
            &[(keys_ones[0], 1), (keys_ones[1], 1)],
        )
        .unwrap();
        assert_eq!(
            fs::read(&ones_stream).unwrap(),
            fs::read(&ones_ref).unwrap()
        );
        assert_no_staging_files(dir.path());

        // u128 (k = 64) parity with late non-1 transition and saturation.
        let k64 = 64usize;
        let w_a = dir.path().join("w64_a.ktab");
        let w_b = dir.path().join("w64_b.ktab");
        let wa_entries = vec![
            (synth_key_in_bucket_u128(k64, 5, 1), 1),
            (synth_key_in_bucket_u128(k64, 900, 42), 3_000_000_000),
        ];
        let wb_entries = vec![
            (synth_key_in_bucket_u128(k64, 5, 2), 1),
            (synth_key_in_bucket_u128(k64, 900, 42), 2_000_000_000),
        ];
        write_ktab(&w_a, "s", k64, InputModality::Reads, 1, 0, &wa_entries).unwrap();
        write_ktab(&w_b, "s", k64, InputModality::Reads, 1, 0, &wb_entries).unwrap();
        let w_stream = dir.path().join("w64_stream.ktab");
        let w_ref = dir.path().join("w64_ref.ktab");
        let ws = run_set_op(
            SetOp::Union,
            &[w_a, w_b],
            &w_stream,
            &SetOpConfig {
                allow_saturation: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(ws.saturated_counts, 1);
        write_ktab(
            &w_ref,
            DEFAULT_SAMPLE_NAME,
            k64,
            InputModality::Reads,
            1,
            1,
            &[
                (synth_key_in_bucket_u128(k64, 5, 1), 1),
                (synth_key_in_bucket_u128(k64, 5, 2), 1),
                (synth_key_in_bucket_u128(k64, 900, 42), MAX_COUNT),
            ],
        )
        .unwrap();
        assert_eq!(fs::read(&w_stream).unwrap(), fs::read(&w_ref).unwrap());
        assert_no_staging_files(dir.path());
    }

    #[test]
    fn streaming_writer_invariants_and_drop_cleanup() {
        // Synthetic inputs checking direct StreamingGrkWriter and StreamingKtabWriter guards,
        // unique per-run staging creation/retry, and post-finish zero staging files.
        use std::os::unix::fs::symlink;

        let dir = tempfile::tempdir().unwrap();

        // Out-of-order bucket and incomplete finish on StreamingGrkWriter.
        let grk_nested = dir.path().join("new_grk_dir/sub/out.grk");
        let mut gw =
            StreamingGrkWriter::create(&grk_nested, "sample", 21, InputModality::Assembly).unwrap();
        assert!(gw.write_bucket(1, 0, &[]).is_err());
        assert!(gw.write_bucket(0, 0, &[1]).is_err());
        assert!(gw.write_bucket(0, 1, &[]).is_err());
        gw.write_bucket(0, 0, &[]).unwrap();
        assert!(gw.finish().is_err());
        assert!(!grk_nested.exists());
        assert!(!dir.path().join("new_grk_dir").exists());
        assert_no_staging_files(dir.path());

        // Out-of-order bucket, bad payload, and inconsistent finish metadata on StreamingKtabWriter.
        let ktab_nested = dir.path().join("new_ktab_dir/sub/out.ktab");
        let mut kw =
            StreamingKtabWriter::create(&ktab_nested, "sample", 21, InputModality::Reads).unwrap();
        assert!(kw.write_bucket(1, 0, &[], false, &[]).is_err());
        assert!(kw.write_bucket(0, 0, &[1], false, &[]).is_err());
        assert!(kw.write_bucket(0, 1, &[], false, &[]).is_err());
        let mut k0 = Vec::new();
        encode_bucket_keys(21, 0, &[synth_key_in_bucket_u64(21, 0, 1)], &mut k0);
        assert!(kw.write_bucket(0, 1, &k0, true, &[]).is_err());
        kw.write_bucket(0, 1, &k0, false, &[]).unwrap();
        // Drop without finish: unique staging file and freshly created dirs must be removed.
        drop(kw);
        assert!(!ktab_nested.exists());
        assert!(!dir.path().join("new_ktab_dir").exists());
        assert_no_staging_files(dir.path());

        // Finish metadata checks on a full 1024-bucket ktab stream.
        let mut c0 = Vec::new();
        encode_bucket_counts(&[5], &mut c0);
        for (label, min_c, max_c, sat, po) in [
            ("po_with_spill", 1u32, 1u32, 0u64, true),
            ("sat_gt_n", 1, MAX_COUNT, 2, false),
            ("sat_wrong_max", 1, 5, 1, false),
            ("min_gt_max", 10, 5, 0, false),
        ] {
            let p = dir.path().join(format!("meta_{label}.ktab"));
            let mut kw =
                StreamingKtabWriter::create(&p, "sample", 21, InputModality::Reads).unwrap();
            kw.write_bucket(0, 1, &k0, true, &c0).unwrap();
            for b in 1..BUCKETS {
                kw.write_bucket(b, 0, &[], true, &[]).unwrap();
            }
            assert!(
                kw.finish(min_c, max_c, sat, po).is_err(),
                "{label}: finish should reject inconsistent metadata"
            );
            assert!(!p.exists());
            assert_no_staging_files(dir.path());
        }

        // Successful finish for BOTH .grk and .ktab leaves zero staging files behind (kills F16).
        let ok_grk = dir.path().join("ok_finish.grk");
        let mut gw_ok =
            StreamingGrkWriter::create(&ok_grk, "sample", 21, InputModality::Assembly).unwrap();
        gw_ok.write_bucket(0, 1, &k0).unwrap();
        for b in 1..BUCKETS {
            gw_ok.write_bucket(b, 0, &[]).unwrap();
        }
        gw_ok.finish().unwrap();
        assert_eq!(GrKsetReader::open_verified(&ok_grk).unwrap().n_kmers, 1);
        assert_no_staging_files(dir.path());

        let ok_ktab = dir.path().join("ok_finish.ktab");
        let mut kw_ok =
            StreamingKtabWriter::create(&ok_ktab, "sample", 21, InputModality::Reads).unwrap();
        kw_ok.write_bucket(0, 1, &k0, true, &c0).unwrap();
        for b in 1..BUCKETS {
            kw_ok.write_bucket(b, 0, &[], true, &[]).unwrap();
        }
        kw_ok.finish(1, 5, 0, false).unwrap();
        assert_eq!(KtabReader::open_verified(&ok_ktab).unwrap().n_kmers, 1);
        assert_no_staging_files(dir.path());

        // Unique staging helper retries past pre-existing regular files and symlinks without
        // removing or following them, creates mode 0o600, and remove_owned_part checks inode.
        let retry_dir = tempfile::tempdir().unwrap();
        let target = retry_dir.path().join("race.ktab");
        let existing_reg = confine::suffixed(&target, ".part.42.0.7");
        fs::write(&existing_reg, b"other-run-bytes").unwrap();
        let victim = retry_dir.path().join("victim.dat");
        fs::write(&victim, b"victim-untouched").unwrap();
        let existing_link = confine::suffixed(&target, ".part.42.1.7");
        symlink(&victim, &existing_link).unwrap();

        let seq = AtomicU64::new(0);
        let (created_path, created_file) =
            create_unique_rw_part_with_seq(&target, 42, 7, &seq).unwrap();
        assert_eq!(created_path, confine::suffixed(&target, ".part.42.2.7"));
        let created_meta = created_file.metadata().unwrap();
        assert_eq!(created_meta.mode() & 0o777, 0o600);
        assert_eq!(fs::read(&existing_reg).unwrap(), b"other-run-bytes");
        assert!(existing_link.is_symlink());
        assert_eq!(fs::read(&victim).unwrap(), b"victim-untouched");

        let dev_ino = (created_meta.dev(), created_meta.ino());
        drop(created_file);
        // Wrong (dev, ino) must NOT remove a file.
        remove_owned_part(&existing_reg, dev_ino);
        assert_eq!(fs::read(&existing_reg).unwrap(), b"other-run-bytes");
        // Matching (dev, ino) removes ONLY our owned staging file.
        remove_owned_part(&created_path, dev_ino);
        assert!(!created_path.exists());
        assert_eq!(fs::read(&existing_reg).unwrap(), b"other-run-bytes");
    }

    #[test]
    fn streaming_op_mid_stream_errors_leave_no_part_or_spill_and_preserve_existing_out() {
        // Synthetic inputs ensuring failed streaming ops clean up unique staging and spill files,
        // roll back new dirs, preserve pre-existing targets, and refuse symlinks / input overwrites.
        use std::os::unix::fs::symlink;

        let dir = tempfile::tempdir().unwrap();
        let k = 21usize;
        // Bucket 10 triggers counts_spill creation (count 2+3=5); bucket 600 triggers overflow!
        let a = dir.path().join("a.ktab");
        let b = dir.path().join("b.ktab");
        write_ktab(
            &a,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &[
                (synth_key_in_bucket_u64(k, 10, 1), 2),
                (synth_key_in_bucket_u64(k, 600, 1), 3_000_000_000),
            ],
        )
        .unwrap();
        write_ktab(
            &b,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &[
                (synth_key_in_bucket_u64(k, 10, 1), 3),
                (synth_key_in_bucket_u64(k, 600, 1), 2_000_000_000),
            ],
        )
        .unwrap();

        // 1) Pre-existing target file must NOT be clobbered on mid-stream error.
        let existing = dir.path().join("existing.ktab");
        fs::write(&existing, b"existing-sentinel-bytes").unwrap();
        let err = run_set_op(
            SetOp::Union,
            &[a.clone(), b.clone()],
            &existing,
            &SetOpConfig::default(),
        )
        .unwrap_err();
        assert!(format!("{err:#}").contains("allow-saturation"));
        assert_eq!(fs::read(&existing).unwrap(), b"existing-sentinel-bytes");
        assert_no_staging_files(dir.path());

        // 2) Nested non-existent parent dirs rolled back on mid-stream error.
        let nested_out = dir.path().join("fresh_dir/nested/fail.ktab");
        assert!(
            run_set_op(
                SetOp::Union,
                &[a.clone(), b.clone()],
                &nested_out,
                &SetOpConfig::default(),
            )
            .is_err()
        );
        assert!(!dir.path().join("fresh_dir").exists());
        assert_no_staging_files(dir.path());

        // 3) Symlink at target is refused without modifying victim; a pre-existing symlink
        //    at legacy `<out>.part` is neither followed nor removed while unique staging succeeds.
        let victim = dir.path().join("victim.txt");
        fs::write(&victim, b"untouched").unwrap();
        let link_out = dir.path().join("link_out.ktab");
        symlink(&victim, &link_out).unwrap();
        assert!(
            run_set_op(
                SetOp::Intersect,
                &[a.clone(), b.clone()],
                &link_out,
                &SetOpConfig::default(),
            )
            .is_err()
        );
        assert_eq!(fs::read(&victim).unwrap(), b"untouched");
        assert_no_staging_files(dir.path());

        let part_link_out = dir.path().join("part_link.ktab");
        let legacy_part_link = confine::suffixed(&part_link_out, ".part");
        symlink(&victim, &legacy_part_link).unwrap();
        run_set_op(
            SetOp::Intersect,
            &[a.clone(), b.clone()],
            &part_link_out,
            &SetOpConfig::default(),
        )
        .unwrap();
        assert_eq!(fs::read(&victim).unwrap(), b"untouched");
        assert!(legacy_part_link.is_symlink());
        assert_eq!(
            KtabReader::open_verified(&part_link_out).unwrap().n_kmers,
            2
        );
        for entry in fs::read_dir(dir.path()).unwrap() {
            let name = entry.unwrap().file_name().to_string_lossy().into_owned();
            if name == "part_link.ktab.part" {
                continue;
            }
            assert!(!is_staging_name(&name), "leftover staging file: {name}");
        }

        // 4) Output colliding with an input is refused without modifying the input.
        let a_before = fs::read(&a).unwrap();
        let err_same = run_set_op(
            SetOp::Intersect,
            &[a.clone(), b],
            &a,
            &SetOpConfig::default(),
        )
        .unwrap_err();
        assert!(format!("{err_same:#}").contains("same file as input"));
        assert_eq!(fs::read(&a).unwrap(), a_before);
    }

    #[test]
    fn unchecked_kset_v1_opt_in_and_structural_validation_in_ops_and_matrix_export() {
        // Synthetic .kset v1, .grk, and .ktab inputs testing default refusal, opt-in acceptance,
        // corrupt v1 rejection under opt-in, and corrupt v2 rejection even under opt-in.
        let dir = tempfile::tempdir().unwrap();
        let k = 21usize;
        let sp = KmerSpace64::new(k);
        let m1 = sp.mix(sp.canonical(&rep_kmer("ACGT", k)).unwrap());
        let m2 = sp.mix(sp.canonical(&rep_kmer("TGCA", k)).unwrap());
        let mut keys = vec![m1, m2];
        keys.sort_unstable();

        let v1_valid = dir.path().join("valid.kset");
        let dna_sp = crate::dna::KmerSpace::new(k);
        crate::kset::write(&v1_valid, "sample", &dna_sp, &keys).unwrap();
        let ktab_valid = dir.path().join("valid.ktab");
        write_ktab(
            &ktab_valid,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &[(keys[0], 4), (keys[1], 6)],
        )
        .unwrap();
        let grk_valid = dir.path().join("valid.grk");
        write_gr_kset(&grk_valid, "sample", k, InputModality::Reads, &keys[..1]).unwrap();

        // 1) Refused by default regardless of input position (1st, 2nd, or 3rd).
        for (pos, inputs) in [
            (
                "first",
                vec![v1_valid.clone(), ktab_valid.clone(), grk_valid.clone()],
            ),
            (
                "middle",
                vec![ktab_valid.clone(), v1_valid.clone(), grk_valid.clone()],
            ),
            (
                "last",
                vec![ktab_valid.clone(), grk_valid.clone(), v1_valid.clone()],
            ),
        ] {
            let op_out = dir.path().join(format!("refuse_op_{pos}.ktab"));
            let err_op =
                run_set_op(SetOp::Union, &inputs, &op_out, &SetOpConfig::default()).unwrap_err();
            let msg_op = format!("{err_op:#}");
            assert!(
                msg_op.contains("--allow-unchecked-kset") && msg_op.contains("checksum"),
                "op {pos} unexpected err: {msg_op}"
            );
            assert!(!op_out.exists());

            let mat_dir = dir.path().join(format!("refuse_mat_{pos}"));
            let err_mat =
                export_matrix(&inputs, &mat_dir, &MatrixExportConfig::default()).unwrap_err();
            let msg_mat = format!("{err_mat:#}");
            assert!(
                msg_mat.contains("--allow-unchecked-kset") && msg_mat.contains("checksum"),
                "matrix-export {pos} unexpected err: {msg_mat}"
            );
            assert!(!mat_dir.exists());
        }

        // 2) Corrupt .kset v1 files MUST be rejected even WITH allow_unchecked_kset: true.
        let nc_mixed = sp.mix(sp.mask()); // T...T is non-canonical
        let nc_b = nc_mixed.bucket_of(k, BUCKET_BITS);
        let nc_gap = nc_mixed - u64::bucket_floor(nc_b, k, BUCKET_BITS);
        let bad_nc = dir.path().join("bad_nc.kset");
        write_raw_kset_v1(&bad_nc, k, "sample", &[(nc_b, vec![nc_gap])]);

        let bucket_span = 1u64 << (2 * k as u32 - BUCKET_BITS);
        let bad_oob = dir.path().join("bad_oob.kset");
        write_raw_kset_v1(&bad_oob, k, "sample", &[(BUCKETS - 1, vec![bucket_span])]);

        let bad_bucket = dir.path().join("bad_bucket.kset");
        write_raw_kset_v1(&bad_bucket, k, "sample", &[(0, vec![bucket_span])]);

        let c0_mixed = sp.mix(0);
        let c0_b = c0_mixed.bucket_of(k, BUCKET_BITS);
        let c0_gap = c0_mixed - u64::bucket_floor(c0_b, k, BUCKET_BITS);
        let bad_dup = dir.path().join("bad_dup.kset");
        write_raw_kset_v1(&bad_dup, k, "sample", &[(c0_b, vec![c0_gap, 0])]);

        for (label, bad_v1, expect_sub) in [
            ("non_canonical", &bad_nc, Some("non-canonical")),
            ("oob_ge_4k", &bad_oob, None),
            ("wrong_bucket", &bad_bucket, None),
            ("dup_unsorted", &bad_dup, None),
        ] {
            let op_out = dir.path().join(format!("bad_v1_op_{label}.ktab"));
            let err_op = run_set_op(
                SetOp::Union,
                &[ktab_valid.clone(), bad_v1.clone()],
                &op_out,
                &SetOpConfig {
                    allow_unchecked_kset: true,
                    ..Default::default()
                },
            )
            .unwrap_err();
            if let Some(sub) = expect_sub {
                assert!(
                    format!("{err_op:#}").contains(sub),
                    "op {label} unexpected err: {err_op:#}"
                );
            }
            assert!(!op_out.exists());
            assert_no_staging_files(dir.path());

            let mat_dir = dir.path().join(format!("bad_v1_mat_{label}"));
            let err_mat = export_matrix(
                &[ktab_valid.clone(), bad_v1.clone()],
                &mat_dir,
                &MatrixExportConfig {
                    allow_unchecked_kset: true,
                    ..Default::default()
                },
            )
            .unwrap_err();
            if let Some(sub) = expect_sub {
                assert!(
                    format!("{err_mat:#}").contains(sub),
                    "matrix-export {label} unexpected err: {err_mat:#}"
                );
            }
            for fname in [
                "missing_mask.tsv",
                "missing_mask.tsv.part",
                "features.tsv",
                "features.tsv.part",
                "matrix.tsv",
                "matrix.tsv.part",
                "manifest.json",
            ] {
                assert!(!mat_dir.join(fname).exists());
            }
        }

        // 3) Corrupted v2 .grk and .ktab are STILL rejected even WITH allow_unchecked_kset: true.
        let corrupt_grk = dir.path().join("corrupt.grk");
        let mut grk_bytes = fs::read(&grk_valid).unwrap();
        *grk_bytes.last_mut().unwrap() ^= 0x01;
        fs::write(&corrupt_grk, &grk_bytes).unwrap();

        let corrupt_ktab = dir.path().join("corrupt.ktab");
        let mut ktab_bytes = fs::read(&ktab_valid).unwrap();
        *ktab_bytes.last_mut().unwrap() ^= 0x01;
        fs::write(&corrupt_ktab, &ktab_bytes).unwrap();

        for (label, bad_v2) in [("grk", &corrupt_grk), ("ktab", &corrupt_ktab)] {
            let op_out = dir.path().join(format!("corrupt_v2_op_{label}.ktab"));
            let err_op = run_set_op(
                SetOp::Union,
                &[ktab_valid.clone(), bad_v2.clone()],
                &op_out,
                &SetOpConfig {
                    allow_unchecked_kset: true,
                    ..Default::default()
                },
            )
            .unwrap_err();
            assert!(
                format!("{err_op:#}").contains("SHA-256"),
                "op corrupt {label} unexpected err: {err_op:#}"
            );
            assert!(!op_out.exists());

            let mat_dir = dir.path().join(format!("corrupt_v2_mat_{label}"));
            let err_mat = export_matrix(
                &[ktab_valid.clone(), bad_v2.clone()],
                &mat_dir,
                &MatrixExportConfig {
                    allow_unchecked_kset: true,
                    ..Default::default()
                },
            )
            .unwrap_err();
            assert!(
                format!("{err_mat:#}").contains("SHA-256"),
                "matrix-export corrupt {label} unexpected err: {err_mat:#}"
            );
            assert!(!mat_dir.exists());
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

    #[test]
    fn create_unique_rw_part_records_live_pid_low_seq_and_unix_nanos() {
        // Synthetic test killing N11 (pid fixed at 0), N12 (nanos fixed at 0),
        // and N13 (PART_SEQ starting at u64::MAX). Runs in a fresh self-exec
        // child so PART_SEQ is untouched even under parallel cargo test runs.
        const CHILD_ENV: &str = "GRM_TEST_UNIQUE_PART_CHILD";
        const TEST_NAME: &str =
            "kcount::ops::tests::create_unique_rw_part_records_live_pid_low_seq_and_unix_nanos";

        if std::env::var_os(CHILD_ENV).is_none() {
            let exe = std::env::current_exe().unwrap();
            let out = std::process::Command::new(&exe)
                .args(["--exact", TEST_NAME, "--nocapture", "--test-threads=1"])
                .env(CHILD_ENV, "1")
                .output()
                .unwrap();
            let stdout = String::from_utf8_lossy(&out.stdout);
            assert!(
                out.status.success() && stdout.contains("1 passed"),
                "child failed:\nstdout:\n{stdout}\nstderr:\n{}",
                String::from_utf8_lossy(&out.stderr)
            );
            return;
        }

        let dir = tempfile::tempdir().unwrap();
        let target = dir.path().join("sample.ktab");
        let prefix = format!("{}.part.", target.to_str().unwrap());
        let expected_pid = std::process::id();
        assert!(expected_pid > 0, "process id must be non-zero");
        let expected_pid_str = expected_pid.to_string();

        let parse_part = |part: &Path| -> (u64, u128) {
            let part_str = part.to_str().unwrap();
            let suffix = part_str
                .strip_prefix(&prefix)
                .unwrap_or_else(|| panic!("staging path {part_str:?} missing prefix {prefix:?}"));
            let fields: Vec<&str> = suffix.split('.').collect();
            assert_eq!(
                fields.len(),
                3,
                "expected <pid>.<seq>.<nanos> suffix, got {suffix:?}"
            );
            assert_eq!(
                fields[0], expected_pid_str,
                "staging pid mismatch (got {:?}, expected {expected_pid_str:?})",
                fields[0]
            );
            let seq: u64 = fields[1]
                .parse()
                .unwrap_or_else(|e| panic!("invalid seq {:?}: {e}", fields[1]));
            assert!(
                seq < 1_000_000_000,
                "staging seq {seq} must start near 0, far below u64::MAX"
            );
            assert_eq!(
                fields[2].len(),
                19,
                "unix nanosecond timestamp must be 19 digits, got {:?}",
                fields[2]
            );
            assert!(
                fields[2].bytes().all(|b| b.is_ascii_digit()),
                "unix nanosecond timestamp must contain only ASCII digits: {:?}",
                fields[2]
            );
            let nanos: u128 = fields[2]
                .parse()
                .unwrap_or_else(|e| panic!("invalid nanos {:?}: {e}", fields[2]));
            assert!(
                nanos >= 1_000_000_000_000_000_000,
                "unix nanosecond timestamp {nanos} below 19-digit floor"
            );
            (seq, nanos)
        };

        let (part1, file1) = create_unique_rw_part(&target).unwrap();
        assert_eq!(file1.metadata().unwrap().mode() & 0o777, 0o600);
        let (seq1, nanos1) = parse_part(&part1);

        let (part2, file2) = create_unique_rw_part(&target).unwrap();
        assert_eq!(file2.metadata().unwrap().mode() & 0o777, 0o600);
        let (seq2, nanos2) = parse_part(&part2);

        assert_eq!(seq1, 0, "fresh process PART_SEQ must start at 0");
        assert_eq!(seq2, 1, "second staging call must increment PART_SEQ to 1");
        assert!(seq2 > seq1);
        assert!(nanos2 >= nanos1);
        assert_ne!(part1, part2);

        drop(file1);
        drop(file2);
        fs::remove_file(&part1).unwrap();
        fs::remove_file(&part2).unwrap();
        assert_no_staging_files(dir.path());
    }

    #[test]
    fn counted_set_op_succeeds_from_read_only_cwd() {
        // Synthetic counted .ktab union run from a chmod 0o555 working directory
        // via race-free self-exec subprocess, triggering the lazy count spill so
        // spilling into "." instead of the output parent fails (kills F22).
        use std::os::unix::fs::PermissionsExt;

        const CHILD_ENV: &str = "GRM_TEST_F22_CHILD";
        const ENV_A: &str = "GRM_TEST_F22_A";
        const ENV_B: &str = "GRM_TEST_F22_B";
        const ENV_OUT: &str = "GRM_TEST_F22_OUT";
        const TEST_NAME: &str = "kcount::ops::tests::counted_set_op_succeeds_from_read_only_cwd";

        if std::env::var_os(CHILD_ENV).is_some() {
            let a = PathBuf::from(std::env::var_os(ENV_A).expect("missing input A env"));
            let b = PathBuf::from(std::env::var_os(ENV_B).expect("missing input B env"));
            let out = PathBuf::from(std::env::var_os(ENV_OUT).expect("missing out env"));

            let probe_err = OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(".cwd_probe_f22.tmp")
                .expect_err("child working directory must be read-only");
            assert_eq!(probe_err.kind(), std::io::ErrorKind::PermissionDenied);

            let summary = run_set_op(SetOp::Union, &[a, b], &out, &SetOpConfig::default()).unwrap();
            assert!(!summary.presence_only);
            assert_eq!(summary.n_kmers_out, 3);
            assert_eq!(summary.max_count_out, 300);
            return;
        }

        struct RestoreDirModeGuard(PathBuf);
        impl Drop for RestoreDirModeGuard {
            fn drop(&mut self) {
                let _ = fs::set_permissions(&self.0, fs::Permissions::from_mode(0o755));
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let in_dir = dir.path().join("inputs");
        let out_dir = dir.path().join("outputs");
        let ro_cwd = dir.path().join("ro_cwd");
        fs::create_dir_all(&in_dir).unwrap();
        fs::create_dir_all(&out_dir).unwrap();
        fs::create_dir_all(&ro_cwd).unwrap();

        let k = 21usize;
        let k_b1 = synth_key_in_bucket_u64(k, 1, 7);
        let k_b200 = synth_key_in_bucket_u64(k, 200, 19);
        let k_b512 = synth_key_in_bucket_u64(k, 512, 31);
        let a_path = in_dir.join("a.ktab");
        let b_path = in_dir.join("b.ktab");
        write_ktab(
            &a_path,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Reads,
            1,
            0,
            &[(k_b1, 1), (k_b200, 4), (k_b512, 100)],
        )
        .unwrap();
        write_ktab(
            &b_path,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Reads,
            1,
            0,
            &[(k_b200, 6), (k_b512, 200)],
        )
        .unwrap();

        let out_path = out_dir.join("union.ktab");
        fs::set_permissions(&ro_cwd, fs::Permissions::from_mode(0o555)).unwrap();
        let _ro_guard = RestoreDirModeGuard(ro_cwd.clone());

        let probe_err = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(ro_cwd.join("probe.tmp"))
            .expect_err("chmod 0o555 directory must refuse file creation");
        assert_eq!(probe_err.kind(), std::io::ErrorKind::PermissionDenied);

        let exe = std::env::current_exe().unwrap();
        let out = std::process::Command::new(&exe)
            .current_dir(&ro_cwd)
            .args(["--exact", TEST_NAME, "--nocapture", "--test-threads=1"])
            .env(CHILD_ENV, "1")
            .env(ENV_A, &a_path)
            .env(ENV_B, &b_path)
            .env(ENV_OUT, &out_path)
            .output()
            .unwrap();
        let stdout = String::from_utf8_lossy(&out.stdout);
        assert!(
            out.status.success() && stdout.contains("1 passed"),
            "read-only cwd child failed:\nstdout:\n{stdout}\nstderr:\n{}",
            String::from_utf8_lossy(&out.stderr)
        );

        let reader = KtabReader::open_verified(&out_path).unwrap();
        assert!(!reader.presence_only);
        assert_eq!(reader.n_kmers, 3);
        assert_eq!(reader.max_count_observed, 300);
        assert_eq!(
            reader.read_all::<u64>().unwrap(),
            vec![(k_b1, 1), (k_b200, 10), (k_b512, 300)]
        );
        assert!(
            fs::read_dir(&ro_cwd).unwrap().next().is_none(),
            "read-only working directory must remain completely empty"
        );
        assert_no_staging_files(&out_dir);
    }

    #[test]
    fn overlong_output_name_under_new_dirs_leaves_no_dir_behind() {
        // Synthetic inputs giving a 240-byte output filename under 2 new parent
        // directories for both .ktab and .grk so staging name creation fails
        // with ENAMETOOLONG after mkdir and must remove both new dirs (kills G4 and K4).
        let dir = tempfile::tempdir().unwrap();
        let in_dir = dir.path().join("inputs");
        fs::create_dir_all(&in_dir).unwrap();

        let k = 21usize;
        let k1 = synth_key_in_bucket_u64(k, 5, 11);
        let a_path = in_dir.join("a.ktab");
        let b_path = in_dir.join("b.ktab");
        write_ktab(
            &a_path,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Reads,
            1,
            0,
            &[(k1, 2)],
        )
        .unwrap();
        write_ktab(
            &b_path,
            DEFAULT_SAMPLE_NAME,
            k,
            InputModality::Reads,
            1,
            0,
            &[(k1, 3)],
        )
        .unwrap();

        for (presence_only_out, ext, top_dir_name, child_dir_name) in [
            (false, "ktab", "new_ktab_parent", "new_ktab_child"),
            (true, "grk", "new_grk_parent", "new_grk_child"),
        ] {
            let stem_len = 240 - 1 - ext.len();
            let long_filename = format!("{}.{ext}", "k".repeat(stem_len));
            assert_eq!(long_filename.len(), 240);

            let top_dir = dir.path().join(top_dir_name);
            let out_path = top_dir.join(child_dir_name).join(&long_filename);
            assert!(!top_dir.exists());

            let err = run_set_op(
                SetOp::Union,
                &[a_path.clone(), b_path.clone()],
                &out_path,
                &SetOpConfig {
                    presence_only_out,
                    ..Default::default()
                },
            )
            .unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains(".part."),
                "{ext}: expected staging creation error after mkdir, got: {msg}"
            );
            assert!(
                !top_dir.exists(),
                "{ext}: newly created parent directory {} was left behind",
                top_dir.display()
            );
        }
    }
}
