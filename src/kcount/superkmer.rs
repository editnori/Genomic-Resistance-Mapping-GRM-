//! Memory-budgeted spilling parallel minimizer-bucketed super-k-mer streaming counter.
//!
//! Architecture:
//! 1. **Stage 1 (Parallel ingest and minimizer partitioning):** Reads plain or
//!    `.gz` (including multi-member gzip) FASTA/FASTQ inputs in record-aligned
//!    chunks sized to `--max-memory-mb` (splitting both wrapped and unwrapped
//!    single-line FASTA contigs with `k - 1` base overlap), extracts canonical
//!    minimizer super-k-mers with amortized reusable worker buffers, collects
//!    exact read/contig QC via length-frequency histograms, and spills packed
//!    2-bit super-k-mer partition chunks into a single open-and-unlinked
//!    anonymous spill file whenever buffered bytes reach the ingest budget.
//! 2. **Stage 2 (Worker-capped partition counting):** Processes minimizer
//!    partitions with concurrency and per-worker key expansion capped to
//!    `--max-memory-mb` on Rayon's pool (or on the calling thread for
//!    `--max-memory-mb <= 96`), sub-chunking and k-way merging any skewed
//!    partition through a single packed anonymous sub-run file with checked
//!    `u64` counts, enforcing the `u32::MAX` (`2^32 - 1`) count cap unless
//!    `--allow-saturation` is set, accumulating exact abundance histograms, and
//!    routing retained `(mixed_key, count)` entries into a single packed
//!    anonymous shard file indexed across 256 super-buckets (each covering 4 of
//!    the 1,024 output buckets).
//! 3. **Stage 3 (Streaming single-super-bucket table finalization):** Loads one
//!    super-bucket at a time, sorts its 4 output buckets, computes FNV-1a64,
//!    key/count SHA-256 digests, and bottom-`s` MinHash sketch, and streams
//!    Golomb-Rice encoded payloads directly to verified `.ktab` (`GRMKTB1\0`)
//!    and/or `.grk` (`GRMKGR1\0`) files via atomic `<path>.part` renames.
//! 4. **Optional indexed parallel profile pass (`--profile-out`):** Loads a
//!    compact sorted-key lookup index with an 18-bit sub-bucket directory (or
//!    10-bit when `k < 9`) and streams per-sequence RLE (runs capped at
//!    `MAX_PROFILE_RUN = 256`) + zigzag-delta `.prof.bin` (`GRMPRF1\0`) records
//!    encoded in chunk order with modality and `saturated_counts` headers.

use crate::confine;
use crate::dna::CODE;
use crate::fasta;
use crate::fnv::Fnv;
use crate::kcount::format::{
    DEFAULT_SAMPLE_NAME, GrKsetReader, InputModality, KtabReader, MAGIC_GRKSET, MAGIC_KTAB,
    MAGIC_PROF1, MAX_COUNT, MAX_PROFILE_RUN, TableFormat, check_output_extension,
    encode_bucket_counts, encode_bucket_keys, hex_bytes, put_uleb,
};
use crate::kcount::key::{KmerKey, KmerSpace64, KmerSpace128, MAX_K, MAX_K_U64, MIN_K};
use crate::kcount::write_json_atomic;
use crate::kset::{BUCKET_BITS, BUCKETS};
use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use ring::digest::{Context as Sha256Context, SHA256};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet, VecDeque};
use std::ffi::OsString;
use std::fs::{self, DirBuilder, File, OpenOptions};
use std::io::{BufRead, BufWriter, Seek, SeekFrom, Write};
use std::os::unix::ffi::OsStrExt;
use std::os::unix::fs::{DirBuilderExt, FileExt, MetadataExt, OpenOptionsExt};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

static SPILL_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Maximum bases per packed 2-bit super-k-mer (fits in a single `u8` length).
const MAX_SUPERKMER_LEN: usize = 255;

/// Number of super-bucket shards used in Stage 2 -> Stage 3 streaming.
/// Each super-bucket holds `BUCKETS / SUPER_BUCKETS = 4` consecutive output
/// buckets, bounding Stage 3 working memory to 1/256 of retained k-mers.
const SUPER_BUCKETS: usize = 256;
const BUCKETS_PER_SUPER: usize = BUCKETS / SUPER_BUCKETS;

const GRK_HEADER_LEN: usize = 72;
const GRK_DIGEST_START: usize = 40;
const GRK_DIGEST_END: usize = 72;

const KTAB_HEADER_LEN: usize = 80;
const KTAB_DIGEST_START: usize = 48;
const KTAB_DIGEST_END: usize = 80;

const PROF_HEADER_LEN: usize = 72;
const PROF_DIGEST_START: usize = 40;
const PROF_DIGEST_END: usize = 72;

const FLAG_PRESENCE_ONLY: u8 = 0x01;
const FLAG_SATURATED_COUNTS: u8 = 0x02;
const FLAG_PROF_SATURATED_COUNTS: u8 = 0x01;

/// Public-domain SplitMix64 finalizer multipliers (Steele, Lea, and Flood,
/// OOPSLA 2014, public domain) used for strand-invariant minimizer ordering.
const SPLITMIX64_MUL_1: u64 = 0xbf58_476d_1ce4_e5b9;
const SPLITMIX64_MUL_2: u64 = 0x94d0_49bb_1331_11eb;

/// Internal sorting dispatch for `u64` (LSD radix sort via `crate::kset`) and
/// `u128` (in-place unstable sort, matching #218's removal of slow `u128` radix
/// sort).
trait SortableKmerKey: KmerKey {
    const SORT_BYTES_PER_KEY: usize;

    fn sort_keys(values: &mut Vec<Self>, scratch: &mut Vec<Self>);
}

impl SortableKmerKey for u64 {
    const SORT_BYTES_PER_KEY: usize = 2 * std::mem::size_of::<u64>();

    fn sort_keys(values: &mut Vec<Self>, scratch: &mut Vec<Self>) {
        crate::kset::radix_sort(values, scratch);
    }
}

impl SortableKmerKey for u128 {
    const SORT_BYTES_PER_KEY: usize = std::mem::size_of::<u128>();

    fn sort_keys(values: &mut Vec<Self>, _scratch: &mut Vec<Self>) {
        values.sort_unstable();
    }
}

/// User-selected input modality policy for `grm kcount count`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum InputTypeChoice {
    /// Detect modality from input records (FASTQ -> `reads`, FASTA -> `assembly`).
    #[default]
    Auto,
    /// Expect FASTQ read inputs; error if FASTA records are encountered.
    Reads,
    /// Expect FASTA assembly inputs; error if FASTQ records are encountered.
    Assembly,
}

/// Configuration for [`count_inputs`].
#[derive(Clone, Debug)]
pub struct CountConfig {
    pub k: usize,
    pub sample_name: String,
    pub input_type: InputTypeChoice,
    pub min_count: u32,
    pub max_count: Option<u32>,
    pub allow_saturation: bool,
    pub min_qual: u8,
    pub sketch_size: usize,
    pub max_memory_mb: usize,
    pub partitions: usize,
    pub minimizer_len: Option<usize>,
    pub presence_only_out: bool,
    pub keep_record_ids: bool,
    pub out_path: PathBuf,
    pub gr_kset_out: Option<PathBuf>,
    pub hist_out: Option<PathBuf>,
    pub meta_out: Option<PathBuf>,
    pub profile_out: Option<PathBuf>,
    pub tmp_dir: Option<PathBuf>,
}

impl Default for CountConfig {
    fn default() -> Self {
        Self {
            k: 31,
            sample_name: DEFAULT_SAMPLE_NAME.to_string(),
            input_type: InputTypeChoice::Auto,
            min_count: 1,
            max_count: None,
            allow_saturation: false,
            min_qual: 0,
            sketch_size: 1000,
            max_memory_mb: 512,
            partitions: 256,
            minimizer_len: None,
            presence_only_out: false,
            keep_record_ids: false,
            out_path: PathBuf::from("out.ktab"),
            gr_kset_out: None,
            hist_out: None,
            meta_out: None,
            profile_out: None,
            tmp_dir: None,
        }
    }
}

/// Exact read/contig-level QC metrics collected in the single ingest pass.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct ReadQcMetrics {
    pub total_reads: u64,
    pub total_bases: u64,
    pub valid_bases: u64,
    pub masked_bases: u64,
    pub gc_fraction: f64,
    pub usable_read_len_median: f64,
    pub usable_read_len_mean: f64,
    pub usable_read_len_p10: f64,
    pub usable_read_len_p90: f64,
    pub n50: u64,
    pub is_fastq: bool,
    pub min_qual_applied: u8,
    pub singleton_fraction: f64,
}

/// Exact k-mer abundance histogram computed from all observed k-mers prior to
/// `--min-count`/`--max-count` filtering, plus retained count totals.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct AbundanceHistogram {
    pub k: usize,
    /// Total distinct canonical k-mers observed (F0, before filtering).
    pub distinct_total: u64,
    /// Distinct canonical k-mers retained after `min_count`/`max_count` filter.
    pub distinct_retained: u64,
    /// Total canonical k-mer occurrences observed across all inputs.
    pub total_occurrences: u64,
    /// Exact singleton count (f1).
    pub f1: u64,
    /// Exact count of k-mers occurring >= 2 times (f2+).
    pub f2_plus: u64,
    /// Maximum k-mer count observed across the entire input (capped at `2^32 - 1`).
    pub max_count: u32,
    /// Number of observed distinct k-mers whose true occurrence count exceeded
    /// `2^32 - 1` and was clamped to `u32::MAX` (requires `--allow-saturation`).
    pub saturated_total: u64,
    /// Peak coverage estimate (mode abundance for counts >= 2, smallest count
    /// breaks ties, or 1 if only singletons, or 0 if empty).
    pub peak_coverage: u32,
    /// Exact sorted `(abundance, n_distinct_kmers)` histogram bins.
    pub bins: Vec<(u32, u64)>,
}

/// Full deterministic summary returned by [`count_inputs`].
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct CountSummary {
    pub sample: String,
    pub k: usize,
    pub key_width_bits: u32,
    pub modality: InputModality,
    pub min_count: u32,
    pub max_count: Option<u32>,
    pub distinct_retained: u64,
    pub max_count_retained: u32,
    /// Number of retained k-mers clamped at `u32::MAX` (`2^32 - 1`), matching
    /// the `.ktab` header field.
    pub saturated_counts: u64,
    pub presence_only: bool,
    pub spilled_to_disk: bool,
    pub partitions: usize,
    pub minimizer_len: usize,
    /// FNV-1a64 over sorted retained mixed keys (matches `kset::digest` when `k <= 32`).
    pub fnv64: String,
    /// SHA-256 over sorted retained mixed keys (little-endian `u64` or `u128`).
    pub keys_sha256: String,
    /// SHA-256 over sorted retained `(key_le, count_le)` pairs.
    pub counts_sha256: String,
    /// Bottom-`s` MinHash sketch of retained mixed keys as lowercase hex strings.
    pub sketch_hex: Vec<String>,
    pub histogram: AbundanceHistogram,
    pub qc: ReadQcMetrics,
}

// ---------------------------------------------------------------------------
// Anonymous open-and-unlinked spill files & pure-safe stale-PID cleanup
// ---------------------------------------------------------------------------

/// Checks whether a PID is definitely dead under `proc_root`, requiring
/// `<proc_root>/self` to be a directory (procfs mounted) and treating a PID as
/// dead only on `ErrorKind::NotFound` (failing closed on `EACCES`/`EMFILE`/etc.).
#[cfg(target_os = "linux")]
fn is_pid_dead_in_proc(proc_root: &Path, pid: u32) -> bool {
    proc_root.join("self").is_dir()
        && matches!(
            fs::metadata(proc_root.join(pid.to_string())),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound
        )
}

/// Checks whether a PID is definitely dead using `/proc/{pid}` on Linux
/// (pure safe Rust). Fails closed when procfs is unmounted or unreadable and
/// on non-Linux systems so live processes' spill folders are never touched.
fn is_pid_dead(pid: u32) -> bool {
    #[cfg(target_os = "linux")]
    {
        is_pid_dead_in_proc(Path::new("/proc"), pid)
    }
    #[cfg(not(target_os = "linux"))]
    {
        let _ = pid;
        false
    }
}

/// Parses a `grm-kcount-<pid>-<nonce>` directory name, returning `Some(pid)`
/// only when both `<pid>` and `<nonce>` are strictly decimal digits and
/// `pid > 0`.
fn parse_spill_dir_pid(name: &str) -> Option<u32> {
    let rest = name.strip_prefix("grm-kcount-")?;
    let (pid_str, nonce_str) = rest.split_once('-')?;
    if pid_str.is_empty()
        || nonce_str.is_empty()
        || !pid_str.bytes().all(|b| b.is_ascii_digit())
        || !nonce_str.bytes().all(|b| b.is_ascii_digit())
    {
        return None;
    }
    let pid: u32 = pid_str.parse().ok()?;
    (pid > 0).then_some(pid)
}

/// Removes stale `grm-kcount-<old_pid>-<nonce>` spill folders in `parent`
/// owned by `my_uid` whose `<old_pid>` is no longer alive, leaving any live
/// process's or other user's spill folders untouched.
#[cfg(all(test, target_os = "linux"))]
fn cleanup_stale_spill_dirs_for_uid(parent: &Path, my_uid: u32) -> usize {
    cleanup_stale_spill_dirs_in_proc(parent, my_uid, Path::new("/proc"), &HashSet::new())
}

/// Removes stale `grm-kcount-<old_pid>-<nonce>` spill folders in `parent`
/// owned by the current user whose `<old_pid>` is no longer alive.
#[cfg(test)]
pub(crate) fn cleanup_stale_spill_dirs(parent: &Path) -> usize {
    #[cfg(not(target_os = "linux"))]
    {
        let _ = parent;
        0
    }
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::MetadataExt;
        let Ok(self_meta) = fs::metadata("/proc/self") else {
            return 0;
        };
        cleanup_stale_spill_dirs_for_uid(parent, self_meta.uid())
    }
}

/// Allocates a private (`0o700`) temporary spill directory
/// `grm-kcount-<pid>-<nonce>` under `parent`.
fn create_spill_dir(parent: &Path) -> Result<PathBuf> {
    fs::create_dir_all(parent)
        .with_context(|| format!("create spill parent {}", parent.display()))?;
    let pid = std::process::id();
    let mut dir_builder = DirBuilder::new();
    dir_builder.mode(0o700);
    for _ in 0..4096 {
        let n = SPILL_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir_path = parent.join(format!("grm-kcount-{pid}-{n}"));
        match dir_builder.create(&dir_path) {
            Ok(()) => return Ok(dir_path),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                return Err(e).with_context(|| format!("create spill dir {}", dir_path.display()));
            }
        }
    }
    bail!("could not allocate unique spill directory")
}

/// RAII cleanup guard for the transient `grm-kcount-<pid>-<nonce>` directory
/// and file path used while creating an open-and-unlinked anonymous spill
/// descriptor. Always unlinks the regular spill file (when present) and
/// removes the empty directory via non-recursive `remove_dir` on drop,
/// covering normal return, open errors, and panic unwinds without
/// `remove_dir_all`.
struct SpillDirGuard {
    dir_path: PathBuf,
    file_path: Option<PathBuf>,
}

impl SpillDirGuard {
    fn new(dir_path: PathBuf, file_path: PathBuf) -> Self {
        Self {
            dir_path,
            file_path: Some(file_path),
        }
    }
}

impl Drop for SpillDirGuard {
    fn drop(&mut self) {
        if let Some(ref fp) = self.file_path
            && let Ok(meta) = fs::symlink_metadata(fp)
            && meta.file_type().is_file()
        {
            let _ = fs::remove_file(fp);
        }
        if let Ok(meta) = fs::symlink_metadata(&self.dir_path)
            && meta.file_type().is_dir()
            && !meta.file_type().is_symlink()
        {
            let _ = fs::remove_dir(&self.dir_path);
        }
    }
}

/// Allocates a private (`0o700` dir / `0o600` file) temporary spill file
/// inside `grm-kcount-<pid>-<nonce>`, then immediately unlinks the file and
/// removes the empty directory while holding the open `File` descriptor.
///
/// The OS kernel reclaims the unlinked inode and disk blocks automatically when
/// the `File` drops or on any abrupt termination (`SIGINT`, `SIGTERM`,
/// `SIGKILL`), leaving zero visible spill files or directories on disk without
/// installing custom signal handlers.
fn create_anonymous_spill_file(base: Option<&Path>, label: &str) -> Result<File> {
    let parent = base.map(PathBuf::from).unwrap_or_else(std::env::temp_dir);
    let dir_path = create_spill_dir(&parent)?;
    let file_path = dir_path.join(format!("{label}.tmp"));
    let _guard = SpillDirGuard::new(dir_path, file_path.clone());
    OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .mode(0o600)
        .custom_flags(libc::O_NOFOLLOW)
        .open(&file_path)
        .with_context(|| format!("create spill file {}", file_path.display()))
}

// ---------------------------------------------------------------------------
// Output path collision validation & memory-scaled worker concurrency
// ---------------------------------------------------------------------------

/// Refuses 2 output flags that name one file, or an output that names another
/// output's `.part` file, before Stage 1 begins. Each output is keyed by the
/// device and inode of its parent directory plus its file name. The parent
/// directories are made first, in writer order, so the key reads the directory
/// the kernel will open, through links, `.`, `..`, mounts and working
/// directories too deep to name. Once every parent exists, a link, directory or
/// other non-regular file at an output path or at its `.part` path is refused,
/// so a directory made for one output cannot stop another output's writer
/// after the table is written. A path whose text ends in `/` or `/.`, or whose
/// last part is `.` or `..`, is refused. A regular file at an output path or
/// `.part` path that is an input, by device and inode, is refused too, so no
/// writer replaces or removes an input. No output is written before this check
/// ends, and a run that stops after it, refused or not, can leave behind the
/// empty directories it made.
fn check_duplicate_outputs(inputs: &[PathBuf], cfg: &CountConfig) -> Result<()> {
    let mut outputs: Vec<(&'static str, &Path)> = vec![("--out", cfg.out_path.as_path())];
    if let Some(p) = cfg.gr_kset_out.as_deref() {
        outputs.push(("--gr-kset-out", p));
    }
    if let Some(p) = cfg.profile_out.as_deref() {
        outputs.push(("--profile-out", p));
    }
    if let Some(p) = cfg.hist_out.as_deref() {
        outputs.push(("--hist-out", p));
    }
    if let Some(p) = cfg.meta_out.as_deref() {
        outputs.push(("--meta-out", p));
    }

    type OutputKey = (u64, u64, OsString);
    let mut seen_targets: HashMap<OutputKey, &'static str> = HashMap::new();
    let mut seen_parts: HashMap<OutputKey, &'static str> = HashMap::new();
    let mut keyed: Vec<(&'static str, &Path, OutputKey)> = Vec::with_capacity(outputs.len());

    for &(flag, raw) in &outputs {
        let text = raw.as_os_str().as_bytes();
        if text.ends_with(b"/") || text.ends_with(b"/.") {
            bail!(
                "output path for {flag} ends in `/` or `/.`, so it names a directory: {}",
                raw.display()
            );
        }
        let name = raw
            .file_name()
            .with_context(|| format!("output path for {flag} has no file name: {}", raw.display()))?
            .to_os_string();
        let parent = match raw.parent() {
            Some(p) if !p.as_os_str().is_empty() => p,
            _ => Path::new("."),
        };
        fs::create_dir_all(parent)
            .with_context(|| format!("output path for {flag}: create {}", parent.display()))?;
        confine::regular_or_absent(raw).with_context(|| format!("output path for {flag}"))?;
        let dir = fs::metadata(parent).with_context(|| format!("inspect {}", parent.display()))?;
        let mut part_name = name.clone();
        part_name.push(".part");
        let key: OutputKey = (dir.dev(), dir.ino(), name);
        if let Some(prev_flag) = seen_targets.insert(key.clone(), flag) {
            bail!(
                "duplicate output path for {prev_flag} and {flag}: {}",
                raw.display()
            );
        }
        seen_parts.insert((dir.dev(), dir.ino(), part_name), flag);
        keyed.push((flag, raw, key));
    }

    for (flag, raw, key) in &keyed {
        if let Some(part_owner) = seen_parts.get(key)
            && part_owner != flag
        {
            bail!(
                "output path for {flag} ({}) collides with temporary .part file for {part_owner}",
                raw.display()
            );
        }
    }

    // Every parent now exists, so a directory made for a later output may sit
    // at an earlier output's path or `.part` path. Refuse it before Stage 1,
    // and refuse a regular file there that is an input: its writer would
    // replace the input, or remove it as a stale `.part` file.
    let input_ids: Vec<(u64, u64, &Path)> = inputs
        .iter()
        .filter_map(|p| {
            fs::metadata(p)
                .ok()
                .map(|m| (m.dev(), m.ino(), p.as_path()))
        })
        .collect();
    for &(flag, raw) in &outputs {
        let part = confine::suffixed(raw, ".part");
        for (what, path) in [
            ("output path", raw),
            ("temporary .part path", part.as_path()),
        ] {
            if !confine::regular_or_absent(path).with_context(|| format!("{what} for {flag}"))? {
                continue;
            }
            let m = fs::metadata(path).with_context(|| format!("inspect {}", path.display()))?;
            if let Some(&(_, _, input)) = input_ids
                .iter()
                .find(|&&(dev, ino, _)| (dev, ino) == (m.dev(), m.ino()))
            {
                bail!(
                    "{what} for {flag} is the same file as input {}: {}",
                    input.display(),
                    path.display()
                );
            }
        }
    }
    Ok(())
}

/// Scales worker concurrency to `--max-memory-mb` so low memory budgets stay
/// strictly below their target RSS even on high-core machines.
///
/// For `max_memory_mb <= 96`, returns `1` immediately without touching Rayon's
/// global thread pool so no background worker threads or per-thread allocator
/// arenas are spawned.
#[inline]
fn effective_workers(max_memory_mb: usize) -> usize {
    let mem_cap = if max_memory_mb <= 96 {
        return 1;
    } else if max_memory_mb <= 192 {
        2
    } else if max_memory_mb <= 384 {
        4
    } else {
        usize::MAX
    };
    rayon::current_num_threads().max(1).min(mem_cap)
}

// ---------------------------------------------------------------------------
// Exact length-frequency histogram for median, quantiles, and N50
// ---------------------------------------------------------------------------

const INLINE_LEN_BUCKETS: usize = 4096;

/// Exact read/contig length frequency histogram using O(distinct lengths) RAM,
/// avoiding storing a `u64` per read on multi-million-read FASTQ inputs.
#[derive(Clone, Debug)]
struct LenHistogram {
    small: Vec<u64>,
    large: BTreeMap<u64, u64>,
    total_count: u64,
}

impl LenHistogram {
    fn new() -> Self {
        Self {
            small: vec![0u64; INLINE_LEN_BUCKETS],
            large: BTreeMap::new(),
            total_count: 0,
        }
    }

    #[inline]
    fn add(&mut self, len: u64) {
        self.total_count += 1;
        if len < INLINE_LEN_BUCKETS as u64 {
            self.small[len as usize] += 1;
        } else {
            *self.large.entry(len).or_insert(0) += 1;
        }
    }

    fn merge_from(&mut self, other: &Self) {
        self.total_count += other.total_count;
        for (i, &c) in other.small.iter().enumerate() {
            if c > 0 {
                self.small[i] += c;
            }
        }
        for (&len, &c) in &other.large {
            *self.large.entry(len).or_insert(0) += c;
        }
    }

    /// Returns the exact 0-based sorted order statistic at `target_idx`.
    fn nth(&self, target_idx: u64) -> u64 {
        debug_assert!(target_idx < self.total_count);
        let mut seen = 0u64;
        for (len, &c) in self.small.iter().enumerate() {
            if c == 0 {
                continue;
            }
            seen += c;
            if seen > target_idx {
                return len as u64;
            }
        }
        for (&len, &c) in &self.large {
            seen += c;
            if seen > target_idx {
                return len;
            }
        }
        0
    }

    /// Exact quantile matching sorting a `Vec<u64>` of lengths.
    fn quantile(&self, q: f64) -> f64 {
        if self.total_count == 0 {
            return 0.0;
        }
        let n = self.total_count;
        if (q - 0.5).abs() < 1e-12 {
            if n % 2 == 1 {
                self.nth(n / 2) as f64
            } else {
                (self.nth(n / 2 - 1) as f64 + self.nth(n / 2) as f64) / 2.0
            }
        } else {
            let idx = (((n - 1) as f64) * q).round() as u64;
            self.nth(idx.min(n - 1)) as f64
        }
    }

    /// Exact N50 matching descending-sorted sequence lengths.
    fn n50(&self, total_bases: u64) -> u64 {
        if self.total_count == 0 || total_bases == 0 {
            return 0;
        }
        let target = total_bases as u128;
        let mut running = 0u128;
        for (&len, &c) in self.large.iter().rev() {
            running += (len as u128) * (c as u128);
            if running * 2 >= target {
                return len;
            }
        }
        for (len, &c) in self.small.iter().enumerate().rev() {
            if c == 0 {
                continue;
            }
            running += (len as u128) * (c as u128);
            if running * 2 >= target {
                return len as u64;
            }
        }
        0
    }
}

// ---------------------------------------------------------------------------
// Record-aligned chunked FASTA/FASTQ reader with single-line contig splitting
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct ChunkRecord {
    seq_start: usize,
    seq_len: usize,
    qual_start: usize,
    has_qual: bool,
    /// Number of leading bases in `seq` that overlap the previous slice of a
    /// long FASTA contig (`0` for normal records; `k - 1` for continuation slices).
    overlap: usize,
    /// `Some(contig_id)` only when a single FASTA contig exceeded the chunk
    /// target size and was split across multiple slices.
    split_contig_id: Option<u64>,
    /// True when this slice terminates a split contig.
    split_final: bool,
}

#[derive(Default)]
struct IngestChunk {
    seq_data: Vec<u8>,
    qual_data: Vec<u8>,
    records: Vec<ChunkRecord>,
}

impl IngestChunk {
    fn clear(&mut self) {
        self.seq_data.clear();
        self.qual_data.clear();
        self.records.clear();
    }

    fn approx_bytes(&self) -> usize {
        self.seq_data.len() + self.qual_data.len()
    }
}

struct ChunkedSeqReader {
    reader: Box<dyn BufRead + Send>,
    path_display: String,
    k: usize,
    next_split_id: u64,
    line_buf: Vec<u8>,
    plus_buf: Vec<u8>,
    in_fasta: bool,
    at_line_start: bool,
    pending_crs: usize,
    fasta_seq: Vec<u8>,
    fasta_overlap: usize,
    fasta_split_id: Option<u64>,
    saw_fasta: bool,
    saw_fastq: bool,
    eof: bool,
}

impl ChunkedSeqReader {
    fn open(path: &Path, k: usize, next_split_id: u64) -> Result<Self> {
        let reader = fasta::open(path)?;
        Ok(Self {
            reader,
            path_display: path.display().to_string(),
            k,
            next_split_id,
            line_buf: Vec::with_capacity(512),
            plus_buf: Vec::with_capacity(64),
            in_fasta: false,
            at_line_start: true,
            pending_crs: 0,
            fasta_seq: Vec::with_capacity(1 << 16),
            fasta_overlap: 0,
            fasta_split_id: None,
            saw_fasta: false,
            saw_fastq: false,
            eof: false,
        })
    }

    fn discard_rest_of_line(&mut self) -> Result<()> {
        loop {
            let avail = self.reader.fill_buf()?;
            if avail.is_empty() {
                return Ok(());
            }
            if let Some(nl) = avail.iter().position(|&b| b == b'\n') {
                self.reader.consume(nl + 1);
                return Ok(());
            }
            let len = avail.len();
            self.reader.consume(len);
        }
    }

    fn fill_chunk(&mut self, chunk: &mut IngestChunk, target_bytes: usize) -> Result<bool> {
        chunk.clear();
        let split_threshold = target_bytes.max(self.k.saturating_mul(4));

        while !self.eof {
            if chunk.approx_bytes() >= target_bytes && !self.in_fasta {
                break;
            }
            if self.in_fasta {
                let avail = self.reader.fill_buf()?;
                if avail.is_empty() {
                    self.eof = true;
                    self.pending_crs = 0;
                    break;
                }
                if self.at_line_start {
                    match avail[0] {
                        b'\r' | b'\n' => {
                            self.reader.consume(1);
                            continue;
                        }
                        b'>' => {
                            self.pending_crs = 0;
                            self.flush_fasta_to_chunk(chunk, true);
                            self.discard_rest_of_line()?;
                            self.saw_fasta = true;
                            self.in_fasta = true;
                            self.at_line_start = true;
                            if chunk.approx_bytes() >= target_bytes {
                                return Ok(true);
                            }
                            continue;
                        }
                        b'@' => {
                            bail!(
                                "{}: mixed FASTA and FASTQ records in one file",
                                self.path_display
                            );
                        }
                        _ => {
                            self.at_line_start = false;
                        }
                    }
                }

                // Stream FASTA sequence bytes directly from the underlying
                // BufRead buffer in chunked slices so unwrapped single-line
                // chromosomes split cleanly at `split_threshold`.
                let room = split_threshold.saturating_sub(self.fasta_seq.len()).max(1);
                let avail = self.reader.fill_buf()?;
                let take_max = avail.len().min(room);
                let slice = &avail[..take_max];
                if let Some(nl) = slice.iter().position(|&b| b == b'\n') {
                    let mut seg = &slice[..nl];
                    while seg.last() == Some(&b'\r') {
                        seg = &seg[..seg.len() - 1];
                    }
                    if seg.is_empty() {
                        self.pending_crs = 0;
                    } else {
                        if self.pending_crs > 0 {
                            self.fasta_seq
                                .resize(self.fasta_seq.len() + self.pending_crs, b'\r');
                            self.pending_crs = 0;
                        }
                        self.fasta_seq.extend_from_slice(seg);
                    }
                    self.reader.consume(nl + 1);
                    self.at_line_start = true;
                } else {
                    let mut end = slice.len();
                    let mut trailing_crs = 0usize;
                    while end > 0 && slice[end - 1] == b'\r' {
                        end -= 1;
                        trailing_crs += 1;
                    }
                    if end > 0 {
                        if self.pending_crs > 0 {
                            self.fasta_seq
                                .resize(self.fasta_seq.len() + self.pending_crs, b'\r');
                            self.pending_crs = 0;
                        }
                        self.fasta_seq.extend_from_slice(&slice[..end]);
                        self.pending_crs = trailing_crs;
                    } else {
                        self.pending_crs += trailing_crs;
                    }
                    self.reader.consume(take_max);
                }

                if self.fasta_seq.len() >= split_threshold {
                    if self.fasta_split_id.is_none() {
                        self.fasta_split_id = Some(self.next_split_id);
                        self.next_split_id += 1;
                    }
                    self.flush_fasta_to_chunk(chunk, false);
                    if chunk.approx_bytes() >= target_bytes {
                        return Ok(true);
                    }
                }
                continue;
            }

            self.line_buf.clear();
            let n = read_line_trimmed(&mut self.reader, &mut self.line_buf)?;
            if n == 0 {
                self.eof = true;
                break;
            }
            match self.line_buf.first() {
                Some(b'>') => {
                    ensure!(
                        !self.saw_fastq,
                        "{}: mixed FASTA and FASTQ records in one file",
                        self.path_display
                    );
                    self.saw_fasta = true;
                    self.in_fasta = true;
                    self.at_line_start = true;
                    self.pending_crs = 0;
                    self.fasta_seq.clear();
                    self.fasta_overlap = 0;
                    self.fasta_split_id = None;
                }
                Some(b'@') => {
                    ensure!(
                        !self.saw_fasta,
                        "{}: mixed FASTA and FASTQ records in one file",
                        self.path_display
                    );
                    self.saw_fastq = true;

                    let seq_start = chunk.seq_data.len();
                    let n_seq = read_line_trimmed(&mut self.reader, &mut chunk.seq_data)?;
                    ensure!(
                        n_seq > 0,
                        "{}: truncated FASTQ sequence line",
                        self.path_display
                    );
                    let seq_len = chunk.seq_data.len() - seq_start;

                    self.plus_buf.clear();
                    let n_plus = read_line_trimmed(&mut self.reader, &mut self.plus_buf)?;
                    ensure!(
                        n_plus > 0 && self.plus_buf.first() == Some(&b'+'),
                        "{}: malformed FASTQ separator line",
                        self.path_display
                    );

                    let qual_start = chunk.qual_data.len();
                    let n_qual = read_line_trimmed(&mut self.reader, &mut chunk.qual_data)?;
                    ensure!(
                        n_qual > 0,
                        "{}: truncated FASTQ quality line",
                        self.path_display
                    );
                    let qual_len = chunk.qual_data.len() - qual_start;
                    ensure!(
                        qual_len == seq_len,
                        "{}: FASTQ quality length {qual_len} differs from sequence length {seq_len}",
                        self.path_display
                    );

                    chunk.records.push(ChunkRecord {
                        seq_start,
                        seq_len,
                        qual_start,
                        has_qual: true,
                        overlap: 0,
                        split_contig_id: None,
                        split_final: true,
                    });
                }
                Some(_) => bail!("{}: sequence data before any header", self.path_display),
                None => {}
            }
        }

        if self.eof && self.in_fasta {
            self.flush_fasta_to_chunk(chunk, true);
            self.in_fasta = false;
        }

        Ok(!chunk.records.is_empty())
    }

    fn flush_fasta_to_chunk(&mut self, chunk: &mut IngestChunk, is_final: bool) {
        let seq_start = chunk.seq_data.len();
        chunk.seq_data.extend_from_slice(&self.fasta_seq);
        let seq_len = self.fasta_seq.len();
        chunk.records.push(ChunkRecord {
            seq_start,
            seq_len,
            qual_start: 0,
            has_qual: false,
            overlap: self.fasta_overlap,
            split_contig_id: self.fasta_split_id,
            split_final: is_final,
        });
        if is_final {
            self.fasta_seq.clear();
            self.fasta_overlap = 0;
            self.fasta_split_id = None;
        } else {
            let keep = (self.k - 1).min(self.fasta_seq.len());
            let tail_start = self.fasta_seq.len() - keep;
            self.fasta_seq.copy_within(tail_start.., 0);
            self.fasta_seq.truncate(keep);
            self.fasta_overlap = keep;
        }
    }
}

/// Appends one line (up to and including `\n`, stripping trailing `\r`/`\n`) to
/// `dst`. Returns raw bytes consumed from `reader` (`0` at EOF).
#[inline]
fn read_line_trimmed(reader: &mut dyn BufRead, dst: &mut Vec<u8>) -> Result<usize> {
    let start = dst.len();
    let n = reader.read_until(b'\n', dst)?;
    if n == 0 {
        return Ok(0);
    }
    while dst.len() > start && matches!(dst.last(), Some(b'\n' | b'\r')) {
        dst.pop();
    }
    Ok(n)
}

/// Streaming reader used by `--profile-out` to preserve exact record order and
/// optional original header IDs without double-buffering FASTA contigs.
struct ProfileChunkRecord {
    global_idx: u64,
    name_start: usize,
    name_len: usize,
    seq_start: usize,
    seq_len: usize,
    qual_start: usize,
    has_qual: bool,
}

#[derive(Default)]
struct ProfileChunk {
    name_data: Vec<u8>,
    seq_data: Vec<u8>,
    qual_data: Vec<u8>,
    records: Vec<ProfileChunkRecord>,
}

impl ProfileChunk {
    fn clear(&mut self) {
        self.name_data.clear();
        self.seq_data.clear();
        self.qual_data.clear();
        self.records.clear();
    }

    fn approx_bytes(&self) -> usize {
        self.name_data.len() + self.seq_data.len() + self.qual_data.len()
    }
}

struct ProfileSeqReader {
    reader: Box<dyn BufRead + Send>,
    path_display: String,
    keep_record_ids: bool,
    next_global_idx: u64,
    line_buf: Vec<u8>,
    plus_buf: Vec<u8>,
    in_fasta: bool,
    at_line_start: bool,
    pending_crs: usize,
    fasta_name_start: usize,
    fasta_name_len: usize,
    fasta_seq_start: usize,
    pending_fasta_name: Option<Vec<u8>>,
    saw_fasta: bool,
    saw_fastq: bool,
    eof: bool,
}

impl ProfileSeqReader {
    fn open(path: &Path, keep_record_ids: bool, start_idx: u64) -> Result<Self> {
        let reader = fasta::open(path)?;
        Ok(Self {
            reader,
            path_display: path.display().to_string(),
            keep_record_ids,
            next_global_idx: start_idx,
            line_buf: Vec::with_capacity(512),
            plus_buf: Vec::with_capacity(64),
            in_fasta: false,
            at_line_start: true,
            pending_crs: 0,
            fasta_name_start: 0,
            fasta_name_len: 0,
            fasta_seq_start: 0,
            pending_fasta_name: None,
            saw_fasta: false,
            saw_fastq: false,
            eof: false,
        })
    }

    fn begin_fasta_in_chunk(&mut self, chunk: &mut ProfileChunk, name_bytes: &[u8]) {
        self.fasta_name_start = chunk.name_data.len();
        if self.keep_record_ids {
            chunk.name_data.extend_from_slice(name_bytes);
        }
        self.fasta_name_len = chunk.name_data.len() - self.fasta_name_start;
        self.fasta_seq_start = chunk.seq_data.len();
        self.in_fasta = true;
        self.at_line_start = true;
        self.pending_crs = 0;
    }

    fn finish_fasta_in_chunk(&mut self, chunk: &mut ProfileChunk) {
        let seq_len = chunk.seq_data.len() - self.fasta_seq_start;
        let global_idx = self.next_global_idx;
        self.next_global_idx += 1;
        chunk.records.push(ProfileChunkRecord {
            global_idx,
            name_start: self.fasta_name_start,
            name_len: self.fasta_name_len,
            seq_start: self.fasta_seq_start,
            seq_len,
            qual_start: 0,
            has_qual: false,
        });
        self.in_fasta = false;
        self.pending_crs = 0;
    }

    fn fill_chunk(&mut self, chunk: &mut ProfileChunk, target_bytes: usize) -> Result<bool> {
        chunk.clear();
        if let Some(name) = self.pending_fasta_name.take() {
            self.begin_fasta_in_chunk(chunk, &name);
        }

        while !self.eof {
            if chunk.approx_bytes() >= target_bytes && !self.in_fasta {
                break;
            }
            if self.in_fasta {
                let avail = self.reader.fill_buf()?;
                if avail.is_empty() {
                    self.eof = true;
                    self.pending_crs = 0;
                    break;
                }
                if self.at_line_start {
                    match avail[0] {
                        b'\r' | b'\n' => {
                            self.reader.consume(1);
                            continue;
                        }
                        b'>' => {
                            self.finish_fasta_in_chunk(chunk);
                            self.line_buf.clear();
                            let _ = read_line_trimmed(&mut self.reader, &mut self.line_buf)?;
                            let mut hdr_id = Vec::new();
                            if self.keep_record_ids && !self.line_buf.is_empty() {
                                append_header_id(&self.line_buf[1..], &mut hdr_id);
                            }
                            if chunk.approx_bytes() >= target_bytes {
                                self.pending_fasta_name = Some(hdr_id);
                                return Ok(true);
                            }
                            self.begin_fasta_in_chunk(chunk, &hdr_id);
                            continue;
                        }
                        b'@' => {
                            bail!(
                                "{}: mixed FASTA and FASTQ records in one file",
                                self.path_display
                            );
                        }
                        _ => {
                            self.at_line_start = false;
                        }
                    }
                }

                // Append FASTA sequence bytes directly into `chunk.seq_data` so
                // long contigs are never double-buffered.
                let avail = self.reader.fill_buf()?;
                if let Some(nl) = avail.iter().position(|&b| b == b'\n') {
                    let mut seg = &avail[..nl];
                    while seg.last() == Some(&b'\r') {
                        seg = &seg[..seg.len() - 1];
                    }
                    if seg.is_empty() {
                        self.pending_crs = 0;
                    } else {
                        if self.pending_crs > 0 {
                            chunk
                                .seq_data
                                .resize(chunk.seq_data.len() + self.pending_crs, b'\r');
                            self.pending_crs = 0;
                        }
                        chunk.seq_data.extend_from_slice(seg);
                    }
                    self.reader.consume(nl + 1);
                    self.at_line_start = true;
                } else {
                    let len = avail.len();
                    let mut end = len;
                    let mut trailing_crs = 0usize;
                    while end > 0 && avail[end - 1] == b'\r' {
                        end -= 1;
                        trailing_crs += 1;
                    }
                    if end > 0 {
                        if self.pending_crs > 0 {
                            chunk
                                .seq_data
                                .resize(chunk.seq_data.len() + self.pending_crs, b'\r');
                            self.pending_crs = 0;
                        }
                        chunk.seq_data.extend_from_slice(&avail[..end]);
                        self.pending_crs = trailing_crs;
                    } else {
                        self.pending_crs += trailing_crs;
                    }
                    self.reader.consume(len);
                }
                continue;
            }

            self.line_buf.clear();
            let n = read_line_trimmed(&mut self.reader, &mut self.line_buf)?;
            if n == 0 {
                self.eof = true;
                break;
            }
            match self.line_buf.first() {
                Some(b'>') => {
                    ensure!(
                        !self.saw_fastq,
                        "{}: mixed FASTA and FASTQ records in one file",
                        self.path_display
                    );
                    self.saw_fasta = true;
                    let mut hdr_id = Vec::new();
                    if self.keep_record_ids {
                        append_header_id(&self.line_buf[1..], &mut hdr_id);
                    }
                    self.begin_fasta_in_chunk(chunk, &hdr_id);
                }
                Some(b'@') => {
                    ensure!(
                        !self.saw_fasta,
                        "{}: mixed FASTA and FASTQ records in one file",
                        self.path_display
                    );
                    self.saw_fastq = true;
                    let name_start = chunk.name_data.len();
                    if self.keep_record_ids {
                        append_header_id(&self.line_buf[1..], &mut chunk.name_data);
                    }
                    let name_len = chunk.name_data.len() - name_start;

                    let seq_start = chunk.seq_data.len();
                    let n_seq = read_line_trimmed(&mut self.reader, &mut chunk.seq_data)?;
                    ensure!(
                        n_seq > 0,
                        "{}: truncated FASTQ sequence line",
                        self.path_display
                    );
                    let seq_len = chunk.seq_data.len() - seq_start;

                    self.plus_buf.clear();
                    let n_plus = read_line_trimmed(&mut self.reader, &mut self.plus_buf)?;
                    ensure!(
                        n_plus > 0 && self.plus_buf.first() == Some(&b'+'),
                        "{}: malformed FASTQ separator line",
                        self.path_display
                    );

                    let qual_start = chunk.qual_data.len();
                    let n_qual = read_line_trimmed(&mut self.reader, &mut chunk.qual_data)?;
                    ensure!(
                        n_qual > 0,
                        "{}: truncated FASTQ quality line",
                        self.path_display
                    );
                    let qual_len = chunk.qual_data.len() - qual_start;
                    ensure!(
                        qual_len == seq_len,
                        "{}: FASTQ quality length {qual_len} differs from sequence length {seq_len}",
                        self.path_display
                    );

                    let global_idx = self.next_global_idx;
                    self.next_global_idx += 1;
                    chunk.records.push(ProfileChunkRecord {
                        global_idx,
                        name_start,
                        name_len,
                        seq_start,
                        seq_len,
                        qual_start,
                        has_qual: true,
                    });
                }
                Some(_) => bail!("{}: sequence data before any header", self.path_display),
                None => {}
            }
        }
        if self.eof && self.in_fasta {
            self.finish_fasta_in_chunk(chunk);
        }
        Ok(!chunk.records.is_empty())
    }
}

#[inline]
fn append_header_id(raw: &[u8], out: &mut Vec<u8>) {
    let end = raw
        .iter()
        .position(|b| b.is_ascii_whitespace())
        .unwrap_or(raw.len());
    out.extend_from_slice(&raw[..end]);
}

// ---------------------------------------------------------------------------
// Minimizer super-k-mer extraction & packed anonymous Stage 1 partition store
// ---------------------------------------------------------------------------

/// Deterministic SplitMix64 mixer (Steele, Lea, and Flood, OOPSLA 2014, public
/// domain) for strand-invariant minimizer ordering.
#[inline]
fn mix_minimizer(mut x: u64) -> u64 {
    x ^= 0x5a5a_5a5a_5a5a_5a5a;
    x ^= x >> 30;
    x = x.wrapping_mul(SPLITMIX64_MUL_1);
    x ^= x >> 27;
    x = x.wrapping_mul(SPLITMIX64_MUL_2);
    x ^ (x >> 31)
}

/// Default minimizer length `m` for a given `k` (`1 <= m <= min(k, 31)`).
#[inline]
pub fn default_minimizer_len(k: usize) -> usize {
    if k >= 25 {
        13
    } else if k >= 15 {
        9
    } else {
        k.min(5)
    }
}

/// Per-worker amortized reusable scratch buffers for parallel Stage 1 super-k-mer
/// extraction.
struct WorkerExtractBuf {
    k: usize,
    m: usize,
    m_mask: u64,
    m_shift: u32,
    p_mask: usize,
    run_codes: Vec<u8>,
    min_hashes: Vec<u64>,
    deque: VecDeque<(usize, u64)>,
    part_bufs: Vec<Vec<u8>>,
    total_reads: u64,
    total_bases: u64,
    valid_bases: u64,
    gc_bases: u64,
    masked_bases: u64,
    raw_lens: LenHistogram,
    usable_lens: LenHistogram,
    split_updates: Vec<(u64, u64, u64, bool)>,
}

impl WorkerExtractBuf {
    fn new(k: usize, m: usize, partitions: usize) -> Self {
        let m_bits = 2 * m as u32;
        let m_mask = (1u64 << m_bits) - 1;
        Self {
            k,
            m,
            m_mask,
            m_shift: 2 * (m as u32 - 1),
            p_mask: partitions - 1,
            run_codes: Vec::with_capacity(4096),
            min_hashes: Vec::with_capacity(4096),
            deque: VecDeque::with_capacity(64),
            part_bufs: vec![Vec::new(); partitions],
            total_reads: 0,
            total_bases: 0,
            valid_bases: 0,
            gc_bases: 0,
            masked_bases: 0,
            raw_lens: LenHistogram::new(),
            usable_lens: LenHistogram::new(),
            split_updates: Vec::new(),
        }
    }

    fn reset_batch(&mut self) {
        for buf in &mut self.part_bufs {
            buf.clear();
            if buf.capacity() > 64 * 1024 {
                *buf = Vec::new();
            }
        }
        self.split_updates.clear();
    }

    fn process_chunk(&mut self, chunk: &IngestChunk, min_qual: u8) {
        let qual_floor = 33u16 + u16::from(min_qual);
        for rec in &chunk.records {
            let seq = &chunk.seq_data[rec.seq_start..rec.seq_start + rec.seq_len];
            let qual = if rec.has_qual {
                Some(&chunk.qual_data[rec.qual_start..rec.qual_start + rec.seq_len])
            } else {
                None
            };
            let use_qual = min_qual > 0 && qual.is_some();
            let qslice = qual.unwrap_or(&[]);

            let mut slice_valid = 0u64;
            let mut slice_gc = 0u64;
            let mut slice_masked = 0u64;

            self.run_codes.clear();
            for (idx, &b) in seq.iter().enumerate() {
                let c = CODE[b as usize];
                let low_q = use_qual && u16::from(qslice[idx]) < qual_floor;
                let count_qc = idx >= rec.overlap;
                if c > 3 || low_q {
                    if count_qc {
                        slice_masked += 1;
                    }
                    if self.run_codes.len() >= self.k {
                        self.emit_run();
                    }
                    self.run_codes.clear();
                } else {
                    if count_qc {
                        slice_valid += 1;
                        if c == 1 || c == 2 {
                            slice_gc += 1;
                        }
                    }
                    self.run_codes.push(c);
                }
            }
            if self.run_codes.len() >= self.k {
                self.emit_run();
            }
            self.run_codes.clear();

            let non_overlap_len = (rec.seq_len - rec.overlap) as u64;
            self.total_bases += non_overlap_len;
            self.valid_bases += slice_valid;
            self.gc_bases += slice_gc;
            self.masked_bases += slice_masked;

            if let Some(cid) = rec.split_contig_id {
                self.split_updates
                    .push((cid, non_overlap_len, slice_valid, rec.split_final));
            } else {
                self.total_reads += 1;
                self.raw_lens.add(non_overlap_len);
                self.usable_lens.add(slice_valid);
            }
        }
    }

    fn emit_run(&mut self) {
        let len = self.run_codes.len();
        let k = self.k;
        let m = self.m;
        debug_assert!(len >= k);

        self.min_hashes.clear();
        let mut fwd = 0u64;
        let mut rev = 0u64;
        for (i, &c_u8) in self.run_codes.iter().enumerate() {
            let c = c_u8 as u64;
            fwd = ((fwd << 2) | c) & self.m_mask;
            rev = (rev >> 2) | ((3 - c) << self.m_shift);
            if i + 1 >= m {
                self.min_hashes.push(mix_minimizer(fwd.min(rev)));
            }
        }

        let w = k - m + 1;
        self.deque.clear();
        let mut sk_start = 0usize;
        let mut cur_min_hash = 0u64;
        let mut have_sk = false;

        for i in 0..self.min_hashes.len() {
            let h = self.min_hashes[i];
            while let Some(&(_, back_h)) = self.deque.back() {
                if back_h >= h {
                    self.deque.pop_back();
                } else {
                    break;
                }
            }
            self.deque.push_back((i, h));
            if i + 1 < w {
                continue;
            }
            let pos = i + 1 - w;
            while let Some(&(front_idx, _)) = self.deque.front() {
                if front_idx < pos {
                    self.deque.pop_front();
                } else {
                    break;
                }
            }
            let win_min = self.deque.front().unwrap().1;
            if !have_sk {
                sk_start = pos;
                cur_min_hash = win_min;
                have_sk = true;
            } else if win_min != cur_min_hash || (pos - sk_start + k) > MAX_SUPERKMER_LEN {
                let end = (pos - 1) + k;
                self.push_superkmer(cur_min_hash, sk_start, end);
                sk_start = pos;
                cur_min_hash = win_min;
            }
        }
        if have_sk {
            self.push_superkmer(cur_min_hash, sk_start, len);
        }
    }

    fn push_superkmer(&mut self, min_hash: u64, start: usize, end: usize) {
        let sk_len = end - start;
        debug_assert!((self.k..=MAX_SUPERKMER_LEN).contains(&sk_len));
        let part = (min_hash as usize) & self.p_mask;
        let packed_bytes = sk_len.div_ceil(4);
        let buf = &mut self.part_bufs[part];
        buf.reserve(1 + packed_bytes);
        buf.push(sk_len as u8);
        let slice = &self.run_codes[start..end];
        let (chunks, rem) = slice.as_chunks::<4>();
        for ch in chunks {
            let b = ch[0] | (ch[1] << 2) | (ch[2] << 4) | (ch[3] << 6);
            buf.push(b);
        }
        if !rem.is_empty() {
            let mut b = 0u8;
            for (j, &code) in rem.iter().enumerate() {
                b |= code << (2 * j);
            }
            buf.push(b);
        }
    }
}

/// Memory-budgeted Stage 1 partition store packing spilled partition chunks
/// into a single open-and-unlinked anonymous `File` (1 FD total across all
/// partitions).
struct PartitionStore {
    buffers: Vec<Vec<u8>>,
    part_total_bytes: Vec<u64>,
    part_chunks: Vec<Vec<(u64, u64)>>,
    buffered_bytes: usize,
    total_bytes: u64,
    budget_bytes: usize,
    spill_writer: Option<BufWriter<File>>,
    spill_pos: u64,
    stage1_spill_flushes: usize,
    tmp_base: Option<PathBuf>,
}

impl PartitionStore {
    fn new(partitions: usize, budget_bytes: usize, tmp_base: Option<PathBuf>) -> Self {
        Self {
            buffers: vec![Vec::new(); partitions],
            part_total_bytes: vec![0u64; partitions],
            part_chunks: vec![Vec::new(); partitions],
            buffered_bytes: 0,
            total_bytes: 0,
            budget_bytes: budget_bytes.max(64 * 1024),
            spill_writer: None,
            spill_pos: 0,
            stage1_spill_flushes: 0,
            tmp_base,
        }
    }

    fn absorb_worker(&mut self, worker_bufs: &mut [Vec<u8>]) -> Result<()> {
        for (p, src) in worker_bufs.iter_mut().enumerate() {
            if src.is_empty() {
                continue;
            }
            let n = src.len();
            self.buffers[p].extend_from_slice(src);
            self.part_total_bytes[p] += n as u64;
            self.buffered_bytes += n;
            self.total_bytes += n as u64;
            src.clear();
        }
        if self.buffered_bytes >= self.budget_bytes {
            self.spill_all()?;
            self.stage1_spill_flushes += 1;
        }
        Ok(())
    }

    fn spill_all(&mut self) -> Result<()> {
        if self.buffered_bytes == 0 {
            return Ok(());
        }
        if self.spill_writer.is_none() {
            let file = create_anonymous_spill_file(self.tmp_base.as_deref(), "stage1")?;
            self.spill_writer = Some(BufWriter::with_capacity(64 * 1024, file));
        }
        let writer = self.spill_writer.as_mut().unwrap();
        for (p, buf) in self.buffers.iter_mut().enumerate() {
            if buf.is_empty() {
                continue;
            }
            let off = self.spill_pos;
            let len = buf.len() as u64;
            writer.write_all(buf)?;
            self.spill_pos = self
                .spill_pos
                .checked_add(len)
                .context("Stage 1 spill file offset overflow")?;
            self.part_chunks[p].push((off, len));
            buf.clear();
            if buf.capacity() > 32 * 1024 {
                *buf = Vec::new();
            }
        }
        self.buffered_bytes = 0;
        Ok(())
    }

    fn finish(mut self) -> Result<Stage1SpillOutput> {
        let file = match self.spill_writer.take() {
            Some(mut w) => {
                w.flush()?;
                Some(w.into_inner().map_err(|e| e.into_error())?)
            }
            None => None,
        };
        Ok((file, self.part_chunks, self.buffers))
    }
}

type SpillChunkIndex = Vec<Vec<(u64, u64)>>;
type Stage1SpillOutput = (Option<File>, SpillChunkIndex, Vec<Vec<u8>>);
type Stage2ShardOutput = (Option<File>, SpillChunkIndex);

// ---------------------------------------------------------------------------
// Count saturation enforcement
// ---------------------------------------------------------------------------

/// Converts an exact `u64` occurrence count into a `u32` table count capped at
/// `2^32 - 1` (`MAX_COUNT`), returning `(count, saturated)`. Refuses saturation
/// with a clear error unless `allow_saturation` is true.
pub fn finalize_u32_count(raw: u64, allow_saturation: bool) -> Result<(u32, bool)> {
    if raw <= MAX_COUNT as u64 {
        Ok((raw as u32, false))
    } else if allow_saturation {
        Ok((MAX_COUNT, true))
    } else {
        bail!(
            "k-mer occurrence count ({raw}) exceeds u32::MAX ({MAX_COUNT}); re-run with --allow-saturation to clamp counts at 2^32 - 1"
        );
    }
}

/// Maximum simultaneous run readers merged in a single Stage 3 external-sort
/// pass; buckets with more runs are compacted in multi-pass bounded merges.
const MAX_STAGE3_MERGE_FANIN: usize = 32;

/// Output chunk size used while streaming Stage 3 Golomb-Rice key and count
/// payloads directly into `.ktab` and `.grk` writers.
const STAGE3_STREAM_CHUNK_BYTES: usize = 64 * 1024;

const COUNT_MODE_ALL_ONE: u8 = 0;
const COUNT_MODE_TIERED: u8 = 1;
const COUNT_MODE_U16_ESC: u8 = 2;

/// Exact 6 spill filenames written by `create_anonymous_spill_file`.
/// Because `create_anonymous_spill_file` unlinks each file immediately after
/// `create_new` before any byte is written, only 0-byte files with one of
/// these exact names can be genuine `SIGKILL` leftovers.
#[cfg(target_os = "linux")]
const KNOWN_SPILL_FILE_NAMES: [&str; 6] = [
    "stage1.tmp",
    "stage2_shards.tmp",
    "stage2_subruns.tmp",
    "stage3_counts.tmp",
    "stage3_merge.tmp",
    "stage3_runs.tmp",
];

#[cfg(target_os = "linux")]
fn is_known_spill_file_name(name: &str) -> bool {
    KNOWN_SPILL_FILE_NAMES.contains(&name)
}

#[cfg(target_os = "linux")]
fn record_protected_path_ids(
    path: &Path,
    allow_missing_leaf: bool,
    out: &mut HashSet<(u64, u64)>,
) -> bool {
    let parent = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    match fs::metadata(parent) {
        Ok(m) => {
            out.insert((m.dev(), m.ino()));
        }
        Err(_) => return false,
    }
    match fs::symlink_metadata(path) {
        Ok(m) => {
            out.insert((m.dev(), m.ino()));
        }
        Err(e) if allow_missing_leaf && e.kind() == std::io::ErrorKind::NotFound => {}
        Err(_) => return false,
    }
    match fs::metadata(path) {
        Ok(m) => {
            out.insert((m.dev(), m.ino()));
        }
        Err(e) if allow_missing_leaf && e.kind() == std::io::ErrorKind::NotFound => {}
        Err(_) => return false,
    }
    true
}

#[cfg(target_os = "linux")]
fn collect_protected_spill_ids(
    inputs: &[PathBuf],
    cfg: &CountConfig,
) -> Option<HashSet<(u64, u64)>> {
    let mut protected = HashSet::new();
    for input in inputs {
        if !record_protected_path_ids(input, false, &mut protected) {
            return None;
        }
    }
    let mut outputs: Vec<&Path> = vec![cfg.out_path.as_path()];
    if let Some(p) = cfg.gr_kset_out.as_deref() {
        outputs.push(p);
    }
    if let Some(p) = cfg.profile_out.as_deref() {
        outputs.push(p);
    }
    if let Some(p) = cfg.hist_out.as_deref() {
        outputs.push(p);
    }
    if let Some(p) = cfg.meta_out.as_deref() {
        outputs.push(p);
    }
    for out_path in outputs {
        if !record_protected_path_ids(out_path, true, &mut protected) {
            return None;
        }
        let part_path = confine::suffixed(out_path, ".part");
        if !record_protected_path_ids(&part_path, true, &mut protected) {
            return None;
        }
    }
    Some(protected)
}

/// Safely removes a single stale `grm-kcount-<old_pid>-<nonce>` directory
/// owned by `my_uid` without calling recursive `remove_dir_all`.
///
/// Phase 1 inspects the directory and every direct child via
/// `symlink_metadata` before deleting anything: if the directory or any child
/// matches a protected `(dev, ino)` from the current run's inputs or outputs,
/// or if any child is a subdirectory, symlink, non-regular file, hard-linked
/// file (`nlink != 1`), non-empty (`len != 0`), owned by another UID, or not
/// one of the exact 6 spill names in [`KNOWN_SPILL_FILE_NAMES`], this fails
/// closed and leaves the entire directory untouched.
/// Phase 2 re-verifies file type, UID, `nlink == 1`, `len == 0`, and exact
/// `(dev, ino)` identity before unlinking each file, then removes the empty
/// directory via non-recursive `remove_dir`.
#[cfg(target_os = "linux")]
fn remove_stale_spill_dir_safe(
    dir: &Path,
    my_uid: u32,
    protected_ids: &HashSet<(u64, u64)>,
) -> bool {
    let Ok(dir_meta) = fs::symlink_metadata(dir) else {
        return false;
    };
    if dir_meta.uid() != my_uid
        || !dir_meta.file_type().is_dir()
        || dir_meta.file_type().is_symlink()
        || protected_ids.contains(&(dir_meta.dev(), dir_meta.ino()))
    {
        return false;
    }
    let Ok(entries) = fs::read_dir(dir) else {
        return false;
    };
    let mut verified_files: Vec<(PathBuf, (u64, u64))> = Vec::new();
    for entry_res in entries {
        let Ok(entry) = entry_res else {
            return false;
        };
        let Ok(name) = entry.file_name().into_string() else {
            return false;
        };
        if !is_known_spill_file_name(&name) {
            return false;
        }
        let child_path = entry.path();
        let Ok(cm) = fs::symlink_metadata(&child_path) else {
            return false;
        };
        let child_id = (cm.dev(), cm.ino());
        if !cm.file_type().is_file()
            || cm.uid() != my_uid
            || cm.nlink() != 1
            || cm.len() != 0
            || protected_ids.contains(&child_id)
        {
            return false;
        }
        verified_files.push((child_path, child_id));
    }
    #[cfg(test)]
    run_stale_spill_between_passes_hook(dir);
    for (child_path, expected_id) in verified_files {
        match fs::symlink_metadata(&child_path) {
            Ok(cm) if stale_spill_entry_unchanged(&cm, my_uid, expected_id.0, expected_id.1) => {
                if let Err(e) = fs::remove_file(&child_path)
                    && e.kind() != std::io::ErrorKind::NotFound
                {
                    return false;
                }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            _ => return false,
        }
    }
    fs::remove_dir(dir).is_ok()
}

#[cfg(target_os = "linux")]
fn stale_spill_entry_unchanged(cm: &fs::Metadata, my_uid: u32, dev: u64, ino: u64) -> bool {
    cm.file_type().is_file()
        && cm.uid() == my_uid
        && cm.nlink() == 1
        && cm.len() == 0
        && cm.dev() == dev
        && cm.ino() == ino
}

/// Removes stale `grm-kcount-<old_pid>-<nonce>` spill folders in `parent`
/// owned by `my_uid` whose `<old_pid>` is absent under `proc_root`, using
/// two-phase non-recursive removal and leaving live, protected, foreign, or
/// unexpected directories untouched.
#[cfg(target_os = "linux")]
fn cleanup_stale_spill_dirs_in_proc(
    parent: &Path,
    my_uid: u32,
    proc_root: &Path,
    protected_ids: &HashSet<(u64, u64)>,
) -> usize {
    let Ok(entries) = fs::read_dir(parent) else {
        return 0;
    };
    let my_pid = std::process::id();
    let mut removed = 0usize;
    for entry in entries.flatten() {
        let Ok(name) = entry.file_name().into_string() else {
            continue;
        };
        let Some(pid) = parse_spill_dir_pid(&name) else {
            continue;
        };
        let dead = if proc_root == Path::new("/proc") {
            is_pid_dead(pid)
        } else {
            is_pid_dead_in_proc(proc_root, pid)
        };
        if pid == my_pid || !dead {
            continue;
        }
        if remove_stale_spill_dir_safe(&entry.path(), my_uid, protected_ids) {
            removed += 1;
        }
    }
    removed
}

fn cleanup_stale_spill_dirs_for_run(parent: &Path, inputs: &[PathBuf], cfg: &CountConfig) -> usize {
    #[cfg(not(target_os = "linux"))]
    {
        let _ = (parent, inputs, cfg);
        0
    }
    #[cfg(target_os = "linux")]
    {
        let Ok(self_meta) = fs::metadata("/proc/self") else {
            return 0;
        };
        let Some(protected_ids) = collect_protected_spill_ids(inputs, cfg) else {
            return 0;
        };
        cleanup_stale_spill_dirs_in_proc(
            parent,
            self_meta.uid(),
            Path::new("/proc"),
            &protected_ids,
        )
    }
}

// ---------------------------------------------------------------------------
// Stage 2: Worker-capped partition counting & packed anonymous shard pool
// ---------------------------------------------------------------------------

struct PartitionStats {
    hist_counts: FxHashMap<u32, u64>,
    distinct_total: u64,
    distinct_retained: u64,
    total_occurrences: u64,
    max_obs: u32,
    max_retained: u32,
    saturated_total: u64,
    saturated_retained: u64,
    all_retained_one: bool,
}

impl PartitionStats {
    fn new() -> Self {
        Self {
            hist_counts: FxHashMap::default(),
            distinct_total: 0,
            distinct_retained: 0,
            total_occurrences: 0,
            max_obs: 0,
            max_retained: 0,
            saturated_total: 0,
            saturated_retained: 0,
            all_retained_one: true,
        }
    }

    fn merge_from(&mut self, other: Self) {
        self.distinct_total += other.distinct_total;
        self.distinct_retained += other.distinct_retained;
        self.total_occurrences += other.total_occurrences;
        if other.max_obs > self.max_obs {
            self.max_obs = other.max_obs;
        }
        if other.max_retained > self.max_retained {
            self.max_retained = other.max_retained;
        }
        self.saturated_total += other.saturated_total;
        self.saturated_retained += other.saturated_retained;
        if !other.all_retained_one {
            self.all_retained_one = false;
        }
        for (c, n) in other.hist_counts {
            *self.hist_counts.entry(c).or_insert(0) += n;
        }
    }
}

/// Sink for Stage 2 retained `(K, u32)` pairs: either one packed anonymous
/// shard file indexed by 256 super-buckets (spilling streaming path) or 1,024
/// in-memory bucket vectors (fast path when the dataset fits comfortably below
/// `--max-memory-mb`).
enum Stage2Sink<K: KmerKey> {
    Sharded(Box<Mutex<ShardWriterPool>>),
    InMemory(Mutex<Vec<Vec<(K, u32)>>>),
}

struct ShardWriterPool {
    tmp_base: Option<PathBuf>,
    spill_writer: Option<BufWriter<File>>,
    spill_pos: u64,
    buffers: Vec<Vec<u8>>,
    buffered_bytes: usize,
    budget_bytes: usize,
    shard_chunks: Vec<Vec<(u64, u64)>>,
}

impl ShardWriterPool {
    fn new(tmp_base: Option<PathBuf>, budget_bytes: usize) -> Self {
        Self {
            tmp_base,
            spill_writer: None,
            spill_pos: 0,
            buffers: vec![Vec::new(); SUPER_BUCKETS],
            buffered_bytes: 0,
            budget_bytes: budget_bytes.max(256 * 1024),
            shard_chunks: vec![Vec::new(); SUPER_BUCKETS],
        }
    }

    fn push_entries<K: KmerKey>(&mut self, k: usize, entries: &[(K, u32)]) -> Result<()> {
        let entry_bytes = K::WIDTH_BYTES + 4;
        for &(key, count) in entries {
            let sb = key.bucket_of(k, BUCKET_BITS) / BUCKETS_PER_SUPER;
            let buf = &mut self.buffers[sb];
            key.with_le_bytes(|kb| buf.extend_from_slice(kb));
            buf.extend_from_slice(&count.to_le_bytes());
            self.buffered_bytes += entry_bytes;
        }
        if self.buffered_bytes >= self.budget_bytes {
            self.flush_all()?;
        }
        Ok(())
    }

    fn flush_all(&mut self) -> Result<()> {
        if self.buffered_bytes == 0 {
            return Ok(());
        }
        if self.spill_writer.is_none() {
            let file = create_anonymous_spill_file(self.tmp_base.as_deref(), "stage2_shards")?;
            self.spill_writer = Some(BufWriter::with_capacity(64 * 1024, file));
        }
        let writer = self.spill_writer.as_mut().unwrap();
        for (sb, buf) in self.buffers.iter_mut().enumerate() {
            if buf.is_empty() {
                continue;
            }
            let off = self.spill_pos;
            let len = buf.len() as u64;
            writer.write_all(buf)?;
            self.spill_pos = self
                .spill_pos
                .checked_add(len)
                .context("Stage 2 shard file offset overflow")?;
            self.shard_chunks[sb].push((off, len));
            buf.clear();
            if buf.capacity() > 32 * 1024 {
                *buf = Vec::new();
            }
        }
        self.buffered_bytes = 0;
        Ok(())
    }

    fn finish(mut self) -> Result<Stage2ShardOutput> {
        self.flush_all()?;
        let file = match self.spill_writer.take() {
            Some(mut w) => {
                w.flush()?;
                Some(w.into_inner().map_err(|e| e.into_error())?)
            }
            None => None,
        };
        Ok((file, self.shard_chunks))
    }
}

fn push_batch_to_sink<K: KmerKey>(
    sink: &Stage2Sink<K>,
    k: usize,
    batch: &mut Vec<(K, u32)>,
) -> Result<()> {
    if batch.is_empty() {
        return Ok(());
    }
    match sink {
        Stage2Sink::Sharded(pool_mtx) => {
            let mut pool = pool_mtx
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            pool.push_entries(k, batch)?;
        }
        Stage2Sink::InMemory(buckets_mtx) => {
            let mut buckets = buckets_mtx
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            for &(key, count) in batch.iter() {
                let b = key.bucket_of(k, BUCKET_BITS);
                buckets[b].push((key, count));
            }
        }
    }
    batch.clear();
    Ok(())
}

/// Reusable per-worker scratch buffers for Stage 2 partition counting.
struct Stage2WorkerScratch<K: KmerKey> {
    keys: Vec<K>,
    radix_scratch: Vec<K>,
    emit_batch: Vec<(K, u32)>,
    read_buf: Vec<u8>,
}

impl<K: KmerKey> Stage2WorkerScratch<K> {
    fn new() -> Self {
        Self {
            keys: Vec::new(),
            radix_scratch: Vec::new(),
            emit_batch: Vec::with_capacity(16_384),
            read_buf: vec![0u8; 64 * 1024],
        }
    }
}

/// Reads packed super-k-mers sequentially from indexed chunks of the shared
/// Stage 1 anonymous spill file followed by any residual in-memory buffer.
struct PartitionStream<'a> {
    spill_file: Option<&'a File>,
    chunks: Vec<(u64, u64)>,
    chunk_idx: usize,
    chunk_pos: u64,
    chunk_rem: u64,
    read_buf: &'a mut [u8],
    buf_pos: usize,
    buf_len: usize,
    mem: Vec<u8>,
    mem_pos: usize,
}

impl<'a> PartitionStream<'a> {
    fn new(
        spill_file: Option<&'a File>,
        chunks: Vec<(u64, u64)>,
        mem: Vec<u8>,
        read_buf: &'a mut [u8],
    ) -> Self {
        Self {
            spill_file,
            chunks,
            chunk_idx: 0,
            chunk_pos: 0,
            chunk_rem: 0,
            read_buf,
            buf_pos: 0,
            buf_len: 0,
            mem,
            mem_pos: 0,
        }
    }

    fn refill_spill_buf(&mut self) -> Result<bool> {
        let Some(file) = self.spill_file else {
            return Ok(false);
        };
        while self.chunk_rem == 0 {
            if self.chunk_idx >= self.chunks.len() {
                return Ok(false);
            }
            let (off, len) = self.chunks[self.chunk_idx];
            self.chunk_idx += 1;
            self.chunk_pos = off;
            self.chunk_rem = len;
        }
        let take = self.chunk_rem.min(self.read_buf.len() as u64) as usize;
        file.read_exact_at(&mut self.read_buf[..take], self.chunk_pos)
            .context("read packed Stage 1 spill chunk")?;
        self.chunk_pos += take as u64;
        self.chunk_rem -= take as u64;
        self.buf_pos = 0;
        self.buf_len = take;
        Ok(true)
    }

    fn read_spill_byte(&mut self) -> Result<Option<u8>> {
        if self.buf_pos == self.buf_len && !self.refill_spill_buf()? {
            return Ok(None);
        }
        let b = self.read_buf[self.buf_pos];
        self.buf_pos += 1;
        Ok(Some(b))
    }

    fn read_spill_exact(&mut self, mut dst: &mut [u8]) -> Result<()> {
        while !dst.is_empty() {
            if self.buf_pos == self.buf_len {
                ensure!(
                    self.refill_spill_buf()?,
                    "truncated super-k-mer partition spill chunk"
                );
            }
            let avail = self.buf_len - self.buf_pos;
            let take = avail.min(dst.len());
            dst[..take].copy_from_slice(&self.read_buf[self.buf_pos..self.buf_pos + take]);
            self.buf_pos += take;
            dst = &mut dst[take..];
        }
        Ok(())
    }

    /// Reads the next packed super-k-mer into `packed_buf`, returning `Ok(Some(sk_len))`
    /// or `Ok(None)` at EOF.
    fn next_superkmer(&mut self, k: usize, packed_buf: &mut [u8; 64]) -> Result<Option<usize>> {
        if let Some(len_byte) = self.read_spill_byte()? {
            let sk_len = len_byte as usize;
            ensure!(sk_len >= k, "corrupt super-k-mer length {sk_len} < k={k}");
            let nbytes = sk_len.div_ceil(4);
            self.read_spill_exact(&mut packed_buf[..nbytes])?;
            return Ok(Some(sk_len));
        }
        if self.mem_pos < self.mem.len() {
            let sk_len = self.mem[self.mem_pos] as usize;
            self.mem_pos += 1;
            let nbytes = sk_len.div_ceil(4);
            ensure!(
                sk_len >= k && self.mem_pos + nbytes <= self.mem.len(),
                "corrupt in-memory super-k-mer partition buffer"
            );
            packed_buf[..nbytes].copy_from_slice(&self.mem[self.mem_pos..self.mem_pos + nbytes]);
            self.mem_pos += nbytes;
            return Ok(Some(sk_len));
        }
        Ok(None)
    }
}

/// Pending sub-run produced while chunking a skewed Stage 2 partition, either
/// in RAM or packed into the partition's single anonymous sub-run spill file.
enum SubRunSpec<K: KmerKey> {
    Mem(Vec<(K, u64)>),
    Disk { offset: u64, len: u64 },
}

/// Streaming reader over one sorted `(K, u64)` sub-run (either in-memory or a
/// byte range within the partition's single shared anonymous sub-run `File`).
enum SubRunReader<K: KmerKey> {
    Mem {
        data: Vec<(K, u64)>,
        pos: usize,
    },
    Disk {
        pos: u64,
        end: u64,
        buf: Vec<u8>,
        buf_pos: usize,
        buf_len: usize,
        buf_cap: usize,
    },
}

impl<K: KmerKey> SubRunReader<K> {
    fn from_spec(spec: SubRunSpec<K>, disk_buf_cap: usize) -> Self {
        match spec {
            SubRunSpec::Mem(data) => Self::Mem { data, pos: 0 },
            SubRunSpec::Disk { offset, len } => Self::Disk {
                pos: offset,
                end: offset + len,
                buf: Vec::new(),
                buf_pos: 0,
                buf_len: 0,
                buf_cap: disk_buf_cap,
            },
        }
    }

    fn next_pair(&mut self, spill_file: Option<&File>) -> Result<Option<(K, u64)>> {
        match self {
            Self::Mem { data, pos } => {
                if *pos < data.len() {
                    let item = data[*pos];
                    *pos += 1;
                    Ok(Some(item))
                } else {
                    Ok(None)
                }
            }
            Self::Disk {
                pos,
                end,
                buf,
                buf_pos,
                buf_len,
                buf_cap,
            } => {
                let entry_len = K::WIDTH_BYTES + 8;
                if *buf_pos == *buf_len {
                    if *pos >= *end {
                        buf.clear();
                        buf.shrink_to_fit();
                        return Ok(None);
                    }
                    let file = spill_file.context("missing sub-run spill file handle")?;
                    let rem = *end - *pos;
                    let take = rem.min(*buf_cap as u64) as usize;
                    ensure!(
                        take >= entry_len && take.is_multiple_of(entry_len),
                        "truncated sub-run spill range"
                    );
                    if buf.len() < take {
                        buf.resize(take, 0);
                    }
                    file.read_exact_at(&mut buf[..take], *pos)
                        .context("read packed sub-run spill range")?;
                    *pos += take as u64;
                    *buf_pos = 0;
                    *buf_len = take;
                }
                let rec = &buf[*buf_pos..*buf_pos + entry_len];
                *buf_pos += entry_len;
                let key = decode_le_key::<K>(&rec[..K::WIDTH_BYTES]);
                let count = u64::from_le_bytes(rec[K::WIDTH_BYTES..entry_len].try_into().unwrap());
                Ok(Some((key, count)))
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn merge_subruns_to_sink<K: KmerKey>(
    sub_runs: &mut [SubRunReader<K>],
    subrun_file: Option<&File>,
    k: usize,
    min_count: u32,
    max_count: Option<u32>,
    allow_saturation: bool,
    stats: &mut PartitionStats,
    emit_batch: &mut Vec<(K, u32)>,
    sink: &Stage2Sink<K>,
) -> Result<()> {
    let mut heap: BinaryHeap<Reverse<(K, usize, u64)>> = BinaryHeap::new();
    for (r_idx, sr) in sub_runs.iter_mut().enumerate() {
        if let Some((key, count)) = sr.next_pair(subrun_file)? {
            heap.push(Reverse((key, r_idx, count)));
        }
    }
    while let Some(Reverse((key, r_idx, first_count))) = heap.pop() {
        let mut total = first_count;
        if let Some((nk, nc)) = sub_runs[r_idx].next_pair(subrun_file)? {
            heap.push(Reverse((nk, r_idx, nc)));
        }
        while let Some(&Reverse((peek_key, _, _))) = heap.peek() {
            if peek_key != key {
                break;
            }
            let Reverse((_, nr, nc_val)) = heap.pop().unwrap();
            total = total
                .checked_add(nc_val)
                .context("k-mer occurrence count overflowed u64")?;
            if let Some((nk, nc)) = sub_runs[nr].next_pair(subrun_file)? {
                heap.push(Reverse((nk, nr, nc)));
            }
        }
        record_counted_kmer(
            key,
            total,
            min_count,
            max_count,
            allow_saturation,
            stats,
            emit_batch,
        )?;
        if emit_batch.len() >= 16_384 {
            push_batch_to_sink(sink, k, emit_batch)?;
        }
    }
    push_batch_to_sink(sink, k, emit_batch)?;
    Ok(())
}

#[inline]
fn decode_le_key<K: KmerKey>(bytes: &[u8]) -> K {
    if K::WIDTH_BYTES == 8 {
        let v = u64::from_le_bytes(bytes[..8].try_into().unwrap());
        K::from_u128(v as u128)
    } else {
        let v = u128::from_le_bytes(bytes[..16].try_into().unwrap());
        K::from_u128(v)
    }
}

#[allow(clippy::too_many_arguments)]
fn process_partition_bounded<K: SortableKmerKey>(
    space: &K::Space,
    k: usize,
    min_count: u32,
    max_count: Option<u32>,
    allow_saturation: bool,
    max_keys_per_chunk: usize,
    subrun_mem_cap_bytes: usize,
    allow_subrun_spill: bool,
    tmp_base: Option<&Path>,
    stage1_spill_file: Option<&File>,
    part_chunks: Vec<(u64, u64)>,
    mem_buf: Vec<u8>,
    worker: &mut Stage2WorkerScratch<K>,
    sink: &Stage2Sink<K>,
) -> Result<PartitionStats> {
    let mut stream = PartitionStream::new(
        stage1_spill_file,
        part_chunks,
        mem_buf,
        &mut worker.read_buf,
    );
    let mut stats = PartitionStats::new();
    let mut packed_buf = [0u8; 64];
    let mut sub_run_specs: Vec<SubRunSpec<K>> = Vec::new();
    let mut subrun_writer: Option<BufWriter<File>> = None;
    let mut subrun_file_pos = 0u64;
    let mut n_disk_runs = 0usize;
    let mut mem_subrun_bytes = 0usize;
    let mut reached_eof = false;

    loop {
        worker.keys.clear();
        while worker.keys.len() < max_keys_per_chunk {
            match stream.next_superkmer(k, &mut packed_buf)? {
                Some(sk_len) => {
                    let nbytes = sk_len.div_ceil(4);
                    K::for_each_mixed_in_packed_2bit(space, &packed_buf[..nbytes], sk_len, |m| {
                        worker.keys.push(m);
                    });
                }
                None => {
                    reached_eof = true;
                    break;
                }
            }
        }

        if worker.keys.is_empty() {
            break;
        }
        stats.total_occurrences += worker.keys.len() as u64;
        K::sort_keys(&mut worker.keys, &mut worker.radix_scratch);

        if reached_eof && sub_run_specs.is_empty() {
            let mut i = 0usize;
            while i < worker.keys.len() {
                let key = worker.keys[i];
                let mut j = i + 1;
                while j < worker.keys.len() && worker.keys[j] == key {
                    j += 1;
                }
                let raw_count = (j - i) as u64;
                record_counted_kmer(
                    key,
                    raw_count,
                    min_count,
                    max_count,
                    allow_saturation,
                    &mut stats,
                    &mut worker.emit_batch,
                )?;
                if worker.emit_batch.len() >= 16_384 {
                    push_batch_to_sink(sink, k, &mut worker.emit_batch)?;
                }
                i = j;
            }
            push_batch_to_sink(sink, k, &mut worker.emit_batch)?;
            break;
        }

        let mut collapsed: Vec<(K, u64)> = Vec::new();
        let mut i = 0usize;
        while i < worker.keys.len() {
            let key = worker.keys[i];
            let mut j = i + 1;
            while j < worker.keys.len() && worker.keys[j] == key {
                j += 1;
            }
            collapsed.push((key, (j - i) as u64));
            i = j;
        }
        let run_bytes = collapsed.len() * std::mem::size_of::<(K, u64)>();
        if allow_subrun_spill && mem_subrun_bytes + run_bytes > subrun_mem_cap_bytes {
            if subrun_writer.is_none() {
                let f = create_anonymous_spill_file(tmp_base, "stage2_subruns")?;
                subrun_writer = Some(BufWriter::with_capacity(64 * 1024, f));
            }
            let w = subrun_writer.as_mut().unwrap();
            let offset = subrun_file_pos;
            let entry_len = (K::WIDTH_BYTES + 8) as u64;
            let byte_len = (collapsed.len() as u64)
                .checked_mul(entry_len)
                .context("sub-run byte length overflow")?;
            for &(key, count) in &collapsed {
                key.with_le_bytes(|kb| w.write_all(kb))?;
                w.write_all(&count.to_le_bytes())?;
            }
            subrun_file_pos = subrun_file_pos
                .checked_add(byte_len)
                .context("sub-run spill offset overflow")?;
            drop(collapsed);
            n_disk_runs += 1;
            sub_run_specs.push(SubRunSpec::Disk {
                offset,
                len: byte_len,
            });
        } else {
            mem_subrun_bytes += run_bytes;
            sub_run_specs.push(SubRunSpec::Mem(collapsed));
        }

        if reached_eof {
            break;
        }
    }

    worker.keys.clear();
    worker.radix_scratch.clear();
    if worker.keys.capacity() > max_keys_per_chunk.saturating_mul(2) {
        worker.keys = Vec::new();
    }
    if worker.radix_scratch.capacity() > max_keys_per_chunk.saturating_mul(2) {
        worker.radix_scratch = Vec::new();
    }

    if !sub_run_specs.is_empty() {
        let subrun_file = match subrun_writer.take() {
            Some(mut w) => {
                w.flush()?;
                Some(w.into_inner().map_err(|e| e.into_error())?)
            }
            None => None,
        };
        let entry_len = K::WIDTH_BYTES + 8;
        let disk_buf_cap = if n_disk_runs == 0 {
            0
        } else {
            let raw = (subrun_mem_cap_bytes / (2 * n_disk_runs)).clamp(4096, 32 * 1024);
            (raw / entry_len).max(1) * entry_len
        };
        let mut readers: Vec<SubRunReader<K>> = sub_run_specs
            .into_iter()
            .map(|spec| SubRunReader::from_spec(spec, disk_buf_cap))
            .collect();
        merge_subruns_to_sink(
            &mut readers,
            subrun_file.as_ref(),
            k,
            min_count,
            max_count,
            allow_saturation,
            &mut stats,
            &mut worker.emit_batch,
            sink,
        )?;
    }

    Ok(stats)
}

#[inline]
fn record_counted_kmer<K: KmerKey>(
    key: K,
    raw_count: u64,
    min_count: u32,
    max_count: Option<u32>,
    allow_saturation: bool,
    stats: &mut PartitionStats,
    emit_batch: &mut Vec<(K, u32)>,
) -> Result<()> {
    #[cfg(test)]
    let raw_count = raw_count.saturating_add(RAW_COUNT_ADD_HOOK.with(std::cell::Cell::get));
    let (count, saturated) = finalize_u32_count(raw_count, allow_saturation)?;
    stats.distinct_total += 1;
    if count > stats.max_obs {
        stats.max_obs = count;
    }
    if saturated {
        stats.saturated_total += 1;
    }
    *stats.hist_counts.entry(count).or_insert(0) += 1;

    let keep = count >= min_count && max_count.is_none_or(|mc| count <= mc);
    if keep {
        stats.distinct_retained += 1;
        if count > stats.max_retained {
            stats.max_retained = count;
        }
        if count != 1 {
            stats.all_retained_one = false;
        }
        if saturated {
            stats.saturated_retained += 1;
        }
        emit_batch.push((key, count));
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Stage 3: Streaming verified .grk and .ktab writers (O(1) bucket RAM)
// ---------------------------------------------------------------------------

static PART_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Creates a fresh per-run staging file next to `target` opened read-write with
/// `O_CREAT | O_EXCL | O_NOFOLLOW` (`0o600` on Unix), retrying on
/// `AlreadyExists` and never deleting an existing file.
fn create_unique_rw_part(target: &Path) -> Result<(PathBuf, File)> {
    let pid = std::process::id();
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    for _ in 0..4096 {
        let seq = PART_COUNTER.fetch_add(1, Ordering::Relaxed);
        let part = confine::suffixed(target, &format!(".part.{pid}.{nanos}.{seq}"));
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
        "could not allocate unique staging file for {}",
        target.display()
    )
}

/// RAII cleanup guard for a unique per-run `<target>.part.<pid>.<nanos>.<seq>`
/// staging file.
///
/// Captures the `(dev, ino)` identity of the freshly created regular staging
/// file and removes only that file on drop unless disarmed after a successful
/// atomic rename. On drop, re-checks `symlink_metadata` so a symlink or a file
/// replaced before the check is not unlinked.
struct PartFileGuard {
    part: PathBuf,
    dev_ino: (u64, u64),
    armed: bool,
}

impl PartFileGuard {
    fn create_rw(target: &Path) -> Result<(File, Self)> {
        let (part, file) = create_unique_rw_part(target)?;
        let meta = match file.metadata() {
            Ok(m) => m,
            Err(e) => {
                let _ = fs::remove_file(&part);
                return Err(e).with_context(|| format!("inspect {}", part.display()));
            }
        };
        let guard = Self {
            part,
            dev_ino: (meta.dev(), meta.ino()),
            armed: true,
        };
        Ok((file, guard))
    }

    #[cfg(test)]
    fn path(&self) -> &Path {
        &self.part
    }

    fn finish_into(mut self, target: &Path) -> Result<()> {
        confine::replace_with(&self.part, target)?;
        self.armed = false;
        Ok(())
    }
}

impl Drop for PartFileGuard {
    fn drop(&mut self) {
        if !self.armed {
            return;
        }
        if let Ok(meta) = fs::symlink_metadata(&self.part)
            && meta.file_type().is_file()
            && (meta.dev(), meta.ino()) == self.dev_ino
        {
            let _ = fs::remove_file(&self.part);
        }
    }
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
    writer: Option<BufWriter<File>>,
    part_guard: Option<PartFileGuard>,
    name: String,
    k: usize,
    modality: InputModality,
    offsets: [u64; BUCKETS + 1],
    bucket_counts: [u32; BUCKETS],
    cur_offset: u64,
}

impl StreamingGrkWriter {
    fn create(path: &Path, name: &str, k: usize, modality: InputModality) -> Result<Self> {
        ensure!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
        let _ = u32::try_from(name.len()).context("sample name exceeds u32 length")?;
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }
        confine::regular_or_absent(path)?;
        let (file, part_guard) = PartFileGuard::create_rw(path)?;
        let mut writer = BufWriter::with_capacity(128 * 1024, file);
        let table_len = ((BUCKETS + 1) as u64)
            .checked_mul(8)
            .and_then(|v| v.checked_add((BUCKETS as u64).checked_mul(4)?))
            .context("grk table length overflow")?;
        let data_start = (GRK_HEADER_LEN as u64)
            .checked_add(name.len() as u64)
            .and_then(|v| v.checked_add(table_len))
            .context("grk header length overflow")?;
        writer.seek(SeekFrom::Start(data_start))?;
        Ok(Self {
            target: path.to_path_buf(),
            writer: Some(writer),
            part_guard: Some(part_guard),
            name: name.to_string(),
            k,
            modality,
            offsets: [0u64; BUCKETS + 1],
            bucket_counts: [0u32; BUCKETS],
            cur_offset: 0,
        })
    }

    fn begin_bucket(&mut self, bucket: usize, count: u32) {
        self.offsets[bucket] = self.cur_offset;
        self.bucket_counts[bucket] = count;
    }

    fn write_key_chunk(&mut self, key_chunk: &[u8]) -> Result<()> {
        if !key_chunk.is_empty() {
            self.writer.as_mut().unwrap().write_all(key_chunk)?;
            self.cur_offset = self
                .cur_offset
                .checked_add(key_chunk.len() as u64)
                .context("grk payload offset overflow")?;
        }
        Ok(())
    }

    fn write_bucket(&mut self, bucket: usize, count: u32, key_payload: &[u8]) -> Result<()> {
        self.begin_bucket(bucket, count);
        self.write_key_chunk(key_payload)
    }

    fn finish(mut self) -> Result<()> {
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

        let w = self.writer.as_mut().unwrap();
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

        let digest = hash_file_excluding_slot(w.get_ref(), GRK_DIGEST_START, GRK_DIGEST_END)?;
        w.seek(SeekFrom::Start(GRK_DIGEST_START as u64))?;
        w.write_all(&digest)?;
        w.flush()?;
        drop(self.writer.take());

        self.part_guard
            .take()
            .expect("grk part guard present")
            .finish_into(&self.target)
    }
}

impl Drop for StreamingGrkWriter {
    fn drop(&mut self) {
        self.writer = None;
        self.part_guard = None;
    }
}

struct StreamingKtabWriter {
    target: PathBuf,
    writer: Option<BufWriter<File>>,
    counts_tmp_writer: Option<BufWriter<File>>,
    part_guard: Option<PartFileGuard>,
    counts_mem_buf: Vec<u8>,
    name: String,
    k: usize,
    modality: InputModality,
    min_count: u32,
    max_count_observed: u32,
    saturated_counts: u64,
    presence_only: bool,
    key_offsets: [u64; BUCKETS + 1],
    count_offsets: [u64; BUCKETS + 1],
    bucket_counts: [u32; BUCKETS],
    cur_key_offset: u64,
    cur_count_offset: u64,
}

impl StreamingKtabWriter {
    #[allow(clippy::too_many_arguments)]
    fn create(
        path: &Path,
        name: &str,
        k: usize,
        modality: InputModality,
        min_count: u32,
        max_count_observed: u32,
        saturated_counts: u64,
        presence_only: bool,
        spill_counts_tmp_base: Option<Option<&Path>>,
    ) -> Result<Self> {
        ensure!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
        let _ = u32::try_from(name.len()).context("sample name exceeds u32 length")?;
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)?;
        }
        confine::regular_or_absent(path)?;
        let (file, part_guard) = PartFileGuard::create_rw(path)?;
        let mut writer = BufWriter::with_capacity(128 * 1024, file);
        let table_len = ((BUCKETS + 1) as u64)
            .checked_mul(16)
            .and_then(|v| v.checked_add((BUCKETS as u64).checked_mul(4)?))
            .context("ktab table length overflow")?;
        let key_data_start = (KTAB_HEADER_LEN as u64)
            .checked_add(name.len() as u64)
            .and_then(|v| v.checked_add(table_len))
            .context("ktab header length overflow")?;
        writer.seek(SeekFrom::Start(key_data_start))?;

        let counts_tmp_writer = if !presence_only {
            if let Some(tmp_base) = spill_counts_tmp_base {
                let f = create_anonymous_spill_file(tmp_base, "stage3_counts")?;
                Some(BufWriter::with_capacity(64 * 1024, f))
            } else {
                None
            }
        } else {
            None
        };

        Ok(Self {
            target: path.to_path_buf(),
            writer: Some(writer),
            counts_tmp_writer,
            part_guard: Some(part_guard),
            counts_mem_buf: Vec::new(),
            name: name.to_string(),
            k,
            modality,
            min_count,
            max_count_observed,
            saturated_counts,
            presence_only,
            key_offsets: [0u64; BUCKETS + 1],
            count_offsets: [0u64; BUCKETS + 1],
            bucket_counts: [0u32; BUCKETS],
            cur_key_offset: 0,
            cur_count_offset: 0,
        })
    }

    fn begin_bucket(&mut self, bucket: usize, count: u32) {
        self.key_offsets[bucket] = self.cur_key_offset;
        self.bucket_counts[bucket] = count;
        if !self.presence_only {
            self.count_offsets[bucket] = self.cur_count_offset;
        }
    }

    fn write_key_chunk(&mut self, key_chunk: &[u8]) -> Result<()> {
        if !key_chunk.is_empty() {
            self.writer.as_mut().unwrap().write_all(key_chunk)?;
            self.cur_key_offset = self
                .cur_key_offset
                .checked_add(key_chunk.len() as u64)
                .context("ktab key offset overflow")?;
        }
        Ok(())
    }

    fn write_count_chunk(&mut self, count_chunk: &[u8]) -> Result<()> {
        if !self.presence_only && !count_chunk.is_empty() {
            if let Some(ref mut cw) = self.counts_tmp_writer {
                cw.write_all(count_chunk)?;
            } else {
                self.counts_mem_buf.extend_from_slice(count_chunk);
            }
            self.cur_count_offset = self
                .cur_count_offset
                .checked_add(count_chunk.len() as u64)
                .context("ktab count offset overflow")?;
        }
        Ok(())
    }

    fn write_bucket(
        &mut self,
        bucket: usize,
        count: u32,
        key_payload: &[u8],
        count_payload: &[u8],
    ) -> Result<()> {
        self.begin_bucket(bucket, count);
        self.write_key_chunk(key_payload)?;
        self.write_count_chunk(count_payload)
    }

    fn finish(mut self) -> Result<()> {
        self.key_offsets[BUCKETS] = self.cur_key_offset;
        if !self.presence_only {
            self.count_offsets[BUCKETS] = self.cur_count_offset;
        }
        let n_kmers = self
            .bucket_counts
            .iter()
            .try_fold(0u64, |acc, &c| acc.checked_add(c as u64))
            .context("ktab n_kmers overflow")?;
        ensure!(
            self.saturated_counts <= n_kmers,
            "saturated_counts {} exceeds n_kmers {n_kmers}",
            self.saturated_counts
        );

        let w = self.writer.as_mut().unwrap();
        if !self.presence_only {
            if let Some(mut cw) = self.counts_tmp_writer.take() {
                cw.flush()?;
                let mut cf = cw.into_inner().map_err(|e| e.into_error())?;
                cf.seek(SeekFrom::Start(0))?;
                std::io::copy(&mut cf, w)?;
                drop(cf);
            } else if !self.counts_mem_buf.is_empty() {
                w.write_all(&self.counts_mem_buf)?;
                self.counts_mem_buf.clear();
                self.counts_mem_buf.shrink_to_fit();
            }
        }

        let name_len = u32::try_from(self.name.len()).context("sample name exceeds u32")?;
        let key_width: u8 = if self.k <= MAX_K_U64 { 8 } else { 16 };
        let mut flags: u8 = 0;
        if self.presence_only {
            flags |= FLAG_PRESENCE_ONLY;
        }
        if self.saturated_counts > 0 {
            flags |= FLAG_SATURATED_COUNTS;
        }

        let mut prefix = [0u8; KTAB_DIGEST_START];
        prefix[0..8].copy_from_slice(MAGIC_KTAB);
        prefix[8] = self.k as u8;
        prefix[9] = BUCKET_BITS as u8;
        prefix[10] = key_width;
        prefix[11] = flags;
        prefix[12] = self.modality.as_byte();
        prefix[16..20].copy_from_slice(&self.min_count.to_le_bytes());
        prefix[20..24].copy_from_slice(&self.max_count_observed.to_le_bytes());
        prefix[24..32].copy_from_slice(&n_kmers.to_le_bytes());
        prefix[32..40].copy_from_slice(&self.saturated_counts.to_le_bytes());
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

        let digest = hash_file_excluding_slot(w.get_ref(), KTAB_DIGEST_START, KTAB_DIGEST_END)?;
        w.seek(SeekFrom::Start(KTAB_DIGEST_START as u64))?;
        w.write_all(&digest)?;
        w.flush()?;
        drop(self.writer.take());
        self.counts_tmp_writer = None;

        self.part_guard
            .take()
            .expect("ktab part guard present")
            .finish_into(&self.target)
    }
}

impl Drop for StreamingKtabWriter {
    fn drop(&mut self) {
        self.writer = None;
        self.counts_tmp_writer = None;
        self.part_guard = None;
    }
}

/// Working-memory budget for Stage 3 super-bucket loading, sorting, and
/// streaming Golomb-Rice / count encoding.
#[inline]
fn stage3_memory_budget(budget_bytes: usize) -> usize {
    #[cfg(test)]
    if let Some(override_bytes) = STAGE3_BUDGET_OVERRIDE_HOOK.with(std::cell::Cell::get) {
        return override_bytes.max(1024);
    }
    (budget_bytes / 3).max(256 * 1024)
}

#[inline]
fn stage3_merge_fanin() -> usize {
    #[cfg(test)]
    if let Some(override_fanin) = STAGE3_FANIN_OVERRIDE_HOOK.with(std::cell::Cell::get) {
        return override_fanin.max(2);
    }
    MAX_STAGE3_MERGE_FANIN
}

/// Conservative working-memory estimate for loading a full super-bucket (4
/// output buckets) plus encoding scratch buffers in RAM at once.
#[inline]
fn est_stage3_superbucket_mem_bytes<K: KmerKey>(sb_entries: u64) -> u64 {
    let per_entry = (std::mem::size_of::<(K, u32)>() + std::mem::size_of::<K>() + 8) as u64;
    sb_entries.saturating_mul(per_entry)
}

/// Computes Stage 3 sort-task concurrency as
/// `min(effective_workers, buckets_to_sort, 4)` (1 when `max_workers <= 1`,
/// `buckets_to_sort <= 1`, or `total_entries < 4096`), where
/// `buckets_to_sort` is the number of buckets with 2 keys or more and
/// `4 = BUCKETS_PER_SUPER` is the number of output buckets per super-bucket.
///
/// Because `effective_workers` returns `1` for `--max-memory-mb <= 96`,
/// `min(RAYON_NUM_THREADS, 2)` for `97..=192`, `min(RAYON_NUM_THREADS, 4)` for
/// `193..=384`, and `RAYON_NUM_THREADS` for `>= 385`, Stage 3 runs 1 sequential
/// worker on the calling thread for `<= 96 MiB`, at most 2 workers for
/// `97..=192 MiB`, and at most `min(RAYON_NUM_THREADS, 4)` workers for
/// `>= 193 MiB`, without oversubscribing Rayon's worker budget.
#[inline]
fn stage3_sort_workers(max_workers: usize, buckets_to_sort: usize, total_entries: usize) -> usize {
    if max_workers <= 1 || buckets_to_sort <= 1 || total_entries < 4096 {
        return 1;
    }
    max_workers.min(buckets_to_sort).min(BUCKETS_PER_SUPER)
}

fn sort_sub_buckets_with_cap<K: KmerKey, F>(
    sub_buckets: &mut [Vec<(K, u32)>],
    worker_cap: usize,
    sort_fn: F,
) where
    F: Fn(&mut Vec<(K, u32)>) + Sync,
{
    let w = worker_cap.min(sub_buckets.len());
    if w <= 1 {
        for entries in sub_buckets {
            sort_fn(entries);
        }
        return;
    }
    let slots: Vec<Mutex<Vec<(K, u32)>>> = sub_buckets
        .iter_mut()
        .map(|v| Mutex::new(std::mem::take(v)))
        .collect();
    let next_idx = AtomicUsize::new(0);
    (0..w).into_par_iter().for_each(|_| {
        loop {
            let idx = next_idx.fetch_add(1, Ordering::Relaxed);
            if idx >= slots.len() {
                break;
            }
            let mut guard = slots[idx]
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            sort_fn(&mut guard);
        }
    });
    for (dst, slot) in sub_buckets.iter_mut().zip(slots) {
        *dst = slot
            .into_inner()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
    }
}

fn sort_sub_buckets_bounded<K: KmerKey>(sub_buckets: &mut [Vec<(K, u32)>], max_workers: usize) {
    let buckets_to_sort = sub_buckets.iter().filter(|v| v.len() > 1).count();
    let total_entries: usize = sub_buckets.iter().map(Vec::len).sum();
    let w = stage3_sort_workers(max_workers, buckets_to_sort, total_entries);
    sort_sub_buckets_with_cap(sub_buckets, w, |entries| {
        entries.sort_unstable_by_key(|&(key, _)| key);
    });
}

/// Streams `(rel_bucket, key, count)` entries from all packed chunks belonging
/// to super-bucket `sb`, validating chunk alignment, 64 KiB carry-over across
/// refills, and bucket membership within `sb`.
fn stream_shard_superbucket<K: KmerKey, F>(
    shard_file: &File,
    chunks: &[(u64, u64)],
    k: usize,
    sb: usize,
    shard_read_buf: &mut [u8],
    mut on_entry: F,
) -> Result<()>
where
    F: FnMut(usize, K, u32) -> Result<()>,
{
    let entry_bytes = K::WIDTH_BYTES + 4;
    let base_bucket = sb * BUCKETS_PER_SUPER;
    for &(chunk_off, chunk_len) in chunks {
        ensure!(
            chunk_len.is_multiple_of(entry_bytes as u64),
            "truncated output shard chunk in super-bucket {sb}"
        );
        let mut pos = chunk_off;
        let end = chunk_off
            .checked_add(chunk_len)
            .context("output shard chunk offset overflow")?;
        let mut carry = [0u8; 20];
        let mut carry_len = 0usize;
        while pos < end {
            let take = (end - pos).min(shard_read_buf.len() as u64) as usize;
            shard_file
                .read_exact_at(&mut shard_read_buf[..take], pos)
                .with_context(|| format!("read output shard super-bucket {sb}"))?;
            pos += take as u64;
            let mut slice = &shard_read_buf[..take];
            if carry_len > 0 {
                let need = entry_bytes - carry_len;
                let fill = need.min(slice.len());
                carry[carry_len..carry_len + fill].copy_from_slice(&slice[..fill]);
                carry_len += fill;
                slice = &slice[fill..];
                if carry_len == entry_bytes {
                    let key = decode_le_key::<K>(&carry[..K::WIDTH_BYTES]);
                    let count =
                        u32::from_le_bytes(carry[K::WIDTH_BYTES..entry_bytes].try_into().unwrap());
                    let bucket = key.bucket_of(k, BUCKET_BITS);
                    let rel = bucket
                        .checked_sub(base_bucket)
                        .filter(|&r| r < BUCKETS_PER_SUPER)
                        .with_context(|| {
                            format!(
                                "corrupt output shard entry: bucket {bucket} outside super-bucket {sb}"
                            )
                        })?;
                    on_entry(rel, key, count)?;
                    carry_len = 0;
                }
            }
            let full_len = (slice.len() / entry_bytes) * entry_bytes;
            let mut off = 0usize;
            while off < full_len {
                let rec = &slice[off..off + entry_bytes];
                let key = decode_le_key::<K>(&rec[..K::WIDTH_BYTES]);
                let count =
                    u32::from_le_bytes(rec[K::WIDTH_BYTES..entry_bytes].try_into().unwrap());
                let bucket = key.bucket_of(k, BUCKET_BITS);
                let rel = bucket
                    .checked_sub(base_bucket)
                    .filter(|&r| r < BUCKETS_PER_SUPER)
                    .with_context(|| {
                        format!(
                            "corrupt output shard entry: bucket {bucket} outside super-bucket {sb}"
                        )
                    })?;
                on_entry(rel, key, count)?;
                off += entry_bytes;
            }
            let rem = &slice[full_len..];
            if !rem.is_empty() {
                carry[..rem.len()].copy_from_slice(rem);
                carry_len = rem.len();
            }
        }
        ensure!(
            carry_len == 0,
            "truncated output shard chunk in super-bucket {sb}"
        );
    }
    Ok(())
}

struct Stage3OutputState {
    primary_ktab: Option<StreamingKtabWriter>,
    primary_grk: Option<StreamingGrkWriter>,
    sidecar_grk: Option<StreamingGrkWriter>,
    fnv: Fnv,
    keys_sha: Sha256Context,
    counts_sha: Sha256Context,
    sketch_hex: Vec<String>,
    sketch_size: usize,
    presence_only: bool,
}

impl Stage3OutputState {
    #[inline]
    fn record_hash_and_sketch<K: KmerKey>(&mut self, key: K, count: u32) {
        key.with_le_bytes(|kb| {
            self.fnv.bytes(kb);
            self.keys_sha.update(kb);
            self.counts_sha.update(kb);
        });
        self.counts_sha.update(&count.to_le_bytes());
        if self.sketch_hex.len() < self.sketch_size {
            self.sketch_hex.push(key.to_hex());
        }
    }

    fn begin_bucket(&mut self, bucket: usize, count: u32) {
        if let Some(ref mut kw) = self.primary_ktab {
            kw.begin_bucket(bucket, count);
        }
        if let Some(ref mut gw) = self.primary_grk {
            gw.begin_bucket(bucket, count);
        }
        if let Some(ref mut sg) = self.sidecar_grk {
            sg.begin_bucket(bucket, count);
        }
    }

    fn write_key_chunk(&mut self, chunk: &[u8]) -> Result<()> {
        if let Some(ref mut kw) = self.primary_ktab {
            kw.write_key_chunk(chunk)?;
        }
        if let Some(ref mut gw) = self.primary_grk {
            gw.write_key_chunk(chunk)?;
        }
        if let Some(ref mut sg) = self.sidecar_grk {
            sg.write_key_chunk(chunk)?;
        }
        Ok(())
    }

    fn write_count_chunk(&mut self, chunk: &[u8]) -> Result<()> {
        if let Some(ref mut kw) = self.primary_ktab {
            kw.write_count_chunk(chunk)?;
        }
        Ok(())
    }

    fn write_bucket(
        &mut self,
        bucket: usize,
        count: u32,
        key_payload: &[u8],
        count_payload: &[u8],
    ) -> Result<()> {
        if let Some(ref mut kw) = self.primary_ktab {
            kw.write_bucket(bucket, count, key_payload, count_payload)?;
        }
        if let Some(ref mut gw) = self.primary_grk {
            gw.write_bucket(bucket, count, key_payload)?;
        }
        if let Some(ref mut sg) = self.sidecar_grk {
            sg.write_bucket(bucket, count, key_payload)?;
        }
        Ok(())
    }

    fn finish(self) -> Result<(Fnv, Sha256Context, Sha256Context, Vec<String>)> {
        if let Some(kw) = self.primary_ktab {
            kw.finish()?;
        }
        if let Some(gw) = self.primary_grk {
            gw.finish()?;
        }
        if let Some(sg) = self.sidecar_grk {
            sg.finish()?;
        }
        Ok((self.fnv, self.keys_sha, self.counts_sha, self.sketch_hex))
    }
}

/// Metadata for one sorted `(K, u32)` run packed into a Stage 3 anonymous
/// external-sort file.
#[derive(Clone, Copy, Debug)]
struct Stage3RunMeta<K: KmerKey> {
    offset: u64,
    len_bytes: u64,
    n_entries: u64,
    last_key: K,
}

#[inline]
fn stage3_run_read_buf_cap<K: KmerKey>(stage3_mem_budget: usize, n_runs: usize) -> usize {
    let entry_bytes = K::WIDTH_BYTES + 4;
    let raw = (stage3_mem_budget / (4 * n_runs.max(1))).clamp(entry_bytes * 16, 32 * 1024);
    (raw / entry_bytes).max(1) * entry_bytes
}

struct Stage3RunReader<K: KmerKey> {
    pos: u64,
    end: u64,
    buf: Vec<u8>,
    buf_pos: usize,
    buf_len: usize,
    buf_cap: usize,
    _marker: std::marker::PhantomData<K>,
}

impl<K: KmerKey> Stage3RunReader<K> {
    fn new(offset: u64, len_bytes: u64, buf_cap: usize) -> Result<Self> {
        let end = offset
            .checked_add(len_bytes)
            .context("Stage 3 sorted run offset overflow")?;
        Ok(Self {
            pos: offset,
            end,
            buf: Vec::new(),
            buf_pos: 0,
            buf_len: 0,
            buf_cap,
            _marker: std::marker::PhantomData,
        })
    }

    fn next_entry(&mut self, file: &File) -> Result<Option<(K, u32)>> {
        let entry_bytes = K::WIDTH_BYTES + 4;
        if self.buf_pos == self.buf_len {
            if self.pos >= self.end {
                self.buf.clear();
                self.buf.shrink_to_fit();
                return Ok(None);
            }
            let rem = self.end - self.pos;
            let take = rem.min(self.buf_cap as u64) as usize;
            ensure!(
                take >= entry_bytes && take.is_multiple_of(entry_bytes),
                "truncated Stage 3 sorted run"
            );
            if self.buf.len() < take {
                self.buf.resize(take, 0);
            }
            file.read_exact_at(&mut self.buf[..take], self.pos)
                .context("read Stage 3 sorted run")?;
            self.pos += take as u64;
            self.buf_pos = 0;
            self.buf_len = take;
        }
        let rec = &self.buf[self.buf_pos..self.buf_pos + entry_bytes];
        self.buf_pos += entry_bytes;
        let key = decode_le_key::<K>(&rec[..K::WIDTH_BYTES]);
        let count = u32::from_le_bytes(rec[K::WIDTH_BYTES..entry_bytes].try_into().unwrap());
        Ok(Some((key, count)))
    }
}

fn merge_stage3_runs<K: KmerKey, F>(
    readers: &mut [Stage3RunReader<K>],
    runs_file: &File,
    mut on_entry: F,
) -> Result<()>
where
    F: FnMut(K, u32) -> Result<()>,
{
    let mut heap: BinaryHeap<Reverse<(K, usize, u32)>> = BinaryHeap::with_capacity(readers.len());
    for (r_idx, reader) in readers.iter_mut().enumerate() {
        if let Some((key, count)) = reader.next_entry(runs_file)? {
            heap.push(Reverse((key, r_idx, count)));
        }
    }
    while let Some(Reverse((key, r_idx, count))) = heap.pop() {
        on_entry(key, count)?;
        if let Some((nk, nc)) = readers[r_idx].next_entry(runs_file)? {
            heap.push(Reverse((nk, r_idx, nc)));
        }
    }
    Ok(())
}

/// Compacts Stage 3 sorted runs for a single output bucket in multi-pass
/// bounded-fan-in merges whenever `runs.len() > max_fanin`, releasing each
/// prior anonymous merge file as soon as the next pass completes.
fn compact_stage3_runs_if_needed<K: KmerKey>(
    bucket: usize,
    mut active_runs: Vec<Stage3RunMeta<K>>,
    initial_runs_file: &File,
    tmp_base: Option<&Path>,
    stage3_mem_budget: usize,
    max_fanin: usize,
) -> Result<(Vec<Stage3RunMeta<K>>, Option<File>)> {
    let entry_bytes = (K::WIDTH_BYTES + 4) as u64;
    let fanin = max_fanin.max(2);
    let mut owned_file: Option<File> = None;

    while active_runs.len() > fanin {
        let src_file: &File = owned_file.as_ref().unwrap_or(initial_runs_file);
        let next_file = create_anonymous_spill_file(tmp_base, "stage3_merge")?;
        let mut w = BufWriter::with_capacity(64 * 1024, next_file);
        let mut next_pos = 0u64;
        let mut next_runs = Vec::with_capacity(active_runs.len().div_ceil(fanin));

        for group in active_runs.chunks(fanin) {
            let buf_cap = stage3_run_read_buf_cap::<K>(stage3_mem_budget, group.len());
            let mut readers: Vec<Stage3RunReader<K>> = group
                .iter()
                .map(|m| Stage3RunReader::new(m.offset, m.len_bytes, buf_cap))
                .collect::<Result<Vec<_>>>()?;
            let start_off = next_pos;
            let mut merged_count = 0u64;
            let mut last_key = K::from_u128(0);
            let mut prev_key: Option<K> = None;
            merge_stage3_runs(&mut readers, src_file, |key, count| {
                if let Some(pk) = prev_key {
                    ensure!(
                        pk < key,
                        "Stage 3 bucket {bucket} has duplicate or out-of-order key during run merge"
                    );
                }
                prev_key = Some(key);
                last_key = key;
                key.with_le_bytes(|kb| w.write_all(kb))?;
                w.write_all(&count.to_le_bytes())?;
                merged_count += 1;
                Ok(())
            })?;
            let byte_len = merged_count
                .checked_mul(entry_bytes)
                .context("Stage 3 merged run byte length overflow")?;
            next_pos = next_pos
                .checked_add(byte_len)
                .context("Stage 3 merged run offset overflow")?;
            if merged_count > 0 {
                next_runs.push(Stage3RunMeta {
                    offset: start_off,
                    len_bytes: byte_len,
                    n_entries: merged_count,
                    last_key,
                });
            }
        }
        w.flush()?;
        owned_file = Some(w.into_inner().map_err(|e| e.into_error())?);
        active_runs = next_runs;
    }

    Ok((active_runs, owned_file))
}

/// LSB-first 128-bit accumulator matching `format::BitWriter` bit for bit
/// while flushing encoded chunks in bounded memory.
struct StreamingBitWriter {
    acc: u128,
    bits: u32,
}

impl StreamingBitWriter {
    fn new() -> Self {
        Self { acc: 0, bits: 0 }
    }

    #[inline]
    fn write_u64(&mut self, v: u64, n: u32, out: &mut Vec<u8>) {
        if n == 0 {
            return;
        }
        debug_assert!(n <= 64);
        let masked = if n == 64 { v } else { v & ((1u64 << n) - 1) };
        self.acc |= (masked as u128) << self.bits;
        self.bits += n;
        if self.bits >= 64 {
            out.extend_from_slice(&(self.acc as u64).to_le_bytes());
            self.acc >>= 64;
            self.bits -= 64;
        }
    }

    #[inline]
    fn write_u128(&mut self, v: u128, n: u32, out: &mut Vec<u8>) {
        if n <= 64 {
            self.write_u64(v as u64, n, out);
        } else {
            self.write_u64(v as u64, 64, out);
            self.write_u64((v >> 64) as u64, n - 64, out);
        }
    }

    #[inline]
    fn write_unary_streaming<F>(
        &mut self,
        mut q: u64,
        out: &mut Vec<u8>,
        mut flush: F,
    ) -> Result<()>
    where
        F: FnMut(&mut Vec<u8>) -> Result<()>,
    {
        while q >= 64 {
            self.write_u64(u64::MAX, 64, out);
            q -= 64;
            #[cfg(test)]
            record_stage3_peak_chunk_bytes(out.len());
            if out.len() >= STAGE3_STREAM_CHUNK_BYTES {
                flush(out)?;
            }
        }
        if q > 0 {
            self.write_u64((1u64 << q) - 1, q as u32, out);
        }
        self.write_u64(0, 1, out);
        Ok(())
    }

    fn finish(mut self, out: &mut Vec<u8>) {
        while self.bits > 0 {
            out.push(self.acc as u8);
            self.acc >>= 8;
            self.bits = self.bits.saturating_sub(8);
        }
    }
}

/// Finalizes one output bucket directly from its sorted on-disk runs via a
/// two-pass k-way merge: Pass 1 selects exact Golomb-Rice parameter `best_r`,
/// exact count encoding mode, and updates digests/sketch; Pass 2 streams
/// Golomb-Rice key and count bytes in 64 KiB chunks directly into the output
/// writers with bit-for-bit parity against `format::encode_bucket_keys` and
/// `format::encode_bucket_counts`.
#[allow(clippy::too_many_arguments)]
fn encode_stage3_bucket_streaming<K: KmerKey>(
    bucket: usize,
    k: usize,
    runs: Vec<Stage3RunMeta<K>>,
    initial_runs_file: &File,
    tmp_base: Option<&Path>,
    stage3_mem_budget: usize,
    max_fanin: usize,
    out_state: &mut Stage3OutputState,
    key_chunk_buf: &mut Vec<u8>,
    count_chunk_buf: &mut Vec<u8>,
) -> Result<()> {
    if runs.is_empty() {
        return out_state.write_bucket(bucket, 0, &[], &[]);
    }

    let (active_runs, owned_file) = compact_stage3_runs_if_needed(
        bucket,
        runs,
        initial_runs_file,
        tmp_base,
        stage3_mem_budget,
        max_fanin,
    )?;
    let runs_file: &File = owned_file.as_ref().unwrap_or(initial_runs_file);

    let total_n_u64 = active_runs
        .iter()
        .try_fold(0u64, |acc, r| acc.checked_add(r.n_entries))
        .context("Stage 3 bucket entry count overflow")?;
    if total_n_u64 == 0 {
        return out_state.write_bucket(bucket, 0, &[], &[]);
    }
    let b_count = u32::try_from(total_n_u64).context("bucket count exceeds u32")?;
    let last_key_u128 = active_runs
        .iter()
        .map(|r| r.last_key.to_u128())
        .max()
        .unwrap();

    let low_bits = 2 * k as u32 - BUCKET_BITS;
    let floor = K::bucket_floor(bucket, k, BUCKET_BITS).to_u128();
    let n = b_count as usize;
    ensure!(
        last_key_u128 >= floor,
        "Stage 3 bucket {bucket} key below bucket floor"
    );
    let span = (last_key_u128 - floor).saturating_sub((n - 1) as u128);
    let mean_ln2 = (span as f64 / n as f64) * std::f64::consts::LN_2;
    let base_r = if mean_ln2 < 1.0 {
        0u32
    } else {
        (mean_ln2.log2().round() as u32).min(low_bits)
    };
    let r_lo = base_r.saturating_sub(1);
    let r_hi = (base_r + 1).min(low_bits);
    let mut q_sums = [0u128; 3];

    let buf_cap = stage3_run_read_buf_cap::<K>(stage3_mem_budget, active_runs.len());
    let mut pass1_readers: Vec<Stage3RunReader<K>> = active_runs
        .iter()
        .map(|m| Stage3RunReader::new(m.offset, m.len_bytes, buf_cap))
        .collect::<Result<Vec<_>>>()?;

    let mut prev_key: Option<K> = None;
    let mut prev_u128 = floor;
    let mut seen = 0u64;
    let mut all_ones = true;
    let mut tiered_bytes = 0u64;
    let mut u16_bytes = 0u64;

    merge_stage3_runs(&mut pass1_readers, runs_file, |key, count| {
        if let Some(pk) = prev_key {
            ensure!(
                pk < key,
                "Stage 3 bucket {bucket} has duplicate or out-of-order key"
            );
        }
        let v = key.to_u128();
        ensure!(v >= floor, "Stage 3 bucket {bucket} key below bucket floor");
        let gap = if seen == 0 {
            v - prev_u128
        } else {
            v - prev_u128 - 1
        };
        prev_key = Some(key);
        prev_u128 = v;
        seen += 1;

        for (ci, r) in (r_lo..=r_hi).enumerate() {
            q_sums[ci] = q_sums[ci].saturating_add(gap >> r);
        }
        out_state.record_hash_and_sketch(key, count);

        if count != 1 {
            all_ones = false;
        }
        tiered_bytes += if count < 254 {
            1
        } else if count < 65_535 {
            3
        } else {
            5
        };
        u16_bytes += if count < 65_535 { 2 } else { 6 };
        Ok(())
    })?;
    drop(pass1_readers);
    ensure!(
        seen == total_n_u64,
        "Stage 3 bucket {bucket} count mismatch ({seen} != {total_n_u64})"
    );

    let mut best_r = base_r;
    let mut best_bits = u128::MAX;
    for (ci, r) in (r_lo..=r_hi).enumerate() {
        let cost = (n as u128) * ((r + 1) as u128) + q_sums[ci];
        if cost < best_bits {
            best_bits = cost;
            best_r = r;
        }
    }
    let count_mode = if all_ones {
        COUNT_MODE_ALL_ONE
    } else if tiered_bytes <= u16_bytes {
        COUNT_MODE_TIERED
    } else {
        COUNT_MODE_U16_ESC
    };

    let write_counts = !out_state.presence_only && out_state.primary_ktab.is_some();
    out_state.begin_bucket(bucket, b_count);

    key_chunk_buf.clear();
    key_chunk_buf.push(best_r as u8);
    count_chunk_buf.clear();
    if write_counts {
        count_chunk_buf.push(count_mode);
    }

    let rem_mask = if best_r == 128 {
        u128::MAX
    } else {
        (1u128 << best_r) - 1
    };
    let mut bit_writer = StreamingBitWriter::new();
    let mut prev_u128 = floor;
    let mut idx = 0u64;

    let mut pass2_readers: Vec<Stage3RunReader<K>> = active_runs
        .iter()
        .map(|m| Stage3RunReader::new(m.offset, m.len_bytes, buf_cap))
        .collect::<Result<Vec<_>>>()?;

    merge_stage3_runs(&mut pass2_readers, runs_file, |key, count| {
        let v = key.to_u128();
        let gap = if idx == 0 {
            v - prev_u128
        } else {
            v - prev_u128 - 1
        };
        prev_u128 = v;
        idx += 1;

        let q = u64::try_from(gap >> best_r).context("Golomb-Rice quotient exceeds u64")?;
        bit_writer.write_unary_streaming(q, key_chunk_buf, |buf| {
            out_state.write_key_chunk(buf)?;
            buf.clear();
            Ok(())
        })?;
        bit_writer.write_u128(gap & rem_mask, best_r, key_chunk_buf);
        #[cfg(test)]
        record_stage3_peak_chunk_bytes(key_chunk_buf.len());
        if key_chunk_buf.len() >= STAGE3_STREAM_CHUNK_BYTES {
            out_state.write_key_chunk(key_chunk_buf)?;
            key_chunk_buf.clear();
        }

        if write_counts {
            match count_mode {
                COUNT_MODE_ALL_ONE => {}
                COUNT_MODE_TIERED => {
                    if count < 254 {
                        count_chunk_buf.push(count as u8);
                    } else if count < 65_535 {
                        count_chunk_buf.push(254);
                        count_chunk_buf.extend_from_slice(&(count as u16).to_le_bytes());
                    } else {
                        count_chunk_buf.push(255);
                        count_chunk_buf.extend_from_slice(&count.to_le_bytes());
                    }
                }
                _ => {
                    if count < 65_535 {
                        count_chunk_buf.extend_from_slice(&(count as u16).to_le_bytes());
                    } else {
                        count_chunk_buf.extend_from_slice(&0xFFFFu16.to_le_bytes());
                        count_chunk_buf.extend_from_slice(&count.to_le_bytes());
                    }
                }
            }
            #[cfg(test)]
            record_stage3_peak_chunk_bytes(count_chunk_buf.len());
            if count_chunk_buf.len() >= STAGE3_STREAM_CHUNK_BYTES {
                out_state.write_count_chunk(count_chunk_buf)?;
                count_chunk_buf.clear();
            }
        }
        Ok(())
    })?;
    drop(pass2_readers);

    bit_writer.finish(key_chunk_buf);
    #[cfg(test)]
    record_stage3_peak_chunk_bytes(key_chunk_buf.len());
    if !key_chunk_buf.is_empty() {
        out_state.write_key_chunk(key_chunk_buf)?;
        key_chunk_buf.clear();
    }
    #[cfg(test)]
    if write_counts {
        record_stage3_peak_chunk_bytes(count_chunk_buf.len());
    }
    if write_counts && !count_chunk_buf.is_empty() {
        out_state.write_count_chunk(count_chunk_buf)?;
        count_chunk_buf.clear();
    }
    if key_chunk_buf.capacity() > 2 * STAGE3_STREAM_CHUNK_BYTES {
        *key_chunk_buf = Vec::new();
    }
    if count_chunk_buf.capacity() > 2 * STAGE3_STREAM_CHUNK_BYTES {
        *count_chunk_buf = Vec::new();
    }
    drop(owned_file);
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn flush_stage3_run_bufs<K: KmerKey>(
    run_bufs: &mut [Vec<(K, u32)>; BUCKETS_PER_SUPER],
    bucket_runs: &mut [Vec<Stage3RunMeta<K>>; BUCKETS_PER_SUPER],
    runs_writer: &mut Option<BufWriter<File>>,
    runs_file_pos: &mut u64,
    tmp_base: Option<&Path>,
    max_workers: usize,
    chunk_entry_cap: usize,
) -> Result<()> {
    sort_sub_buckets_bounded(run_bufs, max_workers);
    let entry_bytes = (K::WIDTH_BYTES + 4) as u64;
    for (run_buf, runs) in run_bufs.iter_mut().zip(bucket_runs.iter_mut()) {
        if run_buf.is_empty() {
            continue;
        }
        if runs_writer.is_none() {
            #[cfg(test)]
            run_stage3_spill_fail_hook()?;
            let f = create_anonymous_spill_file(tmp_base, "stage3_runs")?;
            *runs_writer = Some(BufWriter::with_capacity(64 * 1024, f));
        }
        let w = runs_writer.as_mut().unwrap();
        let offset = *runs_file_pos;
        let n_entries = run_buf.len() as u64;
        let last_key = run_buf.last().unwrap().0;
        for &(key, count) in run_buf.iter() {
            key.with_le_bytes(|kb| w.write_all(kb))?;
            w.write_all(&count.to_le_bytes())?;
        }
        let len_bytes = n_entries
            .checked_mul(entry_bytes)
            .context("Stage 3 run byte length overflow")?;
        *runs_file_pos = runs_file_pos
            .checked_add(len_bytes)
            .context("Stage 3 run file offset overflow")?;
        runs.push(Stage3RunMeta {
            offset,
            len_bytes,
            n_entries,
            last_key,
        });
        run_buf.clear();
        if run_buf.capacity() > chunk_entry_cap {
            *run_buf = Vec::new();
        }
    }
    Ok(())
}

/// Processes an oversized Stage 3 super-bucket within `stage3_mem_budget` by
/// chunking it into bounded sorted runs inside a single open-and-unlinked
/// anonymous file, then finalizing each of its 4 output buckets via streaming
/// k-way merge and chunked Golomb-Rice / count encoding.
#[allow(clippy::too_many_arguments)]
fn process_stage3_superbucket_external<K: KmerKey>(
    shard_file: &File,
    chunks: &[(u64, u64)],
    k: usize,
    sb: usize,
    tmp_base: Option<&Path>,
    max_workers: usize,
    stage3_mem_budget: usize,
    shard_read_buf: &mut [u8],
    out_state: &mut Stage3OutputState,
    key_chunk_buf: &mut Vec<u8>,
    count_chunk_buf: &mut Vec<u8>,
) -> Result<()> {
    #[cfg(test)]
    STAGE3_EXTERNAL_SPILLS.with(|c| c.set(c.get() + 1));

    let entry_mem = std::mem::size_of::<(K, u32)>();
    let chunk_entry_cap = (stage3_mem_budget / (2 * entry_mem)).max(256);
    let mut run_bufs: [Vec<(K, u32)>; BUCKETS_PER_SUPER] =
        [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut buffered_entries = 0usize;
    let mut bucket_runs: [Vec<Stage3RunMeta<K>>; BUCKETS_PER_SUPER] =
        [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut runs_writer: Option<BufWriter<File>> = None;
    let mut runs_file_pos = 0u64;

    stream_shard_superbucket::<K, _>(shard_file, chunks, k, sb, shard_read_buf, |rel, key, c| {
        run_bufs[rel].push((key, c));
        buffered_entries += 1;
        #[cfg(test)]
        record_stage3_peak_entries(buffered_entries);
        if buffered_entries >= chunk_entry_cap {
            flush_stage3_run_bufs(
                &mut run_bufs,
                &mut bucket_runs,
                &mut runs_writer,
                &mut runs_file_pos,
                tmp_base,
                max_workers,
                chunk_entry_cap,
            )?;
            buffered_entries = 0;
        }
        Ok(())
    })?;

    if buffered_entries > 0 {
        flush_stage3_run_bufs(
            &mut run_bufs,
            &mut bucket_runs,
            &mut runs_writer,
            &mut runs_file_pos,
            tmp_base,
            max_workers,
            chunk_entry_cap,
        )?;
    }
    drop(run_bufs);

    let runs_file = match runs_writer.take() {
        Some(mut w) => {
            w.flush()?;
            Some(w.into_inner().map_err(|e| e.into_error())?)
        }
        None => None,
    };

    let base_bucket = sb * BUCKETS_PER_SUPER;
    let max_fanin = stage3_merge_fanin();
    for (r, runs) in bucket_runs.into_iter().enumerate() {
        let bucket = base_bucket + r;
        if let Some(ref rf) = runs_file {
            encode_stage3_bucket_streaming(
                bucket,
                k,
                runs,
                rf,
                tmp_base,
                stage3_mem_budget,
                max_fanin,
                out_state,
                key_chunk_buf,
                count_chunk_buf,
            )?;
        } else {
            out_state.write_bucket(bucket, 0, &[], &[])?;
        }
    }
    drop(runs_file);
    Ok(())
}

// ---------------------------------------------------------------------------
// Fast indexed parallel streaming .prof.bin builder
// ---------------------------------------------------------------------------

/// Compact sorted-key lookup index with an 18-bit (or 10-bit when `k < 9`)
/// sub-bucket directory for fast cache-friendly lookups.
struct CompactKmerIndex<K: KmerKey> {
    k: usize,
    sub_bits: u32,
    sub_offsets: Vec<usize>,
    keys: Vec<K>,
    /// Empty when every retained key has count 1 (presence-only).
    counts: Vec<u32>,
}

impl<K: KmerKey> CompactKmerIndex<K> {
    fn load_from_table(path: &Path, is_grk: bool) -> Result<Self> {
        let mut keys: Vec<K> = Vec::new();
        let mut counts: Vec<u32> = Vec::new();
        let k: usize;

        if is_grk {
            let reader = GrKsetReader::open_verified(path)?;
            k = reader.k;
            let n = usize::try_from(reader.n_kmers).context("n_kmers exceeds addressable RAM")?;
            keys.try_reserve_exact(n)
                .context("profile index key allocation failed")?;
            let mut buf = Vec::new();
            for b in 0..BUCKETS {
                reader.read_bucket(b, &mut buf, &mut keys)?;
            }
            #[cfg(test)]
            run_after_index_decode_hook(path);
            reader.verify_digest_slot_and_len()?;
        } else {
            let reader = KtabReader::open_verified(path)?;
            k = reader.k;
            let n = usize::try_from(reader.n_kmers).context("n_kmers exceeds addressable RAM")?;
            keys.try_reserve_exact(n)
                .context("profile index key allocation failed")?;
            let mut kbuf = Vec::new();
            let mut cbuf = Vec::new();
            if reader.presence_only {
                for b in 0..BUCKETS {
                    reader.read_bucket_keys(b, &mut kbuf, &mut keys)?;
                }
            } else {
                counts
                    .try_reserve_exact(n)
                    .context("profile index count allocation failed")?;
                for b in 0..BUCKETS {
                    reader.read_bucket(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
                }
                let observed_max = counts.iter().copied().max().unwrap_or(0);
                ensure!(
                    observed_max == reader.max_count_observed,
                    "ktab header max_count_observed ({}) != decoded max ({observed_max})",
                    reader.max_count_observed
                );
                let at_cap = counts.iter().filter(|&&c| c == MAX_COUNT).count() as u64;
                ensure!(
                    reader.saturated_counts <= at_cap,
                    "ktab header saturated_counts ({}) exceeds decoded counts at u32::MAX ({at_cap})",
                    reader.saturated_counts
                );
            }
            #[cfg(test)]
            run_after_index_decode_hook(path);
            reader.verify_digest_slot_and_len()?;
        }

        let sub_bits: u32 = if 2 * (k as u32) >= 18 {
            18
        } else {
            BUCKET_BITS
        };
        let n_sub = 1usize << sub_bits;
        let mut sub_offsets = vec![0usize; n_sub + 1];
        for &key in &keys {
            let idx = key.bucket_of(k, sub_bits);
            sub_offsets[idx + 1] += 1;
        }
        for i in 1..=n_sub {
            sub_offsets[i] += sub_offsets[i - 1];
        }

        Ok(Self {
            k,
            sub_bits,
            sub_offsets,
            keys,
            counts,
        })
    }

    #[inline]
    fn get(&self, mixed: K) -> u32 {
        let idx = mixed.bucket_of(self.k, self.sub_bits);
        let lo = self.sub_offsets[idx];
        let hi = self.sub_offsets[idx + 1];
        if lo == hi {
            return 0;
        }
        let slice = &self.keys[lo..hi];
        let found = if slice.len() <= 16 {
            let mut pos = None;
            for (i, &k) in slice.iter().enumerate() {
                if k >= mixed {
                    if k == mixed {
                        pos = Some(i);
                    }
                    break;
                }
            }
            pos
        } else {
            slice.binary_search(&mixed).ok()
        };
        match found {
            Some(rel) => {
                if self.counts.is_empty() {
                    1
                } else {
                    self.counts[lo + rel]
                }
            }
            None => 0,
        }
    }
}

/// Streaming O(1)-memory RLE (capped at [`MAX_PROFILE_RUN`] = 256) +
/// zigzag-delta ULEB128 encoder matching `format::encode_profile_runs` byte for
/// byte without allocating a `Vec<u32>`.
struct RunEncoder {
    prev: i64,
    cur_val: u32,
    cur_run: u64,
    max_val: u32,
}

impl RunEncoder {
    #[inline]
    fn new() -> Self {
        Self {
            prev: 0,
            cur_val: 0,
            cur_run: 0,
            max_val: 0,
        }
    }

    #[inline]
    fn push(&mut self, val: u32, out: &mut Vec<u8>) {
        if val > self.max_val {
            self.max_val = val;
        }
        if self.cur_run == 0 {
            self.cur_val = val;
            self.cur_run = 1;
        } else if val == self.cur_val && self.cur_run < MAX_PROFILE_RUN {
            self.cur_run += 1;
        } else {
            self.flush_run(out);
            self.cur_val = val;
            self.cur_run = 1;
        }
    }

    #[inline]
    fn flush_run(&mut self, out: &mut Vec<u8>) {
        if self.cur_run == 0 {
            return;
        }
        let delta = (self.cur_val as i64) - self.prev;
        let zz = ((delta << 1) ^ (delta >> 63)) as u64;
        put_uleb(out, zz);
        put_uleb(out, self.cur_run - 1);
        self.prev = self.cur_val as i64;
        self.cur_run = 0;
    }

    #[inline]
    fn finish(mut self, out: &mut Vec<u8>) -> u32 {
        self.flush_run(out);
        self.max_val
    }
}

#[allow(clippy::too_many_arguments)]
fn encode_single_profile_record<K: KmerKey>(
    rec: &ProfileChunkRecord,
    chunk: &ProfileChunk,
    index: &CompactKmerIndex<K>,
    min_qual: u8,
    keep_record_ids: bool,
    space64: Option<KmerSpace64>,
    space128: Option<KmerSpace128>,
    enc_buf: &mut Vec<u8>,
    out_buf: &mut Vec<u8>,
) -> Result<(u64, u32)> {
    let k = index.k;
    let seq = &chunk.seq_data[rec.seq_start..rec.seq_start + rec.seq_len];
    let seq_len = seq.len() as u64;
    let qual = if rec.has_qual {
        Some(&chunk.qual_data[rec.qual_start..rec.qual_start + rec.seq_len])
    } else {
        None
    };

    enc_buf.clear();
    let (n_pos, max_val) = if seq.len() < k {
        (0u64, 0u32)
    } else {
        let n_pos = (seq.len() - k + 1) as u64;
        let qual_floor = 33u16 + u16::from(min_qual);
        let use_qual = min_qual > 0 && qual.is_some();
        let qslice = qual.unwrap_or(&[]);
        let shift = 2 * (k - 1);
        let mut runner = RunEncoder::new();

        if let Some(sp) = space64 {
            let mask = sp.mask();
            let (mut fwd, mut rev, mut filled) = (0u64, 0u64, 0usize);
            for (i, &b) in seq.iter().enumerate() {
                let c = CODE[b as usize];
                if c > 3 || (use_qual && u16::from(qslice[i]) < qual_floor) {
                    filled = 0;
                    if i + 1 >= k {
                        runner.push(0, enc_buf);
                    }
                    continue;
                }
                let c = c as u64;
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 - c) << shift);
                filled += 1;
                if i + 1 >= k {
                    let count = if filled >= k {
                        let mixed = K::from_u128(sp.mix(fwd.min(rev)) as u128);
                        index.get(mixed)
                    } else {
                        0
                    };
                    runner.push(count, enc_buf);
                }
            }
        } else {
            let sp = space128.unwrap();
            let mask = sp.mask();
            let (mut fwd, mut rev, mut filled) = (0u128, 0u128, 0usize);
            for (i, &b) in seq.iter().enumerate() {
                let c = CODE[b as usize];
                if c > 3 || (use_qual && u16::from(qslice[i]) < qual_floor) {
                    filled = 0;
                    if i + 1 >= k {
                        runner.push(0, enc_buf);
                    }
                    continue;
                }
                let c = c as u128;
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 - c) << shift);
                filled += 1;
                if i + 1 >= k {
                    let count = if filled >= k {
                        let mixed = K::from_u128(sp.mix(fwd.min(rev)));
                        index.get(mixed)
                    } else {
                        0
                    };
                    runner.push(count, enc_buf);
                }
            }
        }
        (n_pos, runner.finish(enc_buf))
    };

    let anon_label;
    let name_bytes: &[u8] = if keep_record_ids {
        let raw = &chunk.name_data[rec.name_start..rec.name_start + rec.name_len];
        if std::str::from_utf8(raw).is_ok() {
            raw
        } else {
            anon_label = String::from_utf8_lossy(raw).into_owned();
            anon_label.as_bytes()
        }
    } else {
        anon_label = format!("r{:06}", rec.global_idx + 1);
        anon_label.as_bytes()
    };

    let name_len = u32::try_from(name_bytes.len()).context("profile sequence name exceeds u32")?;
    out_buf.extend_from_slice(&name_len.to_le_bytes());
    out_buf.extend_from_slice(name_bytes);
    out_buf.extend_from_slice(&seq_len.to_le_bytes());
    out_buf.extend_from_slice(&n_pos.to_le_bytes());
    out_buf.extend_from_slice(&(enc_buf.len() as u64).to_le_bytes());
    out_buf.extend_from_slice(enc_buf);

    Ok((seq_len, max_val))
}

#[allow(clippy::too_many_arguments)]
fn write_profiles_indexed_streaming<K: KmerKey>(
    inputs: &[PathBuf],
    table_path: &Path,
    table_is_grk: bool,
    prof_path: &Path,
    k: usize,
    modality: InputModality,
    saturated_counts: u64,
    min_qual: u8,
    keep_record_ids: bool,
    max_memory_mb: usize,
    budget_bytes: usize,
) -> Result<()> {
    if let Some(parent) = prof_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    confine::regular_or_absent(prof_path)?;

    let index = CompactKmerIndex::<K>::load_from_table(table_path, table_is_grk)?;
    let space64 = (k <= MAX_K_U64).then(|| KmerSpace64::new(k));
    let space128 = (k > MAX_K_U64).then(|| KmerSpace128::new(k));
    let n_threads = effective_workers(max_memory_mb);
    let chunk_target_bytes = (budget_bytes / 16).clamp(512 * 1024, 4 * 1024 * 1024);

    let (file, part_guard) = PartFileGuard::create_rw(prof_path)?;
    let mut writer = BufWriter::with_capacity(128 * 1024, file);
    writer.write_all(&[0u8; PROF_HEADER_LEN])?;

    let mut total_sequences = 0u64;
    let mut total_bases = 0u64;
    let mut max_count_observed = 0u32;
    let mut chunk = ProfileChunk::default();
    let mut seq_enc_buf = Vec::with_capacity(512);
    let mut seq_out_buf = Vec::with_capacity(64 * 1024);

    for path in inputs {
        let mut reader = ProfileSeqReader::open(path, keep_record_ids, total_sequences)?;
        while reader.fill_chunk(&mut chunk, chunk_target_bytes)? {
            let n_recs = chunk.records.len();
            if n_threads <= 1 || n_recs <= 1 {
                seq_out_buf.clear();
                for rec in &chunk.records {
                    let (sl, mv) = encode_single_profile_record(
                        rec,
                        &chunk,
                        &index,
                        min_qual,
                        keep_record_ids,
                        space64,
                        space128,
                        &mut seq_enc_buf,
                        &mut seq_out_buf,
                    )?;
                    total_bases = total_bases
                        .checked_add(sl)
                        .context("profile total_bases overflow")?;
                    if mv > max_count_observed {
                        max_count_observed = mv;
                    }
                }
                writer.write_all(&seq_out_buf)?;
            } else {
                let group_size = n_recs.div_ceil(n_threads).max(1);
                let chunk_ref = &chunk;
                let parts: Vec<(Vec<u8>, u64, u32)> = chunk
                    .records
                    .par_chunks(group_size)
                    .map(|slice| -> Result<(Vec<u8>, u64, u32)> {
                        let mut enc_buf = Vec::with_capacity(512);
                        let mut out_buf = Vec::with_capacity(slice.len() * 48);
                        let mut sub_bases = 0u64;
                        let mut sub_max = 0u32;
                        for rec in slice {
                            let (sl, mv) = encode_single_profile_record(
                                rec,
                                chunk_ref,
                                &index,
                                min_qual,
                                keep_record_ids,
                                space64,
                                space128,
                                &mut enc_buf,
                                &mut out_buf,
                            )?;
                            sub_bases = sub_bases
                                .checked_add(sl)
                                .context("profile total_bases overflow")?;
                            if mv > sub_max {
                                sub_max = mv;
                            }
                        }
                        Ok((out_buf, sub_bases, sub_max))
                    })
                    .collect::<Result<Vec<_>>>()?;

                for (out_buf, sub_bases, sub_max) in parts {
                    writer.write_all(&out_buf)?;
                    total_bases = total_bases
                        .checked_add(sub_bases)
                        .context("profile total_bases overflow")?;
                    if sub_max > max_count_observed {
                        max_count_observed = sub_max;
                    }
                }
            }
            total_sequences += n_recs as u64;
        }
    }

    let prof_saturated = if table_is_grk || total_sequences == 0 || max_count_observed < MAX_COUNT {
        0
    } else {
        saturated_counts
    };
    let flags: u8 = if prof_saturated > 0 {
        FLAG_PROF_SATURATED_COUNTS
    } else {
        0
    };

    let mut prefix = [0u8; PROF_DIGEST_START];
    prefix[0..8].copy_from_slice(MAGIC_PROF1);
    prefix[8] = k as u8;
    prefix[9] = modality.as_byte();
    prefix[10] = flags;
    // prefix[11] reserved = 0
    prefix[12..16].copy_from_slice(&max_count_observed.to_le_bytes());
    prefix[16..24].copy_from_slice(&total_sequences.to_le_bytes());
    prefix[24..32].copy_from_slice(&total_bases.to_le_bytes());
    prefix[32..40].copy_from_slice(&prof_saturated.to_le_bytes());

    writer.flush()?;
    writer.seek(SeekFrom::Start(0))?;
    writer.write_all(&prefix)?;
    writer.flush()?;

    let digest = hash_file_excluding_slot(writer.get_ref(), PROF_DIGEST_START, PROF_DIGEST_END)?;
    writer.seek(SeekFrom::Start(PROF_DIGEST_START as u64))?;
    writer.write_all(&digest)?;
    writer.flush()?;
    drop(writer);
    #[cfg(test)]
    run_before_profile_replace_hook(prof_path);
    part_guard.finish_into(prof_path)
}

// ---------------------------------------------------------------------------
// Public entry point: count_inputs
// ---------------------------------------------------------------------------

/// Runs the memory-budgeted spilling parallel k-mer counting engine over one or more
/// FASTA/FASTQ (plain or `.gz`) files, dispatching to the fast `u64` path
/// (`k <= 32`) or full `u128` path (`k = 33..=64`).
pub fn count_inputs(inputs: &[PathBuf], cfg: &CountConfig) -> Result<CountSummary> {
    ensure!(!inputs.is_empty(), "at least one input file is required");
    ensure!(
        (MIN_K..=MAX_K).contains(&cfg.k),
        "k must be within {MIN_K}..={MAX_K}, got {}",
        cfg.k
    );
    ensure!(cfg.min_count >= 1, "min_count must be >= 1");
    if let Some(mc) = cfg.max_count {
        ensure!(
            mc >= cfg.min_count,
            "max_count ({mc}) must be >= min_count ({})",
            cfg.min_count
        );
    }
    ensure!(cfg.max_memory_mb >= 1, "max_memory_mb must be >= 1");
    ensure!(
        cfg.partitions.is_power_of_two() && (16..=1024).contains(&cfg.partitions),
        "partitions must be a power of 2 in 16..=1024, got {}",
        cfg.partitions
    );
    let m = cfg
        .minimizer_len
        .unwrap_or_else(|| default_minimizer_len(cfg.k));
    ensure!(
        (1..=cfg.k.min(31)).contains(&m),
        "minimizer length m={m} invalid for k={} (must satisfy 1 <= m <= min(k, 31))",
        cfg.k
    );

    let primary_fmt = if cfg.presence_only_out {
        TableFormat::GrKset
    } else {
        TableFormat::Ktab
    };
    check_output_extension(&cfg.out_path, primary_fmt)?;
    if let Some(gr_path) = &cfg.gr_kset_out {
        check_output_extension(gr_path, TableFormat::GrKset)?;
    }
    check_duplicate_outputs(inputs, cfg)?;

    let spill_parent = cfg.tmp_dir.clone().unwrap_or_else(std::env::temp_dir);
    let _ = cleanup_stale_spill_dirs_for_run(&spill_parent, inputs, cfg);

    if cfg.k <= MAX_K_U64 {
        count_inputs_generic::<u64>(inputs, cfg, m)
    } else {
        count_inputs_generic::<u128>(inputs, cfg, m)
    }
}

fn resolve_modality(
    choice: InputTypeChoice,
    saw_fasta: bool,
    saw_fastq: bool,
) -> Result<InputModality> {
    if saw_fasta && saw_fastq {
        bail!("mixed FASTA and FASTQ inputs are not supported in a single count run");
    }
    match choice {
        InputTypeChoice::Auto => {
            if saw_fastq {
                Ok(InputModality::Reads)
            } else if saw_fasta {
                Ok(InputModality::Assembly)
            } else {
                Ok(InputModality::Unknown)
            }
        }
        InputTypeChoice::Reads => {
            ensure!(
                !saw_fasta,
                "input contains FASTA records, which conflicts with --input-type reads"
            );
            Ok(InputModality::Reads)
        }
        InputTypeChoice::Assembly => {
            ensure!(
                !saw_fastq,
                "input contains FASTQ records, which conflicts with --input-type assembly"
            );
            Ok(InputModality::Assembly)
        }
    }
}

fn count_inputs_generic<K: SortableKmerKey>(
    inputs: &[PathBuf],
    cfg: &CountConfig,
    m: usize,
) -> Result<CountSummary> {
    let budget_bytes = cfg.max_memory_mb.saturating_mul(1024 * 1024);
    let max_workers = effective_workers(cfg.max_memory_mb);

    // -----------------------------------------------------------------------
    // Stage 1: Parallel record-aligned ingest & minimizer partitioning
    // -----------------------------------------------------------------------
    let ingest_budget = (budget_bytes / 3).max(256 * 1024);
    let batch_raw_cap = (budget_bytes / 8).clamp(512 * 1024, 32 * 1024 * 1024);
    let w_ingest = max_workers.min((batch_raw_cap / (256 * 1024)).max(1));
    let chunk_target_bytes = (batch_raw_cap / w_ingest).clamp(256 * 1024, 4 * 1024 * 1024);

    let mut store = PartitionStore::new(cfg.partitions, ingest_budget, cfg.tmp_dir.clone());
    let mut chunks: Vec<IngestChunk> = (0..w_ingest).map(|_| IngestChunk::default()).collect();
    let mut workers: Vec<WorkerExtractBuf> = (0..w_ingest)
        .map(|_| WorkerExtractBuf::new(cfg.k, m, cfg.partitions))
        .collect();

    let mut saw_fasta = false;
    let mut saw_fastq = false;
    let mut next_split_id = 0u64;
    let mut split_acc: FxHashMap<u64, (u64, u64)> = FxHashMap::default();
    let mut split_raw_lens = LenHistogram::new();
    let mut split_usable_lens = LenHistogram::new();
    let mut split_completed_reads = 0u64;

    for path in inputs {
        let mut reader = ChunkedSeqReader::open(path, cfg.k, next_split_id)?;
        loop {
            let mut filled_chunks = 0usize;
            for ch in chunks.iter_mut().take(w_ingest) {
                if reader.fill_chunk(ch, chunk_target_bytes)? {
                    filled_chunks += 1;
                } else {
                    break;
                }
            }
            if filled_chunks == 0 {
                break;
            }
            let min_qual = cfg.min_qual;
            if filled_chunks == 1 {
                workers[0].reset_batch();
                workers[0].process_chunk(&chunks[0], min_qual);
            } else {
                workers[..filled_chunks]
                    .par_iter_mut()
                    .zip(chunks[..filled_chunks].par_iter())
                    .for_each(|(w, ch)| {
                        w.reset_batch();
                        w.process_chunk(ch, min_qual);
                    });
            }
            for w in &mut workers[..filled_chunks] {
                store.absorb_worker(&mut w.part_bufs)?;
                for &(cid, raw_add, valid_add, is_final) in &w.split_updates {
                    let entry = split_acc.entry(cid).or_insert((0, 0));
                    entry.0 += raw_add;
                    entry.1 += valid_add;
                    if is_final {
                        let (tot_raw, tot_valid) = split_acc.remove(&cid).unwrap();
                        split_completed_reads += 1;
                        split_raw_lens.add(tot_raw);
                        split_usable_lens.add(tot_valid);
                    }
                }
            }
        }
        saw_fasta |= reader.saw_fasta;
        saw_fastq |= reader.saw_fastq;
        next_split_id = reader.next_split_id;
    }

    let modality = resolve_modality(cfg.input_type, saw_fasta, saw_fastq)?;

    let mut total_reads = split_completed_reads;
    let mut total_bases = 0u64;
    let mut valid_bases = 0u64;
    let mut gc_bases = 0u64;
    let mut masked_bases = 0u64;
    let mut raw_lens = split_raw_lens;
    let mut usable_lens = split_usable_lens;
    for w in &workers {
        total_reads += w.total_reads;
        total_bases += w.total_bases;
        valid_bases += w.valid_bases;
        gc_bases += w.gc_bases;
        masked_bases += w.masked_bases;
        raw_lens.merge_from(&w.raw_lens);
        usable_lens.merge_from(&w.usable_lens);
    }
    drop(chunks);
    drop(workers);

    // -----------------------------------------------------------------------
    // Decide spilling streaming path vs fast in-memory path for Stages 2 & 3
    // -----------------------------------------------------------------------
    let sort_bytes_per_key = K::SORT_BYTES_PER_KEY;
    let max_part_bytes = store.part_total_bytes.iter().copied().max().unwrap_or(0);
    let est_distinct_upper = valid_bases.min(store.total_bytes.saturating_mul(4));
    let est_in_mem_bytes = est_distinct_upper
        .saturating_mul(std::mem::size_of::<(K, u32)>() as u64 + 4)
        .saturating_add(
            max_part_bytes
                .saturating_mul(4)
                .saturating_mul(sort_bytes_per_key as u64),
        );
    let use_sharded_streaming =
        store.spill_writer.is_some() || est_in_mem_bytes > (budget_bytes / 2) as u64;

    if use_sharded_streaming {
        store.spill_all()?;
    }

    let (stage1_spill_file, part_chunks, mem_buffers) = store.finish()?;
    let spilled_to_disk = stage1_spill_file.is_some() || use_sharded_streaming;

    // -----------------------------------------------------------------------
    // Stage 2: Worker-capped partition counting
    // -----------------------------------------------------------------------
    let space = K::new_space(cfg.k);
    let shard_buf_budget = (budget_bytes / 5).clamp(512 * 1024, 32 * 1024 * 1024);
    let stage2_work_budget = if use_sharded_streaming {
        (budget_bytes / 3).max(4 * 1024 * 1024)
    } else {
        (budget_bytes / 2).max(4 * 1024 * 1024)
    };
    let w_stage2 = if max_workers <= 1 {
        1
    } else {
        max_workers.min((stage2_work_budget / (16 * 1024 * 1024)).max(1))
    };
    let per_worker_budget = (stage2_work_budget / w_stage2).max(2 * 1024 * 1024);
    let max_keys_per_chunk = (per_worker_budget / sort_bytes_per_key).max(65_536);
    let subrun_mem_cap = (per_worker_budget / 2).max(1024 * 1024);

    let sink: Stage2Sink<K> = if use_sharded_streaming {
        Stage2Sink::Sharded(Box::new(Mutex::new(ShardWriterPool::new(
            cfg.tmp_dir.clone(),
            shard_buf_budget,
        ))))
    } else {
        Stage2Sink::InMemory(Mutex::new((0..BUCKETS).map(|_| Vec::new()).collect()))
    };

    type PartitionTask = (Vec<(u64, u64)>, Vec<u8>);
    let part_tasks: Vec<PartitionTask> = part_chunks.into_iter().zip(mem_buffers).collect();

    let combined_stats = if w_stage2 <= 1 {
        let mut worker = Stage2WorkerScratch::<K>::new();
        let mut total_stats = PartitionStats::new();
        for (chunks_p, mem_buf) in part_tasks {
            let st = process_partition_bounded(
                &space,
                cfg.k,
                cfg.min_count,
                cfg.max_count,
                cfg.allow_saturation,
                max_keys_per_chunk,
                subrun_mem_cap,
                use_sharded_streaming,
                cfg.tmp_dir.as_deref(),
                stage1_spill_file.as_ref(),
                chunks_p,
                mem_buf,
                &mut worker,
                &sink,
            )?;
            total_stats.merge_from(st);
        }
        total_stats
    } else {
        // Reuse Rayon's existing worker pool with at most `w_stage2` concurrent
        // tasks rather than spawning separate `std::thread::scope` OS threads
        // and extra allocator arenas.
        let task_slots: Vec<Mutex<Option<PartitionTask>>> = part_tasks
            .into_iter()
            .map(|t| Mutex::new(Some(t)))
            .collect();
        let next_idx = AtomicUsize::new(0);
        let stage1_ref = stage1_spill_file.as_ref();
        let tmp_ref = cfg.tmp_dir.as_deref();
        let worker_results: Vec<Result<PartitionStats>> = (0..w_stage2)
            .into_par_iter()
            .map(|_| -> Result<PartitionStats> {
                let mut worker = Stage2WorkerScratch::<K>::new();
                let mut local_stats = PartitionStats::new();
                loop {
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= task_slots.len() {
                        break;
                    }
                    let (chunks_p, mem_buf) = task_slots[idx]
                        .lock()
                        .unwrap_or_else(|poisoned| poisoned.into_inner())
                        .take()
                        .unwrap();
                    let st = process_partition_bounded(
                        &space,
                        cfg.k,
                        cfg.min_count,
                        cfg.max_count,
                        cfg.allow_saturation,
                        max_keys_per_chunk,
                        subrun_mem_cap,
                        use_sharded_streaming,
                        tmp_ref,
                        stage1_ref,
                        chunks_p,
                        mem_buf,
                        &mut worker,
                        &sink,
                    )?;
                    local_stats.merge_from(st);
                }
                Ok(local_stats)
            })
            .collect();
        let mut total_stats = PartitionStats::new();
        for res in worker_results {
            total_stats.merge_from(res?);
        }
        total_stats
    };

    // Release Stage 1 anonymous spill file immediately once Stage 2 finishes.
    drop(stage1_spill_file);

    let (shard_spill, mut in_mem_buckets) = match sink {
        Stage2Sink::Sharded(pool_mtx) => {
            let pool = pool_mtx
                .into_inner()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            (Some(pool.finish()?), None)
        }
        Stage2Sink::InMemory(buckets_mtx) => {
            let buckets = buckets_mtx
                .into_inner()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            (None, Some(buckets))
        }
    };

    let distinct_total = combined_stats.distinct_total;
    let distinct_retained = combined_stats.distinct_retained;
    let total_occurrences = combined_stats.total_occurrences;
    let max_obs = combined_stats.max_obs;
    let max_count_retained = combined_stats.max_retained;
    let saturated_total = combined_stats.saturated_total;
    let saturated_retained = combined_stats.saturated_retained;
    let presence_only = distinct_retained == 0 || combined_stats.all_retained_one;

    let mut hist_bins: Vec<(u32, u64)> = combined_stats.hist_counts.into_iter().collect();
    hist_bins.sort_unstable_by_key(|&(c, _)| c);
    let f1 = hist_bins
        .iter()
        .find(|&&(c, _)| c == 1)
        .map(|&(_, n)| n)
        .unwrap_or(0);
    let f2_plus = distinct_total.saturating_sub(f1);
    let peak_coverage = hist_bins
        .iter()
        .filter(|&&(c, _)| c >= 2)
        .max_by_key(|&&(c, n)| (n, Reverse(c)))
        .map(|&(c, _)| c)
        .unwrap_or(if f1 > 0 { 1 } else { 0 });

    // -----------------------------------------------------------------------
    // Stage 3: Memory- and pool-bounded streaming finalization (.ktab / .grk)
    // -----------------------------------------------------------------------
    let stage3_mem_budget = stage3_memory_budget(budget_bytes);
    let scratch_cap_bytes = (stage3_mem_budget / 4).max(64 * 1024);
    let spill_counts_tmp_base = if !cfg.presence_only_out && !presence_only && use_sharded_streaming
    {
        Some(cfg.tmp_dir.as_deref())
    } else {
        None
    };

    let primary_ktab = if !cfg.presence_only_out {
        Some(StreamingKtabWriter::create(
            &cfg.out_path,
            &cfg.sample_name,
            cfg.k,
            modality,
            cfg.min_count,
            max_count_retained,
            saturated_retained,
            presence_only,
            spill_counts_tmp_base,
        )?)
    } else {
        None
    };
    let primary_grk = if cfg.presence_only_out {
        Some(StreamingGrkWriter::create(
            &cfg.out_path,
            &cfg.sample_name,
            cfg.k,
            modality,
        )?)
    } else {
        None
    };
    let sidecar_grk = match &cfg.gr_kset_out {
        Some(p) => Some(StreamingGrkWriter::create(
            p,
            &cfg.sample_name,
            cfg.k,
            modality,
        )?),
        None => None,
    };

    let sketch_init_cap = cfg
        .sketch_size
        .min(usize::try_from(distinct_retained).unwrap_or(usize::MAX))
        .min(4096);
    let mut out_state = Stage3OutputState {
        primary_ktab,
        primary_grk,
        sidecar_grk,
        fnv: Fnv::new(),
        keys_sha: Sha256Context::new(&SHA256),
        counts_sha: Sha256Context::new(&SHA256),
        sketch_hex: Vec::with_capacity(sketch_init_cap),
        sketch_size: cfg.sketch_size,
        presence_only,
    };

    let mut keys_buf: Vec<K> = Vec::new();
    let mut counts_buf: Vec<u32> = Vec::new();
    let mut key_payload_buf: Vec<u8> = Vec::new();
    let mut count_payload_buf: Vec<u8> = Vec::new();
    let mut shard_read_buf = vec![0u8; 64 * 1024];
    let entry_bytes = K::WIDTH_BYTES + 4;

    for sb in 0..SUPER_BUCKETS {
        let base_bucket = sb * BUCKETS_PER_SUPER;
        let mut sub_buckets: [Vec<(K, u32)>; BUCKETS_PER_SUPER] =
            [Vec::new(), Vec::new(), Vec::new(), Vec::new()];

        if let Some((ref shard_file_opt, ref shard_chunks)) = shard_spill {
            if let Some(shard_file) = shard_file_opt.as_ref() {
                let sb_disk_bytes = shard_chunks[sb]
                    .iter()
                    .try_fold(0u64, |acc, &(_, len)| acc.checked_add(len))
                    .context("Stage 3 super-bucket byte size overflow")?;
                let sb_entries = sb_disk_bytes / (entry_bytes as u64);
                if est_stage3_superbucket_mem_bytes::<K>(sb_entries) > stage3_mem_budget as u64 {
                    process_stage3_superbucket_external::<K>(
                        shard_file,
                        &shard_chunks[sb],
                        cfg.k,
                        sb,
                        cfg.tmp_dir.as_deref(),
                        max_workers,
                        stage3_mem_budget,
                        &mut shard_read_buf,
                        &mut out_state,
                        &mut key_payload_buf,
                        &mut count_payload_buf,
                    )?;
                    continue;
                }
                stream_shard_superbucket::<K, _>(
                    shard_file,
                    &shard_chunks[sb],
                    cfg.k,
                    sb,
                    &mut shard_read_buf,
                    |rel, key, count| {
                        sub_buckets[rel].push((key, count));
                        Ok(())
                    },
                )?;
            }
        } else if let Some(ref mut all_buckets) = in_mem_buckets {
            for (r, dst) in sub_buckets.iter_mut().enumerate() {
                *dst = std::mem::take(&mut all_buckets[base_bucket + r]);
            }
        }

        #[cfg(test)]
        {
            let loaded_entries: usize = sub_buckets.iter().map(Vec::len).sum();
            record_stage3_peak_entries(loaded_entries);
        }

        sort_sub_buckets_bounded(&mut sub_buckets, max_workers);

        for (r, entries) in sub_buckets.into_iter().enumerate() {
            let b = base_bucket + r;
            debug_assert!(entries.windows(2).all(|w| w[0].0 < w[1].0));
            keys_buf.clear();
            counts_buf.clear();
            keys_buf.reserve(entries.len());
            counts_buf.reserve(entries.len());

            for (key, count) in entries {
                out_state.record_hash_and_sketch(key, count);
                keys_buf.push(key);
                counts_buf.push(count);
            }

            let b_count = u32::try_from(keys_buf.len()).context("bucket count exceeds u32")?;
            key_payload_buf.clear();
            encode_bucket_keys(cfg.k, b, &keys_buf, &mut key_payload_buf);

            count_payload_buf.clear();
            if !presence_only && !counts_buf.is_empty() && out_state.primary_ktab.is_some() {
                encode_bucket_counts(&counts_buf, &mut count_payload_buf);
            }
            out_state.write_bucket(b, b_count, &key_payload_buf, &count_payload_buf)?;

            if keys_buf.capacity() * std::mem::size_of::<K>() > scratch_cap_bytes {
                keys_buf = Vec::new();
            }
            if counts_buf.capacity() * std::mem::size_of::<u32>() > scratch_cap_bytes {
                counts_buf = Vec::new();
            }
            if key_payload_buf.capacity() > scratch_cap_bytes {
                key_payload_buf = Vec::new();
            }
            if count_payload_buf.capacity() > scratch_cap_bytes {
                count_payload_buf = Vec::new();
            }
        }
    }

    drop(shard_spill);
    drop(in_mem_buckets);
    drop(keys_buf);
    drop(counts_buf);
    drop(key_payload_buf);
    drop(count_payload_buf);
    drop(shard_read_buf);

    let (fnv, keys_sha, counts_sha, sketch_hex) = out_state.finish()?;

    // -----------------------------------------------------------------------
    // Optional indexed parallel streaming .prof.bin pass
    // -----------------------------------------------------------------------
    if let Some(prof_path) = &cfg.profile_out {
        write_profiles_indexed_streaming::<K>(
            inputs,
            &cfg.out_path,
            cfg.presence_only_out,
            prof_path,
            cfg.k,
            modality,
            saturated_retained,
            cfg.min_qual,
            cfg.keep_record_ids,
            cfg.max_memory_mb,
            budget_bytes,
        )?;
    }

    let qc = finalize_qc(
        total_reads,
        total_bases,
        valid_bases,
        gc_bases,
        masked_bases,
        &usable_lens,
        &raw_lens,
        saw_fastq,
        cfg.min_qual,
        if distinct_total == 0 {
            0.0
        } else {
            f1 as f64 / distinct_total as f64
        },
    );

    let histogram = AbundanceHistogram {
        k: cfg.k,
        distinct_total,
        distinct_retained,
        total_occurrences,
        f1,
        f2_plus,
        max_count: max_obs,
        saturated_total,
        peak_coverage,
        bins: hist_bins,
    };

    if let Some(hist_path) = &cfg.hist_out {
        write_json_atomic(hist_path, &histogram)?;
    }

    let summary = CountSummary {
        sample: cfg.sample_name.clone(),
        k: cfg.k,
        key_width_bits: K::WIDTH_BITS,
        modality,
        min_count: cfg.min_count,
        max_count: cfg.max_count,
        distinct_retained,
        max_count_retained,
        saturated_counts: saturated_retained,
        presence_only: cfg.presence_only_out || presence_only,
        spilled_to_disk,
        partitions: cfg.partitions,
        minimizer_len: m,
        fnv64: fnv.hex(),
        keys_sha256: hex_bytes(keys_sha.finish().as_ref()),
        counts_sha256: hex_bytes(counts_sha.finish().as_ref()),
        sketch_hex,
        histogram,
        qc,
    };

    if let Some(meta_path) = &cfg.meta_out {
        write_json_atomic(meta_path, &summary)?;
    }

    Ok(summary)
}

#[allow(clippy::too_many_arguments)]
fn finalize_qc(
    total_reads: u64,
    total_bases: u64,
    valid_bases: u64,
    gc_bases: u64,
    masked_bases: u64,
    usable_lens: &LenHistogram,
    raw_lens: &LenHistogram,
    is_fastq: bool,
    min_qual_applied: u8,
    singleton_fraction: f64,
) -> ReadQcMetrics {
    let usable_read_len_median = usable_lens.quantile(0.5);
    let usable_read_len_p10 = usable_lens.quantile(0.1);
    let usable_read_len_p90 = usable_lens.quantile(0.9);
    let usable_read_len_mean = if total_reads == 0 {
        0.0
    } else {
        valid_bases as f64 / total_reads as f64
    };
    let gc_fraction = if valid_bases == 0 {
        0.0
    } else {
        gc_bases as f64 / valid_bases as f64
    };
    let n50 = raw_lens.n50(total_bases);

    ReadQcMetrics {
        total_reads,
        total_bases,
        valid_bases,
        masked_bases,
        gc_fraction,
        usable_read_len_median,
        usable_read_len_mean,
        usable_read_len_p10,
        usable_read_len_p90,
        n50,
        is_fastq,
        min_qual_applied,
        singleton_fraction,
    }
}

#[cfg(test)]
type IndexDecodeHookFn = Box<dyn FnMut(&Path)>;

#[cfg(test)]
std::thread_local! {
    static AFTER_INDEX_DECODE_HOOK: std::cell::RefCell<Option<IndexDecodeHookFn>> =
        std::cell::RefCell::new(None);
}

#[cfg(test)]
fn run_after_index_decode_hook(path: &Path) {
    AFTER_INDEX_DECODE_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path);
        }
    });
}

#[cfg(test)]
struct IndexDecodeHookGuard;

#[cfg(test)]
impl Drop for IndexDecodeHookGuard {
    fn drop(&mut self) {
        AFTER_INDEX_DECODE_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_after_index_decode_hook<F: FnMut(&Path) + 'static>(hook: F) -> IndexDecodeHookGuard {
    AFTER_INDEX_DECODE_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    IndexDecodeHookGuard
}

#[cfg(test)]
std::thread_local! {
    static RAW_COUNT_ADD_HOOK: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
pub(crate) struct RawCountAddHookGuard;

#[cfg(test)]
impl Drop for RawCountAddHookGuard {
    fn drop(&mut self) {
        RAW_COUNT_ADD_HOOK.with(|slot| slot.set(0));
    }
}

#[cfg(test)]
pub(crate) fn set_raw_count_add_hook(add: u64) -> RawCountAddHookGuard {
    RAW_COUNT_ADD_HOOK.with(|slot| slot.set(add));
    RawCountAddHookGuard
}

#[cfg(test)]
type Stage3SpillFailHookFn = Box<dyn FnMut() -> Result<()>>;

#[cfg(test)]
std::thread_local! {
    static STAGE3_BUDGET_OVERRIDE_HOOK: std::cell::Cell<Option<usize>> =
        const { std::cell::Cell::new(None) };
    static STAGE3_FANIN_OVERRIDE_HOOK: std::cell::Cell<Option<usize>> =
        const { std::cell::Cell::new(None) };
    static STAGE3_EXTERNAL_SPILLS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static STAGE3_PEAK_ENTRIES_HELD: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static STAGE3_PEAK_CHUNK_BYTES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static STAGE3_SPILL_FAIL_HOOK: std::cell::RefCell<Option<Stage3SpillFailHookFn>> =
        std::cell::RefCell::new(None);
    #[cfg(target_os = "linux")]
    static STALE_SPILL_BETWEEN_PASSES_HOOK: std::cell::RefCell<Option<IndexDecodeHookFn>> =
        std::cell::RefCell::new(None);
    static BEFORE_PROFILE_REPLACE_HOOK: std::cell::RefCell<Option<IndexDecodeHookFn>> =
        std::cell::RefCell::new(None);
}

#[cfg(test)]
fn record_stage3_peak_entries(n: usize) {
    STAGE3_PEAK_ENTRIES_HELD.with(|c| {
        if n > c.get() {
            c.set(n);
        }
    });
}

#[cfg(test)]
fn take_stage3_peak_entries() -> usize {
    STAGE3_PEAK_ENTRIES_HELD.with(|c| c.replace(0))
}

#[cfg(test)]
fn record_stage3_peak_chunk_bytes(n: usize) {
    STAGE3_PEAK_CHUNK_BYTES.with(|c| {
        if n > c.get() {
            c.set(n);
        }
    });
}

#[cfg(test)]
fn take_stage3_peak_chunk_bytes() -> usize {
    STAGE3_PEAK_CHUNK_BYTES.with(|c| c.replace(0))
}

#[cfg(test)]
fn run_stage3_spill_fail_hook() -> Result<()> {
    STAGE3_SPILL_FAIL_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f()
        } else {
            Ok(())
        }
    })
}

#[cfg(test)]
struct Stage3SpillFailHookGuard;

#[cfg(test)]
impl Drop for Stage3SpillFailHookGuard {
    fn drop(&mut self) {
        STAGE3_SPILL_FAIL_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_stage3_spill_fail_hook<F: FnMut() -> Result<()> + 'static>(
    hook: F,
) -> Stage3SpillFailHookGuard {
    STAGE3_SPILL_FAIL_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    Stage3SpillFailHookGuard
}

#[cfg(all(test, target_os = "linux"))]
fn run_stale_spill_between_passes_hook(dir: &Path) {
    STALE_SPILL_BETWEEN_PASSES_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(dir);
        }
    });
}

#[cfg(all(test, target_os = "linux"))]
struct StaleSpillBetweenPassesHookGuard;

#[cfg(all(test, target_os = "linux"))]
impl Drop for StaleSpillBetweenPassesHookGuard {
    fn drop(&mut self) {
        STALE_SPILL_BETWEEN_PASSES_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(all(test, target_os = "linux"))]
fn set_stale_spill_between_passes_hook<F: FnMut(&Path) + 'static>(
    hook: F,
) -> StaleSpillBetweenPassesHookGuard {
    STALE_SPILL_BETWEEN_PASSES_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    StaleSpillBetweenPassesHookGuard
}

#[cfg(test)]
struct Stage3BudgetOverrideGuard;

#[cfg(test)]
impl Drop for Stage3BudgetOverrideGuard {
    fn drop(&mut self) {
        STAGE3_BUDGET_OVERRIDE_HOOK.with(|slot| slot.set(None));
    }
}

#[cfg(test)]
fn set_stage3_budget_override_hook(bytes: usize) -> Stage3BudgetOverrideGuard {
    STAGE3_BUDGET_OVERRIDE_HOOK.with(|slot| slot.set(Some(bytes)));
    Stage3BudgetOverrideGuard
}

#[cfg(test)]
struct Stage3FaninOverrideGuard;

#[cfg(test)]
impl Drop for Stage3FaninOverrideGuard {
    fn drop(&mut self) {
        STAGE3_FANIN_OVERRIDE_HOOK.with(|slot| slot.set(None));
    }
}

#[cfg(test)]
fn set_stage3_fanin_override_hook(fanin: usize) -> Stage3FaninOverrideGuard {
    STAGE3_FANIN_OVERRIDE_HOOK.with(|slot| slot.set(Some(fanin)));
    Stage3FaninOverrideGuard
}

#[cfg(test)]
fn take_stage3_external_spills() -> usize {
    STAGE3_EXTERNAL_SPILLS.with(|slot| slot.replace(0))
}

#[cfg(test)]
fn run_before_profile_replace_hook(path: &Path) {
    BEFORE_PROFILE_REPLACE_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path);
        }
    });
}

#[cfg(test)]
struct BeforeProfileReplaceHookGuard;

#[cfg(test)]
impl Drop for BeforeProfileReplaceHookGuard {
    fn drop(&mut self) {
        BEFORE_PROFILE_REPLACE_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_before_profile_replace_hook<F: FnMut(&Path) + 'static>(
    hook: F,
) -> BeforeProfileReplaceHookGuard {
    BEFORE_PROFILE_REPLACE_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    BeforeProfileReplaceHookGuard
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kcount::format::{
        decode_profile_runs, encode_profile_runs, read_profiles_verified, write_gr_kset, write_ktab,
    };

    #[test]
    fn len_histogram_matches_sorted_vec_quantiles_and_n50() {
        let samples = [
            0u64, 10, 10, 150, 150, 150, 200, 4095, 4096, 5000, 10_000, 25_000,
        ];
        let mut h = LenHistogram::new();
        for &s in &samples {
            h.add(s);
        }
        let mut sorted = samples.to_vec();
        sorted.sort_unstable();
        let total_bases: u64 = sorted.iter().sum();

        assert_eq!(h.quantile(0.5), (150.0 + 200.0) / 2.0);
        assert_eq!(
            h.quantile(0.1),
            sorted[(11.0 * 0.1f64).round() as usize] as f64
        );
        assert_eq!(
            h.quantile(0.9),
            sorted[(11.0 * 0.9f64).round() as usize] as f64
        );
        assert_eq!(total_bases, 48_861);
        assert_eq!(h.n50(total_bases), 25_000);

        let mut h2 = LenHistogram::new();
        for &s in &[2_000u64, 5_000, 10_000, 10_000, 15_000] {
            h2.add(s);
        }
        assert_eq!(h2.n50(42_000), 10_000);

        let mut h3 = LenHistogram::new();
        for &s in &[1_000u64, 1_000, 1_000, 2_000, 2_000, 5_000] {
            h3.add(s);
        }
        assert_eq!(h3.n50(12_000), 2_000);

        let mut odd = LenHistogram::new();
        for &s in &[100u64, 200, 300] {
            odd.add(s);
        }
        assert_eq!(odd.quantile(0.5), 200.0);
        assert_eq!(odd.n50(600), 300);

        let empty = LenHistogram::new();
        assert_eq!(empty.quantile(0.5), 0.0);
        assert_eq!(empty.n50(0), 0);
    }

    #[test]
    fn count_saturation_propagates_through_merge_ktab_and_profile_headers() {
        assert_eq!(
            finalize_u32_count(u32::MAX as u64, false).unwrap(),
            (u32::MAX, false)
        );
        let err = finalize_u32_count(u32::MAX as u64 + 1, false).unwrap_err();
        assert!(format!("{err:#}").contains("allow-saturation"));
        assert_eq!(
            finalize_u32_count(u32::MAX as u64 + 1, true).unwrap(),
            (u32::MAX, true)
        );

        let dir = tempfile::tempdir().unwrap();
        let k = 11usize;
        let space = KmerSpace64::new(k);
        let kmer_str = "ACGTACGTACG";
        let k1 = space.mix(space.canonical(kmer_str).unwrap());
        let k2 = space.mix(space.canonical("TTTTTTTTTTT").unwrap());
        let k3 = space.mix(space.canonical("GGGGGGGGGGG").unwrap());
        let mut r1 = vec![(k1, 3_000_000_000u64), (k2, 5)];
        let mut r2 = vec![(k1, 2_000_000_000u64), (k3, 7)];
        r1.sort_unstable_by_key(|&(key, _)| key);
        r2.sort_unstable_by_key(|&(key, _)| key);

        // Default (allow_saturation = false) refuses overflowing merge counts.
        let sink_err: Stage2Sink<u64> =
            Stage2Sink::InMemory(Mutex::new((0..BUCKETS).map(|_| Vec::new()).collect()));
        let mut stats_err = PartitionStats::new();
        let mut emit_err = Vec::new();
        let mut readers_err = vec![
            SubRunReader::Mem {
                data: r1.clone(),
                pos: 0,
            },
            SubRunReader::Mem {
                data: r2.clone(),
                pos: 0,
            },
        ];
        assert!(
            merge_subruns_to_sink(
                &mut readers_err,
                None,
                k,
                1,
                None,
                false,
                &mut stats_err,
                &mut emit_err,
                &sink_err,
            )
            .is_err()
        );

        // With allow_saturation = true, `stats.saturated_retained` increments
        // and propagates to `.ktab` and `.prof.bin` verified headers (kills M05).
        let sink_ok: Stage2Sink<u64> =
            Stage2Sink::InMemory(Mutex::new((0..BUCKETS).map(|_| Vec::new()).collect()));
        let mut stats_ok = PartitionStats::new();
        let mut emit_ok = Vec::new();
        let mut readers_ok = vec![
            SubRunReader::Mem { data: r1, pos: 0 },
            SubRunReader::Mem { data: r2, pos: 0 },
        ];
        merge_subruns_to_sink(
            &mut readers_ok,
            None,
            k,
            1,
            None,
            true,
            &mut stats_ok,
            &mut emit_ok,
            &sink_ok,
        )
        .unwrap();
        assert_eq!(stats_ok.saturated_total, 1);
        assert_eq!(stats_ok.saturated_retained, 1);
        assert_eq!(stats_ok.max_obs, u32::MAX);
        assert_eq!(stats_ok.max_retained, u32::MAX);

        // If `max_count` excludes `u32::MAX`, `saturated_total` counts it while
        // `saturated_retained` remains 0.
        let mut stats_filtered = PartitionStats::new();
        let mut emit_filtered = Vec::new();
        record_counted_kmer(
            k1,
            u32::MAX as u64 + 5,
            1,
            Some(100),
            true,
            &mut stats_filtered,
            &mut emit_filtered,
        )
        .unwrap();
        assert_eq!(stats_filtered.saturated_total, 1);
        assert_eq!(stats_filtered.saturated_retained, 0);
        assert!(emit_filtered.is_empty());

        // Write verified `.ktab` and `.prof.bin` from the saturated sink and
        // confirm headers and verified readers report `saturated_counts == 1`.
        let Stage2Sink::InMemory(buckets_mtx) = sink_ok else {
            unreachable!();
        };
        let mut buckets = buckets_mtx.into_inner().unwrap();
        let ktab_path = dir.path().join("sat.ktab");
        let mut kw = StreamingKtabWriter::create(
            &ktab_path,
            "sample",
            k,
            InputModality::Assembly,
            1,
            stats_ok.max_retained,
            stats_ok.saturated_retained,
            false,
            None,
        )
        .unwrap();
        let mut kb = Vec::new();
        let mut cb = Vec::new();
        let mut kp = Vec::new();
        let mut cp = Vec::new();
        for (b, entries) in buckets.iter_mut().enumerate() {
            entries.sort_unstable_by_key(|&(key, _)| key);
            kb.clear();
            cb.clear();
            for &(key, c) in entries.iter() {
                kb.push(key);
                cb.push(c);
            }
            kp.clear();
            cp.clear();
            encode_bucket_keys(k, b, &kb, &mut kp);
            if !cb.is_empty() {
                encode_bucket_counts(&cb, &mut cp);
            }
            kw.write_bucket(b, kb.len() as u32, &kp, &cp).unwrap();
        }
        kw.finish().unwrap();

        let kr = KtabReader::open(&ktab_path).unwrap();
        assert_eq!(kr.saturated_counts, 1);
        assert_eq!(kr.max_count_observed, u32::MAX);
        assert_eq!(kr.read_all::<u64>().unwrap().len(), 3);

        let fa_path = dir.path().join("sat.fa");
        fs::write(&fa_path, format!(">c1\n{kmer_str}\n")).unwrap();
        let prof_path = dir.path().join("sat.prof.bin");
        write_profiles_indexed_streaming::<u64>(
            &[fa_path],
            &ktab_path,
            false,
            &prof_path,
            k,
            InputModality::Assembly,
            stats_ok.saturated_retained,
            0,
            false,
            64,
            64 * 1024 * 1024,
        )
        .unwrap();
        let (phdr, profs) = read_profiles_verified(&prof_path).unwrap();
        assert_eq!(phdr.modality, InputModality::Assembly);
        assert_eq!(phdr.saturated_counts, 1);
        assert_eq!(phdr.max_count_observed, u32::MAX);
        assert_eq!(profs.len(), 1);
        assert_eq!(profs[0].counts, vec![u32::MAX]);
    }

    #[test]
    fn stage1_partition_store_spills_during_ingest_when_budget_exceeded() {
        let dir = tempfile::tempdir().unwrap();
        let spill_root = dir.path().join("spills");
        fs::create_dir_all(&spill_root).unwrap();

        let mut store = PartitionStore::new(16, 64 * 1024, Some(spill_root.clone()));
        let mut worker_bufs = vec![Vec::new(); 16];
        for b in &mut worker_bufs {
            b.resize(8 * 1024, 0xab);
        }
        // 16 * 8 KiB = 128 KiB >= 64 KiB budget -> must spill during absorb_worker (kills M10).
        store.absorb_worker(&mut worker_bufs).unwrap();
        assert_eq!(store.stage1_spill_flushes, 1);
        assert_eq!(store.buffered_bytes, 0);
        assert!(store.spill_writer.is_some());
        assert!(store.part_chunks.iter().all(|c| c.len() == 1));
        // Open-and-unlinked anonymous spill file leaves zero visible entries in spill_root.
        assert_eq!(fs::read_dir(&spill_root).unwrap().count(), 0);

        let (file_opt, chunks, mems) = store.finish().unwrap();
        let file = file_opt.unwrap();
        assert!(mems.iter().all(Vec::is_empty));
        let mut check = vec![0u8; 8 * 1024];
        for p_chunks in &chunks {
            let (off, len) = p_chunks[0];
            assert_eq!(len, 8 * 1024);
            file.read_exact_at(&mut check, off).unwrap();
            assert!(check.iter().all(|&b| b == 0xab));
        }
    }

    #[test]
    fn streaming_run_encoder_matches_format_encoder_and_bounds_runs_to_256() {
        let long_const = vec![42u32; 700];
        let edge_255 = vec![7u32; 255];
        let edge_256 = vec![7u32; 256];
        let edge_257 = vec![7u32; 257];
        let cases: &[&[u32]] = &[
            &[],
            &[0],
            &[0, 0, 0, 0],
            &[1, 1, 2, 2, 2, 0, 0, 300, 65_535, 65_536, u32::MAX, 1, 1],
            &edge_255,
            &edge_256,
            &edge_257,
            &long_const,
        ];
        for &seq in cases {
            let mut enc = Vec::new();
            let mut r = RunEncoder::new();
            for &v in seq {
                r.push(v, &mut enc);
            }
            let max_v = r.finish(&mut enc);
            assert_eq!(max_v, seq.iter().copied().max().unwrap_or(0));

            let mut ref_enc = Vec::new();
            encode_profile_runs(seq, &mut ref_enc);
            assert_eq!(enc, ref_enc, "len={}", seq.len());

            let dec = decode_profile_runs(&enc, seq.len()).unwrap();
            assert_eq!(dec, seq);
        }
    }

    #[test]
    fn streaming_writers_match_in_memory_format_writers_byte_for_byte() {
        let dir = tempfile::tempdir().unwrap();
        let k = 31usize;
        let entries: Vec<(u64, u32)> = vec![
            (10, 1),
            (25, 254),
            (100, 65_535),
            (1u64 << 52, 65_536),
            ((1u64 << 52) + 77, u32::MAX),
            ((1023u64 << 52) + 9, 3),
        ];
        let keys: Vec<u64> = entries.iter().map(|&(k, _)| k).collect();

        let ref_grk = dir.path().join("ref.grk");
        write_gr_kset(&ref_grk, "sample", k, InputModality::Assembly, &keys).unwrap();
        let stream_grk = dir.path().join("stream.grk");
        let mut gw =
            StreamingGrkWriter::create(&stream_grk, "sample", k, InputModality::Assembly).unwrap();

        let ref_ktab = dir.path().join("ref.ktab");
        write_ktab(&ref_ktab, "sample", k, InputModality::Reads, 1, 1, &entries).unwrap();
        let stream_ktab = dir.path().join("stream.ktab");
        let mut kw = StreamingKtabWriter::create(
            &stream_ktab,
            "sample",
            k,
            InputModality::Reads,
            1,
            u32::MAX,
            1,
            false,
            Some(Some(dir.path())),
        )
        .unwrap();

        let mut i = 0usize;
        let mut kb = Vec::new();
        let mut cb = Vec::new();
        let mut kp = Vec::new();
        let mut cp = Vec::new();
        for b in 0..BUCKETS {
            kb.clear();
            cb.clear();
            while i < entries.len() && entries[i].0.bucket_of(k, BUCKET_BITS) == b {
                kb.push(entries[i].0);
                cb.push(entries[i].1);
                i += 1;
            }
            kp.clear();
            cp.clear();
            encode_bucket_keys(k, b, &kb, &mut kp);
            encode_bucket_counts(&cb, &mut cp);
            gw.write_bucket(b, kb.len() as u32, &kp).unwrap();
            kw.write_bucket(b, kb.len() as u32, &kp, &cp).unwrap();
        }
        gw.finish().unwrap();
        kw.finish().unwrap();

        assert_eq!(fs::read(&ref_grk).unwrap(), fs::read(&stream_grk).unwrap());
        assert_eq!(
            fs::read(&ref_ktab).unwrap(),
            fs::read(&stream_ktab).unwrap()
        );
    }

    #[test]
    fn spill_dir_name_parser_validates_strict_format() {
        assert_eq!(parse_spill_dir_pid("grm-kcount-12345-0"), Some(12345));
        assert_eq!(parse_spill_dir_pid("grm-kcount-0-1"), None);
        assert_eq!(parse_spill_dir_pid("grm-kcount-abc-1"), None);
        assert_eq!(parse_spill_dir_pid("grm-kcount-123-"), None);
        assert_eq!(parse_spill_dir_pid("grm-kcount-123-4-5"), None);
        assert_eq!(parse_spill_dir_pid("other-123-0"), None);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn proc_pid_liveness_and_stale_spill_cleanup_fail_closed() {
        use std::os::unix::fs::MetadataExt;

        // Current process is alive under real /proc.
        let my_pid = std::process::id();
        assert!(!is_pid_dead(my_pid));

        let dir = tempfile::tempdir().unwrap();
        // Empty/unmounted procfs (missing `self` dir) fails closed (never reports dead).
        let unmounted = dir.path().join("empty_proc");
        fs::create_dir(&unmounted).unwrap();
        assert!(!is_pid_dead_in_proc(&unmounted, 999_999));

        // Mounted procfs (`self/` exists): present PID is alive, absent PID is dead.
        fs::create_dir(unmounted.join("self")).unwrap();
        fs::create_dir(unmounted.join("4242")).unwrap();
        assert!(!is_pid_dead_in_proc(&unmounted, 4242));
        assert!(is_pid_dead_in_proc(&unmounted, 999_999));

        // Anonymous spill file has mode 0o600 and leaves zero visible entries.
        let spill_root = dir.path().join("spills");
        fs::create_dir(&spill_root).unwrap();
        let anon = create_anonymous_spill_file(Some(&spill_root), "modecheck").unwrap();
        assert_eq!(anon.metadata().unwrap().mode() & 0o777, 0o600);
        assert_eq!(fs::read_dir(&spill_root).unwrap().count(), 0);

        // Live PID directory owned by current UID is preserved; dead PID dir owned by
        // current UID is removed.
        let live_dir = spill_root.join(format!("grm-kcount-{my_pid}-0"));
        fs::create_dir(&live_dir).unwrap();
        let mut child = std::process::Command::new("true").spawn().unwrap();
        let dead_pid = child.id();
        let _ = child.wait().unwrap();
        let dead_dir = spill_root.join(format!("grm-kcount-{dead_pid}-0"));
        fs::create_dir(&dead_dir).unwrap();

        let removed = cleanup_stale_spill_dirs(&spill_root);
        assert_eq!(removed, 1);
        assert!(live_dir.exists());
        assert!(!dead_dir.exists());
    }

    #[test]
    fn profile_seq_reader_rejects_mixed_fasta_fastq_and_streams_fasta() {
        let dir = tempfile::tempdir().unwrap();
        let mixed = dir.path().join("mixed.fa");
        fs::write(&mixed, ">c1\nACGTACGT\n@r1\nACGTACGT\n+\nIIIIIIII\n").unwrap();
        let mut r = ProfileSeqReader::open(&mixed, true, 0).unwrap();
        let mut chunk = ProfileChunk::default();
        let err = r.fill_chunk(&mut chunk, 1024).unwrap_err();
        assert!(format!("{err:#}").contains("mixed FASTA and FASTQ"));

        let fa = dir.path().join("multi.fa");
        fs::write(&fa, ">c1 desc\r\nACGT\r\nTGCA\r\n>c2\nGGGGCCCC\n>empty\n").unwrap();
        let mut r2 = ProfileSeqReader::open(&fa, true, 0).unwrap();
        let mut recs = Vec::new();
        while r2.fill_chunk(&mut chunk, 4).unwrap() {
            for rec in &chunk.records {
                let name = String::from_utf8(
                    chunk.name_data[rec.name_start..rec.name_start + rec.name_len].to_vec(),
                )
                .unwrap();
                let seq = String::from_utf8(
                    chunk.seq_data[rec.seq_start..rec.seq_start + rec.seq_len].to_vec(),
                )
                .unwrap();
                recs.push((rec.global_idx, name, seq));
            }
        }
        assert_eq!(
            recs,
            vec![
                (0, "c1".to_string(), "ACGTTGCA".to_string()),
                (1, "c2".to_string(), "GGGGCCCC".to_string()),
                (2, "empty".to_string(), String::new()),
            ]
        );
    }

    #[test]
    fn compact_kmer_index_rejects_corrupt_and_post_decode_mutated_tables() {
        use std::sync::Arc;
        use std::sync::atomic::AtomicBool;

        let dir = tempfile::tempdir().unwrap();
        let k = 11usize;
        let space = KmerSpace64::new(k);
        let k1 = space.mix(space.canonical("ACGTACGTACG").unwrap());
        let k2 = space.mix(space.canonical("CCGGTTAAGGC").unwrap());
        let mut keys = vec![k1, k2];
        keys.sort_unstable();
        let counted: Vec<(u64, u32)> = vec![(keys[0], 3), (keys[1], 7)];
        let presence: Vec<(u64, u32)> = vec![(keys[0], 1), (keys[1], 1)];

        let grk_path = dir.path().join("idx.grk");
        write_gr_kset(&grk_path, "sample", k, InputModality::Assembly, &keys).unwrap();
        let ktab_path = dir.path().join("idx.ktab");
        write_ktab(
            &ktab_path,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &counted,
        )
        .unwrap();
        let ktab_pres_path = dir.path().join("idx_pres.ktab");
        write_ktab(
            &ktab_pres_path,
            "sample",
            k,
            InputModality::Assembly,
            1,
            0,
            &presence,
        )
        .unwrap();

        let cases: &[(&str, &Path, bool, usize)] = &[
            ("grk", &grk_path, true, GRK_DIGEST_START),
            ("ktab_counted", &ktab_path, false, KTAB_DIGEST_START),
            ("ktab_presence", &ktab_pres_path, false, KTAB_DIGEST_START),
        ];

        for &(label, orig, is_grk, slot_start) in cases {
            // 1) Intact file loads cleanly and runs the post-decode hook.
            let ran = Arc::new(AtomicBool::new(false));
            let ran_hook = Arc::clone(&ran);
            let idx = {
                let _guard = set_after_index_decode_hook(move |_| {
                    ran_hook.store(true, Ordering::SeqCst);
                });
                CompactKmerIndex::<u64>::load_from_table(orig, is_grk).unwrap()
            };
            assert!(ran.load(Ordering::SeqCst), "{label}: hook did not run");
            assert_eq!(idx.keys, keys);

            // 2) Pre-open digest corruption is rejected on open_verified.
            let pre_bad = dir.path().join(format!("{label}_pre_bad"));
            let mut bytes = fs::read(orig).unwrap();
            bytes[slot_start] ^= 0x01;
            fs::write(&pre_bad, &bytes).unwrap();
            let err = CompactKmerIndex::<u64>::load_from_table(&pre_bad, is_grk)
                .err()
                .expect("corrupted table must fail");
            assert!(
                format!("{err:#}").contains("SHA-256 integrity check failed"),
                "{label}: unexpected pre-open error {err:#}"
            );

            // 3) Post-decode digest-slot mutation is rejected by verify_digest_slot_and_len.
            let slot_mut = dir.path().join(format!("{label}_slot_mut"));
            fs::copy(orig, &slot_mut).unwrap();
            let ran = Arc::new(AtomicBool::new(false));
            let ran_hook = Arc::clone(&ran);
            let err = {
                let _guard = set_after_index_decode_hook(move |p| {
                    if !ran_hook.swap(true, Ordering::SeqCst) {
                        let f = OpenOptions::new().read(true).write(true).open(p).unwrap();
                        let mut b = [0u8; 1];
                        f.read_exact_at(&mut b, (slot_start + 7) as u64).unwrap();
                        b[0] ^= 0x80;
                        f.write_all_at(&b, (slot_start + 7) as u64).unwrap();
                    }
                });
                CompactKmerIndex::<u64>::load_from_table(&slot_mut, is_grk)
                    .err()
                    .expect("post-decode digest slot mutation must fail")
            };
            assert!(ran.load(Ordering::SeqCst), "{label}: slot hook did not run");
            assert!(
                format!("{err:#}").contains("digest slot changed"),
                "{label}: unexpected post-decode slot error {err:#}"
            );

            // 4) Post-decode trailing-byte append is rejected by verify_digest_slot_and_len.
            let len_mut = dir.path().join(format!("{label}_len_mut"));
            fs::copy(orig, &len_mut).unwrap();
            let ran = Arc::new(AtomicBool::new(false));
            let ran_hook = Arc::clone(&ran);
            let err = {
                let _guard = set_after_index_decode_hook(move |p| {
                    if !ran_hook.swap(true, Ordering::SeqCst) {
                        let mut f = OpenOptions::new().append(true).open(p).unwrap();
                        f.write_all(b"X").unwrap();
                    }
                });
                CompactKmerIndex::<u64>::load_from_table(&len_mut, is_grk)
                    .err()
                    .expect("post-decode length growth must fail")
            };
            assert!(ran.load(Ordering::SeqCst), "{label}: len hook did not run");
            assert!(
                format!("{err:#}").contains("file length changed"),
                "{label}: unexpected post-decode length error {err:#}"
            );
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_skips_other_uid_dirs() {
        use std::os::unix::fs::MetadataExt;

        let dir = tempfile::tempdir().unwrap();
        let spill_root = dir.path().join("spills");
        fs::create_dir(&spill_root).unwrap();

        let my_uid = fs::metadata("/proc/self").unwrap().uid();
        let mut child = std::process::Command::new("true").spawn().unwrap();
        let dead_pid = child.id();
        let _ = child.wait().unwrap();

        let dead_dir = spill_root.join(format!("grm-kcount-{dead_pid}-0"));
        fs::create_dir(&dead_dir).unwrap();

        // Calling cleanup as a different UID must NOT remove our dead-PID directory.
        let removed_other = cleanup_stale_spill_dirs_for_uid(&spill_root, my_uid.wrapping_add(1));
        assert_eq!(removed_other, 0);
        assert!(dead_dir.exists());

        // Calling cleanup as the owning UID removes the dead-PID directory.
        let removed_same = cleanup_stale_spill_dirs_for_uid(&spill_root, my_uid);
        assert_eq!(removed_same, 1);
        assert!(!dead_dir.exists());
    }

    #[cfg(unix)]
    #[test]
    fn create_spill_dir_enforces_private_0700_mode() {
        use std::os::unix::fs::MetadataExt;

        let dir = tempfile::tempdir().unwrap();
        let spill_dir = create_spill_dir(dir.path()).unwrap();
        let mode = fs::symlink_metadata(&spill_dir).unwrap().mode() & 0o777;
        assert_eq!(mode, 0o700, "spill dir mode was {mode:#o}, expected 0o700");
        fs::remove_dir(&spill_dir).unwrap();
    }

    #[test]
    fn effective_workers_scales_with_memory_budget() {
        assert_eq!(effective_workers(1), 1);
        assert_eq!(effective_workers(64), 1);
        assert_eq!(effective_workers(96), 1);
        let threads = rayon::current_num_threads().max(1);
        assert_eq!(effective_workers(97), threads.min(2));
        assert_eq!(effective_workers(192), threads.min(2));
        assert_eq!(effective_workers(193), threads.min(4));
        assert_eq!(effective_workers(384), threads.min(4));
        assert_eq!(effective_workers(385), threads);
        assert_eq!(effective_workers(512), threads);
        assert!(effective_workers(97) <= 2);
        assert!(effective_workers(192) <= 2);
        assert!(effective_workers(193) <= 4);
        assert!(effective_workers(384) <= 4);
    }

    #[test]
    fn profile_writer_clears_saturated_counts_when_max_below_cap() {
        let dir = tempfile::tempdir().unwrap();
        let k = 11usize;
        let space = KmerSpace64::new(k);
        let kmer_str = "ACGTACGTACG";
        let key = space.mix(space.canonical(kmer_str).unwrap());
        let ktab_path = dir.path().join("unsat.ktab");
        write_ktab(
            &ktab_path,
            "sample",
            k,
            InputModality::Assembly,
            1,
            0,
            &[(key, 5)],
        )
        .unwrap();

        let fa_path = dir.path().join("unsat.fa");
        fs::write(&fa_path, format!(">c1\n{kmer_str}\n")).unwrap();
        let prof_path = dir.path().join("unsat.prof.bin");
        write_profiles_indexed_streaming::<u64>(
            &[fa_path],
            &ktab_path,
            false,
            &prof_path,
            k,
            InputModality::Assembly,
            1,
            0,
            false,
            64,
            64 * 1024 * 1024,
        )
        .unwrap();

        let (phdr, profs) = read_profiles_verified(&prof_path).unwrap();
        assert_eq!(phdr.max_count_observed, 5);
        assert_eq!(phdr.saturated_counts, 0);
        assert_eq!(profs[0].counts, vec![5]);
    }

    #[test]
    fn n50_exact_half_boundary_uses_ge_for_large_and_small_contigs() {
        let mut large_half = LenHistogram::new();
        for &len in &[8_000u64, 5_000, 3_000] {
            large_half.add(len);
        }
        assert_eq!(large_half.n50(16_000), 8_000);

        let mut small_half = LenHistogram::new();
        for &len in &[800u64, 500, 300] {
            small_half.add(len);
        }
        assert_eq!(small_half.n50(1_600), 800);
    }

    #[test]
    fn partition_stats_merge_from_sums_saturated_total() {
        let mut left = PartitionStats::new();
        left.distinct_total = 10;
        left.distinct_retained = 8;
        left.total_occurrences = 50;
        left.max_obs = u32::MAX;
        left.max_retained = u32::MAX;
        left.saturated_total = 3;
        left.saturated_retained = 2;

        let mut right = PartitionStats::new();
        right.distinct_total = 12;
        right.distinct_retained = 9;
        right.total_occurrences = 70;
        right.max_obs = u32::MAX;
        right.max_retained = u32::MAX;
        right.saturated_total = 5;
        right.saturated_retained = 4;

        left.merge_from(right);
        assert_eq!(left.saturated_total, 8);
        assert_eq!(left.saturated_retained, 6);
        assert_eq!(left.distinct_total, 22);
        assert_eq!(left.distinct_retained, 17);
        assert_eq!(left.total_occurrences, 120);

        let mut zero_left = PartitionStats::new();
        let mut nonzero_right = PartitionStats::new();
        nonzero_right.saturated_total = 4;
        nonzero_right.saturated_retained = 1;
        zero_left.merge_from(nonzero_right);
        assert_eq!(zero_left.saturated_total, 4);
        assert_eq!(zero_left.saturated_retained, 1);
    }

    #[test]
    fn stage3_sort_workers_and_bounded_pool_never_oversubscribe() {
        // Synthetic / made-up integer key-count pairs; no real sequence data.
        assert_eq!(stage3_sort_workers(1, 4, 10_000), 1);
        assert_eq!(stage3_sort_workers(8, 0, 10_000), 1);
        assert_eq!(stage3_sort_workers(8, 1, 10_000), 1);
        assert_eq!(stage3_sort_workers(8, 4, 4095), 1);
        assert_eq!(stage3_sort_workers(2, 4, 4096), 2);
        assert_eq!(stage3_sort_workers(3, 4, 4096), 3);
        assert_eq!(stage3_sort_workers(4, 4, 4096), 4);
        assert_eq!(stage3_sort_workers(8, 4, 4096), 4);
        assert_eq!(stage3_sort_workers(8, 8, 4096), 4);
        assert_eq!(stage3_sort_workers(8, 2, 4096), 2);
        assert_eq!(stage3_sort_workers(8, 3, 4096), 3);

        // Verify exact budget boundaries with effective_workers.
        assert_eq!(stage3_sort_workers(effective_workers(1), 4, 4096), 1);
        assert_eq!(stage3_sort_workers(effective_workers(64), 4, 4096), 1);
        assert_eq!(stage3_sort_workers(effective_workers(96), 4, 4096), 1);
        let threads = rayon::current_num_threads().max(1);
        assert_eq!(
            stage3_sort_workers(effective_workers(97), 4, 4096),
            threads.min(2)
        );
        assert_eq!(
            stage3_sort_workers(effective_workers(192), 4, 4096),
            threads.min(2)
        );
        assert_eq!(
            stage3_sort_workers(effective_workers(193), 4, 4096),
            threads.min(4)
        );
        assert_eq!(
            stage3_sort_workers(effective_workers(384), 4, 4096),
            threads.min(4)
        );
        assert_eq!(
            stage3_sort_workers(effective_workers(385), 4, 4096),
            threads.min(4)
        );
        assert_eq!(
            stage3_sort_workers(effective_workers(512), 4, 4096),
            threads.min(4)
        );

        // Run inside a dedicated 4-thread Rayon pool with worker_cap = 2 across
        // 8 synthetic buckets; peak concurrent sort tasks must stay <= 2.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let mut buckets: Vec<Vec<(u64, u32)>> = (0..8u64)
            .map(|b| {
                (0..32u64)
                    .rev()
                    .map(|i| (b * 100 + i, (i as u32) + 1))
                    .collect()
            })
            .collect();
        let active = AtomicUsize::new(0);
        let peak = AtomicUsize::new(0);
        pool.install(|| {
            sort_sub_buckets_with_cap(&mut buckets, 2, |entries| {
                let cur = active.fetch_add(1, Ordering::SeqCst) + 1;
                peak.fetch_max(cur, Ordering::SeqCst);
                std::thread::sleep(std::time::Duration::from_millis(15));
                entries.sort_unstable_by_key(|&(key, _)| key);
                active.fetch_sub(1, Ordering::SeqCst);
            });
        });
        assert!(
            peak.load(Ordering::SeqCst) <= 2,
            "Stage 3 sort oversubscribed worker_cap=2 with peak={}",
            peak.load(Ordering::SeqCst)
        );
        for (b, entries) in buckets.iter().enumerate() {
            assert_eq!(entries.len(), 32);
            assert!(
                entries.windows(2).all(|w| w[0].0 < w[1].0),
                "bucket {b} not strictly sorted"
            );
        }
    }

    #[test]
    fn streaming_bucket_encoder_matches_format_encoder_across_all_count_modes_and_k() {
        // Synthetic / made-up keys and count profiles; no real sequence data.
        let dir = tempfile::tempdir().unwrap();

        fn write_runs<K: KmerKey>(
            entries: &[(K, u32)],
            n_runs: usize,
            tmp_dir: &Path,
        ) -> (File, Vec<Stage3RunMeta<K>>) {
            let mut per_run: Vec<Vec<(K, u32)>> = vec![Vec::new(); n_runs];
            for (idx, &item) in entries.iter().enumerate() {
                per_run[idx % n_runs].push(item);
            }
            let file = create_anonymous_spill_file(Some(tmp_dir), "test_s3_runs").unwrap();
            let mut w = BufWriter::new(file);
            let mut pos = 0u64;
            let entry_bytes = (K::WIDTH_BYTES + 4) as u64;
            let mut metas = Vec::new();
            for mut run in per_run {
                if run.is_empty() {
                    continue;
                }
                run.sort_unstable_by_key(|&(key, _)| key);
                let start = pos;
                let last_key = run.last().unwrap().0;
                for &(key, c) in &run {
                    key.with_le_bytes(|kb| w.write_all(kb).unwrap());
                    w.write_all(&c.to_le_bytes()).unwrap();
                }
                let len_bytes = (run.len() as u64) * entry_bytes;
                pos += len_bytes;
                metas.push(Stage3RunMeta {
                    offset: start,
                    len_bytes,
                    n_entries: run.len() as u64,
                    last_key,
                });
            }
            w.flush().unwrap();
            (w.into_inner().unwrap(), metas)
        }

        // 1) Multi-pass fan-in compaction check (7 runs compacted at fanin = 2).
        let bucket = 3usize;
        let k31 = 31usize;
        let floor31 = u64::bucket_floor(bucket, k31, BUCKET_BITS);
        let fanin_entries: Vec<(u64, u32)> = (0..70u64)
            .map(|i| (floor31 + i * 17 + 5, ((i % 5) as u32) + 1))
            .collect();
        let (fanin_file, fanin_runs) = write_runs(&fanin_entries, 7, dir.path());
        assert_eq!(fanin_runs.len(), 7);
        let (compacted, owned_opt) = compact_stage3_runs_if_needed(
            bucket,
            fanin_runs,
            &fanin_file,
            Some(dir.path()),
            4096,
            2,
        )
        .unwrap();
        assert!(compacted.len() <= 2);
        assert!(owned_opt.is_some());
        drop(owned_opt);
        drop(fanin_file);

        // 2) Exact byte-for-byte parity across ALL_ONE, TIERED tie (4 == 4),
        // TIERED full range, and U16_ESC (including 0xFFFF escape at 65_535/u32::MAX)
        // for both u64 (k = 5, 15, 31, 32) and u128 (k = 33, 64).
        let count_cases: &[(&str, &[u32])] = &[
            ("all_one", &[1, 1, 1, 1, 1, 1, 1]),
            ("tiered_exact_tie", &[10, 254]),
            (
                "tiered_bounds",
                &[1, 1, 1, 1, 253, 254, 65_534, 65_535, 65_536, u32::MAX],
            ),
            (
                "u16_esc_bounds",
                &[254, 255, 1000, 65_534, 65_535, 65_536, u32::MAX],
            ),
        ];

        for &(label, counts_pat) in count_cases {
            for &k in &[15usize, 31, 32] {
                let floor = u64::bucket_floor(bucket, k, BUCKET_BITS);
                let entries: Vec<(u64, u32)> = counts_pat
                    .iter()
                    .enumerate()
                    .map(|(i, &c)| (floor + (i as u64) * 97 + 3, c))
                    .collect();
                let keys: Vec<u64> = entries.iter().map(|&(key, _)| key).collect();
                let sat = entries.iter().filter(|&&(_, c)| c == u32::MAX).count() as u64;
                let max_c = entries.iter().map(|&(_, c)| c).max().unwrap_or(0);
                let pres = entries.iter().all(|&(_, c)| c == 1);

                let ref_ktab = dir.path().join(format!("ref_{label}_k{k}.ktab"));
                let ref_grk = dir.path().join(format!("ref_{label}_k{k}.grk"));
                write_ktab(
                    &ref_ktab,
                    "sample",
                    k,
                    InputModality::Reads,
                    1,
                    sat,
                    &entries,
                )
                .unwrap();
                write_gr_kset(&ref_grk, "sample", k, InputModality::Reads, &keys).unwrap();

                let (runs_file, runs) = write_runs(&entries, 5, dir.path());
                let st_ktab = dir.path().join(format!("st_{label}_k{k}.ktab"));
                let st_grk = dir.path().join(format!("st_{label}_k{k}.grk"));
                let mut out_state = Stage3OutputState {
                    primary_ktab: Some(
                        StreamingKtabWriter::create(
                            &st_ktab,
                            "sample",
                            k,
                            InputModality::Reads,
                            1,
                            max_c,
                            sat,
                            pres,
                            Some(Some(dir.path())),
                        )
                        .unwrap(),
                    ),
                    primary_grk: None,
                    sidecar_grk: Some(
                        StreamingGrkWriter::create(&st_grk, "sample", k, InputModality::Reads)
                            .unwrap(),
                    ),
                    fnv: Fnv::new(),
                    keys_sha: Sha256Context::new(&SHA256),
                    counts_sha: Sha256Context::new(&SHA256),
                    sketch_hex: Vec::new(),
                    sketch_size: 4,
                    presence_only: pres,
                };
                let mut kbuf = Vec::new();
                let mut cbuf = Vec::new();
                for b in 0..BUCKETS {
                    if b == bucket {
                        encode_stage3_bucket_streaming(
                            b,
                            k,
                            runs.clone(),
                            &runs_file,
                            Some(dir.path()),
                            2048,
                            2,
                            &mut out_state,
                            &mut kbuf,
                            &mut cbuf,
                        )
                        .unwrap();
                    } else {
                        out_state.write_bucket(b, 0, &[], &[]).unwrap();
                    }
                }
                let (_, _, _, sketch) = out_state.finish().unwrap();
                assert_eq!(sketch.len(), entries.len().min(4));
                assert_eq!(
                    fs::read(&ref_ktab).unwrap(),
                    fs::read(&st_ktab).unwrap(),
                    "ktab mismatch for {label} k={k}"
                );
                assert_eq!(
                    fs::read(&ref_grk).unwrap(),
                    fs::read(&st_grk).unwrap(),
                    "grk mismatch for {label} k={k}"
                );
            }

            for &k in &[33usize, 64] {
                let floor = u128::bucket_floor(bucket, k, BUCKET_BITS);
                let entries: Vec<(u128, u32)> = counts_pat
                    .iter()
                    .enumerate()
                    .map(|(i, &c)| (floor + (i as u128) * 1021 + 11, c))
                    .collect();
                let keys: Vec<u128> = entries.iter().map(|&(key, _)| key).collect();
                let sat = entries.iter().filter(|&&(_, c)| c == u32::MAX).count() as u64;
                let max_c = entries.iter().map(|&(_, c)| c).max().unwrap_or(0);
                let pres = entries.iter().all(|&(_, c)| c == 1);

                let ref_ktab = dir.path().join(format!("ref_{label}_k{k}.ktab"));
                let ref_grk = dir.path().join(format!("ref_{label}_k{k}.grk"));
                write_ktab(
                    &ref_ktab,
                    "sample",
                    k,
                    InputModality::Reads,
                    1,
                    sat,
                    &entries,
                )
                .unwrap();
                write_gr_kset(&ref_grk, "sample", k, InputModality::Reads, &keys).unwrap();

                let (runs_file, runs) = write_runs(&entries, 5, dir.path());
                let st_ktab = dir.path().join(format!("st_{label}_k{k}.ktab"));
                let st_grk = dir.path().join(format!("st_{label}_k{k}.grk"));
                let mut out_state = Stage3OutputState {
                    primary_ktab: Some(
                        StreamingKtabWriter::create(
                            &st_ktab,
                            "sample",
                            k,
                            InputModality::Reads,
                            1,
                            max_c,
                            sat,
                            pres,
                            Some(Some(dir.path())),
                        )
                        .unwrap(),
                    ),
                    primary_grk: None,
                    sidecar_grk: Some(
                        StreamingGrkWriter::create(&st_grk, "sample", k, InputModality::Reads)
                            .unwrap(),
                    ),
                    fnv: Fnv::new(),
                    keys_sha: Sha256Context::new(&SHA256),
                    counts_sha: Sha256Context::new(&SHA256),
                    sketch_hex: Vec::new(),
                    sketch_size: 4,
                    presence_only: pres,
                };
                let mut kbuf = Vec::new();
                let mut cbuf = Vec::new();
                for b in 0..BUCKETS {
                    if b == bucket {
                        encode_stage3_bucket_streaming(
                            b,
                            k,
                            runs.clone(),
                            &runs_file,
                            Some(dir.path()),
                            2048,
                            2,
                            &mut out_state,
                            &mut kbuf,
                            &mut cbuf,
                        )
                        .unwrap();
                    } else {
                        out_state.write_bucket(b, 0, &[], &[]).unwrap();
                    }
                }
                let _ = out_state.finish().unwrap();
                assert_eq!(
                    fs::read(&ref_ktab).unwrap(),
                    fs::read(&st_ktab).unwrap(),
                    "ktab mismatch for {label} k={k}"
                );
                assert_eq!(
                    fs::read(&ref_grk).unwrap(),
                    fs::read(&st_grk).unwrap(),
                    "grk mismatch for {label} k={k}"
                );
            }
        }

        // 3) Counted .ktab where bucket 3 has all-1 counts (COUNT_MODE_ALL_ONE)
        // while bucket 4 has count 5 (so table presence_only == false).
        let f3 = u64::bucket_floor(3, k31, BUCKET_BITS);
        let f4 = u64::bucket_floor(4, k31, BUCKET_BITS);
        let b3_entries: Vec<(u64, u32)> = (0..6u64).map(|i| (f3 + i * 31 + 1, 1)).collect();
        let b4_entries: Vec<(u64, u32)> = vec![(f4 + 7, 5)];
        let mut combined_entries = b3_entries.clone();
        combined_entries.extend_from_slice(&b4_entries);
        let ref_all_one_counted = dir.path().join("ref_all_one_counted.ktab");
        write_ktab(
            &ref_all_one_counted,
            "sample",
            k31,
            InputModality::Reads,
            1,
            0,
            &combined_entries,
        )
        .unwrap();
        let (r3_file, r3_runs) = write_runs(&b3_entries, 3, dir.path());
        let (r4_file, r4_runs) = write_runs(&b4_entries, 1, dir.path());
        let st_all_one_counted = dir.path().join("st_all_one_counted.ktab");
        let mut out_ao = Stage3OutputState {
            primary_ktab: Some(
                StreamingKtabWriter::create(
                    &st_all_one_counted,
                    "sample",
                    k31,
                    InputModality::Reads,
                    1,
                    5,
                    0,
                    false,
                    Some(Some(dir.path())),
                )
                .unwrap(),
            ),
            primary_grk: None,
            sidecar_grk: None,
            fnv: Fnv::new(),
            keys_sha: Sha256Context::new(&SHA256),
            counts_sha: Sha256Context::new(&SHA256),
            sketch_hex: Vec::new(),
            sketch_size: 4,
            presence_only: false,
        };
        let mut kbuf = Vec::new();
        let mut cbuf = Vec::new();
        for b in 0..BUCKETS {
            if b == 3 {
                encode_stage3_bucket_streaming(
                    b,
                    k31,
                    r3_runs.clone(),
                    &r3_file,
                    Some(dir.path()),
                    2048,
                    2,
                    &mut out_ao,
                    &mut kbuf,
                    &mut cbuf,
                )
                .unwrap();
            } else if b == 4 {
                encode_stage3_bucket_streaming(
                    b,
                    k31,
                    r4_runs.clone(),
                    &r4_file,
                    Some(dir.path()),
                    2048,
                    2,
                    &mut out_ao,
                    &mut kbuf,
                    &mut cbuf,
                )
                .unwrap();
            } else {
                out_ao.write_bucket(b, 0, &[], &[]).unwrap();
            }
        }
        let _ = out_ao.finish().unwrap();
        assert_eq!(
            fs::read(&ref_all_one_counted).unwrap(),
            fs::read(&st_all_one_counted).unwrap()
        );

        // 4) k = 5 edge case (low_bits = 0, single key at exact bucket floor).
        let floor5 = u64::bucket_floor(bucket, 5, BUCKET_BITS);
        let entries5 = vec![(floor5, 7u32)];
        let ref_k5 = dir.path().join("ref_k5.ktab");
        write_ktab(
            &ref_k5,
            "sample",
            5,
            InputModality::Assembly,
            1,
            0,
            &entries5,
        )
        .unwrap();
        let (runs5_file, runs5) = write_runs(&entries5, 1, dir.path());
        let st_k5 = dir.path().join("st_k5.ktab");
        let mut out5 = Stage3OutputState {
            primary_ktab: Some(
                StreamingKtabWriter::create(
                    &st_k5,
                    "sample",
                    5,
                    InputModality::Assembly,
                    1,
                    7,
                    0,
                    false,
                    Some(Some(dir.path())),
                )
                .unwrap(),
            ),
            primary_grk: None,
            sidecar_grk: None,
            fnv: Fnv::new(),
            keys_sha: Sha256Context::new(&SHA256),
            counts_sha: Sha256Context::new(&SHA256),
            sketch_hex: Vec::new(),
            sketch_size: 4,
            presence_only: false,
        };
        let mut kbuf = Vec::new();
        let mut cbuf = Vec::new();
        for b in 0..BUCKETS {
            if b == bucket {
                encode_stage3_bucket_streaming(
                    b,
                    5,
                    runs5.clone(),
                    &runs5_file,
                    Some(dir.path()),
                    2048,
                    2,
                    &mut out5,
                    &mut kbuf,
                    &mut cbuf,
                )
                .unwrap();
            } else {
                out5.write_bucket(b, 0, &[], &[]).unwrap();
            }
        }
        let _ = out5.finish().unwrap();
        assert_eq!(fs::read(&ref_k5).unwrap(), fs::read(&st_k5).unwrap());
    }

    #[test]
    fn stage3_external_run_sort_and_multipass_merge_match_in_memory_byte_for_byte() {
        // Synthetic / made-up pseudorandom DNA sequence generated from a fixed
        // integer seed; no real genomic sequence or accession.
        let dir = tempfile::tempdir().unwrap();
        let mut state = 0x1234_5678_9abc_def0u64;
        let mut seq = String::with_capacity(140_000);
        for _ in 0..140_000 {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            let base = b"ACGT"[(state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 62) as usize];
            seq.push(base as char);
        }
        let fa_path = dir.path().join("syn_stage3.fa");
        // Emit two copies of the first 20,000 bp plus the full 140,000 bp so
        // both count=1 and count>=2 k-mers appear across all 256 super-buckets.
        fs::write(&fa_path, format!(">s1\n{seq}\n>s2\n{}\n", &seq[..20_000])).unwrap();

        for &k in &[31usize, 35] {
            let tmp_spill = dir.path().join(format!("tmp_k{k}"));
            fs::create_dir_all(&tmp_spill).unwrap();

            let mem_ktab = dir.path().join(format!("mem_k{k}.ktab"));
            let mem_grk = dir.path().join(format!("mem_k{k}.grk"));
            let mem_prof = dir.path().join(format!("mem_k{k}.prof.bin"));
            let sum_mem = count_inputs(
                std::slice::from_ref(&fa_path),
                &CountConfig {
                    k,
                    max_memory_mb: 512,
                    sketch_size: 64,
                    out_path: mem_ktab.clone(),
                    gr_kset_out: Some(mem_grk.clone()),
                    profile_out: Some(mem_prof.clone()),
                    ..Default::default()
                },
            )
            .unwrap();
            assert!(!sum_mem.spilled_to_disk);

            let ext_ktab = dir.path().join(format!("ext_k{k}.ktab"));
            let ext_grk = dir.path().join(format!("ext_k{k}.grk"));
            let ext_prof = dir.path().join(format!("ext_k{k}.prof.bin"));
            let _ = take_stage3_external_spills();
            let sum_ext = {
                // Force Stage 3 external-run spilling and multi-pass fan-in = 2
                // compaction on every super-bucket.
                let _budget_guard = set_stage3_budget_override_hook(4096);
                let _fanin_guard = set_stage3_fanin_override_hook(2);
                count_inputs(
                    std::slice::from_ref(&fa_path),
                    &CountConfig {
                        k,
                        max_memory_mb: 1,
                        sketch_size: 64,
                        tmp_dir: Some(tmp_spill.clone()),
                        out_path: ext_ktab.clone(),
                        gr_kset_out: Some(ext_grk.clone()),
                        profile_out: Some(ext_prof.clone()),
                        ..Default::default()
                    },
                )
                .unwrap()
            };
            let ext_spills = take_stage3_external_spills();
            assert!(
                ext_spills > 0,
                "k={k}: expected Stage 3 external-run path to execute"
            );
            assert!(sum_ext.spilled_to_disk);
            assert_eq!(sum_ext.fnv64, sum_mem.fnv64);
            assert_eq!(sum_ext.keys_sha256, sum_mem.keys_sha256);
            assert_eq!(sum_ext.counts_sha256, sum_mem.counts_sha256);
            assert_eq!(sum_ext.sketch_hex, sum_mem.sketch_hex);
            assert_eq!(sum_ext.histogram, sum_mem.histogram);
            assert_eq!(fs::read(&ext_ktab).unwrap(), fs::read(&mem_ktab).unwrap());
            assert_eq!(fs::read(&ext_grk).unwrap(), fs::read(&mem_grk).unwrap());
            assert_eq!(fs::read(&ext_prof).unwrap(), fs::read(&mem_prof).unwrap());
            assert_eq!(
                fs::read_dir(&tmp_spill).unwrap().count(),
                0,
                "k={k}: leftover spill entries after Stage 3 external merge"
            );
        }
    }

    fn staging_part_files_in(dir: &Path) -> Vec<PathBuf> {
        let mut out: Vec<PathBuf> = fs::read_dir(dir)
            .unwrap()
            .flatten()
            .map(|e| e.path())
            .filter(|p| {
                p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|s| s.contains(".part"))
            })
            .collect();
        out.sort();
        out
    }

    #[test]
    fn part_file_guard_cleans_own_inode_on_error_and_preserves_replaced_live_file() {
        use std::os::unix::fs::{MetadataExt, symlink};
        use std::sync::Arc;

        // Synthetic / made-up files only; no real sequence data.
        let dir = tempfile::tempdir().unwrap();

        // 1) Dropping an armed guard removes its own unique staging file,
        // without touching a stale `.part` file or another concurrent staging file.
        let p1_target = dir.path().join("drop_me.ktab");
        let stale_part = confine::suffixed(&p1_target, ".part");
        fs::write(&stale_part, b"stale-part-from-crash").unwrap();
        let (p1_a_path, p1_b_path);
        {
            let (mut fa, ga) = PartFileGuard::create_rw(&p1_target).unwrap();
            let (mut fb, gb) = PartFileGuard::create_rw(&p1_target).unwrap();
            p1_a_path = ga.path().to_path_buf();
            p1_b_path = gb.path().to_path_buf();
            assert_ne!(p1_a_path, p1_b_path, "concurrent staging paths must differ");
            assert_ne!(p1_a_path, stale_part);
            assert_eq!(fa.metadata().unwrap().mode() & 0o777, 0o600);
            assert_eq!(fb.metadata().unwrap().mode() & 0o777, 0o600);
            fa.write_all(b"synthetic-partial-a").unwrap();
            fb.write_all(b"synthetic-partial-b").unwrap();
            assert!(p1_a_path.is_file() && p1_b_path.is_file());
        }
        assert!(
            !p1_a_path.exists() && !p1_b_path.exists(),
            "armed PartFileGuards must remove their unique staging files on drop"
        );
        assert_eq!(
            fs::read(&stale_part).unwrap(),
            b"stale-part-from-crash",
            "unique staging creation must never delete an existing .part file"
        );
        fs::remove_file(&stale_part).unwrap();

        // 2) `finish_into` failing (e.g. target became a symlink) removes the
        // unique staging file while leaving the symlink and its target untouched.
        let p2_target = dir.path().join("blocked.ktab");
        let p2_victim = dir.path().join("victim.txt");
        fs::write(&p2_victim, b"synthetic-keep").unwrap();
        symlink(&p2_victim, &p2_target).unwrap();
        let (mut f2, guard2) = PartFileGuard::create_rw(&p2_target).unwrap();
        let p2_part = guard2.path().to_path_buf();
        f2.write_all(b"synthetic-data").unwrap();
        drop(f2);
        assert!(guard2.finish_into(&p2_target).is_err());
        assert!(
            !p2_part.exists(),
            "failed finish_into must clean up its unique staging file"
        );
        assert_eq!(fs::read(&p2_victim).unwrap(), b"synthetic-keep");

        // 3) If a staging path was replaced concurrently by a live file (new
        // inode), dropping the old armed guard MUST NOT delete the replacement.
        let p3_target = dir.path().join("live_replaced.ktab");
        let p3_part;
        {
            let (f3, guard3) = PartFileGuard::create_rw(&p3_target).unwrap();
            p3_part = guard3.path().to_path_buf();
            drop(f3);
            let live_tmp = dir.path().join("other_live.tmp");
            fs::write(&live_tmp, b"live-process-bytes").unwrap();
            fs::rename(&live_tmp, &p3_part).unwrap();
        }
        assert!(
            p3_part.is_file(),
            "live replaced staging file must be preserved"
        );
        assert_eq!(fs::read(&p3_part).unwrap(), b"live-process-bytes");
        fs::remove_file(&p3_part).unwrap();

        // 4) If a staging path was replaced by a symlink, dropping the guard
        // MUST NOT delete the symlink or its target.
        let p4_target = dir.path().join("symlink_replaced.ktab");
        let p4_part;
        {
            let (f4, guard4) = PartFileGuard::create_rw(&p4_target).unwrap();
            p4_part = guard4.path().to_path_buf();
            drop(f4);
            fs::remove_file(&p4_part).unwrap();
            symlink(&p2_victim, &p4_part).unwrap();
        }
        assert!(
            p4_part.is_symlink(),
            "symlink at staging path must not be removed"
        );
        assert_eq!(fs::read(&p2_victim).unwrap(), b"synthetic-keep");
        fs::remove_file(&p4_part).unwrap();

        // 5) StreamingKtabWriter::create failing during `stage3_counts` spill
        // creation (when tmp_base is a regular file) must clean up its staging file.
        let spill_err_dir = dir.path().join("spill_create_err");
        fs::create_dir(&spill_err_dir).unwrap();
        let not_a_dir = dir.path().join("not_a_dir");
        fs::write(&not_a_dir, b"synthetic").unwrap();
        let fail_ktab = spill_err_dir.join("fail_spill.ktab");
        let res = StreamingKtabWriter::create(
            &fail_ktab,
            "sample",
            11,
            InputModality::Assembly,
            1,
            5,
            0,
            false,
            Some(Some(&not_a_dir)),
        );
        assert!(res.is_err());
        assert!(
            staging_part_files_in(&spill_err_dir).is_empty(),
            "StreamingKtabWriter::create must clean up staging file on spill creation error"
        );

        // 6) write_profiles_indexed_streaming failing at `replace_with` must
        // clean up its unique staging file and leave the blocking target intact.
        let prof_dir = dir.path().join("prof_err");
        fs::create_dir(&prof_dir).unwrap();
        let k = 11usize;
        let space = KmerSpace64::new(k);
        let kmer = "ACGTACGTACG";
        let key = space.mix(space.canonical(kmer).unwrap());
        let ktab_path = prof_dir.join("p_src.ktab");
        write_ktab(
            &ktab_path,
            "sample",
            k,
            InputModality::Assembly,
            1,
            0,
            &[(key, 3)],
        )
        .unwrap();
        let fa_path = prof_dir.join("p_src.fa");
        fs::write(&fa_path, format!(">s1\n{kmer}\n")).unwrap();
        let prof_target = prof_dir.join("p_blocked.prof.bin");
        let err = {
            let _hook = set_before_profile_replace_hook(move |p| {
                fs::create_dir(p).unwrap();
            });
            write_profiles_indexed_streaming::<u64>(
                &[fa_path],
                &ktab_path,
                false,
                &prof_target,
                k,
                InputModality::Assembly,
                0,
                0,
                false,
                64,
                64 * 1024 * 1024,
            )
            .unwrap_err()
        };
        assert!(
            format!("{err:#}").contains("non-regular-file"),
            "unexpected profile replace error: {err:#}"
        );
        assert!(prof_target.is_dir());
        assert!(
            staging_part_files_in(&prof_dir).is_empty(),
            "write_profiles_indexed_streaming leaked staging file after replace_with failure"
        );

        // 7) Full `count_inputs` failing during Stage 3 external spill AFTER
        // both `.ktab` and `.grk` unique staging files already exist on disk
        // must exercise PartFileGuard::drop, delete both staging files, and
        // preserve pre-existing files at the target paths unmodified.
        let s3_fail_dir = dir.path().join("stage3_spill_after_staging");
        fs::create_dir(&s3_fail_dir).unwrap();
        let mut st = 0x55aa_1234_9876_fedcu64;
        let mut syn_seq = String::with_capacity(100_000);
        for _ in 0..100_000 {
            st ^= st >> 12;
            st ^= st << 25;
            st ^= st >> 27;
            let b = b"ACGT"[(st.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 62) as usize];
            syn_seq.push(b as char);
        }
        let s3_fa = s3_fail_dir.join("syn.fa");
        fs::write(&s3_fa, format!(">s1\n{syn_seq}\n")).unwrap();
        let s3_out_ktab = s3_fail_dir.join("existing.ktab");
        let s3_out_grk = s3_fail_dir.join("existing.grk");
        fs::write(&s3_out_ktab, b"pre-existing-ktab-sentinel").unwrap();
        fs::write(&s3_out_grk, b"pre-existing-grk-sentinel").unwrap();
        let s3_tmp = s3_fail_dir.join("tmp");
        fs::create_dir(&s3_tmp).unwrap();

        let observed_staging = Arc::new(Mutex::new(Vec::<PathBuf>::new()));
        let obs_clone = Arc::clone(&observed_staging);
        let s3_dir_clone = s3_fail_dir.clone();
        let err = {
            let _budget_guard = set_stage3_budget_override_hook(4096);
            let _fail_guard = set_stage3_spill_fail_hook(move || {
                let live_parts = staging_part_files_in(&s3_dir_clone);
                *obs_clone.lock().unwrap() = live_parts;
                bail!("injected stage3 spill failure after staging creation")
            });
            count_inputs(
                std::slice::from_ref(&s3_fa),
                &CountConfig {
                    k: 31,
                    max_memory_mb: 1,
                    tmp_dir: Some(s3_tmp.clone()),
                    out_path: s3_out_ktab.clone(),
                    gr_kset_out: Some(s3_out_grk.clone()),
                    ..Default::default()
                },
            )
            .unwrap_err()
        };
        assert!(
            format!("{err:#}").contains("injected stage3 spill failure"),
            "unexpected stage3 spill error: {err:#}"
        );
        let seen_parts = observed_staging.lock().unwrap().clone();
        assert_eq!(
            seen_parts.len(),
            2,
            "expected both .ktab and .grk staging files to exist on disk before Stage 3 spill failure: {seen_parts:?}"
        );
        for p in &seen_parts {
            assert!(
                !p.exists(),
                "staging file {} leaked after Stage 3 spill error",
                p.display()
            );
        }
        assert!(
            staging_part_files_in(&s3_fail_dir).is_empty(),
            "zero staging files must remain after Stage 3 spill error"
        );
        assert_eq!(
            fs::read(&s3_out_ktab).unwrap(),
            b"pre-existing-ktab-sentinel",
            "pre-existing .ktab must remain untouched on Stage 3 spill error"
        );
        assert_eq!(
            fs::read(&s3_out_grk).unwrap(),
            b"pre-existing-grk-sentinel",
            "pre-existing .grk must remain untouched on Stage 3 spill error"
        );
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn spill_dir_guard_and_safe_stale_spill_cleanup_fail_closed_on_foreign_entries() {
        use std::os::unix::fs::{MetadataExt, symlink};

        // Synthetic / made-up files and mock procfs directory; no real data.
        let dir = tempfile::tempdir().unwrap();
        let my_uid = fs::metadata("/proc/self").unwrap().uid();

        // 1) SpillDirGuard cleans its regular file and empty dir on drop.
        let g_dir = dir.path().join("grm-kcount-guard-dir");
        fs::create_dir(&g_dir).unwrap();
        let g_file = g_dir.join("stage1.tmp");
        fs::write(&g_file, b"").unwrap();
        {
            let _guard = SpillDirGuard::new(g_dir.clone(), g_file.clone());
        }
        assert!(!g_file.exists() && !g_dir.exists());

        // 2) SpillDirGuard refuses to unlink a symlink placed at file_path.
        let sym_target = dir.path().join("sym_keep.txt");
        fs::write(&sym_target, b"keep-me").unwrap();
        let g_sym_dir = dir.path().join("grm-kcount-guard-sym");
        fs::create_dir(&g_sym_dir).unwrap();
        let g_sym_file = g_sym_dir.join("stage1.tmp");
        symlink(&sym_target, &g_sym_file).unwrap();
        {
            let _guard = SpillDirGuard::new(g_sym_dir.clone(), g_sym_file.clone());
        }
        assert!(g_sym_file.is_symlink());
        assert!(g_sym_dir.is_dir());
        assert_eq!(fs::read(&sym_target).unwrap(), b"keep-me");

        // 0) Only the exact 6 counter spill names are recognized.
        for exact in KNOWN_SPILL_FILE_NAMES {
            assert!(is_known_spill_file_name(exact), "missing {exact}");
        }
        for rejected in [
            "p0000.skm",
            ".tmp",
            ".hidden.tmp",
            "old_output.tmp",
            "out.tmp",
            "stage2.tmp",
            "notes.txt",
        ] {
            assert!(
                !is_known_spill_file_name(rejected),
                "unexpectedly accepted {rejected}"
            );
        }

        // 3) Build a synthetic procfs root with live PID 4242 and absent PID 999_888.
        let proc_root = dir.path().join("mock_proc");
        fs::create_dir(&proc_root).unwrap();
        let spill_root = dir.path().join("spills");
        fs::create_dir(&spill_root).unwrap();

        let dead_pid = 999_888u32;
        let live_pid = 4242u32;

        // Valid stale dirs: empty and containing 0-byte files from the exact 6 names.
        let dead_empty = spill_root.join(format!("grm-kcount-{dead_pid}-0"));
        fs::create_dir(&dead_empty).unwrap();
        let dead_valid = spill_root.join(format!("grm-kcount-{dead_pid}-1"));
        fs::create_dir(&dead_valid).unwrap();
        for name in KNOWN_SPILL_FILE_NAMES {
            fs::write(dead_valid.join(name), b"").unwrap();
        }

        // Unsafe / active / non-empty / unknown-name / protected entries that MUST NOT be touched:
        let live_dir = spill_root.join(format!("grm-kcount-{live_pid}-0"));
        fs::create_dir(&live_dir).unwrap();
        fs::write(live_dir.join("stage1.tmp"), b"").unwrap();

        let dead_subdir = spill_root.join(format!("grm-kcount-{dead_pid}-2"));
        fs::create_dir_all(dead_subdir.join("nested")).unwrap();
        fs::write(dead_subdir.join("stage1.tmp"), b"").unwrap();

        let dead_symlink_child = spill_root.join(format!("grm-kcount-{dead_pid}-3"));
        fs::create_dir(&dead_symlink_child).unwrap();
        fs::write(dead_symlink_child.join("stage1.tmp"), b"").unwrap();
        symlink(&sym_target, dead_symlink_child.join("stage2_shards.tmp")).unwrap();

        let dead_unknown_file = spill_root.join(format!("grm-kcount-{dead_pid}-4"));
        fs::create_dir(&dead_unknown_file).unwrap();
        fs::write(dead_unknown_file.join("stage1.tmp"), b"").unwrap();
        fs::write(dead_unknown_file.join("notes.txt"), b"").unwrap();

        let dead_hardlink = spill_root.join(format!("grm-kcount-{dead_pid}-5"));
        fs::create_dir(&dead_hardlink).unwrap();
        let outside_hl = dir.path().join("outside_hl.tmp");
        fs::write(&outside_hl, b"").unwrap();
        fs::hard_link(&outside_hl, dead_hardlink.join("stage1.tmp")).unwrap();

        let real_outside_dir = dir.path().join("real_outside");
        fs::create_dir(&real_outside_dir).unwrap();
        fs::write(real_outside_dir.join("stage1.tmp"), b"").unwrap();
        let top_symlink = spill_root.join(format!("grm-kcount-{dead_pid}-6"));
        symlink(&real_outside_dir, &top_symlink).unwrap();

        let dead_skm_file = spill_root.join(format!("grm-kcount-{dead_pid}-7"));
        fs::create_dir(&dead_skm_file).unwrap();
        fs::write(dead_skm_file.join("stage1.tmp"), b"").unwrap();
        fs::write(dead_skm_file.join("p0000.skm"), b"").unwrap();

        // Protected 0-byte known spill child `(dev, ino)` (without protecting the dir)
        // must fail closed and leave the entire directory untouched.
        let dead_protected_file = spill_root.join(format!("grm-kcount-{dead_pid}-8"));
        fs::create_dir(&dead_protected_file).unwrap();
        fs::write(dead_protected_file.join("stage1.tmp"), b"").unwrap();
        let protected_child = dead_protected_file.join("stage3_runs.tmp");
        fs::write(&protected_child, b"").unwrap();

        // Protected directory `(dev, ino)` containing 0-byte known spill file must stay untouched.
        let dead_protected_dir = spill_root.join(format!("grm-kcount-{dead_pid}-9"));
        fs::create_dir(&dead_protected_dir).unwrap();
        fs::write(dead_protected_dir.join("stage1.tmp"), b"").unwrap();

        // Non-empty known spill file (data > 0 bytes) must stay untouched.
        let dead_nonempty = spill_root.join(format!("grm-kcount-{dead_pid}-10"));
        fs::create_dir(&dead_nonempty).unwrap();
        fs::write(dead_nonempty.join("stage1.tmp"), b"payload-data").unwrap();

        // Older `.tmp` output not in exact 6 names (even at 0 bytes) must stay untouched.
        let dead_old_tmp = spill_root.join(format!("grm-kcount-{dead_pid}-11"));
        fs::create_dir(&dead_old_tmp).unwrap();
        fs::write(dead_old_tmp.join("old_output.tmp"), b"").unwrap();

        // Hidden `.tmp` file (even at 0 bytes) must stay untouched (kills B06).
        let dead_hidden_tmp = spill_root.join(format!("grm-kcount-{dead_pid}-12"));
        fs::create_dir(&dead_hidden_tmp).unwrap();
        fs::write(dead_hidden_tmp.join(".hidden.tmp"), b"").unwrap();

        let mut protected_ids = HashSet::new();
        let prot_child_meta = fs::symlink_metadata(&protected_child).unwrap();
        protected_ids.insert((prot_child_meta.dev(), prot_child_meta.ino()));
        let prot_dir_meta = fs::symlink_metadata(&dead_protected_dir).unwrap();
        protected_ids.insert((prot_dir_meta.dev(), prot_dir_meta.ino()));

        // Unmounted procfs (missing `self/`) fails closed: removes 0.
        assert_eq!(
            cleanup_stale_spill_dirs_in_proc(&spill_root, my_uid, &proc_root, &protected_ids),
            0
        );
        assert!(dead_empty.exists() && dead_valid.exists());

        // Mounted procfs (`self/` + `4242/` exist): removes ONLY the 2 valid dead dirs.
        fs::create_dir(proc_root.join("self")).unwrap();
        fs::create_dir(proc_root.join(live_pid.to_string())).unwrap();
        assert_eq!(
            cleanup_stale_spill_dirs_in_proc(&spill_root, my_uid, &proc_root, &protected_ids),
            2
        );
        assert!(!dead_empty.exists());
        assert!(!dead_valid.exists());

        // Every live, protected, non-empty, unknown-name, hidden, or unsafe dir stays untouched.
        assert!(live_dir.join("stage1.tmp").is_file());
        assert!(dead_subdir.join("nested").is_dir());
        assert!(dead_subdir.join("stage1.tmp").is_file());
        assert!(dead_symlink_child.join("stage1.tmp").is_file());
        assert!(dead_symlink_child.join("stage2_shards.tmp").is_symlink());
        assert!(dead_unknown_file.join("stage1.tmp").is_file());
        assert!(dead_unknown_file.join("notes.txt").is_file());
        assert!(dead_hardlink.join("stage1.tmp").is_file());
        assert!(outside_hl.is_file());
        assert!(top_symlink.is_symlink());
        assert!(real_outside_dir.join("stage1.tmp").is_file());
        assert_eq!(fs::read(&sym_target).unwrap(), b"keep-me");
        assert!(dead_skm_file.join("stage1.tmp").is_file());
        assert!(dead_skm_file.join("p0000.skm").is_file());
        assert!(dead_protected_file.join("stage1.tmp").is_file());
        assert!(protected_child.is_file());
        assert!(dead_protected_dir.join("stage1.tmp").is_file());
        assert_eq!(
            fs::read(dead_nonempty.join("stage1.tmp")).unwrap(),
            b"payload-data"
        );
        assert!(dead_old_tmp.join("old_output.tmp").is_file());
        assert!(dead_hidden_tmp.join(".hidden.tmp").is_file());
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_second_pass_refuses_swapped_inode_nonempty_or_hardlinked() {
        use std::os::unix::fs::MetadataExt;
        use std::sync::Arc;
        use std::sync::atomic::AtomicBool;

        // Synthetic / made-up files only; no real data.
        let dir = tempfile::tempdir().unwrap();
        let my_uid = fs::metadata("/proc/self").unwrap().uid();
        let empty_prot = HashSet::new();

        // (a) Same-name swap to a NEW 0-byte file with a different inode between
        // Pass 1 and Pass 2 MUST fail closed (directly kills B11).
        let swap_dir = dir.path().join("grm-kcount-999888-swap");
        fs::create_dir(&swap_dir).unwrap();
        let swap_child = swap_dir.join("stage1.tmp");
        fs::write(&swap_child, b"").unwrap();
        let old_ino = fs::symlink_metadata(&swap_child).unwrap().ino();
        let replacement_src = dir.path().join("replacement_empty.tmp");
        let ran = Arc::new(AtomicBool::new(false));
        let ran_hook = Arc::clone(&ran);
        let new_ino_slot = Arc::new(AtomicU64::new(0));
        let new_ino_hook = Arc::clone(&new_ino_slot);
        let removed = {
            let _hook = set_stale_spill_between_passes_hook(move |d| {
                let target = d.join("stage1.tmp");
                // Create replacement BEFORE rename so kernel assigns a distinct inode.
                fs::write(&replacement_src, b"").unwrap();
                let repl_ino = fs::symlink_metadata(&replacement_src).unwrap().ino();
                assert_ne!(repl_ino, old_ino, "replacement must have distinct inode");
                fs::rename(&replacement_src, &target).unwrap();
                new_ino_hook.store(repl_ino, Ordering::SeqCst);
                ran_hook.store(true, Ordering::SeqCst);
            });
            remove_stale_spill_dir_safe(&swap_dir, my_uid, &empty_prot)
        };
        assert!(ran.load(Ordering::SeqCst), "pause hook did not run");
        assert!(
            !removed,
            "Pass 2 must refuse to remove same-name swapped 0-byte file with new inode"
        );
        assert!(swap_child.is_file());
        assert_eq!(
            fs::symlink_metadata(&swap_child).unwrap().ino(),
            new_ino_slot.load(Ordering::SeqCst)
        );
        assert!(swap_dir.is_dir());

        // (b) Same-inode write making the file non-empty between Pass 1 and Pass 2
        // MUST fail closed (kills dropping Pass 2 cm.len() == 0 check).
        let grow_dir = dir.path().join("grm-kcount-999888-grow");
        fs::create_dir(&grow_dir).unwrap();
        let grow_child = grow_dir.join("stage1.tmp");
        fs::write(&grow_child, b"").unwrap();
        let grow_ino = fs::symlink_metadata(&grow_child).unwrap().ino();
        let ran_b = Arc::new(AtomicBool::new(false));
        let ran_b_hook = Arc::clone(&ran_b);
        let removed_b = {
            let _hook = set_stale_spill_between_passes_hook(move |d| {
                let target = d.join("stage1.tmp");
                let mut f = OpenOptions::new().write(true).open(&target).unwrap();
                f.write_all(b"fresh-data").unwrap();
                assert_eq!(
                    fs::symlink_metadata(&target).unwrap().ino(),
                    grow_ino,
                    "in-place write must preserve inode"
                );
                ran_b_hook.store(true, Ordering::SeqCst);
            });
            remove_stale_spill_dir_safe(&grow_dir, my_uid, &empty_prot)
        };
        assert!(ran_b.load(Ordering::SeqCst));
        assert!(
            !removed_b,
            "Pass 2 must refuse to remove file that became non-empty"
        );
        assert_eq!(fs::read(&grow_child).unwrap(), b"fresh-data");
        assert!(grow_dir.is_dir());

        // (c) Adding a hardlink between Pass 1 and Pass 2 MUST fail closed
        // (kills dropping Pass 2 cm.nlink() == 1 check).
        let hl_dir = dir.path().join("grm-kcount-999888-hl");
        fs::create_dir(&hl_dir).unwrap();
        let hl_child = hl_dir.join("stage1.tmp");
        fs::write(&hl_child, b"").unwrap();
        let hl_link = dir.path().join("extra_hardlink.tmp");
        let hl_link_hook = hl_link.clone();
        let removed_c = {
            let _hook = set_stale_spill_between_passes_hook(move |d| {
                fs::hard_link(d.join("stage1.tmp"), &hl_link_hook).unwrap();
            });
            remove_stale_spill_dir_safe(&hl_dir, my_uid, &empty_prot)
        };
        assert!(
            !removed_c,
            "Pass 2 must refuse to remove file that gained a hardlink"
        );
        assert!(hl_child.is_file());
        assert!(hl_link.is_file());
        assert!(hl_dir.is_dir());
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_protects_all_five_output_flags_individually() {
        // Synthetic / made-up paths only; kills B16 (--gr-kset-out),
        // B17 (--profile-out), B18 (--hist-out), plus --out and --meta-out.
        let dir = tempfile::tempdir().unwrap();
        let input_fa = dir.path().join("syn_in.fa");
        fs::write(&input_fa, ">s1\nACGTACGTACGTACGT\n").unwrap();

        let mut short = std::process::Command::new("true").spawn().unwrap();
        let dead_pid = short.id();
        let _ = short.wait().unwrap();

        let outside_out = dir.path().join("outside.ktab");
        let flags = ["out", "gr_kset_out", "profile_out", "hist_out", "meta_out"];
        for (idx, flag) in flags.iter().enumerate() {
            let spill_root = dir.path().join(format!("spills_{idx}_{flag}"));
            fs::create_dir(&spill_root).unwrap();

            let protected_dead = spill_root.join(format!("grm-kcount-{dead_pid}-1"));
            fs::create_dir(&protected_dead).unwrap();
            fs::write(protected_dead.join("stage1.tmp"), b"").unwrap();

            let unrelated_dead = spill_root.join(format!("grm-kcount-{dead_pid}-2"));
            fs::create_dir(&unrelated_dead).unwrap();
            fs::write(unrelated_dead.join("stage1.tmp"), b"").unwrap();

            let mut cfg = CountConfig {
                k: 11,
                out_path: outside_out.clone(),
                tmp_dir: Some(spill_root.clone()),
                ..Default::default()
            };
            match *flag {
                "out" => cfg.out_path = protected_dead.join("res.ktab"),
                "gr_kset_out" => cfg.gr_kset_out = Some(protected_dead.join("res.grk")),
                "profile_out" => cfg.profile_out = Some(protected_dead.join("res.prof.bin")),
                "hist_out" => cfg.hist_out = Some(protected_dead.join("res.hist.json")),
                "meta_out" => cfg.meta_out = Some(protected_dead.join("res.meta.json")),
                _ => unreachable!(),
            }

            let removed = cleanup_stale_spill_dirs_for_run(
                &spill_root,
                std::slice::from_ref(&input_fa),
                &cfg,
            );
            assert_eq!(
                removed, 1,
                "flag={flag}: expected only unrelated dead dir removed"
            );
            assert!(
                !unrelated_dead.exists(),
                "flag={flag}: unrelated dead dir should be cleaned"
            );
            assert!(
                protected_dead.join("stage1.tmp").is_file(),
                "flag={flag}: protected output dead dir must not be deleted"
            );
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_skips_all_dirs_when_input_cannot_be_stated() {
        use std::os::unix::fs::{MetadataExt, PermissionsExt};

        // Synthetic / made-up paths only; kills B25.
        struct ChmodRestoreGuard(PathBuf);
        impl Drop for ChmodRestoreGuard {
            fn drop(&mut self) {
                let _ = fs::set_permissions(&self.0, fs::Permissions::from_mode(0o700));
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let spill_root = dir.path().join("spills");
        fs::create_dir(&spill_root).unwrap();

        let mut short = std::process::Command::new("true").spawn().unwrap();
        let dead_pid = short.id();
        let _ = short.wait().unwrap();

        let valid_dead = spill_root.join(format!("grm-kcount-{dead_pid}-0"));
        fs::create_dir(&valid_dead).unwrap();
        fs::write(valid_dead.join("stage1.tmp"), b"").unwrap();

        let cfg = CountConfig {
            k: 11,
            out_path: dir.path().join("out.ktab"),
            tmp_dir: Some(spill_root.clone()),
            ..Default::default()
        };

        // 1) Missing input file cannot be stat'd -> cleanup must return 0 and
        // leave the valid removable dead spill dir untouched.
        let missing_input = dir.path().join("does_not_exist.fa");
        assert_eq!(
            cleanup_stale_spill_dirs_for_run(
                &spill_root,
                std::slice::from_ref(&missing_input),
                &cfg
            ),
            0
        );
        assert!(
            valid_dead.join("stage1.tmp").is_file(),
            "cleanup must not remove dirs when an input path cannot be stat'd"
        );

        // 2) Plain non-root user: input inside a 0o000 unreadable directory
        // fails stat with PermissionDenied -> cleanup must return 0.
        let my_uid = fs::metadata("/proc/self").unwrap().uid();
        if my_uid != 0 {
            let locked_dir = dir.path().join("locked_input_dir");
            fs::create_dir(&locked_dir).unwrap();
            let locked_input = locked_dir.join("in.fa");
            fs::write(&locked_input, ">s1\nACGTACGTACGTACGT\n").unwrap();
            fs::set_permissions(&locked_dir, fs::Permissions::from_mode(0o000)).unwrap();
            let _restore = ChmodRestoreGuard(locked_dir.clone());

            assert_eq!(
                cleanup_stale_spill_dirs_for_run(
                    &spill_root,
                    std::slice::from_ref(&locked_input),
                    &cfg
                ),
                0
            );
            assert!(
                valid_dead.join("stage1.tmp").is_file(),
                "cleanup must not remove dirs when an input dir is unreadable"
            );
        }

        // 3) Control: once input can be stat'd, the exact same valid dead dir IS cleaned.
        let ok_input = dir.path().join("ok_in.fa");
        fs::write(&ok_input, ">s1\nACGTACGTACGTACGT\n").unwrap();
        assert_eq!(
            cleanup_stale_spill_dirs_for_run(&spill_root, std::slice::from_ref(&ok_input), &cfg),
            1
        );
        assert!(!valid_dead.exists());
    }

    #[test]
    fn stage3_watermarks_bound_entries_and_stream_chunks() {
        // Synthetic / made-up pseudorandom DNA and synthetic bucket keys only.
        // Kills A03 (Stage 3 share 9x), A04 (run cap 64x), A06 (flush 1000x late),
        // and A19 (STAGE3_STREAM_CHUNK_BYTES = 64 MiB).
        let dir = tempfile::tempdir().unwrap();

        // Part 1 (A03, A04, A06): real max_memory_mb = 1 without budget override
        // on 2.0 Mbp k = 35 (u128). At 1 MiB budget, stage3_mem_budget = 349,525 B
        // and chunk_entry_cap = 349,525 / (2 * 32) = 5,461 entries, whereas each
        // super-bucket holds ~7,812 entries (~437 KiB > 349,525 B).
        let mut st = 0x2026_1204_cafe_babeu64;
        let mut seq = String::with_capacity(2_000_000);
        for _ in 0..2_000_000 {
            st ^= st >> 12;
            st ^= st << 25;
            st ^= st >> 27;
            let b = b"ACGT"[(st.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 62) as usize];
            seq.push(b as char);
        }
        let fa_path = dir.path().join("syn_wm.fa");
        fs::write(&fa_path, format!(">s1\n{seq}\n")).unwrap();
        let tmp_dir = dir.path().join("wm_tmp");
        fs::create_dir(&tmp_dir).unwrap();
        let out_ktab = dir.path().join("wm.ktab");

        let _ = take_stage3_external_spills();
        let _ = take_stage3_peak_entries();
        let summary = count_inputs(
            std::slice::from_ref(&fa_path),
            &CountConfig {
                k: 35,
                max_memory_mb: 1,
                tmp_dir: Some(tmp_dir),
                out_path: out_ktab.clone(),
                ..Default::default()
            },
        )
        .unwrap();
        let ext_spills = take_stage3_external_spills();
        let peak_entries = take_stage3_peak_entries();
        assert!(
            summary.distinct_retained > 1_999_000,
            "unexpected distinct_retained={}",
            summary.distinct_retained
        );
        assert!(
            ext_spills >= 250,
            "expected real 1 MiB Stage 3 external spill across super-buckets, got {ext_spills}"
        );
        // Literal bound for 1 MiB / 3 / (2 * 32) = 5,461 so A03/A04/A06 cannot move it.
        assert!(
            peak_entries > 0 && peak_entries <= 5_461,
            "Stage 3 peak entries held ({peak_entries}) exceeded 5,461 entry budget"
        );
        let reader = KtabReader::open_verified(&out_ktab).unwrap();
        assert_eq!(reader.n_kmers, summary.distinct_retained);

        // Part 2 (A19): single bucket emitting > 200 KiB key and count payloads
        // must flush in 64 KiB chunks so peak_chunk_bytes stays <= 128 KiB (literal).
        let bucket = 7usize;
        let k31 = 31usize;
        let floor = u64::bucket_floor(bucket, k31, BUCKET_BITS);
        let entries: Vec<(u64, u32)> = (0..100_000u64)
            .map(|i| (floor + i * 65_537 + 1, 255))
            .collect();
        let runs_file = create_anonymous_spill_file(Some(dir.path()), "stage3_runs").unwrap();
        let mut rw = BufWriter::new(runs_file);
        for &(key, c) in &entries {
            key.with_le_bytes(|kb| rw.write_all(kb).unwrap());
            rw.write_all(&c.to_le_bytes()).unwrap();
        }
        rw.flush().unwrap();
        let runs_file = rw.into_inner().unwrap();
        let run_meta = vec![Stage3RunMeta {
            offset: 0,
            len_bytes: (entries.len() as u64) * 12,
            n_entries: entries.len() as u64,
            last_key: entries.last().unwrap().0,
        }];

        let chunk_ktab = dir.path().join("chunk_wm.ktab");
        let ref_ktab = dir.path().join("chunk_ref.ktab");
        write_ktab(
            &ref_ktab,
            "sample",
            k31,
            InputModality::Assembly,
            1,
            0,
            &entries,
        )
        .unwrap();

        let _ = take_stage3_peak_chunk_bytes();
        let mut out_state = Stage3OutputState {
            primary_ktab: Some(
                StreamingKtabWriter::create(
                    &chunk_ktab,
                    "sample",
                    k31,
                    InputModality::Assembly,
                    1,
                    255,
                    0,
                    false,
                    Some(Some(dir.path())),
                )
                .unwrap(),
            ),
            primary_grk: None,
            sidecar_grk: None,
            fnv: Fnv::new(),
            keys_sha: Sha256Context::new(&SHA256),
            counts_sha: Sha256Context::new(&SHA256),
            sketch_hex: Vec::new(),
            sketch_size: 4,
            presence_only: false,
        };
        let mut kbuf = Vec::new();
        let mut cbuf = Vec::new();
        for b in 0..BUCKETS {
            if b == bucket {
                encode_stage3_bucket_streaming(
                    b,
                    k31,
                    run_meta.clone(),
                    &runs_file,
                    Some(dir.path()),
                    349_525,
                    MAX_STAGE3_MERGE_FANIN,
                    &mut out_state,
                    &mut kbuf,
                    &mut cbuf,
                )
                .unwrap();
            } else {
                out_state.write_bucket(b, 0, &[], &[]).unwrap();
            }
        }
        let _ = out_state.finish().unwrap();
        let peak_chunk_bytes = take_stage3_peak_chunk_bytes();
        let file_len = fs::metadata(&chunk_ktab).unwrap().len();
        assert!(
            file_len > 350_000,
            "expected bucket payload > 350 KB, got {file_len}"
        );
        assert!(
            (64 * 1024..=128 * 1024).contains(&peak_chunk_bytes),
            "Stage 3 peak chunk buffer ({peak_chunk_bytes} B) outside [64 KiB, 128 KiB]"
        );
        assert_eq!(fs::read(&chunk_ktab).unwrap(), fs::read(&ref_ktab).unwrap());
    }

    #[test]
    fn stage3_streaming_encoder_edge_cases_kill_a14_a16_a22_a23() {
        // Synthetic / made-up integer key-count sets only; no real sequence data.
        // Kills A14 (base_r round vs floor), A16 (tiered count threshold 254 vs 253),
        // A22 (write_u128 high-half bits > 64), and A23 (unary run of exact q = 64).
        let dir = tempfile::tempdir().unwrap();

        fn verify_bucket_via_external_stage3<K: KmerKey>(
            dir: &Path,
            label: &str,
            k: usize,
            bucket: usize,
            entries: &[(K, u32)],
            budget_bytes: usize,
        ) -> (u8, Option<u8>) {
            let sb = bucket / BUCKETS_PER_SUPER;
            let base_bucket = sb * BUCKETS_PER_SUPER;
            let entry_bytes = (K::WIDTH_BYTES + 4) as u64;

            // Write entries into a synthetic Stage 2 shard file (interleaved so
            // external run splitting + k-way merging is exercised).
            let shard_file = create_anonymous_spill_file(Some(dir), "stage2_shards").unwrap();
            let mut sw = BufWriter::new(shard_file);
            for idx in (0..entries.len())
                .step_by(2)
                .chain((1..entries.len()).step_by(2))
            {
                let (key, c) = entries[idx];
                key.with_le_bytes(|kb| sw.write_all(kb).unwrap());
                sw.write_all(&c.to_le_bytes()).unwrap();
            }
            sw.flush().unwrap();
            let shard_file = sw.into_inner().unwrap();
            let shard_chunks = vec![(0u64, (entries.len() as u64) * entry_bytes)];

            let keys: Vec<K> = entries.iter().map(|&(key, _)| key).collect();
            let counts: Vec<u32> = entries.iter().map(|&(_, c)| c).collect();
            let max_c = counts.iter().copied().max().unwrap_or(0);
            let sat = counts.iter().filter(|&&c| c == MAX_COUNT).count() as u64;
            let pres = counts.iter().all(|&c| c == 1);

            let mut ref_key_bytes = Vec::new();
            encode_bucket_keys(k, bucket, &keys, &mut ref_key_bytes);
            let mut ref_count_bytes = Vec::new();
            if !pres && !counts.is_empty() {
                encode_bucket_counts(&counts, &mut ref_count_bytes);
            }

            let ref_ktab = dir.join(format!("ref_{label}.ktab"));
            let ref_grk = dir.join(format!("ref_{label}.grk"));
            write_ktab(
                &ref_ktab,
                "sample",
                k,
                InputModality::Assembly,
                1,
                sat,
                entries,
            )
            .unwrap();
            write_gr_kset(&ref_grk, "sample", k, InputModality::Assembly, &keys).unwrap();

            let st_ktab = dir.join(format!("st_{label}.ktab"));
            let st_grk = dir.join(format!("st_{label}.grk"));
            let mut out_state = Stage3OutputState {
                primary_ktab: Some(
                    StreamingKtabWriter::create(
                        &st_ktab,
                        "sample",
                        k,
                        InputModality::Assembly,
                        1,
                        max_c,
                        sat,
                        pres,
                        Some(Some(dir)),
                    )
                    .unwrap(),
                ),
                primary_grk: None,
                sidecar_grk: Some(
                    StreamingGrkWriter::create(&st_grk, "sample", k, InputModality::Assembly)
                        .unwrap(),
                ),
                fnv: Fnv::new(),
                keys_sha: Sha256Context::new(&SHA256),
                counts_sha: Sha256Context::new(&SHA256),
                sketch_hex: Vec::new(),
                sketch_size: 4,
                presence_only: pres,
            };
            let mut shard_read_buf = vec![0u8; 64 * 1024];
            let mut kbuf = Vec::new();
            let mut cbuf = Vec::new();
            let s3_budget = stage3_memory_budget(budget_bytes);
            for b in 0..base_bucket {
                out_state.write_bucket(b, 0, &[], &[]).unwrap();
            }
            process_stage3_superbucket_external::<K>(
                &shard_file,
                &shard_chunks,
                k,
                sb,
                Some(dir),
                1,
                s3_budget,
                &mut shard_read_buf,
                &mut out_state,
                &mut kbuf,
                &mut cbuf,
            )
            .unwrap();
            for b in (base_bucket + BUCKETS_PER_SUPER)..BUCKETS {
                out_state.write_bucket(b, 0, &[], &[]).unwrap();
            }
            let _ = out_state.finish().unwrap();

            assert_eq!(
                fs::read(&st_ktab).unwrap(),
                fs::read(&ref_ktab).unwrap(),
                "{label}: streaming .ktab diverged from reference"
            );
            assert_eq!(
                fs::read(&st_grk).unwrap(),
                fs::read(&ref_grk).unwrap(),
                "{label}: streaming .grk diverged from reference"
            );

            // Verify decoded keys and counts round-trip through verified readers.
            let kr = KtabReader::open_verified(&st_ktab).unwrap();
            let mut dec_keys = Vec::new();
            let mut dec_counts = Vec::new();
            let mut kb = Vec::new();
            let mut cb = Vec::new();
            kr.read_bucket::<K>(bucket, &mut kb, &mut cb, &mut dec_keys, &mut dec_counts)
                .unwrap();
            assert_eq!(dec_keys, keys, "{label}: decoded ktab keys mismatch");
            assert_eq!(dec_counts, counts, "{label}: decoded ktab counts mismatch");
            assert_eq!(kb, ref_key_bytes, "{label}: raw encoded key bytes mismatch");
            if !pres {
                assert_eq!(
                    cb, ref_count_bytes,
                    "{label}: raw encoded count bytes mismatch"
                );
            }

            let gr = GrKsetReader::open_verified(&st_grk).unwrap();
            let mut gr_keys = Vec::new();
            let mut gkb = Vec::new();
            gr.read_bucket::<K>(bucket, &mut gkb, &mut gr_keys).unwrap();
            assert_eq!(gr_keys, keys, "{label}: decoded grk keys mismatch");

            (ref_key_bytes[0], ref_count_bytes.first().copied())
        }

        // 1) A14: k = 31, budget 1 MiB, 200,000 keys in ONE bucket with every 15th
        // gap = 0, 3 of 15 gaps = 7, and 11 of 15 gaps = 2 so mean gap ~= 2.8667,
        // mean_ln2 sits in [1.8, 2.0), log2(mean_ln2).round() == 1 -> window [0, 1, 2]
        // picks optimal best_r = 2, whereas .floor() == 0 misses 2.
        {
            let k = 31usize;
            let bucket = 0usize;
            let floor = u64::bucket_floor(bucket, k, BUCKET_BITS);
            let n = 200_000usize;
            let mut entries = Vec::with_capacity(n);
            let mut cur = floor;
            for i in 0..n {
                let gap: u64 = match i % 15 {
                    0 => 0,
                    1..=3 => 7,
                    _ => 2,
                };
                cur = if i == 0 { floor + gap } else { cur + 1 + gap };
                entries.push((cur, 1u32));
            }
            let span = (entries.last().unwrap().0 - floor) - (n as u64 - 1);
            let mean_ln2 = (span as f64 / n as f64) * std::f64::consts::LN_2;
            assert!(
                (1.8..2.0).contains(&mean_ln2),
                "A14 setup mean_ln2={mean_ln2} outside [1.8, 2.0)"
            );
            assert_eq!(mean_ln2.log2().round() as u32, 1);
            assert_eq!(mean_ln2.log2().floor() as u32, 0);
            let (best_r, _) = verify_bucket_via_external_stage3(
                dir.path(),
                "a14_round_base_r",
                k,
                bucket,
                &entries,
                1024 * 1024,
            );
            assert_eq!(best_r, 2, "A14 setup must select best_r = 2");
        }

        // 2) A16: k = 31, budget 1 MiB, 12,000 keys each counted 253 times (tiered
        // 1B/entry beats u16 2B/entry) plus a separate 12,000-key set at count 254
        // (u16 2B/entry beats tiered 3B/entry).
        {
            let k = 31usize;
            let bucket = 1usize;
            let floor = u64::bucket_floor(bucket, k, BUCKET_BITS);
            let entries_253: Vec<(u64, u32)> = (0..12_000u64)
                .map(|i| (floor + i * 5 + 1, 253u32))
                .collect();
            let (_, mode_253) = verify_bucket_via_external_stage3(
                dir.path(),
                "a16_count_253",
                k,
                bucket,
                &entries_253,
                1024 * 1024,
            );
            assert_eq!(
                mode_253,
                Some(COUNT_MODE_TIERED),
                "count=253 must choose COUNT_MODE_TIERED"
            );

            let entries_254: Vec<(u64, u32)> = (0..12_000u64)
                .map(|i| (floor + i * 5 + 1, 254u32))
                .collect();
            let (_, mode_254) = verify_bucket_via_external_stage3(
                dir.path(),
                "a16_count_254",
                k,
                bucket,
                &entries_254,
                1024 * 1024,
            );
            assert_eq!(
                mode_254,
                Some(COUNT_MODE_U16_ESC),
                "count=254 must choose COUNT_MODE_U16_ESC"
            );
        }

        // 3) A23: k = 31, budget 1 MiB, 200,000 consecutive keys (gap = 0, forcing
        // best_r = 0) followed by 100 pairs with key gap == 64 (exact quotient q == 64).
        {
            let k = 31usize;
            let bucket = 2usize;
            let floor = u64::bucket_floor(bucket, k, BUCKET_BITS);
            let mut entries = Vec::with_capacity(200_200);
            for i in 0..200_000u64 {
                entries.push((floor + i, 1u32));
            }
            let mut cur = entries.last().unwrap().0;
            for _ in 0..100 {
                cur += 1 + 64;
                entries.push((cur, 1u32));
                cur += 1;
                entries.push((cur, 1u32));
            }
            let (best_r, _) = verify_bucket_via_external_stage3(
                dir.path(),
                "a23_unary_q64",
                k,
                bucket,
                &entries,
                1024 * 1024,
            );
            assert_eq!(best_r, 0, "A23 setup must select best_r = 0 so q == 64");
        }

        // 4) A22: k = 55 and k = 64 sparse keys in one bucket with best_r > 64
        // and non-zero high-half remainder bits (rem >> 64 != 0).
        for &(k, shift) in &[(55usize, 82u32), (64usize, 96u32)] {
            let bucket = 5usize;
            let floor = u128::bucket_floor(bucket, k, BUCKET_BITS);
            let mut entries = Vec::with_capacity(16);
            let mut cur = floor;
            for i in 0..16u128 {
                let gap = (1u128 << shift)
                    | ((i + 3) << 65)
                    | (0x1234_5678_9abc_def0u128 ^ i.wrapping_mul(0x9e37_79b9));
                cur = if i == 0 { floor + gap } else { cur + 1 + gap };
                entries.push((cur, (i as u32) + 1));
            }
            let (best_r, _) = verify_bucket_via_external_stage3(
                dir.path(),
                &format!("a22_u128_high_half_k{k}"),
                k,
                bucket,
                &entries,
                1024 * 1024,
            );
            assert!(
                best_r > 64,
                "A22 k={k} setup must pick best_r > 64, got {best_r}"
            );
            let rem_mask = (1u128 << best_r) - 1;
            let mut prev = floor;
            let mut saw_nonzero_hi = false;
            for (i, &(key, _)) in entries.iter().enumerate() {
                let gap = if i == 0 { key - prev } else { key - prev - 1 };
                prev = key;
                if ((gap & rem_mask) >> 64) != 0 {
                    saw_nonzero_hi = true;
                }
            }
            assert!(
                saw_nonzero_hi,
                "A22 k={k} must exercise non-zero high-half remainder bits"
            );
        }
    }

    #[test]
    fn sketch_size_allows_zero_and_uncapped_large_values() {
        // Synthetic / made-up tiny FASTA record; no real sequence data.
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("syn_sketch.fa");
        fs::write(&fa_path, ">s1\nACGTACGTACGTACGTACGTACGT\n").unwrap();

        // sketch_size = 0 is allowed and returns an empty sketch.
        let s0 = count_inputs(
            std::slice::from_ref(&fa_path),
            &CountConfig {
                k: 11,
                sketch_size: 0,
                out_path: dir.path().join("s0.ktab"),
                ..Default::default()
            },
        )
        .unwrap();
        assert!(s0.sketch_hex.is_empty());

        // Values above 100,000 are accepted without cap (matching `main`) and
        // lazily bounded by the number of retained k-mers.
        for large_size in [100_001usize, 250_000, usize::MAX] {
            let res = count_inputs(
                std::slice::from_ref(&fa_path),
                &CountConfig {
                    k: 11,
                    sketch_size: large_size,
                    out_path: dir.path().join(format!("s_{large_size}.ktab")),
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(res.sketch_hex.len() as u64, res.distinct_retained);
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_keeps_near_name_suffix_and_uppercase_files() {
        use std::os::unix::fs::MetadataExt;

        // Synthetic / made-up files and mock procfs only; kills H04 (suffix match)
        // and H05 (case-insensitive match) at `is_known_spill_file_name`.
        for known in KNOWN_SPILL_FILE_NAMES {
            assert!(is_known_spill_file_name(known), "missing exact {known}");
            let suffixed = format!("keep_{known}");
            assert!(
                !is_known_spill_file_name(&suffixed),
                "suffix near-name must be rejected: {suffixed}"
            );
            let upper = known.to_uppercase();
            assert!(
                !is_known_spill_file_name(&upper),
                "upper-case near-name must be rejected: {upper}"
            );
        }

        let dir = tempfile::tempdir().unwrap();
        let my_uid = fs::metadata("/proc/self").unwrap().uid();
        let proc_root = dir.path().join("mock_proc");
        fs::create_dir_all(proc_root.join("self")).unwrap();
        let spill_root = dir.path().join("spills");
        fs::create_dir(&spill_root).unwrap();

        let dead_pid = 999_888u32;
        let control_name = format!("grm-kcount-{dead_pid}-0");
        assert_eq!(parse_spill_dir_pid(&control_name), Some(dead_pid));
        let control_dir = spill_root.join(&control_name);
        fs::create_dir(&control_dir).unwrap();
        for name in KNOWN_SPILL_FILE_NAMES {
            fs::write(control_dir.join(name), b"").unwrap();
        }

        let mut kept_dirs: Vec<(PathBuf, Vec<String>)> = Vec::new();
        let mut nonce = 1usize;
        for known in KNOWN_SPILL_FILE_NAMES {
            let suffixed = format!("keep_{known}");
            let upper = known.to_uppercase();

            // 1) Near-name file alone (suffix and upper-case).
            let suffix_alone_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&suffix_alone_name), Some(dead_pid));
            let suffix_alone = spill_root.join(&suffix_alone_name);
            fs::create_dir(&suffix_alone).unwrap();
            fs::write(suffix_alone.join(&suffixed), b"").unwrap();
            kept_dirs.push((suffix_alone, vec![suffixed.clone()]));

            let upper_alone_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&upper_alone_name), Some(dead_pid));
            let upper_alone = spill_root.join(&upper_alone_name);
            fs::create_dir(&upper_alone).unwrap();
            fs::write(upper_alone.join(&upper), b"").unwrap();
            kept_dirs.push((upper_alone, vec![upper.clone()]));

            // 2) Near-name file alongside the other 5 empty known spill files.
            let suffix_mixed_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&suffix_mixed_name), Some(dead_pid));
            let suffix_mixed = spill_root.join(&suffix_mixed_name);
            fs::create_dir(&suffix_mixed).unwrap();
            let mut suffix_names = Vec::with_capacity(KNOWN_SPILL_FILE_NAMES.len());
            for other in KNOWN_SPILL_FILE_NAMES.iter().filter(|&&n| n != known) {
                fs::write(suffix_mixed.join(other), b"").unwrap();
                suffix_names.push((*other).to_string());
            }
            fs::write(suffix_mixed.join(&suffixed), b"").unwrap();
            suffix_names.push(suffixed);
            kept_dirs.push((suffix_mixed, suffix_names));

            let upper_mixed_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&upper_mixed_name), Some(dead_pid));
            let upper_mixed = spill_root.join(&upper_mixed_name);
            fs::create_dir(&upper_mixed).unwrap();
            let mut upper_names = Vec::with_capacity(KNOWN_SPILL_FILE_NAMES.len());
            for other in KNOWN_SPILL_FILE_NAMES.iter().filter(|&&n| n != known) {
                fs::write(upper_mixed.join(other), b"").unwrap();
                upper_names.push((*other).to_string());
            }
            fs::write(upper_mixed.join(&upper), b"").unwrap();
            upper_names.push(upper);
            kept_dirs.push((upper_mixed, upper_names));
        }

        let empty_prot = HashSet::new();
        assert_eq!(
            cleanup_stale_spill_dirs_in_proc(&spill_root, my_uid, &proc_root, &empty_prot),
            1,
            "only the valid control stale spill dir should be removed"
        );
        assert!(!control_dir.exists(), "control stale dir should be removed");
        for (kept_dir, names) in &kept_dirs {
            assert!(
                kept_dir.is_dir(),
                "near-name spill dir must stay: {}",
                kept_dir.display()
            );
            for name in names {
                assert!(
                    kept_dir.join(name).is_file(),
                    "file {name} in {} must stay",
                    kept_dir.display()
                );
            }
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_pass1_keeps_all_six_files_with_nonempty_fifo_or_hardlink() {
        use std::os::unix::fs::{FileTypeExt, MetadataExt};

        // Synthetic / made-up files and mock procfs only; kills H06 (Pass 1 len),
        // B07 (Pass 1 is_file), and B09 (Pass 1 nlink) regardless of read_dir order.
        let dir = tempfile::tempdir().unwrap();
        let my_uid = fs::metadata("/proc/self").unwrap().uid();
        let proc_root = dir.path().join("mock_proc");
        fs::create_dir_all(proc_root.join("self")).unwrap();
        let spill_root = dir.path().join("spills");
        fs::create_dir(&spill_root).unwrap();

        let dead_pid = 999_888u32;
        let control_name = format!("grm-kcount-{dead_pid}-0");
        assert_eq!(parse_spill_dir_pid(&control_name), Some(dead_pid));
        let control_dir = spill_root.join(&control_name);
        fs::create_dir(&control_dir).unwrap();
        for name in KNOWN_SPILL_FILE_NAMES {
            fs::write(control_dir.join(name), b"").unwrap();
        }

        let mut nonempty_dirs: Vec<(PathBuf, &str)> = Vec::new();
        let mut fifo_dirs: Vec<(PathBuf, &str)> = Vec::new();
        let mut hardlink_dirs: Vec<(PathBuf, &str, PathBuf)> = Vec::new();

        let mut nonce = 1usize;
        for (idx, &bad_name) in KNOWN_SPILL_FILE_NAMES.iter().enumerate() {
            // (a) 1-byte regular file among 5 empty known spill files (kills H06).
            let ne_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&ne_name), Some(dead_pid));
            let ne_dir = spill_root.join(&ne_name);
            fs::create_dir(&ne_dir).unwrap();
            for &other in KNOWN_SPILL_FILE_NAMES.iter().filter(|&&n| n != bad_name) {
                fs::write(ne_dir.join(other), b"").unwrap();
            }
            fs::write(ne_dir.join(bad_name), b"x").unwrap();
            nonempty_dirs.push((ne_dir, bad_name));

            // (b) 0-byte FIFO among 5 empty known spill files (kills B07).
            let fifo_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&fifo_name), Some(dead_pid));
            let fifo_dir = spill_root.join(&fifo_name);
            fs::create_dir(&fifo_dir).unwrap();
            for &other in KNOWN_SPILL_FILE_NAMES.iter().filter(|&&n| n != bad_name) {
                fs::write(fifo_dir.join(other), b"").unwrap();
            }
            let fifo_path = fifo_dir.join(bad_name);
            let status = std::process::Command::new("mkfifo")
                .arg(&fifo_path)
                .status()
                .unwrap();
            assert!(status.success(), "mkfifo failed: {status}");
            let fm = fs::symlink_metadata(&fifo_path).unwrap();
            assert!(fm.file_type().is_fifo());
            assert_eq!(fm.len(), 0);
            assert_eq!(fm.nlink(), 1);
            fifo_dirs.push((fifo_dir, bad_name));

            // (c) 0-byte hard-linked regular file among 5 empty known spill files (kills B09).
            let hl_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&hl_name), Some(dead_pid));
            let hl_dir = spill_root.join(&hl_name);
            fs::create_dir(&hl_dir).unwrap();
            for &other in KNOWN_SPILL_FILE_NAMES.iter().filter(|&&n| n != bad_name) {
                fs::write(hl_dir.join(other), b"").unwrap();
            }
            let outside_hl = dir.path().join(format!("outside_hl_{idx}.tmp"));
            fs::write(&outside_hl, b"").unwrap();
            let hl_path = hl_dir.join(bad_name);
            fs::hard_link(&outside_hl, &hl_path).unwrap();
            let hm = fs::symlink_metadata(&hl_path).unwrap();
            assert!(hm.file_type().is_file());
            assert_eq!(hm.len(), 0);
            assert_eq!(hm.nlink(), 2);
            hardlink_dirs.push((hl_dir, bad_name, outside_hl));
        }

        let empty_prot = HashSet::new();
        assert_eq!(
            cleanup_stale_spill_dirs_in_proc(&spill_root, my_uid, &proc_root, &empty_prot),
            1,
            "only the valid control stale spill dir should be removed"
        );
        assert!(!control_dir.exists(), "control stale dir should be removed");

        for (ne_dir, bad_name) in &nonempty_dirs {
            assert!(ne_dir.is_dir(), "non-empty spill dir must stay");
            for &name in &KNOWN_SPILL_FILE_NAMES {
                let p = ne_dir.join(name);
                assert!(
                    p.is_file(),
                    "file {name} in {} must stay after Pass 1 rejects 1-byte {bad_name}",
                    ne_dir.display()
                );
                if name == *bad_name {
                    assert_eq!(fs::read(&p).unwrap(), b"x");
                } else {
                    assert_eq!(fs::symlink_metadata(&p).unwrap().len(), 0);
                }
            }
        }

        for (fifo_dir, bad_name) in &fifo_dirs {
            assert!(fifo_dir.is_dir(), "FIFO spill dir must stay");
            for &name in &KNOWN_SPILL_FILE_NAMES {
                let p = fifo_dir.join(name);
                let m = fs::symlink_metadata(&p).unwrap_or_else(|e| {
                    panic!(
                        "entry {name} in {} vanished when FIFO {bad_name} was present: {e}",
                        fifo_dir.display()
                    )
                });
                if name == *bad_name {
                    assert!(m.file_type().is_fifo());
                } else {
                    assert!(m.file_type().is_file());
                    assert_eq!(m.len(), 0);
                }
            }
        }

        for (hl_dir, bad_name, outside_hl) in &hardlink_dirs {
            assert!(hl_dir.is_dir(), "hard-linked spill dir must stay");
            assert!(outside_hl.is_file(), "outside hardlink target must stay");
            for &name in &KNOWN_SPILL_FILE_NAMES {
                let p = hl_dir.join(name);
                let m = fs::symlink_metadata(&p).unwrap_or_else(|e| {
                    panic!(
                        "file {name} in {} vanished when hardlink {bad_name} was present: {e}",
                        hl_dir.display()
                    )
                });
                assert!(m.file_type().is_file());
                assert_eq!(m.len(), 0);
                if name == *bad_name {
                    assert_eq!(m.nlink(), 2);
                } else {
                    assert_eq!(m.nlink(), 1);
                }
            }
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_second_pass_refuses_fifo_swapped_in_between_passes() {
        use std::os::unix::fs::{FileTypeExt, MetadataExt};
        use std::sync::Arc;
        use std::sync::atomic::AtomicBool;

        // Synthetic / made-up files only; kills H10 (Pass 2 `cm.file_type().is_file()`).
        // Unlinking the 0-byte spill file and immediately running `mkfifo` at the
        // same path reuses the freed inode on ext4 so `(dev, ino)`, `uid`,
        // `nlink == 1`, and `len == 0` all still match Pass 1, leaving Pass 2's
        // `cm.file_type().is_file()` check as the sole guard.
        let dir = tempfile::tempdir().unwrap();
        let my_uid = fs::metadata("/proc/self").unwrap().uid();
        let empty_prot = HashSet::new();

        for attempt in 0..16 {
            let fifo_dir_name = format!("grm-kcount-999888-{attempt}");
            assert_eq!(parse_spill_dir_pid(&fifo_dir_name), Some(999_888));
            let fifo_dir = dir.path().join(&fifo_dir_name);
            fs::create_dir(&fifo_dir).unwrap();
            let fifo_child = fifo_dir.join("stage1.tmp");
            fs::write(&fifo_child, b"").unwrap();
            let old_id = {
                let m = fs::symlink_metadata(&fifo_child).unwrap();
                (m.dev(), m.ino())
            };

            let ran = Arc::new(AtomicBool::new(false));
            let ran_hook = Arc::clone(&ran);
            let same_ino = Arc::new(AtomicBool::new(false));
            let same_ino_hook = Arc::clone(&same_ino);

            let removed = {
                let _hook = set_stale_spill_between_passes_hook(move |d| {
                    let target = d.join("stage1.tmp");
                    fs::remove_file(&target).unwrap();
                    let status = std::process::Command::new("mkfifo")
                        .arg(&target)
                        .status()
                        .unwrap();
                    assert!(status.success(), "mkfifo failed: {status}");
                    let m = fs::symlink_metadata(&target).unwrap();
                    assert!(m.file_type().is_fifo());
                    assert_eq!(m.len(), 0);
                    assert_eq!(m.nlink(), 1);
                    if (m.dev(), m.ino()) == old_id {
                        same_ino_hook.store(true, Ordering::SeqCst);
                    }
                    ran_hook.store(true, Ordering::SeqCst);
                });
                remove_stale_spill_dir_safe(&fifo_dir, my_uid, &empty_prot)
            };

            assert!(
                ran.load(Ordering::SeqCst),
                "between-passes hook did not run"
            );
            assert!(
                !removed,
                "Pass 2 must refuse to remove a spill file replaced with a FIFO"
            );
            let after_meta =
                fs::symlink_metadata(&fifo_child).expect("swapped-in FIFO must stay after cleanup");
            assert!(
                after_meta.file_type().is_fifo(),
                "swapped-in entry must remain a FIFO"
            );
            assert!(
                fifo_dir.is_dir(),
                "spill directory holding swapped-in FIFO must stay"
            );
            if same_ino.load(Ordering::SeqCst) {
                break;
            }
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_entry_unchanged_checks_all_five_pass2_conditions() {
        use std::os::unix::fs::{FileTypeExt, MetadataExt};

        // Synthetic / made-up files only; deterministically covers every Pass 2
        // condition in `stale_spill_entry_unchanged` (is_file, uid, nlink, len,
        // dev, ino), killing H10 and all Pass 2 condition faults regardless of
        // parallel test scheduling.
        let dir = tempfile::tempdir().unwrap();

        // 1) Empty regular file (0 bytes, nlink == 1) with matching uid/dev/ino -> true.
        let empty_path = dir.path().join("stage1.tmp");
        fs::write(&empty_path, b"").unwrap();
        let em = fs::symlink_metadata(&empty_path).unwrap();
        assert!(em.file_type().is_file());
        assert_eq!(em.nlink(), 1);
        assert_eq!(em.len(), 0);
        assert!(
            stale_spill_entry_unchanged(&em, em.uid(), em.dev(), em.ino()),
            "empty single-link regular file with matching uid/dev/ino must pass"
        );

        // 2) FIFO (0 bytes, nlink == 1) with its own uid/dev/ino -> false (kills H10).
        let fifo_path = dir.path().join("stage2_shards.tmp");
        let status = std::process::Command::new("mkfifo")
            .arg(&fifo_path)
            .status()
            .unwrap();
        assert!(status.success(), "mkfifo failed: {status}");
        let fm = fs::symlink_metadata(&fifo_path).unwrap();
        assert!(fm.file_type().is_fifo());
        assert_eq!(fm.nlink(), 1);
        assert_eq!(fm.len(), 0);
        assert!(
            !stale_spill_entry_unchanged(&fm, fm.uid(), fm.dev(), fm.ino()),
            "FIFO must be rejected by Pass 2 file-type check"
        );

        // 3) 1-byte regular file with matching uid/dev/ino -> false (kills len == 0 fault).
        let nonempty_path = dir.path().join("stage2_subruns.tmp");
        fs::write(&nonempty_path, b"x").unwrap();
        let nm = fs::symlink_metadata(&nonempty_path).unwrap();
        assert!(nm.file_type().is_file());
        assert_eq!(nm.nlink(), 1);
        assert_eq!(nm.len(), 1);
        assert!(
            !stale_spill_entry_unchanged(&nm, nm.uid(), nm.dev(), nm.ino()),
            "1-byte regular file must be rejected by Pass 2 len == 0 check"
        );

        // 4) Hard-linked 0-byte regular file (nlink == 2) with matching uid/dev/ino -> false.
        let hl_a = dir.path().join("stage3_counts_a.tmp");
        let hl_b = dir.path().join("stage3_counts.tmp");
        fs::write(&hl_a, b"").unwrap();
        fs::hard_link(&hl_a, &hl_b).unwrap();
        let hm = fs::symlink_metadata(&hl_b).unwrap();
        assert!(hm.file_type().is_file());
        assert_eq!(hm.nlink(), 2);
        assert_eq!(hm.len(), 0);
        assert!(
            !stale_spill_entry_unchanged(&hm, hm.uid(), hm.dev(), hm.ino()),
            "hard-linked 0-byte regular file must be rejected by Pass 2 nlink == 1 check"
        );

        // 5) Wrong dev -> false.
        assert!(
            !stale_spill_entry_unchanged(&em, em.uid(), em.dev().wrapping_add(1), em.ino()),
            "mismatched dev must be rejected by Pass 2 dev check"
        );

        // 6) Wrong ino -> false.
        assert!(
            !stale_spill_entry_unchanged(&em, em.uid(), em.dev(), em.ino().wrapping_add(1)),
            "mismatched ino must be rejected by Pass 2 ino check"
        );

        // 7) Wrong my_uid -> false.
        assert!(
            !stale_spill_entry_unchanged(&em, em.uid().wrapping_add(1), em.dev(), em.ino()),
            "mismatched uid must be rejected by Pass 2 uid check"
        );
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn stale_spill_cleanup_keeps_near_name_trailing_text_files() {
        use std::os::unix::fs::MetadataExt;

        // Synthetic / made-up files and mock procfs only; rejects any spill name
        // with trailing text after a known name (e.g. stage1.tmp.old), both alone
        // and among the other 5 empty known spill files.
        for known in KNOWN_SPILL_FILE_NAMES {
            assert!(is_known_spill_file_name(known), "missing exact {known}");
            let trailing = format!("{known}.old");
            assert!(
                !is_known_spill_file_name(&trailing),
                "trailing-text near-name must be rejected: {trailing}"
            );
        }

        let dir = tempfile::tempdir().unwrap();
        let my_uid = fs::metadata("/proc/self").unwrap().uid();
        let proc_root = dir.path().join("mock_proc");
        fs::create_dir_all(proc_root.join("self")).unwrap();
        let spill_root = dir.path().join("spills");
        fs::create_dir(&spill_root).unwrap();

        let dead_pid = 999_888u32;
        let control_name = format!("grm-kcount-{dead_pid}-0");
        assert_eq!(parse_spill_dir_pid(&control_name), Some(dead_pid));
        let control_dir = spill_root.join(&control_name);
        fs::create_dir(&control_dir).unwrap();
        for name in KNOWN_SPILL_FILE_NAMES {
            fs::write(control_dir.join(name), b"").unwrap();
        }

        let mut kept_dirs: Vec<(PathBuf, Vec<String>)> = Vec::new();
        let mut nonce = 1usize;
        for known in KNOWN_SPILL_FILE_NAMES {
            let trailing = format!("{known}.old");

            // 1) Near-name file with trailing text alone in a dead spill dir.
            let alone_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&alone_name), Some(dead_pid));
            let alone_dir = spill_root.join(&alone_name);
            fs::create_dir(&alone_dir).unwrap();
            fs::write(alone_dir.join(&trailing), b"").unwrap();
            kept_dirs.push((alone_dir, vec![trailing.clone()]));

            // 2) Near-name file with trailing text among the other 5 empty known spill files.
            let mixed_name = format!("grm-kcount-{dead_pid}-{nonce}");
            nonce += 1;
            assert_eq!(parse_spill_dir_pid(&mixed_name), Some(dead_pid));
            let mixed_dir = spill_root.join(&mixed_name);
            fs::create_dir(&mixed_dir).unwrap();
            let mut mixed_names = Vec::with_capacity(KNOWN_SPILL_FILE_NAMES.len());
            for other in KNOWN_SPILL_FILE_NAMES.iter().filter(|&&n| n != known) {
                fs::write(mixed_dir.join(other), b"").unwrap();
                mixed_names.push((*other).to_string());
            }
            fs::write(mixed_dir.join(&trailing), b"").unwrap();
            mixed_names.push(trailing);
            kept_dirs.push((mixed_dir, mixed_names));
        }

        let empty_prot = HashSet::new();
        assert_eq!(
            cleanup_stale_spill_dirs_in_proc(&spill_root, my_uid, &proc_root, &empty_prot),
            1,
            "only the valid control stale spill dir should be removed"
        );
        assert!(!control_dir.exists(), "control stale dir should be removed");
        for (kept_dir, names) in &kept_dirs {
            assert!(
                kept_dir.is_dir(),
                "trailing-text near-name spill dir must stay: {}",
                kept_dir.display()
            );
            for name in names {
                assert!(
                    kept_dir.join(name).is_file(),
                    "file {name} in {} must stay",
                    kept_dir.display()
                );
            }
        }
    }
}
