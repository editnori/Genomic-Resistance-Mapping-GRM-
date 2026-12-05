//! Checked 2-bit packed Spectrum-Preserving String Set (SPSS / greedy
//! simplitig) archive format (`spss-archive`, magic `GRMSPS1\0`).
//!
//! At `5,000,000` distinct 31-mers, the combinatorial lower bound for a code
//! that stores only the sorted values is `5.1486` bytes per k-mer
//! (see `docs/kcount-formats.md`). Exploiting `(k - 1)`-base overlaps between
//! adjacent canonical k-mers collapses a presence-only k-mer set into
//! deterministic greedy simplitigs packed at 2 bits per base, while leaving
//! `.kset` v1 (`GRMKSET1`), `.grk` (`GRMKGR1\0`), and `.ktab` (`GRMKTB1\0`)
//! untouched as random-access and merge forms.
//!
//! Because `.spss` encodes presence-only k-mer sets, archiving a counted
//! `.ktab` requires explicit opt-in (`drop_counts = true` / `--drop-counts`)
//! and discards k-mer counts. Archiving a legacy `.kset` v1 (`GRMKSET1`),
//! which carries no header checksum, requires explicit opt-in
//! (`allow_unchecked_kset = true` / `--allow-unchecked-kset`) and validates
//! every decoded key. Every `.spss` file carries an 80-byte fixed
//! header storing `k`, `InputModality`, `n_kmers`, `n_simplitigs`,
//! `total_bases`, the FNV-1a64 sorted-key digest, and a 32-byte SHA-256
//! header/body digest verified in a single streaming pass during decoding
//! alongside a post-decode digest-slot and file-length re-check on the same
//! open file handle.

use crate::confine;
use crate::dna::KmerSpace;
use crate::fnv::Fnv;
use crate::kcount::format::{
    AnyTableReader, InputModality, KtabWriteMeta, MAGIC_GRKSET, MAGIC_KTAB, TableFormat,
    check_output_extension, encode_bucket_keys, get_uleb, hex_bytes, put_uleb,
    write_gr_kset_from_buckets, write_ktab_from_buckets,
};
use crate::kcount::key::{KmerKey, KmerSpace64, KmerSpace128, MAX_K, MAX_K_U64, MIN_K};
use crate::kcount::preflight::SeqQualReader;
use crate::kset::{self, BUCKET_BITS, BUCKETS};
use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use ring::digest::{Context as Sha256Context, SHA256};
use rustc_hash::{FxBuildHasher, FxHashSet};
use serde::{Deserialize, Serialize};
use std::fs::{self, File};
use std::io::{BufWriter, Read, Write};
use std::os::unix::fs::FileExt;
use std::path::{Component, Path, PathBuf};
use std::time::Instant;

pub const MAGIC_SPSS1: &[u8; 8] = b"GRMSPS1\0";

/// Fixed header length for `GRMSPS1\0` (48-byte metadata prefix + 32-byte SHA-256 digest).
const SPSS_HEADER_LEN: usize = 80;
const SPSS_DIGEST_START: usize = 48;
const SPSS_DIGEST_END: usize = 80;

/// Cap on eager `Vec::try_reserve` hints before streaming table buckets.
const MAX_EAGER_CAP: usize = 1 << 20;

/// Summary returned by [`write_spss_from_mixed`], [`archive_from_table`],
/// [`archive_from_fasta`], and [`archive_auto`].
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ArchiveSummary {
    pub sample: String,
    pub k: usize,
    pub modality: InputModality,
    pub n_kmers: u64,
    pub n_simplitigs: u64,
    pub total_bases: u64,
    pub archive_bytes: u64,
    pub bytes_per_kmer: f64,
    pub counts_dropped: bool,
    pub fnv64: String,
    pub header_sha256: String,
    pub elapsed_ms: f64,
}

/// Summary returned by [`expand_to_kset_v1`], [`expand_to_gr`], and
/// [`expand_to_ktab`].
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ExpandSummary {
    pub format: String,
    pub sample: String,
    pub k: usize,
    pub modality: Option<InputModality>,
    pub n_kmers: u64,
    pub n_simplitigs: u64,
    pub total_bases: u64,
    pub output_bytes: u64,
    pub fnv64: String,
    pub header_sha256: String,
    pub elapsed_ms: f64,
}

/// Decoded header metadata for an `spss-archive` (`GRMSPS1\0`) file.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub struct SpssHeader {
    pub k: usize,
    pub modality: InputModality,
    pub name: String,
    pub n_kmers: u64,
    pub n_simplitigs: u64,
    pub total_bases: u64,
    pub fnv64_digest: u64,
    pub digest_sha256: [u8; 32],
    pub archive_bytes: u64,
}

/// Result of full `.spss` verification (SHA-256 + simplitig decode + FNV-1a64).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SpssVerifyResult {
    pub header: SpssHeader,
    pub keys_sha256: String,
    pub sketch_hex: Option<Vec<String>>,
}

struct ParsedSpssLayout {
    header: SpssHeader,
    lengths_off: u64,
    lengths_byte_len: usize,
    packed_off: u64,
    packed_len: usize,
}

/// Allocates a zero-filled byte buffer using fallible `try_reserve_exact` so
/// damaged files can never trigger an OOM abort or capacity-overflow panic.
fn alloc_zeroed_checked(len: usize, label: &str) -> Result<Vec<u8>> {
    let mut buf = Vec::new();
    buf.try_reserve_exact(len)
        .with_context(|| format!("{label}: allocation of {len} bytes failed"))?;
    buf.resize(len, 0);
    Ok(buf)
}

/// Re-reads the on-disk 32-byte digest slot `[48..80]` and re-stats the file
/// length on the already-open handle, rejecting any change relative to the
/// values verified when the `.spss` file was opened.
fn verify_spss_digest_slot_and_len(
    path: &Path,
    file: &File,
    expected_len: u64,
    expected_digest: &[u8; 32],
) -> Result<()> {
    let mut disk_slot = [0u8; SPSS_DIGEST_END - SPSS_DIGEST_START];
    let slot_res = file.read_exact_at(&mut disk_slot, SPSS_DIGEST_START as u64);
    let cur_len = file.metadata()?.len();
    ensure!(
        cur_len == expected_len,
        "{}: GRMSPS1 SHA-256 integrity check failed: file length changed ({expected_len} -> {cur_len})",
        path.display()
    );
    slot_res.with_context(|| format!("re-read SPSS digest slot {}", path.display()))?;
    ensure!(
        disk_slot == *expected_digest,
        "{}: GRMSPS1 SHA-256 integrity check failed: digest slot changed on disk ({} -> {})",
        path.display(),
        hex_bytes(expected_digest),
        hex_bytes(&disk_slot)
    );
    Ok(())
}

/// Contiguous LSB-first 2-bit DNA base packer (4 bases per byte).
struct PackedBases {
    bytes: Vec<u8>,
    len: usize,
}

impl PackedBases {
    fn with_capacity_bases(cap_bases: usize) -> Self {
        Self {
            bytes: Vec::with_capacity(cap_bases.div_ceil(4)),
            len: 0,
        }
    }

    #[inline]
    fn push(&mut self, code: u8) {
        debug_assert!(code < 4);
        let shift = (self.len & 3) * 2;
        if shift == 0 {
            self.bytes.push(code);
        } else if let Some(last) = self.bytes.last_mut() {
            *last |= code << shift;
        }
        self.len += 1;
    }
}

/// Greedy ProphAsm-style simplitig builder over a sorted set of distinct raw
/// canonical k-mers. Output is deterministic because seeds and extensions
/// follow canonical ascending and A/C/G/T order.
fn build_simplitigs_generic<K: KmerKey>(
    k: usize,
    raw_sorted: &[K],
) -> (Vec<usize>, Vec<u8>, usize) {
    let space = K::new_space(k);
    let mut unvisited = FxHashSet::with_capacity_and_hasher(raw_sorted.len(), FxBuildHasher);
    for &x in raw_sorted {
        unvisited.insert(x);
    }

    let mask: u128 = if 2 * k == 128 {
        u128::MAX
    } else {
        (1u128 << (2 * k)) - 1
    };
    let left_shift = 2 * (k as u32 - 1);

    let mut lengths = Vec::new();
    let mut packed = PackedBases::with_capacity_bases(raw_sorted.len() + k * 64);
    let mut right_buf: Vec<u8> = Vec::with_capacity(1024);
    let mut left_buf: Vec<u8> = Vec::with_capacity(1024);

    for &seed in raw_sorted {
        if !unvisited.remove(&seed) {
            continue;
        }
        right_buf.clear();
        left_buf.clear();

        // Extend right greedily in deterministic A/C/G/T order.
        let mut cur = seed;
        loop {
            let shifted = (cur.to_u128() << 2) & mask;
            let mut extended = false;
            for b in 0u8..4 {
                let cand_fwd = K::from_u128(shifted | (b as u128));
                let cand_rc = K::reverse_complement(&space, cand_fwd);
                let cand_canon = cand_fwd.min(cand_rc);
                if unvisited.remove(&cand_canon) {
                    right_buf.push(b);
                    cur = cand_fwd;
                    extended = true;
                    break;
                }
            }
            if !extended {
                break;
            }
        }

        // Extend left greedily in deterministic A/C/G/T order.
        let mut cur = seed;
        loop {
            let shifted = cur.to_u128() >> 2;
            let mut extended = false;
            for b in 0u8..4 {
                let cand_fwd = K::from_u128(shifted | ((b as u128) << left_shift));
                let cand_rc = K::reverse_complement(&space, cand_fwd);
                let cand_canon = cand_fwd.min(cand_rc);
                if unvisited.remove(&cand_canon) {
                    left_buf.push(b);
                    cur = cand_fwd;
                    extended = true;
                    break;
                }
            }
            if !extended {
                break;
            }
        }

        for &b in left_buf.iter().rev() {
            packed.push(b);
        }
        let seed_bits = seed.to_u128();
        for i in (0..k).rev() {
            packed.push(((seed_bits >> (2 * i)) & 3) as u8);
        }
        for &b in &right_buf {
            packed.push(b);
        }
        lengths.push(left_buf.len() + k + right_buf.len());
    }

    debug_assert!(unvisited.is_empty());
    (lengths, packed.bytes, packed.len)
}

struct SpssPayload<'a> {
    src: Option<&'a Path>,
    name: &'a str,
    k: usize,
    modality: InputModality,
    n_kmers: u64,
    fnv64_digest: u64,
    lengths: &'a [usize],
    packed_bases: &'a [u8],
    total_bases: u64,
}

/// Removes directories freshly created by this run in reverse (deepest-first)
/// order, leaving pre-existing directories untouched. Directory rollback via
/// `fs::remove_dir` removes only empty directories, so under a concurrent race
/// on the same path another process's empty directory at that path can be
/// removed while directory rollback removes no file; on a write failure,
/// however, the `.part` cleanup (`fs::remove_file(&part)`) can remove a regular
/// file that another process puts at `<out>.part` under a concurrent race.
pub(crate) fn remove_created_dirs(created: &[PathBuf]) {
    for d in created.iter().rev() {
        let _ = fs::remove_dir(d);
    }
}

/// Creates any missing parent directory components of `parent` and returns the
/// exact paths created by this call so a subsequent refusal or write failure
/// across `.spss`, `.kset`, `.grk`, and `.ktab` outputs can remove them cleanly
/// without leaving new directories behind. For `preflight`, it removes the
/// parents it made on a refusal, while a failed write can leave them. Directory
/// rollback removes only empty directories (under a race another process's
/// empty directory at that path can be removed while rollback removes no file),
/// whereas `.part` cleanup (`fs::remove_file(&part)`) can remove a regular file
/// that another process puts at `<out>.part` under a concurrent race.
pub(crate) fn create_missing_parents(parent: &Path) -> Result<Vec<PathBuf>> {
    let mut cur = PathBuf::new();
    let mut created = Vec::new();
    for comp in parent.components() {
        match comp {
            Component::Prefix(_)
            | Component::RootDir
            | Component::CurDir
            | Component::ParentDir => {
                cur.push(comp);
            }
            Component::Normal(seg) => {
                cur.push(seg);
                match fs::symlink_metadata(&cur) {
                    Ok(_) => match fs::metadata(&cur) {
                        Ok(m) if m.is_dir() => {}
                        Ok(_) => {
                            remove_created_dirs(&created);
                            bail!("{} is not a directory", cur.display());
                        }
                        Err(e) => {
                            remove_created_dirs(&created);
                            return Err(e).with_context(|| format!("inspect {}", cur.display()));
                        }
                    },
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                        if let Err(ce) = fs::create_dir(&cur) {
                            if ce.kind() == std::io::ErrorKind::AlreadyExists
                                && fs::metadata(&cur).is_ok_and(|m| m.is_dir())
                            {
                                continue;
                            }
                            remove_created_dirs(&created);
                            return Err(ce).with_context(|| format!("create {}", cur.display()));
                        }
                        created.push(cur.clone());
                    }
                    Err(e) => {
                        remove_created_dirs(&created);
                        return Err(e).with_context(|| format!("inspect {}", cur.display()));
                    }
                }
            }
        }
    }
    Ok(created)
}

/// Refuses writing `dst` (or its `<dst>.part` temporary path) when it resolves
/// to the same file as `src` by device and inode.
pub(crate) fn refuse_archive_output_same_as_input(src: &Path, dst: &Path) -> Result<()> {
    crate::kcount::refuse_output_same_as_inputs(&[src], dst)
}

/// Ensures `path` carries the `.spss` extension so an SPSS archive
/// (`GRMSPS1\0`) is never written under another format's suffix.
pub fn check_spss_output_extension(path: &Path) -> Result<()> {
    let got = path.extension().and_then(|s| s.to_str());
    ensure!(
        got == Some("spss"),
        "output path {} has extension {:?}, which disagrees with GRMSPS1 (expected .spss)",
        path.display(),
        got
    );
    Ok(())
}

fn write_spss_file(dst: &Path, p: &SpssPayload<'_>) -> Result<(u64, [u8; 32])> {
    check_spss_output_extension(dst)?;
    ensure!((MIN_K..=MAX_K).contains(&p.k), "unsupported k {}", p.k);
    let name_len = u32::try_from(p.name.len()).context("sample name exceeds u32 length")?;
    let mut len_bytes = Vec::with_capacity(p.lengths.len().saturating_mul(2));
    for &l in p.lengths {
        ensure!(l >= p.k, "simplitig length {l} shorter than k={}", p.k);
        put_uleb(&mut len_bytes, (l - p.k) as u64);
    }
    let lengths_byte_len = len_bytes.len() as u64;

    // Fixed header prefix [0..48]; bytes [48..80] hold SHA-256 of
    // [0..48] || name || lengths_byte_len || len_bytes || packed_bases.
    let mut prefix = [0u8; SPSS_DIGEST_START];
    prefix[0..8].copy_from_slice(MAGIC_SPSS1);
    prefix[8] = p.k as u8;
    prefix[9] = p.modality.as_byte();
    // [10..12] reserved = 0
    prefix[12..16].copy_from_slice(&name_len.to_le_bytes());
    prefix[16..24].copy_from_slice(&p.n_kmers.to_le_bytes());
    prefix[24..32].copy_from_slice(&(p.lengths.len() as u64).to_le_bytes());
    prefix[32..40].copy_from_slice(&p.total_bases.to_le_bytes());
    prefix[40..48].copy_from_slice(&p.fnv64_digest.to_le_bytes());

    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&prefix);
    sha.update(p.name.as_bytes());
    sha.update(&lengths_byte_len.to_le_bytes());
    sha.update(&len_bytes);
    sha.update(p.packed_bases);
    let digest = sha.finish();
    let mut digest_arr = [0u8; 32];
    digest_arr.copy_from_slice(digest.as_ref());

    let created_dirs = if let Some(parent) = dst.parent()
        && !parent.as_os_str().is_empty()
    {
        create_missing_parents(parent)?
    } else {
        Vec::new()
    };
    if let Some(src) = p.src
        && let Err(e) = refuse_archive_output_same_as_input(src, dst)
    {
        remove_created_dirs(&created_dirs);
        return Err(e);
    }

    let part = confine::suffixed(dst, ".part");
    if let Err(e) = confine::regular_or_absent(dst) {
        remove_created_dirs(&created_dirs);
        return Err(e);
    }
    let part_file = match confine::create_part(&part) {
        Ok(f) => f,
        Err(e) => {
            remove_created_dirs(&created_dirs);
            return Err(e);
        }
    };
    let mut w = BufWriter::new(part_file);
    let written = (|| -> Result<()> {
        w.write_all(&prefix)?;
        w.write_all(&digest_arr)?;
        w.write_all(p.name.as_bytes())?;
        w.write_all(&lengths_byte_len.to_le_bytes())?;
        w.write_all(&len_bytes)?;
        w.write_all(p.packed_bases)?;
        w.flush()?;
        confine::replace_with(&part, dst)
    })();
    drop(w);
    if written.is_err() {
        if confine::regular_or_absent(&part).unwrap_or(false) {
            let _ = fs::remove_file(&part);
        }
        remove_created_dirs(&created_dirs);
    }
    written?;
    Ok((fs::metadata(dst)?.len(), digest_arr))
}

#[allow(clippy::too_many_arguments)]
fn finish_archive_from_raw<K: KmerKey>(
    src: Option<&Path>,
    dst: &Path,
    name: &str,
    k: usize,
    modality: InputModality,
    raw_sorted: &[K],
    fnv: Fnv,
    counts_dropped: bool,
    t0: Instant,
) -> Result<ArchiveSummary> {
    let (lengths, packed_bases, total_bases) = build_simplitigs_generic(k, raw_sorted);
    let n_kmers = raw_sorted.len() as u64;
    let n_simplitigs = lengths.len() as u64;
    let total_bases_u64 = total_bases as u64;
    let expected_bases = (k as u64 - 1)
        .checked_mul(n_simplitigs)
        .and_then(|o| n_kmers.checked_add(o))
        .context("SPSS total_bases overflow")?;
    ensure!(
        total_bases_u64 == expected_bases,
        "SPSS invariant violated: total_bases={total_bases_u64}, n_kmers={n_kmers}, n_simplitigs={n_simplitigs}"
    );

    let (archive_bytes, digest_sha256) = write_spss_file(
        dst,
        &SpssPayload {
            src,
            name,
            k,
            modality,
            n_kmers,
            fnv64_digest: fnv.0,
            lengths: &lengths,
            packed_bases: &packed_bases,
            total_bases: total_bases_u64,
        },
    )?;
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let bytes_per_kmer = if n_kmers == 0 {
        0.0
    } else {
        archive_bytes as f64 / n_kmers as f64
    };
    Ok(ArchiveSummary {
        sample: name.to_string(),
        k,
        modality,
        n_kmers,
        n_simplitigs,
        total_bases: total_bases_u64,
        archive_bytes,
        bytes_per_kmer,
        counts_dropped,
        fnv64: fnv.hex(),
        header_sha256: hex_bytes(&digest_sha256),
        elapsed_ms,
    })
}

/// Archives sorted distinct mixed keys directly into a verified `GRMSPS1\0`
/// SPSS archive.
///
/// Validates that `K::WIDTH_BYTES` matches `k` (`u64` for `k <= 32`, `u128`
/// for `k > 32`), `mixed_sorted` is strictly sorted, every key is strictly
/// below `4^k`, and every unmixed key is canonical.
pub fn write_spss_from_mixed<K: KmerKey>(
    dst: &Path,
    name: &str,
    k: usize,
    modality: InputModality,
    mixed_sorted: &[K],
) -> Result<ArchiveSummary> {
    write_spss_from_mixed_inner(None, dst, name, k, modality, mixed_sorted)
}

fn write_spss_from_mixed_inner<K: KmerKey>(
    src: Option<&Path>,
    dst: &Path,
    name: &str,
    k: usize,
    modality: InputModality,
    mixed_sorted: &[K],
) -> Result<ArchiveSummary> {
    let t0 = Instant::now();
    check_spss_output_extension(dst)?;
    ensure!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
    let want_width = if k <= MAX_K_U64 { 8 } else { 16 };
    ensure!(
        K::WIDTH_BYTES == want_width,
        "cannot archive SPSS k={k} from {}-byte key (expected {want_width}-byte key)",
        K::WIDTH_BYTES
    );
    ensure!(
        mixed_sorted.windows(2).all(|w| w[0] < w[1]),
        "input mixed keys must be strictly sorted and unique"
    );
    let space = K::new_space(k);
    let mask: u128 = if 2 * k == 128 {
        u128::MAX
    } else {
        (1u128 << (2 * k)) - 1
    };
    let mut fnv = Fnv::new();
    let mut raw = Vec::new();
    raw.try_reserve(mixed_sorted.len())
        .context("SPSS raw key buffer allocation failed")?;
    for &y in mixed_sorted {
        ensure!(
            y.to_u128() <= mask,
            "input mixed key {:x} exceeds 4^k - 1 for k={k}",
            y.to_u128()
        );
        let x = K::unmix(&space, y);
        ensure!(
            x.to_u128() <= mask,
            "unmixed key {:x} exceeds 4^k - 1 for k={k}",
            x.to_u128()
        );
        ensure!(
            x <= K::reverse_complement(&space, x),
            "input key unmixes to non-canonical k-mer for k={k}"
        );
        y.with_le_bytes(|b| fnv.bytes(&b[..want_width]));
        raw.push(x);
    }
    raw.par_sort_unstable();
    debug_assert!(raw.windows(2).all(|w| w[0] < w[1]));

    finish_archive_from_raw(src, dst, name, k, modality, &raw, fnv, false, t0)
}

/// Validates every decoded mixed key in one bucket of an unchecked legacy
/// `.kset` v1 (`GRMKSET1`) table: strictly ascending within the bucket,
/// belonging to `bucket`, strictly below `4^k` (no non-zero bits at or above
/// `2 * k`), and unmixing to a canonical k-mer.
pub(crate) fn validate_v1_bucket_keys<K: KmerKey>(
    src: &Path,
    k: usize,
    bucket: usize,
    space: &K::Space,
    bucket_keys: &[K],
) -> Result<()> {
    let mask: u128 = if 2 * k == 128 {
        u128::MAX
    } else {
        (1u128 << (2 * k)) - 1
    };
    let mut prev: Option<K> = None;
    for &mixed in bucket_keys {
        if let Some(p) = prev {
            ensure!(
                mixed > p,
                "{}: unchecked .kset v1 bucket {bucket} keys are not strictly ascending",
                src.display()
            );
        }
        prev = Some(mixed);
        ensure!(
            mixed.to_u128() <= mask,
            "{}: unchecked .kset v1 bucket {bucket} key exceeds 4^k - 1 for k={k}",
            src.display()
        );
        ensure!(
            mixed.bucket_of(k, BUCKET_BITS) == bucket,
            "{}: unchecked .kset v1 bucket {bucket} key belongs to bucket {}",
            src.display(),
            mixed.bucket_of(k, BUCKET_BITS)
        );
        let raw = K::unmix(space, mixed);
        ensure!(
            raw.to_u128() <= mask,
            "{}: unchecked .kset v1 bucket {bucket} unmixed key exceeds 4^k - 1 for k={k}",
            src.display()
        );
        ensure!(
            raw <= K::reverse_complement(space, raw),
            "{}: unchecked .kset v1 bucket {bucket} contains non-canonical k-mer",
            src.display()
        );
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn archive_from_reader(
    src: &Path,
    reader: &AnyTableReader,
    dst: &Path,
    name: &str,
    modality_override: Option<InputModality>,
    drop_counts: bool,
    allow_unchecked_kset: bool,
    t0: Instant,
) -> Result<ArchiveSummary> {
    let is_v1 = matches!(reader, AnyTableReader::V1(_));
    if is_v1 {
        ensure!(
            allow_unchecked_kset,
            "{}: refusing to archive unchecked .kset v1 (GRMKSET1) without --allow-unchecked-kset; .kset v1 carries no header checksum",
            src.display()
        );
    }

    let k = reader.k();
    let out_modality = modality_override.unwrap_or_else(|| reader.modality().unwrap_or_default());

    let mut counts_dropped = false;
    if let AnyTableReader::Tab(tab) = reader
        && (!tab.presence_only || tab.max_count_observed > 1)
    {
        ensure!(
            drop_counts,
            "{}: refusing to archive counted .ktab (max_count_observed={}) without --drop-counts; SPSS archives store presence-only k-mer sets and discard counts",
            src.display(),
            tab.max_count_observed
        );
        counts_dropped = tab.max_count_observed > 1;
    }

    let cap = usize::try_from(reader.n_kmers())
        .context("table n_kmers exceeds addressable memory")?
        .min(MAX_EAGER_CAP);

    if k <= MAX_K_U64 {
        let v1_space = is_v1.then(|| KmerSpace64::new(k));
        let mut keys: Vec<u64> = Vec::new();
        keys.try_reserve(cap)
            .context("SPSS table key buffer allocation failed")?;
        let mut kbuf = Vec::new();
        let mut cbuf = Vec::new();
        let mut counts = Vec::new();
        for b in 0..BUCKETS {
            let bucket_start = keys.len();
            counts.clear();
            reader.read_bucket::<u64>(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
            if let Some(ref space) = v1_space {
                validate_v1_bucket_keys(src, k, b, space, &keys[bucket_start..])?;
            }
            if counts.iter().any(|&c| c > 1) {
                ensure!(
                    drop_counts,
                    "{}: refusing to archive counted table without --drop-counts",
                    src.display()
                );
                counts_dropped = true;
            }
        }
        #[cfg(test)]
        run_after_archive_table_decode_hook(src);
        reader.verify_digest_slot_and_len()?;
        let mut summary =
            write_spss_from_mixed_inner(Some(src), dst, name, k, out_modality, &keys)?;
        summary.counts_dropped = counts_dropped;
        summary.elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        Ok(summary)
    } else {
        ensure!(
            !is_v1,
            "{}: .kset v1 does not support k={k} > {MAX_K_U64}",
            src.display()
        );
        let mut keys: Vec<u128> = Vec::new();
        keys.try_reserve(cap)
            .context("SPSS table key buffer allocation failed")?;
        let mut kbuf = Vec::new();
        let mut cbuf = Vec::new();
        let mut counts = Vec::new();
        for b in 0..BUCKETS {
            counts.clear();
            reader.read_bucket::<u128>(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
            if counts.iter().any(|&c| c > 1) {
                ensure!(
                    drop_counts,
                    "{}: refusing to archive counted table without --drop-counts",
                    src.display()
                );
                counts_dropped = true;
            }
        }
        #[cfg(test)]
        run_after_archive_table_decode_hook(src);
        reader.verify_digest_slot_and_len()?;
        let mut summary =
            write_spss_from_mixed_inner(Some(src), dst, name, k, out_modality, &keys)?;
        summary.counts_dropped = counts_dropped;
        summary.elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        Ok(summary)
    }
}

/// Archives a `.kset` v1 (`GRMKSET1`), `.grk` (`GRMKGR1\0`), or `.ktab`
/// (`GRMKTB1\0`) table into a verified `GRMSPS1\0` SPSS archive.
///
/// Refuses counted `.ktab` inputs (non-presence-only or any count > 1) unless
/// `drop_counts` is `true`, because `.spss` stores presence-only k-mer sets
/// and discards counts. Refuses legacy `.kset` v1 (`GRMKSET1`, no header
/// checksum) unless `allow_unchecked_kset` is `true`, and validates every
/// decoded key when enabled.
pub fn archive_from_table(
    src: &Path,
    dst: &Path,
    name: &str,
    modality_override: Option<InputModality>,
    drop_counts: bool,
    allow_unchecked_kset: bool,
) -> Result<ArchiveSummary> {
    let t0 = Instant::now();
    refuse_archive_output_same_as_input(src, dst)?;
    check_spss_output_extension(dst)?;
    let reader = AnyTableReader::open(src)?;
    archive_from_reader(
        src,
        &reader,
        dst,
        name,
        modality_override,
        drop_counts,
        allow_unchecked_kset,
        t0,
    )
}

/// Archives one FASTA or FASTQ file (plain or `.gz`, including multi-member
/// `.gz`) directly into a verified `GRMSPS1\0` SPSS archive at the requested
/// `k`, refusing mixed FASTA and FASTQ records in any order.
pub fn archive_from_fasta(
    src: &Path,
    dst: &Path,
    k: usize,
    name: &str,
    modality: InputModality,
) -> Result<ArchiveSummary> {
    let t0 = Instant::now();
    refuse_archive_output_same_as_input(src, dst)?;
    check_spss_output_extension(dst)?;
    ensure!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
    if k <= MAX_K_U64 {
        let space = KmerSpace64::new(k);
        let mut raw = Vec::new();
        let mut reader = SeqQualReader::open(src)?;
        reader.for_each_record_with_expected(None, |seq, _| {
            space.for_each_canonical(seq, |x| raw.push(x));
            Ok(())
        })?;
        raw.par_sort_unstable();
        raw.dedup();
        let mut mixed = Vec::new();
        mixed
            .try_reserve_exact(raw.len())
            .context("SPSS mixed key buffer allocation failed")?;
        for &x in &raw {
            mixed.push(space.mix(x));
        }
        mixed.par_sort_unstable();
        let mut fnv = Fnv::new();
        for &y in &mixed {
            y.with_le_bytes(|b| fnv.bytes(b));
        }
        drop(mixed);
        finish_archive_from_raw(Some(src), dst, name, k, modality, &raw, fnv, false, t0)
    } else {
        let space = KmerSpace128::new(k);
        let mut raw = Vec::new();
        let mut reader = SeqQualReader::open(src)?;
        reader.for_each_record_with_expected(None, |seq, _| {
            space.for_each_canonical(seq, |x| raw.push(x));
            Ok(())
        })?;
        raw.par_sort_unstable();
        raw.dedup();
        let mut mixed = Vec::new();
        mixed
            .try_reserve_exact(raw.len())
            .context("SPSS mixed key buffer allocation failed")?;
        for &x in &raw {
            mixed.push(space.mix(x));
        }
        mixed.par_sort_unstable();
        let mut fnv = Fnv::new();
        for &y in &mixed {
            y.with_le_bytes(|b| fnv.bytes(b));
        }
        drop(mixed);
        finish_archive_from_raw(Some(src), dst, name, k, modality, &raw, fnv, false, t0)
    }
}

/// Detects whether `src` is a k-mer table (`GRMKSET1`, `GRMKGR1\0`,
/// `GRMKTB1\0`) or a sequence file (FASTA/FASTQ, plain or `.gz`) and archives
/// it with the explicit sample `name` (never copying input file names).
pub fn archive_auto(
    src: &Path,
    dst: &Path,
    k_override: Option<usize>,
    name: &str,
    modality_override: Option<InputModality>,
    drop_counts: bool,
    allow_unchecked_kset: bool,
) -> Result<ArchiveSummary> {
    refuse_archive_output_same_as_input(src, dst)?;
    check_spss_output_extension(dst)?;
    let mut magic = [0u8; 8];
    let mut f = File::open(src).with_context(|| format!("open {}", src.display()))?;
    let mut n = 0usize;
    while n < magic.len() {
        let got = f.read(&mut magic[n..])?;
        if got == 0 {
            break;
        }
        n += got;
    }
    drop(f);
    let is_table =
        n == 8 && (&magic == b"GRMKSET1" || &magic == MAGIC_KTAB || &magic == MAGIC_GRKSET);
    if is_table {
        let t0 = Instant::now();
        let reader = AnyTableReader::open(src)?;
        if let Some(req_k) = k_override {
            ensure!(
                req_k == reader.k(),
                "{}: --k {req_k} disagrees with input table k={}",
                src.display(),
                reader.k()
            );
        }
        archive_from_reader(
            src,
            &reader,
            dst,
            name,
            modality_override,
            drop_counts,
            allow_unchecked_kset,
            t0,
        )
    } else {
        let k = k_override.unwrap_or(31);
        let modality = modality_override.unwrap_or(InputModality::Unknown);
        archive_from_fasta(src, dst, k, name, modality)
    }
}

/// Parses and validates all header fields, arithmetic invariants, and payload
/// byte bounds against `file_len` BEFORE any dynamic allocation. When
/// `file_sha` is supplied, feeds the exact in-memory header prefix `[0..48]`,
/// sample name bytes, and 8-byte `lengths_byte_len` field into the streaming
/// SHA-256 context so those bytes are never re-read from disk.
fn parse_spss_header_and_layout(
    path: &Path,
    file: &File,
    file_len: u64,
    mut file_sha: Option<&mut Sha256Context>,
) -> Result<ParsedSpssLayout> {
    let min_file_len = (SPSS_HEADER_LEN as u64) + 8;
    ensure!(
        file_len >= min_file_len,
        "{} is truncated before GRMSPS1 header",
        path.display()
    );
    let mut head = [0u8; SPSS_HEADER_LEN];
    file.read_exact_at(&mut head, 0)
        .with_context(|| format!("read SPSS header of {}", path.display()))?;
    ensure!(
        &head[..8] == MAGIC_SPSS1,
        "{} is not a GRMSPS1 archive",
        path.display()
    );
    let k = head[8] as usize;
    ensure!(
        (MIN_K..=MAX_K).contains(&k),
        "{}: unsupported SPSS k {k}",
        path.display()
    );
    let modality = InputModality::from_byte(head[9])
        .with_context(|| format!("{}: invalid SPSS modality", path.display()))?;
    ensure!(
        head[10..12] == [0u8; 2],
        "{}: non-zero reserved header bytes in GRMSPS1",
        path.display()
    );

    let name_len_u32 = u32::from_le_bytes(head[12..16].try_into()?);
    let n_kmers = u64::from_le_bytes(head[16..24].try_into()?);
    let n_simplitigs = u64::from_le_bytes(head[24..32].try_into()?);
    let total_bases = u64::from_le_bytes(head[32..40].try_into()?);
    let fnv64_digest = u64::from_le_bytes(head[40..48].try_into()?);
    let mut digest_sha256 = [0u8; 32];
    digest_sha256.copy_from_slice(&head[SPSS_DIGEST_START..SPSS_DIGEST_END]);
    if let Some(sha) = file_sha.as_deref_mut() {
        sha.update(&head[..SPSS_DIGEST_START]);
    }

    if n_kmers == 0 {
        ensure!(
            n_simplitigs == 0 && total_bases == 0,
            "{}: empty SPSS archive has non-zero simplitig or base counts",
            path.display()
        );
    } else {
        ensure!(
            n_simplitigs >= 1 && n_simplitigs <= n_kmers,
            "{}: invalid n_simplitigs ({n_simplitigs}) for n_kmers ({n_kmers})",
            path.display()
        );
    }

    let overhead_bases = (k as u64 - 1)
        .checked_mul(n_simplitigs)
        .with_context(|| format!("{}: SPSS simplitig overhead overflow", path.display()))?;
    let expected_bases = n_kmers
        .checked_add(overhead_bases)
        .with_context(|| format!("{}: SPSS total_bases overflow", path.display()))?;
    ensure!(
        total_bases == expected_bases,
        "{}: corrupt SPSS counts (total_bases={total_bases}, expected {expected_bases})",
        path.display()
    );

    let packed_len_u64 = total_bases.div_ceil(4);
    let len_field_off = (SPSS_HEADER_LEN as u64)
        .checked_add(name_len_u32 as u64)
        .with_context(|| format!("{}: SPSS name length overflow", path.display()))?;
    let body_start = len_field_off
        .checked_add(8)
        .with_context(|| format!("{}: SPSS body offset overflow", path.display()))?;
    ensure!(
        body_start <= file_len,
        "{}: truncated before SPSS payload (need at least {body_start} bytes, file has {file_len})",
        path.display()
    );

    let body_remaining = file_len - body_start;
    let min_body = n_simplitigs
        .checked_add(packed_len_u64)
        .with_context(|| format!("{}: SPSS minimum body length overflow", path.display()))?;
    ensure!(
        min_body <= body_remaining,
        "{}: header declares {n_simplitigs} simplitigs and {packed_len_u64} packed bytes, exceeding {body_remaining} remaining bytes",
        path.display()
    );

    let name_len = usize::try_from(name_len_u32).context("SPSS name length overflow")?;
    let mut name_bytes = alloc_zeroed_checked(name_len, "GRMSPS1 name")?;
    if !name_bytes.is_empty() {
        file.read_exact_at(&mut name_bytes, SPSS_HEADER_LEN as u64)?;
    }
    if let Some(sha) = file_sha.as_deref_mut() {
        sha.update(&name_bytes);
    }
    let name = String::from_utf8(name_bytes)
        .with_context(|| format!("{}: sample name is not valid UTF-8", path.display()))?;

    let mut l_len_buf = [0u8; 8];
    file.read_exact_at(&mut l_len_buf, len_field_off)?;
    if let Some(sha) = file_sha {
        sha.update(&l_len_buf);
    }
    let lengths_byte_len_u64 = u64::from_le_bytes(l_len_buf);
    if n_simplitigs == 0 {
        ensure!(
            lengths_byte_len_u64 == 0 && packed_len_u64 == 0,
            "{}: empty SPSS archive has non-zero payload length",
            path.display()
        );
    } else {
        ensure!(
            lengths_byte_len_u64 >= n_simplitigs,
            "{}: simplitig length stream ({lengths_byte_len_u64} bytes) too short for {n_simplitigs} simplitigs",
            path.display()
        );
    }

    let packed_off = body_start
        .checked_add(lengths_byte_len_u64)
        .with_context(|| format!("{}: SPSS packed offset overflow", path.display()))?;
    let expected_total = packed_off
        .checked_add(packed_len_u64)
        .with_context(|| format!("{}: SPSS total file size overflow", path.display()))?;
    ensure!(
        file_len == expected_total,
        "{}: file size {file_len} does not match expected {expected_total}",
        path.display()
    );

    let _ = usize::try_from(n_kmers).context("SPSS n_kmers exceeds addressable memory")?;
    let _ =
        usize::try_from(n_simplitigs).context("SPSS n_simplitigs exceeds addressable memory")?;
    let lengths_byte_len =
        usize::try_from(lengths_byte_len_u64).context("SPSS lengths_byte_len overflow")?;
    let packed_len = usize::try_from(packed_len_u64).context("SPSS packed_len overflow")?;

    Ok(ParsedSpssLayout {
        header: SpssHeader {
            k,
            modality,
            name,
            n_kmers,
            n_simplitigs,
            total_bases,
            fnv64_digest,
            digest_sha256,
            archive_bytes: file_len,
        },
        lengths_off: body_start,
        lengths_byte_len,
        packed_off,
        packed_len,
    })
}

/// Reads and structurally validates header metadata and file bounds from an
/// already-open `spss-archive` (`GRMSPS1\0`) file without verifying the body
/// SHA-256 or expanding the packed bases.
pub(crate) fn read_spss_header_from_file(path: &Path, file: &File) -> Result<SpssHeader> {
    let file_len = file.metadata()?.len();
    let layout = parse_spss_header_and_layout(path, file, file_len, None)?;
    Ok(layout.header)
}

/// Reads and structurally validates header metadata and file bounds from an
/// `spss-archive` (`GRMSPS1\0`) file without verifying the body SHA-256 or
/// expanding the packed bases.
pub fn read_spss_header(path: &Path) -> Result<SpssHeader> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    read_spss_header_from_file(path, &file)
}

/// Sequential 64 KiB reader over the packed 2-bit base body that hashes every
/// exact refilled byte slice directly into the active single-pass `SHA-256`
/// context and retains the exact in-memory final packed byte for padding-bit
/// verification.
struct PackedBaseStream<'a> {
    file: &'a File,
    packed_off: u64,
    packed_len: usize,
    buf: [u8; 64 * 1024],
    buf_start: usize,
    buf_end: usize,
    hashed_bytes: usize,
    last_byte: Option<u8>,
    sha: &'a mut Sha256Context,
    #[cfg(test)]
    path: &'a Path,
    #[cfg(test)]
    refill_count: usize,
}

impl<'a> PackedBaseStream<'a> {
    fn new(
        #[cfg(test)] path: &'a Path,
        file: &'a File,
        packed_off: u64,
        packed_len: usize,
        sha: &'a mut Sha256Context,
    ) -> Self {
        Self {
            file,
            packed_off,
            packed_len,
            buf: [0u8; 64 * 1024],
            buf_start: 0,
            buf_end: 0,
            hashed_bytes: 0,
            last_byte: None,
            sha,
            #[cfg(test)]
            path,
            #[cfg(test)]
            refill_count: 0,
        }
    }

    #[inline]
    fn base_at(&mut self, base_idx: usize) -> Result<u128> {
        let byte_idx = base_idx >> 2;
        ensure!(
            byte_idx < self.packed_len,
            "SPSS base index {base_idx} exceeds packed payload"
        );
        if byte_idx >= self.buf_end {
            ensure!(
                byte_idx == self.hashed_bytes,
                "SPSS packed base stream accessed out of order"
            );
            #[cfg(test)]
            {
                let idx = self.refill_count;
                self.refill_count += 1;
                run_during_spss_decode_hook(self.path, idx);
            }
            let take = (self.packed_len - byte_idx).min(self.buf.len());
            let file_off = self
                .packed_off
                .checked_add(byte_idx as u64)
                .context("SPSS packed base offset overflow")?;
            self.file.read_exact_at(&mut self.buf[..take], file_off)?;
            self.sha.update(&self.buf[..take]);
            self.buf_start = byte_idx;
            self.buf_end = byte_idx + take;
            self.hashed_bytes += take;
            if self.buf_end == self.packed_len && take > 0 {
                self.last_byte = Some(self.buf[take - 1]);
            }
        }
        ensure!(
            byte_idx >= self.buf_start,
            "SPSS packed base stream rewound past active buffer"
        );
        let byte = self.buf[byte_idx - self.buf_start];
        Ok(((byte >> ((base_idx & 3) * 2)) & 3) as u128)
    }

    fn finish(self, path: &Path, total_bases: u64) -> Result<()> {
        ensure!(
            self.hashed_bytes == self.packed_len,
            "{}: SPSS packed stream hashed {} bytes, expected {}",
            path.display(),
            self.hashed_bytes,
            self.packed_len
        );
        let rem_bases = (total_bases % 4) as u32;
        if rem_bases != 0 && self.packed_len > 0 {
            let last_byte = self
                .last_byte
                .context("missing final packed byte in non-empty SPSS archive")?;
            let valid_mask = (1u8 << (rem_bases * 2)) - 1;
            ensure!(
                (last_byte & !valid_mask) == 0,
                "{}: non-zero trailing padding bits in GRMSPS1 packed bases",
                path.display()
            );
        }
        Ok(())
    }
}

struct OpenSpssStream {
    header: SpssHeader,
    lengths: Vec<usize>,
    file: File,
    file_len: u64,
    packed_off: u64,
    packed_len: usize,
    file_sha: Sha256Context,
}

fn open_spss_stream_with_header_check<F>(
    path: &Path,
    file: File,
    check_header: F,
) -> Result<OpenSpssStream>
where
    F: FnOnce(&SpssHeader) -> Result<()>,
{
    let file_len = file.metadata()?.len();
    let mut file_sha = Sha256Context::new(&SHA256);
    let layout = parse_spss_header_and_layout(path, &file, file_len, Some(&mut file_sha))?;

    check_header(&layout.header)?;

    let mut len_bytes = alloc_zeroed_checked(layout.lengths_byte_len, "GRMSPS1 lengths")?;
    if !len_bytes.is_empty() {
        file.read_exact_at(&mut len_bytes, layout.lengths_off)?;
        file_sha.update(&len_bytes);
    }

    let n_simplitigs = usize::try_from(layout.header.n_simplitigs)
        .context("SPSS n_simplitigs exceeds addressable memory")?;
    let mut lengths = Vec::new();
    lengths
        .try_reserve(n_simplitigs)
        .context("SPSS simplitig length list allocation failed")?;

    let k = layout.header.k;
    let mut pos = 0usize;
    let mut sum_bases = 0u64;
    for _ in 0..n_simplitigs {
        let extra = get_uleb(&len_bytes, &mut pos)?;
        let extra_usize = usize::try_from(extra).context("simplitig length overflow")?;
        let l = extra_usize
            .checked_add(k)
            .context("simplitig length overflow")?;
        sum_bases = sum_bases
            .checked_add(l as u64)
            .context("SPSS decoded bases overflow")?;
        ensure!(
            sum_bases <= layout.header.total_bases,
            "{}: decoded simplitig bases ({sum_bases}) exceed header total_bases ({})",
            path.display(),
            layout.header.total_bases
        );
        lengths.push(l);
    }
    ensure!(
        pos == len_bytes.len() && sum_bases == layout.header.total_bases,
        "{}: simplitig lengths do not match total_bases",
        path.display()
    );

    #[cfg(test)]
    run_after_spss_open_hook(path);

    Ok(OpenSpssStream {
        header: layout.header,
        lengths,
        file,
        file_len,
        packed_off: layout.packed_off,
        packed_len: layout.packed_len,
        file_sha,
    })
}

fn open_spss_stream_from_file(
    path: &Path,
    file: File,
    max_k: Option<usize>,
) -> Result<OpenSpssStream> {
    open_spss_stream_with_header_check(path, file, |hdr| {
        if let Some(limit) = max_k {
            ensure!(
                hdr.k <= limit,
                "cannot expand k={} into GRMKSET1 (max k is {limit}); use --format grk or --format ktab",
                hdr.k
            );
        }
        Ok(())
    })
}

/// Expands an already-open `spss-archive` (`GRMSPS1\0`) into 1,024 sorted,
/// strictly unique mixed-key buckets while streaming every refilled 64 KiB
/// packed-base slice into the single-pass `SHA-256` context, rejecting
/// consecutive duplicates and back-to-back in-bucket duplicates during
/// decoding (and all remaining duplicates after the per-bucket sort), guarding
/// every bucket growth with fallible `try_reserve`, checking trailing zero
/// padding bits on the exact final in-memory byte hashed, verifying the
/// finalized `SHA-256` digest, and re-checking the on-disk digest slot and
/// file length before dropping the file handle.
fn expand_spss_buckets_from_stream<K: KmerKey>(
    path: &Path,
    stream: OpenSpssStream,
) -> Result<(SpssHeader, Vec<Vec<K>>)> {
    let OpenSpssStream {
        header,
        lengths,
        file,
        file_len,
        packed_off,
        packed_len,
        mut file_sha,
    } = stream;
    let k = header.k;
    let want_width = if k <= MAX_K_U64 { 8 } else { 16 };
    ensure!(
        K::WIDTH_BYTES >= want_width,
        "{}: cannot decode SPSS k={k} into {}-byte key",
        path.display(),
        K::WIDTH_BYTES
    );
    let _ = usize::try_from(header.total_bases)
        .context("SPSS total_bases exceeds addressable memory")?;

    let space = K::new_space(k);
    let mask: u128 = if 2 * k == 128 {
        u128::MAX
    } else {
        (1u128 << (2 * k)) - 1
    };
    let shift = 2 * (k as u32 - 1);

    let mut buckets: Vec<Vec<K>> = Vec::new();
    buckets
        .try_reserve_exact(BUCKETS)
        .context("SPSS bucket directory allocation failed")?;
    for _ in 0..BUCKETS {
        buckets.push(Vec::new());
    }

    {
        let mut packed_stream = PackedBaseStream::new(
            #[cfg(test)]
            path,
            &file,
            packed_off,
            packed_len,
            &mut file_sha,
        );
        let mut base_off = 0usize;
        for &slen in &lengths {
            let mut fwd = 0u128;
            let mut rev = 0u128;
            let mut prev_canon: Option<K> = None;
            for j in 0..slen {
                let c = packed_stream.base_at(base_off + j)?;
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 - c) << shift);
                if j + 1 >= k {
                    let canon = K::from_u128(fwd.min(rev));
                    // Fast-path before mixing for adjacent homopolymer/palindrome
                    // repeats; `bucket.last() == Some(&mixed)` below catches a
                    // duplicate k-mer only when no other key landed in that
                    // bucket between the two occurrences. Duplicates with
                    // another key between them in the same bucket are caught
                    // after the per-bucket sort below.
                    if prev_canon == Some(canon) {
                        bail!("duplicate k-mer decoded from SPSS archive");
                    }
                    prev_canon = Some(canon);
                    let mixed = K::mix(&space, canon);
                    let b = mixed.bucket_of(k, BUCKET_BITS);
                    let bucket = &mut buckets[b];
                    if bucket.last() == Some(&mixed) {
                        bail!("duplicate k-mer decoded from SPSS archive");
                    }
                    if bucket.len() == bucket.capacity() {
                        bucket
                            .try_reserve(1)
                            .with_context(|| format!("SPSS bucket {b} allocation failed"))?;
                    }
                    bucket.push(mixed);
                }
            }
            base_off += slen;
        }
        packed_stream.finish(path, header.total_bases)?;
    }

    let computed = file_sha.finish();
    ensure!(
        computed.as_ref() == header.digest_sha256,
        "{}: GRMSPS1 SHA-256 integrity check failed: header has {}, computed {}",
        path.display(),
        hex_bytes(&header.digest_sha256),
        hex_bytes(computed.as_ref())
    );

    #[cfg(test)]
    run_after_spss_decode_hook(path);

    verify_spss_digest_slot_and_len(path, &file, file_len, &header.digest_sha256)?;
    drop(lengths);
    drop(file);

    // Sort all 1,024 buckets in parallel and verify strict uniqueness.
    buckets
        .par_iter_mut()
        .try_for_each(|bucket| -> Result<()> {
            bucket.sort_unstable();
            ensure!(
                bucket.windows(2).all(|w| w[0] < w[1]),
                "duplicate k-mer decoded from SPSS archive"
            );
            Ok(())
        })?;

    let mut decoded_len = 0u64;
    let mut fnv = Fnv::new();
    for bucket in &buckets {
        decoded_len = decoded_len
            .checked_add(bucket.len() as u64)
            .context("SPSS decoded k-mer count overflow")?;
        for &y in bucket {
            y.with_le_bytes(|b| fnv.bytes(&b[..want_width]));
        }
    }
    ensure!(
        decoded_len == header.n_kmers,
        "decoded {decoded_len} k-mers, expected {}",
        header.n_kmers
    );
    ensure!(
        fnv.0 == header.fnv64_digest,
        "{}: SPSS digest mismatch (expected {:016x}, got {})",
        path.display(),
        header.fnv64_digest,
        fnv.hex()
    );
    Ok((header, buckets))
}

/// Expands an already-open `spss-archive` (`GRMSPS1\0`) into 1,024 sorted,
/// strictly unique mixed-key buckets on that single handle, checking key width
/// before reading simplitig lengths or hashing/decoding the packed payload.
pub(crate) fn expand_spss_buckets_from_file<K: KmerKey>(
    path: &Path,
    file: File,
) -> Result<(SpssHeader, Vec<Vec<K>>)> {
    let stream = open_spss_stream_with_header_check(path, file, |hdr| {
        let want_width = if hdr.k <= MAX_K_U64 { 8 } else { 16 };
        ensure!(
            K::WIDTH_BYTES >= want_width,
            "{}: cannot decode SPSS k={} into {}-byte key",
            path.display(),
            hdr.k,
            K::WIDTH_BYTES
        );
        Ok(())
    })?;
    expand_spss_buckets_from_stream::<K>(path, stream)
}

/// Expands a verified `spss-archive` (`GRMSPS1\0`) into 1,024 sorted, strictly
/// unique mixed-key buckets in a single open and single streaming SHA-256 pass,
/// checking key width before payload decode, rejecting duplicates, and
/// re-checking the digest slot and file length post-decode.
pub fn expand_spss_buckets<K: KmerKey>(path: &Path) -> Result<(SpssHeader, Vec<Vec<K>>)> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    expand_spss_buckets_from_file::<K>(path, file)
}

/// Computes the ascending bottom-`s` MinHash sketch of mixed `u64` k-mers from
/// an already-open `spss-archive` (`GRMSPS1\0`) with `k <= 32`, invoking
/// `check_header` before reading simplitig lengths or hashing/decoding the
/// packed body, then running full single-pass SHA-256, post-decode digest-slot
/// and length verification, uniqueness, `n_kmers`, and `fnv64_digest` checks
/// even when `s == 0`.
pub(crate) fn sketch_spss_u64_from_file_checked<F>(
    path: &Path,
    file: File,
    s: usize,
    check_header: F,
) -> Result<(SpssHeader, Vec<u64>)>
where
    F: FnOnce(&SpssHeader) -> Result<()>,
{
    let stream = open_spss_stream_with_header_check(path, file, |hdr| {
        check_header(hdr)?;
        ensure!(
            hdr.k <= MAX_K_U64,
            "{}: cannot sketch SPSS k={} into u64 keys (max k is {MAX_K_U64})",
            path.display(),
            hdr.k
        );
        Ok(())
    })?;
    let (header, buckets) = expand_spss_buckets_from_stream::<u64>(path, stream)?;
    let cap = s.min(usize::try_from(header.n_kmers).unwrap_or(usize::MAX));
    let mut out = Vec::new();
    out.try_reserve_exact(cap)
        .context("SPSS sketch buffer allocation failed")?;
    for bucket in buckets {
        let rem = s.saturating_sub(out.len());
        if rem == 0 {
            break;
        }
        let take = rem.min(bucket.len());
        out.extend_from_slice(&bucket[..take]);
    }
    Ok((header, out))
}

/// Computes the ascending bottom-`s` MinHash sketch of mixed `u64` k-mers from
/// a verified `spss-archive` (`GRMSPS1\0`) with `k <= 32`.
///
/// Opens the file once, refuses `k > 32` before SHA-256 verification or
/// payload decode, then expands and verifies the full archive (single-pass
/// SHA-256, post-decode digest-slot/length check, global strict uniqueness,
/// `n_kmers`, and `header.fnv64_digest`) even when `s == 0`, returning the
/// first `s` keys in ascending bucket order.
pub fn sketch_spss_u64(path: &Path, s: usize) -> Result<(SpssHeader, Vec<u64>)> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    sketch_spss_u64_from_file_checked(path, file, s, |_| Ok(()))
}

fn ensure_expand_parent_dir(src: &Path, dst: &Path) -> Result<Vec<PathBuf>> {
    let created_dirs = if let Some(parent) = dst.parent()
        && !parent.as_os_str().is_empty()
    {
        create_missing_parents(parent)?
    } else {
        Vec::new()
    };
    if let Err(e) = refuse_archive_output_same_as_input(src, dst) {
        remove_created_dirs(&created_dirs);
        return Err(e);
    }
    Ok(created_dirs)
}

/// Expands a verified `spss-archive` (`GRMSPS1\0`) into sorted mixed keys in
/// parallel across the 1,024 output buckets, verifying SHA-256, strict
/// uniqueness, `n_kmers`, and `fnv64`.
pub fn expand_spss_keys<K: KmerKey>(path: &Path) -> Result<(SpssHeader, Vec<K>)> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let stream = open_spss_stream_from_file(path, file, None)?;
    let (header, buckets) = expand_spss_buckets_from_stream::<K>(path, stream)?;
    let n_kmers_usize =
        usize::try_from(header.n_kmers).context("SPSS n_kmers exceeds addressable memory")?;
    let mut all = Vec::new();
    all.try_reserve_exact(n_kmers_usize)
        .context("SPSS expanded key buffer allocation failed")?;
    for bucket in buckets {
        all.extend(bucket);
    }
    Ok((header, all))
}

fn write_buckets_to_gr<K: KmerKey>(
    dst: &Path,
    header: &SpssHeader,
    buckets: Vec<Vec<K>>,
) -> Result<()> {
    let mut bucket_counts = [0u32; BUCKETS];
    let mut bucket_payloads = vec![Vec::new(); BUCKETS];
    for (b, bucket) in buckets.into_iter().enumerate() {
        bucket_counts[b] = u32::try_from(bucket.len()).context("bucket count exceeds u32")?;
        encode_bucket_keys(header.k, b, &bucket, &mut bucket_payloads[b]);
    }
    write_gr_kset_from_buckets(
        dst,
        &header.name,
        header.k,
        header.modality,
        &bucket_counts,
        &bucket_payloads,
    )
}

fn write_buckets_to_ktab<K: KmerKey>(
    dst: &Path,
    header: &SpssHeader,
    buckets: Vec<Vec<K>>,
) -> Result<()> {
    let mut bucket_counts = [0u32; BUCKETS];
    let mut key_payloads = vec![Vec::new(); BUCKETS];
    let count_payloads = vec![Vec::new(); BUCKETS];
    for (b, bucket) in buckets.into_iter().enumerate() {
        bucket_counts[b] = u32::try_from(bucket.len()).context("bucket count exceeds u32")?;
        encode_bucket_keys(header.k, b, &bucket, &mut key_payloads[b]);
    }
    let meta = KtabWriteMeta {
        name: &header.name,
        k: header.k,
        modality: header.modality,
        min_count: 1,
        max_count_observed: if header.n_kmers == 0 { 0 } else { 1 },
        saturated_counts: 0,
        presence_only: true,
    };
    write_ktab_from_buckets(dst, &meta, &bucket_counts, &key_payloads, &count_payloads)
}

/// Expands a verified `spss-archive` (`GRMSPS1\0`) with `k <= 32` back into a
/// `.kset` v1 (`GRMKSET1`) file, checking the `.kset` extension, SHA-256
/// digest, and `fnv64` digest.
pub fn expand_to_kset_v1(src: &Path, dst: &Path) -> Result<ExpandSummary> {
    let t0 = Instant::now();
    refuse_archive_output_same_as_input(src, dst)?;
    check_output_extension(dst, TableFormat::KsetV1)?;
    let file = File::open(src).with_context(|| format!("open {}", src.display()))?;
    let stream = open_spss_stream_from_file(src, file, Some(MAX_K_U64))?;
    let (header, buckets) = expand_spss_buckets_from_stream::<u64>(src, stream)?;
    let n_kmers_usize =
        usize::try_from(header.n_kmers).context("SPSS n_kmers exceeds addressable memory")?;
    let mut values = Vec::new();
    values
        .try_reserve_exact(n_kmers_usize)
        .context("SPSS expanded key buffer allocation failed")?;
    for bucket in buckets {
        values.extend(bucket);
    }
    let created_dirs = ensure_expand_parent_dir(src, dst)?;
    let space = KmerSpace::new(header.k);
    if let Err(e) = kset::write_checked(dst, &header.name, &space, &values, |_, _| Ok(())) {
        remove_created_dirs(&created_dirs);
        return Err(e);
    }
    let output_bytes = fs::metadata(dst)?.len();
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    Ok(ExpandSummary {
        format: TableFormat::KsetV1.magic_label().to_string(),
        sample: header.name,
        k: header.k,
        modality: None,
        n_kmers: header.n_kmers,
        n_simplitigs: header.n_simplitigs,
        total_bases: header.total_bases,
        output_bytes,
        fnv64: format!("{:016x}", header.fnv64_digest),
        header_sha256: hex_bytes(&header.digest_sha256),
        elapsed_ms,
    })
}

/// Expands a verified `spss-archive` (`GRMSPS1\0`) for any `k = 5..=64` back
/// into a verified Golomb-Rice `.grk` (`GRMKGR1\0`) table, checking the `.grk`
/// extension, SHA-256 digest, and `fnv64` digest.
pub fn expand_to_gr(src: &Path, dst: &Path) -> Result<ExpandSummary> {
    let t0 = Instant::now();
    refuse_archive_output_same_as_input(src, dst)?;
    check_output_extension(dst, TableFormat::GrKset)?;
    let file = File::open(src).with_context(|| format!("open {}", src.display()))?;
    let stream = open_spss_stream_from_file(src, file, None)?;
    let header = if stream.header.k <= MAX_K_U64 {
        let (h, buckets) = expand_spss_buckets_from_stream::<u64>(src, stream)?;
        let created_dirs = ensure_expand_parent_dir(src, dst)?;
        if let Err(e) = write_buckets_to_gr(dst, &h, buckets) {
            remove_created_dirs(&created_dirs);
            return Err(e);
        }
        h
    } else {
        let (h, buckets) = expand_spss_buckets_from_stream::<u128>(src, stream)?;
        let created_dirs = ensure_expand_parent_dir(src, dst)?;
        if let Err(e) = write_buckets_to_gr(dst, &h, buckets) {
            remove_created_dirs(&created_dirs);
            return Err(e);
        }
        h
    };
    let output_bytes = fs::metadata(dst)?.len();
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    Ok(ExpandSummary {
        format: TableFormat::GrKset.magic_label().to_string(),
        sample: header.name,
        k: header.k,
        modality: Some(header.modality),
        n_kmers: header.n_kmers,
        n_simplitigs: header.n_simplitigs,
        total_bases: header.total_bases,
        output_bytes,
        fnv64: format!("{:016x}", header.fnv64_digest),
        header_sha256: hex_bytes(&header.digest_sha256),
        elapsed_ms,
    })
}

/// Expands a verified `spss-archive` (`GRMSPS1\0`) for any `k = 5..=64` into a
/// presence-only `.ktab` (`GRMKTB1\0`) file (every k-mer count set to `1`),
/// checking the `.ktab` extension, SHA-256 digest, and `fnv64` digest.
pub fn expand_to_ktab(src: &Path, dst: &Path) -> Result<ExpandSummary> {
    let t0 = Instant::now();
    refuse_archive_output_same_as_input(src, dst)?;
    check_output_extension(dst, TableFormat::Ktab)?;
    let file = File::open(src).with_context(|| format!("open {}", src.display()))?;
    let stream = open_spss_stream_from_file(src, file, None)?;
    let header = if stream.header.k <= MAX_K_U64 {
        let (h, buckets) = expand_spss_buckets_from_stream::<u64>(src, stream)?;
        let created_dirs = ensure_expand_parent_dir(src, dst)?;
        if let Err(e) = write_buckets_to_ktab(dst, &h, buckets) {
            remove_created_dirs(&created_dirs);
            return Err(e);
        }
        h
    } else {
        let (h, buckets) = expand_spss_buckets_from_stream::<u128>(src, stream)?;
        let created_dirs = ensure_expand_parent_dir(src, dst)?;
        if let Err(e) = write_buckets_to_ktab(dst, &h, buckets) {
            remove_created_dirs(&created_dirs);
            return Err(e);
        }
        h
    };
    let output_bytes = fs::metadata(dst)?.len();
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    Ok(ExpandSummary {
        format: TableFormat::Ktab.magic_label().to_string(),
        sample: header.name,
        k: header.k,
        modality: Some(header.modality),
        n_kmers: header.n_kmers,
        n_simplitigs: header.n_simplitigs,
        total_bases: header.total_bases,
        output_bytes,
        fnv64: format!("{:016x}", header.fnv64_digest),
        header_sha256: hex_bytes(&header.digest_sha256),
        elapsed_ms,
    })
}

/// Verifies an `spss-archive` (`GRMSPS1\0`) by checking its 32-byte SHA-256
/// digest in a single streaming pass, expanding every simplitig, checking
/// uniqueness, `n_kmers`, and `fnv64`, and re-checking the on-disk digest slot
/// and file length.
pub fn verify_spss(path: &Path) -> Result<SpssHeader> {
    Ok(verify_spss_with_digests(path, None)?.header)
}

fn verify_buckets_with_digests_from_stream<K: KmerKey>(
    path: &Path,
    stream: OpenSpssStream,
    sketch: Option<usize>,
) -> Result<SpssVerifyResult> {
    let (h, buckets) = expand_spss_buckets_from_stream::<K>(path, stream)?;
    let mut sha = Sha256Context::new(&SHA256);
    let mut sketch_out = match sketch {
        Some(s) => {
            let cap = s.min(usize::try_from(h.n_kmers).unwrap_or(usize::MAX));
            let mut v = Vec::new();
            v.try_reserve_exact(cap)
                .context("SPSS sketch buffer allocation failed")?;
            Some((s, v))
        }
        None => None,
    };
    for bucket in &buckets {
        for &v in bucket {
            v.with_le_bytes(|b| sha.update(b));
            if let Some((limit, ref mut out)) = sketch_out
                && out.len() < limit
            {
                out.push(v.to_hex());
            }
        }
    }
    Ok(SpssVerifyResult {
        header: h,
        keys_sha256: hex_bytes(sha.finish().as_ref()),
        sketch_hex: sketch_out.map(|(_, out)| out),
    })
}

/// Verifies an already-open `spss-archive` (`GRMSPS1\0`) in a single pass and
/// returns `keys_sha256` and an optional bottom-`s` MinHash sketch prefix.
pub(crate) fn verify_spss_from_file(
    path: &Path,
    file: File,
    sketch: Option<usize>,
) -> Result<SpssVerifyResult> {
    let stream = open_spss_stream_from_file(path, file, None)?;
    if stream.header.k <= MAX_K_U64 {
        verify_buckets_with_digests_from_stream::<u64>(path, stream, sketch)
    } else {
        verify_buckets_with_digests_from_stream::<u128>(path, stream, sketch)
    }
}

/// Verifies an `spss-archive` (`GRMSPS1\0`) and also returns `keys_sha256` and
/// an optional bottom-`s` MinHash sketch prefix.
pub fn verify_spss_with_digests(path: &Path, sketch: Option<usize>) -> Result<SpssVerifyResult> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    verify_spss_from_file(path, file, sketch)
}

/// Returns `Ok(true)` if `path` begins with `GRMSPS1\0`.
pub fn is_spss_file(path: &Path) -> Result<bool> {
    let mut f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut magic = [0u8; 8];
    let mut n = 0usize;
    while n < magic.len() {
        let got = f.read(&mut magic[n..])?;
        if got == 0 {
            break;
        }
        n += got;
    }
    Ok(n == 8 && &magic == MAGIC_SPSS1)
}

#[cfg(test)]
type SpssPathHookFn = Box<dyn FnMut(&Path)>;

#[cfg(test)]
type SpssDecodeHookFn = Box<dyn FnMut(&Path, usize)>;

#[cfg(test)]
std::thread_local! {
    static AFTER_SPSS_OPEN_HOOK: std::cell::RefCell<Option<SpssPathHookFn>> =
        std::cell::RefCell::new(None);
    static DURING_SPSS_DECODE_HOOK: std::cell::RefCell<Option<SpssDecodeHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_SPSS_DECODE_HOOK: std::cell::RefCell<Option<SpssPathHookFn>> =
        std::cell::RefCell::new(None);
    static AFTER_ARCHIVE_TABLE_DECODE_HOOK: std::cell::RefCell<Option<SpssPathHookFn>> =
        std::cell::RefCell::new(None);
}

#[cfg(test)]
fn run_after_spss_open_hook(path: &Path) {
    AFTER_SPSS_OPEN_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path);
        }
    });
}

#[cfg(test)]
pub(crate) struct SpssOpenHookGuard;

#[cfg(test)]
impl Drop for SpssOpenHookGuard {
    fn drop(&mut self) {
        AFTER_SPSS_OPEN_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
pub(crate) fn set_after_spss_open_hook<F: FnMut(&Path) + 'static>(hook: F) -> SpssOpenHookGuard {
    AFTER_SPSS_OPEN_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    SpssOpenHookGuard
}

#[cfg(test)]
fn run_during_spss_decode_hook(path: &Path, refill_idx: usize) {
    DURING_SPSS_DECODE_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path, refill_idx);
        }
    });
}

#[cfg(test)]
pub(crate) struct SpssDuringDecodeHookGuard;

#[cfg(test)]
impl Drop for SpssDuringDecodeHookGuard {
    fn drop(&mut self) {
        DURING_SPSS_DECODE_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
pub(crate) fn set_during_spss_decode_hook<F: FnMut(&Path, usize) + 'static>(
    hook: F,
) -> SpssDuringDecodeHookGuard {
    DURING_SPSS_DECODE_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    SpssDuringDecodeHookGuard
}

#[cfg(test)]
fn run_after_spss_decode_hook(path: &Path) {
    AFTER_SPSS_DECODE_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path);
        }
    });
}

#[cfg(test)]
pub(crate) struct SpssAfterDecodeHookGuard;

#[cfg(test)]
impl Drop for SpssAfterDecodeHookGuard {
    fn drop(&mut self) {
        AFTER_SPSS_DECODE_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
pub(crate) fn set_after_spss_decode_hook<F: FnMut(&Path) + 'static>(
    hook: F,
) -> SpssAfterDecodeHookGuard {
    AFTER_SPSS_DECODE_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    SpssAfterDecodeHookGuard
}

#[cfg(test)]
fn run_after_archive_table_decode_hook(path: &Path) {
    AFTER_ARCHIVE_TABLE_DECODE_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path);
        }
    });
}

#[cfg(test)]
struct ArchiveTableDecodeHookGuard;

#[cfg(test)]
impl Drop for ArchiveTableDecodeHookGuard {
    fn drop(&mut self) {
        AFTER_ARCHIVE_TABLE_DECODE_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_after_archive_table_decode_hook<F: FnMut(&Path) + 'static>(
    hook: F,
) -> ArchiveTableDecodeHookGuard {
    AFTER_ARCHIVE_TABLE_DECODE_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    ArchiveTableDecodeHookGuard
}

#[cfg(test)]
mod tests {
    // All test inputs in this module are made up (synthetic).
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn spss_archive_and_expand_match_kset_v1_bit_for_bit() {
        let dir = tempfile::tempdir().unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(909);
        let mut seq: Vec<u8> = (0..120_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        // Inject a repeated segment and N break to test branching simplitigs.
        let rep = seq[10_000..11_000].to_vec();
        seq.extend_from_slice(b"NNNN");
        seq.extend_from_slice(&rep);
        let fna = dir.path().join("genome.fna");
        fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

        let space = KmerSpace::new(31);
        let (values, _) = kset::count_file(&fna, &space, 1).unwrap();
        let v1_path = dir.path().join("orig.kset");
        kset::write(&v1_path, "sample", &space, &values).unwrap();
        let orig_digest = kset::digest(&values);
        let orig_bytes = fs::read(&v1_path).unwrap();

        let spss_path = dir.path().join("sample.spss");
        let arch = archive_from_table(&v1_path, &spss_path, "sample", None, false, true).unwrap();
        assert_eq!(arch.fnv64, orig_digest);
        assert!(!arch.counts_dropped);
        assert_eq!(arch.header_sha256.len(), 64);
        assert!(
            arch.bytes_per_kmer < 0.30,
            "expected < 0.30 B/k-mer on assembly, got {:.4}",
            arch.bytes_per_kmer
        );

        let rebuilt_path = dir.path().join("rebuilt.kset");
        let exp = expand_to_kset_v1(&spss_path, &rebuilt_path).unwrap();
        assert_eq!(exp.fnv64, orig_digest);
        assert_eq!(exp.header_sha256, arch.header_sha256);
        let rebuilt_bytes = fs::read(&rebuilt_path).unwrap();
        assert_eq!(rebuilt_bytes, orig_bytes);
    }

    #[test]
    fn spss_empty_set_round_trips_for_u64_and_u128() {
        let dir = tempfile::tempdir().unwrap();
        for (k, modality) in [
            (31usize, InputModality::Assembly),
            (61, InputModality::Reads),
        ] {
            let spss = dir.path().join(format!("empty_{k}.spss"));
            let arch = if k <= MAX_K_U64 {
                write_spss_from_mixed::<u64>(&spss, "sample", k, modality, &[]).unwrap()
            } else {
                write_spss_from_mixed::<u128>(&spss, "sample", k, modality, &[]).unwrap()
            };
            assert_eq!(arch.n_kmers, 0);
            assert_eq!(arch.n_simplitigs, 0);
            assert_eq!(arch.total_bases, 0);
            let hdr = verify_spss(&spss).unwrap();
            assert_eq!(hdr.n_kmers, 0);
            assert_eq!(hdr.modality, modality);

            let gr = dir.path().join(format!("empty_{k}.grk"));
            let exp_gr = expand_to_gr(&spss, &gr).unwrap();
            assert_eq!(exp_gr.n_kmers, 0);
            let tab = dir.path().join(format!("empty_{k}.ktab"));
            let exp_tab = expand_to_ktab(&spss, &tab).unwrap();
            assert_eq!(exp_tab.n_kmers, 0);
            if k <= MAX_K_U64 {
                let v1 = dir.path().join(format!("empty_{k}.kset"));
                let exp_v1 = expand_to_kset_v1(&spss, &v1).unwrap();
                assert_eq!(exp_v1.n_kmers, 0);
                let (_, sk) = sketch_spss_u64(&spss, 1000).unwrap();
                assert!(sk.is_empty());
            }
        }
    }

    #[test]
    fn sketch_spss_u64_matches_kset_v1_and_refuses_k33() {
        let dir = tempfile::tempdir().unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(4242);
        let seq: Vec<u8> = (0..12_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        let fna = dir.path().join("genome.fna");
        fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

        for k in [5usize, 31, 32] {
            let space = KmerSpace::new(k);
            let (values, _) = kset::count_file(&fna, &space, 1).unwrap();
            let v1_path = dir.path().join(format!("g_{k}.kset"));
            kset::write(&v1_path, "g1", &space, &values).unwrap();
            let spss_path = dir.path().join(format!("g_{k}.spss"));
            archive_from_table(
                &v1_path,
                &spss_path,
                "g1",
                Some(InputModality::Assembly),
                false,
                true,
            )
            .unwrap();

            let v1_sketch = kset::KsetReader::open(&v1_path)
                .unwrap()
                .sketch(500)
                .unwrap();
            let (hdr, spss_sketch) = sketch_spss_u64(&spss_path, 500).unwrap();
            assert_eq!(hdr.k, k);
            assert_eq!(hdr.name, "g1");
            assert_eq!(spss_sketch, v1_sketch);
            assert!(sketch_spss_u64(&spss_path, 0).unwrap().1.is_empty());

            let (bhdr, buckets) = expand_spss_buckets::<u64>(&spss_path).unwrap();
            assert_eq!(bhdr.k, k);
            let flat: Vec<u64> = buckets.into_iter().flatten().collect();
            assert_eq!(flat, values);
        }

        let spss_k33 = dir.path().join("g_33.spss");
        archive_from_fasta(&fna, &spss_k33, 33, "g1", InputModality::Assembly).unwrap();
        // Flip a payload byte to ensure k = 33 is refused before SHA-256 verification.
        let mut bad_k33 = fs::read(&spss_k33).unwrap();
        *bad_k33.last_mut().unwrap() ^= 0xff;
        fs::write(&spss_k33, &bad_k33).unwrap();
        let err = sketch_spss_u64(&spss_k33, 100).unwrap_err();
        let msg = format!("{err:#}");
        assert!(msg.contains("k=33") && !msg.contains("SHA-256"), "{msg}");
        let err = expand_spss_buckets::<u64>(&spss_k33).unwrap_err();
        let msg = format!("{err:#}");
        assert!(msg.contains("k=33") && !msg.contains("SHA-256"), "{msg}");
    }

    #[test]
    fn sketch_spss_u64_rejects_bad_fnv64_and_non_consecutive_duplicates() {
        let dir = tempfile::tempdir().unwrap();
        let k = 15usize;
        let space = KmerSpace64::new(k);
        let mut rng = ChaCha8Rng::seed_from_u64(777);
        let seq: Vec<u8> = (0..600).map(|_| b"ACGT"[rng.random_range(0..4)]).collect();
        let mut raw = Vec::new();
        space.for_each_canonical(&seq, |x| raw.push(x));
        raw.sort_unstable();
        raw.dedup();
        assert!(raw.len() >= 20);
        let mut mixed: Vec<u64> = raw.iter().map(|&x| space.mix(x)).collect();
        mixed.sort_unstable();

        // (a) Valid-SHA-256 .spss with mutated header fnv64_digest must be rejected
        // for both s > 0 and s == 0.
        let valid_path = dir.path().join("valid.spss");
        write_spss_from_mixed::<u64>(&valid_path, "g1", k, InputModality::Assembly, &mixed)
            .unwrap();
        let mut mutated = fs::read(&valid_path).unwrap();
        mutated[40] ^= 0x01; // flip 1 bit in header.fnv64_digest [40..48]
        let mut sha = Sha256Context::new(&SHA256);
        sha.update(&mutated[..SPSS_DIGEST_START]);
        sha.update(&mutated[SPSS_DIGEST_END..]);
        mutated[SPSS_DIGEST_START..SPSS_DIGEST_END].copy_from_slice(sha.finish().as_ref());
        let bad_fnv_path = dir.path().join("bad_fnv.spss");
        fs::write(&bad_fnv_path, &mutated).unwrap();
        for s in [0usize, 10] {
            let err = sketch_spss_u64(&bad_fnv_path, s).unwrap_err();
            assert!(
                format!("{err:#}").contains("SPSS digest mismatch"),
                "s={s}: {err:#}"
            );
        }

        // Helper writing a valid-SHA-256 .spss from explicit k-base simplitigs.
        let write_simplitig_kmers = |path: &Path, kmers_raw: &[u64]| {
            let mut packed = PackedBases::with_capacity_bases(kmers_raw.len() * k);
            let mut lengths = Vec::with_capacity(kmers_raw.len());
            let mut sorted_mixed: Vec<u64> = kmers_raw.iter().map(|&x| space.mix(x)).collect();
            sorted_mixed.sort_unstable();
            let mut fnv = Fnv::new();
            for &y in &sorted_mixed {
                fnv.u64(y);
            }
            for &x in kmers_raw {
                for i in (0..k).rev() {
                    packed.push(((x >> (2 * i)) & 3) as u8);
                }
                lengths.push(k);
            }
            write_spss_file(
                path,
                &SpssPayload {
                    src: None,
                    name: "g1",
                    k,
                    modality: InputModality::Assembly,
                    n_kmers: kmers_raw.len() as u64,
                    fnv64_digest: fnv.0,
                    lengths: &lengths,
                    packed_bases: &packed.bytes,
                    total_bases: packed.len as u64,
                },
            )
            .unwrap();
        };

        // (b) Duplicate k-mer across simplitigs when s == 0.
        let dup_s0 = dir.path().join("dup_s0.spss");
        write_simplitig_kmers(&dup_s0, &[raw[0], raw[0]]);
        let err = sketch_spss_u64(&dup_s0, 0).unwrap_err();
        assert!(format!("{err:#}").contains("duplicate k-mer"), "{err:#}");

        // (c) Non-consecutive duplicate strictly outside bottom-s (s = 3).
        let largest_raw = space.unmix(*mixed.last().unwrap());
        let mut with_dup: Vec<u64> = mixed[..10].iter().map(|&y| space.unmix(y)).collect();
        // Place the largest mixed k-mer twice, separated by another distinct k-mer,
        // both well above the bottom-3 threshold.
        with_dup.push(largest_raw);
        with_dup.push(space.unmix(mixed[10]));
        with_dup.push(largest_raw);
        let dup_outside = dir.path().join("dup_outside.spss");
        write_simplitig_kmers(&dup_outside, &with_dup);
        let err = sketch_spss_u64(&dup_outside, 3).unwrap_err();
        assert!(format!("{err:#}").contains("duplicate k-mer"), "{err:#}");
    }

    fn xor_byte_in_place(path: &Path, offset: u64, mask: u8) {
        let f = fs::OpenOptions::new()
            .read(true)
            .write(true)
            .open(path)
            .unwrap();
        let mut b = [0u8; 1];
        f.read_exact_at(&mut b, offset).unwrap();
        b[0] ^= mask;
        f.write_all_at(&b, offset).unwrap();
        f.sync_data().unwrap();
    }

    fn append_zero_byte(path: &Path) {
        let mut f = fs::OpenOptions::new().append(true).open(path).unwrap();
        f.write_all(&[0x00]).unwrap();
        f.sync_data().unwrap();
    }

    fn shrink_by_one_byte(path: &Path, orig_len: u64) {
        let f = fs::OpenOptions::new().write(true).open(path).unwrap();
        f.set_len(orig_len - 1).unwrap();
        f.sync_data().unwrap();
    }

    fn packed_offset_of(raw: &[u8]) -> u64 {
        let name_len = u32::from_le_bytes(raw[12..16].try_into().unwrap()) as usize;
        let len_off = SPSS_HEADER_LEN + name_len;
        let lengths_byte_len = u64::from_le_bytes(raw[len_off..len_off + 8].try_into().unwrap());
        (len_off as u64) + 8 + lengths_byte_len
    }

    #[test]
    fn spss_toctou_slot_body_and_len_mutations_rejected_by_expand_and_verify() {
        use std::sync::{
            Arc,
            atomic::{AtomicBool, Ordering},
        };

        let dir = tempfile::tempdir().unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(220_001);

        // Multi-chunk k=31 .spss (>64 KiB packed body -> at least 2 chunk refills).
        let seq31: Vec<u8> = (0..280_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        let fna31 = dir.path().join("chunked31.fna");
        fs::write(&fna31, [b">c1\n".as_slice(), &seq31, b"\n"].concat()).unwrap();
        let spss31 = dir.path().join("chunked31.spss");
        archive_from_fasta(&fna31, &spss31, 31, "sample", InputModality::Assembly).unwrap();
        let raw31 = fs::read(&spss31).unwrap();
        let packed_off31 = packed_offset_of(&raw31);
        assert!(
            (raw31.len() as u64) - packed_off31 > 65_536 + 1024,
            "expected multi-chunk packed body > 66 KiB"
        );

        // u128 k=61 .spss.
        let seq61: Vec<u8> = (0..4_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        let fna61 = dir.path().join("wide61.fna");
        fs::write(&fna61, [b">c1\n".as_slice(), &seq61, b"\n"].concat()).unwrap();
        let spss61 = dir.path().join("wide61.spss");
        archive_from_fasta(&fna61, &spss61, 61, "sample", InputModality::Reads).unwrap();
        let raw61 = fs::read(&spss61).unwrap();
        let packed_off61 = packed_offset_of(&raw61);

        // Empty k=31 .spss.
        let empty31 = dir.path().join("empty31.spss");
        write_spss_from_mixed::<u64>(&empty31, "sample", 31, InputModality::Assembly, &[]).unwrap();
        let raw_empty = fs::read(&empty31).unwrap();

        // Sanity: intact files pass with sketch(0) returning empty vec.
        let r0 = verify_spss_with_digests(&spss31, Some(0)).unwrap();
        assert_eq!(r0.sketch_hex, Some(Vec::new()));
        assert_eq!(r0.header.archive_bytes, raw31.len() as u64);
        assert!(verify_spss_with_digests(&spss61, Some(4)).is_ok());
        assert!(verify_spss_with_digests(&empty31, Some(0)).is_ok());

        // 1) Mutating every byte of digest slot [48..80] after open or after decode
        //    must fail expand and verify on non-empty and empty archives.
        for (label, raw) in [("nonempty31", &raw31), ("empty31", &raw_empty)] {
            for slot_off in (SPSS_DIGEST_START as u64)..(SPSS_DIGEST_END as u64) {
                let p = dir.path().join(format!("{label}_slot_{slot_off}.spss"));
                fs::write(&p, raw).unwrap();
                let ran = Arc::new(AtomicBool::new(false));
                let ran_h = Arc::clone(&ran);
                let err = {
                    let _g = set_after_spss_decode_hook(move |path| {
                        if !ran_h.swap(true, Ordering::SeqCst) {
                            xor_byte_in_place(path, slot_off, 0x01);
                        }
                    });
                    verify_spss(&p).unwrap_err()
                };
                assert!(ran.load(Ordering::SeqCst));
                assert!(
                    err.to_string().contains("digest slot"),
                    "{label} slot {slot_off}: unexpected err {err}"
                );
            }
        }

        // Also check post-open digest slot mutation across expand_to_{gr,ktab,kset_v1}
        // and u128 expand_to_gr.
        for slot_off in [48u64, 79u64] {
            for target in ["grk", "ktab", "kset"] {
                let p = dir
                    .path()
                    .join(format!("slot_exp_{target}_{slot_off}.spss"));
                fs::write(&p, &raw31).unwrap();
                let out = dir
                    .path()
                    .join(format!("slot_exp_{target}_{slot_off}.{target}"));
                let ran = Arc::new(AtomicBool::new(false));
                let ran_h = Arc::clone(&ran);
                let err = {
                    let _g = set_after_spss_open_hook(move |path| {
                        if !ran_h.swap(true, Ordering::SeqCst) {
                            xor_byte_in_place(path, slot_off, 0x01);
                        }
                    });
                    match target {
                        "grk" => expand_to_gr(&p, &out).unwrap_err(),
                        "ktab" => expand_to_ktab(&p, &out).unwrap_err(),
                        _ => expand_to_kset_v1(&p, &out).unwrap_err(),
                    }
                };
                assert!(ran.load(Ordering::SeqCst));
                assert!(
                    err.to_string().contains("digest slot"),
                    "expand {target} slot {slot_off}: unexpected err {err}"
                );
                assert!(!out.exists());
            }

            let p61 = dir.path().join(format!("slot_exp61_{slot_off}.spss"));
            fs::write(&p61, &raw61).unwrap();
            let out61 = dir.path().join(format!("slot_exp61_{slot_off}.grk"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_after_spss_decode_hook(move |path| {
                    if !ran_h.swap(true, Ordering::SeqCst) {
                        xor_byte_in_place(path, slot_off, 0x01);
                    }
                });
                expand_to_gr(&p61, &out61).unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(err.to_string().contains("digest slot"));
            assert!(!out61.exists());
        }

        // 2) Overwriting packed base bytes in chunk 1 mid-decode (after chunk 0 was
        //    already read and hashed) MUST be caught by single-pass streaming SHA-256.
        let chunk1_target = packed_off31 + 65_536 + 100;
        for kind in ["keys", "grk", "ktab", "kset", "verify", "sketch"] {
            let p = dir.path().join(format!("mid_body_{kind}.spss"));
            fs::write(&p, &raw31).unwrap();
            let out = dir.path().join(format!("mid_body_{kind}.{kind}"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_during_spss_decode_hook(move |path, refill_idx| {
                    if refill_idx == 1 && !ran_h.swap(true, Ordering::SeqCst) {
                        xor_byte_in_place(path, chunk1_target, 0x01);
                    }
                });
                match kind {
                    "keys" => expand_spss_keys::<u64>(&p).unwrap_err(),
                    "grk" => expand_to_gr(&p, &out).unwrap_err(),
                    "ktab" => expand_to_ktab(&p, &out).unwrap_err(),
                    "kset" => expand_to_kset_v1(&p, &out).unwrap_err(),
                    "verify" => verify_spss(&p).unwrap_err(),
                    _ => verify_spss_with_digests(&p, Some(4)).unwrap_err(),
                }
            };
            assert!(
                ran.load(Ordering::SeqCst),
                "mid-decode chunk 1 hook must fire on {kind}"
            );
            assert!(
                err.to_string().contains("SHA-256"),
                "mid-decode chunk 1 mutation on {kind}: unexpected err {err}"
            );
            assert!(!out.exists());
        }

        // Also test post-open packed-body overwrite on u128 k=61.
        {
            let p = dir.path().join("post_open_body_61.spss");
            fs::write(&p, &raw61).unwrap();
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_after_spss_open_hook(move |path| {
                    if !ran_h.swap(true, Ordering::SeqCst) {
                        xor_byte_in_place(path, packed_off61 + 10, 0x01);
                    }
                });
                verify_spss(&p).unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(err.to_string().contains("SHA-256"), "u128 body err: {err}");
        }

        // 3) Appending a trailing byte (growth) and truncating by 1 byte after open /
        //    during decode / after decode MUST fail with "file length changed".
        for (label, raw) in [
            ("nonempty31", &raw31),
            ("wide61", &raw61),
            ("empty31", &raw_empty),
        ] {
            let orig_len = raw.len() as u64;

            // Growth after open
            let p_grow = dir.path().join(format!("{label}_grow_open.spss"));
            fs::write(&p_grow, raw).unwrap();
            let out_gr = dir.path().join(format!("{label}_grow_open.grk"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_after_spss_open_hook(move |path| {
                    if !ran_h.swap(true, Ordering::SeqCst) {
                        append_zero_byte(path);
                    }
                });
                expand_to_gr(&p_grow, &out_gr).unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(
                err.to_string().contains("file length changed"),
                "{label} grow after open: unexpected err {err}"
            );
            assert!(!out_gr.exists());

            // Growth after decode
            let p_grow_d = dir.path().join(format!("{label}_grow_dec.spss"));
            fs::write(&p_grow_d, raw).unwrap();
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_after_spss_decode_hook(move |path| {
                    if !ran_h.swap(true, Ordering::SeqCst) {
                        append_zero_byte(path);
                    }
                });
                verify_spss_with_digests(&p_grow_d, Some(0)).unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(
                err.to_string().contains("file length changed"),
                "{label} grow after decode: unexpected err {err}"
            );

            // Shrink after decode
            let p_cut = dir.path().join(format!("{label}_cut_dec.spss"));
            fs::write(&p_cut, raw).unwrap();
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_after_spss_decode_hook(move |path| {
                    if !ran_h.swap(true, Ordering::SeqCst) {
                        shrink_by_one_byte(path, orig_len);
                    }
                });
                verify_spss(&p_cut).unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(
                err.to_string().contains("file length changed"),
                "{label} shrink after decode: unexpected err {err}"
            );
        }
    }

    #[test]
    fn archive_from_table_rejects_post_decode_slot_and_len_mutations() {
        use crate::kcount::format::{write_gr_kset, write_ktab};
        use std::sync::{
            Arc,
            atomic::{AtomicBool, Ordering},
        };

        let dir = tempfile::tempdir().unwrap();
        let space31 = KmerSpace64::new(31);
        let mut rng = ChaCha8Rng::seed_from_u64(220_004);
        let seq31: Vec<u8> = (0..200).map(|_| b"ACGT"[rng.random_range(0..4)]).collect();
        let mut keys31: Vec<u64> = Vec::new();
        space31.for_each_canonical(&seq31, |x| keys31.push(space31.mix(x)));
        keys31.sort_unstable();
        keys31.dedup();
        keys31.truncate(16);
        let counted31: Vec<(u64, u32)> = keys31
            .iter()
            .enumerate()
            .map(|(i, &v)| (v, (i % 5 + 2) as u32))
            .collect();

        let space61 = KmerSpace128::new(61);
        let seq61: Vec<u8> = (0..200).map(|_| b"ACGT"[rng.random_range(0..4)]).collect();
        let mut keys61: Vec<u128> = Vec::new();
        space61.for_each_canonical(&seq61, |x| keys61.push(space61.mix(x)));
        keys61.sort_unstable();
        keys61.dedup();
        keys61.truncate(16);
        let presence61: Vec<(u128, u32)> = keys61.iter().map(|&v| (v, 1)).collect();

        let grk31 = dir.path().join("base31.grk");
        write_gr_kset(&grk31, "sample", 31, InputModality::Assembly, &keys31).unwrap();
        let grk61 = dir.path().join("base61.grk");
        write_gr_kset(&grk61, "sample", 61, InputModality::Assembly, &keys61).unwrap();
        let ktab31 = dir.path().join("base31.ktab");
        write_ktab(
            &ktab31,
            "sample",
            31,
            InputModality::Reads,
            1,
            0,
            &counted31,
        )
        .unwrap();
        let ktab61 = dir.path().join("base61.ktab");
        write_ktab(
            &ktab61,
            "sample",
            61,
            InputModality::Assembly,
            1,
            0,
            &presence61,
        )
        .unwrap();

        let cases = [
            ("grk31", grk31, 31usize, 40u64, "grk", false),
            ("grk61", grk61, 61usize, 40u64, "grk", false),
            ("ktab31", ktab31, 31usize, 48u64, "ktab", true),
            ("ktab61", ktab61, 61usize, 48u64, "ktab", false),
        ];

        for (label, base, k, slot_start, ext, drop_counts) in cases {
            let raw = fs::read(&base).unwrap();
            let orig_len = raw.len() as u64;

            // Sanity: intact archive_auto with k_override succeeds cleanly.
            let ok_out = dir.path().join(format!("{label}_ok.spss"));
            let sum =
                archive_auto(&base, &ok_out, Some(k), "sample", None, drop_counts, false).unwrap();
            assert_eq!(sum.k, k);
            assert_eq!(sum.n_kmers, 16);

            // 1) Digest slot mutation (first and last slot bytes) rejected by both
            //    archive_from_table and archive_auto, writing no .spss output.
            for slot_off in [slot_start, slot_start + 31] {
                for use_auto in [false, true] {
                    let p = dir
                        .path()
                        .join(format!("{label}_slot_{slot_off}_{use_auto}.{ext}"));
                    fs::write(&p, &raw).unwrap();
                    let dst = dir
                        .path()
                        .join(format!("{label}_slot_{slot_off}_{use_auto}.spss"));
                    let ran = Arc::new(AtomicBool::new(false));
                    let ran_h = Arc::clone(&ran);
                    let err = {
                        let _g = set_after_archive_table_decode_hook(move |path| {
                            if !ran_h.swap(true, Ordering::SeqCst) {
                                xor_byte_in_place(path, slot_off, 0x01);
                            }
                        });
                        if use_auto {
                            archive_auto(&p, &dst, Some(k), "sample", None, drop_counts, false)
                                .unwrap_err()
                        } else {
                            archive_from_table(&p, &dst, "sample", None, drop_counts, false)
                                .unwrap_err()
                        }
                    };
                    assert!(ran.load(Ordering::SeqCst));
                    assert!(
                        err.to_string().contains("digest slot"),
                        "{label} slot {slot_off} auto={use_auto}: unexpected err {err}"
                    );
                    assert!(!dst.exists());
                }
            }

            // 2) Trailing byte append (growth) rejected, writing no .spss output.
            for use_auto in [false, true] {
                let p = dir.path().join(format!("{label}_grow_{use_auto}.{ext}"));
                fs::write(&p, &raw).unwrap();
                let dst = dir.path().join(format!("{label}_grow_{use_auto}.spss"));
                let ran = Arc::new(AtomicBool::new(false));
                let ran_h = Arc::clone(&ran);
                let err = {
                    let _g = set_after_archive_table_decode_hook(move |path| {
                        if !ran_h.swap(true, Ordering::SeqCst) {
                            append_zero_byte(path);
                        }
                    });
                    if use_auto {
                        archive_auto(&p, &dst, Some(k), "sample", None, drop_counts, false)
                            .unwrap_err()
                    } else {
                        archive_from_table(&p, &dst, "sample", None, drop_counts, false)
                            .unwrap_err()
                    }
                };
                assert!(ran.load(Ordering::SeqCst));
                assert!(
                    err.to_string().contains("file length changed"),
                    "{label} grow auto={use_auto}: unexpected err {err}"
                );
                assert!(!dst.exists());
            }

            // 3) Truncation by 1 byte rejected, writing no .spss output.
            {
                let p = dir.path().join(format!("{label}_cut.{ext}"));
                fs::write(&p, &raw).unwrap();
                let dst = dir.path().join(format!("{label}_cut.spss"));
                let ran = Arc::new(AtomicBool::new(false));
                let ran_h = Arc::clone(&ran);
                let err = {
                    let _g = set_after_archive_table_decode_hook(move |path| {
                        if !ran_h.swap(true, Ordering::SeqCst) {
                            shrink_by_one_byte(path, orig_len);
                        }
                    });
                    archive_from_table(&p, &dst, "sample", None, drop_counts, false).unwrap_err()
                };
                assert!(ran.load(Ordering::SeqCst));
                assert!(
                    err.to_string().contains("file length changed"),
                    "{label} cut: unexpected err {err}"
                );
                assert!(!dst.exists());
            }
        }
    }

    #[test]
    fn expand_does_not_create_parent_dir_on_invalid_spss() {
        let dir = tempfile::tempdir().unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(220_002);
        let seq: Vec<u8> = (0..500).map(|_| b"ACGT"[rng.random_range(0..4)]).collect();
        let fna = dir.path().join("valid.fna");
        fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

        let valid_spss = dir.path().join("valid.spss");
        archive_from_fasta(&fna, &valid_spss, 31, "sample", InputModality::Assembly).unwrap();

        // Corrupt the final packed-base byte so the header parses cleanly, but
        // full verification during expand fails.
        let mut bad_bytes = fs::read(&valid_spss).unwrap();
        let last = bad_bytes.len() - 1;
        bad_bytes[last] ^= 0x01;
        let bad_spss = dir.path().join("corrupt.spss");
        fs::write(&bad_spss, &bad_bytes).unwrap();
        assert!(read_spss_header(&bad_spss).is_ok());

        let gr_parent = dir.path().join("missing_gr_dir/nested");
        let gr_out = gr_parent.join("out.grk");
        assert!(expand_to_gr(&bad_spss, &gr_out).is_err());
        assert!(
            !dir.path().join("missing_gr_dir").exists(),
            "expand_to_gr must not create parent dir on invalid .spss"
        );

        let ktab_parent = dir.path().join("missing_ktab_dir/nested");
        let ktab_out = ktab_parent.join("out.ktab");
        assert!(expand_to_ktab(&bad_spss, &ktab_out).is_err());
        assert!(
            !dir.path().join("missing_ktab_dir").exists(),
            "expand_to_ktab must not create parent dir on invalid .spss"
        );

        let v1_parent = dir.path().join("missing_v1_dir/nested");
        let v1_out = v1_parent.join("out.kset");
        assert!(expand_to_kset_v1(&bad_spss, &v1_out).is_err());
        assert!(
            !dir.path().join("missing_v1_dir").exists(),
            "expand_to_kset_v1 must not create parent dir on invalid .spss"
        );
    }

    #[test]
    fn spss_right_extension_order_pins_k5_sha256() {
        use ring::digest::digest;

        let dir = tempfile::tempdir().unwrap();
        let space = KmerSpace64::new(5);
        // Right-branching made-up k = 5 set: from seed AAAAA, C/G/T are all
        // available; from AAAAC, A/C/G/T are all available, so any change in
        // deterministic A/C/G/T right-extension order changes the archive bytes.
        let kmers = [
            "AAAAA", "AAAAC", "AAAAG", "AAAAT", "AAACA", "AAACC", "AAACG", "AAACT",
        ];
        let mut mixed: Vec<u64> = kmers
            .iter()
            .map(|s| space.mix(space.canonical(s).unwrap()))
            .collect();
        mixed.sort_unstable();

        let dst = dir.path().join("pin_k5.spss");
        let summary =
            write_spss_from_mixed(&dst, "pin_k5", 5, InputModality::Assembly, &mixed).unwrap();
        assert_eq!(summary.n_kmers, 8);
        assert_eq!(summary.n_simplitigs, 6);
        assert_eq!(summary.total_bases, 32);
        assert_eq!(summary.archive_bytes, 108);
        assert_eq!(summary.fnv64, "2bd646f36c2c25d4");
        assert_eq!(
            summary.header_sha256,
            "491763cac102c142ea02a1686a7ec18a6d2435d90a791f5c7b3a7ed5b236fdb1"
        );
        let raw = fs::read(&dst).unwrap();
        let file_sha = hex_bytes(digest(&SHA256, &raw).as_ref());
        assert_eq!(
            file_sha,
            "06022a1031469860aca9cba33547d90e9c4220882c6cd9375b21788d511583c8"
        );
    }

    #[test]
    fn write_spss_from_mixed_rejects_non_canonical_and_out_of_range_keys() {
        let dir = tempfile::tempdir().unwrap();

        // u64 path: k = 5 and k = 31.
        for k in [5usize, 31usize] {
            let space = KmerSpace64::new(k);
            let mask = space.mask();
            let valid_canon = 0u64; // A...A is canonical (0 < 4^k - 1).
            let valid_mixed = space.mix(valid_canon);
            let non_canon_raw = mask; // T...T is non-canonical (rc is A...A = 0).
            assert!(non_canon_raw > space.reverse_complement(non_canon_raw));
            let non_canon_mixed = space.mix(non_canon_raw);
            let oob_mixed = valid_mixed | (1u64 << (2 * k));

            let ok_dst = dir.path().join(format!("ok_u64_k{k}.spss"));
            write_spss_from_mixed::<u64>(
                &ok_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[valid_mixed],
            )
            .unwrap();

            let nc_dst = dir.path().join(format!("nc_u64_k{k}.spss"));
            let err = write_spss_from_mixed::<u64>(
                &nc_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[non_canon_mixed],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("non-canonical"),
                "u64 k={k} non-canonical unexpected err: {err:#}"
            );
            assert!(!nc_dst.exists());

            let oob_dst = dir.path().join(format!("oob_u64_k{k}.spss"));
            let err = write_spss_from_mixed::<u64>(
                &oob_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[oob_mixed],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("4^k"),
                "u64 k={k} single oob unexpected err: {err:#}"
            );
            assert!(!oob_dst.exists());
            let err = write_spss_from_mixed::<u64>(
                &oob_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[valid_mixed, oob_mixed],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("4^k"),
                "u64 k={k} pair oob unexpected err: {err:#}"
            );
            assert!(!oob_dst.exists());
        }

        // u128 path: k = 33 and k = 61.
        for k in [33usize, 61usize] {
            let space = KmerSpace128::new(k);
            let mask = space.mask();
            let valid_canon = 0u128;
            let valid_mixed = space.mix(valid_canon);
            let non_canon_raw = mask;
            assert!(non_canon_raw > space.reverse_complement(non_canon_raw));
            let non_canon_mixed = space.mix(non_canon_raw);
            let oob_mixed = valid_mixed | (1u128 << (2 * k));

            let ok_dst = dir.path().join(format!("ok_u128_k{k}.spss"));
            write_spss_from_mixed::<u128>(
                &ok_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[valid_mixed],
            )
            .unwrap();

            let nc_dst = dir.path().join(format!("nc_u128_k{k}.spss"));
            let err = write_spss_from_mixed::<u128>(
                &nc_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[non_canon_mixed],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("non-canonical"),
                "u128 k={k} non-canonical unexpected err: {err:#}"
            );
            assert!(!nc_dst.exists());

            let oob_dst = dir.path().join(format!("oob_u128_k{k}.spss"));
            let err = write_spss_from_mixed::<u128>(
                &oob_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[oob_mixed],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("4^k"),
                "u128 k={k} single oob unexpected err: {err:#}"
            );
            assert!(!oob_dst.exists());
            let err = write_spss_from_mixed::<u128>(
                &oob_dst,
                "sample",
                k,
                InputModality::Assembly,
                &[valid_mixed, oob_mixed],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("4^k"),
                "u128 k={k} pair oob unexpected err: {err:#}"
            );
            assert!(!oob_dst.exists());
        }
    }

    #[test]
    fn validate_v1_bucket_keys_rejects_unsorted_wrong_bucket_oob_and_non_canonical() {
        let k = 31usize;
        let space = KmerSpace64::new(k);
        let dummy = Path::new("synthetic.kset");

        // Find two distinct canonical keys in the same bucket.
        let mut by_bucket: Vec<Vec<u64>> = vec![Vec::new(); BUCKETS];
        let mut chosen_bucket = None;
        for raw in 0u64..10_000 {
            if raw <= space.reverse_complement(raw) {
                let m = space.mix(raw);
                let b = m.bucket_of(k, BUCKET_BITS);
                by_bucket[b].push(m);
                if by_bucket[b].len() == 2 {
                    chosen_bucket = Some(b);
                    break;
                }
            }
        }
        let b = chosen_bucket.expect("expected two canonical k=31 keys in one bucket");
        let mut pair = by_bucket[b].clone();
        pair.sort_unstable();
        let (k1, k2) = (pair[0], pair[1]);
        assert!(k1 < k2);

        // 1) Valid sorted canonical pair passes.
        validate_v1_bucket_keys(dummy, k, b, &space, &[k1, k2]).unwrap();

        // 2) Duplicate or descending order rejected.
        let err_dup = validate_v1_bucket_keys(dummy, k, b, &space, &[k1, k1]).unwrap_err();
        assert!(format!("{err_dup:#}").contains("strictly ascending"));
        let err_desc = validate_v1_bucket_keys(dummy, k, b, &space, &[k2, k1]).unwrap_err();
        assert!(format!("{err_desc:#}").contains("strictly ascending"));

        // 3) Wrong bucket rejected.
        let err_b = validate_v1_bucket_keys(dummy, k, b ^ 1, &space, &[k1]).unwrap_err();
        assert!(format!("{err_b:#}").contains("belongs to bucket"));

        // 4) Out-of-range key >= 4^k rejected.
        let oob = k1 | (1u64 << (2 * k));
        let err_oob = validate_v1_bucket_keys(dummy, k, b, &space, &[oob]).unwrap_err();
        assert!(format!("{err_oob:#}").contains("4^k"));

        // 5) Non-canonical key in its own bucket rejected with unchecked .kset v1 context.
        let nc_raw = space.mask(); // T...T
        let nc_mixed = space.mix(nc_raw);
        let nc_b = nc_mixed.bucket_of(k, BUCKET_BITS);
        let err_nc = validate_v1_bucket_keys(dummy, k, nc_b, &space, &[nc_mixed]).unwrap_err();
        let err_nc_msg = format!("{err_nc:#}");
        assert!(
            err_nc_msg.contains("unchecked .kset v1") && err_nc_msg.contains("non-canonical"),
            "expected unchecked .kset v1 non-canonical error, got: {err_nc_msg}"
        );
    }

    #[test]
    fn write_spss_from_mixed_rejects_u128_keys_for_k_le_32() {
        let dir = tempfile::tempdir().unwrap();
        for k in [5usize, 31usize, 32usize] {
            let space = KmerSpace128::new(k);
            let mixed = space.mix(0u128);
            let dst = dir.path().join(format!("bad_u128_k{k}.spss"));
            let err =
                write_spss_from_mixed::<u128>(&dst, "sample", k, InputModality::Assembly, &[mixed])
                    .unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("cannot archive SPSS")
                    && msg.contains("16-byte key")
                    && msg.contains("8-byte key"),
                "k={k} u128 unexpected err: {msg}"
            );
            assert!(!dst.exists());
        }
    }

    #[test]
    fn write_spss_from_mixed_rejects_u64_keys_for_k_gt_32() {
        let dir = tempfile::tempdir().unwrap();
        for k in [33usize, 64usize] {
            let dst = dir.path().join(format!("bad_u64_k{k}.spss"));
            let err =
                write_spss_from_mixed::<u64>(&dst, "sample", k, InputModality::Assembly, &[0u64])
                    .unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("cannot archive SPSS")
                    && msg.contains("8-byte key")
                    && msg.contains("16-byte key"),
                "k={k} u64 unexpected err: {msg}"
            );
            assert!(!dst.exists());
        }
    }

    #[test]
    fn write_spss_from_mixed_accepts_even_k_palindrome_u64() {
        use crate::kcount::key::reverse_complement_u64;

        let dir = tempfile::tempdir().unwrap();
        for k in [6usize, 8usize] {
            let space = KmerSpace64::new(k);
            let half_bits = k as u32;
            let half_mask = (1u64 << half_bits) - 1;
            let half = 0x1b_u64 & half_mask;
            let pal_raw = (half << half_bits) | reverse_complement_u64(half, k / 2);
            assert_eq!(pal_raw, space.reverse_complement(pal_raw));

            let mut mixed = vec![space.mix(0u64), space.mix(pal_raw)];
            mixed.sort_unstable();
            mixed.dedup();

            let dst = dir.path().join(format!("pal_u64_k{k}.spss"));
            let summary =
                write_spss_from_mixed::<u64>(&dst, "sample", k, InputModality::Assembly, &mixed)
                    .unwrap();
            assert_eq!(summary.k, k);
            assert_eq!(summary.n_kmers, mixed.len() as u64);
            let (_, got) = expand_spss_keys::<u64>(&dst).unwrap();
            assert_eq!(got, mixed);
            verify_spss(&dst).unwrap();
        }
    }

    #[test]
    fn write_spss_from_mixed_accepts_even_k_palindrome_u128() {
        use crate::kcount::key::reverse_complement_u128;

        let dir = tempfile::tempdir().unwrap();
        for k in [34usize, 64usize] {
            let space = KmerSpace128::new(k);
            let half_bits = k as u32;
            let half_mask = (1u128 << half_bits) - 1;
            let half = 0x0123_4567_89ab_cdef_u128 & half_mask;
            let pal_raw = (half << half_bits) | reverse_complement_u128(half, k / 2);
            assert_eq!(pal_raw, space.reverse_complement(pal_raw));

            let mut mixed = vec![space.mix(0u128), space.mix(pal_raw)];
            mixed.sort_unstable();
            mixed.dedup();

            let dst = dir.path().join(format!("pal_u128_k{k}.spss"));
            let summary =
                write_spss_from_mixed::<u128>(&dst, "sample", k, InputModality::Assembly, &mixed)
                    .unwrap();
            assert_eq!(summary.k, k);
            assert_eq!(summary.n_kmers, mixed.len() as u64);
            let (_, got) = expand_spss_keys::<u128>(&dst).unwrap();
            assert_eq!(got, mixed);
            verify_spss(&dst).unwrap();
        }
    }

    #[test]
    fn archive_from_fasta_rejects_mixed_fasta_fastq_and_accepts_multimember_gz() {
        use flate2::Compression;
        use flate2::write::GzEncoder;

        let dir = tempfile::tempdir().unwrap();
        let seq = [
            b"ACGT".as_slice(),
            b"CCGG",
            b"TTAA",
            b"GGCC",
            b"ACGT",
            b"TGCA",
            b"AACC",
            b"GGTT",
            b"CCAA",
        ]
        .concat(); // 36 bp
        let qual = vec![b'I'; seq.len()];

        // 1) All three mixed FASTA/FASTQ orderings fail for both u64 (k=5) and u128 (k=33).
        let mixed_cases: [(&str, Vec<u8>); 3] = [
            (
                "fa_then_fq",
                [
                    b">c1\n".as_slice(),
                    &seq,
                    b"\n@r1\n",
                    &seq,
                    b"\n+\n",
                    &qual,
                    b"\n",
                ]
                .concat(),
            ),
            (
                "empty_fa_then_fq",
                [b">empty\n@r1\n".as_slice(), &seq, b"\n+\n", &qual, b"\n"].concat(),
            ),
            (
                "fq_then_fa",
                [
                    b"@r1\n".as_slice(),
                    &seq,
                    b"\n+\n",
                    &qual,
                    b"\n>c1\n",
                    &seq,
                    b"\n",
                ]
                .concat(),
            ),
        ];

        for k in [5usize, 33usize] {
            for (label, bytes) in &mixed_cases {
                let src = dir.path().join(format!("{label}_k{k}.seq"));
                fs::write(&src, bytes).unwrap();
                let dst = dir.path().join(format!("{label}_k{k}.spss"));
                let err = archive_from_fasta(&src, &dst, k, "sample", InputModality::Unknown)
                    .unwrap_err();
                assert!(
                    format!("{err:#}").contains("mixed FASTA and FASTQ"),
                    "{label} k={k}: unexpected err {err:#}"
                );
                assert!(!dst.exists());
            }
        }

        // 2) Plain FASTA/FASTQ and multi-member .gz FASTA/FASTQ succeed cleanly
        //    and produce byte-for-byte identical .spss archives.
        let seq2 = [
            b"TGCA".as_slice(),
            b"GGCC",
            b"AATT",
            b"CCGG",
            b"TTAA",
            b"ACGT",
            b"GGTT",
            b"AACC",
            b"TTCC",
        ]
        .concat();
        let fa_m1 = [b">c1\n".as_slice(), &seq, b"\n"].concat();
        let fa_m2 = [b">c2\n".as_slice(), &seq2, b"\n"].concat();
        let fa_plain = dir.path().join("plain.fna");
        fs::write(&fa_plain, [fa_m1.as_slice(), fa_m2.as_slice()].concat()).unwrap();

        let mut fa_gz_bytes = Vec::new();
        for member in [&fa_m1, &fa_m2] {
            let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
            enc.write_all(member).unwrap();
            fa_gz_bytes.extend_from_slice(&enc.finish().unwrap());
        }
        let fa_multi_gz = dir.path().join("multi.fna.gz");
        fs::write(&fa_multi_gz, &fa_gz_bytes).unwrap();

        let fq_m1 = [b"@r1\n".as_slice(), &seq, b"\n+\n", &qual, b"\n"].concat();
        let fq_m2 = [b"@r2\n".as_slice(), &seq2, b"\n+\n", &qual, b"\n"].concat();
        let fq_plain = dir.path().join("plain.fq");
        fs::write(&fq_plain, [fq_m1.as_slice(), fq_m2.as_slice()].concat()).unwrap();

        let mut fq_gz_bytes = Vec::new();
        for member in [&fq_m1, &fq_m2] {
            let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
            enc.write_all(member).unwrap();
            fq_gz_bytes.extend_from_slice(&enc.finish().unwrap());
        }
        let fq_multi_gz = dir.path().join("multi.fq.gz");
        fs::write(&fq_multi_gz, &fq_gz_bytes).unwrap();

        for k in [5usize, 33usize] {
            let out_fa = dir.path().join(format!("fa_plain_k{k}.spss"));
            let out_fa_gz = dir.path().join(format!("fa_mgz_k{k}.spss"));
            let out_fq = dir.path().join(format!("fq_plain_k{k}.spss"));
            let out_fq_gz = dir.path().join(format!("fq_mgz_k{k}.spss"));
            archive_from_fasta(&fa_plain, &out_fa, k, "sample", InputModality::Assembly).unwrap();
            archive_from_fasta(
                &fa_multi_gz,
                &out_fa_gz,
                k,
                "sample",
                InputModality::Assembly,
            )
            .unwrap();
            archive_from_fasta(&fq_plain, &out_fq, k, "sample", InputModality::Assembly).unwrap();
            archive_from_fasta(
                &fq_multi_gz,
                &out_fq_gz,
                k,
                "sample",
                InputModality::Assembly,
            )
            .unwrap();
            let want = fs::read(&out_fa).unwrap();
            assert_eq!(fs::read(&out_fa_gz).unwrap(), want);
            assert_eq!(fs::read(&out_fq).unwrap(), want);
            assert_eq!(fs::read(&out_fq_gz).unwrap(), want);
        }
    }

    #[test]
    fn spss_k21_archive_reads_identically_as_u64_and_u128() {
        let dir = tempfile::tempdir().unwrap();
        let k = 21usize;
        let space = KmerSpace64::new(k);
        let contigs = [
            [
                b"ACGT".as_slice(),
                b"CGGA",
                b"TTCC",
                b"AAGG",
                b"TCGA",
                b"CTAG",
            ]
            .concat(),
            [
                b"GGTA".as_slice(),
                b"CCAT",
                b"AACG",
                b"TTGC",
                b"GATC",
                b"AGTC",
            ]
            .concat(),
        ];
        let mut mixed = Vec::new();
        for seq in &contigs {
            space.for_each_canonical(seq, |x| mixed.push(space.mix(x)));
        }
        mixed.sort_unstable();
        mixed.dedup();
        assert_eq!(mixed.len(), 8);

        let dst = dir.path().join("k21_dual_width.spss");
        write_spss_from_mixed::<u64>(&dst, "dual_k21", k, InputModality::Assembly, &mixed).unwrap();

        let stream64 = open_spss_stream_from_file(&dst, File::open(&dst).unwrap(), None).unwrap();
        let (hdr64, buckets64) = expand_spss_buckets_from_stream::<u64>(&dst, stream64).unwrap();

        let stream128 = open_spss_stream_from_file(&dst, File::open(&dst).unwrap(), None).unwrap();
        let (hdr128, buckets128) =
            expand_spss_buckets_from_stream::<u128>(&dst, stream128).unwrap();

        assert_eq!(hdr64.k, 21);
        assert_eq!(hdr64.n_kmers, mixed.len() as u64);
        assert_eq!(hdr64, hdr128);
        assert_eq!(buckets64.len(), BUCKETS);
        assert_eq!(buckets128.len(), BUCKETS);
        for (b, (b64, b128)) in buckets64.iter().zip(buckets128.iter()).enumerate() {
            assert_eq!(b64.len(), b128.len(), "bucket {b} length mismatch");
            for (&k64, &k128) in b64.iter().zip(b128.iter()) {
                assert_eq!(u128::from(k64), k128, "bucket {b} key mismatch");
            }
        }

        let (khdr64, keys64) = expand_spss_keys::<u64>(&dst).unwrap();
        let (khdr128, keys128) = expand_spss_keys::<u128>(&dst).unwrap();
        assert_eq!(khdr64, hdr64);
        assert_eq!(khdr128, hdr64);
        assert_eq!(keys64, mixed);
        assert_eq!(
            keys128,
            keys64.iter().copied().map(u128::from).collect::<Vec<_>>()
        );
    }

    #[test]
    fn expand_spss_buckets_and_sketch_spss_u64_reject_toctou_mutations() {
        use std::sync::{
            Arc,
            atomic::{AtomicBool, Ordering},
        };

        let dir = tempfile::tempdir().unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(223_001);

        // Multi-chunk k=31 .spss (>64 KiB packed body -> at least 2 chunk refills).
        let seq31: Vec<u8> = (0..280_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        let fna31 = dir.path().join("chunked31.fna");
        fs::write(&fna31, [b">c1\n".as_slice(), &seq31, b"\n"].concat()).unwrap();
        let spss31 = dir.path().join("chunked31.spss");
        archive_from_fasta(&fna31, &spss31, 31, "sample", InputModality::Assembly).unwrap();
        let raw31 = fs::read(&spss31).unwrap();
        let packed_off31 = packed_offset_of(&raw31);
        assert!(
            (raw31.len() as u64) - packed_off31 > 65_536 + 1024,
            "expected multi-chunk packed body > 66 KiB"
        );

        let empty31 = dir.path().join("empty31.spss");
        write_spss_from_mixed::<u64>(&empty31, "sample", 31, InputModality::Assembly, &[]).unwrap();
        let raw_empty = fs::read(&empty31).unwrap();

        let call_entry = |entry: &str, p: &Path| -> Result<()> {
            match entry {
                "buckets" => expand_spss_buckets::<u64>(p).map(|_| ()),
                "sketch0" => sketch_spss_u64(p, 0).map(|_| ()),
                _ => sketch_spss_u64(p, 16).map(|_| ()),
            }
        };

        for (label, raw, is_chunked) in
            [("nonempty31", &raw31, true), ("empty31", &raw_empty, false)]
        {
            let orig_len = raw.len() as u64;
            for entry in ["buckets", "sketch0", "sketch16"] {
                // 1) Post-open and post-decode digest-slot [48..80] mutations.
                for slot_off in [SPSS_DIGEST_START as u64, (SPSS_DIGEST_END - 1) as u64] {
                    for post_decode in [false, true] {
                        let p = dir.path().join(format!(
                            "{label}_{entry}_slot_{slot_off}_{post_decode}.spss"
                        ));
                        fs::write(&p, raw).unwrap();
                        let ran = Arc::new(AtomicBool::new(false));
                        let ran_h = Arc::clone(&ran);
                        let err = if post_decode {
                            let _g = set_after_spss_decode_hook(move |path| {
                                if !ran_h.swap(true, Ordering::SeqCst) {
                                    xor_byte_in_place(path, slot_off, 0x01);
                                }
                            });
                            call_entry(entry, &p).unwrap_err()
                        } else {
                            let _g = set_after_spss_open_hook(move |path| {
                                if !ran_h.swap(true, Ordering::SeqCst) {
                                    xor_byte_in_place(path, slot_off, 0x01);
                                }
                            });
                            call_entry(entry, &p).unwrap_err()
                        };
                        assert!(ran.load(Ordering::SeqCst));
                        assert!(
                            err.to_string().contains("digest slot"),
                            "{label} {entry} slot={slot_off} post={post_decode}: {err:#}"
                        );
                    }
                }

                // 2) Mid-decode chunk-1 packed-body mutation caught by single-pass SHA-256.
                if is_chunked {
                    let p = dir.path().join(format!("{label}_{entry}_mid_body.spss"));
                    fs::write(&p, raw).unwrap();
                    let ran = Arc::new(AtomicBool::new(false));
                    let ran_h = Arc::clone(&ran);
                    let chunk1_target = packed_off31 + 65_536 + 100;
                    let err = {
                        let _g = set_during_spss_decode_hook(move |path, refill_idx| {
                            if refill_idx == 1 && !ran_h.swap(true, Ordering::SeqCst) {
                                xor_byte_in_place(path, chunk1_target, 0x01);
                            }
                        });
                        call_entry(entry, &p).unwrap_err()
                    };
                    assert!(ran.load(Ordering::SeqCst));
                    assert!(
                        err.to_string().contains("SHA-256"),
                        "{label} {entry} mid-body: {err:#}"
                    );
                }

                // 3) Trailing byte append (growth) and 1-byte shrink after decode.
                for shrink in [false, true] {
                    let p = dir
                        .path()
                        .join(format!("{label}_{entry}_len_{shrink}.spss"));
                    fs::write(&p, raw).unwrap();
                    let ran = Arc::new(AtomicBool::new(false));
                    let ran_h = Arc::clone(&ran);
                    let err = {
                        let _g = set_after_spss_decode_hook(move |path| {
                            if !ran_h.swap(true, Ordering::SeqCst) {
                                if shrink {
                                    shrink_by_one_byte(path, orig_len);
                                } else {
                                    append_zero_byte(path);
                                }
                            }
                        });
                        call_entry(entry, &p).unwrap_err()
                    };
                    assert!(ran.load(Ordering::SeqCst));
                    assert!(
                        err.to_string().contains("file length changed"),
                        "{label} {entry} shrink={shrink}: {err:#}"
                    );
                }
            }
        }
    }

    #[test]
    fn sketch_spss_u64_and_verify_sketch_handle_usize_max_and_boundaries() {
        let dir = tempfile::tempdir().unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(142_007);
        let seq: Vec<u8> = (0..12_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        let fna = dir.path().join("multi_bucket.fna");
        fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

        for k in [31usize, 32usize] {
            let spss = dir.path().join(format!("multi_k{k}.spss"));
            archive_from_fasta(&fna, &spss, k, "synth", InputModality::Assembly).unwrap();

            let (hdr, buckets) = expand_spss_buckets::<u64>(&spss).unwrap();
            let all_keys: Vec<u64> = buckets.iter().flat_map(|b| b.iter().copied()).collect();
            let all_hex: Vec<String> = all_keys.iter().map(|v| v.to_hex()).collect();
            let n = all_keys.len();
            assert_eq!(n as u64, hdr.n_kmers);
            assert!(n > 1000);
            assert!(all_keys.windows(2).all(|w| w[0] < w[1]));

            let mut nonempty = buckets.iter().filter(|b| !b.is_empty());
            let b0 = nonempty.next().unwrap().len();
            let b1 = nonempty.next().unwrap().len();
            assert!(
                b0 >= 2 && b1 >= 2,
                "expected multi-key first two buckets, got b0={b0}, b1={b1}"
            );

            // Boundary sizes: 0, 1, exact bucket boundary, b0 + 1 (hits rem == 1
            // inside a multi-key bucket), n - 1, n, n + 10, and usize::MAX.
            for s in [0, 1, b0, b0 + 1, n - 1, n, n + 10, usize::MAX] {
                let want_len = s.min(n);

                let (h1, sk1) = sketch_spss_u64(&spss, s).unwrap();
                assert_eq!(h1.n_kmers, hdr.n_kmers);
                assert_eq!(sk1, all_keys[..want_len], "k={k} sketch_spss_u64 s={s}");

                let file = File::open(&spss).unwrap();
                let (h2, sk2) = sketch_spss_u64_from_file_checked(&spss, file, s, |h| {
                    ensure!(h.k == k, "unexpected k");
                    Ok(())
                })
                .unwrap();
                assert_eq!(h2.n_kmers, hdr.n_kmers);
                assert_eq!(
                    sk2,
                    all_keys[..want_len],
                    "k={k} sketch_spss_u64_from_file_checked s={s}"
                );

                let vr = verify_spss_with_digests(&spss, Some(s)).unwrap();
                assert_eq!(vr.header.n_kmers, hdr.n_kmers);
                assert_eq!(
                    vr.sketch_hex.as_deref(),
                    Some(&all_hex[..want_len]),
                    "k={k} verify_spss_with_digests s={s}"
                );
            }
        }

        // Empty archive at s = 0 and s = usize::MAX must also succeed cleanly.
        let empty = dir.path().join("empty_k31.spss");
        write_spss_from_mixed::<u64>(&empty, "synth", 31, InputModality::Assembly, &[]).unwrap();
        for s in [0, 1, usize::MAX] {
            let (h1, sk1) = sketch_spss_u64(&empty, s).unwrap();
            assert_eq!(h1.n_kmers, 0);
            assert!(sk1.is_empty());

            let file = File::open(&empty).unwrap();
            let (h2, sk2) = sketch_spss_u64_from_file_checked(&empty, file, s, |_| Ok(())).unwrap();
            assert_eq!(h2.n_kmers, 0);
            assert!(sk2.is_empty());

            let vr = verify_spss_with_digests(&empty, Some(s)).unwrap();
            assert_eq!(vr.header.n_kmers, 0);
            assert_eq!(vr.sketch_hex.as_deref(), Some(&[][..]));
        }
    }
}
