//! Single-pass streaming preflight estimator (`grm kcount preflight`).
//!
//! Uses an `ntHash2`-style O(1) rolling canonical 64-bit hash (33/31-bit split
//! rotation, period 1,023) feeding a HyperLogLog (`p = 14`, 16,384 1-byte
//! registers = 16 KiB) plus an adaptive hash-prefix subsampled exact frequency
//! map capped at 65,536 `(u64, u32)` entries (~2.1 MiB table capacity, distinct
//! from process RSS) to estimate `F0`, `f1`, `f2+`, peak coverage, GC fraction,
//! and expected disk footprints across `.kset` v1, `.grk`, and `.spss` archives
//! without sorting.

use crate::dna::CODE;
use crate::fasta;
use crate::kcount::format::{DEFAULT_SAMPLE_NAME, InputModality};
use crate::kcount::key::{MAX_K, MIN_K};
use crate::kset::{BUCKET_BITS, BUCKETS};
use anyhow::{Result, bail, ensure};
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::io::BufRead;
use std::path::{Path, PathBuf};

/// Prefix for deterministic SHA-256 derivation of the 4 odd 64-bit `ntHash`
/// base seeds (`A=0, C=1, G=2, T=3`).
#[cfg(test)]
const NTHASH_SEED_PREFIX: &str = "GRM-KCOUNT-NTHASH-SEED-V1:";

/// Four odd 64-bit base seeds for 2-bit codes `A=0, C=1, G=2, T=3`,
/// deterministically derived from `SHA-256("GRM-KCOUNT-NTHASH-SEED-V1:0")`
/// through `":3"`, taking the first 8 digest bytes as little-endian `u64` with
/// the low bit forced to 1 (`| 1`). Verified by
/// `nthash_seeds_match_sha256_derivation`.
pub const BASE_SEED: [u64; 4] = [
    0x40b5_b010_e9b6_57bd,
    0x6814_898c_c720_32c5,
    0xe578_74c7_86b0_3335,
    0x93bd_87dd_ed20_45d3,
];

/// First public-domain SplitMix64 finalizer multiplier from Steele, Lea, and
/// Flood (OOPSLA 2014, public domain).
const SPLITMIX64_MUL_1: u64 = 0xbf58_476d_1ce4_e5b9;

/// Second public-domain SplitMix64 finalizer multiplier from Steele, Lea, and
/// Flood (OOPSLA 2014, public domain).
const SPLITMIX64_MUL_2: u64 = 0x94d0_49bb_1331_11eb;

/// Mask for the upper 33-bit lane (`bits 63..31`) of the 33/31-bit split
/// rotation (period `lcm(33, 31) = 1,023`).
const HI33_MASK: u64 = (1u64 << 33) - 1;

/// Mask for the lower 31-bit lane (`bits 30..0`) of the 33/31-bit split
/// rotation (period `lcm(33, 31) = 1,023`).
const LO31_MASK: u64 = (1u64 << 31) - 1;

#[inline]
fn srol1(x: u64) -> u64 {
    let hi = x >> 31;
    let hi_r = ((hi << 1) & HI33_MASK) | (hi >> 32);
    let lo = x & LO31_MASK;
    let lo_r = ((lo << 1) & LO31_MASK) | (lo >> 30);
    (hi_r << 31) | lo_r
}

#[inline]
fn sror1(x: u64) -> u64 {
    let hi = x >> 31;
    let hi_r = (hi >> 1) | ((hi & 1) << 32);
    let lo = x & LO31_MASK;
    let lo_r = (lo >> 1) | ((lo & 1) << 30);
    (hi_r << 31) | lo_r
}

#[inline]
fn srol_n(x: u64, n: u32) -> u64 {
    let hi = x >> 31;
    let s_hi = n % 33;
    let hi_r = if s_hi == 0 {
        hi
    } else {
        ((hi << s_hi) & HI33_MASK) | (hi >> (33 - s_hi))
    };
    let lo = x & LO31_MASK;
    let s_lo = n % 31;
    let lo_r = if s_lo == 0 {
        lo
    } else {
        ((lo << s_lo) & LO31_MASK) | (lo >> (31 - s_lo))
    };
    (hi_r << 31) | lo_r
}

#[inline]
fn rc_seed(code: u8) -> u64 {
    BASE_SEED[(3 - code) as usize]
}

#[inline]
fn final_mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(SPLITMIX64_MUL_1);
    x ^= x >> 27;
    x = x.wrapping_mul(SPLITMIX64_MUL_2);
    x ^ (x >> 31)
}

/// Reusable streaming reader over plain or `.gz` FASTA/FASTQ preserving FASTQ
/// Phred quality bytes and rejecting mixed FASTA/FASTQ records.
pub(crate) struct SeqQualReader {
    reader: Box<dyn BufRead + Send>,
    path_display: String,
    line_buf: Vec<u8>,
    seq_buf: Vec<u8>,
    plus_buf: Vec<u8>,
    qual_buf: Vec<u8>,
    in_fasta: bool,
    /// `None` until the first record header is observed, `Some(false)` for
    /// FASTA, `Some(true)` for FASTQ.
    detected_is_fastq: Option<bool>,
    eof: bool,
}

impl SeqQualReader {
    pub(crate) fn open(path: &Path) -> Result<Self> {
        let reader = fasta::open(path)?;
        Ok(Self {
            reader,
            path_display: path.display().to_string(),
            line_buf: Vec::with_capacity(512),
            seq_buf: Vec::with_capacity(1 << 16),
            plus_buf: Vec::with_capacity(16),
            qual_buf: Vec::with_capacity(512),
            in_fasta: false,
            detected_is_fastq: None,
            eof: false,
        })
    }

    pub(crate) fn detected_is_fastq(&self) -> Option<bool> {
        self.detected_is_fastq
    }

    pub(crate) fn for_each_record_with_expected(
        &mut self,
        expected_is_fastq: Option<bool>,
        mut f: impl FnMut(&[u8], Option<&[u8]>) -> Result<()>,
    ) -> Result<()> {
        while !self.eof {
            self.line_buf.clear();
            if self.reader.read_until(b'\n', &mut self.line_buf)? == 0 {
                self.eof = true;
                break;
            }
            trim_newline(&mut self.line_buf);
            match self.line_buf.first() {
                Some(b'>') => {
                    ensure!(
                        expected_is_fastq != Some(true),
                        "{}: mixed FASTA and FASTQ inputs are not supported in a single preflight run",
                        self.path_display
                    );
                    ensure!(
                        self.detected_is_fastq != Some(true),
                        "{}: mixed FASTA and FASTQ records in one file",
                        self.path_display
                    );
                    self.detected_is_fastq = Some(false);
                    if self.in_fasta {
                        f(&self.seq_buf, None)?;
                    }
                    self.seq_buf.clear();
                    self.in_fasta = true;
                }
                Some(b'@') => {
                    ensure!(
                        expected_is_fastq != Some(false),
                        "{}: mixed FASTA and FASTQ inputs are not supported in a single preflight run",
                        self.path_display
                    );
                    ensure!(
                        self.detected_is_fastq != Some(false),
                        "{}: mixed FASTA and FASTQ records in one file",
                        self.path_display
                    );
                    self.detected_is_fastq = Some(true);

                    self.seq_buf.clear();
                    let n_seq = self.reader.read_until(b'\n', &mut self.seq_buf)?;
                    ensure!(
                        n_seq > 0,
                        "{}: truncated FASTQ sequence line",
                        self.path_display
                    );
                    trim_newline(&mut self.seq_buf);

                    self.plus_buf.clear();
                    let n_plus = self.reader.read_until(b'\n', &mut self.plus_buf)?;
                    ensure!(
                        n_plus > 0 && self.plus_buf.first() == Some(&b'+'),
                        "{}: malformed FASTQ separator line",
                        self.path_display
                    );

                    self.qual_buf.clear();
                    let n_qual = self.reader.read_until(b'\n', &mut self.qual_buf)?;
                    ensure!(
                        n_qual > 0,
                        "{}: truncated FASTQ quality line",
                        self.path_display
                    );
                    trim_newline(&mut self.qual_buf);
                    ensure!(
                        self.qual_buf.len() == self.seq_buf.len(),
                        "{}: FASTQ quality length {} differs from sequence length {}",
                        self.path_display,
                        self.qual_buf.len(),
                        self.seq_buf.len()
                    );

                    f(&self.seq_buf, Some(&self.qual_buf))?;
                    self.in_fasta = false;
                }
                Some(_) if self.in_fasta => self.seq_buf.extend_from_slice(&self.line_buf),
                Some(_) => bail!("{}: sequence data before any header", self.path_display),
                None => {}
            }
        }
        if self.in_fasta {
            f(&self.seq_buf, None)?;
            self.in_fasta = false;
        }
        Ok(())
    }
}

#[inline]
fn trim_newline(line: &mut Vec<u8>) {
    while matches!(line.last(), Some(b'\n' | b'\r')) {
        line.pop();
    }
}

/// O(1) per-base strand-invariant `ntHash2`-style rolling canonical 64-bit hash
/// using 33/31-bit split rotation (period `lcm(33, 31) = 1,023`, preventing
/// 64-step rotation cancellation on periodic 64-mers) supporting any `k` in
/// `5..=64` with zero heap allocations.
pub struct NtHash64 {
    k: usize,
    k_u32: u32,
    km1_u32: u32,
    ring: [u8; MAX_K],
    filled: usize,
    pos: usize,
    fwd: u64,
    rev: u64,
}

impl NtHash64 {
    pub fn new(k: usize) -> Self {
        assert!((MIN_K..=MAX_K).contains(&k), "unsupported k {k}");
        Self {
            k,
            k_u32: k as u32,
            km1_u32: (k - 1) as u32,
            ring: [0u8; MAX_K],
            filled: 0,
            pos: 0,
            fwd: 0,
            rev: 0,
        }
    }

    #[inline]
    pub fn reset(&mut self) {
        self.filled = 0;
        self.pos = 0;
        self.fwd = 0;
        self.rev = 0;
    }

    /// Feeds one 2-bit base `c` (`0..=3`), returning `Some(canonical_hash)`
    /// once the rolling window holds `k` contiguous valid bases.
    #[inline]
    pub fn push(&mut self, c: u8) -> Option<u64> {
        let h_in = BASE_SEED[c as usize];
        let rc_in = rc_seed(c);
        if self.filled < self.k {
            self.ring[self.filled] = c;
            self.fwd = srol1(self.fwd) ^ h_in;
            self.rev ^= srol_n(rc_in, self.filled as u32);
            self.filled += 1;
            if self.filled == self.k {
                self.pos = 0;
                return Some(final_mix64(self.fwd.min(self.rev)));
            }
            None
        } else {
            let out = self.ring[self.pos];
            self.ring[self.pos] = c;
            self.pos += 1;
            if self.pos == self.k {
                self.pos = 0;
            }
            self.fwd = srol1(self.fwd) ^ srol_n(BASE_SEED[out as usize], self.k_u32) ^ h_in;
            self.rev = sror1(self.rev ^ rc_seed(out)) ^ srol_n(rc_in, self.km1_u32);
            Some(final_mix64(self.fwd.min(self.rev)))
        }
    }

    /// Streams canonical rolling hashes over `seq`, breaking windows on any
    /// non-ACGT base or FASTQ base with Phred score strictly below `min_qual`.
    pub fn for_each_hash(
        &mut self,
        seq: &[u8],
        qual: Option<&[u8]>,
        min_qual: u8,
        mut f: impl FnMut(u64),
    ) {
        self.reset();
        let use_qual = min_qual > 0 && qual.is_some();
        let qual_floor = 33u16 + u16::from(min_qual);
        let qslice = qual.unwrap_or(&[]);
        for (i, &b) in seq.iter().enumerate() {
            let c = CODE[b as usize];
            if c > 3 || (use_qual && u16::from(qslice.get(i).copied().unwrap_or(0)) < qual_floor) {
                self.reset();
                continue;
            }
            if let Some(h) = self.push(c) {
                f(h);
            }
        }
    }
}

/// HyperLogLog cardinality sketch with `p = 14` (`16,384` 1-byte registers = 16 KiB).
struct HyperLogLog14 {
    regs: Vec<u8>,
}

impl HyperLogLog14 {
    const P: u32 = 14;
    const M: usize = 1 << Self::P;
    const ALPHA: f64 = 0.7213 / (1.0 + 1.079 / (Self::M as f64));

    fn new() -> Self {
        Self {
            regs: vec![0u8; Self::M],
        }
    }

    #[inline]
    fn add(&mut self, hash: u64) {
        let idx = (hash >> (64 - Self::P)) as usize;
        let rem = (hash << Self::P) | (1u64 << (Self::P - 1));
        let rho = (rem.leading_zeros() + 1) as u8;
        if rho > self.regs[idx] {
            self.regs[idx] = rho;
        }
    }

    fn estimate(&self) -> f64 {
        let mut sum = 0.0f64;
        let mut zeros = 0usize;
        for &r in &self.regs {
            if r == 0 {
                zeros += 1;
            }
            sum += 2.0f64.powi(-(r as i32));
        }
        let m = Self::M as f64;
        let raw = Self::ALPHA * m * m / sum;
        if raw <= 2.5 * m && zeros > 0 {
            m * (m / zeros as f64).ln()
        } else {
            raw
        }
    }
}

/// Adaptive hash-prefix subsampler keeping at most `DEFAULT_MAX_ENTRIES`
/// (`65,536`) exact `(hash -> count)` entries (~2.1 MiB table capacity).
struct AdaptiveFreqSketch {
    shift: u32,
    max_entries: usize,
    counts: FxHashMap<u64, u32>,
}

impl AdaptiveFreqSketch {
    const DEFAULT_MAX_ENTRIES: usize = 65_536;

    fn new() -> Self {
        Self {
            shift: 0,
            max_entries: Self::DEFAULT_MAX_ENTRIES,
            counts: FxHashMap::default(),
        }
    }

    #[inline]
    fn accepts(&self, hash: u64) -> bool {
        self.shift == 0 || (hash >> (64 - self.shift)) == 0
    }

    #[inline]
    fn add(&mut self, hash: u64) {
        if !self.accepts(hash) {
            return;
        }
        let entry = self.counts.entry(hash).or_insert(0);
        *entry = entry.saturating_add(1);
        if self.counts.len() > self.max_entries && self.shift < 48 {
            self.shift += 1;
            let s = self.shift;
            self.counts.retain(|&h, _| (h >> (64 - s)) == 0);
        }
    }

    fn summary(&self) -> (u64, u64, u64, u32, bool) {
        let scale = 1u64 << self.shift;
        let f0 = (self.counts.len() as u64).saturating_mul(scale);
        let mut f1 = 0u64;
        let mut f2_plus = 0u64;
        let mut hist = FxHashMap::<u32, u64>::default();
        for &c in self.counts.values() {
            if c == 1 {
                f1 += 1;
            } else {
                f2_plus += 1;
                *hist.entry(c).or_insert(0) += 1;
            }
        }
        let peak = hist
            .into_iter()
            .max_by_key(|&(c, n)| (n, std::cmp::Reverse(c)))
            .map(|(c, _)| c)
            .unwrap_or(if f1 > 0 { 1 } else { 0 });
        (
            f0,
            f1.saturating_mul(scale),
            f2_plus.saturating_mul(scale),
            peak,
            self.shift == 0,
        )
    }
}

/// Configuration for [`preflight_inputs_with_options`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PreflightOptions {
    pub sample: String,
    pub k: usize,
    pub min_qual: u8,
    pub modality: InputModality,
}

impl Default for PreflightOptions {
    fn default() -> Self {
        Self {
            sample: DEFAULT_SAMPLE_NAME.to_string(),
            k: 31,
            min_qual: 0,
            modality: InputModality::Unknown,
        }
    }
}

/// Output report of [`preflight_inputs`] and [`preflight_inputs_with_options`].
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct PreflightReport {
    /// Explicit sample label (defaults to `"sample"`; input file paths and
    /// filename stems are never copied here).
    pub sample: String,
    pub k: usize,
    pub min_qual: u8,
    pub total_records: u64,
    pub total_bases: u64,
    pub valid_bases: u64,
    pub gc_fraction: f64,
    pub total_kmer_occurrences: u64,
    /// HyperLogLog cardinality estimate (`F0`).
    pub f0_hll_est: u64,
    /// Final `F0` estimate (exact prefix-sample count when `sample_exact == true`,
    /// otherwise `f0_hll_est`).
    pub f0_est: u64,
    /// Estimated singleton k-mers (`f1`).
    pub f1_est: u64,
    /// Estimated solid k-mers with abundance >= 2 (`f2+`).
    pub f2_plus_est: u64,
    pub singleton_fraction_est: f64,
    pub peak_coverage_est: u32,
    pub sample_exact: bool,
    pub subsample_shift: u32,
    /// Modality profile (`"assembly"` or `"reads"`) used to size
    /// `est_spss_archive_bytes`.
    pub spss_archive_profile: String,
    /// Estimated `.kset` v1 (`GRMKSET1`) size in bytes (if `k <= 32`).
    pub est_kset_v1_bytes: Option<u64>,
    /// Estimated Golomb-Rice sorted-key table (`GRMKGR1\0`) size in bytes.
    pub est_gr_kset_bytes: u64,
    /// Modality-calibrated estimated SPSS greedy simplitig archive (`GRMSPS1\0`)
    /// size in bytes.
    pub est_spss_archive_bytes: u64,
}

/// Estimates `.spss` (`GRMSPS1\0`) archive size using a modality-calibrated
/// model (contig-overlap model for assemblies vs singleton error-tip model for
/// read sets).
fn estimate_spss_bytes(
    k: usize,
    sample_len: usize,
    f0_est: u64,
    total_records: u64,
    singleton_fraction_est: f64,
    profile_reads: bool,
) -> u64 {
    // 80-byte fixed header + 8-byte lengths_byte_len + sample name bytes.
    let header_overhead = 88u64 + sample_len as u64;
    if f0_est == 0 {
        return header_overhead;
    }
    if profile_reads {
        // Solid k-mers pack near 0.255 B/k-mer (contig-like). Sequencing-error
        // singletons form isolated error-tip simplitigs, adding ~(k - 1)/4 + 1.5
        // bytes across up to k k-mers per tip.
        let s_frac = singleton_fraction_est.clamp(0.0, 1.0);
        let tip_extra_bpk = ((k as f64 - 1.0) / 4.0 + 1.5) / (k as f64);
        let bpk = 0.255 + s_frac * tip_extra_bpk;
        header_overhead + ((f0_est as f64) * bpk).ceil() as u64
    } else {
        // Multi-contig assembly: ~1 simplitig per contig adds (k - 1) bases
        // (packed at 2 bits/base) plus ~2 ULEB length bytes.
        let est_simplitigs = (total_records as f64).clamp(1.0, f0_est as f64);
        let est_bases = (f0_est as f64) + (k as f64 - 1.0) * est_simplitigs;
        header_overhead + (est_bases / 4.0).ceil() as u64 + (est_simplitigs * 2.0).ceil() as u64
    }
}

/// Single-pass streaming preflight estimator over one or more FASTA/FASTQ
/// (plain or `.gz`) files with default sample name `"sample"` and automatic
/// assembly-vs-reads archive profile selection.
pub fn preflight_inputs(inputs: &[PathBuf], k: usize, min_qual: u8) -> Result<PreflightReport> {
    let opts = PreflightOptions {
        k,
        min_qual,
        ..Default::default()
    };
    preflight_inputs_with_options(inputs, &opts)
}

/// Single-pass streaming preflight estimator with explicit [`PreflightOptions`].
pub fn preflight_inputs_with_options(
    inputs: &[PathBuf],
    opts: &PreflightOptions,
) -> Result<PreflightReport> {
    let k = opts.k;
    let min_qual = opts.min_qual;
    ensure!(!inputs.is_empty(), "at least one input file is required");
    ensure!(
        (MIN_K..=MAX_K).contains(&k),
        "k must be within {MIN_K}..={MAX_K}, got {k}"
    );

    let mut nth = NtHash64::new(k);
    let mut hll = HyperLogLog14::new();
    let mut sketch = AdaptiveFreqSketch::new();

    let mut total_records = 0u64;
    let mut total_bases = 0u64;
    let mut valid_bases = 0u64;
    let mut gc_bases = 0u64;
    let mut total_occ = 0u64;
    let mut input_is_fastq: Option<bool> = None;
    let qual_floor = 33u16 + u16::from(min_qual);

    for path in inputs {
        let mut reader = SeqQualReader::open(path)?;
        reader.for_each_record_with_expected(input_is_fastq, |seq, qual| {
            total_records += 1;
            total_bases += seq.len() as u64;
            let use_qual = min_qual > 0 && qual.is_some();
            let qslice = qual.unwrap_or(&[]);
            for (i, &b) in seq.iter().enumerate() {
                let c = CODE[b as usize];
                if c <= 3 && (!use_qual || u16::from(qslice[i]) >= qual_floor) {
                    valid_bases += 1;
                    if c == 1 || c == 2 {
                        gc_bases += 1;
                    }
                }
            }
            nth.for_each_hash(seq, qual, min_qual, |h| {
                total_occ += 1;
                hll.add(h);
                sketch.add(h);
            });
            Ok(())
        })?;
        if let Some(file_is_fastq) = reader.detected_is_fastq() {
            if let Some(prev_is_fastq) = input_is_fastq {
                ensure!(
                    file_is_fastq == prev_is_fastq,
                    "{}: mixed FASTA and FASTQ inputs are not supported in a single preflight run",
                    path.display()
                );
            } else {
                input_is_fastq = Some(file_is_fastq);
            }
        }
    }
    let saw_fastq = input_is_fastq == Some(true);

    let f0_hll_est = hll.estimate().round() as u64;
    let (f0_sample, f1_est, f2_plus_est, peak_coverage_est, sample_exact) = sketch.summary();
    let f0_est = if sample_exact { f0_sample } else { f0_hll_est };
    let singleton_fraction_est = if f0_sample == 0 {
        0.0
    } else {
        f1_est as f64 / f0_sample as f64
    };
    let gc_fraction = if valid_bases == 0 {
        0.0
    } else {
        gc_bases as f64 / valid_bases as f64
    };

    let mean_occ = if f0_est == 0 {
        0.0
    } else {
        total_occ as f64 / f0_est as f64
    };
    let mean_record_len = if total_records == 0 {
        0.0
    } else {
        total_bases as f64 / total_records as f64
    };
    let profile_reads = match opts.modality {
        InputModality::Assembly => false,
        InputModality::Reads => true,
        InputModality::Unknown => {
            saw_fastq || (mean_occ > 1.3 && f2_plus_est > 0 && mean_record_len <= 2_000.0)
        }
    };
    let spss_archive_profile = if profile_reads { "reads" } else { "assembly" }.to_string();

    let low_bits = (2 * k as u32 - BUCKET_BITS) as f64;
    let avg_per_bucket = (f0_est as f64 / BUCKETS as f64).max(1.0);
    let gr_bits_per_kmer = (low_bits - avg_per_bucket.log2()).max(0.0) + 1.55;
    let gr_overhead = 72
        + opts.sample.len() as u64
        + (BUCKETS as u64 + 1) * 8
        + (BUCKETS as u64) * 4
        + BUCKETS as u64;
    let est_gr_kset_bytes = gr_overhead + ((f0_est as f64 * gr_bits_per_kmer) / 8.0).ceil() as u64;

    let est_kset_v1_bytes = (k <= 32).then(|| {
        // Continuous expected ULEB128 byte length for exponentially distributed
        // intra-bucket gaps with mean 2^low_bits / (f0 / BUCKETS + 1):
        // E[bytes(G)] = 1 + sum_{b=1..=9} P(G >= 2^(7b)).
        let mean_gap = 2.0f64.powf(low_bits) / ((f0_est as f64 / BUCKETS as f64) + 1.0);
        let mut leb_bytes = 1.0f64;
        for b in 1..=9u32 {
            let thresh = (1u64 << (7 * b)) as f64;
            leb_bytes += (-thresh / mean_gap).exp();
        }
        let v1_overhead =
            24 + opts.sample.len() as u64 + (BUCKETS as u64 + 1) * 8 + (BUCKETS as u64) * 4;
        v1_overhead + (f0_est as f64 * leb_bytes).ceil() as u64
    });

    let est_spss_archive_bytes = estimate_spss_bytes(
        k,
        opts.sample.len(),
        f0_est,
        total_records,
        singleton_fraction_est,
        profile_reads,
    );

    Ok(PreflightReport {
        sample: opts.sample.clone(),
        k,
        min_qual,
        total_records,
        total_bases,
        valid_bases,
        gc_fraction,
        total_kmer_occurrences: total_occ,
        f0_hll_est,
        f0_est,
        f1_est,
        f2_plus_est,
        singleton_fraction_est,
        peak_coverage_est,
        sample_exact,
        subsample_shift: sketch.shift,
        spss_archive_profile,
        est_kset_v1_bytes,
        est_gr_kset_bytes,
        est_spss_archive_bytes,
    })
}

#[cfg(test)]
mod tests {
    // All test inputs in this module are made up (synthetic).
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    use ring::digest::{SHA256, digest};

    #[test]
    fn nthash_seeds_match_sha256_derivation() {
        for (idx, &seed) in BASE_SEED.iter().enumerate() {
            let label = format!("{NTHASH_SEED_PREFIX}{idx}");
            let h = digest(&SHA256, label.as_bytes());
            let derived = u64::from_le_bytes(h.as_ref()[..8].try_into().unwrap()) | 1;
            assert_eq!(seed, derived, "ntHash seed mismatch for {label}");
            assert_eq!(seed & 1, 1, "ntHash seed {label} must be odd");
        }
        // All four base seeds must be pairwise distinct.
        for (i, &seed_i) in BASE_SEED.iter().enumerate() {
            for &seed_j in &BASE_SEED[(i + 1)..] {
                assert_ne!(seed_i, seed_j);
            }
        }
    }

    #[test]
    fn nthash64_is_strictly_strand_invariant_across_k() {
        let mut rng = ChaCha8Rng::seed_from_u64(707);
        let seq: Vec<u8> = (0..1_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        let rc: Vec<u8> = seq
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            })
            .collect();
        for k in [5, 21, 31, 32, 33, 61, 64] {
            let mut n1 = NtHash64::new(k);
            let mut h_fwd = Vec::new();
            n1.for_each_hash(&seq, None, 0, |h| h_fwd.push(h));
            let mut h_rc = Vec::new();
            n1.for_each_hash(&rc, None, 0, |h| h_rc.push(h));
            h_rc.reverse();
            assert_eq!(h_fwd, h_rc, "strand mismatch at k={k}");
        }
    }

    #[test]
    fn min_qual_above_222_masks_q222_bases_without_u8_saturation() {
        let dir = tempfile::tempdir().unwrap();
        let seq = [b"ACGT".as_slice(), b"CCGG", b"TTAA", b"GGCC"].concat();
        let q222 = vec![0xFFu8; seq.len()];
        let mut q221_mid = q222.clone();
        q221_mid[8] = 0xFEu8; // Q221

        // Direct NtHash64::for_each_hash boundary check at Q222 / Q223 / Q255.
        let mut nth = NtHash64::new(5);
        let mut h222 = Vec::new();
        nth.for_each_hash(&seq, Some(&q222), 222, |h| h222.push(h));
        assert_eq!(h222.len(), seq.len() - 4);

        let mut h223 = Vec::new();
        nth.for_each_hash(&seq, Some(&q222), 223, |h| h223.push(h));
        assert!(h223.is_empty(), "min_qual=223 must mask all Q222 bases");

        let mut h255 = Vec::new();
        nth.for_each_hash(&seq, Some(&q222), 255, |h| h255.push(h));
        assert!(h255.is_empty(), "min_qual=255 must mask all Q222 bases");

        // End-to-end preflight_inputs on raw binary Q222 FASTQ bytes.
        let fq_path = dir.path().join("q222.fq");
        let mut raw = Vec::new();
        raw.extend_from_slice(b"@r_q222\n");
        raw.extend_from_slice(&seq);
        raw.extend_from_slice(b"\n+\n");
        raw.extend_from_slice(&q222);
        raw.push(b'\n');
        raw.extend_from_slice(b"@r_q221_mid\n");
        raw.extend_from_slice(&seq);
        raw.extend_from_slice(b"\n+\n");
        raw.extend_from_slice(&q221_mid);
        raw.push(b'\n');
        std::fs::write(&fq_path, &raw).unwrap();

        let pf222 = preflight_inputs(std::slice::from_ref(&fq_path), 5, 222).unwrap();
        assert_eq!(pf222.total_bases, 32);
        assert_eq!(pf222.valid_bases, 31, "only the single Q221 base is masked");
        assert!(pf222.total_kmer_occurrences > 0);
        assert!(pf222.f0_est > 0);

        for mq in [223u8, 255u8] {
            let pf = preflight_inputs(std::slice::from_ref(&fq_path), 5, mq).unwrap();
            assert_eq!(pf.total_bases, 32);
            assert_eq!(
                pf.valid_bases, 0,
                "min_qual={mq} must mask all bases including Q222 (0xFF)"
            );
            assert_eq!(pf.gc_fraction, 0.0);
            assert_eq!(pf.total_kmer_occurrences, 0);
            assert_eq!(pf.f0_est, 0);
        }
    }

    #[test]
    fn seq_qual_reader_rejects_mixed_fasta_and_fastq_within_and_across_files() {
        let dir = tempfile::tempdir().unwrap();

        // 1) Non-empty FASTA record followed by FASTQ record in one file.
        let fa_then_fq = dir.path().join("fa_then_fq.seq");
        std::fs::write(&fa_then_fq, b">c1\nACGTACGT\n@r1\nACGTACGT\n+\nIIIIIIII\n").unwrap();
        let err = preflight_inputs(&[fa_then_fq], 5, 0).unwrap_err();
        assert!(
            format!("{err:#}").contains("mixed FASTA and FASTQ"),
            "unexpected err: {err:#}"
        );

        // 2) Empty FASTA record followed by FASTQ record in one file.
        let empty_fa_then_fq = dir.path().join("empty_fa_then_fq.seq");
        std::fs::write(&empty_fa_then_fq, b">empty\n@r1\nACGTACGT\n+\nIIIIIIII\n").unwrap();
        let err = preflight_inputs(&[empty_fa_then_fq], 5, 0).unwrap_err();
        assert!(
            format!("{err:#}").contains("mixed FASTA and FASTQ"),
            "unexpected err: {err:#}"
        );

        // 3) FASTQ record followed by FASTA record in one file.
        let fq_then_fa = dir.path().join("fq_then_fa.seq");
        std::fs::write(&fq_then_fa, b"@r1\nACGTACGT\n+\nIIIIIIII\n>c1\nACGTACGT\n").unwrap();
        let err = preflight_inputs(&[fq_then_fa], 5, 0).unwrap_err();
        assert!(
            format!("{err:#}").contains("mixed FASTA and FASTQ"),
            "unexpected err: {err:#}"
        );

        // 4) Mixed FASTA and FASTQ across separate input files (both orders,
        //    plus empty-record FASTA file + FASTQ file).
        let fa_only = dir.path().join("only.fna");
        std::fs::write(&fa_only, b">c1\nACGTACGT\n").unwrap();
        let fa_empty_rec = dir.path().join("empty_rec.fna");
        std::fs::write(&fa_empty_rec, b">empty\n").unwrap();
        let fq_only = dir.path().join("only.fq");
        std::fs::write(&fq_only, b"@r1\nACGTACGT\n+\n>@IIIIII\n").unwrap();

        for pair in [
            vec![fa_only.clone(), fq_only.clone()],
            vec![fq_only.clone(), fa_only.clone()],
            vec![fa_empty_rec, fq_only.clone()],
        ] {
            let err = preflight_inputs(&pair, 5, 0).unwrap_err();
            assert!(
                format!("{err:#}").contains("mixed FASTA and FASTQ"),
                "mixed files {pair:?} unexpected err: {err:#}"
            );
        }

        // 5) Positive sanity: FASTQ quality starting with '>' and '@' succeeds,
        //    empty file + FASTQ file succeeds, and FASTA with empty record + contig succeeds.
        let empty_file = dir.path().join("empty.seq");
        std::fs::write(&empty_file, b"").unwrap();
        let ok_fq = preflight_inputs(&[empty_file, fq_only], 5, 0).unwrap();
        assert_eq!(ok_fq.total_records, 1);
        assert_eq!(ok_fq.spss_archive_profile, "reads");

        let fa_with_empty = dir.path().join("with_empty.fna");
        std::fs::write(&fa_with_empty, b">empty\n>c2\nACGTACGT\n").unwrap();
        let ok_fa = preflight_inputs(&[fa_with_empty], 5, 0).unwrap();
        assert_eq!(ok_fa.total_records, 2);
        assert_eq!(ok_fa.total_bases, 8);
    }

    #[test]
    fn nthash64_pins_exact_fwd_rev_and_canonical_outputs() {
        assert_eq!(final_mix64(0x1234_5678_9abc_def0), 0x9629_f58e_8ec5_b906);

        // Fixed 12-base made-up sequence at k = 5 (8 windows, wrapping ring buffer
        // twice and exercising both fwd < rev and rev < fwd canonical choices)
        // under the 33/31-bit split rotation (period 1,023).
        let seq = [b"ACGTT".as_slice(), b"ACGCA", b"GT"].concat();
        let expected: [(u64, u64, u64); 8] = [
            (
                0x6ad8_1616_0fc4_ef51,
                0xf7e9_c9ef_aa17_2e9c,
                0x6c57_514c_d597_b8c1,
            ),
            (
                0x83b3_9e28_c0f5_7ea5,
                0x09f2_5ac5_b19f_e89a,
                0x30c7_f272_5476_9350,
            ),
            (
                0x6de2_844b_a2cc_973f,
                0x21c2_5b7e_3094_de87,
                0xff94_247e_6331_6002,
            ),
            (
                0x91b3_e4ae_952f_7bea,
                0x25a3_f1b2_49d9_5a79,
                0xb707_f2dc_8798_370c,
            ),
            (
                0x3cc3_bb68_4976_7f6a,
                0xe50c_6cae_7b34_b5b2,
                0x8d52_394c_5c20_f3ac,
            ),
            (
                0x4e82_3d79_df52_1313,
                0xe904_9383_9b45_2c3a,
                0x99a3_f55d_7645_26a6,
            ),
            (
                0x6eca_0c20_8ede_e2a8,
                0xbc14_12e4_0931_98ac,
                0x5a96_d354_9e25_1d51,
            ),
            (
                0x4cb8_ae0a_149b_d832,
                0xa7ed_321b_dca5_ae11,
                0xda41_79a0_3ddf_7292,
            ),
        ];

        let mut nth = NtHash64::new(5);
        let mut win_idx = 0usize;
        let mut saw_fwd_min = false;
        let mut saw_rev_min = false;
        for &b in &seq {
            let c = CODE[b as usize];
            if let Some(h) = nth.push(c) {
                let (want_fwd, want_rev, want_h) = expected[win_idx];
                // Independent naive non-rolling split-rotation sum over the window.
                let win = &seq[win_idx..win_idx + 5];
                let mut naive_fwd = 0u64;
                let mut naive_rev = 0u64;
                for (i, &wb) in win.iter().enumerate() {
                    let wc = CODE[wb as usize];
                    naive_fwd ^= srol_n(BASE_SEED[wc as usize], (5 - 1 - i) as u32);
                    naive_rev ^= srol_n(rc_seed(wc), i as u32);
                }
                let naive_h = final_mix64(naive_fwd.min(naive_rev));
                assert_eq!(naive_fwd, want_fwd, "window {win_idx} naive fwd mismatch");
                assert_eq!(naive_rev, want_rev, "window {win_idx} naive rev mismatch");
                assert_eq!(naive_h, want_h, "window {win_idx} naive hash mismatch");

                assert_eq!(nth.fwd, want_fwd, "window {win_idx} fwd mismatch");
                assert_eq!(nth.rev, want_rev, "window {win_idx} rev mismatch");
                assert_eq!(h, want_h, "window {win_idx} canonical hash mismatch");
                if want_fwd < want_rev {
                    saw_fwd_min = true;
                } else {
                    saw_rev_min = true;
                }
                win_idx += 1;
            }
        }
        assert_eq!(win_idx, expected.len());
        assert!(saw_fwd_min && saw_rev_min);
    }

    #[test]
    fn nthash64_k64_repeats_of_length_1_2_and_4_produce_distinct_canonical_hashes() {
        use std::collections::{BTreeMap, HashSet};

        const BASES: [u8; 4] = *b"ACGT";
        let rc_of = |s: &[u8]| -> Vec<u8> {
            s.iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    _ => unreachable!(),
                })
                .collect()
        };

        // Enumerate all 64-mers formed by repeating every 1-mer (4), 2-mer (16),
        // and 4-mer (256) to length 64, grouped by exact canonical 64-mer string.
        let mut canon_groups: BTreeMap<Vec<u8>, Vec<Vec<u8>>> = BTreeMap::new();
        for period in [1usize, 2, 4] {
            let total = 1usize << (2 * period);
            let reps = 64 / period;
            for idx in 0..total {
                let mut unit = Vec::with_capacity(period);
                let mut x = idx;
                for _ in 0..period {
                    unit.push(BASES[x & 3]);
                    x >>= 2;
                }
                let seq: Vec<u8> = unit.repeat(reps);
                assert_eq!(seq.len(), 64);
                let rc = rc_of(&seq);
                let canon = if seq <= rc { seq.clone() } else { rc };
                let members = canon_groups.entry(canon).or_default();
                if !members.contains(&seq) {
                    members.push(seq);
                }
            }
        }
        assert_eq!(
            canon_groups.len(),
            136,
            "expected exactly 136 distinct canonical periodic 64-mers"
        );

        let fresh_hash = |seq: &[u8]| -> (u64, u64) {
            let mut nth = NtHash64::new(64);
            let mut last = None;
            for &b in seq {
                last = nth.push(CODE[b as usize]);
            }
            (nth.fwd.min(nth.rev), last.expect("64-mer emits one hash"))
        };

        // Concatenate all 136 canonical 64-mers to verify rolling equivalence at k = 64.
        let canon_list: Vec<Vec<u8>> = canon_groups.keys().cloned().collect();
        let mut stream = Vec::with_capacity(canon_list.len() * 64);
        for s in &canon_list {
            stream.extend_from_slice(s);
        }
        let mut rolling = NtHash64::new(64);
        let mut stream_hashes = Vec::with_capacity(stream.len() - 63);
        rolling.for_each_hash(&stream, None, 0, |h| stream_hashes.push(h));
        assert_eq!(stream_hashes.len(), stream.len() - 63);

        let mut seen_hashes: HashSet<u64> = HashSet::with_capacity(136);
        for (idx, (canon, members)) in canon_groups.iter().enumerate() {
            let (_, h_canon) = fresh_hash(canon);
            let rc_canon = rc_of(canon);
            let (_, h_rc) = fresh_hash(&rc_canon);
            assert_eq!(
                h_canon, h_rc,
                "k=64 strand invariance failed for periodic repeat index {idx}"
            );
            for member in members {
                let (_, h_mem) = fresh_hash(member);
                assert_eq!(
                    h_mem, h_canon,
                    "k=64 canonical member mismatch for repeat index {idx}"
                );
            }
            assert_eq!(
                stream_hashes[idx * 64],
                h_canon,
                "k=64 rolling hash diverged from fresh hash at repeat index {idx}"
            );
            assert!(
                seen_hashes.insert(h_canon),
                "k=64 canonical hash collision among periodic repeats at index {idx}"
            );
        }
        assert_eq!(seen_hashes.len(), 136);

        // Explicitly verify key low-complexity repeats have distinct non-zero
        // raw fwd.min(rev) values and distinct canonical hashes.
        let spotlight = [
            "AT".repeat(32),
            "CG".repeat(32),
            "AC".repeat(32),
            "AG".repeat(32),
            "ACGT".repeat(16),
        ];
        let mut spotlight_raw: HashSet<u64> = HashSet::with_capacity(spotlight.len());
        let mut spotlight_hash: HashSet<u64> = HashSet::with_capacity(spotlight.len());
        for s in &spotlight {
            let (raw_min, h) = fresh_hash(s.as_bytes());
            assert_ne!(raw_min, 0, "spotlight repeat must have non-zero raw hash");
            assert!(
                spotlight_raw.insert(raw_min),
                "spotlight repeats must have distinct raw fwd.min(rev)"
            );
            assert!(
                spotlight_hash.insert(h),
                "spotlight repeats must have distinct canonical hashes"
            );
        }
        assert_eq!(spotlight_raw.len(), 5);
        assert_eq!(spotlight_hash.len(), 5);
    }

    #[test]
    fn hll14_linear_counting_switch_between_24576_and_40960() {
        let m = HyperLogLog14::M as f64;

        // 1) F0 = 32,000 sits strictly inside (1.5 * M = 24,576, 2.5 * M = 40,960],
        //    so HyperLogLog14 MUST return LinearCounting, not raw HLL.
        let mut hll_mid = HyperLogLog14::new();
        for i in 0u64..32_000 {
            hll_mid.add(final_mix64(i));
        }
        let mut sum_mid = 0.0f64;
        let mut zeros_mid = 0usize;
        for &r in &hll_mid.regs {
            if r == 0 {
                zeros_mid += 1;
            }
            sum_mid += 2.0f64.powi(-(r as i32));
        }
        let raw_mid = HyperLogLog14::ALPHA * m * m / sum_mid;
        let lc_mid = m * (m / zeros_mid as f64).ln();
        assert!(
            raw_mid > 24_576.0 && raw_mid <= 40_960.0,
            "expected raw_mid in (24576, 40960], got {raw_mid}"
        );
        assert!(zeros_mid > 0);
        assert!(
            (raw_mid - lc_mid).abs() > 100.0,
            "expected raw ({raw_mid}) and lc ({lc_mid}) to differ clearly"
        );
        assert!(
            (hll_mid.estimate() - lc_mid).abs() < 1e-9,
            "expected LinearCounting {lc_mid}, got {} (raw={raw_mid})",
            hll_mid.estimate()
        );

        // 2) F0 = 60,000 pushes raw > 2.5 * M = 40,960 while zeros > 0 still holds,
        //    so HyperLogLog14 MUST switch to raw HLL, not LinearCounting.
        let mut hll_high = HyperLogLog14::new();
        for i in 0u64..60_000 {
            hll_high.add(final_mix64(i));
        }
        let mut sum_high = 0.0f64;
        let mut zeros_high = 0usize;
        for &r in &hll_high.regs {
            if r == 0 {
                zeros_high += 1;
            }
            sum_high += 2.0f64.powi(-(r as i32));
        }
        let raw_high = HyperLogLog14::ALPHA * m * m / sum_high;
        let lc_high = m * (m / zeros_high as f64).ln();
        assert!(
            raw_high > 40_960.0,
            "expected raw_high > 40960, got {raw_high}"
        );
        assert!(zeros_high > 0);
        assert!((raw_high - lc_high).abs() > 100.0);
        assert!(
            (hll_high.estimate() - raw_high).abs() < 1e-9,
            "expected raw HLL {raw_high}, got {} (lc={lc_high})",
            hll_high.estimate()
        );
    }

    #[test]
    fn adaptive_freq_sketch_pins_65536_cap_and_shift_transition() {
        assert_eq!(AdaptiveFreqSketch::DEFAULT_MAX_ENTRIES, 65_536);

        let mut sk = AdaptiveFreqSketch::new();
        for i in 0u64..65_536 {
            sk.add(final_mix64(i));
        }
        assert_eq!(sk.shift, 0);
        assert_eq!(sk.counts.len(), 65_536);
        let (f0, f1, f2, peak, exact) = sk.summary();
        assert_eq!((f0, f1, f2, peak, exact), (65_536, 65_536, 0, 1, true));

        // The 65,537-th distinct key triggers subsample_shift 0 -> 1.
        sk.add(final_mix64(65_536));
        assert_eq!(sk.shift, 1);
        assert!(sk.counts.len() <= 65_536);
        assert!(sk.counts.keys().all(|&h| (h >> 63) == 0));
        assert!(!sk.summary().4);
    }

    #[test]
    fn adaptive_freq_sketch_breaks_peak_ties_to_smallest_count() {
        // Test 20 distinct tied (c_low, c_high) pairs in both insertion orders
        // so hash-map order cannot mask missing Reverse(c) tie-breaking.
        for idx in 0u32..20 {
            let c_low = 2 + (idx % 5);
            let c_high = c_low + 3 + (idx / 5);
            let mut sk = AdaptiveFreqSketch::new();

            // Add 20 singletons (must not override counts >= 2).
            for s in 0u64..20 {
                sk.add(final_mix64(((idx as u64) << 32) | (1_000 + s)));
            }

            let order = if idx % 2 == 0 {
                [(c_low, 0u64), (c_high, 100u64)]
            } else {
                [(c_high, 100u64), (c_low, 0u64)]
            };
            for (count, base) in order {
                for j in 0u64..8 {
                    let h = final_mix64(((idx as u64) << 32) | (base + j));
                    for _ in 0..count {
                        sk.add(h);
                    }
                }
            }

            let (_, _, _, peak, exact) = sk.summary();
            assert!(exact);
            assert_eq!(
                peak, c_low,
                "tied counts ({c_low}, {c_high}) idx={idx} must pick smallest count {c_low}, got {peak}"
            );
        }
    }
}
