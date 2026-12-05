//! Pure-Rust k-mer counting engine, key primitives, verified binary formats,
//! 2-bit SPSS simplitig archives, rolling-hash preflight estimation, streaming
//! set algebra, matrix export capped at 4,096 tables, and modality-verified
//! core-panel dosage extraction (`grm kcount`).
//!
//! Submodules:
//! - [`key`]: dual-width canonical k-mer spaces (`u64` for `k = 5..=32`,
//!   `u128` for `k = 33..=64`) with branchless O(1) SWAR reverse complement
//!   and invertible `2k`-bit mixers.
//! - [`mod@format`]: verified Golomb-Rice sorted-key table (`.grk`,
//!   `GRMKGR1\0`), counted table (`.ktab`, `GRMKTB1\0`), per-sequence count
//!   profile (`.prof.bin`, `GRMPRF1\0`), and `.kset` v1 (`GRMKSET1`) unified
//!   reader.
//! - [`superkmer`]: memory-budgeted spilling parallel minimizer-bucketed super-k-mer
//!   counter (`grm kcount count`) with `u32` counts capped at `2^32 - 1`,
//!   exact histograms and QC metrics, and indexed parallel `.prof.bin` writing.
//! - [`spss`]: checked 2-bit Spectrum-Preserving String Set greedy simplitig
//!   archive (`.spss`, `GRMSPS1\0`) with 32-byte SHA-256 header/body digest
//!   and `fnv64` verification.
//! - [`preflight`]: single-pass 2-bit rolling canonical k-mer hash feeding a
//!   16 KiB HyperLogLog (`p = 14`) and a 65,536-entry adaptive prefix-sample
//!   frequency sketch.
//! - [`ops`]: streaming bucket-by-bucket set algebra (`union`, `intersect`,
//!   `diff`, `symdiff`) and `matrix-export` capped at 4,096 tables (`pa`,
//!   `counts`, `dosage`, `sparse`, `dense`).
//! - [`dosage`]: modality-verified core-panel depth normalization (`D_core`),
//!   target/plasmid dosage extraction, and training-fold core-panel
//!   construction.

pub mod dosage;
pub mod format;
pub mod key;
pub mod ops;
pub mod preflight;
pub mod spss;
pub mod superkmer;

use crate::confine;
use crate::fnv::Fnv;
use crate::kcount::dosage::{
    CorePanel, CorePanelBuildConfig, DosageConfig, InputType, TargetPanel,
    build_training_fold_core_panel, extract_sample_dosage, load_qc_metrics,
};
use crate::kcount::format::{
    AnyTableReader, DEFAULT_SAMPLE_NAME, InputModality, MAGIC_PROF1, MAX_COUNT, TableFormat,
    convert_to_gr, convert_to_ktab, convert_to_v1, detect_format, hex_bytes, read_grk_header,
    read_ktab_header, read_profile_header, read_profiles_verified,
};
use crate::kcount::key::{KmerKey, MAX_K, MAX_K_U64, MIN_K};
use crate::kcount::ops::{
    MatrixExportConfig, MatrixLayout, MatrixMode, SetOp, SetOpConfig, export_matrix, run_set_op,
};
use crate::kcount::preflight::{PreflightOptions, preflight_inputs_with_options};
use crate::kcount::spss::{
    MAGIC_SPSS1, archive_auto, expand_to_gr, expand_to_kset_v1, expand_to_ktab,
    read_spss_header_from_file, refuse_archive_output_same_as_input, verify_spss_from_file,
};
use crate::kcount::superkmer::{CountConfig, InputTypeChoice, count_inputs};
use crate::kset::{BUCKETS, KsetReader};
use crate::matrix::{REVIEWED_COLUMNS, ensure_reviewed};
use anyhow::{Context, Result, bail, ensure};
use clap::builder::RangedU64ValueParser;
use clap::{Args, Subcommand, ValueEnum};
use ring::digest::{Context as Sha256Context, SHA256};
use serde::Serialize;
use std::fs::{self, File};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

/// CLI arguments for `grm kcount`.
#[derive(Args, Debug)]
pub struct KcountArgs {
    #[command(subcommand)]
    pub command: KcountCommand,
}

#[derive(Subcommand, Debug)]
pub enum KcountCommand {
    /// Count canonical k-mers (`k = 5..=64`) from plain or `.gz` FASTA/FASTQ
    /// using minimizer-bucketed 2-bit super-k-mers and `u32` counts capped at
    /// `2^32 - 1`.
    Count {
        /// One or more FASTA/FASTQ files (plain or `.gz`).
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// K-mer length (`5..=64`).
        #[arg(
            long,
            default_value_t = 31,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k: usize,
        /// Sample name stored in output headers (defaults to `"sample"` so
        /// input file names are never copied into output headers).
        #[arg(long)]
        name: Option<String>,
        /// Input modality (`auto`, `reads`, or `assembly`). `auto` detects
        /// FASTQ as `reads` and FASTA as `assembly`; an explicit value errors
        /// when the input records disagree with it.
        #[arg(long, value_enum, default_value_t = InputTypeArg::Auto)]
        input_type: InputTypeArg,
        /// Primary output table path (`.ktab`, or `.grk` with `--presence-only`).
        #[arg(long)]
        out: PathBuf,
        /// Optional Golomb-Rice presence-only sidecar output (`.grk`).
        #[arg(long)]
        gr_kset_out: Option<PathBuf>,
        /// Optional abundance histogram JSON output (`.hist.json`).
        #[arg(long)]
        hist_out: Option<PathBuf>,
        /// Optional full summary, digests, sketch, and QC JSON output.
        #[arg(long)]
        meta_out: Option<PathBuf>,
        /// Optional per-sequence k-mer count profile (`.prof.bin`).
        #[arg(long)]
        profile_out: Option<PathBuf>,
        /// Retain original FASTA/FASTQ record IDs in `.prof.bin` instead of
        /// anonymized sequential labels (`r000001`, `r000002`, ...).
        #[arg(long)]
        keep_record_ids: bool,
        /// Minimum exact k-mer count to retain (`1` for assemblies, `>= 3` for raw reads).
        #[arg(long, default_value_t = 1)]
        min_count: u32,
        /// Optional upper count ceiling (`<= 2^32 - 1`).
        #[arg(long)]
        max_count: Option<u32>,
        /// Allow counts exceeding `2^32 - 1` (`4,294,967,295`) to clamp at
        /// `u32::MAX` and record `saturated_counts` instead of failing.
        #[arg(long)]
        allow_saturation: bool,
        /// Phred base-quality floor for FASTQ inputs; bases below break windows like `N`.
        #[arg(long, default_value_t = 0)]
        min_qual: u8,
        /// Bottom-`s` MinHash sketch size.
        #[arg(long, default_value_t = 1000)]
        sketch_size: usize,
        /// Target working-memory budget in MiB for chunked partitioning, merge,
        /// and spilling.
        #[arg(long, default_value_t = 512)]
        max_memory_mb: usize,
        /// Power-of-2 minimizer partition count (`16..=1024`).
        #[arg(long, default_value_t = 256)]
        partitions: usize,
        /// Optional minimizer length override (`1 <= m <= min(k, 31)`).
        #[arg(long)]
        minimizer_len: Option<usize>,
        /// Write presence-only Golomb-Rice `.grk` table instead of counted `.ktab`.
        #[arg(long)]
        presence_only: bool,
        /// Optional temporary directory for spilled partitions and shards.
        #[arg(long)]
        tmp_dir: Option<PathBuf>,
    },
    /// Pack a `.kset` v1, `.grk`, `.ktab`, or FASTA/FASTQ file into a checked
    /// 2-bit Spectrum-Preserving String Set archive (`.spss`, `GRMSPS1\0`).
    /// Refuses counted `.ktab` inputs unless `--drop-counts` is passed, and
    /// refuses legacy `.kset` v1 (`GRMKSET1`, no checksum) inputs unless
    /// `--allow-unchecked-kset` is passed (because `.kset` v1 carries no
    /// checksum, a flipped gap byte that still leaves decoded keys sorted,
    /// canonical, and in their bucket passes that check).
    Archive {
        /// Input `.kset` v1, `.grk`, `.ktab`, or FASTA/FASTQ file (plain or `.gz`).
        #[arg(long)]
        input: PathBuf,
        /// Output `.spss` archive path; extension must be `.spss`.
        #[arg(long)]
        out: PathBuf,
        /// K-mer length (`5..=64`; defaults to `31` for FASTA/FASTQ, validated
        /// against table `k` when supplied for table inputs).
        #[arg(
            long,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k: Option<usize>,
        /// Sample name written into the `.spss` header (defaults to `"sample"`
        /// so input file names are never copied into output headers).
        #[arg(long)]
        name: Option<String>,
        /// Input modality recorded in the `.spss` header (`unknown`,
        /// `assembly`, or `reads`; preserves source modality when omitted for
        /// `.grk`/`.ktab` inputs, defaults to `unknown` otherwise).
        #[arg(long, value_enum)]
        modality: Option<InputModalityArg>,
        /// Explicitly accept discarding k-mer counts when archiving a counted
        /// `.ktab` table (required if any count exceeds 1 or table is counted).
        #[arg(long)]
        drop_counts: bool,
        /// Explicitly accept archiving a legacy `.kset` v1 (`GRMKSET1`) table,
        /// which carries no header checksum, validating every decoded key;
        /// because `.kset` v1 carries no checksum, a flipped gap byte that
        /// still leaves decoded keys sorted, canonical, and in their bucket
        /// passes this check.
        #[arg(long)]
        allow_unchecked_kset: bool,
    },
    /// Expand a verified `.spss` (`GRMSPS1\0`) archive to `.kset` v1
    /// (`GRMKSET1`, `k <= 32`), `.grk` (`GRMKGR1\0`), or presence-only `.ktab`
    /// (`GRMKTB1\0`, all counts set to 1), checking SHA-256 and `fnv64`.
    Expand {
        /// Input `.spss` archive path.
        #[arg(long)]
        input: PathBuf,
        /// Output `.kset`, `.grk`, or `.ktab` path; extension must match the
        /// target format.
        #[arg(long)]
        out: PathBuf,
        /// Target format (`kset-v1`, `grk`, or `ktab`; inferred from `--out`
        /// extension when omitted).
        #[arg(long, value_enum)]
        format: Option<ExpandTargetArg>,
    },
    /// Single-pass streaming preflight estimating `F0`, `f1`, `f2+`, peak
    /// coverage, GC fraction, and modality-calibrated `.kset`/`.grk`/`.spss`
    /// disk sizes without sorting (16 KiB HLL registers + 65,536-entry
    /// subsampled frequency table, distinct from process RSS).
    Preflight {
        /// One or more FASTA/FASTQ files (plain or `.gz`).
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// K-mer length (`5..=64`).
        #[arg(
            long,
            default_value_t = 31,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k: usize,
        /// Phred base-quality floor for FASTQ inputs; bases strictly below
        /// break k-mer windows like `N`.
        #[arg(long, default_value_t = 0)]
        min_qual: u8,
        /// Sample label recorded in the JSON report (defaults to `"sample"` so
        /// input file paths and filename stems never leak into output JSON).
        #[arg(long)]
        name: Option<String>,
        /// Optional input modality override (`unknown` auto-detects `assembly`
        /// vs `reads` for `.spss` size estimation).
        #[arg(long, value_enum, default_value_t = InputModalityArg::Unknown)]
        modality: InputModalityArg,
        /// Optional JSON output path (prints to stdout when omitted).
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Inspect metadata, bucket statistics, sketch prefixes, or verified
    /// SHA-256 and key digests for `.kset` v1, `.grk`, `.ktab`, `.spss`, or
    /// `.prof.bin` files.
    Inspect {
        /// File to inspect.
        #[arg(long)]
        input: PathBuf,
        /// Optional bottom-`s` MinHash sketch prefix length to include
        /// (tables only; refused on `.prof.bin`).
        #[arg(long)]
        sketch: Option<usize>,
        /// Recompute stored header SHA-256 digests and decode every bucket,
        /// simplitig, or sequence record.
        #[arg(long)]
        verify: bool,
        /// Optional JSON output path (prints to stdout when omitted).
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Convert between `.kset` v1 (`GRMKSET1`), `.grk` (`GRMKGR1`), and
    /// `.ktab` (`GRMKTB1`) tables, refusing output extension mismatches.
    ConvertV1 {
        /// Source table (`.kset` v1, `.grk`, or `.ktab`).
        #[arg(long)]
        input: PathBuf,
        /// Output table path; extension must match the format written
        /// (`.grk`, `.ktab`, or `.kset`).
        #[arg(long)]
        out: PathBuf,
        /// Target conversion direction (`to-gr`, `to-ktab`, or `to-v1`). When
        /// omitted: from `.kset` v1, selects `to-ktab` for a `.ktab` `--out`
        /// extension and `to-gr` otherwise; from `.grk` or `.ktab`, defaults
        /// to `to-v1`.
        #[arg(long, value_enum)]
        direction: Option<ConvertDirectionArg>,
        /// Sample name written into the output header (defaults to `"sample"`
        /// so input file names are never copied into output headers).
        #[arg(long)]
        name: Option<String>,
        /// Input modality recorded in `.grk`/`.ktab` headers (`unknown`,
        /// `assembly`, or `reads`; preserves source modality when omitted for
        /// `.grk`/`.ktab` inputs, defaults to `unknown` for `.kset` v1).
        #[arg(long, value_enum)]
        modality: Option<InputModalityArg>,
    },
    /// Streaming bucket-by-bucket set algebra (`union`, `intersect`, `diff`,
    /// `symdiff`) across 2 to 4,096 `.kset` v1, `.grk`, or `.ktab` tables.
    /// Refuses legacy `.kset` v1 (`GRMKSET1`, no header checksum) inputs
    /// unless `--allow-unchecked-kset` is passed (validating every decoded
    /// key; because `.kset` v1 carries no checksum, a flipped gap byte that
    /// still leaves decoded keys sorted, canonical, and in their bucket
    /// passes this check).
    Op {
        #[command(subcommand)]
        action: OpCommand,
    },
    /// Stream a sparse or dense feature matrix (`pa`, `counts`, or `dosage`)
    /// capped at 4,096 tables (1 to 4,096 inputs), defaulting column names to
    /// `"s000001"`.. Refuses legacy `.kset` v1 (`GRMKSET1`, no header
    /// checksum) inputs unless `--allow-unchecked-kset` is passed (validating
    /// every decoded key; because `.kset` v1 carries no checksum, a flipped
    /// gap byte that still leaves decoded keys sorted, canonical, and in
    /// their bucket passes this check).
    MatrixExport {
        /// One to 4,096 input tables (`.kset` v1, `.grk`, or `.ktab`; `--mode
        /// dosage` requires verified counted `.ktab` tables matching the core
        /// panel modality).
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// Output directory receiving `features.tsv`, `matrix.tsv`,
        /// `missing_mask.tsv`, and `manifest.json`.
        #[arg(long)]
        out_dir: PathBuf,
        /// Feature value encoding (`pa`, `counts`, or `dosage`).
        #[arg(long, value_enum, default_value_t = MatrixModeArg::Pa)]
        mode: MatrixModeArg,
        /// Matrix output layout (`sparse` or `dense`).
        #[arg(long, alias = "format", value_enum, default_value_t = MatrixLayoutArg::Sparse)]
        layout: MatrixLayoutArg,
        /// Minimum number of samples carrying a k-mer (`>= 1`).
        #[arg(long, default_value_t = 1)]
        min_support: usize,
        /// Optional maximum number of samples carrying a k-mer.
        #[arg(long)]
        max_support: Option<usize>,
        /// Optional minimum sample prevalence fraction in `[0.0, 1.0]`.
        #[arg(long)]
        min_prevalence: Option<f64>,
        /// Optional maximum sample prevalence fraction in `[0.0, 1.0]`.
        #[arg(long)]
        max_prevalence: Option<f64>,
        /// Optional explicit sample column names (one per input, comma- or
        /// flag-separated; defaults to `"s000001"`, `"s000002"`, ... so input
        /// file names are never copied into outputs; values containing control
        /// characters are refused).
        #[arg(long, value_delimiter = ',')]
        sample_names: Vec<String>,
        /// Core k-mer panel JSON with canonical `panel_sha256` (required for
        /// `--mode dosage`; when supplied in any mode, a panel whose `fold_id`
        /// contains control characters is refused).
        #[arg(long)]
        core_panel: Option<PathBuf>,
        /// Optional input modality assertion (`reads` or `assembly`) checked
        /// alongside each table's stored `.ktab` header modality.
        #[arg(long, value_enum)]
        input_type: Option<DosageInputTypeArg>,
        /// Optional fold identifier verified against `panel.fold_id` in `--mode
        /// dosage` (values containing control characters are refused in every
        /// mode).
        #[arg(long)]
        expected_fold_id: Option<String>,
        /// Minimum count required for a core k-mer to count as detected in
        /// `--mode dosage`.
        #[arg(long, default_value_t = 1)]
        min_count: u32,
        /// Minimum median core depth `D_core` required in `--mode dosage`.
        #[arg(long, default_value_t = 10.0)]
        min_core_depth: f64,
        /// Minimum fraction of core k-mers detected in `--mode dosage`.
        #[arg(long, default_value_t = 0.80)]
        min_core_breadth: f64,
        /// Explicitly accept legacy `.kset` v1 (`GRMKSET1`) inputs, which
        /// carry no header checksum, validating every decoded key; because
        /// `.kset` v1 carries no checksum, a flipped gap byte that still
        /// leaves decoded keys sorted, canonical, and in their bucket passes
        /// this check.
        #[arg(long)]
        allow_unchecked_kset: bool,
    },
    /// Build a single-copy core k-mer panel JSON with canonical `panel_sha256`
    /// from 1 to 4,096 training-fold tables (caller must exclude held-out test
    /// genomes). `--input-type reads` requires counted `.ktab` tables and
    /// computes baseline depth over solid k-mers (`count >= 2`).
    BuildCorePanel {
        /// One to 4,096 training-fold tables (counted `.ktab` for `reads`;
        /// `.ktab` or `.grk` for `assembly`).
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// K-mer length (`5..=64`), validated against every input table.
        #[arg(
            long,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k: usize,
        /// Input modality (`reads` or `assembly`), validated against every
        /// input table header.
        #[arg(long, value_enum)]
        input_type: DosageInputTypeArg,
        /// Minimum fraction of training tables carrying a k-mer (`(0, 1]`).
        #[arg(long, default_value_t = 0.95)]
        min_prevalence: f64,
        /// Maximum ratio of a k-mer's count to its training table's median
        /// depth (`>= 1.0`); k-mers exceeding this in any training table are
        /// excluded.
        #[arg(long, default_value_t = 1.5)]
        max_copy_factor: f64,
        /// Maximum number of core k-mers to retain in the panel.
        #[arg(long, default_value_t = 10_000)]
        max_kmers: usize,
        /// Optional fold identifier recorded in the panel metadata (must not
        /// contain control characters).
        #[arg(long)]
        fold_id: Option<String>,
        /// Optional output core panel JSON path (prints to stdout when
        /// omitted).
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Modality-verified `D_core` depth normalization and target/plasmid
    /// dosage extraction from a verified counted `.ktab` table.
    Dosage {
        /// Counted `.ktab` (`GRMKTB1\0`) file for the sample.
        #[arg(long)]
        table: PathBuf,
        /// Single-copy core k-mer panel JSON with mandatory `panel_sha256`
        /// (a panel whose `fold_id` contains control characters is refused).
        #[arg(long)]
        core_panel: PathBuf,
        /// Sample label written into the JSON report (defaults to `"sample"`
        /// so input file paths are never copied into outputs; must not contain
        /// control characters).
        #[arg(long)]
        name: Option<String>,
        /// Optional input modality assertion (`reads` or `assembly`); when
        /// set, both this flag and the `.ktab` header's stored modality must
        /// match `panel.input_type`.
        #[arg(long, value_enum)]
        input_type: Option<DosageInputTypeArg>,
        /// Optional fold identifier verified against `panel.fold_id` (must not
        /// contain control characters).
        #[arg(long)]
        expected_fold_id: Option<String>,
        /// Optional target/plasmid k-mer panel JSON (target names must not
        /// contain control characters).
        #[arg(long)]
        targets: Option<PathBuf>,
        /// Optional QC JSON: a bare object of QC fields, or a wrapper
        /// `{"qc": {...}}`. Accepted QC keys: `total_reads`, `total_bases`,
        /// `valid_bases`, `masked_bases`, `gc_fraction`,
        /// `usable_read_len_median`, `usable_read_len_mean`,
        /// `usable_read_len_p10`, `usable_read_len_p90`, `n50`,
        /// `singleton_fraction`, and the ignored `is_fastq` and
        /// `min_qual_applied`. A wrapper may also carry the ignored top-level
        /// keys `sample`, `k`, `key_width_bits`, `modality`, `min_count`,
        /// `max_count`, `distinct_retained`, `max_count_retained`,
        /// `saturated_counts`, `presence_only`, `spilled_to_disk`,
        /// `partitions`, `minimizer_len`, `fnv64`, `keys_sha256`,
        /// `counts_sha256`, `sketch_hex`, and `histogram`; a count-summary
        /// file with extra keys is refused. A `null` value in one of the 11 QC
        /// fields is refused, a missing field is allowed, and a key written
        /// twice in one object is refused. When omitted, every QC field
        /// serializes as JSON `null`.
        #[arg(long)]
        qc_json: Option<PathBuf>,
        /// Minimum count required for a k-mer to count as detected.
        #[arg(long, default_value_t = 1)]
        min_count: u32,
        /// Minimum median core depth `D_core` required for valid dosage calls.
        #[arg(long, default_value_t = 10.0)]
        min_core_depth: f64,
        /// Minimum fraction of core k-mers detected for valid dosage calls.
        #[arg(long, default_value_t = 0.80)]
        min_core_breadth: f64,
        /// Optional JSON output path (prints to stdout when omitted).
        #[arg(long)]
        out: Option<PathBuf>,
    },
}

#[derive(Subcommand, Debug)]
pub enum OpCommand {
    /// Union of 2 to 4,096 tables (summing counts with checked `u64`
    /// arithmetic; capped at `2^32 - 1` only under `--allow-saturation`).
    Union {
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// Output table path (`.ktab`, or `.grk` with `--presence-only`).
        #[arg(long)]
        out: PathBuf,
        /// Sample name written into the output header (defaults to `"sample"`;
        /// must not contain control characters).
        #[arg(long)]
        name: Option<String>,
        /// Write presence-only `.grk` output instead of counted `.ktab`.
        #[arg(long)]
        presence_only: bool,
        /// Clamp summed counts exceeding `2^32 - 1` to `2^32 - 1` and record
        /// saturation in the `.ktab` header and JSON summary instead of
        /// failing.
        #[arg(long)]
        allow_saturation: bool,
        /// Explicitly accept legacy `.kset` v1 (`GRMKSET1`) inputs, which
        /// carry no header checksum, validating every decoded key; because
        /// `.kset` v1 carries no checksum, a flipped gap byte that still
        /// leaves decoded keys sorted, canonical, and in their bucket passes
        /// this check.
        #[arg(long)]
        allow_unchecked_kset: bool,
    },
    /// Intersection of 2 to 4,096 tables (minimum count across inputs).
    Intersect {
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// Output table path (`.ktab`, or `.grk` with `--presence-only`).
        #[arg(long)]
        out: PathBuf,
        /// Sample name written into the output header (defaults to `"sample"`;
        /// must not contain control characters).
        #[arg(long)]
        name: Option<String>,
        /// Write presence-only `.grk` output instead of counted `.ktab`.
        #[arg(long)]
        presence_only: bool,
        /// Explicitly accept legacy `.kset` v1 (`GRMKSET1`) inputs, which
        /// carry no header checksum, validating every decoded key; because
        /// `.kset` v1 carries no checksum, a flipped gap byte that still
        /// leaves decoded keys sorted, canonical, and in their bucket passes
        /// this check.
        #[arg(long)]
        allow_unchecked_kset: bool,
    },
    /// Set difference: keys in input 0 absent from all subsequent inputs.
    Diff {
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// Output table path (`.ktab`, or `.grk` with `--presence-only`).
        #[arg(long)]
        out: PathBuf,
        /// Sample name written into the output header (defaults to `"sample"`;
        /// must not contain control characters).
        #[arg(long)]
        name: Option<String>,
        /// Write presence-only `.grk` output instead of counted `.ktab`.
        #[arg(long)]
        presence_only: bool,
        /// Explicitly accept legacy `.kset` v1 (`GRMKSET1`) inputs, which
        /// carry no header checksum, validating every decoded key; because
        /// `.kset` v1 carries no checksum, a flipped gap byte that still
        /// leaves decoded keys sorted, canonical, and in their bucket passes
        /// this check.
        #[arg(long)]
        allow_unchecked_kset: bool,
    },
    /// Symmetric difference: keys present in an odd number of inputs (counts
    /// summed with checked `u64` arithmetic; capped at `2^32 - 1` only under
    /// `--allow-saturation`).
    Symdiff {
        #[arg(long, required = true)]
        input: Vec<PathBuf>,
        /// Output table path (`.ktab`, or `.grk` with `--presence-only`).
        #[arg(long)]
        out: PathBuf,
        /// Sample name written into the output header (defaults to `"sample"`;
        /// must not contain control characters).
        #[arg(long)]
        name: Option<String>,
        /// Write presence-only `.grk` output instead of counted `.ktab`.
        #[arg(long)]
        presence_only: bool,
        /// Clamp summed counts exceeding `2^32 - 1` to `2^32 - 1` and record
        /// saturation in the `.ktab` header and JSON summary instead of
        /// failing.
        #[arg(long)]
        allow_saturation: bool,
        /// Explicitly accept legacy `.kset` v1 (`GRMKSET1`) inputs, which
        /// carry no header checksum, validating every decoded key; because
        /// `.kset` v1 carries no checksum, a flipped gap byte that still
        /// leaves decoded keys sorted, canonical, and in their bucket passes
        /// this check.
        #[arg(long)]
        allow_unchecked_kset: bool,
    },
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum MatrixModeArg {
    Pa,
    Counts,
    Dosage,
}

impl From<MatrixModeArg> for MatrixMode {
    fn from(v: MatrixModeArg) -> Self {
        match v {
            MatrixModeArg::Pa => MatrixMode::Pa,
            MatrixModeArg::Counts => MatrixMode::Counts,
            MatrixModeArg::Dosage => MatrixMode::Dosage,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum DosageInputTypeArg {
    Reads,
    Assembly,
}

impl From<DosageInputTypeArg> for InputType {
    fn from(v: DosageInputTypeArg) -> Self {
        match v {
            DosageInputTypeArg::Reads => InputType::Reads,
            DosageInputTypeArg::Assembly => InputType::Assembly,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum MatrixLayoutArg {
    Sparse,
    Dense,
}

impl From<MatrixLayoutArg> for MatrixLayout {
    fn from(v: MatrixLayoutArg) -> Self {
        match v {
            MatrixLayoutArg::Sparse => MatrixLayout::Sparse,
            MatrixLayoutArg::Dense => MatrixLayout::Dense,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum ExpandTargetArg {
    KsetV1,
    Grk,
    Ktab,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum InputTypeArg {
    Auto,
    Reads,
    Assembly,
}

impl From<InputTypeArg> for InputTypeChoice {
    fn from(v: InputTypeArg) -> Self {
        match v {
            InputTypeArg::Auto => InputTypeChoice::Auto,
            InputTypeArg::Reads => InputTypeChoice::Reads,
            InputTypeArg::Assembly => InputTypeChoice::Assembly,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum ConvertDirectionArg {
    ToGr,
    ToKtab,
    ToV1,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum InputModalityArg {
    Unknown,
    Assembly,
    Reads,
}

impl From<InputModalityArg> for InputModality {
    fn from(v: InputModalityArg) -> Self {
        match v {
            InputModalityArg::Unknown => InputModality::Unknown,
            InputModalityArg::Assembly => InputModality::Assembly,
            InputModalityArg::Reads => InputModality::Reads,
        }
    }
}

#[derive(Serialize)]
struct InspectReport {
    format: String,
    file_bytes: u64,
    k: usize,
    sample: Option<String>,
    modality: Option<InputModality>,
    n_kmers: Option<u64>,
    bytes_per_kmer: Option<f64>,
    n_simplitigs: Option<u64>,
    total_bases: Option<u64>,
    n_sequences: Option<usize>,
    presence_only: Option<bool>,
    max_count_observed: Option<u32>,
    saturated_counts: Option<u64>,
    verified: bool,
    header_sha256: Option<String>,
    fnv64: Option<String>,
    keys_sha256: Option<String>,
    sketch_hex: Option<Vec<String>>,
}

#[derive(Serialize)]
struct ConvertReport {
    format: &'static str,
    k: usize,
    sample: String,
    modality: Option<InputModality>,
    n_kmers: u64,
    output_bytes: u64,
    counts_dropped: bool,
}

#[cfg(unix)]
fn file_dev_ino(meta: &fs::Metadata) -> (u64, u64) {
    use std::os::unix::fs::MetadataExt;
    (meta.dev(), meta.ino())
}

#[cfg(unix)]
fn parent_dir_dev_ino_and_name(path: &Path) -> Option<((u64, u64), std::ffi::OsString)> {
    let name = path.file_name()?.to_os_string();
    let parent = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    let meta = fs::metadata(parent).ok()?;
    Some((file_dev_ino(&meta), name))
}

#[cfg(unix)]
fn ids_match(
    cand_target: Option<(u64, u64)>,
    cand_link: Option<(u64, u64)>,
    cand_parent_name: Option<((u64, u64), &std::ffi::OsStr)>,
    inp_target: Option<(u64, u64)>,
    inp_link: Option<(u64, u64)>,
    inp_parent_name: Option<((u64, u64), &std::ffi::OsStr)>,
) -> bool {
    let same_target = cand_target.is_some() && cand_target == inp_target;
    let same_link = cand_link.is_some() && (cand_link == inp_link || cand_link == inp_target);
    let same_entry = cand_parent_name.is_some() && cand_parent_name == inp_parent_name;
    same_target || same_link || same_entry
}

/// Refuses writing `out` (or its temporary `<out>.part` path) when it resolves
/// to the same file as any input by device and inode (or resolved parent
/// directory device/inode and file name), preventing in-place overwrite or
/// deletion of an input file.
pub(crate) fn refuse_output_same_as_inputs(inputs: &[&Path], out: &Path) -> Result<()> {
    let part = confine::suffixed(out, ".part");
    let candidates: [(&str, &Path); 2] = [("output", out), ("temporary .part output", &part)];

    #[cfg(unix)]
    {
        struct InputId<'a> {
            path: &'a Path,
            target_id: Option<(u64, u64)>,
            link_id: Option<(u64, u64)>,
            parent_name: Option<((u64, u64), std::ffi::OsString)>,
        }

        let input_ids: Vec<InputId<'_>> = inputs
            .iter()
            .map(|&inp| InputId {
                path: inp,
                target_id: fs::metadata(inp).ok().map(|m| file_dev_ino(&m)),
                link_id: fs::symlink_metadata(inp).ok().map(|m| file_dev_ino(&m)),
                parent_name: parent_dir_dev_ino_and_name(inp),
            })
            .collect();

        for (label, cand) in candidates {
            let cand_target = fs::metadata(cand).ok().map(|m| file_dev_ino(&m));
            let cand_link = fs::symlink_metadata(cand).ok().map(|m| file_dev_ino(&m));
            let cand_parent_name = parent_dir_dev_ino_and_name(cand);

            for inp in &input_ids {
                if ids_match(
                    cand_target,
                    cand_link,
                    cand_parent_name
                        .as_ref()
                        .map(|(id, name)| (*id, name.as_os_str())),
                    inp.target_id,
                    inp.link_id,
                    inp.parent_name
                        .as_ref()
                        .map(|(id, name)| (*id, name.as_os_str())),
                ) {
                    bail!(
                        "refusing to write {label} {} because it is the same file as input {}",
                        cand.display(),
                        inp.path.display()
                    );
                }
            }
        }
        Ok(())
    }

    #[cfg(not(unix))]
    {
        let norm_inputs: Vec<(&Path, Option<PathBuf>)> = inputs
            .iter()
            .map(|&inp| (inp, fs::canonicalize(inp).ok()))
            .collect();
        for (label, cand) in candidates {
            let cand_canon = fs::canonicalize(cand).ok();
            for (inp, inp_canon) in &norm_inputs {
                if cand == *inp || (cand_canon.is_some() && cand_canon == *inp_canon) {
                    bail!(
                        "refusing to write {label} {} because it is the same file as input {}",
                        cand.display(),
                        inp.display()
                    );
                }
            }
        }
        Ok(())
    }
}

/// Returns all 65 Unicode control characters: ASCII C0 (`U+0000..=U+001F`),
/// ASCII DEL (`U+007F`), and Unicode C1 (`U+0080..=U+009F`).
#[cfg(test)]
pub(crate) fn all_65_control_chars() -> Vec<char> {
    let chars: Vec<char> = (0x00u8..=0x1fu8)
        .map(char::from)
        .chain(std::iter::once('\x7f'))
        .chain((0x0080u32..=0x009fu32).map(|cp| char::from_u32(cp).unwrap()))
        .collect();
    assert_eq!(chars.len(), 65, "expected exact 65 control characters");
    assert!(
        chars.iter().all(|c| c.is_control()),
        "every entry in all_65_control_chars must satisfy char::is_control()"
    );
    chars
}

/// Refuses any control character (`char::is_control`), covering all ASCII C0
/// controls (`0x00..=0x1f`, including `\0`, `\t`, `\n`, `\r`, ESC), ASCII DEL
/// (`0x7f`), and Unicode C1 controls (`U+0080..=U+009F`).
pub(crate) fn ensure_no_control_chars(label: &str, value: &str) -> Result<()> {
    ensure!(
        !value.chars().any(char::is_control),
        "{label} {value:?} must not contain control characters"
    );
    Ok(())
}

/// Writes `val` as pretty-printed JSON atomically via `<path>.part` and rename,
/// creating missing parent directories when needed.
pub fn write_json_atomic<T: Serialize>(path: &Path, val: &T) -> Result<()> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let mut bytes = serde_json::to_vec_pretty(val)?;
    bytes.push(b'\n');
    confine::write_atomic(path, &bytes, false)
}

/// Entry point wired from `Command::Kcount` in `src/main.rs`.
pub fn run_cli(args: KcountArgs) -> Result<()> {
    match args.command {
        KcountCommand::Count {
            input,
            k,
            name,
            input_type,
            out,
            gr_kset_out,
            hist_out,
            meta_out,
            profile_out,
            keep_record_ids,
            min_count,
            max_count,
            allow_saturation,
            min_qual,
            sketch_size,
            max_memory_mb,
            partitions,
            minimizer_len,
            presence_only,
            tmp_dir,
        } => {
            let sample_name = name.unwrap_or_else(|| DEFAULT_SAMPLE_NAME.to_string());
            let cfg = CountConfig {
                k,
                sample_name,
                input_type: input_type.into(),
                min_count,
                max_count,
                allow_saturation,
                min_qual,
                sketch_size,
                max_memory_mb,
                partitions,
                minimizer_len,
                presence_only_out: presence_only,
                keep_record_ids,
                out_path: out,
                gr_kset_out,
                hist_out,
                meta_out,
                profile_out,
                tmp_dir,
            };
            let summary = count_inputs(&input, &cfg)?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
        KcountCommand::Archive {
            input,
            out,
            k,
            name,
            modality,
            drop_counts,
            allow_unchecked_kset,
        } => {
            refuse_archive_output_same_as_input(&input, &out)?;
            let sample_name = name.as_deref().unwrap_or(DEFAULT_SAMPLE_NAME);
            let modality_override = modality.map(InputModality::from);
            let summary = archive_auto(
                &input,
                &out,
                k,
                sample_name,
                modality_override,
                drop_counts,
                allow_unchecked_kset,
            )?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
        KcountCommand::Expand { input, out, format } => {
            refuse_output_same_as_inputs(&[&input], &out)?;
            let target = format.unwrap_or_else(|| infer_expand_target(&out));
            let summary = match target {
                ExpandTargetArg::KsetV1 => expand_to_kset_v1(&input, &out)?,
                ExpandTargetArg::Grk => expand_to_gr(&input, &out)?,
                ExpandTargetArg::Ktab => expand_to_ktab(&input, &out)?,
            };
            println!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
        KcountCommand::Preflight {
            input,
            k,
            min_qual,
            name,
            modality,
            out,
        } => {
            if let Some(out_path) = out.as_deref() {
                let created_dirs = if let Some(parent) = out_path.parent()
                    && !parent.as_os_str().is_empty()
                {
                    spss::create_missing_parents(parent)?
                } else {
                    Vec::new()
                };
                let input_refs: Vec<&Path> = input.iter().map(PathBuf::as_path).collect();
                let check = refuse_output_same_as_inputs(&input_refs, out_path);
                spss::remove_created_dirs(&created_dirs);
                check?;
            }
            let opts = PreflightOptions {
                sample: name.unwrap_or_else(|| DEFAULT_SAMPLE_NAME.to_string()),
                k,
                min_qual,
                modality: modality.into(),
            };
            let report = preflight_inputs_with_options(&input, &opts)?;
            emit_json(&report, out.as_deref())
        }
        KcountCommand::Inspect {
            input,
            sketch,
            verify,
            out,
        } => {
            let report = inspect_file(&input, sketch, verify)?;
            emit_json(&report, out.as_deref())
        }
        KcountCommand::ConvertV1 {
            input,
            out,
            direction,
            name,
            modality,
        } => {
            let fmt = detect_format(&input)?;
            let dir = direction.unwrap_or_else(|| infer_direction(fmt, &out));
            let sample_name = name.as_deref().unwrap_or(DEFAULT_SAMPLE_NAME);
            let modality_override = modality.map(InputModality::from);
            let outcome = match dir {
                ConvertDirectionArg::ToGr => {
                    convert_to_gr(&input, &out, sample_name, modality_override)?
                }
                ConvertDirectionArg::ToKtab => {
                    convert_to_ktab(&input, &out, sample_name, modality_override)?
                }
                ConvertDirectionArg::ToV1 => convert_to_v1(&input, &out, sample_name)?,
            };
            let output_bytes = fs::metadata(&out)?.len();
            let report = ConvertReport {
                format: outcome.format.magic_label(),
                k: outcome.k,
                sample: outcome.sample,
                modality: outcome.modality,
                n_kmers: outcome.n_kmers,
                output_bytes,
                counts_dropped: outcome.counts_dropped,
            };
            println!("{}", serde_json::to_string_pretty(&report)?);
            Ok(())
        }
        KcountCommand::Op { action } => {
            let (op, input, out, name, presence_only, allow_saturation, allow_unchecked_kset) =
                match action {
                    OpCommand::Union {
                        input,
                        out,
                        name,
                        presence_only,
                        allow_saturation,
                        allow_unchecked_kset,
                    } => (
                        SetOp::Union,
                        input,
                        out,
                        name,
                        presence_only,
                        allow_saturation,
                        allow_unchecked_kset,
                    ),
                    OpCommand::Intersect {
                        input,
                        out,
                        name,
                        presence_only,
                        allow_unchecked_kset,
                    } => (
                        SetOp::Intersect,
                        input,
                        out,
                        name,
                        presence_only,
                        false,
                        allow_unchecked_kset,
                    ),
                    OpCommand::Diff {
                        input,
                        out,
                        name,
                        presence_only,
                        allow_unchecked_kset,
                    } => (
                        SetOp::Diff,
                        input,
                        out,
                        name,
                        presence_only,
                        false,
                        allow_unchecked_kset,
                    ),
                    OpCommand::Symdiff {
                        input,
                        out,
                        name,
                        presence_only,
                        allow_saturation,
                        allow_unchecked_kset,
                    } => (
                        SetOp::SymDiff,
                        input,
                        out,
                        name,
                        presence_only,
                        allow_saturation,
                        allow_unchecked_kset,
                    ),
                };
            let cfg = SetOpConfig {
                sample_name: name.unwrap_or_else(|| DEFAULT_SAMPLE_NAME.to_string()),
                presence_only_out: presence_only,
                allow_saturation,
                allow_unchecked_kset,
            };
            let summary = run_set_op(op, &input, &out, &cfg)?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
        KcountCommand::MatrixExport {
            input,
            out_dir,
            mode,
            layout,
            min_support,
            max_support,
            min_prevalence,
            max_prevalence,
            sample_names,
            core_panel,
            input_type,
            expected_fold_id,
            min_count,
            min_core_depth,
            min_core_breadth,
            allow_unchecked_kset,
        } => {
            ensure!(!input.is_empty(), "matrix-export requires at least 1 input");
            ensure_reviewed(input.len(), REVIEWED_COLUMNS)?;
            let names = if sample_names.is_empty() {
                None
            } else {
                Some(sample_names)
            };
            let panel = match &core_panel {
                Some(p) => Some(CorePanel::load(p)?),
                None => None,
            };
            let cfg = MatrixExportConfig {
                mode: mode.into(),
                layout: layout.into(),
                min_support,
                max_support,
                min_prevalence,
                max_prevalence,
                sample_names: names,
                core_panel: panel,
                dosage: DosageConfig {
                    sample_name: DEFAULT_SAMPLE_NAME.to_string(),
                    expected_input_type: input_type.map(InputType::from),
                    expected_fold_id,
                    min_count,
                    min_core_depth,
                    min_core_breadth,
                },
                allow_unchecked_kset,
            };
            let manifest = export_matrix(&input, &out_dir, &cfg)?;
            println!("{}", serde_json::to_string_pretty(&manifest)?);
            Ok(())
        }
        KcountCommand::BuildCorePanel {
            input,
            k,
            input_type,
            min_prevalence,
            max_copy_factor,
            max_kmers,
            fold_id,
            out,
        } => {
            let cfg = CorePanelBuildConfig {
                k,
                input_type: input_type.into(),
                min_prevalence,
                max_copy_factor,
                max_kmers,
                fold_id,
            };
            let panel = build_training_fold_core_panel(&input, &cfg)?;
            emit_json(&panel, out.as_deref())
        }
        KcountCommand::Dosage {
            table,
            core_panel,
            name,
            input_type,
            expected_fold_id,
            targets,
            qc_json,
            min_count,
            min_core_depth,
            min_core_breadth,
            out,
        } => {
            let panel = CorePanel::load(&core_panel)?;
            let tp = match &targets {
                Some(p) => Some(TargetPanel::load(p)?),
                None => None,
            };
            let qc = match &qc_json {
                Some(p) => Some(load_qc_metrics(p)?),
                None => None,
            };
            let cfg = DosageConfig {
                sample_name: name.unwrap_or_else(|| DEFAULT_SAMPLE_NAME.to_string()),
                expected_input_type: input_type.map(InputType::from),
                expected_fold_id,
                min_count,
                min_core_depth,
                min_core_breadth,
            };
            let report = extract_sample_dosage(&table, &panel, tp.as_ref(), qc.as_ref(), &cfg)?;
            emit_json(&report, out.as_deref())
        }
    }
}

fn infer_expand_target(out: &Path) -> ExpandTargetArg {
    match out.extension().and_then(|s| s.to_str()) {
        Some("grk") => ExpandTargetArg::Grk,
        Some("ktab") => ExpandTargetArg::Ktab,
        _ => ExpandTargetArg::KsetV1,
    }
}

fn infer_direction(src_format: TableFormat, out: &Path) -> ConvertDirectionArg {
    match src_format {
        TableFormat::KsetV1 => match out.extension().and_then(|s| s.to_str()) {
            Some("ktab") => ConvertDirectionArg::ToKtab,
            _ => ConvertDirectionArg::ToGr,
        },
        TableFormat::GrKset | TableFormat::Ktab => ConvertDirectionArg::ToV1,
    }
}

fn emit_json<T: Serialize>(val: &T, out: Option<&Path>) -> Result<()> {
    if let Some(p) = out {
        write_json_atomic(p, val)
    } else {
        println!("{}", serde_json::to_string_pretty(val)?);
        Ok(())
    }
}

fn inspect_file(path: &Path, sketch: Option<usize>, verify: bool) -> Result<InspectReport> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut magic = [0u8; 8];
    let mut n_read = 0usize;
    while n_read < magic.len() {
        let got = file
            .read_at(&mut magic[n_read..], n_read as u64)
            .with_context(|| format!("read magic of {}", path.display()))?;
        if got == 0 {
            break;
        }
        n_read += got;
    }

    if n_read == 8 && &magic == MAGIC_SPSS1 {
        if verify || sketch.is_some() {
            let res = verify_spss_from_file(path, file, sketch)?;
            let h = res.header;
            let file_bytes = h.archive_bytes;
            let bpk = if h.n_kmers == 0 {
                0.0
            } else {
                file_bytes as f64 / h.n_kmers as f64
            };
            return Ok(InspectReport {
                format: "spss-archive (GRMSPS1)".to_string(),
                file_bytes,
                k: h.k,
                sample: Some(h.name),
                modality: Some(h.modality),
                n_kmers: Some(h.n_kmers),
                bytes_per_kmer: Some(bpk),
                n_simplitigs: Some(h.n_simplitigs),
                total_bases: Some(h.total_bases),
                n_sequences: None,
                presence_only: Some(true),
                max_count_observed: Some(if h.n_kmers == 0 { 0 } else { 1 }),
                saturated_counts: None,
                verified: verify,
                header_sha256: Some(hex_bytes(&h.digest_sha256)),
                fnv64: verify.then(|| format!("{:016x}", h.fnv64_digest)),
                keys_sha256: verify.then_some(res.keys_sha256),
                sketch_hex: res.sketch_hex,
            });
        }
        let h = read_spss_header_from_file(path, &file)?;
        let file_bytes = h.archive_bytes;
        let bpk = if h.n_kmers == 0 {
            0.0
        } else {
            file_bytes as f64 / h.n_kmers as f64
        };
        return Ok(InspectReport {
            format: "spss-archive (GRMSPS1)".to_string(),
            file_bytes,
            k: h.k,
            sample: Some(h.name),
            modality: Some(h.modality),
            n_kmers: Some(h.n_kmers),
            bytes_per_kmer: Some(bpk),
            n_simplitigs: Some(h.n_simplitigs),
            total_bases: Some(h.total_bases),
            n_sequences: None,
            presence_only: Some(true),
            max_count_observed: Some(if h.n_kmers == 0 { 0 } else { 1 }),
            saturated_counts: None,
            verified: false,
            header_sha256: Some(hex_bytes(&h.digest_sha256)),
            fnv64: None,
            keys_sha256: None,
            sketch_hex: None,
        });
    }

    let file_bytes = file
        .metadata()
        .with_context(|| format!("stat {}", path.display()))?
        .len();
    drop(file);

    if n_read == 8 && &magic == MAGIC_PROF1 {
        ensure!(
            sketch.is_none(),
            "--sketch is not supported for .prof.bin profile files"
        );
        if verify {
            let (hdr, profs) = read_profiles_verified(path)?;
            let total_bases = profs
                .iter()
                .try_fold(0u64, |acc, p| acc.checked_add(p.seq_len))
                .context("profile total_bases overflow")?;
            let max_obs = profs
                .iter()
                .flat_map(|p| p.counts.iter().copied())
                .max()
                .unwrap_or(0);
            return Ok(InspectReport {
                format: "profile (GRMPRF1)".to_string(),
                file_bytes,
                k: hdr.k,
                sample: None,
                modality: Some(hdr.modality),
                n_kmers: None,
                bytes_per_kmer: None,
                n_simplitigs: None,
                total_bases: Some(total_bases),
                n_sequences: Some(profs.len()),
                presence_only: None,
                max_count_observed: Some(max_obs),
                saturated_counts: Some(hdr.saturated_counts),
                verified: true,
                header_sha256: Some(hex_bytes(&hdr.digest_sha256)),
                fnv64: None,
                keys_sha256: None,
                sketch_hex: None,
            });
        }
        let hdr = read_profile_header(path)?;
        let n_seq = usize::try_from(hdr.n_sequences).context("profile n_sequences overflow")?;
        return Ok(InspectReport {
            format: "profile (GRMPRF1)".to_string(),
            file_bytes,
            k: hdr.k,
            sample: None,
            modality: Some(hdr.modality),
            n_kmers: None,
            bytes_per_kmer: None,
            n_simplitigs: None,
            total_bases: Some(hdr.total_bases),
            n_sequences: Some(n_seq),
            presence_only: None,
            max_count_observed: Some(hdr.max_count_observed),
            saturated_counts: Some(hdr.saturated_counts),
            verified: false,
            header_sha256: Some(hex_bytes(&hdr.digest_sha256)),
            fnv64: None,
            keys_sha256: None,
            sketch_hex: None,
        });
    }

    struct TableMeta {
        format: TableFormat,
        k: usize,
        sample: String,
        modality: Option<InputModality>,
        n_kmers: u64,
        ktab_counts: Option<(bool, u32, u64)>,
        digest_sha256: Option<[u8; 32]>,
    }

    let (meta, reader) = if !verify && sketch.is_none() {
        let meta = match detect_format(path)? {
            TableFormat::KsetV1 => {
                let r = KsetReader::open(path)?;
                TableMeta {
                    format: TableFormat::KsetV1,
                    k: r.k,
                    sample: r.name,
                    modality: None,
                    n_kmers: r.n_kmers,
                    ktab_counts: None,
                    digest_sha256: None,
                }
            }
            TableFormat::GrKset => {
                let h = read_grk_header(path)?;
                TableMeta {
                    format: TableFormat::GrKset,
                    k: h.k,
                    sample: h.name,
                    modality: Some(h.modality),
                    n_kmers: h.n_kmers,
                    ktab_counts: None,
                    digest_sha256: Some(h.digest_sha256),
                }
            }
            TableFormat::Ktab => {
                let h = read_ktab_header(path)?;
                TableMeta {
                    format: TableFormat::Ktab,
                    k: h.k,
                    sample: h.name,
                    modality: Some(h.modality),
                    n_kmers: h.n_kmers,
                    ktab_counts: Some((h.presence_only, h.max_count_observed, h.saturated_counts)),
                    digest_sha256: Some(h.digest_sha256),
                }
            }
        };
        (meta, None)
    } else {
        let reader = AnyTableReader::open(path)?;
        #[cfg(test)]
        run_after_table_open_hook(path);
        let ktab_counts = match &reader {
            AnyTableReader::V1(_) | AnyTableReader::Gr(_) => None,
            AnyTableReader::Tab(r) => {
                Some((r.presence_only, r.max_count_observed, r.saturated_counts))
            }
        };
        let meta = TableMeta {
            format: reader.format(),
            k: reader.k(),
            sample: reader.name().to_string(),
            modality: reader.modality(),
            n_kmers: reader.n_kmers(),
            ktab_counts,
            digest_sha256: reader.digest_sha256(),
        };
        (meta, Some(reader))
    };

    let file_bytes = reader
        .as_ref()
        .and_then(|r| r.file_len())
        .unwrap_or(file_bytes);
    let fmt_str = match meta.format {
        TableFormat::KsetV1 => "kset-v1 (GRMKSET1)",
        TableFormat::GrKset => "gr-kset (GRMKGR1)",
        TableFormat::Ktab => "ktab (GRMKTB1)",
    };
    let n_kmers = meta.n_kmers;
    let (presence_only, max_obs, saturated_counts) = match meta.ktab_counts {
        None => (Some(true), Some(if n_kmers == 0 { 0 } else { 1 }), None),
        Some((po, max_c, sat)) => (Some(po), Some(max_c), Some(sat)),
    };
    let bpk = if n_kmers == 0 {
        0.0
    } else {
        file_bytes as f64 / n_kmers as f64
    };
    let sketch_hex = match (sketch, reader.as_ref()) {
        (Some(s), Some(reader)) => {
            if reader.k() <= MAX_K_U64 {
                Some(
                    reader
                        .sketch::<u64>(s)?
                        .into_iter()
                        .map(|v| v.to_hex())
                        .collect(),
                )
            } else {
                Some(
                    reader
                        .sketch::<u128>(s)?
                        .into_iter()
                        .map(|v| v.to_hex())
                        .collect(),
                )
            }
        }
        _ => None,
    };
    let (verified, fnv64, keys_sha256) = if verify {
        let reader = reader.as_ref().context("verified reader missing")?;
        let digest_matched = reader.verify_integrity()?;
        let (f, s) = if reader.k() <= MAX_K_U64 {
            verify_table_digests::<u64>(reader)?
        } else {
            verify_table_digests::<u128>(reader)?
        };
        #[cfg(test)]
        run_after_table_decode_hook(path);
        reader.verify_digest_slot_and_len()?;
        (digest_matched, Some(f), Some(s))
    } else {
        (false, None, None)
    };
    Ok(InspectReport {
        format: fmt_str.to_string(),
        file_bytes,
        k: meta.k,
        sample: Some(meta.sample),
        modality: meta.modality,
        n_kmers: Some(n_kmers),
        bytes_per_kmer: Some(bpk),
        n_simplitigs: None,
        total_bases: None,
        n_sequences: None,
        presence_only,
        max_count_observed: max_obs,
        saturated_counts,
        verified,
        header_sha256: meta.digest_sha256.map(|d| hex_bytes(&d)),
        fnv64,
        keys_sha256,
        sketch_hex,
    })
}

fn verify_table_digests<K: KmerKey>(reader: &AnyTableReader) -> Result<(String, String)> {
    let mut fnv = Fnv::new();
    let mut sha = Sha256Context::new(&SHA256);
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut keys = Vec::new();
    let mut counts = Vec::new();
    let mut observed_max = 0u32;
    let mut at_cap = 0u64;
    for b in 0..BUCKETS {
        keys.clear();
        counts.clear();
        reader.read_bucket::<K>(b, &mut kbuf, &mut cbuf, &mut keys, &mut counts)?;
        if keys.len() != counts.len() {
            bail!("bucket {b} key/count length mismatch");
        }
        if let Some(&m) = counts.iter().max() {
            observed_max = observed_max.max(m);
        }
        at_cap = at_cap
            .checked_add(counts.iter().filter(|&&c| c == MAX_COUNT).count() as u64)
            .context("saturated_counts overflow")?;
        for &key in &keys {
            key.with_le_bytes(|b| {
                fnv.bytes(b);
                sha.update(b);
            });
        }
    }
    if let AnyTableReader::Tab(r) = reader {
        ensure!(
            observed_max == r.max_count_observed,
            "ktab header max_count_observed ({}) != decoded max ({observed_max})",
            r.max_count_observed
        );
        ensure!(
            r.saturated_counts <= at_cap,
            "ktab header saturated_counts ({}) exceeds decoded counts at u32::MAX ({at_cap})",
            r.saturated_counts
        );
    }
    Ok((fnv.hex(), hex_bytes(sha.finish().as_ref())))
}

#[cfg(test)]
type TableOpenHookFn = Box<dyn FnMut(&Path)>;

#[cfg(test)]
std::thread_local! {
    static AFTER_TABLE_OPEN_HOOK: std::cell::RefCell<Option<TableOpenHookFn>> =
        std::cell::RefCell::new(None);
}

#[cfg(test)]
fn run_after_table_open_hook(path: &Path) {
    AFTER_TABLE_OPEN_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path);
        }
    });
}

#[cfg(test)]
struct TableOpenHookGuard;

#[cfg(test)]
impl Drop for TableOpenHookGuard {
    fn drop(&mut self) {
        AFTER_TABLE_OPEN_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_after_table_open_hook<F: FnMut(&Path) + 'static>(hook: F) -> TableOpenHookGuard {
    AFTER_TABLE_OPEN_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    TableOpenHookGuard
}

#[cfg(test)]
std::thread_local! {
    static AFTER_TABLE_DECODE_HOOK: std::cell::RefCell<Option<TableOpenHookFn>> =
        std::cell::RefCell::new(None);
}

#[cfg(test)]
fn run_after_table_decode_hook(path: &Path) {
    AFTER_TABLE_DECODE_HOOK.with(|slot| {
        if let Some(f) = slot.borrow_mut().as_mut() {
            f(path);
        }
    });
}

#[cfg(test)]
struct TableDecodeHookGuard;

#[cfg(test)]
impl Drop for TableDecodeHookGuard {
    fn drop(&mut self) {
        AFTER_TABLE_DECODE_HOOK.with(|slot| {
            *slot.borrow_mut() = None;
        });
    }
}

#[cfg(test)]
fn set_after_table_decode_hook<F: FnMut(&Path) + 'static>(hook: F) -> TableDecodeHookGuard {
    AFTER_TABLE_DECODE_HOOK.with(|slot| {
        *slot.borrow_mut() = Some(Box::new(hook));
    });
    TableDecodeHookGuard
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kcount::format::{
        SequenceProfile, read_profiles, set_after_profile_open_hook, write_gr_kset, write_ktab,
        write_profiles,
    };
    use std::fs::OpenOptions;

    fn xor_byte_in_place(path: &Path, offset: u64, mask: u8) {
        let f = OpenOptions::new()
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

    #[test]
    fn profile_post_open_chunk_mutation_rejected_on_all_paths() {
        let dir = tempfile::tempdir().unwrap();
        // Construct a 3-chunk .prof.bin (body > 131,072 bytes) whose alternating
        // counts [20, 10, 20, 10, ...] encode as [0x14, 0x00, 0x13, 0x00, ...]
        // below max_count_observed = 500. XORing any 0x14 byte with 0x02 yields
        // 0x16 (+11 instead of +10), shifting later counts to [21, 11, ...] while
        // preserving run lengths, position count, total_bases, and max = 500 so
        // only the post-open per-chunk SHA-256 check detects the mutation.
        let n_pos = 90_000usize;
        let mut counts = Vec::with_capacity(n_pos);
        counts.push(500);
        counts.push(10);
        for i in 2..n_pos {
            counts.push(if i % 2 == 0 { 20 } else { 10 });
        }
        let profs = vec![SequenceProfile {
            name: "seq0".to_string(),
            seq_len: n_pos as u64,
            counts,
        }];
        let base_path = dir.path().join("three_chunk.prof.bin");
        write_profiles(&base_path, 31, &profs).unwrap();
        let raw = fs::read(&base_path).unwrap();
        assert!(
            raw.len() > 72 + 2 * 65_536,
            "expected 3-chunk profile body > 131072 bytes, got {}",
            raw.len() - 72
        );

        // Sanity: intact file succeeds on all three entry points.
        let (_, got_v) = read_profiles_verified(&base_path).unwrap();
        assert_eq!(got_v, profs);
        let (k_r, got_r) = read_profiles(&base_path).unwrap();
        assert_eq!(k_r, 31);
        assert_eq!(got_r, profs);
        let rep = inspect_file(&base_path, None, true).unwrap();
        assert!(rep.verified);
        assert_eq!(rep.max_count_observed, Some(500));

        // Locate one 0x14 delta byte inside each of chunks 0, 1, and 2:
        // body starts at file offset 72; record header is 4 + 4 + 24 = 32 bytes;
        // counts[0..2] take 6 bytes => alternating pattern starts at 72 + 38 = 110.
        let pattern_start = 72 + 32 + 6;
        let targets: [(usize, usize); 3] = [
            (0, pattern_start + 4 * 100),
            (1, pattern_start + 4 * 20_000),
            (2, pattern_start + 4 * 35_000),
        ];

        for (chunk_idx, file_off) in targets {
            let body_off = file_off - 72;
            assert_eq!(
                body_off / 65_536,
                chunk_idx,
                "offset {file_off} is not in chunk {chunk_idx}"
            );
            assert_eq!(
                raw[file_off], 0x14,
                "expected 0x14 delta byte at file offset {file_off}"
            );

            // 1) read_profiles_verified
            let p_ver = dir.path().join(format!("chunk{chunk_idx}_ver.prof.bin"));
            fs::write(&p_ver, &raw).unwrap();
            let err = {
                let mut flipped = false;
                let _guard = set_after_profile_open_hook(move |p| {
                    if !flipped {
                        flipped = true;
                        xor_byte_in_place(p, file_off as u64, 0x02);
                    }
                });
                read_profiles_verified(&p_ver).unwrap_err()
            };
            assert!(
                err.to_string()
                    .contains(&format!("chunk {chunk_idx} SHA-256")),
                "read_profiles_verified chunk {chunk_idx} unexpected err: {err}"
            );

            // 2) read_profiles
            let p_read = dir.path().join(format!("chunk{chunk_idx}_read.prof.bin"));
            fs::write(&p_read, &raw).unwrap();
            let err = {
                let mut flipped = false;
                let _guard = set_after_profile_open_hook(move |p| {
                    if !flipped {
                        flipped = true;
                        xor_byte_in_place(p, file_off as u64, 0x02);
                    }
                });
                read_profiles(&p_read).unwrap_err()
            };
            assert!(
                err.to_string()
                    .contains(&format!("chunk {chunk_idx} SHA-256")),
                "read_profiles chunk {chunk_idx} unexpected err: {err}"
            );

            // 3) inspect --verify (via inspect_file and run_cli)
            let p_insp = dir.path().join(format!("chunk{chunk_idx}_insp.prof.bin"));
            fs::write(&p_insp, &raw).unwrap();
            let out_json = dir.path().join(format!("chunk{chunk_idx}_insp.json"));
            let err = {
                let mut flipped = false;
                let _guard = set_after_profile_open_hook(move |p| {
                    if !flipped {
                        flipped = true;
                        xor_byte_in_place(p, file_off as u64, 0x02);
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p_insp,
                        sketch: None,
                        verify: true,
                        out: Some(out_json.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(
                err.to_string()
                    .contains(&format!("chunk {chunk_idx} SHA-256")),
                "inspect --verify chunk {chunk_idx} unexpected err: {err}"
            );
            assert!(
                !out_json.exists(),
                "inspect --verify must not write output JSON on chunk hash failure"
            );
        }
    }

    #[test]
    fn inspect_verify_rejects_post_open_digest_slot_mutation_on_grk_and_ktab() {
        let dir = tempfile::tempdir().unwrap();
        let keys: Vec<u64> = (0..16u64).map(|i| 100 + i * 17).collect();
        let entries: Vec<(u64, u32)> = keys
            .iter()
            .enumerate()
            .map(|(i, &k)| (k, (i + 1) as u32))
            .collect();

        let grk_base = dir.path().join("slot_base.grk");
        write_gr_kset(&grk_base, "sample", 31, InputModality::Assembly, &keys).unwrap();
        let grk_raw = fs::read(&grk_base).unwrap();
        assert!(inspect_file(&grk_base, None, true).unwrap().verified);

        for slot_byte in [40u64, 71u64] {
            let p = dir.path().join(format!("grk_slot_{slot_byte}.grk"));
            fs::write(&p, &grk_raw).unwrap();
            let out_json = dir.path().join(format!("grk_slot_{slot_byte}.json"));
            let err = {
                let mut flipped = false;
                let _guard = set_after_table_open_hook(move |path| {
                    if !flipped {
                        flipped = true;
                        xor_byte_in_place(path, slot_byte, 0x01);
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p,
                        sketch: None,
                        verify: true,
                        out: Some(out_json.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(
                err.to_string().contains("digest slot"),
                "grk slot byte {slot_byte} unexpected err: {err}"
            );
            assert!(!out_json.exists());
        }

        let ktab_base = dir.path().join("slot_base.ktab");
        write_ktab(
            &ktab_base,
            "sample",
            31,
            InputModality::Reads,
            1,
            0,
            &entries,
        )
        .unwrap();
        let ktab_raw = fs::read(&ktab_base).unwrap();
        assert!(inspect_file(&ktab_base, None, true).unwrap().verified);

        for slot_byte in [48u64, 79u64] {
            let p = dir.path().join(format!("ktab_slot_{slot_byte}.ktab"));
            fs::write(&p, &ktab_raw).unwrap();
            let out_json = dir.path().join(format!("ktab_slot_{slot_byte}.json"));
            let err = {
                let mut flipped = false;
                let _guard = set_after_table_open_hook(move |path| {
                    if !flipped {
                        flipped = true;
                        xor_byte_in_place(path, slot_byte, 0x01);
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p,
                        sketch: None,
                        verify: true,
                        out: Some(out_json.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(
                err.to_string().contains("digest slot"),
                "ktab slot byte {slot_byte} unexpected err: {err}"
            );
            assert!(!out_json.exists());
        }
    }

    #[test]
    fn profile_post_open_digest_slot_and_length_mutation_rejected_on_all_paths() {
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        let profs = vec![
            SequenceProfile {
                name: "seq_alpha".to_string(),
                seq_len: 120,
                counts: vec![1, 2, 2, 5, 10, 10, 10, 3, 1, 7],
            },
            SequenceProfile {
                name: "seq_beta".to_string(),
                seq_len: 40,
                counts: vec![4, 4, 4, 8],
            },
        ];
        let nonempty_base = dir.path().join("slot_nonempty.prof.bin");
        write_profiles(&nonempty_base, 31, &profs).unwrap();
        let nonempty_raw = fs::read(&nonempty_base).unwrap();

        let empty_base = dir.path().join("slot_empty.prof.bin");
        write_profiles(&empty_base, 31, &[]).unwrap();
        let empty_raw = fs::read(&empty_base).unwrap();
        assert_eq!(empty_raw.len(), 72);

        // Sanity: intact files pass all three entry points.
        for base in [&nonempty_base, &empty_base] {
            assert!(read_profiles_verified(base).is_ok());
            assert!(read_profiles(base).is_ok());
            assert!(inspect_file(base, None, true).unwrap().verified);
        }

        // 1) Mutating every byte (offsets 40..72) of the 32-byte digest slot
        //    after open must fail read_profiles_verified, read_profiles, and
        //    inspect --verify (both inspect_file and run_cli).
        for (label, raw) in [("nonempty", &nonempty_raw), ("empty", &empty_raw)] {
            for slot_off in 40u64..72u64 {
                // a) read_profiles_verified
                let p_ver = dir
                    .path()
                    .join(format!("{label}_slot_{slot_off}_ver.prof.bin"));
                fs::write(&p_ver, raw).unwrap();
                let err = {
                    let mut flipped = false;
                    let _guard = set_after_profile_open_hook(move |p| {
                        if !flipped {
                            flipped = true;
                            xor_byte_in_place(p, slot_off, 0x01);
                        }
                    });
                    read_profiles_verified(&p_ver).unwrap_err()
                };
                assert!(
                    err.to_string().contains("digest slot"),
                    "read_profiles_verified {label} slot {slot_off} unexpected err: {err}"
                );

                // b) read_profiles
                let p_read = dir
                    .path()
                    .join(format!("{label}_slot_{slot_off}_read.prof.bin"));
                fs::write(&p_read, raw).unwrap();
                let err = {
                    let mut flipped = false;
                    let _guard = set_after_profile_open_hook(move |p| {
                        if !flipped {
                            flipped = true;
                            xor_byte_in_place(p, slot_off, 0x01);
                        }
                    });
                    read_profiles(&p_read).unwrap_err()
                };
                assert!(
                    err.to_string().contains("digest slot"),
                    "read_profiles {label} slot {slot_off} unexpected err: {err}"
                );

                // c) inspect_file (--verify)
                let p_insp_fn = dir
                    .path()
                    .join(format!("{label}_slot_{slot_off}_inspfn.prof.bin"));
                fs::write(&p_insp_fn, raw).unwrap();
                let err = {
                    let mut flipped = false;
                    let _guard = set_after_profile_open_hook(move |p| {
                        if !flipped {
                            flipped = true;
                            xor_byte_in_place(p, slot_off, 0x01);
                        }
                    });
                    inspect_file(&p_insp_fn, None, true).err().unwrap()
                };
                assert!(
                    err.to_string().contains("digest slot"),
                    "inspect_file {label} slot {slot_off} unexpected err: {err}"
                );

                // d) run_cli inspect --verify writes no output file on failure
                let p_cli = dir
                    .path()
                    .join(format!("{label}_slot_{slot_off}_cli.prof.bin"));
                fs::write(&p_cli, raw).unwrap();
                let out_json = dir.path().join(format!("{label}_slot_{slot_off}_cli.json"));
                let err = {
                    let mut flipped = false;
                    let _guard = set_after_profile_open_hook(move |p| {
                        if !flipped {
                            flipped = true;
                            xor_byte_in_place(p, slot_off, 0x01);
                        }
                    });
                    run_cli(KcountArgs {
                        command: KcountCommand::Inspect {
                            input: p_cli,
                            sketch: None,
                            verify: true,
                            out: Some(out_json.clone()),
                        },
                    })
                    .unwrap_err()
                };
                assert!(
                    err.to_string().contains("digest slot"),
                    "run_cli {label} slot {slot_off} unexpected err: {err}"
                );
                assert!(!out_json.exists());
            }

            // 2) Growing the .prof.bin file by 1 byte after open must fail all three paths.
            let p_ver = dir.path().join(format!("{label}_grow_ver.prof.bin"));
            fs::write(&p_ver, raw).unwrap();
            let err = {
                let mut grew = false;
                let _guard = set_after_profile_open_hook(move |p| {
                    if !grew {
                        grew = true;
                        let mut f = OpenOptions::new().append(true).open(p).unwrap();
                        f.write_all(&[0x00]).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                read_profiles_verified(&p_ver).unwrap_err()
            };
            assert!(
                err.to_string().contains("file length changed"),
                "read_profiles_verified {label} grow unexpected err: {err}"
            );

            let p_read = dir.path().join(format!("{label}_grow_read.prof.bin"));
            fs::write(&p_read, raw).unwrap();
            let err = {
                let mut grew = false;
                let _guard = set_after_profile_open_hook(move |p| {
                    if !grew {
                        grew = true;
                        let mut f = OpenOptions::new().append(true).open(p).unwrap();
                        f.write_all(&[0x00]).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                read_profiles(&p_read).unwrap_err()
            };
            assert!(
                err.to_string().contains("file length changed"),
                "read_profiles {label} grow unexpected err: {err}"
            );

            let p_insp_fn = dir.path().join(format!("{label}_grow_inspfn.prof.bin"));
            fs::write(&p_insp_fn, raw).unwrap();
            let err = {
                let mut grew = false;
                let _guard = set_after_profile_open_hook(move |p| {
                    if !grew {
                        grew = true;
                        let mut f = OpenOptions::new().append(true).open(p).unwrap();
                        f.write_all(&[0x00]).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                inspect_file(&p_insp_fn, None, true).err().unwrap()
            };
            assert!(
                err.to_string().contains("file length changed"),
                "inspect_file {label} grow unexpected err: {err}"
            );

            let p_cli = dir.path().join(format!("{label}_grow_cli.prof.bin"));
            fs::write(&p_cli, raw).unwrap();
            let out_json = dir.path().join(format!("{label}_grow_cli.json"));
            let err = {
                let mut grew = false;
                let _guard = set_after_profile_open_hook(move |p| {
                    if !grew {
                        grew = true;
                        let mut f = OpenOptions::new().append(true).open(p).unwrap();
                        f.write_all(&[0x00]).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p_cli,
                        sketch: None,
                        verify: true,
                        out: Some(out_json.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(
                err.to_string().contains("file length changed"),
                "run_cli {label} grow unexpected err: {err}"
            );
            assert!(!out_json.exists());
        }

        // 3) Shrinking an empty .prof.bin by 1 byte after open must also fail
        //    with "file length changed" on all three paths.
        for path_kind in ["ver", "read", "insp"] {
            let p = dir
                .path()
                .join(format!("empty_shrink_{path_kind}.prof.bin"));
            fs::write(&p, &empty_raw).unwrap();
            let orig_len = empty_raw.len() as u64;
            let err = {
                let mut shrank = false;
                let _guard = set_after_profile_open_hook(move |path| {
                    if !shrank {
                        shrank = true;
                        let f = OpenOptions::new().write(true).open(path).unwrap();
                        f.set_len(orig_len - 1).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                match path_kind {
                    "ver" => read_profiles_verified(&p).unwrap_err(),
                    "read" => read_profiles(&p).unwrap_err(),
                    _ => inspect_file(&p, None, true).err().unwrap(),
                }
            };
            assert!(
                err.to_string().contains("file length changed"),
                "empty shrink ({path_kind}) unexpected err: {err}"
            );
        }
    }

    #[test]
    fn inspect_verify_rejects_post_decode_slot_and_length_mutation_on_grk_and_ktab() {
        use crate::kset::BUCKET_BITS;
        use std::io::Write;
        use std::sync::{
            Arc,
            atomic::{AtomicBool, Ordering},
        };

        let dir = tempfile::tempdir().unwrap();

        let b0_31 = u64::bucket_floor(0, 31, BUCKET_BITS);
        let b_last_31 = u64::bucket_floor(BUCKETS - 1, 31, BUCKET_BITS);
        let keys31: Vec<u64> = (0..8u64)
            .map(|i| b0_31 + 100 + i * 17)
            .chain((0..8u64).map(|i| b_last_31 + 100 + i * 17))
            .collect();
        let counted31: Vec<(u64, u32)> = keys31
            .iter()
            .enumerate()
            .map(|(i, &k)| (k, (i % 7 + 2) as u32))
            .collect();
        let presence31: Vec<(u64, u32)> = keys31.iter().map(|&k| (k, 1)).collect();

        let b0_61 = u128::bucket_floor(0, 61, BUCKET_BITS);
        let b_last_61 = u128::bucket_floor(BUCKETS - 1, 61, BUCKET_BITS);
        let keys61: Vec<u128> = (0..8u128)
            .map(|i| b0_61 + 100 + i * 17)
            .chain((0..8u128).map(|i| b_last_61 + 100 + i * 17))
            .collect();
        let counted61: Vec<(u128, u32)> = keys61
            .iter()
            .enumerate()
            .map(|(i, &k)| (k, (i % 7 + 2) as u32))
            .collect();
        let presence61: Vec<(u128, u32)> = keys61.iter().map(|&k| (k, 1)).collect();

        let grk31_p = dir.path().join("post_decode_k31.grk");
        write_gr_kset(&grk31_p, "sample", 31, InputModality::Assembly, &keys31).unwrap();
        let grk61_p = dir.path().join("post_decode_k61.grk");
        write_gr_kset(&grk61_p, "sample", 61, InputModality::Assembly, &keys61).unwrap();

        let ktab_c31_p = dir.path().join("post_decode_counted_k31.ktab");
        write_ktab(
            &ktab_c31_p,
            "sample",
            31,
            InputModality::Reads,
            1,
            0,
            &counted31,
        )
        .unwrap();
        let ktab_c61_p = dir.path().join("post_decode_counted_k61.ktab");
        write_ktab(
            &ktab_c61_p,
            "sample",
            61,
            InputModality::Reads,
            1,
            0,
            &counted61,
        )
        .unwrap();

        let ktab_p31_p = dir.path().join("post_decode_presence_k31.ktab");
        write_ktab(
            &ktab_p31_p,
            "sample",
            31,
            InputModality::Assembly,
            1,
            0,
            &presence31,
        )
        .unwrap();
        let ktab_p61_p = dir.path().join("post_decode_presence_k61.ktab");
        write_ktab(
            &ktab_p61_p,
            "sample",
            61,
            InputModality::Assembly,
            1,
            0,
            &presence61,
        )
        .unwrap();

        let cases: [(&str, PathBuf, u64, &str, bool); 6] = [
            ("grk_k31", grk31_p, 40, "grk", true),
            ("grk_k61", grk61_p, 40, "grk", true),
            ("ktab_counted_k31", ktab_c31_p, 48, "ktab", false),
            ("ktab_counted_k61", ktab_c61_p, 48, "ktab", false),
            ("ktab_presence_k31", ktab_p31_p, 48, "ktab", true),
            ("ktab_presence_k61", ktab_p61_p, 48, "ktab", true),
        ];

        for (label, base_path, slot_start, ext, expect_presence) in cases {
            let raw = fs::read(&base_path).unwrap();
            let orig_len = raw.len() as u64;

            // 1) Unchanged file passes with verified: true and runs the post-decode hook.
            let ran = Arc::new(AtomicBool::new(false));
            let ran_hook = Arc::clone(&ran);
            let rep = {
                let _guard = set_after_table_decode_hook(move |_| {
                    ran_hook.store(true, Ordering::SeqCst);
                });
                inspect_file(&base_path, None, true).unwrap()
            };
            assert!(
                ran.load(Ordering::SeqCst),
                "{label}: post-decode hook must execute on intact file"
            );
            assert!(
                rep.verified,
                "{label}: intact file must report verified=true"
            );
            assert_eq!(rep.presence_only, Some(expect_presence));

            // 2) Growing by 1 byte after bucket decode must fail inspect --verify.
            let p_grow = dir.path().join(format!("{label}_grow.{ext}"));
            fs::write(&p_grow, &raw).unwrap();
            let out_grow = dir.path().join(format!("{label}_grow.json"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_hook = Arc::clone(&ran);
            let err = {
                let _guard = set_after_table_decode_hook(move |path| {
                    if !ran_hook.swap(true, Ordering::SeqCst) {
                        let mut f = OpenOptions::new().append(true).open(path).unwrap();
                        f.write_all(&[0x00]).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p_grow,
                        sketch: None,
                        verify: true,
                        out: Some(out_grow.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(
                ran.load(Ordering::SeqCst),
                "{label}: post-decode hook must execute on growth case"
            );
            assert!(
                err.to_string().contains("file length changed"),
                "{label} post-decode growth unexpected err: {err}"
            );
            assert!(!out_grow.exists());

            // 3) Truncating by 1 byte right after the last bucket is decoded
            //    (before the post-decode stat) must fail inspect --verify.
            let p_cut = dir.path().join(format!("{label}_cut.{ext}"));
            fs::write(&p_cut, &raw).unwrap();
            let out_cut = dir.path().join(format!("{label}_cut.json"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_hook = Arc::clone(&ran);
            let err = {
                let _guard = set_after_table_decode_hook(move |path| {
                    if !ran_hook.swap(true, Ordering::SeqCst) {
                        let f = OpenOptions::new().write(true).open(path).unwrap();
                        f.set_len(orig_len - 1).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p_cut,
                        sketch: None,
                        verify: true,
                        out: Some(out_cut.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(
                ran.load(Ordering::SeqCst),
                "{label}: post-decode hook must execute on truncation case"
            );
            assert!(
                err.to_string().contains("file length changed"),
                "{label} post-decode truncation unexpected err: {err}"
            );
            assert!(!out_cut.exists());

            // 4) Mutating every single one of the 32 digest slot bytes (0..32)
            //    after bucket decode must fail inspect --verify and write no JSON.
            let p_slot = dir.path().join(format!("{label}_slot.{ext}"));
            let out_slot = dir.path().join(format!("{label}_slot.json"));
            for byte_idx in 0u64..32u64 {
                fs::write(&p_slot, &raw).unwrap();
                let ran = Arc::new(AtomicBool::new(false));
                let ran_hook = Arc::clone(&ran);
                let slot_off = slot_start + byte_idx;
                let err = {
                    let _guard = set_after_table_decode_hook(move |path| {
                        if !ran_hook.swap(true, Ordering::SeqCst) {
                            xor_byte_in_place(path, slot_off, 0x01);
                        }
                    });
                    run_cli(KcountArgs {
                        command: KcountCommand::Inspect {
                            input: p_slot.clone(),
                            sketch: None,
                            verify: true,
                            out: Some(out_slot.clone()),
                        },
                    })
                    .unwrap_err()
                };
                assert!(
                    ran.load(Ordering::SeqCst),
                    "{label} slot byte {byte_idx}: post-decode hook must execute"
                );
                assert!(
                    err.to_string().contains("digest slot"),
                    "{label} post-decode slot byte {byte_idx} unexpected err: {err}"
                );
                assert!(!out_slot.exists());
            }
        }
    }

    // SPSS archive/inspect tests: all test inputs in this section are made up (synthetic).
    #[test]
    fn inspect_spss_rejects_toctou_slot_body_and_len_mutations_and_checks_sketch_zero() {
        use crate::kcount::spss::{
            archive_from_fasta, set_after_spss_decode_hook, set_after_spss_open_hook,
            set_during_spss_decode_hook, write_spss_from_mixed,
        };
        use rand::{Rng, SeedableRng};
        use rand_chacha::ChaCha8Rng;
        use std::io::Write;
        use std::sync::{
            Arc,
            atomic::{AtomicBool, Ordering},
        };

        let dir = tempfile::tempdir().unwrap();
        let mut rng = ChaCha8Rng::seed_from_u64(220_003);
        let seq31: Vec<u8> = (0..280_000)
            .map(|_| b"ACGT"[rng.random_range(0..4)])
            .collect();
        let fna31 = dir.path().join("insp31.fna");
        fs::write(&fna31, [b">c1\n".as_slice(), &seq31, b"\n"].concat()).unwrap();
        let spss31 = dir.path().join("insp31.spss");
        archive_from_fasta(&fna31, &spss31, 31, "sample", InputModality::Assembly).unwrap();
        let raw31 = fs::read(&spss31).unwrap();
        let name_len = u32::from_le_bytes(raw31[12..16].try_into().unwrap()) as usize;
        let len_off = 80 + name_len;
        let lengths_byte_len = u64::from_le_bytes(raw31[len_off..len_off + 8].try_into().unwrap());
        let packed_off31 = (len_off as u64) + 8 + lengths_byte_len;
        assert!((raw31.len() as u64) - packed_off31 > 65_536 + 1024);

        let empty31 = dir.path().join("insp_empty.spss");
        write_spss_from_mixed::<u64>(&empty31, "sample", 31, InputModality::Assembly, &[]).unwrap();
        let raw_empty = fs::read(&empty31).unwrap();

        // Intact inspect semantics: header-only, --sketch 0, --sketch 4, --verify + --sketch 0.
        let ho = inspect_file(&spss31, None, false).unwrap();
        assert!(!ho.verified);
        assert_eq!(ho.file_bytes, raw31.len() as u64);
        assert!(ho.sketch_hex.is_none());
        assert!(ho.fnv64.is_none());
        assert!(ho.keys_sha256.is_none());

        let sk0 = inspect_file(&spss31, Some(0), false).unwrap();
        assert!(!sk0.verified);
        assert_eq!(sk0.file_bytes, raw31.len() as u64);
        assert_eq!(sk0.sketch_hex, Some(Vec::new()));
        assert!(sk0.fnv64.is_none());
        assert!(sk0.keys_sha256.is_none());

        let sk4 = inspect_file(&spss31, Some(4), false).unwrap();
        assert!(!sk4.verified);
        assert_eq!(sk4.sketch_hex.as_ref().map(Vec::len), Some(4));
        assert!(sk4.fnv64.is_none());

        let ver0 = inspect_file(&spss31, Some(0), true).unwrap();
        assert!(ver0.verified);
        assert_eq!(ver0.file_bytes, raw31.len() as u64);
        assert_eq!(ver0.sketch_hex, Some(Vec::new()));
        assert!(ver0.fnv64.is_some());
        assert!(ver0.keys_sha256.is_some());

        // 1) Digest slot [48..80] mutation after decode rejected by inspect --verify,
        //    inspect --sketch 4, and inspect --sketch 0 (no JSON output written).
        for (label, raw) in [("nonempty", &raw31), ("empty", &raw_empty)] {
            for (mode, sketch, verify) in [
                ("verify", None, true),
                ("sketch4", Some(4), false),
                ("sketch0", Some(0), false),
            ] {
                for slot_off in [48u64, 63u64, 79u64] {
                    let p = dir
                        .path()
                        .join(format!("spss_{label}_{mode}_slot_{slot_off}.spss"));
                    fs::write(&p, raw).unwrap();
                    let out_json = dir
                        .path()
                        .join(format!("spss_{label}_{mode}_slot_{slot_off}.json"));
                    let ran = Arc::new(AtomicBool::new(false));
                    let ran_h = Arc::clone(&ran);
                    let err = {
                        let _g = set_after_spss_decode_hook(move |path| {
                            if !ran_h.swap(true, Ordering::SeqCst) {
                                xor_byte_in_place(path, slot_off, 0x01);
                            }
                        });
                        run_cli(KcountArgs {
                            command: KcountCommand::Inspect {
                                input: p,
                                sketch,
                                verify,
                                out: Some(out_json.clone()),
                            },
                        })
                        .unwrap_err()
                    };
                    assert!(ran.load(Ordering::SeqCst));
                    assert!(
                        err.to_string().contains("digest slot"),
                        "{label} {mode} slot {slot_off}: unexpected err {err}"
                    );
                    assert!(!out_json.exists());
                }
            }
        }

        // 2) Mid-decode chunk 1 packed-base overwrite rejected by inspect --verify,
        //    inspect --sketch 4, and inspect --sketch 0 via single-pass streaming SHA-256.
        let chunk1_off = packed_off31 + 65_536 + 100;
        for (mode, sketch, verify) in [
            ("verify", None, true),
            ("sketch4", Some(4), false),
            ("sketch0", Some(0), false),
        ] {
            let p = dir.path().join(format!("spss_mid_{mode}.spss"));
            fs::write(&p, &raw31).unwrap();
            let out_json = dir.path().join(format!("spss_mid_{mode}.json"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_during_spss_decode_hook(move |path, refill_idx| {
                    if refill_idx == 1 && !ran_h.swap(true, Ordering::SeqCst) {
                        xor_byte_in_place(path, chunk1_off, 0x01);
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p,
                        sketch,
                        verify,
                        out: Some(out_json.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(
                err.to_string().contains("SHA-256"),
                "inspect {mode} mid-decode body mutation: unexpected err {err}"
            );
            assert!(!out_json.exists());
        }

        // 3) Trailing byte append after open and truncation after decode rejected by
        //    inspect --verify, inspect --sketch 4, and inspect --sketch 0.
        for (mode, sketch, verify) in [
            ("verify", None, true),
            ("sketch4", Some(4), false),
            ("sketch0", Some(0), false),
        ] {
            let p_grow = dir.path().join(format!("spss_grow_{mode}.spss"));
            fs::write(&p_grow, &raw31).unwrap();
            let out_grow = dir.path().join(format!("spss_grow_{mode}.json"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_after_spss_open_hook(move |path| {
                    if !ran_h.swap(true, Ordering::SeqCst) {
                        let mut f = OpenOptions::new().append(true).open(path).unwrap();
                        f.write_all(&[0x00]).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p_grow,
                        sketch,
                        verify,
                        out: Some(out_grow.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(
                err.to_string().contains("file length changed"),
                "inspect {mode} grow: unexpected err {err}"
            );
            assert!(!out_grow.exists());

            let p_cut = dir.path().join(format!("spss_cut_{mode}.spss"));
            fs::write(&p_cut, &raw31).unwrap();
            let orig_len = raw31.len() as u64;
            let out_cut = dir.path().join(format!("spss_cut_{mode}.json"));
            let ran = Arc::new(AtomicBool::new(false));
            let ran_h = Arc::clone(&ran);
            let err = {
                let _g = set_after_spss_decode_hook(move |path| {
                    if !ran_h.swap(true, Ordering::SeqCst) {
                        let f = OpenOptions::new().write(true).open(path).unwrap();
                        f.set_len(orig_len - 1).unwrap();
                        f.sync_data().unwrap();
                    }
                });
                run_cli(KcountArgs {
                    command: KcountCommand::Inspect {
                        input: p_cut,
                        sketch,
                        verify,
                        out: Some(out_cut.clone()),
                    },
                })
                .unwrap_err()
            };
            assert!(ran.load(Ordering::SeqCst));
            assert!(
                err.to_string().contains("file length changed"),
                "inspect {mode} cut: unexpected err {err}"
            );
            assert!(!out_cut.exists());
        }
    }

    #[cfg(unix)]
    #[test]
    fn ids_match_distinguishes_devices_and_case() {
        use std::ffi::OsStr;

        // Same inode number on two different devices must count as two files
        // across target ID, link ID, link-vs-target ID, and parent-dir ID.
        assert!(!ids_match(
            Some((1, 42)),
            None,
            None,
            Some((2, 42)),
            None,
            None,
        ));
        assert!(!ids_match(
            None,
            Some((1, 42)),
            None,
            None,
            Some((2, 42)),
            None,
        ));
        assert!(!ids_match(
            None,
            Some((1, 42)),
            None,
            Some((2, 42)),
            None,
            None,
        ));
        assert!(!ids_match(
            None,
            None,
            Some(((1, 42), OsStr::new("a.spss"))),
            None,
            None,
            Some(((2, 42), OsStr::new("a.spss"))),
        ));

        // Same device and same inode must match in every branch.
        assert!(ids_match(
            Some((1, 42)),
            None,
            None,
            Some((1, 42)),
            None,
            None,
        ));
        assert!(ids_match(
            None,
            Some((1, 42)),
            None,
            None,
            Some((1, 42)),
            None,
        ));
        assert!(ids_match(
            None,
            Some((1, 42)),
            None,
            Some((1, 42)),
            None,
            None,
        ));
        assert!(ids_match(
            None,
            None,
            Some(((1, 42), OsStr::new("a.spss"))),
            None,
            None,
            Some(((1, 42), OsStr::new("a.spss"))),
        ));

        // Same parent device/inode with a case-only difference in file name
        // counts as two distinct entries on Unix.
        assert!(!ids_match(
            None,
            None,
            Some(((1, 42), OsStr::new("A.spss"))),
            None,
            None,
            Some(((1, 42), OsStr::new("a.spss"))),
        ));

        // Absent metadata and distinct inodes on the same device do not match.
        assert!(!ids_match(None, None, None, None, None, None));
        assert!(!ids_match(
            Some((1, 42)),
            Some((1, 43)),
            Some(((1, 99), OsStr::new("a.spss"))),
            Some((1, 44)),
            Some((1, 45)),
            Some(((1, 100), OsStr::new("a.spss"))),
        ));
    }

    #[cfg(unix)]
    #[test]
    fn file_dev_ino_reads_real_device_and_inode() {
        use std::os::unix::fs::MetadataExt;

        // Synthetic file in a temporary directory: verify file_dev_ino returns
        // both the real device ID (non-zero) and inode number from fs::metadata.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("synthetic_probe.bin");
        fs::write(&path, b"synthetic").unwrap();
        let meta = fs::metadata(&path).unwrap();
        assert_ne!(meta.dev(), 0, "expected non-zero Unix device ID");
        assert_eq!(file_dev_ino(&meta), (meta.dev(), meta.ino()));
    }

    #[cfg(unix)]
    #[test]
    fn parent_dir_dev_ino_and_name_reads_real_parent_device_and_inode() {
        use std::ffi::OsStr;
        use std::os::unix::fs::MetadataExt;

        // Synthetic temporary directory with an existing file, a missing child
        // in an existing nested directory, and a bare relative name: verify
        // parent_dir_dev_ino_and_name preserves both st_dev (non-zero) and
        // st_ino of the real parent directory.
        let dir = tempfile::tempdir().unwrap();
        let file_path = dir.path().join("probe.spss");
        fs::write(&file_path, b"synthetic").unwrap();
        let parent_meta = fs::metadata(dir.path()).unwrap();

        let Some(((dev, ino), name)) = parent_dir_dev_ino_and_name(&file_path) else {
            panic!("expected parent_dir_dev_ino_and_name to resolve existing parent");
        };
        assert_eq!((dev, ino), (parent_meta.dev(), parent_meta.ino()));
        assert_eq!(name, OsStr::new("probe.spss"));
        assert_ne!(dev, 0, "real Unix parent directory st_dev must be non-zero");

        let nested = dir.path().join("nested_parent");
        fs::create_dir(&nested).unwrap();
        let nested_meta = fs::metadata(&nested).unwrap();
        let missing_child = nested.join("absent_out.spss");
        assert!(!missing_child.exists());
        let Some(((n_dev, n_ino), n_name)) = parent_dir_dev_ino_and_name(&missing_child) else {
            panic!("expected parent_dir_dev_ino_and_name to resolve existing nested parent");
        };
        assert_eq!((n_dev, n_ino), (nested_meta.dev(), nested_meta.ino()));
        assert_eq!(n_name, OsStr::new("absent_out.spss"));
        assert_ne!(
            n_dev, 0,
            "real Unix nested parent directory st_dev must be non-zero"
        );

        let cwd_meta = fs::metadata(Path::new(".")).unwrap();
        let Some(((c_dev, c_ino), c_name)) =
            parent_dir_dev_ino_and_name(Path::new("bare_relative.spss"))
        else {
            panic!("expected parent_dir_dev_ino_and_name to resolve '.' for bare name");
        };
        assert_eq!((c_dev, c_ino), (cwd_meta.dev(), cwd_meta.ino()));
        assert_eq!(c_name, OsStr::new("bare_relative.spss"));
        assert_ne!(
            c_dev, 0,
            "real Unix current directory st_dev must be non-zero"
        );
    }

    #[test]
    fn cli_count_default_refuses_u32_max_saturation_unless_flag_passed() {
        use crate::kcount::format::KtabReader;
        use crate::kcount::superkmer::set_raw_count_add_hook;
        use clap::Parser;

        #[derive(Parser)]
        struct TestKcountCli {
            #[command(flatten)]
            args: KcountArgs,
        }

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("sat_cli.fa");
        fs::write(&fa_path, format!(">c1\n{}\n", "ACGT".repeat(4))).unwrap();

        // Default CLI parse has allow_saturation == false and refuses counts > u32::MAX.
        let ktab_default = dir.path().join("default_refuse.ktab");
        let parsed_default = TestKcountCli::try_parse_from([
            "grm-kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "11",
            "--max-memory-mb",
            "64",
            "--out",
            ktab_default.to_str().unwrap(),
        ])
        .unwrap();
        assert!(matches!(
            parsed_default.args.command,
            KcountCommand::Count {
                allow_saturation: false,
                ..
            }
        ));
        let err = {
            let _guard = set_raw_count_add_hook(u32::MAX as u64);
            run_cli(parsed_default.args).unwrap_err()
        };
        let err_msg = format!("{err:#}");
        assert!(err_msg.contains("u32::MAX"), "unexpected err: {err_msg}");
        assert!(
            err_msg.contains("--allow-saturation"),
            "unexpected err: {err_msg}"
        );
        assert!(
            !ktab_default.exists(),
            "default saturation refusal must not write output table"
        );

        // CountConfig::default() also defaults allow_saturation == false and refuses overflow.
        let ktab_cfg = dir.path().join("cfg_default_refuse.ktab");
        let default_cfg = CountConfig {
            k: 11,
            max_memory_mb: 64,
            out_path: ktab_cfg.clone(),
            ..Default::default()
        };
        assert!(!default_cfg.allow_saturation);
        let cfg_err = {
            let _guard = set_raw_count_add_hook(u32::MAX as u64);
            count_inputs(std::slice::from_ref(&fa_path), &default_cfg).unwrap_err()
        };
        assert!(format!("{cfg_err:#}").contains("--allow-saturation"));
        assert!(!ktab_cfg.exists());

        // Passing --allow-saturation clamps counts to u32::MAX and records saturated_counts.
        let ktab_sat = dir.path().join("allow_sat.ktab");
        let parsed_sat = TestKcountCli::try_parse_from([
            "grm-kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "11",
            "--max-memory-mb",
            "64",
            "--allow-saturation",
            "--out",
            ktab_sat.to_str().unwrap(),
        ])
        .unwrap();
        assert!(matches!(
            parsed_sat.args.command,
            KcountCommand::Count {
                allow_saturation: true,
                ..
            }
        ));
        {
            let _guard = set_raw_count_add_hook(u32::MAX as u64);
            run_cli(parsed_sat.args).unwrap();
        }
        let reader = KtabReader::open_verified(&ktab_sat).unwrap();
        assert_eq!(reader.max_count_observed, u32::MAX);
        assert!(reader.saturated_counts > 0);
        assert_eq!(reader.saturated_counts, reader.n_kmers);
    }

    #[test]
    fn ensure_no_control_chars_rejects_ascii_and_c1_controls_and_accepts_printable() {
        // Synthetic / made-up inputs only.
        for b in 0u8..=0x7f {
            let s = format!("pre{}post", b as char);
            let res = ensure_no_control_chars("sample name", &s);
            if b < 0x20 || b == 0x7f {
                let err = res.unwrap_err();
                let msg = format!("{err:#}");
                assert!(
                    msg.contains("control characters"),
                    "ASCII control byte 0x{b:02x} unexpected error: {msg}"
                );
            } else {
                res.unwrap_or_else(|e| {
                    panic!("printable ASCII byte 0x{b:02x} rejected unexpectedly: {e:#}")
                });
            }
        }
        for cp in 0x80u32..=0x9f {
            let c = char::from_u32(cp).unwrap();
            let s = format!("pre{c}post");
            let err = ensure_no_control_chars("fold_id", &s).unwrap_err();
            assert!(
                format!("{err:#}").contains("control characters"),
                "C1 control U+{cp:04X} unexpected error: {err:#}"
            );
        }
        for clean in ["sample", "s_1-2.3", "sample alpha~", "fold_é", "locus_α"] {
            ensure_no_control_chars("label", clean).unwrap();
        }
    }

    #[test]
    fn ensure_no_control_chars_rejects_all_65_controls_at_start_middle_and_end() {
        // Synthetic / made-up inputs only.
        let all_65 = all_65_control_chars();
        assert_eq!(all_65.len(), 65);
        assert!(all_65.iter().all(|c| c.is_control()));

        let mut cases_checked = 0usize;
        for &c in &all_65 {
            for (pos, val) in [
                ("start", format!("{c}clean")),
                ("middle", format!("cl{c}ean")),
                ("end", format!("clean{c}")),
            ] {
                let err = ensure_no_control_chars("sample name", &val).unwrap_err();
                let msg = format!("{err:#}");
                assert!(
                    msg.contains("control characters"),
                    "control U+{:04X} at {pos} unexpected error: {msg}",
                    c as u32
                );
                cases_checked += 1;
            }
            let single_err = ensure_no_control_chars("sample name", &c.to_string()).unwrap_err();
            assert!(
                format!("{single_err:#}").contains("control characters"),
                "single control U+{:04X} unexpected error: {single_err:#}",
                c as u32
            );
        }
        assert_eq!(cases_checked, 195);

        // Clean printable ASCII (0x20..=0x7e) at start, middle, and end still pass,
        // including leading and trailing ASCII space (0x20), plus non-control UTF-8.
        for b in 0x20u8..=0x7eu8 {
            let c = char::from(b);
            assert!(!c.is_control());
            for val in [
                format!("{c}clean"),
                format!("cl{c}ean"),
                format!("clean{c}"),
            ] {
                ensure_no_control_chars("label", &val).unwrap_or_else(|e| {
                    panic!("printable ASCII 0x{b:02x} in {val:?} rejected unexpectedly: {e:#}")
                });
            }
        }
        for clean in [
            " clean",
            "clean ",
            "fold_é",
            "locus_α",
            "\u{00a0}clean",
            "clean\u{00a0}",
        ] {
            ensure_no_control_chars("label", clean).unwrap();
        }
    }
}
