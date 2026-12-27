use anyhow::{Context, Result};
use clap::builder::RangedU64ValueParser;
use clap::{Parser, Subcommand};
use grm::bvbrc::{self, AmrRecord, Client, GenomeRecord};
use grm::catalog::Catalog;
use grm::curate::{self, QcConfig};
use grm::dna::{MAX_K, MIN_K};
use grm::drugs;
use grm::layout::{Layout, ensure_parent};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "grm", about = "Genomic Resistance Mapping")]
struct Cli {
    /// Data root for downloads, intermediate files, and results.
    #[arg(long, global = true, default_value = "data")]
    data: PathBuf,
    #[command(subcommand)]
    command: Command,
}

// Learn holds every experiment's flags, blocks C3's, C4's and C5's among them, and
// the enum is parsed once per run: boxing that variant would buy nothing.
#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)]
enum Command {
    /// Download records and assemblies from BV-BRC.
    Fetch {
        #[command(subcommand)]
        what: Fetch,
    },
    /// Consolidate phenotypes, run genome QC, find datasets, and choose the
    /// genomes to download for each species.
    Curate {
        /// Most genomes to select per species.
        #[arg(long, default_value_t = 2000)]
        cap: usize,
        /// Minimum genomes per class for a species x drug dataset, counting
        /// unconflicted reported calls only.
        #[arg(long, default_value_t = 25)]
        min_class: usize,
        /// SigDrug vocabulary directory
        /// (`data/drug/compendium/facts/vocabulary` in a SigDrug checkout).
        /// Without it, names resolve through GRM's vocabulary alone.
        #[arg(long, env = "GRM_SIGDRUG_VOCABULARY")]
        sigdrug_vocabulary: Option<PathBuf>,
        /// How genomes are chosen up to the cap: `legacy`, the label-weighted
        /// ranking of `curate::select_genomes`, or `group-round-robin-v1`,
        /// the label-free group draw of `curate::plan_group_sampling` with
        /// each genome's BV-BRC MLST sequence type as its group (a genome
        /// without one is its own singleton group).
        #[arg(long, value_enum, default_value_t = SelectionRule::Legacy)]
        selection: SelectionRule,
        /// How a genome and drug's reported calls become one call when its
        /// records mix categories: `r-or-s-wins` (the default, every release
        /// so far: S with I is S, I with R is R, R with S no call),
        /// `intermediate-aside` (a pair with an Intermediate and an R or S
        /// record gets no call), `most-resistant` (R over I over S, so R with
        /// S is R) or `intermediate-class` (a pair with an Intermediate
        /// record is I unless it holds both R and S). A rule other than the
        /// default is written to qc.json.
        #[arg(long, value_enum, default_value_t = LabelRuleArg::ROrSWins)]
        label_rule: LabelRuleArg,
        /// Seed of the group draw; required with `group-round-robin-v1`.
        #[arg(long)]
        selection_seed: Option<u64>,
        /// The always-included stratum for `group-round-robin-v1`, a JSON
        /// object {genome_ids, reason, label_dependent}; none when omitted.
        #[arg(long)]
        stratum: Option<PathBuf>,
        /// External breakpoint TSV table for opt-in `f64` `mg/L` MIC
        /// interpretation without `log2` rounding (`grm::breakpoints`). When
        /// supplied, `qc.json` gains `breakpoint_table` (recording the table's
        /// raw-byte SHA-256 digest), `funnel.json` gains `public_mic_summary`
        /// (with `pairs_unlabeled` rising and `records_no_measure` falling as
        /// extra unlabeled quantitative records are admitted), and
        /// `phenotypes.jsonl` and `provenance.jsonl` change (extra unlabeled
        /// quantitative pairs admitted; shared pairs can change `n_records`,
        /// `methods`, and `standards`), while `datasets.json` bytes and shared
        /// pairs' `reported`, `label`, and `mic` stay unchanged. When omitted,
        /// curated outputs are unchanged.
        #[arg(long)]
        breakpoint_table: Option<PathBuf>,
    },
    /// Compare each curated species' selected genomes with the species'
    /// reference genome (Mash distance and GC) and record the genomes whose
    /// sequence is another species, which `grm curate` then excludes.
    SpeciesCheck {
        /// Only sketch the FASTA files on hand into the sketch cache, for a
        /// check that runs elsewhere.
        #[arg(long)]
        sketch_only: bool,
        /// Choose references afresh and judge every genome without its
        /// recorded verdict. The genomes the existing species check
        /// recorded are still judged, so the ones curation dropped stay out.
        #[arg(long)]
        reset: bool,
    },
    /// Count k-mers for each downloaded genome of the species, with
    /// assembly stats and catalog gene calls.
    Count {
        #[arg(long, value_delimiter = ',', required = true)]
        species: Vec<String>,
        #[arg(
            long,
            default_value_t = PIPELINE_K,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k: usize,
        /// Count without catalog gene calls when the AMRFinderPlus catalog
        /// does not load, instead of stopping. Reports then have no catalog
        /// baseline, and the gene panels detect nothing.
        #[arg(long)]
        allow_missing_catalog: bool,
    },
    /// Lineage clusters, dendrogram, and 2D map from MinHash sketches.
    Structure {
        #[arg(long, value_delimiter = ',', required = true)]
        species: Vec<String>,
        /// Which per-genome k-mer file format to read from
        /// `species/<slug>/ksets/` (`auto`, `kset`, `grk`, or `spss`). Reads
        /// each genome's file of the selected format from
        /// `species/<slug>/ksets/` when present, and uses the cached sketch in
        /// `counted.json` only for a genome with no file of the format read.
        /// Under `auto`, a genome with two or more formats on disk is refused
        /// until an explicit `--input-format` is passed.
        #[arg(long, value_enum, default_value_t = MatrixInputFormatArg::Auto)]
        input_format: MatrixInputFormatArg,
    },
    /// Merge ksets into the species pattern matrix.
    Matrix {
        #[arg(long, value_delimiter = ',', required = true)]
        species: Vec<String>,
        /// Keep k-mers present in at least this many genomes (and absent
        /// from at least this many).
        #[arg(long, default_value_t = PIPELINE_MIN_SUPPORT)]
        min_support: u32,
        /// Merge this many genomes at a time through column-block partials
        /// instead of opening every kset at once. A multiple of 64; a `.spss`
        /// column block holds at most 64 `.spss` genomes, and cohorts above 64
        /// genomes containing `.spss` inputs auto-route through 64-genome
        /// blocks when omitted. The matrix files are the same; the ksets are
        /// kept. Unlike the default `.kset`-only merge, it refuses an input
        /// whose genome or digest differs from counted.json
        /// (docs/matrix-scaling.md).
        #[arg(long, value_parser = parse_column_blocks)]
        column_blocks: Option<usize>,
        /// Which per-genome k-mer file format to read from
        /// `species/<slug>/ksets/` (`auto`, `kset`, `grk`, or `spss`). Under
        /// `auto`, each genome must have a single format on disk; if two or
        /// more formats exist for the same genome, the command stops and asks
        /// for an explicit `--input-format`.
        #[arg(long, value_enum, default_value_t = MatrixInputFormatArg::Auto, conflicts_with = "disk_sparse")]
        input_format: MatrixInputFormatArg,
        /// Count and merge one column block at a time, keeping 30 GiB free.
        #[arg(long, conflicts_with = "column_blocks")]
        disk_sparse: bool,
        /// Genomes per sparse block; a multiple of 64 (default 256).
        #[arg(long, requires = "disk_sparse", value_parser = parse_block_width)]
        block_width: Option<usize>,
        /// With --disk-sparse, count without catalog gene calls when the
        /// AMRFinderPlus catalog does not load, instead of stopping (see
        /// `grm count`). The sparse run counts, then deletes, its ksets.
        #[arg(long, requires = "disk_sparse")]
        allow_missing_catalog: bool,
    },
    /// Cross-validate every learner on each species x drug dataset, fit the
    /// final models, annotate their features, and write one report each.
    Learn {
        #[arg(long, value_delimiter = ',', required = true)]
        species: Vec<String>,
        /// Only these antibiotics or dataset ids.
        #[arg(long, value_delimiter = ',')]
        only: Vec<String>,
        /// Rerun datasets that already have a report.
        #[arg(long)]
        force: bool,
        /// Retained-feature budget: chi-square-screened features per fit
        /// (`EvalConfig::screened_features`).
        #[arg(long, default_value_t = DEFAULT_SCREENED_FEATURES, value_parser = RangedU64ValueParser::<usize>::new().range(1..))]
        screened_features: usize,
        /// Score the one dataset this fold file names on the outer folds it
        /// supplies, in place of the random and lineage splits
        /// (docs/fold-file.md). Writes <fold-out>/<dataset>.<scheme>.json,
        /// which records the file's SHA-256, and no report. Takes one
        /// species; --force replaces an existing result. It runs at the
        /// release's seeds and tie rule, so --seed, --learner-seed and the
        /// --exp-tie-* options are refused with it. --exp-null-refit is
        /// refused with it too: it records the folds grm learn draws.
        #[arg(
            long,
            requires = "fold_out",
            conflicts_with_all = [
                "only",
                "seed",
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
            ]
        )]
        fold_file: Option<PathBuf>,
        /// Directory for the --fold-file result.
        #[arg(long, requires = "fold_file")]
        fold_out: Option<PathBuf>,
        /// Seed of the evaluation's random draws (`EvalConfig::seed`): both
        /// splits' outer folds, each fit's inner folds and tuning holdouts,
        /// and the forest's and boosting's own draws. The species matrix,
        /// the cohort, the lineages and the screening rule do not depend on
        /// it. Every release ran at the default. Another value scores
        /// another fold draw and writes its reports under
        /// <data>/species/<slug>/draws/seed-<seed>/, which `grm report`
        /// does not read (docs/fold-draws.md).
        #[arg(long, default_value_t = RELEASE_SEED)]
        seed: u64,
        /// Seed the forest's and boosting's own draws with this instead of
        /// --seed, every partition unchanged (`EvalConfig::learner_seed`).
        /// Reports go under draws/seed-<seed>-learner-<learner-seed>/.
        #[arg(long)]
        learner_seed: Option<u64>,
        /// Experiment, off by default: how the decision tree, the forest and
        /// the boosted trees break ties between equally good features
        /// (`grm::learn::tie`). `float` is production's rule. `exact` makes
        /// the stated tie rule true for cart and rf; for gbt, only between
        /// splits with the same two groups. A report fitted with `exact` says
        /// so in `eval_config.tie_rule` and its input fingerprint hashes it,
        /// so `grm learn` refits it and the metric audit flags it. The site
        /// reads neither field: `grm report` stops at such a report, and at
        /// the release's seeds an exact run needs --exp-tie-out.
        #[arg(long, value_enum, default_value_t = TieRuleArg::Float)]
        exp_tie_rule: TieRuleArg,
        /// Experiment: write one JSON line per tree-learner fit to this file,
        /// with its nodes searched, the nodes where the two tie rules pick
        /// different features, and a digest of each tree. The fits are the
        /// same as without it.
        #[arg(long)]
        exp_tie_trace: Option<PathBuf>,
        /// Experiment: write this run's reports to this folder in place of
        /// results/ or the draw's folder. An --exp-tie-rule exact run at the
        /// release's seeds needs it: it refuses results/, the folder
        /// production writes and `grm report` indexes.
        #[arg(long)]
        exp_tie_out: Option<PathBuf>,
        /// Experiment, off by default (docs/null-fold-refit.md): also refit
        /// every boosting and lasso outer fold whose fit is null under the
        /// fallback settings, and append each one's scores to this JSON-lines
        /// file. While the file takes every line, the reports equal those of
        /// a run without it. A line it does not take ends the learn with an
        /// error naming the file and the fold, before that dataset's report
        /// is written. Refused beside --fold-file, and beside the --exp-tie-*
        /// options: its refits take production's tie rule and would add
        /// fits to a tie trace.
        #[arg(long, conflicts_with_all = ["exp_tie_rule", "exp_tie_trace", "exp_tie_out"])]
        exp_null_refit: Option<PathBuf>,
        /// Experiment, off by default (docs/mic-plan.md): fit only these MIC
        /// models, a comma list of `released` (the report's censored MIC
        /// regression), `ordered` (one fit per dilution threshold),
        /// `grouped-holdout` (copy-connected grouped holdout and
        /// split-before-screening control), `censored-screen` (Gehan-Wilcoxon
        /// interval-censored feature screening), `aft` (interval-censored
        /// Logistic-AFT GBT with validation-tuned scale), `aft-amr` (AFT GBT on
        /// AMRFinderPlus program calls), `linear-aft-amr` (additive L2
        /// Logistic-AFT linear model on AMRFinderPlus calls), `hetero-aft-amr`
        /// (experimental heteroscedastic L2 Logistic-AFT on AMRFinderPlus
        /// calls), and `amr-plus-k31-resid` (frozen Stage-1 `aft-amr` plus
        /// Stage-2 K31 residual AFT GBT), on the lineage split at --seed, or
        /// with --fold-file on the file's folds. Writes one result per dataset,
        /// to --exp-mic-out or with --fold-file to --fold-out, and fits no
        /// classifier and no final model; no report is read or written. --force
        /// replaces a result. Refused beside --learner-seed, the --exp-tie-*
        /// options and --exp-null-refit.
        #[arg(
            long,
            value_enum,
            value_delimiter = ',',
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
            ]
        )]
        exp_mic: Vec<MicArmArg>,
        /// Directory for the --exp-mic results on the lineage split:
        /// <dir>/<dataset>.lineage-s<seed>.mic.json. With --fold-file the
        /// result goes to --fold-out, so this is refused beside it.
        #[arg(long, requires = "exp_mic", conflicts_with = "fold_file")]
        exp_mic_out: Option<PathBuf>,
        /// Optional genome-to-study/BioProject mapping file for --exp-mic with
        /// --fold-file: JSONL (plain or `.gz`, reading `genome_id` and
        /// `bioproject_accession` / `study` / `group`) or two-column TSV
        /// (`genome_id\tgroup`), used to keep copy-connected study groups whole
        /// in the inner holdout of `grouped-holdout`, `censored-screen`, `aft`,
        /// `aft-amr`, `linear-aft-amr`, `hetero-aft-amr`, and
        /// `amr-plus-k31-resid`.
        #[arg(long, requires_all = ["exp_mic", "fold_file"])]
        exp_mic_groups: Option<PathBuf>,
        /// Per-genome AMRFinderPlus tables (`<genome_id>.tsv`) for `--exp-mic`
        /// arms `aft-amr`, `linear-aft-amr`, `hetero-aft-amr`, and
        /// `amr-plus-k31-resid`.
        #[arg(long, requires = "exp_mic")]
        exp_mic_program_tables: Option<PathBuf>,
        /// Which column of `--exp-mic-program-tables` defines a binary feature
        /// (`symbol`, `subclass`, or `class`).
        #[arg(
            long,
            value_enum,
            default_value_t = ProgramColumnArg::Symbol,
            requires = "exp_mic_program_tables"
        )]
        exp_mic_program_column: ProgramColumnArg,
        /// Which rows of `--exp-mic-program-tables` enter (`amr` or `all`).
        #[arg(
            long,
            value_enum,
            default_value_t = ProgramRowsArg::Amr,
            requires = "exp_mic_program_tables"
        )]
        exp_mic_program_rows: ProgramRowsArg,
        /// Optional non-empty version string pinning AMRFinderPlus + database
        /// version; its SHA-256 is recorded in
        /// `program_inputs.catalog_version_sha256`, never the text itself.
        #[arg(long, requires = "exp_mic_program_tables", value_parser = parse_non_empty)]
        exp_mic_program_version: Option<String>,
        /// Optional genome-to-site/plate mapping file (TSV or JSONL[.gz]) for
        /// `--exp-mic tobit-re`.
        #[arg(long, requires = "exp_mic")]
        exp_mic_site_file: Option<PathBuf>,
        /// Optional genome-to-assay-quality mapping file (TSV or JSONL[.gz]) for
        /// heteroskedastic residual scales in `--exp-mic tobit-re`.
        #[arg(long, requires = "exp_mic")]
        exp_mic_quality_file: Option<PathBuf>,
        /// Experiment, off by default (docs/cohort-draw.md, plan block C1
        /// part B): for each drawn cohort file in this folder
        /// (<dataset>.r<r>.d<draw>.cohort.json) of the species' datasets, or
        /// of --only's, run the release's rule on the cohort at --seed and
        /// score its final models on the dataset's other genomes. Writes one
        /// result of counts per cohort to --exp-cohort-out and no report; a
        /// result that exists is kept unless --force. Refused beside
        /// --fold-file, --learner-seed, the --exp-tie-* options,
        /// --exp-null-refit and --exp-mic.
        #[arg(
            long,
            requires = "exp_cohort_out",
            conflicts_with_all = [
                "fold_file",
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
            ]
        )]
        exp_cohort: Option<PathBuf>,
        /// Directory for the --exp-cohort results:
        /// <dir>/<dataset>.r<r>.d<draw>.s<seed>.cohort.json.
        #[arg(long, requires = "exp_cohort")]
        exp_cohort_out: Option<PathBuf>,
        /// Experiment, off by default (docs/served-pick.md, plan block C9):
        /// after each dataset's evaluation, pick the served learner inside
        /// each outer training fold of the lineage split, or with
        /// --fold-file of the file's split, by inner folds grouped by
        /// lineage over the five learners, and write
        /// <dir>/<dataset>.<scheme>-s<seed>.pick.json: counts by fold and
        /// learner, the release's pick from the same run, and no genome id.
        /// Reports, fold results and every fit are those of a run without
        /// it. Refused beside --learner-seed, the --exp-tie-* options,
        /// --exp-null-refit, --exp-mic and --exp-cohort.
        #[arg(
            long,
            group = "exp_inputs_sink",
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
            ]
        )]
        exp_pick: Option<PathBuf>,
        /// Inner folds per outer fold for --exp-pick: 3, the partition SCM
        /// and CART tune on, or 0 to write the release's pick and the outer
        /// counts with no inner fit (the twin's runs). Above 0, --exp-inputs
        /// takes the arm program alone.
        #[arg(long, default_value_t = 3, requires = "exp_pick")]
        exp_pick_inner: usize,
        /// Where --exp-pick sends a tie in inner balanced accuracy: the
        /// later learner in pipeline order, as the release's pick does, or
        /// the earlier.
        #[arg(long, value_enum, default_value_t = PickTieArg::Later, requires = "exp_pick")]
        exp_pick_tie: PickTieArg,
        /// Experiment, off by default (docs/input-arms.md, plan block C3):
        /// fit the arm's matrix in place of the 31-mer projection, from the
        /// AMRFinderPlus program's per-genome tables in
        /// --exp-program-tables: its columns alone (program), or its
        /// columns then the 31-mer rows (k31-program); or from the matrix
        /// `grm exp-input-build` made in --exp-input-matrix: the 31-mers
        /// seen twice in a genome then the 31-mer rows (k31-counts), the
        /// amino-acid 10-mers then the 31-mer rows (k31-aa), or the unitigs
        /// alone (unitigs). A joined arm also writes each split's screen
        /// count, <exp-pick dir>/<dataset>.<split>-s<seed>.screen.json.
        /// Writes no report;
        /// the results are --exp-pick's files and
        /// <exp-pick dir>/<dataset>.<tag>.inputs.json of column counts.
        /// Every arm but program needs --exp-pick-inner 0 when paired with
        /// --exp-pick; program also runs the inner folds, on its own matrix,
        /// and then writes <dataset>.<split>-s<seed>.program.pick.json. May
        /// also stand beside --exp-settings (without --exp-pick), writing
        /// <fold-out>/<dataset>.<scheme>.inputs.json and supplying program
        /// concept rows to `staged_resid`. Needs --force and one species.
        /// Refused beside --learner-seed, the --exp-tie-* options, --exp-null-refit,
        /// --exp-mic and --exp-cohort.
        #[arg(
            long,
            value_enum,
            requires_all = ["exp_inputs_sink", "force"],
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
            ]
        )]
        exp_inputs: Option<InputArmArg>,
        /// The species' program tables for --exp-inputs program and
        /// k31-program: <genome id>.tsv, each as the program wrote it.
        #[arg(
            long,
            requires = "exp_inputs",
            required_if_eq_any = [("exp_inputs", "program"), ("exp_inputs", "k31-program")]
        )]
        exp_program_tables: Option<PathBuf>,
        /// The folder `grm exp-input-build` wrote, for --exp-inputs
        /// k31-counts, k31-aa, unitigs and k15-k31.
        #[arg(
            long,
            requires = "exp_inputs",
            conflicts_with = "exp_program_tables",
            required_if_eq_any = [
                ("exp_inputs", "k31-counts"),
                ("exp_inputs", "k31-aa"),
                ("exp_inputs", "unitigs"),
                ("exp_inputs", "k15-k31"),
            ]
        )]
        exp_input_matrix: Option<PathBuf>,
        /// What one program column is for --exp-inputs: the table's
        /// element symbol, subclass or class.
        #[arg(long, value_enum, default_value_t = ProgramColumnArg::Symbol, requires = "exp_inputs")]
        exp_program_column: ProgramColumnArg,
        /// Which table rows give a column for --exp-inputs: Type AMR, or
        /// every row.
        #[arg(long, value_enum, default_value_t = ProgramRowsArg::Amr, requires = "exp_inputs")]
        exp_program_rows: ProgramRowsArg,
        /// Experiment, off by default (docs/screen-arms.md, plan block C4):
        /// rank each forest, boosting and lasso fit's candidates by the
        /// Cochran-Mantel-Haenszel statistic over the lineage clusters of
        /// the fit's own fitting genomes, in place of the chi-square, and
        /// keep --screened-features of them. Writes no report; the results
        /// are --exp-pick's files, which needs --exp-pick-inner 0, and
        /// <exp-pick dir>/<dataset>.<tag>-s<seed>.inputs.json of counts and
        /// fit times. Needs --force. Refused beside --exp-floor,
        /// --learner-seed, the --exp-tie-* options, --exp-null-refit,
        /// --exp-mic, --exp-cohort, --exp-inputs, --exp-settings and
        /// --exp-settings-folds.
        #[arg(
            long,
            value_enum,
            requires_all = ["exp_pick", "force"],
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_inputs",
                "exp_floor",
            ]
        )]
        exp_screen: Option<ScreenArmArg>,
        /// Experiment, off by default (docs/screen-arms.md, plan block C4):
        /// fix each fit's support floor, and the projection's, at this
        /// count in place of max(3, n/200). Writes no report; the results
        /// are --exp-pick's files, which needs --exp-pick-inner 0, and the
        /// inputs file --exp-screen writes. Needs --force and the release's
        /// budget, --screened-features 4000. Refused beside --exp-screen,
        /// --learner-seed, the --exp-tie-* options, --exp-null-refit,
        /// --exp-mic, --exp-cohort, --exp-inputs, --exp-settings and
        /// --exp-settings-folds.
        #[arg(
            long,
            value_parser = RangedU64ValueParser::<u32>::new().range(1..),
            requires_all = ["exp_pick", "force"],
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_inputs",
            ]
        )]
        exp_floor: Option<u32>,
        /// Experiment, off by default (docs/settings-arms.md, plan block
        /// C5): fit each trial of this settings file (grm-c5-settings-1) on
        /// the --fold-file's folds, each learner at the trial's setting,
        /// every fit seeded from the file's seed and tuned on its groups,
        /// and write <fold-out>/<dataset>.<scheme>.t<trial>.json per trial:
        /// each learner's balanced accuracy per fold and its calls per fold
        /// at 0.5 and at each cutoff the file names, no genome id. Writes
        /// no fold file result and no report. Needs --fold-file and
        /// --force. May stand beside --exp-inputs (without --exp-pick) and
        /// --exp-study-file. Refused beside --learner-seed, the --exp-tie-*
        /// options, --exp-null-refit, --exp-mic, --exp-cohort, --exp-pick,
        /// --exp-settings-folds, --exp-screen and --exp-floor.
        #[arg(
            long,
            group = "exp_inputs_sink",
            requires_all = ["fold_file", "force"],
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_pick",
                "exp_settings_folds",
                "exp_screen",
                "exp_floor",
            ]
        )]
        exp_settings: Option<PathBuf>,
        /// Optional genome-to-study/BioProject mapping file for `--exp-settings`
        /// (`staged_resid` multi-study non-concentration gate): JSONL (plain or
        /// `.gz`, reading `genome_id` and `bioproject_accession` / `study` /
        /// `group`) or two-column TSV (`genome_id\tgroup`). When omitted,
        /// `staged_resid` reads `bioproject_accession` from `bvbrc/genomes.jsonl`
        /// if present and falls back to a single study otherwise.
        #[arg(long, requires = "exp_settings")]
        exp_study_file: Option<PathBuf>,
        /// Experiment, off by default (docs/settings-arms.md, plan block
        /// C5): after each dataset's evaluation, write the lineage split's
        /// outer folds, or with --fold-file the file's, and inside each
        /// outer fold's training genomes the inner folds grouped by lineage
        /// that the release's scm and cart tune on, to
        /// <dir>/<dataset>.<scheme>-s<seed>.folds.json. The file names
        /// genomes; reports, fold file results and every fit are those of a
        /// run without it. Needs --force. Refused beside --learner-seed, the
        /// --exp-tie-* options, --exp-null-refit, --exp-mic, --exp-cohort,
        /// --exp-inputs, --exp-screen and --exp-floor.
        #[arg(
            long,
            requires = "force",
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_inputs",
                "exp_screen",
                "exp_floor",
            ]
        )]
        exp_settings_folds: Option<PathBuf>,
        /// Experiment, off by default (docs/selective-calling.md): after each
        /// dataset's evaluation, calibrate nested selective calling and
        /// abstention policies strictly inside each outer training fold (on
        /// random and lineage splits, or with --fold-file on the file's split)
        /// and write <dir>/<dataset>.<scheme>-s<seed>.selective.json with zero
        /// genome ids. Reports, fold file results and every fit are those of a
        /// run without it. Refused beside --learner-seed, the --exp-tie-*
        /// options, --exp-null-refit, --exp-mic, --exp-cohort, --exp-inputs,
        /// --exp-screen, --exp-floor and --exp-settings.
        #[arg(
            long,
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_inputs",
                "exp_screen",
                "exp_floor",
                "exp_settings",
            ]
        )]
        exp_selective: Option<PathBuf>,
        /// Opt-in Wave 8D clinical calibration layer beside `--exp-selective`:
        /// fold-safe Platt scaling, Bayes target-prevalence prior-odds shift,
        /// asymmetric clinical cost thresholding, and fixed-temperature LSWC sets.
        #[arg(long, requires = "exp_selective")]
        exp_selective_clinical_cal: bool,
        /// Optional target deployment resistance prevalence in `(0, 1)` for
        /// Wave 8D Bayes prior-odds shift & LSWC under `--exp-selective`.
        #[arg(long, requires = "exp_selective", value_parser = parse_unit_alpha)]
        exp_selective_target_prior: Option<f64>,
        /// Asymmetric clinical FN:FP cost ratio for Wave 8D clinical calling
        /// under `--exp-selective` (`3.0` primary `t*=0.25`, `5.0` high-acuity `t*=0.167`).
        #[arg(long, requires = "exp_selective")]
        exp_selective_cost_ratio: Option<f64>,
        /// Experiment, off by default (`grm::learn::burden_neighborhood`):
        /// after each dataset's evaluation, run burden unit collapse/scan +
        /// familiar neighborhood search + HierarchicalR silencing strictly
        /// inside each outer training fold (using lineage clusters as cluster
        /// intercepts) and write <dir>/<dataset>.<scheme>-s<seed>.burden.json.
        /// Reports, fold file results, EVALUATION_REVISION (14) and every fit
        /// are those of a run without it.
        #[arg(
            long,
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_inputs",
                "exp_screen",
                "exp_floor",
                "exp_settings",
            ]
        )]
        exp_burden: Option<PathBuf>,
        /// Optional JSON unit/LoF/AA/copy-number/familiar-catalog definitions
        /// (`BurdenUnitsFile`) for `--exp-burden`. When omitted, derives a
        /// deterministic fallback partition strictly on each outer fold's
        /// training set (top screened features as familiar set + remaining
        /// matrix rows as Block K).
        #[arg(long, requires = "exp_burden")]
        exp_burden_units: Option<PathBuf>,
        /// Family-wise significance level for `--exp-burden` unit scan and
        /// familiar-neighborhood search (default 0.05).
        #[arg(
            long,
            default_value_t = 0.05,
            requires = "exp_burden",
            allow_negative_numbers = true,
            value_parser = parse_unit_alpha
        )]
        exp_burden_alpha: f64,
        /// Off by default: evaluate native Rust ElasticNet and fold-safe
        /// Simplex/StackedLogistic combiners alongside each split via
        /// `exp_engine::evaluate_split` (no optional program matrix on CLI;
        /// `evaluate_split_with_program` is library API), publishing
        /// aggregate-only zero-ID `grm-exp-engine-v1` split sidecars
        /// (`<dataset>.<scheme>-s<seed>.<identity_tag>.gen-<gen_id>.engine.json`),
        /// a companion- and sidecar-root-bound generation manifest
        /// (`grm-exp-publication-manifest-v3`, upgraded from earlier
        /// experimental formats; `<key32>.exp-manifest.json`, discoverable via
        /// `exp_engine::manifest_path` and
        /// `exp_engine::read_committed_generation`), and transient
        /// recovery/retirement journals (`.gen-journal.*`, `.gen-jtmp.*`,
        /// `.gen-retire.*`, `.gen-rtmp.*`, excluding companion file payload
        /// bytes—recording only SHA-256 digests and byte lengths for companion
        /// content alongside structural recovery metadata and verbatim
        /// caller-supplied companion filenames) in `<dir>`. `<dir>` and
        /// companion/dataset/scheme/auxiliary filenames are preflight-checked
        /// before creating output or sidecar directories or locks (rejecting
        /// unresolved `..` through missing or non-directory components and
        /// ensuring `<dir>` is distinct from and does not contain any companion
        /// output parent directory or sit at/under a companion leaf or reserved
        /// `.grm-exp.*` path); cached-report reads use non-blocking
        /// `O_NOFOLLOW` regular-file checks, stale-report replacements
        /// revalidate unchanged observed identity under the exclusive companion
        /// lock, and skipped-dataset retirement serializes companion and
        /// committed-generation removal under that lock (persisting
        /// `RetireJournal` + `ActiveTx` with `retire_plan_sha256` before the
        /// first unlink when a committed manifest exists, or unlinking an
        /// ordinary report directly under lock + parent sync otherwise). Companion snapshots (root-scoped with
        /// `.r<root16>`), staging temps, pre-existing backups, the
        /// active-transaction marker, and the cooperative per-companion publish
        /// lock stay in the companion output's own directory under the reserved
        /// `.grm-exp.` namespace with a fixed-length 128-bit hashed owner
        /// prefix (`.grm-exp.<sha256_32(comp_name)>`). Switching between
        /// experimental manifest/lock format versions—or across builds even
        /// within v3 when pending pre-digest retirement or replacement
        /// transactions lack `retire_plan_sha256`/`superseded_plan_sha256`—
        /// requires quiescence and resolution of any pending transactions
        /// first. Refused beside incompatible or early-returning trial modes;
        /// cached current reports require `--force`.
        #[arg(
            long,
            conflicts_with_all = [
                "exp_mic",
                "exp_cohort",
                "exp_inputs",
                "exp_screen",
                "exp_floor",
                "exp_settings",
                "exp_tie_out",
                "exp_null_refit",
                "exp_selective",
                "exp_burden",
                "exp_bundle_report",
            ]
        )]
        exp_engine: Option<PathBuf>,
        /// Off by default (docs/prediction-contract.md, Saved models): write
        /// each dataset's final forest, boosted model and lasso whole, with a
        /// k-mer for every feature they use, to <dir>/<dataset>.models.json,
        /// for `grm predict --models`. Reports and every fit are those of a
        /// run without it. Needs --force, so no kept report skips its file.
        /// Refused beside --fold-file, --exp-mic, --exp-cohort,
        /// --exp-inputs, --exp-screen, --exp-floor and --exp-settings, which
        /// write no report or fit no report's final models.
        #[arg(
            long,
            requires = "force",
            conflicts_with_all = [
                "fold_file",
                "exp_mic",
                "exp_cohort",
                "exp_inputs",
                "exp_screen",
                "exp_floor",
                "exp_settings",
            ]
        )]
        save_models: Option<PathBuf>,
        /// Experiment, off by default: run the sister-clade interval-censored
        /// ΔMIC test across independent origins (`grm::learn::delta_mic_sister`)
        /// on each dataset's curated MIC cohort and write
        /// `<dir>/<dataset>.delta_mic.json`. Uses `--exp-tree` when supplied, or
        /// builds a rooted binary UPGMA tree from the active MIC cohort's
        /// projected genotype matrix. Does not alter default `grm learn`,
        /// existing `micplan` arms, or `EVALUATION_REVISION = 14`.
        #[arg(
            long,
            conflicts_with_all = [
                "fold_file",
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_pick",
                "exp_inputs",
                "exp_screen",
                "exp_floor",
                "exp_settings",
                "exp_settings_folds",
                "exp_selective",
                "save_models",
                "exp_burden",
                "exp_bundle_report",
            ]
        )]
        exp_delta_mic: Option<PathBuf>,
        /// Optional rooted Newick tree file for `--exp-delta-mic`. When omitted,
        /// a rooted binary UPGMA tree is built from the active MIC cohort's
        /// genotype matrix.
        #[arg(long, requires = "exp_delta_mic")]
        exp_tree: Option<PathBuf>,
        /// Optional TSV or JSONL (plain or `.gz`) mapping `genome_id` to
        /// `lab_id` and optional `rep2` repeat-plate MIC reading for
        /// `--exp-delta-mic`.
        #[arg(long, requires = "exp_delta_mic")]
        exp_lab_file: Option<PathBuf>,
        /// Experiment, off by default (`grm::learn::bundle_report`): freeze a
        /// label-free `BundleDictionary` from the dataset matrix, stable
        /// canonical k-mer names, and reference mask before inspecting any
        /// model display, and write `<dir>/<dataset>.<scheme>-s<seed>.bundles.json`
        /// for each outer split (`random`, `lineage`) and for fitted final
        /// models (`final`), or
        /// `<dir>/<dataset>.<scheme>-s<seed>-f<sha12>.bundles.json` with
        /// `--fold-file`. Leaves every rev14 report, saved model, feature
        /// order, and score unchanged. Refused beside `--learner-seed`, the
        /// `--exp-tie-*` options, `--exp-null-refit`, `--exp-mic`,
        /// `--exp-cohort`, `--exp-pick`, `--exp-inputs`, `--exp-screen`,
        /// `--exp-floor`, and `--exp-settings`.
        #[arg(
            long,
            conflicts_with_all = [
                "learner_seed",
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
                "exp_mic",
                "exp_cohort",
                "exp_pick",
                "exp_inputs",
                "exp_screen",
                "exp_floor",
                "exp_settings",
            ]
        )]
        exp_bundle_report: Option<PathBuf>,
        /// Near-tie identifiability band for `--exp-bundle-report`: one of
        /// `0.975`, `0.95` (default), `0.90`, or `0.85`.
        #[arg(
            long,
            default_value_t = grm::learn::bundle_report::DEFAULT_BAND,
            value_parser = parse_bundle_band,
            requires = "exp_bundle_report"
        )]
        exp_bundle_band: f64,
        /// With `--exp-bundle-report`, run the matched `TieRule::Float` vs
        /// `TieRule::Exact` tree-learner comparison with `TraceSplits` on each
        /// outer split and attach `tie_sensitivity_summary`. Refused beside
        /// `--exp-tie-*` and `--exp-null-refit`.
        #[arg(
            long,
            requires = "exp_bundle_report",
            conflicts_with_all = [
                "exp_tie_rule",
                "exp_tie_trace",
                "exp_tie_out",
                "exp_null_refit",
            ]
        )]
        exp_bundle_tie_check: bool,
        /// Opt-in Wave 8E `--catalog-v2` rule fixes: folds space/underscore
        /// tokens (`FUSIDIC_ACID` <-> `FUSIDIC ACID`) and enables the verified
        /// species/gene-scoped overrides (`aac(3)-IId` -> tobramycin in E. coli;
        /// `pbp2x_I371T`/`pbp2x_N605T` -> cefuroxime & `pbp2x_I371T` ->
        /// meropenem in S. pneumoniae). Off by default so rev14 reports remain
        /// byte-for-byte identical.
        #[arg(long)]
        catalog_v2: bool,
    },
    /// Run fetch, count, structure, matrix, and learn for each species, then
    /// build the report. Stages skip work that is already on disk.
    Pipeline {
        /// Species slugs; every curated species when omitted.
        #[arg(long, value_delimiter = ',')]
        species: Vec<String>,
        #[arg(long, default_value_t = 8)]
        workers: usize,
        /// k-mer length to count, cluster and learn at. Stages built at
        /// another k are recounted and rebuilt at this one.
        #[arg(
            long,
            default_value_t = PIPELINE_K,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k: usize,
        /// Retained-feature budget (see `grm learn`).
        #[arg(long, default_value_t = DEFAULT_SCREENED_FEATURES, value_parser = RangedU64ValueParser::<usize>::new().range(1..))]
        screened_features: usize,
        /// Delete each species' ksets after its datasets are learned, to cap
        /// disk use at one species' ksets (re-creatable with `grm count`).
        #[arg(long, conflicts_with = "disk_sparse")]
        drop_ksets: bool,
        /// Count and merge one column block at a time, keeping 30 GiB free.
        #[arg(long)]
        disk_sparse: bool,
        /// Genomes per sparse block; a multiple of 64 (default 256).
        #[arg(long, requires = "disk_sparse", value_parser = parse_block_width)]
        block_width: Option<usize>,
        /// Count without catalog gene calls when the AMRFinderPlus catalog
        /// does not load, instead of stopping (see `grm count`).
        #[arg(long)]
        allow_missing_catalog: bool,
    },
    /// Score one arm of an input comparison on one dataset: its feature
    /// blocks, encoded and assembled per outer fold, and every learner on the
    /// reference arm's fold plans (`grm::ablate::arm`). Writes contract §4
    /// prediction rows, run records and plans under --out. The species must
    /// be counted and built (count, structure, matrix) in the data root.
    Arm {
        #[arg(long)]
        species: String,
        #[arg(long)]
        dataset: String,
        /// The arm's name in prediction rows and contrasts.
        #[arg(long)]
        arm: String,
        /// Feature blocks: K, C, H, P (N and X have no source).
        #[arg(long, value_delimiter = ',', default_value = "K")]
        blocks: Vec<String>,
        /// Retained-feature budget (see `grm learn`).
        #[arg(long, default_value_t = DEFAULT_SCREENED_FEATURES, value_parser = RangedU64ValueParser::<usize>::new().range(1..))]
        screened_features: usize,
        #[arg(long, default_value_t = 1, value_parser = RangedU64ValueParser::<u32>::new().range(1..=100))]
        repeats: u32,
        /// How this arm pairs with the reference arm.
        #[arg(long, value_enum, default_value_t = PairingArg::SamePlan)]
        pairing: PairingArg,
        /// The reference arm's --out folder; omit for the reference itself.
        #[arg(long)]
        reference: Option<PathBuf>,
        /// A cohort arm's balanced-subsample seed (default: the reference
        /// plan's repeat seed).
        #[arg(long)]
        balance_seed: Option<u64>,
        /// Seed the learners' own draws with this instead of the plan's
        /// repeat seed, every partition unchanged (the calibration twin).
        #[arg(long)]
        learner_seed: Option<u64>,
        /// Score the reference's outer folds with inner folds and tuning
        /// holdouts drawn from this seed (the retuned twin; same_plan only).
        #[arg(long)]
        tuning_seed: Option<u64>,
        /// Write training.jsonl: each outer fold's training genome ids.
        #[arg(long)]
        trace_training: bool,
        /// The species grouping every arm splits on: the structure.json of
        /// one `grm structure` over the species' eligible pool (a cohort arm
        /// needs it).
        #[arg(long)]
        groups: Option<PathBuf>,
        #[arg(long)]
        out: PathBuf,
    },
    /// Experiment, off by default (docs/input-arms.md, plan block C3): one
    /// species' label-free build for a matrix arm of `grm learn
    /// --exp-inputs`, over every genome of its species matrix and in its
    /// column order. `counts`: the 31-mers a genome's assembly holds 2 or
    /// more times. `aa`: the amino-acid 10-mers of Prodigal's proteins in
    /// --proteins, each held to GRM's own table 11 translation. `unitigs`:
    /// the graph over every 31-mer of the species' ksets, GRM's own
    /// (--graph grm, compared with --outside-unitigs when given) or an
    /// outside build's FASTA (--graph outside), and each genome's unitigs
    /// held whole. Writes <out>/matrix, <out>/build.json (counts only) and
    /// <out>/genomes.tsv. Reads no label.
    ExpInputBuild {
        #[arg(value_enum)]
        kind: BuildKindArg,
        #[arg(long)]
        species: String,
        #[arg(long)]
        out: PathBuf,
        /// Prodigal's `<genome id>.faa` files, for `aa`.
        #[arg(long)]
        proteins: Option<PathBuf>,
        /// Whose graph the unitig matrix reads, for `unitigs`.
        #[arg(long, value_enum)]
        graph: Option<GraphArg>,
        /// An outside build's unitigs FASTA: the graph with --graph
        /// outside, compared with GRM's with --graph grm.
        #[arg(long)]
        outside_unitigs: Option<PathBuf>,
    },
    /// Apply one dataset report's final models, frozen, to genomes, as
    /// docs/prediction-contract.md defines: one JSON line per genome and
    /// learner, with each model feature's published k-mer found or not
    /// found. Fits nothing and reads no network.
    Predict {
        /// A dataset report that `grm learn` wrote or `grm report` served.
        #[arg(long)]
        report: PathBuf,
        /// Assemblies (FASTA, gzip or plain), counted at the report's k.
        #[arg(long, value_delimiter = ',')]
        fasta: Vec<PathBuf>,
        /// Ksets that `grm count` wrote at the report's k.
        #[arg(long, value_delimiter = ',')]
        kset: Vec<PathBuf>,
        /// The species matrix the report was learned from
        /// (<data>/species/<slug>/matrix). With it, each row also counts how
        /// many of every feature's k-mers the genome carries.
        #[arg(long)]
        matrix: Option<PathBuf>,
        /// Learners to apply; every complete one when omitted. A learner
        /// whose published form is not a complete model is refused.
        #[arg(long, value_enum, value_delimiter = ',')]
        learners: Vec<LearnerArg>,
        /// The report's saved models (`grm learn --save-models`): adds the
        /// forest (rf), boosted model (gbt) and whole lasso, once the file
        /// is held to the report. Rows then name grm-predict-2.
        #[arg(long)]
        models: Option<PathBuf>,
        /// Output file; standard output when omitted.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Build the dashboard data under <data>/report.
    Report {
        /// Published Kover results to compare against. The default is
        /// relative to the working folder; a missing file is an error.
        #[arg(long, default_value = KOVER_RESULTS)]
        kover: PathBuf,
    },
    /// Write each dataset's projected matrix, its random and lineage fold
    /// plans, and the forest's screened rows of each outer fold under
    /// --out/<dataset id>/, for a learner outside GRM
    /// (docs/dataset-export.md). Fits nothing. The species must be counted
    /// and built (count, structure, matrix).
    Export {
        #[arg(long)]
        species: String,
        /// Only these antibiotics or dataset ids. A name that matches no
        /// dataset of the species stops the export.
        #[arg(long, value_delimiter = ',')]
        only: Vec<String>,
        /// Retained-feature budget (see `grm learn`).
        #[arg(long, default_value_t = DEFAULT_SCREENED_FEATURES, value_parser = RangedU64ValueParser::<usize>::new().range(1..))]
        screened_features: usize,
        /// Seed of the fold plans and holdouts written, as `grm learn
        /// --seed` takes it: the plans are the ones `grm learn --seed`
        /// scores. The matrix, the cohort and the screening rule do not
        /// depend on it. At the default every byte written is the same as
        /// with no flag; dataset.json's `seed` and input fingerprint hold
        /// the value either way, and no key is added.
        #[arg(long, default_value_t = RELEASE_SEED)]
        seed: u64,
        #[arg(long)]
        out: PathBuf,
        /// Replace matrix.bin and dataset.json in dataset directories that
        /// already exist under --out, instead of stopping.
        #[arg(long)]
        force: bool,
    },
    /// Write offline 95% Clopper-Pearson intervals for each learner row's
    /// VME and ME under <data>/report/intervals/, one file per dataset report
    /// that index.json lists, each pinned to its report's SHA-256 and counts.
    /// No report file changes.
    Intervals,
    /// Write what two predictors that read no genome reach on each dataset
    /// report's own folds under <data>/report/baselines/, one file per
    /// dataset report that index.json lists, each pinned to its report's
    /// SHA-256 and evaluation revision: constants at the training folds'
    /// median and mode MIC beside the MIC model, and lineage identity beside
    /// each split; and <data>/report/baselines.json for the pages that show
    /// many datasets, pinned to index.json's SHA-256. A dataset whose rebuilt
    /// MIC folds contradict its report is refused alone, and the command
    /// then exits nonzero. Run it after `grm report`. Fits nothing; no report
    /// file changes.
    Baselines,
    /// Write each indexed dataset report's provenance under
    /// <data>/report/provenance/: its samples' BV-BRC dates (`grm fetch
    /// genome-dates`) and record details (curated/provenance.jsonl), pinned to
    /// the report's SHA-256 and evaluation revision. No report file changes.
    Provenance {
        /// Write nothing; fail unless every provenance file's pins match the
        /// report and the inputs as they are now.
        #[arg(long)]
        check: bool,
    },
    /// Write the dashboard's research file: the revision-5 MIC baseline and
    /// selective-calling results under <data>/research, each with a guard on
    /// the revision-5 cohort it describes.
    Research {
        /// The revision-5 dataset reports that
        /// <data>/research/RESEARCH-SNAPSHOT-SHA256SUMS lists.
        #[arg(long)]
        revision5_reports: PathBuf,
        /// Output file, served beside the report as research.json.
        #[arg(long)]
        out: PathBuf,
    },
    /// Cross-database deduplication: build a versioned reference index or
    /// screen an external batch against reference indices (docs/dedup-tool.md).
    Dedup {
        #[command(subcommand)]
        what: Dedup,
    },
    /// Serve the built dashboard (web/dist) with its report data.
    Serve {
        #[arg(long, default_value = "web/dist")]
        app: PathBuf,
        #[arg(long, default_value_t = 8640)]
        port: u16,
    },
    /// Run burden unit collapse/scan, familiar-neighborhood search, and
    /// HierarchicalR silencing on a structured JSON specification
    /// (`grm::learn::burden_neighborhood::run_spec`).
    Burden {
        /// Path to the JSON specification (`BurdenSpec`).
        #[arg(long)]
        input: PathBuf,
        /// Path to write the JSON report (`BurdenSpecReport`).
        #[arg(long)]
        out: PathBuf,
    },
    /// Build a masked feature-bundle and optional tie-sensitivity report from
    /// a JSON specification (`grm::learn::bundle_report`). Fits no model and
    /// modifies no existing report.
    BundleReport {
        /// Input JSON specification: binary matrix, unique stable feature
        /// names, display sets, and optional matched Float/Exact split results.
        #[arg(long)]
        input: PathBuf,
        /// Output JSON report path.
        #[arg(long)]
        out: PathBuf,
    },
    /// Run opt-in clinical MIC data-forensics audit (mislabeled disc zones,
    /// constant scale multipliers, ordinal SIR codes, implicit strip ceilings,
    /// silent intermediate collapse, and ECOFF borderline jitter PPV) and
    /// optionally write harmonized 1x MIC records.
    MicAudit {
        /// Input MIC records file (TSV with header or JSONL, plain or `.gz`).
        #[arg(long)]
        input: PathBuf,
        /// Output path for the deterministic `ForensicsReport` JSON.
        #[arg(long)]
        out: PathBuf,
        /// Optional second TSV/JSONL cohort (e.g. binary-collapsed downstream
        /// calls) matched on `sample_id` to audit silent `I -> R`/`I -> S`
        /// collapse against `--input`.
        #[arg(long)]
        compare_input: Option<PathBuf>,
        /// Optional ECOFF concentration in mg/L (positive finite float) to run
        /// the borderline jitter and single-test PPV inflation audit.
        #[arg(long, allow_negative_numbers = true)]
        ecoff: Option<f64>,
        /// Laboratory repeatability jitter standard deviation in log2
        /// dilutions (used with `--ecoff`).
        #[arg(
            long,
            default_value_t = grm::mic_forensics::DEFAULT_SIGMA_LAB,
            allow_negative_numbers = true
        )]
        sigma_lab: f64,
        /// Optional output TSV path for harmonized MIC records.
        #[arg(long)]
        harmonized_out: Option<PathBuf>,
        /// Comma-separated candidate scale multipliers tested for constant
        /// scale-shift detection.
        #[arg(
            long,
            value_delimiter = ',',
            default_values_t = grm::mic_forensics::DEFAULT_SCALE_FACTORS.to_vec()
        )]
        scale_factors: Vec<f64>,
    },
    /// Count canonical k-mers (`k = 5..=64`) and archive, expand, preflight,
    /// inspect, convert (`convert-v1`), combine (`op`), export
    /// (`matrix-export`), build core panels (`build-core-panel`), and extract
    /// dosage (`dosage`) on verified k-mer tables (`.grk`, `.ktab`,
    /// `.prof.bin`, `.spss`) and legacy `.kset` v1 inputs (`archive`, `op`,
    /// and `matrix-export` refuse unchecked `.kset` v1 without
    /// `--allow-unchecked-kset`).
    Kcount(grm::kcount::KcountArgs),
    /// Run the sister-clade interval-censored ΔMIC test across independent
    /// origins (`grm::learn::delta_mic_sister`) on a standalone JSON bundle.
    DeltaMic {
        /// Input JSON bundle (`sample_ids`, binary `features` matrix + optional
        /// `feature_names`, interval-censored `mics`, optional `rep2`,
        /// `lab_ids`, `tip_ids`, `newick`, `distance_metric`, `config`).
        #[arg(long)]
        input: PathBuf,
        /// Output path for the complete `delta_mic_sister` report JSON.
        #[arg(long)]
        out: PathBuf,
        /// Optional rooted Newick tree file (overrides any `newick` field in
        /// `--input`; when neither is supplied, builds a rooted binary UPGMA
        /// tree from the feature matrix).
        #[arg(long)]
        tree: Option<PathBuf>,
    },
    /// Fit interval-censored Tobit L2 MLE and/or Laplace-EM crossed random-effects
    /// Tobit models from a JSON specification and write a JSON report.
    Tobit {
        /// Input JSON specification (`grm::learn::tobit_mic::TobitCliSpec`).
        #[arg(long)]
        input: PathBuf,
        /// Output JSON report path.
        #[arg(long)]
        out: PathBuf,
    },
    /// Run the four-layer surveillance pipeline (Layer 1 wild-type baseline
    /// recalibration, Layer 2 intactness/on-switch/epistasis encoding, Layer 3
    /// raw-read triage, and Layer 4 joint two-sideways historical monitoring)
    /// from a JSON specification and write a JSON report.
    Surveillance {
        /// Input JSON specification (`grm::surveillance_pipeline::SurveillanceCliSpec`).
        #[arg(long)]
        input: PathBuf,
        /// Output JSON report path.
        #[arg(long)]
        out: PathBuf,
    },
}

#[derive(Subcommand)]
enum Dedup {
    /// Build a compact versioned reference index (`grm-dedup-index-v1`) with a
    /// SHA-256 receipt from genome metadata, optional sidecar provenance
    /// (`genome_provenance.jsonl`), and optional FASTA / `counted.json` /
    /// `species-check/sketches/` inputs. Never modifies `genomes.jsonl`.
    Index {
        /// One or more genome metadata JSONL files (e.g. `bvbrc/genomes.jsonl`).
        #[arg(long)]
        metadata: Vec<PathBuf>,
        /// Optional sidecar provenance JSONL (`genome_provenance.jsonl`) with
        /// `sra_accession`, `bioproject_accession`, `strain`, `pmid`/`publication`,
        /// `subject_id`, and additional accessions.
        #[arg(long)]
        provenance: Option<PathBuf>,
        /// Optional newline-delimited genome id allowlist.
        #[arg(long)]
        genome_ids: Option<PathBuf>,
        /// Optional directory of FASTA files (`<id>.fna.gz`, `.fna`, `.fa.gz`,
        /// `.fa`, `.fasta.gz`, `.fasta`) fingerprinted in memory.
        #[arg(long)]
        fasta_dir: Option<PathBuf>,
        /// Optional `counted.json` file(s) or `species/` directory holding
        /// `*/counted.json`.
        #[arg(long)]
        counted: Vec<PathBuf>,
        /// Optional `species-check/sketches/` directory of `<id>.json` sketches.
        #[arg(long)]
        sketches_dir: Option<PathBuf>,
        /// Label identifying this reference cohort in screen outputs.
        #[arg(long, default_value = "reference")]
        source_label: String,
        #[arg(
            long,
            default_value_t = grm::dedup::DEFAULT_K_DIGEST,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k_digest: usize,
        #[arg(
            long,
            default_value_t = grm::dedup::DEFAULT_K_SKETCH,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k_sketch: usize,
        #[arg(
            long,
            default_value_t = grm::dedup::DEFAULT_SKETCH_SIZE,
            value_parser = RangedU64ValueParser::<usize>::new().range(1..)
        )]
        sketch_size: usize,
        /// Optional worker thread count (defaults to Rayon global pool / RAYON_NUM_THREADS).
        #[arg(
            long,
            value_parser = RangedU64ValueParser::<usize>::new().range(1..)
        )]
        threads: Option<usize>,
        /// Output directory for `manifest.json` and `records.jsonl`.
        #[arg(long)]
        out: PathBuf,
    },
    /// Screen a query batch against one or more reference indices and run
    /// within-batch connected-component deduplication and longitudinal patient
    /// grouping. Does not query unopened sealed records.
    Screen {
        /// One or more reference index directories (or `manifest.json` paths).
        #[arg(long)]
        reference: Vec<PathBuf>,
        /// Query metadata JSONL (canonical `grm dedup` format or portal adapter output).
        #[arg(long)]
        query: PathBuf,
        /// Optional directory of query FASTA files fingerprinted in memory.
        #[arg(long)]
        query_fasta_dir: Option<PathBuf>,
        /// Optional directory of precomputed query `<id>.json` sketches.
        #[arg(long)]
        query_sketches_dir: Option<PathBuf>,
        /// Optional INSDC/ENA/NCBI accession alias map(s) (TSV or JSONL).
        #[arg(long)]
        synonym_map: Vec<PathBuf>,
        /// Optional JSON file of species-specific `(near_dup_threshold, close_relative_threshold)`
        /// overrides.
        #[arg(long)]
        thresholds: Option<PathBuf>,
        /// Unvalidated default Mash near-duplicate cut-off for species absent from `--thresholds`.
        #[arg(long, default_value_t = grm::dedup::DEFAULT_NEAR_DUP_THRESHOLD)]
        near_dup_threshold: f64,
        /// Unvalidated default Mash close-relative review cut-off for species absent from `--thresholds`.
        #[arg(long, default_value_t = grm::dedup::DEFAULT_CLOSE_RELATIVE_THRESHOLD)]
        close_relative_threshold: f64,
        /// k-mer length for canonical digests when no reference index is given.
        #[arg(
            long,
            default_value_t = grm::dedup::DEFAULT_K_DIGEST,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k_digest: usize,
        /// k-mer length for MinHash sketches when no reference index is given.
        #[arg(
            long,
            default_value_t = grm::dedup::DEFAULT_K_SKETCH,
            value_parser = RangedU64ValueParser::<usize>::new().range(MIN_K as u64..=MAX_K as u64)
        )]
        k_sketch: usize,
        /// Bottom-s MinHash sketch size when no reference index is given.
        #[arg(
            long,
            default_value_t = grm::dedup::DEFAULT_SKETCH_SIZE,
            value_parser = RangedU64ValueParser::<usize>::new().range(1..)
        )]
        sketch_size: usize,
        /// Number of lowest sketch hashes indexed in `SketchIndex` postings.
        #[arg(
            long,
            default_value_t = grm::dedup::DEFAULT_INDEX_HASHES,
            value_parser = RangedU64ValueParser::<usize>::new().range(1..)
        )]
        index_hashes: usize,
        /// Opt-in Stage-2 exact canonical k-mer Jaccard tie-break directory of
        /// reference FASTA assemblies for pairs inside the ambiguous Wilson
        /// error band (Wave 8E ultra-clonal M. tuberculosis tie-break).
        #[arg(long)]
        stage2_exact_ref_fasta_dir: Option<PathBuf>,
        /// Exact canonical k-mer length for Stage-2 tie-break (`21` or `31`; default `21`).
        #[arg(
            long,
            requires = "stage2_exact_ref_fasta_dir",
            value_parser = ["21", "31"]
        )]
        stage2_exact_k: Option<String>,
        /// Optional worker thread count (defaults to Rayon global pool / RAYON_NUM_THREADS).
        #[arg(
            long,
            value_parser = RangedU64ValueParser::<usize>::new().range(1..)
        )]
        threads: Option<usize>,
        /// Output directory for `summary.json`, `decisions.jsonl`,
        /// `components.json`, and `subject_groups.json`.
        #[arg(long)]
        out: PathBuf,
    },
}

#[derive(Subcommand)]
enum Fetch {
    /// Every laboratory-method AMR record.
    Amr,
    /// Metadata for every genome that has an AMR record.
    Genomes,
    /// The NCBI AMRFinderPlus reference gene catalog.
    Catalog,
    /// BV-BRC's date_inserted and completion_date for every genome in
    /// species/*/genomes.txt, into bvbrc/genome_dates.jsonl with a manifest
    /// that pins it. genomes.jsonl is not changed.
    GenomeDates,
    /// Assemblies for the genomes `curate` selected.
    Fasta {
        /// Species slugs (from curated/species.json); all when omitted.
        #[arg(long, value_delimiter = ',')]
        species: Vec<String>,
        #[arg(long, default_value_t = 8)]
        workers: usize,
    },
}

fn main() -> Result<()> {
    run(Cli::parse())
}

fn run(cli: Cli) -> Result<()> {
    let layout = Layout::new(&cli.data);
    match cli.command {
        Command::Fetch { what } => fetch(&layout, what),
        Command::Curate {
            cap,
            min_class,
            sigdrug_vocabulary,
            selection,
            label_rule,
            selection_seed,
            stratum,
            breakpoint_table,
        } => {
            let rule = selection_rule(selection, selection_seed, stratum)?;
            run_curate_with(
                &layout,
                cap,
                min_class,
                sigdrug_vocabulary,
                &rule,
                label_rule.into(),
                breakpoint_table.as_deref(),
            )
        }
        Command::SpeciesCheck { sketch_only, reset } => species_check(&layout, sketch_only, reset),
        Command::Count {
            species,
            k,
            allow_missing_catalog,
        } => {
            require_catalog(&layout, k, allow_missing_catalog)?;
            species.iter().try_for_each(|s| count(&layout, s, k))
        }
        Command::Structure {
            species,
            input_format,
        } => species
            .iter()
            .try_for_each(|s| structure_with(&layout, s, input_format.into())),
        Command::Matrix {
            species,
            min_support,
            column_blocks,
            input_format,
            disk_sparse,
            block_width,
            allow_missing_catalog,
        } => {
            if disk_sparse {
                let width = block_width.unwrap_or(256);
                species.iter().try_for_each(|s| {
                    matrix_sparse(&layout, s, min_support, width, allow_missing_catalog)
                })
            } else {
                species.iter().try_for_each(|s| {
                    matrix_with(&layout, s, min_support, column_blocks, input_format.into())
                })
            }
        }
        Command::Learn {
            species,
            only,
            force,
            screened_features,
            seed,
            fold_file,
            fold_out,
            exp_mic,
            exp_mic_out,
            exp_mic_groups,
            exp_mic_program_tables,
            exp_mic_program_column,
            exp_mic_program_rows,
            exp_mic_program_version,
            exp_mic_site_file,
            exp_mic_quality_file,
            ..
        } if !exp_mic.is_empty() => {
            let program = exp_mic_program_tables.map(|tables| grm::analysis::MicProgramConfig {
                tables,
                column: exp_mic_program_column.into(),
                rows: exp_mic_program_rows.into(),
                catalog_version: exp_mic_program_version,
            });
            let tobit_re = (exp_mic_site_file.is_some() || exp_mic_quality_file.is_some())
                .then_some(grm::analysis::MicTobitReConfig {
                    site_file: exp_mic_site_file,
                    quality_file: exp_mic_quality_file,
                });
            learn_mic_with_tobit(
                &layout,
                &species,
                &only,
                force,
                screened_features,
                seed,
                fold_file.as_deref().zip(fold_out.as_deref()),
                exp_mic_out.as_deref(),
                exp_mic_groups.as_deref(),
                program.as_ref(),
                tobit_re.as_ref(),
                &exp_mic,
            )
        }
        Command::Learn {
            species,
            only,
            force,
            screened_features,
            seed,
            exp_delta_mic: Some(out),
            exp_tree,
            exp_lab_file,
            ..
        } => learn_delta_mic(
            &layout,
            &species,
            &only,
            force,
            screened_features,
            seed,
            &out,
            exp_tree.as_deref(),
            exp_lab_file.as_deref(),
        ),
        Command::Learn {
            species,
            only,
            force,
            screened_features,
            seed,
            exp_cohort: Some(cohorts),
            exp_cohort_out: Some(out),
            ..
        } => learn_cohorts(
            &layout,
            &species,
            &only,
            force,
            screened_features,
            seed,
            &cohorts,
            &out,
        ),
        Command::Learn {
            species,
            force,
            screened_features,
            fold_file: Some(fold_file),
            fold_out: Some(fold_out),
            exp_pick,
            exp_pick_inner,
            exp_pick_tie,
            exp_inputs,
            exp_program_tables,
            exp_input_matrix,
            exp_program_column,
            exp_program_rows,
            exp_screen,
            exp_floor,
            exp_settings,
            exp_study_file,
            exp_settings_folds,
            exp_selective,
            exp_selective_clinical_cal,
            exp_selective_target_prior,
            exp_selective_cost_ratio,
            exp_burden,
            exp_burden_units,
            exp_burden_alpha,
            exp_bundle_report,
            exp_bundle_band,
            exp_bundle_tie_check,
            catalog_v2,
            exp_engine,
            ..
        } => {
            if catalog_v2 {
                grm::catalog::enable_catalog_v2();
            }
            if let Some(dir) = &exp_pick {
                grm::learn::inner_pick::enable(dir, exp_pick_inner, exp_pick_tie.into())?;
            }
            if let Some(arm) = exp_inputs {
                enable_input_arm(
                    &species,
                    arm,
                    exp_program_tables.as_deref(),
                    exp_input_matrix.as_deref(),
                    exp_program_column,
                    exp_program_rows,
                    exp_pick.as_deref(),
                    exp_pick_inner,
                    exp_settings.is_some().then_some(fold_out.as_path()),
                )?;
            }
            enable_screen_arm(
                exp_screen,
                exp_floor,
                screened_features,
                exp_pick.as_deref(),
                exp_pick_inner,
            )?;
            if let Some(path) = &exp_settings {
                grm::learn::settings::enable_trials(path)?;
            }
            if let Some(dir) = &exp_settings_folds {
                grm::learn::settings::enable_folds(dir)?;
            }
            if let Some(dir) = &exp_selective {
                grm::learn::selective::enable(dir)?;
                if exp_selective_clinical_cal
                    || exp_selective_target_prior.is_some()
                    || exp_selective_cost_ratio.is_some()
                {
                    grm::learn::selective::enable_clinical_calibration(
                        grm::learn::selective::ClinicalCalibrationConfig {
                            target_prior: exp_selective_target_prior,
                            cost_ratio: exp_selective_cost_ratio
                                .unwrap_or(grm::learn::selective::PRIMARY_CLINICAL_COST_RATIO),
                            fixed_temp_lswc: true,
                        },
                    )?;
                }
            }
            if let Some(dir) = &exp_burden {
                grm::learn::burden_neighborhood::enable_exp(
                    dir,
                    exp_burden_units.as_deref(),
                    exp_burden_alpha,
                )?;
            }
            let _bundle_guard = exp_bundle_report
                .map(|out_dir| {
                    grm::learn::bundle_report::install_learn_config(
                        grm::learn::bundle_report::LearnBundleConfig {
                            out_dir,
                            band: exp_bundle_band,
                            tie_check: exp_bundle_tie_check,
                        },
                    )
                })
                .transpose()?;
            if let Some(dir) = &exp_engine {
                grm::learn::exp_engine::validate_cli_compat(
                    grm::learn::exp_engine::CliCompatFlags {
                        exp_mic: false,
                        exp_cohort: false,
                        exp_inputs: exp_inputs.is_some(),
                        exp_screen: exp_screen.is_some(),
                        exp_floor: exp_floor.is_some(),
                        exp_settings: exp_settings.is_some(),
                        exp_tie_out: false,
                        exp_null_refit: false,
                        exp_selective: exp_selective.is_some(),
                    },
                )?;
                preflight_exp_engine_learn_dirs(dir, std::slice::from_ref(&fold_out))?;
                grm::learn::exp_engine::enable(dir)?;
            }
            learn_fold_file(
                &layout,
                &species,
                &fold_file,
                &fold_out,
                force,
                screened_features,
                exp_study_file.as_deref(),
            )
        }
        Command::Learn {
            species,
            only,
            force,
            screened_features,
            seed,
            learner_seed,
            exp_tie_rule,
            exp_tie_trace,
            exp_tie_out,
            exp_null_refit,
            exp_pick,
            exp_pick_inner,
            exp_pick_tie,
            exp_inputs,
            exp_program_tables,
            exp_input_matrix,
            exp_program_column,
            exp_program_rows,
            exp_screen,
            exp_floor,
            exp_settings_folds,
            exp_selective,
            exp_selective_clinical_cal,
            exp_selective_target_prior,
            exp_selective_cost_ratio,
            exp_burden,
            exp_burden_units,
            exp_burden_alpha,
            exp_engine,
            save_models,
            exp_bundle_report,
            exp_bundle_band,
            exp_bundle_tie_check,
            catalog_v2,
            ..
        } => {
            if catalog_v2 {
                grm::catalog::enable_catalog_v2();
            }
            if let Some(dir) = &save_models {
                grm::saved_models::enable(dir)?;
            }
            let cfg = learn_config(screened_features, seed, learner_seed, exp_tie_rule.into());
            // Every species is checked before the first fit or trace line.
            for s in &species {
                refuse_exact_in_results(&layout, s, &cfg, exp_tie_out.as_deref())?;
            }
            if let Some(path) = &exp_tie_trace {
                grm::learn::tie::start_trace(path)
                    .with_context(|| format!("create {}", path.display()))?;
            }
            if let Some(path) = &exp_null_refit {
                grm::learn::null_refit::enable(path)?;
            }
            if let Some(dir) = &exp_pick {
                grm::learn::inner_pick::enable(dir, exp_pick_inner, exp_pick_tie.into())?;
            }
            if let Some(arm) = exp_inputs {
                enable_input_arm(
                    &species,
                    arm,
                    exp_program_tables.as_deref(),
                    exp_input_matrix.as_deref(),
                    exp_program_column,
                    exp_program_rows,
                    exp_pick.as_deref(),
                    exp_pick_inner,
                    None,
                )?;
            }
            enable_screen_arm(
                exp_screen,
                exp_floor,
                screened_features,
                exp_pick.as_deref(),
                exp_pick_inner,
            )?;
            if let Some(dir) = &exp_settings_folds {
                grm::learn::settings::enable_folds(dir)?;
            }
            if let Some(dir) = &exp_selective {
                grm::learn::selective::enable(dir)?;
                if exp_selective_clinical_cal
                    || exp_selective_target_prior.is_some()
                    || exp_selective_cost_ratio.is_some()
                {
                    grm::learn::selective::enable_clinical_calibration(
                        grm::learn::selective::ClinicalCalibrationConfig {
                            target_prior: exp_selective_target_prior,
                            cost_ratio: exp_selective_cost_ratio
                                .unwrap_or(grm::learn::selective::PRIMARY_CLINICAL_COST_RATIO),
                            fixed_temp_lswc: true,
                        },
                    )?;
                }
            }
            if let Some(dir) = &exp_burden {
                grm::learn::burden_neighborhood::enable_exp(
                    dir,
                    exp_burden_units.as_deref(),
                    exp_burden_alpha,
                )?;
            }
            let _bundle_guard = exp_bundle_report
                .map(|out_dir| {
                    grm::learn::bundle_report::install_learn_config(
                        grm::learn::bundle_report::LearnBundleConfig {
                            out_dir,
                            band: exp_bundle_band,
                            tie_check: exp_bundle_tie_check,
                        },
                    )
                })
                .transpose()?;
            if let Some(dir) = &exp_engine {
                grm::learn::exp_engine::validate_cli_compat(
                    grm::learn::exp_engine::CliCompatFlags {
                        exp_mic: false,
                        exp_cohort: false,
                        exp_inputs: exp_inputs.is_some(),
                        exp_screen: exp_screen.is_some(),
                        exp_floor: exp_floor.is_some(),
                        exp_settings: false,
                        exp_tie_out: exp_tie_out.is_some(),
                        exp_null_refit: exp_null_refit.is_some(),
                        exp_selective: exp_selective.is_some(),
                    },
                )?;
                let output_dirs: Vec<PathBuf> = species
                    .iter()
                    .map(|s| {
                        exp_tie_out
                            .clone()
                            .unwrap_or_else(|| grm::analysis::reports_dir(&layout, s, &cfg))
                    })
                    .collect();
                preflight_exp_engine_learn_dirs(dir, &output_dirs)?;
                grm::learn::exp_engine::enable(dir)?;
            }
            species
                .iter()
                .try_for_each(|s| learn_in(&layout, s, &only, force, &cfg, exp_tie_out.as_deref()))
        }
        Command::Pipeline {
            species,
            workers,
            k,
            screened_features,
            drop_ksets,
            disk_sparse,
            block_width,
            allow_missing_catalog,
        } => {
            require_catalog(&layout, k, allow_missing_catalog)?;
            require_kover(std::path::Path::new(KOVER_RESULTS))?;
            let slugs = if species.is_empty() {
                curated_species(&layout)?
            } else {
                species
            };
            let sparse = disk_sparse.then_some(block_width.unwrap_or(256));
            // The pipeline is the release's command: it always draws at the
            // release's seed and breaks ties by production's rule.
            let cfg = grm::learn::eval::EvalConfig {
                screened_features,
                ..Default::default()
            };
            for slug in &slugs {
                // Annotation reads reference assemblies, so the FASTA files
                // are fetched even when the matrix is already built.
                fetch(
                    &layout,
                    Fetch::Fasta {
                        species: vec![slug.clone()],
                        workers,
                    },
                )?;
                count_to_matrix_with_mode(&layout, slug, k, sparse, allow_missing_catalog)?;
                let learned = if disk_sparse {
                    learn_disk_sparse(&layout, slug, &cfg)
                } else {
                    learn(&layout, slug, &[], false, &cfg)
                };
                if let Err(e) = learned {
                    if !e.is::<grm::probes::KsetsUnreadable>() {
                        return Err(e);
                    }
                    if disk_sparse {
                        return Err(e.context(
                            "disk-sparse ksets were deleted after the matrix save; this species has kset-backed probe assays, so its probe wiring still needs a reviewed cache rather than an unbounded stock recount",
                        ));
                    }
                    eprintln!("{slug}: recounting ksets: {e:#}");
                    count(&layout, slug, k)?;
                    count_to_matrix(&layout, slug, k)?;
                    learn(&layout, slug, &[], false, &cfg)?;
                }
                if drop_ksets {
                    let dir = layout.kset_dir(slug);
                    if dir.exists() {
                        std::fs::remove_dir_all(&dir)?;
                        eprintln!("{slug}: removed ksets ({})", dir.display());
                    }
                }
                // Publish completed species while the remaining species run.
                report(&layout, &PathBuf::from(KOVER_RESULTS))?;
            }
            Ok(())
        }
        Command::ExpInputBuild {
            kind,
            species,
            out,
            proteins,
            graph,
            outside_unitigs,
        } => exp_input_build(
            &layout,
            kind,
            &species,
            &out,
            proteins.as_deref(),
            graph,
            outside_unitigs.as_deref(),
        ),
        Command::Arm {
            species,
            dataset,
            arm,
            blocks,
            screened_features,
            repeats,
            pairing,
            reference,
            balance_seed,
            learner_seed,
            tuning_seed,
            trace_training,
            groups,
            out,
        } => {
            let cfg = grm::ablate::arm::ArmConfig {
                arm,
                blocks,
                eval: grm::learn::eval::EvalConfig {
                    screened_features,
                    ..Default::default()
                },
                repeats,
                pairing: pairing.into(),
                reference,
                balance_seed,
                learner_seed,
                tuning_seed,
                trace_training,
                groups,
            };
            let started = std::time::Instant::now();
            grm::ablate::arm::run_arm(&layout, &species, &dataset, &cfg, &out)?;
            eprintln!(
                "{dataset}: arm {} scored in {:.0}s; written to {}",
                cfg.arm,
                started.elapsed().as_secs_f64(),
                out.display()
            );
            Ok(())
        }
        Command::Predict {
            report,
            fasta,
            kset,
            matrix,
            learners,
            models,
            out,
        } => predict(
            &report,
            &fasta,
            &kset,
            matrix.as_deref(),
            models.as_deref(),
            &learners,
            out,
        ),
        Command::Report { kover } => report(&layout, &kover),
        Command::Export {
            species,
            only,
            screened_features,
            seed,
            out,
            force,
        } => {
            let cfg = grm::learn::eval::EvalConfig {
                screened_features,
                seed,
                ..Default::default()
            };
            let done = grm::export::export_species(&layout, &species, &only, &out, &cfg, force)?;
            let replaced = done.iter().filter(|d| d.replaced).count();
            eprintln!(
                "{species}: {} datasets exported to {}{}",
                done.len(),
                out.display(),
                if replaced > 0 {
                    format!(", {replaced} of them replacing an earlier export")
                } else {
                    String::new()
                }
            );
            Ok(())
        }
        Command::Intervals => {
            let n = grm::intervals::write(&layout.root.join("report"))?;
            eprintln!("intervals written for {n} dataset reports");
            Ok(())
        }
        Command::Baselines => {
            let w = grm::baselines::write(&layout.root.join("report"))?;
            for r in &w.refused {
                eprintln!("{r}");
            }
            eprintln!(
                "baselines written for {} dataset reports: {} with an MIC model, {} of them with folds their held-out predictions confirm; {} exact-MIC test isolates on {} datasets have a k-mer-identical copy in their training fold",
                w.files, w.mic, w.confirmed, w.copies, w.copy_datasets
            );
            w.outcome()
        }
        Command::Provenance { check: false } => {
            let n = grm::provenance::write(&layout)?;
            eprintln!("provenance written for {n} dataset reports");
            Ok(())
        }
        Command::Provenance { check: true } => {
            let n = grm::provenance::check(&layout)?;
            eprintln!("provenance pins match for {n} dataset reports");
            Ok(())
        }
        Command::Research {
            revision5_reports,
            out,
        } => research(&layout, &revision5_reports, &out),
        Command::Dedup { what } => dedup_cmd(what),
        Command::Serve { app, port } => grm::serve::serve(&app, &layout.root.join("report"), port),
        Command::Burden { input, out } => {
            let report = grm::learn::burden_neighborhood::run_spec_file(&input, &out)?;
            eprintln!(
                "burden: {} samples ({} train, {} test), {} model features, r_global {:.3} written to {}",
                report.samples,
                report.train_samples,
                report.test_samples,
                report.model_features.len(),
                report.silencing_model.r_global,
                out.display()
            );
            Ok(())
        }
        Command::BundleReport { input, out } => bundle_report_cmd(&input, &out),
        Command::MicAudit {
            input,
            out,
            compare_input,
            ecoff,
            sigma_lab,
            harmonized_out,
            scale_factors,
        } => mic_audit_cmd(
            &input,
            &out,
            compare_input.as_deref(),
            ecoff,
            sigma_lab,
            harmonized_out.as_deref(),
            scale_factors,
        ),
        Command::Kcount(args) => grm::kcount::run_cli(args),
        Command::DeltaMic { input, out, tree } => {
            delta_mic_standalone(&input, tree.as_deref(), &out)
        }
        Command::Tobit { input, out } => run_tobit(&input, &out),
        Command::Surveillance { input, out } => run_surveillance(&input, &out),
    }
}

fn run_surveillance(input: &std::path::Path, out: &std::path::Path) -> Result<()> {
    let raw = std::fs::read(input).with_context(|| format!("read {}", input.display()))?;
    let spec: grm::surveillance_pipeline::SurveillanceCliSpec = serde_json::from_slice(&raw)
        .with_context(|| format!("parse Surveillance CLI spec {}", input.display()))?;
    let report = grm::surveillance_pipeline::run_cli_spec(&spec)?;
    ensure_parent(out)?;
    let bytes = serde_json::to_vec_pretty(&report)?;
    std::fs::write(out, bytes).with_context(|| format!("write {}", out.display()))?;
    eprintln!(
        "surveillance ({}): L1={} L2={} L3={} L4={} -> {}",
        report.label,
        report.layer1_calibration.is_some(),
        report.layer2_assembly.is_some(),
        report.layer3_raw_read.is_some(),
        report.layer4_surveillance.is_some(),
        out.display()
    );
    Ok(())
}

fn run_tobit(input: &std::path::Path, out: &std::path::Path) -> Result<()> {
    let raw = std::fs::read(input).with_context(|| format!("read {}", input.display()))?;
    let spec: grm::learn::tobit_mic::TobitCliSpec = serde_json::from_slice(&raw)
        .with_context(|| format!("parse Tobit CLI spec {}", input.display()))?;
    let report = grm::learn::tobit_mic::run_cli_spec(&spec)?;
    ensure_parent(out)?;
    let bytes = serde_json::to_vec_pretty(&report)?;
    std::fs::write(out, bytes).with_context(|| format!("write {}", out.display()))?;
    eprintln!(
        "tobit ({}): n={} p={} fit={} val={} test={} -> {} in {:.2}s",
        report.mode,
        report.n_samples,
        report.n_features,
        report.n_fit,
        report.n_val,
        report.n_test,
        out.display(),
        report.seconds
    );
    Ok(())
}

fn lexically_clean_path(path: &std::path::Path) -> PathBuf {
    use std::path::Component;
    let mut comps: Vec<Component<'_>> = Vec::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => match comps.last() {
                Some(Component::Normal(_)) => {
                    comps.pop();
                }
                Some(Component::RootDir | Component::Prefix(_)) => {}
                _ => comps.push(comp),
            },
            other => comps.push(other),
        }
    }
    let mut out = PathBuf::new();
    for comp in comps {
        out.push(comp.as_os_str());
    }
    out
}

fn resolve_path_for_collision_check(path: &std::path::Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .map(|cwd| cwd.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    };
    if let Ok(canon) = std::fs::canonicalize(&abs) {
        return canon;
    }
    let cleaned = lexically_clean_path(&abs);
    if let Ok(canon) = std::fs::canonicalize(&cleaned) {
        return canon;
    }
    let mut tail = Vec::new();
    let mut cur = cleaned.as_path();
    while let Some(name) = cur.file_name() {
        tail.push(name.to_os_string());
        match cur.parent() {
            Some(parent) if !parent.as_os_str().is_empty() => {
                if let Ok(mut canon) = std::fs::canonicalize(parent) {
                    for part in tail.into_iter().rev() {
                        canon.push(part);
                    }
                    return canon;
                }
                cur = parent;
            }
            _ => break,
        }
    }
    cleaned
}

fn same_resolved_path(a: &std::path::Path, b: &std::path::Path) -> bool {
    let ra = resolve_path_for_collision_check(a);
    let rb = resolve_path_for_collision_check(b);
    #[cfg(windows)]
    {
        let norm = |p: &std::path::Path| -> String {
            let s = p.to_string_lossy();
            let stripped = s.strip_prefix(r"\\?\").unwrap_or(s.as_ref());
            stripped.to_lowercase()
        };
        norm(&ra) == norm(&rb)
    }
    #[cfg(not(windows))]
    {
        ra == rb
    }
}

fn check_mic_audit_output_paths(
    input: &std::path::Path,
    out: &std::path::Path,
    compare_input: Option<&std::path::Path>,
    harmonized_out: Option<&std::path::Path>,
) -> Result<()> {
    let inputs: Vec<(&str, &std::path::Path)> = std::iter::once(("--input", input))
        .chain(compare_input.map(|p| ("--compare-input", p)))
        .collect();
    let outputs: Vec<(&str, &std::path::Path)> = std::iter::once(("--out", out))
        .chain(harmonized_out.map(|p| ("--harmonized-out", p)))
        .collect();

    for &(out_flag, out_path) in &outputs {
        for &(in_flag, in_path) in &inputs {
            if same_resolved_path(out_path, in_path) {
                anyhow::bail!(
                    "mic-audit refused to overwrite {in_flag} ({}) with {out_flag} ({}); choose a distinct output path",
                    in_path.display(),
                    out_path.display()
                );
            }
        }
    }
    if let Some(harm_path) = harmonized_out
        && same_resolved_path(out, harm_path)
    {
        anyhow::bail!(
            "mic-audit refused to write --out ({}) and --harmonized-out ({}) to the same file; choose distinct output paths",
            out.display(),
            harm_path.display()
        );
    }
    Ok(())
}

fn mic_audit_cmd(
    input: &std::path::Path,
    out: &std::path::Path,
    compare_input: Option<&std::path::Path>,
    ecoff: Option<f64>,
    sigma_lab: f64,
    harmonized_out: Option<&std::path::Path>,
    scale_factors: Vec<f64>,
) -> Result<()> {
    check_mic_audit_output_paths(input, out, compare_input, harmonized_out)?;
    let records = grm::mic_forensics::read_audit_records(input)?;
    let compare_records = compare_input
        .map(grm::mic_forensics::read_audit_records)
        .transpose()?;
    let cfg = grm::mic_forensics::AuditConfig {
        candidate_scale_factors: scale_factors,
        ecoff_mg_l: ecoff,
        sigma_lab,
        ..Default::default()
    };
    let report =
        grm::mic_forensics::run_forensics_audit(&records, compare_records.as_deref(), &cfg)?;
    grm::mic_forensics::write_forensics_report(out, &report)?;
    if let Some(harm_path) = harmonized_out {
        let harmonized = grm::mic_forensics::harmonize_mic_records(&records, &report);
        grm::mic_forensics::write_harmonized_tsv(harm_path, &harmonized)?;
    }
    let s = &report.summary;
    eprintln!(
        "mic-audit: {} records across {} strata -> clean={} (disc_zones={}, scale_shifts={}, ordinal_sir={}, implicit_ceilings={}, i_collapse={}) written to {}",
        s.total_records,
        s.strata_audited,
        s.clean,
        s.disc_zone_findings,
        s.scale_multiplier_findings,
        s.ordinal_sir_findings,
        s.implicit_ceiling_findings,
        s.intermediate_collapse_detected,
        out.display()
    );
    Ok(())
}

fn dedup_cmd(what: Dedup) -> Result<()> {
    match what {
        Dedup::Index {
            metadata,
            provenance,
            genome_ids,
            fasta_dir,
            counted,
            sketches_dir,
            source_label,
            k_digest,
            k_sketch,
            sketch_size,
            threads,
            out,
        } => {
            let manifest = grm::dedup::build_index(&grm::dedup::IndexConfig {
                metadata,
                provenance,
                genome_ids,
                fasta_dir,
                counted,
                sketches_dir,
                source_label,
                k_digest,
                k_sketch,
                sketch_size,
                threads,
                out_dir: out.clone(),
            })?;
            eprintln!(
                "dedup index: {} records ({} with sketch_k21, {} accession_gap) written to {} (index_sha256 {})",
                manifest.counts.records,
                manifest.counts.with_sketch_k21,
                manifest.counts.accession_gap,
                out.display(),
                manifest.index_sha256
            );
            Ok(())
        }
        Dedup::Screen {
            reference,
            query,
            query_fasta_dir,
            query_sketches_dir,
            synonym_map,
            thresholds,
            near_dup_threshold,
            close_relative_threshold,
            k_digest,
            k_sketch,
            sketch_size,
            index_hashes,
            stage2_exact_ref_fasta_dir,
            stage2_exact_k,
            threads,
            out,
        } => {
            let stage2_k: usize = stage2_exact_k
                .as_deref()
                .unwrap_or("21")
                .parse()
                .context("parse --stage2-exact-k")?;
            let res = grm::dedup::screen(&grm::dedup::ScreenConfig {
                references: reference,
                query,
                query_fasta_dir,
                query_sketches_dir,
                synonym_maps: synonym_map,
                thresholds,
                fallback_near_dup: near_dup_threshold,
                fallback_close_relative: close_relative_threshold,
                k_digest,
                k_sketch,
                sketch_size,
                index_hashes,
                stage2_exact_ref_fasta_dir,
                stage2_exact_k: stage2_k,
                threads,
                out_dir: out.clone(),
            })?;
            let f = &res.summary.funnel;
            eprintln!(
                "dedup screen: {} queries -> {} certified_clean (C4={}, EXACT_ASSEMBLY={}, EXACT_KSET={}, D3={}, D4={}, UNRESOLVED_OVERLAP={}) written to {}",
                f.total_queries,
                f.certified_clean,
                f.C4_ref_metadata,
                f.EXACT_ASSEMBLY,
                f.EXACT_KSET,
                f.D3_mash_near_dup,
                f.D4_within_batch_dup,
                f.UNRESOLVED_OVERLAP,
                out.display()
            );
            Ok(())
        }
    }
}

const KOVER_RESULTS: &str = "reference/kover-summary.json";

/// The `grm pipeline --k` and `grm count` default.
const PIPELINE_K: usize = 31;

/// min_support for `grm pipeline`, and the `grm matrix` default.
const PIPELINE_MIN_SUPPORT: u32 = 2;

/// The `--screened-features` default: `EvalConfig::default()`'s budget.
const DEFAULT_SCREENED_FEATURES: usize = 4000;

/// The `grm learn --seed` default: `EvalConfig::default()`'s seed, which
/// every release's folds were drawn from.
const RELEASE_SEED: u64 = 42;

/// The evaluation `grm learn` runs: the release's settings, with the
/// screening budget, the seeds and the tie rule its flags give.
fn learn_config(
    screened_features: usize,
    seed: u64,
    learner_seed: Option<u64>,
    tie_rule: grm::learn::tie::TieRule,
) -> grm::learn::eval::EvalConfig {
    grm::learn::eval::EvalConfig {
        screened_features,
        seed,
        learner_seed,
        tie_rule,
        ..Default::default()
    }
}

/// Bytes a disk-sparse run keeps free: `DISK_SPARSE_RESERVE` in every build
/// but this binary's own tests, which keep none, so that they pass with
/// little free space under `TMPDIR`.
const SPARSE_RESERVE: u64 = if cfg!(test) {
    0
} else {
    grm::species::DISK_SPARSE_RESERVE
};

fn parse_block_width(raw: &str) -> std::result::Result<usize, String> {
    let width: usize = raw
        .parse()
        .map_err(|_| format!("block width must be an integer, not {raw:?}"))?;
    if width >= 64 && width.is_multiple_of(64) && width <= grm::matrix::REVIEWED_COLUMNS {
        Ok(width)
    } else {
        Err(format!(
            "block width must be a multiple of 64 in 64..={}, not {width}",
            grm::matrix::REVIEWED_COLUMNS
        ))
    }
}

fn parse_bundle_band(raw: &str) -> std::result::Result<f64, String> {
    let band: f64 = raw
        .parse()
        .map_err(|_| format!("near-tie band must be a number, not {raw:?}"))?;
    grm::learn::bundle_report::validate_band(band).map_err(|e| e.to_string())
}

fn bundle_report_cmd(input: &std::path::Path, out: &std::path::Path) -> Result<()> {
    let report = grm::learn::bundle_report::run_standalone(input, out)?;
    let n_bundles = report
        .report
        .as_ref()
        .map(|r| r.exact_bundles.len())
        .or_else(|| {
            report
                .learners
                .as_ref()
                .map(|ls| ls.iter().map(|l| l.report.exact_bundles.len()).sum())
        })
        .unwrap_or(0);
    eprintln!(
        "bundle report written to {} ({n_bundles} exact bundles, tie_sensitivity={})",
        out.display(),
        report.tie_sensitivity_summary.is_some()
    );
    Ok(())
}

/// Count, structure, and matrix at `k`, each rerun only when `stale_stages`
/// finds its output out of date.
fn count_to_matrix(layout: &Layout, slug: &str, k: usize) -> Result<()> {
    count_to_matrix_with_mode(layout, slug, k, None, false)
}

/// `count_to_matrix`, or with `sparse` (`grm pipeline --disk-sparse`) the
/// disk-sparse matrix at that block width and then the structure.
fn count_to_matrix_with_mode(
    layout: &Layout,
    slug: &str,
    k: usize,
    sparse: Option<usize>,
    allow_missing_catalog: bool,
) -> Result<()> {
    if let Some(width) = sparse {
        let catalog = sparse_catalog(layout, k, allow_missing_catalog)?;
        matrix_sparse_with_catalog(
            layout,
            slug,
            PIPELINE_MIN_SUPPORT,
            k,
            catalog.as_ref(),
            width,
        )?;
        let stale =
            grm::species::stale_stages(layout, slug, catalog.as_ref(), k, PIPELINE_MIN_SUPPORT);
        if stale.structure {
            structure_disk_sparse(layout, slug, SPARSE_RESERVE)?;
        } else {
            eprintln!("{slug}: structure matches the counted genomes, k, and ksets; reusing it");
        }
        return Ok(());
    }
    let catalog = load_catalog(layout, k);
    let stale_stages =
        || grm::species::stale_stages(layout, slug, catalog.as_ref(), k, PIPELINE_MIN_SUPPORT);
    // Count reruns whenever any stage is stale (see `stale_stages`).
    if !stale_stages().count {
        eprintln!(
            "{slug}: counts match genomes.txt and the catalog, and structure and matrix match the counts; skipping to learn"
        );
        return Ok(());
    }
    count_with(layout, slug, k, catalog.as_ref())?;
    // `stale_stages` takes a genome whose count failed as left out on
    // purpose, so stages built now would leave it out of every later run. A
    // failed count, such as a kset write on a full disk, stops here instead:
    // structure and matrix then do not match these counts, and the next run
    // counts again.
    let counted = grm::species::load_counted(layout, slug)?;
    if let Some((id, why)) = counted.failed.first() {
        anyhow::bail!(
            "{slug}: {} of {} selected genomes failed to count, first {id}: {why}; fix the cause and rerun, which counts them again before structure, matrix, and learning",
            counted.failed.len(),
            counted.failed.len() + counted.genomes.len()
        );
    }
    // Structure and matrix each record the counts they were built from, so
    // comparing them with the new counts alone decides each rebuild.
    // `count_with` writes `.kset` files, so read `.kset` explicitly rather
    // than failing on any leftover `.grk` or `.spss` files in `ksets/`.
    let stale = stale_stages();
    if stale.structure {
        structure_with(layout, slug, grm::species::KmerInputFormat::Kset)?;
    } else {
        eprintln!("{slug}: structure matches the counted genomes, k, and ksets; reusing it");
    }
    if stale.matrix {
        matrix_with(
            layout,
            slug,
            PIPELINE_MIN_SUPPORT,
            None,
            grm::species::KmerInputFormat::Kset,
        )
    } else {
        eprintln!("{slug}: matrix matches the counted genomes, k, and ksets; reusing it");
        Ok(())
    }
}

fn count(layout: &Layout, slug: &str, k: usize) -> Result<()> {
    count_with(layout, slug, k, load_catalog(layout, k).as_ref())
}

fn load_catalog(layout: &Layout, k: usize) -> Option<Catalog> {
    let space = grm::dna::KmerSpace::new(k);
    match Catalog::load(&layout.catalog_dir(), &space) {
        Ok(c) => Some(c),
        Err(e) => {
            eprintln!("no catalog gene calls: {e:#}");
            None
        }
    }
}

/// Stops `grm count` and `grm pipeline` when the catalog does not load,
/// unless `allow_missing_catalog`: counting without it records no gene calls.
fn require_catalog(layout: &Layout, k: usize, allow_missing_catalog: bool) -> Result<()> {
    if !allow_missing_catalog {
        Catalog::load(&layout.catalog_dir(), &grm::dna::KmerSpace::new(k))
            .context(CATALOG_REQUIRED)?;
    }
    Ok(())
}

const CATALOG_REQUIRED: &str = "the AMRFinderPlus catalog does not load, and counting without it records no gene calls, which leaves reports without the catalog baseline and gene panel detections; pass --allow-missing-catalog to count anyway";

/// Stops `grm pipeline` before it counts anything when the Kover comparison
/// at `path` doesn't load: each species ends in `grm report`, which would
/// refuse only after the learning.
fn require_kover(path: &std::path::Path) -> Result<()> {
    grm::report::kover_benchmark(path, grm::report::PIPELINE_KOVER_REMEDY).map(|_| ())
}

fn count_with(layout: &Layout, slug: &str, k: usize, catalog: Option<&Catalog>) -> Result<()> {
    let started = std::time::Instant::now();
    let s = grm::species::count(layout, slug, k, catalog)?;
    eprintln!(
        "{slug}: {} counted, {} missing FASTA, {} failed in {:.0}s",
        s.genomes.len(),
        s.missing_fasta.len(),
        s.failed.len(),
        started.elapsed().as_secs_f64()
    );
    Ok(())
}

#[cfg(test)]
fn structure(layout: &Layout, slug: &str) -> Result<()> {
    structure_with(layout, slug, grm::species::KmerInputFormat::Auto)
}

fn structure_with(
    layout: &Layout,
    slug: &str,
    format: grm::species::KmerInputFormat,
) -> Result<()> {
    let started = std::time::Instant::now();
    let s = grm::species::structure_with_format(layout, slug, format)?;
    log_structure(slug, &s, started);
    Ok(())
}

/// `structure` in `grm pipeline --disk-sparse` (see
/// `grm::species::structure_disk_sparse`).
fn structure_disk_sparse(layout: &Layout, slug: &str, reserve: u64) -> Result<()> {
    let started = std::time::Instant::now();
    let s = grm::species::structure_disk_sparse(layout, slug, reserve)?;
    log_structure(slug, &s, started);
    Ok(())
}

fn log_structure(slug: &str, s: &grm::species::Structure, started: std::time::Instant) {
    eprintln!(
        "{slug}: {} genomes, {} lineage clusters at Mash distance {} (largest {:.0}%) in {:.0}s",
        s.genomes.len(),
        s.lineages.n_clusters,
        s.lineages.threshold,
        s.lineages.largest_share * 100.0,
        started.elapsed().as_secs_f64()
    );
}

/// `grm matrix --column-blocks`: a width `build_matrix` accepts.
fn parse_column_blocks(s: &str) -> std::result::Result<usize, String> {
    let width = s.parse::<usize>().map_err(|e| e.to_string())?;
    grm::species::check_column_blocks(width).map_err(|e| e.to_string())?;
    Ok(width)
}

#[cfg(test)]
fn matrix(layout: &Layout, slug: &str, min_support: u32) -> Result<()> {
    matrix_with(
        layout,
        slug,
        min_support,
        None,
        grm::species::KmerInputFormat::Auto,
    )
}

fn matrix_with(
    layout: &Layout,
    slug: &str,
    min_support: u32,
    column_blocks: Option<usize>,
    format: grm::species::KmerInputFormat,
) -> Result<()> {
    let started = std::time::Instant::now();
    let s =
        grm::species::build_matrix_with_format(layout, slug, min_support, column_blocks, format)?;
    log_matrix(slug, &s, started);
    Ok(())
}

fn matrix_sparse(
    layout: &Layout,
    slug: &str,
    min_support: u32,
    width: usize,
    allow_missing_catalog: bool,
) -> Result<()> {
    // A fresh sparse matrix builds counted.json incrementally. Existing
    // manifests keep their k; only a new one uses the count/pipeline default.
    let k = grm::species::load_counted(layout, slug).map_or(PIPELINE_K, |c| c.k);
    // A sparse matrix counts, so it passes the catalog gate `grm count` does
    // before anything is counted, written or deleted.
    require_catalog(layout, k, allow_missing_catalog)?;
    let catalog = sparse_catalog(layout, k, allow_missing_catalog)?;
    matrix_sparse_with_catalog(layout, slug, min_support, k, catalog.as_ref(), width)
}

/// The catalog a disk-sparse count calls genes with. The sparse stages
/// delete the ksets they count, so a catalog that does not load is an error
/// here too, as in `require_catalog`, unless `allow_missing_catalog`: never
/// a silent count without gene calls.
fn sparse_catalog(
    layout: &Layout,
    k: usize,
    allow_missing_catalog: bool,
) -> Result<Option<Catalog>> {
    match Catalog::load(&layout.catalog_dir(), &grm::dna::KmerSpace::new(k)) {
        Ok(c) => Ok(Some(c)),
        Err(e) if allow_missing_catalog => {
            eprintln!("no catalog gene calls: {e:#}");
            Ok(None)
        }
        Err(e) => Err(e.context(CATALOG_REQUIRED)),
    }
}

fn matrix_sparse_with_catalog(
    layout: &Layout,
    slug: &str,
    min_support: u32,
    k: usize,
    catalog: Option<&Catalog>,
    width: usize,
) -> Result<()> {
    let started = std::time::Instant::now();
    let s = grm::species::build_matrix_disk_sparse(
        layout,
        slug,
        k,
        catalog,
        min_support,
        width,
        SPARSE_RESERVE,
    )?;
    log_matrix(slug, &s, started);
    Ok(())
}

fn log_matrix(slug: &str, s: &grm::matrix::MatrixSummary, started: std::time::Instant) {
    eprintln!(
        "{slug}: {} genomes, {} distinct k-mers, {} kept in {} patterns ({} rare, {} core) in {:.0}s",
        s.genomes.len(),
        s.kmers_distinct,
        s.kmers_kept,
        s.n_patterns,
        s.kmers_rare,
        s.kmers_core,
        started.elapsed().as_secs_f64()
    );
}

fn learn(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &grm::learn::eval::EvalConfig,
) -> Result<()> {
    learn_in(layout, slug, only, force, cfg, None)
}

/// `learn` as `grm pipeline --disk-sparse` runs it: the reports' directory
/// and each report are written only through real directories below the data
/// root (`grm::analysis::analyze_species_disk_sparse`).
fn learn_disk_sparse(
    layout: &Layout,
    slug: &str,
    cfg: &grm::learn::eval::EvalConfig,
) -> Result<()> {
    grm::species::ensure_selection_counted(layout, slug)?;
    let written = grm::analysis::analyze_species_disk_sparse(layout, slug, &[], false, cfg)?;
    eprintln!("{}", learn_end_line(layout, slug, written.len(), cfg));
    Ok(())
}

fn preflight_exp_engine_learn_dirs(
    sidecar_dir: &std::path::Path,
    output_dirs: &[PathBuf],
) -> Result<()> {
    for out_dir in output_dirs {
        grm::learn::exp_engine::preflight_sidecar_vs_output_dir(sidecar_dir, out_dir)?;
    }
    Ok(())
}

/// `learn`, with the reports in `out` when `grm learn --exp-tie-out` names
/// it. That run ends with a line of its own, which does not begin with the
/// release line `scripts/metric-audit/audit.py` reads.
fn learn_in(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &grm::learn::eval::EvalConfig,
    out: Option<&std::path::Path>,
) -> Result<()> {
    grm::species::ensure_selection_counted(layout, slug)?;
    let line = match out {
        None => {
            let written = grm::analysis::analyze_species(layout, slug, only, force, cfg)?;
            learn_end_line(layout, slug, written.len(), cfg)
        }
        Some(dir) => {
            let written = grm::analysis::analyze_species_in(layout, slug, only, force, cfg, dir)?;
            format!(
                "{slug}: {} experiment reports written to {}",
                written.len(),
                dir.display()
            )
        }
    };
    eprintln!("{line}");
    Ok(())
}

/// An `--exp-tie-rule exact` run stops before any fit when its reports would
/// go to `results/`, the folder production reports are written to and
/// `grm report` indexes: by default at the release's seeds, or because
/// `--exp-tie-out` names that folder.
fn refuse_exact_in_results(
    layout: &Layout,
    slug: &str,
    cfg: &grm::learn::eval::EvalConfig,
    out: Option<&std::path::Path>,
) -> Result<()> {
    if cfg.tie_rule.is_float() {
        return Ok(());
    }
    let results = layout.results_dir(slug);
    let dir = out.map_or_else(|| grm::analysis::reports_dir(layout, slug, cfg), Into::into);
    let same = resolved(&dir) == resolved(&results);
    anyhow::ensure!(
        !same,
        "--exp-tie-rule exact would write {slug}'s reports to {}, the folder production reports are written to and `grm report` indexes; name another folder with --exp-tie-out DIR",
        results.display()
    );
    Ok(())
}

/// `path` made absolute, each part that exists resolved through the file
/// system, and a `..` after a missing part taken off in the text. Two
/// spellings of one folder then compare equal before the folder exists,
/// when `canonicalize` has nothing to resolve.
fn resolved(path: &std::path::Path) -> PathBuf {
    let absolute = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    let mut out = PathBuf::new();
    let mut exists = true;
    for part in absolute.components() {
        if !exists && part == std::path::Component::ParentDir {
            out.pop();
            exists = out.exists();
            continue;
        }
        out.push(part);
        if exists {
            match std::fs::canonicalize(&out) {
                Ok(real) => out = real,
                Err(_) => exists = false,
            }
        }
    }
    out
}

/// The line `grm learn` ends a species with. A run that writes `results/`
/// ends with the release's own line, which `scripts/metric-audit/audit.py`
/// reads as the species finished. A draw names its folder, in words that
/// line's pattern cannot match, so a log that mixes a draw with a release
/// run never marks the species finished on the draw's line.
fn learn_end_line(
    layout: &Layout,
    slug: &str,
    written: usize,
    cfg: &grm::learn::eval::EvalConfig,
) -> String {
    let dir = grm::analysis::reports_dir(layout, slug, cfg);
    if dir == layout.results_dir(slug) {
        format!("{slug}: {written} dataset reports written")
    } else {
        format!(
            "{slug}: {written} draw reports written to {}",
            dir.display()
        )
    }
}

/// `grm learn --fold-file`: one dataset of one species on the outer folds a
/// file supplies (`analysis::evaluate_fold_file`), at the release's seeds
/// (the parser refuses `--seed` and `--learner-seed` beside it). It ends
/// with its own line, not `learn_end_line`.
fn learn_fold_file(
    layout: &Layout,
    species: &[String],
    fold_file: &std::path::Path,
    fold_out: &std::path::Path,
    force: bool,
    screened_features: usize,
    study_file: Option<&std::path::Path>,
) -> Result<()> {
    let [slug] = species else {
        anyhow::bail!(
            "--fold-file names one dataset, so it takes one species, not {}",
            species.len()
        );
    };
    grm::species::ensure_selection_counted(layout, slug)?;
    let cfg = grm::learn::eval::EvalConfig {
        screened_features,
        ..Default::default()
    };
    let written = grm::analysis::evaluate_fold_file_with_studies(
        layout, slug, fold_file, fold_out, force, &cfg, study_file,
    )?;
    if grm::learn::settings::trials().is_some() {
        eprintln!(
            "{slug}: settings trials written, the last to {}",
            written.display()
        );
    } else {
        eprintln!("{slug}: fold file result written to {}", written.display());
    }
    Ok(())
}

/// `grm learn --exp-mic`: the MIC models on the lineage split at `seed`
/// (`analysis::mic_plan_species`), or on a fold file's folds at the
/// release's seeds (`analysis::mic_plan_fold_file_with_groups`; the parser
/// refuses `--seed` beside `--fold-file`). Ends with lines of its own, which
/// do not begin with the release line `learn_end_line` writes.
#[allow(clippy::too_many_arguments)]
#[cfg_attr(not(test), allow(dead_code))]
fn learn_mic(
    layout: &Layout,
    species: &[String],
    only: &[String],
    force: bool,
    screened_features: usize,
    seed: u64,
    fold_file: Option<(&std::path::Path, &std::path::Path)>,
    exp_mic_out: Option<&std::path::Path>,
    exp_mic_groups: Option<&std::path::Path>,
    program: Option<&grm::analysis::MicProgramConfig>,
    arms: &[MicArmArg],
) -> Result<()> {
    learn_mic_with_tobit(
        layout,
        species,
        only,
        force,
        screened_features,
        seed,
        fold_file,
        exp_mic_out,
        exp_mic_groups,
        program,
        None,
        arms,
    )
}

#[allow(clippy::too_many_arguments)]
fn learn_mic_with_tobit(
    layout: &Layout,
    species: &[String],
    only: &[String],
    force: bool,
    screened_features: usize,
    seed: u64,
    fold_file: Option<(&std::path::Path, &std::path::Path)>,
    exp_mic_out: Option<&std::path::Path>,
    exp_mic_groups: Option<&std::path::Path>,
    program: Option<&grm::analysis::MicProgramConfig>,
    tobit_re: Option<&grm::analysis::MicTobitReConfig>,
    arms: &[MicArmArg],
) -> Result<()> {
    let arms: Vec<grm::learn::micplan::Arm> = arms.iter().map(|&a| a.into()).collect();
    grm::analysis::validate_mic_program_config(&arms, program)?;
    grm::analysis::validate_mic_tobit_re_config(&arms, tobit_re)?;
    let cfg = learn_config(
        screened_features,
        seed,
        None,
        grm::learn::tie::TieRule::Float,
    );
    if let Some((file, out)) = fold_file {
        let [slug] = species else {
            anyhow::bail!(
                "--fold-file names one dataset, so it takes one species, not {}",
                species.len()
            );
        };
        grm::species::ensure_selection_counted(layout, slug)?;
        let written = grm::analysis::mic_plan_fold_file_with_tobit_options(
            layout,
            slug,
            file,
            out,
            force,
            &cfg,
            &arms,
            exp_mic_groups,
            program,
            tobit_re,
        )?;
        eprintln!("{slug}: MIC plan result written to {}", written.display());
        return Ok(());
    }
    let out = exp_mic_out
        .context("--exp-mic needs --exp-mic-out DIR, or --fold-file FILE with --fold-out DIR")?;
    for slug in species {
        grm::species::ensure_selection_counted(layout, slug)?;
    }
    for slug in species {
        let written = grm::analysis::mic_plan_species_with_tobit_options(
            layout, slug, only, force, &cfg, &arms, out, program, tobit_re,
        )?;
        eprintln!(
            "{slug}: {} MIC plan results written to {}",
            written.len(),
            out.display()
        );
    }
    Ok(())
}

/// `grm learn --exp-cohort`: the drawn cohorts of each species' datasets at
/// `seed` (`analysis::cohort_draw_species`). Ends with lines of its own,
/// which do not begin with the release line `learn_end_line` writes.
#[allow(clippy::too_many_arguments)]
fn learn_cohorts(
    layout: &Layout,
    species: &[String],
    only: &[String],
    force: bool,
    screened_features: usize,
    seed: u64,
    cohorts: &std::path::Path,
    out: &std::path::Path,
) -> Result<()> {
    let cfg = learn_config(
        screened_features,
        seed,
        None,
        grm::learn::tie::TieRule::Float,
    );
    for slug in species {
        grm::species::ensure_selection_counted(layout, slug)?;
    }
    for slug in species {
        let (written, kept) =
            grm::analysis::cohort_draw_species(layout, slug, only, force, &cfg, cohorts, out)?;
        eprintln!(
            "{slug}: {} cohort results written to {}, {kept} kept",
            written.len(),
            out.display()
        );
    }
    Ok(())
}

/// `grm learn --exp-delta-mic`: runs the sister-clade interval-censored ΔMIC
/// test across independent origins on each dataset's curated MIC cohort and
/// writes `<out>/<dataset>.delta_mic.json`.
#[allow(clippy::too_many_arguments)]
fn learn_delta_mic(
    layout: &Layout,
    species: &[String],
    only: &[String],
    force: bool,
    screened_features: usize,
    seed: u64,
    out: &std::path::Path,
    tree: Option<&std::path::Path>,
    lab_file: Option<&std::path::Path>,
) -> Result<()> {
    // Validate external files before checking or reading the data root.
    if let Some(path) = tree {
        grm::learn::phylogeny::load_newick(path)?;
    }
    if let Some(path) = lab_file {
        grm::learn::delta_mic_sister::load_lab_file(path)?;
    }
    let cfg = learn_config(
        screened_features,
        seed,
        None,
        grm::learn::tie::TieRule::Float,
    );
    for slug in species {
        grm::species::ensure_selection_counted(layout, slug)?;
    }
    for slug in species {
        let written =
            grm::analysis::delta_mic_species(layout, slug, only, force, &cfg, out, tree, lab_file)?;
        eprintln!(
            "{slug}: {} delta-mic results written to {}",
            written.len(),
            out.display()
        );
    }
    Ok(())
}

/// `grm delta-mic`: standalone sister-clade ΔMIC analysis on a JSON bundle.
fn delta_mic_standalone(
    input: &std::path::Path,
    tree: Option<&std::path::Path>,
    out: &std::path::Path,
) -> Result<()> {
    let report = grm::learn::delta_mic_sister::run_standalone_file(input, tree, out)?;
    eprintln!(
        "delta-mic: {} findings ({} features tested across {} origins, {} tips, tree={}) written to {}",
        report.report.findings.len(),
        report.report.n_features_tested,
        report.report.n_origins_tested,
        report.n_tips,
        report.tree_source,
        out.display()
    );
    Ok(())
}

fn report(layout: &Layout, kover: &std::path::Path) -> Result<()> {
    let out = grm::report::build(layout, kover)?;
    eprintln!("dashboard data written to {}", out.display());
    Ok(())
}

fn research(
    layout: &Layout,
    revision5_reports: &std::path::Path,
    out: &std::path::Path,
) -> Result<()> {
    let r = grm::research::build(
        &layout.root.join("research"),
        revision5_reports,
        grm::research::REVISION5_SNAPSHOT,
    )?;
    grm::research::write(&r, out)?;
    eprintln!(
        "{} MIC datasets, {} withheld, and {} selective-calling datasets from snapshot {} written to {}",
        r.mic.datasets.len(),
        r.mic.withheld.len(),
        r.selective.datasets.len(),
        r.snapshot.sha256,
        out.display()
    );
    Ok(())
}

fn fetch(layout: &Layout, what: Fetch) -> Result<()> {
    let client = Client::new();
    match what {
        Fetch::Amr => {
            let out = layout.amr();
            ensure_parent(&out)?;
            let n = client.fetch_amr(&out)?;
            eprintln!("wrote {n} AMR records to {}", out.display());
        }
        Fetch::Genomes => {
            let records: Vec<AmrRecord> = bvbrc::read_jsonl(&layout.amr())?;
            let ids: Vec<String> = records
                .into_iter()
                .map(|r| r.genome_id)
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let out = layout.genomes();
            ensure_parent(&out)?;
            let n = client.fetch_genomes(&ids, &out)?;
            eprintln!(
                "wrote metadata for {n} of {} genomes to {}",
                ids.len(),
                out.display()
            );
        }
        Fetch::Catalog => {
            let dir = layout.catalog_dir();
            std::fs::create_dir_all(&dir)?;
            for file in grm::catalog::CATALOG_FILES {
                client.download(
                    &format!("{}/{file}", grm::catalog::CATALOG_URL),
                    &dir.join(file),
                )?;
                eprintln!("  {file}");
            }
            eprintln!(
                "catalog version {}",
                std::fs::read_to_string(dir.join("version.txt"))?.trim()
            );
        }
        Fetch::GenomeDates => {
            let lists = grm::provenance::genome_lists(layout)?;
            let ids: Vec<String> = lists
                .iter()
                .flat_map(|l| l.ids.iter().cloned())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let rows = client.fetch_genome_dates(&ids)?;
            let manifest = grm::provenance::write_genome_dates(layout, &lists, &ids, rows)?;
            eprintln!(
                "wrote dates for {} of {} genomes to {} ({} missing, {} without date_inserted); manifest {}",
                manifest.returned,
                manifest.requested,
                layout.genome_dates().display(),
                manifest.missing.len(),
                manifest.without_date_inserted,
                layout.genome_dates_manifest().display()
            );
        }
        Fetch::Fasta { species, workers } => {
            let slugs = if species.is_empty() {
                curated_species(layout)?
            } else {
                species
            };
            for slug in slugs {
                let ids = read_lines(&layout.species_dir(&slug).join("genomes.txt"))?;
                eprintln!("{slug}: {} genomes", ids.len());
                let failures = client.fetch_fasta_many(&ids, &layout.fasta_dir(), workers)?;
                if !failures.is_empty() {
                    let log = layout.species_dir(&slug).join("fasta_failures.tsv");
                    let mut w = std::fs::File::create(&log)?;
                    for (id, err) in &failures {
                        writeln!(w, "{id}\t{err}")?;
                    }
                    eprintln!(
                        "{slug}: {} downloads failed; see {}",
                        failures.len(),
                        log.display()
                    );
                }
            }
        }
    }
    Ok(())
}

#[derive(Serialize)]
struct SpeciesSelection {
    species: String,
    slug: String,
    datasets: usize,
    labeled_genomes: usize,
    selected_genomes: usize,
    /// Selected genomes the species check has no verdict for, typically
    /// ones not downloaded when it ran; None without a species check.
    selected_unchecked: Option<usize>,
}

#[derive(Serialize)]
struct DrugNameRow<'a> {
    records: usize,
    class: String,
    #[serde(flatten)]
    resolution: &'a drugs::Resolution,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum MatrixInputFormatArg {
    Auto,
    Kset,
    Grk,
    Spss,
}

impl From<MatrixInputFormatArg> for grm::species::KmerInputFormat {
    fn from(f: MatrixInputFormatArg) -> Self {
        match f {
            MatrixInputFormatArg::Auto => Self::Auto,
            MatrixInputFormatArg::Kset => Self::Kset,
            MatrixInputFormatArg::Grk => Self::Grk,
            MatrixInputFormatArg::Spss => Self::Spss,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum PairingArg {
    #[value(name = "same_plan")]
    SamePlan,
    #[value(name = "k31_groups")]
    K31Groups,
    #[value(name = "common_outer_test_set_balanced")]
    CommonOuterTestSetBalanced,
}

impl From<PairingArg> for grm::ablate::arm::Pairing {
    fn from(p: PairingArg) -> Self {
        match p {
            PairingArg::SamePlan => Self::SamePlan,
            PairingArg::K31Groups => Self::K31Groups,
            PairingArg::CommonOuterTestSetBalanced => Self::CommonOuterTestSetBalanced,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum PickTieArg {
    Later,
    Earlier,
}

impl From<PickTieArg> for grm::report::PickTie {
    fn from(t: PickTieArg) -> Self {
        match t {
            PickTieArg::Later => Self::Later,
            PickTieArg::Earlier => Self::Earlier,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum InputArmArg {
    Program,
    K31Program,
    K31Counts,
    K31Aa,
    Unitigs,
    #[value(name = "k15-k31")]
    K15K31,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum BuildKindArg {
    Counts,
    Aa,
    Unitigs,
    K15,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum GraphArg {
    Grm,
    Outside,
}

/// `grm exp-input-build`: checks what clap cannot, then builds.
fn exp_input_build(
    layout: &Layout,
    kind: BuildKindArg,
    species: &str,
    out: &std::path::Path,
    proteins: Option<&std::path::Path>,
    graph: Option<GraphArg>,
    outside: Option<&std::path::Path>,
) -> Result<()> {
    use grm::input_build::{Graph, Kind, Request};
    let kind = match kind {
        BuildKindArg::Counts => Kind::Counts,
        BuildKindArg::Aa => Kind::Aa,
        BuildKindArg::Unitigs => Kind::Unitigs,
        BuildKindArg::K15 => Kind::K15,
    };
    anyhow::ensure!(
        (kind == Kind::Aa) == proteins.is_some(),
        "--proteins goes with aa and only with it"
    );
    anyhow::ensure!(
        (kind == Kind::Unitigs) == graph.is_some(),
        "--graph goes with unitigs and only with it"
    );
    let graph = match graph {
        Some(GraphArg::Outside) => Graph::Outside,
        _ => Graph::Grm,
    };
    anyhow::ensure!(
        kind == Kind::Unitigs || outside.is_none(),
        "--outside-unitigs goes with unitigs only"
    );
    anyhow::ensure!(
        graph == Graph::Grm || outside.is_some(),
        "--graph outside needs --outside-unitigs"
    );
    let genomes = grm::input_build::species_genomes(&layout.matrix_dir(species))?;
    std::fs::create_dir_all(out).with_context(|| format!("create {}", out.display()))?;
    let b = grm::input_build::build(&Request {
        kind,
        species,
        genomes: &genomes,
        fasta_dir: &layout.fasta_dir(),
        kset_dir: &layout.kset_dir(species),
        proteins,
        graph,
        outside,
        out,
    })?;
    eprintln!(
        "{species}: {} build: {} genomes, {} values summed, {} patterns at support {}",
        b.kind, b.genomes, b.values_summed, b.matrix_patterns, b.matrix_support
    );
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum ProgramColumnArg {
    Symbol,
    Subclass,
    Class,
}

impl From<ProgramColumnArg> for grm::input_arms::Column {
    fn from(c: ProgramColumnArg) -> Self {
        match c {
            ProgramColumnArg::Symbol => Self::Symbol,
            ProgramColumnArg::Subclass => Self::Subclass,
            ProgramColumnArg::Class => Self::Class,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum ProgramRowsArg {
    Amr,
    All,
}

impl From<ProgramRowsArg> for grm::input_arms::Rows {
    fn from(r: ProgramRowsArg) -> Self {
        match r {
            ProgramRowsArg::Amr => Self::Amr,
            ProgramRowsArg::All => Self::All,
        }
    }
}

fn parse_non_empty(s: &str) -> std::result::Result<String, String> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        Err("value must be non-empty".into())
    } else {
        Ok(trimmed.to_string())
    }
}

fn parse_unit_alpha(s: &str) -> std::result::Result<f64, String> {
    let v: f64 = s.parse().map_err(|e| format!("invalid float {s:?}: {e}"))?;
    if v.is_finite() && v > 0.0 && v < 1.0 {
        Ok(v)
    } else {
        Err(format!(
            "alpha must be finite and strictly between 0 and 1, got {v}"
        ))
    }
}

/// Turns the C3 input arm on (`input_arms::enable`), after checking what
/// clap cannot: one species, and when paired with `--exp-pick` (not
/// `--exp-settings`) the C9 writer with no inner fit unless the arm is
/// `program` (`input_arm_inner`), whose inner fits are then named for it
/// (`inner_pick::name_arm`).
#[allow(clippy::too_many_arguments)]
fn enable_input_arm(
    species: &[String],
    arm: InputArmArg,
    tables: Option<&std::path::Path>,
    matrix: Option<&std::path::Path>,
    column: ProgramColumnArg,
    rows: ProgramRowsArg,
    pick_dir: Option<&std::path::Path>,
    pick_inner: usize,
    settings_out: Option<&std::path::Path>,
) -> Result<()> {
    use grm::input_arms::{Arm, Column, Rows, Settings};
    anyhow::ensure!(
        species.len() == 1,
        "--exp-inputs reads one species' program tables or build, so it takes one species, not {}",
        species.len()
    );
    let arm = match arm {
        InputArmArg::Program => Arm::Program,
        InputArmArg::K31Program => Arm::K31Program,
        InputArmArg::K31Counts => Arm::K31Counts,
        InputArmArg::K31Aa => Arm::K31Aa,
        InputArmArg::Unitigs => Arm::Unitigs,
        InputArmArg::K15K31 => Arm::K15K31Union,
    };
    let (out, inner_arm) = match (pick_dir, settings_out) {
        (Some(dir), None) => (dir.to_path_buf(), input_arm_inner(arm, pick_inner)?),
        (None, Some(dir)) => (dir.to_path_buf(), None),
        (Some(_), Some(_)) => {
            anyhow::bail!("--exp-inputs cannot run with both --exp-pick and --exp-settings")
        }
        (None, None) => {
            anyhow::bail!("--exp-inputs needs --exp-pick or --exp-settings")
        }
    };
    let (tables, matrix) = if arm.is_program() {
        (
            Some(
                tables
                    .context("--exp-inputs needs --exp-program-tables")?
                    .to_path_buf(),
            ),
            None,
        )
    } else {
        (
            None,
            Some(
                matrix
                    .context("--exp-inputs needs --exp-input-matrix")?
                    .to_path_buf(),
            ),
        )
    };
    grm::input_arms::enable(Settings {
        arm,
        tables,
        matrix,
        column: match column {
            ProgramColumnArg::Symbol => Column::Symbol,
            ProgramColumnArg::Subclass => Column::Subclass,
            ProgramColumnArg::Class => Column::Class,
        },
        rows: match rows {
            ProgramRowsArg::Amr => Rows::Amr,
            ProgramRowsArg::All => Rows::All,
        },
        out,
    })?;
    match inner_arm {
        Some(name) => grm::learn::inner_pick::name_arm(name),
        None => Ok(()),
    }
}

/// Whether the C3 input arm `arm` may fit inner folds, and under what name
/// its pick results go: the arm `program` alone runs them
/// (docs/input-arms.md, Inside the folds), and its results then take its
/// name, never the default run's. At 0 inner folds every arm runs as
/// before and names nothing.
fn input_arm_inner(arm: grm::input_arms::Arm, pick_inner: usize) -> Result<Option<&'static str>> {
    use grm::input_arms::Arm;
    if pick_inner == 0 {
        return Ok(None);
    }
    anyhow::ensure!(
        arm == Arm::Program,
        "--exp-inputs {} scores the arm's own outer fits only: give --exp-pick-inner 0 (only --exp-inputs program fits inner folds)",
        arm.name()
    );
    Ok(Some(arm.name()))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum ScreenArmArg {
    Cmh,
}

/// Turns the C4 screen or floor arm on (`learn::screen_arm::enable`) when
/// one is asked for, after checking what clap cannot: the C9 writer with no
/// inner fit, and the floor arm at the release's budget.
fn enable_screen_arm(
    screen: Option<ScreenArmArg>,
    floor: Option<u32>,
    screened_features: usize,
    pick_dir: Option<&std::path::Path>,
    pick_inner: usize,
) -> Result<()> {
    use grm::learn::screen_arm::{Rule, Settings};
    if screen.is_none() && floor.is_none() {
        return Ok(());
    }
    anyhow::ensure!(
        pick_inner == 0,
        "--exp-screen and --exp-floor score the arm's own outer fits only: give --exp-pick-inner 0"
    );
    anyhow::ensure!(
        floor.is_none() || screened_features == DEFAULT_SCREENED_FEATURES,
        "--exp-floor changes the floor alone: keep --screened-features at {DEFAULT_SCREENED_FEATURES}, not {screened_features}"
    );
    grm::learn::screen_arm::enable(Settings {
        rule: match screen {
            Some(ScreenArmArg::Cmh) => Rule::Cmh,
            None => Rule::ChiSquare,
        },
        floor,
        out: pick_dir
            .context("--exp-screen and --exp-floor need --exp-pick")?
            .to_path_buf(),
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum TieRuleArg {
    Float,
    Exact,
}

impl From<TieRuleArg> for grm::learn::tie::TieRule {
    fn from(t: TieRuleArg) -> Self {
        match t {
            TieRuleArg::Float => Self::Float,
            TieRuleArg::Exact => Self::Exact,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum MicArmArg {
    Released,
    Ordered,
    GroupedHoldout,
    CensoredScreen,
    Aft,
    AftAmr,
    LinearAftAmr,
    HeteroAftAmr,
    AmrPlusK31Resid,
    Tobit,
    TobitAmr,
    TobitRe,
    /// Opt-in Wave 9A dual-head breakpoint-guarded plate-clamped Logistic-AFT (`sigma <= 1.5`).
    #[value(name = "plate-clamped-sigma15-clip")]
    PlateClampedSigma15Clip,
    /// Opt-in Wave 9A exact-anchored augmented-Lagrangian censored MIC GBT.
    #[value(name = "censoradmet-auglag")]
    CensorAdmetAugLag,
    /// Opt-in Area 4B-v2 exact-anchored `AugLag` on Block 1 features with
    /// study/lineage grouped inner-OOF exact-row `sigma` and dual-head clamping.
    #[value(name = "oof-auglag-b1")]
    OofAugLagB1,
    /// Opt-in Wave 12B exact-anchored 3-head ensemble (`AugLag` + `PseudoHuber` +
    /// `L1`) on Block 1 features with study/lineage grouped inner-OOF exact-row
    /// `sigma` and dual-head clamping.
    #[value(name = "oof-auglag-ens-b1")]
    OofAugLagEnsB1,
    /// Wave 2B ablation: Block-0+1 (`b01`) with original 0.25 censored validation weight.
    #[value(name = "oof-auglag-ens-b01-origval")]
    OofAugLagEnsB01OrigVal,
    /// Wave 2B Upgrade 1: Block-0 (`sub::` + known-gene rules) + Block-1 3-head ensemble
    /// with symmetric censored-tail validation weighting and all-row inner-OOF interval-NLL sigma.
    #[value(name = "oof-auglag-ens-b01")]
    OofAugLagEnsB01,
    /// Wave 2B Upgrade 1: `oof-auglag-ens-b01` + 1-SE guarded CMH-screened K31 residual strictly
    /// inside outer training folds.
    #[value(name = "oof-auglag-ens-b01-k31-guarded")]
    OofAugLagEnsB01K31Guarded,
    /// Wave 2B Upgrade 1 negative control: identical to `oof-auglag-ens-b01-k31-guarded` with
    /// deterministically permuted K31 columns inside each outer fold (must not degrade vs `b01`).
    #[value(name = "oof-auglag-ens-b01-k31-shuffled")]
    OofAugLagEnsB01K31Shuffled,
}

impl From<MicArmArg> for grm::learn::micplan::Arm {
    fn from(a: MicArmArg) -> Self {
        match a {
            MicArmArg::Released => Self::Released,
            MicArmArg::Ordered => Self::Ordered,
            MicArmArg::GroupedHoldout => Self::GroupedHoldout,
            MicArmArg::CensoredScreen => Self::CensoredScreen,
            MicArmArg::Aft => Self::Aft,
            MicArmArg::AftAmr => Self::AftAmr,
            MicArmArg::LinearAftAmr => Self::LinearAftAmr,
            MicArmArg::HeteroAftAmr => Self::HeteroAftAmr,
            MicArmArg::AmrPlusK31Resid => Self::AmrPlusK31Resid,
            MicArmArg::Tobit => Self::Tobit,
            MicArmArg::TobitAmr => Self::TobitAmr,
            MicArmArg::TobitRe => Self::TobitRe,
            MicArmArg::PlateClampedSigma15Clip => Self::PlateClampedSigma15Clip,
            MicArmArg::CensorAdmetAugLag => Self::CensorAdmetAugLag,
            MicArmArg::OofAugLagB1 => Self::OofAugLagB1,
            MicArmArg::OofAugLagEnsB1 => Self::OofAugLagEnsB1,
            MicArmArg::OofAugLagEnsB01OrigVal => Self::OofAugLagEnsB01OrigVal,
            MicArmArg::OofAugLagEnsB01 => Self::OofAugLagEnsB01,
            MicArmArg::OofAugLagEnsB01K31Guarded => Self::OofAugLagEnsB01K31Guarded,
            MicArmArg::OofAugLagEnsB01K31Shuffled => Self::OofAugLagEnsB01K31Shuffled,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum LearnerArg {
    Scm,
    Cart,
    Rf,
    Gbt,
    Lasso,
}

impl From<LearnerArg> for grm::predict::Learner {
    fn from(l: LearnerArg) -> Self {
        match l {
            LearnerArg::Scm => Self::Scm,
            LearnerArg::Cart => Self::Cart,
            LearnerArg::Rf => Self::Rf,
            LearnerArg::Gbt => Self::Gbt,
            LearnerArg::Lasso => Self::Lasso,
        }
    }
}

/// `grm predict`: rows for every genome, FASTA files first, in the order
/// given. Rows are written once every genome is scored, so a refused genome
/// leaves no partial output.
fn predict(
    report: &std::path::Path,
    fasta: &[PathBuf],
    kset: &[PathBuf],
    matrix: Option<&std::path::Path>,
    models: Option<&std::path::Path>,
    learners: &[LearnerArg],
    out: Option<PathBuf>,
) -> Result<()> {
    anyhow::ensure!(
        !fasta.is_empty() || !kset.is_empty(),
        "give genomes with --fasta or --kset"
    );
    let mut model = grm::predict::Model::load(report)?;
    if let Some(path) = models {
        model.attach_saved(path)?;
    }
    let requested: Vec<grm::predict::Learner> = learners.iter().map(|&l| l.into()).collect();
    let learners = model.learners(&requested)?;
    for (learner, why) in &model.incomplete {
        eprintln!(
            "{}: {} left out, its published form is not a complete model: {why}",
            model.dataset,
            learner.name()
        );
    }
    if let Some(dir) = matrix {
        model.attach_matrix(dir)?;
    }
    let mut lines = Vec::new();
    for (path, is_fasta) in fasta
        .iter()
        .map(|p| (p, true))
        .chain(kset.iter().map(|p| (p, false)))
    {
        let genome = if is_fasta {
            model.genome_from_fasta(path)?
        } else {
            model.genome_from_kset(path)?
        };
        for row in model.predict(&genome, &learners) {
            serde_json::to_writer(&mut lines, &row)?;
            lines.push(b'\n');
        }
    }
    match out {
        Some(path) => {
            ensure_parent(&path)?;
            std::fs::write(&path, &lines).with_context(|| format!("write {}", path.display()))?;
        }
        None => std::io::stdout().write_all(&lines)?,
    }
    eprintln!(
        "{}: {} genomes scored with {}",
        model.dataset,
        fasta.len() + kset.len(),
        learners
            .iter()
            .map(|l| l.name())
            .collect::<Vec<_>>()
            .join(", ")
    );
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum SelectionRule {
    /// `curate::select_genomes`.
    Legacy,
    /// `curate::plan_group_sampling` (`curate::GROUP_SAMPLING_DESIGN`).
    #[value(name = "group-round-robin-v1")]
    GroupRoundRobinV1,
}

/// `curate::LabelRule` on the command line, with the same names as in qc.json.
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
enum LabelRuleArg {
    #[value(name = "r-or-s-wins")]
    ROrSWins,
    #[value(name = "intermediate-aside")]
    IntermediateAside,
    #[value(name = "most-resistant")]
    MostResistant,
    #[value(name = "intermediate-class")]
    IntermediateClass,
}

impl From<LabelRuleArg> for curate::LabelRule {
    fn from(arg: LabelRuleArg) -> Self {
        match arg {
            LabelRuleArg::ROrSWins => curate::LabelRule::ROrSWins,
            LabelRuleArg::IntermediateAside => curate::LabelRule::IntermediateAside,
            LabelRuleArg::MostResistant => curate::LabelRule::MostResistant,
            LabelRuleArg::IntermediateClass => curate::LabelRule::IntermediateClass,
        }
    }
}

/// A selection rule with its inputs, checked before curation reads anything.
enum Selector {
    Legacy,
    /// The group draw; each genome's group is its BV-BRC MLST sequence type
    /// (`group_of_mlst`).
    Groups {
        seed: u64,
        stratum: curate::AlwaysIncluded,
    },
}

fn selection_rule(
    rule: SelectionRule,
    seed: Option<u64>,
    stratum: Option<PathBuf>,
) -> Result<Selector> {
    match rule {
        SelectionRule::Legacy => {
            anyhow::ensure!(
                seed.is_none() && stratum.is_none(),
                "--selection-seed and --stratum apply only to --selection group-round-robin-v1"
            );
            Ok(Selector::Legacy)
        }
        SelectionRule::GroupRoundRobinV1 => {
            let seed = seed.context("--selection group-round-robin-v1 needs --selection-seed")?;
            let stratum = match stratum {
                Some(p) => serde_json::from_slice(
                    &std::fs::read(&p).with_context(|| format!("read {}", p.display()))?,
                )
                .with_context(|| format!("parse the stratum {}", p.display()))?,
                None => curate::AlwaysIncluded::default(),
            };
            Ok(Selector::Groups { seed, stratum })
        }
    }
}

/// A genome's group for the group draw: `mlst:<sequence type>` from its
/// BV-BRC genome record, or `singleton:<genome id>` when the record has no
/// sequence type, so every genome has a group (the rulings after lane INPUT).
fn group_of_mlst(genome_id: &str, mlst: Option<&str>) -> (String, bool) {
    match mlst.map(str::trim).filter(|m| !m.is_empty()) {
        Some(st) => (format!("mlst:{st}"), false),
        None => (format!("singleton:{genome_id}"), true),
    }
}

/// The genomes `selector` chooses for `species` at `cap`, in the order
/// genomes.txt keeps, with the record of how. A group draw also returns its
/// plan, which `run_curate_with` saves beside genomes.txt. `mlst` maps a
/// genome to its BV-BRC MLST field.
fn select_species(
    curated: &curate::Curated,
    species: &str,
    cap: usize,
    selector: &Selector,
    mlst: &HashMap<&str, &str>,
) -> Result<(
    Vec<String>,
    curate::Selection,
    Option<curate::GroupSamplingPlan>,
)> {
    match selector {
        Selector::Legacy => Ok((
            curate::select_genomes(&curated.phenotypes, &curated.datasets, species, cap),
            curate::Selection {
                rule: curate::LEGACY_SELECTION.to_string(),
                cap,
                seed: None,
                always_included: None,
                input_sha256: None,
                group_source: None,
                singletons: None,
            },
            None,
        )),
        Selector::Groups { seed, stratum } => {
            let ids = curate::labeled_genomes(&curated.phenotypes, &curated.datasets, species);
            let mut singletons = 0;
            let eligible: Vec<curate::EligibleGenome> = ids
                .iter()
                .map(|id| {
                    let (group_id, single) = group_of_mlst(id, mlst.get(id.as_str()).copied());
                    singletons += single as usize;
                    curate::EligibleGenome {
                        genome_id: id.clone(),
                        group_id,
                        always_included: None,
                    }
                })
                .collect();
            // One plan per species (`plan_group_sampling`), with the part of
            // the stratum that is this species'.
            let own: BTreeSet<&str> = ids.iter().map(String::as_str).collect();
            let always = curate::AlwaysIncluded {
                genome_ids: stratum
                    .genome_ids
                    .iter()
                    .filter(|id| own.contains(id.as_str()))
                    .cloned()
                    .collect(),
                ..stratum.clone()
            };
            let plan = curate::plan_group_sampling(&eligible, &always, cap, *seed)
                .with_context(|| format!("{species}: group-stratified selection"))?;
            let selection = curate::Selection {
                rule: plan.design.clone(),
                cap,
                seed: Some(*seed),
                always_included: Some(plan.always_included.clone()),
                input_sha256: Some(plan.input_sha256.clone()),
                group_source: Some(curate::MLST_GROUP_SOURCE.to_string()),
                singletons: Some(singletons),
            };
            Ok((plan.selected.clone(), selection, Some(plan)))
        }
    }
}

#[cfg(test)]
fn run_curate(
    layout: &Layout,
    cap: usize,
    min_class: usize,
    sigdrug: Option<PathBuf>,
) -> Result<()> {
    run_curate_with(
        layout,
        cap,
        min_class,
        sigdrug,
        &Selector::Legacy,
        curate::LabelRule::default(),
        None,
    )
}

fn run_curate_with(
    layout: &Layout,
    cap: usize,
    min_class: usize,
    sigdrug: Option<PathBuf>,
    selector: &Selector,
    label_rule: curate::LabelRule,
    breakpoint_table: Option<&std::path::Path>,
) -> Result<()> {
    // `grm learn` gates each dataset at this minimum; below the outer fold
    // count, a random-split fold lacks a class and `grm learn` stops with an
    // error. At or above it, moving duplicate groups whole
    // (`learn::isolate_groups`) can still empty a fold of one class in a
    // small cohort with many duplicates (docs/duplicate-isolation.md).
    let folds = grm::learn::eval::EvalConfig::default().folds;
    anyhow::ensure!(
        min_class >= folds,
        "--min-class {min_class} is below {folds}: each of the {folds} random-split folds needs a resistant and a susceptible genome"
    );
    let records: Vec<AmrRecord> = bvbrc::read_jsonl(&layout.amr())?;
    let genomes: Vec<GenomeRecord> = bvbrc::read_jsonl(&layout.genomes())?;
    let mlst: HashMap<&str, &str> = genomes
        .iter()
        .filter_map(|g| Some((g.genome_id.as_str(), g.mlst.as_deref()?)))
        .collect();
    let vocab = match &sigdrug {
        Some(dir) => drugs::Vocabulary::load_sigdrug(dir)?,
        None => {
            eprintln!(
                "no SigDrug vocabulary given; resolving antibiotic names with GRM's vocabulary only"
            );
            drugs::Vocabulary::default()
        }
    };
    let table = breakpoint_table
        .map(|p| grm::breakpoints::BreakpointTable::from_file_with_vocab(p, &vocab))
        .transpose()?;
    let cfg = QcConfig {
        min_class,
        label_rule,
        breakpoint_table: table.as_ref().map(grm::breakpoints::BreakpointTable::meta),
        ..Default::default()
    };
    let mut resolver = drugs::Resolver::new(vocab);
    let check_path = layout.species_check();
    let check = if check_path.exists() {
        Some(grm::species_check::read(&check_path)?)
    } else {
        eprintln!(
            "no species check at {}; curating without one (run `grm species-check` to drop genomes of another species)",
            check_path.display()
        );
        None
    };
    let wrong_species = check.as_ref().map(|c| c.failures()).unwrap_or_default();
    let mut curated = curate::curate_with_breakpoints(
        &records,
        &genomes,
        &cfg,
        &wrong_species,
        &mut resolver,
        table.as_ref(),
    )?;

    let dir = layout.curated();
    std::fs::create_dir_all(&dir)?;
    let mut raw_counts: BTreeMap<&str, usize> = BTreeMap::new();
    for r in &records {
        *raw_counts.entry(r.antibiotic.as_str()).or_default() += 1;
    }
    let mut names: Vec<DrugNameRow> = raw_counts
        .iter()
        .map(|(raw, &n)| {
            let resolution = &resolver.resolutions[*raw];
            DrugNameRow {
                records: n,
                class: drugs::class_of(&resolution.canonical),
                resolution,
            }
        })
        .collect();
    names.sort_by_key(|a| std::cmp::Reverse(a.records));
    std::fs::write(
        dir.join("drug_names.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "vocabulary": resolver.vocabulary_source(),
            "names": names,
        }))?,
    )?;
    let mut w = std::io::BufWriter::new(std::fs::File::create(dir.join("phenotypes.jsonl"))?);
    for p in &curated.phenotypes {
        serde_json::to_writer(&mut w, p)?;
        w.write_all(b"\n")?;
    }
    w.flush()?;
    // A side file for `grm provenance`; every other curated file is as before.
    let mut w = std::io::BufWriter::new(std::fs::File::create(dir.join("provenance.jsonl"))?);
    for row in &curated.provenance {
        serde_json::to_writer(&mut w, row)?;
        w.write_all(b"\n")?;
    }
    w.flush()?;
    std::fs::write(
        dir.join("funnel.json"),
        serde_json::to_vec_pretty(&curated.funnel)?,
    )?;
    /// qc.json's first element: the QC settings and the selection rule.
    #[derive(Serialize)]
    struct QcRecord<'a> {
        #[serde(flatten)]
        qc: &'a QcConfig,
        selection: curate::Selection,
    }
    let (seed, always_included, group_source) = match selector {
        Selector::Legacy => (None, None, None),
        Selector::Groups { seed, stratum } => (
            Some(*seed),
            Some(stratum.clone()),
            Some(curate::MLST_GROUP_SOURCE.to_string()),
        ),
    };
    let rule = match selector {
        Selector::Legacy => curate::LEGACY_SELECTION,
        Selector::Groups { .. } => curate::GROUP_SAMPLING_DESIGN,
    };
    let record = QcRecord {
        qc: &cfg,
        selection: curate::Selection {
            rule: rule.to_string(),
            cap,
            seed,
            always_included,
            input_sha256: None,
            group_source,
            singletons: None,
        },
    };
    std::fs::write(
        dir.join("qc.json"),
        serde_json::to_vec_pretty(&(&record, &curated.qc_failures))?,
    )?;

    let mut by_species: BTreeMap<String, usize> = BTreeMap::new();
    for d in &curated.datasets {
        *by_species.entry(d.species.clone()).or_default() += 1;
    }
    let mut selections = Vec::new();
    let mut stratum_used: BTreeSet<String> = BTreeSet::new();
    for (species, n_datasets) in by_species {
        let species = species.as_str();
        let slug = curate::slug(species);
        let labeled = curated
            .phenotypes
            .iter()
            .filter(|p| p.species == species && p.label.is_some())
            .map(|p| &p.genome_id)
            .collect::<BTreeSet<_>>()
            .len();
        let (ids, selection, plan) = select_species(&curated, species, cap, selector, &mlst)?;
        if let Some(a) = &selection.always_included {
            stratum_used.extend(a.genome_ids.iter().cloned());
        }
        let plan_path = layout.species_dir(&slug).join("selection.json");
        match &plan {
            Some(plan) => {
                ensure_parent(&plan_path)?;
                std::fs::write(&plan_path, serde_json::to_vec_pretty(plan)?)?;
            }
            None if plan_path.exists() => std::fs::remove_file(&plan_path)?,
            None => {}
        }
        for d in curated.datasets.iter_mut().filter(|d| d.species == species) {
            d.selection = Some(selection.clone());
        }
        let selected_unchecked = check.as_ref().map(|c| {
            let checked: BTreeSet<&str> = c
                .genomes
                .iter()
                .filter(|g| g.species == species)
                .map(|g| g.genome_id.as_str())
                .collect();
            ids.iter()
                .filter(|id| !checked.contains(id.as_str()))
                .count()
        });
        let path = layout.species_dir(&slug).join("genomes.txt");
        ensure_parent(&path)?;
        std::fs::write(&path, ids.join("\n") + "\n")?;
        selections.push(SpeciesSelection {
            species: species.to_string(),
            slug,
            datasets: n_datasets,
            labeled_genomes: labeled,
            selected_genomes: ids.len(),
            selected_unchecked,
        });
    }
    if let Selector::Groups { stratum, .. } = selector {
        let unused: Vec<&String> = stratum
            .genome_ids
            .iter()
            .filter(|id| !stratum_used.contains(*id))
            .collect();
        anyhow::ensure!(
            unused.is_empty(),
            "{} always-included genomes are eligible in no curated species, first {}",
            unused.len(),
            unused.first().map_or("", |s| s.as_str())
        );
    }
    std::fs::write(
        dir.join("datasets.json"),
        serde_json::to_vec_pretty(&curated.datasets)?,
    )?;
    selections.sort_by_key(|a| std::cmp::Reverse(a.labeled_genomes));
    std::fs::write(
        dir.join("species.json"),
        serde_json::to_vec_pretty(&selections)?,
    )?;

    eprintln!("{}", serde_json::to_string_pretty(&curated.funnel)?);
    eprintln!(
        "{} datasets across {} species",
        curated.datasets.len(),
        selections.len()
    );
    for s in &selections {
        eprintln!(
            "  {:<40} {:>3} datasets  {:>6} labeled  {:>5} selected",
            s.species, s.datasets, s.labeled_genomes, s.selected_genomes
        );
    }
    Ok(())
}

fn species_check(layout: &Layout, sketch_only: bool, reset: bool) -> Result<()> {
    #[derive(serde::Deserialize)]
    struct Row {
        species: String,
        slug: String,
    }
    let path = layout.curated().join("species.json");
    let rows: Vec<Row> = serde_json::from_slice(
        &std::fs::read(&path)
            .with_context(|| format!("run `grm curate` first ({})", path.display()))?,
    )?;
    let selected = rows
        .into_iter()
        .map(|r| {
            let ids = read_lines(&layout.species_dir(&r.slug).join("genomes.txt"))?;
            Ok((r.species, r.slug, ids))
        })
        .collect::<Result<Vec<_>>>()?;
    // Genomes an earlier check judged stay in, even after --reset: curation
    // has since dropped the failures from genomes.txt. Without --reset its
    // references and verdicts stay too.
    let earlier_path = layout.species_check();
    let earlier = if earlier_path.exists() {
        Some(grm::species_check::read(&earlier_path)?)
    } else {
        None
    };
    let lists = grm::species_check::cohort_lists(selected, earlier.as_ref());
    let started = std::time::Instant::now();
    let cohorts = grm::species_check::load_cohorts(layout, &lists)?;
    let sketched: usize = cohorts.iter().map(|c| c.sketches.len()).sum();
    let missing: usize = cohorts.iter().map(|c| c.unchecked.len()).sum();
    eprintln!(
        "{sketched} genomes sketched, {missing} without FASTA or sketch, in {:.0}s",
        started.elapsed().as_secs_f64()
    );
    if sketch_only {
        return Ok(());
    }
    if reset && let Some(e) = &earlier {
        grm::species_check::ensure_recorded_failures_judgeable(&cohorts, e)?;
    }
    let recorded = if reset { None } else { earlier.as_ref() };
    let check = grm::species_check::check(cohorts, &Default::default(), recorded)?;
    let out = grm::species_check::write(layout, &check)?;
    for s in &check.species {
        eprintln!(
            "  {:<40} {:>5} checked  {:>3} failed  {:>3} borderline  {:>4} unchecked  reference {}",
            s.species,
            s.checked,
            s.failed,
            s.borderline,
            s.unchecked.len(),
            s.reference
        );
    }
    for p in &check.pairs {
        let outcome = if p.same_group {
            "borderline, one genomic group"
        } else {
            "fail"
        };
        eprintln!(
            "  {} nearer {}: {} genomes ({:.2}%), {outcome}",
            p.labelled,
            p.nearer,
            p.genomes,
            p.share * 100.0
        );
    }
    for g in &check.genomes {
        if let Some(now) = &g.kept_fail {
            eprintln!(
                "  kept failed {} ({}): recorded as failed, this check judged {now}; --reset to rejudge",
                g.genome_id, g.species
            );
        }
        if g.verdict == grm::species_check::Verdict::Fail {
            let why = g.reason.as_deref().unwrap_or("");
            eprintln!("  fail {} ({}): {why}", g.genome_id, g.species);
        }
    }
    eprintln!("species check written to {}", out.display());
    Ok(())
}

fn curated_species(layout: &Layout) -> Result<Vec<String>> {
    #[derive(serde::Deserialize)]
    struct Row {
        slug: String,
    }
    let path = layout.curated().join("species.json");
    let rows: Vec<Row> = serde_json::from_slice(
        &std::fs::read(&path)
            .with_context(|| format!("run `grm curate` first ({})", path.display()))?,
    )?;
    Ok(rows.into_iter().map(|r| r.slug).collect())
}

fn read_lines(path: &std::path::Path) -> Result<Vec<String>> {
    Ok(std::fs::read_to_string(path)
        .with_context(|| format!("read {}", path.display()))?
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .map(String::from)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use grm::matrix::FeatureMatrix;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    use std::path::Path;

    #[test]
    fn label_rule_names_on_the_command_line_are_the_names_qc_json_records() {
        use clap::ValueEnum;
        for arg in LabelRuleArg::value_variants() {
            let name = arg.to_possible_value().unwrap().get_name().to_string();
            let rule: curate::LabelRule = (*arg).into();
            assert_eq!(serde_json::to_value(rule).unwrap(), name);
        }
        let cli = Cli::try_parse_from(["grm", "curate"]).unwrap();
        let Command::Curate { label_rule, .. } = cli.command else {
            panic!("not curate")
        };
        assert!(curate::LabelRule::from(label_rule).is_default());
    }

    #[test]
    fn a_curate_run_under_another_label_rule_records_it_in_qc_json() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        species_check_fixture(dir.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        let qc = |layout: &Layout| curated_json(layout, "qc.json");
        run_curate(&layout, 30, folds, None).unwrap();
        assert!(qc(&layout)[0].get("label_rule").is_none());
        run_curate_with(
            &layout,
            30,
            folds,
            None,
            &Selector::Legacy,
            curate::LabelRule::IntermediateAside,
            None,
        )
        .unwrap();
        assert_eq!(qc(&layout)[0]["label_rule"], "intermediate-aside");
    }

    #[test]
    fn curate_breakpoint_table_cli_records_sha256_and_none_preserves_bytes() {
        // Default CLI parses breakpoint_table as None; --breakpoint-table wires Some.
        let cli_none = Cli::try_parse_from(["grm", "curate"]).unwrap();
        let Command::Curate {
            breakpoint_table: bp_none,
            ..
        } = cli_none.command
        else {
            panic!("not curate");
        };
        assert!(bp_none.is_none());

        let cli_some =
            Cli::try_parse_from(["grm", "curate", "--breakpoint-table", "bp.tsv"]).unwrap();
        let Command::Curate {
            breakpoint_table: bp_some,
            ..
        } = cli_some.command
        else {
            panic!("not curate");
        };
        assert_eq!(bp_some.as_deref(), Some(Path::new("bp.tsv")));

        // Byte-for-byte parity when --breakpoint-table is omitted.
        let dir_a = tempfile::tempdir().unwrap();
        let dir_b = tempfile::tempdir().unwrap();
        species_check_fixture(dir_a.path());
        species_check_fixture(dir_b.path());
        let layout_a = Layout::new(dir_a.path());
        let layout_b = Layout::new(dir_b.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        run_curate(&layout_a, 30, folds, None).unwrap();
        run_curate_with(
            &layout_b,
            30,
            folds,
            None,
            &Selector::Legacy,
            curate::LabelRule::default(),
            None,
        )
        .unwrap();

        for name in [
            "qc.json",
            "phenotypes.jsonl",
            "datasets.json",
            "funnel.json",
        ] {
            let bytes_a = std::fs::read(layout_a.curated().join(name)).unwrap();
            let bytes_b = std::fs::read(layout_b.curated().join(name)).unwrap();
            assert_eq!(
                bytes_a, bytes_b,
                "{name} bytes drifted without breakpoint table"
            );
            let text = String::from_utf8(bytes_a).unwrap();
            assert!(
                !text.contains("breakpoint_table"),
                "{name} leaked breakpoint_table"
            );
            assert!(!text.contains("public_mic_"), "{name} leaked public_mic_");
        }

        // Valid TSV records SHA-256 in qc.json and writes public_mic_summary in funnel.json
        // without changing datasets.json.
        // Every species, drug, and cut value in this table is made up for tests.
        let tsv_content = concat!(
            "species\tantibiotic\tformulation\tmethod\tunits\tindication\ts_le_mg_l\tr_gt_mg_l\tatu_lo_mg_l\tatu_hi_mg_l\tauthority\tedition\tnotes\n",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\tfixture\n",
        );
        let bp_path = dir_b.path().join("synthetic_bp.tsv");
        std::fs::write(&bp_path, tsv_content).unwrap();
        let expected_table = grm::breakpoints::BreakpointTable::from_file(&bp_path).unwrap();

        run_curate_with(
            &layout_b,
            30,
            folds,
            None,
            &Selector::Legacy,
            curate::LabelRule::default(),
            Some(&bp_path),
        )
        .unwrap();

        let qc_b = curated_json(&layout_b, "qc.json");
        assert_eq!(
            qc_b[0]["breakpoint_table"],
            serde_json::to_value(expected_table.meta()).unwrap()
        );
        let funnel_b = curated_json(&layout_b, "funnel.json");
        assert!(funnel_b.get("public_mic_summary").is_some());
        assert_eq!(
            std::fs::read(layout_a.curated().join("datasets.json")).unwrap(),
            std::fs::read(layout_b.curated().join("datasets.json")).unwrap(),
            "datasets.json must remain unchanged when --breakpoint-table is supplied"
        );

        // Invalid TSV (duplicate key) fails closed.
        let bad_path = dir_b.path().join("bad_bp.tsv");
        // Synthetic made-up table values.
        let bad_tsv = concat!(
            "species\tantibiotic\tformulation\tmethod\tunits\tindication\ts_le_mg_l\tr_gt_mg_l\tatu_lo_mg_l\tatu_hi_mg_l\tauthority\tedition\tnotes\n",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t\n",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t\n",
        );
        std::fs::write(&bad_path, bad_tsv).unwrap();
        assert!(
            run_curate_with(
                &layout_b,
                30,
                folds,
                None,
                &Selector::Legacy,
                curate::LabelRule::default(),
                Some(&bad_path),
            )
            .is_err()
        );
    }

    #[test]
    fn curate_cli_run_dispatches_breakpoint_table_and_vocabulary() {
        let dir = tempfile::tempdir().unwrap();
        let bvbrc_dir = dir.path().join("bvbrc");
        std::fs::create_dir_all(&bvbrc_dir).unwrap();

        let amr_lines = [
            serde_json::json!({
                "genome_id": "test-g1",
                "antibiotic": "drug-alpha",
                "resistant_phenotype": "Susceptible",
                "measurement_value": "0.5",
                "measurement_unit": "mg/L",
                "laboratory_typing_method": "Broth dilution",
            }),
            serde_json::json!({
                "genome_id": "test-g2",
                "antibiotic": "drug-alpha-syn",
                "resistant_phenotype": "Resistant",
                "measurement_value": "16",
                "measurement_unit": "mg/L",
                "laboratory_typing_method": "Broth dilution",
            }),
        ]
        .iter()
        .map(|row| format!("{row}\n"))
        .collect::<String>();
        std::fs::write(bvbrc_dir.join("genome_amr.jsonl"), amr_lines).unwrap();

        let genome_lines = ["test-g1", "test-g2"]
            .iter()
            .map(|id| {
                format!(
                    "{}\n",
                    serde_json::json!({
                        "genome_id": id,
                        "species": "Species alpha",
                        "genome_length": "5000000",
                    })
                )
            })
            .collect::<String>();
        std::fs::write(bvbrc_dir.join("genomes.jsonl"), genome_lines).unwrap();

        let vocab_dir = tempfile::tempdir().unwrap();
        std::fs::write(
            vocab_dir.path().join("preferred_ingredients.tsv"),
            "value\tpreferred_name\tclassification\ndrug-alpha\tdrug-alpha\tgeneric\n",
        )
        .unwrap();
        std::fs::write(
            vocab_dir.path().join("preferred_base_names.tsv"),
            "value\tpreferred_name\tclassification\n",
        )
        .unwrap();
        std::fs::write(
            vocab_dir.path().join("brand_generic_folds.tsv"),
            "observed\tcanonical\ndrug-alpha-syn\tdrug-alpha\n",
        )
        .unwrap();
        for file in ["drug_name_typo_folds.tsv", "ingredient_abbrev_folds.tsv"] {
            std::fs::write(vocab_dir.path().join(file), "observed\tcanonical\n").unwrap();
        }
        std::fs::write(
            vocab_dir.path().join("salt_base_ingredients.tsv"),
            "ingredient_name\tsalt_base_ingredient\n",
        )
        .unwrap();

        // Every species, drug, and cut value in this table is made up for tests.
        let tsv_content = concat!(
            "species\tantibiotic\tformulation\tmethod\tunits\tindication\ts_le_mg_l\tr_gt_mg_l\tatu_lo_mg_l\tatu_hi_mg_l\tauthority\tedition\tnotes\n",
            "Species alpha\tdrug-alpha-syn\tsingle\tmic\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\tdispatch\n",
        );
        let bp_path = dir.path().join("dispatch_bp.tsv");
        std::fs::write(&bp_path, tsv_content).unwrap();

        let vocab = drugs::Vocabulary::load_sigdrug(vocab_dir.path()).unwrap();
        let expected_meta =
            grm::breakpoints::BreakpointTable::from_file_with_vocab(&bp_path, &vocab)
                .unwrap()
                .meta();

        let folds = grm::learn::eval::EvalConfig::default().folds;
        let cli = Cli::try_parse_from([
            "grm",
            "--data",
            dir.path().to_str().unwrap(),
            "curate",
            "--cap",
            "30",
            "--min-class",
            &folds.to_string(),
            "--sigdrug-vocabulary",
            vocab_dir.path().to_str().unwrap(),
            "--breakpoint-table",
            bp_path.to_str().unwrap(),
        ])
        .unwrap();
        run(cli).unwrap();

        let layout = Layout::new(dir.path());
        let qc = curated_json(&layout, "qc.json");
        assert_eq!(
            qc[0]["breakpoint_table"],
            serde_json::to_value(&expected_meta).unwrap()
        );
        assert_eq!(qc[0]["breakpoint_table"]["authority"], "SYNTHETIC");
        assert_eq!(qc[0]["breakpoint_table"]["edition"], "v1");
        assert_eq!(qc[0]["breakpoint_table"]["entries"], 1);
        assert_eq!(qc[0]["breakpoint_table"]["sha256"], expected_meta.sha256);

        let funnel = curated_json(&layout, "funnel.json");
        let summary = &funnel["public_mic_summary"];
        assert_eq!(summary["pairs_public_mic_rs"], 2);
        assert_eq!(summary["pairs_public_mic_no_entry"], 0);
        assert_eq!(summary["pairs_reported_and_public_agree"], 2);
        assert_eq!(summary["pairs_reported_and_public_discordant"], 0);

        let phenotypes: Vec<curate::Phenotype> =
            bvbrc::read_jsonl(&layout.curated().join("phenotypes.jsonl")).unwrap();
        assert_eq!(phenotypes.len(), 2);
        let g1 = phenotypes
            .iter()
            .find(|p| p.genome_id == "test-g1")
            .unwrap();
        let g2 = phenotypes
            .iter()
            .find(|p| p.genome_id == "test-g2")
            .unwrap();
        assert_eq!(g1.public_mic_call, Some(curate::Call::S));
        assert_eq!(g1.public_mic_status.as_deref(), Some("s"));
        assert_eq!(g2.public_mic_call, Some(curate::Call::R));
        assert_eq!(g2.public_mic_status.as_deref(), Some("r"));
    }

    #[test]
    fn curate_cli_run_rejects_missing_breakpoint_table_path() {
        let dir = tempfile::tempdir().unwrap();
        let bvbrc_dir = dir.path().join("bvbrc");
        std::fs::create_dir_all(&bvbrc_dir).unwrap();

        let amr_line = format!(
            "{}\n",
            serde_json::json!({
                "genome_id": "madeup_g1",
                "antibiotic": "drug-alpha",
                "resistant_phenotype": "Susceptible",
                "measurement_value": "0.5",
                "measurement_unit": "mg/L",
                "laboratory_typing_method": "Broth dilution",
            })
        );
        std::fs::write(bvbrc_dir.join("genome_amr.jsonl"), amr_line).unwrap();
        let genome_line = format!(
            "{}\n",
            serde_json::json!({
                "genome_id": "madeup_g1",
                "species": "Species alpha",
                "genome_length": "5000000",
            })
        );
        std::fs::write(bvbrc_dir.join("genomes.jsonl"), genome_line).unwrap();

        let missing_path = dir.path().join("does_not_exist_breakpoints.tsv");
        let folds = grm::learn::eval::EvalConfig::default().folds;
        let cli = Cli::try_parse_from([
            "grm",
            "--data",
            dir.path().to_str().unwrap(),
            "curate",
            "--cap",
            "30",
            "--min-class",
            &folds.to_string(),
            "--breakpoint-table",
            missing_path.to_str().unwrap(),
        ])
        .unwrap();

        // f61: missing --breakpoint-table path stops with an error naming the path and writes 0 files.
        let err = run(cli).unwrap_err();
        assert!(
            err.to_string()
                .contains(&missing_path.display().to_string()),
            "expected missing table path in error, got: {err}"
        );
        let curated_dir = Layout::new(dir.path()).curated();
        assert!(
            !curated_dir.exists(),
            "expected 0 curated files when --breakpoint-table is missing"
        );
    }

    #[test]
    fn curate_cli_run_admits_measurement_only_record_into_curated_files() {
        let dir = tempfile::tempdir().unwrap();
        let bvbrc_dir = dir.path().join("bvbrc");
        std::fs::create_dir_all(&bvbrc_dir).unwrap();

        let amr_line = format!(
            "{}\n",
            serde_json::json!({
                "genome_id": "madeup_g_meas",
                "antibiotic": "drug-alpha",
                "measurement": "<=0.5",
                "measurement_unit": "ug/mL",
                "laboratory_typing_method": "Broth dilution",
            })
        );
        std::fs::write(bvbrc_dir.join("genome_amr.jsonl"), amr_line).unwrap();
        let genome_line = format!(
            "{}\n",
            serde_json::json!({
                "genome_id": "madeup_g_meas",
                "species": "Species alpha",
                "genome_length": "5000000",
            })
        );
        std::fs::write(bvbrc_dir.join("genomes.jsonl"), genome_line).unwrap();

        let vocab_dir = tempfile::tempdir().unwrap();
        std::fs::write(
            vocab_dir.path().join("preferred_ingredients.tsv"),
            "value\tpreferred_name\tclassification\ndrug-alpha\tdrug-alpha\tgeneric\n",
        )
        .unwrap();
        std::fs::write(
            vocab_dir.path().join("preferred_base_names.tsv"),
            "value\tpreferred_name\tclassification\n",
        )
        .unwrap();
        for file in [
            "drug_name_typo_folds.tsv",
            "brand_generic_folds.tsv",
            "ingredient_abbrev_folds.tsv",
        ] {
            std::fs::write(vocab_dir.path().join(file), "observed\tcanonical\n").unwrap();
        }
        std::fs::write(
            vocab_dir.path().join("salt_base_ingredients.tsv"),
            "ingredient_name\tsalt_base_ingredient\n",
        )
        .unwrap();

        // Every species, drug, and cut value in this table is made up for tests.
        let tsv_content = concat!(
            "species\tantibiotic\tformulation\tmethod\tunits\tindication\ts_le_mg_l\tr_gt_mg_l\tatu_lo_mg_l\tatu_hi_mg_l\tauthority\tedition\tnotes\n",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t\n",
        );
        let bp_path = dir.path().join("meas_only_bp.tsv");
        std::fs::write(&bp_path, tsv_content).unwrap();

        let folds = grm::learn::eval::EvalConfig::default().folds;
        let cli = Cli::try_parse_from([
            "grm",
            "--data",
            dir.path().to_str().unwrap(),
            "curate",
            "--cap",
            "30",
            "--min-class",
            &folds.to_string(),
            "--sigdrug-vocabulary",
            vocab_dir.path().to_str().unwrap(),
            "--breakpoint-table",
            bp_path.to_str().unwrap(),
        ])
        .unwrap();
        run(cli).unwrap();

        let layout = Layout::new(dir.path());
        let phenotypes: Vec<curate::Phenotype> =
            bvbrc::read_jsonl(&layout.curated().join("phenotypes.jsonl")).unwrap();
        assert_eq!(phenotypes.len(), 1);
        assert_eq!(phenotypes[0].genome_id, "madeup_g_meas");
        assert_eq!(phenotypes[0].reported, None);
        assert_eq!(phenotypes[0].label, None);
        assert_eq!(phenotypes[0].public_mic_call, Some(curate::Call::S));
        assert_eq!(phenotypes[0].public_mic_status.as_deref(), Some("s"));

        let provenance: Vec<curate::PairProvenance> =
            bvbrc::read_jsonl(&layout.curated().join("provenance.jsonl")).unwrap();
        assert_eq!(provenance.len(), 1);
        assert_eq!(provenance[0].genome_id, "madeup_g_meas");
        assert_eq!(provenance[0].antibiotic, "drug-alpha");
        assert_eq!(provenance[0].n_records, 1);

        let funnel = curated_json(&layout, "funnel.json");
        assert_eq!(funnel["records_no_measure"], 0);
        assert_eq!(funnel["pairs_unlabeled"], 1);
        assert_eq!(funnel["public_mic_summary"]["pairs_public_mic_rs"], 1);
    }

    #[test]
    fn count_takes_only_a_k_the_kmer_space_supports() {
        let parse = |k: &str| Cli::try_parse_from(["grm", "count", "--species", "s", "--k", k]);
        for k in ["4", "33", "40"] {
            let err = parse(k).err().unwrap();
            assert_eq!(err.kind(), clap::error::ErrorKind::ValueValidation, "k={k}");
        }
        for k in [MIN_K, PIPELINE_K, MAX_K] {
            let Command::Count { k: parsed, .. } = parse(&k.to_string()).unwrap().command else {
                panic!("parsed another command");
            };
            assert_eq!(parsed, k);
        }
    }

    #[test]
    fn matrix_takes_only_a_column_block_width_of_whole_words() {
        let parse = |w: &str| {
            Cli::try_parse_from(["grm", "matrix", "--species", "s", "--column-blocks", w])
        };
        for w in ["0", "32", "96", "100", "x"] {
            let err = parse(w).err().unwrap();
            assert_eq!(err.kind(), clap::error::ErrorKind::ValueValidation, "{w}");
        }
        // clap reads a leading minus as another flag.
        assert!(parse("-64").is_err());
        for w in [64, 128, 4096] {
            let Command::Matrix { column_blocks, .. } = parse(&w.to_string()).unwrap().command
            else {
                panic!("parsed another command");
            };
            assert_eq!(column_blocks, Some(w));
        }
        let plain = Cli::try_parse_from(["grm", "matrix", "--species", "s"]).unwrap();
        let Command::Matrix { column_blocks, .. } = plain.command else {
            panic!("parsed another command");
        };
        assert_eq!(column_blocks, None);
    }

    /// Without `--disk-sparse`, `grm matrix` and `grm pipeline` parse to the
    /// stock path. The sparse flags need `--disk-sparse`, and `--disk-sparse`
    /// `--exp-pick` is off unless given, its two settings need it, and it
    /// is refused beside the experiments that change or add fits.
    #[test]
    fn learn_takes_the_c9_pick_only_when_asked() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument};
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let Command::Learn {
            exp_pick,
            exp_pick_inner,
            exp_pick_tie,
            ..
        } = parse(&["grm", "learn", "--species", "s"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (exp_pick, exp_pick_inner, exp_pick_tie),
            (None, 3, PickTieArg::Later)
        );
        let Command::Learn {
            exp_pick,
            exp_pick_inner,
            exp_pick_tie,
            ..
        } = parse(&[
            "grm",
            "learn",
            "--species",
            "s",
            "--exp-pick",
            "p",
            "--exp-pick-inner",
            "0",
            "--exp-pick-tie",
            "earlier",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (exp_pick, exp_pick_inner, exp_pick_tie),
            (Some(PathBuf::from("p")), 0, PickTieArg::Earlier)
        );
        let kind = |args: &[&str]| parse(args).err().map(|e| e.kind());
        for flag in ["--exp-pick-inner", "--exp-pick-tie"] {
            let value = if flag == "--exp-pick-tie" {
                "later"
            } else {
                "3"
            };
            assert_eq!(
                kind(&["grm", "learn", "--species", "s", flag, value]),
                Some(MissingRequiredArgument)
            );
        }
        for other in [
            &["--learner-seed", "7"][..],
            &["--exp-tie-rule", "exact"][..],
            &["--exp-null-refit", "n"][..],
            &["--exp-mic", "released"][..],
        ] {
            let mut args = vec!["grm", "learn", "--species", "s", "--exp-pick", "p"];
            args.extend_from_slice(other);
            assert_eq!(kind(&args), Some(ArgumentConflict), "{other:?}");
        }
    }

    /// `--exp-selective` is off unless given, works on both drawn and
    /// `--fold-file` runs, and is refused beside experiments that change fits.
    #[test]
    fn learn_takes_the_selective_flag_only_when_asked() {
        use clap::error::ErrorKind::ArgumentConflict;
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let Command::Learn { exp_selective, .. } =
            parse(&["grm", "learn", "--species", "s"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_selective, None);

        let Command::Learn { exp_selective, .. } = parse(&[
            "grm",
            "learn",
            "--species",
            "s",
            "--exp-selective",
            "sel-out",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_selective, Some(PathBuf::from("sel-out")));

        assert!(
            parse(&[
                "grm",
                "learn",
                "--species",
                "s",
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--exp-selective",
                "sel-out",
            ])
            .is_ok()
        );

        let kind = |args: &[&str]| parse(args).err().map(|e| e.kind());
        for other in [
            &["--learner-seed", "7"][..],
            &["--exp-tie-rule", "exact"][..],
            &["--exp-tie-trace", "t.jsonl"][..],
            &["--exp-tie-out", "x"][..],
            &["--exp-null-refit", "n"][..],
            &["--exp-mic", "released"][..],
            &["--exp-cohort", "c", "--exp-cohort-out", "co"][..],
            &[
                "--exp-inputs",
                "program",
                "--exp-program-tables",
                "pt",
                "--exp-pick",
                "p",
                "--force",
            ][..],
            &["--exp-screen", "cmh", "--exp-pick", "p", "--force"][..],
            &["--exp-floor", "3", "--exp-pick", "p", "--force"][..],
            &[
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--exp-settings",
                "s.json",
                "--force",
            ][..],
        ] {
            let mut args = vec!["grm", "learn", "--species", "s", "--exp-selective", "sel"];
            args.extend_from_slice(other);
            assert_eq!(kind(&args), Some(ArgumentConflict), "{other:?}");
        }
    }

    /// `--exp-engine` is off unless given, works on both drawn and
    /// `--fold-file` runs, and is refused beside incompatible or
    /// early-returning experiment flags.
    #[test]
    fn learn_takes_the_exp_engine_flag_only_when_asked() {
        use clap::error::ErrorKind::ArgumentConflict;
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let Command::Learn { exp_engine, .. } =
            parse(&["grm", "learn", "--species", "s"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_engine, None);

        let Command::Learn { exp_engine, .. } =
            parse(&["grm", "learn", "--species", "s", "--exp-engine", "eng-out"])
                .unwrap()
                .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_engine, Some(PathBuf::from("eng-out")));

        assert!(
            parse(&[
                "grm",
                "learn",
                "--species",
                "s",
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--exp-engine",
                "eng-out",
            ])
            .is_ok()
        );

        let kind = |args: &[&str]| parse(args).err().map(|e| e.kind());
        for other in [
            &["--exp-mic", "released"][..],
            &["--exp-cohort", "c", "--exp-cohort-out", "co"][..],
            &[
                "--exp-inputs",
                "program",
                "--exp-program-tables",
                "pt",
                "--exp-pick",
                "p",
                "--force",
            ][..],
            &["--exp-screen", "cmh", "--exp-pick", "p", "--force"][..],
            &["--exp-floor", "3", "--exp-pick", "p", "--force"][..],
            &[
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--exp-settings",
                "s.json",
                "--force",
            ][..],
            &["--exp-tie-out", "x"][..],
            &["--exp-null-refit", "n"][..],
            &["--exp-selective", "sel"][..],
        ] {
            let mut args = vec!["grm", "learn", "--species", "s", "--exp-engine", "eng"];
            args.extend_from_slice(other);
            assert_eq!(kind(&args), Some(ArgumentConflict), "{other:?}");
        }

        // CLI preflight rejects overlap/containment with a missing normal
        // reports directory BEFORE creating either directory.
        let pid = std::process::id();
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let tmp_root = std::env::temp_dir().join(format!("grm_cli_exp_preflight_{pid}_{nanos}"));
        std::fs::create_dir_all(&tmp_root).unwrap();
        let layout = Layout::new(&tmp_root);
        let cfg = grm::learn::eval::EvalConfig::default();
        let reports_out = grm::analysis::reports_dir(&layout, "synthia", &cfg);
        assert!(
            preflight_exp_engine_learn_dirs(&reports_out, std::slice::from_ref(&reports_out))
                .is_err()
        );
        assert!(
            !reports_out.exists(),
            "CLI overlap preflight must not create the missing reports directory"
        );
        let species_parent = layout.species_dir("synthia");
        assert!(
            preflight_exp_engine_learn_dirs(&species_parent, std::slice::from_ref(&reports_out))
                .is_err()
        );
        assert!(
            !species_parent.exists() && !reports_out.exists(),
            "CLI containment preflight must not create either directory"
        );
        let separate_sidecar = tmp_root.join("separate_engine_out");
        assert!(
            preflight_exp_engine_learn_dirs(&separate_sidecar, std::slice::from_ref(&reports_out))
                .is_ok()
        );
        assert!(
            !separate_sidecar.exists() && !reports_out.exists(),
            "CLI preflight itself must remain non-creating"
        );
        let _ = std::fs::remove_dir_all(&tmp_root);
    }

    /// `--exp-inputs` is off unless given, needs `--exp-pick`,
    /// `--exp-program-tables` and `--force`, its settings need it, and it is
    /// refused beside the experiments that change or add fits.
    #[test]
    fn learn_takes_the_c3_input_arm_only_when_asked() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument};
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let Command::Learn {
            exp_inputs,
            exp_program_tables,
            exp_program_column,
            exp_program_rows,
            ..
        } = parse(&["grm", "learn", "--species", "s"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (
                exp_inputs,
                exp_program_tables,
                exp_program_column,
                exp_program_rows
            ),
            (None, None, ProgramColumnArg::Symbol, ProgramRowsArg::Amr)
        );
        let full = [
            "grm",
            "learn",
            "--species",
            "s",
            "--force",
            "--exp-pick",
            "p",
            "--exp-pick-inner",
            "0",
            "--exp-inputs",
            "k31-program",
            "--exp-program-tables",
            "t",
        ];
        let Command::Learn {
            exp_inputs,
            exp_program_tables,
            ..
        } = parse(&full).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (exp_inputs, exp_program_tables),
            (Some(InputArmArg::K31Program), Some(PathBuf::from("t")))
        );
        let kind = |args: &[&str]| parse(args).err().map(|e| e.kind());
        for left_out in ["--force", "--exp-pick", "--exp-program-tables"] {
            let mut args: Vec<&str> = Vec::new();
            let mut skip = false;
            for a in full {
                if skip {
                    skip = false;
                    continue;
                }
                if a == left_out {
                    skip = a != "--force";
                    continue;
                }
                if left_out == "--exp-pick" && a == "--exp-pick-inner" {
                    skip = true;
                    continue;
                }
                args.push(a);
            }
            assert_eq!(kind(&args), Some(MissingRequiredArgument), "{left_out}");
        }
        for (flag, value) in [
            ("--exp-program-tables", "t"),
            ("--exp-program-column", "class"),
            ("--exp-program-rows", "all"),
        ] {
            assert_eq!(
                kind(&["grm", "learn", "--species", "s", flag, value]),
                Some(MissingRequiredArgument),
                "{flag}"
            );
        }
        for other in [
            &["--learner-seed", "7"][..],
            &["--exp-tie-rule", "exact"][..],
            &["--exp-null-refit", "n"][..],
            &["--exp-mic", "released"][..],
        ] {
            let mut args = full.to_vec();
            args.extend_from_slice(other);
            assert_eq!(kind(&args), Some(ArgumentConflict), "{other:?}");
        }
    }

    /// At 0 inner folds every C3 arm runs and names nothing. Above 0, the
    /// arm `program` alone runs, under its own name; each other arm is
    /// refused with a message that names it.
    #[test]
    fn only_the_program_arm_fits_inner_folds() {
        use grm::input_arms::Arm;
        let arms = [
            Arm::Program,
            Arm::K31Program,
            Arm::K31Counts,
            Arm::K31Aa,
            Arm::Unitigs,
        ];
        for arm in arms {
            assert_eq!(input_arm_inner(arm, 0).unwrap(), None, "{}", arm.name());
        }
        assert_eq!(input_arm_inner(Arm::Program, 3).unwrap(), Some("program"));
        for arm in &arms[1..] {
            let e = format!("{:#}", input_arm_inner(*arm, 3).unwrap_err());
            assert!(
                e.contains(&format!("--exp-inputs {} ", arm.name()))
                    && e.contains("--exp-pick-inner 0"),
                "{e}"
            );
        }
    }

    /// The three matrix arms take `--exp-input-matrix` and not the program's
    /// tables, and the program arms the reverse.
    #[test]
    fn learn_takes_a_c3_matrix_arm_with_its_build_only() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument};
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let base = [
            "grm",
            "learn",
            "--species",
            "s",
            "--force",
            "--exp-pick",
            "p",
            "--exp-pick-inner",
            "0",
            "--exp-inputs",
        ];
        for (arm, want) in [
            ("k31-counts", InputArmArg::K31Counts),
            ("k31-aa", InputArmArg::K31Aa),
            ("unitigs", InputArmArg::Unitigs),
        ] {
            let mut args = base.to_vec();
            args.extend_from_slice(&[arm, "--exp-input-matrix", "m"]);
            let Command::Learn {
                exp_inputs,
                exp_input_matrix,
                exp_program_tables,
                ..
            } = parse(&args).unwrap().command
            else {
                panic!("parsed another command");
            };
            assert_eq!(
                (exp_inputs, exp_input_matrix, exp_program_tables),
                (Some(want), Some(PathBuf::from("m")), None)
            );
            let mut bare = base.to_vec();
            bare.push(arm);
            let kind = |a: &[&str]| parse(a).err().map(|e| e.kind());
            assert_eq!(kind(&bare), Some(MissingRequiredArgument), "{arm}");
            let mut tables = bare.clone();
            tables.extend_from_slice(&["--exp-program-tables", "t"]);
            assert!(parse(&tables).is_err(), "{arm} with the program's tables");
            let mut both = args.clone();
            both.extend_from_slice(&["--exp-program-tables", "t"]);
            assert_eq!(kind(&both), Some(ArgumentConflict), "{arm}");
        }
        let mut program = base.to_vec();
        program.extend_from_slice(&["program", "--exp-input-matrix", "m"]);
        assert!(parse(&program).is_err());
        assert!(
            parse(&["grm", "learn", "--species", "s", "--exp-input-matrix", "m"]).is_err(),
            "--exp-input-matrix needs --exp-inputs"
        );
        assert!(
            parse(&[
                "grm",
                "exp-input-build",
                "unitigs",
                "--species",
                "s",
                "--out",
                "o",
                "--graph",
                "grm"
            ])
            .is_ok()
        );
    }

    /// The C4 arms (`learn::screen_arm`) are off unless asked for, need
    /// --force and --exp-pick, and are refused beside each other and the
    /// other experiments. What clap cannot check is refused before the arm
    /// is turned on: inner fits, and the floor arm at another budget.
    #[test]
    fn learn_takes_the_c4_screen_and_floor_arms_only_when_asked() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument, ValueValidation};
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let Command::Learn {
            exp_screen,
            exp_floor,
            ..
        } = parse(&["grm", "learn", "--species", "s"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!((exp_screen, exp_floor), (None, None));
        let base = [
            "grm",
            "learn",
            "--species",
            "s",
            "--force",
            "--exp-pick",
            "p",
            "--exp-pick-inner",
            "0",
        ];
        let with = |extra: &[&'static str]| -> Vec<&'static str> {
            let mut args = base.to_vec();
            args.extend_from_slice(extra);
            args
        };
        let Command::Learn {
            exp_screen,
            exp_floor,
            screened_features,
            ..
        } = parse(&with(&[
            "--exp-screen",
            "cmh",
            "--screened-features",
            "16000",
        ]))
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (exp_screen, exp_floor, screened_features),
            (Some(ScreenArmArg::Cmh), None, 16000)
        );
        let Command::Learn { exp_floor, .. } = parse(&with(&["--exp-floor", "3"])).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_floor, Some(3));
        let kind = |args: &[&str]| parse(args).err().map(|e| e.kind());
        for arm in [&["--exp-screen", "cmh"][..], &["--exp-floor", "3"][..]] {
            let mut no_force: Vec<&str> =
                base.iter().copied().filter(|a| *a != "--force").collect();
            no_force.extend_from_slice(arm);
            assert_eq!(
                kind(&no_force),
                Some(MissingRequiredArgument),
                "{arm:?} without --force"
            );
            let mut no_pick = vec!["grm", "learn", "--species", "s", "--force"];
            no_pick.extend_from_slice(arm);
            assert_eq!(
                kind(&no_pick),
                Some(MissingRequiredArgument),
                "{arm:?} without --exp-pick"
            );
            for other in [
                &["--learner-seed", "7"][..],
                &["--exp-tie-rule", "exact"][..],
                &["--exp-null-refit", "n"][..],
                &["--exp-mic", "released"][..],
                &["--exp-inputs", "program", "--exp-program-tables", "t"][..],
            ] {
                let mut args = with(arm);
                args.extend_from_slice(other);
                assert_eq!(
                    kind(&args),
                    Some(ArgumentConflict),
                    "{arm:?} beside {other:?}"
                );
            }
        }
        assert_eq!(
            kind(&with(&["--exp-screen", "cmh", "--exp-floor", "3"])),
            Some(ArgumentConflict)
        );
        assert_eq!(kind(&with(&["--exp-floor", "0"])), Some(ValueValidation));
        // No arm asked for: nothing is turned on.
        let p = std::path::Path::new("p");
        enable_screen_arm(None, None, 16000, None, 3).unwrap();
        assert_eq!(grm::learn::screen_arm::active(), None);
        // Inner fits, and the floor arm beside a budget other than 4000.
        let inner = enable_screen_arm(Some(ScreenArmArg::Cmh), None, 4000, Some(p), 3).unwrap_err();
        assert!(
            format!("{inner:#}").contains("--exp-pick-inner 0"),
            "{inner:#}"
        );
        let budget = enable_screen_arm(None, Some(3), 16000, Some(p), 0).unwrap_err();
        assert!(
            format!("{budget:#}").contains("--screened-features at 4000"),
            "{budget:#}"
        );
        assert_eq!(grm::learn::screen_arm::active(), None);
    }

    /// refuses `--column-blocks` and `--drop-ksets`.
    #[test]
    fn matrix_and_pipeline_keep_the_stock_path_unless_disk_sparse_is_given() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument};
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let Command::Matrix {
            column_blocks,
            disk_sparse,
            block_width,
            allow_missing_catalog,
            ..
        } = parse(&["grm", "matrix", "--species", "s"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (
                column_blocks,
                disk_sparse,
                block_width,
                allow_missing_catalog
            ),
            (None, false, None, false)
        );
        let Command::Pipeline {
            drop_ksets,
            disk_sparse,
            block_width,
            ..
        } = parse(&["grm", "pipeline"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!((drop_ksets, disk_sparse, block_width), (false, false, None));
        let kind = |args: &[&str]| parse(args).err().map(|e| e.kind());
        for args in [
            &["grm", "matrix", "--species", "s", "--block-width", "128"][..],
            &["grm", "matrix", "--species", "s", "--allow-missing-catalog"][..],
            &["grm", "pipeline", "--block-width", "128"][..],
        ] {
            assert_eq!(kind(args), Some(MissingRequiredArgument), "{args:?}");
        }
        for args in [
            &[
                "grm",
                "matrix",
                "--species",
                "s",
                "--disk-sparse",
                "--column-blocks",
                "64",
            ][..],
            &[
                "grm",
                "matrix",
                "--species",
                "s",
                "--disk-sparse",
                "--input-format",
                "grk",
            ][..],
            &[
                "grm",
                "matrix",
                "--species",
                "s",
                "--disk-sparse",
                "--input-format",
                "spss",
            ][..],
            &["grm", "pipeline", "--disk-sparse", "--drop-ksets"][..],
        ] {
            assert_eq!(kind(args), Some(ArgumentConflict), "{args:?}");
        }
        // `--disk-sparse` alone keeps working alongside `--input-format`'s default.
        let sparse = parse(&["grm", "matrix", "--species", "s", "--disk-sparse"]).unwrap();
        let Command::Matrix {
            disk_sparse,
            input_format,
            ..
        } = sparse.command
        else {
            panic!("parsed another command");
        };
        assert!(disk_sparse);
        assert_eq!(input_format, MatrixInputFormatArg::Auto);
        for (flag, expect) in [
            ("auto", MatrixInputFormatArg::Auto),
            ("kset", MatrixInputFormatArg::Kset),
            ("grk", MatrixInputFormatArg::Grk),
            ("spss", MatrixInputFormatArg::Spss),
        ] {
            let Command::Matrix { input_format, .. } =
                parse(&["grm", "matrix", "--species", "s", "--input-format", flag])
                    .unwrap()
                    .command
            else {
                panic!("parsed another command");
            };
            assert_eq!(input_format, expect, "matrix {flag}");
            let Command::Structure { input_format, .. } =
                parse(&["grm", "structure", "--species", "s", "--input-format", flag])
                    .unwrap()
                    .command
            else {
                panic!("parsed another command");
            };
            assert_eq!(input_format, expect, "structure {flag}");
        }
    }

    /// `grm matrix` from its parsed arguments through `run`: the switch and
    /// `--min-support` reach the block merge. Only `main`'s `Cli::parse` of
    /// the process arguments and the printing of an error are left out.
    #[test]
    fn matrix_column_blocks_reach_the_block_merge_through_run() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let run_grm = |args: &[&str]| {
            let cli = Cli::try_parse_from(["grm", "--data", data].iter().chain(args)).unwrap();
            run(cli).map_err(|e| format!("{e:#}"))
        };
        run_grm(&["count", "--species", SLUG]).unwrap();
        let mx = layout.matrix_dir(SLUG);
        let files = || {
            [
                "matrix.json",
                "patterns.bin",
                "support.bin",
                "kmer_offsets.bin",
                "kmers.bin",
            ]
            .map(|f| std::fs::read(mx.join(f)).unwrap())
        };
        // The block merge removes a partials folder it finds; the default
        // merge leaves it alone. So the folder shows which merge ran.
        let partials = layout.partials_dir(SLUG);
        let mut written = Vec::new();
        for min_support in ["1", "2"] {
            std::fs::create_dir_all(&partials).unwrap();
            std::fs::write(partials.join("left.txt"), "a stopped run").unwrap();
            let plain = ["matrix", "--species", SLUG, "--min-support", min_support];
            run_grm(&plain).unwrap();
            assert!(partials.join("left.txt").exists(), "{min_support}");
            let want = files();
            run_grm(&[&plain[..], &["--column-blocks", "64"]].concat()).unwrap();
            assert!(
                !partials.exists(),
                "--min-support {min_support} --column-blocks 64 ran the default merge"
            );
            assert!(files() == want, "--min-support {min_support}");
            written.push(want);
        }
        assert!(written[0] != written[1]);
    }

    const SLUG: &str = "fixture";
    const GENE: &str = "ATGAAACGTTACGGCATTGCAGGCTTACCGATAGCTTGACCTAGGCATCGATCGGATCCATGCAAGCTTGG";

    /// Four genomes on a shared core: g0 and g1 also carry one block and the
    /// catalog's only gene, g2 and g3 another block. The catalog is v1, and no
    /// dataset is curated, which is enough for `grm::analysis::load_inputs`.
    fn fixture(root: &Path) -> Layout {
        let layout = Layout::new(root);
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        let mut random = |n: usize| -> String {
            (0..n)
                .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
                .collect()
        };
        let (core, a, b) = (random(3000), random(400), random(400));
        std::fs::create_dir_all(layout.fasta_dir()).unwrap();
        for (id, seq) in [
            ("g0", format!("{core}NN{a}NN{GENE}")),
            ("g1", format!("{core}NN{a}NN{GENE}")),
            ("g2", format!("{core}NN{b}")),
            ("g3", format!("{core}NN{b}")),
        ] {
            let path = bvbrc::fasta_path(&layout.fasta_dir(), id);
            std::fs::write(path, format!(">c\n{seq}\n")).unwrap();
        }
        write_genome_list(&layout, &["g0", "g1", "g2", "g3"]);
        let catalog = layout.catalog_dir();
        std::fs::create_dir_all(&catalog).unwrap();
        std::fs::write(
            catalog.join("AMR_CDS.fa"),
            format!(">WP_1.1|NG_1.1|1|1|blaX-1|blaX|beta-lactamase\n{GENE}\n"),
        )
        .unwrap();
        std::fs::write(
            catalog.join("ReferenceGeneCatalog.txt"),
            "allele\tgene_family\tproduct_name\ttype\tclass\tsubclass\trefseq_protein_accession\tgenbank_protein_accession\n\
             blaX-1\tblaX\tbeta-lactamase\tAMR\tBETA-LACTAM\tCARBAPENEM\tWP_1.1\t\n",
        )
        .unwrap();
        set_catalog_version(&layout, "v1");
        std::fs::create_dir_all(layout.curated()).unwrap();
        std::fs::write(layout.curated().join("datasets.json"), "[]").unwrap();
        std::fs::write(layout.curated().join("phenotypes.jsonl"), "").unwrap();
        ensure_parent(&layout.genomes()).unwrap();
        std::fs::write(layout.genomes(), "").unwrap();
        layout
    }

    fn write_genome_list(layout: &Layout, ids: &[&str]) {
        let path = layout.species_dir(SLUG).join("genomes.txt");
        ensure_parent(&path).unwrap();
        std::fs::write(path, ids.join("\n") + "\n").unwrap();
    }

    /// A FASTA file for `id`, as `grm fetch fasta` saves it, with g3's
    /// sequence.
    fn download(layout: &Layout, id: &str) {
        let fasta = |id| bvbrc::fasta_path(&layout.fasta_dir(), id);
        std::fs::copy(fasta("g3"), fasta(id)).unwrap();
    }

    fn set_catalog_version(layout: &Layout, version: &str) {
        std::fs::write(layout.catalog_dir().join("version.txt"), version).unwrap();
    }

    /// Zeroes a field of structure.json and of matrix.json that no staleness
    /// check reads, so a rebuild shows as the real value coming back.
    fn mark_stages(layout: &Layout) {
        for (path, field) in stage_fields(layout) {
            let mut v: serde_json::Value =
                serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
            v[field] = 0.into();
            std::fs::write(&path, serde_json::to_vec(&v).unwrap()).unwrap();
        }
    }

    /// Whether structure.json and matrix.json still carry `mark_stages`' zero.
    fn still_marked(layout: &Layout) -> (bool, bool) {
        let [structure, matrix] = stage_fields(layout).map(|(path, field)| {
            let v: serde_json::Value =
                serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
            v[field] == 0
        });
        (structure, matrix)
    }

    fn stage_fields(layout: &Layout) -> [(PathBuf, &'static str); 2] {
        [
            (
                layout.species_dir(SLUG).join("structure.json"),
                "sketch_size",
            ),
            (
                layout.matrix_dir(SLUG).join("matrix.json"),
                "kmers_distinct",
            ),
        ]
    }

    /// counted.json as `grm count` wrote it before kset digests, with the
    /// ksets and their sidecars deleted as `--drop-ksets` does.
    fn drop_ksets_and_digests(layout: &Layout) {
        std::fs::remove_dir_all(layout.kset_dir(SLUG)).unwrap();
        counts_without_digests(layout);
    }

    fn counts_without_digests(layout: &Layout) {
        let path = layout.species_dir(SLUG).join("counted.json");
        let mut counted: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        for g in counted["genomes"].as_array_mut().unwrap() {
            g.as_object_mut().unwrap().remove("kset_digest");
        }
        std::fs::write(&path, serde_json::to_vec(&counted).unwrap()).unwrap();
    }

    fn remove_fields(path: &Path, fields: &[&str]) {
        let mut v: serde_json::Value =
            serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
        for field in fields {
            v.as_object_mut().unwrap().remove(*field);
        }
        std::fs::write(path, serde_json::to_vec(&v).unwrap()).unwrap();
    }

    /// counted.json, each kset's sidecar, structure.json, and matrix.json as
    /// GRM revision 6 wrote them, before kset digests and the structure's k.
    fn written_before_kset_digests(layout: &Layout) {
        counts_without_digests(layout);
        for id in ["g0", "g1", "g2", "g3"] {
            let sidecar = layout.kset_dir(SLUG).join(format!("{id}.json"));
            remove_fields(&sidecar, &["kset_digest"]);
        }
        let structure = layout.species_dir(SLUG).join("structure.json");
        remove_fields(&structure, &["k", "kset_digests"]);
        remove_fields(
            &layout.matrix_dir(SLUG).join("matrix.json"),
            &["kset_digests"],
        );
    }

    fn counted_digests(layout: &Layout) -> Vec<Option<String>> {
        let counted = grm::species::load_counted(layout, SLUG).unwrap();
        counted.genomes.into_iter().map(|g| g.kset_digest).collect()
    }

    /// Why `grm learn` refuses the species as it is on disk, if it does.
    fn learn_refusal(layout: &Layout) -> Option<String> {
        grm::analysis::load_inputs(layout, SLUG)
            .err()
            .map(|e| format!("{e:#}"))
    }

    #[test]
    fn a_new_catalog_redoes_gene_calls_and_keeps_structure_and_matrix() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        mark_stages(&layout);
        set_catalog_version(&layout, "v2");
        // `grm learn` alone refuses the old calls; the pipeline recounts first.
        let refusal = learn_refusal(&layout).unwrap();
        assert!(
            refusal.contains("has gene calls from catalog v1|group-calls-v2"),
            "{refusal}"
        );
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(learn_refusal(&layout), None);
        let counted = grm::species::load_counted(&layout, SLUG).unwrap();
        for g in &counted.genomes {
            assert_eq!(g.catalog_version, "v2|group-calls-v2", "{}", g.genome_id);
        }
        let genes: Vec<usize> = counted.genomes.iter().map(|g| g.genes.len()).collect();
        assert_eq!(genes, [1, 1, 0, 0]);
        assert_eq!(still_marked(&layout), (true, true));
    }

    #[test]
    fn direct_learn_refuses_added_removed_and_reordered_genome_selections() {
        for selection in [
            &["g0", "g1", "g2", "g3", "g4"][..],
            &["g0", "g1", "g2"][..],
            &["g3", "g2", "g1", "g0"][..],
        ] {
            let dir = tempfile::tempdir().unwrap();
            let layout = fixture(dir.path());
            count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
            download(&layout, "g4");
            write_genome_list(&layout, selection);
            let err = format!(
                "{:#}",
                learn(&layout, SLUG, &[], false, &Default::default()).unwrap_err()
            );
            assert!(
                err.contains("genomes.txt adds, removes, or reorders"),
                "{err}"
            );
            assert!(err.contains("rerun `grm count --species fixture`"), "{err}");
        }
    }

    #[test]
    fn another_genome_selection_recounts_and_rebuilds_structure_and_matrix() {
        for selection in [
            // g3 replaced by g4, downloaded after the last count.
            &["g0", "g1", "g2", "g4"][..],
            &["g0", "g1", "g2", "g3", "g4"],
            &["g0", "g1", "g2"],
            &["g3", "g2", "g1", "g0"],
        ] {
            let dir = tempfile::tempdir().unwrap();
            let layout = fixture(dir.path());
            count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
            mark_stages(&layout);
            download(&layout, "g4");
            write_genome_list(&layout, selection);
            count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
            assert_eq!(still_marked(&layout), (false, false), "{selection:?}");
            let m = FeatureMatrix::load(&layout.matrix_dir(SLUG)).unwrap();
            assert_eq!(m.summary.genomes, selection);
            assert_eq!(learn_refusal(&layout), None, "{selection:?}");
        }
    }

    #[test]
    fn a_selected_genome_is_counted_once_its_fasta_is_downloaded() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        mark_stages(&layout);
        // `grm count` leaves out a genome without a FASTA file, so selecting
        // g4 before its download changes nothing, the counts included.
        let counted_json = layout.species_dir(SLUG).join("counted.json");
        let counts = std::fs::read(&counted_json).unwrap();
        write_genome_list(&layout, &["g0", "g1", "g2", "g3", "g4"]);
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(std::fs::read(&counted_json).unwrap(), counts);
        assert_eq!(still_marked(&layout), (true, true));
        download(&layout, "g4");
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(still_marked(&layout), (false, false));
        let m = FeatureMatrix::load(&layout.matrix_dir(SLUG)).unwrap();
        assert_eq!(m.summary.genomes, ["g0", "g1", "g2", "g3", "g4"]);
    }

    #[test]
    fn count_to_matrix_reads_kset_explicitly_past_leftover_grk() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        // Seed a leftover .grk beside where `count_with` will write g0.kset;
        // `grm pipeline` (`count_to_matrix`) must read its freshly written
        // `.kset` files rather than tripping on auto-mode ambiguity.
        std::fs::create_dir_all(layout.kset_dir(SLUG)).unwrap();
        std::fs::write(layout.kset_dir(SLUG).join("g0.grk"), b"GRMKGR1\0leftover").unwrap();
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert!(layout.species_dir(SLUG).join("structure.json").exists());
        assert!(layout.matrix_dir(SLUG).join("matrix.json").exists());
    }

    #[test]
    fn a_genome_that_fails_to_count_stops_the_pipeline_until_a_full_count() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        // A directory where `kset::write` creates g1's temporary file fails
        // that write, as a full disk would.
        let part = layout.kset_dir(SLUG).join("g1.kset.part");
        std::fs::create_dir_all(&part).unwrap();
        let err = format!(
            "{:#}",
            count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap_err()
        );
        assert!(
            err.contains("fixture: 1 of 4 selected genomes failed to count, first g1:"),
            "{err}"
        );
        assert!(!layout.species_dir(SLUG).join("structure.json").exists());
        assert!(!layout.matrix_dir(SLUG).join("matrix.json").exists());
        std::fs::remove_dir(&part).unwrap();
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        let m = FeatureMatrix::load(&layout.matrix_dir(SLUG)).unwrap();
        assert_eq!(m.summary.genomes, ["g0", "g1", "g2", "g3"]);
        assert_eq!(learn_refusal(&layout), None);
    }

    #[test]
    fn a_count_at_another_k_is_redone_and_rebuilds_only_stages_built_at_that_k() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        mark_stages(&layout);
        // `grm count --k 21` alone: the recount at k = 31 writes again the
        // ksets that structure and matrix were built from.
        count(&layout, SLUG, 21).unwrap();
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(
            grm::species::load_counted(&layout, SLUG).unwrap().k,
            PIPELINE_K
        );
        assert_eq!(still_marked(&layout), (true, true));
        // Structure and matrix built from counts at k = 21, then `grm count`.
        count(&layout, SLUG, 21).unwrap();
        structure(&layout, SLUG).unwrap();
        matrix(&layout, SLUG, 2).unwrap();
        count(&layout, SLUG, PIPELINE_K).unwrap();
        mark_stages(&layout);
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(still_marked(&layout), (false, false));
        let m = FeatureMatrix::load(&layout.matrix_dir(SLUG)).unwrap();
        assert_eq!(m.summary.k, PIPELINE_K);
        assert_eq!(learn_refusal(&layout), None);
    }

    #[test]
    fn stages_built_by_hand_at_another_k_or_min_support_are_rebuilt() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        // `grm count --k 21`, `grm structure`, and `grm matrix`: stages that
        // agree with each other, at another k than the pipeline's.
        count(&layout, SLUG, 21).unwrap();
        structure(&layout, SLUG).unwrap();
        matrix(&layout, SLUG, 2).unwrap();
        mark_stages(&layout);
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        let counted = grm::species::load_counted(&layout, SLUG).unwrap();
        assert_eq!(counted.k, PIPELINE_K);
        assert_eq!(still_marked(&layout), (false, false));
        // `grm matrix --min-support 1` keeps k-mers the pipeline's matrix drops.
        matrix(&layout, SLUG, 1).unwrap();
        mark_stages(&layout);
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(still_marked(&layout), (true, false));
        let m = FeatureMatrix::load(&layout.matrix_dir(SLUG)).unwrap();
        assert_eq!((m.summary.k, m.summary.min_support), (PIPELINE_K, 2));
        assert_eq!(learn_refusal(&layout), None);
    }

    #[test]
    fn a_failed_matrix_resave_is_rebuilt_on_the_next_run() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        let mx = layout.matrix_dir(SLUG);
        let built = FeatureMatrix::load(&mx).unwrap();
        // The re-save rewrites three binaries, then cannot create kmers.bin.
        std::fs::remove_file(mx.join("kmers.bin")).unwrap();
        std::fs::create_dir(mx.join("kmers.bin")).unwrap();
        assert!(grm::species::build_matrix(&layout, SLUG, 2, None).is_err());
        std::fs::remove_dir(mx.join("kmers.bin")).unwrap();
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        let rebuilt = FeatureMatrix::load(&mx).unwrap();
        assert_eq!(rebuilt.kmers, built.kmers);
        assert_eq!(rebuilt.summary.genomes, built.summary.genomes);
    }

    #[test]
    fn counts_from_before_kset_digests_are_redone_and_keep_structure_and_matrix() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        let counted_with_digests = counted_digests(&layout);
        assert!(counted_with_digests.iter().all(Option::is_some));
        mark_stages(&layout);
        drop_ksets_and_digests(&layout);
        let refusal = learn_refusal(&layout).unwrap();
        assert!(refusal.contains("no kset digest for g0"), "{refusal}");
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(counted_digests(&layout), counted_with_digests);
        assert_eq!(still_marked(&layout), (true, true));
        assert_eq!(learn_refusal(&layout), None);
    }

    #[test]
    fn data_written_before_kset_digests_is_recounted_and_rebuilt() {
        // The ksets are still on disk for a species that had not finished
        // learning, and `--drop-ksets` deleted them for the others.
        for drop_ksets in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let layout = fixture(dir.path());
            count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
            let counted_with_digests = counted_digests(&layout);
            mark_stages(&layout);
            written_before_kset_digests(&layout);
            if drop_ksets {
                std::fs::remove_dir_all(layout.kset_dir(SLUG)).unwrap();
            }
            assert_eq!(
                learn_refusal(&layout).unwrap(),
                "counted.json records no kset digest for g0 (it predates them); rerun `grm count --species fixture`"
            );
            count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
            let state = format!("drop_ksets = {drop_ksets}");
            assert_eq!(counted_digests(&layout), counted_with_digests, "{state}");
            assert_eq!(still_marked(&layout), (false, false), "{state}");
            assert_eq!(learn_refusal(&layout), None, "{state}");
        }
    }

    #[test]
    fn a_structure_from_before_kset_digests_is_rebuilt_beside_a_current_matrix() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        mark_stages(&layout);
        let structure_json = layout.species_dir(SLUG).join("structure.json");
        remove_fields(&structure_json, &["k", "kset_digests"]);
        assert_eq!(
            learn_refusal(&layout).unwrap(),
            "structure.json records no kset digests (it predates them); rerun `grm structure`"
        );
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(still_marked(&layout), (false, true));
        assert_eq!(learn_refusal(&layout), None);
    }

    #[test]
    fn counting_and_building_the_matrix_by_hand_leave_an_old_structure_refused() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        written_before_kset_digests(&layout);
        // `grm count` and `grm matrix`, without `grm structure`.
        count(&layout, SLUG, PIPELINE_K).unwrap();
        matrix(&layout, SLUG, 2).unwrap();
        assert_eq!(
            learn_refusal(&layout).unwrap(),
            "structure.json records no kset digests (it predates them); rerun `grm structure`"
        );
        structure(&layout, SLUG).unwrap();
        assert_eq!(learn_refusal(&layout), None);
    }

    #[test]
    fn learn_refuses_a_structure_and_matrix_built_from_other_ksets() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        let mut counted = grm::species::load_counted(&layout, SLUG).unwrap();
        counted.genomes[0].kset_digest = Some("changed kset".into());
        std::fs::write(
            layout.species_dir(SLUG).join("counted.json"),
            serde_json::to_vec(&counted).unwrap(),
        )
        .unwrap();
        let other_ksets = "was built from other ksets than counted.json records";
        assert_eq!(
            learn_refusal(&layout).unwrap(),
            format!(
                "structure.json {other_ksets}; matrix.json {other_ksets}; rerun `grm structure` and `grm matrix`"
            )
        );
    }

    #[test]
    fn changed_ksets_rebuild_structure_and_matrix() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        mark_stages(&layout);
        let fasta = bvbrc::fasta_path(&layout.fasta_dir(), "g0");
        let mut sequence = std::fs::read_to_string(&fasta).unwrap();
        sequence.push('A');
        std::fs::write(fasta, sequence).unwrap();
        drop_ksets_and_digests(&layout);
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        assert_eq!(still_marked(&layout), (false, false));
        let counted = grm::species::load_counted(&layout, SLUG).unwrap();
        let matrix = FeatureMatrix::load(&layout.matrix_dir(SLUG)).unwrap();
        let expected: Vec<String> = counted
            .genomes
            .iter()
            .map(|g| g.kset_digest.clone().unwrap())
            .collect();
        assert_eq!(matrix.summary.kset_digests, expected);
        assert_eq!(learn_refusal(&layout), None);
    }

    #[test]
    fn a_catalog_that_no_longer_loads_stops_learning_and_recounting() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        std::fs::remove_dir_all(layout.catalog_dir()).unwrap();
        let refusal = learn_refusal(&layout).unwrap();
        assert!(refusal.contains("which no longer loads"), "{refusal}");
        // A recount, due here for counts from before kset digests, would
        // record no gene calls in place of the ones counted.json holds.
        drop_ksets_and_digests(&layout);
        let err = format!(
            "{:#}",
            count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap_err()
        );
        assert!(err.contains("would drop the gene calls"), "{err}");
        let counted = grm::species::load_counted(&layout, SLUG).unwrap();
        let genes: Vec<usize> = counted.genomes.iter().map(|g| g.genes.len()).collect();
        assert_eq!(genes, [1, 1, 0, 0]);
    }

    #[test]
    fn required_catalog_rejects_incomplete_inputs_unless_allowed() {
        for (file, contents) in [
            ("ReferenceGeneCatalog.txt", Some("type\n")),
            ("version.txt", None),
            ("version.txt", Some(" \t\n")),
            ("AMR_CDS.fa", Some("")),
        ] {
            let dir = tempfile::tempdir().unwrap();
            let layout = fixture(dir.path());
            require_catalog(&layout, PIPELINE_K, false).unwrap();
            let path = layout.catalog_dir().join(file);
            if let Some(contents) = contents {
                std::fs::write(&path, contents).unwrap();
            } else {
                std::fs::remove_file(&path).unwrap();
            }
            let err = require_catalog(&layout, PIPELINE_K, false).unwrap_err();
            assert!(
                err.to_string().contains("pass --allow-missing-catalog"),
                "{err:#}"
            );
            require_catalog(&layout, PIPELINE_K, true).unwrap();
        }
    }

    #[test]
    fn pipeline_refuses_a_missing_kover_file_with_its_own_remedy() {
        let dir = tempfile::tempdir().unwrap();
        let missing = dir.path().join("reference/kover-summary.json");
        let err = format!("{:#}", require_kover(&missing).unwrap_err());
        assert!(err.contains(missing.to_str().unwrap()), "{err}");
        assert!(
            err.contains("run `grm pipeline` from the source folder"),
            "{err}"
        );
        // pipeline has no --kover, so its message must not offer one.
        assert!(!err.contains("--kover"), "{err}");
        std::fs::create_dir_all(missing.parent().unwrap()).unwrap();
        std::fs::write(&missing, b"[]").unwrap();
        require_kover(&missing).unwrap();
        // The source folder's file loads, as `cargo test` runs from there.
        require_kover(std::path::Path::new(KOVER_RESULTS)).unwrap();
    }

    #[test]
    fn counting_stops_when_the_catalog_does_not_load_unless_allowed() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        std::fs::remove_dir_all(layout.catalog_dir()).unwrap();
        let data = dir.path().to_str().unwrap();
        let run_grm = |args: &[&str]| {
            let cli = Cli::try_parse_from(["grm", "--data", data].iter().chain(args)).unwrap();
            run(cli).map_err(|e| format!("{e:#}"))
        };
        for args in [
            &["count", "--species", SLUG][..],
            &["pipeline", "--species", SLUG],
        ] {
            let err = run_grm(args).unwrap_err();
            assert!(err.contains("pass --allow-missing-catalog"), "{err}");
            assert!(err.contains("run `grm fetch catalog` first"), "{err}");
        }
        assert!(!layout.species_dir(SLUG).join("counted.json").exists());
        run_grm(&["count", "--species", SLUG, "--allow-missing-catalog"]).unwrap();
        let counted = grm::species::load_counted(&layout, SLUG).unwrap();
        assert_eq!(counted.genomes.len(), 4);
        assert!(
            counted
                .genomes
                .iter()
                .all(|g| g.genes.is_empty() && g.catalog_version.is_empty())
        );
    }

    const FOREIGN: [&str; 3] = ["562.103", "562.108", "562.115"];

    /// One species of 60 labelled genomes with FASTA files, three of them
    /// unrelated sequence filed under it. Resistant calls are the rarer
    /// class, so a cap of 50 selects all 20 resistant genomes, the foreign
    /// three among them, and 30 of the 40 susceptible ones.
    fn species_check_fixture(root: &Path) {
        let mut rng = ChaCha8Rng::seed_from_u64(9);
        let random = |rng: &mut ChaCha8Rng| -> Vec<u8> {
            (0..100_000)
                .map(|_| b"ACGT"[rng.random_range(0..4)])
                .collect()
        };
        let species_root = random(&mut rng);
        let (mut amr, mut meta) = (String::new(), String::new());
        std::fs::create_dir_all(root.join("fasta")).unwrap();
        std::fs::create_dir_all(root.join("bvbrc")).unwrap();
        for i in 0..60 {
            let (id, call) = if i < 20 {
                (format!("562.{}", 100 + i), "Resistant")
            } else {
                (format!("562.{}", 180 + i), "Susceptible")
            };
            let seq: Vec<u8> = if FOREIGN.contains(&id.as_str()) {
                random(&mut rng)
            } else {
                species_root
                    .iter()
                    .map(|&b| {
                        if rng.random_bool(0.005) {
                            b"ACGT"[rng.random_range(0..4)]
                        } else {
                            b
                        }
                    })
                    .collect()
            };
            let mut fasta = format!(">{id}\n").into_bytes();
            fasta.extend(&seq);
            fasta.push(b'\n');
            std::fs::write(grm::bvbrc::fasta_path(&root.join("fasta"), &id), fasta).unwrap();
            let record = serde_json::json!({
                "genome_id": id, "antibiotic": "meropenem", "resistant_phenotype": call,
                "laboratory_typing_method": "Broth dilution",
            });
            amr += &format!("{record}\n");
            let genome = serde_json::json!({
                "genome_id": id, "species": "Escherichia coli", "genome_length": "100000",
            });
            meta += &format!("{genome}\n");
        }
        std::fs::write(root.join("bvbrc/genome_amr.jsonl"), amr).unwrap();
        std::fs::write(root.join("bvbrc/genomes.jsonl"), meta).unwrap();
    }

    /// `curate` drops the failed genomes from genomes.txt and selects
    /// replacements. The check that follows must still judge the dropped
    /// genomes against the same reference, or the next `curate` lets them
    /// back in.
    #[test]
    fn species_check_and_curate_reach_a_fixed_point() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        species_check_fixture(dir.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        let selection =
            || read_lines(&layout.species_dir("escherichia_coli").join("genomes.txt")).unwrap();
        let foreign: Vec<String> = FOREIGN.map(String::from).to_vec();
        let state = || {
            let check: serde_json::Value =
                serde_json::from_slice(&std::fs::read(layout.species_check()).unwrap()).unwrap();
            let failed: Vec<String> = check["genomes"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|g| g["verdict"] == "fail")
                .map(|g| g["genome_id"].as_str().unwrap().to_string())
                .collect();
            let references: Vec<String> = check["species"]
                .as_array()
                .unwrap()
                .iter()
                .map(|s| s["reference"].as_str().unwrap().to_string())
                .collect();
            let (_, qc): (serde_json::Value, BTreeMap<String, String>) =
                serde_json::from_slice(&std::fs::read(layout.curated().join("qc.json")).unwrap())
                    .unwrap();
            let dropped: BTreeMap<String, String> = qc
                .into_iter()
                .filter(|(_, why)| why.starts_with(curate::SPECIES_CHECK_FAILED))
                .collect();
            (failed, references, dropped, selection())
        };

        run_curate(&layout, 50, folds, None).unwrap();
        let first = selection();
        assert!(foreign.iter().all(|id| first.contains(id)), "{first:?}");
        let mut passes = Vec::new();
        for _ in 0..3 {
            species_check(&layout, false, false).unwrap();
            run_curate(&layout, 50, folds, None).unwrap();
            passes.push(state());
        }
        for (failed, _, dropped, selected) in &passes {
            assert_eq!(failed, &foreign);
            assert_eq!(dropped.keys().cloned().collect::<Vec<_>>(), foreign);
            assert_eq!(selected.len(), 50);
            assert!(
                selected.iter().all(|id| !foreign.contains(id)),
                "{selected:?}"
            );
        }
        // The first pass judged the 50 first selected; later passes also
        // judge the three replacements, so the evidence text may move once.
        assert_eq!(passes[1].1, passes[0].1, "references moved");
        assert_eq!(passes[1].3, passes[0].3, "selection moved");
        assert_eq!(passes[2], passes[1]);
        let check = grm::species_check::read(&layout.species_check()).unwrap();
        assert_eq!(check.species[0].checked, 53);
    }

    #[test]
    fn pipeline_and_learn_take_a_k_and_a_retained_feature_budget() {
        assert_eq!(
            DEFAULT_SCREENED_FEATURES,
            grm::learn::eval::EvalConfig::default().screened_features
        );
        let parse = |args: &[&str]| Cli::try_parse_from([&["grm", "pipeline"][..], args].concat());
        let Command::Pipeline {
            k,
            screened_features,
            ..
        } = parse(&[]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (k, screened_features),
            (PIPELINE_K, DEFAULT_SCREENED_FEATURES)
        );
        let Command::Pipeline {
            k,
            screened_features,
            ..
        } = parse(&["--k", "21", "--screened-features", "16000"])
            .unwrap()
            .command
        else {
            panic!("parsed another command");
        };
        assert_eq!((k, screened_features), (21, 16000));
        for bad in [&["--k", "33"][..], &["--screened-features", "0"][..]] {
            assert!(parse(bad).is_err(), "{bad:?}");
        }
        let learn = Cli::try_parse_from([
            "grm",
            "learn",
            "--species",
            "s",
            "--screened-features",
            "1000",
        ]);
        let Command::Learn {
            screened_features,
            exp_tie_rule,
            exp_tie_trace,
            fold_file,
            fold_out,
            ..
        } = learn.unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(screened_features, 1000);
        // The tie-rule experiment is off unless asked for.
        assert_eq!((exp_tie_rule, exp_tie_trace), (TieRuleArg::Float, None));
        let learn =
            Cli::try_parse_from(["grm", "learn", "--species", "s", "--exp-tie-rule", "exact"]);
        let Command::Learn { exp_tie_rule, .. } = learn.unwrap().command else {
            panic!("parsed another command");
        };
        assert_eq!(exp_tie_rule, TieRuleArg::Exact);
        // Without --fold-file the command is the one it was.
        assert_eq!((fold_file, fold_out), (None, None));
    }

    #[test]
    fn learn_takes_the_mic_experiment_only_with_an_output_and_no_other_experiment() {
        let parse = |rest: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(rest))
        };
        // Off unless asked for.
        let Command::Learn {
            exp_mic,
            exp_mic_out,
            ..
        } = parse(&[]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!((exp_mic, exp_mic_out), (vec![], None));
        let Command::Learn {
            exp_mic,
            exp_mic_out,
            seed,
            ..
        } = parse(&[
            "--exp-mic",
            "released,ordered",
            "--exp-mic-out",
            "o",
            "--seed",
            "43",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_mic, vec![MicArmArg::Released, MicArmArg::Ordered]);
        assert_eq!((exp_mic_out, seed), (Some("o".into()), 43));
        assert!(
            parse(&[
                "--exp-mic",
                "ordered",
                "--fold-file",
                "f.json",
                "--fold-out",
                "o"
            ])
            .is_ok()
        );
        for bad in [
            &["--exp-mic", "median", "--exp-mic-out", "o"][..],
            &["--exp-mic-out", "o"],
            &[
                "--exp-mic",
                "released",
                "--exp-mic-out",
                "o",
                "--learner-seed",
                "1",
            ],
            &[
                "--exp-mic",
                "released",
                "--exp-mic-out",
                "o",
                "--exp-tie-rule",
                "exact",
            ],
            &[
                "--exp-mic",
                "released",
                "--exp-mic-out",
                "o",
                "--exp-tie-trace",
                "t",
            ],
            &[
                "--exp-mic",
                "released",
                "--exp-mic-out",
                "o",
                "--exp-tie-out",
                "t",
            ],
            &[
                "--exp-mic",
                "released",
                "--exp-mic-out",
                "o",
                "--exp-null-refit",
                "t",
            ],
            &[
                "--exp-mic",
                "released",
                "--fold-file",
                "f",
                "--fold-out",
                "o",
                "--exp-mic-out",
                "p",
            ],
            &[
                "--exp-mic",
                "released",
                "--fold-file",
                "f",
                "--fold-out",
                "o",
                "--seed",
                "43",
            ],
        ] {
            assert!(parse(bad).is_err(), "{bad:?}");
        }
        // Without an output it stops before reading the data root.
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        let species = ["s".to_string()];
        let error = learn_mic(
            &layout,
            &species,
            &[],
            false,
            10,
            42,
            None,
            None,
            None,
            None,
            &[MicArmArg::Released],
        )
        .unwrap_err();
        assert!(format!("{error:#}").contains("--exp-mic-out"));
        assert!(!dir.path().join("data").exists());
    }

    #[test]
    fn learn_parses_grouped_censored_and_aft_mic_arms_and_study_groups() {
        let parse = |rest: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(rest))
        };
        let Command::Learn {
            exp_mic,
            exp_mic_out,
            exp_mic_groups,
            ..
        } = parse(&[
            "--exp-mic",
            "grouped-holdout,censored-screen,aft",
            "--exp-mic-out",
            "o",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            exp_mic,
            vec![
                MicArmArg::GroupedHoldout,
                MicArmArg::CensoredScreen,
                MicArmArg::Aft,
            ]
        );
        assert_eq!((exp_mic_out, exp_mic_groups), (Some("o".into()), None));

        let Command::Learn {
            exp_mic,
            exp_mic_groups,
            ..
        } = parse(&[
            "--exp-mic",
            "aft",
            "--fold-file",
            "f.json",
            "--fold-out",
            "o",
            "--exp-mic-groups",
            "studies.jsonl",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_mic, vec![MicArmArg::Aft]);
        assert_eq!(exp_mic_groups, Some("studies.jsonl".into()));

        // --exp-mic-groups requires both --exp-mic and --fold-file.
        assert!(
            parse(&[
                "--exp-mic",
                "aft",
                "--exp-mic-out",
                "o",
                "--exp-mic-groups",
                "studies.jsonl",
            ])
            .is_err()
        );
        assert!(
            parse(&[
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--exp-mic-groups",
                "studies.jsonl",
            ])
            .is_err()
        );
    }

    #[test]
    fn learn_parses_amr_mic_arms_and_program_flags_and_rejects_missing_tables() {
        let parse = |rest: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(rest))
        };
        let Command::Learn {
            exp_mic,
            exp_mic_out,
            exp_mic_program_tables,
            exp_mic_program_column,
            exp_mic_program_rows,
            exp_mic_program_version,
            ..
        } = parse(&[
            "--exp-mic",
            "aft-amr,linear-aft-amr,amr-plus-k31-resid",
            "--exp-mic-out",
            "o",
            "--exp-mic-program-tables",
            "tables",
            "--exp-mic-program-column",
            "subclass",
            "--exp-mic-program-rows",
            "all",
            "--exp-mic-program-version",
            "4.2.7/2026-08-07.1",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            exp_mic,
            vec![
                MicArmArg::AftAmr,
                MicArmArg::LinearAftAmr,
                MicArmArg::AmrPlusK31Resid,
            ]
        );
        assert_eq!(exp_mic_out, Some("o".into()));
        assert_eq!(exp_mic_program_tables, Some("tables".into()));
        assert_eq!(exp_mic_program_column, ProgramColumnArg::Subclass);
        assert_eq!(exp_mic_program_rows, ProgramRowsArg::All);
        assert_eq!(
            exp_mic_program_version,
            Some("4.2.7/2026-08-07.1".to_string())
        );

        // Defaults for column/rows/version when only --exp-mic-program-tables is passed.
        let Command::Learn {
            exp_mic_program_column,
            exp_mic_program_rows,
            exp_mic_program_version,
            ..
        } = parse(&[
            "--exp-mic",
            "aft-amr",
            "--exp-mic-out",
            "o",
            "--exp-mic-program-tables",
            "tables",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_mic_program_column, ProgramColumnArg::Symbol);
        assert_eq!(exp_mic_program_rows, ProgramRowsArg::Amr);
        assert_eq!(exp_mic_program_version, None);

        // Program sub-flags require --exp-mic-program-tables, which requires --exp-mic;
        // empty/whitespace version is rejected.
        for bad in [
            &["--exp-mic-program-tables", "tables"][..],
            &[
                "--exp-mic",
                "aft-amr",
                "--exp-mic-out",
                "o",
                "--exp-mic-program-column",
                "class",
            ],
            &[
                "--exp-mic",
                "aft-amr",
                "--exp-mic-out",
                "o",
                "--exp-mic-program-rows",
                "all",
            ],
            &[
                "--exp-mic",
                "aft-amr",
                "--exp-mic-out",
                "o",
                "--exp-mic-program-version",
                "4.2.7",
            ],
            &[
                "--exp-mic",
                "aft-amr",
                "--exp-mic-out",
                "o",
                "--exp-mic-program-tables",
                "tables",
                "--exp-mic-program-version",
                "",
            ],
            &[
                "--exp-mic",
                "aft-amr",
                "--exp-mic-out",
                "o",
                "--exp-mic-program-tables",
                "tables",
                "--exp-mic-program-version",
                "   ",
            ],
        ] {
            assert!(parse(bad).is_err(), "{bad:?}");
        }

        // Running any AMR arm without --exp-mic-program-tables stops before reading data.
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        let species = ["s".to_string()];
        let out_dir = dir.path().join("out");
        for arm in [
            MicArmArg::AftAmr,
            MicArmArg::LinearAftAmr,
            MicArmArg::AmrPlusK31Resid,
        ] {
            let err = learn_mic(
                &layout,
                &species,
                &[],
                false,
                10,
                42,
                None,
                Some(&out_dir),
                None,
                None,
                &[arm],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("--exp-mic-program-tables"),
                "{arm:?}: {err:#}"
            );
            assert!(!dir.path().join("data").exists());
        }

        // Non-directory --exp-mic-program-tables also fails upfront.
        let not_dir = dir.path().join("missing_dir");
        let prog = grm::analysis::MicProgramConfig {
            tables: not_dir,
            column: grm::input_arms::Column::Symbol,
            rows: grm::input_arms::Rows::Amr,
            catalog_version: None,
        };
        let err = learn_mic(
            &layout,
            &species,
            &[],
            false,
            10,
            42,
            None,
            Some(&out_dir),
            None,
            Some(&prog),
            &[MicArmArg::AftAmr],
        )
        .unwrap_err();
        assert!(format!("{err:#}").contains("is not a directory"), "{err:#}");
        assert!(!dir.path().join("data").exists());

        // Passing --exp-mic-program-tables without any AMR arm fails closed before reading data.
        let real_tables = dir.path().join("real_tables");
        std::fs::create_dir_all(&real_tables).unwrap();
        let prog_ok = grm::analysis::MicProgramConfig {
            tables: real_tables,
            column: grm::input_arms::Column::Symbol,
            rows: grm::input_arms::Rows::Amr,
            catalog_version: None,
        };
        for arm in [MicArmArg::Released, MicArmArg::Ordered, MicArmArg::Aft] {
            let err = learn_mic(
                &layout,
                &species,
                &[],
                false,
                10,
                42,
                None,
                Some(&out_dir),
                None,
                Some(&prog_ok),
                &[arm],
            )
            .unwrap_err();
            assert!(
                format!("{err:#}").contains("requires at least one AMR arm"),
                "{arm:?}: {err:#}"
            );
            assert!(!dir.path().join("data").exists());
        }
    }

    #[test]
    fn learn_parses_tobit_arms_and_site_quality_flags_and_validates_upfront() {
        let parse = |rest: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(rest))
        };
        let Command::Learn {
            exp_mic,
            exp_mic_out,
            exp_mic_program_tables,
            exp_mic_site_file,
            exp_mic_quality_file,
            ..
        } = parse(&[
            "--exp-mic",
            "tobit,tobit-amr,tobit-re",
            "--exp-mic-out",
            "o",
            "--exp-mic-program-tables",
            "tables",
            "--exp-mic-site-file",
            "sites.tsv",
            "--exp-mic-quality-file",
            "qual.tsv",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            exp_mic,
            vec![MicArmArg::Tobit, MicArmArg::TobitAmr, MicArmArg::TobitRe]
        );
        assert_eq!(exp_mic_out, Some("o".into()));
        assert_eq!(exp_mic_program_tables, Some("tables".into()));
        assert_eq!(exp_mic_site_file, Some("sites.tsv".into()));
        assert_eq!(exp_mic_quality_file, Some("qual.tsv".into()));

        // Site and quality flags require --exp-mic.
        assert!(parse(&["--exp-mic-site-file", "sites.tsv"]).is_err());
        assert!(parse(&["--exp-mic-quality-file", "qual.tsv"]).is_err());

        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        let species = ["s".to_string()];
        let out_dir = dir.path().join("out");
        let site_file = dir.path().join("sites.tsv");
        let qual_file = dir.path().join("qual.tsv");
        std::fs::write(&site_file, "genome_id\tsite\ng1\ts1\n").unwrap();
        std::fs::write(&qual_file, "genome_id\tquality\ng1\t0\n").unwrap();

        // tobit-amr without --exp-mic-program-tables fails before reading data.
        let err = learn_mic_with_tobit(
            &layout,
            &species,
            &[],
            false,
            10,
            42,
            None,
            Some(&out_dir),
            None,
            None,
            None,
            &[MicArmArg::TobitAmr],
        )
        .unwrap_err();
        assert!(format!("{err:#}").contains("--exp-mic-program-tables"));
        assert!(!dir.path().join("data").exists());

        // Site/quality files require tobit-re.
        let re_cfg = grm::analysis::MicTobitReConfig {
            site_file: Some(site_file.clone()),
            quality_file: Some(qual_file.clone()),
        };
        let err = learn_mic_with_tobit(
            &layout,
            &species,
            &[],
            false,
            10,
            42,
            None,
            Some(&out_dir),
            None,
            None,
            Some(&re_cfg),
            &[MicArmArg::Tobit],
        )
        .unwrap_err();
        assert!(format!("{err:#}").contains("tobit-re"));
        assert!(!dir.path().join("data").exists());

        // Non-existent site file fails upfront.
        let missing_cfg = grm::analysis::MicTobitReConfig {
            site_file: Some(dir.path().join("missing_sites.tsv")),
            quality_file: None,
        };
        let err = learn_mic_with_tobit(
            &layout,
            &species,
            &[],
            false,
            10,
            42,
            None,
            Some(&out_dir),
            None,
            None,
            Some(&missing_cfg),
            &[MicArmArg::TobitRe],
        )
        .unwrap_err();
        assert!(format!("{err:#}").contains("--exp-mic-site-file"));
        assert!(!dir.path().join("data").exists());
    }

    #[test]
    fn tobit_cli_subcommand_parses_and_writes_report() {
        let dir = tempfile::tempdir().unwrap();
        let spec_path = dir.path().join("spec.json");
        let out_path = dir.path().join("report.json");

        let mut rows = Vec::new();
        let mut mic_log2 = Vec::new();
        let mut censor = Vec::new();
        let mut site_ids = Vec::new();
        let mut lineage_ids = Vec::new();
        let mut quality_codes = Vec::new();
        let mut fit_mask = Vec::new();
        let mut val_mask = Vec::new();
        let mut test_mask = Vec::new();
        for i in 0..120 {
            let a = if i % 2 == 0 { 1.0 } else { 0.0 };
            let b = if i % 3 == 0 { 1.0 } else { 0.0 };
            let v = -1.0 + 2.0 * a + 2.0 * b + if i % 5 == 0 { 1.0 } else { 0.0 };
            rows.push(vec![a, b]);
            if v <= -1.0 {
                mic_log2.push(-1.0);
                censor.push("<=");
            } else if v >= 3.0 {
                mic_log2.push(2.0);
                censor.push(">");
            } else {
                mic_log2.push(v);
                censor.push("exact");
            }
            site_ids.push(i % 4);
            lineage_ids.push(i % 6);
            quality_codes.push(i % 2);
            fit_mask.push(i < 80);
            val_mask.push((80..100).contains(&i));
            test_mask.push(i >= 100);
        }
        let spec = serde_json::json!({
            "mode": "both",
            "x": rows,
            "mic_log2": mic_log2,
            "censor": censor,
            "fit_mask": fit_mask,
            "val_mask": val_mask,
            "test_mask": test_mask,
            "site_ids": site_ids,
            "lineage_ids": lineage_ids,
            "quality_codes": quality_codes,
            "lambdas": [0.001, 0.1, 1.0],
            "breakpoints_log2": [-0.5, 0.5, 1.5],
            "fold_breakpoint_r_above": 1,
            "feature_names": ["bla", "gyrA"]
        });
        std::fs::write(&spec_path, serde_json::to_vec_pretty(&spec).unwrap()).unwrap();

        let cli = Cli::try_parse_from([
            "grm",
            "tobit",
            "--input",
            spec_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .unwrap();
        run(cli).unwrap();

        let report: grm::learn::tobit_mic::TobitCliReport =
            serde_json::from_slice(&std::fs::read(&out_path).unwrap()).unwrap();
        assert_eq!(report.format, grm::learn::tobit_mic::TOBIT_REPORT_FORMAT);
        assert_eq!(report.mode, "both");
        assert_eq!((report.n_samples, report.n_features), (120, 2));
        let l2 = report.tobit.expect("tobit block");
        let re = report.tobit_re.expect("tobit_re block");
        assert!(l2.sigma > 0.0 && l2.test_nll.unwrap().is_finite());
        assert_eq!(l2.mu_pred.len(), 120);
        assert_eq!(l2.breakpoint_portability.len(), 4);
        assert!(re.marginal_sigma > 0.0 && re.test_nll.unwrap().is_finite());
        assert_eq!(re.mu_population.len(), 120);
        assert_eq!(re.breakpoint_portability.len(), 4);
    }

    #[test]
    fn surveillance_cli_subcommand_parses_and_writes_all_four_layers() {
        use grm::curate::Censor;
        use grm::surveillance_pipeline::*;

        let dir = tempfile::tempdir().unwrap();
        let spec_path = dir.path().join("surveillance_spec.json");
        let out_path = dir.path().join("surveillance_report.json");

        let mut cal = vec![
            CalibrationSample {
                observed_log2_mic: -6.0,
                raw_predicted_log2_mic: -2.0,
                censor: Censor::AtMost,
                is_wild_type: true,
            };
            5
        ];
        cal.push(CalibrationSample {
            observed_log2_mic: -2.0,
            raw_predicted_log2_mic: 2.0,
            censor: Censor::Exact,
            is_wild_type: false,
        });
        cal.push(CalibrationSample {
            observed_log2_mic: 2.0,
            raw_predicted_log2_mic: 6.0,
            censor: Censor::Above,
            is_wild_type: false,
        });

        let spec = SurveillanceCliSpec {
            label: "four-layer-smoke".to_string(),
            calibration_samples: Some(cal),
            min_wt_anchor: DEFAULT_MIN_WT_ANCHOR,
            assembly_loci: Some(vec![
                AssemblyLocusCall {
                    locus: "dfr".to_string(),
                    state: IntactnessState::Intact,
                    polarity: LocusPolarity::Effector,
                    promoter_breadth_pct: None,
                    step_wells: 0.5,
                },
                AssemblyLocusCall {
                    locus: "sul".to_string(),
                    state: IntactnessState::Intact,
                    polarity: LocusPolarity::Effector,
                    promoter_breadth_pct: None,
                    step_wells: 0.5,
                },
                AssemblyLocusCall {
                    locus: "tet(M)".to_string(),
                    state: IntactnessState::Intact,
                    polarity: LocusPolarity::Effector,
                    promoter_breadth_pct: Some(60.0),
                    step_wells: 4.0,
                },
            ]),
            epistasis_rules: None,
            private_burden: None,
            min_promoter_breadth_pct: DEFAULT_MIN_PROMOTER_BREADTH_PCT,
            raw_read_triage: Some(RawReadTriageInput {
                platform: RawReadPlatform::IlluminaShortRead,
                qc: HousekeepingQc {
                    core_depth: 22.0,
                    neg_ctrl_cn: 1.05,
                    hk_lof_count: 0,
                    hk_minor_sites: 0,
                },
                loci: vec![RawReadLocusEvidence {
                    locus: "qnrB19".to_string(),
                    polarity: LocusPolarity::Effector,
                    assembly_state: IntactnessState::Absent,
                    raw_breadth_5x_pct: 100.0,
                    short_read_cn: 50.2,
                    ont_read_cn: None,
                    replicon_len_kb: Some(2.7),
                    ont_multicopy_reads: 0,
                    ont_pct_with_is26: None,
                    minor_allele_af: None,
                    minor_allele_alt_reads: 0,
                    raw_internal_stop_or_frameshift: false,
                    raw_promoter_breadth_pct: None,
                }],
            }),
            historical_series: Some(vec![
                YearCohortPoint {
                    year: 2015,
                    n_isolates: 500,
                    wt_median_log2_mic: -6.0,
                    pct_cal_elev_ge2_5w: 3.0,
                    pct_stepping_stone: 3.0,
                    pct_high_state: 0.2,
                    pct_binary_r: 0.4,
                },
                YearCohortPoint {
                    year: 2016,
                    n_isolates: 500,
                    wt_median_log2_mic: -6.0,
                    pct_cal_elev_ge2_5w: 3.2,
                    pct_stepping_stone: 3.1,
                    pct_high_state: 0.2,
                    pct_binary_r: 0.4,
                },
                YearCohortPoint {
                    year: 2017,
                    n_isolates: 500,
                    wt_median_log2_mic: -6.0,
                    pct_cal_elev_ge2_5w: 3.1,
                    pct_stepping_stone: 3.0,
                    pct_high_state: 0.3,
                    pct_binary_r: 0.5,
                },
                YearCohortPoint {
                    year: 2018,
                    n_isolates: 500,
                    wt_median_log2_mic: -6.0,
                    pct_cal_elev_ge2_5w: 12.5,
                    pct_stepping_stone: 11.8,
                    pct_high_state: 0.6,
                    pct_binary_r: 0.9,
                },
            ]),
            surveillance_config: TwoSidewaysConfig::default(),
        };
        std::fs::write(&spec_path, serde_json::to_vec_pretty(&spec).unwrap()).unwrap();

        let cli = Cli::try_parse_from([
            "grm",
            "surveillance",
            "--input",
            spec_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .unwrap();
        match cli.command {
            Command::Surveillance { input, out } => run_surveillance(&input, &out).unwrap(),
            _ => panic!("expected Command::Surveillance"),
        }

        let report: SurveillanceCliReport =
            serde_json::from_slice(&std::fs::read(&out_path).unwrap()).unwrap();
        assert_eq!(report.format, SURVEILLANCE_PIPELINE_FORMAT);
        assert_eq!(
            report
                .layer1_calibration
                .as_ref()
                .unwrap()
                .wt_recalibrated
                .ea_pct,
            100.0
        );
        assert_eq!(
            report.layer2_assembly.as_ref().unwrap().triggered_epistasis,
            vec!["tmp_smx_dfr_x_sul_and_gate"]
        );
        assert_eq!(
            report.layer3_raw_read.as_ref().unwrap().primary_mechanism,
            RawReadMechanism::UnassembledDroppedPlasmid
        );
        assert_eq!(
            report.layer4_surveillance.as_ref().unwrap().yearly[3].state,
            SurveillanceAlertState::ConfirmedWave
        );
    }

    #[test]
    fn learn_takes_the_cohort_experiment_only_with_an_output_and_no_other_experiment() {
        let parse = |rest: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(rest))
        };
        let Command::Learn {
            exp_cohort,
            exp_cohort_out,
            ..
        } = parse(&[]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!((exp_cohort, exp_cohort_out), (None, None));
        let Command::Learn {
            exp_cohort,
            exp_cohort_out,
            seed,
            only,
            ..
        } = parse(&[
            "--exp-cohort",
            "c",
            "--exp-cohort-out",
            "o",
            "--seed",
            "45",
            "--only",
            "d",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (exp_cohort, exp_cohort_out, seed, only),
            (
                Some("c".into()),
                Some("o".into()),
                45,
                vec!["d".to_string()]
            )
        );
        let with = |extra: &[&'static str]| {
            let mut v = vec!["--exp-cohort", "c", "--exp-cohort-out", "o"];
            v.extend_from_slice(extra);
            v
        };
        for bad in [
            vec!["--exp-cohort", "c"],
            vec!["--exp-cohort-out", "o"],
            with(&["--fold-file", "f", "--fold-out", "p"]),
            with(&["--learner-seed", "1"]),
            with(&["--exp-tie-rule", "exact"]),
            with(&["--exp-tie-trace", "t"]),
            with(&["--exp-tie-out", "t"]),
            with(&["--exp-null-refit", "t"]),
            with(&["--exp-mic", "released"]),
            with(&["--exp-mic", "released", "--exp-mic-out", "p"]),
        ] {
            assert!(parse(&bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn learn_takes_a_fold_file_only_with_its_output_directory_and_one_species() {
        let parse = |rest: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(rest))
        };
        let Command::Learn {
            fold_file,
            fold_out,
            force,
            ..
        } = parse(&["--fold-file", "f.json", "--fold-out", "o"])
            .unwrap()
            .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (fold_file, fold_out, force),
            (Some("f.json".into()), Some("o".into()), false)
        );
        for bad in [
            &["--fold-file", "f.json"][..],
            &["--fold-out", "o"][..],
            &[
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--only",
                "meropenem",
            ][..],
        ] {
            assert!(parse(bad).is_err(), "{bad:?}");
        }
        // A fold file runs at production's tie rule: the experiment's
        // options are refused beside it, `float` named explicitly too.
        for extra in [
            &["--exp-tie-rule", "exact"][..],
            &["--exp-tie-rule", "float"][..],
            &["--exp-tie-trace", "t.jsonl"][..],
            &["--exp-tie-out", "x"][..],
        ] {
            let args = [&["--fold-file", "f.json", "--fold-out", "o"][..], extra].concat();
            assert!(parse(&args).is_err(), "{extra:?}");
        }
        // The file names one dataset, so a second species is refused before
        // anything is read.
        let dir = tempfile::tempdir().unwrap();
        let error = learn_fold_file(
            &Layout::new(dir.path()),
            &["a".into(), "b".into()],
            &dir.path().join("f.json"),
            &dir.path().join("o"),
            false,
            DEFAULT_SCREENED_FEATURES,
            None,
        )
        .unwrap_err();
        assert_eq!(
            format!("{error:#}"),
            "--fold-file names one dataset, so it takes one species, not 2"
        );
        assert!(std::fs::read_dir(dir.path()).unwrap().next().is_none());
    }

    /// A fold file run stays at the release's seeds: the parser refuses
    /// `--seed` and `--learner-seed` beside `--fold-file`, even at the
    /// release's own value, and without them it parses the release's seeds.
    #[test]
    fn learn_refuses_a_fold_file_beside_either_seed_flag() {
        let parse = |rest: &[&str]| {
            let all = [
                &["grm", "learn", "--species", "s"][..],
                &["--fold-file", "f.json", "--fold-out", "o"][..],
                rest,
            ]
            .concat();
            Cli::try_parse_from(all)
        };
        for bad in [
            &["--seed", "43"][..],
            &["--seed", "42"][..],
            &["--learner-seed", "7"][..],
            &["--seed", "42", "--learner-seed", "7"][..],
        ] {
            let error = parse(bad).err().unwrap_or_else(|| panic!("{bad:?} parsed"));
            assert_eq!(
                error.kind(),
                clap::error::ErrorKind::ArgumentConflict,
                "{bad:?}"
            );
        }
        let Command::Learn {
            fold_file,
            seed,
            learner_seed,
            ..
        } = parse(&[]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (fold_file, seed, learner_seed),
            (Some("f.json".into()), RELEASE_SEED, None)
        );
    }

    /// The null-fold experiment records the folds `grm learn` draws, so the
    /// parser refuses `--exp-null-refit` beside `--fold-file`, before FILE is
    /// opened, in either order. Without `--fold-file` the flag parses as it
    /// did.
    #[test]
    fn learn_refuses_the_null_fold_refit_beside_a_fold_file() {
        let parse = |args: &[&str]| {
            let all = [&["grm", "learn", "--species", "s"][..], args].concat();
            Cli::try_parse_from(all)
        };
        let refit = ["--exp-null-refit", "r.jsonl"];
        let fold = ["--fold-file", "f.json", "--fold-out", "o"];
        for bad in [
            [&refit[..], &fold[..]].concat(),
            [&fold[..], &refit[..]].concat(),
        ] {
            let error = parse(&bad)
                .err()
                .unwrap_or_else(|| panic!("{bad:?} parsed"));
            assert_eq!(
                error.kind(),
                clap::error::ErrorKind::ArgumentConflict,
                "{bad:?}"
            );
            let message = error.to_string();
            assert!(
                message.contains("--exp-null-refit") && message.contains("--fold-file"),
                "{message}"
            );
        }
        let Command::Learn {
            fold_file,
            exp_null_refit,
            ..
        } = parse(&refit).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!((fold_file, exp_null_refit), (None, Some("r.jsonl".into())));
    }

    /// The C5 experiment's flags are off by default, need `--force` as
    /// `--exp-inputs` does, `--exp-settings` needs `--fold-file`, stands
    /// beside `--exp-inputs` (without `--exp-pick`) and `--exp-study-file`,
    /// and each is refused beside the flags it cannot stand with, in either
    /// order.
    #[test]
    fn learn_takes_the_settings_flags_only_with_force_and_alone() {
        let parse = |args: &[&str]| {
            let all = [&["grm", "learn", "--species", "s"][..], args].concat();
            Cli::try_parse_from(all)
        };
        let Command::Learn {
            exp_settings,
            exp_study_file,
            exp_settings_folds,
            ..
        } = parse(&[]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(
            (exp_settings, exp_study_file, exp_settings_folds),
            (None, None, None)
        );
        let file = ["--fold-file", "f.json", "--fold-out", "o"];
        let trials = ["--exp-settings", "s.json"];
        let folds = ["--exp-settings-folds", "d"];
        let ok = [
            [&file[..], &trials[..], &["--force"][..]].concat(),
            [
                &file[..],
                &trials[..],
                &["--force", "--exp-study-file", "studies.tsv"][..],
            ]
            .concat(),
            [
                &file[..],
                &trials[..],
                &[
                    "--force",
                    "--exp-inputs",
                    "program",
                    "--exp-program-tables",
                    "t",
                ][..],
            ]
            .concat(),
            [
                &file[..],
                &trials[..],
                &[
                    "--force",
                    "--exp-inputs",
                    "k31-program",
                    "--exp-program-tables",
                    "t",
                    "--exp-program-column",
                    "subclass",
                    "--exp-program-rows",
                    "all",
                    "--exp-study-file",
                    "studies.jsonl",
                ][..],
            ]
            .concat(),
            [
                &file[..],
                &trials[..],
                &[
                    "--force",
                    "--exp-inputs",
                    "k31-counts",
                    "--exp-input-matrix",
                    "m",
                ][..],
            ]
            .concat(),
            [
                &file[..],
                &trials[..],
                &[
                    "--force",
                    "--exp-inputs",
                    "k31-aa",
                    "--exp-input-matrix",
                    "m",
                ][..],
            ]
            .concat(),
            [
                &file[..],
                &trials[..],
                &[
                    "--force",
                    "--exp-inputs",
                    "unitigs",
                    "--exp-input-matrix",
                    "m",
                ][..],
            ]
            .concat(),
            [&folds[..], &["--force"][..]].concat(),
            [&folds[..], &["--force", "--seed", "43"][..]].concat(),
            [
                &folds[..],
                &["--force", "--exp-pick", "p", "--exp-pick-inner", "0"][..],
            ]
            .concat(),
            [&file[..], &folds[..], &["--force", "--exp-pick", "p"][..]].concat(),
        ];
        for args in ok {
            assert!(parse(&args).is_ok(), "{args:?}: {:?}", parse(&args).err());
        }
        for missing in [
            [&trials[..], &["--force"][..]].concat(),
            [&file[..], &trials[..]].concat(),
            folds.to_vec(),
            vec!["--exp-study-file", "studies.tsv"],
            [
                &file[..],
                &["--force", "--exp-study-file", "studies.tsv"][..],
            ]
            .concat(),
            [
                &file[..],
                &trials[..],
                &["--exp-inputs", "k31-program", "--exp-program-tables", "t"][..],
            ]
            .concat(),
            vec![
                "--force",
                "--exp-inputs",
                "k31-program",
                "--exp-program-tables",
                "t",
            ],
        ] {
            let error = parse(&missing)
                .err()
                .unwrap_or_else(|| panic!("{missing:?} parsed"));
            assert_eq!(
                error.kind(),
                clap::error::ErrorKind::MissingRequiredArgument,
                "{missing:?}"
            );
        }
        let base_trials = [&file[..], &trials[..], &["--force"][..]].concat();
        let base_folds = [&folds[..], &["--force"][..]].concat();
        let beside: [&[&str]; 9] = [
            &["--learner-seed", "7"],
            &["--exp-tie-rule", "exact"],
            &["--exp-tie-trace", "t.jsonl"],
            &["--exp-tie-out", "x"],
            &["--exp-null-refit", "r.jsonl"],
            &["--exp-mic", "released"],
            &["--exp-cohort", "c", "--exp-cohort-out", "co"],
            &[
                "--exp-inputs",
                "program",
                "--exp-program-tables",
                "t",
                "--exp-pick",
                "p",
            ],
            &["--exp-pick", "p"],
        ];
        for (i, other) in beside.iter().enumerate() {
            let mut cases = vec![
                [&base_trials[..], *other].concat(),
                [*other, &base_trials[..]].concat(),
            ];
            // --exp-settings-folds stands beside --exp-pick alone.
            if i < 8 {
                cases.push([&base_folds[..], *other].concat());
                cases.push([*other, &base_folds[..]].concat());
            }
            for bad in cases {
                let error = parse(&bad)
                    .err()
                    .unwrap_or_else(|| panic!("{bad:?} parsed"));
                assert_eq!(
                    error.kind(),
                    clap::error::ErrorKind::ArgumentConflict,
                    "{bad:?}"
                );
            }
        }
        // `--exp-settings-folds` still refuses `--exp-inputs` even without `--exp-pick`.
        let folds_inputs = [
            &base_folds[..],
            &["--exp-inputs", "k31-program", "--exp-program-tables", "t"][..],
        ]
        .concat();
        assert_eq!(
            parse(&folds_inputs).err().map(|e| e.kind()),
            Some(clap::error::ErrorKind::ArgumentConflict)
        );
        let both = [&base_trials[..], &folds[..]].concat();
        assert_eq!(
            parse(&both).err().map(|e| e.kind()),
            Some(clap::error::ErrorKind::ArgumentConflict)
        );
    }

    /// The C5 flags refuse the C4 arms in either order. --exp-settings
    /// refuses --exp-pick, which the arms need; --exp-settings-folds stands
    /// beside --exp-pick, so only its own refusal keeps it from an arm's
    /// fit.
    #[test]
    fn learn_refuses_the_settings_flags_beside_the_c4_arms() {
        let parse = |args: &[&str]| {
            let all = [&["grm", "learn", "--species", "s"][..], args].concat();
            Cli::try_parse_from(all)
        };
        let pick = ["--force", "--exp-pick", "p", "--exp-pick-inner", "0"];
        let file = ["--fold-file", "f.json", "--fold-out", "o"];
        let trials = [&file[..], &["--exp-settings", "s.json"][..]].concat();
        let folds = ["--exp-settings-folds", "d"];
        for arm in [&["--exp-screen", "cmh"][..], &["--exp-floor", "3"][..]] {
            assert!(parse(&[&pick[..], arm].concat()).is_ok(), "{arm:?}");
            for flag in [&trials[..], &folds[..]] {
                let after = [&pick[..], arm, flag].concat();
                let before = [flag, &pick[..], arm].concat();
                for bad in [after, before] {
                    let error = parse(&bad)
                        .err()
                        .unwrap_or_else(|| panic!("{bad:?} parsed"));
                    assert_eq!(
                        error.kind(),
                        clap::error::ErrorKind::ArgumentConflict,
                        "{bad:?}"
                    );
                }
            }
        }
    }

    /// The null-fold experiment fits its fallbacks under production's tie
    /// rule, and those fits would add lines to a tie trace, so the parser
    /// refuses `--exp-null-refit` beside each option of the tie rule
    /// experiment, in either order, `float` named explicitly too.
    #[test]
    fn learn_refuses_the_null_fold_refit_beside_the_tie_rule_experiment() {
        let parse = |args: &[&str]| {
            let all = [&["grm", "learn", "--species", "s"][..], args].concat();
            Cli::try_parse_from(all)
        };
        let refit = ["--exp-null-refit", "r.jsonl"];
        for tie in [
            &["--exp-tie-rule", "exact"][..],
            &["--exp-tie-rule", "float"][..],
            &["--exp-tie-trace", "t.jsonl"][..],
            &["--exp-tie-out", "x"][..],
        ] {
            for bad in [[&refit[..], tie].concat(), [tie, &refit[..]].concat()] {
                let error = parse(&bad)
                    .err()
                    .unwrap_or_else(|| panic!("{bad:?} parsed"));
                assert_eq!(
                    error.kind(),
                    clap::error::ErrorKind::ArgumentConflict,
                    "{bad:?}"
                );
                assert!(error.to_string().contains("--exp-null-refit"), "{bad:?}");
            }
        }
    }

    /// `grm learn` draws at the release's seed unless told otherwise, and
    /// `grm pipeline`, the release's command, takes no seed at all.
    #[test]
    fn learn_takes_a_seed_and_a_learner_seed_and_the_pipeline_takes_neither() {
        assert_eq!(RELEASE_SEED, grm::learn::eval::EvalConfig::default().seed);
        let parse = |args: &[&str]| {
            let all = [&["grm", "learn", "--species", "s"][..], args].concat();
            let Command::Learn {
                seed, learner_seed, ..
            } = Cli::try_parse_from(all)?.command
            else {
                panic!("parsed another command");
            };
            Ok::<_, clap::Error>((seed, learner_seed))
        };
        assert_eq!(parse(&[]).unwrap(), (42, None));
        assert_eq!(
            parse(&["--seed", "10622993013839509822"]).unwrap(),
            (10622993013839509822, None)
        );
        assert_eq!(
            parse(&["--learner-seed", "7"]).unwrap(),
            (RELEASE_SEED, Some(7))
        );
        assert!(parse(&["--seed", "-1"]).is_err());
        assert!(parse(&["--seed"]).is_err());
        for flag in ["--seed", "--learner-seed"] {
            assert!(
                Cli::try_parse_from(["grm", "pipeline", flag, "43"]).is_err(),
                "{flag}"
            );
        }
    }

    /// At the release's seeds `grm learn` ends with `main`'s line, byte for
    /// byte, whatever the budget; a draw's line names its folder and does not
    /// begin with `<slug>: <n> dataset reports written`, the release line
    /// `scripts/metric-audit/audit.py` reads (its suite tests the pattern
    /// on the draw lines below).
    #[test]
    fn learn_ends_with_the_release_line_and_a_draw_with_a_line_of_its_own() {
        let layout = Layout::new("root");
        let line = |screened_features, seed, learner_seed| {
            let cfg = learn_config(screened_features, seed, learner_seed, Default::default());
            learn_end_line(&layout, "fixture_species", 3, &cfg)
        };
        let release = "fixture_species: 3 dataset reports written";
        assert_eq!(line(DEFAULT_SCREENED_FEATURES, RELEASE_SEED, None), release);
        assert_eq!(line(16000, RELEASE_SEED, None), release);
        assert_eq!(
            line(DEFAULT_SCREENED_FEATURES, 43, None),
            "fixture_species: 3 draw reports written to root/species/fixture_species/draws/seed-43"
        );
        assert_eq!(
            line(DEFAULT_SCREENED_FEATURES, RELEASE_SEED, Some(7)),
            "fixture_species: 3 draw reports written to root/species/fixture_species/draws/seed-42-learner-7"
        );
    }

    /// The evaluation `grm learn` runs, built from its parsed flags as the
    /// command builds it: the release's at the defaults, and otherwise the
    /// release's with the budget and both seeds the flags give.
    #[test]
    fn learn_evaluates_with_the_budget_and_seeds_its_flags_give() {
        use grm::learn::eval::EvalConfig;
        let config = |args: &[&str]| {
            let all = [&["grm", "learn", "--species", "s"][..], args].concat();
            let Command::Learn {
                screened_features,
                seed,
                learner_seed,
                exp_tie_rule,
                ..
            } = Cli::try_parse_from(all).unwrap().command
            else {
                panic!("parsed another command");
            };
            serde_json::to_value(learn_config(
                screened_features,
                seed,
                learner_seed,
                exp_tie_rule.into(),
            ))
            .unwrap()
        };
        let release = || EvalConfig::default();
        let expected = |cfg: EvalConfig| serde_json::to_value(cfg).unwrap();
        assert_eq!(config(&[]), expected(release()));
        assert_eq!(
            config(&["--seed", "43"]),
            expected(EvalConfig {
                seed: 43,
                ..release()
            })
        );
        assert_eq!(
            config(&["--learner-seed", "7"]),
            expected(EvalConfig {
                learner_seed: Some(7),
                ..release()
            })
        );
        assert_eq!(
            config(&[
                "--seed",
                "18446744073709551615",
                "--learner-seed",
                "0",
                "--screened-features",
                "1000",
            ]),
            expected(EvalConfig {
                seed: u64::MAX,
                learner_seed: Some(0),
                screened_features: 1000,
                ..release()
            })
        );
        assert_eq!(
            config(&["--exp-tie-rule", "exact", "--seed", "43"]),
            expected(EvalConfig {
                seed: 43,
                tie_rule: grm::learn::tie::TieRule::Exact,
                ..release()
            })
        );
        assert_eq!(config(&["--exp-tie-rule", "float"]), expected(release()));
    }

    /// The pipeline's stages follow `--k`: counts, structure and matrix built
    /// at 31 are rebuilt at 21, and each records 21.
    #[test]
    fn the_pipeline_counts_and_builds_at_the_k_it_is_given() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        count_to_matrix(&layout, SLUG, 21).unwrap();
        assert_eq!(learn_refusal(&layout), None);
        let (input, _) = grm::analysis::load_inputs(&layout, SLUG).unwrap();
        assert_eq!((input.structure.k, input.matrix.summary.k), (21, 21));
        let counted = grm::species::load_counted(&layout, SLUG).unwrap();
        assert_eq!(counted.k, 21);
    }

    /// `grm pipeline --k 21` from its parsed arguments through `run`, on the
    /// stock path and with `--disk-sparse`: counts, structure and matrix
    /// each record 21. A dispatch that passed another k on (the merge's
    /// `src/main.rs` hunk) would count at 31. Synthetic fixture.
    #[test]
    fn the_pipeline_command_counts_at_the_k_it_is_given() {
        for sparse in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let layout = fixture(dir.path());
            let data = dir.path().to_str().unwrap();
            let mut args = vec![
                "grm",
                "--data",
                data,
                "pipeline",
                "--species",
                SLUG,
                "--k",
                "21",
            ];
            if sparse {
                args.extend(["--disk-sparse", "--block-width", "64"]);
            }
            let ran = run(Cli::try_parse_from(args).unwrap()).map_err(|e| format!("{e:#}"));
            let counted = grm::species::load_counted(&layout, SLUG).unwrap();
            assert_eq!(counted.k, 21, "sparse {sparse}: {ran:?}");
            let (input, _) = grm::analysis::load_inputs(&layout, SLUG).unwrap();
            assert_eq!(
                (input.structure.k, input.matrix.summary.k),
                (21, 21),
                "sparse {sparse}: {ran:?}"
            );
            // The fixture has no curated/funnel.json, so the run ends at
            // the report step, after count, structure, matrix and learn.
            assert!(!layout.curated().join("funnel.json").exists());
            assert_eq!(
                ran,
                Err("No such file or directory (os error 2)".to_string()),
                "sparse {sparse}"
            );
        }
    }

    /// `grm pipeline` with `species/<slug>/results` linked outside the data
    /// root: the stock run makes and writes it through the link as `main`
    /// does and goes on to the report step, while `--disk-sparse` stops at
    /// learn with nothing written behind the link. Synthetic fixture.
    #[test]
    fn only_the_disk_sparse_pipeline_refuses_a_linked_results_directory() {
        for sparse in [false, true] {
            let dir = tempfile::tempdir().unwrap();
            let layout = fixture(dir.path());
            let outside = tempfile::tempdir().unwrap();
            let results = layout.results_dir(SLUG);
            ensure_parent(&results).unwrap();
            std::os::unix::fs::symlink(outside.path(), &results).unwrap();
            let data = dir.path().to_str().unwrap();
            let mut args = vec![
                "grm",
                "--data",
                data,
                "pipeline",
                "--species",
                SLUG,
                "--k",
                "21",
            ];
            if sparse {
                args.extend(["--disk-sparse", "--block-width", "64"]);
            }
            let ran = run(Cli::try_parse_from(args).unwrap()).map_err(|e| format!("{e:#}"));
            if sparse {
                let err = ran.unwrap_err();
                assert!(err.contains("symlinked directory"), "{err}");
            } else {
                assert_eq!(
                    ran,
                    Err("No such file or directory (os error 2)".to_string())
                );
            }
            assert!(results.is_symlink());
            assert_eq!(std::fs::read_dir(outside.path()).unwrap().count(), 0);
        }
    }

    fn curated_json(layout: &Layout, file: &str) -> serde_json::Value {
        serde_json::from_slice(&std::fs::read(layout.curated().join(file)).unwrap()).unwrap()
    }

    #[test]
    fn curate_records_the_legacy_rule_and_its_cap_without_changing_its_choice() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        species_check_fixture(dir.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        run_curate(&layout, 40, folds, None).unwrap();
        let selected =
            read_lines(&layout.species_dir("escherichia_coli").join("genomes.txt")).unwrap();
        let phenotypes: Vec<curate::Phenotype> =
            bvbrc::read_jsonl(&layout.curated().join("phenotypes.jsonl")).unwrap();
        let datasets: Vec<curate::DatasetSpec> =
            serde_json::from_value(curated_json(&layout, "datasets.json")).unwrap();
        assert_eq!(
            selected,
            curate::select_genomes(&phenotypes, &datasets, "Escherichia coli", 40)
        );
        let want = serde_json::json!({
            "rule": "legacy", "cap": 40, "seed": null, "always_included": null,
        });
        assert_eq!(curated_json(&layout, "qc.json")[0]["selection"], want);
        assert_eq!(curated_json(&layout, "qc.json")[0]["min_class"], folds);
        for d in curated_json(&layout, "datasets.json").as_array().unwrap() {
            assert_eq!(d["selection"], want);
        }
        assert!(
            !layout
                .species_dir("escherichia_coli")
                .join("selection.json")
                .exists()
        );
    }

    #[test]
    fn curate_draws_round_robin_across_mlst_groups_and_records_the_plan() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        species_check_fixture(dir.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        // Give the genome records a BV-BRC MLST field: six sequence types, and
        // none on every fifth genome, which then is its own singleton group.
        let records: Vec<serde_json::Value> = bvbrc::read_jsonl(&layout.genomes()).unwrap();
        let mut text = String::new();
        let mut without = BTreeSet::new();
        for (i, mut g) in records.into_iter().enumerate() {
            if i % 5 == 0 {
                without.insert(g["genome_id"].as_str().unwrap().to_string());
            } else {
                g["mlst"] = format!("MLST.Escherichia_coli_1.{}", i % 6).into();
            }
            text += &format!("{g}\n");
        }
        std::fs::write(layout.genomes(), text).unwrap();
        let stratum = dir.path().join("stratum.json");
        let pinned = without.iter().next().unwrap().clone();
        std::fs::write(
            &stratum,
            serde_json::json!({"genome_ids": [pinned], "reason": "fixture", "label_dependent": false})
                .to_string(),
        )
        .unwrap();
        let rule =
            selection_rule(SelectionRule::GroupRoundRobinV1, Some(7), Some(stratum)).unwrap();
        run_curate_with(
            &layout,
            30,
            folds,
            None,
            &rule,
            curate::LabelRule::default(),
            None,
        )
        .unwrap();
        let species_dir = layout.species_dir("escherichia_coli");
        let plan: curate::GroupSamplingPlan =
            serde_json::from_slice(&std::fs::read(species_dir.join("selection.json")).unwrap())
                .unwrap();
        let selected = read_lines(&species_dir.join("genomes.txt")).unwrap();
        assert_eq!(selected, plan.selected);
        assert_eq!(selected.len(), 30);
        assert_eq!(selected[0], pinned);
        // Every eligible genome has a group: its sequence type, or itself.
        assert_eq!(plan.inclusion.len(), 60);
        for g in &plan.inclusion {
            let want = if without.contains(&g.genome_id) {
                format!("singleton:{}", g.genome_id)
            } else {
                assert!(g.group_id.starts_with("mlst:MLST.Escherichia_coli_1."));
                g.group_id.clone()
            };
            assert_eq!(g.group_id, want);
        }
        let qc = &curated_json(&layout, "qc.json")[0]["selection"];
        assert_eq!(qc["rule"], curate::GROUP_SAMPLING_DESIGN);
        assert_eq!(qc["group_source"], curate::MLST_GROUP_SOURCE);
        assert_eq!(
            (qc["cap"].clone(), qc["seed"].clone()),
            (30.into(), 7.into())
        );
        assert!(qc.get("input_sha256").is_none() && qc.get("singletons").is_none());
        for d in curated_json(&layout, "datasets.json").as_array().unwrap() {
            let s = &d["selection"];
            assert_eq!(s["input_sha256"], plan.input_sha256.as_str());
            assert_eq!(s["group_source"], curate::MLST_GROUP_SOURCE);
            assert_eq!(s["singletons"], without.len());
            assert_eq!(s["always_included"]["genome_ids"][0], pinned.as_str());
        }
        // A legacy run afterwards drops the stale plan and names no group source.
        run_curate(&layout, 30, folds, None).unwrap();
        assert!(!species_dir.join("selection.json").exists());
        let qc = &curated_json(&layout, "qc.json")[0]["selection"];
        assert!(qc.get("group_source").is_none());
    }

    #[test]
    fn selection_flags_are_refused_where_they_do_not_apply() {
        let legacy = |seed, stratum| selection_rule(SelectionRule::Legacy, seed, stratum);
        assert!(legacy(Some(1), None).is_err());
        assert!(legacy(None, Some(PathBuf::from("s.json"))).is_err());
        let err = selection_rule(SelectionRule::GroupRoundRobinV1, None, None)
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains("--selection-seed"), "{err}");
        assert!(selection_rule(SelectionRule::GroupRoundRobinV1, Some(1), None).is_ok());
        let parsed = Cli::try_parse_from(["grm", "curate", "--selection", "group-round-robin-v1"]);
        assert!(parsed.is_ok());
        assert!(Cli::try_parse_from(["grm", "curate", "--selection", "random"]).is_err());
        assert!(Cli::try_parse_from(["grm", "curate", "--groups", "g.tsv"]).is_err());
    }

    /// `--reset` drops the recorded references and verdicts, not the
    /// recorded genomes. Curation has removed the failed ones from
    /// genomes.txt, so a reset check that forgot them would let the next
    /// curate select them again.
    #[test]
    fn a_reset_check_still_judges_the_genomes_curation_dropped() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        species_check_fixture(dir.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        run_curate(&layout, 50, folds, None).unwrap();
        species_check(&layout, false, false).unwrap();
        run_curate(&layout, 50, folds, None).unwrap();
        species_check(&layout, false, true).unwrap();
        run_curate(&layout, 50, folds, None).unwrap();
        let check = grm::species_check::read(&layout.species_check()).unwrap();
        let failures = check.failures();
        let failed: Vec<&str> = failures.keys().map(String::as_str).collect();
        assert_eq!(failed, FOREIGN);
        assert_eq!(check.species[0].checked, 53);
        let selected =
            read_lines(&layout.species_dir("escherichia_coli").join("genomes.txt")).unwrap();
        assert!(
            selected.iter().all(|id| !FOREIGN.contains(&id.as_str())),
            "{selected:?}"
        );
    }

    /// A reset check cannot judge a recorded failure with no sketch and no
    /// FASTA file, so it stops instead of dropping it from the record. A
    /// check without --reset keeps its recorded verdict.
    #[test]
    fn a_reset_check_stops_on_a_recorded_failure_it_cannot_judge() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        species_check_fixture(dir.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        run_curate(&layout, 50, folds, None).unwrap();
        species_check(&layout, false, false).unwrap();
        run_curate(&layout, 50, folds, None).unwrap();
        let gone = FOREIGN[1];
        std::fs::remove_file(grm::species_check::sketch_path(&layout, gone)).unwrap();
        std::fs::remove_file(grm::bvbrc::fasta_path(&layout.fasta_dir(), gone)).unwrap();

        let err = species_check(&layout, false, true).unwrap_err().to_string();
        assert!(
            err.contains(&format!("cannot judge {gone} (Escherichia coli)")),
            "{err}"
        );
        species_check(&layout, false, false).unwrap();
        let check = grm::species_check::read(&layout.species_check()).unwrap();
        let failures = check.failures();
        let failed: Vec<&str> = failures.keys().map(String::as_str).collect();
        assert_eq!(failed, FOREIGN);
    }

    #[test]
    fn disk_sparse_matrix_command_counts_a_fresh_cohort_without_learning() {
        let dir = tempfile::tempdir().unwrap();
        let stock = fixture(&dir.path().join("stock"));
        let sparse = fixture(&dir.path().join("sparse"));
        count_to_matrix(&stock, SLUG, PIPELINE_K).unwrap();
        let data = sparse.root.to_str().unwrap();
        let cli = Cli::try_parse_from([
            "grm",
            "--data",
            data,
            "matrix",
            "--species",
            SLUG,
            "--min-support",
            "2",
            "--disk-sparse",
            "--block-width",
            "64",
        ])
        .unwrap();
        run(cli).unwrap();
        for name in [
            "matrix.json",
            "patterns.bin",
            "support.bin",
            "kmer_offsets.bin",
            "kmers.bin",
        ] {
            assert_eq!(
                std::fs::read(sparse.matrix_dir(SLUG).join(name)).unwrap(),
                std::fs::read(stock.matrix_dir(SLUG).join(name)).unwrap(),
                "{name}"
            );
        }
        let counted = grm::species::load_counted(&sparse, SLUG).unwrap();
        assert!(counted.pending.is_empty());
        assert!(counted.failed.is_empty());
        assert!(!sparse.kset_dir(SLUG).join("g0.kset").exists());
        assert!(!sparse.species_dir(SLUG).join("structure.json").exists());
        assert!(!sparse.results_dir(SLUG).exists());
        assert!(
            Cli::try_parse_from([
                "grm",
                "matrix",
                "--species",
                SLUG,
                "--disk-sparse",
                "--block-width",
                "65",
            ])
            .is_err()
        );
    }

    #[test]
    fn disk_sparse_matrix_passes_the_catalog_gate_before_counting_or_deleting() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        let data = layout.root.to_str().unwrap().to_string();
        let parse = |extra: &[&str]| {
            let mut args = vec![
                "grm",
                "--data",
                &data,
                "matrix",
                "--species",
                SLUG,
                "--disk-sparse",
                "--block-width",
                "64",
            ];
            args.extend_from_slice(extra);
            Cli::try_parse_from(args).unwrap()
        };
        let species = layout.species_dir(SLUG);
        let entries = || {
            let mut names: Vec<String> = std::fs::read_dir(&species)
                .unwrap()
                .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
                .collect();
            names.sort();
            names
        };
        // The catalog stops loading, as when its link target moves. Stock
        // `grm count` refuses; so does the sparse matrix, before it writes.
        std::fs::remove_file(layout.catalog_dir().join("AMR_CDS.fa")).unwrap();
        let count = Cli::try_parse_from(["grm", "--data", &data, "count", "--species", SLUG]);
        assert!(run(count.unwrap()).is_err());
        let err = run(parse(&[])).unwrap_err();
        assert!(
            format!("{err:#}").contains("--allow-missing-catalog"),
            "{err:#}"
        );
        assert_eq!(entries(), ["genomes.txt"]);
        // As with `grm count --allow-missing-catalog`, the flag counts without
        // gene calls.
        run(parse(&["--allow-missing-catalog"])).unwrap();
        let counted = grm::species::load_counted(&layout, SLUG).unwrap();
        assert!(counted.genomes.iter().all(|g| g.catalog_version.is_empty()));
        assert!(
            Cli::try_parse_from([
                "grm",
                "matrix",
                "--species",
                SLUG,
                "--allow-missing-catalog"
            ])
            .is_err()
        );

        // Ksets counted with the catalog are never deleted for a count
        // without it, flag or no flag.
        let other = tempfile::tempdir().unwrap();
        let layout = fixture(other.path());
        count_to_matrix(&layout, SLUG, PIPELINE_K).unwrap();
        let ksets = layout.kset_dir(SLUG);
        let kept = std::fs::read_dir(&ksets).unwrap().count();
        let before = std::fs::read(layout.species_dir(SLUG).join("counted.json")).unwrap();
        std::fs::remove_file(layout.catalog_dir().join("AMR_CDS.fa")).unwrap();
        let data = layout.root.to_str().unwrap();
        for extra in [&[][..], &["--allow-missing-catalog"]] {
            let mut args = vec![
                "grm",
                "--data",
                data,
                "matrix",
                "--species",
                SLUG,
                "--disk-sparse",
                "--block-width",
                "64",
            ];
            args.extend_from_slice(extra);
            assert!(run(Cli::try_parse_from(args).unwrap()).is_err());
            assert_eq!(std::fs::read_dir(&ksets).unwrap().count(), kept);
            assert_eq!(
                std::fs::read(layout.species_dir(SLUG).join("counted.json")).unwrap(),
                before
            );
            assert!(!layout.species_dir(SLUG).join("matrix-partials").exists());
        }
    }

    #[test]
    fn curate_checks_the_class_minimum_before_reading_input() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let folds = grm::learn::eval::EvalConfig::default().folds;
        // The data root is empty, so only a guard that runs first can name
        // the class minimum.
        let below = run_curate(&layout, 2000, folds - 1, None).unwrap_err();
        let floor = format!("--min-class {} is below {folds}:", folds - 1);
        assert!(below.to_string().starts_with(&floor), "{below:#}");
        let at = run_curate(&layout, 2000, folds, None).unwrap_err();
        assert!(
            format!("{at:#}").contains("bvbrc/genome_amr.jsonl"),
            "{at:#}"
        );
    }

    /// Sixty genomes on a shared core for one fixture dataset. The 30
    /// resistant genomes carry block A and lack block B; of the susceptible
    /// ones, 15 carry both and 15 neither. Every odd genome carries A
    /// reverse-complemented, and eight 100-base blocks come and go at random.
    /// Annotation reads a cached empty feature list, so nothing is fetched.
    fn replay_fixture(root: &Path) -> (Layout, Vec<String>) {
        let layout = fixture(root);
        let mut rng = ChaCha8Rng::seed_from_u64(29);
        let mut random = |n: usize| -> String {
            (0..n)
                .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
                .collect()
        };
        let (core, a, b) = (random(3000), random(200), random(200));
        let noise: Vec<String> = (0..8).map(|_| random(100)).collect();
        let a_reverse: String = a
            .bytes()
            .rev()
            .map(|c| match c {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'A',
            })
            .collect();
        let mut draw = ChaCha8Rng::seed_from_u64(31);
        let ids: Vec<String> = (0..60).map(|i| format!("g{i}")).collect();
        let mut phenotypes = Vec::new();
        for (i, id) in ids.iter().enumerate() {
            let mut seq = core.clone();
            let (carries_a, carries_b) = (i < 45, (30..45).contains(&i));
            if carries_a {
                seq += "N";
                seq += if i % 2 == 1 { &a_reverse } else { &a };
            }
            if carries_b {
                seq += "N";
                seq += &b;
            }
            for block in &noise {
                if draw.random_bool(0.5) {
                    seq += "N";
                    seq += block;
                }
            }
            let path = bvbrc::fasta_path(&layout.fasta_dir(), id);
            std::fs::write(path, format!(">c\n{seq}\n")).unwrap();
            let features = layout.features_dir().join(format!("{id}.json"));
            ensure_parent(&features).unwrap();
            std::fs::write(features, "[]").unwrap();
            let call = if i < 30 {
                curate::Call::R
            } else {
                curate::Call::S
            };
            phenotypes.push(curate::Phenotype {
                genome_id: id.clone(),
                species: "Fixture species".into(),
                antibiotic: "fixturemycin".into(),
                reported: Some(call),
                conflict: false,
                mic: None,
                mic_spread: 0,
                label: Some(call),
                label_from_mic: false,
                methods: vec![],
                standards: vec![],
                n_records: 1,
                public_mic_call: None,
                public_mic_atu: None,
                public_mic_status: None,
            });
        }
        let names: Vec<&str> = ids.iter().map(String::as_str).collect();
        write_genome_list(&layout, &names);
        let spec = curate::DatasetSpec {
            id: format!("{SLUG}__fixturemycin"),
            species: "Fixture species".into(),
            species_slug: SLUG.into(),
            antibiotic: "fixturemycin".into(),
            drug_class: "fixture class".into(),
            n_resistant: 30,
            n_susceptible: 30,
            n_intermediate: 0,
            n_with_mic: 0,
            n_labels_from_mic: 0,
            breakpoint: None,
            min_class: 25,
            selection: None,
        };
        std::fs::write(
            layout.curated().join("datasets.json"),
            serde_json::to_vec(&[spec]).unwrap(),
        )
        .unwrap();
        let lines: Vec<String> = phenotypes
            .iter()
            .map(|p| serde_json::to_string(p).unwrap())
            .collect();
        std::fs::write(
            layout.curated().join("phenotypes.jsonl"),
            lines.join("\n") + "\n",
        )
        .unwrap();
        (layout, ids)
    }

    /// `grm learn --fold-file` passes `--screened-features` on: the result
    /// records the value the command was given. The fold file repeats the
    /// random split the fixture's own report drew, so it is a fair partition.
    #[test]
    fn learn_with_a_fold_file_screens_as_many_features_as_it_is_told() {
        let dir = tempfile::tempdir().unwrap();
        let (layout, _) = replay_fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let grm = |args: &[&str]| {
            let all = [&["grm", "--data", data][..], args].concat();
            run(Cli::try_parse_from(all).unwrap())
        };
        grm(&["count", "--species", SLUG]).unwrap();
        grm(&["structure", "--species", SLUG]).unwrap();
        grm(&["matrix", "--species", SLUG]).unwrap();
        grm(&["learn", "--species", SLUG]).unwrap();
        let report: serde_json::Value = serde_json::from_slice(
            &std::fs::read(
                layout
                    .results_dir(SLUG)
                    .join(format!("{SLUG}__fixturemycin.json")),
            )
            .unwrap(),
        )
        .unwrap();
        let random = &report["splits"][0];
        assert_eq!(random["scheme"], "random");
        let mut test = vec![Vec::new(); random["folds"].as_u64().unwrap() as usize];
        for (sample, fold) in report["samples"]
            .as_array()
            .unwrap()
            .iter()
            .zip(random["test_fold"].as_array().unwrap())
        {
            test[fold.as_u64().unwrap() as usize].push(sample["id"].clone());
        }
        let file = dir.path().join("folds.json");
        let text = serde_json::json!({
            "format": "grm-fold-file-v1",
            "dataset": format!("{SLUG}__fixturemycin"),
            "scheme": "own-random",
            "test": test,
            "train": [],
            "unused": [],
        });
        std::fs::write(&file, serde_json::to_vec(&text).unwrap()).unwrap();
        let out = dir.path().join("fold-out");
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            file.to_str().unwrap(),
            "--fold-out",
            out.to_str().unwrap(),
            "--screened-features",
            "7",
        ])
        .unwrap();
        let result: serde_json::Value = serde_json::from_slice(
            &std::fs::read(out.join(format!("{SLUG}__fixturemycin.own-random.json"))).unwrap(),
        )
        .unwrap();
        assert_eq!(result["eval_config"]["screened_features"], 7);
        assert_eq!(result["counts"]["tested"], 60);
    }

    /// `grm learn --exp-tie-rule exact` through the command's own path. At
    /// the release's seeds it would write to results/, so it stops before
    /// any fit and names --exp-tie-out; naming results/ itself stops it too.
    /// With another folder the report lands there and records the rule the
    /// fits ran under, and results/ is not written. A run without the flag
    /// still writes results/ with no tie rule recorded.
    #[test]
    fn an_exact_learn_refuses_results_and_writes_the_rule_to_the_folder_it_names() {
        let dir = tempfile::tempdir().unwrap();
        let (layout, _) = replay_fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let grm = |args: &[&str]| {
            let all = [&["grm", "--data", data][..], args].concat();
            run(Cli::try_parse_from(all).unwrap()).map_err(|e| format!("{e:#}"))
        };
        grm(&["count", "--species", SLUG]).unwrap();
        grm(&["structure", "--species", SLUG]).unwrap();
        grm(&["matrix", "--species", SLUG]).unwrap();
        let file = format!("{SLUG}__fixturemycin.json");
        let results = layout.results_dir(SLUG);
        let exact = ["learn", "--species", SLUG, "--exp-tie-rule", "exact"];
        let err = grm(&exact).unwrap_err();
        assert_eq!(
            err,
            format!(
                "--exp-tie-rule exact would write {SLUG}'s reports to {}, the folder production reports are written to and `grm report` indexes; name another folder with --exp-tie-out DIR",
                results.display()
            )
        );
        assert!(!results.exists());
        // results/ is not made yet, and another spelling of it is refused all
        // the same: through a folder that is missing, and through a link.
        let species = layout.species_dir(SLUG);
        let mut spellings = vec![species.join("missing").join("..").join("results")];
        #[cfg(unix)]
        {
            let link = dir.path().join("link");
            std::os::unix::fs::symlink(&species, &link).unwrap();
            spellings.push(link.join("results"));
        }
        for spelling in spellings {
            let named = [&exact[..], &["--exp-tie-out", spelling.to_str().unwrap()]].concat();
            assert!(grm(&named).unwrap_err().contains("--exp-tie-out DIR"));
            assert!(!results.exists() && !species.join("missing").exists());
        }
        std::fs::create_dir_all(&results).unwrap();
        let named = [&exact[..], &["--exp-tie-out", results.to_str().unwrap()]].concat();
        assert!(grm(&named).unwrap_err().contains("--exp-tie-out DIR"));
        let out = dir.path().join("exact");
        let named = [&exact[..], &["--exp-tie-out", out.to_str().unwrap()]].concat();
        grm(&named).unwrap();
        let read = |p: std::path::PathBuf| -> serde_json::Value {
            serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap()
        };
        assert_eq!(read(out.join(&file))["eval_config"]["tie_rule"], "exact");
        assert!(!results.join(&file).exists());
        grm(&["learn", "--species", SLUG]).unwrap();
        let production = read(results.join(&file));
        assert!(production["eval_config"].get("tie_rule").is_none());
        assert_ne!(
            production["input_fingerprint"],
            read(out.join(&file))["input_fingerprint"]
        );
    }

    /// `--exp-tie-out` may name a folder outside the data root.
    #[test]
    fn an_exact_learn_writes_to_a_folder_outside_the_data_root() {
        let dir = tempfile::tempdir().unwrap();
        let elsewhere = tempfile::tempdir().unwrap();
        replay_fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let grm = |args: &[&str]| {
            let all = [&["grm", "--data", data][..], args].concat();
            run(Cli::try_parse_from(all).unwrap()).map_err(|e| format!("{e:#}"))
        };
        grm(&["count", "--species", SLUG]).unwrap();
        grm(&["structure", "--species", SLUG]).unwrap();
        grm(&["matrix", "--species", SLUG]).unwrap();
        let out = elsewhere.path().join("exact");
        let exact = ["learn", "--species", SLUG, "--exp-tie-rule", "exact"];
        grm(&[&exact[..], &["--exp-tie-out", out.to_str().unwrap()]].concat()).unwrap();
        assert!(out.join(format!("{SLUG}__fixturemycin.json")).exists());
    }

    /// From the review of pull request 128: with a relative --data and
    /// results/ not yet made, an absolute --exp-tie-out naming results/
    /// passed the guard, since the two spellings differ and neither folder
    /// could be resolved. The guard now compares the folders themselves.
    #[test]
    fn an_exact_learn_refuses_results_under_another_spelling_before_it_exists() {
        let layout = Layout::new("no-such-data-root");
        let cfg = grm::learn::eval::EvalConfig {
            tie_rule: grm::learn::tie::TieRule::Exact,
            seed: 7,
            ..Default::default()
        };
        let results = std::env::current_dir()
            .unwrap()
            .join(layout.results_dir(SLUG));
        assert!(!results.exists());
        let refused = |out: &Path| refuse_exact_in_results(&layout, SLUG, &cfg, Some(out)).is_err();
        assert!(refused(&results));
        assert!(refused(&results.join("..").join("results")));
        assert!(refused(&layout.results_dir(SLUG)));
        assert!(!refused(&results.with_file_name("exact")));
        // At a seed of its own the run writes to draws/, which the guard
        // lets through with no folder named.
        refuse_exact_in_results(&layout, SLUG, &cfg, None).unwrap();
    }

    /// The acceptance check of docs/prediction-contract.md: `grm predict`,
    /// from the report `grm learn` wrote and each cohort genome's FASTA,
    /// gives every feature the genome's bit in the report and every genome
    /// the final model's fitted call, for the SCM, CART and lasso.
    #[test]
    fn predict_replays_the_final_models_on_their_own_cohort() {
        let dir = tempfile::tempdir().unwrap();
        let (layout, ids) = replay_fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let grm = |args: &[&str]| {
            let all = [&["grm", "--data", data][..], args].concat();
            run(Cli::try_parse_from(all).unwrap())
        };
        grm(&["count", "--species", SLUG]).unwrap();
        grm(&["structure", "--species", SLUG]).unwrap();
        grm(&["matrix", "--species", SLUG]).unwrap();
        grm(&["learn", "--species", SLUG]).unwrap();
        let report_path = layout
            .results_dir(SLUG)
            .join(format!("{SLUG}__fixturemycin.json"));
        let report: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&report_path).unwrap()).unwrap();
        let samples: Vec<String> = report["samples"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s["id"].as_str().unwrap().to_string())
            .collect();
        assert_eq!(samples.len(), ids.len());

        let fasta: Vec<String> = samples
            .iter()
            .map(|id| {
                let path = bvbrc::fasta_path(&layout.fasta_dir(), id);
                path.to_str().unwrap().to_string()
            })
            .collect();
        let out = dir.path().join("predictions.jsonl");
        let matrix_dir = layout.matrix_dir(SLUG);
        grm(&[
            "predict",
            "--report",
            report_path.to_str().unwrap(),
            "--fasta",
            &fasta.join(","),
            "--matrix",
            matrix_dir.to_str().unwrap(),
            "--learners",
            "scm,cart,lasso",
            "--out",
            out.to_str().unwrap(),
        ])
        .unwrap();
        let rows: Vec<serde_json::Value> = std::fs::read_to_string(&out)
            .unwrap()
            .lines()
            .map(|l| serde_json::from_str(l).unwrap())
            .collect();
        assert_eq!(rows.len(), 3 * samples.len());

        // The final models as `learn` fitted them, on the dataset matrix
        // they were fitted on.
        let matrix = FeatureMatrix::load(&matrix_dir).unwrap();
        let columns: Vec<usize> = samples
            .iter()
            .map(|id| matrix.summary.genomes.iter().position(|g| g == id).unwrap())
            .collect();
        let resistant: Vec<bool> = report["samples"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s["resistant"].as_bool().unwrap())
            .collect();
        let min_support = report["counts"]["min_support"].as_u64().unwrap() as u32;
        let ds = grm::matrix::Dataset::project(&matrix, columns, &resistant, min_support);
        let models = &report["models"];
        let scm: grm::learn::scm::ScmModel = serde_json::from_value(models["scm"].clone()).unwrap();
        let cart: grm::learn::tree::Tree = serde_json::from_value(models["cart"].clone()).unwrap();
        let depth = models["cart_depth"].as_u64().unwrap() as u32;
        let lasso: grm::learn::lasso::LassoModel =
            serde_json::from_value(models["lasso"].clone()).unwrap();
        let fitted_scm = scm.predict(&ds.x);
        let fitted_cart = cart.predict(&ds.x, depth);
        let fitted_lasso = lasso.predict_proba(&ds.x);
        // The fixture's models use presence and absence terms, and the
        // lasso is listed in full.
        let presence: BTreeSet<bool> = scm.rules.iter().map(|r| r.presence).collect();
        assert_eq!(presence, BTreeSet::from([false, true]), "{:?}", scm.rules);
        assert!(cart.nodes.iter().any(|n| n.split.is_some()));
        assert!(!lasso.coef.is_empty());

        let call = |r: bool| if r { "resistant" } else { "susceptible" };
        let mut found: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
        for (i, id) in samples.iter().enumerate() {
            let of = |learner: &str| {
                rows.iter()
                    .find(|r| r["genome"] == id.as_str() && r["learner"] == learner)
                    .unwrap()
            };
            let (s, c, l) = (of("scm"), of("cart"), of("lasso"));
            assert_eq!(s["call"], call(fitted_scm.contains(i)), "{id}");
            assert_eq!(s["call"], call(resistant[i]), "{id}");
            assert_eq!(c["score"].as_f64().unwrap(), fitted_cart[i], "{id}");
            assert_eq!(c["call"], call(fitted_cart[i] >= 0.5), "{id}");
            assert_eq!(l["score"].as_f64().unwrap(), fitted_lasso[i], "{id}");
            assert_eq!(l["call"], call(fitted_lasso[i] >= 0.5), "{id}");
            for row in [s, c, l] {
                assert_eq!(row["partial_features"], 0, "{id}");
                for f in row["features"].as_array().unwrap() {
                    let carried = f["kmers_found"].as_u64().unwrap();
                    let all = f["n_kmers"].as_u64().unwrap();
                    let present = f["found"].as_bool().unwrap();
                    assert_eq!(carried, if present { all } else { 0 }, "{id}: {f}");
                    let list = found.entry(f["feature"].as_u64().unwrap()).or_default();
                    if present && list.last() != Some(&i) {
                        list.push(i);
                    }
                }
            }
        }
        // Each model feature's values over the cohort are its published bits.
        let published: BTreeMap<u64, &str> = report["features"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| (f["feature"].as_u64().unwrap(), f["bits"].as_str().unwrap()))
            .collect();
        for (feature, carriers) in &found {
            let bits = grm::bits::Bits::from_indices(samples.len(), carriers.iter().copied());
            assert_eq!(
                grm::analysis::base64(bits.words()),
                published[feature],
                "feature {feature}"
            );
        }
        // A published k-mer reads on one strand of its reference contig, and
        // some carriers hold only the other: the presence feature on A.
        let a = scm.rules.iter().find(|r| r.presence).unwrap().feature as u64;
        let kmer = rows[0]["features"]
            .as_array()
            .unwrap()
            .iter()
            .find(|f| f["feature"] == a)
            .unwrap()["kmer"]
            .as_str()
            .unwrap()
            .to_string();
        let mut strands = BTreeSet::new();
        for &i in &found[&a] {
            let path = bvbrc::fasta_path(&layout.fasta_dir(), &samples[i]);
            let text = String::from_utf8(std::fs::read(path).unwrap()).unwrap();
            strands.insert(text.contains(&kmer));
        }
        assert_eq!(strands, BTreeSet::from([false, true]));
    }

    const EXPORT_SLUG: &str = "escherichia_coli";
    const MEROPENEM: &str = "escherichia_coli__meropenem";
    const CIPROFLOXACIN: &str = "escherichia_coli__ciprofloxacin";

    /// A synthetic species for `grm export`, curated and built as
    /// `grm curate` and the pipeline's count, structure and matrix leave it.
    /// Its 60 genomes ("562.400" to "562.459") sit in 20 lineages of three,
    /// each lineage with its own copy of one random core, 2% of its bases
    /// drawn again. Each genome also carries short random blocks, each on its
    /// own contig, so each block is one matrix row for the genomes that hold it:
    /// - 24 blocks in three genomes each, the datasets' support floor, so an
    ///   outer fold that holds out one of the three leaves the block in two
    ///   training genomes;
    /// - 12 blocks in one set of eight genomes and one other genome each,
    ///   which differ from each other only on that genome;
    /// - 40 blocks in random sets.
    ///
    /// Genome 2 is a copy of genome 1, and genome 5 of genome 4: two
    /// k-mer-identical duplicate groups. Meropenem calls one genome of each
    /// lineage resistant (20 of 60), ciprofloxacin every fourth (15 of 60).
    fn export_fixture(root: &Path) -> Layout {
        let layout = Layout::new(root);
        let mut rng = ChaCha8Rng::seed_from_u64(21);
        let random = |rng: &mut ChaCha8Rng, n: usize| -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[rng.random_range(0..4)]).collect()
        };
        let n = 60;
        let core = random(&mut rng, 6000);
        let lineage_cores: Vec<Vec<u8>> = (0..n / 3)
            .map(|_| {
                core.iter()
                    .map(|&b| {
                        if rng.random_bool(0.02) {
                            b"ACGT"[rng.random_range(0..4)]
                        } else {
                            b
                        }
                    })
                    .collect()
            })
            .collect();
        let copy_of = |g: usize| match g {
            2 => 1,
            5 => 4,
            g => g,
        };
        let units: Vec<usize> = (0..n).filter(|&g| copy_of(g) == g).collect();
        // Genomes with no copy, so a block they alone carry keeps its count.
        let single: Vec<usize> = units
            .iter()
            .copied()
            .filter(|&g| g != 1 && g != 4)
            .collect();
        let mut holders: Vec<Vec<usize>> = Vec::new();
        for _ in 0..24 {
            let mut set = BTreeSet::new();
            while set.len() < 3 {
                set.insert(single[rng.random_range(0..single.len())]);
            }
            holders.push(set.into_iter().collect());
        }
        let shared: Vec<usize> = (1..=8).map(|i| 6 * i).collect();
        for &extra in single.iter().filter(|g| !shared.contains(g)).take(12) {
            holders.push(shared.iter().copied().chain([extra]).collect());
        }
        for _ in 0..40 {
            holders.push(
                units
                    .iter()
                    .copied()
                    .filter(|_| rng.random_bool(0.4))
                    .collect(),
            );
        }
        let blocks: Vec<Vec<u8>> = holders.iter().map(|_| random(&mut rng, 80)).collect();
        std::fs::create_dir_all(layout.fasta_dir()).unwrap();
        std::fs::create_dir_all(root.join("bvbrc")).unwrap();
        let (mut amr, mut meta) = (String::new(), String::new());
        for g in 0..n {
            let id = format!("562.{}", 400 + g);
            let unit = copy_of(g);
            let mut fasta = b">core\n".to_vec();
            fasta.extend(&lineage_cores[unit / 3]);
            for (j, (set, block)) in holders.iter().zip(&blocks).enumerate() {
                if set.contains(&unit) {
                    fasta.extend(format!("\n>b{j}\n").into_bytes());
                    fasta.extend(block);
                }
            }
            fasta.push(b'\n');
            std::fs::write(bvbrc::fasta_path(&layout.fasta_dir(), &id), fasta).unwrap();
            for (antibiotic, resistant) in
                [("meropenem", g % 3 == 0), ("ciprofloxacin", g % 4 == 0)]
            {
                let call = if resistant {
                    "Resistant"
                } else {
                    "Susceptible"
                };
                let record = serde_json::json!({
                    "genome_id": id, "antibiotic": antibiotic, "resistant_phenotype": call,
                    "laboratory_typing_method": "Broth dilution",
                });
                amr += &format!("{record}\n");
            }
            let genome = serde_json::json!({
                "genome_id": id, "species": "Escherichia coli", "genome_length": "6000",
            });
            meta += &format!("{genome}\n");
        }
        std::fs::write(layout.amr(), amr).unwrap();
        std::fs::write(layout.genomes(), meta).unwrap();
        run_curate(&layout, 100, 5, None).unwrap();
        count_to_matrix(&layout, EXPORT_SLUG, PIPELINE_K).unwrap();
        layout
    }

    /// `grm --data <root> export --species escherichia_coli --out <out>`
    /// followed by `args`, with an error as `{:#}` prints it.
    fn run_export(root: &Path, out: &Path, args: &[&str]) -> Result<(), String> {
        let (data, out) = (root.to_str().unwrap(), out.to_str().unwrap());
        let base = [
            "grm",
            "--data",
            data,
            "export",
            "--species",
            EXPORT_SLUG,
            "--out",
            out,
        ];
        let cli = Cli::try_parse_from(base.iter().chain(args)).unwrap();
        run(cli).map_err(|e| format!("{e:#}"))
    }

    /// The bytes of a dataset directory's two files.
    fn export_files(dir: &Path) -> [Vec<u8>; 2] {
        ["matrix.bin", "dataset.json"].map(|f| std::fs::read(dir.join(f)).unwrap())
    }

    /// Candidate rows of a `matrix.bin` on the training samples, counted
    /// apart from `learn::training_candidates`: the distinct training
    /// patterns whose training support lies in [floor, |train| - floor].
    fn candidates_in(bytes: &[u8], words: usize, train: &[bool], floor: usize) -> usize {
        let n_train = train.iter().filter(|&&t| t).count();
        let rows = bytes.len() / (words * 8);
        let mut seen = std::collections::HashSet::new();
        for r in 0..rows {
            let pattern: Vec<bool> = (0..train.len())
                .filter(|&c| train[c])
                .map(|c| {
                    let w = (r * words + c / 64) * 8;
                    let word = u64::from_le_bytes(bytes[w..w + 8].try_into().unwrap());
                    (word >> (c % 64)) & 1 == 1
                })
                .collect();
            let support = pattern.iter().filter(|&&b| b).count();
            if support >= floor && support + floor <= n_train {
                seen.insert(pattern);
            }
        }
        seen.len()
    }

    /// `grm export` on a synthetic species, read back from the files it
    /// wrote, against what `grm learn` reads and evaluates for the same
    /// dataset at a non-default `--screened-features`: the evaluation
    /// revision, the input fingerprint, the cohort, the matrix, the outer
    /// folds `evaluate` scores with the duplicate groups, and per outer fold
    /// the training samples and the candidate rows at the dataset's own
    /// support floor.
    #[test]
    fn export_files_hold_what_learn_evaluates_on_a_synthetic_species() {
        use grm::learn::eval::EvalConfig;
        let dir = tempfile::tempdir().unwrap();
        let layout = export_fixture(dir.path());
        let out = dir.path().join("export");
        let cfg = EvalConfig {
            screened_features: 7,
            ..Default::default()
        };
        let only = ["meropenem".to_string()];
        let done =
            grm::export::export_species(&layout, EXPORT_SLUG, &only, &out, &cfg, false).unwrap();
        assert_eq!(done.len(), 1);
        assert_eq!((done[0].id.as_str(), done[0].replaced), (MEROPENEM, false));
        let [bytes, json] = export_files(&out.join(MEROPENEM));
        let d: serde_json::Value = serde_json::from_slice(&json).unwrap();

        let (input, catalog) = grm::analysis::load_inputs(&layout, EXPORT_SLUG).unwrap();
        let spec = input.datasets.iter().find(|s| s.id == MEROPENEM).unwrap();
        let e = grm::analysis::arm_inputs(&input, spec).unwrap().unwrap();
        assert_eq!(d["format"], grm::export::EXPORT_FORMAT);
        assert_eq!(d["evaluation_revision"], grm::analysis::EVALUATION_REVISION);
        // The fingerprint `grm learn` computes at this budget, which differs
        // from the default budget's.
        let digest = grm::analysis::species_digest(&input);
        let fingerprint = |cfg: &EvalConfig| {
            grm::analysis::dataset_fingerprint(&input, spec, catalog.as_ref(), cfg, digest)
        };
        assert_eq!(d["input_fingerprint"], fingerprint(&cfg));
        assert_ne!(fingerprint(&cfg), fingerprint(&EvalConfig::default()));
        assert_eq!(d["screened_features"], 7);

        let n = e.sample_ids.len();
        assert_eq!(n, 60);
        assert_eq!(d["samples"], serde_json::json!(e.sample_ids));
        let resistant: Vec<bool> = (0..n).map(|i| e.y.contains(i)).collect();
        assert_eq!(d["resistant"], serde_json::json!(resistant));
        assert_eq!(d["lineage"], serde_json::json!(e.lineage));
        let groups: BTreeSet<BTreeSet<&str>> = e
            .duplicates
            .iter()
            .map(|g| g.iter().map(|&i| e.sample_ids[i].as_str()).collect())
            .collect();
        let want = [["562.401", "562.402"], ["562.404", "562.405"]];
        assert_eq!(groups, want.map(BTreeSet::from).into());
        assert_eq!(d["duplicates"], serde_json::json!(e.duplicates));
        assert_eq!(e.min_support, 3);
        assert_eq!(d["min_support"], 3);
        assert_eq!(bytes, grm::export::matrix_bytes(&e.x));
        assert_eq!(
            (d["rows"].as_u64(), d["cols"].as_u64(), d["words"].as_u64()),
            (
                Some(e.x.rows as u64),
                Some(n as u64),
                Some(e.x.words as u64)
            )
        );

        let scored = grm::learn::eval::evaluate(
            MEROPENEM,
            &e.x,
            &e.y,
            &e.lineage,
            &e.duplicates,
            e.min_support,
            None,
            &cfg,
        )
        .unwrap();
        let splits = d["splits"].as_array().unwrap();
        assert_eq!(splits.len(), scored.splits.len());
        let (mut below_floor, mut on_test_samples, mut folds) = (false, false, 0);
        for (split, s) in splits.iter().zip(&scored.splits) {
            let plan = &split["plan"];
            assert_eq!(plan["scheme"], s.scheme.as_str());
            assert!(plan["unavailable_reason"].is_null(), "{}", s.scheme);
            assert!(s.unavailable_reason.is_none(), "{}", s.scheme);
            let outer: Vec<usize> = serde_json::from_value(plan["outer"].clone()).unwrap();
            assert_eq!(outer, s.test_fold, "{} outer folds", s.scheme);
            for g in &e.duplicates {
                assert!(
                    g.iter().all(|&i| outer[i] == outer[g[0]]),
                    "{} {g:?}",
                    s.scheme
                );
            }
            let screens = split["screens"].as_array().unwrap();
            assert_eq!(screens.len(), cfg.folds);
            for (f, screen) in screens.iter().enumerate() {
                assert_eq!(screen["fold"], f);
                let train: Vec<bool> = outer.iter().map(|&o| o != f).collect();
                let mask = grm::bits::Bits::from_indices(n, (0..n).filter(|&i| train[i]));
                assert_eq!(screen["n_train"], train.iter().filter(|&&t| t).count());
                let (cx, rows) = grm::learn::training_candidates(&e.x, &mask, e.min_support);
                let candidates = candidates_in(&bytes, e.x.words, &train, 3);
                assert_eq!(screen["n_candidates"], cx.rows, "{} fold {f}", s.scheme);
                assert_eq!(screen["n_candidates"], candidates, "{} fold {f}", s.scheme);
                let want: Vec<u32> = grm::learn::screen(&cx, &e.y, &mask, 7)
                    .into_iter()
                    .map(|r| rows[r as usize])
                    .collect();
                assert_eq!(screen["screened_rows"], serde_json::json!(want));
                // The fixture is one where a floor of 2, or candidates taken
                // on every sample, give other counts.
                below_floor |= candidates_in(&bytes, e.x.words, &train, 2) != candidates;
                on_test_samples |= candidates_in(&bytes, e.x.words, &[true; 60], 3) != candidates;
                folds += 1;
            }
        }
        assert_eq!(folds, 2 * cfg.folds);
        assert!(below_floor && on_test_samples);
    }

    /// The sha256 of each file `grm export` with no flag wrote on the
    /// export fixture, every dataset, at main `0d987ba`, before `--seed`
    /// (a test printed them there, run twice with equal output).
    const EXPORT_BYTES_BEFORE_SEED: [(&str, &str, &str); 4] = [
        (
            CIPROFLOXACIN,
            "dataset.json",
            "9de25c67a56c32a6052a81c3fee0584b139f7b9b3bc4027c494b58a135a5b47f",
        ),
        (
            CIPROFLOXACIN,
            "matrix.bin",
            "a200a9fce314efc05f41201bfed498d401a58213c8d7eb84115c59d0d57ef0e0",
        ),
        (
            MEROPENEM,
            "dataset.json",
            "84fd1f48250c9fd26cdb32ff5606455712963ea10356a53605b630ac4a6ff1c5",
        ),
        (
            MEROPENEM,
            "matrix.bin",
            "a200a9fce314efc05f41201bfed498d401a58213c8d7eb84115c59d0d57ef0e0",
        ),
    ];

    fn sha256_hex(bytes: &[u8]) -> String {
        let digest = ring::digest::digest(&ring::digest::SHA256, bytes);
        digest.as_ref().iter().map(|b| format!("{b:02x}")).collect()
    }

    /// Every file under an export directory, as dataset id and file name.
    fn export_listing(out: &Path) -> Vec<(String, String)> {
        let names = |d: &Path| -> Vec<String> {
            let mut v: Vec<String> = std::fs::read_dir(d)
                .unwrap()
                .map(|e| e.unwrap().file_name().into_string().unwrap())
                .collect();
            v.sort();
            v
        };
        let mut all = Vec::new();
        for id in names(out) {
            for f in names(&out.join(&id)) {
                all.push((id.clone(), f));
            }
        }
        all
    }

    /// `grm export` with no `--seed` writes, file by file, the bytes it
    /// wrote before the flag, and nothing else; `--seed 42` writes the
    /// same bytes.
    #[test]
    fn export_without_a_seed_writes_the_bytes_it_wrote_before_the_flag() {
        let dir = tempfile::tempdir().unwrap();
        export_fixture(dir.path());
        let (plain, at42) = (dir.path().join("plain"), dir.path().join("at42"));
        run_export(dir.path(), &plain, &[]).unwrap();
        run_export(dir.path(), &at42, &["--seed", "42"]).unwrap();
        let want: Vec<(String, String)> = EXPORT_BYTES_BEFORE_SEED
            .iter()
            .map(|(id, f, _)| (id.to_string(), f.to_string()))
            .collect();
        assert_eq!(export_listing(&plain), want);
        assert_eq!(export_listing(&at42), want);
        for (id, f, sha) in EXPORT_BYTES_BEFORE_SEED {
            let bytes = std::fs::read(plain.join(id).join(f)).unwrap();
            assert_eq!(sha256_hex(&bytes), sha, "{id}/{f}");
            assert_eq!(
                std::fs::read(at42.join(id).join(f)).unwrap(),
                bytes,
                "{id}/{f}"
            );
        }
    }

    /// Every object key path of a JSON value, arrays read through.
    fn json_keys(v: &serde_json::Value, at: &str, keys: &mut BTreeSet<String>) {
        match v {
            serde_json::Value::Object(m) => {
                for (k, x) in m {
                    let path = format!("{at}/{k}");
                    keys.insert(path.clone());
                    json_keys(x, &path, keys);
                }
            }
            serde_json::Value::Array(a) => a
                .iter()
                .for_each(|x| json_keys(x, &format!("{at}[]"), keys)),
            _ => {}
        }
    }

    /// `grm export --seed 43` writes the fold plans `grm learn --seed 43`
    /// scores, fold by fold: the outer folds `evaluate` scores at that
    /// seed, and each outer fold's training count, candidates and screened
    /// rows on them. The matrix is seed 42's, the plans are not, the
    /// fingerprint is `grm learn --seed 43`'s, and no key is added.
    #[test]
    fn export_at_a_seed_writes_the_plans_learn_scores_at_that_seed() {
        let dir = tempfile::tempdir().unwrap();
        let layout = export_fixture(dir.path());
        let (at42, at43) = (dir.path().join("at42"), dir.path().join("at43"));
        run_export(dir.path(), &at42, &["--only", "meropenem"]).unwrap();
        run_export(dir.path(), &at43, &["--only", "meropenem", "--seed", "43"]).unwrap();
        let [bytes42, json42] = export_files(&at42.join(MEROPENEM));
        let [bytes, json] = export_files(&at43.join(MEROPENEM));
        assert_eq!(bytes, bytes42);
        let d: serde_json::Value = serde_json::from_slice(&json).unwrap();
        let d42: serde_json::Value = serde_json::from_slice(&json42).unwrap();
        let (mut keys, mut keys42) = (BTreeSet::new(), BTreeSet::new());
        json_keys(&d, "", &mut keys);
        json_keys(&d42, "", &mut keys42);
        assert_eq!(keys, keys42);
        assert_eq!(
            (d["seed"].as_u64(), d42["seed"].as_u64()),
            (Some(43), Some(42))
        );

        // The configuration `grm learn --seed 43` evaluates with.
        let Command::Learn {
            screened_features,
            seed,
            learner_seed,
            exp_tie_rule,
            ..
        } = Cli::try_parse_from(["grm", "learn", "--species", EXPORT_SLUG, "--seed", "43"])
            .unwrap()
            .command
        else {
            panic!("parsed another command");
        };
        let cfg = learn_config(screened_features, seed, learner_seed, exp_tie_rule.into());
        assert_eq!(cfg.seed, 43);
        let (input, catalog) = grm::analysis::load_inputs(&layout, EXPORT_SLUG).unwrap();
        let spec = input.datasets.iter().find(|s| s.id == MEROPENEM).unwrap();
        let e = grm::analysis::arm_inputs(&input, spec).unwrap().unwrap();
        let digest = grm::analysis::species_digest(&input);
        let fingerprint = |cfg: &grm::learn::eval::EvalConfig| {
            grm::analysis::dataset_fingerprint(&input, spec, catalog.as_ref(), cfg, digest)
        };
        assert_eq!(d["input_fingerprint"], fingerprint(&cfg));
        assert_eq!(d42["input_fingerprint"], fingerprint(&Default::default()));
        let scored = grm::learn::eval::evaluate(
            MEROPENEM,
            &e.x,
            &e.y,
            &e.lineage,
            &e.duplicates,
            e.min_support,
            None,
            &cfg,
        )
        .unwrap();
        let n = e.sample_ids.len();
        let (splits, splits42) = (
            d["splits"].as_array().unwrap(),
            d42["splits"].as_array().unwrap(),
        );
        assert_eq!(splits.len(), scored.splits.len());
        let (mut folds, mut moved) = (0, 0);
        for ((split, split42), s) in splits.iter().zip(splits42).zip(&scored.splits) {
            let plan = &split["plan"];
            assert_eq!(plan["scheme"], s.scheme.as_str());
            assert!(plan["unavailable_reason"].is_null(), "{}", s.scheme);
            let outer: Vec<usize> = serde_json::from_value(plan["outer"].clone()).unwrap();
            assert_eq!(outer, s.test_fold, "{} outer folds at seed 43", s.scheme);
            if split42["plan"] != *plan {
                moved += 1;
            }
            for (f, screen) in split["screens"].as_array().unwrap().iter().enumerate() {
                assert_eq!(screen["fold"], f);
                let mask = grm::bits::Bits::from_indices(n, (0..n).filter(|&i| outer[i] != f));
                assert_eq!(screen["n_train"], mask.count());
                let (cx, rows) = grm::learn::training_candidates(&e.x, &mask, e.min_support);
                assert_eq!(screen["n_candidates"], cx.rows, "{} fold {f}", s.scheme);
                let want: Vec<u32> = grm::learn::screen(&cx, &e.y, &mask, cfg.screened_features)
                    .into_iter()
                    .map(|r| rows[r as usize])
                    .collect();
                assert_eq!(
                    screen["screened_rows"],
                    serde_json::json!(want),
                    "{} fold {f}",
                    s.scheme
                );
                folds += 1;
            }
        }
        assert_eq!(folds, 2 * cfg.folds);
        // Both schemes draw other plans at seed 43 on this fixture.
        assert_eq!(moved, 2);
    }

    /// An export stops at a dataset directory that exists, names it and
    /// writes nothing for any dataset; `--force` replaces the two files.
    #[test]
    fn export_stops_at_a_dataset_directory_that_exists_unless_forced() {
        let dir = tempfile::tempdir().unwrap();
        let layout = export_fixture(dir.path());
        let out = dir.path().join("export");
        let (mero, cipro) = (out.join(MEROPENEM), out.join(CIPROFLOXACIN));
        run_export(dir.path(), &out, &["--only", "meropenem"]).unwrap();
        let first = export_files(&mero);
        std::fs::write(mero.join("dataset.json"), "earlier").unwrap();
        std::fs::write(mero.join("notes.txt"), "kept").unwrap();

        let err = run_export(dir.path(), &out, &[]).unwrap_err();
        assert!(err.contains(&mero.display().to_string()), "{err}");
        assert!(err.contains("--force"), "{err}");
        assert!(!cipro.exists(), "a refused export wrote another dataset");
        assert_eq!(
            std::fs::read(mero.join("dataset.json")).unwrap(),
            b"earlier"
        );

        run_export(dir.path(), &out, &["--force"]).unwrap();
        assert_eq!(export_files(&mero), first);
        assert_eq!(std::fs::read(mero.join("notes.txt")).unwrap(), b"kept");
        assert!(cipro.join("dataset.json").exists());
        let cfg = grm::learn::eval::EvalConfig::default();
        let done =
            grm::export::export_species(&layout, EXPORT_SLUG, &[], &out, &cfg, true).unwrap();
        assert_eq!(done.len(), 2);
        assert!(done.iter().all(|d| d.replaced), "{done:?}");
        assert_eq!(export_files(&mero), first);

        // Anything at a dataset's path stops the export before it writes
        // any dataset, a file or a broken link too, whichever dataset's
        // path it is.
        for (n, (id, rest, link)) in [
            (CIPROFLOXACIN, MEROPENEM, false),
            (MEROPENEM, CIPROFLOXACIN, false),
            (CIPROFLOXACIN, MEROPENEM, true),
            (MEROPENEM, CIPROFLOXACIN, true),
        ]
        .into_iter()
        .enumerate()
        {
            let other = dir.path().join(format!("other-{n}"));
            std::fs::create_dir_all(&other).unwrap();
            if link {
                std::os::unix::fs::symlink(dir.path().join("nowhere"), other.join(id)).unwrap();
            } else {
                std::fs::write(other.join(id), "a file").unwrap();
            }
            let err = run_export(dir.path(), &other, &[]).unwrap_err();
            let want = format!(
                "1 dataset directory already exists: {}.",
                other.join(id).display()
            );
            assert!(err.contains(&want), "{id} link {link}: {err}");
            assert!(
                !other.join(rest).exists(),
                "{id} link {link}: {rest} written"
            );
        }
    }

    /// Each file is written under a temporary name and renamed, after the
    /// earlier `dataset.json` is removed and before the new one is renamed
    /// into place: a write that fails names its file and leaves a directory
    /// without `dataset.json`, which the next export without `--force`
    /// refuses.
    #[test]
    fn an_export_that_fails_to_write_names_the_file_and_leaves_no_dataset_json() {
        let dir = tempfile::tempdir().unwrap();
        export_fixture(dir.path());
        let out = dir.path().join("export");
        let mero = out.join(MEROPENEM);
        let args = ["--only", "meropenem", "--force"];
        run_export(dir.path(), &out, &args).unwrap();
        let first = export_files(&mero);
        for blocked in ["matrix.bin.tmp", "dataset.json.tmp"] {
            // A directory at the temporary name makes its write fail.
            std::fs::create_dir(mero.join(blocked)).unwrap();
            let err = run_export(dir.path(), &out, &args).unwrap_err();
            assert!(
                err.contains(&mero.join(blocked).display().to_string()),
                "{err}"
            );
            assert!(
                !mero.join("dataset.json").exists(),
                "{blocked}: dataset.json left"
            );
            assert!(mero.join("matrix.bin").exists());
            std::fs::remove_dir(mero.join(blocked)).unwrap();
        }
        let err = run_export(dir.path(), &out, &["--only", "meropenem"]).unwrap_err();
        assert!(err.contains(&mero.display().to_string()), "{err}");
        run_export(dir.path(), &out, &args).unwrap();
        assert_eq!(export_files(&mero), first);
        let names: BTreeSet<String> = std::fs::read_dir(&mero)
            .unwrap()
            .map(|e| e.unwrap().file_name().into_string().unwrap())
            .collect();
        assert_eq!(
            names,
            BTreeSet::from(["dataset.json".into(), "matrix.bin".into()])
        );
    }

    /// `--only` names that match no dataset of the species stop the export
    /// before it writes anything, and the message lists them.
    #[test]
    fn export_stops_on_an_only_name_that_matches_no_dataset() {
        let dir = tempfile::tempdir().unwrap();
        export_fixture(dir.path());
        let out = dir.path().join("export");
        for (only, unmatched) in [
            ("meropenem,ciprofloxacn", "ciprofloxacn"),
            ("nitrofurantoin", "nitrofurantoin"),
            (
                "klebsiella_oxytoca__meropenem",
                "klebsiella_oxytoca__meropenem",
            ),
            (
                "tetracycline,meropenem,ampicilin",
                "tetracycline, ampicilin",
            ),
        ] {
            let err = run_export(dir.path(), &out, &["--only", only]).unwrap_err();
            let want = format!("--only names no dataset of {EXPORT_SLUG}: {unmatched}.");
            assert!(err.contains(&want), "{only}: {err}");
            assert!(
                err.contains(MEROPENEM) && err.contains(CIPROFLOXACIN),
                "{err}"
            );
            assert!(!out.exists(), "{only}: something was written");
        }
        // An antibiotic and a dataset id both match.
        run_export(
            dir.path(),
            &out,
            &["--only", &format!("meropenem,{CIPROFLOXACIN}")],
        )
        .unwrap();
        assert!(out.join(MEROPENEM).join("dataset.json").exists());
        assert!(out.join(CIPROFLOXACIN).join("dataset.json").exists());
    }

    /// A genomes.txt changed after counting stops the export with the
    /// message `grm learn` gives, before anything is written.
    #[test]
    fn export_stops_as_learn_does_when_genomes_txt_changed_after_counting() {
        let dir = tempfile::tempdir().unwrap();
        let layout = export_fixture(dir.path());
        let path = layout.species_dir(EXPORT_SLUG).join("genomes.txt");
        let mut ids = read_lines(&path).unwrap();
        ids.swap(0, 1);
        std::fs::write(&path, ids.join("\n") + "\n").unwrap();
        let data = dir.path().to_str().unwrap();
        let learn = ["grm", "--data", data, "learn", "--species", EXPORT_SLUG];
        let learn_err = format!(
            "{:#}",
            run(Cli::try_parse_from(learn).unwrap()).unwrap_err()
        );
        let out = dir.path().join("export");
        let err = run_export(dir.path(), &out, &[]).unwrap_err();
        assert_eq!(err, learn_err);
        assert!(
            err.contains("rerun `grm count --species escherichia_coli`"),
            "{err}"
        );
        assert!(!out.exists());
    }

    /// A species without a matrix: the message names the three commands
    /// that build it, and a slug with no species folder is called out too.
    #[test]
    fn export_of_a_species_without_a_matrix_names_the_commands_to_run() {
        let dir = tempfile::tempdir().unwrap();
        let layout = fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let out = dir.path().join("export");
        let export = |slug: &str| {
            let args = ["grm", "--data", data, "export", "--species", slug, "--out"];
            let cli = Cli::try_parse_from(args.iter().copied().chain([out.to_str().unwrap()]));
            format!("{:#}", run(cli.unwrap()).unwrap_err())
        };
        let err = export(SLUG);
        for step in ["count", "structure", "matrix"] {
            assert!(
                err.contains(&format!("`grm {step} --species {SLUG}`")),
                "{err}"
            );
        }
        assert!(
            err.contains(&layout.matrix_dir(SLUG).display().to_string()),
            "{err}"
        );
        assert!(!err.contains("check the species slug"), "{err}");
        let err = export("fixtur");
        assert!(err.contains("`grm count --species fixtur`"), "{err}");
        assert!(err.contains("check the species slug"), "{err}");
        assert!(!out.exists());
    }

    /// Every file under `dir`, by its path below `dir`.
    fn files_below(dir: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
        let mut out = BTreeMap::new();
        let mut todo = vec![dir.to_path_buf()];
        while let Some(d) = todo.pop() {
            for entry in std::fs::read_dir(&d).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    todo.push(path);
                } else {
                    let bytes = std::fs::read(&path).unwrap();
                    out.insert(path.strip_prefix(dir).unwrap().to_path_buf(), bytes);
                }
            }
        }
        out
    }

    /// A report file with its run clocks set to zero: `generated_at` in
    /// `index.json` and each learner's `seconds` in a dataset report. Both
    /// differ between two runs of one build on one root.
    fn without_clocks(bytes: &[u8]) -> serde_json::Value {
        fn zero(v: &mut serde_json::Value) {
            match v {
                serde_json::Value::Object(map) => {
                    for (key, value) in map.iter_mut() {
                        if key == "generated_at" || key == "seconds" {
                            *value = serde_json::Value::Null;
                        } else {
                            zero(value);
                        }
                    }
                }
                serde_json::Value::Array(items) => items.iter_mut().for_each(zero),
                _ => {}
            }
        }
        let mut v: serde_json::Value = serde_json::from_slice(bytes).unwrap();
        zero(&mut v);
        v
    }

    /// Ledger action 11: a data root fetched before `GENOME_FIELDS` asked
    /// for `collection_date` reads as before, and adding the field to every
    /// genome's metadata changes no report byte. `grm learn` keeps the
    /// reports it fitted as current; a forced refit and `grm report` give
    /// the same files, apart from the two run clocks.
    #[test]
    fn collection_dates_leave_every_report_file_as_it_was() {
        let dir = tempfile::tempdir().unwrap();
        let (layout, ids) = replay_fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let grm = |args: &[&str]| {
            let all = [&["grm", "--data", data][..], args].concat();
            run(Cli::try_parse_from(all).unwrap())
        };
        // `grm report` finds a species' files under the slug of its name, so
        // the fixture's species is named for its folder.
        for file in ["datasets.json", "phenotypes.jsonl"] {
            let path = layout.curated().join(file);
            let text = std::fs::read_to_string(&path).unwrap();
            std::fs::write(&path, text.replace(r#""Fixture species""#, r#""Fixture""#)).unwrap();
        }
        std::fs::write(
            layout.curated().join("funnel.json"),
            serde_json::to_vec(&curate::Funnel::default()).unwrap(),
        )
        .unwrap();
        std::fs::write(layout.amr(), "").unwrap();
        let kover = dir.path().join("kover.json");
        std::fs::write(&kover, "[]").unwrap();
        let kover = kover.to_str().unwrap();
        // Synthetic metadata, in the form `grm fetch genomes` wrote before
        // the field (`bvbrc::tests::genome_lines_fetched_before_collection_date_read_and_write_as_before`).
        let genomes: Vec<GenomeRecord> = ids
            .iter()
            .enumerate()
            .map(|(i, id)| GenomeRecord {
                genome_id: id.clone(),
                collection_year: (i % 4 != 3).then(|| format!("{}", 2010 + i % 7)),
                isolation_country: Some(["Kenya", "Peru", "Viet Nam"][i % 3].into()),
                host_name: Some("Human, Homo sapiens".into()),
                mlst: Some(format!("MLST.Fixture.{}", i % 5)),
                ..Default::default()
            })
            .collect();
        let write_genomes = |records: &[GenomeRecord]| {
            let lines: Vec<String> = records
                .iter()
                .map(|g| serde_json::to_string(g).unwrap())
                .collect();
            std::fs::write(layout.genomes(), lines.join("\n") + "\n").unwrap();
        };
        write_genomes(&genomes);
        assert!(
            !std::fs::read_to_string(layout.genomes())
                .unwrap()
                .contains("collection_date")
        );
        grm(&["count", "--species", SLUG]).unwrap();
        grm(&["structure", "--species", SLUG]).unwrap();
        grm(&["matrix", "--species", SLUG]).unwrap();
        grm(&["learn", "--species", SLUG]).unwrap();
        grm(&["report", "--kover", kover]).unwrap();
        let report_dir = layout.root.join("report");
        let before = files_below(&report_dir);
        let results_before = files_below(&layout.results_dir(SLUG));
        assert!(before.contains_key(Path::new("index.json")));
        assert!(before.contains_key(Path::new("corpus.json")));
        assert!(before.contains_key(Path::new("species/fixture.json")));
        assert!(before.contains_key(Path::new("datasets/fixture__fixturemycin.json")));
        let species: serde_json::Value =
            serde_json::from_slice(&before[Path::new("species/fixture.json")]).unwrap();
        assert_eq!(species["genomes"][0]["year"], "2010");

        // The same genomes with a collection date of every kind.
        let texts = ["2015-03-12", "2014-05", "2013", "2015-2016", "2017-02-30"];
        let dated: Vec<GenomeRecord> = genomes
            .iter()
            .enumerate()
            .map(|(i, g)| GenomeRecord {
                collection_date: match texts.get(i % 6) {
                    Some(text) => bvbrc::CollectionDate::parse(text),
                    None => bvbrc::CollectionDate::Missing,
                },
                ..g.clone()
            })
            .collect();
        write_genomes(&dated);
        let read: Vec<GenomeRecord> = bvbrc::read_jsonl(&layout.genomes()).unwrap();
        let unparsed = read
            .iter()
            .filter(|g| g.collection_date.is_unparsed())
            .count();
        assert_eq!(unparsed, 20);

        // Learn keeps its reports as current, and the report is rebuilt
        // byte for byte apart from the index's build time.
        grm(&["learn", "--species", SLUG]).unwrap();
        assert_eq!(files_below(&layout.results_dir(SLUG)), results_before);
        grm(&["report", "--kover", kover]).unwrap();
        let after = files_below(&report_dir);
        assert_eq!(
            after.keys().collect::<Vec<_>>(),
            before.keys().collect::<Vec<_>>()
        );
        for (path, bytes) in &after {
            if path == Path::new("index.json") {
                assert_eq!(without_clocks(bytes), without_clocks(&before[path]));
            } else {
                assert!(bytes == &before[path], "{} changed", path.display());
            }
        }

        // A forced refit reads the dated metadata and fits the same models.
        grm(&["learn", "--species", SLUG, "--force"]).unwrap();
        grm(&["report", "--kover", kover]).unwrap();
        let refit = files_below(&report_dir);
        assert_eq!(
            refit.keys().collect::<Vec<_>>(),
            before.keys().collect::<Vec<_>>()
        );
        for (path, bytes) in &refit {
            assert_eq!(
                without_clocks(bytes),
                without_clocks(&before[path]),
                "{}",
                path.display()
            );
        }
    }

    /// Ledger action 11: `grm curate` reads `genomes.jsonl` for species, QC
    /// and MLST groups. Run on a synthetic raw root before and after every
    /// genome gets a collection date, with each selection rule, it writes the
    /// same curated files and species files. The one allowance is the key
    /// order of `qc.json`'s failure map, which ran in no fixed order before
    /// the map was written in genome id order; it is compared as JSON.
    /// No curated file holds the word `collection` or a date text of the
    /// fixture.
    #[test]
    fn collection_dates_leave_every_curated_file_as_it_was() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let data = dir.path().to_str().unwrap();
        std::fs::create_dir_all(dir.path().join("bvbrc")).unwrap();
        // Synthetic: 44 genomes of one species with a meropenem call each,
        // 22 resistant, three that fail QC, and one AST record whose genome
        // has no metadata line. The label dates are 2019 to 2021, apart
        // from every collection date below.
        let ids: Vec<String> = (0..44).map(|i| format!("9990006.{}", 100 + i)).collect();
        let mut amr = String::new();
        for (i, id) in ids
            .iter()
            .chain(["9990006.999".to_string()].iter())
            .enumerate()
        {
            let record = serde_json::json!({
                "genome_id": id, "antibiotic": "meropenem",
                "resistant_phenotype": if i % 2 == 0 { "Resistant" } else { "Susceptible" },
                "laboratory_typing_method": "Broth dilution", "testing_standard": "CLSI",
                "testing_standard_year": 2019 + i % 3, "pmid": 30000000 + i % 4,
                "date_inserted": format!("{}-0{}-1{}T08:00:00Z", 2019 + i % 3, 1 + i % 9, i % 10),
            });
            amr += &format!("{record}\n");
        }
        std::fs::write(layout.amr(), amr).unwrap();
        let genomes: Vec<GenomeRecord> = ids
            .iter()
            .enumerate()
            .map(|(i, id)| GenomeRecord {
                genome_id: id.clone(),
                species: Some("Escherichia coli".into()),
                genome_quality: Some(if i == 5 { "Poor" } else { "Good" }.into()),
                genome_length: (i != 6).then(|| format!("{}", 100_000 + 37 * i)),
                contigs: Some(if i == 7 { "5000" } else { "80" }.into()),
                collection_year: (i % 4 != 3).then(|| format!("{}", 2010 + i % 7)),
                mlst: (i % 5 != 4).then(|| format!("MLST.Escherichia_coli_1.{}", i % 6)),
                ..Default::default()
            })
            .collect();
        let write_genomes = |records: &[GenomeRecord]| {
            let lines: Vec<String> = records
                .iter()
                .map(|g| serde_json::to_string(g).unwrap())
                .collect();
            std::fs::write(layout.genomes(), lines.join("\n") + "\n").unwrap();
        };
        // Every kind of collection date: day, month, year, a range, a day
        // that does not exist, a cut range, and no value.
        let texts = [
            "2015-03-12",
            "2014-05",
            "1987",
            "2015-2016",
            "2017-02-30",
            "2004-20",
        ];
        let dated: Vec<GenomeRecord> = genomes
            .iter()
            .enumerate()
            .map(|(i, g)| GenomeRecord {
                collection_date: match texts.get(i % 7) {
                    Some(text) => bvbrc::CollectionDate::parse(text),
                    None => bvbrc::CollectionDate::Missing,
                },
                ..g.clone()
            })
            .collect();
        let curated_and_species = || {
            let mut files = files_below(&layout.curated());
            for (path, bytes) in files_below(&dir.path().join("species")) {
                files.insert(Path::new("species").join(path), bytes);
            }
            files
        };
        let rules: [&[&str]; 2] = [
            &[],
            &[
                "--selection",
                "group-round-robin-v1",
                "--selection-seed",
                "7",
            ],
        ];
        for rule in rules {
            let curate = || {
                let args = [
                    &[
                        "grm",
                        "--data",
                        data,
                        "curate",
                        "--cap",
                        "30",
                        "--min-class",
                        "10",
                    ][..],
                    rule,
                ]
                .concat();
                run(Cli::try_parse_from(args).unwrap()).unwrap();
            };
            write_genomes(&genomes);
            assert!(
                !std::fs::read_to_string(layout.genomes())
                    .unwrap()
                    .contains("collection_date")
            );
            curate();
            let before = curated_and_species();
            write_genomes(&dated);
            let lines = std::fs::read_to_string(layout.genomes()).unwrap();
            assert!(lines.lines().all(|l| l.contains(r#""collection_date":"#)));
            curate();
            let after = curated_and_species();

            // The fixture reaches every curated file: one dataset, a
            // selection under the cap, and the three QC failures. The group
            // rule also writes its plan, `selection.json`.
            let plan = usize::from(!rule.is_empty());
            assert_eq!(after.len(), 7 + 1 + plan, "{:?}", after.keys());
            let datasets: serde_json::Value =
                serde_json::from_slice(&after[Path::new("datasets.json")]).unwrap();
            assert_eq!(datasets.as_array().unwrap().len(), 1);
            let selected = &after[Path::new("species/escherichia_coli/genomes.txt")];
            assert_eq!(selected.iter().filter(|&&b| b == b'\n').count(), 30);
            let (_, qc): (serde_json::Value, BTreeMap<String, String>) =
                serde_json::from_slice(&after[Path::new("qc.json")]).unwrap();
            assert_eq!(qc.len(), 3, "{qc:?}");

            assert_eq!(
                after.keys().collect::<Vec<_>>(),
                before.keys().collect::<Vec<_>>()
            );
            for (path, bytes) in &after {
                if path == Path::new("qc.json") {
                    let value = |b: &[u8]| serde_json::from_slice::<serde_json::Value>(b).unwrap();
                    assert_eq!(value(bytes), value(&before[path]), "qc.json");
                } else {
                    assert!(bytes == &before[path], "{} changed", path.display());
                }
                let text = String::from_utf8_lossy(bytes);
                for word in texts.iter().chain(&["collection"]) {
                    assert!(!text.contains(word), "{} holds {word}", path.display());
                }
            }
        }
    }

    // --- Integrated v16 burden CLI tests ---
    /// `--exp-burden` is off unless given, works on both drawn and
    /// `--fold-file` runs, gates `--exp-burden-units` and `--exp-burden-alpha`,
    /// validates alpha in (0, 1), and conflicts with fit-altering experiments.
    #[test]
    fn learn_takes_the_burden_flags_only_when_asked() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument, ValueValidation};
        let parse = |args: &[&str]| Cli::try_parse_from(args.iter().copied());
        let Command::Learn {
            exp_burden,
            exp_burden_units,
            exp_burden_alpha,
            ..
        } = parse(&["grm", "learn", "--species", "s"]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_burden, None);
        assert_eq!(exp_burden_units, None);
        assert_eq!(exp_burden_alpha, 0.05);

        let Command::Learn {
            exp_burden,
            exp_burden_units,
            exp_burden_alpha,
            ..
        } = parse(&[
            "grm",
            "learn",
            "--species",
            "s",
            "--exp-burden",
            "burden-out",
            "--exp-burden-units",
            "units.json",
            "--exp-burden-alpha",
            "0.01",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_burden, Some(PathBuf::from("burden-out")));
        assert_eq!(exp_burden_units, Some(PathBuf::from("units.json")));
        assert_eq!(exp_burden_alpha, 0.01);

        assert!(
            parse(&[
                "grm",
                "learn",
                "--species",
                "s",
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--exp-burden",
                "burden-out",
            ])
            .is_ok()
        );

        let kind = |args: &[&str]| parse(args).err().map(|e| e.kind());
        assert_eq!(
            kind(&[
                "grm",
                "learn",
                "--species",
                "s",
                "--exp-burden-units",
                "u.json"
            ]),
            Some(MissingRequiredArgument)
        );
        assert_eq!(
            kind(&[
                "grm",
                "learn",
                "--species",
                "s",
                "--exp-burden-alpha",
                "0.01"
            ]),
            Some(MissingRequiredArgument)
        );
        for bad_alpha in ["0.0", "1.0", "-0.05", "1.5", "NaN"] {
            assert_eq!(
                kind(&[
                    "grm",
                    "learn",
                    "--species",
                    "s",
                    "--exp-burden",
                    "out",
                    "--exp-burden-alpha",
                    bad_alpha,
                ]),
                Some(ValueValidation),
                "alpha {bad_alpha}"
            );
        }
        for other in [
            &["--learner-seed", "7"][..],
            &["--exp-tie-rule", "exact"][..],
            &["--exp-tie-trace", "t.jsonl"][..],
            &["--exp-tie-out", "x"][..],
            &["--exp-null-refit", "n"][..],
            &["--exp-mic", "released"][..],
            &["--exp-cohort", "c", "--exp-cohort-out", "co"][..],
            &[
                "--exp-inputs",
                "program",
                "--exp-program-tables",
                "pt",
                "--exp-pick",
                "p",
                "--force",
            ][..],
            &["--exp-screen", "cmh", "--exp-pick", "p", "--force"][..],
            &["--exp-floor", "3", "--exp-pick", "p", "--force"][..],
            &[
                "--fold-file",
                "f.json",
                "--fold-out",
                "o",
                "--exp-settings",
                "s.json",
                "--force",
            ][..],
        ] {
            let mut args = vec!["grm", "learn", "--species", "s", "--exp-burden", "bout"];
            args.extend_from_slice(other);
            assert_eq!(kind(&args), Some(ArgumentConflict), "{other:?}");
        }
    }

    /// End-to-end CLI integration test for `grm burden --input <SPEC_JSON> --out <REPORT_JSON>`.
    #[test]
    fn burden_cli_runs_spec_and_writes_report_json() {
        let dir = tempfile::tempdir().unwrap();
        let spec_path = dir.path().join("spec.json");
        let out_path = dir.path().join("nested").join("report.json");

        // Synthetic 200-sample cohort with rare LoF unit 0, familiar feature,
        // copy-number locus, and train/test split.
        let n = 200usize;
        let clusters: Vec<u32> = (0..n).map(|i| (i % 5) as u32).collect();
        let train_mask: Vec<bool> = (0..n).map(|i| i % 5 != 0).collect();
        let test_mask: Vec<bool> = train_mask.iter().map(|&t| !t).collect();
        let mut carriers: Vec<Vec<usize>> = Vec::new();
        let mut unit_of_site: Vec<u32> = Vec::new();
        let mut hit0 = vec![false; n];
        // 16 non-overlapping rare LoF sites in unit 0 hitting 2 isolates each.
        for s in 0..16 {
            let a = s * 6;
            let b = s * 6 + 1;
            hit0[a] = true;
            hit0[b] = true;
            carriers.push(vec![a, b]);
            unit_of_site.push(0);
        }
        // Null unit 1.
        for s in 0..8 {
            carriers.push(vec![100 + s * 2, 100 + s * 2 + 1]);
            unit_of_site.push(1);
        }
        let fam_a: Vec<f64> = (0..n).map(|i| f64::from(u8::from(i % 4 == 0))).collect();
        let copy: Vec<f64> = (0..n).map(|i| if i % 4 == 0 { 4.0 } else { 0.0 }).collect();
        let resistant: Vec<bool> = (0..n).map(|i| hit0[i] || fam_a[i] == 1.0).collect();

        let spec = serde_json::json!({
            "resistant": resistant,
            "clusters": clusters,
            "train_mask": train_mask,
            "test_mask": test_mask,
            "lof": {
                "n_units": 2,
                "unit_names": ["causal_gene", "null_gene"],
                "sites": { "carriers": carriers },
                "unit_of_site": unit_of_site,
                "max_site_frequency": 0.5
            },
            "copy_number": [
                { "name": "amp_a", "copy": copy }
            ],
            "familiar": [
                { "name": "fam_a", "values": fam_a }
            ],
            "burden_config": { "min_carriers": 3 },
            "neighborhood_config": { "min_cell": 3 }
        });
        std::fs::write(&spec_path, serde_json::to_vec_pretty(&spec).unwrap()).unwrap();

        run(Cli::try_parse_from([
            "grm",
            "burden",
            "--input",
            spec_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .unwrap())
        .unwrap();

        let report: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&out_path).unwrap()).unwrap();
        assert_eq!(
            report["contract"],
            grm::learn::burden_neighborhood::CONTRACT
        );
        assert_eq!(report["samples"], n);
        assert_eq!(report["train_samples"], 160);
        assert_eq!(report["test_samples"], 40);
        assert_eq!(report["copy_number_loci"], serde_json::json!(["amp_a"]));
        assert!(
            report["burden_scan"]["declared_units"]
                .as_array()
                .unwrap()
                .contains(&serde_json::json!(0))
        );
        assert!(report["silencing_model"]["r_global"].is_f64());
        let held = &report["held_out"];
        assert_eq!(held["n"], 40);
        assert_eq!(held["samples"].as_array().unwrap().len(), 40);
        assert!(held["abstention_rate"].as_f64().is_some());
        assert!(held["all_metrics"]["auroc"].as_f64().unwrap() > 0.85);
    }

    // --- Integrated v16 delta-mic CLI tests ---
    #[test]
    fn learn_parses_exp_delta_mic_flags_and_enforces_conflicts() {
        let parse = |rest: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(rest))
        };
        // Off by default.
        let Command::Learn {
            exp_delta_mic,
            exp_tree,
            exp_lab_file,
            ..
        } = parse(&[]).unwrap().command
        else {
            panic!("parsed another command");
        };
        assert_eq!((exp_delta_mic, exp_tree, exp_lab_file), (None, None, None));

        let Command::Learn {
            exp_delta_mic,
            exp_tree,
            exp_lab_file,
            force,
            only,
            ..
        } = parse(&[
            "--exp-delta-mic",
            "out_dm",
            "--exp-tree",
            "species.nwk",
            "--exp-lab-file",
            "labs.tsv",
            "--only",
            "meropenem",
            "--force",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(exp_delta_mic, Some("out_dm".into()));
        assert_eq!(exp_tree, Some("species.nwk".into()));
        assert_eq!(exp_lab_file, Some("labs.tsv".into()));
        assert!(force);
        assert_eq!(only, vec!["meropenem"]);

        for bad in [
            &["--exp-tree", "t.nwk"][..],
            &["--exp-lab-file", "labs.tsv"],
            &[
                "--exp-delta-mic",
                "o",
                "--exp-mic",
                "released",
                "--exp-mic-out",
                "m",
            ],
            &[
                "--exp-delta-mic",
                "o",
                "--fold-file",
                "f",
                "--fold-out",
                "d",
            ],
            &[
                "--exp-delta-mic",
                "o",
                "--exp-cohort",
                "c",
                "--exp-cohort-out",
                "d",
            ],
            &["--exp-delta-mic", "o", "--exp-pick", "p"],
            &["--exp-delta-mic", "o", "--save-models", "m", "--force"],
            &["--exp-delta-mic", "o", "--exp-tie-rule", "exact"],
            &["--exp-delta-mic", "o", "--exp-null-refit", "r"],
        ] {
            assert!(parse(bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn delta_mic_subcommand_parses_required_and_optional_flags() {
        let Command::DeltaMic { input, out, tree } = Cli::try_parse_from([
            "grm",
            "delta-mic",
            "--input",
            "spec.json",
            "--out",
            "report.json",
            "--tree",
            "tree.nwk",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(input, PathBuf::from("spec.json"));
        assert_eq!(out, PathBuf::from("report.json"));
        assert_eq!(tree, Some(PathBuf::from("tree.nwk")));

        let Command::DeltaMic { tree, .. } = Cli::try_parse_from([
            "grm",
            "delta-mic",
            "--input",
            "spec.json",
            "--out",
            "report.json",
        ])
        .unwrap()
        .command
        else {
            panic!("parsed another command");
        };
        assert_eq!(tree, None);

        assert!(Cli::try_parse_from(["grm", "delta-mic", "--input", "spec.json"]).is_err());
        assert!(Cli::try_parse_from(["grm", "delta-mic", "--out", "report.json"]).is_err());
    }

    // --- Integrated v16 bundle-report CLI tests ---
    #[test]
    fn learn_bundle_report_cli_flags_and_conflicts() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument, ValueValidation};
        let parse = |extra: &[&str]| {
            Cli::try_parse_from(["grm", "learn", "--species", "s"].iter().chain(extra))
        };

        // Off by default.
        let Command::Learn {
            exp_bundle_report,
            exp_bundle_band,
            exp_bundle_tie_check,
            ..
        } = parse(&[]).unwrap().command
        else {
            panic!("not learn");
        };
        assert_eq!(
            (exp_bundle_report, exp_bundle_band, exp_bundle_tie_check),
            (None, 0.95, false)
        );

        // Valid combinations, including all four bands and --fold-file.
        for band in ["0.975", "0.95", "0.90", "0.85"] {
            let Command::Learn {
                exp_bundle_report,
                exp_bundle_band,
                exp_bundle_tie_check,
                ..
            } = parse(&[
                "--exp-bundle-report",
                "bundles",
                "--exp-bundle-band",
                band,
                "--exp-bundle-tie-check",
            ])
            .unwrap()
            .command
            else {
                panic!("not learn");
            };
            assert_eq!(exp_bundle_report, Some(PathBuf::from("bundles")));
            assert_eq!(exp_bundle_band, band.parse::<f64>().unwrap());
            assert!(exp_bundle_tie_check);
        }
        assert!(
            parse(&[
                "--fold-file",
                "f.json",
                "--fold-out",
                "fo",
                "--exp-bundle-report",
                "bundles",
                "--exp-bundle-tie-check",
            ])
            .is_ok()
        );

        // Band and tie-check require --exp-bundle-report.
        assert_eq!(
            parse(&["--exp-bundle-band", "0.90"])
                .err()
                .map(|e| e.kind()),
            Some(MissingRequiredArgument)
        );
        assert_eq!(
            parse(&["--exp-bundle-tie-check"]).err().map(|e| e.kind()),
            Some(MissingRequiredArgument)
        );

        // Invalid bands fail at parse time.
        for bad in ["0.5", "1.0", "NaN", "not-a-number"] {
            assert_eq!(
                parse(&["--exp-bundle-report", "b", "--exp-bundle-band", bad])
                    .err()
                    .map(|e| e.kind()),
                Some(ValueValidation),
                "band {bad}"
            );
        }

        // Conflicting draw/tie/reportless/non-k31 modes refuse --exp-bundle-report.
        for conflict in [
            &["--learner-seed", "7"][..],
            &["--exp-tie-rule", "exact"][..],
            &["--exp-tie-rule", "float"][..],
            &["--exp-tie-trace", "t.jsonl"][..],
            &["--exp-tie-out", "to"][..],
            &["--exp-null-refit", "nr.jsonl"][..],
            &["--exp-pick", "p"][..],
            &["--exp-mic", "released", "--exp-mic-out", "m"][..],
            &["--exp-cohort", "c", "--exp-cohort-out", "co"][..],
            &[
                "--force",
                "--exp-pick",
                "p",
                "--exp-inputs",
                "program",
                "--exp-program-tables",
                "t",
            ][..],
            &["--force", "--exp-pick", "p", "--exp-screen", "cmh"][..],
            &["--force", "--exp-pick", "p", "--exp-floor", "3"][..],
            &[
                "--force",
                "--fold-file",
                "f",
                "--fold-out",
                "fo",
                "--exp-settings",
                "s.json",
            ][..],
        ] {
            let args = [&["--exp-bundle-report", "b"][..], conflict].concat();
            assert_eq!(
                parse(&args).err().map(|e| e.kind()),
                Some(ArgumentConflict),
                "{conflict:?}"
            );
        }

        // --exp-bundle-tie-check conflicts with --exp-tie-* and --exp-null-refit.
        for conflict in [
            &["--exp-tie-rule", "exact"][..],
            &["--exp-tie-rule", "float"][..],
            &["--exp-tie-trace", "t.jsonl"][..],
            &["--exp-tie-out", "to"][..],
            &["--exp-null-refit", "nr.jsonl"][..],
        ] {
            let args = [
                &["--exp-bundle-report", "b", "--exp-bundle-tie-check"][..],
                conflict,
            ]
            .concat();
            assert_eq!(
                parse(&args).err().map(|e| e.kind()),
                Some(ArgumentConflict),
                "{conflict:?}"
            );
        }
    }

    /// Default `grm learn` without `--exp-bundle-report` is unchanged, and
    /// enabling `--exp-bundle-report` writes valid companion JSON without
    /// modifying the rev14 dataset report (neither on fresh fit nor when
    /// running against a current saved report without `--force`).
    #[test]
    fn learn_default_unchanged_and_exp_bundle_report_preserves_rev14() {
        let dir_a = tempfile::tempdir().unwrap();
        let dir_b = tempfile::tempdir().unwrap();
        let (layout_a, _) = replay_fixture(dir_a.path());
        let (layout_b, _) = replay_fixture(dir_b.path());
        let run_in = |root: &Path, args: &[&str]| {
            let all = [&["grm", "--data", root.to_str().unwrap()][..], args].concat();
            run(Cli::try_parse_from(all).unwrap()).unwrap();
        };
        for root in [dir_a.path(), dir_b.path()] {
            run_in(root, &["count", "--species", SLUG]);
            run_in(root, &["structure", "--species", SLUG]);
            run_in(root, &["matrix", "--species", SLUG]);
        }

        let dataset = format!("{SLUG}__fixturemycin");
        let report_a_path = layout_a.results_dir(SLUG).join(format!("{dataset}.json"));
        let report_b_path = layout_b.results_dir(SLUG).join(format!("{dataset}.json"));
        let bundle_dir = dir_b.path().join("bundles");

        // Run A: default `grm learn` without --exp-bundle-report.
        run_in(dir_a.path(), &["learn", "--species", SLUG]);
        // Run B: `grm learn --exp-bundle-report <OUT_DIR>`.
        run_in(
            dir_b.path(),
            &[
                "learn",
                "--species",
                SLUG,
                "--exp-bundle-report",
                bundle_dir.to_str().unwrap(),
            ],
        );

        let bytes_a = std::fs::read(&report_a_path).unwrap();
        let bytes_b = std::fs::read(&report_b_path).unwrap();
        assert_eq!(without_clocks(&bytes_a), without_clocks(&bytes_b));
        let parsed_b: serde_json::Value = serde_json::from_slice(&bytes_b).unwrap();
        assert_eq!(parsed_b["evaluation"]["revision"], 14);
        assert!(!dir_a.path().join("bundles").exists());

        // Inspect written bundle reports for random and final.
        for scheme in ["random", "final"] {
            let path = bundle_dir.join(format!("{dataset}.{scheme}-s42.bundles.json"));
            assert!(path.exists(), "missing {}", path.display());
            let doc: serde_json::Value =
                serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
            assert_eq!(doc["format"], grm::learn::bundle_report::FORMAT);
            assert_eq!(doc["evaluation_revision"], 14);
            assert_eq!(doc["dataset"], dataset);
            assert_eq!(doc["scheme"], scheme);
            assert_eq!(doc["identifiability_band"], 0.95);
            assert!(doc["tie_sensitivity_summary"].is_null());
            let learners = doc["learners"].as_array().unwrap();
            assert_eq!(learners.len(), 5);
            for l in learners {
                let r = &l["report"];
                assert!(r["exact_bundles"].is_array());
                for b in r["exact_bundles"].as_array().unwrap() {
                    assert!(b["identifiable_single_feature"].is_boolean());
                    assert!(!b["members"].as_array().unwrap().is_empty());
                }
                assert!(r["all_named_raw_jaccard"].is_object());
                assert!(r["all_named_exact_bundle_jaccard"].is_object());
            }
        }

        // Re-running with --exp-bundle-report on an already-current report (no --force)
        // must leave the existing rev14 report byte-for-byte untouched and still write
        // identical bundle reports.
        let bundle_dir_2 = dir_a.path().join("bundles_cached");
        run_in(
            dir_a.path(),
            &[
                "learn",
                "--species",
                SLUG,
                "--exp-bundle-report",
                bundle_dir_2.to_str().unwrap(),
            ],
        );
        assert_eq!(std::fs::read(&report_a_path).unwrap(), bytes_a);
        for scheme in ["random", "final"] {
            let a = std::fs::read(bundle_dir.join(format!("{dataset}.{scheme}-s42.bundles.json")))
                .unwrap();
            let b =
                std::fs::read(bundle_dir_2.join(format!("{dataset}.{scheme}-s42.bundles.json")))
                    .unwrap();
            assert_eq!(a, b, "cached vs fresh bundle report differed for {scheme}");
        }
    }

    /// Second `grm learn --exp-bundle-report` run without `--force` skips
    /// re-evaluation when valid bundle outputs already exist, while changing
    /// `--exp-bundle-band` or passing `--force` rewrites them.
    #[test]
    fn learn_bundle_report_skips_reevaluation_when_outputs_exist_without_force() {
        use grm::learn::bundle_report;

        let dir = tempfile::tempdir().unwrap();
        let (layout, _) = replay_fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let grm = |args: &[&str]| {
            let all = [&["grm", "--data", data][..], args].concat();
            run(Cli::try_parse_from(all).unwrap()).unwrap();
        };
        grm(&["count", "--species", SLUG]);
        grm(&["structure", "--species", SLUG]);
        grm(&["matrix", "--species", SLUG]);

        let dataset = format!("{SLUG}__fixturemycin");
        let report_path = layout.results_dir(SLUG).join(format!("{dataset}.json"));
        let bundle_dir = dir.path().join("bundles");
        let bundle_arg = bundle_dir.to_str().unwrap();

        // First run writes both the rev14 report and drawn bundle reports.
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--exp-bundle-report",
            bundle_arg,
        ]);
        let report_before = std::fs::read(&report_path).unwrap();
        let schemes = ["random", "final"];
        let paths: Vec<PathBuf> = schemes
            .into_iter()
            .map(|scheme| bundle_dir.join(bundle_report::file_name(&dataset, scheme, 42)))
            .collect();
        assert!(bundle_report::outputs_exist_drawn(
            &bundle_dir,
            &dataset,
            42,
            &schemes
        ));

        // Stamp a harmless sentinel field into each existing bundle JSON.
        let stamp_sentinel = |paths: &[PathBuf]| {
            for path in paths {
                let mut doc: serde_json::Value =
                    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
                let obj = doc.as_object_mut().unwrap();
                obj.insert("_skip_sentinel".into(), true.into());
                std::fs::write(path, serde_json::to_vec_pretty(&doc).unwrap()).unwrap();
            }
        };
        stamp_sentinel(&paths);

        // Second run without --force and matching settings must short-circuit
        // and leave both the rev14 report and the sentinel-stamped files intact.
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--exp-bundle-report",
            bundle_arg,
        ]);
        assert_eq!(std::fs::read(&report_path).unwrap(), report_before);
        for path in &paths {
            let doc: serde_json::Value =
                serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
            assert_eq!(doc["_skip_sentinel"], true, "{}", path.display());
        }

        // Changing --exp-bundle-band invalidates outputs_exist_drawn and rewrites
        // the bundle reports even without --force (leaving rev14 report untouched).
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--exp-bundle-report",
            bundle_arg,
            "--exp-bundle-band",
            "0.90",
        ]);
        assert_eq!(std::fs::read(&report_path).unwrap(), report_before);
        for path in &paths {
            let doc: serde_json::Value =
                serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
            assert!(doc.get("_skip_sentinel").is_none());
            assert_eq!(doc["identifiability_band"], 0.90);
        }

        // Re-stamping and passing --force always recomputes and rewrites.
        stamp_sentinel(&paths);
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--force",
            "--exp-bundle-report",
            bundle_arg,
            "--exp-bundle-band",
            "0.90",
        ]);
        for path in &paths {
            let doc: serde_json::Value =
                serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
            assert!(doc.get("_skip_sentinel").is_none());
            assert_eq!(doc["identifiability_band"], 0.90);
        }
    }

    /// Synthetic 60-genome species with 12 distinct lineages (so both random
    /// and lineage 5-fold splits run) and an exact complement pair (`twin_pos`
    /// in all 30 resistant genomes, `twin_neg` in all 30 susceptible genomes)
    /// so every tree learner hits tied splits and `BundleDictionary` collapses
    /// the twin pair into one non-identifiable exact bundle.
    fn twin_tied_fixture(root: &Path) -> (Layout, Vec<String>) {
        let layout = fixture(root);
        let mut rng = ChaCha8Rng::seed_from_u64(97);
        let random_seq = |rng: &mut ChaCha8Rng, n: usize| -> String {
            (0..n)
                .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
                .collect()
        };
        let core = random_seq(&mut rng, 4000);
        let lineage_cores: Vec<String> = (0..12)
            .map(|_| {
                core.bytes()
                    .map(|b| {
                        if rng.random_bool(0.03) {
                            b"ACGT"[rng.random_range(0..4)] as char
                        } else {
                            b as char
                        }
                    })
                    .collect()
            })
            .collect();
        let twin_pos = random_seq(&mut rng, 150);
        let twin_neg = random_seq(&mut rng, 150);
        let noise: Vec<String> = (0..10).map(|_| random_seq(&mut rng, 100)).collect();
        let mut draw = ChaCha8Rng::seed_from_u64(101);
        let ids: Vec<String> = (0..60).map(|i| format!("t{i}")).collect();
        let mut phenotypes = Vec::new();
        for (i, id) in ids.iter().enumerate() {
            // 12 lineages of 5 genomes; within each lineage, even positions are R
            // and odd positions alternate so every lineage carries both classes
            // (30 R and 30 S overall).
            let lineage = i / 5;
            let resistant = i % 2 == 0;
            let mut seq = lineage_cores[lineage].clone();
            seq += "N";
            seq += if resistant { &twin_pos } else { &twin_neg };
            for block in &noise {
                if draw.random_bool(0.5) {
                    seq += "N";
                    seq += block;
                }
            }
            let path = bvbrc::fasta_path(&layout.fasta_dir(), id);
            std::fs::write(path, format!(">c\n{seq}\n")).unwrap();
            let features = layout.features_dir().join(format!("{id}.json"));
            ensure_parent(&features).unwrap();
            std::fs::write(features, "[]").unwrap();
            let call = if resistant {
                curate::Call::R
            } else {
                curate::Call::S
            };
            phenotypes.push(curate::Phenotype {
                genome_id: id.clone(),
                species: "Fixture species".into(),
                antibiotic: "fixturemycin".into(),
                reported: Some(call),
                conflict: false,
                mic: None,
                mic_spread: 0,
                label: Some(call),
                label_from_mic: false,
                methods: vec![],
                standards: vec![],
                n_records: 1,
                public_mic_call: None,
                public_mic_atu: None,
                public_mic_status: None,
            });
        }
        let names: Vec<&str> = ids.iter().map(String::as_str).collect();
        write_genome_list(&layout, &names);
        let spec = curate::DatasetSpec {
            id: format!("{SLUG}__fixturemycin"),
            species: "Fixture species".into(),
            species_slug: SLUG.into(),
            antibiotic: "fixturemycin".into(),
            drug_class: "fixture class".into(),
            n_resistant: 30,
            n_susceptible: 30,
            n_intermediate: 0,
            n_with_mic: 0,
            n_labels_from_mic: 0,
            breakpoint: None,
            min_class: 25,
            selection: None,
        };
        std::fs::write(
            layout.curated().join("datasets.json"),
            serde_json::to_vec(&[spec]).unwrap(),
        )
        .unwrap();
        let lines: Vec<String> = phenotypes
            .iter()
            .map(|p| serde_json::to_string(p).unwrap())
            .collect();
        std::fs::write(
            layout.curated().join("phenotypes.jsonl"),
            lines.join("\n") + "\n",
        )
        .unwrap();
        std::fs::write(layout.genomes(), "").unwrap();
        (layout, ids)
    }

    #[test]
    fn learn_bundle_report_with_tie_check_on_twin_tied_features_and_fold_file() {
        let dir = tempfile::tempdir().unwrap();
        let (layout, ids) = twin_tied_fixture(dir.path());
        let data = dir.path().to_str().unwrap();
        let grm = |args: &[&str]| {
            let all = [&["grm", "--data", data][..], args].concat();
            run(Cli::try_parse_from(all).unwrap()).unwrap();
        };
        grm(&["count", "--species", SLUG]);
        grm(&["structure", "--species", SLUG]);
        grm(&["matrix", "--species", SLUG]);

        let dataset = format!("{SLUG}__fixturemycin");
        let report_path = layout.results_dir(SLUG).join(format!("{dataset}.json"));

        // Baseline rev14 report without bundle flags.
        grm(&["learn", "--species", SLUG]);
        let baseline_report = std::fs::read(&report_path).unwrap();

        // Forced rerun with --exp-bundle-report and --exp-bundle-tie-check.
        let bundle_dir = dir.path().join("bundles_tie");
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--force",
            "--exp-bundle-report",
            bundle_dir.to_str().unwrap(),
            "--exp-bundle-tie-check",
        ]);

        // Rev14 report must stay identical (modulo clocks).
        let after_report = std::fs::read(&report_path).unwrap();
        assert_eq!(
            without_clocks(&after_report),
            without_clocks(&baseline_report)
        );

        // Both random and lineage outer splits AND final models are written.
        for scheme in ["random", "lineage"] {
            let path = bundle_dir.join(format!("{dataset}.{scheme}-s42.bundles.json"));
            assert!(path.exists(), "missing {}", path.display());
            let doc: serde_json::Value =
                serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
            assert_eq!(doc["scheme"], scheme);
            assert_eq!(doc["folds"], 5);
            // Twin complement features appear as a 2-member non-identifiable exact bundle.
            let cart_bundles = doc["learners"]
                .as_array()
                .unwrap()
                .iter()
                .find(|l| l["learner"] == "cart")
                .unwrap()["report"]["exact_bundles"]
                .as_array()
                .unwrap();
            assert!(
                cart_bundles.iter().any(|b| {
                    b["members"].as_array().unwrap().len() >= 2
                        && b["identifiable_single_feature"] == false
                }),
                "{scheme}: expected non-identifiable twin complement bundle, got {cart_bundles:?}"
            );
            // Tie sensitivity summary is populated cleanly with real split ties.
            let ts = &doc["tie_sensitivity_summary"];
            assert!(ts.is_object(), "{scheme}: missing tie_sensitivity_summary");
            assert_eq!(ts["scheme"], scheme);
            let ts_learners = ts["learners"].as_array().unwrap();
            assert_eq!(ts_learners.len(), 5);
            for learner in ["cart", "rf", "gbt"] {
                let row = ts_learners
                    .iter()
                    .find(|l| l["learner"] == learner)
                    .unwrap();
                let orig_ties = &row["original_split_ties"];
                let exact_ties = &row["exact_split_ties"];
                assert!(
                    orig_ties["splits"].as_u64().unwrap() > 0
                        && orig_ties["tied_splits"].as_u64().unwrap() > 0,
                    "{scheme} {learner} orig: {orig_ties}"
                );
                assert!(
                    exact_ties["splits"].as_u64().unwrap() > 0
                        && exact_ties["tied_splits"].as_u64().unwrap() > 0,
                    "{scheme} {learner} exact: {exact_ties}"
                );
            }
        }
        let final_path = bundle_dir.join(format!("{dataset}.final-s42.bundles.json"));
        let final_doc: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&final_path).unwrap()).unwrap();
        assert_eq!(final_doc["scheme"], "final");
        assert_eq!(final_doc["folds"], 1);
        assert!(final_doc["tie_sensitivity_summary"].is_null());

        // Also test --fold-file (with 1 unused genome) + --exp-bundle-report + --exp-bundle-tie-check.
        let mut test_folds = vec![Vec::new(); 3];
        for (idx, id) in ids[..59].iter().enumerate() {
            test_folds[idx % 3].push(id.clone());
        }
        let fold_file = dir.path().join("custom_folds.json");
        std::fs::write(
            &fold_file,
            serde_json::to_vec(&serde_json::json!({
                "format": "grm-fold-file-v1",
                "dataset": dataset,
                "scheme": "twin-fold-split",
                "test": test_folds,
                "train": [],
                "unused": [ids[59]],
            }))
            .unwrap(),
        )
        .unwrap();
        let fold_out_plain = dir.path().join("fold_out_plain");
        let fold_out_bundle = dir.path().join("fold_out_bundle");
        let ff_bundle_dir = dir.path().join("ff_bundles");
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fold_file.to_str().unwrap(),
            "--fold-out",
            fold_out_plain.to_str().unwrap(),
        ]);
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fold_file.to_str().unwrap(),
            "--fold-out",
            fold_out_bundle.to_str().unwrap(),
            "--exp-bundle-report",
            ff_bundle_dir.to_str().unwrap(),
            "--exp-bundle-tie-check",
        ]);
        let plain_ff =
            std::fs::read(fold_out_plain.join(format!("{dataset}.twin-fold-split.json"))).unwrap();
        let bundle_ff =
            std::fs::read(fold_out_bundle.join(format!("{dataset}.twin-fold-split.json"))).unwrap();
        assert_eq!(without_clocks(&plain_ff), without_clocks(&bundle_ff));

        let bundle_ff_val: serde_json::Value = serde_json::from_slice(&bundle_ff).unwrap();
        let fold_sha_1 = bundle_ff_val["fold_file_sha256"].as_str().unwrap();
        let ff_name_1 = grm::learn::bundle_report::assigned_file_name(
            &dataset,
            "twin-fold-split",
            42,
            fold_sha_1,
        );
        let ff_bundle_path = ff_bundle_dir.join(&ff_name_1);
        let ff_doc: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&ff_bundle_path).unwrap()).unwrap();
        assert_eq!(ff_doc["scheme"], "twin-fold-split");
        assert_eq!(ff_doc["folds"], 3);
        assert_eq!(ff_doc["fold_file_sha256"], fold_sha_1);
        // The 1 unused genome is masked out of BundleDictionary (59 active samples).
        assert_eq!(ff_doc["learners"][0]["report"]["fit_samples"], 59);
        assert_eq!(
            ff_doc["tie_sensitivity_summary"]["scheme"],
            "twin-fold-split"
        );
        assert!(
            ff_doc["tie_sensitivity_summary"]["learners"]
                .as_array()
                .unwrap()
                .iter()
                .find(|l| l["learner"] == "cart")
                .unwrap()["original_split_ties"]["tied_splits"]
                .as_u64()
                .unwrap()
                > 0
        );

        // A second fold file reusing the same scheme name writes a distinct
        // hash-suffixed bundle report instead of silently overwriting the first.
        let mut test_folds_2 = vec![Vec::new(); 3];
        for (idx, id) in ids[1..60].iter().enumerate() {
            test_folds_2[idx % 3].push(id.clone());
        }
        let fold_file_2 = dir.path().join("custom_folds_2.json");
        std::fs::write(
            &fold_file_2,
            serde_json::to_vec(&serde_json::json!({
                "format": "grm-fold-file-v1",
                "dataset": dataset,
                "scheme": "twin-fold-split",
                "test": test_folds_2,
                "train": [],
                "unused": [ids[0]],
            }))
            .unwrap(),
        )
        .unwrap();
        let fold_out_bundle_2 = dir.path().join("fold_out_bundle_2");
        grm(&[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fold_file_2.to_str().unwrap(),
            "--fold-out",
            fold_out_bundle_2.to_str().unwrap(),
            "--exp-bundle-report",
            ff_bundle_dir.to_str().unwrap(),
        ]);
        let bundle_ff_2_path = fold_out_bundle_2.join(format!("{dataset}.twin-fold-split.json"));
        let bundle_ff_2: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&bundle_ff_2_path).unwrap()).unwrap();
        let fold_sha_2 = bundle_ff_2["fold_file_sha256"].as_str().unwrap();
        assert_ne!(fold_sha_1, fold_sha_2);
        let ff_name_2 = grm::learn::bundle_report::assigned_file_name(
            &dataset,
            "twin-fold-split",
            42,
            fold_sha_2,
        );
        assert_ne!(ff_name_1, ff_name_2);
        let ff_bundle_path_2 = ff_bundle_dir.join(&ff_name_2);
        assert!(ff_bundle_path.exists());
        assert!(ff_bundle_path_2.exists());
        let ff_doc_2: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&ff_bundle_path_2).unwrap()).unwrap();
        assert_eq!(ff_doc_2["fold_file_sha256"], fold_sha_2);
    }

    #[test]
    fn standalone_bundle_report_cli_permutation_invariance_tie_check_and_planted_faults() {
        use rand::seq::SliceRandom;
        let dir = tempfile::tempdir().unwrap();
        let run_cli = |input: &Path, out: &Path| {
            run(Cli::try_parse_from([
                "grm",
                "bundle-report",
                "--input",
                input.to_str().unwrap(),
                "--out",
                out.to_str().unwrap(),
            ])
            .unwrap())
        };

        // 45 samples: f0/f1/f2 are exact aliases (f2 inverted), f3 is a 19/20
        // near peer, f4 is an identifiable singleton.
        let n_samples = 45usize;
        let orig_names = ["kmer_a", "kmer_b", "kmer_c_inv", "kmer_near", "kmer_unique"];
        let orig_rows: Vec<Vec<u8>> = vec![
            (0..n_samples)
                .map(|i| u8::from((1..=20).contains(&i)))
                .collect(),
            (0..n_samples)
                .map(|i| u8::from((1..=20).contains(&i)))
                .collect(),
            (0..n_samples)
                .map(|i| u8::from(!(1..=20).contains(&i)))
                .collect(),
            (0..n_samples)
                .map(|i| u8::from((1..=19).contains(&i)))
                .collect(),
            (0..n_samples).map(|i| u8::from(i == 22)).collect(),
        ];

        // Matched Float vs Exact SplitResult + JSONL trace file.
        let trace_path = dir.path().join("split_trace.jsonl");
        let trace_lines = [
            serde_json::json!({
                "learner": "cart", "rule": "float",
                "split_ties": { "basis": "best_exact_gain", "splits": 4, "tied_splits": 3 }
            }),
            serde_json::json!({
                "learner": "cart", "rule": "exact",
                "split_ties": { "basis": "best_exact_gain", "splits": 4, "tied_splits": 3 }
            }),
            serde_json::json!({
                "learner": "gbt", "objective": "logistic", "rule": "float",
                "split_ties": { "basis": "same_partition", "splits": 5, "tied_splits": 2 }
            }),
        ];
        std::fs::write(
            &trace_path,
            trace_lines
                .iter()
                .map(|v| v.to_string())
                .collect::<Vec<_>>()
                .join("\n")
                + "\n",
        )
        .unwrap();

        let make_split = |ba: [f64; 5]| {
            let learners: Vec<serde_json::Value> = grm::learn::eval::LEARNERS
                .into_iter()
                .zip(ba)
                .map(|(name, balanced_accuracy)| {
                    serde_json::json!({
                        "learner": name,
                        "metrics": {
                            "n": 10, "tp": 4, "fp": 1, "tn": 4, "fn": 1,
                            "accuracy": balanced_accuracy,
                            "balanced_accuracy": balanced_accuracy,
                            "sensitivity": balanced_accuracy,
                            "specificity": balanced_accuracy,
                            "precision": balanced_accuracy,
                            "f1": balanced_accuracy,
                            "mcc": 0.0, "vme": 0.0, "me": 0.0,
                            "auroc": null, "auprc": null
                        },
                        "fold_balanced_accuracy": [balanced_accuracy, balanced_accuracy],
                        "roc": [],
                        "scores": vec![0.5; 10],
                        "conformal": [],
                        "fold_complexity": [1.0, 1.0],
                        "seconds": 0.0
                    })
                })
                .collect();
            serde_json::json!({
                "scheme": "lineage",
                "folds": 2,
                "n_groups": 4,
                "test_fold": [0, 1, 0, 1, 0, 1, 0, 1, 0, 1],
                "learners": learners
            })
        };
        let split_orig = make_split([0.5, 0.75, 0.6875, 0.375, 0.25]);
        let split_exact = make_split([0.5, 0.703125, 0.734375, 0.375, 0.25]);

        let write_and_run = |tag: &str, perm: &[usize]| -> Vec<u8> {
            let p_names: Vec<&str> = perm.iter().map(|&i| orig_names[i]).collect();
            let p_rows: Vec<&Vec<u8>> = perm.iter().map(|&i| &orig_rows[i]).collect();
            let mut inv = vec![0u32; perm.len()];
            for (new_idx, &old_idx) in perm.iter().enumerate() {
                inv[old_idx] = new_idx as u32;
            }
            // Fold 0 displays [kmer_a, kmer_unique], Fold 1 displays [kmer_c_inv, kmer_unique].
            let displays = vec![vec![inv[0], inv[4]], vec![inv[2], inv[4]]];
            let tied = vec![inv[0], inv[1], inv[2], inv[3]];
            let spec_path = dir.path().join(format!("spec_{tag}.json"));
            let out_path = dir.path().join(format!("report_{tag}.json"));
            std::fs::write(
                &spec_path,
                serde_json::to_vec_pretty(&serde_json::json!({
                    "n_samples": n_samples,
                    "names": p_names,
                    "matrix_rows": p_rows,
                    "off_sample": 0,
                    "tied": tied,
                    "band": 0.95,
                    "scheme": "lineage",
                    "displays": displays,
                    "tie_sensitivity": {
                        "original": split_orig,
                        "exact": split_exact,
                        "trace_files": ["split_trace.jsonl"]
                    }
                }))
                .unwrap(),
            )
            .unwrap();
            run_cli(&spec_path, &out_path).unwrap();
            std::fs::read(&out_path).unwrap()
        };

        let base_bytes = write_and_run("base", &[0, 1, 2, 3, 4]);
        let base_json: serde_json::Value = serde_json::from_slice(&base_bytes).unwrap();
        assert_eq!(
            base_json["format"],
            grm::learn::bundle_report::STANDALONE_FORMAT
        );
        // Raw Jaccard = 1/3 (only kmer_unique shared), exact bundle Jaccard = 1.0!
        assert!(
            (base_json["all_named_raw_jaccard"]["mean"].as_f64().unwrap() - 1.0 / 3.0).abs()
                < 1e-12
        );
        assert_eq!(base_json["all_named_exact_bundle_jaccard"]["mean"], 1.0);
        let bundles = base_json["exact_bundles"].as_array().unwrap();
        assert_eq!(bundles.len(), 2);
        let alias_bundle = bundles
            .iter()
            .find(|b| b["members"].as_array().unwrap().len() == 3)
            .unwrap();
        assert_eq!(alias_bundle["identifiable_single_feature"], false);
        let unique_bundle = bundles
            .iter()
            .find(|b| b["members"] == serde_json::json!(["kmer_unique"]))
            .unwrap();
        assert_eq!(unique_bundle["identifiable_single_feature"], true);
        // Tie sensitivity populated cleanly via trace_files.
        let ts = &base_json["tie_sensitivity_summary"];
        assert_eq!(ts["winner_changed"], true);
        assert_eq!(ts["withhold_decisive_winner"], true);
        assert_eq!(ts["learners"][1]["original_split_ties"]["tied_splits"], 3);
        assert_eq!(ts["learners"][1]["exact_split_ties"]["tied_splits"], 3);
        assert_eq!(ts["learners"][3]["original_split_ties"]["tied_splits"], 2);

        // Permuting matrix rows & names yields byte-identical output JSON!
        let mut rng = ChaCha8Rng::seed_from_u64(404);
        let mut perm = vec![0, 1, 2, 3, 4];
        for i in 0..8 {
            perm.shuffle(&mut rng);
            let perm_bytes = write_and_run(&format!("perm_{i}"), &perm);
            assert_eq!(
                perm_bytes, base_bytes,
                "permutation {perm:?} changed report"
            );
        }

        // Planted fault: invalid band must fail and write no output file.
        let bad_spec = dir.path().join("bad_spec.json");
        let bad_out = dir.path().join("bad_out.json");
        std::fs::write(
            &bad_spec,
            serde_json::to_vec(&serde_json::json!({
                "n_samples": 4,
                "names": ["a", "b"],
                "matrix_rows": [[1, 0, 1, 0], [0, 1, 0, 1]],
                "band": 0.42,
                "displays": [[0], [1]]
            }))
            .unwrap(),
        )
        .unwrap();
        assert!(run_cli(&bad_spec, &bad_out).is_err());
        assert!(!bad_out.exists());
    }

    // --- Integrated v16 mic-forensics CLI tests ---
    #[test]
    fn mic_audit_cli_tsv_ecoff_harmonized_and_compare_round_trip() {
        let dir = tempfile::tempdir().unwrap();
        let tsv_path = dir.path().join("surveillance.tsv");
        let mut tsv =
            String::from("sample_id\tcountry\tmethod\traw_mic_str\treported_sir\twgs_sir\n");
        // Clean USA 1x broth microdilution around ECOFF=1.0 mg/L
        for (i, &(mic, call)) in [
            ("0.25", "S"),
            ("0.5", "S"),
            ("0.5", "S"),
            ("0.5", "S"),
            ("1", "S"),
            ("1", "S"),
            ("2", "R"),
            ("4", "R"),
        ]
        .iter()
        .cycle()
        .take(40)
        .enumerate()
        {
            tsv.push_str(&format!(
                "USA_{i:03}\tUSA\tBROTH MICRODILUTION\t{mic}\t{call}\t{call}\n"
            ));
        }
        // India 20x VITEK-2 scale shift
        for (i, &(mic, call)) in [
            ("<10", "S"),
            ("20", "S"),
            ("40", "R"),
            ("80", "R"),
            ("160", "R"),
            (">320", "R"),
        ]
        .iter()
        .cycle()
        .take(24)
        .enumerate()
        {
            tsv.push_str(&format!(
                "IND_{i:03}\tIndia\tVITEK 2\t{mic}\t{call}\t{call}\n"
            ));
        }
        // Poland mislabeled disc-diffusion zone diameters
        for (i, &(mm, call)) in [
            ("6", "R"),
            ("7", "R"),
            ("9", "R"),
            ("10", "R"),
            ("11", "R"),
            ("26", "S"),
            ("27", "S"),
            ("29", "S"),
            ("31", "S"),
            ("34", "S"),
        ]
        .iter()
        .enumerate()
        {
            tsv.push_str(&format!(
                "POL_{i:02}\tPoland\tAGAR DILUTION\t{mm}\t{call}\t{call}\n"
            ));
        }
        std::fs::write(&tsv_path, &tsv).unwrap();

        let report_path = dir.path().join("out/report.json");
        let harm_path = dir.path().join("out/harmonized.tsv");

        run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            tsv_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
            "--ecoff",
            "1.0",
            "--sigma-lab",
            "0.85",
            "--harmonized-out",
            harm_path.to_str().unwrap(),
        ])
        .unwrap())
        .unwrap();

        let report_bytes_1 = std::fs::read(&report_path).unwrap();
        let report: grm::mic_forensics::ForensicsReport =
            serde_json::from_slice(&report_bytes_1).unwrap();
        assert_eq!(report.schema, grm::mic_forensics::REPORT_SCHEMA);
        assert!(!report.summary.clean);
        assert_eq!(report.summary.disc_zone_findings, 1);
        assert_eq!(report.summary.scale_multiplier_findings, 1);
        assert!((report.scale_multipliers[0].detected_factor - 20.0).abs() < 1e-9);
        let ecoff = report.ecoff_jitter.as_ref().expect("ecoff_jitter");
        // Poland's 10 quarantined rows are excluded from ECOFF audit (40 USA + 24 rescaled India = 64).
        assert_eq!(ecoff.n_total, 64);
        assert!((ecoff.sigma_lab - 0.85).abs() < 1e-9);
        assert!(ecoff.single_test_ppv.unwrap() < 1.0);

        // Harmonized TSV exists with header + 74 rows.
        let harm_text = std::fs::read_to_string(&harm_path).unwrap();
        let harm_lines: Vec<&str> = harm_text.lines().collect();
        assert_eq!(harm_lines.len(), 1 + 40 + 24 + 10);
        assert!(harm_text.contains("quarantined_disc_zone"));
        assert!(harm_text.contains("rescaled_mic"));

        // Re-running produces byte-identical JSON.
        run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            tsv_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
            "--ecoff",
            "1.0",
            "--sigma-lab",
            "0.85",
        ])
        .unwrap())
        .unwrap();
        let report_bytes_2 = std::fs::read(&report_path).unwrap();
        assert_eq!(report_bytes_1, report_bytes_2);
    }

    #[test]
    fn mic_audit_cli_jsonl_and_intermediate_collapse_comparison() {
        let dir = tempfile::tempdir().unwrap();
        let orig_path = dir.path().join("cryptic_orig.jsonl");
        let coll_path = dir.path().join("cryptic_collapsed.jsonl");
        let report_path = dir.path().join("collapse_report.json");

        let mut orig = String::new();
        let mut coll = String::new();
        for i in 0..20 {
            orig.push_str(&format!(
                "{{\"sample_id\":\"S_{i:02}\",\"group\":\"CRyPTIC\",\"method\":\"UKMYC\",\"raw_mic_str\":\"0.05\",\"reported_sir\":\"S\"}}\n"
            ));
            coll.push_str(&format!(
                "{{\"sample_id\":\"S_{i:02}\",\"group\":\"CRyPTIC\",\"method\":\"UKMYC\",\"raw_mic_str\":\"0.05\",\"reported_sir\":\"S\"}}\n"
            ));
        }
        for i in 0..12 {
            let mic = if i % 2 == 0 { "0.2" } else { "0.4" };
            orig.push_str(&format!(
                "{{\"sample_id\":\"I_{i:02}\",\"group\":\"CRyPTIC\",\"method\":\"UKMYC\",\"raw_mic_str\":\"{mic}\",\"reported_sir\":\"I\"}}\n"
            ));
            coll.push_str(&format!(
                "{{\"sample_id\":\"I_{i:02}\",\"group\":\"CRyPTIC\",\"method\":\"UKMYC\",\"raw_mic_str\":\"{mic}\",\"reported_sir\":\"R\"}}\n"
            ));
        }
        for i in 0..20 {
            orig.push_str(&format!(
                "{{\"sample_id\":\"R_{i:02}\",\"group\":\"CRyPTIC\",\"method\":\"UKMYC\",\"raw_mic_str\":\"3.2\",\"reported_sir\":\"R\"}}\n"
            ));
            coll.push_str(&format!(
                "{{\"sample_id\":\"R_{i:02}\",\"group\":\"CRyPTIC\",\"method\":\"UKMYC\",\"raw_mic_str\":\"3.2\",\"reported_sir\":\"R\"}}\n"
            ));
        }
        std::fs::write(&orig_path, orig).unwrap();
        std::fs::write(&coll_path, coll).unwrap();

        run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            orig_path.to_str().unwrap(),
            "--compare-input",
            coll_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
        ])
        .unwrap())
        .unwrap();

        let report: grm::mic_forensics::ForensicsReport =
            serde_json::from_slice(&std::fs::read(&report_path).unwrap()).unwrap();
        assert!(report.summary.intermediate_collapse_detected);
        let ic = report.intermediate_collapse.as_ref().unwrap();
        assert_eq!(ic.n_i_collapsed_to_r, 12);
        assert!(ic.silent_i_to_r_collapse);
        assert!((ic.i_to_r_collapse_rate - 1.0).abs() < 1e-12);
    }

    #[test]
    fn mic_audit_cli_rejects_invalid_ecoff_and_sigma() {
        let dir = tempfile::tempdir().unwrap();
        let tsv_path = dir.path().join("tiny.tsv");
        let report_path = dir.path().join("out.json");
        std::fs::write(&tsv_path, "sample_id\tmic\ns1\t1\n").unwrap();

        let bad_ecoff = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            tsv_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
            "--ecoff",
            "0.0",
        ])
        .unwrap());
        assert!(bad_ecoff.is_err());

        let bad_sigma = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            tsv_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
            "--ecoff",
            "1.0",
            "--sigma-lab",
            "-0.5",
        ])
        .unwrap());
        assert!(bad_sigma.is_err());
    }

    #[test]
    fn mic_audit_cli_refuses_to_overwrite_input_or_compare_input() {
        let dir = tempfile::tempdir().unwrap();
        let input_path = dir.path().join("input.tsv");
        let compare_path = dir.path().join("compare.tsv");
        let report_path = dir.path().join("report.json");
        let input_body = "sample_id\tmic\treported_sir\ns1\t1\tS\n";
        let compare_body = "sample_id\tmic\treported_sir\ns1\t1\tR\n";
        std::fs::write(&input_path, input_body).unwrap();
        std::fs::write(&compare_path, compare_body).unwrap();

        // Direct `--out == --input` must fail without touching the input file.
        let err_out_in = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            input_path.to_str().unwrap(),
            "--out",
            input_path.to_str().unwrap(),
        ])
        .unwrap())
        .unwrap_err();
        assert!(
            err_out_in.to_string().contains("overwrite"),
            "unexpected error: {err_out_in}"
        );
        assert_eq!(std::fs::read_to_string(&input_path).unwrap(), input_body);

        // Non-canonical path via missing subdirectory (`missing/../input.tsv`) is also blocked.
        let dotdot_input = dir.path().join("missing").join("..").join("input.tsv");
        let err_dotdot = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            input_path.to_str().unwrap(),
            "--out",
            dotdot_input.to_str().unwrap(),
        ])
        .unwrap());
        assert!(err_dotdot.is_err());
        assert_eq!(std::fs::read_to_string(&input_path).unwrap(), input_body);

        // `--harmonized-out == --input` fails before writing `--out` or overwriting input.
        let err_harm_in = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            input_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
            "--harmonized-out",
            input_path.to_str().unwrap(),
        ])
        .unwrap());
        assert!(err_harm_in.is_err());
        assert_eq!(std::fs::read_to_string(&input_path).unwrap(), input_body);
        assert!(!report_path.exists());

        // `--out == --compare-input` and `--harmonized-out == --compare-input` are also refused.
        let err_out_cmp = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            input_path.to_str().unwrap(),
            "--compare-input",
            compare_path.to_str().unwrap(),
            "--out",
            compare_path.to_str().unwrap(),
        ])
        .unwrap());
        assert!(err_out_cmp.is_err());
        let got_cmp = std::fs::read_to_string(&compare_path).unwrap();
        assert_eq!(got_cmp, compare_body);

        let err_harm_cmp = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            input_path.to_str().unwrap(),
            "--compare-input",
            compare_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
            "--harmonized-out",
            compare_path.to_str().unwrap(),
        ])
        .unwrap());
        assert!(err_harm_cmp.is_err());
        let got_cmp = std::fs::read_to_string(&compare_path).unwrap();
        assert_eq!(got_cmp, compare_body);
        assert!(!report_path.exists());

        // `--out == --harmonized-out` is also refused before touching disk.
        let err_same_out = run(Cli::try_parse_from([
            "grm",
            "mic-audit",
            "--input",
            input_path.to_str().unwrap(),
            "--out",
            report_path.to_str().unwrap(),
            "--harmonized-out",
            report_path.to_str().unwrap(),
        ])
        .unwrap());
        assert!(err_same_out.is_err());
        assert!(!report_path.exists());
    }

    #[test]
    fn dedup_cli_index_and_screen_round_trip() {
        // All inputs, sequences, genome ids, and accessions in this test are synthetic/made-up.
        fn syn_dna(mut state: u64, len: usize) -> String {
            let mut out = String::with_capacity(len);
            for _ in 0..len {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let base = b"ACGT"[((state >> 32) & 3) as usize] as char;
                out.push(base);
            }
            out
        }
        fn syn_num12(mut state: u64) -> u64 {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            900_000_000_000 + (state % 99_999_999_999)
        }

        let dir = tempfile::tempdir().unwrap();
        let ref_fa = dir.path().join("ref_fa");
        let q_fa = dir.path().join("q_fa");
        std::fs::create_dir_all(&ref_fa).unwrap();
        std::fs::create_dir_all(&q_fa).unwrap();

        let ref_id = format!("syn_cli_ref_{:012}", syn_num12(11));
        let q_id = format!("syn_cli_q_{:012}", syn_num12(22));
        let ref_bio = format!("{}{:012}", "SAMN", syn_num12(33));
        let q_bio = format!("{}{:012}", "SAMN", syn_num12(44));
        let seq_a = syn_dna(101, 500);
        let seq_b = syn_dna(202, 500);
        std::fs::write(
            ref_fa.join(format!("{ref_id}.fna")),
            format!(">c1\n{seq_a}\n"),
        )
        .unwrap();
        std::fs::write(q_fa.join(format!("{q_id}.fna")), format!(">c1\n{seq_b}\n")).unwrap();

        let ref_meta = dir.path().join("ref.jsonl");
        std::fs::write(
            &ref_meta,
            format!(
                "{}\n",
                serde_json::json!({
                    "genome_id": ref_id,
                    "species": "Escherichia coli",
                    "biosample_accession": ref_bio,
                })
            ),
        )
        .unwrap();
        let q_meta = dir.path().join("query.jsonl");
        std::fs::write(
            &q_meta,
            format!(
                "{}\n",
                serde_json::json!({
                    "genome_id": q_id,
                    "species": "Escherichia coli",
                    "biosample_accession": q_bio,
                })
            ),
        )
        .unwrap();

        let idx_dir = dir.path().join("idx");
        let out_dir = dir.path().join("out");
        run(Cli::try_parse_from([
            "grm",
            "dedup",
            "index",
            "--metadata",
            ref_meta.to_str().unwrap(),
            "--fasta-dir",
            ref_fa.to_str().unwrap(),
            "--threads",
            "2",
            "--out",
            idx_dir.to_str().unwrap(),
        ])
        .unwrap())
        .unwrap();

        run(Cli::try_parse_from([
            "grm",
            "dedup",
            "screen",
            "--reference",
            idx_dir.to_str().unwrap(),
            "--query",
            q_meta.to_str().unwrap(),
            "--query-fasta-dir",
            q_fa.to_str().unwrap(),
            "--threads",
            "2",
            "--out",
            out_dir.to_str().unwrap(),
        ])
        .unwrap())
        .unwrap();

        let summary: serde_json::Value =
            serde_json::from_slice(&std::fs::read(out_dir.join("summary.json")).unwrap()).unwrap();
        assert_eq!(summary["schema"], grm::dedup::SCREEN_SCHEMA);
        assert_eq!(summary["claim_scope"]["queries_screened"], 1);
        assert_eq!(summary["claim_scope"]["reference_records_checked"], 1);
        assert!(summary["claim_scope"]["checks_run"].is_array());
        assert!(
            !summary["claim_scope"]
                .to_string()
                .contains("zero_detected_overlap")
        );
        assert_eq!(summary["sealed_set_status"], grm::dedup::SEALED_SET_STATUS);
        assert_eq!(summary["funnel"]["total_queries"], 1);
        assert_eq!(summary["funnel"]["certified_clean"], 1);
    }

    /// `grm learn --save-models` needs --force, so no kept report skips its
    /// file, and is refused beside the experiments that write no report or
    /// fit no report's final models.
    #[test]
    fn save_models_needs_force_and_is_refused_beside_the_reportless_experiments() {
        use clap::error::ErrorKind::{ArgumentConflict, MissingRequiredArgument};
        let parse = |extra: &[&str]| {
            let base = ["grm", "learn", "--species", "s", "--save-models", "out"];
            Cli::try_parse_from(base.iter().chain(extra))
                .map(|_| ())
                .map_err(|e| e.kind())
        };
        assert_eq!(parse(&["--force"]), Ok(()));
        assert_eq!(parse(&["--force", "--exp-tie-rule", "exact"]), Ok(()));
        assert_eq!(parse(&[]), Err(MissingRequiredArgument));
        for flag in [
            ["--fold-file", "f"],
            ["--exp-mic", "released"],
            ["--exp-cohort", "c"],
            ["--exp-inputs", "program"],
            ["--exp-screen", "cmh"],
            ["--exp-floor", "3"],
            ["--exp-settings", "d"],
        ] {
            let args = ["--force", flag[0], flag[1]];
            assert_eq!(parse(&args), Err(ArgumentConflict), "{}", flag[0]);
        }
    }
}
