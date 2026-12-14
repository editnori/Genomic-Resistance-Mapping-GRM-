//! Rust Real-Cohort Head-to-Head Benchmark Runner (`v16-bench`).
//!
//! Benchmarks rev14 (`main`) `grm::learn` binary and quantitative MIC baselines
//! side by side against the v16 modules (`staged_resid`, `burden`, `delta_mic`,
//! `tobit`, `bundle`) on standardized `CohortBundle` directories, and includes
//! an unsupervised streaming `build-kmer-cohort` builder for real `.fa.gz`
//! bacterial assemblies.

pub(crate) mod bundle;
mod kmer_build;
pub(crate) mod metrics;
mod report;
pub(crate) mod rev14;
pub(crate) mod v16_arms;

use anyhow::{Context, Result, bail, ensure};
use bundle::CohortBundle;
use clap::{Parser, Subcommand, ValueEnum};
use grm::learn::eval::EvalConfig;
use kmer_build::{BuildKmerCohortOpts, run_build_kmer_cohort};
use metrics::{
    ArmOutputs, evaluate_binary_arm, evaluate_breakpoint_shifts, evaluate_mic_arm,
    evaluate_paired_comparisons,
};
use report::{
    BenchmarkReport, RunConfigSummary, SCHEMA, build_cohort_stats, write_oof_predictions,
    write_results_json, write_summary_markdown,
};
use rev14::{ConceptOnlyMode, Rev14RunConfig, TuningGroupsMode, run_rev14_baselines};
use std::path::PathBuf;
use std::time::Instant;
use v16_arms::{V16Arm, V16RunConfig, run_v16_arm};

#[derive(Parser, Debug)]
#[command(
    name = "v16-bench",
    about = "Real-cohort head-to-head benchmark runner comparing GRM rev14 baselines and v16 arms"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Run head-to-head cross-validated benchmark on a CohortBundle directory.
    Run(RunArgs),
    /// Build a complete CohortBundle by streaming real FASTA/FASTA.GZ assemblies
    /// into unsupervised canonical k-mers combined with optional concept rows.
    BuildKmerCohort(BuildKmerCohortArgs),
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum CliTuningGroups {
    Auto,
    Lineage,
    Study,
    None,
}

impl From<CliTuningGroups> for TuningGroupsMode {
    fn from(v: CliTuningGroups) -> Self {
        match v {
            CliTuningGroups::Auto => TuningGroupsMode::Auto,
            CliTuningGroups::Lineage => TuningGroupsMode::Lineage,
            CliTuningGroups::Study => TuningGroupsMode::Study,
            CliTuningGroups::None => TuningGroupsMode::None,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum CliConceptOnly {
    Auto,
    Always,
    Never,
}

impl From<CliConceptOnly> for ConceptOnlyMode {
    fn from(v: CliConceptOnly) -> Self {
        match v {
            CliConceptOnly::Auto => ConceptOnlyMode::Auto,
            CliConceptOnly::Always => ConceptOnlyMode::Always,
            CliConceptOnly::Never => ConceptOnlyMode::Never,
        }
    }
}

#[derive(Parser, Debug)]
struct RunArgs {
    /// Input CohortBundle directory (manifest.json, samples.tsv, features.tsv, matrix.coo[.gz]).
    #[arg(long)]
    bundle: PathBuf,
    /// Output directory for benchmark_results.json and benchmark_summary.md.
    #[arg(long)]
    out_dir: PathBuf,
    /// Comma-separated arms: rev14,staged_resid,burden,delta_mic,tobit,bundle (or `all`).
    #[arg(long, default_value = "rev14")]
    arms: String,
    /// Column name in samples.tsv containing fold assignments (e.g. `fold` or `l4_holdout_fold`).
    #[arg(long, default_value = "fold")]
    fold_col: String,
    /// Optional single fold id to evaluate as test while all other non-excluded folds train.
    #[arg(long)]
    test_fold: Option<usize>,
    /// Whether to also evaluate rev14 binary learners on the concept-only block.
    #[arg(long, value_enum, default_value_t = CliConceptOnly::Auto)]
    concept_only: CliConceptOnly,
    /// Grouping used for inner tuning folds and validation holdouts.
    #[arg(long, value_enum, default_value_t = CliTuningGroups::Auto)]
    tuning_groups: CliTuningGroups,
    /// Top-k screened features offered to RF, GBT, Lasso, and MIC models (rev14 default: 4000).
    #[arg(long, default_value_t = 4000)]
    screened_features: usize,
    /// Optional override for per-fold min_support (default: rev14 max(3, n_train / 200)).
    #[arg(long)]
    min_support: Option<u32>,
    /// Base RNG seed (rev14 default: 42).
    #[arg(long, default_value_t = 42)]
    seed: u64,
    /// Optional comma-separated log2 breakpoints overriding manifest.shift_breakpoints_log2.
    #[arg(long)]
    shift_breakpoints: Option<String>,
    /// Skip quantitative MIC evaluators.
    #[arg(long, default_value_t = false)]
    skip_mic: bool,
    /// Skip binary classification evaluators.
    #[arg(long, default_value_t = false)]
    skip_binary: bool,
    /// Also write per-sample out-of-fold predictions to oof_predictions.tsv.gz.
    #[arg(long, default_value_t = false)]
    write_oof: bool,
}

#[derive(Parser, Debug)]
struct BuildKmerCohortArgs {
    /// Tab-separated manifest mapping sample_id to FASTA/FASTA.GZ path.
    #[arg(long)]
    fasta_manifest: PathBuf,
    /// Standardized samples.tsv (only sample_idx and sample_id are read; labels are ignored).
    #[arg(long)]
    samples: PathBuf,
    /// Optional concept features.tsv to prepend as `block=concept`.
    #[arg(long)]
    concept_features: Option<PathBuf>,
    /// Optional concept sparse matrix (.coo or .coo.gz) corresponding to --concept-features.
    #[arg(long)]
    concept_coo: Option<PathBuf>,
    /// Canonical k-mer length (5..=32).
    #[arg(long, default_value_t = 31)]
    k: usize,
    /// Minimum genome count required to keep a k-mer (drops singletons/rare k-mers).
    #[arg(long, default_value_t = 3)]
    min_support: u32,
    /// Maximum genome fraction allowed for a k-mer (drops fixed/near-fixed k-mers).
    #[arg(long, default_value_t = 0.98)]
    max_frac: f64,
    /// Output directory for the complete CohortBundle.
    #[arg(long)]
    out_dir: PathBuf,
    /// Species name recorded in manifest.json.
    #[arg(long, default_value = "unknown")]
    species: String,
    /// Drug name recorded in manifest.json.
    #[arg(long, default_value = "unknown")]
    drug: String,
    /// Cohort name recorded in manifest.json (defaults to out-dir basename).
    #[arg(long)]
    cohort_name: Option<String>,
    /// Optional primary clinical breakpoint in log2 mg/L.
    #[arg(long)]
    breakpoint_log2: Option<f64>,
    /// Optional comma-separated shifted breakpoints in log2 mg/L (e.g. `-2,-1,0,1`).
    #[arg(long)]
    shift_breakpoints: Option<String>,
    /// Optional CV scheme description for manifest.json.
    #[arg(long)]
    cv_scheme: Option<String>,
    /// Optional Newick tree file to copy as tree.nwk into the bundle.
    #[arg(long)]
    tree: Option<PathBuf>,
    /// Keep every passing canonical k-mer as a separate row instead of collapsing identical bitsets.
    #[arg(long, default_value_t = false)]
    no_collapse_patterns: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RequestedArm {
    Rev14,
    V16(V16Arm),
}

impl RequestedArm {
    fn as_str(self) -> &'static str {
        match self {
            Self::Rev14 => "rev14",
            Self::V16(a) => a.as_str(),
        }
    }
}

fn parse_arms(spec: &str) -> Result<Vec<RequestedArm>> {
    let mut arms = Vec::new();
    for raw in spec.split(',') {
        let tok = raw.trim().to_ascii_lowercase();
        if tok.is_empty() {
            continue;
        }
        match tok.as_str() {
            "all" => {
                for a in std::iter::once(RequestedArm::Rev14)
                    .chain(V16Arm::ALL.into_iter().map(RequestedArm::V16))
                {
                    if !arms.contains(&a) {
                        arms.push(a);
                    }
                }
            }
            "rev14" => {
                if !arms.contains(&RequestedArm::Rev14) {
                    arms.push(RequestedArm::Rev14);
                }
            }
            other => {
                let v16 = V16Arm::parse(other).with_context(|| {
                    format!(
                        "valid --arms values are rev14,staged_resid,burden,delta_mic,tobit,bundle,all; got {other:?}"
                    )
                })?;
                let wrapped = RequestedArm::V16(v16);
                if !arms.contains(&wrapped) {
                    arms.push(wrapped);
                }
            }
        }
    }
    ensure!(!arms.is_empty(), "--arms must select at least one arm");
    Ok(arms)
}

fn parse_csv_f64(spec: &str) -> Result<Vec<f64>> {
    let mut out = Vec::new();
    for tok in spec.split(',') {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        let v: f64 = t
            .parse()
            .with_context(|| format!("invalid float {t:?} in breakpoint list {spec:?}"))?;
        ensure!(v.is_finite(), "breakpoint value must be finite: {t:?}");
        out.push(v);
    }
    Ok(out)
}

struct BenchmarkRunOpts {
    bundle_dir: PathBuf,
    out_dir: PathBuf,
    arms: Vec<RequestedArm>,
    fold_col: String,
    test_fold: Option<usize>,
    concept_only: ConceptOnlyMode,
    tuning_groups: TuningGroupsMode,
    eval_cfg: EvalConfig,
    min_support_override: Option<u32>,
    shift_breakpoints_override: Option<Vec<f64>>,
    run_binary: bool,
    run_mic: bool,
    write_oof: bool,
}

fn execute_benchmark(opts: &BenchmarkRunOpts) -> Result<(BenchmarkReport, ArmOutputs)> {
    let total_t0 = Instant::now();
    let bundle = CohortBundle::load(&opts.bundle_dir, &opts.fold_col)?;
    let plan = bundle.build_fold_plan(
        opts.test_fold,
        opts.eval_cfg.seed,
        opts.eval_cfg.learner_seed,
        opts.min_support_override,
    )?;

    let shift_breakpoints = opts
        .shift_breakpoints_override
        .clone()
        .unwrap_or_else(|| bundle.manifest.shift_breakpoints_log2.clone());

    let mut all_outputs = ArmOutputs::default();
    for &arm in &opts.arms {
        match arm {
            RequestedArm::Rev14 => {
                let rcfg = Rev14RunConfig {
                    eval: opts.eval_cfg.clone(),
                    tuning_groups: opts.tuning_groups,
                    concept_only: opts.concept_only,
                    run_binary: opts.run_binary,
                    run_mic: opts.run_mic,
                };
                let res = run_rev14_baselines(&bundle, &plan, &rcfg)?;
                all_outputs.extend(res);
            }
            RequestedArm::V16(v16_arm) => {
                let vcfg = V16RunConfig {
                    eval: opts.eval_cfg.clone(),
                    tuning_groups: opts.tuning_groups,
                    run_binary: opts.run_binary,
                    run_mic: opts.run_mic,
                };
                let res = run_v16_arm(v16_arm, &bundle, &plan, &vcfg)?;
                all_outputs.extend(res);
            }
        }
    }

    let binary_results: Vec<_> = all_outputs
        .binary
        .iter()
        .map(|o| evaluate_binary_arm(o, &bundle, &plan))
        .collect();
    let mic_results: Vec<_> = all_outputs
        .mic
        .iter()
        .map(|o| evaluate_mic_arm(o, &bundle, &plan))
        .collect();
    let breakpoint_shift_results = evaluate_breakpoint_shifts(
        &bundle,
        &plan,
        &all_outputs.mic,
        &all_outputs.binary,
        &shift_breakpoints,
    );
    let paired_comparisons = evaluate_paired_comparisons(
        &bundle,
        &plan,
        &all_outputs.binary,
        &binary_results,
        &all_outputs.mic,
        &mic_results,
        opts.eval_cfg.seed,
    );

    let report = BenchmarkReport {
        schema: SCHEMA.to_string(),
        evaluation_revision: grm::analysis::EVALUATION_REVISION,
        cohort: build_cohort_stats(&bundle, &plan, &shift_breakpoints),
        config: RunConfigSummary {
            arms_requested: opts.arms.iter().map(|a| a.as_str().to_string()).collect(),
            seed: opts.eval_cfg.seed,
            screened_features: opts.eval_cfg.screened_features,
            min_support_override: opts.min_support_override,
            tuning_groups: opts.tuning_groups.as_str().to_string(),
            concept_only_mode: opts.concept_only.as_str().to_string(),
            eval_config: opts.eval_cfg.clone(),
        },
        binary_results,
        mic_results,
        breakpoint_shift_results,
        paired_comparisons,
        total_elapsed_ms: total_t0.elapsed().as_secs_f64() * 1000.0,
    };

    std::fs::create_dir_all(&opts.out_dir)
        .with_context(|| format!("create {}", opts.out_dir.display()))?;
    write_results_json(&opts.out_dir, &report)?;
    write_summary_markdown(&opts.out_dir, &report)?;
    if opts.write_oof {
        write_oof_predictions(
            &opts.out_dir,
            &bundle,
            &plan,
            &all_outputs.binary,
            &all_outputs.mic,
        )?;
    }

    Ok((report, all_outputs))
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Command::Run(args) => {
            if args.skip_binary && args.skip_mic {
                bail!("--skip-binary and --skip-mic cannot both be set");
            }
            let arms = parse_arms(&args.arms)?;
            let shift_breakpoints_override = match &args.shift_breakpoints {
                Some(spec) => Some(parse_csv_f64(spec)?),
                None => None,
            };
            let eval_cfg = EvalConfig {
                screened_features: args.screened_features,
                seed: args.seed,
                ..EvalConfig::default()
            };
            let opts = BenchmarkRunOpts {
                bundle_dir: args.bundle,
                out_dir: args.out_dir,
                arms,
                fold_col: args.fold_col,
                test_fold: args.test_fold,
                concept_only: args.concept_only.into(),
                tuning_groups: args.tuning_groups.into(),
                eval_cfg,
                min_support_override: args.min_support,
                shift_breakpoints_override,
                run_binary: !args.skip_binary,
                run_mic: !args.skip_mic,
                write_oof: args.write_oof,
            };
            let (report, _) = execute_benchmark(&opts)?;
            eprintln!(
                "v16-bench: cohort={} ({}/{}) fold_col={} binary_arms={} mic_arms={} shift_bps={} elapsed={:.1}ms -> {}",
                report.cohort.cohort_name,
                report.cohort.species,
                report.cohort.drug,
                report.cohort.fold_col,
                report.binary_results.len(),
                report.mic_results.len(),
                report.breakpoint_shift_results.len(),
                report.total_elapsed_ms,
                opts.out_dir.display()
            );
        }
        Command::BuildKmerCohort(args) => {
            let cohort_name = args.cohort_name.unwrap_or_else(|| {
                args.out_dir
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("cohort")
                    .to_string()
            });
            let shift_breakpoints_log2 = match &args.shift_breakpoints {
                Some(spec) => parse_csv_f64(spec)?,
                None => Vec::new(),
            };
            let opts = BuildKmerCohortOpts {
                fasta_manifest: args.fasta_manifest,
                samples: args.samples,
                concept_features: args.concept_features,
                concept_coo: args.concept_coo,
                k: args.k,
                min_support: args.min_support,
                max_frac: args.max_frac,
                out_dir: args.out_dir,
                species: args.species,
                drug: args.drug,
                cohort_name,
                breakpoint_log2: args.breakpoint_log2,
                shift_breakpoints_log2,
                cv_scheme: args.cv_scheme,
                tree: args.tree,
                collapse_patterns: !args.no_collapse_patterns,
            };
            let summary = run_build_kmer_cohort(&opts)?;
            eprintln!(
                "build-kmer-cohort: samples={} concept_rows={} kmer_rows={} total_features={} kmers_distinct={} kmers_kept={} nnz={} -> {}",
                summary.n_samples,
                summary.concept_rows,
                summary.kmer_rows,
                summary.n_features,
                summary.kmers_distinct,
                summary.kmers_kept,
                summary.nnz,
                summary.out_dir
            );
        }
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::needless_range_loop)]
mod tests {
    use super::*;
    use crate::bundle::{
        FeatureBlock, breakpoint_threshold, mic_truth_at_breakpoint,
        mic_truth_at_breakpoint_with_rule,
    };
    use crate::metrics::{BinaryArmOutput, MicArmOutput};
    use crate::v16_arms::stratified_delta_mic_subset;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use grm::bits::Bits;
    use grm::curate::Censor;
    use grm::dna::KmerSpace;
    use grm::learn::gbt::GbtParams;
    use grm::learn::tree::ForestParams;
    use rand::Rng;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use serde_json::json;
    use std::fs::File;
    use std::io::Write;
    use std::path::Path;

    fn write_gz(path: &Path, text: &str) {
        let f = File::create(path).unwrap();
        let mut enc = GzEncoder::new(f, Compression::fast());
        enc.write_all(text.as_bytes()).unwrap();
        enc.finish().unwrap();
    }

    fn fast_eval_cfg(seed: u64) -> EvalConfig {
        EvalConfig {
            folds: 3,
            inner_folds: 2,
            scm_max_rules: 3,
            cart_max_depth: 4,
            forest: ForestParams {
                n_trees: 25,
                max_depth: 6,
                ..ForestParams::default()
            },
            gbt: GbtParams {
                rounds: 35,
                max_depth: 3,
                patience: 10,
                ..GbtParams::default()
            },
            screened_features: 4000,
            lasso_lambdas: 15,
            seed,
            learner_seed: None,
            tie_rule: grm::learn::tie::TieRule::Float,
        }
    }

    /// Generates a synthetic quantitative cohort bundle on disk with strong
    /// additive concept markers (+2 and +3 log2 MIC), one residual marker (+1),
    /// noise features, mixed censoring (exact / at_most / above), 6 lineages,
    /// both a 3-fold `fold` column and an extra `l4_holdout_fold` column,
    /// an extra unknown column `extra_note`, and an optional `tree.nwk`.
    fn write_synthetic_bundle(dir: &Path, n_samples: usize, gzip_coo: bool) {
        std::fs::create_dir_all(dir).unwrap();
        let concept_rows = 6usize;
        let residual_rows = 24usize;
        let n_features = concept_rows + residual_rows;

        let mut rng = ChaCha8Rng::seed_from_u64(2026);
        let mut mat: Vec<Vec<bool>> = vec![vec![false; n_samples]; n_features];

        // Causal features:
        // f0 (concept): strong resistance driver (+2.0 log2 MIC)
        // f1 (concept): strong resistance driver (+3.0 log2 MIC)
        // f2 (concept): moderate resistance driver (+1.0 log2 MIC)
        // f6 (residual): residual resistance modifier (+1.0 log2 MIC)
        for s in 0..n_samples {
            mat[0][s] = rng.random_bool(0.40);
            mat[1][s] = rng.random_bool(0.32);
            mat[2][s] = rng.random_bool(0.35);
            for f in 3..concept_rows {
                mat[f][s] = rng.random_bool(0.30);
            }
            mat[concept_rows][s] = rng.random_bool(0.35);
            for f in (concept_rows + 1)..n_features {
                mat[f][s] = rng.random_bool(0.25);
            }
        }

        // Write samples.tsv with primary breakpoint = 0.0 (1.0 mg/L; S <= 0, R > 0).
        let mut samples_txt = String::from(
            "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\tl4_holdout_fold\textra_note\n",
        );
        for s in 0..n_samples {
            let lin = (s % 6) as u32;
            let study = (s % 3) as u32;
            let site = (s % 2) as u32;
            let qual = 1u32;
            let cv_fold = (s % 3) as i32;
            // Lineage 4 held out as test ("0"), all others train ("train").
            let l4_fold = if lin == 4 { "0" } else { "train" };

            let true_step: i32 = -2
                + if mat[0][s] { 2 } else { 0 }
                + if mat[1][s] { 3 } else { 0 }
                + if mat[2][s] { 1 } else { 0 }
                + if mat[concept_rows][s] { 1 } else { 0 };

            // Mix exact (~75%), left-censored <= -2 (~12%), and right-censored > 2 (~13%).
            let (censor_str, obs_step, lo_s, hi_s) = if true_step <= -2 && s % 2 == 0 {
                ("at_most", -2, "-inf".to_string(), "-1.5".to_string())
            } else if true_step >= 3 && s % 2 == 0 {
                ("above", 2, "2.5".to_string(), "+inf".to_string())
            } else {
                let c = true_step.clamp(-2, 3);
                (
                    "exact",
                    c,
                    format!("{:.1}", c as f64 - 0.5),
                    format!("{:.1}", c as f64 + 0.5),
                )
            };
            let mg_l = 2.0_f64.powi(obs_step);
            let y_bin = match censor_str {
                "exact" => i32::from(obs_step > 0),
                "at_most" => 0,
                "above" => 1,
                _ => unreachable!(),
            };
            samples_txt.push_str(&format!(
                "{s}\tS{s:04}\t{y_bin}\t{lo_s}\t{hi_s}\t{mg_l}\t{censor_str}\t{lin}\t{study}\t{site}\t{qual}\t{cv_fold}\t{l4_fold}\tok_{s}\n"
            ));
        }
        std::fs::write(dir.join("samples.tsv"), samples_txt).unwrap();

        // Write features.tsv.
        let mut feats_txt =
            String::from("feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state\n");
        for f in 0..n_features {
            if f < concept_rows {
                feats_txt.push_str(&format!(
                    "{f}\tgeneA_var{f}\tconcept\tgeneA\tmissense\tS{f}L\n"
                ));
            } else {
                feats_txt.push_str(&format!("{f}\tkmer_res_{f}\tresidual\tk31\tkmer\tNA\n"));
            }
        }
        std::fs::write(dir.join("features.tsv"), feats_txt).unwrap();

        // Write matrix.coo.gz or matrix.coo.
        let mut coo_txt = String::new();
        for (f, row) in mat.iter().enumerate() {
            for (s, &present) in row.iter().enumerate() {
                if present {
                    coo_txt.push_str(&format!("{f}\t{s}\n"));
                }
            }
        }
        if gzip_coo {
            write_gz(&dir.join("matrix.coo.gz"), &coo_txt);
        } else {
            std::fs::write(dir.join("matrix.coo"), &coo_txt).unwrap();
        }

        // Write manifest.json.
        let manifest = json!({
            "species": "synthetic_tb",
            "drug": "rifampicin",
            "cohort_name": "synth_rif_144",
            "breakpoint_log2": 0.0,
            "shift_breakpoints_log2": [-1.0, 0.0, 1.0],
            "concept_rows": concept_rows,
            "n_samples": n_samples,
            "n_features": n_features,
            "cv_scheme": "3fold_stratified",
            "extra_metadata": "ignored_gracefully"
        });
        std::fs::write(
            dir.join("manifest.json"),
            serde_json::to_string_pretty(&manifest).unwrap(),
        )
        .unwrap();

        // Write optional tree.nwk.
        std::fs::write(dir.join("tree.nwk"), "(S0000:0.1,S0001:0.1):0.0;\n").unwrap();
    }

    #[test]
    fn loads_coo_gz_and_plain_coo_and_supports_fold_col_selection() {
        let tmp = tempfile::tempdir().unwrap();
        let gz_dir = tmp.path().join("gz_bundle");
        let plain_dir = tmp.path().join("plain_bundle");
        write_synthetic_bundle(&gz_dir, 48, true);
        write_synthetic_bundle(&plain_dir, 48, false);

        let b_gz = CohortBundle::load(&gz_dir, "fold").unwrap();
        let b_plain = CohortBundle::load(&plain_dir, "fold").unwrap();

        assert_eq!(b_gz.x.rows, 30);
        assert_eq!(b_gz.x.cols, 48);
        assert_eq!(b_gz.x.data, b_plain.x.data);
        assert_eq!(b_gz.nnz, b_plain.nnz);
        assert_eq!(b_gz.manifest.concept_rows, 6);
        assert_eq!(b_gz.concept_feature_indices, vec![0, 1, 2, 3, 4, 5]);
        assert!(b_gz.tree_newick.is_some());
        assert_eq!(b_gz.features[0].block, FeatureBlock::Concept);
        assert_eq!(b_gz.features[6].block, FeatureBlock::Residual);

        // Standard 3-fold plan.
        let plan_cv = b_gz.build_fold_plan(None, 42, None, None).unwrap();
        assert_eq!(plan_cv.fold_ids, vec![0, 1, 2]);
        assert_eq!(plan_cv.binary_folds.len(), 3);
        assert_eq!(plan_cv.binary_folds[0].test.count(), 16);
        assert_eq!(plan_cv.binary_folds[0].train.count(), 32);

        // Leave-Lineage-4-Out via --fold-col l4_holdout_fold.
        let b_l4 = CohortBundle::load(&gz_dir, "l4_holdout_fold").unwrap();
        let plan_l4 = b_l4.build_fold_plan(None, 42, None, None).unwrap();
        assert_eq!(plan_l4.fold_ids, vec![0]);
        assert_eq!(plan_l4.binary_folds.len(), 1);
        assert_eq!(plan_l4.binary_folds[0].test.count(), 8);
        assert_eq!(plan_l4.binary_folds[0].train.count(), 40);
        for i in plan_l4.binary_folds[0].test.iter_ones() {
            assert_eq!(b_l4.lineage_ids[i], 4);
        }
        for i in plan_l4.binary_folds[0].train.iter_ones() {
            assert_ne!(b_l4.lineage_ids[i], 4);
        }

        // Single-fold filter via --test-fold 1 on standard 3-fold column.
        let plan_single = b_gz.build_fold_plan(Some(1), 42, None, None).unwrap();
        assert_eq!(plan_single.fold_ids, vec![1]);
        assert_eq!(plan_single.binary_folds.len(), 1);
        assert_eq!(plan_single.binary_folds[0].test.count(), 16);
        assert_eq!(plan_single.binary_folds[0].train.count(), 32);
    }

    #[test]
    fn build_kmer_cohort_streams_fa_gz_unsupervised_and_roundtrips() {
        let tmp = tempfile::tempdir().unwrap();
        let asm_dir = tmp.path().join("assemblies");
        std::fs::create_dir_all(&asm_dir).unwrap();

        let k = 31usize;
        let space = KmerSpace::new(k);
        // Distinct 31-mers built from non-overlapping sequences:
        // core_seq: present in ALL 10 samples (should be dropped by max_frac=0.90)
        // group_seq: present in samples 0..5 (support=5 -> kept!)
        // singleton_seq: present only in sample 0 (support=1 -> dropped by min_support=3!)
        // rc_test_seq: forward in samples 5,6,7 and reverse-complement in samples 8,9 (support=5 -> kept!)
        let core_seq = "ACGTACGTACGTACGTACGTACGTACGTACG";
        let group_seq = "TTTTAAAACCCCGGGGTTTTAAAACCCCGGG";
        let singleton_seq = "ACACACACACACACACACACACACACACACA";
        let rc_fwd = "GGCTTAGCTAGCTAGCATCGATCGATCGATC";
        let rc_rev = space.decode(space.reverse_complement(
            // Pack rc_fwd directly by taking non-canonical forward bits:
            rc_fwd.bytes().fold(0u64, |acc, b| {
                let c = match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => unreachable!(),
                };
                (acc << 2) | c
            }),
        ));
        assert_eq!(core_seq.len(), k);
        assert_eq!(group_seq.len(), k);
        assert_eq!(singleton_seq.len(), k);
        assert_eq!(rc_fwd.len(), k);
        assert_eq!(rc_rev.len(), k);

        let n_samples = 10usize;
        let mut fasta_manifest = String::from("sample_id\tfasta_path\n");
        let mut samples_tsv = String::from(
            "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\n",
        );
        let mut samples_tsv_flipped_labels = String::from(
            "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\n",
        );

        for s in 0..n_samples {
            let sid = format!("G{s:02}");
            let fa_path = asm_dir.join(format!("{sid}.contigs.fa.gz"));
            let mut fa = format!(">c_core\n{core_seq}\n");
            if s < 5 {
                fa.push_str(&format!(">c_grp\n{group_seq}\n"));
            }
            if s == 0 {
                fa.push_str(&format!(">c_single\n{singleton_seq}\n"));
            }
            if (5..=7).contains(&s) {
                fa.push_str(&format!(">c_rc\n{rc_fwd}\n"));
            } else if (8..=9).contains(&s) {
                fa.push_str(&format!(">c_rc\n{rc_rev}\n"));
            }
            write_gz(&fa_path, &fa);
            fasta_manifest.push_str(&format!("{sid}\t{}\n", fa_path.display()));

            let yb = i32::from(s < 5);
            let yb_flip = 1 - yb;
            samples_tsv.push_str(&format!(
                "{s}\t{sid}\t{yb}\tNA\tNA\tNA\tNA\t{}\t0\t0\t1\t{}\n",
                s % 3,
                s % 2
            ));
            samples_tsv_flipped_labels.push_str(&format!(
                "{s}\t{sid}\t{yb_flip}\tNA\tNA\tNA\tNA\t{}\t0\t0\t1\t{}\n",
                s % 3,
                s % 2
            ));
        }

        let manifest_path = tmp.path().join("fastas.tsv");
        let samples_path = tmp.path().join("samples.tsv");
        let samples_flip_path = tmp.path().join("samples_flip.tsv");
        std::fs::write(&manifest_path, fasta_manifest).unwrap();
        std::fs::write(&samples_path, samples_tsv).unwrap();
        std::fs::write(&samples_flip_path, samples_tsv_flipped_labels).unwrap();

        // Concept features (2 rows) + gzipped concept COO.
        let c_feat_path = tmp.path().join("concept_features.tsv");
        std::fs::write(
            &c_feat_path,
            "feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state\n\
             0\trpoB_S450L\tconcept\trpoB\tmissense\tS450L\n\
             1\tkatG_S315T\tconcept\tkatG\tmissense\tS315T\n",
        )
        .unwrap();
        let c_coo_path = tmp.path().join("concept.coo.gz");
        write_gz(&c_coo_path, "0\t0\n0\t1\n0\t2\n1\t5\n1\t6\n");

        let out_a = tmp.path().join("cohort_a");
        let out_b = tmp.path().join("cohort_b");

        let make_opts = |samples: PathBuf, out_dir: PathBuf| BuildKmerCohortOpts {
            fasta_manifest: manifest_path.clone(),
            samples,
            concept_features: Some(c_feat_path.clone()),
            concept_coo: Some(c_coo_path.clone()),
            k,
            min_support: 3,
            max_frac: 0.90,
            out_dir,
            species: "mtb".to_string(),
            drug: "rif".to_string(),
            cohort_name: "kmer_test".to_string(),
            breakpoint_log2: Some(0.0),
            shift_breakpoints_log2: vec![-1.0, 0.0, 1.0],
            cv_scheme: Some("2fold".to_string()),
            tree: None,
            collapse_patterns: false,
        };

        let sum_a = run_build_kmer_cohort(&make_opts(samples_path, out_a.clone())).unwrap();
        let _sum_b = run_build_kmer_cohort(&make_opts(samples_flip_path, out_b.clone())).unwrap();

        // Core k-mer (support=10 > 9) and singleton (support=1 < 3) must be dropped;
        // group_seq (support=5) and canonical rc_fwd/rc_rev (support=5 across strands) must survive.
        assert_eq!(sum_a.concept_rows, 2);
        assert_eq!(sum_a.kmer_rows, 2);
        assert_eq!(sum_a.n_features, 4);
        assert_eq!(sum_a.kmers_distinct, 4);
        assert_eq!(sum_a.kmers_kept, 2);

        // Strictly unsupervised: flipping all labels yields identical features & matrix.
        assert_eq!(
            std::fs::read(out_a.join("features.tsv")).unwrap(),
            std::fs::read(out_b.join("features.tsv")).unwrap()
        );
        let bundle_a = CohortBundle::load(&out_a, "fold").unwrap();
        let bundle_b = CohortBundle::load(&out_b, "fold").unwrap();
        assert_eq!(bundle_a.x.data, bundle_b.x.data);
        assert_eq!(bundle_a.manifest.concept_rows, 2);
        assert_eq!(bundle_a.features[0].name, "rpoB_S450L");
        assert_eq!(bundle_a.features[0].block, FeatureBlock::Concept);
        assert_eq!(bundle_a.features[1].name, "katG_S315T");
        assert_eq!(bundle_a.features[1].block, FeatureBlock::Concept);
        assert_eq!(bundle_a.features[2].block, FeatureBlock::Residual);
        assert_eq!(bundle_a.features[3].block, FeatureBlock::Residual);

        // Verify concept bits and canonical strand-invariant k-mer bits.
        assert!(bundle_a.x.get(0, 0) && bundle_a.x.get(0, 2) && !bundle_a.x.get(0, 5));
        assert!(bundle_a.x.get(1, 5) && bundle_a.x.get(1, 6) && !bundle_a.x.get(1, 0));

        let canon_group = space.decode(space.canonical(group_seq).unwrap());
        let canon_rc = space.decode(space.canonical(rc_fwd).unwrap());
        let row_group = bundle_a
            .features
            .iter()
            .position(|f| f.name == canon_group)
            .expect("group k-mer present");
        let row_rc = bundle_a
            .features
            .iter()
            .position(|f| f.name == canon_rc)
            .expect("canonical rc k-mer present");
        for s in 0..n_samples {
            assert_eq!(bundle_a.x.get(row_group, s), s < 5);
            assert_eq!(bundle_a.x.get(row_rc, s), s >= 5);
        }
    }

    #[test]
    fn rev14_cv_and_breakpoint_shift_metrics_and_v16_hooks_end_to_end() {
        let tmp = tempfile::tempdir().unwrap();
        let bundle_dir = tmp.path().join("cohort");
        let out_dir_1 = tmp.path().join("out_run1");
        let out_dir_2 = tmp.path().join("out_run2");
        write_synthetic_bundle(&bundle_dir, 144, true);

        let make_opts = |out_dir: PathBuf| BenchmarkRunOpts {
            bundle_dir: bundle_dir.clone(),
            out_dir,
            arms: parse_arms("rev14,staged_resid,burden,delta_mic,tobit,bundle").unwrap(),
            fold_col: "fold".to_string(),
            test_fold: None,
            concept_only: ConceptOnlyMode::Auto,
            tuning_groups: TuningGroupsMode::Auto,
            eval_cfg: fast_eval_cfg(42),
            min_support_override: None,
            shift_breakpoints_override: None,
            run_binary: true,
            run_mic: true,
            write_oof: true,
        };

        let (rep1, out1) = execute_benchmark(&make_opts(out_dir_1.clone())).unwrap();
        let (rep2, out2) = execute_benchmark(&make_opts(out_dir_2.clone())).unwrap();

        // 5 full rev14 binary + 5 concept-only rev14 binary + 3 live v16 binary arms.
        assert_eq!(rep1.binary_results.len(), 13);
        // 3 rev14 MIC + 4 live v16 MIC arms.
        assert_eq!(rep1.mic_results.len(), 7);

        // Verify all 10 rev14 binary models succeeded with strong signal recovery.
        for name in [
            "rev14_scm",
            "rev14_cart",
            "rev14_rf",
            "rev14_gbt",
            "rev14_lasso",
            "rev14_scm_concept",
            "rev14_cart_concept",
            "rev14_rf_concept",
            "rev14_gbt_concept",
            "rev14_lasso_concept",
        ] {
            let r = rep1
                .binary_results
                .iter()
                .find(|x| x.arm == name)
                .unwrap_or_else(|| panic!("missing binary arm {name}"));
            assert_eq!(r.status, "ok", "{name}: {:?}", r.unavailable_reason);
            assert_eq!(r.supervision, "binary_only", "{name}");
            let m = r.metrics.as_ref().unwrap();
            assert_eq!(m.n, 144);
            assert!(m.ba > 0.75, "{name} BA={}", m.ba);
            assert!(m.vme >= 0.0 && m.vme <= 1.0);
            assert!(m.me >= 0.0 && m.me <= 1.0);
        }

        // Verify all 3 rev14 MIC arms ran through micplan and recovered quantitative MIC.
        for name in [
            "rev14_mic_released",
            "rev14_mic_aft",
            "rev14_mic_linear_aft",
        ] {
            let r = rep1
                .mic_results
                .iter()
                .find(|x| x.arm == name)
                .unwrap_or_else(|| panic!("missing mic arm {name}"));
            assert_eq!(r.status, "ok", "{name}: {:?}", r.unavailable_reason);
            let m = r.metrics.as_ref().unwrap();
            assert_eq!(m.n, 144);
            assert!(
                m.rmse_censored.is_finite() && m.rmse_censored < 1.5,
                "{name} rmse={}",
                m.rmse_censored
            );
            assert!(m.rmse_exact.unwrap().is_finite());
            assert!(m.rmse_right_censored.unwrap().is_finite());
            assert!(
                m.ea_exact.unwrap() > 0.70,
                "{name} ea_exact={:?}",
                m.ea_exact
            );
            assert!(m.ea_all > 0.70, "{name} ea_all={}", m.ea_all);
            if name != "rev14_mic_released" {
                assert!(m.interval_nll.unwrap().is_finite());
                assert_eq!(m.interval_nll_family.as_deref(), Some("logistic_integer"));
                assert!(m.mean_sigma.unwrap() > 0.0);
            } else {
                assert!(m.interval_nll.is_none());
                assert_eq!(m.interval_nll_family, None);
            }
        }

        // Verify live v16 binary arms succeeded and recorded inspectable fold_meta.
        for name in [
            "v16_staged_resid",
            "v16_burden_neighborhood",
            "v16_unified_binary",
        ] {
            let r = rep1
                .binary_results
                .iter()
                .find(|x| x.arm == name)
                .unwrap_or_else(|| panic!("missing v16 binary arm {name}"));
            assert_eq!(r.status, "ok", "{name}: {:?}", r.unavailable_reason);
            let expected_sup = if name == "v16_unified_binary" {
                "mic_assisted"
            } else {
                "binary_only"
            };
            assert_eq!(r.supervision, expected_sup, "{name}");
            assert_eq!(r.failed_folds, 0);
            assert_eq!(r.fold_meta.len(), 3, "{name} must record per-fold metadata");
            let m = r.metrics.as_ref().unwrap();
            assert_eq!(m.n, 144);
            assert!(m.ba > 0.75, "{name} BA={}", m.ba);
        }

        // Verify live v16 MIC arms succeeded, recorded convergence/fallback metadata, and recovered MIC.
        for name in [
            "v16_delta_mic_tobit",
            "v16_tobit_concept",
            "v16_tobit_full",
            "v16_tobit_re",
        ] {
            let r = rep1
                .mic_results
                .iter()
                .find(|x| x.arm == name)
                .unwrap_or_else(|| panic!("missing v16 mic arm {name}"));
            if name == "v16_delta_mic_tobit" {
                assert!(
                    r.status == "ok" || r.status == "fallback",
                    "{name}: unexpected status {} ({:?})",
                    r.status,
                    r.unavailable_reason
                );
            } else {
                assert_eq!(r.status, "ok", "{name}: {:?}", r.unavailable_reason);
            }
            let m = r.metrics.as_ref().unwrap();
            assert_eq!(m.n, 144);
            assert!(
                m.rmse_censored.is_finite() && m.rmse_censored < 1.5,
                "{name} rmse={}",
                m.rmse_censored
            );
            assert_eq!(
                m.interval_nll_family.as_deref(),
                Some("gaussian_continuous"),
                "{name}"
            );
            assert!(
                m.ea_exact.unwrap() > 0.70,
                "{name} ea_exact={:?}",
                m.ea_exact
            );
            assert!(m.ea_all > 0.70, "{name} ea_all={}", m.ea_all);
            if name == "v16_tobit_re" {
                assert_eq!(r.all_folds_converged, Some(true));
            } else {
                assert_eq!(r.all_folds_converged, None);
            }
            if name == "v16_delta_mic_tobit" {
                assert!(
                    r.fold_meta
                        .iter()
                        .all(|fm| fm.get("tree_source").and_then(|v| v.as_str())
                            == Some("upgma_neutral_bg")
                            && fm.get("fell_back_to_concept_tobit").is_some())
                );
            }
        }

        // Verify paired bootstrap 95% CI comparisons are populated and bit-identical across runs.
        let bin_cmp1 = rep1
            .paired_comparisons
            .best_v16_binary_vs_best_rev14
            .as_ref()
            .expect("binary paired comparison present");
        let bin_cmp2 = rep2
            .paired_comparisons
            .best_v16_binary_vs_best_rev14
            .as_ref()
            .unwrap();
        assert_ne!(bin_cmp1.v16_arm, "v16_unified_binary");
        assert_eq!(bin_cmp1.resampling_unit, "lineage_cluster");
        assert!(bin_cmp1.post_selection_adjusted);
        assert_eq!(bin_cmp1.n_paired, 144);
        assert!(bin_cmp1.ci95_low <= bin_cmp1.ci95_high);
        assert_eq!(bin_cmp1.ci95_low.to_bits(), bin_cmp2.ci95_low.to_bits());
        assert_eq!(bin_cmp1.ci95_high.to_bits(), bin_cmp2.ci95_high.to_bits());

        let ma_cmp1 = rep1
            .paired_comparisons
            .best_mic_assisted_binary_vs_rev14_aft
            .as_ref()
            .expect("mic-assisted binary paired comparison present");
        let ma_cmp2 = rep2
            .paired_comparisons
            .best_mic_assisted_binary_vs_rev14_aft
            .as_ref()
            .unwrap();
        assert_eq!(ma_cmp1.v16_arm, "v16_unified_binary");
        assert!(
            matches!(
                ma_cmp1.rev14_arm.as_str(),
                "rev14_mic_aft" | "rev14_mic_linear_aft"
            ),
            "unexpected rev14 AFT arm: {}",
            ma_cmp1.rev14_arm
        );
        assert_eq!(ma_cmp1.resampling_unit, "lineage_cluster");
        assert!(ma_cmp1.post_selection_adjusted);
        assert_eq!(ma_cmp1.ci95_low.to_bits(), ma_cmp2.ci95_low.to_bits());
        assert_eq!(ma_cmp1.ci95_high.to_bits(), ma_cmp2.ci95_high.to_bits());

        let mic_cmp1 = rep1
            .paired_comparisons
            .best_v16_mic_vs_best_rev14
            .as_ref()
            .expect("mic paired comparison present");
        let mic_cmp2 = rep2
            .paired_comparisons
            .best_v16_mic_vs_best_rev14
            .as_ref()
            .unwrap();
        assert_eq!(mic_cmp1.resampling_unit, "lineage_cluster");
        assert!(mic_cmp1.post_selection_adjusted);
        assert_eq!(mic_cmp1.n_paired, 144);
        assert!(mic_cmp1.ci95_low <= mic_cmp1.ci95_high);
        assert_eq!(mic_cmp1.ci95_low.to_bits(), mic_cmp2.ci95_low.to_bits());
        assert_eq!(mic_cmp1.ci95_high.to_bits(), mic_cmp2.ci95_high.to_bits());

        // Verify zero-retraining breakpoint portability across [-1.0, 0.0, 1.0]:
        // Both quantitative MIC models AND frozen rev14_gbt/rev14_lasso appear in every table,
        // and at shifted breakpoints (-1.0, +1.0) quantitative MIC AFT beats frozen binary GBT on BA.
        assert_eq!(rep1.breakpoint_shift_results.len(), 3);
        for tbl in &rep1.breakpoint_shift_results {
            assert!(
                tbl.models
                    .iter()
                    .any(|m| m.arm == "rev14_mic_aft" && m.model_type == "quantitative_mic")
            );
            assert!(
                tbl.models
                    .iter()
                    .any(|m| m.arm == "rev14_mic_linear_aft" && m.model_type == "quantitative_mic")
            );
            assert!(
                tbl.models
                    .iter()
                    .any(|m| m.arm == "rev14_mic_released" && m.model_type == "quantitative_mic")
            );
            assert!(
                tbl.models
                    .iter()
                    .any(|m| m.arm == "rev14_gbt" && m.model_type == "frozen_binary")
            );
            assert!(
                tbl.models
                    .iter()
                    .any(|m| m.arm == "rev14_lasso" && m.model_type == "frozen_binary")
            );
        }
        let shifted_low = &rep1.breakpoint_shift_results[0]; // bp = -1.0 (shifted down 1 dil)
        let aft_low = shifted_low
            .models
            .iter()
            .find(|m| m.arm == "rev14_mic_aft")
            .unwrap();
        let gbt_low = shifted_low
            .models
            .iter()
            .find(|m| m.arm == "rev14_gbt")
            .unwrap();
        assert!(
            aft_low.ba > gbt_low.ba,
            "expected quantitative AFT (BA={:.3}) to outperform frozen binary GBT (BA={:.3}) at shifted bp=-1.0",
            aft_low.ba,
            gbt_low.ba
        );

        // Verify output files written cleanly.
        assert!(out_dir_1.join("benchmark_results.json").exists());
        assert!(out_dir_1.join("benchmark_summary.md").exists());
        assert!(out_dir_1.join("oof_predictions.tsv.gz").exists());
        let md = std::fs::read_to_string(out_dir_1.join("benchmark_summary.md")).unwrap();
        assert!(md.contains("Retrospective Head-to-Head Benchmark"));
        assert!(md.contains("Zero-Retraining Breakpoint Portability"));
        assert!(md.contains("rev14_mic_aft"));
        assert!(md.contains("rev14_gbt"));

        // Verify deterministic bit-for-bit repeatability across runs!
        assert_eq!(out1.binary.len(), out2.binary.len());
        for (a, b) in out1.binary.iter().zip(&out2.binary) {
            assert_eq!(a.arm_name, b.arm_name);
            assert_eq!(a.oof_scores.len(), b.oof_scores.len());
            for (x, y) in a.oof_scores.iter().zip(&b.oof_scores) {
                assert_eq!(
                    x.map(f64::to_bits),
                    y.map(f64::to_bits),
                    "binary {}",
                    a.arm_name
                );
            }
        }
        for (a, b) in out1.mic.iter().zip(&out2.mic) {
            assert_eq!(a.arm_name, b.arm_name);
            for (x, y) in a.oof_pred_log2.iter().zip(&b.oof_pred_log2) {
                assert_eq!(
                    x.map(f64::to_bits),
                    y.map(f64::to_bits),
                    "mic pred {}",
                    a.arm_name
                );
            }
            for (x, y) in a.oof_sigma.iter().zip(&b.oof_sigma) {
                assert_eq!(
                    x.map(f64::to_bits),
                    y.map(f64::to_bits),
                    "mic sigma {}",
                    a.arm_name
                );
            }
        }
        for (t1, t2) in rep1
            .breakpoint_shift_results
            .iter()
            .zip(&rep2.breakpoint_shift_results)
        {
            for (m1, m2) in t1.models.iter().zip(&t2.models) {
                assert_eq!(m1.ba.to_bits(), m2.ba.to_bits());
                assert_eq!(m1.log_loss.to_bits(), m2.log_loss.to_bits());
                assert_eq!(m1.vme.to_bits(), m2.vme.to_bits());
                assert_eq!(m1.me.to_bits(), m2.me.to_bits());
            }
        }
    }

    #[test]
    fn mic_censoring_metrics_and_breakpoint_ambiguity_are_exact() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("mini");
        std::fs::create_dir_all(&dir).unwrap();
        // 4 samples covering Exact, AtMost (<= 0), Above (> 1), and Exact (2).
        std::fs::write(
            dir.join("samples.tsv"),
            "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\n\
             0\tS0\t0\t-1.5\t-0.5\t0.5\texact\t0\t0\t0\t1\t0\n\
             1\tS1\t0\t-inf\t0.5\t1.0\tat_most\t1\t0\t0\t1\t0\n\
             2\tS2\t1\t1.5\t+inf\t2.0\tabove\t0\t0\t0\t1\t0\n\
             3\tS3\t1\t1.5\t2.5\t4.0\texact\t1\t0\t0\t1\t0\n\
             4\tS4\t0\t-1.5\t-0.5\t0.5\texact\t0\t0\t0\t1\ttrain\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("features.tsv"),
            "feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state\n\
             0\tf0\tconcept\tg\tamr\tNA\n",
        )
        .unwrap();
        std::fs::write(dir.join("matrix.coo"), "0\t2\n0\t3\n").unwrap();
        std::fs::write(
            dir.join("manifest.json"),
            r#"{"species":"sp","drug":"dr","cohort_name":"mini","breakpoint_log2":0.0,"shift_breakpoints_log2":[-1.0,0.0,2.0],"concept_rows":1,"n_samples":5,"n_features":1}"#,
        )
        .unwrap();

        let bundle = CohortBundle::load(&dir, "fold").unwrap();
        let plan = bundle.build_fold_plan(None, 42, None, None).unwrap();

        // Check ground-truth censoring ambiguity at each shifted breakpoint:
        // At bp = -1.0 (0.5 mg/L): S0 exact -1 -> S; S1 at_most 0 -> AMBIGUOUS (None);
        // S2 above 1 -> R; S3 exact 2 -> R.
        assert_eq!(
            mic_truth_at_breakpoint(&bundle.samples[0], -1.0),
            Some(false)
        );
        assert_eq!(mic_truth_at_breakpoint(&bundle.samples[1], -1.0), None);
        assert_eq!(
            mic_truth_at_breakpoint(&bundle.samples[2], -1.0),
            Some(true)
        );
        assert_eq!(
            mic_truth_at_breakpoint(&bundle.samples[3], -1.0),
            Some(true)
        );
        assert_eq!(bundle.samples[2].mic.unwrap().censor, Censor::Above);

        // At bp = 2.0 (4.0 mg/L): S0 -> S; S1 at_most 0 -> S; S2 above 1 (>2, could be 4 or 8) -> AMBIGUOUS (None); S3 exact 2 -> S.
        assert_eq!(
            mic_truth_at_breakpoint(&bundle.samples[1], 2.0),
            Some(false)
        );
        assert_eq!(mic_truth_at_breakpoint(&bundle.samples[2], 2.0), None);
        assert_eq!(
            mic_truth_at_breakpoint(&bundle.samples[3], 2.0),
            Some(false)
        );

        // Hand-verified predictions on test samples 0..4:
        // S0 exact -1.0, pred -1.0 -> err 0.0 (EA ok)
        // S1 at_most 0.0, pred 1.0 -> hinge err = max(0, 1.0 - 0.0) = 1.0 (EA ok: 1 <= 0 + 1)
        // S2 above 1.0 (bound v+1 = 2.0), pred 1.0 -> hinge err = max(0, 2.0 - 1.0) = 1.0 (EA ok: 1 >= 1)
        // S3 exact 2.0, pred 4.0 -> err 2.0 (EA miss: |4 - 2| = 2 > 1)
        let mic_out = MicArmOutput {
            arm_name: "hand".to_string(),
            family: "test".to_string(),
            feature_block: "full".to_string(),
            oof_pred_log2: vec![Some(-1.0), Some(1.0), Some(1.0), Some(4.0), None],
            oof_sigma: vec![Some(1.0), Some(1.0), Some(1.0), Some(1.0), None],
            cutoff_offset: 0.5,
            use_normal_cdf: false,
            fold_complexity: vec![1.0],
            fold_fit_ms: vec![1.0],
            fallback_folds: 0,
            fold_meta: vec![],
            unavailable_reason: None,
        };
        let report = evaluate_mic_arm(&mic_out, &bundle, &plan);
        let m = report.metrics.unwrap();
        assert_eq!((m.n, m.n_exact, m.n_at_most, m.n_above), (4, 2, 1, 1));
        // rmse_censored = sqrt((0 + 1 + 1 + 4) / 4) = sqrt(1.5)
        assert!((m.rmse_censored - 1.5_f64.sqrt()).abs() < 1e-12);
        // rmse_exact = sqrt((0 + 4) / 2) = sqrt(2.0)
        assert!((m.rmse_exact.unwrap() - 2.0_f64.sqrt()).abs() < 1e-12);
        // rmse_right_censored = sqrt(1.0 / 1) = 1.0
        assert!((m.rmse_right_censored.unwrap() - 1.0).abs() < 1e-12);
        // ea_exact = 1/2, ea_all = 3/4
        assert!((m.ea_exact.unwrap() - 0.5).abs() < 1e-12);
        assert!((m.ea_all - 0.75).abs() < 1e-12);
        assert!(m.interval_nll.unwrap() > 0.0 && m.interval_nll.unwrap().is_finite());

        // Breakpoint shift table at bp = -1.0 must exclude the 1 ambiguous sample (S1).
        let shifts = evaluate_breakpoint_shifts(&bundle, &plan, &[mic_out], &[], &[-1.0, 0.0]);
        assert_eq!(shifts[0].n_evaluable, 3);
        assert_eq!(shifts[0].n_ambiguous_censored, 1);
        assert_eq!(shifts[1].n_evaluable, 4);
        assert_eq!(shifts[1].n_ambiguous_censored, 0);
    }

    #[test]
    fn leave_lineage_4_out_runs_cleanly_end_to_end() {
        let tmp = tempfile::tempdir().unwrap();
        let bundle_dir = tmp.path().join("cohort_l4");
        let out_dir = tmp.path().join("out_l4");
        write_synthetic_bundle(&bundle_dir, 144, true);

        let opts = BenchmarkRunOpts {
            bundle_dir,
            out_dir: out_dir.clone(),
            arms: parse_arms("rev14").unwrap(),
            fold_col: "l4_holdout_fold".to_string(),
            test_fold: None,
            concept_only: ConceptOnlyMode::Auto,
            tuning_groups: TuningGroupsMode::Lineage,
            eval_cfg: fast_eval_cfg(42),
            min_support_override: None,
            shift_breakpoints_override: None,
            run_binary: true,
            run_mic: true,
            write_oof: false,
        };
        let (rep, _) = execute_benchmark(&opts).unwrap();
        assert_eq!(rep.cohort.fold_col, "l4_holdout_fold");
        assert_eq!(rep.cohort.folds.len(), 1);
        assert_eq!(rep.cohort.n_binary_tested, 24);
        assert_eq!(rep.cohort.n_mic_tested, 24);
        let gbt = rep
            .binary_results
            .iter()
            .find(|r| r.arm == "rev14_gbt")
            .unwrap();
        assert_eq!(gbt.status, "ok");
        assert!(gbt.metrics.as_ref().unwrap().ba > 0.70);
        let aft = rep
            .mic_results
            .iter()
            .find(|r| r.arm == "rev14_mic_aft")
            .unwrap();
        assert_eq!(aft.status, "ok");
        assert!(aft.metrics.as_ref().unwrap().ea_all > 0.65);
        assert!(out_dir.join("benchmark_results.json").exists());
        assert!(out_dir.join("benchmark_summary.md").exists());
    }

    #[test]
    fn mic_scoring_is_identical_across_normal_and_aft_conventions() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("parity");
        std::fs::create_dir_all(&dir).unwrap();
        // Broth-dilution (v - 1, v] intervals in samples.tsv (cutoff_offset = 0.0 for v16).
        std::fs::write(
            dir.join("samples.tsv"),
            "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\n\
             0\tS0\t0\t-2.0\t-1.0\t0.5\texact\t0\t0\t0\t1\t0\n\
             1\tS1\t0\t-inf\t0.0\t1.0\tat_most\t1\t0\t0\t1\t0\n\
             2\tS2\t1\t1.0\t+inf\t2.0\tabove\t0\t0\t0\t1\t0\n\
             3\tS3\t1\t1.0\t2.0\t4.0\texact\t1\t0\t0\t1\t0\n\
             4\tS4\t0\t-2.0\t-1.0\t0.5\texact\t0\t0\t0\t1\ttrain\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("features.tsv"),
            "feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state\n0\tf0\tconcept\tg\tamr\tNA\n",
        )
        .unwrap();
        std::fs::write(dir.join("matrix.coo"), "0\t2\n0\t3\n").unwrap();
        std::fs::write(
            dir.join("manifest.json"),
            r#"{"species":"sp","drug":"dr","cohort_name":"parity","breakpoint_log2":0.0,"shift_breakpoints_log2":[0.0],"concept_rows":1,"n_samples":5,"n_features":1}"#,
        )
        .unwrap();

        let bundle = CohortBundle::load(&dir, "fold").unwrap();
        let plan = bundle.build_fold_plan(None, 42, None, None).unwrap();

        // Identical effective predictions on the printed well coordinate:
        // S0 exact -1 (pred +0.1 -> |err| = 1.1 -> EA MISS without .round() distortion),
        // S1 at_most 0 (pred +1.0 -> hinge = 1.0 -> EA OK),
        // S2 above 1 (bound 2, pred +1.0 -> hinge = 1.0 -> EA OK),
        // S3 exact 2 (pred +2.4 -> |err| = 0.4 -> EA OK).
        let rev14_out = MicArmOutput {
            arm_name: "rev14_mic_aft".to_string(),
            family: "rev14".to_string(),
            feature_block: "full".to_string(),
            oof_pred_log2: vec![Some(0.1), Some(1.0), Some(1.0), Some(2.4), None],
            oof_sigma: vec![Some(1.0), Some(1.0), Some(1.0), Some(1.0), None],
            cutoff_offset: 0.5,
            use_normal_cdf: false,
            fold_complexity: vec![1.0],
            fold_fit_ms: vec![1.0],
            fallback_folds: 0,
            fold_meta: vec![],
            unavailable_reason: None,
        };
        // Same predictions shifted by -0.5 into (v - 1, v] latent space (`cutoff_offset = 0.0`).
        let v16_out = MicArmOutput {
            arm_name: "v16_tobit_concept".to_string(),
            family: "v16".to_string(),
            feature_block: "concept".to_string(),
            oof_pred_log2: vec![Some(-0.4), Some(0.5), Some(0.5), Some(1.9), None],
            oof_sigma: vec![Some(1.0), Some(1.0), Some(1.0), Some(1.0), None],
            cutoff_offset: 0.0,
            use_normal_cdf: true,
            fold_complexity: vec![1.0],
            fold_fit_ms: vec![1.0],
            fallback_folds: 0,
            fold_meta: vec![],
            unavailable_reason: None,
        };

        let mr = evaluate_mic_arm(&rev14_out, &bundle, &plan)
            .metrics
            .unwrap();
        let mv = evaluate_mic_arm(&v16_out, &bundle, &plan).metrics.unwrap();

        assert!((mr.rmse_censored - mv.rmse_censored).abs() < 1e-12);
        assert!((mr.rmse_exact.unwrap() - mv.rmse_exact.unwrap()).abs() < 1e-12);
        assert!((mr.rmse_left_censored.unwrap() - mv.rmse_left_censored.unwrap()).abs() < 1e-12);
        assert!((mr.rmse_right_censored.unwrap() - mv.rmse_right_censored.unwrap()).abs() < 1e-12);
        assert!((mr.ea_exact.unwrap() - mv.ea_exact.unwrap()).abs() < 1e-12);
        assert!((mr.ea_all - mv.ea_all).abs() < 1e-12);
        assert!((mr.ea_at_most.unwrap() - mv.ea_at_most.unwrap()).abs() < 1e-12);
        assert!((mr.ea_above.unwrap() - mv.ea_above.unwrap()).abs() < 1e-12);
        // S0 miss (1.1 > 1.0) must NOT be forgiven by integer rounding: ea_exact = 1/2 = 0.5.
        assert!((mr.ea_exact.unwrap() - 0.5).abs() < 1e-12);
    }

    #[test]
    fn spn_inclusive_breakpoint_auto_detection_validation_and_threshold() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("spn_bp");
        std::fs::create_dir_all(&dir).unwrap();

        // 12 samples mimicking SPN bp=2.0 (4 mg/L) where y_binary=1 iff MIC >= 4 mg/L.
        let mut samples = String::from(
            "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\n",
        );
        let rows: [(i32, &str, &str, &str, f64); 12] = [
            (0, "-inf", "0.0", "at_most", 1.0),
            (0, "0.0", "1.0", "exact", 2.0),
            (0, "0.0", "1.0", "exact", 2.0),
            (0, "-inf", "1.0", "at_most", 2.0),
            (1, "1.0", "2.0", "exact", 4.0),
            (1, "1.0", "2.0", "exact", 4.0),
            (1, "1.0", "2.0", "exact", 4.0),
            (1, "1.0", "2.0", "exact", 4.0),
            (1, "1.0", "+inf", "above", 2.0),
            (1, "2.0", "3.0", "exact", 8.0),
            (1, "2.0", "+inf", "above", 4.0),
            (0, "0.0", "1.0", "exact", 2.0),
        ];
        for (i, &(yb, lo, hi, cen, val)) in rows.iter().enumerate() {
            let f = if i < 8 { "0" } else { "train" };
            samples.push_str(&format!(
                "{i}\tSPN{i}\t{yb}\t{lo}\t{hi}\t{val}\t{cen}\t0\t0\t0\t1\t{f}\n"
            ));
        }
        std::fs::write(dir.join("samples.tsv"), samples).unwrap();
        std::fs::write(
            dir.join("features.tsv"),
            "feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state\n0\tf0\tconcept\tg\tamr\tNA\n",
        )
        .unwrap();
        std::fs::write(dir.join("matrix.coo"), "0\t4\n0\t5\n0\t6\n0\t7\n0\t8\n").unwrap();

        // 1. Omitting `breakpoint_inclusive` auto-detects `true` from y_binary.
        std::fs::write(
            dir.join("manifest.json"),
            r#"{"species":"spn","drug":"pen","cohort_name":"spn_test","breakpoint_log2":2.0,"shift_breakpoints_log2":[2.0],"concept_rows":1,"n_samples":12,"n_features":1}"#,
        )
        .unwrap();
        let bundle = CohortBundle::load(&dir, "fold").unwrap();
        assert!(bundle.breakpoint_inclusive);
        assert_eq!(
            mic_truth_at_breakpoint_with_rule(&bundle.samples[4], 2.0, true),
            Some(true)
        );
        assert_eq!(
            mic_truth_at_breakpoint_with_rule(&bundle.samples[1], 2.0, true),
            Some(false)
        );
        assert!((breakpoint_threshold(2.0, 0.0, true) - 1.0).abs() < 1e-12);
        assert!((breakpoint_threshold(2.0, 0.5, true) - 1.5).abs() < 1e-12);

        // 2. Explicit contradicting `breakpoint_inclusive: false` must fail validation at load time.
        std::fs::write(
            dir.join("manifest.json"),
            r#"{"species":"spn","drug":"pen","cohort_name":"spn_test","breakpoint_log2":2.0,"breakpoint_inclusive":false,"shift_breakpoints_log2":[2.0],"concept_rows":1,"n_samples":12,"n_features":1}"#,
        )
        .unwrap();
        let err = CohortBundle::load(&dir, "fold").unwrap_err();
        assert!(
            format!("{err:#}").contains("contradicts y_binary"),
            "unexpected error: {err:#}"
        );
    }

    #[test]
    fn non_converged_tobit_re_is_disqualified_from_best_v16() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("conv_test");
        std::fs::create_dir_all(&dir).unwrap();
        write_synthetic_bundle(&dir, 48, false);
        let bundle = CohortBundle::load(&dir, "fold").unwrap();
        let plan = bundle.build_fold_plan(None, 42, None, None).unwrap();

        let make_mic = |name: &str, family: &str, err: f64, fb: usize, meta: Vec<_>| {
            let mut preds = vec![None; 48];
            let mut sigs = vec![None; 48];
            for (i, s) in bundle.samples.iter().enumerate() {
                if let Some(m) = s.mic {
                    let v = s.mic_log2_cont.unwrap_or(f64::from(m.log2));
                    let pred = match m.censor {
                        Censor::Above => v + 1.0 - err,
                        Censor::Exact | Censor::AtMost => v + err,
                    };
                    preds[i] = Some(pred);
                    sigs[i] = Some(1.0);
                }
            }
            MicArmOutput {
                arm_name: name.to_string(),
                family: family.to_string(),
                feature_block: "concept".to_string(),
                oof_pred_log2: preds,
                oof_sigma: sigs,
                cutoff_offset: 0.5,
                use_normal_cdf: family == "v16",
                fold_complexity: vec![1.0; 3],
                fold_fit_ms: vec![1.0; 3],
                fallback_folds: fb,
                fold_meta: meta,
                unavailable_reason: None,
            }
        };

        let rev14 = make_mic("rev14_mic_aft", "rev14", 1.0, 0, vec![]);
        let tobit_c = make_mic("v16_tobit_concept", "v16", 0.5, 0, vec![]);
        let tobit_re = make_mic(
            "v16_tobit_re",
            "v16",
            0.1,
            0,
            vec![
                json!({"fold_id": 0, "converged": true}),
                json!({"fold_id": 1, "converged": false}),
                json!({"fold_id": 2, "converged": true}),
            ],
        );
        let delta_fallback = make_mic("v16_delta_mic_tobit", "v16", 0.0, 3, vec![]);

        let mic_outputs = vec![rev14, tobit_c, tobit_re, delta_fallback];
        let mic_reports: Vec<_> = mic_outputs
            .iter()
            .map(|o| evaluate_mic_arm(o, &bundle, &plan))
            .collect();
        assert_eq!(mic_reports[0].all_folds_converged, None);
        assert_eq!(mic_reports[1].all_folds_converged, None);
        assert_eq!(mic_reports[2].all_folds_converged, Some(false));
        assert_eq!(mic_reports[3].status, "fallback");
        assert_eq!(mic_reports[3].fallback_folds, 3);

        let cmp =
            evaluate_paired_comparisons(&bundle, &plan, &[], &[], &mic_outputs, &mic_reports, 42);
        assert_eq!(
            cmp.disqualified_non_converged_mic_arms,
            vec!["v16_tobit_re".to_string()]
        );
        let best = cmp.best_v16_mic_vs_best_rev14.expect("converged best");
        assert_eq!(best.v16_arm, "v16_tobit_concept");
        assert_eq!(best.resampling_unit, "lineage_cluster");
        assert!(best.post_selection_adjusted);
        assert!(best.delta < 0.0 && best.excludes_zero);
    }

    #[test]
    fn delta_mic_stratified_sampling_and_neutral_tree_abstention() {
        // 1. Resistance-stratified sampling retains ALL 150 rare resistant isolates inside 1,024.
        let n = 4_000usize;
        let train = Bits::ones(n);
        let y = Bits::from_indices(n, (0..150).map(|k| k * 25));
        let lineages: Vec<u32> = (0..n).map(|i| (i % 10) as u32).collect();
        let sub = stratified_delta_mic_subset(&train, &y, &lineages, 1024, 512);
        assert_eq!(sub.len(), 1024);
        let pos_kept = sub.iter().filter(|&&s| y.contains(s)).count();
        assert_eq!(pos_kept, 150, "must retain ALL 150 rare resistant isolates");
        assert!(sub.windows(2).all(|w| w[0] < w[1]));

        // 2. Concept-only bundle without tree.nwk must explicitly abstain (never circular UPGMA).
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("concept_only_no_tree");
        std::fs::create_dir_all(&dir).unwrap();
        let mut samples = String::from(
            "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\n",
        );
        for i in 0..30usize {
            let r = i.is_multiple_of(3);
            let (yb, lo, hi, val) = if r {
                (1, "1.5", "2.5", 4.0)
            } else {
                (0, "-1.5", "-0.5", 0.5)
            };
            samples.push_str(&format!(
                "{i}\tS{i}\t{yb}\t{lo}\t{hi}\t{val}\texact\t{}\t0\t0\t1\t{}\n",
                i % 3,
                i % 2
            ));
        }
        std::fs::write(dir.join("samples.tsv"), samples).unwrap();
        std::fs::write(
            dir.join("features.tsv"),
            "feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state\n\
             0\tc0\tconcept\tg0\tmissense\tS1L\n\
             1\tc1\tconcept\tg1\tmissense\tS2L\n",
        )
        .unwrap();
        std::fs::write(dir.join("matrix.coo"), "0\t0\n0\t3\n0\t6\n1\t9\n1\t12\n").unwrap();
        std::fs::write(
            dir.join("manifest.json"),
            r#"{"species":"tb","drug":"bdq","cohort_name":"concept_only","breakpoint_log2":0.0,"shift_breakpoints_log2":[],"concept_rows":2,"n_samples":30,"n_features":2}"#,
        )
        .unwrap();

        let bundle = CohortBundle::load(&dir, "fold").unwrap();
        let plan = bundle.build_fold_plan(None, 42, None, None).unwrap();
        let cfg = V16RunConfig {
            eval: fast_eval_cfg(42),
            tuning_groups: TuningGroupsMode::Auto,
            run_binary: false,
            run_mic: true,
        };
        let outs = run_v16_arm(V16Arm::DeltaMic, &bundle, &plan, &cfg).unwrap();
        assert_eq!(outs.mic.len(), 1);
        let rep = evaluate_mic_arm(&outs.mic[0], &bundle, &plan);
        assert_eq!(rep.status, "unavailable");
        assert_eq!(
            rep.unavailable_reason.as_deref(),
            Some("no neutral phylogeny or background markers available")
        );
    }

    #[test]
    fn non_dyadic_cryptic_plate_offset_removes_rev14_rounding_handicap() {
        let tmp = tempfile::tempdir().unwrap();
        let expected_offset = 0.05_f64.log2() - (-4.0); // -0.3219280948873626

        let write_cryptic_bundle = |dir: &Path, perturb_fold0_test_to_dyadic: bool| {
            std::fs::create_dir_all(dir).unwrap();
            let n_samples = 144usize;
            let concept_rows = 4usize;
            let residual_rows = 6usize;
            let n_features = concept_rows + residual_rows;

            let mut rng = ChaCha8Rng::seed_from_u64(0xC055);
            let mut mat: Vec<Vec<bool>> = vec![vec![false; n_samples]; n_features];
            for s in 0..n_samples {
                mat[0][s] = rng.random_bool(0.45);
                mat[1][s] = rng.random_bool(0.42);
                mat[2][s] = rng.random_bool(0.38);
                for row in mat.iter_mut().skip(3) {
                    row[s] = rng.random_bool(0.25);
                }
            }

            let mut samples_txt = String::from(
                "sample_idx\tsample_id\ty_binary\tmic_lo\tmic_hi\tmic_val\tmic_censor\tlineage_id\tstudy_id\tsite_id\tquality_id\tfold\n",
            );
            for s in 0..n_samples {
                let lin = (s % 6) as u32;
                let study = (s % 3) as u32;
                let site = (s % 2) as u32;
                let cv_fold = s % 3;
                let k: i32 = 1
                    + if mat[0][s] { 2 } else { 0 }
                    + if mat[1][s] { 3 } else { 0 }
                    + if mat[2][s] { 1 } else { 0 };
                let step = k - 4;
                let mg_l = if perturb_fold0_test_to_dyadic && cv_fold == 0 {
                    2.0_f64.powi(step)
                } else {
                    0.05 * 2.0_f64.powi(k)
                };
                let cont = mg_l.log2();
                let (censor_str, lo_s, hi_s) = if k == 1 && s.is_multiple_of(2) {
                    ("at_most", "-inf".to_string(), format!("{:.6}", cont + 0.5))
                } else if k >= 6 && s.is_multiple_of(2) {
                    ("above", format!("{:.6}", cont + 0.5), "+inf".to_string())
                } else {
                    (
                        "exact",
                        format!("{:.6}", cont - 0.5),
                        format!("{:.6}", cont + 0.5),
                    )
                };
                // Primary breakpoint = -1.0 (0.5 mg/L, strict >): k >= 4 (0.80 mg/L+) is R.
                let y_bin = i32::from(k >= 4);
                samples_txt.push_str(&format!(
                    "{s}\tC{s:04}\t{y_bin}\t{lo_s}\t{hi_s}\t{mg_l:.8}\t{censor_str}\t{lin}\t{study}\t{site}\t1\t{cv_fold}\n"
                ));
            }
            std::fs::write(dir.join("samples.tsv"), samples_txt).unwrap();

            let mut feats_txt =
                String::from("feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state\n");
            for f in 0..n_features {
                if f < concept_rows {
                    feats_txt.push_str(&format!(
                        "{f}\tgeneC_var{f}\tconcept\tgeneC\tmissense\tM{f}V\n"
                    ));
                } else {
                    feats_txt.push_str(&format!("{f}\tkmer_bg_{f}\tresidual\tk31\tkmer\tNA\n"));
                }
            }
            std::fs::write(dir.join("features.tsv"), feats_txt).unwrap();

            let mut coo_txt = String::new();
            for (f, row) in mat.iter().enumerate() {
                for (s, &present) in row.iter().enumerate() {
                    if present {
                        coo_txt.push_str(&format!("{f}\t{s}\n"));
                    }
                }
            }
            std::fs::write(dir.join("matrix.coo"), coo_txt).unwrap();

            let manifest = json!({
                "species": "mtb",
                "drug": "rifampicin",
                "cohort_name": "cryptic_non_dyadic_005",
                "breakpoint_log2": -1.0,
                "breakpoint_inclusive": false,
                "shift_breakpoints_log2": [-1.0],
                "concept_rows": concept_rows,
                "n_samples": n_samples,
                "n_features": n_features,
                "cv_scheme": "3fold_stratified"
            });
            std::fs::write(
                dir.join("manifest.json"),
                serde_json::to_string_pretty(&manifest).unwrap(),
            )
            .unwrap();
        };

        let bundle_dir = tmp.path().join("cryptic_bundle");
        let perturbed_dir = tmp.path().join("cryptic_perturbed_test");
        write_cryptic_bundle(&bundle_dir, false);
        write_cryptic_bundle(&perturbed_dir, true);

        let opts = BenchmarkRunOpts {
            bundle_dir: bundle_dir.clone(),
            out_dir: tmp.path().join("out_cryptic"),
            arms: parse_arms("rev14,tobit").unwrap(),
            fold_col: "fold".to_string(),
            test_fold: None,
            concept_only: ConceptOnlyMode::Never,
            tuning_groups: TuningGroupsMode::Auto,
            eval_cfg: fast_eval_cfg(42),
            min_support_override: None,
            shift_breakpoints_override: None,
            run_binary: false,
            run_mic: true,
            write_oof: false,
        };
        let (rep, outs) = execute_benchmark(&opts).unwrap();
        let loaded = CohortBundle::load(&bundle_dir, "fold").unwrap();

        for name in [
            "rev14_mic_released",
            "rev14_mic_aft",
            "rev14_mic_linear_aft",
        ] {
            let r = rep
                .mic_results
                .iter()
                .find(|x| x.arm == name)
                .unwrap_or_else(|| panic!("missing {name}"));
            assert_eq!(r.status, "ok", "{name}: {:?}", r.unavailable_reason);
            assert_eq!(r.fold_meta.len(), 3);
            for fm in &r.fold_meta {
                let off = fm
                    .get("plate_offset_log2")
                    .and_then(serde_json::Value::as_f64)
                    .expect("plate_offset_log2 recorded in fold_meta");
                assert!(
                    (off - expected_offset).abs() < 1e-6,
                    "{name} expected plate_offset_log2 ~ {expected_offset:.6}, got {off:.6}"
                );
            }
            let m = r.metrics.as_ref().unwrap();
            assert!(
                m.rmse_censored_integer_grid.is_some() && m.ea_all_integer_grid.is_some(),
                "{name} must report integer-grid metrics on non-dyadic plate"
            );
            if name == "rev14_mic_released" {
                assert_eq!(m.interval_nll_family, None);
            } else {
                assert_eq!(m.interval_nll_family.as_deref(), Some("logistic_integer"));
            }
        }

        // Check that rev14_mic_linear_aft and rev14_mic_aft suffer no +0.322 rounding bias.
        for name in ["rev14_mic_aft", "rev14_mic_linear_aft"] {
            let arm_out = outs.mic.iter().find(|o| o.arm_name == name).unwrap();
            let mut sum_err = 0.0;
            let mut n_exact = 0usize;
            for (i, s) in loaded.samples.iter().enumerate() {
                if s.mic.is_some_and(|m| m.censor == Censor::Exact)
                    && let (Some(pred), Some(cont)) = (arm_out.oof_pred_log2[i], s.mic_log2_cont)
                {
                    sum_err += pred - cont;
                    n_exact += 1;
                }
            }
            let mean_bias = sum_err / n_exact as f64;
            assert!(
                mean_bias.abs() < 0.15,
                "{name} mean signed bias {mean_bias:+.4} should be near 0 (not +0.322)"
            );
            let r = rep.mic_results.iter().find(|x| x.arm == name).unwrap();
            let m = r.metrics.as_ref().unwrap();
            let max_rmse = if name == "rev14_mic_linear_aft" {
                0.50
            } else {
                0.85
            };
            assert!(
                m.rmse_censored < max_rmse,
                "{name} rmse_censored={:.4} (limit {max_rmse:.2})",
                m.rmse_censored
            );
            assert!(m.ea_all > 0.85, "{name} ea_all={:.4}", m.ea_all);
        }

        let tobit_c = rep
            .mic_results
            .iter()
            .find(|x| x.arm == "v16_tobit_concept")
            .unwrap();
        let tm = tobit_c.metrics.as_ref().unwrap();
        assert_eq!(
            tm.interval_nll_family.as_deref(),
            Some("gaussian_continuous")
        );
        assert!(tm.rmse_censored_integer_grid.is_some() && tm.ea_all_integer_grid.is_some());

        let md = std::fs::read_to_string(opts.out_dir.join("benchmark_summary.md")).unwrap();
        assert!(md.contains("only comparable within the same likelihood family"));
        assert!(md.contains("RMSE (int)"));

        // Zero test-fold leakage: perturbing fold-0 TEST values to dyadic leaves fold-0
        // plate_offset_log2 and rev14_mic_aft OOF predictions bit-for-bit identical.
        let run_fold0 = |dir: PathBuf, out_sub: &str| {
            let fopts = BenchmarkRunOpts {
                bundle_dir: dir,
                out_dir: tmp.path().join(out_sub),
                arms: parse_arms("rev14").unwrap(),
                fold_col: "fold".to_string(),
                test_fold: Some(0),
                concept_only: ConceptOnlyMode::Never,
                tuning_groups: TuningGroupsMode::Auto,
                eval_cfg: fast_eval_cfg(42),
                min_support_override: None,
                shift_breakpoints_override: None,
                run_binary: false,
                run_mic: true,
                write_oof: false,
            };
            execute_benchmark(&fopts).unwrap()
        };
        let (f0_orig_rep, f0_orig_out) = run_fold0(bundle_dir, "out_f0_orig");
        let (f0_pert_rep, f0_pert_out) = run_fold0(perturbed_dir, "out_f0_pert");
        let off_orig = f0_orig_rep
            .mic_results
            .iter()
            .find(|r| r.arm == "rev14_mic_aft")
            .unwrap()
            .fold_meta[0]["plate_offset_log2"]
            .as_f64()
            .unwrap();
        let off_pert = f0_pert_rep
            .mic_results
            .iter()
            .find(|r| r.arm == "rev14_mic_aft")
            .unwrap()
            .fold_meta[0]["plate_offset_log2"]
            .as_f64()
            .unwrap();
        assert_eq!(off_orig.to_bits(), off_pert.to_bits());
        let preds_orig = &f0_orig_out
            .mic
            .iter()
            .find(|o| o.arm_name == "rev14_mic_aft")
            .unwrap()
            .oof_pred_log2;
        let preds_pert = &f0_pert_out
            .mic
            .iter()
            .find(|o| o.arm_name == "rev14_mic_aft")
            .unwrap()
            .oof_pred_log2;
        for (a, b) in preds_orig.iter().zip(preds_pert) {
            assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
        }
    }

    #[test]
    fn unified_binary_is_excluded_from_binary_only_paired_comparison() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path().join("supervision_sep");
        write_synthetic_bundle(&dir, 48, false);
        let bundle = CohortBundle::load(&dir, "fold").unwrap();
        let plan = bundle.build_fold_plan(None, 42, None, None).unwrap();

        let make_bin = |name: &str, family: &str, supervision: &str, flip_mod: Option<usize>| {
            let scores: Vec<Option<f64>> = bundle
                .samples
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    let y = s.y_binary?;
                    let flipped = flip_mod.is_some_and(|m| i.is_multiple_of(m));
                    let pred_r = y ^ flipped;
                    Some(if pred_r { 0.92 } else { 0.08 })
                })
                .collect();
            BinaryArmOutput {
                arm_name: name.to_string(),
                family: family.to_string(),
                feature_block: "full".to_string(),
                supervision: supervision.to_string(),
                ranked: true,
                eval_at_shift_breakpoints: true,
                oof_scores: scores,
                fold_null: vec![false; 3],
                fold_complexity: vec![1.0; 3],
                fold_fit_ms: vec![1.0; 3],
                failed_folds: 0,
                fallback_folds: 0,
                fold_meta: Vec::new(),
                unavailable_reason: None,
            }
        };

        let make_rev14_aft = |name: &str, flip_mod: usize| {
            let mut preds = vec![None; 48];
            let mut sigs = vec![None; 48];
            for (i, s) in bundle.samples.iter().enumerate() {
                if let Some(y) = s.y_binary {
                    let pred_r = y ^ i.is_multiple_of(flip_mod);
                    preds[i] = Some(if pred_r { 2.0 } else { -2.0 });
                    sigs[i] = Some(0.5);
                }
            }
            MicArmOutput {
                arm_name: name.to_string(),
                family: "rev14".to_string(),
                feature_block: "full".to_string(),
                oof_pred_log2: preds,
                oof_sigma: sigs,
                cutoff_offset: 0.5,
                use_normal_cdf: false,
                fold_complexity: vec![1.0; 3],
                fold_fit_ms: vec![1.0; 3],
                fallback_folds: 0,
                fold_meta: Vec::new(),
                unavailable_reason: None,
            }
        };

        let bin_outputs = vec![
            make_bin("rev14_gbt", "rev14", "binary_only", Some(4)),
            make_bin("v16_staged_resid", "v16", "binary_only", Some(6)),
            make_bin("v16_unified_binary", "v16", "mic_assisted", None),
        ];
        let bin_reports: Vec<_> = bin_outputs
            .iter()
            .map(|o| evaluate_binary_arm(o, &bundle, &plan))
            .collect();
        assert_eq!(bin_reports[0].supervision, "binary_only");
        assert_eq!(bin_reports[1].supervision, "binary_only");
        assert_eq!(bin_reports[2].supervision, "mic_assisted");

        let mic_outputs = vec![
            make_rev14_aft("rev14_mic_aft", 10),
            make_rev14_aft("rev14_mic_linear_aft", 5),
        ];
        let mic_reports: Vec<_> = mic_outputs
            .iter()
            .map(|o| evaluate_mic_arm(o, &bundle, &plan))
            .collect();

        let cmp = evaluate_paired_comparisons(
            &bundle,
            &plan,
            &bin_outputs,
            &bin_reports,
            &mic_outputs,
            &mic_reports,
            42,
        );

        let best_bin = cmp
            .best_v16_binary_vs_best_rev14
            .as_ref()
            .expect("binary-only paired comparison present");
        assert_eq!(best_bin.v16_arm, "v16_staged_resid");
        assert_eq!(best_bin.rev14_arm, "rev14_gbt");
        assert_eq!(best_bin.resampling_unit, "lineage_cluster");
        assert!(best_bin.post_selection_adjusted);
        assert!(
            cmp.binary_vs_best_rev14
                .iter()
                .all(|r| r.v16_arm != "v16_unified_binary" && !r.post_selection_adjusted)
        );

        let ma_cmp = cmp
            .best_mic_assisted_binary_vs_rev14_aft
            .as_ref()
            .expect("MIC-assisted paired comparison present");
        assert_eq!(ma_cmp.v16_arm, "v16_unified_binary");
        assert_eq!(ma_cmp.rev14_arm, "rev14_mic_aft");
        assert_eq!(ma_cmp.resampling_unit, "lineage_cluster");
        assert!(ma_cmp.post_selection_adjusted);
        assert!(
            ma_cmp.delta > 0.0,
            "expected perfect v16_unified_binary to beat 10%-error rev14_mic_aft, delta={}",
            ma_cmp.delta
        );

        let report = BenchmarkReport {
            schema: SCHEMA.to_string(),
            evaluation_revision: grm::analysis::EVALUATION_REVISION,
            cohort: build_cohort_stats(&bundle, &plan, &[]),
            config: RunConfigSummary {
                arms_requested: vec!["rev14".into(), "staged_resid".into(), "bundle".into()],
                seed: 42,
                screened_features: 4000,
                min_support_override: None,
                tuning_groups: "auto".into(),
                concept_only_mode: "auto".into(),
                eval_config: fast_eval_cfg(42),
            },
            binary_results: bin_reports,
            mic_results: mic_reports,
            breakpoint_shift_results: Vec::new(),
            paired_comparisons: cmp,
            total_elapsed_ms: 1.0,
        };
        let md = report::render_summary_markdown(&report);
        assert!(md.contains("| Arm | Supervision | Block |"));
        assert!(md.contains("mic_assisted"));
        assert!(md.contains("binary_only"));
        assert!(md.contains("Best MIC-Assisted v16 Binary vs Best rev14 AFT"));
    }
}
