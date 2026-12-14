//! Rust Real-Cohort Head-to-Head Benchmark Runner (`v16-bench`).
//!
//! Benchmarks rev14 (`main`) `grm::learn` binary and quantitative MIC baselines
//! side by side against the v16 modules (`staged_resid`, `burden`, `delta_mic`,
//! `tobit`, `bundle`) on standardized `CohortBundle` directories, and includes
//! an unsupervised streaming `build-kmer-cohort` builder for real `.fa.gz`
//! bacterial assemblies.

mod bundle;
mod kmer_build;
mod metrics;
mod report;
mod rev14;
mod v16_arms;

use anyhow::{Context, Result, bail, ensure};
use bundle::CohortBundle;
use clap::{Parser, Subcommand, ValueEnum};
use grm::learn::eval::EvalConfig;
use kmer_build::{BuildKmerCohortOpts, run_build_kmer_cohort};
use metrics::{ArmOutputs, evaluate_binary_arm, evaluate_breakpoint_shifts, evaluate_mic_arm};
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

    let binary_results = all_outputs
        .binary
        .iter()
        .map(|o| evaluate_binary_arm(o, &bundle, &plan))
        .collect();
    let mic_results = all_outputs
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
mod tests {
    use super::*;
    use crate::bundle::{FeatureBlock, mic_truth_at_breakpoint};
    use crate::metrics::MicArmOutput;
    use flate2::Compression;
    use flate2::write::GzEncoder;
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

        // 5 full rev14 binary + 5 concept-only rev14 binary + 3 pending v16 binary hooks.
        assert_eq!(rep1.binary_results.len(), 13);
        // 3 rev14 MIC + 4 pending v16 MIC hooks.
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
                assert!(m.mean_sigma.unwrap() > 0.0);
            } else {
                assert!(m.interval_nll.is_none());
            }
        }

        // Verify pending v16 arms are reported cleanly as unavailable.
        for name in ["v16_staged_resid", "v16_burden", "v16_bundle_binary"] {
            let r = rep1.binary_results.iter().find(|x| x.arm == name).unwrap();
            assert_eq!(r.status, "unavailable");
        }
        for name in [
            "v16_staged_resid_mic",
            "v16_delta_mic",
            "v16_tobit",
            "v16_bundle_mic",
        ] {
            let r = rep1.mic_results.iter().find(|x| x.arm == name).unwrap();
            assert_eq!(r.status, "unavailable");
        }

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
}
