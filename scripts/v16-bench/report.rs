//! Writers for `benchmark_results.json`, `benchmark_summary.md`, and optional
//! `oof_predictions.tsv.gz`.

use crate::bundle::{CohortBundle, FoldPlan, FoldSummary};
use crate::metrics::{
    BinaryArmOutput, BinaryArmReport, BreakpointShiftTable, MicArmOutput, MicArmReport,
};
use anyhow::{Context, Result};
use flate2::Compression;
use flate2::write::GzEncoder;
use grm::curate::Censor;
use grm::learn::eval::{EvalConfig, Role};
use serde::Serialize;
use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write as _};
use std::path::Path;

pub const SCHEMA: &str = "grm-v16-bench-v1";

#[derive(Clone, Debug, Serialize)]
pub struct CohortStats {
    pub species: String,
    pub drug: String,
    pub cohort_name: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cv_scheme: Option<String>,
    pub fold_col: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub test_fold_filter: Option<usize>,
    pub n_samples: usize,
    pub n_features: usize,
    pub concept_rows: usize,
    pub residual_rows: usize,
    pub nnz: u64,
    pub n_binary_used: usize,
    pub n_binary_tested: usize,
    pub n_binary_resistant: usize,
    pub n_binary_susceptible: usize,
    pub n_mic_used: usize,
    pub n_mic_tested: usize,
    pub n_mic_exact: usize,
    pub n_mic_at_most: usize,
    pub n_mic_above: usize,
    pub n_lineages: usize,
    pub n_studies: usize,
    pub n_sites: usize,
    pub has_tree: bool,
    pub breakpoint_log2: Option<f64>,
    pub shift_breakpoints_log2: Vec<f64>,
    pub folds: Vec<FoldSummary>,
}

#[derive(Clone, Debug, Serialize)]
pub struct RunConfigSummary {
    pub arms_requested: Vec<String>,
    pub seed: u64,
    pub screened_features: usize,
    pub min_support_override: Option<u32>,
    pub tuning_groups: String,
    pub concept_only_mode: String,
    pub eval_config: EvalConfig,
}

#[derive(Clone, Debug, Serialize)]
pub struct BenchmarkReport {
    pub schema: String,
    pub evaluation_revision: u32,
    pub cohort: CohortStats,
    pub config: RunConfigSummary,
    pub binary_results: Vec<BinaryArmReport>,
    pub mic_results: Vec<MicArmReport>,
    pub breakpoint_shift_results: Vec<BreakpointShiftTable>,
    pub total_elapsed_ms: f64,
}

pub fn build_cohort_stats(
    bundle: &CohortBundle,
    plan: &FoldPlan,
    shift_breakpoints: &[f64],
) -> CohortStats {
    let n = bundle.samples.len();
    let is_used = |i: usize| plan.roles[i] != Role::Unused;
    let is_tested = |i: usize| matches!(plan.roles[i], Role::Test(_));

    let n_binary_used = (0..n)
        .filter(|&i| is_used(i) && bundle.samples[i].y_binary.is_some())
        .count();
    let n_binary_tested = (0..n)
        .filter(|&i| is_tested(i) && bundle.samples[i].y_binary.is_some())
        .count();
    let n_binary_resistant = (0..n)
        .filter(|&i| is_tested(i) && bundle.samples[i].y_binary == Some(true))
        .count();
    let n_binary_susceptible = n_binary_tested - n_binary_resistant;

    let n_mic_used = (0..n)
        .filter(|&i| is_used(i) && bundle.samples[i].mic.is_some())
        .count();
    let mut n_mic_tested = 0usize;
    let mut n_mic_exact = 0usize;
    let mut n_mic_at_most = 0usize;
    let mut n_mic_above = 0usize;
    for i in 0..n {
        if is_tested(i)
            && let Some(m) = bundle.samples[i].mic
        {
            n_mic_tested += 1;
            match m.censor {
                Censor::Exact => n_mic_exact += 1,
                Censor::AtMost => n_mic_at_most += 1,
                Censor::Above => n_mic_above += 1,
            }
        }
    }

    let n_lineages = bundle
        .lineage_ids
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .len();
    let n_studies = bundle
        .study_ids
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .len();
    let n_sites = bundle
        .site_ids
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .len();

    CohortStats {
        species: bundle.manifest.species.clone(),
        drug: bundle.manifest.drug.clone(),
        cohort_name: bundle.manifest.cohort_name.clone(),
        cv_scheme: bundle.manifest.cv_scheme.clone(),
        fold_col: plan.fold_col.clone(),
        test_fold_filter: plan.test_fold_filter,
        n_samples: bundle.manifest.n_samples,
        n_features: bundle.manifest.n_features,
        concept_rows: bundle.manifest.concept_rows,
        residual_rows: bundle.manifest.n_features - bundle.manifest.concept_rows,
        nnz: bundle.nnz,
        n_binary_used,
        n_binary_tested,
        n_binary_resistant,
        n_binary_susceptible,
        n_mic_used,
        n_mic_tested,
        n_mic_exact,
        n_mic_at_most,
        n_mic_above,
        n_lineages,
        n_studies,
        n_sites,
        has_tree: bundle.tree_newick.is_some(),
        breakpoint_log2: bundle.manifest.breakpoint_log2,
        shift_breakpoints_log2: shift_breakpoints.to_vec(),
        folds: bundle.fold_summaries(plan),
    }
}

pub fn write_results_json(out_dir: &Path, report: &BenchmarkReport) -> Result<()> {
    let path = out_dir.join("benchmark_results.json");
    let mut text = serde_json::to_string_pretty(report)?;
    text.push('\n');
    std::fs::write(&path, text).with_context(|| format!("write {}", path.display()))?;
    Ok(())
}

pub fn write_summary_markdown(out_dir: &Path, report: &BenchmarkReport) -> Result<()> {
    let md = render_summary_markdown(report);
    let path = out_dir.join("benchmark_summary.md");
    std::fs::write(&path, md).with_context(|| format!("write {}", path.display()))?;
    Ok(())
}

fn fmt_f(v: f64) -> String {
    format!("{v:.4}")
}

fn fmt_opt(v: Option<f64>) -> String {
    v.map_or_else(|| "—".to_string(), fmt_f)
}

fn fmt_ms(v: f64) -> String {
    format!("{v:.1}")
}

pub fn render_summary_markdown(report: &BenchmarkReport) -> String {
    let c = &report.cohort;
    let mut s = String::new();

    let _ = writeln!(
        s,
        "# Retrospective Head-to-Head Benchmark: {} ({} / {})",
        c.cohort_name, c.species, c.drug
    );
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "> **Scope note:** These tables summarize retrospective out-of-fold evaluation on the \
         supplied partition (`fold_col={}`, {} outer fold(s)). Metrics reflect internal \
         generalization on this cohort and split only; they are not prospective clinical \
         validation and do not establish causal resistance mechanisms.",
        c.fold_col,
        c.folds.len()
    );
    let _ = writeln!(s);

    // Cohort summary.
    let _ = writeln!(s, "## Cohort & Partition");
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "- **Samples:** {} total ({} binary-tested: {} R / {} S; {} MIC-tested: {} exact, {} left-censored `<=`, {} right-censored `>`)",
        c.n_samples,
        c.n_binary_tested,
        c.n_binary_resistant,
        c.n_binary_susceptible,
        c.n_mic_tested,
        c.n_mic_exact,
        c.n_mic_at_most,
        c.n_mic_above
    );
    let _ = writeln!(
        s,
        "- **Features:** {} total ({} concept, {} residual; {} non-zeros)",
        c.n_features, c.concept_rows, c.residual_rows, c.nnz
    );
    let _ = writeln!(
        s,
        "- **Grouping metadata:** {} lineages, {} studies, {} sites, tree.nwk={}",
        c.n_lineages,
        c.n_studies,
        c.n_sites,
        if c.has_tree { "present" } else { "absent" }
    );
    if let Some(scheme) = &c.cv_scheme {
        let _ = writeln!(
            s,
            "- **CV scheme:** `{scheme}` (fold column `{}`)",
            c.fold_col
        );
    }
    if let Some(bp) = c.breakpoint_log2 {
        let _ = writeln!(
            s,
            "- **Primary breakpoint:** log2 = {:.3} ({:.4} mg/L)",
            bp,
            2.0_f64.powf(bp)
        );
    }
    let _ = writeln!(
        s,
        "- **Settings:** `seed={}`, `screened_features={}`, `tuning_groups={}`, `arms={}`",
        report.config.seed,
        report.config.screened_features,
        report.config.tuning_groups,
        report.config.arms_requested.join(",")
    );
    let _ = writeln!(s);

    // Table 1: Binary classification.
    let ok_bin: Vec<&BinaryArmReport> = report
        .binary_results
        .iter()
        .filter(|r| r.metrics.is_some())
        .collect();
    if !ok_bin.is_empty() {
        let _ = writeln!(s, "## Binary Classification (Out-of-Fold)");
        let _ = writeln!(s);
        let _ = writeln!(
            s,
            "| Arm | Block | BA | AUROC | AUPRC | F1 | Sens | Spec | VME | ME | MCC | Fit (ms) |"
        );
        let _ = writeln!(
            s,
            "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
        for row in ok_bin {
            let m = row.metrics.as_ref().expect("filtered");
            let _ = writeln!(
                s,
                "| `{}` | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                row.arm,
                row.feature_block,
                fmt_f(m.ba),
                fmt_opt(m.auroc),
                fmt_opt(m.auprc),
                fmt_f(m.f1),
                fmt_f(m.sensitivity),
                fmt_f(m.specificity),
                fmt_f(m.vme),
                fmt_f(m.me),
                fmt_f(m.mcc),
                fmt_ms(row.fit_ms),
            );
        }
        let _ = writeln!(s);
    }

    // Table 2: Quantitative MIC regression.
    let ok_mic: Vec<&MicArmReport> = report
        .mic_results
        .iter()
        .filter(|r| r.metrics.is_some())
        .collect();
    if !ok_mic.is_empty() {
        let _ = writeln!(s, "## Quantitative MIC Regression (Out-of-Fold)");
        let _ = writeln!(s);
        let _ = writeln!(
            s,
            "| Arm | Block | RMSE (cens) | RMSE (exact) | RMSE (>right) | EA±1 (exact) | EA±1 (all) | Interval NLL | Fit (ms) |"
        );
        let _ = writeln!(
            s,
            "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
        for row in ok_mic {
            let m = row.metrics.as_ref().expect("filtered");
            let _ = writeln!(
                s,
                "| `{}` | {} | {} | {} | {} | {} | {} | {} | {} |",
                row.arm,
                row.feature_block,
                fmt_f(m.rmse_censored),
                fmt_opt(m.rmse_exact),
                fmt_opt(m.rmse_right_censored),
                fmt_opt(m.ea_exact),
                fmt_f(m.ea_all),
                fmt_opt(m.interval_nll),
                fmt_ms(row.fit_ms),
            );
        }
        let _ = writeln!(s);
    }

    // Table 3: Zero-retraining breakpoint portability.
    if !report.breakpoint_shift_results.is_empty() {
        let _ = writeln!(
            s,
            "## Zero-Retraining Breakpoint Portability (Quantitative MIC vs Frozen Binary)"
        );
        let _ = writeln!(s);
        for tbl in &report.breakpoint_shift_results {
            let tag = if tbl.is_primary { " [primary]" } else { "" };
            let _ = writeln!(
                s,
                "### Breakpoint log2 = {:.3} ({:.4} mg/L){tag} — n={} ({} R / {} S; {} censored ambiguous excluded)",
                tbl.breakpoint_log2,
                tbl.breakpoint_mg_l,
                tbl.n_evaluable,
                tbl.n_resistant,
                tbl.n_susceptible,
                tbl.n_ambiguous_censored
            );
            let _ = writeln!(s);
            if tbl.models.is_empty() {
                let _ = writeln!(s, "_No models scored at this breakpoint._");
                let _ = writeln!(s);
                continue;
            }
            let _ = writeln!(
                s,
                "| Arm | Type | Block | BA | VME | ME | F1 | AUROC | Log-Loss |"
            );
            let _ = writeln!(
                s,
                "| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |"
            );
            for m in &tbl.models {
                let _ = writeln!(
                    s,
                    "| `{}` | {} | {} | {} | {} | {} | {} | {} | {} |",
                    m.arm,
                    m.model_type,
                    m.feature_block,
                    fmt_f(m.ba),
                    fmt_f(m.vme),
                    fmt_f(m.me),
                    fmt_f(m.f1),
                    fmt_opt(m.auroc),
                    fmt_f(m.log_loss),
                );
            }
            let _ = writeln!(s);
        }
    }

    // Pending / Unavailable arms section.
    let unavail_bin: Vec<&BinaryArmReport> = report
        .binary_results
        .iter()
        .filter(|r| r.metrics.is_none())
        .collect();
    let unavail_mic: Vec<&MicArmReport> = report
        .mic_results
        .iter()
        .filter(|r| r.metrics.is_none())
        .collect();
    if !unavail_bin.is_empty() || !unavail_mic.is_empty() {
        let _ = writeln!(s, "## Unavailable / Pending Arms");
        let _ = writeln!(s);
        for row in unavail_bin {
            let _ = writeln!(
                s,
                "- `{}` (binary, {}): {}",
                row.arm,
                row.feature_block,
                row.unavailable_reason.as_deref().unwrap_or("unavailable")
            );
        }
        for row in unavail_mic {
            let _ = writeln!(
                s,
                "- `{}` (mic, {}): {}",
                row.arm,
                row.feature_block,
                row.unavailable_reason.as_deref().unwrap_or("unavailable")
            );
        }
        let _ = writeln!(s);
    }

    s
}

/// Writes per-sample out-of-fold predictions to `oof_predictions.tsv.gz`.
pub fn write_oof_predictions(
    out_dir: &Path,
    bundle: &CohortBundle,
    plan: &FoldPlan,
    binary_outputs: &[BinaryArmOutput],
    mic_outputs: &[MicArmOutput],
) -> Result<()> {
    let path = out_dir.join("oof_predictions.tsv.gz");
    let file = File::create(&path).with_context(|| format!("create {}", path.display()))?;
    let enc = GzEncoder::new(file, Compression::fast());
    let mut w = BufWriter::new(enc);

    let active_bin: Vec<&BinaryArmOutput> = binary_outputs
        .iter()
        .filter(|a| a.unavailable_reason.is_none())
        .collect();
    let active_mic: Vec<&MicArmOutput> = mic_outputs
        .iter()
        .filter(|a| a.unavailable_reason.is_none())
        .collect();

    write!(
        w,
        "sample_idx\tsample_id\tfold_id\ty_binary\tmic_log2\tmic_censor"
    )?;
    for a in &active_bin {
        write!(w, "\t{}", a.arm_name)?;
    }
    for a in &active_mic {
        write!(w, "\t{}_log2\t{}_sigma", a.arm_name, a.arm_name)?;
    }
    writeln!(w)?;

    for (i, s) in bundle.samples.iter().enumerate() {
        let Role::Test(fold_idx) = plan.roles[i] else {
            continue;
        };
        let fold_id = plan.fold_ids[fold_idx];
        let yb = match s.y_binary {
            Some(true) => "1",
            Some(false) => "0",
            None => "NA",
        };
        let (ml, mc) = match s.mic {
            Some(m) => {
                let c = match m.censor {
                    Censor::Exact => "exact",
                    Censor::AtMost => "at_most",
                    Censor::Above => "above",
                };
                (m.log2.to_string(), c)
            }
            None => ("NA".to_string(), "NA"),
        };
        write!(
            w,
            "{}\t{}\t{fold_id}\t{yb}\t{ml}\t{mc}",
            s.sample_idx, s.sample_id
        )?;
        for a in &active_bin {
            match a.oof_scores[i] {
                Some(v) if v.is_finite() => write!(w, "\t{v:.8}")?,
                _ => write!(w, "\tNA")?,
            }
        }
        for a in &active_mic {
            match a.oof_pred_log2[i] {
                Some(v) if v.is_finite() => write!(w, "\t{v:.8}")?,
                _ => write!(w, "\tNA")?,
            }
            match a.oof_sigma[i] {
                Some(v) if v.is_finite() => write!(w, "\t{v:.6}")?,
                _ => write!(w, "\tNA")?,
            }
        }
        writeln!(w)?;
    }

    w.flush()?;
    let enc = w.into_inner()?;
    enc.finish()?;
    Ok(())
}
