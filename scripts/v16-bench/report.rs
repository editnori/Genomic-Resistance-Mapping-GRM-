//! Writers for `benchmark_results.json`, `benchmark_summary.md`, and optional
//! `oof_predictions.tsv.gz`.

use crate::bundle::{CohortBundle, FoldPlan, FoldSummary};
use crate::metrics::{
    BinaryArmOutput, BinaryArmReport, BreakpointShiftTable, MicArmOutput, MicArmReport,
    PairedComparisons, PairedDeltaReport,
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
    pub breakpoint_inclusive: bool,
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
    pub paired_comparisons: PairedComparisons,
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
        breakpoint_inclusive: bundle.breakpoint_inclusive,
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
        let op = if c.breakpoint_inclusive { ">=" } else { ">" };
        let _ = writeln!(
            s,
            "- **Primary breakpoint:** log2 = {:.3} (`MIC {} {:.4} mg/L`)",
            bp,
            op,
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
            "| Arm | Supervision | Block | Status | No-Calls | BA | AUROC | AUPRC | F1 | Sens | Spec | VME | ME | MCC | Fit (ms) |"
        );
        let _ = writeln!(
            s,
            "| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
        let mut disqualified_bin: Vec<String> = Vec::new();
        for row in ok_bin {
            let m = row.metrics.as_ref().expect("filtered");
            let nc_total = row.no_call_r + row.no_call_s;
            if row.status != "ok" || row.fallback_folds > 0 || nc_total > 0 {
                disqualified_bin.push(format!(
                    "`{}` ({}, {} fallback fold(s), no_call={}/{} [R={}, S={}])",
                    row.arm,
                    row.status,
                    row.fallback_folds,
                    nc_total,
                    m.n,
                    row.no_call_r,
                    row.no_call_s
                ));
            }
            let _ = writeln!(
                s,
                "| `{}` | {} | {} | {} | {}/{} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                row.arm,
                row.supervision,
                row.feature_block,
                row.status,
                nc_total,
                m.n,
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
        if !disqualified_bin.is_empty() {
            let _ = writeln!(
                s,
                "> **Status note:** {} had non-ok status or partial no-calls; arms with `status` in \
                 `no_call`, `fallback`, `partial_fallback`, or `unconverged` (including any \
                 MIC-assisted blend whose S/R half is null) are excluded from Best v16 selection.",
                disqualified_bin.join(", ")
            );
            let _ = writeln!(s);
        }
    }

    // Table 2: Quantitative MIC regression.
    let ok_mic: Vec<&MicArmReport> = report
        .mic_results
        .iter()
        .filter(|r| r.metrics.is_some())
        .collect();
    if !ok_mic.is_empty() {
        let has_int_grid = ok_mic.iter().any(|r| {
            r.metrics
                .as_ref()
                .is_some_and(|m| m.rmse_censored_integer_grid.is_some())
        });
        let _ = writeln!(s, "## Quantitative MIC Regression (Out-of-Fold)");
        let _ = writeln!(s);
        if has_int_grid {
            let _ = writeln!(
                s,
                "| Arm | Block | RMSE (cens) | RMSE (int) | RMSE (exact) | RMSE (>right) | EA±1 (exact) | EA±1 (all) | EA±1 (int) | Interval NLL | NLL Family | Conv | Fit (ms) |"
            );
            let _ = writeln!(
                s,
                "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :---: | ---: |"
            );
        } else {
            let _ = writeln!(
                s,
                "| Arm | Block | RMSE (cens) | RMSE (exact) | RMSE (>right) | EA±1 (exact) | EA±1 (all) | Interval NLL | NLL Family | Conv | Fit (ms) |"
            );
            let _ = writeln!(
                s,
                "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :---: | ---: |"
            );
        }
        let mut any_non_converged = false;
        let mut any_interval_nll = false;
        let mut fallback_mic: Vec<String> = Vec::new();
        for row in ok_mic {
            let m = row.metrics.as_ref().expect("filtered");
            if m.interval_nll.is_some() {
                any_interval_nll = true;
            }
            if row.fallback_folds > 0 || row.status == "fallback" {
                fallback_mic.push(format!(
                    "`{}` ({}, {} fallback fold(s))",
                    row.arm, row.status, row.fallback_folds
                ));
            }
            let conv_cell = match row.all_folds_converged {
                Some(true) => "yes",
                Some(false) => {
                    any_non_converged = true;
                    "NO (!)"
                }
                None => "—",
            };
            let nll_fam = m.interval_nll_family.as_deref().unwrap_or("—");
            if has_int_grid {
                let _ = writeln!(
                    s,
                    "| `{}` | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                    row.arm,
                    row.feature_block,
                    fmt_f(m.rmse_censored),
                    fmt_opt(m.rmse_censored_integer_grid),
                    fmt_opt(m.rmse_exact),
                    fmt_opt(m.rmse_right_censored),
                    fmt_opt(m.ea_exact),
                    fmt_f(m.ea_all),
                    fmt_opt(m.ea_all_integer_grid),
                    fmt_opt(m.interval_nll),
                    nll_fam,
                    conv_cell,
                    fmt_ms(row.fit_ms),
                );
            } else {
                let _ = writeln!(
                    s,
                    "| `{}` | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                    row.arm,
                    row.feature_block,
                    fmt_f(m.rmse_censored),
                    fmt_opt(m.rmse_exact),
                    fmt_opt(m.rmse_right_censored),
                    fmt_opt(m.ea_exact),
                    fmt_f(m.ea_all),
                    fmt_opt(m.interval_nll),
                    nll_fam,
                    conv_cell,
                    fmt_ms(row.fit_ms),
                );
            }
        }
        let _ = writeln!(s);
        if any_interval_nll {
            let _ = writeln!(
                s,
                "> **Interval NLL note:** `interval_nll` is only comparable within the same \
                 likelihood family (`gaussian_continuous` vs `logistic_integer`)."
            );
            let _ = writeln!(s);
        }
        if any_non_converged {
            let _ = writeln!(
                s,
                "> **Convergence note:** Arms marked `NO (!)` did not converge on all outer folds \
                 and are excluded from Best v16 selection."
            );
            let _ = writeln!(s);
        }
        if !fallback_mic.is_empty() {
            let _ = writeln!(
                s,
                "> **Fallback note:** {} fell back to an auxiliary baseline on one or more outer \
                 folds; arms with `status=fallback` or `status=partial_fallback` are excluded \
                 from Best v16 selection.",
                fallback_mic.join(", ")
            );
            let _ = writeln!(s);
        }
    }

    // Paired v16 vs rev14 bootstrap 95% CI comparisons.
    let pc = &report.paired_comparisons;
    if !pc.binary_vs_best_rev14.is_empty()
        || pc
            .best_mic_assisted_binary_vs_rev14_mic_plus_binary
            .is_some()
        || pc.best_mic_assisted_binary_vs_rev14_aft.is_some()
        || !pc.mic_vs_best_rev14.is_empty()
    {
        let _ = writeln!(
            s,
            "## Paired Head-to-Head Comparisons (Stratified 95% Bootstrap CI)"
        );
        let _ = writeln!(s);
        let validity_tag = |r: &PairedDeltaReport| -> &'static str {
            if r.cluster_inference_valid {
                ""
            } else {
                " [unclustered / low-k: not significant]"
            }
        };
        if let Some(b) = &pc.best_v16_binary_vs_best_rev14 {
            let ps = if b.post_selection_adjusted {
                ", post-selection adjusted"
            } else {
                ""
            };
            let vtag = validity_tag(b);
            let _ = writeln!(
                s,
                "- **Best Binary-Only v16 vs Best rev14:** `{}` vs `{}`: ΔBA = {:+.4} (95% CI [{:+.4}, {:+.4}], n={}, n_clusters={}, {} replicates, unit={}{ps}){vtag}",
                b.v16_arm,
                b.rev14_arm,
                b.delta,
                b.ci95_low,
                b.ci95_high,
                b.n_paired,
                b.n_clusters,
                b.n_bootstrap,
                b.resampling_unit,
            );
        }
        if let Some(mpb) = &pc.best_mic_assisted_binary_vs_rev14_mic_plus_binary {
            let ps = if mpb.post_selection_adjusted {
                ", post-selection adjusted"
            } else {
                ""
            };
            let vtag = validity_tag(mpb);
            let _ = writeln!(
                s,
                "- **Best MIC-Assisted v16 Binary vs rev14 S/R+MIC Blend:** `{}` vs `{}`: ΔBA = {:+.4} (95% CI [{:+.4}, {:+.4}], n={}, n_clusters={}, {} replicates, unit={}{ps}){vtag}",
                mpb.v16_arm,
                mpb.rev14_arm,
                mpb.delta,
                mpb.ci95_low,
                mpb.ci95_high,
                mpb.n_paired,
                mpb.n_clusters,
                mpb.n_bootstrap,
                mpb.resampling_unit,
            );
        }
        if let Some(ma) = &pc.best_mic_assisted_binary_vs_rev14_aft {
            let ps = if ma.post_selection_adjusted {
                ", post-selection adjusted"
            } else {
                ""
            };
            let vtag = validity_tag(ma);
            let _ = writeln!(
                s,
                "- **Best MIC-Assisted v16 Binary vs Best rev14 AFT (MIC-only reference):** `{}` vs `{}`: ΔBA = {:+.4} (95% CI [{:+.4}, {:+.4}], n={}, n_clusters={}, {} replicates, unit={}{ps}){vtag}",
                ma.v16_arm,
                ma.rev14_arm,
                ma.delta,
                ma.ci95_low,
                ma.ci95_high,
                ma.n_paired,
                ma.n_clusters,
                ma.n_bootstrap,
                ma.resampling_unit,
            );
        }
        if let Some(m) = &pc.best_v16_mic_vs_best_rev14 {
            let ps = if m.post_selection_adjusted {
                ", post-selection adjusted"
            } else {
                ""
            };
            let vtag = validity_tag(m);
            let _ = writeln!(
                s,
                "- **Best Converged v16 MIC vs Best rev14:** `{}` vs `{}`: ΔRMSE(c) = {:+.4} (95% CI [{:+.4}, {:+.4}], n={}, n_clusters={}, {} replicates, unit={}{ps}; negative favors v16){vtag}",
                m.v16_arm,
                m.rev14_arm,
                m.delta,
                m.ci95_low,
                m.ci95_high,
                m.n_paired,
                m.n_clusters,
                m.n_bootstrap,
                m.resampling_unit,
            );
        }
        if !pc.disqualified_non_converged_mic_arms.is_empty() {
            let _ = writeln!(
                s,
                "- **Disqualified non-converged MIC arm(s):** {}",
                pc.disqualified_non_converged_mic_arms
                    .iter()
                    .map(|a| format!("`{a}`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
        let _ = writeln!(s);
        let _ = writeln!(
            s,
            "| Metric | v16 Arm | rev14 Baseline | v16 | rev14 | Δ (v16 - rev14) | 95% Bootstrap CI | 0 Excluded | Unit | Clusters | Post-Sel | Conv |"
        );
        let _ = writeln!(
            s,
            "| :--- | :--- | :--- | ---: | ---: | ---: | :---: | :---: | :--- | ---: | :---: | :---: |"
        );
        let write_delta_row = |dst: &mut String, label: &str, r: &PairedDeltaReport| {
            let conv = match r.v16_all_folds_converged {
                Some(true) => "yes",
                Some(false) => "NO (!)",
                None => "-",
            };
            let sig = if r.excludes_zero {
                "yes"
            } else if !r.cluster_inference_valid {
                "no [unclustered / low-k: not significant]"
            } else {
                "no"
            };
            let ps = if r.post_selection_adjusted {
                "yes"
            } else {
                "no"
            };
            let _ = writeln!(
                dst,
                "| {} | `{}` | `{}` | {} | {} | {:+.4} | [{:+.4}, {:+.4}] | {} | {} | {} | {} | {} |",
                label,
                r.v16_arm,
                r.rev14_arm,
                fmt_f(r.v16_value),
                fmt_f(r.rev14_value),
                r.delta,
                r.ci95_low,
                r.ci95_high,
                sig,
                r.resampling_unit,
                r.n_clusters,
                ps,
                conv,
            );
        };
        for r in &pc.binary_vs_best_rev14 {
            write_delta_row(&mut s, "ΔBA (binary-only)", r);
        }
        if let Some(mpb) = &pc.best_mic_assisted_binary_vs_rev14_mic_plus_binary {
            write_delta_row(&mut s, "ΔBA (MIC-assisted vs S/R+MIC)", mpb);
        }
        if let Some(ma) = &pc.best_mic_assisted_binary_vs_rev14_aft {
            write_delta_row(&mut s, "ΔBA (MIC-assisted vs AFT-only)", ma);
        }
        for r in &pc.mic_vs_best_rev14 {
            write_delta_row(&mut s, "ΔRMSE(c)", r);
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
        let _ = writeln!(s, "## Unavailable / Errored / Pending Arms");
        let _ = writeln!(s);
        for row in unavail_bin {
            let tag = if row.status == "error" {
                format!("ERROR, {} failed fold(s)", row.failed_folds)
            } else {
                row.status.clone()
            };
            let _ = writeln!(
                s,
                "- `{}` (binary, {}, {tag}): {}",
                row.arm,
                row.feature_block,
                row.unavailable_reason.as_deref().unwrap_or("unavailable")
            );
        }
        for row in unavail_mic {
            let tag = if row.status == "error" {
                format!("ERROR, {} failed fold(s)", row.failed_folds)
            } else {
                row.status.clone()
            };
            let _ = writeln!(
                s,
                "- `{}` (mic, {}, {tag}): {}",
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
        .filter(|a| a.unavailable_reason.is_none() && a.failed_folds == 0)
        .collect();
    let active_mic: Vec<&MicArmOutput> = mic_outputs
        .iter()
        .filter(|a| a.unavailable_reason.is_none() && a.failed_folds == 0)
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
