//! Exact rev14 (`main`) baseline evaluators using `grm::learn`.
//!
//! Runs:
//! - Binary: `rev14_scm`, `rev14_cart`, `rev14_rf`, `rev14_gbt`, `rev14_lasso`
//!   (on the full matrix, and optionally on the concept-only block) with exact
//!   rev14 defaults (`screened_features = 4000`, `min_support = max(3, n_train / 200)`
//!   strictly on each outer fold's `train` mask).
//! - Quantitative MIC: `rev14_mic_released` (`micplan::Arm::Released`),
//!   `rev14_mic_aft` (`micplan::Arm::Aft`), `rev14_mic_linear_aft`
//!   (`micplan::Arm::LinearAftAmr`) via `grm::learn::micplan::fit_plan_with_programs`.

use crate::bundle::{CohortBundle, FoldPlan};
use crate::metrics::{ArmOutputs, BinaryArmOutput, MicArmOutput};
use anyhow::{Result, bail};
use grm::bits::{BitMatrix, Bits};
use grm::curate::Mic;
use grm::learn::eval::{EvalConfig, Role};
use grm::learn::gbt::{self, GbtParams, Objective};
use grm::learn::lasso;
use grm::learn::micplan::{self, Arm as MicArm, HoldoutGrouping};
use grm::learn::scm;
use grm::learn::tree::{self, ForestParams, TreeParams};
use grm::learn::{
    holdout, screen, train_prevalence, training_candidates, training_folds, tuning_holdout,
    validate_folds,
};
use serde_json::json;
use std::collections::BTreeSet;
use std::time::Instant;

const GBT_HOLDOUT: f64 = 0.15;
const LASSO_HOLDOUT: f64 = 0.20;
const LASSO_MAX_NONZERO: usize = 400;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TuningGroupsMode {
    Auto,
    Lineage,
    Study,
    None,
}

impl TuningGroupsMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Lineage => "lineage",
            Self::Study => "study",
            Self::None => "none",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConceptOnlyMode {
    Auto,
    Always,
    Never,
}

impl ConceptOnlyMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Always => "always",
            Self::Never => "never",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Rev14RunConfig {
    pub eval: EvalConfig,
    pub tuning_groups: TuningGroupsMode,
    pub concept_only: ConceptOnlyMode,
    pub run_binary: bool,
    pub run_mic: bool,
}

/// Runs all enabled rev14 baseline arms (binary full, optional binary concept-only, and MIC).
pub fn run_rev14_baselines(
    bundle: &CohortBundle,
    plan: &FoldPlan,
    cfg: &Rev14RunConfig,
) -> Result<ArmOutputs> {
    let mut out = ArmOutputs::default();
    let concept_x = bundle.concept_matrix();

    if cfg.run_binary {
        let full_bin = run_rev14_binary_block(
            bundle,
            plan,
            &bundle.x,
            "full",
            "",
            cfg.tuning_groups,
            &cfg.eval,
        )?;
        out.binary.extend(full_bin);

        let should_run_concept = match cfg.concept_only {
            ConceptOnlyMode::Always => concept_x.is_some(),
            ConceptOnlyMode::Auto => {
                bundle.manifest.concept_rows > 0
                    && bundle.manifest.concept_rows < bundle.manifest.n_features
            }
            ConceptOnlyMode::Never => false,
        };
        if should_run_concept && let Some(cx_block) = &concept_x {
            let concept_bin = run_rev14_binary_block(
                bundle,
                plan,
                cx_block,
                "concept",
                "_concept",
                cfg.tuning_groups,
                &cfg.eval,
            )?;
            out.binary.extend(concept_bin);
        }
    }

    if cfg.run_mic {
        let mic_arms = run_rev14_mic_arms(
            bundle,
            plan,
            concept_x.as_ref(),
            cfg.tuning_groups,
            &cfg.eval,
        );
        out.mic.extend(mic_arms);
    }

    Ok(out)
}

fn select_tuning_groups<'a>(
    bundle: &'a CohortBundle,
    train: &Bits,
    mode: TuningGroupsMode,
) -> (Option<&'a [u32]>, &'static str) {
    let pick_if_multi = |ids: &'a [u32], unit: &'static str| -> (Option<&'a [u32]>, &'static str) {
        let distinct = train
            .iter_ones()
            .map(|i| ids[i])
            .collect::<BTreeSet<_>>()
            .len();
        if distinct >= 2 {
            (Some(ids), unit)
        } else {
            (None, "group")
        }
    };
    match mode {
        TuningGroupsMode::Auto | TuningGroupsMode::Lineage => {
            pick_if_multi(&bundle.lineage_ids, "lineage")
        }
        TuningGroupsMode::Study => pick_if_multi(&bundle.study_ids, "study"),
        TuningGroupsMode::None => (None, "group"),
    }
}

fn resolve_inner_folds(
    y: &Bits,
    train: &Bits,
    groups: Option<&[u32]>,
    desired_k: usize,
    seed: u64,
) -> Option<(Vec<usize>, usize)> {
    // Try grouped inner folds at desired_k, then stratified at desired_k, then stratified down to 2.
    let mut attempts: Vec<(Option<&[u32]>, usize)> = Vec::new();
    if let Some(g) = groups {
        attempts.push((Some(g), desired_k));
    }
    attempts.push((None, desired_k));
    if desired_k > 2 {
        attempts.push((None, 2));
    }
    for (g, k) in attempts {
        if k < 2 {
            continue;
        }
        let inner = training_folds(y, train, g, k, seed);
        if validate_folds(y, train, &inner, k).is_ok() {
            return Some((inner, k));
        }
    }
    None
}

fn resolve_tuning_holdout(
    train: &Bits,
    y: &Bits,
    groups: Option<&[u32]>,
    unit: &str,
    frac: f64,
    seed: u64,
) -> Option<(Bits, Bits)> {
    let has_both = |m: &Bits| {
        let p = m.and(y).count();
        p > 0 && p < m.count()
    };
    if let Some(g) = groups
        && let Ok((fit_m, val)) = tuning_holdout(train, y, Some(g), unit, frac, seed)
        && has_both(&fit_m)
        && has_both(&val)
    {
        return Some((fit_m, val));
    }
    let (fit_m, val) = holdout(train, y, frac, seed);
    if has_both(&fit_m) && has_both(&val) {
        Some((fit_m, val))
    } else {
        None
    }
}

pub(crate) struct FoldFitOut {
    pub(crate) scores: Option<Vec<f64>>,
    pub(crate) complexity: f64,
}

#[derive(Clone, Debug)]
pub(crate) struct LassoFoldMeta {
    pub(crate) path_points: usize,
    pub(crate) path_unconverged: usize,
    pub(crate) selected_point: Option<usize>,
    pub(crate) refit_converged: Option<bool>,
    pub(crate) null_fit: bool,
}

fn fit_rev14_scm(
    cx: &BitMatrix,
    y: &Bits,
    train: &Bits,
    inner: Option<(&[usize], usize)>,
    cfg: &EvalConfig,
) -> FoldFitOut {
    let Some((folds, k)) = inner else {
        return FoldFitOut {
            scores: None,
            complexity: 0.0,
        };
    };
    let c = scm::select(cx, y, train, cfg.scm_max_rules, folds, k);
    let m = scm::fit(cx, y, train, c.kind, c.p, c.n_rules, false);
    let pred = m.predict(cx);
    let scores = (0..cx.cols)
        .map(|i| pred.contains(i) as u8 as f64)
        .collect();
    FoldFitOut {
        scores: Some(scores),
        complexity: m.rules.len() as f64,
    }
}

fn fit_rev14_cart(
    cx: &BitMatrix,
    y: &Bits,
    train: &Bits,
    inner: Option<(&[usize], usize)>,
    cfg: &EvalConfig,
) -> FoldFitOut {
    let Some((folds, k)) = inner else {
        return FoldFitOut {
            scores: None,
            complexity: 0.0,
        };
    };
    let (depth, _) = tree::select_depth(cx, y, train, folds, k, cfg.cart_max_depth, cfg.tie_rule);
    let t = tree::fit_tree(
        cx,
        y,
        train,
        &TreeParams {
            max_depth: depth,
            min_leaf: 1,
            max_features: None,
            seed: 0,
            tie: cfg.tie_rule,
        },
    );
    let leaves = t.nodes.iter().filter(|n| n.split.is_none()).count();
    FoldFitOut {
        scores: Some(t.predict(cx, depth)),
        complexity: leaves as f64,
    }
}

fn fit_rev14_rf(
    cx: &BitMatrix,
    y: &Bits,
    train: &Bits,
    cfg: &EvalConfig,
    draw_seed: u64,
) -> FoldFitOut {
    let feats = screen(cx, y, train, cfg.screened_features);
    if feats.is_empty() {
        return FoldFitOut {
            scores: None,
            complexity: 0.0,
        };
    }
    let mut screened = BitMatrix::with_cols(cx.cols);
    for &f in &feats {
        screened.push_row(cx.row(f as usize));
    }
    let params = ForestParams {
        seed: draw_seed,
        tie: cfg.tie_rule,
        ..cfg.forest
    };
    let forest = tree::fit_forest(&screened, y, train, &params);
    FoldFitOut {
        scores: Some(forest.predict(&screened)),
        complexity: forest.trees.len() as f64,
    }
}

#[allow(clippy::too_many_arguments)]
fn fit_rev14_gbt(
    cx: &BitMatrix,
    y: &Bits,
    train: &Bits,
    groups: Option<&[u32]>,
    unit: &str,
    cfg: &EvalConfig,
    fold_seed: u64,
    draw_seed: u64,
) -> FoldFitOut {
    let Some((fit_m, val)) = resolve_tuning_holdout(train, y, groups, unit, GBT_HOLDOUT, fold_seed)
    else {
        return FoldFitOut {
            scores: None,
            complexity: 0.0,
        };
    };
    let feats = screen(cx, y, &fit_m, cfg.screened_features);
    let params = GbtParams {
        seed: draw_seed,
        tie: cfg.tie_rule,
        ..cfg.gbt
    };
    let m = gbt::fit(
        cx,
        &Objective::Logistic { y },
        &fit_m,
        &val,
        &feats,
        &params,
    );
    if m.trees.is_empty() {
        FoldFitOut {
            scores: None,
            complexity: 0.0,
        }
    } else {
        FoldFitOut {
            scores: Some(m.predict_proba(cx)),
            complexity: m.trees.len() as f64,
        }
    }
}

/// Selects the minimum validation log-loss converged point on a solved lasso path
/// and refits on the full outer training fold, matching `grm::learn::eval::fit_lasso_from_path`:
/// - An empty path is an intentional null fit (not a solver error).
/// - A non-empty path with no converged candidate is a solver error.
/// - An empty or unconverged final refit point is a solver error (never silently
///   substituted with an earlier point or sub-fold fit).
pub(crate) fn select_and_refit_lasso_from_path(
    cx: &BitMatrix,
    y: &Bits,
    val: &Bits,
    path: Vec<lasso::LassoFit>,
    refit: impl FnOnce(&[f64]) -> Vec<lasso::LassoFit>,
) -> Result<(FoldFitOut, LassoFoldMeta)> {
    let path_points = path.len();
    let path_unconverged = path.iter().filter(|f| !f.convergence.converged).count();
    if path.is_empty() {
        return Ok((
            FoldFitOut {
                scores: None,
                complexity: 0.0,
            },
            LassoFoldMeta {
                path_points: 0,
                path_unconverged: 0,
                selected_point: None,
                refit_converged: None,
                null_fit: true,
            },
        ));
    }
    let Some((best_idx, _)) = path
        .iter()
        .enumerate()
        .filter(|(_, f)| f.convergence.converged)
        .map(|(i, f)| (i, lasso::log_loss(&f.model.predict_proba(cx), y, val)))
        .min_by(|a, b| a.1.total_cmp(&b.1))
    else {
        bail!("lasso path failure: no converged candidate among {path_points} points");
    };

    let lambdas: Vec<f64> = path[..=best_idx].iter().map(|f| f.model.lambda).collect();
    let refit_path = refit(&lambdas);
    let Some(final_fit) = refit_path.last() else {
        bail!("lasso refit failure: selected point {best_idx} returned an empty refit path");
    };
    if !final_fit.convergence.converged {
        bail!(
            "lasso refit failure: selected point {best_idx} is unconverged ({:?})",
            final_fit.convergence
        );
    }
    let model = &final_fit.model;
    let null_fit = model.coef.is_empty();
    let out = if null_fit {
        FoldFitOut {
            scores: None,
            complexity: 0.0,
        }
    } else {
        FoldFitOut {
            scores: Some(model.predict_proba(cx)),
            complexity: model.coef.len() as f64,
        }
    };
    Ok((
        out,
        LassoFoldMeta {
            path_points,
            path_unconverged,
            selected_point: Some(best_idx),
            refit_converged: Some(true),
            null_fit,
        },
    ))
}

#[allow(clippy::too_many_arguments)]
fn fit_rev14_lasso(
    cx: &BitMatrix,
    y: &Bits,
    train: &Bits,
    groups: Option<&[u32]>,
    unit: &str,
    cfg: &EvalConfig,
    fold_seed: u64,
) -> Result<(FoldFitOut, LassoFoldMeta)> {
    let Some((fit_m, val)) =
        resolve_tuning_holdout(train, y, groups, unit, LASSO_HOLDOUT, fold_seed)
    else {
        bail!("no two-class tuning holdout available");
    };
    let feats = screen(cx, y, &fit_m, cfg.screened_features);
    let path = lasso::fit_path_with_status(
        cx,
        y,
        &fit_m,
        &feats,
        cfg.lasso_lambdas,
        LASSO_MAX_NONZERO,
        &mut |_| {},
    );
    select_and_refit_lasso_from_path(cx, y, &val, path, |lambdas| {
        lasso::refit_path_with_status(cx, y, train, &feats, lambdas, &mut |_| {})
    })
}

fn run_rev14_binary_block(
    bundle: &CohortBundle,
    plan: &FoldPlan,
    x: &BitMatrix,
    block_label: &str,
    name_suffix: &str,
    tuning_mode: TuningGroupsMode,
    cfg: &EvalConfig,
) -> Result<Vec<BinaryArmOutput>> {
    let n = bundle.samples.len();
    let n_folds = plan.binary_folds.len();
    let learner_specs: [(&str, bool, bool); 5] = [
        ("rev14_scm", false, false),
        ("rev14_cart", true, false),
        ("rev14_rf", true, false),
        ("rev14_gbt", true, true),
        ("rev14_lasso", true, true),
    ];

    let total_bin_test: usize = plan
        .binary_folds
        .iter()
        .map(|f| f.test.count() as usize)
        .sum();
    if total_bin_test == 0 {
        return Ok(learner_specs
            .iter()
            .map(|(base, _, _)| {
                BinaryArmOutput::unavailable(
                    format!("{base}{name_suffix}"),
                    "rev14",
                    block_label,
                    n,
                    "no tested samples with binary y_binary labels",
                )
            })
            .collect());
    }

    let mut outputs: Vec<BinaryArmOutput> = learner_specs
        .iter()
        .map(|(base, ranked, shift_eval)| BinaryArmOutput {
            arm_name: format!("{base}{name_suffix}"),
            family: "rev14".to_string(),
            feature_block: block_label.to_string(),
            supervision: "binary_only".to_string(),
            ranked: *ranked,
            eval_at_shift_breakpoints: *shift_eval,
            oof_scores: vec![None; n],
            fold_null: vec![false; n_folds],
            fold_complexity: vec![0.0; n_folds],
            fold_fit_ms: vec![0.0; n_folds],
            failed_folds: 0,
            fallback_folds: 0,
            fold_meta: Vec::new(),
            unavailable_reason: None,
        })
        .collect();

    let mut fold_errors: Vec<Vec<String>> = vec![Vec::new(); learner_specs.len()];

    for fold in &plan.binary_folds {
        if fold.test.count() == 0 {
            continue;
        }
        let train_n = fold.train.count();
        let train_pos = fold.train.and(&plan.y_binary).count();
        let valid_two_class = train_pos > 0 && train_pos < train_n;
        let prevalence = if train_n > 0 {
            train_prevalence(&plan.y_binary, &fold.train)
        } else {
            0.5
        };

        let (cx, _rows) = if valid_two_class {
            training_candidates(x, &fold.train, fold.min_support)
        } else {
            (BitMatrix::with_cols(x.cols), Vec::new())
        };
        let (groups, unit) = select_tuning_groups(bundle, &fold.train, tuning_mode);
        let inner = if valid_two_class && cx.rows > 0 {
            resolve_inner_folds(
                &plan.y_binary,
                &fold.train,
                groups,
                cfg.inner_folds,
                fold.fold_seed,
            )
        } else {
            None
        };

        for (li, (base, _, _)) in learner_specs.iter().enumerate() {
            let t0 = Instant::now();
            let dst = &mut outputs[li];
            if *base == "rev14_lasso" && valid_two_class && cx.rows > 0 {
                let res = fit_rev14_lasso(
                    &cx,
                    &plan.y_binary,
                    &fold.train,
                    groups,
                    unit,
                    cfg,
                    fold.fold_seed,
                );
                let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
                dst.fold_fit_ms[fold.fold_idx] = elapsed_ms;
                match res {
                    Ok((fit_out, meta)) => {
                        dst.fold_complexity[fold.fold_idx] = fit_out.complexity;
                        dst.fold_meta.push(json!({
                            "fold_id": fold.fold_id,
                            "status": "ok",
                            "converged": true,
                            "path_points": meta.path_points,
                            "path_unconverged": meta.path_unconverged,
                            "selected_point": meta.selected_point,
                            "refit_converged": meta.refit_converged,
                            "null_fit": meta.null_fit,
                        }));
                        match fit_out.scores {
                            Some(scores) => {
                                for i in fold.test.iter_ones() {
                                    dst.oof_scores[i] = Some(scores[i]);
                                }
                            }
                            None => {
                                dst.fold_null[fold.fold_idx] = true;
                                for i in fold.test.iter_ones() {
                                    dst.oof_scores[i] = Some(prevalence);
                                }
                            }
                        }
                    }
                    Err(e) => {
                        dst.failed_folds += 1;
                        let err_str = format!("{e:#}");
                        fold_errors[li].push(format!(
                            "rev14_lasso ({block_label}) outer fold {}: {err_str}",
                            fold.fold_id
                        ));
                        dst.fold_meta.push(json!({
                            "fold_id": fold.fold_id,
                            "status": "error",
                            "converged": false,
                            "error": err_str,
                        }));
                    }
                }
                continue;
            }

            let fit_out = if !valid_two_class || cx.rows == 0 {
                FoldFitOut {
                    scores: None,
                    complexity: 0.0,
                }
            } else {
                match *base {
                    "rev14_scm" => fit_rev14_scm(
                        &cx,
                        &plan.y_binary,
                        &fold.train,
                        inner.as_ref().map(|(v, k)| (v.as_slice(), *k)),
                        cfg,
                    ),
                    "rev14_cart" => fit_rev14_cart(
                        &cx,
                        &plan.y_binary,
                        &fold.train,
                        inner.as_ref().map(|(v, k)| (v.as_slice(), *k)),
                        cfg,
                    ),
                    "rev14_rf" => {
                        fit_rev14_rf(&cx, &plan.y_binary, &fold.train, cfg, fold.draw_seed)
                    }
                    "rev14_gbt" => fit_rev14_gbt(
                        &cx,
                        &plan.y_binary,
                        &fold.train,
                        groups,
                        unit,
                        cfg,
                        fold.fold_seed,
                        fold.draw_seed,
                    ),
                    _ => unreachable!(),
                }
            };
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

            dst.fold_fit_ms[fold.fold_idx] = elapsed_ms;
            dst.fold_complexity[fold.fold_idx] = fit_out.complexity;
            match fit_out.scores {
                Some(scores) => {
                    for i in fold.test.iter_ones() {
                        dst.oof_scores[i] = Some(scores[i]);
                    }
                }
                None => {
                    dst.fold_null[fold.fold_idx] = true;
                    for i in fold.test.iter_ones() {
                        dst.oof_scores[i] = Some(prevalence);
                    }
                }
            }
        }
    }

    for (dst, errs) in outputs.iter_mut().zip(fold_errors) {
        if !errs.is_empty() {
            dst.unavailable_reason = Some(errs.join("; "));
        }
    }

    Ok(outputs)
}

/// Estimates a uniform non-dyadic dilution-plate log2 offset (such as `-0.321928`
/// for `0.05 * 2^k` plates) strictly from `train` samples with both rounded `mic`
/// and continuous `mic_log2_cont` values. Returns `0.0` on standard dyadic plates
/// or mixed-plate cohorts so zero test-fold leakage can occur.
fn training_plate_offset_log2(bundle: &CohortBundle, train: &Bits) -> f64 {
    let mut offsets: Vec<f64> = train
        .iter_ones()
        .filter_map(|i| {
            let s = &bundle.samples[i];
            match (s.mic, s.mic_log2_cont) {
                (Some(m), Some(cont)) if cont.is_finite() => Some(cont - f64::from(m.log2)),
                _ => None,
            }
        })
        .collect();
    if offsets.is_empty() {
        return 0.0;
    }
    offsets.sort_by(f64::total_cmp);
    let mid = offsets.len() / 2;
    let med = if offsets.len().is_multiple_of(2) {
        0.5 * (offsets[mid - 1] + offsets[mid])
    } else {
        offsets[mid]
    };
    let max_dev = offsets
        .iter()
        .map(|&o| (o - med).abs())
        .fold(0.0_f64, f64::max);
    if med.abs() > 1e-4 && max_dev < 0.05 {
        med
    } else {
        0.0
    }
}

fn run_rev14_mic_arms(
    bundle: &CohortBundle,
    plan: &FoldPlan,
    concept_x: Option<&BitMatrix>,
    tuning_mode: TuningGroupsMode,
    cfg: &EvalConfig,
) -> Vec<MicArmOutput> {
    let n = bundle.samples.len();
    let mic_vec: Vec<Option<Mic>> = bundle.samples.iter().map(|s| s.mic).collect();
    let linear_block_label = if concept_x.is_some() {
        "concept"
    } else {
        "full"
    };
    let program_x = concept_x.unwrap_or(&bundle.x);

    let grouping = match tuning_mode {
        TuningGroupsMode::Auto | TuningGroupsMode::Lineage => Some(HoldoutGrouping {
            primary: &bundle.lineage_ids,
            primary_unit: "lineage",
            primary_note: None,
            lineages: Some(&bundle.lineage_ids),
            duplicates: &[],
        }),
        TuningGroupsMode::Study => Some(HoldoutGrouping {
            primary: &bundle.study_ids,
            primary_unit: "study",
            primary_note: None,
            lineages: Some(&bundle.lineage_ids),
            duplicates: &[],
        }),
        TuningGroupsMode::None => None,
    };

    let arm_specs = [
        ("rev14_mic_released", MicArm::Released, "full"),
        ("rev14_mic_aft", MicArm::Aft, "full"),
        (
            "rev14_mic_linear_aft",
            MicArm::LinearAftAmr,
            linear_block_label,
        ),
    ];

    let mut results = Vec::with_capacity(arm_specs.len());

    for (arm_name, arm_enum, block_label) in arm_specs {
        let mut oof_pred_log2 = vec![None; n];
        let mut oof_sigma = vec![None; n];
        let mut fold_complexity = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_fit_ms = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_meta = Vec::with_capacity(plan.mic_folds.len());
        let mut unavailable_reason: Option<String> = None;

        for fold in &plan.mic_folds {
            if fold.test.count() == 0 {
                fold_complexity.push(0.0);
                fold_fit_ms.push(0.0);
                continue;
            }
            let roles_f: Vec<Role> = (0..n)
                .map(|i| {
                    if fold.test.contains(i) {
                        Role::Test(0)
                    } else if fold.train.contains(i) {
                        Role::Train
                    } else {
                        Role::Unused
                    }
                })
                .collect();
            // Match `micplan`'s exact per-fold seed progression (`seed + fold_idx`).
            let fold_cfg = EvalConfig {
                seed: cfg.seed.wrapping_add(fold.fold_idx as u64),
                learner_seed: cfg
                    .learner_seed
                    .map(|s| s.wrapping_add(fold.fold_idx as u64)),
                ..cfg.clone()
            };

            let t0 = Instant::now();
            let fit = micplan::fit_plan_with_programs(
                &bundle.x,
                &plan.y_for_mic,
                &mic_vec,
                &roles_f,
                1,
                fold.min_support,
                &fold_cfg,
                &[arm_enum],
                grouping.as_ref(),
                Some(program_x),
            );
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            fold_fit_ms.push(elapsed_ms);

            if let Some(why) = fit.unavailable {
                unavailable_reason = Some(why);
                break;
            }
            let arm_unavail = match arm_enum {
                MicArm::Released => fit.released_unavailable,
                MicArm::Aft => fit.aft_unavailable,
                MicArm::LinearAftAmr => fit.linear_aft_amr_unavailable,
                _ => unreachable!(),
            };
            if let Some(why) = arm_unavail {
                unavailable_reason = Some(why);
                break;
            }
            let f0 = &fit.folds[0];
            let plate_offset = training_plate_offset_log2(bundle, &fold.train);
            let off = plate_offset;
            let align_pred = |p: f64| if off != 0.0 { p + off } else { p };
            match arm_enum {
                MicArm::Released => {
                    let trees = f0.released_trees.unwrap_or(0);
                    fold_complexity.push(trees as f64);
                    fold_meta.push(json!({
                        "fold_id": fold.fold_id,
                        "trees": trees,
                        "min_support": fold.min_support,
                        "plate_offset_log2": plate_offset,
                    }));
                    for i in fold.test.iter_ones() {
                        oof_pred_log2[i] = fit.released[i].map(align_pred);
                    }
                }
                MicArm::Aft => {
                    let af = f0.aft.as_ref();
                    let sigma = af.map(|a| a.sigma);
                    let trees = af.map_or(0, |a| a.trees);
                    fold_complexity.push(trees as f64);
                    if let Some(a) = af {
                        fold_meta.push(json!({
                            "fold_id": fold.fold_id,
                            "sigma": a.sigma,
                            "trees": a.trees,
                            "candidates": a.candidates,
                            "val_nll": a.val_nll,
                            "test_nll": a.test_nll,
                            "min_support": fold.min_support,
                            "holdout_unit": a.holdout.unit,
                            "holdout_groups": a.holdout.groups,
                            "holdout_fallback": a.holdout.fallback,
                            "plate_offset_log2": plate_offset,
                        }));
                    }
                    for i in fold.test.iter_ones() {
                        oof_pred_log2[i] = fit.aft[i].map(align_pred);
                        oof_sigma[i] = sigma;
                    }
                }
                MicArm::LinearAftAmr => {
                    let lf = f0.linear_aft_amr.as_ref();
                    let sigma = lf.map(|l| l.sigma);
                    let feats_used = lf.map_or(0, |l| l.features_used);
                    fold_complexity.push(feats_used as f64);
                    if let Some(l) = lf {
                        fold_meta.push(json!({
                            "fold_id": fold.fold_id,
                            "sigma": l.sigma,
                            "lambda": l.lambda,
                            "features_used": l.features_used,
                            "candidates": l.candidates,
                            "iterations": l.iterations,
                            "val_nll": l.val_nll,
                            "test_nll": l.test_nll,
                            "min_support": fold.min_support,
                            "holdout_unit": l.holdout.unit,
                            "holdout_groups": l.holdout.groups,
                            "holdout_fallback": l.holdout.fallback,
                            "plate_offset_log2": plate_offset,
                        }));
                    }
                    for i in fold.test.iter_ones() {
                        oof_pred_log2[i] = fit.linear_aft_amr[i].map(align_pred);
                        oof_sigma[i] = sigma;
                    }
                }
                _ => unreachable!(),
            }
        }

        if let Some(why) = unavailable_reason {
            results.push(MicArmOutput::unavailable(
                arm_name,
                "rev14",
                block_label,
                n,
                why,
            ));
        } else {
            results.push(MicArmOutput {
                arm_name: arm_name.to_string(),
                family: "rev14".to_string(),
                feature_block: block_label.to_string(),
                oof_pred_log2,
                oof_sigma,
                cutoff_offset: 0.5,
                use_normal_cdf: false,
                fold_complexity,
                fold_fit_ms,
                failed_folds: 0,
                fallback_folds: 0,
                fold_meta,
                unavailable_reason: None,
            });
        }
    }

    results
}
