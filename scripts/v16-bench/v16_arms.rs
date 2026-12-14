//! Live dispatch for all five integrated GRM v16 algorithm arms:
//! - `staged_resid`: Stage-1 concept bottleneck + Stage-2 gated residual/XOR + multi-study gate
//! - `burden`: LoF/AA unit collapse + SPA/SKAT-O scan + familiar neighborhood + HierarchicalR silencing
//! - `delta_mic`: Sister-clade interval-censored ΔMIC test across independent origins (Newick or UPGMA)
//! - `tobit`: Interval-censored L2 Tobit MLE (`concept`, `full`) + Laplace-EM Crossed Site/Lineage RE Tobit
//! - `bundle`: Label-free `BundleDictionary` feature-bundle identifiability + unified v16 binary blend

use crate::bundle::{CohortBundle, FeatureBlock, FoldPlan, breakpoint_threshold};
use crate::metrics::{ArmOutputs, BinaryArmOutput, MicArmOutput};
use crate::rev14::TuningGroupsMode;
use anyhow::{Result, bail};
use grm::bits::{self, BitMatrix, Bits};
use grm::curate::Censor;
use grm::learn::bundle_report::{BundleDictionary, DEFAULT_BAND};
use grm::learn::burden_neighborhood::{
    AaStates, BurdenNeighborhoodConfig, BurdenNeighborhoodModel, BurdenUnitInputs, Cohort,
    FamiliarFeature, collapse_aa_states, collapse_lof_units,
};
use grm::learn::delta_mic_sister::{self, DeltaMicConfig, MicInterval, MicObservation};
use grm::learn::eval::EvalConfig;
use grm::learn::gbt::{self, GbtParams, Objective};
use grm::learn::phylogeny::{self, DistanceMetric};
use grm::learn::staged_resid::{self, StagedResidConfig, StagedResidFit};
use grm::learn::tobit_mic::{self, CrossedReConfig, TOBIT_LAMBDAS};
use grm::learn::{holdout, screen, screen_mic_censored, train_prevalence, tuning_holdout};
use serde_json::json;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

const DELTA_MIC_MAX_SUB: usize = 1024;
const DELTA_MIC_MAX_POS: usize = 512;
const DELTA_MIC_MAX_RESID_SCAN: usize = 120;
const MIN_NEUTRAL_BG_FEATURES: usize = 20;
const MAX_NEUTRAL_BG_FEATURES: usize = 2048;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum V16Arm {
    StagedResid,
    Burden,
    DeltaMic,
    Tobit,
    Bundle,
}

impl V16Arm {
    pub const ALL: [V16Arm; 5] = [
        V16Arm::StagedResid,
        V16Arm::Burden,
        V16Arm::DeltaMic,
        V16Arm::Tobit,
        V16Arm::Bundle,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::StagedResid => "staged_resid",
            Self::Burden => "burden",
            Self::DeltaMic => "delta_mic",
            Self::Tobit => "tobit",
            Self::Bundle => "bundle",
        }
    }

    pub fn parse(token: &str) -> Result<Self> {
        match token.trim().to_ascii_lowercase().as_str() {
            "staged_resid" | "staged-resid" => Ok(Self::StagedResid),
            "burden" => Ok(Self::Burden),
            "delta_mic" | "delta-mic" => Ok(Self::DeltaMic),
            "tobit" => Ok(Self::Tobit),
            "bundle" => Ok(Self::Bundle),
            other => bail!("unknown v16 arm {other:?}"),
        }
    }
}

#[derive(Clone, Debug)]
pub struct V16RunConfig {
    pub eval: EvalConfig,
    pub tuning_groups: TuningGroupsMode,
    pub run_binary: bool,
    pub run_mic: bool,
}

/// Dispatches one v16 arm on `(bundle, plan, cfg)` and returns standardized OOF outputs.
pub fn run_v16_arm(
    arm: V16Arm,
    bundle: &CohortBundle,
    plan: &FoldPlan,
    cfg: &V16RunConfig,
) -> Result<ArmOutputs> {
    match arm {
        V16Arm::StagedResid => run_staged_resid(bundle, plan, cfg),
        V16Arm::Burden => run_burden(bundle, plan, cfg),
        V16Arm::DeltaMic => run_delta_mic(bundle, plan, cfg),
        V16Arm::Tobit => run_tobit(bundle, plan, cfg),
        V16Arm::Bundle => run_bundle(bundle, plan, cfg),
    }
}

fn slice_rows(x: &BitMatrix, rows: &[usize]) -> BitMatrix {
    let mut out = BitMatrix::with_cols(x.cols);
    for &r in rows {
        out.push_row(x.row(r));
    }
    out
}

fn split_concept_residual(
    bundle: &CohortBundle,
) -> (BitMatrix, BitMatrix, Vec<String>, Vec<String>) {
    let concept_rows = bundle.manifest.concept_rows.min(bundle.x.rows);
    let concept_idx: Vec<usize> = (0..concept_rows).collect();
    let resid_idx: Vec<usize> = (concept_rows..bundle.x.rows).collect();
    let x_concepts = slice_rows(&bundle.x, &concept_idx);
    let x_residual = slice_rows(&bundle.x, &resid_idx);
    let concept_names: Vec<String> = concept_idx
        .iter()
        .map(|&i| bundle.features[i].name.clone())
        .collect();
    let residual_names: Vec<String> = resid_idx
        .iter()
        .map(|&i| bundle.features[i].name.clone())
        .collect();
    (x_concepts, x_residual, concept_names, residual_names)
}

fn extract_intervals(bundle: &CohortBundle) -> (Vec<f64>, Vec<f64>, f64) {
    let n = bundle.samples.len();
    let mut lo = Vec::with_capacity(n);
    let mut hi = Vec::with_capacity(n);
    let mut exact_hi_deltas = Vec::new();
    for s in &bundle.samples {
        if let (Some(a), Some(b)) = (s.mic_lo, s.mic_hi) {
            lo.push(a);
            hi.push(b);
            if a.is_finite()
                && b.is_finite()
                && let Some(v) = s.mic_log2_cont
            {
                exact_hi_deltas.push(b - v);
            }
        } else if let Some(m) = s.mic {
            let v = s.mic_log2_cont.unwrap_or(m.log2 as f64);
            let (a, b) = tobit_mic::mic_to_interval(v, m.censor, false);
            lo.push(a);
            hi.push(b);
            if a.is_finite() && b.is_finite() {
                exact_hi_deltas.push(b - v);
            }
        } else {
            lo.push(f64::NEG_INFINITY);
            hi.push(f64::INFINITY);
        }
    }
    let cutoff_offset = if exact_hi_deltas.is_empty() {
        0.5
    } else {
        exact_hi_deltas.sort_by(f64::total_cmp);
        let med = exact_hi_deltas[exact_hi_deltas.len() / 2];
        if med.abs() < 0.25 { 0.0 } else { 0.5 }
    };
    (lo, hi, cutoff_offset)
}

fn resolve_inner_holdout(
    train: &Bits,
    y: &Bits,
    bundle: &CohortBundle,
    mode: TuningGroupsMode,
    frac: f64,
    seed: u64,
) -> (Bits, Bits) {
    let (groups, unit) = match mode {
        TuningGroupsMode::Auto | TuningGroupsMode::Lineage => {
            (Some(bundle.lineage_ids.as_slice()), "lineage")
        }
        TuningGroupsMode::Study => (Some(bundle.study_ids.as_slice()), "study"),
        TuningGroupsMode::None => (None, "none"),
    };
    if let Some(g) = groups
        && let Ok(pair) = tuning_holdout(train, y, Some(g), unit, frac, seed)
    {
        return pair;
    }
    holdout(train, y, frac, seed)
}

/// Dense-remaps arbitrary integer IDs into `0..K`, pooling rare categories with
/// fewer than `min_count` training samples into a single overflow cluster so
/// crossed random-effects / cluster-intercept Cholesky stays well-conditioned.
fn compact_ids_on_train_with_map(
    raw: &[u32],
    train: &Bits,
    min_count: usize,
    max_groups: usize,
) -> (Vec<usize>, Vec<Option<u32>>) {
    let mut counts: BTreeMap<u32, usize> = BTreeMap::new();
    for i in train.iter_ones() {
        *counts.entry(raw[i]).or_insert(0) += 1;
    }
    let mut ranked: Vec<(usize, u32)> = counts
        .into_iter()
        .filter(|&(_, c)| c >= min_count)
        .map(|(id, c)| (c, id))
        .collect();
    ranked.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    ranked.truncate(max_groups.saturating_sub(1).max(1));

    let mut map: HashMap<u32, usize> = HashMap::new();
    let mut raw_ids: Vec<Option<u32>> = Vec::with_capacity(ranked.len() + 1);
    for (idx, (_, id)) in ranked.into_iter().enumerate() {
        map.insert(id, idx);
        raw_ids.push(Some(id));
    }
    let overflow = map.len();
    let mut any_overflow = false;
    let compacted: Vec<usize> = raw
        .iter()
        .map(|id| match map.get(id) {
            Some(&idx) => idx,
            None => {
                any_overflow = true;
                overflow
            }
        })
        .collect();
    if any_overflow {
        raw_ids.push(None);
    }
    (compacted, raw_ids)
}

fn compact_ids_on_train(
    raw: &[u32],
    train: &Bits,
    min_count: usize,
    max_groups: usize,
) -> Vec<usize> {
    compact_ids_on_train_with_map(raw, train, min_count, max_groups).0
}

fn staged_resid_fold_meta(
    fold_id: usize,
    model: &StagedResidFit,
    x_residual_rows: usize,
    residual_names: &[String],
) -> serde_json::Value {
    let mut selected_residual: BTreeSet<String> = BTreeSet::new();
    for tree in &model.stage2.trees {
        for node in &tree.nodes {
            if let Some(f) = node.feature {
                let fi = f as usize;
                if fi < x_residual_rows {
                    selected_residual.insert(
                        residual_names
                            .get(fi)
                            .cloned()
                            .unwrap_or_else(|| format!("res_{fi}")),
                    );
                }
            }
        }
    }
    let selected_residual_features: Vec<String> = selected_residual.into_iter().collect();

    let interaction_pairs: Vec<serde_json::Value> = model
        .interactions
        .iter()
        .map(|ia| {
            let left_name = residual_names
                .get(ia.left as usize)
                .cloned()
                .unwrap_or_else(|| format!("res_{}", ia.left));
            let right_name = residual_names
                .get(ia.right as usize)
                .cloned()
                .unwrap_or_else(|| format!("res_{}", ia.right));
            json!({
                "left": left_name,
                "right": right_name,
                "op": ia.op.symbol(),
            })
        })
        .collect();

    let mut concepts = model.report.known_concept.clone();
    concepts.sort_by(|a, b| {
        b.importance
            .total_cmp(&a.importance)
            .then_with(|| a.feature_id.cmp(&b.feature_id))
    });
    let selected_concepts: Vec<String> = concepts.into_iter().take(32).map(|c| c.name).collect();

    let candidate_bundles: Vec<serde_json::Value> = model
        .report
        .candidate_bundle
        .iter()
        .map(|b| {
            json!({
                "bundle_id": b.bundle_id,
                "representative": b.representative_name,
                "kind": b.bundle_kind,
                "identifiable_single_locus": b.identifiable_single_locus,
                "total_members": b.total_members,
                "exact_tie_count": b.exact_tie_count,
                "near_tie_count": b.near_tie_count,
                "members": b
                    .members
                    .iter()
                    .take(16)
                    .map(|m| m.name.clone())
                    .collect::<Vec<_>>(),
            })
        })
        .collect();

    let quarantined_examples: Vec<serde_json::Value> = model
        .report
        .quarantined
        .iter()
        .take(16)
        .map(|q| {
            json!({
                "representative": q.representative_name,
                "reasons": q.gate_audit.quarantine_reasons,
            })
        })
        .collect();

    json!({
        "fold_id": fold_id,
        "status": "ok",
        "stage1_kind": model.stage1.kind_name(),
        "stage1_complexity": model.stage1.complexity(),
        "stage2_trees": model.stage2.trees.len(),
        "guardrail_accepted": model.report.guardrail.accepted,
        "guardrail_rollback_reason": model.report.guardrail.rollback_reason,
        "selected_concepts": selected_concepts,
        "selected_residual_features": selected_residual_features,
        "interaction_pairs": interaction_pairs,
        "candidate_bundles": candidate_bundles,
        "n_quarantined": model.report.quarantined.len(),
        "quarantined_examples": quarantined_examples,
    })
}

/// Deterministic evenly-spaced selection of `k` elements from `items`
/// (returns all elements when `items.len() <= k`).
fn evenly_spaced_pick(items: &[usize], k: usize) -> Vec<usize> {
    if k == 0 || items.is_empty() {
        return Vec::new();
    }
    if items.len() <= k {
        return items.to_vec();
    }
    let n = items.len();
    (0..k).map(|j| items[(j * n) / k]).collect()
}

/// Resistance-stratified deterministic sample subset for `delta_mic_sister`:
/// - Returns the full training fold when `n_train <= max_n` (`1,024`).
/// - Otherwise retains ALL resistant isolates up to `max_pos` (`512`) and
///   fills the remaining slots with lineage-matched susceptible controls
///   before spreading any leftover slots evenly across remaining controls.
pub(crate) fn stratified_delta_mic_subset(
    train: &Bits,
    y_for_mic: &Bits,
    lineage_ids: &[u32],
    max_n: usize,
    max_pos: usize,
) -> Vec<usize> {
    let train_all: Vec<usize> = train.iter_ones().collect();
    if train_all.len() <= max_n {
        return train_all;
    }

    let mut pos: Vec<usize> = Vec::new();
    let mut neg: Vec<usize> = Vec::new();
    for &s in &train_all {
        if y_for_mic.contains(s) {
            pos.push(s);
        } else {
            neg.push(s);
        }
    }

    let n_pos_target = if pos.len() <= max_pos {
        pos.len()
    } else if neg.len() < max_n.saturating_sub(max_pos) {
        max_n.saturating_sub(neg.len()).min(pos.len())
    } else {
        max_pos
    };
    let n_neg_target = max_n.saturating_sub(n_pos_target).min(neg.len());

    pos.sort_unstable_by_key(|&s| (lineage_ids[s], s));
    let chosen_pos = evenly_spaced_pick(&pos, n_pos_target);

    let mut pos_by_lin: BTreeMap<u32, usize> = BTreeMap::new();
    for &s in &chosen_pos {
        *pos_by_lin.entry(lineage_ids[s]).or_insert(0) += 1;
    }
    let mut neg_by_lin: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for &s in &neg {
        neg_by_lin.entry(lineage_ids[s]).or_default().push(s);
    }

    let mut chosen_neg: Vec<usize> = Vec::with_capacity(n_neg_target);
    let mut chosen_neg_set: BTreeSet<usize> = BTreeSet::new();

    let total_pos_chosen = chosen_pos.len();
    if total_pos_chosen > 0 && n_neg_target > 0 {
        for (&lin, &p_cnt) in &pos_by_lin {
            let Some(lin_neg) = neg_by_lin.get(&lin) else {
                continue;
            };
            let quota = ((n_neg_target * p_cnt) / total_pos_chosen)
                .max(1)
                .min(lin_neg.len());
            for s in evenly_spaced_pick(lin_neg, quota) {
                if chosen_neg.len() < n_neg_target && chosen_neg_set.insert(s) {
                    chosen_neg.push(s);
                }
            }
        }
    }

    if chosen_neg.len() < n_neg_target {
        let remaining_slots = n_neg_target - chosen_neg.len();
        let mut leftover: Vec<usize> = neg
            .into_iter()
            .filter(|s| !chosen_neg_set.contains(s))
            .collect();
        leftover.sort_unstable_by_key(|&s| (lineage_ids[s], s));
        chosen_neg.extend(evenly_spaced_pick(&leftover, remaining_slots));
    }

    let mut out = Vec::with_capacity(chosen_pos.len() + chosen_neg.len());
    out.extend(chosen_pos);
    out.extend(chosen_neg);
    out.sort_unstable();
    out
}

/// Staged Residual Learner (`staged_resid::fit`) with real Stage-1 concepts,
/// Stage-2 within-lineage + multi-study residual gating, and Stage-3 bundles.
fn run_staged_resid(
    bundle: &CohortBundle,
    plan: &FoldPlan,
    cfg: &V16RunConfig,
) -> Result<ArmOutputs> {
    let n = bundle.samples.len();
    let mut out = ArmOutputs::default();
    if !cfg.run_binary {
        return Ok(out);
    }
    let (x_concepts, x_residual, concept_names, residual_names) = split_concept_residual(bundle);
    let mut oof_scores = vec![None; n];
    let mut fold_null = vec![false; plan.binary_folds.len()];
    let mut fold_complexity = vec![0.0; plan.binary_folds.len()];
    let mut fold_fit_ms = vec![0.0; plan.binary_folds.len()];
    let mut fold_meta = Vec::with_capacity(plan.binary_folds.len());
    let mut failed_folds = 0usize;
    let mut fold_errors: Vec<String> = Vec::new();

    for fold in &plan.binary_folds {
        let t0 = Instant::now();
        let sr_cfg = StagedResidConfig {
            seed: fold.fold_seed,
            ..StagedResidConfig::default()
        };
        let fitted = staged_resid::fit(
            &x_concepts,
            &x_residual,
            &plan.y_binary,
            &fold.train,
            &bundle.lineage_ids,
            &bundle.study_ids,
            Some(&concept_names),
            Some(&residual_names),
            &sr_cfg,
        );
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        fold_fit_ms[fold.fold_idx] = elapsed_ms;

        match fitted {
            Ok(model) => {
                let probs = model.predict_proba(&x_concepts, &x_residual);
                let complexity = (model.stage1.complexity() + model.stage2.trees.len()) as f64;
                fold_complexity[fold.fold_idx] = complexity;
                let is_null = model.stage1.complexity() == 0 && model.stage2.trees.is_empty();
                fold_null[fold.fold_idx] = is_null;
                let prev = train_prevalence(&plan.y_binary, &fold.train);
                for i in fold.test.iter_ones() {
                    oof_scores[i] = Some(if is_null { prev } else { probs[i] });
                }
                fold_meta.push(staged_resid_fold_meta(
                    fold.fold_id,
                    &model,
                    x_residual.rows,
                    &residual_names,
                ));
            }
            Err(e) => {
                failed_folds += 1;
                let err_str = format!("{e:#}");
                fold_errors.push(format!("fold {}: {err_str}", fold.fold_id));
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "error",
                    "error": err_str,
                }));
            }
        }
    }

    let unavailable_reason = (!fold_errors.is_empty()).then(|| fold_errors.join("; "));
    out.binary.push(BinaryArmOutput {
        arm_name: "v16_staged_resid".to_string(),
        family: "v16".to_string(),
        feature_block: if x_concepts.rows > 0 {
            "concept+residual".to_string()
        } else {
            "full".to_string()
        },
        supervision: "binary_only".to_string(),
        ranked: true,
        eval_at_shift_breakpoints: true,
        oof_scores,
        fold_null,
        fold_complexity,
        fold_fit_ms,
        failed_folds,
        fallback_folds: 0,
        fold_meta,
        unavailable_reason,
    });
    Ok(out)
}

/// Burden + Familiar Neighborhood + HierarchicalR Silencing (`BurdenNeighborhoodModel`).
fn run_burden(bundle: &CohortBundle, plan: &FoldPlan, cfg: &V16RunConfig) -> Result<ArmOutputs> {
    let n = bundle.samples.len();
    let mut out = ArmOutputs::default();
    if !cfg.run_binary {
        return Ok(out);
    }

    // Group LoF features by `unit_name` and missense/promoter/rna features by `(unit_name, aa_state)`.
    let mut unit_name_to_id: BTreeMap<String, u32> = BTreeMap::new();
    let mut unit_names: Vec<String> = Vec::new();
    let mut get_unit = |name: &str| -> u32 {
        if let Some(&id) = unit_name_to_id.get(name) {
            return id;
        }
        let id = unit_names.len() as u32;
        unit_name_to_id.insert(name.to_string(), id);
        unit_names.push(name.to_string());
        id
    };

    let mut lof_rows: Vec<usize> = Vec::new();
    let mut lof_unit_of_site: Vec<u32> = Vec::new();
    let mut aa_groups: BTreeMap<(u32, String), Vec<usize>> = BTreeMap::new();
    let mut concept_indices: Vec<usize> = Vec::new();
    let mut residual_indices: Vec<usize> = Vec::new();

    for f in &bundle.features {
        if f.block == FeatureBlock::Concept {
            concept_indices.push(f.feature_idx);
        } else {
            residual_indices.push(f.feature_idx);
        }
        if !f.unit_name.is_empty() && f.unit_name != "NA" && f.unit_name != "-" {
            let vc = f.variant_class.to_ascii_lowercase();
            if vc == "lof" {
                let u = get_unit(&f.unit_name);
                lof_rows.push(f.feature_idx);
                lof_unit_of_site.push(u);
            } else if matches!(vc.as_str(), "missense" | "promoter" | "rna")
                && !f.aa_state.is_empty()
                && f.aa_state != "NA"
            {
                let u = get_unit(&f.unit_name);
                aa_groups
                    .entry((u, f.aa_state.clone()))
                    .or_default()
                    .push(f.feature_idx);
            }
        }
    }

    // Build AaStates matrix once (purely unsupervised OR of synonymous DNA rows per AA state).
    let aa_states: Option<AaStates> = if !aa_groups.is_empty() && !unit_names.is_empty() {
        let mut dna_rows = BitMatrix::with_cols(n);
        let mut state_of_dna = Vec::new();
        let mut unit_of_state = Vec::new();
        for ((u, _state_label), idxs) in &aa_groups {
            let sid = unit_of_state.len() as u32;
            unit_of_state.push(*u);
            for &r in idxs {
                dna_rows.push_row(bundle.x.row(r));
                state_of_dna.push(sid);
            }
        }
        Some(collapse_aa_states(&dna_rows, &state_of_dna, &unit_of_state))
    } else {
        None
    };

    // When AA states exist without LoF rows, supply an empty 0-row LoF site matrix
    // so `BurdenUnitInputs` still carries `aa_states` into `scan_units` and never
    // silently drops AA-state scanning.
    let lof_matrix = if !lof_rows.is_empty() {
        Some(slice_rows(&bundle.x, &lof_rows))
    } else if aa_states.is_some() {
        Some(BitMatrix::with_cols(n))
    } else {
        None
    };

    let mut oof_scores = vec![None; n];
    let mut fold_null = vec![false; plan.binary_folds.len()];
    let mut fold_complexity = vec![0.0; plan.binary_folds.len()];
    let mut fold_fit_ms = vec![0.0; plan.binary_folds.len()];
    let mut fold_meta = Vec::with_capacity(plan.binary_folds.len());
    let mut failed_folds = 0usize;
    let mut fold_errors: Vec<String> = Vec::new();

    for fold in &plan.binary_folds {
        let t0 = Instant::now();
        // Compact cluster IDs strictly on fold.train so NullModel Cholesky stays well-conditioned
        // even on cohorts with hundreds of small GPSCs.
        let compact_clusters: Vec<u32> =
            compact_ids_on_train(&bundle.lineage_ids, &fold.train, 12, 32)
                .into_iter()
                .map(|c| c as u32)
                .collect();
        let cohort = Cohort {
            resistant: &plan.y_binary,
            clusters: &compact_clusters,
            mask: &fold.train,
        };

        // Collapse LoF units strictly on fold.train (zero test-fold frequency leakage).
        let collapsed = lof_matrix
            .as_ref()
            .map(|m| collapse_lof_units(m, &lof_unit_of_site, unit_names.len(), &fold.train, 0.5));
        let burden_inputs = match (&lof_matrix, &collapsed) {
            (Some(sites), Some(units)) => Some(BurdenUnitInputs {
                sites,
                units,
                aa: aa_states.as_ref(),
                unit_names: Some(&unit_names),
                unit_families: None,
            }),
            _ => None,
        };

        // Select up to 36 familiar features (concepts prioritized by train support, else top screened).
        let fam_rows: Vec<usize> = if !concept_indices.is_empty() {
            let mut scored: Vec<(u32, usize)> = concept_indices
                .iter()
                .map(|&r| (bits::and_count(bundle.x.row(r), fold.train.words()), r))
                .filter(|&(c, _)| c >= 3)
                .collect();
            scored.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
            scored.truncate(36);
            scored.into_iter().map(|(_, r)| r).collect()
        } else {
            screen(&bundle.x, &plan.y_binary, &fold.train, 24)
                .into_iter()
                .map(|f| f as usize)
                .collect()
        };
        let familiar: Vec<FamiliarFeature> = fam_rows
            .iter()
            .map(|&r| FamiliarFeature {
                name: bundle.features[r].name.clone(),
                values: (0..n)
                    .map(|i| f64::from(u8::from(bits::get(bundle.x.row(r), i))))
                    .collect(),
            })
            .collect();

        // Screen up to 200 residual columns strictly on fold.train for Block K anonymous sweep.
        let resid_mat = slice_rows(&bundle.x, &residual_indices);
        let (screened_resid, screened_resid_global_ids) = if resid_mat.rows > 200 {
            let top = screen(&resid_mat, &plan.y_binary, &fold.train, 200);
            let local_idxs: Vec<usize> = top.into_iter().map(|r| r as usize).collect();
            let global_idxs: Vec<usize> =
                local_idxs.iter().map(|&li| residual_indices[li]).collect();
            (slice_rows(&resid_mat, &local_idxs), global_idxs)
        } else {
            (resid_mat, residual_indices.clone())
        };

        let bn_cfg = BurdenNeighborhoodConfig::default();
        let fitted = BurdenNeighborhoodModel::fit(
            &cohort,
            burden_inputs.as_ref(),
            &familiar,
            None,
            &screened_resid,
            &bn_cfg,
        );
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        fold_fit_ms[fold.fold_idx] = elapsed_ms;

        match fitted {
            Ok(model) => {
                fold_complexity[fold.fold_idx] = model.features.len() as f64;
                fold_null[fold.fold_idx] = model.features.is_empty();
                for i in fold.test.iter_ones() {
                    let (p, _call) = model.predict_sample(
                        i,
                        collapsed.as_ref(),
                        aa_states.as_ref(),
                        &familiar,
                        &screened_resid,
                    );
                    oof_scores[i] = Some(p);
                }
                let declared_burden_units: Vec<String> = model
                    .burden_scan
                    .as_ref()
                    .map(|scan| {
                        scan.declared_units
                            .iter()
                            .map(|&u| {
                                unit_names
                                    .get(u as usize)
                                    .cloned()
                                    .unwrap_or_else(|| format!("unit_{u}"))
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                let interaction_pairs: Vec<serde_json::Value> = model
                    .neighborhood
                    .pairs
                    .iter()
                    .map(|p| json!({ "a": p.a, "b": p.b, "z": p.z, "p": p.p }))
                    .collect();
                let block_k_hits: Vec<String> = model
                    .neighborhood
                    .block_k_hits
                    .iter()
                    .map(|h| {
                        screened_resid_global_ids
                            .get(h.column as usize)
                            .map_or_else(
                                || format!("block_k[{}]", h.column),
                                |&gi| bundle.features[gi].name.clone(),
                            )
                    })
                    .collect();
                let selected_features: Vec<String> = model
                    .features
                    .iter()
                    .map(|f| f.name().to_string())
                    .collect();
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "ok",
                    "declared_burden_units": declared_burden_units,
                    "selected_features": selected_features,
                    "interaction_pairs": interaction_pairs,
                    "block_k_hits": block_k_hits,
                    "silencing_r_global": model.silencing.r_global,
                    "silencing_converged": model.silencing.converged,
                }));
            }
            Err(e) => {
                failed_folds += 1;
                let err_str = format!("{e:#}");
                fold_errors.push(format!("fold {}: {err_str}", fold.fold_id));
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "error",
                    "error": err_str,
                }));
            }
        }
    }

    let unavailable_reason = (!fold_errors.is_empty()).then(|| fold_errors.join("; "));
    out.binary.push(BinaryArmOutput {
        arm_name: "v16_burden_neighborhood".to_string(),
        family: "v16".to_string(),
        feature_block: "burden+familiar+k".to_string(),
        supervision: "binary_only".to_string(),
        ranked: true,
        eval_at_shift_breakpoints: true,
        oof_scores,
        fold_null,
        fold_complexity,
        fold_fit_ms,
        failed_folds,
        fallback_folds: 0,
        fold_meta,
        unavailable_reason,
    });
    Ok(out)
}

/// Picks the candidate `(lambda, val_nll)` with the smallest finite `val_nll`,
/// returning `None` when no candidate produces a finite validation NLL.
pub(crate) fn pick_finite_lambda(candidates: &[(f64, f64)]) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    for &(lam, val_nll) in candidates {
        if val_nll.is_finite() && best.is_none_or(|(_, b)| val_nll < b) {
            best = Some((lam, val_nll));
        }
    }
    best
}

/// Tunes L2 penalty over `TOBIT_LAMBDAS` on `(fit_m, val_m)` and returns
/// `Some((best_lambda, best_val_nll))` strictly when `val_m` is non-empty and
/// at least one lambda yields a finite validation NLL (returning `None` instead
/// of silently falling back to `TOBIT_LAMBDAS[0]`).
pub(crate) fn select_tobit_lambda(
    x: &BitMatrix,
    lo: &[f64],
    hi: &[f64],
    fit_m: &Bits,
    val_m: &Bits,
    feats: &[u32],
) -> Option<(f64, f64)> {
    if val_m.count() == 0 {
        return None;
    }
    let mut scored: Vec<(f64, f64)> = Vec::with_capacity(TOBIT_LAMBDAS.len());
    for &lam in &TOBIT_LAMBDAS {
        let m = tobit_mic::fit_tobit_l2(x, lo, hi, fit_m, feats, lam);
        if !m.sigma.is_finite() || m.sigma <= 0.0 || !m.intercept.is_finite() {
            continue;
        }
        let val_mu = m.predict_mu(x);
        let val_nll = tobit_mic::mean_censored_nll(lo, hi, &val_mu, m.sigma.max(0.5), val_m);
        scored.push((lam, val_nll));
    }
    pick_finite_lambda(&scored)
}

/// Interval-Censored Tobit MLE (`v16_tobit_concept`, `v16_tobit_full`) +
/// Laplace-EM Crossed Site/Plate + Lineage Random-Effects Tobit (`v16_tobit_re`).
fn run_tobit(bundle: &CohortBundle, plan: &FoldPlan, cfg: &V16RunConfig) -> Result<ArmOutputs> {
    let n = bundle.samples.len();
    let mut out = ArmOutputs::default();
    if !cfg.run_mic || plan.mic_folds.is_empty() {
        return Ok(out);
    }

    let (lo, hi, cutoff_offset) = extract_intervals(bundle);
    let concept_rows = bundle.manifest.concept_rows.min(bundle.x.rows);
    let concept_feats: Vec<u32> = (0..concept_rows as u32).collect();
    let mic_values: Vec<f64> = bundle
        .samples
        .iter()
        .map(|s| {
            s.mic_log2_cont
                .or_else(|| s.mic.map(|m| m.log2 as f64))
                .unwrap_or(0.0)
        })
        .collect();
    let mic_censors: Vec<Censor> = bundle
        .samples
        .iter()
        .map(|s| s.mic.map_or(Censor::Exact, |m| m.censor))
        .collect();

    // 1. v16_tobit_concept (interval-censored L2 Tobit on concept block, or top screened if no concepts).
    {
        let mut oof_pred = vec![None; n];
        let mut oof_sig = vec![None; n];
        let mut fold_complexity = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_fit_ms = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_meta = Vec::with_capacity(plan.mic_folds.len());
        let mut failed_folds = 0usize;
        let mut fold_errors: Vec<String> = Vec::new();

        for fold in &plan.mic_folds {
            let t0 = Instant::now();
            let (fit_m, val_m) = resolve_inner_holdout(
                &fold.train,
                &plan.y_for_mic,
                bundle,
                cfg.tuning_groups,
                0.15,
                fold.fold_seed,
            );
            let feats: Vec<u32> = if !concept_feats.is_empty() {
                concept_feats.clone()
            } else {
                screen_mic_censored(&bundle.x, &mic_values, &mic_censors, &fit_m, 128, 20).0
            };

            let Some((best_lambda, best_val_nll)) =
                select_tobit_lambda(&bundle.x, &lo, &hi, &fit_m, &val_m, &feats)
            else {
                failed_folds += 1;
                let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
                fold_fit_ms.push(elapsed_ms);
                let err_msg = format!(
                    "fold {}: no lambda produced a finite validation NLL",
                    fold.fold_id
                );
                fold_errors.push(err_msg.clone());
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "unavailable",
                    "reason": err_msg,
                    "n_features": feats.len(),
                    "cutoff_offset": cutoff_offset,
                }));
                continue;
            };

            let model =
                tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fold.train, &feats, best_lambda);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            fold_fit_ms.push(elapsed_ms);
            if !model.sigma.is_finite() || model.sigma <= 0.0 || !model.intercept.is_finite() {
                failed_folds += 1;
                let err_msg = format!(
                    "fold {}: refit produced non-finite Tobit parameters (sigma={})",
                    fold.fold_id, model.sigma
                );
                fold_errors.push(err_msg.clone());
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "unavailable",
                    "reason": err_msg,
                    "lambda": best_lambda,
                    "n_features": feats.len(),
                    "cutoff_offset": cutoff_offset,
                }));
                continue;
            }
            let preds = model.predict_mu(&bundle.x);
            fold_complexity.push(model.features.len() as f64);
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
                "status": "ok",
                "lambda": best_lambda,
                "sigma": model.sigma,
                "val_nll": best_val_nll,
                "n_features": model.features.len(),
                "cutoff_offset": cutoff_offset,
            }));
            for i in fold.test.iter_ones() {
                oof_pred[i] = Some(preds[i]);
                oof_sig[i] = Some(model.sigma);
            }
        }
        let unavailable_reason = (!fold_errors.is_empty()).then(|| fold_errors.join("; "));
        out.mic.push(MicArmOutput {
            arm_name: "v16_tobit_concept".to_string(),
            family: "v16".to_string(),
            feature_block: if !concept_feats.is_empty() {
                "concept".to_string()
            } else {
                "screened".to_string()
            },
            oof_pred_log2: oof_pred,
            oof_sigma: oof_sig,
            cutoff_offset,
            use_normal_cdf: true,
            fold_complexity,
            fold_fit_ms,
            failed_folds,
            fallback_folds: 0,
            fold_meta,
            unavailable_reason,
        });
    }

    // 2. v16_tobit_full (concepts + top screened residual features via censored Gehan-Wilcoxon).
    if bundle.x.rows > concept_rows {
        let mut oof_pred = vec![None; n];
        let mut oof_sig = vec![None; n];
        let mut fold_complexity = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_fit_ms = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_meta = Vec::with_capacity(plan.mic_folds.len());
        let mut failed_folds = 0usize;
        let mut fold_errors: Vec<String> = Vec::new();

        for fold in &plan.mic_folds {
            let t0 = Instant::now();
            let (fit_m, val_m) = resolve_inner_holdout(
                &fold.train,
                &plan.y_for_mic,
                bundle,
                cfg.tuning_groups,
                0.15,
                fold.fold_seed,
            );
            let (top_all, _) =
                screen_mic_censored(&bundle.x, &mic_values, &mic_censors, &fit_m, 200, 20);
            let mut feats: Vec<u32> = concept_feats.clone();
            for f in top_all {
                if !feats.contains(&f) {
                    feats.push(f);
                }
                if feats.len() >= 240 {
                    break;
                }
            }

            let Some((best_lambda, best_val_nll)) =
                select_tobit_lambda(&bundle.x, &lo, &hi, &fit_m, &val_m, &feats)
            else {
                failed_folds += 1;
                let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
                fold_fit_ms.push(elapsed_ms);
                let err_msg = format!(
                    "fold {}: no lambda produced a finite validation NLL",
                    fold.fold_id
                );
                fold_errors.push(err_msg.clone());
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "unavailable",
                    "reason": err_msg,
                    "n_features": feats.len(),
                }));
                continue;
            };

            let model =
                tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fold.train, &feats, best_lambda);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            fold_fit_ms.push(elapsed_ms);
            if !model.sigma.is_finite() || model.sigma <= 0.0 || !model.intercept.is_finite() {
                failed_folds += 1;
                let err_msg = format!(
                    "fold {}: refit produced non-finite Tobit parameters (sigma={})",
                    fold.fold_id, model.sigma
                );
                fold_errors.push(err_msg.clone());
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "unavailable",
                    "reason": err_msg,
                    "lambda": best_lambda,
                    "n_features": feats.len(),
                }));
                continue;
            }
            let preds = model.predict_mu(&bundle.x);
            fold_complexity.push(model.features.len() as f64);
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
                "status": "ok",
                "lambda": best_lambda,
                "sigma": model.sigma,
                "val_nll": best_val_nll,
                "n_features": model.features.len(),
            }));
            for i in fold.test.iter_ones() {
                oof_pred[i] = Some(preds[i]);
                oof_sig[i] = Some(model.sigma);
            }
        }
        let unavailable_reason = (!fold_errors.is_empty()).then(|| fold_errors.join("; "));
        out.mic.push(MicArmOutput {
            arm_name: "v16_tobit_full".to_string(),
            family: "v16".to_string(),
            feature_block: "concept+screened".to_string(),
            oof_pred_log2: oof_pred,
            oof_sigma: oof_sig,
            cutoff_offset,
            use_normal_cdf: true,
            fold_complexity,
            fold_fit_ms,
            failed_folds,
            fallback_folds: 0,
            fold_meta,
            unavailable_reason,
        });
    }

    // 3. v16_tobit_re (Laplace-EM Crossed Site/Plate + Lineage Random-Effects Tobit).
    {
        let mut oof_pred = vec![None; n];
        let mut oof_sig = vec![None; n];
        let mut fold_complexity = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_fit_ms = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_meta = Vec::with_capacity(plan.mic_folds.len());

        for fold in &plan.mic_folds {
            let t0 = Instant::now();
            let feats: Vec<u32> = if !concept_feats.is_empty() {
                concept_feats.iter().copied().take(256).collect()
            } else {
                screen_mic_censored(&bundle.x, &mic_values, &mic_censors, &fold.train, 48, 20).0
            };
            // Keep only non-constant features on fold.train.
            let active_feats: Vec<u32> = feats
                .into_iter()
                .filter(|&f| {
                    let c = bits::and_count(bundle.x.row(f as usize), fold.train.words());
                    c >= 3 && c + 3 <= fold.train.count()
                })
                .collect();
            let x_fixed: Vec<Vec<f64>> = (0..n)
                .map(|i| {
                    let mut row = Vec::with_capacity(1 + active_feats.len());
                    row.push(1.0);
                    for &f in &active_feats {
                        row.push(f64::from(u8::from(bits::get(bundle.x.row(f as usize), i))));
                    }
                    row
                })
                .collect();
            let sites = compact_ids_on_train(&bundle.site_ids, &fold.train, 5, 48);
            let lins = compact_ids_on_train(&bundle.lineage_ids, &fold.train, 5, 48);
            let (quals, qual_raw_ids) =
                compact_ids_on_train_with_map(&bundle.quality_ids, &fold.train, 5, 8);
            let re_cfg = CrossedReConfig {
                fixed_ridge: 1.0,
                max_iters: 120,
                tol: 1e-4,
                ..CrossedReConfig::default()
            };
            let re_model = tobit_mic::fit_tobit_re_crossed_with_config(
                &x_fixed,
                &lo,
                &hi,
                &sites,
                &lins,
                &quals,
                &fold.train,
                &re_cfg,
            );
            let pop_mu = re_model.predict_population_mu(&x_fixed);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            fold_fit_ms.push(elapsed_ms);
            fold_complexity.push(active_feats.len() as f64);
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
                "sigma_site": re_model.sigma_site,
                "sigma_lineage": re_model.sigma_lineage,
                "sigma_resid": re_model.sigma_resid,
                "quality_raw_ids": qual_raw_ids,
                "sigma_resid_pooled": re_model.sigma_resid_pooled,
                "site_icc": re_model.site_icc,
                "lineage_icc": re_model.lineage_icc,
                "n_sites": re_model.u_site.len(),
                "n_lineages": re_model.v_lin.len(),
                "site_at_boundary": re_model.site_at_boundary,
                "lineage_at_boundary": re_model.lineage_at_boundary,
                "collinear_fixed_warning": re_model.collinear_fixed_warning.is_some(),
                "aliasing_warning": re_model.aliasing_warning.is_some(),
                "iters": re_model.iters,
                "converged": re_model.converged,
            }));
            for i in fold.test.iter_ones() {
                let marginal_sig = re_model.marginal_sigma_for_quality(quals[i]);
                oof_pred[i] = Some(pop_mu[i]);
                oof_sig[i] = Some(marginal_sig);
            }
        }
        out.mic.push(MicArmOutput {
            arm_name: "v16_tobit_re".to_string(),
            family: "v16".to_string(),
            feature_block: "concept+site_lin_re".to_string(),
            oof_pred_log2: oof_pred,
            oof_sigma: oof_sig,
            cutoff_offset,
            use_normal_cdf: true,
            fold_complexity,
            fold_fit_ms,
            failed_folds: 0,
            fallback_folds: 0,
            fold_meta,
            unavailable_reason: None,
        });
    }

    Ok(out)
}

/// Sister-Clade Interval-Censored ΔMIC Test (`delta_mic_sister::analyze`)
/// using Newick phylogeny or UPGMA genotype tree, plus Tobit scoring of confirmed features.
fn run_delta_mic(bundle: &CohortBundle, plan: &FoldPlan, cfg: &V16RunConfig) -> Result<ArmOutputs> {
    let n = bundle.samples.len();
    let mut out = ArmOutputs::default();
    if !cfg.run_mic || plan.mic_folds.is_empty() {
        return Ok(out);
    }

    let parsed_newick = bundle
        .tree_newick
        .as_deref()
        .and_then(|nwk| phylogeny::parse_newick(nwk).ok());
    let residual_feature_indices: Vec<usize> = bundle
        .features
        .iter()
        .filter(|f| f.block == FeatureBlock::Residual)
        .map(|f| f.feature_idx)
        .collect();

    if parsed_newick.is_none() && residual_feature_indices.len() < MIN_NEUTRAL_BG_FEATURES {
        out.mic.push(MicArmOutput::unavailable(
            "v16_delta_mic_tobit",
            "v16",
            "delta_mic_selected",
            n,
            "no neutral phylogeny or background markers available",
        ));
        return Ok(out);
    }

    let (lo, hi, cutoff_offset) = extract_intervals(bundle);
    let mut oof_pred = vec![None; n];
    let mut oof_sig = vec![None; n];
    let mut fold_complexity = Vec::with_capacity(plan.mic_folds.len());
    let mut fold_fit_ms = Vec::with_capacity(plan.mic_folds.len());
    let mut fold_meta = Vec::with_capacity(plan.mic_folds.len());
    let mut abstained_folds = 0usize;
    let mut fallback_folds = 0usize;

    let mic_values: Vec<f64> = bundle
        .samples
        .iter()
        .map(|s| {
            s.mic_log2_cont
                .or_else(|| s.mic.map(|m| m.log2 as f64))
                .unwrap_or(0.0)
        })
        .collect();
    let mic_censors: Vec<Censor> = bundle
        .samples
        .iter()
        .map(|s| s.mic.map_or(Censor::Exact, |m| m.censor))
        .collect();

    let project_submatrix = |feat_idxs: &[usize], sub_idx: &[usize]| -> BitMatrix {
        let m_sub = sub_idx.len();
        let mut mat = BitMatrix::with_cols(m_sub);
        for &fi in feat_idxs {
            let mut row = Bits::zeros(m_sub);
            let src = bundle.x.row(fi);
            for (col, &orig_s) in sub_idx.iter().enumerate() {
                if bits::get(src, orig_s) {
                    row.insert(col);
                }
            }
            mat.push_row(row.words());
        }
        mat
    };

    for fold in &plan.mic_folds {
        let t0 = Instant::now();
        let n_train = fold.train.count() as usize;
        let min_poly_train = if n_train >= 10 { 2 } else { 1 };
        let poly_residual_train: Vec<(usize, usize)> = residual_feature_indices
            .iter()
            .copied()
            .filter_map(|fi| {
                let cnt = bits::and_count(bundle.x.row(fi), fold.train.words()) as usize;
                (cnt >= min_poly_train && cnt + min_poly_train <= n_train).then_some((fi, cnt))
            })
            .collect();

        let train_has_newick = parsed_newick.as_ref().is_some_and(|p| {
            let ids: Vec<String> = fold
                .train
                .iter_ones()
                .map(|s| bundle.samples[s].sample_id.clone())
                .collect();
            p.align_samples(&ids).is_ok()
        });
        let bg_reserve = if train_has_newick {
            0
        } else {
            MIN_NEUTRAL_BG_FEATURES
        };

        // Zero outcome peeking on the inference sample:
        // - Low-dimensional (`poly_residual <= max_resid_scan + bg_reserve`): rank
        //   residual candidates strictly unsupervised by minor-allele variance `p*(1-p)`
        //   on `fold.train` only (`screen_mode = "unsupervised"`).
        // - High-dimensional (`poly_residual > max_resid_scan + bg_reserve`): split
        //   `fold.train` deterministically by lineage (~35% screen / ~65% infer), run
        //   `screen_mic_censored` strictly on `screen_mask`, and run
        //   `delta_mic_sister::analyze` strictly on the disjoint `infer_mask`
        //   (`screen_mode = "lineage_split_screen"`).
        let (screen_mode, infer_mask, screen_mask) =
            if poly_residual_train.len() > DELTA_MIC_MAX_RESID_SCAN + bg_reserve {
                let (cand_infer, cand_screen) = resolve_inner_holdout(
                    &fold.train,
                    &plan.y_for_mic,
                    bundle,
                    cfg.tuning_groups,
                    0.35,
                    fold.fold_seed.wrapping_add(0xD317_A001),
                );
                if cand_screen.count() >= 4
                    && cand_infer.count() >= 4
                    && cand_screen.and(&cand_infer).count() == 0
                {
                    ("lineage_split_screen", cand_infer, Some(cand_screen))
                } else {
                    ("unsupervised", fold.train.clone(), None)
                }
            } else {
                ("unsupervised", fold.train.clone(), None)
            };
        let n_screen_samples = screen_mask.as_ref().map_or(0, |m| m.count() as usize);
        let n_infer_samples = infer_mask.count() as usize;

        // Resistance-stratified sampling up to 1,024 isolates strictly inside `infer_mask`
        // (retaining ALL resistant isolates up to 512 + lineage-matched susceptible controls,
        // or full `infer_mask` when <= 1,024).
        let sub_idx = stratified_delta_mic_subset(
            &infer_mask,
            &plan.y_for_mic,
            &bundle.lineage_ids,
            DELTA_MIC_MAX_SUB,
            DELTA_MIC_MAX_POS,
        );
        let m_sub = sub_idx.len();
        let n_sub_resistant = sub_idx
            .iter()
            .filter(|&&s| plan.y_for_mic.contains(s))
            .count();

        let sub_sample_ids: Vec<String> = sub_idx
            .iter()
            .map(|&s| bundle.samples[s].sample_id.clone())
            .collect();
        let aligned_newick = parsed_newick
            .as_ref()
            .and_then(|p| p.align_samples(&sub_sample_ids).ok());

        // Without an aligned Newick tree, identify polymorphic neutral/non-concept
        // background features (`FeatureBlock::Residual`) strictly outside target concepts.
        let poly_residual: Vec<usize> = if aligned_newick.is_some() {
            Vec::new()
        } else {
            let min_poly = if m_sub >= 10 { 2 } else { 1 };
            residual_feature_indices
                .iter()
                .copied()
                .filter(|&fi| {
                    let row = bundle.x.row(fi);
                    let cnt = sub_idx.iter().filter(|&&s| bits::get(row, s)).count();
                    cnt >= min_poly && cnt + min_poly <= m_sub
                })
                .collect()
        };

        if aligned_newick.is_none() && poly_residual.len() < MIN_NEUTRAL_BG_FEATURES {
            abstained_folds += 1;
            fold_fit_ms.push(t0.elapsed().as_secs_f64() * 1000.0);
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
                "status": "unavailable",
                "reason": "no neutral phylogeny or background markers available",
                "screen_mode": screen_mode,
                "n_screen_samples": n_screen_samples,
                "n_infer_samples": n_infer_samples,
                "n_sub_tree": m_sub,
                "n_poly_residual": poly_residual.len(),
            }));
            continue;
        }

        // Candidate features to scan: concepts + residual candidates selected either
        // strictly unsupervised (ranked by `p * (1 - p)` on `fold.train`) or via
        // `screen_mic_censored` strictly on the disjoint `screen_mask`, reserving at
        // least `MIN_NEUTRAL_BG_FEATURES` disjoint residual markers for UPGMA when
        // no Newick tree is supplied.
        let max_resid_scan = if aligned_newick.is_some() {
            DELTA_MIC_MAX_RESID_SCAN
        } else {
            poly_residual
                .len()
                .saturating_sub(MIN_NEUTRAL_BG_FEATURES)
                .min(DELTA_MIC_MAX_RESID_SCAN)
        };
        let concept_rows = bundle.manifest.concept_rows.min(bundle.x.rows);
        let mut scan_feats: Vec<usize> = (0..concept_rows).collect();
        let mut resid_added = 0usize;
        if max_resid_scan > 0 {
            if let Some(s_mask) = &screen_mask {
                let (screened, _) = screen_mic_censored(
                    &bundle.x,
                    &mic_values,
                    &mic_censors,
                    s_mask,
                    DELTA_MIC_MAX_RESID_SCAN,
                    20,
                );
                for f in screened {
                    let fi = f as usize;
                    if scan_feats.contains(&fi) {
                        continue;
                    }
                    if bundle.features[fi].block == FeatureBlock::Residual {
                        if resid_added >= max_resid_scan {
                            continue;
                        }
                        resid_added += 1;
                    }
                    scan_feats.push(fi);
                    if scan_feats.len() >= 160 {
                        break;
                    }
                }
            } else {
                let inv_n = 1.0 / n_train.max(1) as f64;
                let mut ranked: Vec<(f64, usize)> = if aligned_newick.is_some() {
                    poly_residual_train
                        .iter()
                        .map(|&(fi, cnt)| {
                            let p = cnt as f64 * inv_n;
                            (p * (1.0 - p), fi)
                        })
                        .collect()
                } else {
                    poly_residual
                        .iter()
                        .map(|&fi| {
                            let cnt = bits::and_count(bundle.x.row(fi), fold.train.words()) as f64;
                            let p = cnt * inv_n;
                            (p * (1.0 - p), fi)
                        })
                        .collect()
                };
                ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
                for (_, fi) in ranked {
                    if scan_feats.contains(&fi) {
                        continue;
                    }
                    if resid_added >= max_resid_scan {
                        break;
                    }
                    resid_added += 1;
                    scan_feats.push(fi);
                    if scan_feats.len() >= 160 {
                        break;
                    }
                }
            }
        }
        let scan_set: BTreeSet<usize> = scan_feats.iter().copied().collect();

        // Build phylogeny from supplied Newick tree OR strictly neutral non-concept
        // background markers disjoint from `scan_feats` (never circularly from tested markers).
        let (tree_source, n_bg_features, tree_and_tips) = if let Some(aligned) = aligned_newick {
            ("newick", 0usize, Ok((aligned.tree, aligned.sample_tips)))
        } else {
            let bg_candidates: Vec<usize> = poly_residual
                .into_iter()
                .filter(|fi| !scan_set.contains(fi))
                .collect();
            if bg_candidates.len() < MIN_NEUTRAL_BG_FEATURES {
                abstained_folds += 1;
                fold_fit_ms.push(t0.elapsed().as_secs_f64() * 1000.0);
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "unavailable",
                    "reason": "no neutral phylogeny or background markers available",
                    "n_sub_tree": m_sub,
                    "n_bg_candidates": bg_candidates.len(),
                }));
                continue;
            }
            let bg_feats = evenly_spaced_pick(&bg_candidates, MAX_NEUTRAL_BG_FEATURES);
            let bg_x = project_submatrix(&bg_feats, &sub_idx);
            let res = phylogeny::upgma_tree_from_bitmatrix(
                &bg_x,
                &Bits::ones(m_sub),
                DistanceMetric::Jaccard,
            )
            .map(|upgma| {
                let tips: Vec<usize> = upgma
                    .sample_to_tip
                    .into_iter()
                    .map(|t| t.expect("all active samples map to a tip"))
                    .collect();
                (upgma.tree, tips)
            });
            ("upgma_neutral_bg", bg_feats.len(), res)
        };

        let (tree, tip_of_sub) = match tree_and_tips {
            Ok(pair) => pair,
            Err(e) => {
                abstained_folds += 1;
                fold_fit_ms.push(t0.elapsed().as_secs_f64() * 1000.0);
                fold_meta.push(json!({
                    "fold_id": fold.fold_id,
                    "status": "unavailable",
                    "tree_source": tree_source,
                    "n_bg_features": n_bg_features,
                    "reason": format!("neutral phylogeny construction failed: {e:#}"),
                }));
                continue;
            }
        };

        // Build projected BitMatrix over `sub_idx` samples and `scan_feats` features.
        let sub_x = project_submatrix(&scan_feats, &sub_idx);
        let dm_cfg = DeltaMicConfig::default();
        let obs: Vec<MicObservation> = sub_idx
            .iter()
            .enumerate()
            .map(|(k, &orig_s)| MicObservation {
                tip: tip_of_sub[k],
                mic: MicInterval {
                    lo: lo[orig_s],
                    hi: hi[orig_s],
                },
                rep2: None,
                lab_id: Some(bundle.site_ids[orig_s]),
            })
            .collect();
        let report = delta_mic_sister::analyze(&tree, &sub_x, &obs, &dm_cfg);

        let mut selected_global: Vec<u32> = Vec::new();
        let (n_findings, n_lab_confounded, sigma_est, top_names, analyze_err) = match &report {
            Ok(rep) => {
                for f in &rep.findings {
                    selected_global.push(scan_feats[f.feature] as u32);
                }
                let names: Vec<String> = rep
                    .findings
                    .iter()
                    .take(8)
                    .map(|f| {
                        format!(
                            "{} (dMIC={:+.2}, origins={}, p={:.2e})",
                            bundle.features[scan_feats[f.feature]].name,
                            f.delta_mic_log2,
                            f.n_origins,
                            f.p_value
                        )
                    })
                    .collect();
                (
                    rep.findings.len(),
                    rep.explanation1_vs_2_summary.lab_confounded_features.len(),
                    Some(rep.sigma_log2),
                    names,
                    None,
                )
            }
            Err(e) => (0, 0, None, Vec::new(), Some(format!("{e:#}"))),
        };

        // Fit interval-censored Tobit on delta-MIC confirmed features (explicitly flagging
        // fallback to concept Tobit when 0 findings pass so fallback wins are never mislabeled).
        let fell_back_to_concept_tobit = selected_global.is_empty();
        if fell_back_to_concept_tobit {
            fallback_folds += 1;
            selected_global = (0..concept_rows as u32).collect();
        }
        let model =
            tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fold.train, &selected_global, 1e-2);
        let preds = model.predict_mu(&bundle.x);
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        fold_fit_ms.push(elapsed_ms);
        fold_complexity.push(selected_global.len() as f64);
        fold_meta.push(json!({
            "fold_id": fold.fold_id,
            "screen_mode": screen_mode,
            "n_screen_samples": n_screen_samples,
            "n_infer_samples": n_infer_samples,
            "tree_source": tree_source,
            "n_bg_features": n_bg_features,
            "n_sub_tree": m_sub,
            "n_sub_resistant": n_sub_resistant,
            "n_findings": n_findings,
            "n_lab_confounded": n_lab_confounded,
            "fell_back_to_concept_tobit": fell_back_to_concept_tobit,
            "assay_sd_log2": sigma_est,
            "top_findings": top_names,
            "analyze_error": analyze_err,
        }));
        for i in fold.test.iter_ones() {
            oof_pred[i] = Some(preds[i]);
            oof_sig[i] = Some(model.sigma);
        }
    }

    if abstained_folds > 0 {
        let mut unavailable = MicArmOutput::unavailable(
            "v16_delta_mic_tobit",
            "v16",
            "delta_mic_selected",
            n,
            "no neutral phylogeny or background markers available",
        );
        unavailable.fold_fit_ms = fold_fit_ms;
        unavailable.fold_meta = fold_meta;
        out.mic.push(unavailable);
        return Ok(out);
    }

    out.mic.push(MicArmOutput {
        arm_name: "v16_delta_mic_tobit".to_string(),
        family: "v16".to_string(),
        feature_block: "delta_mic_selected".to_string(),
        oof_pred_log2: oof_pred,
        oof_sigma: oof_sig,
        cutoff_offset,
        use_normal_cdf: true,
        fold_complexity,
        fold_fit_ms,
        failed_folds: 0,
        fallback_folds,
        fold_meta,
        unavailable_reason: None,
    });
    Ok(out)
}

/// Tie-Bundle Sensitivity / Identifiability Reporter (`BundleDictionary`) +
/// Unified v16 binary blend (Stage-1/2 `staged_resid` + `tobit_concept` survival probability).
fn run_bundle(bundle: &CohortBundle, plan: &FoldPlan, cfg: &V16RunConfig) -> Result<ArmOutputs> {
    let n = bundle.samples.len();
    let mut out = ArmOutputs::default();
    if !cfg.run_binary || plan.binary_folds.is_empty() {
        return Ok(out);
    }

    // Collect per-fold GBT top displays to evaluate label-free BundleDictionary identifiability.
    let mut displays: Vec<Vec<u32>> = Vec::with_capacity(plan.binary_folds.len());
    let mut oof_scores = vec![None; n];
    let mut fold_null = vec![false; plan.binary_folds.len()];
    let mut fold_complexity = vec![0.0; plan.binary_folds.len()];
    let mut fold_fit_ms = vec![0.0; plan.binary_folds.len()];
    let mut fold_meta = Vec::with_capacity(plan.binary_folds.len());
    let mut failed_folds = 0usize;
    let mut fallback_folds = 0usize;
    let mut fold_errors: Vec<String> = Vec::new();

    let (x_concepts, x_residual, concept_names, residual_names) = split_concept_residual(bundle);
    let (lo, hi, cutoff_offset) = extract_intervals(bundle);
    let has_mic_and_bp = !plan.mic_folds.is_empty() && bundle.manifest.breakpoint_log2.is_some();
    let concept_feats: Vec<u32> =
        (0..bundle.manifest.concept_rows.min(bundle.x.rows) as u32).collect();

    for fold in &plan.binary_folds {
        let t0 = Instant::now();
        let (fit_m, val_m) = resolve_inner_holdout(
            &fold.train,
            &plan.y_binary,
            bundle,
            cfg.tuning_groups,
            0.15,
            fold.fold_seed,
        );
        let screened = screen(
            &bundle.x,
            &plan.y_binary,
            &fit_m,
            cfg.eval.screened_features,
        );
        let gbt_model = gbt::fit(
            &bundle.x,
            &Objective::Logistic { y: &plan.y_binary },
            &fit_m,
            &val_m,
            &screened,
            &GbtParams {
                seed: fold.draw_seed,
                ..cfg.eval.gbt
            },
        );
        let mut imp: Vec<(u32, f64)> = gbt_model.importance().into_iter().collect();
        imp.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        displays.push(imp.into_iter().take(25).map(|(f, _)| f).collect());

        // Unified binary prediction: staged_resid probability blended with Tobit P(MIC >= aligned thr).
        let sr_cfg = StagedResidConfig {
            seed: fold.fold_seed,
            ..StagedResidConfig::default()
        };
        let sr_res = staged_resid::fit(
            &x_concepts,
            &x_residual,
            &plan.y_binary,
            &fold.train,
            &bundle.lineage_ids,
            &bundle.study_ids,
            Some(&concept_names),
            Some(&residual_names),
            &sr_cfg,
        );
        let (sr_probs, sr_is_null, sr_err) = match &sr_res {
            Ok(m) => {
                let is_null = m.stage1.complexity() == 0 && m.stage2.trees.is_empty();
                (
                    Some(m.predict_proba(&x_concepts, &x_residual)),
                    is_null,
                    None,
                )
            }
            Err(e) => (None, true, Some(format!("{e:#}"))),
        };

        let (tobit_probs, tobit_thr) = if has_mic_and_bp && !concept_feats.is_empty() {
            let bp = bundle.manifest.breakpoint_log2.unwrap();
            let mic_train = fold.train.and(&plan.has_mic);
            if mic_train.count() >= 20 {
                let tm =
                    tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &mic_train, &concept_feats, 1e-2);
                let mu = tm.predict_mu(&bundle.x);
                let thr = breakpoint_threshold(bp, cutoff_offset, bundle.breakpoint_inclusive);
                (
                    Some(
                        mu.into_iter()
                            .map(|m| tobit_mic::prob_ge(m, tm.sigma, thr))
                            .collect::<Vec<f64>>(),
                    ),
                    Some(thr),
                )
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };

        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        fold_fit_ms[fold.fold_idx] = elapsed_ms;
        if sr_probs.is_none() && tobit_probs.is_none() {
            failed_folds += 1;
            let err_msg = sr_err.clone().unwrap_or_else(|| {
                "both staged_resid and tobit components unavailable".to_string()
            });
            fold_errors.push(format!("fold {}: {err_msg}", fold.fold_id));
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
                "status": "error",
                "error": err_msg,
                "breakpoint_inclusive": bundle.breakpoint_inclusive,
            }));
            continue;
        }
        let fell_back_to_tobit_only = sr_probs.is_none() || sr_is_null;
        if fell_back_to_tobit_only {
            fallback_folds += 1;
        }
        let mut lo_p = f64::INFINITY;
        let mut hi_p = f64::NEG_INFINITY;
        for i in fold.test.iter_ones() {
            let p = match (&sr_probs, &tobit_probs) {
                (Some(a), Some(b)) => 0.5 * (a[i] + b[i]),
                (Some(a), None) => a[i],
                (None, Some(b)) => b[i],
                (None, None) => unreachable!("checked above"),
            };
            if p.is_finite() {
                lo_p = lo_p.min(p);
                hi_p = hi_p.max(p);
            }
            oof_scores[i] = Some(p);
        }
        let fold_is_constant = !lo_p.is_finite() || !hi_p.is_finite() || (hi_p - lo_p) <= 1e-12;
        fold_null[fold.fold_idx] = fold_is_constant || (sr_is_null && tobit_probs.is_none());
        fold_complexity[fold.fold_idx] = displays.last().map_or(0.0, |d| d.len() as f64);
        fold_meta.push(json!({
            "fold_id": fold.fold_id,
            "status": if fell_back_to_tobit_only { "fallback" } else { "ok" },
            "breakpoint_inclusive": bundle.breakpoint_inclusive,
            "tobit_threshold_log2": tobit_thr,
            "used_staged_resid": sr_probs.is_some() && !sr_is_null,
            "sr_half_null": sr_is_null,
            "used_tobit": tobit_probs.is_some(),
            "fell_back_to_tobit_only": fell_back_to_tobit_only,
            "staged_resid_error": sr_err,
        }));
    }

    // Build label-free BundleDictionary across the selected features (plus up to 500 matrix rows)
    // and emit diagnostics to stderr for audit visibility.
    let all_names: Vec<String> = bundle.features.iter().map(|f| f.name.clone()).collect();
    let tied: Vec<u32> = displays
        .iter()
        .flatten()
        .copied()
        .collect::<BTreeSet<u32>>()
        .into_iter()
        .collect();
    if bundle.x.rows <= 8000
        && !tied.is_empty()
        && n > 0
        && let Ok(dict) = BundleDictionary::new(
            &bundle.x,
            &Bits::ones(n),
            &all_names,
            0,
            &tied,
            DEFAULT_BAND,
        )
        && let Ok(rep) = dict.report(&displays)
    {
        let ident = rep
            .exact_bundles
            .iter()
            .filter(|b| b.identifiable_single_feature)
            .count();
        eprintln!(
            "  [bundle_report] {}: raw_jaccard={:?}, exact_bundle_jaccard={:?}, identifiable_single={}/{}",
            bundle.manifest.cohort_name,
            rep.all_named_raw_jaccard.mean,
            rep.all_named_exact_bundle_jaccard.mean,
            ident,
            rep.exact_bundles.len()
        );
    }

    let unavailable_reason = (!fold_errors.is_empty()).then(|| fold_errors.join("; "));
    out.binary.push(BinaryArmOutput {
        arm_name: "v16_unified_binary".to_string(),
        family: "v16".to_string(),
        feature_block: "staged_resid+tobit".to_string(),
        supervision: "mic_assisted".to_string(),
        ranked: true,
        eval_at_shift_breakpoints: true,
        oof_scores,
        fold_null,
        fold_complexity,
        fold_fit_ms,
        failed_folds,
        fallback_folds,
        fold_meta,
        unavailable_reason,
    });
    Ok(out)
}
