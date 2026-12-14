//! Live dispatch for all five integrated GRM v16 algorithm arms:
//! - `staged_resid`: Stage-1 concept bottleneck + Stage-2 gated residual/XOR + multi-study gate
//! - `burden`: LoF/AA unit collapse + SPA/SKAT-O scan + familiar neighborhood + HierarchicalR silencing
//! - `delta_mic`: Sister-clade interval-censored ΔMIC test across independent origins (Newick or UPGMA)
//! - `tobit`: Interval-censored L2 Tobit MLE (`concept`, `full`) + Laplace-EM Crossed Site/Lineage RE Tobit
//! - `bundle`: Label-free `BundleDictionary` feature-bundle identifiability + unified v16 binary blend

use crate::bundle::{CohortBundle, FeatureBlock, FoldPlan};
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
use grm::learn::staged_resid::{self, StagedResidConfig};
use grm::learn::tobit_mic::{self, CrossedReConfig, TOBIT_LAMBDAS};
use grm::learn::{holdout, screen, screen_mic_censored, train_prevalence, tuning_holdout};
use serde_json::json;
use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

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
fn compact_ids_on_train(
    raw: &[u32],
    train: &Bits,
    min_count: usize,
    max_groups: usize,
) -> Vec<usize> {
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
    for (idx, (_, id)) in ranked.into_iter().enumerate() {
        map.insert(id, idx);
    }
    let overflow = map.len();
    raw.iter()
        .map(|id| map.get(id).copied().unwrap_or(overflow))
        .collect()
}

/// Neon-01: Staged Residual Learner (`staged_resid::fit`) with real Stage-1 concepts,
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
            }
            Err(_) => {
                fold_null[fold.fold_idx] = true;
                let prev = train_prevalence(&plan.y_binary, &fold.train);
                for i in fold.test.iter_ones() {
                    oof_scores[i] = Some(prev);
                }
            }
        }
    }

    out.binary.push(BinaryArmOutput {
        arm_name: "v16_staged_resid".to_string(),
        family: "v16".to_string(),
        feature_block: if x_concepts.rows > 0 {
            "concept+residual".to_string()
        } else {
            "full".to_string()
        },
        ranked: true,
        eval_at_shift_breakpoints: true,
        oof_scores,
        fold_null,
        fold_complexity,
        fold_fit_ms,
        unavailable_reason: None,
    });
    Ok(out)
}

/// Neon-02: Burden + Familiar Neighborhood + HierarchicalR Silencing (`BurdenNeighborhoodModel`).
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

    let lof_matrix = (!lof_rows.is_empty()).then(|| slice_rows(&bundle.x, &lof_rows));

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

    let mut oof_scores = vec![None; n];
    let mut fold_null = vec![false; plan.binary_folds.len()];
    let mut fold_complexity = vec![0.0; plan.binary_folds.len()];
    let mut fold_fit_ms = vec![0.0; plan.binary_folds.len()];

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
        let screened_resid = if resid_mat.rows > 200 {
            let top = screen(&resid_mat, &plan.y_binary, &fold.train, 200);
            let idxs: Vec<usize> = top.into_iter().map(|r| r as usize).collect();
            slice_rows(&resid_mat, &idxs)
        } else {
            resid_mat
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
            }
            Err(_) => {
                fold_null[fold.fold_idx] = true;
                let prev = train_prevalence(&plan.y_binary, &fold.train);
                for i in fold.test.iter_ones() {
                    oof_scores[i] = Some(prev);
                }
            }
        }
    }

    out.binary.push(BinaryArmOutput {
        arm_name: "v16_burden_neighborhood".to_string(),
        family: "v16".to_string(),
        feature_block: "burden+familiar+k".to_string(),
        ranked: true,
        eval_at_shift_breakpoints: true,
        oof_scores,
        fold_null,
        fold_complexity,
        fold_fit_ms,
        unavailable_reason: None,
    });
    Ok(out)
}

/// Neon-05: Interval-Censored Tobit MLE (`v16_tobit_concept`, `v16_tobit_full`) +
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

            let mut best_lambda = TOBIT_LAMBDAS[0];
            let mut best_val_nll = f64::INFINITY;
            for &lam in &TOBIT_LAMBDAS {
                let m = tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fit_m, &feats, lam);
                let val_mu = m.predict_mu(&bundle.x);
                let val_nll = m.mean_censored_nll(&lo, &hi, &val_mu, &val_m);
                if val_nll.is_finite() && val_nll < best_val_nll {
                    best_val_nll = val_nll;
                    best_lambda = lam;
                }
            }
            let model =
                tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fold.train, &feats, best_lambda);
            let preds = model.predict_mu(&bundle.x);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            fold_fit_ms.push(elapsed_ms);
            fold_complexity.push(model.features.len() as f64);
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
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
            fold_meta,
            unavailable_reason: None,
        });
    }

    // 2. v16_tobit_full (concepts + top screened residual features via censored Gehan-Wilcoxon).
    if bundle.x.rows > concept_rows {
        let mut oof_pred = vec![None; n];
        let mut oof_sig = vec![None; n];
        let mut fold_complexity = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_fit_ms = Vec::with_capacity(plan.mic_folds.len());
        let mut fold_meta = Vec::with_capacity(plan.mic_folds.len());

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

            let mut best_lambda = TOBIT_LAMBDAS[0];
            let mut best_val_nll = f64::INFINITY;
            for &lam in &TOBIT_LAMBDAS {
                let m = tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fit_m, &feats, lam);
                let val_mu = m.predict_mu(&bundle.x);
                let val_nll = m.mean_censored_nll(&lo, &hi, &val_mu, &val_m);
                if val_nll.is_finite() && val_nll < best_val_nll {
                    best_val_nll = val_nll;
                    best_lambda = lam;
                }
            }
            let model =
                tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fold.train, &feats, best_lambda);
            let preds = model.predict_mu(&bundle.x);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            fold_fit_ms.push(elapsed_ms);
            fold_complexity.push(model.features.len() as f64);
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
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
            fold_meta,
            unavailable_reason: None,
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
            let quals = compact_ids_on_train(&bundle.quality_ids, &fold.train, 5, 8);
            let re_cfg = CrossedReConfig {
                fixed_ridge: 1.0,
                max_iters: 60,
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
            // Total marginal predictive SD combines residual + site + lineage variance.
            let s2_site = re_model.sigma_site * re_model.sigma_site;
            let s2_lin = re_model.sigma_lineage * re_model.sigma_lineage;
            fold_meta.push(json!({
                "fold_id": fold.fold_id,
                "sigma_site": re_model.sigma_site,
                "sigma_lineage": re_model.sigma_lineage,
                "sigma_resid": re_model.sigma_resid,
                "site_icc": re_model.site_icc,
                "lineage_icc": re_model.lineage_icc,
                "iters": re_model.iters,
                "converged": re_model.converged,
            }));
            for i in fold.test.iter_ones() {
                let q = quals[i].min(re_model.sigma_resid.len().saturating_sub(1));
                let s_res = re_model.sigma_resid.get(q).copied().unwrap_or(1.0);
                let marginal_sig = (s_res * s_res + s2_site + s2_lin).sqrt();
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
            fold_meta,
            unavailable_reason: None,
        });
    }

    Ok(out)
}

/// Neon-03: Sister-Clade Interval-Censored ΔMIC Test (`delta_mic_sister::analyze`)
/// using Newick phylogeny or UPGMA genotype tree, plus Tobit scoring of confirmed features.
fn run_delta_mic(bundle: &CohortBundle, plan: &FoldPlan, cfg: &V16RunConfig) -> Result<ArmOutputs> {
    let n = bundle.samples.len();
    let mut out = ArmOutputs::default();
    if !cfg.run_mic || plan.mic_folds.is_empty() {
        return Ok(out);
    }

    let (lo, hi, cutoff_offset) = extract_intervals(bundle);
    let mut oof_pred = vec![None; n];
    let mut oof_sig = vec![None; n];
    let mut fold_complexity = Vec::with_capacity(plan.mic_folds.len());
    let mut fold_fit_ms = Vec::with_capacity(plan.mic_folds.len());
    let mut fold_meta = Vec::with_capacity(plan.mic_folds.len());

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

    for fold in &plan.mic_folds {
        let t0 = Instant::now();
        // Keep training set for phylogeny <= 320 samples (all samples on spn_234_wgs,
        // deterministic stratified subset on N=12k cohorts so UPGMA stays fast).
        let train_all: Vec<usize> = fold.train.iter_ones().collect();
        let step = (train_all.len() / 320).max(1);
        let sub_idx: Vec<usize> = train_all.iter().copied().step_by(step).take(320).collect();

        // Candidate features to scan: concepts + top 120 censored-screened features.
        let (screened, _) =
            screen_mic_censored(&bundle.x, &mic_values, &mic_censors, &fold.train, 120, 20);
        let mut scan_feats: Vec<usize> =
            (0..bundle.manifest.concept_rows.min(bundle.x.rows)).collect();
        for f in screened {
            let fi = f as usize;
            if !scan_feats.contains(&fi) {
                scan_feats.push(fi);
            }
            if scan_feats.len() >= 160 {
                break;
            }
        }

        // Build projected BitMatrix over `sub_idx` samples and `scan_feats` features.
        let m_sub = sub_idx.len();
        let mut sub_x = BitMatrix::with_cols(m_sub);
        for &fi in &scan_feats {
            let mut row = Bits::zeros(m_sub);
            for (col, &orig_s) in sub_idx.iter().enumerate() {
                if bits::get(bundle.x.row(fi), orig_s) {
                    row.insert(col);
                }
            }
            sub_x.push_row(row.words());
        }

        let tree_and_tips = if let Some(nwk) = bundle.tree_newick.as_deref()
            && let Ok(parsed) = phylogeny::parse_newick(nwk)
            && let Ok(aligned) = parsed.align_samples(
                &sub_idx
                    .iter()
                    .map(|&s| bundle.samples[s].sample_id.clone())
                    .collect::<Vec<_>>(),
            ) {
            Ok((aligned.tree, aligned.sample_tips))
        } else {
            phylogeny::upgma_tree_from_bitmatrix(
                &sub_x,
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
            })
        };

        let dm_cfg = DeltaMicConfig::default();
        let report = tree_and_tips.and_then(|(tree, tip_of_sub)| {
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
            delta_mic_sister::analyze(&tree, &sub_x, &obs, &dm_cfg)
        });

        let mut selected_global: Vec<u32> = Vec::new();
        let (n_findings, sigma_est, top_names) = match &report {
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
                (rep.findings.len(), Some(rep.sigma_log2), names)
            }
            Err(_) => (0, None, Vec::new()),
        };

        // Fit interval-censored Tobit on the delta-MIC confirmed features (fallback to concepts if 0).
        if selected_global.is_empty() {
            selected_global = (0..bundle.manifest.concept_rows.min(bundle.x.rows) as u32).collect();
        }
        let model =
            tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &fold.train, &selected_global, 1e-2);
        let preds = model.predict_mu(&bundle.x);
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        fold_fit_ms.push(elapsed_ms);
        fold_complexity.push(selected_global.len() as f64);
        fold_meta.push(json!({
            "fold_id": fold.fold_id,
            "n_sub_tree": m_sub,
            "n_findings": n_findings,
            "assay_sd_log2": sigma_est,
            "top_findings": top_names,
        }));
        for i in fold.test.iter_ones() {
            oof_pred[i] = Some(preds[i]);
            oof_sig[i] = Some(model.sigma);
        }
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
        fold_meta,
        unavailable_reason: None,
    });
    Ok(out)
}

/// Neon-04: Tie-Bundle Sensitivity / Identifiability Reporter (`BundleDictionary`) +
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
    let fold_null = vec![false; plan.binary_folds.len()];
    let mut fold_complexity = vec![0.0; plan.binary_folds.len()];
    let mut fold_fit_ms = vec![0.0; plan.binary_folds.len()];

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

        // Unified binary prediction: staged_resid probability blended with Tobit P(MIC > bp) when available.
        let sr_cfg = StagedResidConfig {
            seed: fold.fold_seed,
            ..StagedResidConfig::default()
        };
        let sr_probs = staged_resid::fit(
            &x_concepts,
            &x_residual,
            &plan.y_binary,
            &fold.train,
            &bundle.lineage_ids,
            &bundle.study_ids,
            Some(&concept_names),
            Some(&residual_names),
            &sr_cfg,
        )
        .ok()
        .map(|m| m.predict_proba(&x_concepts, &x_residual));

        let tobit_probs = if has_mic_and_bp && !concept_feats.is_empty() {
            let bp = bundle.manifest.breakpoint_log2.unwrap();
            let mic_train = fold.train.and(&plan.has_mic);
            if mic_train.count() >= 20 {
                let tm =
                    tobit_mic::fit_tobit_l2(&bundle.x, &lo, &hi, &mic_train, &concept_feats, 1e-2);
                let mu = tm.predict_mu(&bundle.x);
                Some(
                    mu.into_iter()
                        .map(|m| tobit_mic::prob_ge(m, tm.sigma, bp + cutoff_offset))
                        .collect::<Vec<f64>>(),
                )
            } else {
                None
            }
        } else {
            None
        };

        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        fold_fit_ms[fold.fold_idx] = elapsed_ms;
        let prev = train_prevalence(&plan.y_binary, &fold.train);
        for i in fold.test.iter_ones() {
            let p = match (&sr_probs, &tobit_probs) {
                (Some(a), Some(b)) => 0.5 * (a[i] + b[i]),
                (Some(a), None) => a[i],
                (None, Some(b)) => b[i],
                (None, None) => prev,
            };
            oof_scores[i] = Some(p);
        }
        fold_complexity[fold.fold_idx] = displays.last().map_or(0.0, |d| d.len() as f64);
    }

    // Build label-free BundleDictionary across the selected features (plus up to 500 matrix rows)
    // and emit diagnostics to stderr for audit visibility.
    let all_names: Vec<String> = bundle.features.iter().map(|f| f.name.clone()).collect();
    let tied: Vec<u32> = displays
        .iter()
        .flatten()
        .copied()
        .collect::<std::collections::BTreeSet<u32>>()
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

    out.binary.push(BinaryArmOutput {
        arm_name: "v16_unified_binary".to_string(),
        family: "v16".to_string(),
        feature_block: "staged_resid+tobit".to_string(),
        ranked: true,
        eval_at_shift_breakpoints: true,
        oof_scores,
        fold_null,
        fold_complexity,
        fold_fit_ms,
        unavailable_reason: None,
    });
    Ok(out)
}
