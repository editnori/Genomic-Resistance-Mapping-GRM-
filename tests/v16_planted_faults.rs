//! Adversarial Planted-Fault & Statistical Invariance Integration Test Suite
//! covering the GRM v16 algorithm and forensics modules via public library APIs only:
//!
//! - Group A (`grm::learn::staged_resid`):
//!   A1. Zero test-fold leakage (labels, clusters/studies, and test features)
//!   A2. Planted single-study mirage (`r > 0.8` in Study 0 of 4 balanced studies)
//!   A3. Planted lineage-confounded decoy (0 within-lineage contrast, huge marginal chi2)
//!   A4. Planted false XOR (`a OR b`) vs true `a XOR b` and true `a AND b` interactions
//!   A5. Planted near-tie bundle (Jaccard ~0.94) blocks single-locus claim & groups twins
//!   A6. Adversarial complement invariance on rare gene-deletion (94% intact-gene k-mer)
//!
//! - Group B (`grm::learn::burden_neighborhood`):
//!   B1. Planted neutral 5x hypermutator (15% of samples) controlled by `NeutralPool`
//!   B2. Planted rare-variant LoF gene burden (12 sites, count 2-3 each -> `p < 1e-4`)
//!   B3. Planted synonymous DNA -> identical AA collapse (5 codons -> strong association)
//!   B4. Planted `HierarchicalR` silencing mixture (3 families, `r_global = 0.20`)
//!   B5. Planted familiar-neighborhood pairwise epistasis with null + trap Block K
//!   B6. Adversarial SPA two-sided tail underflow fallback on low-prevalence sparse test
//!
//! - Group C (`grm::learn::delta_mic_sister`):
//!   C1. Planted single-origin giant clonal expansion (40 R vs 40 S sisters = 1 origin)
//!   C2. Planted mislabeled tips (3 swapped-genotype samples dropped cleanly)
//!   C3. Planted lab-drift nuisance (Lab 1 shifted +2 dilutions globally; routed out of `findings`)
//!   C4. Planted multi-origin true +2.0-dilution shift across 6 censored sister clades
//!   C5. Single carrier with `lab_id: None` still catches lab confounding and emits a warning
//!
//! - Group D (`grm::learn::bundle_report` & `grm::learn::eval`):
//!   D1. Row/name & sample-column permutation invariance
//!   D2. Twin-column masking (`all_named_raw_jaccard = 0.0`, exact bundle = 1.0, non-identifiable)
//!   D3. Adversarial near-tie pair disagreeing at `off_sample` must not claim identifiable
//!   D4. Unrelated rare variants sharing `off_sample` are NOT grouped into a near-tie bundle
//!
//! - Group E (`grm::learn::tobit_mic`):
//!   E1. Singleton (`n = 1`) quality stratum bounded near pooled SD + aliased site/lineage warning
//!   E2. Collinear lineage-fixed marker (`katG@R463L` 99% non-L4 vs 1% L4) keeps population mu stable
//!   E3. Calibrated LOSO Tobit under ~75% censoring: zero leakage, damped intercept, conformal & Platt S/R
//!   E4. `grm tobit` CLI spec with `calibrated: true` round-trips cleanly and rejects non-finite breakpoints
//!
//! - Group F (`grm::mic_forensics`):
//!   F1. Rescaled `>=320` at 20x codes `Mic { log2: 3, Above }` and `>16` at ECOFF 16 counts as R
//!   F2. Zone-diameter guard quarantines disk/inverted/unlabeled mm bands while sparing clean high-MIC plates
//!
//! - Group G (`grm::learn::burden_neighborhood` small-cluster calibration):
//!   G1. Pure-null calibration across 20 seeds with `n_c = 2..3` clusters (no 41% z-inflation)

use grm::bits::{self, BitMatrix, Bits};
use grm::curate::{Call, Censor, Mic};
use grm::learn::binary_metrics;
use grm::learn::bundle_report::{BANDS, BundleDictionary};
use grm::learn::burden_neighborhood::{
    BurdenScanConfig, Cohort, FamiliarFeature, HypermutatorGuard, NeighborhoodConfig,
    SilencingConfig, cluster_conditioned_scores, collapse_aa_states, collapse_lof_units,
    familiar_neighborhood_search, fit_hierarchical_r, scan_units, silencing_report,
};
use grm::learn::delta_mic_sister::{
    self, DeltaMicConfig, Direction, MicInterval, MicObservation, MultipleTesting, PhylogenyTree,
};
use grm::learn::eval::{FoldScm, FoldSplit, WeightedFeature};
use grm::learn::scm::{Kind, Rule};
use grm::learn::staged_resid::{
    self, BundleKind, NEAR_TIE_BANDS, PairOp, QuarantineReason, Stage1Model, Stage1ModelKind,
    StagedResidConfig,
};
use grm::learn::tobit_mic::{
    self, CALIBRATED_MIN_SIGMA_RESID, CalibrationConfig, CrossedReConfig, TobitCliSpec,
};
use grm::learn::tree::{Node, Split, Tree};
use grm::mic_forensics::{
    AuditConfig, AuditRecord, HarmonizeAction, detect_zone_diameter_contamination,
    harmonize_mic_records, run_forensics_audit,
};
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::collections::BTreeSet;

trait WarningFlag {
    fn is_set(&self) -> bool;
}

impl WarningFlag for bool {
    fn is_set(&self) -> bool {
        *self
    }
}

impl WarningFlag for Option<String> {
    fn is_set(&self) -> bool {
        self.as_deref().is_some_and(|s| !s.is_empty())
    }
}

// ============================================================================
// Shared Synthetic-Data Helpers
// ============================================================================

fn bits_from_fn(n: usize, mut f: impl FnMut(usize) -> bool) -> Bits {
    let mut b = Bits::zeros(n);
    for i in 0..n {
        if f(i) {
            b.insert(i);
        }
    }
    b
}

fn push_bits(m: &mut BitMatrix, b: &Bits) {
    m.push_row(b.words());
}

fn matrix_from_indices(n: usize, rows: &[Vec<usize>]) -> BitMatrix {
    let mut m = BitMatrix::with_cols(n);
    for r in rows {
        m.push_row(Bits::from_indices(n, r.iter().copied()).words());
    }
    m
}

fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

fn std_normal(rng: &mut ChaCha8Rng) -> f64 {
    let u1 = (1.0 - rng.random::<f64>()).max(1e-15);
    let u2 = rng.random::<f64>();
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

fn pearson_binary_on_subset(a: &Bits, b: &Bits, indices: &[usize]) -> f64 {
    let n = indices.len() as f64;
    let mut sum_a = 0.0;
    let mut sum_b = 0.0;
    let mut sum_ab = 0.0;
    for &i in indices {
        let xa = if a.contains(i) { 1.0 } else { 0.0 };
        let xb = if b.contains(i) { 1.0 } else { 0.0 };
        sum_a += xa;
        sum_b += xb;
        sum_ab += xa * xb;
    }
    let ma = sum_a / n;
    let mb = sum_b / n;
    let cov = sum_ab / n - ma * mb;
    let va = ma * (1.0 - ma);
    let vb = mb * (1.0 - mb);
    if va <= 0.0 || vb <= 0.0 {
        0.0
    } else {
        cov / (va * vb).sqrt()
    }
}

fn marginal_chi2_on_mask(x: &Bits, y: &Bits, mask: &Bits) -> f64 {
    let n = f64::from(mask.count());
    let a = f64::from(x.and(y).and(mask).count());
    let b = f64::from(x.and_not(y).and(mask).count());
    let c = f64::from(y.and_not(x).and(mask).count());
    let d = n - a - b - c;
    let denom = (a + b) * (c + d) * (a + c) * (b + d);
    if denom <= 0.0 {
        0.0
    } else {
        n * (a * d - b * c).powi(2) / denom
    }
}

fn quantize_mic(val: f64, floor: f64, ceiling: f64) -> MicInterval {
    if val <= floor {
        MicInterval {
            lo: f64::NEG_INFINITY,
            hi: floor,
        }
    } else if val > ceiling {
        MicInterval {
            lo: ceiling,
            hi: f64::INFINITY,
        }
    } else {
        let hi = val.ceil();
        MicInterval { lo: hi - 1.0, hi }
    }
}

fn stage2_split_features(fit: &staged_resid::StagedResidFit) -> BTreeSet<u32> {
    let mut out = BTreeSet::new();
    for tree in &fit.stage2.trees {
        for node in &tree.nodes {
            if let Some(f) = node.feature {
                out.insert(f);
            }
        }
    }
    out
}

fn assert_stage1_bit_identical(a: &Stage1Model, b: &Stage1Model) {
    match (a, b) {
        (Stage1Model::L2Logistic(ma), Stage1Model::L2Logistic(mb)) => {
            assert_eq!(ma.intercept.to_bits(), mb.intercept.to_bits());
            assert_eq!(ma.lambda.to_bits(), mb.lambda.to_bits());
            assert_eq!(ma.weights.len(), mb.weights.len());
            for (&(fa, wa), &(fb, wb)) in ma.weights.iter().zip(&mb.weights) {
                assert_eq!(fa, fb);
                assert_eq!(wa.to_bits(), wb.to_bits());
            }
        }
        (Stage1Model::Gbt(ga), Stage1Model::Gbt(gb)) => {
            assert_eq!(ga.base.to_bits(), gb.base.to_bits());
            assert_eq!(ga.logistic, gb.logistic);
            assert_eq!(ga.trees.len(), gb.trees.len());
            for (ta, tb) in ga.trees.iter().zip(&gb.trees) {
                assert_eq!(ta.nodes.len(), tb.nodes.len());
                for (na, nb) in ta.nodes.iter().zip(&tb.nodes) {
                    assert_eq!(na.feature, nb.feature);
                    assert_eq!(na.absent, nb.absent);
                    assert_eq!(na.present, nb.present);
                    assert_eq!(na.value.to_bits(), nb.value.to_bits());
                    assert_eq!(na.gain.to_bits(), nb.gain.to_bits());
                }
            }
        }
        _ => panic!("Stage1Model variant changed under test-fold mutation"),
    }
}

fn assert_stage2_trees_bit_identical(
    a: &staged_resid::StagedResidFit,
    b: &staged_resid::StagedResidFit,
) {
    assert_eq!(a.stage2.base.to_bits(), b.stage2.base.to_bits());
    assert_eq!(a.stage2.trees.len(), b.stage2.trees.len());
    for (ta, tb) in a.stage2.trees.iter().zip(&b.stage2.trees) {
        assert_eq!(ta.nodes.len(), tb.nodes.len());
        for (na, nb) in ta.nodes.iter().zip(&tb.nodes) {
            assert_eq!(na.feature, nb.feature);
            assert_eq!(na.absent, nb.absent);
            assert_eq!(na.present, nb.present);
            assert_eq!(na.value.to_bits(), nb.value.to_bits());
            assert_eq!(na.gain.to_bits(), nb.gain.to_bits());
        }
    }
}

// ============================================================================
// GROUP A: grm::learn::staged_resid
// ============================================================================

/// A1: Zero test-fold leakage.
/// Mutating test-fold labels, clusters/studies, AND test-fold concept & residual
/// features must leave Stage 1 weights/trees, Stage 2 trees, and the fitted
/// `StagedResidFit` report bit-for-bit identical (tested for both `L2Logistic`
/// and `Gbt` Stage-1 bottlenecks).
#[test]
fn a1_staged_resid_zero_test_fold_leakage() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xA101);
    let n = 480;
    let clusters: Vec<u32> = (0..n).map(|i| (i / 20) as u32).collect(); // 24 clusters
    let studies: Vec<u32> = clusters.iter().map(|&c| c % 4).collect(); // 4 studies
    let train = bits_from_fn(n, |i| clusters[i] < 16); // 320 train, 160 test

    let c0 = bits_from_fn(n, |_| rng.random_bool(0.26));
    let c1 = bits_from_fn(n, |_| rng.random_bool(0.18));
    let u0 = bits_from_fn(n, |_| rng.random_bool(0.28));
    let u0_exact_twin = u0.clone();
    let y = bits_from_fn(n, |i| {
        let r = c0.contains(i) || c1.contains(i) || u0.contains(i);
        r ^ rng.random_bool(0.025)
    });

    let mut xc = BitMatrix::with_cols(n);
    push_bits(&mut xc, &c0);
    push_bits(&mut xc, &c1);
    let mut xr = BitMatrix::with_cols(n);
    push_bits(&mut xr, &u0);
    push_bits(&mut xr, &u0_exact_twin);
    for _ in 0..40 {
        push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.30)));
    }

    // Build adversarial test-fold mutations:
    // (1) Labels + cluster/study IDs flipped on every test sample.
    let mut y_mut = y.clone();
    let mut clusters_mut = clusters.clone();
    let mut studies_mut = studies.clone();
    for i in 0..n {
        if !train.contains(i) {
            if y_mut.contains(i) {
                y_mut.remove(i);
            } else {
                y_mut.insert(i);
            }
            clusters_mut[i] = 777 + (i as u32 % 5);
            studies_mut[i] = 999;
        }
    }

    // (2) Test-fold features ALSO mutated (invert every test bit of concepts & residual,
    //     plus break exact tie between row 0 and row 1 ONLY on test samples!).
    let mut xc_mut = xc.clone();
    let mut xr_mut = xr.clone();
    for r in 0..xc_mut.rows {
        let off = r * xc_mut.words;
        for i in 0..n {
            if !train.contains(i) {
                xc_mut.data[off + (i >> 6)] ^= 1u64 << (i & 63);
            }
        }
    }
    for r in 0..xr_mut.rows {
        let off = r * xr_mut.words;
        for i in 0..n {
            if !train.contains(i) && (r != 1 || i % 2 == 0) {
                xr_mut.data[off + (i >> 6)] ^= 1u64 << (i & 63);
            }
        }
    }

    for kind in [Stage1ModelKind::L2Logistic, Stage1ModelKind::Gbt] {
        let cfg = StagedResidConfig {
            stage1_kind: kind,
            ..Default::default()
        };
        let orig =
            staged_resid::fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();
        assert!(orig.stage1.complexity() > 0, "{kind:?}: Stage 1 must fit");
        assert!(
            !orig.stage2.trees.is_empty(),
            "{kind:?}: Stage 2 must fit non-empty trees to exercise tree leakage"
        );

        // Check 1: Mutating test-fold labels + cluster/study IDs leaves EVERYTHING bit-identical.
        let fit_label_mut = staged_resid::fit(
            &xc,
            &xr,
            &y_mut,
            &train,
            &clusters_mut,
            &studies_mut,
            None,
            None,
            &cfg,
        )
        .unwrap();
        assert_stage1_bit_identical(&orig.stage1, &fit_label_mut.stage1);
        assert_stage2_trees_bit_identical(&orig, &fit_label_mut);
        assert_eq!(
            orig.stage1_temp_scale.to_bits(),
            fit_label_mut.stage1_temp_scale.to_bits()
        );
        assert_eq!(
            orig.to_json_pretty().unwrap(),
            fit_label_mut.to_json_pretty().unwrap(),
            "{kind:?}: mutating test labels/clusters/studies leaked into StagedResidFit report"
        );

        // Check 2: Mutating test-fold labels AND test-fold features leaves Stage 1 weights/trees,
        // Stage 2 trees, bundles, quarantined audits, guardrail, and predictions on original inputs
        // bit-for-bit identical.
        let fit_all_mut = staged_resid::fit(
            &xc_mut,
            &xr_mut,
            &y_mut,
            &train,
            &clusters_mut,
            &studies_mut,
            None,
            None,
            &cfg,
        )
        .unwrap();
        assert_stage1_bit_identical(&orig.stage1, &fit_all_mut.stage1);
        assert_stage2_trees_bit_identical(&orig, &fit_all_mut);
        assert_eq!(
            orig.stage1_temp_scale.to_bits(),
            fit_all_mut.stage1_temp_scale.to_bits()
        );
        assert_eq!(orig.interactions, fit_all_mut.interactions);
        assert_eq!(
            serde_json::to_string(&orig.stage2_bundles).unwrap(),
            serde_json::to_string(&fit_all_mut.stage2_bundles).unwrap()
        );
        assert_eq!(
            serde_json::to_string(&orig.interaction_bundles).unwrap(),
            serde_json::to_string(&fit_all_mut.interaction_bundles).unwrap()
        );
        // Every model- and discovery-level field of DatasetAttributionReport must be bit-identical.
        let mut r_orig = orig.report.clone();
        let mut r_mut = fit_all_mut.report.clone();
        // Zero out only the test-prediction bucket tallies that reflect evaluating on mutated test X.
        r_orig.sample_bucket_counts_all = Default::default();
        r_orig.sample_bucket_counts_test = Default::default();
        r_orig.ambiguous_abstention.abstained_samples_all = 0;
        r_orig.ambiguous_abstention.abstained_samples_test = 0;
        r_mut.sample_bucket_counts_all = Default::default();
        r_mut.sample_bucket_counts_test = Default::default();
        r_mut.ambiguous_abstention.abstained_samples_all = 0;
        r_mut.ambiguous_abstention.abstained_samples_test = 0;
        assert_eq!(
            serde_json::to_string(&r_orig).unwrap(),
            serde_json::to_string(&r_mut).unwrap(),
            "{kind:?}: mutating test features leaked into fitted DatasetAttributionReport"
        );

        // Evaluating the model trained with corrupted test rows on the clean test matrix must
        // reproduce every single margin bit-for-bit.
        let pred_orig = orig.predict_margins(&xc, &xr);
        let pred_mut = fit_all_mut.predict_margins(&xc, &xr);
        for i in 0..n {
            assert_eq!(pred_orig[i].to_bits(), pred_mut[i].to_bits());
        }
    }
}

/// A2: Planted single-study mirage.
/// Strong decoy (`r > 0.8` inside Study 0 of 4 balanced studies) MUST be
/// quarantined with `SingleStudyMirage`, while a true multi-study within-lineage
/// feature passes into `candidate_bundle`.
#[test]
fn a2_staged_resid_planted_single_study_mirage() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xA202);
    // 4 balanced studies x 6 clusters/study x 40 samples/cluster = 960 samples.
    let n = 960;
    let clusters: Vec<u32> = (0..n).map(|i| (i / 40) as u32).collect();
    let studies: Vec<u32> = clusters.iter().map(|&c| c / 6).collect();
    // Hold out 1 cluster per study for test (20 train clusters = 5/study across all 4 studies).
    let train = bits_from_fn(n, |i| clusters[i] % 6 != 5);

    let c0 = bits_from_fn(n, |_| rng.random_bool(0.22));
    let u_true = bits_from_fn(n, |_| rng.random_bool(0.24));
    // Latent Study-0-only resistance mechanism not in x_concepts or u_true.
    let study0_latent = bits_from_fn(n, |i| studies[i] == 0 && rng.random_bool(0.45));
    let y = bits_from_fn(n, |i| {
        let causal = c0.contains(i) || u_true.contains(i) || study0_latent.contains(i);
        causal ^ rng.random_bool(0.02)
    });

    // Planted decoy: strongly tracks unexplained resistance (r > 0.85) in Study 0 ONLY;
    // unassociated background noise in Studies 1..3.
    let decoy_s0 = bits_from_fn(n, |i| {
        if studies[i] == 0 {
            let target = y.contains(i) && !c0.contains(i) && !u_true.contains(i);
            target ^ rng.random_bool(0.03)
        } else {
            rng.random_bool(0.06)
        }
    });

    // Verify the planted decoy genuinely has r > 0.80 against unexplained resistance in Study 0.
    let s0_train_unexplained_pool: Vec<usize> = train
        .iter_ones()
        .filter(|&i| studies[i] == 0 && !c0.contains(i) && !u_true.contains(i))
        .collect();
    let r_s0 = pearson_binary_on_subset(&decoy_s0, &y, &s0_train_unexplained_pool);
    assert!(
        r_s0 > 0.80,
        "planted Study-0 decoy must have r > 0.80 on Study-0 residual pool, got {r_s0:.3}"
    );

    let mut xc = BitMatrix::with_cols(n);
    push_bits(&mut xc, &c0);
    let mut xr = BitMatrix::with_cols(n);
    push_bits(&mut xr, &decoy_s0); // row 0: Study-0 mirage
    push_bits(&mut xr, &u_true); // row 1: true multi-study within-lineage cause
    for _ in 0..60 {
        push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.25)));
    }

    let cfg = StagedResidConfig::default();
    let fit =
        staged_resid::fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();

    assert!(
        fit.report.guardrail.accepted,
        "Stage 2 should accept true multi-study feature"
    );
    let used_splits = stage2_split_features(&fit);
    assert!(
        !used_splits.contains(&0),
        "Study-0 mirage (row 0) must never appear in Stage-2 splits"
    );
    assert!(
        !fit.report
            .candidate_bundle
            .iter()
            .any(|b| b.members.iter().any(|m| m.feature_id == 0)),
        "Study-0 mirage must not enter candidate_bundle"
    );
    let q_mirage = fit
        .report
        .quarantined
        .iter()
        .find(|q| q.representative == 0 || q.members.iter().any(|m| m.feature_id == 0))
        .expect("Study-0 mirage must be audited in report.quarantined");
    assert!(
        q_mirage
            .gate_audit
            .quarantine_reasons
            .contains(&QuarantineReason::SingleStudyMirage),
        "expected SingleStudyMirage quarantine reason, got {:?}",
        q_mirage.gate_audit.quarantine_reasons
    );
    assert!(
        fit.report
            .candidate_bundle
            .iter()
            .any(|b| b.representative == 1 || b.members.iter().any(|m| m.feature_id == 1)),
        "true multi-study within-lineage feature (row 1) must pass into candidate_bundle"
    );
}

/// A3: Planted lineage-confounded decoy.
/// A marker fixed within every lineage (0 within-lineage contrast) balanced
/// across all 4 studies MUST be blocked/quarantined with `CladeConfounded`
/// despite massive marginal chi-square, while a true within-lineage cause passes.
#[test]
fn a3_staged_resid_planted_lineage_confounded_decoy() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xA303);
    // 24 clusters (6 per study across 4 studies) x 60 samples = 1,440 samples.
    let n = 1_440;
    let clusters: Vec<u32> = (0..n).map(|i| (i / 60) as u32).collect();
    let studies: Vec<u32> = clusters.iter().map(|&c| c / 6).collect();
    let train = bits_from_fn(n, |i| clusters[i] % 6 != 5);

    let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
    let u_true = bits_from_fn(n, |_| rng.random_bool(0.20));
    // Lineage-fixed decoy: 1 in every even cluster, 0 in every odd cluster (balanced across all 4 studies!).
    let decoy_lineage = bits_from_fn(n, |i| clusters[i].is_multiple_of(2));
    // Even clusters carry high baseline unexplained resistance (0.65 vs 0.03 in odd clusters).
    let y = bits_from_fn(n, |i| {
        if c0.contains(i) || u_true.contains(i) {
            rng.random_bool(0.96)
        } else if decoy_lineage.contains(i) {
            rng.random_bool(0.65)
        } else {
            rng.random_bool(0.03)
        }
    });

    let chi2 = marginal_chi2_on_mask(&decoy_lineage, &y, &train);
    assert!(
        chi2 > 100.0,
        "planted lineage decoy must have huge marginal chi-square (> 100), got {chi2:.1}"
    );

    let mut xc = BitMatrix::with_cols(n);
    push_bits(&mut xc, &c0);
    let mut xr = BitMatrix::with_cols(n);
    push_bits(&mut xr, &decoy_lineage); // row 0: lineage-fixed decoy
    push_bits(&mut xr, &u_true); // row 1: true within-lineage cause
    for _ in 0..60 {
        push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.25)));
    }

    let cfg = StagedResidConfig::default();
    let fit =
        staged_resid::fit(&xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg).unwrap();

    assert!(
        !stage2_split_features(&fit).contains(&0),
        "lineage-fixed decoy must never enter Stage-2 trees"
    );
    assert!(
        !fit.report
            .candidate_bundle
            .iter()
            .any(|b| b.members.iter().any(|m| m.feature_id == 0)),
        "lineage-fixed decoy must not appear in candidate_bundle"
    );
    let q_clade = fit
        .report
        .quarantined
        .iter()
        .find(|q| q.representative == 0 || q.members.iter().any(|m| m.feature_id == 0))
        .expect("lineage-fixed decoy with huge naive z must appear in report.quarantined");
    assert!(
        q_clade
            .gate_audit
            .quarantine_reasons
            .contains(&QuarantineReason::CladeConfounded),
        "expected CladeConfounded reason, got {:?}",
        q_clade.gate_audit.quarantine_reasons
    );
    assert_eq!(
        q_clade.gate_audit.informative_clusters, 0,
        "lineage-fixed decoy has 0 informative within-lineage clusters"
    );
    assert!(
        q_clade.gate_audit.within_cluster_z.abs() < 1e-12,
        "lineage-fixed decoy must have 0 within-cluster z, got {}",
        q_clade.gate_audit.within_cluster_z
    );
    assert!(
        q_clade.gate_audit.naive_resid_z.abs() > 6.0,
        "lineage-fixed decoy must still carry huge naive residual z, got {}",
        q_clade.gate_audit.naive_resid_z
    );
    assert!(
        fit.report
            .candidate_bundle
            .iter()
            .any(|b| b.representative == 1 || b.members.iter().any(|m| m.feature_id == 1)),
        "true within-lineage feature (row 1) must still pass"
    );
}

/// A4: Planted false XOR vs true interactions (`a OR b` vs `a XOR b` vs `a AND b`).
/// 1. When `(a OR b)` explains resistance, false XOR on `(a, b)` is rejected.
/// 2. When genuine `(a XOR b)` exists (zero marginal signal), XOR is recovered.
/// 3. When genuine `(a AND b)` exists beyond main effects, AND is recovered.
#[test]
fn a4_staged_resid_false_xor_rejected_and_true_interactions_recovered() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xA404);
    let n = 1_600;
    let clusters: Vec<u32> = (0..n).map(|i| (i / 50) as u32).collect(); // 32 clusters
    let studies: Vec<u32> = clusters.iter().map(|&c| c / 8).collect(); // 4 studies
    let train = bits_from_fn(n, |i| clusters[i] % 8 < 6);
    let test = train.not();
    let test_idx: Vec<usize> = test.iter_ones().collect();
    let cfg = StagedResidConfig::default();

    let c0 = bits_from_fn(n, |_| rng.random_bool(0.22));
    let mut xc = BitMatrix::with_cols(n);
    push_bits(&mut xc, &c0);

    // --- Sub-case 1: Independent sufficient causes (a OR b) must NOT emit false XOR ---
    let a_or = bits_from_fn(n, |_| rng.random_bool(0.32));
    let b_or = bits_from_fn(n, |_| rng.random_bool(0.32));
    let y_or = bits_from_fn(n, |i| {
        (c0.contains(i) || a_or.contains(i) || b_or.contains(i)) ^ rng.random_bool(0.03)
    });
    let mut xr_or = BitMatrix::with_cols(n);
    push_bits(&mut xr_or, &a_or);
    push_bits(&mut xr_or, &b_or);
    for _ in 0..80 {
        push_bits(&mut xr_or, &bits_from_fn(n, |_| rng.random_bool(0.30)));
    }
    let res_or = staged_resid::fit(
        &xc, &xr_or, &y_or, &train, &clusters, &studies, None, None, &cfg,
    )
    .unwrap();
    assert!(res_or.report.guardrail.accepted);
    assert!(
        !res_or.interactions.iter().any(|s| {
            s.op == PairOp::Xor && ((s.left == 0 && s.right == 1) || (s.left == 1 && s.right == 0))
        }),
        "(a OR b) must NOT emit a false XOR interaction; got {:?}",
        res_or.interactions
    );
    let main_reps: BTreeSet<u32> = res_or
        .report
        .candidate_bundle
        .iter()
        .filter(|b| b.bundle_kind != BundleKind::InteractionBundle)
        .map(|b| b.representative)
        .collect();
    assert!(
        main_reps.contains(&0) && main_reps.contains(&1),
        "both independent main causes 0 and 1 should be recovered, got {main_reps:?}"
    );

    // --- Sub-case 2: True balanced (a XOR b) with zero marginal signal MUST be recovered ---
    let a_xor = bits_from_fn(n, |_| rng.random_bool(0.50));
    let b_xor = bits_from_fn(n, |_| rng.random_bool(0.50));
    let y_xor = bits_from_fn(n, |i| {
        (c0.contains(i) || (a_xor.contains(i) ^ b_xor.contains(i))) ^ rng.random_bool(0.03)
    });
    let mut xr_xor = BitMatrix::with_cols(n);
    push_bits(&mut xr_xor, &a_xor);
    push_bits(&mut xr_xor, &b_xor);
    for _ in 0..80 {
        push_bits(&mut xr_xor, &bits_from_fn(n, |_| rng.random_bool(0.50)));
    }
    let res_xor = staged_resid::fit(
        &xc, &xr_xor, &y_xor, &train, &clusters, &studies, None, None, &cfg,
    )
    .unwrap();
    assert!(
        res_xor.interactions.iter().any(|s| {
            s.op == PairOp::Xor && ((s.left == 0 && s.right == 1) || (s.left == 1 && s.right == 0))
        }),
        "genuine (a XOR b) must be recovered in res.interactions; got {:?}",
        res_xor.interactions
    );
    assert!(
        res_xor
            .report
            .candidate_bundle
            .iter()
            .any(|b| b.bundle_kind == BundleKind::InteractionBundle),
        "genuine (a XOR b) must enter candidate_bundle as InteractionBundle"
    );
    let ty_xor: Vec<bool> = test_idx.iter().map(|&i| y_xor.contains(i)).collect();
    let tp_xor: Vec<f64> = test_idx.iter().map(|&i| res_xor.final_proba[i]).collect();
    let ba_xor = binary_metrics(&ty_xor, &tp_xor, 0.5, true).balanced_accuracy;
    assert!(
        ba_xor > 0.90,
        "true XOR test BA must exceed 0.90, got {ba_xor:.3}"
    );

    // --- Sub-case 3: Genuine synergistic (a AND b) beyond weak main effects MUST be recovered ---
    let a_and = bits_from_fn(n, |_| rng.random_bool(0.50));
    let b_and = bits_from_fn(n, |_| rng.random_bool(0.50));
    let y_and = bits_from_fn(n, |i| {
        let p = if c0.contains(i) {
            0.96
        } else {
            match (a_and.contains(i), b_and.contains(i)) {
                (true, true) => 0.95,
                (true, false) | (false, true) => 0.08,
                (false, false) => 0.03,
            }
        };
        rng.random_bool(p)
    });
    let mut xr_and = BitMatrix::with_cols(n);
    push_bits(&mut xr_and, &a_and);
    push_bits(&mut xr_and, &b_and);
    for _ in 0..80 {
        push_bits(&mut xr_and, &bits_from_fn(n, |_| rng.random_bool(0.45)));
    }
    let res_and = staged_resid::fit(
        &xc, &xr_and, &y_and, &train, &clusters, &studies, None, None, &cfg,
    )
    .unwrap();
    assert!(
        res_and.interactions.iter().any(|s| {
            s.op == PairOp::And && ((s.left == 0 && s.right == 1) || (s.left == 1 && s.right == 0))
        }),
        "genuine synergistic (a AND b) must be recovered in res.interactions; got {:?}",
        res_and.interactions
    );
    assert!(
        res_and.report.candidate_bundle.iter().any(|b| b.bundle_kind
            == BundleKind::InteractionBundle
            && b.gate_audit
                .interaction
                .as_ref()
                .is_some_and(|ia| ia.op == PairOp::And)),
        "genuine (a AND b) must be attributed as an InteractionBundle with PairOp::And"
    );
    let ty_and: Vec<bool> = test_idx.iter().map(|&i| y_and.contains(i)).collect();
    let tp_and: Vec<f64> = test_idx.iter().map(|&i| res_and.final_proba[i]).collect();
    let ba_and = binary_metrics(&ty_and, &tp_and, 0.5, true).balanced_accuracy;
    assert!(
        ba_and > 0.90,
        "true AND test BA must exceed 0.90, got {ba_and:.3}"
    );
}

/// A5: Planted near-tie bundle (Jaccard ~0.94).
/// Twin columns at Jaccard ~0.94 MUST NOT make a single-locus claim under default
/// settings and must appear grouped in `EquivalenceBundle` (`near_tie_neighbors`
/// and `near_tie_bands` under default 0.95 bundle threshold, and merged into
/// `members` as `NearTieBundle` when `bundle_jaccard_threshold = 0.90`).
#[test]
fn a5_staged_resid_planted_near_tie_bundle_jaccard_094() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xA505);
    let n = 640;
    let clusters: Vec<u32> = (0..n).map(|i| (i / 32) as u32).collect(); // 20 clusters
    let studies: Vec<u32> = clusters.iter().map(|&c| c % 4).collect();
    let train = bits_from_fn(n, |i| clusters[i] < 16); // 512 train

    let c0 = bits_from_fn(n, |_| rng.random_bool(0.22));
    // Deterministic periodic carrier (~25% = 160 carriers overall, ~128 in train).
    let cause = bits_from_fn(n, |i| i % 4 == 1);
    let carriers: Vec<usize> = cause.iter_ones().collect();
    // Flip 6% of carriers off (spread uniformly across all clusters) -> Jaccard ~ 0.94 on fit_mask!
    let mut twin = cause.clone();
    let mut dropped = 0usize;
    for (idx, &sample) in carriers.iter().enumerate() {
        if idx % 16 == 0 {
            twin.remove(sample);
            dropped += 1;
        }
    }
    let jaccard_train = f64::from(cause.and(&twin).and(&train).count())
        / f64::from(cause.or(&twin).and(&train).count());
    assert!(
        (0.92..=0.95).contains(&jaccard_train) && dropped > 0,
        "planted twin train Jaccard must sit near 0.94, got {jaccard_train:.4}"
    );

    let y = bits_from_fn(n, |i| {
        (c0.contains(i) || cause.contains(i)) ^ rng.random_bool(0.025)
    });
    let mut xc = BitMatrix::with_cols(n);
    push_bits(&mut xc, &c0);
    let mut xr = BitMatrix::with_cols(n);
    push_bits(&mut xr, &cause); // row 0
    push_bits(&mut xr, &twin); // row 1 (Jaccard ~0.94)
    for _ in 0..50 {
        push_bits(&mut xr, &bits_from_fn(n, |_| rng.random_bool(0.25)));
    }

    // 1. Default config (`near_tie_threshold = 0.80`, `bundle_jaccard_threshold = 0.95`).
    let cfg_default = StagedResidConfig {
        enable_interaction_rescue: false,
        ..Default::default()
    };
    let res_default = staged_resid::fit(
        &xc,
        &xr,
        &y,
        &train,
        &clusters,
        &studies,
        None,
        None,
        &cfg_default,
    )
    .unwrap();
    assert!(
        !res_default.report.candidate_bundle.is_empty(),
        "causal near-tie pair must be rescued"
    );
    let mut saw_pair = false;
    for b in &res_default.report.candidate_bundle {
        if b.representative == 0 || b.representative == 1 {
            saw_pair = true;
            assert!(
                !b.identifiable_single_locus,
                "near-tie twin at Jaccard ~0.94 MUST NOT make a single-locus claim (bundle={b:?})"
            );
            let other = if b.representative == 0 { 1 } else { 0 };
            let peer = b
                .near_tie_neighbors
                .iter()
                .find(|m| m.feature_id == other)
                .expect("twin column at Jaccard ~0.94 must appear in EquivalenceBundle::near_tie_neighbors");
            assert!(
                (0.91..=0.96).contains(&peer.jaccard_to_rep),
                "expected twin Jaccard ~0.94, got {}",
                peer.jaccard_to_rep
            );
            let levels: Vec<f64> = b.near_tie_bands.iter().map(|x| x.min_jaccard).collect();
            assert_eq!(levels, NEAR_TIE_BANDS);
            for band in &b.near_tie_bands {
                if band.min_jaccard <= 0.90 {
                    assert!(
                        band.neighbors >= 1 && !band.identifiable_single_locus,
                        "band {} must show near-tie neighbor and block single-locus claim",
                        band.min_jaccard
                    );
                }
            }
        }
    }
    assert!(
        saw_pair,
        "expected candidate_bundle to represent row 0 or row 1"
    );

    // 2. With `bundle_jaccard_threshold = 0.90`: both twins MUST merge into one `NearTieBundle`.
    let cfg_merge = StagedResidConfig {
        enable_interaction_rescue: false,
        bundle_jaccard_threshold: 0.90,
        ..Default::default()
    };
    let res_merge = staged_resid::fit(
        &xc, &xr, &y, &train, &clusters, &studies, None, None, &cfg_merge,
    )
    .unwrap();
    let merged = res_merge
        .report
        .candidate_bundle
        .iter()
        .find(|b| b.representative == 0 || b.representative == 1)
        .expect("merged near-tie bundle must exist");
    assert!(!merged.identifiable_single_locus);
    assert_eq!(merged.bundle_kind, BundleKind::NearTieBundle);
    let member_ids: BTreeSet<u32> = merged.members.iter().map(|m| m.feature_id).collect();
    assert!(
        member_ids.contains(&0) && member_ids.contains(&1),
        "both Jaccard ~0.94 twins must be grouped in EquivalenceBundle::members, got {member_ids:?}"
    );
}

/// A6 (Adversarial bug probe): Complement invariance on a rare gene-deletion column.
/// A rare porin deletion (absent in 6% of genomes, intact k-mer present in 94%)
/// defines the EXACT same binary partition as its 6% mutant complement. With an
/// active high-specificity Stage-1 concept, `exact_stratified_tail` should treat
/// a 94% intact-gene k-mer symmetrically with its 6% deletion complement instead
/// of falsely quarantining it with `RareColumnExactTail`.
#[test]
fn a6_staged_resid_rare_gene_deletion_complement_invariance() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xA606);
    let n = 800;
    let clusters: Vec<u32> = (0..n).map(|i| (i / 40) as u32).collect(); // 20 clusters
    let studies: Vec<u32> = clusters.iter().map(|&c| c % 4).collect();
    let train = bits_from_fn(n, |i| clusters[i] < 16); // 640 train

    let c0 = bits_from_fn(n, |_| rng.random_bool(0.25));
    // Rare causal porin deletion: deleted in 6% of genomes across all clusters & studies.
    let porin_deleted = bits_from_fn(n, |_| rng.random_bool(0.06));
    let porin_intact = porin_deleted.not(); // 94% frequency intact-gene k-mer (exact complement!)

    // High-specificity Stage 1: c0 causes resistance with ~0.5% FP rate, porin deletion causes resistance.
    let y = bits_from_fn(n, |i| {
        if c0.contains(i) || porin_deleted.contains(i) {
            rng.random_bool(0.98)
        } else {
            rng.random_bool(0.005)
        }
    });

    let mut xc = BitMatrix::with_cols(n);
    push_bits(&mut xc, &c0);

    let mut noise_rows = Vec::new();
    for _ in 0..40 {
        noise_rows.push(bits_from_fn(n, |_| rng.random_bool(0.25)));
    }
    let mut xr_deleted = BitMatrix::with_cols(n);
    push_bits(&mut xr_deleted, &porin_deleted);
    let mut xr_intact = BitMatrix::with_cols(n);
    push_bits(&mut xr_intact, &porin_intact);
    for nr in &noise_rows {
        push_bits(&mut xr_deleted, nr);
        push_bits(&mut xr_intact, nr);
    }

    let cfg = StagedResidConfig {
        enable_interaction_rescue: false,
        ..Default::default()
    };
    let fit_del = staged_resid::fit(
        &xc,
        &xr_deleted,
        &y,
        &train,
        &clusters,
        &studies,
        None,
        None,
        &cfg,
    )
    .unwrap();
    assert!(
        fit_del
            .report
            .candidate_bundle
            .iter()
            .any(|b| b.representative == 0),
        "6% rare causal deletion column must pass"
    );

    let fit_intact = staged_resid::fit(
        &xc, &xr_intact, &y, &train, &clusters, &studies, None, None, &cfg,
    )
    .unwrap();
    let quarantined_rare = fit_intact.report.quarantined.iter().find(|q| {
        q.representative == 0
            && q.gate_audit
                .quarantine_reasons
                .contains(&QuarantineReason::RareColumnExactTail)
    });
    assert!(
        quarantined_rare.is_none()
            && fit_intact
                .report
                .candidate_bundle
                .iter()
                .any(|b| b.representative == 0),
        "94% intact-gene k-mer (exact complement of 6% deletion) must NOT be falsely quarantined by RareColumnExactTail; quarantined={quarantined_rare:?}"
    );
}

// ============================================================================
// GROUP B: grm::learn::burden_neighborhood
// ============================================================================

/// B1: Planted neutral 5x hypermutator.
/// 15% of samples carry a 5x elevated neutral mutation rate across all units
/// (plus elevated resistance baseline). `ClusterOnly` falsely discovers neutral
/// genes, while `NeutralPool` prevents false gene discoveries across pure-null
/// and causal+decoy cohorts.
#[test]
fn b1_burden_planted_neutral_hypermutator_5x() {
    let n = 1_600;
    let n_clusters = 16;
    let n_units = 14;
    let sites_per_unit = 12;

    let build_cohort = |seed: u64, with_causal: bool| {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let clusters: Vec<u32> = (0..n).map(|i| (i % n_clusters) as u32).collect();
        let hyper: Vec<bool> = (0..n).map(|_| rng.random_bool(0.15)).collect();

        let mut rows: Vec<Vec<usize>> = Vec::with_capacity(n_units * sites_per_unit);
        let mut unit_of_site: Vec<u32> = Vec::with_capacity(n_units * sites_per_unit);
        let mut causal_hit = vec![false; n];

        for u in 0..n_units {
            // Unit 1 is a high-mutation-rate neutral decoy; Unit 0 is causal when `with_causal`.
            let base_rate: f64 = match u {
                0 => 0.015,
                1 => 0.040,
                _ => 0.010,
            };
            for _ in 0..sites_per_unit {
                let carriers: Vec<usize> = (0..n)
                    .filter(|&i| {
                        let p = (base_rate * if hyper[i] { 5.0 } else { 1.0 }).min(0.85);
                        rng.random_bool(p)
                    })
                    .collect();
                if with_causal && u == 0 {
                    for &i in &carriers {
                        causal_hit[i] = true;
                    }
                }
                rows.push(carriers);
                unit_of_site.push(u as u32);
            }
        }
        let y = bits_from_fn(n, |i| {
            let eta = -2.0
                + 0.05 * f64::from(clusters[i])
                + if hyper[i] { 2.2 } else { 0.0 }
                + if causal_hit[i] { 3.2 } else { 0.0 };
            rng.random::<f64>() < sigmoid(eta)
        });
        let sites = matrix_from_indices(n, &rows);
        (y, clusters, sites, unit_of_site)
    };

    let cluster_only = BurdenScanConfig {
        guard: HypermutatorGuard::ClusterOnly,
        ..Default::default()
    };
    let neutral_pool = BurdenScanConfig {
        guard: HypermutatorGuard::NeutralPool,
        ..Default::default()
    };

    // Part 1: Pure-null 5x hypermutator cohorts across 6 seeds.
    let mut cluster_only_false_discoveries = 0usize;
    let mut neutral_pool_false_discoveries = 0usize;
    for seed in 0xB100..0xB106 {
        let (y, clusters, sites, unit_of_site) = build_cohort(seed, false);
        let mask = Bits::ones(n);
        let units = collapse_lof_units(&sites, &unit_of_site, n_units, &mask, 0.5);
        let cohort = Cohort {
            resistant: &y,
            clusters: &clusters,
            mask: &mask,
        };
        let rep_naive = scan_units(&cohort, &sites, &units, None, &cluster_only);
        let rep_guard = scan_units(&cohort, &sites, &units, None, &neutral_pool);
        cluster_only_false_discoveries += usize::from(!rep_naive.declared_units.is_empty());
        neutral_pool_false_discoveries += rep_guard.declared_units.len();
    }
    assert!(
        cluster_only_false_discoveries >= 5,
        "planted 5x hypermutator must trigger false discoveries without guard, got {cluster_only_false_discoveries}/6"
    );
    assert_eq!(
        neutral_pool_false_discoveries, 0,
        "NeutralPool guard must prevent false discoveries in 5x neutral hypermutators, got {neutral_pool_false_discoveries}"
    );

    // Part 2: Causal unit 0 + high-rate neutral decoy unit 1 under 5x hypermutator across 20 seeds
    // (empirically verifying FWER <= 2/20 = 10% near nominal alpha=0.05 while unguarded ClusterOnly
    // fails >= 18/20 seeds, plus strict 0 false calls at alpha=0.01 across seeds 0xB120..0xB124).
    let mut guard_false_seeds = 0usize;
    let mut naive_false_seeds = 0usize;
    let mut naive_false_units_total = 0usize;
    for seed in 0xB120..0xB134 {
        let (y, clusters, sites, unit_of_site) = build_cohort(seed, true);
        let mask = Bits::ones(n);
        let units = collapse_lof_units(&sites, &unit_of_site, n_units, &mask, 0.5);
        let cohort = Cohort {
            resistant: &y,
            clusters: &clusters,
            mask: &mask,
        };
        let rep_naive = scan_units(&cohort, &sites, &units, None, &cluster_only);
        let naive_false: Vec<u32> = rep_naive
            .declared_units
            .iter()
            .copied()
            .filter(|&u| u != 0)
            .collect();
        if !naive_false.is_empty() {
            naive_false_seeds += 1;
        }
        naive_false_units_total += naive_false.len();

        let rep_guard = scan_units(&cohort, &sites, &units, None, &neutral_pool);
        assert!(
            rep_guard.declared_units.contains(&0),
            "seed {seed}: NeutralPool must declare causal unit 0; got {:?}",
            rep_guard.declared_units
        );
        assert!(
            !rep_guard.declared_units.contains(&1),
            "seed {seed}: NeutralPool must block 4x high-rate decoy unit 1; got {:?}",
            rep_guard.declared_units
        );
        if rep_guard.declared_units.iter().any(|&u| u != 0) {
            guard_false_seeds += 1;
        }

        if seed < 0xB124 {
            let diag = rep_guard
                .neutral_pool
                .as_ref()
                .expect("NeutralPool diagnostics");
            assert!(
                diag.drift_z.abs() <= 2.5,
                "seed {seed}: NeutralPool residual drift_z={} indicates hypermutator leakage",
                diag.drift_z
            );
            let cluster_only_01 = BurdenScanConfig {
                guard: HypermutatorGuard::ClusterOnly,
                alpha: 0.01,
                ..Default::default()
            };
            let neutral_pool_01 = BurdenScanConfig {
                guard: HypermutatorGuard::NeutralPool,
                alpha: 0.01,
                ..Default::default()
            };
            let rep_naive_01 = scan_units(&cohort, &sites, &units, None, &cluster_only_01);
            assert!(
                rep_naive_01.declared_units.iter().any(|&u| u != 0),
                "seed {seed}: unguarded scan at alpha=0.01 should still falsely declare a decoy unit; got {:?}",
                rep_naive_01.declared_units
            );
            let rep_guard_01 = scan_units(&cohort, &sites, &units, None, &neutral_pool_01);
            assert_eq!(
                rep_guard_01.declared_units,
                vec![0],
                "seed {seed}: NeutralPool at alpha=0.01 must declare ONLY causal unit 0; got {:?}",
                rep_guard_01.declared_units
            );
        }
    }
    assert!(
        guard_false_seeds <= 2,
        "NeutralPool at alpha=0.05 across 20 seeds must control empirical FWER <= 2/20 (got {guard_false_seeds}/20)"
    );
    assert!(
        naive_false_seeds >= 18 && naive_false_units_total >= 20,
        "unguarded ClusterOnly scan must fail >= 18/20 seeds (got {naive_false_seeds}/20, {naive_false_units_total} false units)"
    );
}

/// B2: Planted rare-variant LoF gene burden.
/// 12 rare LoF variants in one causal gene (each count strictly 2-3) are
/// recovered by `collapse_lof_units` + `scan_units` with `p < 1e-4`, while
/// individual rare sites fail Bonferroni and common sites are dropped.
#[test]
fn b2_burden_planted_rare_lof_gene_burden() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xB202);
    let n = 1_200;
    let n_clusters = 10;
    let n_units = 10;
    let rare_per_unit = 12;
    let clusters: Vec<u32> = (0..n).map(|i| (i % n_clusters) as u32).collect();

    let mut rows: Vec<Vec<usize>> = Vec::new();
    let mut unit_of_site: Vec<u32> = Vec::new();
    let mut causal_carrier = vec![false; n];

    // Causal gene 0: 12 rare LoF variants, each carried by 2 or 3 disjoint isolates (30 carriers total).
    let mut pool: Vec<usize> = (0..n).collect();
    pool.shuffle(&mut rng);
    let mut cursor = 0usize;
    for site_idx in 0..rare_per_unit {
        let cnt = if site_idx % 2 == 0 { 3 } else { 2 };
        let carriers: Vec<usize> = pool[cursor..cursor + cnt].to_vec();
        cursor += cnt;
        assert!((2..=3).contains(&carriers.len()));
        for &i in &carriers {
            causal_carrier[i] = true;
        }
        rows.push(carriers);
        unit_of_site.push(0);
    }

    // 9 null genes: 12 rare LoF variants each (count 2-3 each).
    for u in 1..n_units {
        let mut null_pool: Vec<usize> = (0..n).collect();
        null_pool.shuffle(&mut rng);
        let mut pos = 0usize;
        for site_idx in 0..rare_per_unit {
            let cnt = if site_idx % 2 == 0 { 3 } else { 2 };
            rows.push(null_pool[pos..pos + cnt].to_vec());
            pos += cnt;
            unit_of_site.push(u as u32);
        }
    }
    // Add 1 common site (freq = 60% > max_site_frequency = 0.05) in unit 1 to verify drop.
    rows.push((0..n).filter(|i| i % 5 < 3).collect());
    unit_of_site.push(1);

    let y = bits_from_fn(n, |i| {
        let eta = -2.2 + 0.06 * f64::from(clusters[i]) + if causal_carrier[i] { 4.2 } else { 0.0 };
        rng.random::<f64>() < sigmoid(eta)
    });

    let sites = matrix_from_indices(n, &rows);
    let mask = Bits::ones(n);
    let cohort = Cohort {
        resistant: &y,
        clusters: &clusters,
        mask: &mask,
    };

    // Single-site scan at Bonferroni (0.05 / 121) must miss every individual rare LoF site!
    let single_scores = cluster_conditioned_scores(&cohort, &sites, 1);
    let bonf_site = 0.05 / rows.len() as f64;
    let site_hits = single_scores[..rare_per_unit]
        .iter()
        .filter(|s| s.p < bonf_site)
        .count();
    assert_eq!(
        site_hits, 0,
        "individual count 2-3 rare LoF sites should not clear single-site Bonferroni"
    );

    let units = collapse_lof_units(&sites, &unit_of_site, n_units, &mask, 0.05);
    assert_eq!(units.dropped_common_sites, 1);
    assert_eq!(units.sites_of_unit[0].len(), rare_per_unit);
    assert_eq!(units.any_lof[0].count(), 30);

    let report = scan_units(&cohort, &sites, &units, None, &BurdenScanConfig::default());
    assert_eq!(report.declared_units, vec![0]);
    let u0 = &report.units[0];
    assert!(
        u0.p_lof < 1e-4 && u0.p_omnibus < 1e-4,
        "collapsed rare-LoF causal gene must achieve p < 1e-4, got p_lof={:.2e}, p_omnibus={:.2e}",
        u0.p_lof,
        u0.p_omnibus
    );
    assert!(
        report.units[1..].iter().all(|u| u.declared_round.is_none()),
        "no null gene should be declared"
    );
}

/// B3: Planted synonymous DNA -> identical AA collapse.
/// 5 distinct synonymous DNA codons collapse via `collapse_aa_states` into a
/// single amino-acid state and recover strong association (`p < 1e-5`) and unit
/// declaration via `scan_units`.
#[test]
fn b3_burden_planted_synonymous_dna_to_aa_collapse() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xB303);
    let n = 1_200;
    let n_clusters = 10;
    let clusters: Vec<u32> = (0..n).map(|i| (i % n_clusters) as u32).collect();

    // 4 AA states (2 in unit 0, 2 in unit 1), each encoded by 5 distinct synonymous DNA codons.
    let mut dna_rows: Vec<Vec<usize>> = Vec::new();
    let mut state_of_variant: Vec<u32> = Vec::new();
    let mut state0_carriers = vec![false; n];

    let mut idx_pool: Vec<usize> = (0..n).collect();
    idx_pool.shuffle(&mut rng);
    let mut pos = 0usize;
    // State 0 (causal): 5 disjoint synonymous DNA codons, 12 carriers each = 60 carriers total.
    for _codon in 0..5 {
        let carriers = idx_pool[pos..pos + 12].to_vec();
        pos += 12;
        for &i in &carriers {
            state0_carriers[i] = true;
        }
        dna_rows.push(carriers);
        state_of_variant.push(0);
    }
    // States 1..4 (null): 5 synonymous codons each, ~12 carriers each.
    for st in 1..4u32 {
        for _codon in 0..5 {
            let carriers: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.01)).collect();
            dna_rows.push(carriers);
            state_of_variant.push(st);
        }
    }

    let y = bits_from_fn(n, |i| {
        let eta = -2.0 + 0.05 * f64::from(clusters[i]) + if state0_carriers[i] { 2.8 } else { 0.0 };
        rng.random::<f64>() < sigmoid(eta)
    });

    let dna = matrix_from_indices(n, &dna_rows);
    let unit_of_state = [0u32, 0, 1, 1];
    let aa = collapse_aa_states(&dna, &state_of_variant, &unit_of_state);

    // Exact bitwise OR verification for state 0 across its 5 synonymous DNA codons.
    let expected_or = Bits::from_indices(n, (0..n).filter(|&i| state0_carriers[i]));
    assert_eq!(aa.states.row(0), expected_or.words());

    let mask = Bits::ones(n);
    let cohort = Cohort {
        resistant: &y,
        clusters: &clusters,
        mask: &mask,
    };

    let dna_scores = cluster_conditioned_scores(&cohort, &dna, 5);
    let aa_scores = cluster_conditioned_scores(&cohort, &aa.states, 5);
    let best_single_codon_p = dna_scores[..5].iter().map(|s| s.p).fold(1.0f64, f64::min);
    assert!(
        aa_scores[0].p < 1e-6,
        "collapsed synonymous AA state 0 must recover strong association, got p={:.2e}",
        aa_scores[0].p
    );
    assert!(
        aa_scores[0].p < best_single_codon_p * 1e-2,
        "AA collapse (p={:.2e}) must be orders of magnitude stronger than any single codon (best={:.2e})",
        aa_scores[0].p,
        best_single_codon_p
    );

    // Unit scan with no LoF truncation sites must declare unit 0 solely via AA state 0.
    let empty_sites = BitMatrix::with_cols(n);
    let empty_units = collapse_lof_units(&empty_sites, &[], 2, &mask, 0.5);
    let report = scan_units(
        &cohort,
        &empty_sites,
        &empty_units,
        Some(&aa),
        &BurdenScanConfig::default(),
    );
    assert_eq!(report.declared_units, vec![0]);
    assert_eq!(report.units[0].aa_state, Some(0));
    assert!(
        report.units[0].p_aa.unwrap() < 1e-5 && report.units[0].p_omnibus < 1e-5,
        "unit 0 AA p-value must be < 1e-5, got {:?}",
        report.units[0]
    );
}

/// B4: Planted `HierarchicalR` silencing mixture.
/// Simulates 3 resistance families with `r_global = 0.20` and verifies that
/// `fit_hierarchical_r` recovers `r_global` within tolerance and `silencing_report`
/// flags the abstention band accurately.
#[test]
fn b4_burden_planted_hierarchical_r_silencing_mixture() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xB404);
    let n = 12_000;
    let families = [0u32, 1, 2];
    let true_r_global = 0.20;
    let true_weights = [4.0, 4.3, 3.9];
    let baseline_logit = -3.4;

    let mut rows = Vec::with_capacity(n);
    let mut y = Vec::with_capacity(n);
    for _ in 0..n {
        let row: Vec<f64> = (0..3)
            .map(|_| f64::from(u8::from(rng.random_bool(0.30))))
            .collect();
        let globally_silenced = rng.random_bool(true_r_global);
        let mut logit = baseline_logit;
        if !globally_silenced {
            for g in 0..3 {
                if row[g] > 0.0 {
                    logit += true_weights[g];
                }
            }
        }
        y.push(rng.random::<f64>() < sigmoid(logit));
        rows.push(row);
    }

    let cfg_default = SilencingConfig::default();
    let model = fit_hierarchical_r(&rows, &y, &families, &cfg_default);
    assert!(model.converged, "EM must converge");
    assert!(
        (model.r_global - true_r_global).abs() <= 0.05,
        "expected r_global within 0.20 +/- 0.05, got {:.4}",
        model.r_global
    );
    assert!(
        model.r_family.iter().all(|&r| r < 0.10),
        "family-specific rates should remain near 0 when silencing is global, got {:?}",
        model.r_family
    );

    // 1. Default abstention band [0.20, 0.80]: single-family carriers (~0.55-0.65) abstain.
    let rep_default = silencing_report(&model, &rows, &y, &cfg_default);
    assert!(
        rep_default.abstentions > 2_000,
        "silencing_report must place single-family carriers in abstention band, got {}",
        rep_default.abstentions
    );
    assert!(rep_default.susceptible_calls > 3_000);

    // 2. Clinical PPV cutoff tau_hi = 0.85 exceeds p_max (~0.806 at r_global = 0.20):
    //    `resistant_calls_reachable` must flip to false and emit 0 resistant calls!
    let cfg_clinical = SilencingConfig {
        tau_hi: 0.85,
        ..Default::default()
    };
    let rep_clinical = silencing_report(&model, &rows, &y, &cfg_clinical);
    assert!(
        rep_clinical.p_max < 0.85 && !rep_clinical.resistant_calls_reachable,
        "r_global=0.20 caps p_max near 0.81 (< 0.85), got p_max={:.4}",
        rep_clinical.p_max
    );
    assert_eq!(rep_clinical.resistant_calls, 0);
    assert!(rep_clinical.abstentions > 5_000);

    // 3. Must strictly beat plain logistic regression on log-loss.
    let plain_cfg = SilencingConfig {
        fit_global: false,
        fit_family: false,
        ..Default::default()
    };
    let plain_model = fit_hierarchical_r(&rows, &y, &families, &plain_cfg);
    let plain_rep = silencing_report(&plain_model, &rows, &y, &cfg_default);
    assert!(
        rep_default.log_loss < plain_rep.log_loss - 0.01,
        "hierarchical silencing (loss={:.4}) must beat plain logistic (loss={:.4})",
        rep_default.log_loss,
        plain_rep.log_loss
    );
}

/// B5: Planted familiar-neighborhood pairwise epistasis with null + clonal-trap Block K.
/// Detects the planted epistatic pair between two familiar features while keeping
/// anonymous Block K (including 30 strong lineage-confounded traps) completely controlled.
#[test]
fn b5_burden_familiar_neighborhood_epistasis_and_null_block_k() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xB505);
    let n = 2_400;
    let n_clusters = 20;
    let clusters: Vec<u32> = (0..n).map(|i| (i % n_clusters) as u32).collect();
    let high_clade = |i: usize| clusters[i] < 10;

    let draw_bin = |rng: &mut ChaCha8Rng, p: f64| -> Vec<f64> {
        (0..n)
            .map(|_| f64::from(u8::from(rng.random_bool(p))))
            .collect()
    };
    let efflux = draw_bin(&mut rng, 0.35);
    let porin_lof = draw_bin(&mut rng, 0.30);
    let pbp_mut = draw_bin(&mut rng, 0.25);
    let beta_lac = draw_bin(&mut rng, 0.20);

    let mut familiar = vec![
        FamiliarFeature {
            name: "efflux_pump".into(),
            values: efflux.clone(),
        },
        FamiliarFeature {
            name: "porin_loss".into(),
            values: porin_lof.clone(),
        },
        FamiliarFeature {
            name: "pbp_mut".into(),
            values: pbp_mut.clone(),
        },
        FamiliarFeature {
            name: "beta_lac".into(),
            values: beta_lac.clone(),
        },
    ];
    for b in 0..4 {
        familiar.push(FamiliarFeature {
            name: format!("bystander_{b}"),
            values: draw_bin(&mut rng, 0.28),
        });
    }

    // 400 null Block K rows: first 30 are strong lineage-confounded clonal traps (85% vs 15%).
    let mut k_rows: Vec<Vec<usize>> = Vec::with_capacity(400);
    for r in 0..400 {
        let freq = 0.08 + 0.35 * rng.random::<f64>();
        let carriers: Vec<usize> = (0..n)
            .filter(|&i| {
                let p = if r < 30 {
                    if high_clade(i) { 0.85 } else { 0.15 }
                } else {
                    freq
                };
                rng.random_bool(p)
            })
            .collect();
        k_rows.push(carriers);
    }
    let block_k = matrix_from_indices(n, &k_rows);

    let y = bits_from_fn(n, |i| {
        let eta = (if high_clade(i) { -0.7 } else { -2.2 })
            + 1.4 * beta_lac[i]
            + 0.9 * pbp_mut[i]
            + 0.2 * efflux[i]
            + 0.2 * porin_lof[i]
            + 2.2 * efflux[i] * porin_lof[i];
        rng.random::<f64>() < sigmoid(eta)
    });

    let mask = Bits::ones(n);
    let cohort = Cohort {
        resistant: &y,
        clusters: &clusters,
        mask: &mask,
    };
    let report =
        familiar_neighborhood_search(&cohort, &familiar, &block_k, &NeighborhoodConfig::default());

    assert!(
        report.pairs.iter().any(|p| p.a == "efflux_pump"
            && p.b == "porin_loss"
            && p.z > 4.0
            && p.p < report.pair_alpha),
        "planted epistasis efflux_pump x porin_loss must be detected; got {:?}",
        report.pairs
    );
    assert_eq!(
        report.pairs.len(),
        1,
        "no false bystander pairs should be declared; got {:?}",
        report.pairs
    );
    assert!(
        report.block_k_hits.is_empty(),
        "null + clonal-trap Block K must remain controlled (0 hits), got {:?}",
        report.block_k_hits
    );
    assert!(report.final_log_loss < report.catalog_log_loss);
}

/// B6 (Adversarial bug probe): Saddlepoint two-sided p-value on a low-prevalence
/// sparse binary column must NOT silently fall back to the drastically
/// anti-conservative normal approximation when the opposite tail underflows to 0.
#[test]
fn b6_burden_spa_low_prevalence_tail_must_not_fall_back_to_normal() {
    // n = 2,000, single cluster, 20 cases (prevalence = 1.0%).
    // Feature 0 has 10 carriers, 3 of whom are cases.
    // Exact hypergeometric upper tail P(X >= 3 | N=2000, K=20, m=10) ~ 9.6e-5.
    // Normal score z = (3 - 0.1) / sqrt(10 * 0.995 * 0.01 * 0.99) ~ 9.24 -> 2*Phi(-9.24) ~ 2.4e-20!
    // Because the opposite tail P(S <= -2.9) is < 1e-308 (underflows f64 to 0.0),
    // `saddlepoint_two_sided` currently aborts on `lower?` and returns `None`,
    // falling back to the 15-order-of-magnitude broken normal p-value ~ 2.4e-20!
    let n = 2_000;
    let y = Bits::from_indices(n, 0..20);
    let clusters = vec![0u32; n];
    let mask = Bits::ones(n);
    // 3 cases (0, 1, 2) + 7 controls (20..27) = 10 carriers.
    let carriers: Vec<usize> = [0, 1, 2, 20, 21, 22, 23, 24, 25, 26].to_vec();
    let features = matrix_from_indices(n, &[carriers]);
    let cohort = Cohort {
        resistant: &y,
        clusters: &clusters,
        mask: &mask,
    };

    let scores = cluster_conditioned_scores(&cohort, &features, 5);
    let p = scores[0].p;
    // Exact P(Hypergeom(2000, 20, 10) >= 3) = C(20,3)*C(1980,7)/C(2000,10) ~ 9.6e-5.
    // A valid SPA p-value must sit near ~1e-4 (certainly > 1e-6), never 1e-20!
    assert!(
        p > 1e-6 && p < 1e-2,
        "SPA two-sided p-value on low-prevalence sparse test (exact ~ 9.6e-5) collapsed to {p:.3e} (normal fallback bug!)"
    );
}

// ============================================================================
// GROUP C: grm::learn::delta_mic_sister
// ============================================================================

/// C1: Planted single-origin giant clonal expansion.
/// 40 resistant isolates in 1 monophyletic 4-tip clade vs 40 susceptible sister
/// isolates = ONLY 1 Fitch origin, and MUST NOT produce false multi-origin
/// significance.
#[test]
fn c1_delta_mic_single_origin_giant_clonal_expansion() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xC101);
    let n_tips = 16;
    let per_tip = 10; // 4 tips x 10 = 40 resistant isolates vs 4 sister tips x 10 = 40 susceptible!
    let tree = PhylogenyTree::balanced(n_tips).unwrap();

    // Feature 0 (+ 4 clonal hitchhikers 1..5): monophyletic clade tips 0..4 (40 resistant isolates).
    // Sister clade: tips 4..8 (40 susceptible isolates). Background: tips 8..16 (80 susceptible).
    let mut tip_carrier = vec![false; n_tips];
    tip_carrier[..4].fill(true);
    assert_eq!(
        tree.fitch_origins(&tip_carrier).len(),
        1,
        "giant clonal expansion must have strictly 1 Fitch origin"
    );

    let n_samples = n_tips * per_tip;
    let mut feat_rows: Vec<Vec<usize>> = Vec::new();
    let clonal_samples: Vec<usize> = (0..4 * per_tip).collect();
    for _ in 0..5 {
        feat_rows.push(clonal_samples.clone());
    }
    // Add 24 multi-origin neutral features (each spanning 3..5 scattered single tips) so n_features_tested > 0.
    for _ in 0..24 {
        let mut tips: Vec<usize> = (0..n_tips).collect();
        tips.shuffle(&mut rng);
        let chosen: BTreeSet<usize> = tips.into_iter().take(4).collect();
        let samples: Vec<usize> = (0..n_samples)
            .filter(|&s| chosen.contains(&(s / per_tip)))
            .collect();
        feat_rows.push(samples);
    }
    let genotypes = matrix_from_indices(n_samples, &feat_rows);

    let mut observations = Vec::with_capacity(n_samples);
    for tip in 0..n_tips {
        let mean_mic = if tip < 4 { 4.0 } else { -2.0 };
        for _ in 0..per_tip {
            let y = mean_mic + 0.5 * std_normal(&mut rng);
            observations.push(MicObservation {
                tip,
                mic: quantize_mic(y, -4.0, 6.0),
                rep2: None,
                lab_id: None,
            });
        }
    }

    let report =
        delta_mic_sister::analyze(&tree, &genotypes, &observations, &DeltaMicConfig::default())
            .unwrap();

    assert!(report.n_features_tested >= 10);
    assert!(
        report.findings.is_empty(),
        "single-origin 40-vs-40 clonal expansion must produce 0 multi-origin findings, got {:?}",
        report.findings
    );
    let clonal_bundle = report
        .single_origin_bundles
        .iter()
        .find(|b| b.bundle_members.contains(&0))
        .expect("single-origin clonal expansion must be isolated in single_origin_bundles");
    assert!(!clonal_bundle.identifiable_single_locus);
    assert!(clonal_bundle.bundle_size >= 5);
    assert!(
        clonal_bundle.delta_mic_log2 > 4.5,
        "clonal contrast itself should be large (+6 dilutions), got {:.2}",
        clonal_bundle.delta_mic_log2
    );
}

/// C2: Planted mislabeled tips (3 swapped-genotype samples).
/// Swapping 3 samples between distant clades (poisoning both genotype placement
/// and MIC) must be dropped cleanly into `pruned_samples` without moving tips or
/// poisoning sister-clade contrasts.
#[test]
fn c2_delta_mic_planted_mislabeled_tips_pruned_cleanly() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xC202);
    let n_tips = 64;
    let tree = PhylogenyTree::balanced(n_tips).unwrap();

    // Build rich phylogenetic backbone markers so every clade has a clear genomic signature.
    let mut tip_feats: Vec<Vec<bool>> = Vec::new();
    // Feature 0: single-origin clonal decoy (clade 0..16, +4.0 baseline).
    let mut f0 = vec![false; n_tips];
    f0[..16].fill(true);
    tip_feats.push(f0);

    // Feature 1: true multi-origin causal feature (+2.2 dilutions at 6 independent single tips).
    let causal_tips = [18usize, 26, 34, 42, 50, 58];
    let mut f1 = vec![false; n_tips];
    for &t in &causal_tips {
        f1[t] = true;
    }
    tip_feats.push(f1);

    // Clade-defining neutral markers at depths 1..=5 (2 + 4 + 8 + 16 + 32 = 62 markers, x2 copies).
    for _copy in 0..2 {
        for depth in 1..=5u32 {
            let block = n_tips >> depth;
            for b in 0..(1 << depth) {
                let mut v = vec![false; n_tips];
                v[(b * block)..((b + 1) * block)].fill(true);
                tip_feats.push(v);
            }
        }
    }

    // --- Sub-test 1: Multi-sample tips (4 samples/tip), 3 individual swapped samples dropped cleanly ---
    let per_tip = 4;
    let n_samples = n_tips * per_tip;
    let mut source_tip: Vec<usize> = (0..n_samples).map(|s| s / per_tip).collect();
    let filed_tip: Vec<usize> = source_tip.clone();
    // Plant exactly 3 mislabeled samples from resistant clade 0..16 filed inside susceptible sister tips
    // of feature 1 (tips 19, 27, 35) — poisoning those contrasts if not dropped!
    let swapped_samples = [19 * per_tip, 27 * per_tip, 35 * per_tip];
    let donor_tips = [0usize, 4, 8];
    for (&s, &donor) in swapped_samples.iter().zip(&donor_tips) {
        source_tip[s] = donor;
    }

    let mut obs_multi = Vec::with_capacity(n_samples);
    let mut obs_clean = Vec::with_capacity(n_samples);
    for s in 0..n_samples {
        let true_src = source_tip[s];
        let filed = filed_tip[s];
        let mic_for = |t: usize| -> f64 {
            let mut m = -1.5;
            if t < 16 {
                m += 4.5;
            }
            if causal_tips.contains(&t) {
                m += 2.2;
            }
            m
        };
        let noise = 0.4 * std_normal(&mut rng);
        obs_multi.push(MicObservation {
            tip: filed,
            mic: quantize_mic(mic_for(true_src) + noise, -4.0, 6.0),
            rep2: None,
            lab_id: None,
        });
        obs_clean.push(MicObservation {
            tip: filed,
            mic: quantize_mic(mic_for(filed) + noise, -4.0, 6.0),
            rep2: None,
            lab_id: None,
        });
    }
    let build_mat = |src: &[usize]| -> BitMatrix {
        let mut m = BitMatrix::with_cols(src.len());
        for row_vals in &tip_feats {
            let bits = Bits::from_indices(src.len(), (0..src.len()).filter(|&s| row_vals[src[s]]));
            m.push_row(bits.words());
        }
        m
    };
    let g_multi = build_mat(&source_tip);
    let g_clean = build_mat(&filed_tip);

    let rep_clean =
        delta_mic_sister::analyze(&tree, &g_clean, &obs_clean, &DeltaMicConfig::default()).unwrap();
    let rep_pruned =
        delta_mic_sister::analyze(&tree, &g_multi, &obs_multi, &DeltaMicConfig::default()).unwrap();

    assert_eq!(
        rep_pruned.pruned_samples,
        swapped_samples.to_vec(),
        "must drop ONLY the 3 planted swapped-genotype samples, got {:?}",
        rep_pruned.pruned_samples
    );
    assert!(
        rep_pruned.pruned_tips.is_empty(),
        "remaining genuine samples keep all host tips intact (no tip moved)"
    );
    let clean_f1 = rep_clean
        .findings
        .iter()
        .find(|f| f.feature == 1)
        .expect("clean run must find feature 1");
    let pruned_f1 = rep_pruned
        .findings
        .iter()
        .find(|f| f.feature == 1)
        .expect("pruned run must find feature 1");
    assert!(
        (pruned_f1.delta_mic_log2 - clean_f1.delta_mic_log2).abs() < 0.25,
        "pruning 3 swapped samples must preserve clean contrast ({:.2} vs {:.2})",
        pruned_f1.delta_mic_log2,
        clean_f1.delta_mic_log2
    );

    // --- Sub-test 2: 1-sample-per-tip where 3 swapped tips create 3 fake origins of clonal decoy f0 ---
    let mut source_1: Vec<usize> = (0..n_tips).collect();
    let swapped_tips = [20usize, 36, 52];
    for (&dst, &donor) in swapped_tips.iter().zip(&donor_tips) {
        source_1[dst] = donor;
    }
    let g_1 = build_mat(&source_1);
    let obs_1: Vec<MicObservation> = (0..n_tips)
        .map(|tip| {
            let src = source_1[tip];
            let mut m = -1.5;
            if src < 16 {
                m += 4.5;
            }
            if causal_tips.contains(&src) {
                m += 2.2;
            }
            MicObservation {
                tip,
                mic: quantize_mic(m + 0.3 * std_normal(&mut rng), -4.0, 6.0),
                rep2: None,
                lab_id: None,
            }
        })
        .collect();
    let unpruned_cfg = DeltaMicConfig {
        enable_outlier_pruning: false,
        ..Default::default()
    };
    let rep_unpruned_1 = delta_mic_sister::analyze(&tree, &g_1, &obs_1, &unpruned_cfg).unwrap();
    assert!(
        rep_unpruned_1.findings.iter().any(|f| f.feature == 0),
        "without pruning, 3 swapped tips must inject fake origins and falsely call clonal decoy f0"
    );
    let rep_pruned_1 =
        delta_mic_sister::analyze(&tree, &g_1, &obs_1, &DeltaMicConfig::default()).unwrap();
    assert_eq!(rep_pruned_1.pruned_samples, swapped_tips.to_vec());
    assert_eq!(rep_pruned_1.pruned_tips, swapped_tips.to_vec());
    assert!(
        !rep_pruned_1.findings.iter().any(|f| f.feature == 0),
        "pruning must cut the 3 mislabeled tips cleanly so clonal decoy f0 stays uncalled"
    );
    assert!(
        rep_pruned_1.findings.iter().any(|f| f.feature == 1),
        "true multi-origin feature f1 must remain called after pruning"
    );
}

/// C3: Planted lab-drift nuisance.
/// Lab 1 is shifted +2.0 dilutions globally across ALL isolates it reads (both
/// background non-carrier clades and carrier clades of null markers, so Lab 1's
/// global +2.0 drift is fully identifiable from the tree). Passing `lab_id` MUST
/// control the false +2.0 shift on null markers (including partial cross-lab
/// overlap where 1 of 6 origins is in Lab 0) while recovering a true causal shift.
#[test]
fn c3_delta_mic_planted_lab_drift_nuisance() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xC303);
    let n_tips = 64;
    let per_tip = 4;
    let n_samples = n_tips * per_tip;
    let tree = PhylogenyTree::balanced(n_tips).unwrap();

    // Feature 0 (true causal): +2.0 dilutions at 6 independent single tips; each carrier and its
    // sister tip are read in the SAME lab (3 origins in Lab 0, 3 origins in Lab 1).
    let true_tips = [0usize, 4, 8, 32, 36, 40];
    // Feature 1 (null pure-Lab-1 marker): 0 true effect, 6 origins where carrier is read in Lab 1
    // and sister is read in Lab 0.
    let lab_pure_tips = [12usize, 16, 20, 24, 28, 44];
    // Feature 2 (null 7/8 Lab-1 marker): 0 true effect, 7 origins with carrier in Lab 1 vs sister
    // in Lab 0, plus 1 origin (tip 48) with BOTH carrier and sister in Lab 0.
    let lab_partial_tips = [14usize, 18, 22, 26, 30, 46, 50, 48];

    // Assign labs across the tree so Lab 1 reads ~half of the tree (including unrelated background
    // clades 32..44 and 52..64 where its global +2.0 shift is unambiguously identifiable).
    let mut tip_lab = vec![0u32; n_tips];
    tip_lab[32..44].fill(1); // background + 3 origins of f0 (both carrier & sister in Lab 1)
    tip_lab[52..64].fill(1); // pure background Lab 1 clade
    for &t in &lab_pure_tips {
        tip_lab[t] = 1; // carrier in Lab 1, sister (t + 1) stays in Lab 0
    }
    for &t in &lab_partial_tips[..7] {
        tip_lab[t] = 1; // 7 of 8 carriers in Lab 1, sisters in Lab 0; 8th (tip 48) in Lab 0!
    }

    let mut feat_rows: Vec<Vec<usize>> = Vec::new();
    for tip_list in [
        true_tips.as_slice(),
        lab_pure_tips.as_slice(),
        lab_partial_tips.as_slice(),
    ] {
        let set: BTreeSet<usize> = tip_list.iter().copied().collect();
        feat_rows.push(
            (0..n_samples)
                .filter(|&s| set.contains(&(s / per_tip)))
                .collect(),
        );
    }
    // 25 neutral multi-origin background features.
    for _ in 0..25 {
        let mut tips: Vec<usize> = (0..n_tips).collect();
        tips.shuffle(&mut rng);
        let chosen: BTreeSet<usize> = tips.into_iter().take(6).collect();
        feat_rows.push(
            (0..n_samples)
                .filter(|&s| chosen.contains(&(s / per_tip)))
                .collect(),
        );
    }
    let genotypes = matrix_from_indices(n_samples, &feat_rows);

    let true_set: BTreeSet<usize> = true_tips.iter().copied().collect();
    let mut obs_with_lab = Vec::with_capacity(n_samples);
    let mut obs_no_lab = Vec::with_capacity(n_samples);
    for (tip, &lab) in tip_lab.iter().enumerate() {
        let true_eff = if true_set.contains(&tip) { 2.0 } else { 0.0 };
        let lab_shift = if lab == 1 { 2.0 } else { 0.0 };
        for _ in 0..per_tip {
            let y = -1.5 + true_eff + lab_shift + 0.45 * std_normal(&mut rng);
            let mic = quantize_mic(y, -4.0, 6.0);
            obs_with_lab.push(MicObservation {
                tip,
                mic,
                rep2: None,
                lab_id: Some(lab),
            });
            obs_no_lab.push(MicObservation {
                tip,
                mic,
                rep2: None,
                lab_id: None,
            });
        }
    }

    let cfg = DeltaMicConfig {
        enable_outlier_pruning: false,
        ..Default::default()
    };
    let rep_no_lab = delta_mic_sister::analyze(&tree, &genotypes, &obs_no_lab, &cfg).unwrap();
    // Without lab_id, the +2.0 global Lab-1 shift creates false positive calls on null features 1 and 2.
    assert!(
        rep_no_lab.findings.iter().any(|f| f.feature == 1)
            && rep_no_lab.findings.iter().any(|f| f.feature == 2),
        "planted Lab-1 +2.0 drift must trigger false shifts when lab_id is omitted"
    );

    let rep_with_lab = delta_mic_sister::analyze(&tree, &genotypes, &obs_with_lab, &cfg).unwrap();
    // True causal feature 0 must still be cleanly recovered near +2.0.
    let f0 = rep_with_lab
        .findings
        .iter()
        .find(|f| f.feature == 0)
        .expect("true causal feature 0 must be recovered");
    assert!(
        (f0.delta_mic_log2 - 2.0).abs() < 0.45,
        "true feature delta should stay near +2.0, got {:.2}",
        f0.delta_mic_log2
    );

    // Passing `lab_id` must strictly route lab-confounded calls out of `report.findings`:
    // neither null feature 1 (pure Lab 1) nor null feature 2 (7/8 Lab 1, 1/8 Lab 0) may appear
    // in `rep_with_lab.findings` — both MUST be routed to `rep_with_lab.lab_confounded_findings`
    // and listed in `rep_with_lab.explanation1_vs_2_summary.lab_confounded_features`.
    assert_eq!(f0.cross_lab_replicated, Some(true));
    assert!(
        !rep_with_lab.findings.iter().any(|f| f.feature == 1),
        "lab-confounded pure-Lab-1 feature 1 must NOT appear in report.findings; got {:?}",
        rep_with_lab.findings
    );
    assert!(
        !rep_with_lab.findings.iter().any(|f| f.feature == 2),
        "lab-confounded 7/8-Lab-1 feature 2 must NOT appear in report.findings; got {:?}",
        rep_with_lab.findings
    );
    assert!(
        rep_with_lab
            .lab_confounded_findings
            .iter()
            .any(|f| f.feature == 1 && f.cross_lab_replicated == Some(false)),
        "feature 1 must be routed to report.lab_confounded_findings; got {:?}",
        rep_with_lab.lab_confounded_findings
    );
    assert!(
        rep_with_lab
            .lab_confounded_findings
            .iter()
            .any(|f| f.feature == 2 && f.cross_lab_replicated == Some(false)),
        "feature 2 must be routed to report.lab_confounded_findings; got {:?}",
        rep_with_lab.lab_confounded_findings
    );
    assert!(
        rep_with_lab
            .explanation1_vs_2_summary
            .lab_confounded_features
            .contains(&1)
            && rep_with_lab
                .explanation1_vs_2_summary
                .lab_confounded_features
                .contains(&2),
        "both feature 1 and feature 2 must appear in explanation1_vs_2_summary.lab_confounded_features; got {:?}",
        rep_with_lab.explanation1_vs_2_summary
    );
}

/// C4: Planted multi-origin true +2.0-dilution shift with interval-censored MICs.
/// 6 independent sister-clade origins carrying a true +2.0 dilution shift under
/// left- and right-censored plate bounds MUST be detected near +2.0 with 0 false positives.
#[test]
fn c4_delta_mic_multi_origin_true_plus2_censored() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xC404);
    let n_tips = 64;
    let per_tip = 16;
    let n_samples = n_tips * per_tip;
    let tree = PhylogenyTree::balanced(n_tips).unwrap();

    // 6 independent 2-tip sister-clade origins for feature 0:
    // clades [0,1] vs [2,3], [8,9] vs [10,11], [16,17] vs [18,19],
    //        [24,25] vs [26,27], [40,41] vs [42,43], [56,57] vs [58,59].
    let origin_starts = [0usize, 8, 16, 24, 40, 56];
    let mut tip_has_f0 = vec![false; n_tips];
    for &st in &origin_starts {
        tip_has_f0[st] = true;
        tip_has_f0[st + 1] = true;
    }
    assert_eq!(tree.fitch_origins(&tip_has_f0).len(), 6);

    let mut feat_rows: Vec<Vec<usize>> = Vec::new();
    feat_rows.push(
        (0..n_samples)
            .filter(|&s| tip_has_f0[s / per_tip])
            .collect(),
    );
    // Single-origin clade shift decoy (tips 32..48) + 40 neutral multi-origin features
    // drawn strictly outside feature 0's 6 carrier/sister blocks so no neutral feature
    // acts as an accidental proxy for feature 0.
    feat_rows.push((32 * per_tip..48 * per_tip).collect());
    let f0_and_sister_blocks: BTreeSet<usize> = origin_starts
        .iter()
        .flat_map(|&st| [st / 2, (st + 2) / 2])
        .collect();
    let neutral_blocks: Vec<usize> = (0..n_tips / 2)
        .filter(|b| !f0_and_sister_blocks.contains(b))
        .collect();
    for _ in 0..40 {
        let mut blocks = neutral_blocks.clone();
        blocks.shuffle(&mut rng);
        let chosen: BTreeSet<usize> = blocks.into_iter().take(4).collect();
        feat_rows.push(
            (0..n_samples)
                .filter(|&s| chosen.contains(&(s / per_tip / 2)))
                .collect(),
        );
    }
    let genotypes = matrix_from_indices(n_samples, &feat_rows);

    // Clade baselines span near both plate bounds (-1.0 floor and +2.0 ceiling) so
    // uncensored midpoint/boundary plugging suffers severe (>0.22) attenuation bias while
    // neither side of any origin saturates completely off-plate.
    let mut observations = Vec::with_capacity(n_samples);
    let mut n_censored = 0usize;
    for (tip, &has_f0) in tip_has_f0.iter().enumerate() {
        let clade_base = match tip / 16 {
            0 => -1.3,
            1 => -1.15,
            2 => 0.3,
            _ => 0.15,
        };
        let latent = clade_base + if has_f0 { 2.0 } else { 0.0 };
        for _ in 0..per_tip {
            let y = latent + 0.55 * std_normal(&mut rng);
            let mic = quantize_mic(y, -1.0, 2.0);
            if !mic.lo.is_finite() || !mic.hi.is_finite() {
                n_censored += 1;
            }
            observations.push(MicObservation {
                tip,
                mic,
                rep2: None,
                lab_id: Some((tip / 32) as u32),
            });
        }
    }
    assert!(
        n_censored >= 30,
        "test must exercise interval censoring on both ends, got only {n_censored} censored readings"
    );

    // Compute naive uncensored midpoint/boundary-plugged sister-clade shift on the exact
    // same generated observations to verify censoring bias exceeds 0.22 dilutions.
    let naive_midpoint = |m: MicInterval| -> f64 {
        if m.lo.is_finite() && m.hi.is_finite() {
            0.5 * (m.lo + m.hi)
        } else if m.hi.is_finite() {
            m.hi
        } else {
            m.lo
        }
    };
    let naive_shift: f64 = origin_starts
        .iter()
        .map(|&st| {
            let carrier_slice = &observations[st * per_tip..(st + 2) * per_tip];
            let sister_slice = &observations[(st + 2) * per_tip..(st + 4) * per_tip];
            let c_mean = carrier_slice
                .iter()
                .map(|o| naive_midpoint(o.mic))
                .sum::<f64>()
                / carrier_slice.len() as f64;
            let s_mean = sister_slice
                .iter()
                .map(|o| naive_midpoint(o.mic))
                .sum::<f64>()
                / sister_slice.len() as f64;
            c_mean - s_mean
        })
        .sum::<f64>()
        / origin_starts.len() as f64;
    let naive_bias = (naive_shift - 2.0).abs();
    assert!(
        naive_bias > 0.22,
        "test fixture must exhibit >0.22 naive uncensored midpoint bias, got naive_shift={naive_shift:.3} (bias={naive_bias:.3})"
    );

    let cfg = DeltaMicConfig {
        multiple_testing: MultipleTesting::Bonferroni,
        enable_outlier_pruning: false,
        ..Default::default()
    };
    let report = delta_mic_sister::analyze(&tree, &genotypes, &observations, &cfg).unwrap();
    let called: Vec<usize> = report.findings.iter().map(|f| f.feature).collect();
    assert_eq!(
        called,
        vec![0],
        "expected ONLY feature 0 called, got {called:?}"
    );
    let f0 = &report.findings[0];
    assert_eq!(f0.n_origins, 6);
    assert_eq!(f0.direction, Direction::Positive);
    assert!(f0.identifiable_single_locus);
    assert_eq!(f0.cross_lab_replicated, Some(true));
    assert!(
        f0.p_value < 0.005,
        "expected p < 0.005, got {:.3e}",
        f0.p_value
    );
    let tobit_err = (f0.delta_mic_log2 - 2.0).abs();
    assert!(
        tobit_err < 0.18,
        "expected censored delta_mic_log2 within 0.18 of +2.0 (strictly beating naive_bias={naive_bias:.3}), got {:.3} (err={tobit_err:.3})",
        f0.delta_mic_log2
    );
}

/// C5: Single carrier sample with `lab_id: None` must NOT disable the lab-confounding guard.
/// When 23 of 24 carriers across 6 origins are read in Lab 1 (+2.0 global lab shift),
/// 1 carrier has `lab_id: None`, and all comparison clades are read in Lab 0,
/// `delta_mic_sister::analyze` must still catch lab confounding (excluding feature 1
/// from `findings`, routing it to `lab_confounded_findings` / `lab_confounded_features`)
/// and emit a warning.
#[test]
fn c5_delta_mic_missing_single_lab_id_still_catches_confounding() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xC505);
    let n_tips = 64;
    let per_tip = 4;
    let n_samples = n_tips * per_tip;
    let tree = PhylogenyTree::balanced(n_tips).unwrap();

    // Feature 0: true causal +2.0 shift across 6 origins (3 in Lab 0, 3 in Lab 1).
    let true_tips = [0usize, 4, 8, 32, 36, 40];
    // Feature 1: null marker with 0 true effect, 6 origins where carriers are in Lab 1 (+2.0 shift)
    // and sisters are in Lab 0 — except 1 carrier sample on tip 12 has `lab_id: None`.
    let lab_confounded_tips = [12usize, 16, 20, 24, 28, 44];

    let mut tip_lab = vec![0u32; n_tips];
    tip_lab[32..44].fill(1);
    tip_lab[52..64].fill(1);
    for &t in &lab_confounded_tips {
        tip_lab[t] = 1;
    }

    let mut feat_rows: Vec<Vec<usize>> = Vec::new();
    for tip_list in [true_tips.as_slice(), lab_confounded_tips.as_slice()] {
        let set: BTreeSet<usize> = tip_list.iter().copied().collect();
        feat_rows.push(
            (0..n_samples)
                .filter(|&s| set.contains(&(s / per_tip)))
                .collect(),
        );
    }
    for _ in 0..25 {
        let mut tips: Vec<usize> = (0..n_tips).collect();
        tips.shuffle(&mut rng);
        let chosen: BTreeSet<usize> = tips.into_iter().take(6).collect();
        feat_rows.push(
            (0..n_samples)
                .filter(|&s| chosen.contains(&(s / per_tip)))
                .collect(),
        );
    }
    let genotypes = matrix_from_indices(n_samples, &feat_rows);

    let true_set: BTreeSet<usize> = true_tips.iter().copied().collect();
    let missing_lab_sample = lab_confounded_tips[0] * per_tip;
    let mut observations = Vec::with_capacity(n_samples);
    for sample in 0..n_samples {
        let tip = sample / per_tip;
        let lab = tip_lab[tip];
        let true_eff = if true_set.contains(&tip) { 2.0 } else { 0.0 };
        let lab_shift = if lab == 1 { 2.0 } else { 0.0 };
        let y = -1.5 + true_eff + lab_shift + 0.45 * std_normal(&mut rng);
        observations.push(MicObservation {
            tip,
            mic: quantize_mic(y, -4.0, 6.0),
            rep2: None,
            lab_id: if sample == missing_lab_sample {
                None
            } else {
                Some(lab)
            },
        });
    }

    let cfg = DeltaMicConfig {
        enable_outlier_pruning: false,
        ..Default::default()
    };
    let report = delta_mic_sister::analyze(&tree, &genotypes, &observations, &cfg).unwrap();

    // True causal feature 0 must still be called cleanly.
    let f0 = report
        .findings
        .iter()
        .find(|f| f.feature == 0)
        .expect("true causal feature 0 must be recovered");
    assert_eq!(f0.cross_lab_replicated, Some(true));
    assert!((f0.delta_mic_log2 - 2.0).abs() < 0.45);

    // Feature 1 with one carrier missing `lab_id` must STILL be caught as lab-confounded.
    assert!(
        !report.findings.iter().any(|f| f.feature == 1),
        "single missing lab_id must NOT let lab-confounded feature 1 slip into report.findings; got {:?}",
        report.findings
    );
    assert!(
        report
            .lab_confounded_findings
            .iter()
            .any(|f| f.feature == 1 && f.cross_lab_replicated == Some(false)),
        "feature 1 must be routed to report.lab_confounded_findings; got {:?}",
        report.lab_confounded_findings
    );
    assert!(
        report
            .explanation1_vs_2_summary
            .lab_confounded_features
            .contains(&1),
        "feature 1 must appear in lab_confounded_features; got {:?}",
        report.explanation1_vs_2_summary
    );
    assert!(
        report
            .explanation1_vs_2_summary
            .warnings
            .iter()
            .any(|w| w.contains("lab_id")),
        "missing lab_id must emit an explicit lab_id warning; got {:?}",
        report.explanation1_vs_2_summary.warnings
    );
}

// ============================================================================
// GROUP D: grm::learn::bundle_report (& grm::learn::eval hooks)
// ============================================================================

/// D1: Column- & row-permutation invariance.
/// Permuting matrix feature rows (with matching stable names) AND permuting
/// sample columns (with matching `fit` mask and `off_sample`) yields identical
/// identifiability, exact bundles, and exact/near bundle Jaccard metrics.
#[test]
fn d1_bundle_report_column_and_row_permutation_invariance() {
    let n_samples = 120;
    let mut x = BitMatrix::with_cols(n_samples);
    // Exact alias group (rows 0..4, with 2 complemented copies): active on 1..=40.
    let base_a = Bits::from_indices(n_samples, 1..=40);
    push_bits(&mut x, &base_a);
    push_bits(&mut x, &base_a.not());
    push_bits(&mut x, &base_a);
    push_bits(&mut x, &base_a.not());
    // Near peer at Jaccard 38/40 = 0.95 (row 4): active on 1..=38.
    push_bits(&mut x, &Bits::from_indices(n_samples, 1..=38));
    // Near peer at Jaccard 36/40 = 0.90 (row 5): active on 1..=36.
    push_bits(&mut x, &Bits::from_indices(n_samples, 1..=36));
    // Identifiable singleton (row 6): active on 60..=90 (disjoint from all others).
    push_bits(&mut x, &Bits::from_indices(n_samples, 60..=90));
    // Unrelated background rows (rows 7..13).
    for r in 0..6 {
        push_bits(
            &mut x,
            &Bits::from_indices(n_samples, (10 + r * 15)..(16 + r * 15)),
        );
    }

    let names: Vec<String> = (0..x.rows).map(|i| format!("locus_{i:02}")).collect();
    let fit = Bits::from_indices(n_samples, 0..100); // hold out 20 samples outside fit mask
    let off_sample = 0usize;
    let tied: Vec<u32> = (0..=6).collect();
    let folds = vec![vec![0, 6], vec![1, 6], vec![2, 6, 7], vec![3, 4, 6]];

    let dict_ref = BundleDictionary::new(&x, &fit, &names, off_sample, &tied, 0.95).unwrap();
    let rep_ref = dict_ref.report(&folds).unwrap();

    // Sanity check baseline properties before permuting.
    assert!(!rep_ref.exact_bundles[0].identifiable_single_feature);
    let singleton = rep_ref
        .exact_bundles
        .iter()
        .find(|b| b.members == vec!["locus_06".to_string()])
        .expect("singleton locus_06 must be present");
    assert!(singleton.identifiable_single_feature);

    let mut rng = ChaCha8Rng::seed_from_u64(0xD101);
    for _trial in 0..25 {
        // 1. Random feature-row permutation.
        let mut row_perm: Vec<usize> = (0..x.rows).collect();
        row_perm.shuffle(&mut rng);
        let mut inv_row = vec![0u32; x.rows];
        let mut perm_names = Vec::with_capacity(x.rows);
        for (new_r, &old_r) in row_perm.iter().enumerate() {
            inv_row[old_r] = new_r as u32;
            perm_names.push(names[old_r].clone());
        }

        // 2. Random sample-column permutation (mapping fit mask and off_sample along with it).
        let mut col_perm: Vec<usize> = (0..n_samples).collect();
        col_perm.shuffle(&mut rng);
        let mut inv_col = vec![0usize; n_samples];
        for (new_c, &old_c) in col_perm.iter().enumerate() {
            inv_col[old_c] = new_c;
        }
        let mut x_perm = BitMatrix::with_cols(n_samples);
        for &old_r in &row_perm {
            let old_row = x.row(old_r);
            let perm_bits = Bits::from_indices(
                n_samples,
                (0..n_samples).filter(|&new_c| bits::get(old_row, col_perm[new_c])),
            );
            push_bits(&mut x_perm, &perm_bits);
        }
        let fit_perm = Bits::from_indices(
            n_samples,
            (0..n_samples).filter(|&new_c| fit.contains(col_perm[new_c])),
        );
        let off_perm = inv_col[off_sample];
        let tied_perm: Vec<u32> = tied.iter().map(|&r| inv_row[r as usize]).collect();
        let folds_perm: Vec<Vec<u32>> = folds
            .iter()
            .map(|f| f.iter().map(|&r| inv_row[r as usize]).collect())
            .collect();

        let dict_p =
            BundleDictionary::new(&x_perm, &fit_perm, &perm_names, off_perm, &tied_perm, 0.95)
                .unwrap();
        let rep_p = dict_p.report(&folds_perm).unwrap();

        assert_eq!(rep_p.exact_bundles, rep_ref.exact_bundles);
        assert_eq!(rep_p.displays, rep_ref.displays);
        assert_eq!(rep_p.tied_universe, rep_ref.tied_universe);
        assert_eq!(rep_p.all_named_raw_jaccard, rep_ref.all_named_raw_jaccard);
        assert_eq!(
            rep_p.all_named_exact_bundle_jaccard,
            rep_ref.all_named_exact_bundle_jaccard
        );
        assert_eq!(rep_p.tied_only_raw_jaccard, rep_ref.tied_only_raw_jaccard);
        assert_eq!(
            rep_p.tied_only_exact_bundle_jaccard,
            rep_ref.tied_only_exact_bundle_jaccard
        );
        assert_eq!(rep_p.near_bundle_jaccard, rep_ref.near_bundle_jaccard);
    }
}

/// D2: Twin-column masking.
/// When folds alternate between twin columns (identical and complement aliases),
/// `all_named_raw_jaccard` is 0.0, `all_named_exact_bundle_jaccard` is 1.0, and
/// `identifiable_single_feature` is `false` — verified both directly via
/// `BundleDictionary::report` and through `eval::FoldSplit::bundle_report`.
#[test]
fn d2_bundle_report_twin_column_masking() {
    let n = 64;
    let twin_bits = Bits::from_indices(n, 4..28);
    let mut x = BitMatrix::with_cols(n);
    push_bits(&mut x, &twin_bits); // 0: twin A
    push_bits(&mut x, &twin_bits); // 1: twin B (exact duplicate)
    push_bits(&mut x, &twin_bits.not()); // 2: twin C (exact complement)
    push_bits(&mut x, &twin_bits.not()); // 3: twin D (exact complement)
    push_bits(&mut x, &Bits::from_indices(n, 32..48)); // 4: unrelated locus

    let names: Vec<String> = [
        "kmer_twin_a",
        "kmer_twin_b",
        "kmer_twin_c_comp",
        "kmer_twin_d_comp",
        "kmer_unrelated",
    ]
    .into_iter()
    .map(String::from)
    .collect();
    let fit = Bits::ones(n);
    let dict = BundleDictionary::new(&x, &fit, &names, 0, &[0, 1, 2, 3], BANDS[1]).unwrap();

    // 4 folds alternating among the 4 twins.
    let alternating_folds = vec![vec![0], vec![1], vec![2], vec![3]];
    let rep = dict.report(&alternating_folds).unwrap();

    assert_eq!(rep.all_named_raw_jaccard.mean, Some(0.0));
    assert_eq!(rep.all_named_raw_jaccard.defined_pairs, 6);
    assert_eq!(rep.all_named_exact_bundle_jaccard.mean, Some(1.0));
    assert_eq!(rep.tied_only_raw_jaccard.mean, Some(0.0));
    assert_eq!(rep.tied_only_exact_bundle_jaccard.mean, Some(1.0));
    assert_eq!(rep.equivalence_bundle_jaccard().mean, Some(1.0));
    assert_eq!(rep.exact_bundles.len(), 1);
    assert!(!rep.exact_bundles[0].identifiable_single_feature);
    assert_eq!(rep.exact_bundles[0].members.len(), 4);
    assert!(
        !rep.primary_means_above_085(),
        "raw Jaccard 0.0 must keep primary_means_above_085 false"
    );

    // Also verify end-to-end through `grm::learn::eval::FoldSplit::bundle_report`.
    let make_stump = |feature: u32| Tree {
        nodes: vec![
            Node {
                value: 0.5,
                n: 64,
                n_resistant: 24,
                depth: 0,
                split: Some(Split {
                    feature,
                    absent: 1,
                    present: 2,
                    gain: 1.0,
                }),
            },
            Node {
                value: 0.0,
                n: 40,
                n_resistant: 0,
                depth: 1,
                split: None,
            },
            Node {
                value: 1.0,
                n: 24,
                n_resistant: 24,
                depth: 1,
                split: None,
            },
        ],
    };
    let split = FoldSplit {
        scheme: "twin_masking_test".into(),
        scm: (0..4u32)
            .map(|f| FoldScm {
                kind: Kind::Disjunction,
                p: 1.0,
                rules: vec![Rule {
                    feature: f,
                    presence: f < 2,
                }],
            })
            .collect(),
        cart: (0..4u32).map(make_stump).collect(),
        rf: (0..4u32)
            .map(|f| {
                vec![WeightedFeature {
                    feature: f,
                    weight: 1.0,
                }]
            })
            .collect(),
        gbt: (0..4u32)
            .map(|f| {
                vec![WeightedFeature {
                    feature: f,
                    weight: 1.0,
                }]
            })
            .collect(),
        lasso: vec![None; 4],
    };
    let split_report = split.bundle_report(&dict).unwrap();
    assert_eq!(split_report.folds, 4);
    for lb in &split_report.learners {
        if lb.learner == "lasso" {
            assert_eq!(lb.report.all_named_raw_jaccard.mean, None);
            assert_eq!(lb.report.all_named_raw_jaccard.both_empty_pairs, 6);
            continue;
        }
        assert_eq!(
            lb.report.all_named_raw_jaccard.mean,
            Some(0.0),
            "{}",
            lb.learner
        );
        assert_eq!(
            lb.report.all_named_exact_bundle_jaccard.mean,
            Some(1.0),
            "{}",
            lb.learner
        );
        assert!(
            !lb.report.exact_bundles[0].identifiable_single_feature,
            "{}",
            lb.learner
        );
    }
}

/// D3 (Adversarial bug probe): Near-tie pair disagreeing at `off_sample`.
/// Two columns agreeing on 99 of 100 samples (Hamming distance = 1, Jaccard =
/// 20/21 = 0.9524 >= 0.95) must NOT have their near-tie similarity destroyed or
/// falsely claim `identifiable_single_feature == true` merely because their one
/// differing bit sits at `off_sample`.
#[test]
fn d3_bundle_report_near_tie_disagreeing_at_off_sample() {
    let n = 100;
    let mut x = BitMatrix::with_cols(n);
    push_bits(&mut x, &Bits::from_indices(n, 1..=20)); // f0: active on 1..=20 (0 at sample 0)
    push_bits(&mut x, &Bits::from_indices(n, 0..=20)); // f1: active on 0..=20 (1 at sample 0)
    let names = vec!["f0".to_string(), "f1".to_string()];
    let fit = Bits::ones(n);

    // When off_sample = 99 (where both f0 and f1 are 0), Jaccard = 20/21 = 0.9524 >= 0.95.
    let d_99 = BundleDictionary::new(&x, &fit, &names, 99, &[0, 1], 0.95).unwrap();
    let b_99 = d_99.bundles(&[0]).unwrap().pop().unwrap();
    assert!(!b_99.identifiable_single_feature);
    assert_eq!(b_99.near_peers.len(), 1);
    assert!((b_99.near_peers[0].similarity.jaccard - 20.0 / 21.0).abs() < 1e-12);

    // When off_sample = 0 (the 1 sample out of 100 where f0 and f1 differ!), `oriented_partition`
    // flips f1 to its 79-sample complement, collapsing Jaccard from 0.9524 to 0.0 and falsely
    // declaring f0 `identifiable_single_feature == true`!
    let d_0 = BundleDictionary::new(&x, &fit, &names, 0, &[0, 1], 0.95).unwrap();
    let b_0 = d_0.bundles(&[0]).unwrap().pop().unwrap();
    assert!(
        !b_0.identifiable_single_feature && b_0.near_peers.len() == 1,
        "99%-agreeing near-twin (Jaccard 20/21 = 0.9524) must NOT become identifiable_single_feature=true when off_sample is its 1 differing sample; got {b_0:?}"
    );
}

/// D4: Two unrelated rare variants both carrying `off_sample` must NOT be grouped into a
/// near-tie bundle merely because `oriented_partition` complements both to 97%-active vectors.
#[test]
fn d4_bundle_unrelated_rare_rows_sharing_off_sample_not_grouped() {
    let n = 100;
    let mut x = BitMatrix::with_cols(n);
    // Rare variant A: active on {0, 1, 2} (3 carriers, includes off_sample = 0).
    push_bits(&mut x, &Bits::from_indices(n, [0, 1, 2]));
    // Unrelated rare variant B: active on {0, 50, 51} (3 carriers, shares ONLY off_sample = 0).
    // True direct Jaccard = 1 / 5 = 0.20 (far below every near-tie band >= 0.85).
    push_bits(&mut x, &Bits::from_indices(n, [0, 50, 51]));
    let names = vec!["rare_a".to_string(), "rare_b".to_string()];
    let fit = Bits::ones(n);

    for off_sample in [0usize, 99usize] {
        let dict = BundleDictionary::new(&x, &fit, &names, off_sample, &[0, 1], 0.95).unwrap();
        let b0 = dict.bundles(&[0]).unwrap().pop().unwrap();
        let b1 = dict.bundles(&[1]).unwrap().pop().unwrap();
        assert!(
            b0.identifiable_single_feature && b0.near_peers.is_empty(),
            "off_sample={off_sample}: unrelated rare_a must remain identifiable with 0 near peers; got {b0:?}"
        );
        assert!(
            b1.identifiable_single_feature && b1.near_peers.is_empty(),
            "off_sample={off_sample}: unrelated rare_b must remain identifiable with 0 near peers; got {b1:?}"
        );

        let rep = dict.report(&[vec![0], vec![1]]).unwrap();
        assert_eq!(rep.all_named_exact_bundle_jaccard.mean, Some(0.0));
        for bo in &rep.near_bundle_jaccard {
            assert_eq!(
                bo.overlap.mean,
                Some(0.0),
                "off_sample={off_sample}: unrelated rare variants must NOT merge at band {}",
                bo.band
            );
        }
    }
}

// ============================================================================
// GROUP E: grm::learn::tobit_mic
// ============================================================================

/// E1: Singleton (`n = 1`) quality stratum stays bounded near the pooled residual SD
/// (no blowup to 20+, no collapse to 0.01), and perfectly aliased site/lineage sets
/// `aliasing_warning`.
#[test]
fn e1_tobit_singleton_quality_stratum_and_aliasing() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xE101);
    let n = 240usize;
    let sites: Vec<usize> = (0..n).map(|i| i % 6).collect();
    let lineages: Vec<usize> = (0..n).map(|i| (i / 6) % 6).collect();
    let u_site = [-0.40, -0.25, -0.10, 0.10, 0.25, 0.40];
    let v_lin = [-0.30, -0.15, -0.05, 0.05, 0.15, 0.30];

    let mut x_fixed = Vec::with_capacity(n);
    let mut lo = Vec::with_capacity(n);
    let mut hi = Vec::with_capacity(n);
    for i in 0..n {
        let x1 = f64::from(u8::from(rng.random_bool(0.35)));
        x_fixed.push(vec![1.0, x1]);
        let y_star =
            -1.0 + 2.0 * x1 + u_site[sites[i]] + v_lin[lineages[i]] + 0.6 * std_normal(&mut rng);
        let (censor, step) = if y_star <= -3.5 {
            (Censor::AtMost, -4.0)
        } else if y_star > 4.5 {
            (Censor::Above, 4.0)
        } else {
            (Censor::Exact, y_star.round().clamp(-3.0, 4.0))
        };
        let (a, b) = tobit_mic::mic_to_interval(step, censor, false);
        lo.push(a);
        hi.push(b);
    }

    // Quality tier 1 has strictly n = 1 singleton sample; tier 0 has 239 samples.
    let mut quals = vec![0usize; n];
    quals[0] = 1;
    let mask = Bits::ones(n);

    let model =
        tobit_mic::fit_tobit_re_crossed(&x_fixed, &lo, &hi, &sites, &lineages, &quals, &mask);
    assert!(model.converged, "crossed RE Tobit must converge");
    assert!(
        model.sigma_resid_pooled.is_finite() && (0.25..=1.5).contains(&model.sigma_resid_pooled),
        "pooled residual SD should be reasonable, got {}",
        model.sigma_resid_pooled
    );
    let s_singleton = model.resid_sigma(1);
    assert!(
        s_singleton.is_finite() && (0.20..=2.5).contains(&s_singleton),
        "singleton n=1 quality tier SD must not blow up or collapse; got {s_singleton}"
    );
    assert!(
        (s_singleton - model.sigma_resid_pooled).abs() <= 0.35,
        "singleton n=1 quality tier SD ({s_singleton:.4}) must stay bounded near pooled SD ({:.4})",
        model.sigma_resid_pooled
    );
    assert!(
        model
            .sigma_resid
            .iter()
            .all(|&s| s.is_finite() && (0.20..=2.5).contains(&s)),
        "all quality tier SDs must stay bounded, got {:?}",
        model.sigma_resid
    );
    assert!(
        !model.aliasing_warning.is_set(),
        "fully crossed 6x6 site/lineage design must NOT set aliasing_warning"
    );

    // Perfectly aliased site == lineage design MUST set `aliasing_warning`.
    let quals_uniform = vec![0usize; n];
    let model_aliased =
        tobit_mic::fit_tobit_re_crossed(&x_fixed, &lo, &hi, &sites, &sites, &quals_uniform, &mask);
    assert!(
        model_aliased.aliasing_warning.is_set(),
        "perfectly aliased site == lineage design must set aliasing_warning"
    );
    assert!(model_aliased.beta.iter().all(|v| v.is_finite()));
    assert!(model_aliased.sigma_site.is_finite() && model_aliased.sigma_lineage.is_finite());
}

/// E2: Under the exact default `CrossedReConfig` used by `micplan` and `v16_arms`
/// (`collinear_ridge = false`, `fixed_ridge = 1.0`), crossed-RE Tobit must handle
/// all three collinearity regimes simultaneously:
/// 1. Harmless 99%/1% lineage marker (`katG@R463L`, true beta = 0) under strong
///    lineage shift (`v_lin = [0.6, 0.8, 0.7, -1.2]`): must not drift population predictions.
/// 2. Harmless 99%/1% lineage marker with confounded discordant perturbation (`±2.0`)
///    under moderate lineage spread (`v_lin = [0.3, 0.1, -0.2, -0.2]`): opposite-sign RE
///    cancellation guard must catch and regularize `beta[r463l]` automatically.
/// 3. Real `+4.0` single-lineage causal resistance gene (97% of Lineage 0, 0% elsewhere):
///    must preserve `beta[gene]` and lift held-out unseen-lineage carriers cleanly.
#[test]
fn e2_tobit_collinear_fixed_vs_lineage_no_drift() {
    let per_lin = 300usize;
    let n_lins = 4usize; // 0, 1, 2 = non-L4; 3 = L4
    let n = per_lin * n_lins;
    let lineages: Vec<usize> = (0..n).map(|i| i / per_lin).collect();
    let sites: Vec<usize> = (0..n).map(|i| i % 8).collect();
    let quals = vec![0usize; n];
    let u_site = [-0.35, -0.25, -0.15, -0.05, 0.05, 0.15, 0.25, 0.35];

    // Exact default used by `micplan` and `v16_arms` (`collinear_ridge: false`).
    let cfg = CrossedReConfig {
        fixed_ridge: 1.0,
        max_iters: 200,
        tol: 1e-4,
        ..CrossedReConfig::default()
    };
    assert!(!cfg.collinear_ridge);
    let mask = Bits::ones(n);

    // Case 1: Pure harmless lineage marker under strong non-L4 vs L4 lineage shift.
    // Case 2: Confounded discordant perturbation (+/-2.0) triggering opposite-sign RE cancellation.
    for (label, seed, v_lin, discordant_bump) in [
        (
            "pure_harmless_strong_lineage",
            0xE202_u64,
            [0.6, 0.8, 0.7, -1.2],
            0.0_f64,
        ),
        (
            "confounded_discordant_cancellation",
            0xE203_u64,
            [0.3, 0.1, -0.2, -0.2],
            2.0_f64,
        ),
    ] {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let v_lin_mean = v_lin.iter().sum::<f64>() / n_lins as f64;
        let mut x_fixed = Vec::with_capacity(n);
        let mut pop_true = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);

        for i in 0..n {
            let lin = lineages[i];
            let pos_in_lin = i % per_lin;
            let katg_s315t = f64::from(u8::from(rng.random_bool(0.25)));
            let discordant = pos_in_lin < 3;
            let katg_r463l = if (lin < 3) != discordant { 1.0 } else { 0.0 };
            x_fixed.push(vec![1.0, katg_s315t, katg_r463l]);
            pop_true.push(-2.0 + v_lin_mean + 3.0 * katg_s315t);

            let mut y_star = -2.0
                + 3.0 * katg_s315t
                + u_site[sites[i]]
                + v_lin[lin]
                + 0.35 * std_normal(&mut rng);
            if discordant && discordant_bump > 0.0 {
                y_star += if katg_r463l > 0.5 {
                    discordant_bump
                } else {
                    -discordant_bump
                };
            }
            let (censor, step) = if y_star <= -3.5 {
                (Censor::AtMost, -4.0)
            } else if y_star > 4.5 {
                (Censor::Above, 4.0)
            } else {
                (Censor::Exact, y_star.round().clamp(-3.0, 4.0))
            };
            let (a, b) = tobit_mic::mic_to_interval(step, censor, false);
            lo.push(a);
            hi.push(b);
        }

        let model = tobit_mic::fit_tobit_re_crossed_with_config(
            &x_fixed, &lo, &hi, &sites, &lineages, &quals, &mask, &cfg,
        );
        assert!(model.converged, "{label}: crossed-RE Tobit must converge");
        assert!(
            model.collinear_fixed_warning.is_some(),
            "{label}: expected collinear_fixed_warning for 99%/1% lineage-collinear katG@R463L"
        );

        let pop_pred = model.predict_population_mu(&x_fixed);
        let max_err = pop_pred
            .iter()
            .zip(&pop_true)
            .map(|(p, t)| (p - t).abs())
            .fold(0.0_f64, f64::max);
        let mean_err = pop_pred
            .iter()
            .zip(&pop_true)
            .map(|(p, t)| (p - t).abs())
            .sum::<f64>()
            / n as f64;
        assert!(
            max_err < 0.5 && mean_err < 0.35,
            "{label}: katG@R463L drifted predict_population_mu under default cfg: max_err={max_err:.3}, mean_err={mean_err:.3}, beta={:?}, v_lin={:?}",
            model.beta,
            model.v_lin
        );
        assert!(
            (model.beta[1] - 3.0).abs() < 0.4 && model.beta[2].abs() < 0.50,
            "{label}: expected beta[s315t]~3.0 and |beta[r463l]|<0.50 under default cfg, got beta={:?}",
            model.beta
        );
    }

    // Case 3 under the EXACT same default `cfg`: a real +4.0 resistance
    // gene concentrated in 97% of Lineage 0 (0% elsewhere) must keep its effect
    // and lift unseen-lineage carriers cleanly above baseline.
    let mut rng2 = ChaCha8Rng::seed_from_u64(0xE202_0002);
    let n2 = 500usize;
    let per_lin2 = 100usize;
    let u2 = [-0.30, -0.15, 0.0, 0.15, 0.30];
    let v2 = [0.20, -0.30, 0.10, 0.25, -0.25];
    let mut x2 = Vec::with_capacity(n2);
    let mut lo2 = Vec::with_capacity(n2);
    let mut hi2 = Vec::with_capacity(n2);
    let mut sites2 = Vec::with_capacity(n2);
    let mut lins2 = Vec::with_capacity(n2);
    for i in 0..n2 {
        let lin = i / per_lin2;
        let site = i % 5;
        let gene = if lin == 0 && (i % per_lin2) < 97 {
            1.0
        } else {
            0.0
        };
        let y = -1.0 + 4.0 * gene + u2[site] + v2[lin] + 0.5 * std_normal(&mut rng2);
        let (censor, step) = if y <= -3.5 {
            (Censor::AtMost, -3.0)
        } else if y > 4.5 {
            (Censor::Above, 4.0)
        } else {
            (Censor::Exact, y.round().clamp(-2.0, 4.0))
        };
        let (a, b) = tobit_mic::mic_to_interval(step, censor, false);
        lo2.push(a);
        hi2.push(b);
        x2.push(vec![1.0, gene]);
        sites2.push(site);
        lins2.push(lin);
    }
    let quals2 = vec![0usize; n2];
    let mask2 = Bits::ones(n2);
    let model2 = tobit_mic::fit_tobit_re_crossed_with_config(
        &x2, &lo2, &hi2, &sites2, &lins2, &quals2, &mask2, &cfg,
    );
    assert!(model2.converged, "single-lineage causal fit must converge");
    assert!(
        model2.collinear_fixed_warning.is_some(),
        "expected collinear_fixed_warning for 97% single-lineage gene"
    );
    assert!(
        model2.beta[1] > 2.5 && (model2.beta[1] - 4.0).abs() < 1.5,
        "default cfg must preserve real single-lineage causal gene; got beta={:?}",
        model2.beta
    );
    let unseen =
        model2.predict_conditional_mu(&[vec![1.0, 1.0], vec![1.0, 0.0]], &[99, 99], &[99, 99]);
    assert!(
        unseen[0] - unseen[1] > 2.5,
        "held-out unseen-lineage carrier lift {} too small",
        unseen[0] - unseen[1]
    );
}

// ============================================================================
// GROUP F: grm::mic_forensics
// ============================================================================

/// F1: Rescaled `>=320` in a 20x stratum codes `Mic { log2: 3, censor: Censor::Above }`
/// (not `4`), and right-censored `>16` at ECOFF `16` counts as true resistant in the
/// ECOFF jitter audit.
#[test]
fn f1_forensics_rescaled_ge_and_ecoff_censored_truth() {
    // Part 1: 20x VITEK-2 scale shift (`>=320` -> `>=16` -> `Mic { log2: 3, Above }`).
    let mut records = Vec::new();
    let ref_vals: [(&str, Call); 12] = [
        ("<=0.5", Call::S),
        ("<=0.5", Call::S),
        ("1", Call::S),
        ("1", Call::S),
        ("2", Call::S),
        ("2", Call::S),
        ("4", Call::R),
        ("4", Call::R),
        ("8", Call::R),
        ("8", Call::R),
        (">16", Call::R),
        (">16", Call::R),
    ];
    for (idx, &(raw, sir)) in ref_vals.iter().enumerate() {
        records.push(AuditRecord::new(
            format!("ref_{idx}"),
            "Ref",
            "BROTH MICRODILUTION",
            raw,
            Some(sir),
            Some(sir),
        ));
    }
    let shifted_vals: [(&str, Call); 12] = [
        ("<10", Call::S),
        ("<=10", Call::S),
        ("20", Call::S),
        ("20", Call::S),
        ("40", Call::S),
        ("40", Call::S),
        ("80", Call::R),
        ("80", Call::R),
        ("160", Call::R),
        ("160", Call::R),
        (">=320", Call::R),
        (">320", Call::R),
    ];
    for (idx, &(raw, sir)) in shifted_vals.iter().enumerate() {
        records.push(AuditRecord::new(
            format!("s20x_{idx}"),
            "Site20x",
            "VITEK 2",
            raw,
            Some(sir),
            Some(sir),
        ));
    }

    let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
    assert_eq!(report.scale_multipliers.len(), 1);
    assert!(
        (report.scale_multipliers[0].detected_factor - 20.0).abs() < 1e-9,
        "expected 20x scale factor, got {}",
        report.scale_multipliers[0].detected_factor
    );
    let harmonized = harmonize_mic_records(&records, &report);

    let ge_rec = harmonized
        .iter()
        .find(|h| h.original.sample_id == "s20x_10")
        .expect(">=320 record present");
    assert_eq!(ge_rec.action, HarmonizeAction::RescaledMic);
    assert_eq!(ge_rec.harmonized_val, Some(16.0));
    assert_eq!(
        ge_rec.harmonized_mic,
        Some(Mic {
            log2: 3,
            censor: Censor::Above,
        }),
        ">=320 at 20x (>=16) must code Mic {{ log2: 3, Above }} (not log2: 4)"
    );

    let gt_rec = harmonized
        .iter()
        .find(|h| h.original.sample_id == "s20x_11")
        .expect(">320 record present");
    assert_eq!(gt_rec.action, HarmonizeAction::RescaledMic);
    assert_eq!(
        gt_rec.harmonized_mic,
        Some(Mic {
            log2: 4,
            censor: Censor::Above,
        })
    );

    // Part 2: Right-censored `>16` at ECOFF 16 mg/L MUST count as true resistant.
    let mut ecoff_records = Vec::new();
    for i in 0..4 {
        for (j, raw) in ["<=1", "2", "4", "8", "16"].iter().enumerate() {
            ecoff_records.push(AuditRecord::new(
                format!("wt_{i}_{j}"),
                "Clean",
                "BROTH MICRODILUTION",
                *raw,
                Some(Call::S),
                Some(Call::S),
            ));
        }
    }
    for i in 0..5 {
        ecoff_records.push(AuditRecord::new(
            format!("above16_{i}"),
            "Clean",
            "BROTH MICRODILUTION",
            ">16",
            Some(Call::R),
            Some(Call::R),
        ));
    }
    for i in 0..3 {
        ecoff_records.push(AuditRecord::new(
            format!("exact32_{i}"),
            "Clean",
            "BROTH MICRODILUTION",
            "32",
            Some(Call::R),
            Some(Call::R),
        ));
    }
    let ecoff_cfg = AuditConfig {
        ecoff_mg_l: Some(16.0),
        sigma_lab: 0.85,
        ..Default::default()
    };
    let ecoff_rep = run_forensics_audit(&ecoff_records, None, &ecoff_cfg).unwrap();
    let ej = ecoff_rep
        .ecoff_jitter
        .expect("ecoff_jitter must be computed when ecoff_mg_l is set");
    assert_eq!(ej.n_total, 28);
    assert_eq!(
        ej.n_true_resistant, 8,
        "all 5 '>16' right-censored records + 3 exact '32' records at ECOFF 16 must count as true resistant (8 total), got {}",
        ej.n_true_resistant
    );
    assert_eq!(ej.n_true_susceptible, 20);
}

// ============================================================================
// GROUP G: Small-cluster null calibration (`grm::learn::burden_neighborhood`)
// ============================================================================

/// G1: Runs `burden_neighborhood::scan_units` across 20 random seeds with pure null `y`
/// and small clusters (`n_c = 2..3`), verifying that empirical false-discovery rate and
/// z-statistic variance stay calibrated (no 41% z-inflation).
#[test]
fn g1_null_calibration_small_clusters_across_seeds() {
    let n_size2 = 80usize;
    let n_size3 = 40usize;
    let n = n_size2 * 2 + n_size3 * 3; // 280 samples across 120 small clusters (n_c in 2..=3)
    let mut clusters = Vec::with_capacity(n);
    for c in 0..n_size2 {
        clusters.push(c as u32);
        clusters.push(c as u32);
    }
    for c in 0..n_size3 {
        let cid = (n_size2 + c) as u32;
        clusters.push(cid);
        clusters.push(cid);
        clusters.push(cid);
    }
    assert_eq!(clusters.len(), n);

    let n_units = 10usize;
    let sites_per_unit = 8usize;
    let cfg = BurdenScanConfig {
        guard: HypermutatorGuard::ClusterOnly,
        alpha: 0.05,
        ..Default::default()
    };

    let mut false_discovery_seeds = 0usize;
    let mut total_tested_units = 0usize;
    let mut nominal_p05_hits = 0usize;
    let mut sum_z2 = 0.0;

    for seed in 0x6100..0x6114u64 {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let y = bits_from_fn(n, |_| rng.random_bool(0.50));
        let mut rows: Vec<Vec<usize>> = Vec::with_capacity(n_units * sites_per_unit);
        let mut unit_of_site: Vec<u32> = Vec::with_capacity(n_units * sites_per_unit);
        for u in 0..n_units {
            for _ in 0..sites_per_unit {
                let carriers: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.05)).collect();
                rows.push(carriers);
                unit_of_site.push(u as u32);
            }
        }
        let sites = matrix_from_indices(n, &rows);
        let mask = Bits::ones(n);
        let units = collapse_lof_units(&sites, &unit_of_site, n_units, &mask, 0.5);
        let cohort = Cohort {
            resistant: &y,
            clusters: &clusters,
            mask: &mask,
        };
        let rep = scan_units(&cohort, &sites, &units, None, &cfg);
        if !rep.declared_units.is_empty() {
            false_discovery_seeds += 1;
        }
        for u in &rep.units {
            let carriers = u.carriers as usize;
            if carriers >= cfg.min_carriers
                && rep.informative_samples.saturating_sub(carriers) >= cfg.min_carriers
            {
                total_tested_units += 1;
                sum_z2 += u.z_lof * u.z_lof;
                if u.p_lof < 0.05 {
                    nominal_p05_hits += 1;
                }
            }
        }
    }

    assert!(
        total_tested_units >= 180,
        "expected >= 180 tested null units across 20 seeds, got {total_tested_units}"
    );
    let empirical_p05_rate = nominal_p05_hits as f64 / total_tested_units as f64;
    let mean_z2 = sum_z2 / total_tested_units as f64;
    assert!(
        false_discovery_seeds <= 4,
        "small-cluster (n_c=2..3) null false-discovery rate inflated: {false_discovery_seeds}/20 seeds had false calls (expected <= 4)"
    );
    assert!(
        empirical_p05_rate <= 0.10,
        "small-cluster (n_c=2..3) nominal p<0.05 rate inflated to {empirical_p05_rate:.3} ({nominal_p05_hits}/{total_tested_units})"
    );
    assert!(
        mean_z2 <= 1.30,
        "small-cluster (n_c=2..3) z_lof variance inflated: mean(z^2)={mean_z2:.3} (expected ~1.0, not ~1.7 from 41% z-inflation)"
    );
}

// ============================================================================
// GROUP E3-E4 & F2: Calibrated LOSO Tobit & mm Zone-Diameter Guard
// ============================================================================

/// E3: Under heavy (~75%) left/right censoring across 8 sites (6 training + 2 unseen test),
/// `fit_loso_calibration` leaks zero bits from test sites, prevents open-tail intercept drift,
/// enforces `sigma_eff >= 0.50`, achieves calibrated 80%/90% conformal coverage on unseen sites,
/// and produces monotone Platt S/R probabilities with high balanced accuracy.
#[test]
fn e3_calibrated_tobit_loso_prevents_heavy_censoring_drift_and_calibrates_intervals_and_sr() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xE3_CA11_B407);
    let std_norm = |rng: &mut ChaCha8Rng| -> f64 {
        let u1: f64 = rng.random_range(1e-12_f64..1.0_f64);
        let u2: f64 = rng.random_range(0.0_f64..1.0_f64);
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    };

    let n_sites = 8usize;
    let per_site = 60usize;
    let n = n_sites * per_site;
    let site_shifts = [-0.9, -0.5, -0.2, 0.2, 0.6, 0.9, -0.7, 0.8];

    let mut x_fixed = Vec::with_capacity(n);
    let mut lo = Vec::with_capacity(n);
    let mut hi = Vec::with_capacity(n);
    let mut site_ids = Vec::with_capacity(n);
    let mut lineage_ids = Vec::with_capacity(n);
    let mut quality_codes = Vec::with_capacity(n);

    for (s, &s_shift) in site_shifts.iter().enumerate() {
        for j in 0..per_site {
            let lin = j % 6;
            let lin_eff = (lin as f64 - 2.5) * 0.15;
            let has_res = if rng.random_bool(0.35) { 1.0 } else { 0.0 };
            let minor = if rng.random_bool(0.30) { 1.0 } else { 0.0 };
            let y_star =
                -0.5 + 3.6 * has_res + 0.8 * minor + s_shift + lin_eff + 0.65 * std_norm(&mut rng);
            // Plate caps at <= 0.0 (left) and >= 2.0 (right), yielding ~75% censoring.
            let (l, u) = if y_star <= 0.0 {
                (f64::NEG_INFINITY, 0.0)
            } else if y_star >= 2.0 {
                (2.0, f64::INFINITY)
            } else {
                let step = y_star.round().clamp(0.0, 2.0);
                (step - 0.5, step + 0.5)
            };
            x_fixed.push(vec![1.0, has_res, minor]);
            lo.push(l);
            hi.push(u);
            site_ids.push(s);
            lineage_ids.push(lin);
            quality_codes.push(s % 2);
        }
    }

    let train_end = 6 * per_site;
    let fit_mask = bits_from_fn(n, |i| i < train_end);
    let test_mask = bits_from_fn(n, |i| i >= train_end);

    let cfg = CalibrationConfig {
        breakpoint_log2: Some(1.0),
        ..CalibrationConfig::default()
    };
    let cal_model = tobit_mic::fit_loso_calibration(
        &x_fixed,
        &lo,
        &hi,
        &site_ids,
        &lineage_ids,
        &quality_codes,
        &fit_mask,
        &cfg,
    );

    // 1. Bit-for-bit zero test-site leakage when test bounds are violently mutated.
    let mut lo_mut = lo.clone();
    let mut hi_mut = hi.clone();
    for i in train_end..n {
        lo_mut[i] = 42.0;
        hi_mut[i] = 42.5;
    }
    let cal_model_mut = tobit_mic::fit_loso_calibration(
        &x_fixed,
        &lo_mut,
        &hi_mut,
        &site_ids,
        &lineage_ids,
        &quality_codes,
        &fit_mask,
        &cfg,
    );
    assert_eq!(
        cal_model, cal_model_mut,
        "fit_loso_calibration must ignore samples outside fit_mask bit for bit"
    );

    // 2. Verify censoring-adaptive regime activated and sigma floor is enforced.
    assert!(
        cal_model.calibration.train_censoring_fraction >= 0.60,
        "expected heavy censoring >= 0.60, got {:.3}",
        cal_model.calibration.train_censoring_fraction
    );
    assert!(
        cal_model.calibration.sigma_eff >= CALIBRATED_MIN_SIGMA_RESID - 1e-12,
        "sigma_eff {} fell below calibrated floor {}",
        cal_model.calibration.sigma_eff,
        CALIBRATED_MIN_SIGMA_RESID
    );
    assert_eq!(cal_model.calibration.n_folds, 6);

    // 3. Evaluate on the 2 completely unseen test sites.
    let preds = cal_model.predict_calibrated(&x_fixed, Some(&quality_codes));
    let y_cal: Vec<f64> = preds.iter().map(|p| p.y_cal).collect();
    let lo80: Vec<f64> = preds.iter().map(|p| p.lo80).collect();
    let hi80: Vec<f64> = preds.iter().map(|p| p.hi80).collect();
    let lo90: Vec<f64> = preds.iter().map(|p| p.lo90).collect();
    let hi90: Vec<f64> = preds.iter().map(|p| p.hi90).collect();

    let test_mae = tobit_mic::interval_mae_bounds(&y_cal, &lo, &hi, &test_mask);
    let cov80 = tobit_mic::interval_coverage_bounds(&lo80, &hi80, &lo, &hi, &test_mask);
    let cov90 = tobit_mic::interval_coverage_bounds(&lo90, &hi90, &lo, &hi, &test_mask);
    assert!(
        test_mae <= 0.75,
        "calibrated unseen-site interval MAE too high: {test_mae:.3}"
    );
    assert!(
        cov80 >= 0.72 && cov90 >= 0.82 && cov90 + 1e-12 >= cov80,
        "conformal coverage miscalibrated on unseen sites: cov80={cov80:.3}, cov90={cov90:.3}"
    );

    // 4. Verify monotone Platt S/R probabilities and strong balanced accuracy on unseen sites.
    let platt = cal_model
        .calibration
        .platt
        .as_ref()
        .expect("Platt calibration must be populated when breakpoint_log2 is set");
    assert!(
        platt.slope > 0.0,
        "Platt slope must be positive, got {}",
        platt.slope
    );
    let mut truth = Vec::new();
    let mut probs = Vec::new();
    let mut calls = Vec::new();
    for i in train_end..n {
        if lo[i] >= 1.0 - 1e-12 {
            truth.push(true);
            probs.push(preds[i].prob_r.unwrap());
            calls.push(preds[i].call_r.unwrap());
        } else if hi[i] <= 1.0 + 1e-12 {
            truth.push(false);
            probs.push(preds[i].prob_r.unwrap());
            calls.push(preds[i].call_r.unwrap());
        }
    }
    let brier = tobit_mic::brier_score(&truth, &probs);
    let ece = tobit_mic::expected_calibration_error(&truth, &probs, 5);
    let (mut tp, mut tn, mut fp, mut fn_) = (0usize, 0usize, 0usize, 0usize);
    for (&t, &c) in truth.iter().zip(&calls) {
        match (t, c) {
            (true, true) => tp += 1,
            (false, false) => tn += 1,
            (false, true) => fp += 1,
            (true, false) => fn_ += 1,
        }
    }
    let tpr = tp as f64 / (tp + fn_).max(1) as f64;
    let tnr = tn as f64 / (tn + fp).max(1) as f64;
    let ba = 0.5 * (tpr + tnr);
    assert!(
        ba >= 0.80 && brier <= 0.20 && ece <= 0.20,
        "unseen-site Platt S/R calibration poor: BA={ba:.3}, Brier={brier:.3}, ECE={ece:.3}"
    );
}

/// E4: Standalone `run_cli_spec` with `calibrated: true` populates `calibration`,
/// `calibrated_predictions`, `test_interval_mae`, `test_cov80`, and `test_cov90`,
/// round-trips through JSON, and rejects non-finite `calibration_breakpoint_log2`.
#[test]
fn e4_tobit_cli_spec_calibrated_mode_round_trips_and_validates() {
    let mut x = Vec::new();
    let mut mic_log2 = Vec::new();
    let mut censor = Vec::new();
    let mut site_ids = Vec::new();
    let mut lineage_ids = Vec::new();
    let mut fit_mask = Vec::new();
    let mut test_mask = Vec::new();

    for s in 0..5usize {
        for j in 0..20usize {
            let res = if j % 3 == 0 { 1.0 } else { 0.0 };
            x.push(vec![res]);
            if res > 0.5 {
                mic_log2.push(3.0);
                censor.push("above".to_string());
            } else {
                mic_log2.push(0.0);
                censor.push(if j % 2 == 0 { "at_most" } else { "exact" }.to_string());
            }
            site_ids.push(s);
            lineage_ids.push(j % 4);
            fit_mask.push(s < 4);
            test_mask.push(s == 4);
        }
    }

    let spec = TobitCliSpec {
        mode: "tobit-re".to_string(),
        x,
        lo: None,
        hi: None,
        mic_log2: Some(mic_log2),
        censor: Some(censor),
        point_exact: false,
        fit_mask: Some(fit_mask),
        val_mask: None,
        test_mask: Some(test_mask),
        site_ids: Some(site_ids),
        lineage_ids: Some(lineage_ids),
        quality_codes: None,
        lambda: None,
        lambdas: None,
        fixed_ridge: None,
        has_intercept: false,
        max_iters: Some(120),
        tol: Some(1e-5),
        breakpoints_log2: vec![1.5],
        fold_breakpoint_r_above: None,
        feature_names: Some(vec!["gyrA_S83L".to_string()]),
        calibrated: true,
        calibration_breakpoint_log2: Some(1.5),
    };

    let rep = tobit_mic::run_cli_spec(&spec).expect("calibrated tobit-re CLI spec must succeed");
    let re = rep.tobit_re.as_ref().expect("tobit_re report expected");
    assert!(
        re.calibration.is_some(),
        "calibration artifact must be emitted"
    );
    assert_eq!(
        re.calibrated_predictions.as_ref().map(Vec::len),
        Some(100),
        "calibrated_predictions must match sample count"
    );
    assert!(re.test_interval_mae.is_some_and(f64::is_finite));
    assert!(re.test_cov80.is_some_and(|c| (0.0..=1.0).contains(&c)));
    assert!(re.test_cov90.is_some_and(|c| (0.0..=1.0).contains(&c)));

    let json = serde_json::to_string(&rep).unwrap();
    let parsed: tobit_mic::TobitCliReport = serde_json::from_str(&json).unwrap();
    assert_eq!(parsed.tobit_re.unwrap().calibration, re.calibration);

    let mut bad_spec = spec;
    bad_spec.calibration_breakpoint_log2 = Some(f64::INFINITY);
    assert!(
        tobit_mic::run_cli_spec(&bad_spec).is_err(),
        "non-finite calibration_breakpoint_log2 must be rejected"
    );
}

/// F2: Millimeter zone-diameter contamination guard isolates all 3 real-world
/// contamination shapes (explicit Disk diffusion, mislabeled Broth with inverted
/// R/S polarity, and unlabeled Agar tight non-MIC integers) while sparing clean
/// high-MIC power-of-2 broth microdilution and Etest half-step plates, and strips
/// every sample ID in redacted aggregate output.
#[test]
fn f2_zone_diameter_contamination_guard_quarantines_mislabeled_mm_zones_without_harming_high_mic_broth()
 {
    let mut records = Vec::new();

    // 1. Clean high-MIC power-of-2 broth microdilution (all in [8, 64] mg/L, 0% < 1.0).
    for (i, &v) in [8.0, 16.0, 32.0, 64.0].iter().cycle().take(24).enumerate() {
        let call = if v >= 32.0 { Call::R } else { Call::S };
        records.push(AuditRecord::new(
            format!("CLEAN_BROTH_{i:02}"),
            "CleanBrothHighMic",
            "BROTH MICRODILUTION",
            v.to_string(),
            Some(call),
            Some(call),
        ));
    }

    // 2. Clean Etest gradient strip using standard half-step integers {6, 8, 12, 16, 24, 32, 48}.
    for (i, &v) in [6.0, 8.0, 12.0, 16.0, 24.0, 32.0, 48.0]
        .iter()
        .cycle()
        .take(28)
        .enumerate()
    {
        let call = if v >= 24.0 { Call::R } else { Call::S };
        records.push(AuditRecord::new(
            format!("CLEAN_ETEST_{i:02}"),
            "CleanEtestHalfStep",
            "ETEST",
            v.to_string(),
            Some(call),
            Some(call),
        ));
    }

    // 3. Explicit Disk diffusion rows stored in mg/L (mimicking PMID 38219757).
    for (i, &mm) in [6, 15, 22, 24, 26, 28, 30, 32]
        .iter()
        .cycle()
        .take(24)
        .enumerate()
    {
        let call = if mm <= 22 { Call::R } else { Call::S };
        records.push(AuditRecord::new(
            format!("CORRUPT_DISK_{i:02}"),
            "CorruptDiskStudy",
            "Disk diffusion",
            mm.to_string(),
            Some(call),
            Some(call),
        ));
    }

    // 4. Mislabeled Broth microdilution with inverted resistance polarity (R <= 14 mm, S >= 26 mm).
    for (i, &mm) in [6, 10, 11, 13, 14, 26, 28, 29, 31, 34]
        .iter()
        .cycle()
        .take(20)
        .enumerate()
    {
        let call = if mm <= 14 { Call::R } else { Call::S };
        records.push(AuditRecord::new(
            format!("CORRUPT_BROTH_{i:02}"),
            "CorruptBrothInverted",
            "BROTH MICRODILUTION",
            mm.to_string(),
            Some(call),
            Some(call),
        ));
    }

    // 5. Unlabeled Agar dilution with tight non-MIC-grid integer band (no SIR labels).
    for (i, &mm) in [13, 19, 23, 27].iter().cycle().take(16).enumerate() {
        records.push(AuditRecord::new(
            format!("CORRUPT_AGAR_{i:02}"),
            "CorruptAgarUnlabeled",
            "AGAR DILUTION",
            mm.to_string(),
            None,
            None,
        ));
    }

    let suspects = detect_zone_diameter_contamination(&records);
    let suspect_groups: BTreeSet<&str> = suspects.iter().map(|s| s.group.as_str()).collect();
    assert_eq!(
        suspect_groups,
        BTreeSet::from([
            "CorruptDiskStudy",
            "CorruptBrothInverted",
            "CorruptAgarUnlabeled",
        ]),
        "unexpected suspect groups: {suspects:#?}"
    );

    let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
    assert_eq!(report.summary.zone_diameter_suspect_groups, 3);
    assert_eq!(report.summary.zone_diameter_suspect_records, 60);

    let harmonized = harmonize_mic_records(&records, &report);
    for h in &harmonized {
        if h.original.group.starts_with("Clean") {
            assert_eq!(
                h.action,
                HarmonizeAction::Unchanged,
                "clean group {} was falsely quarantined",
                h.original.group
            );
        } else {
            assert_eq!(
                h.action,
                HarmonizeAction::QuarantinedDiscZone,
                "corrupt group {} was not quarantined",
                h.original.group
            );
            assert!(h.harmonized_val.is_none());
        }
    }

    let redacted = report.redacted_aggregate(5);
    let redacted_json = serde_json::to_string(&redacted).unwrap();
    for rec in &records {
        assert!(
            !redacted_json.contains(&rec.sample_id),
            "sample ID {} leaked into redacted forensics JSON",
            rec.sample_id
        );
    }
}

/// E5: `grm tobit` (`both` mode with calibration) emits verifiable per-isolate
/// additive well breakdowns summing exactly to `mu_population`, `mu_conditional`,
/// and `y_final`, computes finite censoring-aware `residual_z`, and preserves
/// unclamped `y_unclamped` ordering even when `y_cal` hits the plate ceiling.
#[test]
fn e5_tobit_isolate_breakdowns_exact_additive_sum_and_unclamped_rank() {
    let n = 100usize;
    let mut x = Vec::with_capacity(n);
    let mut mic = Vec::with_capacity(n);
    let mut censor = Vec::with_capacity(n);
    let mut site_ids = Vec::with_capacity(n);
    let mut lineage_ids = Vec::with_capacity(n);
    let mut fit_mask = vec![false; n];
    let mut test_mask = vec![false; n];

    for i in 0..n {
        let site = i / 20;
        let lin = i % 5;
        let g1 = if i % 2 == 0 { 1.0 } else { 0.0 };
        let g2 = if i % 4 == 0 { 1.0 } else { 0.0 };
        let site_shift = (site as f64 - 2.0) * 0.4;
        // Inject a true high-MIC outlier at test sample 99 to verify residual_z > +2.0.
        let mut y = -0.5 + 2.5 * g1 + 2.0 * g2 + site_shift;
        if i == 99 {
            y += 4.5;
        }
        x.push(vec![g1, g2]);
        if y >= 3.0 {
            mic.push(3.0);
            censor.push("above".to_string());
        } else {
            mic.push(y);
            censor.push("exact".to_string());
        }
        site_ids.push(site);
        lineage_ids.push(lin);
        if site < 4 {
            fit_mask[i] = true;
        } else {
            test_mask[i] = true;
        }
    }

    let spec = tobit_mic::TobitCliSpec {
        mode: "both".to_string(),
        x,
        lo: None,
        hi: None,
        mic_log2: Some(mic),
        censor: Some(censor),
        point_exact: false,
        fit_mask: Some(fit_mask),
        val_mask: None,
        test_mask: Some(test_mask),
        site_ids: Some(site_ids),
        lineage_ids: Some(lineage_ids),
        quality_codes: None,
        lambda: Some(1e-2),
        lambdas: None,
        fixed_ridge: None,
        has_intercept: false,
        max_iters: Some(120),
        tol: Some(1e-5),
        breakpoints_log2: vec![1.5],
        fold_breakpoint_r_above: None,
        feature_names: Some(vec!["gyrA_S83L".to_string(), "parC_S80I".to_string()]),
        calibrated: true,
        calibration_breakpoint_log2: Some(1.5),
    };

    let rep = tobit_mic::run_cli_spec(&spec).expect("both mode with calibration must succeed");
    let l2 = rep.tobit.as_ref().expect("L2 report expected");
    let re = rep.tobit_re.as_ref().expect("RE report expected");
    assert_eq!(l2.isolate_breakdowns.len(), n);
    assert_eq!(re.isolate_breakdowns.len(), n);

    for (i, b) in l2.isolate_breakdowns.iter().enumerate() {
        assert_eq!(b.sample_index, i);
        let sum_feats: f64 = b.feature_effects.iter().map(|e| e.contribution).sum();
        assert!(
            ((b.baseline + sum_feats) - b.mu_population).abs() <= 1e-10,
            "L2 breakdown failed additive sum on sample {i}"
        );
        assert!(b.reconstruction_error <= 1e-10);
    }

    for (i, b) in re.isolate_breakdowns.iter().enumerate() {
        assert_eq!(b.sample_index, i);
        let sum_feats: f64 = b.feature_effects.iter().map(|e| e.contribution).sum();
        assert!(
            ((b.baseline + sum_feats) - b.mu_population).abs() <= 1e-10,
            "RE breakdown failed additive sum on sample {i}"
        );
        assert!(
            ((b.mu_population + b.lab_site_offset + b.lineage_offset) - b.mu_conditional).abs()
                <= 1e-10
        );
        let y_lin = b.y_unclamped.expect("calibrated RE must emit y_unclamped");
        let aff = b
            .calibration_affine_delta
            .expect("calibrated RE must emit calibration_affine_delta");
        let clmp = b
            .plate_clamp_delta
            .expect("calibrated RE must emit plate_clamp_delta");
        assert!(((b.mu_population + aff) - y_lin).abs() <= 1e-10);
        assert!(((y_lin + clmp) - b.y_final).abs() <= 1e-10);
        if let Some(top) = b.feature_effects.first() {
            let cf = b
                .top_counterfactual_drops
                .first()
                .expect("active feature must emit counterfactual drop");
            assert_eq!(cf.feature_index, top.feature_index);
            assert!((cf.delta_mic + top.contribution).abs() <= 1e-10);
            assert!(((b.mu_population + cf.delta_mic) - cf.mu_without_feature).abs() <= 1e-10);
        }
        assert!(b.residual_z.is_some_and(f64::is_finite));
    }

    // Outlier test sample 99 (unseen site 4, zero genes, +4.5 well shock) must flag positive residual_z.
    let z99 = re.isolate_breakdowns[99].residual_z.unwrap();
    assert!(
        z99 > 1.0,
        "planted high-MIC outlier sample 99 must have positive residual_z, got {z99}"
    );
    assert!(!re.isolate_breakdowns[99].site_seen_in_train);
    assert!(re.isolate_breakdowns[0].site_seen_in_train);

    // Unclamped score strictly orders double-mutant (sample 80: g1=1,g2=1) above single-mutant (sample 82: g1=1,g2=0).
    let y_lin_double = re.isolate_breakdowns[80].y_unclamped.unwrap();
    let y_lin_single = re.isolate_breakdowns[82].y_unclamped.unwrap();
    assert!(
        y_lin_double > y_lin_single,
        "y_unclamped must strictly separate double-mutant ({y_lin_double}) > single-mutant ({y_lin_single})"
    );

    let json = serde_json::to_string(&rep).unwrap();
    let parsed: tobit_mic::TobitCliReport = serde_json::from_str(&json).unwrap();
    assert_eq!(
        parsed.tobit_re.unwrap().isolate_breakdowns,
        re.isolate_breakdowns
    );
}
