//! Planted-fault leakage and invariant tests for nested selective calling
//! (`grm::learn::selective`).

use grm::bits::{BitMatrix, Bits};
use grm::bvbrc::GenomeRecord;
use grm::cluster::Lineages;
use grm::curate::{Call, DatasetSpec, Phenotype};
use grm::fasta::SeqStats;
use grm::intervals::{self, ALPHA};
use grm::layout::Layout;
use grm::learn::eval::{EvalConfig, Role, evaluate, evaluate_assigned};
use grm::learn::fold_masks;
use grm::learn::gbt::GbtParams;
use grm::learn::selective::{
    AbstainReason, COVERAGE_LADDER, CallTally, ConformalThresholds, CoverageThresholds,
    DistanceMatrix, FORMAT, FoldCalibration, JointModelParams, LoadedDistances, MASH_DISTANCE_CAP,
    POLICIES, PRIMARY_COVERAGE, SPARSE_DENOMINATOR_MIN, SelectiveResult, blind_confidence,
    cohort_sketch_inputs_sha256, collect_inner_oof, evaluate_split, inner_nearest_distances,
    outer_nearest_distances, retention_count, select_matched_coverage, strip_seconds_sha256,
    write_sketches_bin,
};
use grm::learn::tree::ForestParams;
use grm::matrix::{FeatureMatrix, MatrixSummary};
use grm::species::{self, CountSummary, Counted, Structure};
use grm::species_check::{self, GenomeSketch};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::process::Command;

/// SYNTHETIC cohort: 150 genomes in 30 lineages of 5, a third resistant,
/// informative + noisy features, and a symmetric pairwise Mash distance matrix
/// where within-lineage distances are small (~0.004) and between-lineage
/// distances vary smoothly across [0.02, 0.14].
fn synthetic_cohort() -> (BitMatrix, Bits, Vec<u32>, DistanceMatrix) {
    let n = 150;
    let y = Bits::from_indices(n, (0..n).filter(|i| i % 3 == 0));
    let groups: Vec<u32> = (0..n as u32).map(|i| i / 5).collect();
    let mut rng = ChaCha8Rng::seed_from_u64(20261127);
    let mut x = BitMatrix::with_cols(n);
    for f in 0..10 {
        let present: Vec<usize> = (0..n)
            .filter(|&i| {
                if f < 3 {
                    let flip = if groups[i] >= 24 { 0.30 } else { 0.12 };
                    y.contains(i) != rng.random_bool(flip)
                } else {
                    rng.random_bool(0.4)
                }
            })
            .collect();
        x.push_row(Bits::from_indices(n, present).words());
    }
    let mut values = vec![0.0f32; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = if groups[i] == groups[j] {
                0.002 + 0.0005 * ((i + j) % 5) as f32
            } else {
                let gi = groups[i] as f32;
                let gj = groups[j] as f32;
                let gap = (gi - gj).abs() / 30.0;
                0.015 + 0.12 * gap + 0.001 * ((i * 7 + j * 13) % 11) as f32
            };
            values[i * n + j] = d;
            values[j * n + i] = d;
        }
    }
    let dist = DistanceMatrix::from_dense(n, species_check::K, species_check::SKETCH, values)
        .expect("dense matrix");
    (x, y, groups, dist)
}

fn fast_cfg() -> EvalConfig {
    EvalConfig {
        folds: 3,
        inner_folds: 2,
        forest: ForestParams {
            n_trees: 8,
            ..Default::default()
        },
        gbt: GbtParams {
            rounds: 8,
            ..Default::default()
        },
        screened_features: 8,
        lasso_lambdas: 5,
        ..Default::default()
    }
}

fn assert_opt_f64_bits_eq(a: Option<f64>, b: Option<f64>, ctx: &str) {
    match (a, b) {
        (None, None) => {}
        (Some(x), Some(y)) => assert_eq!(
            x.to_bits(),
            y.to_bits(),
            "{ctx}: float bits differ ({x} vs {y})"
        ),
        _ => panic!("{ctx}: option mismatch ({a:?} vs {b:?})"),
    }
}

fn assert_calibration_bit_identical(a: &FoldCalibration, b: &FoldCalibration, ctx: &str) {
    assert_eq!(a.fold, b.fold, "{ctx}: fold");
    assert_eq!(
        (
            a.train_n,
            a.train_r,
            a.train_s,
            a.inner_folds_run,
            a.inner_null_fits
        ),
        (
            b.train_n,
            b.train_r,
            b.train_s,
            b.inner_folds_run,
            b.inner_null_fits
        ),
        "{ctx}: train counts"
    );
    assert_eq!(a.inner_grouping, b.inner_grouping, "{ctx}: inner grouping");
    assert_eq!(
        a.inner_unavailable_reason, b.inner_unavailable_reason,
        "{ctx}: inner reason"
    );
    assert_eq!(
        a.thresholds.len(),
        b.thresholds.len(),
        "{ctx}: thresholds len"
    );
    for (ta, tb) in a.thresholds.iter().zip(&b.thresholds) {
        let CoverageThresholds {
            target_coverage: ca,
            tau_blind: ba,
            t_lo: la,
            t_hi: ha,
            tau_margin: ma,
            tau_distance: da,
            tau_joint: ja,
        } = ta;
        let CoverageThresholds {
            target_coverage: cb,
            tau_blind: bb,
            t_lo: lb,
            t_hi: hb,
            tau_margin: mb,
            tau_distance: db,
            tau_joint: jb,
        } = tb;
        assert_eq!(ca.to_bits(), cb.to_bits(), "{ctx}: target_coverage");
        assert_eq!(ba.to_bits(), bb.to_bits(), "{ctx} c={ca}: tau_blind");
        assert_eq!(la.to_bits(), lb.to_bits(), "{ctx} c={ca}: t_lo");
        assert_eq!(ha.to_bits(), hb.to_bits(), "{ctx} c={ca}: t_hi");
        assert_eq!(ma.to_bits(), mb.to_bits(), "{ctx} c={ca}: tau_margin");
        assert_opt_f64_bits_eq(*da, *db, &format!("{ctx} c={ca}: tau_distance"));
        assert_opt_f64_bits_eq(*ja, *jb, &format!("{ctx} c={ca}: tau_joint"));
    }
    assert_eq!(a.conformal.len(), b.conformal.len(), "{ctx}: conformal len");
    for (ca, cb) in a.conformal.iter().zip(&b.conformal) {
        let ConformalThresholds {
            alpha: aa,
            q_r: qra,
            q_s: qsa,
            t_lo: loa,
            t_hi: hia,
        } = ca;
        let ConformalThresholds {
            alpha: ab,
            q_r: qrb,
            q_s: qsb,
            t_lo: lob,
            t_hi: hib,
        } = cb;
        assert_eq!(aa.to_bits(), ab.to_bits(), "{ctx}: alpha");
        assert_opt_f64_bits_eq(*qra, *qrb, &format!("{ctx} alpha={aa}: q_r"));
        assert_opt_f64_bits_eq(*qsa, *qsb, &format!("{ctx} alpha={aa}: q_s"));
        assert_opt_f64_bits_eq(*loa, *lob, &format!("{ctx} alpha={aa}: conformal t_lo"));
        assert_opt_f64_bits_eq(*hia, *hib, &format!("{ctx} alpha={aa}: conformal t_hi"));
    }
    match (&a.joint_model, &b.joint_model) {
        (None, None) => {}
        (Some(ja), Some(jb)) => {
            let JointModelParams {
                intercept: i1,
                weight_margin: wm1,
                weight_distance: wd1,
                mean_margin: mm1,
                sd_margin: sm1,
                mean_distance: md1,
                sd_distance: sd1,
                l2_lambda: l1,
                fallback_equal_weights: fb1,
            } = ja;
            let JointModelParams {
                intercept: i2,
                weight_margin: wm2,
                weight_distance: wd2,
                mean_margin: mm2,
                sd_margin: sm2,
                mean_distance: md2,
                sd_distance: sd2,
                l2_lambda: l2,
                fallback_equal_weights: fb2,
            } = jb;
            assert_eq!(i1.to_bits(), i2.to_bits(), "{ctx}: joint intercept");
            assert_eq!(wm1.to_bits(), wm2.to_bits(), "{ctx}: joint weight_margin");
            assert_eq!(wd1.to_bits(), wd2.to_bits(), "{ctx}: joint weight_distance");
            assert_eq!(mm1.to_bits(), mm2.to_bits(), "{ctx}: joint mean_margin");
            assert_eq!(sm1.to_bits(), sm2.to_bits(), "{ctx}: joint sd_margin");
            assert_eq!(md1.to_bits(), md2.to_bits(), "{ctx}: joint mean_distance");
            assert_eq!(sd1.to_bits(), sd2.to_bits(), "{ctx}: joint sd_distance");
            assert_eq!(l1.to_bits(), l2.to_bits(), "{ctx}: joint l2_lambda");
            assert_eq!(fb1, fb2, "{ctx}: joint fallback_equal_weights");
        }
        _ => panic!("{ctx}: joint_model presence differs"),
    }
}

/// CRITICAL TEST 1:
/// Mutate outer test labels `y[E_f]` and outer test distances `D[E_f, *]` (and
/// `D[*, E_f]`) and assert every inner-calibrated threshold (`t_lo`, `t_hi`,
/// `tau_d`, `tau_joint`, `tau_blind`, Mondrian conformal quantiles) and joint
/// risk-model parameter is bit-for-bit identical across all learners on drawn
/// (`random`, `lineage`) and supplied (`study-whole`) splits.
#[test]
fn critical_leakage_mutating_outer_test_labels_and_distances_preserves_calibration_bit_for_bit() {
    let (x, y, groups, dist) = synthetic_cohort();
    let cfg = fast_cfg();
    let out = evaluate("synth__drug", &x, &y, &groups, &[], 3, None, &cfg).unwrap();
    let loaded = LoadedDistances::from_matrix(dist.clone(), "synthetic");
    let n = x.cols;
    let all: Vec<usize> = (0..n).collect();

    // 1A: Drawn splits (`random` and `lineage`).
    for split in &out.splits {
        assert!(split.unavailable_reason.is_none());
        let trains: Vec<Bits> = fold_masks(&split.test_fold, split.folds)
            .into_iter()
            .map(|(tr, _)| tr)
            .collect();
        let baseline = evaluate_split(
            "synth__drug",
            "synth",
            "drug",
            &split.scheme,
            &x,
            &y,
            &groups,
            &[],
            &trains,
            &all,
            &split.test_fold,
            &split.learners,
            None,
            None,
            3,
            &cfg,
            &loaded,
        )
        .unwrap();

        // For each outer fold f, mutate ONLY outer test fold E_f (labels AND distances AND features).
        for f in 0..split.folds {
            let mut y_mut = y.clone();
            let mut d_mut = dist.clone();
            let mut x_mut = BitMatrix::with_cols(n);
            let in_test = |i: usize| split.test_fold[i] == f;
            for r in 0..x.rows {
                let row = (0..n).filter(|&c| x.get(r, c) != in_test(c));
                x_mut.push_row(Bits::from_indices(n, row).words());
            }
            for u in 0..n {
                if in_test(u) {
                    if y.contains(u) {
                        y_mut = y_mut.and_not(&Bits::from_indices(n, [u]));
                    } else {
                        y_mut.insert(u);
                    }
                    // Overwrite every distance involving u with extreme adversarial values.
                    for j in 0..n {
                        if j != u {
                            d_mut.set(u, j, 0.999);
                            d_mut.set(j, u, 0.999);
                        }
                    }
                }
            }
            let loaded_mut = LoadedDistances::from_matrix(d_mut, "synthetic");
            let mutated = evaluate_split(
                "synth__drug",
                "synth",
                "drug",
                &split.scheme,
                &x_mut,
                &y_mut,
                &groups,
                &[],
                &trains,
                &all,
                &split.test_fold,
                &split.learners,
                None,
                None,
                3,
                &cfg,
                &loaded_mut,
            )
            .unwrap();

            for (la, lb) in baseline.learners.iter().zip(&mutated.learners) {
                assert_eq!(la.learner, lb.learner);
                assert_calibration_bit_identical(
                    &la.calibrations[f],
                    &lb.calibrations[f],
                    &format!("scheme={} learner={} fold={f}", split.scheme, la.learner),
                );
            }
        }
    }

    // 1B: Supplied fold-file split (`study-whole`) with `Role::Unused` samples too.
    let roles: Vec<Role> = groups
        .iter()
        .map(|&g| {
            if g >= 27 {
                Role::Unused
            } else {
                Role::Test((g % 3) as usize)
            }
        })
        .collect();
    let assigned = evaluate_assigned(
        "synth__drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &roles,
        3,
        &cfg,
    )
    .unwrap();
    let trains: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    matches!(roles[i], Role::Test(g) if g != f) || roles[i] == Role::Train
                }),
            )
        })
        .collect();
    let base_study = evaluate_split(
        "synth__drug",
        "synth",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &assigned.tested,
        &assigned.result.test_fold,
        &assigned.result.learners,
        None,
        Some("0".repeat(64)),
        assigned.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();

    // Mutate fold 0's test samples AND all Unused samples in labels, features, and distances.
    let mut y_mut = y.clone();
    let mut d_mut = dist.clone();
    let mut x_mut = BitMatrix::with_cols(n);
    let outside_t0 = |i: usize| !trains[0].contains(i);
    for r in 0..x.rows {
        let row = (0..n).filter(|&c| x.get(r, c) != outside_t0(c));
        x_mut.push_row(Bits::from_indices(n, row).words());
    }
    for u in 0..n {
        if outside_t0(u) {
            if y.contains(u) {
                y_mut = y_mut.and_not(&Bits::from_indices(n, [u]));
            } else {
                y_mut.insert(u);
            }
            for j in 0..n {
                if j != u {
                    d_mut.set(u, j, 0.888);
                    d_mut.set(j, u, 0.888);
                }
            }
        }
    }
    let loaded_mut = LoadedDistances::from_matrix(d_mut, "synthetic");
    let mut_study = evaluate_split(
        "synth__drug",
        "synth",
        "drug",
        "study-whole",
        &x_mut,
        &y_mut,
        &groups,
        &[],
        &trains,
        &assigned.tested,
        &assigned.result.test_fold,
        &assigned.result.learners,
        None,
        Some("0".repeat(64)),
        assigned.min_support,
        &cfg,
        &loaded_mut,
    )
    .unwrap();
    for (la, lb) in base_study.learners.iter().zip(&mut_study.learners) {
        assert_calibration_bit_identical(
            &la.calibrations[0],
            &lb.calibrations[0],
            &format!("study-whole learner={} fold=0", la.learner),
        );
    }

    // Sanity check (negative control): mutating training distances inside T_0 MUST move tau_distance.
    let mut d_train_mut = dist;
    for i in trains[0].iter_ones() {
        for j in trains[0].iter_ones() {
            if i != j {
                d_train_mut.set(i, j, (d_train_mut.get(i, j) * 2.0).min(0.95));
            }
        }
    }
    let loaded_train_mut = LoadedDistances::from_matrix(d_train_mut, "synthetic");
    let train_mut_study = evaluate_split(
        "synth__drug",
        "synth",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &assigned.tested,
        &assigned.result.test_fold,
        &assigned.result.learners,
        None,
        Some("0".repeat(64)),
        assigned.min_support,
        &cfg,
        &loaded_train_mut,
    )
    .unwrap();
    let d0_before = base_study.learners[0].calibrations[0].thresholds[3]
        .tau_distance
        .unwrap();
    let d0_after = train_mut_study.learners[0].calibrations[0].thresholds[3]
        .tau_distance
        .unwrap();
    assert_ne!(
        d0_before.to_bits(),
        d0_after.to_bits(),
        "mutating training distances should change calibrated tau_distance"
    );
}

/// CRITICAL TEST 2:
/// Verify exact `floor(c * n)` retention count on every outer fold in
/// `matched_coverage` mode across the full `COVERAGE_LADDER`, under tied scores
/// (including binary `scm` scores and completely constant tied scores), with
/// zero dependence on outer test labels.
#[test]
fn critical_matched_coverage_retains_exact_floor_c_n_under_ties_and_label_flips() {
    let (x, y, groups, dist) = synthetic_cohort();
    let cfg = fast_cfg();
    let out = evaluate("synth__drug", &x, &y, &groups, &[], 3, None, &cfg).unwrap();
    let loaded = LoadedDistances::from_matrix(dist, "synthetic");
    let n = x.cols;
    let all: Vec<usize> = (0..n).collect();

    for split in &out.splits {
        let trains: Vec<Bits> = fold_masks(&split.test_fold, split.folds)
            .into_iter()
            .map(|(tr, _)| tr)
            .collect();
        let res = evaluate_split(
            "synth__drug",
            "synth",
            "drug",
            &split.scheme,
            &x,
            &y,
            &groups,
            &[],
            &trains,
            &all,
            &split.test_fold,
            &split.learners,
            None,
            None,
            3,
            &cfg,
            &loaded,
        )
        .unwrap();

        // Check every learner (including binary-output `scm`), every policy, every coverage rung.
        for learner in &res.learners {
            for policy in &learner.policies {
                assert!(
                    policy.available,
                    "{} {} {} unavailable: {:?}",
                    split.scheme, learner.learner, policy.policy, policy.unavailable_reason
                );
                assert_eq!(policy.matched_coverage.len(), COVERAGE_LADDER.len());
                for (ci, pt) in policy.matched_coverage.iter().enumerate() {
                    let c = COVERAGE_LADDER[ci];
                    assert_eq!(pt.target_coverage, c);
                    assert_eq!(pt.folds.len(), split.folds);
                    let mut sum_called = 0usize;
                    let mut sum_n = 0usize;
                    for fold in &pt.folds {
                        let want = retention_count(c, fold.n);
                        assert_eq!(
                            fold.called,
                            want,
                            "scheme={} learner={} policy={} c={c} fold={}: got {} != floor({c} * {}) = {want}",
                            split.scheme,
                            learner.learner,
                            policy.policy,
                            fold.fold,
                            fold.called,
                            fold.n
                        );
                        assert_eq!(fold.called, fold.called_r + fold.called_s);
                        assert_eq!(fold.called_r, fold.tp + fold.fn_);
                        assert_eq!(fold.called_s, fold.tn + fold.fp);
                        assert_eq!(
                            fold.abstain_r + fold.abstain_s,
                            fold.abstain_reasons.total()
                        );
                        sum_called += fold.called;
                        sum_n += fold.n;
                    }
                    assert_eq!(pt.accounting.called, sum_called);
                    assert_eq!(pt.accounting.n, sum_n);
                }
            }
        }
    }

    // Direct tie & label-independence stress test on awkward fold sizes (including n=140 at c=0.95).
    for fold_n in [17usize, 23, 37, 140] {
        // Every score completely tied at 0.5 (binary SCM-style tie).
        let tied: Vec<(usize, f64)> = (0..fold_n).map(|pos| (pos, 0.5)).collect();
        for &c in &COVERAGE_LADDER {
            let kept_a = select_matched_coverage(&tied, c, 42, "lineage", 1);
            let kept_b = select_matched_coverage(&tied, c, 42, "lineage", 1);
            assert_eq!(kept_a, kept_b, "tie-breaking must be deterministic");
            let count = kept_a.iter().filter(|&&k| k).count();
            assert_eq!(
                count,
                retention_count(c, fold_n),
                "n={fold_n} c={c}: exact floor count failed"
            );
        }
    }

    // Label-flip invariance on outer fold 0 in evaluate_split:
    // Flipping every truth label in E_0 keeps the exact same samples selected in
    // matched_coverage, so called_r and called_s swap identically!
    let lineage = out.splits.iter().find(|s| s.scheme == "lineage").unwrap();
    let trains: Vec<Bits> = fold_masks(&lineage.test_fold, lineage.folds)
        .into_iter()
        .map(|(tr, _)| tr)
        .collect();
    let mut y_flip = y.clone();
    for i in 0..n {
        if lineage.test_fold[i] == 0 {
            if y.contains(i) {
                y_flip = y_flip.and_not(&Bits::from_indices(n, [i]));
            } else {
                y_flip.insert(i);
            }
        }
    }
    let res_orig = evaluate_split(
        "synth__drug",
        "synth",
        "drug",
        "lineage",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &all,
        &lineage.test_fold,
        &lineage.learners,
        None,
        None,
        3,
        &cfg,
        &loaded,
    )
    .unwrap();
    let res_flip = evaluate_split(
        "synth__drug",
        "synth",
        "drug",
        "lineage",
        &x,
        &y_flip,
        &groups,
        &[],
        &trains,
        &all,
        &lineage.test_fold,
        &lineage.learners,
        None,
        None,
        3,
        &cfg,
        &loaded,
    )
    .unwrap();
    for (la, lb) in res_orig.learners.iter().zip(&res_flip.learners) {
        for (pa, pb) in la.policies.iter().zip(&lb.policies) {
            for (ca, cb) in pa.matched_coverage.iter().zip(&pb.matched_coverage) {
                let fa = &ca.folds[0];
                let fb = &cb.folds[0];
                assert_eq!(fa.called, fb.called);
                assert_eq!(
                    fa.called_r, fb.called_s,
                    "{} {} c={}: flipping y[E_0] changed retained sample set",
                    la.learner, pa.policy, ca.target_coverage
                );
                assert_eq!(
                    fa.called_s, fb.called_r,
                    "{} {} c={}: flipping y[E_0] changed retained sample set",
                    la.learner, pa.policy, ca.target_coverage
                );
            }
        }
    }
}

/// CRITICAL TEST 3:
/// Verify `coverage_r`, `coverage_s`, `vme_called`, `vme_all`, `me_called`,
/// `me_all`, `npv`, `for_s`, `ppv`, `balanced_accuracy_called`, per-100
/// accounting, sparse-denominator threshold (25), Clopper-Pearson
/// 95% CIs, and `conformal_both` vs `conformal_empty` math against exact
/// hand-computed reference cases.
#[test]
fn critical_accounting_and_conformal_math_matches_hand_computed_reference() {
    // Reference case 1: non-sparse counts (n_r = 40, n_s = 50, called_r = 32, called_s = 40).
    let mut tally = CallTally::default();
    for _ in 0..28 {
        tally.record_call(true, true); // TP = 28
    }
    for _ in 0..4 {
        tally.record_call(true, false); // FN = 4
    }
    for _ in 0..8 {
        tally.record_abstain(true, AbstainReason::UncertainScore); // abstain_r = 8
    }
    for _ in 0..35 {
        tally.record_call(false, false); // TN = 35
    }
    for _ in 0..5 {
        tally.record_call(false, true); // FP = 5
    }
    for _ in 0..6 {
        tally.record_abstain(false, AbstainReason::UncertainScore);
    }
    for _ in 0..4 {
        tally.record_abstain(false, AbstainReason::OodMashDistance);
    }
    let acc = tally.finish(false);

    assert_eq!((acc.n, acc.n_r, acc.n_s), (90, 40, 50));
    assert_eq!((acc.called, acc.called_r, acc.called_s), (72, 32, 40));
    assert_eq!((acc.abstain_r, acc.abstain_s), (8, 10));
    assert_eq!((acc.tp, acc.fp, acc.tn, acc.fn_), (28, 5, 35, 4));
    assert_eq!(acc.abstain_reasons.uncertain_score, 14);
    assert_eq!(acc.abstain_reasons.ood_mash_distance, 4);
    assert_eq!(acc.abstain_reasons.total(), 18);
    assert!(!acc.sparse_denominator);
    assert!(!acc.sparse_denominator_r);
    assert!(!acc.sparse_denominator_s);
    assert!(acc.set_true_label_coverage.is_none());

    assert!((acc.coverage.unwrap() - 72.0 / 90.0).abs() < 1e-12);
    assert!((acc.coverage_r.unwrap() - 32.0 / 40.0).abs() < 1e-12);
    assert!((acc.coverage_s.unwrap() - 40.0 / 50.0).abs() < 1e-12);
    assert!((acc.vme_called.rate.unwrap() - 4.0 / 32.0).abs() < 1e-12);
    assert!((acc.vme_all.rate.unwrap() - 4.0 / 40.0).abs() < 1e-12);
    assert!((acc.me_called.rate.unwrap() - 5.0 / 40.0).abs() < 1e-12);
    assert!((acc.me_all.rate.unwrap() - 5.0 / 50.0).abs() < 1e-12);
    assert!((acc.npv.rate.unwrap() - 35.0 / 39.0).abs() < 1e-12);
    assert!((acc.for_s.rate.unwrap() - 4.0 / 39.0).abs() < 1e-12);
    assert!((acc.npv.rate.unwrap() + acc.for_s.rate.unwrap() - 1.0).abs() < 1e-12);
    assert!((acc.ppv.rate.unwrap() - 28.0 / 33.0).abs() < 1e-12);
    assert!((acc.balanced_accuracy_called.unwrap() - 0.875).abs() < 1e-12);

    // Exact 95% Clopper-Pearson interval checks against crate::intervals.
    let (v_lo, v_hi) = intervals::clopper_pearson(4, 32, ALPHA).unwrap();
    assert!((acc.vme_called.ci_lo.unwrap() - v_lo).abs() < 1e-12);
    assert!((acc.vme_called.ci_hi.unwrap() - v_hi).abs() < 1e-12);
    let (n_lo, n_hi) = intervals::clopper_pearson(35, 39, ALPHA).unwrap();
    assert!((acc.npv.ci_lo.unwrap() - n_lo).abs() < 1e-12);
    assert!((acc.npv.ci_hi.unwrap() - n_hi).abs() < 1e-12);
    assert!((acc.for_s.ci_lo.unwrap() - (1.0 - n_hi)).abs() < 1e-12);
    assert!((acc.for_s.ci_hi.unwrap() - (1.0 - n_lo)).abs() < 1e-12);

    // Per-100 accounting sums to 100.0 for each class.
    assert!((acc.per_100_r.caught.unwrap() - 70.0).abs() < 1e-12);
    assert!((acc.per_100_r.missed.unwrap() - 10.0).abs() < 1e-12);
    assert!((acc.per_100_r.deferred.unwrap() - 20.0).abs() < 1e-12);
    assert!((acc.per_100_s.cleared.unwrap() - 70.0).abs() < 1e-12);
    assert!((acc.per_100_s.overcalled.unwrap() - 10.0).abs() < 1e-12);
    assert!((acc.per_100_s.deferred.unwrap() - 20.0).abs() < 1e-12);

    // Reference case 2: exact sparse-denominator boundary (24 vs 25).
    assert_eq!(SPARSE_DENOMINATOR_MIN, 25);
    let mut sparse = CallTally::default();
    for _ in 0..24 {
        sparse.record_call(true, true);
    }
    for _ in 0..25 {
        sparse.record_call(false, false);
    }
    let acc_sparse = sparse.finish(false);
    assert!(acc_sparse.sparse_denominator_r);
    assert!(!acc_sparse.sparse_denominator_s);
    assert!(acc_sparse.sparse_denominator);
    assert!(acc_sparse.vme_called.sparse_denominator);
    assert!(!acc_sparse.me_called.sparse_denominator);

    sparse.record_call(true, true); // now called_r = 25, called_s = 25
    let acc_exact25 = sparse.finish(false);
    assert!(!acc_exact25.sparse_denominator_r);
    assert!(!acc_exact25.sparse_denominator_s);
    assert!(!acc_exact25.sparse_denominator);
    assert!(!acc_exact25.vme_called.sparse_denominator);

    // Reference case 3: Conformal mixed batch containing {R}, {S}, {R, S} (both) and {} (empty).
    let mut conf = CallTally::default();
    conf.record_conformal(true, true, false); // {R}, true=R -> TP, covered
    conf.record_conformal(true, false, true); // {S}, true=R -> FN, NOT covered
    conf.record_conformal(true, true, true); // {R,S}, true=R -> conformal_both, covered
    conf.record_conformal(true, false, false); // {}, true=R -> conformal_empty, NOT covered
    conf.record_conformal(false, false, true); // {S}, true=S -> TN, covered
    conf.record_conformal(false, true, false); // {R}, true=S -> FP, NOT covered
    conf.record_conformal(false, true, true); // {R,S}, true=S -> conformal_both, covered
    conf.record_conformal(false, false, false); // {}, true=S -> conformal_empty, NOT covered
    let acc_c = conf.finish(true);
    assert_eq!((acc_c.tp, acc_c.fp, acc_c.tn, acc_c.fn_), (1, 1, 1, 1));
    assert_eq!(acc_c.abstain_reasons.conformal_both, 2);
    assert_eq!(acc_c.abstain_reasons.conformal_empty, 2);
    assert_eq!(acc_c.abstain_reasons.total(), 4);
    assert_eq!((acc_c.abstain_r, acc_c.abstain_s), (2, 2));
    // Covered = TP(1) + TN(1) + conformal_both(2) = 4 out of 8 (conformal_empty does NOT cover).
    let set_cov = acc_c.set_true_label_coverage.as_ref().unwrap();
    assert_eq!((set_cov.x, set_cov.n), (4, 8));
    assert!((set_cov.rate.unwrap() - 0.5).abs() < 1e-12);
    assert!((acc_c.coverage_r.unwrap() - 0.5).abs() < 1e-12);
    assert!((acc_c.coverage_s.unwrap() - 0.5).abs() < 1e-12);
    assert!((acc_c.vme_called.rate.unwrap() - 0.5).abs() < 1e-12);
    assert!((acc_c.vme_all.rate.unwrap() - 0.25).abs() < 1e-12);
    assert!((acc_c.npv.rate.unwrap() - 0.5).abs() < 1e-12);
    assert!((acc_c.for_s.rate.unwrap() - 0.5).abs() < 1e-12);
}

/// Verify missing sketches gracefully fall back to score-only policies while
/// marking distance policies unavailable, and emitted `grm-selective-v1` JSON
/// contains zero genome IDs under the `scripts/c7-outside/scan.py` token rule.
#[test]
fn missing_sketches_fallback_and_zero_id_hygiene() {
    let (x, y, groups, _) = synthetic_cohort();
    let cfg = fast_cfg();
    let out = evaluate(
        "escherichia_coli__meropenem",
        &x,
        &y,
        &groups,
        &[],
        3,
        None,
        &cfg,
    )
    .unwrap();
    let lineage = out.splits.iter().find(|s| s.scheme == "lineage").unwrap();
    let trains: Vec<Bits> = fold_masks(&lineage.test_fold, lineage.folds)
        .into_iter()
        .map(|(tr, _)| tr)
        .collect();
    let all: Vec<usize> = (0..x.cols).collect();

    // Realistic BV-BRC-shaped synthetic genome IDs that must NEVER appear in JSON.
    let fake_ids: Vec<String> = (0..x.cols).map(|i| format!("562.{}", 90000 + i)).collect();
    let dir = tempfile::tempdir().unwrap();
    let layout = Layout::new(dir.path());
    let loaded_missing = grm::learn::selective::load_cohort_distances(
        &layout,
        "escherichia_coli",
        &fake_ids,
        &Bits::ones(x.cols),
    )
    .unwrap();
    assert!(!loaded_missing.status.available);

    let res = evaluate_split(
        "escherichia_coli__meropenem",
        "escherichia_coli",
        "meropenem",
        "lineage",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &all,
        &lineage.test_fold,
        &lineage.learners,
        None,
        None,
        3,
        &cfg,
        &loaded_missing,
    )
    .unwrap();

    assert_eq!(res.format, FORMAT);
    assert_eq!(res.evaluation_revision, grm::analysis::EVALUATION_REVISION);
    assert_eq!(res.constants.primary_coverage, PRIMARY_COVERAGE);
    assert_eq!(res.constants.sparse_denominator_min, SPARSE_DENOMINATOR_MIN);
    assert!(!res.distances.available);

    for lr in &res.learners {
        let names: Vec<&str> = lr.policies.iter().map(|p| p.policy.as_str()).collect();
        assert_eq!(names, POLICIES);
        assert!(lr.policies[0].available); // outcome_blind
        assert!(lr.policies[1].available); // score_margin
        assert!(!lr.policies[2].available); // mash_distance
        assert!(!lr.policies[3].available); // margin_plus_distance
        assert!(lr.policies[2].unavailable_reason.is_some());
        assert!(lr.policies[3].unavailable_reason.is_some());
        assert!(lr.mondrian_conformal_available);
        for cal in &lr.calibrations {
            assert!(cal.joint_model.is_none());
            for thr in &cal.thresholds {
                assert!(thr.tau_distance.is_none());
                assert!(thr.tau_joint.is_none());
            }
        }
    }

    let json = serde_json::to_string(&res).unwrap();
    // Round-trip check
    let parsed: SelectiveResult = serde_json::from_str(&json).unwrap();
    assert_eq!(parsed.format, FORMAT);

    // Zero-ID check matching scripts/c7-outside/scan.py
    for id in &fake_ids {
        assert!(
            !json.contains(id),
            "genome ID {id} leaked into selective JSON"
        );
    }

    // Also verify cached species-check JSON sketches AND sketches.bin sidecar work cleanly.
    let bin_entries: Vec<(String, Vec<u64>)> = fake_ids
        .iter()
        .enumerate()
        .map(|(i, id)| {
            let base = (groups[i] as u64) * 500 + (i as u64 % 5) * 5;
            let hashes: Vec<u64> = (0..20).map(|k| base + k * 3 + 1).collect();
            (id.clone(), hashes)
        })
        .collect();
    // Put half in sketches.bin and half in species-check/sketches/<id>.json.
    let bin_path = layout.species_dir("escherichia_coli").join("sketches.bin");
    write_sketches_bin(
        &bin_path,
        species_check::K,
        species_check::SKETCH,
        &bin_entries[..75],
    )
    .unwrap();
    for (id, hashes) in &bin_entries[75..] {
        let p = species_check::sketch_path(&layout, id);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        let gs = GenomeSketch {
            genome_id: id.clone(),
            k: species_check::K,
            sketch_size: species_check::SKETCH,
            length: 500_000,
            gc: 0.51,
            sketch: hashes.clone(),
        };
        std::fs::write(&p, serde_json::to_vec(&gs).unwrap()).unwrap();
    }
    let loaded_ok = grm::learn::selective::load_cohort_distances(
        &layout,
        "escherichia_coli",
        &fake_ids,
        &Bits::ones(x.cols),
    )
    .unwrap();
    assert!(loaded_ok.status.available);
    let res_ok = evaluate_split(
        "escherichia_coli__meropenem",
        "escherichia_coli",
        "meropenem",
        "lineage",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &all,
        &lineage.test_fold,
        &lineage.learners,
        None,
        None,
        3,
        &cfg,
        &loaded_ok,
    )
    .unwrap();
    let json_ok = serde_json::to_string(&res_ok).unwrap();
    for lr in &res_ok.learners {
        assert!(lr.policies.iter().all(|p| p.available));
    }
    for id in &fake_ids {
        assert!(
            !json_ok.contains(id),
            "genome ID {id} leaked into distance-enabled selective JSON"
        );
    }
}

/// Verifies calibrated boundary inclusivity (`score_margin` >= at exact cutoff, S36),
/// `outcome_blind` high-side direction (>= tau_blind, S37), and null lasso fold
/// handling (`fold_complexity == 0.0` abstains as `null_fit`, S40).
#[test]
fn calibrated_calls_boundary_inclusive_direction_and_null_lasso_fold() {
    let (x, y, groups, dist) = synthetic_cohort();
    let cfg = fast_cfg();
    let out = evaluate("synth__drug", &x, &y, &groups, &[], 3, None, &cfg).unwrap();
    let loaded = LoadedDistances::from_matrix(dist, "synthetic");
    let n = x.cols;
    let all: Vec<usize> = (0..n).collect();
    let lineage = out.splits.iter().find(|s| s.scheme == "lineage").unwrap();
    let trains: Vec<Bits> = fold_masks(&lineage.test_fold, lineage.folds)
        .into_iter()
        .map(|(tr, _)| tr)
        .collect();

    let res = evaluate_split(
        "synth__drug",
        "synth",
        "drug",
        "lineage",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &all,
        &lineage.test_fold,
        &lineage.learners,
        None,
        None,
        3,
        &cfg,
        &loaded,
    )
    .unwrap();

    // S36: Binary `scm` has inner margin == 0.50 everywhere, so tau_margin == 0.50 at c = 0.85,
    // and every outer test sample also has |s - 0.5| == 0.50 == tau_margin.
    // Inclusive >= MUST call every test sample (0 abstentions); strict > calls 0!
    let scm = res.learners.iter().find(|l| l.learner == "scm").unwrap();
    for cal in &scm.calibrations {
        assert!(
            (cal.thresholds[3].tau_margin - 0.5).abs() < 1e-12,
            "scm tau_margin at 0.85 should be 0.5, got {}",
            cal.thresholds[3].tau_margin
        );
    }
    let scm_margin = scm
        .policies
        .iter()
        .find(|p| p.policy == "score_margin")
        .unwrap();
    let scm_pt85 = &scm_margin.calibrated_operating_point[3];
    assert_eq!(
        scm_pt85.accounting.called, n,
        "S36: inclusive >= at exact tau_margin=0.5 must call all {n} scm samples"
    );

    // S36 (continuous learner exact boundary check): set every fold-0 rf outer score to
    // 0.5 + tau_margin_f0 and confirm all fold-0 samples are called under >=.
    let rf_tau0 = res
        .learners
        .iter()
        .find(|l| l.learner == "rf")
        .unwrap()
        .calibrations[0]
        .thresholds[3]
        .tau_margin;
    let mut learners_boundary = lineage.learners.clone();
    let rf_outer = learners_boundary
        .iter_mut()
        .find(|l| l.learner == "rf")
        .unwrap();
    for (p, &f) in lineage.test_fold.iter().enumerate() {
        if f == 0 {
            rf_outer.scores[p] = 0.5 + rf_tau0;
        }
    }
    // S40: Also set lasso fold 0 to null (fold_complexity[0] = 0.0) with high outer margin scores (0.95).
    let lasso_outer = learners_boundary
        .iter_mut()
        .find(|l| l.learner == "lasso")
        .unwrap();
    lasso_outer.fold_complexity[0] = 0.0;
    for (p, &f) in lineage.test_fold.iter().enumerate() {
        if f == 0 {
            lasso_outer.scores[p] = 0.95;
        }
    }

    let res_mod = evaluate_split(
        "synth__drug",
        "synth",
        "drug",
        "lineage",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &all,
        &lineage.test_fold,
        &learners_boundary,
        None,
        None,
        3,
        &cfg,
        &loaded,
    )
    .unwrap();

    // S36 continuous check on rf fold 0.
    let rf_mod = res_mod.learners.iter().find(|l| l.learner == "rf").unwrap();
    let rf_margin_f0 = &rf_mod
        .policies
        .iter()
        .find(|p| p.policy == "score_margin")
        .unwrap()
        .calibrated_operating_point[3]
        .folds[0];
    assert_eq!(
        rf_margin_f0.called, rf_margin_f0.n,
        "S36: exact boundary |s - 0.5| == tau_margin must be called"
    );

    // S37: Recompute exact fold counts for calibrated `outcome_blind` at c = 0.85 from
    // `blind_confidence >= tau_blind` and verify exact equality on every fold.
    let gbt_sel = res.learners.iter().find(|l| l.learner == "gbt").unwrap();
    let gbt_outer = lineage
        .learners
        .iter()
        .find(|l| l.learner == "gbt")
        .unwrap();
    let blind_pt85 = &gbt_sel
        .policies
        .iter()
        .find(|p| p.policy == "outcome_blind")
        .unwrap()
        .calibrated_operating_point[3];
    for f in 0..lineage.folds {
        let tau_b = gbt_sel.calibrations[f].thresholds[3].tau_blind;
        let mut want = CallTally::default();
        for p in 0..n {
            if lineage.test_fold[p] == f {
                let truth_r = y.contains(p);
                let pred_r = gbt_outer.scores[p] >= 0.5;
                if blind_confidence(cfg.seed, "lineage", f, p) >= tau_b {
                    want.record_call(truth_r, pred_r);
                } else {
                    want.record_abstain(truth_r, AbstainReason::RandomThinning);
                }
            }
        }
        assert_eq!(
            blind_pt85.folds[f],
            want.fold_counts(f),
            "S37: calibrated outcome_blind fold {f} must keep conf >= tau_blind"
        );
    }

    // S40: Null lasso fold (fold_complexity[0] == 0.0) must abstain with null_fit on
    // score_margin, margin_plus_distance, and mondrian_conformal, while outcome_blind
    // and mash_distance still call normally.
    let lasso_mod = res_mod
        .learners
        .iter()
        .find(|l| l.learner == "lasso")
        .unwrap();
    assert!(
        lasso_mod.outer_null_folds >= 1,
        "S40: lasso outer_null_folds must count fold_complexity == 0.0"
    );
    let fold0_n = lineage.test_fold.iter().filter(|&&f| f == 0).count();
    for pname in ["score_margin", "margin_plus_distance"] {
        let pol = lasso_mod
            .policies
            .iter()
            .find(|p| p.policy == pname)
            .unwrap();
        for rung in [0usize, 3] {
            let f0 = &pol.calibrated_operating_point[rung].folds[0];
            assert_eq!(
                f0.called, 0,
                "S40: null lasso fold must not call on {pname}"
            );
            assert_eq!(
                f0.abstain_reasons.null_fit, fold0_n,
                "S40: null lasso fold must record null_fit abstentions on {pname}"
            );
        }
    }
    let mc_f0 = &lasso_mod.mondrian_conformal[0].folds[0];
    assert_eq!(mc_f0.called, 0);
    assert_eq!(mc_f0.abstain_reasons.null_fit, fold0_n);
    for pname in ["outcome_blind", "mash_distance"] {
        let pol = lasso_mod
            .policies
            .iter()
            .find(|p| p.policy == pname)
            .unwrap();
        let f0 = &pol.calibrated_operating_point[0].folds[0];
        assert_eq!(f0.abstain_reasons.null_fit, 0);
        assert_eq!(f0.called, fold0_n);
    }
}

/// Findings 1 & 6: On a made-up multi-study cohort (240 genomes in 24 studies/lineages),
/// verifies calibrated coverage at c = 0.85 sits near 0.85 across random, lineage,
/// 3-fold and 5-fold study-whole (NOT 0 of 180 on mash_distance / margin_plus_distance!),
/// and time splits (NOT 72 of 72 on outcome_blind!).
#[test]
fn calibrated_coverage_near_target_on_all_four_split_kinds_including_study_whole() {
    let n = 240usize;
    let y = Bits::from_indices(n, (0..n).filter(|i| i % 3 == 0));
    let groups: Vec<u32> = (0..n as u32).map(|i| i / 10).collect(); // 24 studies/lineages of 10
    let mut rng = ChaCha8Rng::seed_from_u64(20261128);
    let mut x = BitMatrix::with_cols(n);
    for f in 0..12 {
        let present: Vec<usize> = (0..n)
            .filter(|&i| {
                if f < 4 {
                    y.contains(i) != rng.random_bool(0.18)
                } else {
                    rng.random_bool(0.45)
                }
            })
            .collect();
        x.push_row(Bits::from_indices(n, present).words());
    }
    // Realistic multi-study Mash distance matrix:
    // within-study distances vary smoothly across [0.002, 0.014];
    // cross-study distances vary smoothly across [0.025, 0.125].
    let mut values = vec![0.0f32; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = if groups[i] == groups[j] {
                let mut h = ((i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15))
                    ^ ((j as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9));
                h ^= h >> 30;
                h = h.wrapping_mul(0x94d0_49bb_1331_11eb);
                h ^= h >> 31;
                0.002 + 0.012 * ((h % 1000) as f32 / 1000.0)
            } else {
                // Symmetric pseudo-random cross-study distances independent of study index ordering
                // so any held-out study has the same distance distribution as training studies.
                let a = groups[i].min(groups[j]) as u64;
                let b = groups[i].max(groups[j]) as u64;
                let mut h = (a.wrapping_mul(0x9e37_79b9_7f4a_7c15))
                    ^ (b.wrapping_mul(0xbf58_476d_1ce4_e5b9));
                h ^= h >> 30;
                h = h.wrapping_mul(0x94d0_49bb_1331_11eb);
                h ^= h >> 31;
                let base = 0.025 + 0.10 * ((h % 1000) as f32 / 1000.0);
                base + 0.002 * ((i * 5 + j * 11) % 13) as f32
            };
            values[i * n + j] = d;
            values[j * n + i] = d;
        }
    }
    let dist = DistanceMatrix::from_dense(n, species_check::K, species_check::SKETCH, values)
        .expect("dense matrix");
    let loaded = LoadedDistances::from_matrix(dist, "synthetic");
    let cfg = EvalConfig {
        folds: 3,
        inner_folds: 3,
        forest: ForestParams {
            n_trees: 8,
            ..Default::default()
        },
        gbt: GbtParams {
            rounds: 8,
            ..Default::default()
        },
        screened_features: 10,
        lasso_lambdas: 5,
        ..Default::default()
    };

    let check_coverage = |label: &str, res: &SelectiveResult| {
        for lr in &res.learners {
            for pname in ["outcome_blind", "mash_distance", "margin_plus_distance"] {
                let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
                assert!(pol.available, "{label} {} {pname} unavailable", lr.learner);
                let pt85 = &pol.calibrated_operating_point[3];
                assert_eq!(pt85.target_coverage, PRIMARY_COVERAGE);
                let cov = pt85.accounting.coverage.unwrap();
                // Discrete single-tree CART leaves can form a tied block starting at index 0
                // and spanning k under w_d == 0; declining spanning ties for every weight
                // legitimately lowers CART joint coverage on folds where w_d == 0, while
                // continuous learners, scm, outcome_blind, and mash_distance stay in 0.55..=0.98.
                let lo = if lr.learner == "cart" && pname == "margin_plus_distance" {
                    0.10
                } else {
                    0.55
                };
                assert!(
                    (lo..=0.98).contains(&cov),
                    "{label} {} {pname}: calibrated coverage at 0.85 is {cov:.3} (called {}/{})",
                    lr.learner,
                    pt85.accounting.called,
                    pt85.accounting.n
                );
            }
        }
    };

    // 1. Drawn random and lineage splits.
    let drawn = evaluate("multi__drug", &x, &y, &groups, &[], 3, None, &cfg).unwrap();
    let all: Vec<usize> = (0..n).collect();
    for split in &drawn.splits {
        let trains: Vec<Bits> = fold_masks(&split.test_fold, split.folds)
            .into_iter()
            .map(|(tr, _)| tr)
            .collect();
        let res = evaluate_split(
            "multi__drug",
            "multi",
            "drug",
            &split.scheme,
            &x,
            &y,
            &groups,
            &[],
            &trains,
            &all,
            &split.test_fold,
            &split.learners,
            None,
            None,
            3,
            &cfg,
            &loaded,
        )
        .unwrap();
        check_coverage(&split.scheme, &res);
    }

    // 2. 3-fold study-whole with 30 train + 30 unused (matching review fixture: 180 tested).
    let study3_roles: Vec<Role> = groups
        .iter()
        .map(|&g| {
            if g < 6 {
                Role::Test(0)
            } else if g < 12 {
                Role::Test(1)
            } else if g < 18 {
                Role::Test(2)
            } else if g < 21 {
                Role::Train
            } else {
                Role::Unused
            }
        })
        .collect();
    let study3_eval = evaluate_assigned(
        "multi__drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &study3_roles,
        3,
        &cfg,
    )
    .unwrap();
    let study3_trains: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    matches!(study3_roles[i], Role::Test(g) if g != f)
                        || study3_roles[i] == Role::Train
                }),
            )
        })
        .collect();
    let study3_res = evaluate_split(
        "multi__drug",
        "multi",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &study3_trains,
        &study3_eval.tested,
        &study3_eval.result.test_fold,
        &study3_eval.result.learners,
        None,
        Some("1".repeat(64)),
        study3_eval.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();
    check_coverage("study-whole-3fold", &study3_res);

    // 3. 5-fold study-whole with empty train (matching real 5-fold study-whole plan).
    let study5_roles: Vec<Role> = groups
        .iter()
        .map(|&g| Role::Test((g % 5) as usize))
        .collect();
    let study5_eval = evaluate_assigned(
        "multi__drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &study5_roles,
        5,
        &cfg,
    )
    .unwrap();
    let study5_trains: Vec<Bits> = (0..5)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| matches!(study5_roles[i], Role::Test(g) if g != f)),
            )
        })
        .collect();
    let study5_res = evaluate_split(
        "multi__drug",
        "multi",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &study5_trains,
        &study5_eval.tested,
        &study5_eval.result.test_fold,
        &study5_eval.result.learners,
        None,
        Some("2".repeat(64)),
        study5_eval.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();
    check_coverage("study-whole-5fold", &study5_res);

    // 4. 2-fold time split (72 tested across 2 folds of 36, 168 train across all studies).
    let time_roles: Vec<Role> = (0..n)
        .map(|i| match i % 10 {
            7 | 8 if i < 180 => Role::Test(0),
            9 if i < 240 => Role::Test(1),
            8 if i >= 180 => Role::Test(1),
            _ => Role::Train,
        })
        .collect();
    let time_eval = evaluate_assigned(
        "multi__drug",
        "time",
        &x,
        &y,
        &groups,
        &[],
        &time_roles,
        2,
        &cfg,
    )
    .unwrap();
    let time_trains: Vec<Bits> = (0..2)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    matches!(time_roles[i], Role::Test(g) if g != f) || time_roles[i] == Role::Train
                }),
            )
        })
        .collect();
    let time_res = evaluate_split(
        "multi__drug",
        "multi",
        "drug",
        "time",
        &x,
        &y,
        &groups,
        &[],
        &time_trains,
        &time_eval.tested,
        &time_eval.result.test_fold,
        &time_eval.result.learners,
        None,
        Some("3".repeat(64)),
        time_eval.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();
    // Specifically assert outcome_blind does NOT call 72/72 on time split (Finding 1)!
    let gbt_blind = &time_res
        .learners
        .iter()
        .find(|l| l.learner == "gbt")
        .unwrap()
        .policies
        .iter()
        .find(|p| p.policy == "outcome_blind")
        .unwrap()
        .calibrated_operating_point[3];
    assert!(
        gbt_blind.accounting.called < gbt_blind.accounting.n,
        "Finding 1: time split outcome_blind must thin, not call {}/{}",
        gbt_blind.accounting.called,
        gbt_blind.accounting.n
    );
    check_coverage("time-2fold", &time_res);
}

struct CliFixture {
    genomes: Vec<String>,
    x: BitMatrix,
    y_mero: Bits,
    groups: Vec<u32>,
    duplicates: Vec<Vec<usize>>,
}

/// Writes a self-contained offline synthetic species layout (`synth`, 90 genomes in
/// 18 lineages of 5, 2 drugs `meropenem` and `ciprofloxacin`, 10 features, one
/// k-mer-identical duplicate pair `(1, 2)` in lineage 0, and `sketches.bin`).
fn write_cli_fixture(root: &std::path::Path) -> CliFixture {
    let layout = Layout::new(root);
    let slug = "synth";
    let n = 90usize;
    let genomes: Vec<String> = (0..n).map(|i| format!("syn{i:03}")).collect();
    let groups: Vec<u32> = (0..n as u32).map(|i| i / 5).collect(); // 18 lineages of 5
    // Genomes 1 and 2 share both lineage 0, label S, and identical k-mer columns/digest.
    let mut kset_digests: Vec<String> = (0..n).map(|i| format!("digest-{i:03}")).collect();
    kset_digests[2] = kset_digests[1].clone();

    let y_mero = Bits::from_indices(n, (0..n).filter(|i| i % 3 == 0));
    let y_cipro = Bits::from_indices(n, (0..n).filter(|i| i % 3 == 0));

    let mut rng = ChaCha8Rng::seed_from_u64(20261129);
    let mut patterns = BitMatrix::with_cols(n);
    let mut support = Vec::new();
    for f in 0..10 {
        let mut present = vec![false; n];
        for (i, slot) in present.iter_mut().enumerate() {
            *slot = if f < 4 {
                y_mero.contains(i) != rng.random_bool(0.18)
            } else {
                rng.random_bool(0.42)
            };
        }
        // Make genome 2 k-mer-identical to genome 1 across every pattern row.
        present[2] = present[1];
        let row = Bits::from_indices(n, (0..n).filter(|&i| present[i]));
        support.push(row.count());
        patterns.push_row(row.words());
    }
    let rows = patterns.rows;
    let matrix = FeatureMatrix {
        summary: MatrixSummary {
            k: 7,
            genomes: genomes.clone(),
            min_support: 1,
            n_patterns: rows,
            kmers_distinct: rows as u64,
            kmers_kept: rows as u64,
            kmers_rare: 0,
            kmers_core: 0,
            kset_digests: kset_digests.clone(),
        },
        patterns: patterns.clone(),
        support,
        kmer_offsets: (0..=rows as u64).collect(),
        kmers: (0x21..0x21 + rows as u64).collect(),
    };
    matrix.save(&layout.matrix_dir(slug)).unwrap();

    let counted = CountSummary {
        k: 7,
        genomes: genomes
            .iter()
            .zip(&kset_digests)
            .map(|(g, d)| Counted {
                genome_id: g.clone(),
                n_kmers: 0,
                stats: SeqStats {
                    contigs: 20,
                    ..Default::default()
                },
                catalog_version: String::new(),
                kset_digest: Some(d.clone()),
                sketch: Some(vec![]),
                genes: vec![],
            })
            .collect(),
        missing_fasta: vec![],
        failed: vec![],
        pending: vec![],
    };
    let sp_dir = layout.species_dir(slug);
    std::fs::create_dir_all(&sp_dir).unwrap();
    std::fs::write(sp_dir.join("genomes.txt"), genomes.join("\n")).unwrap();
    std::fs::create_dir_all(layout.fasta_dir()).unwrap();
    for g in &genomes {
        let fp = grm::bvbrc::fasta_path(&layout.fasta_dir(), g);
        std::fs::write(fp, ">c1\nNNNNNNNNNN\n").unwrap();
    }
    std::fs::write(
        sp_dir.join("counted.json"),
        serde_json::to_vec(&counted).unwrap(),
    )
    .unwrap();

    let structure = Structure {
        genomes: genomes.clone(),
        k: 7,
        kset_digests,
        lineages: Lineages {
            threshold: 0.005,
            labels: groups.clone(),
            n_clusters: 18,
            largest_share: 5.0 / n as f64,
        },
        merges: vec![],
        leaf_order: vec![],
        coords: vec![],
        nearest: vec![],
        sketch_size: species::SKETCH,
    };
    std::fs::write(
        sp_dir.join("structure.json"),
        serde_json::to_vec(&structure).unwrap(),
    )
    .unwrap();

    // Write sketches.bin so distance policies run cleanly.
    let bin_entries: Vec<(String, Vec<u64>)> = genomes
        .iter()
        .enumerate()
        .map(|(i, id)| {
            let base = (groups[i] as u64) * 500 + (i as u64 % 5) * 3;
            let hashes: Vec<u64> = (0..25).map(|k| base + k * 7 + 1).collect();
            (id.clone(), hashes)
        })
        .collect();
    write_sketches_bin(
        &sp_dir.join("sketches.bin"),
        species_check::K,
        species_check::SKETCH,
        &bin_entries,
    )
    .unwrap();

    std::fs::create_dir_all(layout.curated()).unwrap();
    let make_spec = |ab: &str| DatasetSpec {
        id: format!("{slug}__{ab}"),
        species: "Synthetic species".into(),
        species_slug: slug.into(),
        antibiotic: ab.into(),
        drug_class: "test".into(),
        n_resistant: y_mero.count() as usize,
        n_susceptible: n - y_mero.count() as usize,
        n_intermediate: 0,
        n_with_mic: 0,
        n_labels_from_mic: 0,
        breakpoint: None,
        min_class: 25,
        selection: None,
    };
    std::fs::write(
        layout.curated().join("datasets.json"),
        serde_json::to_vec(&[make_spec("meropenem"), make_spec("ciprofloxacin")]).unwrap(),
    )
    .unwrap();

    let mut pheno_lines = Vec::new();
    for (ab, y_bits) in [("meropenem", &y_mero), ("ciprofloxacin", &y_cipro)] {
        for (i, g) in genomes.iter().enumerate() {
            let call = if y_bits.contains(i) { Call::R } else { Call::S };
            let p = Phenotype {
                genome_id: g.clone(),
                species: "Synthetic species".into(),
                antibiotic: ab.into(),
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
            };
            pheno_lines.push(serde_json::to_string(&p).unwrap());
        }
    }
    std::fs::write(
        layout.curated().join("phenotypes.jsonl"),
        pheno_lines.join("\n"),
    )
    .unwrap();

    let genome_lines: Vec<String> = genomes
        .iter()
        .map(|g| {
            serde_json::to_string(&GenomeRecord {
                genome_id: g.clone(),
                ..Default::default()
            })
            .unwrap()
        })
        .collect();
    grm::layout::ensure_parent(&layout.genomes()).unwrap();
    std::fs::write(layout.genomes(), genome_lines.join("\n")).unwrap();

    CliFixture {
        genomes,
        x: patterns,
        y_mero,
        groups,
        duplicates: vec![vec![1, 2]],
    }
}

fn run_grm(args: &[&str], threads: Option<&str>) -> std::process::Output {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_grm"));
    cmd.args(args);
    if let Some(t) = threads {
        cmd.env("RAYON_NUM_THREADS", t);
    }
    cmd.output().expect("spawn grm binary")
}

/// End-to-end CLI test verifying:
/// - Finding 2: no `seconds` field and byte-for-byte identical `*.selective.json` across 1 vs 8 threads and repeated runs
/// - Finding 3: stale selective outputs from `--screened-features 5` are invalidated and rewritten on default rerun
/// - Planted faults `M01`, `M02`, `A02`, `A04`, `A05`, `A06`, `A08`, `S46`, `S50`
#[test]
fn cli_end_to_end_drawn_fold_file_current_report_resumed_determinism_and_stale_invalidation() {
    let tmp = tempfile::tempdir().unwrap();
    let root1 = tmp.path().join("r1");
    let root2 = tmp.path().join("r2");
    let root3 = tmp.path().join("r3");
    let root4 = tmp.path().join("r4");
    let fx = write_cli_fixture(&root1);
    write_cli_fixture(&root2);
    write_cli_fixture(&root3);
    write_cli_fixture(&root4);

    let drawn_names = [
        "synth__meropenem.random-s42.selective.json",
        "synth__meropenem.lineage-s42.selective.json",
        "synth__ciprofloxacin.random-s42.selective.json",
        "synth__ciprofloxacin.lineage-s42.selective.json",
    ];

    // 1. Drawn runs at 1 thread vs 8 threads (M02, A02, Finding 2).
    let sel_1t = tmp.path().join("sel_1t");
    let sel_8t = tmp.path().join("sel_8t");
    let out1 = run_grm(
        &[
            "--data",
            root1.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel_1t.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out1.status.success(),
        "drawn 1t failed: {}",
        String::from_utf8_lossy(&out1.stderr)
    );
    let out8 = run_grm(
        &[
            "--data",
            root2.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel_8t.to_str().unwrap(),
        ],
        Some("8"),
    );
    assert!(
        out8.status.success(),
        "drawn 8t failed: {}",
        String::from_utf8_lossy(&out8.stderr)
    );

    for name in &drawn_names {
        let b1 = std::fs::read(sel_1t.join(name))
            .unwrap_or_else(|e| panic!("missing {name} in sel_1t: {e}"));
        let b8 = std::fs::read(sel_8t.join(name))
            .unwrap_or_else(|e| panic!("missing {name} in sel_8t: {e}"));
        assert_eq!(b1, b8, "Finding 2: 1t vs 8t bytes differ for {name}");
        let val: serde_json::Value = serde_json::from_slice(&b1).unwrap();
        assert!(
            val.get("seconds").is_none(),
            "Finding 2: {name} must not contain wall-clock seconds"
        );
        let parsed: SelectiveResult = serde_json::from_slice(&b1).unwrap();
        assert_eq!(parsed.run_settings.screened_features, 4000);
        assert!(parsed.companion_report_sha256.is_some());
    }

    // Companion report SHA-256 check on meropenem.
    let mero_rep: serde_json::Value = serde_json::from_slice(
        &std::fs::read(
            Layout::new(&root1)
                .results_dir("synth")
                .join("synth__meropenem.json"),
        )
        .unwrap(),
    )
    .unwrap();
    let mero_sha = strip_seconds_sha256(&mero_rep);
    let mero_sel: SelectiveResult = serde_json::from_slice(
        &std::fs::read(sel_1t.join("synth__meropenem.lineage-s42.selective.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(
        mero_sel.companion_report_sha256.as_deref(),
        Some(mero_sha.as_str())
    );

    // 2. Fold-file runs: study-whole AND time with duplicate pair in train (M01, S46, A04, A05).
    // Keep genomes 1 and 2 (lineage 0, duplicate pair) together in `train`.
    let study_file = tmp.path().join("study-whole.json");
    let study_doc = serde_json::json!({
        "format": "grm-fold-file-v1",
        "dataset": "synth__meropenem",
        "scheme": "study-whole",
        "test": [
            fx.genomes[15..40],
            fx.genomes[40..65],
            fx.genomes[65..90],
        ],
        "train": fx.genomes[0..15],
        "unused": []
    });
    std::fs::write(&study_file, serde_json::to_vec(&study_doc).unwrap()).unwrap();

    let time_file = tmp.path().join("time.json");
    let time_doc = serde_json::json!({
        "format": "grm-fold-file-v1",
        "dataset": "synth__meropenem",
        "scheme": "time",
        "test": [
            fx.genomes[15..40],
            fx.genomes[40..65],
        ],
        "train": fx.genomes[0..15].iter().chain(&fx.genomes[65..90]).cloned().collect::<Vec<_>>(),
        "unused": []
    });
    std::fs::write(&time_file, serde_json::to_vec(&time_doc).unwrap()).unwrap();

    let fold_out = tmp.path().join("fold_out");
    let sel_fold = tmp.path().join("sel_fold");
    for (ff, scheme) in [(&study_file, "study-whole"), (&time_file, "time")] {
        let out = run_grm(
            &[
                "--data",
                root1.to_str().unwrap(),
                "learn",
                "--species",
                "synth",
                "--fold-file",
                ff.to_str().unwrap(),
                "--fold-out",
                fold_out.to_str().unwrap(),
                "--exp-selective",
                sel_fold.to_str().unwrap(),
            ],
            Some("1"),
        );
        assert!(
            out.status.success(),
            "fold-file {scheme} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let sel_path = sel_fold.join(format!("synth__meropenem.{scheme}-s42.selective.json"));
        let sel_bytes = std::fs::read(&sel_path)
            .unwrap_or_else(|e| panic!("M01/S46: missing {scheme} selective file: {e}"));
        let sel_res: SelectiveResult = serde_json::from_slice(&sel_bytes).unwrap();
        let fold_res_val: serde_json::Value = serde_json::from_slice(
            &std::fs::read(fold_out.join(format!("synth__meropenem.{scheme}.json"))).unwrap(),
        )
        .unwrap();
        // A05: min_support passed unchanged from FoldFileResult.
        let want_min_support = fold_res_val["min_support"].as_u64().unwrap() as u32;
        assert_eq!(
            sel_res.min_support, want_min_support,
            "A05: {scheme} min_support mismatch"
        );
        assert_eq!(sel_res.run_settings.min_support, want_min_support);
        assert_eq!(
            sel_res.companion_report_sha256.as_deref(),
            Some(strip_seconds_sha256(&fold_res_val).as_str())
        );
        // S46: each fold's train_n excludes its own test fold (90 - 25 = 65).
        for cal in &sel_res.learners[0].calibrations {
            assert_eq!(cal.train_n, 65, "S46: fold {} train_n wrong", cal.fold);
        }
    }

    // A04: verify duplicate groups were preserved into inner folds on the `time` fold-file run.
    let time_sel_cli: SelectiveResult = serde_json::from_slice(
        &std::fs::read(sel_fold.join("synth__meropenem.time-s42.selective.json")).unwrap(),
    )
    .unwrap();
    let time_roles: Vec<Role> = (0..90)
        .map(|i| {
            if (15..40).contains(&i) {
                Role::Test(0)
            } else if (40..65).contains(&i) {
                Role::Test(1)
            } else {
                Role::Train
            }
        })
        .collect();
    let cfg_def = EvalConfig::default();
    let assigned_time = evaluate_assigned(
        "synth__meropenem",
        "time",
        &fx.x,
        &fx.y_mero,
        &fx.groups,
        &fx.duplicates,
        &time_roles,
        2,
        &cfg_def,
    )
    .unwrap();
    let time_trains: Vec<Bits> = (0..2)
        .map(|f| {
            Bits::from_indices(
                90,
                (0..90).filter(|&i| {
                    matches!(time_roles[i], Role::Test(g) if g != f) || time_roles[i] == Role::Train
                }),
            )
        })
        .collect();
    let loaded_dist = grm::learn::selective::load_cohort_distances(
        &Layout::new(&root1),
        "synth",
        &fx.genomes,
        &Bits::ones(90),
    )
    .unwrap();
    let with_dup = evaluate_split(
        "synth__meropenem",
        "synth",
        "meropenem",
        "time",
        &fx.x,
        &fx.y_mero,
        &fx.groups,
        &fx.duplicates,
        &time_trains,
        &assigned_time.tested,
        &assigned_time.result.test_fold,
        &assigned_time.result.learners,
        None,
        time_sel_cli.fold_file_sha256.clone(),
        assigned_time.min_support,
        &cfg_def,
        &loaded_dist,
    )
    .unwrap();
    let without_dup = evaluate_split(
        "synth__meropenem",
        "synth",
        "meropenem",
        "time",
        &fx.x,
        &fx.y_mero,
        &fx.groups,
        &[],
        &time_trains,
        &assigned_time.tested,
        &assigned_time.result.test_fold,
        &assigned_time.result.learners,
        None,
        time_sel_cli.fold_file_sha256.clone(),
        assigned_time.min_support,
        &cfg_def,
        &loaded_dist,
    )
    .unwrap();
    assert_ne!(
        with_dup.learners, without_dup.learners,
        "test setup error: duplicate group must affect time inner folds"
    );
    assert_eq!(
        time_sel_cli.learners, with_dup.learners,
        "A04: fold-file hook must preserve duplicate groups into selective inner folds"
    );

    // 3. Current-report run (A06, A08) and resumed run after deleting one split file (S50).
    let out_off = run_grm(
        &[
            "--data",
            root3.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
        ],
        Some("1"),
    );
    assert!(
        out_off.status.success(),
        "flag-off run failed: {}",
        String::from_utf8_lossy(&out_off.stderr)
    );
    let rep_dir3 = Layout::new(&root3).results_dir("synth");
    let rep_mero_before = std::fs::read(rep_dir3.join("synth__meropenem.json")).unwrap();
    let rep_cipro_before = std::fs::read(rep_dir3.join("synth__ciprofloxacin.json")).unwrap();

    let sel_cur = tmp.path().join("sel_cur");
    let out_cur = run_grm(
        &[
            "--data",
            root3.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel_cur.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_cur.status.success(),
        "current-report run failed: {}",
        String::from_utf8_lossy(&out_cur.stderr)
    );
    // Standard reports must be completely untouched byte-for-byte.
    assert_eq!(
        std::fs::read(rep_dir3.join("synth__meropenem.json")).unwrap(),
        rep_mero_before
    );
    assert_eq!(
        std::fs::read(rep_dir3.join("synth__ciprofloxacin.json")).unwrap(),
        rep_cipro_before
    );
    for name in &drawn_names {
        let cur_b = std::fs::read(sel_cur.join(name))
            .unwrap_or_else(|e| panic!("A06/A08: current-report run missed {name}: {e}"));
        let fresh_b = std::fs::read(sel_1t.join(name)).unwrap();
        assert_eq!(
            cur_b, fresh_b,
            "current-report selective output differs from fresh run for {name}"
        );
    }

    // S50: Delete ONE split file (`lineage`), rerun with --exp-selective -> must rewrite it!
    let deleted_one = sel_cur.join("synth__meropenem.lineage-s42.selective.json");
    std::fs::remove_file(&deleted_one).unwrap();
    let out_resume = run_grm(
        &[
            "--data",
            root3.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel_cur.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(out_resume.status.success());
    assert!(
        deleted_one.exists(),
        "S50: resumed run failed to rewrite deleted lineage selective file"
    );
    assert_eq!(
        std::fs::read(&deleted_one).unwrap(),
        std::fs::read(sel_1t.join("synth__meropenem.lineage-s42.selective.json")).unwrap()
    );

    // 4. Finding 3: Stale selective output invalidation across settings changes.
    // Run with --screened-features 5 --exp-selective -> run default without flag ->
    // rerun default with --exp-selective -> all 4 files MUST be rewritten to match fresh default!
    let sel_stale = tmp.path().join("sel_stale");
    let out_sf5 = run_grm(
        &[
            "--data",
            root4.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--screened-features",
            "5",
            "--exp-selective",
            sel_stale.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_sf5.status.success(),
        "sf=5 run failed: {}",
        String::from_utf8_lossy(&out_sf5.stderr)
    );
    for name in &drawn_names {
        let sf5_res: SelectiveResult =
            serde_json::from_slice(&std::fs::read(sel_stale.join(name)).unwrap()).unwrap();
        assert_eq!(sf5_res.run_settings.screened_features, 5);
    }

    let out_def_off = run_grm(
        &[
            "--data",
            root4.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
        ],
        Some("1"),
    );
    assert!(
        out_def_off.status.success(),
        "default flag-off run failed: {}",
        String::from_utf8_lossy(&out_def_off.stderr)
    );

    let out_def_on = run_grm(
        &[
            "--data",
            root4.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel_stale.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_def_on.status.success(),
        "default flag-on rerun failed: {}",
        String::from_utf8_lossy(&out_def_on.stderr)
    );
    for name in &drawn_names {
        let rewritten = std::fs::read(sel_stale.join(name)).unwrap();
        let fresh = std::fs::read(sel_1t.join(name)).unwrap();
        assert_eq!(
            rewritten, fresh,
            "Finding 3: stale selective file {name} was not rewritten to match fresh default run"
        );
    }
}

/// F6 integration test: on a study-split layout with cap distances (d = 1.0)
/// matching the review's 180-tested / 30-of-150-at-cap scenario, verifies:
/// 1. `tau_distance < 1.0` on every fold and coverage rung (including c = 1.0).
/// 2. Neither `mash_distance` nor `margin_plus_distance` EVER calls any cap
///    genome (`d >= 1.0`), even at `c = 1.0` or with maximal score margin.
/// 3. Non-cap distance ties spanning the keep rank are declined (never over-calling).
#[test]
fn f6_tied_cap_study_split_and_margin_plus_distance_never_call_cap_or_overcall_ties() {
    // 240 genomes in 16 studies of 15 (matching review study layout):
    // 12 studies in 3 test folds of 60, 2 studies (30 genomes) train-only, 2 studies (30) unused.
    // Studies only share non-cap Mash distances with adjacent studies (|s_a - s_b| <= 1),
    // and distant studies take the cap distance 1.0, producing a large tied block at 1.0
    // inside T_f (e.g. >= 30 of 150 genomes at cap) as well as cap genomes in E_f.
    let n = 240usize;
    let y = Bits::from_indices(n, (0..n).filter(|i| i % 3 == 0));
    let groups: Vec<u32> = (0..n as u32).map(|i| i / 15).collect(); // 16 studies of 15
    let mut rng = ChaCha8Rng::seed_from_u64(20261130);
    let mut x = BitMatrix::with_cols(n);
    for f in 0..10 {
        let present: Vec<usize> = (0..n)
            .filter(|&i| {
                if f < 4 {
                    y.contains(i) != rng.random_bool(0.16)
                } else {
                    rng.random_bool(0.45)
                }
            })
            .collect();
        x.push_row(Bits::from_indices(n, present).words());
    }

    // Fold assignment:
    // Fold 0: studies 0, 1, 2, 3 (60 genomes)
    // Fold 1: studies 4, 5, 6, 7 (60 genomes)
    // Fold 2: studies 8, 9, 10, 11 (60 genomes)
    // Train-only: studies 12, 13 (30 genomes)
    // Unused: studies 14, 15 (30 genomes)
    // Distance matrix:
    // - Within same study: ~0.005
    // - Between study s and s +/- 1 (adjacent studies): smooth in [0.04, 0.28]
    // - Between studies with |s_a - s_b| >= 2 (no shared hashes): CAP = 1.0!
    // In particular:
    // - For outer fold 0 (studies 0..4), T_0 has fold 1 (4..8), fold 2 (8..12), train (12..14).
    //   Inside T_0, studies 5, 6 (30 genomes) are NOT adjacent to fold 2 or train-only -> d_inner = 1.0!
    //   And in E_0, studies 0, 1, 2 (45 genomes) are NOT adjacent to T_0 (studies 4..14) -> d_outer = 1.0!
    let mut values = vec![0.0f32; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let si = groups[i] as i32;
            let sj = groups[j] as i32;
            let d = if si == sj {
                0.004 + 0.001 * ((i + j) % 5) as f32
            } else if (si - sj).abs() == 1 {
                0.04 + 0.015 * ((i * 7 + j * 11) % 16) as f32
            } else {
                1.0f32
            };
            values[i * n + j] = d;
            values[j * n + i] = d;
        }
    }
    let dist = DistanceMatrix::from_dense(n, species_check::K, species_check::SKETCH, values)
        .expect("dense cap matrix");
    let loaded = LoadedDistances::from_matrix(dist.clone(), "synthetic-cap");
    let cfg = EvalConfig {
        folds: 3,
        inner_folds: 3,
        forest: ForestParams {
            n_trees: 8,
            ..Default::default()
        },
        gbt: GbtParams {
            rounds: 8,
            ..Default::default()
        },
        screened_features: 10,
        lasso_lambdas: 5,
        ..Default::default()
    };

    let roles: Vec<Role> = groups
        .iter()
        .map(|&s| match s {
            0..=3 => Role::Test(0),
            4..=7 => Role::Test(1),
            8..=11 => Role::Test(2),
            12..=13 => Role::Train,
            _ => Role::Unused,
        })
        .collect();
    let eval_out = evaluate_assigned(
        "capstudy__drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &roles,
        3,
        &cfg,
    )
    .unwrap();
    let trains: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    matches!(roles[i], Role::Test(g) if g != f) || roles[i] == Role::Train
                }),
            )
        })
        .collect();

    // Force cap outer test genomes on fold 0 for `rf`:
    // - u = 0 (study 0, d_outer = 1.0): maximal score 0.999 so margin alone strongly prefers calling it.
    // - other cap genomes on fold 0 (studies 0..3, d_outer = 1.0): exact boundary score 0.500
    //   (margin = 0.0) so cap decline MUST still attribute to OodMashDistance rather than UncertainScore!
    // - sub-cap genomes on fold 0 (study 3, d_outer < 1.0): high score 0.999 so all 15 are called.
    let mut outer_learners = eval_out.result.learners.clone();
    for lr in &mut outer_learners {
        if lr.learner == "rf" {
            for (p, &u) in eval_out.tested.iter().enumerate() {
                if eval_out.result.test_fold[p] == 0 {
                    lr.scores[p] = if u == 0 || groups[u] == 3 {
                        0.999
                    } else {
                        0.500
                    };
                }
            }
        }
    }

    let res = evaluate_split(
        "capstudy__drug",
        "capstudy",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &eval_out.tested,
        &eval_out.result.test_fold,
        &outer_learners,
        None,
        Some("f".repeat(64)),
        eval_out.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();

    // Compute exact per-fold sub-cap outer test counts so we can verify 0 cap genomes are called.
    let mut sub_cap_by_fold = [0usize; 3];
    let mut cap_by_fold = [0usize; 3];
    for f in 0..3 {
        let positions: Vec<usize> = (0..eval_out.tested.len())
            .filter(|&p| eval_out.result.test_fold[p] == f)
            .collect();
        let test_bits = Bits::from_indices(n, positions.iter().map(|&p| eval_out.tested[p]));
        let d_out = outer_nearest_distances(&dist, &trains[f], &test_bits).unwrap();
        for &p in &positions {
            let u = eval_out.tested[p];
            if d_out[u] < MASH_DISTANCE_CAP {
                sub_cap_by_fold[f] += 1;
            } else {
                cap_by_fold[f] += 1;
            }
        }
    }
    assert!(
        cap_by_fold[0] >= 45 && cap_by_fold[1] >= 30 && cap_by_fold[2] >= 30,
        "test setup must contain cap outer test genomes on every fold: {cap_by_fold:?}"
    );
    let total_sub_cap: usize = sub_cap_by_fold.iter().sum();

    for lr in &res.learners {
        for cal in &lr.calibrations {
            assert_eq!(cal.inner_folds_run, 3);
            assert_eq!(cal.inner_grouping, "study");
            for thr in &cal.thresholds {
                let tau_d = thr.tau_distance.expect("tau_distance present");
                assert!(
                    tau_d < MASH_DISTANCE_CAP,
                    "F6: {} fold {} c={} tau_distance={} must be < 1.0",
                    lr.learner,
                    cal.fold,
                    thr.target_coverage,
                    tau_d
                );
            }
        }
        for pname in ["mash_distance", "margin_plus_distance"] {
            let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
            assert!(pol.available);
            // Check BOTH c = 1.0 (rung 0) AND c = 0.85 (rung 3) AND every rung!
            for pt in &pol.calibrated_operating_point {
                assert!(
                    pt.accounting.called <= total_sub_cap,
                    "F6: {} {pname} c={} called {} > {} sub-cap genomes (cap genome was called!)",
                    lr.learner,
                    pt.target_coverage,
                    pt.accounting.called,
                    total_sub_cap
                );
                for f in 0..3 {
                    let fc = &pt.folds[f];
                    assert!(
                        fc.called <= sub_cap_by_fold[f],
                        "F6: {} {pname} c={} fold {f} called {} > {} sub-cap",
                        lr.learner,
                        pt.target_coverage,
                        fc.called,
                        sub_cap_by_fold[f]
                    );
                    // On every non-null fold and every coverage rung, every cap genome must be
                    // declined as ood_mash_distance (never called and never attributed to uncertain_score).
                    if fc.abstain_reasons.null_fit == 0 {
                        assert!(
                            fc.abstain_reasons.ood_mash_distance >= cap_by_fold[f],
                            "F6: {} {pname} c={} fold {f} ood_mash_distance={} < cap count {}",
                            lr.learner,
                            pt.target_coverage,
                            fc.abstain_reasons.ood_mash_distance,
                            cap_by_fold[f]
                        );
                    }
                    // On c = 1.0 for non-null folds, every sub-cap genome is called and every cap genome declined.
                    if pt.target_coverage >= 1.0 && fc.abstain_reasons.null_fit == 0 {
                        assert_eq!(
                            fc.called, sub_cap_by_fold[f],
                            "F6: {} {pname} c=1.0 fold {f} should call all sub-cap genomes and 0 cap genomes",
                            lr.learner
                        );
                        assert_eq!(
                            fc.abstain_reasons.ood_mash_distance, cap_by_fold[f],
                            "F6: {} {pname} c=1.0 fold {f} must attribute every cap decline to ood_mash_distance",
                            lr.learner
                        );
                    }
                }
            }
        }
    }

    let check_train_side_bounds = |label: &str,
                                   res_in: &SelectiveResult,
                                   dist_in: &DistanceMatrix|
     -> usize {
        let mut zero_wd_spanning_ties = 0usize;
        let study_groups: Vec<u32> = (0..n)
            .map(|i| match roles[i] {
                Role::Test(f) => f as u32,
                Role::Train => 3u32,
                Role::Unused => u32::MAX,
            })
            .collect();
        for (f, train) in trains.iter().enumerate() {
            let train_n = train.count() as usize;
            let inner_oof = collect_inner_oof(
                "capstudy__drug",
                "study-whole",
                &x,
                &y,
                Some(&study_groups),
                None,
                train,
                f,
                3,
                eval_out.min_support,
                &cfg,
            );
            let d_in = inner_nearest_distances(dist_in, train, &inner_oof.inner_fold).unwrap();
            let train_idx: Vec<usize> = train.iter_ones().collect();
            let sub_cap_train = train_idx
                .iter()
                .filter(|&&i| d_in[i] < MASH_DISTANCE_CAP)
                .count();
            for (li, lr) in res_in.learners.iter().enumerate() {
                let cal = &lr.calibrations[f];
                let jm = cal.joint_model.as_ref().expect("joint_model present");
                let oof = &inner_oof.learners[li];
                assert!(oof.error.is_none());
                let j_confs: Vec<(f64, f64)> = train_idx
                    .iter()
                    .map(|&i| {
                        let m = (oof.scores[i] - 0.5).abs();
                        (jm.confidence(m, d_in[i]), d_in[i])
                    })
                    .collect();
                let mut sub_cap_confs: Vec<f64> = j_confs
                    .iter()
                    .filter_map(|&(conf, d)| (d < MASH_DISTANCE_CAP).then_some(conf))
                    .collect();
                sub_cap_confs.sort_by(|a, b| b.total_cmp(a));
                for thr in &cal.thresholds {
                    if thr.target_coverage >= 1.0 {
                        continue;
                    }
                    let k = retention_count(thr.target_coverage, train_n);
                    let tau_d = thr.tau_distance.unwrap();
                    let tau_j = thr.tau_joint.unwrap();
                    let dist_called = train_idx
                        .iter()
                        .filter(|&&i| d_in[i] < MASH_DISTANCE_CAP && d_in[i] <= tau_d)
                        .count();
                    assert!(
                        dist_called <= k && dist_called <= sub_cap_train,
                        "{label}: {} fold {f} c={} mash_distance train called {dist_called} > min(k={k}, m={sub_cap_train})",
                        lr.learner,
                        thr.target_coverage
                    );
                    let joint_called = j_confs
                        .iter()
                        .filter(|&&(conf, d)| d < MASH_DISTANCE_CAP && conf >= tau_j)
                        .count();
                    assert!(
                        joint_called <= k && joint_called <= sub_cap_train,
                        "{label}: {} fold {f} c={} margin_plus_distance train called {joint_called} > min(k={k}, m={sub_cap_train}) (w_m={}, w_d={})",
                        lr.learner,
                        thr.target_coverage,
                        jm.weight_margin,
                        jm.weight_distance
                    );
                    if jm.weight_distance == 0.0
                        && jm.weight_margin > 0.0
                        && k > 0
                        && k < sub_cap_confs.len()
                        && sub_cap_confs[k - 1] == sub_cap_confs[k]
                    {
                        zero_wd_spanning_ties += 1;
                        assert!(
                            joint_called < k,
                            "{label}: {} fold {f} c={} spanning tie with w_d==0,w_m>0 must strictly decline tied block ({joint_called} < {k})",
                            lr.learner,
                            thr.target_coverage
                        );
                    }
                }
            }
        }
        zero_wd_spanning_ties
    };

    check_train_side_bounds("cap-study", &res, &dist);

    // Also verify non-cap tied block spanning keep rank inside evaluate_split:
    // Set all between-study distances to a constant non-cap value 0.25 so every
    // training genome's d_inner == 0.25 (tied block starting at index 0, AND
    // forcing w_d == 0.0 with w_m > 0.0 for non-SCM learners!).
    // At c = 0.85, mash_distance MUST decline the tied block (0 called, never 180!),
    // and margin_plus_distance MUST keep training-side calls <= k even when w_d == 0 && w_m > 0.
    let mut tied_vals = vec![0.0f32; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = if groups[i] == groups[j] { 0.005 } else { 0.25 };
            tied_vals[i * n + j] = d;
            tied_vals[j * n + i] = d;
        }
    }
    let tied_dist =
        DistanceMatrix::from_dense(n, species_check::K, species_check::SKETCH, tied_vals)
            .expect("dense tied matrix");
    let loaded_tied = LoadedDistances::from_matrix(tied_dist.clone(), "synthetic-tied");
    let res_tied = evaluate_split(
        "capstudy__drug",
        "capstudy",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &eval_out.tested,
        &eval_out.result.test_fold,
        &outer_learners,
        None,
        Some("e".repeat(64)),
        eval_out.min_support,
        &cfg,
        &loaded_tied,
    )
    .unwrap();
    let zero_wd_ties = check_train_side_bounds("const-tied", &res_tied, &tied_dist);
    assert!(
        zero_wd_ties > 0,
        "const-tied layout must exercise spanning ties under w_d == 0 && w_m > 0"
    );
    for lr in &res_tied.learners {
        let pt85_d = &lr
            .policies
            .iter()
            .find(|p| p.policy == "mash_distance")
            .unwrap()
            .calibrated_operating_point[3];
        assert_eq!(
            pt85_d.accounting.called, 0,
            "F6: {} mash_distance non-cap tied block spanning keep rank from index 0 must call 0",
            lr.learner
        );
    }
    let scm_tied = res_tied
        .learners
        .iter()
        .find(|l| l.learner == "scm")
        .unwrap();
    for pname in ["mash_distance", "margin_plus_distance"] {
        let pt85 = &scm_tied
            .policies
            .iter()
            .find(|p| p.policy == pname)
            .unwrap()
            .calibrated_operating_point[3];
        assert_eq!(
            pt85.accounting.called, 0,
            "F6: {pname} non-cap tied block spanning keep rank from index 0 must call 0, not over-call"
        );
    }
}

/// Ruling 92 Findings 1 & 3 integration test:
/// 1. Study-split cap-shift layout (240 genomes in 16 studies of 15, 12 test studies
///    in 3 round-robin folds of 60 = 180 tested, 2 train-only studies = 30, 2 unused = 30):
///    folds 1 and 2 have 30 of 150 training genomes at cap 1.0 (`m = 120 < k = 127` at 0.85)
///    while 0 of 180 outer test genomes sit at cap 1.0. Verifies training calibrated calls
///    stay <= min(k, m), pins the exact 5-learner x 4-policy calibrated called table at 0.85
///    (153 asked) documented in docs/selective-calling.md, and verifies matched_coverage calls
///    exact 153 of 180 in all 20 cells.
/// 2. Matched-layer cap behavior (Ruling 92 Finding 3 / Ruling 98 Finding 1): calibrated
///    distance rules call 0 cap genomes; in matched_coverage, `mash_distance` ranks by
///    `-d_outer` and never calls a cap genome while any sub-cap genome stays uncalled,
///    whereas `margin_plus_distance` ranks by combined confidence score and can call a
///    high-margin cap genome while a lower-confidence sub-cap genome stays uncalled.
#[test]
fn study_split_cap_shift_and_matched_layer_cap_behavior() {
    let n = 240usize;
    let y = Bits::from_indices(n, (0..n).filter(|i| i % 3 == 0));
    let groups: Vec<u32> = (0..n as u32).map(|i| i / 15).collect(); // 16 studies of 15
    let mut rng = ChaCha8Rng::seed_from_u64(20261130);
    let mut x = BitMatrix::with_cols(n);
    for f in 0..10 {
        let present: Vec<usize> = (0..n)
            .filter(|&i| {
                if f < 4 {
                    y.contains(i) != rng.random_bool(0.16)
                } else {
                    rng.random_bool(0.45)
                }
            })
            .collect();
        x.push_row(Bits::from_indices(n, present).words());
    }
    let mut values = vec![0.0f32; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let si = groups[i] as i32;
            let sj = groups[j] as i32;
            let d = if si == sj {
                0.004 + 0.001 * ((i + j) % 5) as f32
            } else if (si - sj).abs() == 1 {
                0.04 + 0.015 * ((i * 7 + j * 11) % 16) as f32
            } else {
                1.0f32
            };
            values[i * n + j] = d;
            values[j * n + i] = d;
        }
    }
    let dist = DistanceMatrix::from_dense(n, species_check::K, species_check::SKETCH, values)
        .expect("dense cap-shift matrix");
    let loaded = LoadedDistances::from_matrix(dist.clone(), "synthetic-cap-shift");
    let cfg = EvalConfig {
        folds: 3,
        inner_folds: 3,
        forest: ForestParams {
            n_trees: 8,
            ..Default::default()
        },
        gbt: GbtParams {
            rounds: 8,
            ..Default::default()
        },
        screened_features: 10,
        lasso_lambdas: 5,
        ..Default::default()
    };

    // Part 1: Round-robin study assignment (s % 3 for s in 0..12), Train = {12, 13}, Unused = {14, 15}.
    // Outer test cap counts = [0, 0, 0]; inner training cap counts = [15, 30, 30] of 150.
    let roles: Vec<Role> = groups
        .iter()
        .map(|&s| match s {
            0..=11 => Role::Test((s % 3) as usize),
            12..=13 => Role::Train,
            _ => Role::Unused,
        })
        .collect();
    let eval_out = evaluate_assigned(
        "capshift__drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &roles,
        3,
        &cfg,
    )
    .unwrap();
    let trains: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    matches!(roles[i], Role::Test(g) if g != f) || roles[i] == Role::Train
                }),
            )
        })
        .collect();
    let res = evaluate_split(
        "capshift__drug",
        "capshift",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &eval_out.tested,
        &eval_out.result.test_fold,
        &eval_out.result.learners,
        None,
        Some("c".repeat(64)),
        eval_out.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();

    // Verify 0 of 180 outer test genomes sit at cap 1.0, while folds 1 and 2 have 30 of 150 training genomes at cap 1.0.
    let study_groups: Vec<u32> = (0..n)
        .map(|i| match roles[i] {
            Role::Test(f) => f as u32,
            Role::Train => 3u32,
            Role::Unused => u32::MAX,
        })
        .collect();
    let mut train_cap_by_fold = [0usize; 3];
    for f in 0..3 {
        let positions: Vec<usize> = (0..eval_out.tested.len())
            .filter(|&p| eval_out.result.test_fold[p] == f)
            .collect();
        let test_bits = Bits::from_indices(n, positions.iter().map(|&p| eval_out.tested[p]));
        let d_out = outer_nearest_distances(&dist, &trains[f], &test_bits).unwrap();
        let outer_cap = positions
            .iter()
            .filter(|&&p| d_out[eval_out.tested[p]] >= MASH_DISTANCE_CAP)
            .count();
        assert_eq!(outer_cap, 0, "fold {f} must have 0 cap test genomes");

        let inner_oof = collect_inner_oof(
            "capshift__drug",
            "study-whole",
            &x,
            &y,
            Some(&study_groups),
            None,
            &trains[f],
            f,
            3,
            eval_out.min_support,
            &cfg,
        );
        let d_in = inner_nearest_distances(&dist, &trains[f], &inner_oof.inner_fold).unwrap();
        let train_idx: Vec<usize> = trains[f].iter_ones().collect();
        train_cap_by_fold[f] = train_idx
            .iter()
            .filter(|&&i| d_in[i] >= MASH_DISTANCE_CAP)
            .count();
        let sub_cap_train = train_idx.len() - train_cap_by_fold[f];
        for (li, lr) in res.learners.iter().enumerate() {
            let cal = &lr.calibrations[f];
            let jm = cal.joint_model.as_ref().unwrap();
            let oof = &inner_oof.learners[li];
            for thr in &cal.thresholds {
                if thr.target_coverage >= 1.0 {
                    continue;
                }
                let k = retention_count(thr.target_coverage, train_idx.len());
                let dist_called = train_idx
                    .iter()
                    .filter(|&&i| {
                        d_in[i] < MASH_DISTANCE_CAP && d_in[i] <= thr.tau_distance.unwrap()
                    })
                    .count();
                let joint_called = train_idx
                    .iter()
                    .filter(|&&i| {
                        d_in[i] < MASH_DISTANCE_CAP
                            && jm.confidence((oof.scores[i] - 0.5).abs(), d_in[i])
                                >= thr.tau_joint.unwrap()
                    })
                    .count();
                assert!(dist_called <= k && dist_called <= sub_cap_train);
                assert!(joint_called <= k && joint_called <= sub_cap_train);
            }
        }
    }
    assert_eq!(train_cap_by_fold, [15, 30, 30]);

    // Pin the exact post-Finding-2 study-split cap-shift table at c = 0.85 (153 of 180 asked)
    // documented in docs/selective-calling.md:48 across all 5 learners x 4 policies.
    let want_cal85: [(&str, [usize; 4]); 5] = [
        ("scm", [149, 180, 179, 179]),
        ("cart", [149, 133, 179, 120]),
        ("rf", [149, 153, 179, 175]),
        ("gbt", [149, 155, 179, 173]),
        ("lasso", [149, 153, 179, 172]),
    ];
    let policy_names = [
        "outcome_blind",
        "score_margin",
        "mash_distance",
        "margin_plus_distance",
    ];
    for (lr, (want_learner, want_counts)) in res.learners.iter().zip(want_cal85.iter()) {
        assert_eq!(lr.learner, *want_learner);
        for (pi, &pname) in policy_names.iter().enumerate() {
            let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
            let cal85 = &pol.calibrated_operating_point[3];
            let mat85 = &pol.matched_coverage[3];
            assert_eq!(cal85.target_coverage, PRIMARY_COVERAGE);
            assert_eq!(cal85.accounting.n, 180);
            assert_eq!(
                cal85.accounting.called, want_counts[pi],
                "{} {pname} calibrated called at 0.85 changed",
                lr.learner
            );
            assert_eq!(
                mat85.accounting.called, 153,
                "{} {pname} matched_coverage at 0.85 must equal 153 of 180",
                lr.learner
            );
        }
    }

    // Part 2 (Ruling 92 Finding 3 / Ruling 98 Finding 1): Matched-layer cap ordering on
    // contiguous study folds (`capblock`: fold 0 has 15 sub-cap / 45 cap; folds 1 and 2 each
    // have 30 sub-cap / 30 cap outer test genomes).
    let block_roles: Vec<Role> = groups
        .iter()
        .map(|&s| match s {
            0..=3 => Role::Test(0),
            4..=7 => Role::Test(1),
            8..=11 => Role::Test(2),
            12..=13 => Role::Train,
            _ => Role::Unused,
        })
        .collect();
    let block_eval = evaluate_assigned(
        "capblock__drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &block_roles,
        3,
        &cfg,
    )
    .unwrap();
    let block_trains: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    matches!(block_roles[i], Role::Test(g) if g != f)
                        || block_roles[i] == Role::Train
                }),
            )
        })
        .collect();
    let block_res = evaluate_split(
        "capblock__drug",
        "capblock",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &block_trains,
        &block_eval.tested,
        &block_eval.result.test_fold,
        &block_eval.result.learners,
        None,
        Some("d".repeat(64)),
        block_eval.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();
    let mut block_fold_pos: Vec<Vec<usize>> = Vec::with_capacity(3);
    let mut block_d_out: Vec<Vec<f64>> = Vec::with_capacity(3);
    let mut subcap_by_fold = [0usize; 3];
    for f in 0..3 {
        let positions: Vec<usize> = (0..block_eval.tested.len())
            .filter(|&p| block_eval.result.test_fold[p] == f)
            .collect();
        let test_bits = Bits::from_indices(n, positions.iter().map(|&p| block_eval.tested[p]));
        let d_out = outer_nearest_distances(&dist, &block_trains[f], &test_bits).unwrap();
        subcap_by_fold[f] = positions
            .iter()
            .filter(|&&p| d_out[block_eval.tested[p]] < MASH_DISTANCE_CAP)
            .count();
        block_fold_pos.push(positions);
        block_d_out.push(d_out);
    }
    assert_eq!(subcap_by_fold, [15, 30, 30]);

    let mut joint_early_cap_rungs = 0usize;
    let mut joint_early_cap_enough_subcap = 0usize;
    for (li, lr) in block_res.learners.iter().enumerate() {
        let outer_lr = &block_eval.result.learners[li];
        for pname in ["mash_distance", "margin_plus_distance"] {
            let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
            let cal_f0 = &pol.calibrated_operating_point[3].folds[0];
            let mat_f0 = &pol.matched_coverage[3].folds[0];
            // Fold 0 has 15 sub-cap and 45 cap outer test genomes; floor(0.85 * 60) = 51.
            // Calibrated calling never calls cap genomes (<= 15). In matched_coverage,
            // mash_distance ranks by `-d_outer` so cap genomes are called only after all 15
            // sub-cap genomes (exact 15 sub-cap + 36 cap), whereas margin_plus_distance ranks
            // by combined confidence score with no cap exclusion and can call cap genomes
            // before lower-confidence sub-cap genomes.
            assert!(cal_f0.called <= 15);
            assert_eq!(mat_f0.called, 51);

            for (ci, &target_c) in COVERAGE_LADDER.iter().enumerate() {
                for f in 0..3 {
                    let positions = &block_fold_pos[f];
                    let d_out = &block_d_out[f];
                    let cal = &lr.calibrations[f];
                    let thr = &cal.thresholds[ci];
                    let jm = cal.joint_model.as_ref().unwrap();
                    let keep = retention_count(target_c, positions.len());
                    let subcap_n = subcap_by_fold[f];

                    // Verify calibrated calling calls 0 cap genomes and matches block_res.
                    let outer_null = matches!(lr.learner.as_str(), "gbt" | "lasso")
                        && outer_lr.fold_complexity.get(f).is_some_and(|&c| c == 0.0);
                    let mut cal_called = 0usize;
                    let mut cal_cap_called = 0usize;
                    let mut candidates: Vec<(usize, f64)> = Vec::with_capacity(positions.len());
                    for &p in positions {
                        let u = block_eval.tested[p];
                        let s = outer_lr.scores[p];
                        let d = d_out[u];
                        let conf = if pname == "mash_distance" {
                            -d
                        } else {
                            jm.confidence((s - 0.5).abs(), d)
                        };
                        candidates.push((u, conf));
                        let is_cal_call = if pname == "mash_distance" {
                            d < MASH_DISTANCE_CAP
                                && (target_c >= 1.0 || d <= thr.tau_distance.unwrap())
                        } else {
                            !outer_null
                                && d < MASH_DISTANCE_CAP
                                && (target_c >= 1.0 || conf >= thr.tau_joint.unwrap())
                        };
                        if is_cal_call {
                            cal_called += 1;
                            if d >= MASH_DISTANCE_CAP {
                                cal_cap_called += 1;
                            }
                        }
                    }
                    assert_eq!(
                        cal_cap_called, 0,
                        "{} {pname} f={f} c={target_c}",
                        lr.learner
                    );
                    assert_eq!(
                        cal_called, pol.calibrated_operating_point[ci].folds[f].called,
                        "{} {pname} f={f} c={target_c} calibrated count mismatch",
                        lr.learner
                    );

                    // Verify matched_coverage decisions reproduce block_res counts and check cap order.
                    let kept =
                        select_matched_coverage(&candidates, target_c, cfg.seed, "study-whole", f);
                    let mut mat_tally = CallTally::default();
                    let mut cap_called = 0usize;
                    let mut subcap_uncalled = 0usize;
                    for (local_i, &p) in positions.iter().enumerate() {
                        let u = block_eval.tested[p];
                        let d = d_out[u];
                        let truth_r = y.contains(u);
                        let pred_r = outer_lr.scores[p] >= 0.5;
                        if kept[local_i] {
                            mat_tally.record_call(truth_r, pred_r);
                            if d >= MASH_DISTANCE_CAP {
                                cap_called += 1;
                            }
                        } else {
                            mat_tally.record_abstain(truth_r, AbstainReason::OodMashDistance);
                            if d < MASH_DISTANCE_CAP {
                                subcap_uncalled += 1;
                            }
                        }
                    }
                    let got_mat = &pol.matched_coverage[ci].folds[f];
                    let expected_mat = mat_tally.fold_counts(f);
                    assert_eq!(got_mat.called, expected_mat.called);
                    assert_eq!(got_mat.tp, expected_mat.tp);
                    assert_eq!(got_mat.fp, expected_mat.fp);
                    assert_eq!(got_mat.tn, expected_mat.tn);
                    assert_eq!(got_mat.fn_, expected_mat.fn_);

                    if pname == "mash_distance" {
                        assert!(
                            !(cap_called > 0 && subcap_uncalled > 0),
                            "matched mash_distance called {cap_called} cap while {subcap_uncalled} sub-cap stayed uncalled ({} f={f} c={target_c})",
                            lr.learner
                        );
                        if keep <= subcap_n {
                            assert_eq!(cap_called, 0);
                        } else {
                            assert_eq!(subcap_uncalled, 0);
                            assert_eq!(cap_called, keep - subcap_n);
                        }
                    } else if cap_called > 0 && subcap_uncalled > 0 {
                        joint_early_cap_rungs += 1;
                        if subcap_n >= keep {
                            joint_early_cap_enough_subcap += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(
        joint_early_cap_rungs > 0,
        "matched margin_plus_distance must rank by joint confidence and call high-margin cap genomes before lower-confidence sub-cap genomes"
    );
    assert!(
        joint_early_cap_enough_subcap > 0,
        "matched margin_plus_distance must also call high-margin cap genomes even when >= floor(c * n_f) sub-cap genomes exist"
    );
}

/// Ruling 98 Finding 1 black-box `evaluate_split` test:
/// On fold 0 (30 resistant cap genomes with high margin, 30 susceptible sub-cap genomes
/// with low margin: 29 in 0.10..0.19 and 1 just below the cap at 0.95), `called_r` directly
/// counts called cap genomes and `called_s` directly counts called sub-cap genomes in
/// `evaluate_split`'s output:
/// - Calibrated `mash_distance` and `margin_plus_distance` call 0 cap genomes (`called_r == 0`)
///   on every rung including `c = 1.0`.
/// - Matched `mash_distance` never calls a cap genome while a sub-cap genome remains uncalled
///   (`called_s == 30 && called_r == 0` at `c = 0.50`, `called_s == 30 && called_r == keep - 30`
///   above `c = 0.50`).
/// - Matched `margin_plus_distance` ranks by combined confidence score with no cap exclusion,
///   so at `c = 0.50` (`keep = 30 == sub-cap count`) it calls high-margin cap genomes while
///   lower-confidence sub-cap genomes stay uncalled (`called_r > 0 && abstain_s > 0`).
#[test]
fn matched_layer_cap_ordering_differs_between_mash_and_joint_policies() {
    let n = 180usize;
    let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0)); // 90 R, 90 S
    let groups: Vec<u32> = (0..n as u32).map(|i| i / 6).collect(); // 30 lineages of 6 (3 R, 3 S each)
    let mut rng = ChaCha8Rng::seed_from_u64(20261202);
    let mut x = BitMatrix::with_cols(n);
    for feat in 0..10 {
        let present: Vec<usize> = (0..n)
            .filter(|&i| {
                if feat < 4 {
                    y.contains(i) != rng.random_bool(0.15)
                } else {
                    rng.random_bool(0.45)
                }
            })
            .collect();
        x.push_row(Bits::from_indices(n, present).words());
    }

    // Distance matrix:
    // - Inside T_0 (folds 1 and 2, i >= 60), pairwise distances vary in [0.005, 0.70]
    //   independently of label error so fit_joint_risk_model puts positive weight on margin.
    // - For fold 0 (i < 60), every R genome sits at cap distance 1.0 from all of T_0,
    //   while 29 S genomes sit strictly below cap (0.10..0.19) and 1 S genome (i == 59)
    //   sits just below the cap at 0.95 from T_0.
    let mut values = vec![0.0f32; n * n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = if i < 60 && j >= 60 {
                if y.contains(i) {
                    1.0f32
                } else if i == 59 {
                    0.95f32
                } else {
                    0.10 + 0.01 * (i % 10) as f32
                }
            } else if groups[i] == groups[j] {
                0.005f32
            } else {
                0.05 + 0.05 * ((groups[i] + groups[j]) % 14) as f32
            };
            values[i * n + j] = d;
            values[j * n + i] = d;
        }
    }
    let dist = DistanceMatrix::from_dense(n, species_check::K, species_check::SKETCH, values)
        .expect("dense matched-cap matrix");
    let loaded = LoadedDistances::from_matrix(dist.clone(), "synthetic-matched-cap");
    let cfg = fast_cfg();

    let roles: Vec<Role> = groups
        .iter()
        .map(|&g| Role::Test((g / 10) as usize))
        .collect();
    let eval_out = evaluate_assigned(
        "matchedcap__drug",
        "matched-cap",
        &x,
        &y,
        &groups,
        &[],
        &roles,
        3,
        &cfg,
    )
    .unwrap();
    let trains: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| matches!(roles[i], Role::Test(g) if g != f)),
            )
        })
        .collect();

    // Verify fold 0 outer test distances: exact 30 cap (all R) and 30 sub-cap (all S),
    // including 1 sub-cap genome strictly in (0.90, MASH_DISTANCE_CAP) at 0.95.
    let f0_pos: Vec<usize> = (0..eval_out.tested.len())
        .filter(|&p| eval_out.result.test_fold[p] == 0)
        .collect();
    assert_eq!(f0_pos.len(), 60);
    let f0_bits = Bits::from_indices(n, f0_pos.iter().map(|&p| eval_out.tested[p]));
    let f0_d_out = outer_nearest_distances(&dist, &trains[0], &f0_bits).unwrap();
    let mut near_cap_sub = 0usize;
    for &p in &f0_pos {
        let u = eval_out.tested[p];
        if y.contains(u) {
            assert!(f0_d_out[u] >= MASH_DISTANCE_CAP);
        } else {
            assert!(f0_d_out[u] < MASH_DISTANCE_CAP);
            if f0_d_out[u] > 0.90 && (f0_d_out[u] - 0.95).abs() < 1e-6 {
                near_cap_sub += 1;
            }
        }
    }
    assert_eq!(near_cap_sub, 1);

    // Supply high outer margin on fold-0 cap (R) genomes and low outer margin on fold-0
    // sub-cap (S) genomes for non-binary learners; calibration on T_0 never reads these.
    let mut learners = eval_out.result.learners.clone();
    for lr in &mut learners {
        if lr.learner == "scm" {
            continue;
        }
        for &p in &f0_pos {
            let u = eval_out.tested[p];
            lr.scores[p] = if y.contains(u) { 0.99 } else { 0.49 };
        }
    }

    let res = evaluate_split(
        "matchedcap__drug",
        "matchedcap",
        "drug",
        "matched-cap",
        &x,
        &y,
        &groups,
        &[],
        &trains,
        &eval_out.tested,
        &eval_out.result.test_fold,
        &learners,
        None,
        Some("e".repeat(64)),
        eval_out.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();

    let mut joint_verified_learners = 0usize;
    for lr in &res.learners {
        let mash_pol = lr
            .policies
            .iter()
            .find(|p| p.policy == "mash_distance")
            .unwrap();
        let joint_pol = lr
            .policies
            .iter()
            .find(|p| p.policy == "margin_plus_distance")
            .unwrap();

        // 1. Calibrated calling excludes every cap genome (all R on fold 0) on every rung.
        for (ci, &target_c) in COVERAGE_LADDER.iter().enumerate() {
            let mash_cal_f0 = &mash_pol.calibrated_operating_point[ci].folds[0];
            let joint_cal_f0 = &joint_pol.calibrated_operating_point[ci].folds[0];
            assert_eq!(
                mash_cal_f0.called_r, 0,
                "{} calibrated mash_distance called a cap genome at c={target_c}",
                lr.learner
            );
            assert_eq!(
                joint_cal_f0.called_r, 0,
                "{} calibrated margin_plus_distance called a cap genome at c={target_c}",
                lr.learner
            );
            assert!(mash_cal_f0.abstain_reasons.ood_mash_distance >= 30);
            assert!(joint_cal_f0.abstain_reasons.ood_mash_distance >= 30);

            // 2. Matched mash_distance never calls a cap (R) genome before all 30 sub-cap (S).
            let keep = retention_count(target_c, 60);
            let mash_mat_f0 = &mash_pol.matched_coverage[ci].folds[0];
            assert_eq!(mash_mat_f0.called, keep);
            if keep <= 30 {
                assert_eq!(
                    mash_mat_f0.called_r, 0,
                    "{} matched mash_distance called cap genome at c={target_c} with sub-cap uncalled",
                    lr.learner
                );
                assert_eq!(mash_mat_f0.called_s, keep);
            } else {
                assert_eq!(mash_mat_f0.called_s, 30);
                assert_eq!(mash_mat_f0.called_r, keep - 30);
            }
        }

        // 3. Matched margin_plus_distance follows joint confidence score: at c = 0.50
        // (keep = 30 == sub-cap count), high-margin cap genomes outrank lower-confidence
        // sub-cap genomes, while calibrated margin_plus_distance calls 0 cap genomes.
        let jm = lr.calibrations[0].joint_model.as_ref().unwrap();
        if lr.learner != "scm"
            && jm.confidence(0.49, 1.0)
                > jm.confidence(0.01, 0.10)
                    .max(jm.confidence(0.01, 0.19))
                    .max(jm.confidence(0.01, 0.95))
        {
            let idx_50 = COVERAGE_LADDER
                .iter()
                .position(|&c| (c - 0.50).abs() < 1e-12)
                .unwrap();
            let joint_mat_50 = &joint_pol.matched_coverage[idx_50].folds[0];
            let joint_cal_50 = &joint_pol.calibrated_operating_point[idx_50].folds[0];
            assert_eq!(joint_mat_50.called, 30);
            assert_eq!(
                joint_mat_50.called_r, 30,
                "{} matched margin_plus_distance must call high-margin cap genomes by joint confidence",
                lr.learner
            );
            assert_eq!(joint_mat_50.called_s, 0);
            assert_eq!(joint_mat_50.abstain_s, 30);
            assert_eq!(joint_cal_50.called_r, 0);
            joint_verified_learners += 1;
        }
    }
    assert!(
        joint_verified_learners >= 3,
        "expected at least 3 learners (rf/gbt/lasso/cart) with high-margin cap outranking low-margin sub-cap, got {joint_verified_learners}"
    );
}

/// F1, F2, N24, N25, N27, N28, N29 integration test:
/// Tests all 3 study-fold layouts from rvk209c (study-whole with train-only studies,
/// 3 study test folds with no train-only study, 2 study test folds with no train-only
/// study) plus lineage, random, and random-with-duplicates end-to-end through `evaluate_split`.
#[test]
fn study_split_layouts_record_inner_folds_run_and_grouping_end_to_end() {
    let (x, y, groups, dist) = synthetic_cohort();
    let n = x.cols; // 150 genomes in 30 lineages of 5
    let loaded = LoadedDistances::from_matrix(dist, "synthetic");
    let cfg = EvalConfig {
        folds: 3,
        inner_folds: 3,
        forest: ForestParams {
            n_trees: 6,
            ..Default::default()
        },
        gbt: GbtParams {
            rounds: 6,
            ..Default::default()
        },
        screened_features: 8,
        lasso_lambdas: 4,
        ..Default::default()
    };

    // Layout 1: study-whole with 3 test folds (lineages 0..24) + train-only studies (24..30).
    // Expect inner_folds_run == 3, inner_grouping == "study" on every outer fold (kills N25, N28).
    let roles1: Vec<Role> = groups
        .iter()
        .map(|&g| {
            if g < 8 {
                Role::Test(0)
            } else if g < 16 {
                Role::Test(1)
            } else if g < 24 {
                Role::Test(2)
            } else {
                Role::Train
            }
        })
        .collect();
    let eval1 = evaluate_assigned(
        "s1__drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &roles1,
        3,
        &cfg,
    )
    .unwrap();
    let trains1: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| {
                    matches!(roles1[i], Role::Test(g) if g != f) || roles1[i] == Role::Train
                }),
            )
        })
        .collect();
    let res1 = evaluate_split(
        "s1__drug",
        "s1",
        "drug",
        "study-whole",
        &x,
        &y,
        &groups,
        &[],
        &trains1,
        &eval1.tested,
        &eval1.result.test_fold,
        &eval1.result.learners,
        None,
        Some("1".repeat(64)),
        eval1.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();
    for lr in &res1.learners {
        assert_eq!(lr.calibrations.len(), 3);
        for cal in &lr.calibrations {
            assert_eq!(cal.inner_folds_run, 3, "layout 1 fold {}", cal.fold);
            assert_eq!(cal.inner_grouping, "study", "layout 1 fold {}", cal.fold);
            assert!(cal.inner_unavailable_reason.is_none());
        }
    }

    // Layout 2: `study-no-train3` (`study-*`) with 3 study test folds and NO train-only study.
    // Expect step-down to inner_folds_run == 2, inner_grouping == "study" (kills N24, N27, F1).
    let roles2: Vec<Role> = groups
        .iter()
        .map(|&g| Role::Test((g / 10) as usize))
        .collect();
    let eval2 = evaluate_assigned(
        "s2__drug",
        "study-no-train3",
        &x,
        &y,
        &groups,
        &[],
        &roles2,
        3,
        &cfg,
    )
    .unwrap();
    let trains2: Vec<Bits> = (0..3)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| matches!(roles2[i], Role::Test(g) if g != f)),
            )
        })
        .collect();
    let res2 = evaluate_split(
        "s2__drug",
        "s2",
        "drug",
        "study-no-train3",
        &x,
        &y,
        &groups,
        &[],
        &trains2,
        &eval2.tested,
        &eval2.result.test_fold,
        &eval2.result.learners,
        None,
        Some("2".repeat(64)),
        eval2.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();
    for lr in &res2.learners {
        assert_eq!(lr.calibrations.len(), 3);
        for cal in &lr.calibrations {
            assert_eq!(cal.inner_folds_run, 2, "layout 2 fold {}", cal.fold);
            assert_eq!(cal.inner_grouping, "study", "layout 2 fold {}", cal.fold);
            assert!(cal.inner_unavailable_reason.is_none());
        }
    }

    // Layout 3: `study-no-train2` (`study-*`) with 2 study test folds and NO train-only study.
    // Expect fallback to lineage groups with inner_folds_run == 3, inner_grouping == "lineage",
    // and all policies available (kills N24, N29, F2).
    let roles3: Vec<Role> = groups
        .iter()
        .map(|&g| Role::Test((g / 15) as usize))
        .collect();
    let eval3 = evaluate_assigned(
        "s3__drug",
        "study-no-train2",
        &x,
        &y,
        &groups,
        &[],
        &roles3,
        2,
        &cfg,
    )
    .unwrap();
    let trains3: Vec<Bits> = (0..2)
        .map(|f| {
            Bits::from_indices(
                n,
                (0..n).filter(|&i| matches!(roles3[i], Role::Test(g) if g != f)),
            )
        })
        .collect();
    let res3 = evaluate_split(
        "s3__drug",
        "s3",
        "drug",
        "study-no-train2",
        &x,
        &y,
        &groups,
        &[],
        &trains3,
        &eval3.tested,
        &eval3.result.test_fold,
        &eval3.result.learners,
        None,
        Some("3".repeat(64)),
        eval3.min_support,
        &cfg,
        &loaded,
    )
    .unwrap();
    for lr in &res3.learners {
        assert_eq!(lr.calibrations.len(), 2);
        for cal in &lr.calibrations {
            assert_eq!(cal.inner_folds_run, 3, "layout 3 fold {}", cal.fold);
            assert_eq!(cal.inner_grouping, "lineage", "layout 3 fold {}", cal.fold);
            assert!(
                cal.inner_unavailable_reason.is_none(),
                "N29: fallback to lineage must succeed without error: {:?}",
                cal.inner_unavailable_reason
            );
        }
        assert!(lr.policies.iter().all(|p| p.available));
    }
}

/// CLI tests for N17 (data change with current report), N18 (older format with
/// current report), and N20 (truncated unparsable selective file with current report).
#[test]
fn cli_rewrites_stale_data_old_format_and_truncated_selective_files() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().join("r");
    let root_fresh_changed = tmp.path().join("r_fresh_changed");
    write_cli_fixture(&root);
    write_cli_fixture(&root_fresh_changed);

    let sel = tmp.path().join("sel");
    let out_init = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_init.status.success(),
        "initial run failed: {}",
        String::from_utf8_lossy(&out_init.stderr)
    );

    let mero_lin = sel.join("synth__meropenem.lineage-s42.selective.json");
    let mero_rnd = sel.join("synth__meropenem.random-s42.selective.json");
    let orig_lin = std::fs::read(&mero_lin).unwrap();
    let orig_rnd = std::fs::read(&mero_rnd).unwrap();

    // N18: Older format ("grm-selective-v0") beside current report MUST be rewritten.
    let mut old_fmt: serde_json::Value = serde_json::from_slice(&orig_lin).unwrap();
    old_fmt["format"] = serde_json::Value::String("grm-selective-v0".into());
    std::fs::write(&mero_lin, serde_json::to_vec(&old_fmt).unwrap()).unwrap();

    let out_n18 = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_n18.status.success(),
        "N18 rerun failed: {}",
        String::from_utf8_lossy(&out_n18.stderr)
    );
    assert_eq!(
        std::fs::read(&mero_lin).unwrap(),
        orig_lin,
        "N18: older-format selective file was not rewritten against current report"
    );

    // N20: Truncated/unparsable file (100 bytes) beside current report MUST be rewritten.
    std::fs::write(&mero_rnd, &orig_rnd[..100]).unwrap();
    let out_n20 = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_n20.status.success(),
        "N20 rerun failed: {}",
        String::from_utf8_lossy(&out_n20.stderr)
    );
    assert_eq!(
        std::fs::read(&mero_rnd).unwrap(),
        orig_rnd,
        "N20: truncated selective file was not rewritten against current report"
    );

    // N17: Data change (swap 4 R and 4 S labels on meropenem with identical settings),
    // followed by a flag-off run (updates report, leaves selective dir untouched per F4),
    // followed by a flag-on run (current report, identical run_settings, DIFFERENT
    // companion_report_sha256 -> MUST rewrite both meropenem selective files!).
    let mutate_mero_labels = |data_root: &std::path::Path| {
        let p_path = Layout::new(data_root).curated().join("phenotypes.jsonl");
        let text = std::fs::read_to_string(&p_path).unwrap();
        let mut r_swapped = 0usize;
        let mut s_swapped = 0usize;
        let mut out_lines = Vec::new();
        for line in text.lines() {
            let mut rec: Phenotype = serde_json::from_str(line).unwrap();
            if rec.antibiotic == "meropenem" {
                match rec.label {
                    Some(Call::R) if r_swapped < 4 => {
                        rec.label = Some(Call::S);
                        rec.reported = Some(Call::S);
                        r_swapped += 1;
                    }
                    Some(Call::S) if s_swapped < 4 => {
                        rec.label = Some(Call::R);
                        rec.reported = Some(Call::R);
                        s_swapped += 1;
                    }
                    _ => {}
                }
            }
            out_lines.push(serde_json::to_string(&rec).unwrap());
        }
        assert_eq!((r_swapped, s_swapped), (4, 4));
        std::fs::write(&p_path, out_lines.join("\n")).unwrap();
    };
    mutate_mero_labels(&root);
    mutate_mero_labels(&root_fresh_changed);

    // Flag-off run updates the standard report on the mutated data while leaving `sel` untouched.
    let out_off = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
        ],
        Some("1"),
    );
    assert!(
        out_off.status.success(),
        "N17 flag-off run failed: {}",
        String::from_utf8_lossy(&out_off.stderr)
    );
    // Confirm F4: flag-off left old selective files in place.
    assert_eq!(std::fs::read(&mero_lin).unwrap(), orig_lin);
    assert_eq!(std::fs::read(&mero_rnd).unwrap(), orig_rnd);

    // Flag-on rerun against the now-current updated report MUST detect companion_report_sha256 mismatch.
    let out_n17 = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_n17.status.success(),
        "N17 flag-on rerun failed: {}",
        String::from_utf8_lossy(&out_n17.stderr)
    );

    // Fresh run on the mutated data for byte-for-byte comparison.
    let sel_fresh = tmp.path().join("sel_fresh");
    let out_fresh = run_grm(
        &[
            "--data",
            root_fresh_changed.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel_fresh.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_fresh.status.success(),
        "fresh changed run failed: {}",
        String::from_utf8_lossy(&out_fresh.stderr)
    );

    let new_lin = std::fs::read(&mero_lin).unwrap();
    let new_rnd = std::fs::read(&mero_rnd).unwrap();
    assert_ne!(
        new_lin, orig_lin,
        "N17: stale lineage file was not rewritten after data change"
    );
    assert_ne!(
        new_rnd, orig_rnd,
        "N17: stale random file was not rewritten after data change"
    );
    assert_eq!(
        new_lin,
        std::fs::read(sel_fresh.join("synth__meropenem.lineage-s42.selective.json")).unwrap(),
        "N17: rewritten lineage file differs from fresh run on changed data"
    );
    assert_eq!(
        new_rnd,
        std::fs::read(sel_fresh.join("synth__meropenem.random-s42.selective.json")).unwrap(),
        "N17: rewritten random file differs from fresh run on changed data"
    );
}

fn assert_sha256_hex(val: Option<&str>, label: &str) -> String {
    let s = val.unwrap_or_else(|| panic!("{label}: expected Some(sketch_inputs_sha256)"));
    assert!(
        s.len() == 64
            && s.bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)),
        "{label}: expected 64 lowercase hex chars, got {s:?}"
    );
    s.to_string()
}

fn assert_no_genome_ids(json_bytes: &[u8], genomes: &[String], label: &str) {
    let text = std::str::from_utf8(json_bytes).unwrap();
    for g in genomes {
        assert!(!text.contains(g), "{label}: leaked genome id into JSON");
    }
}

/// Ruling 121 Step 2 (Test 1): when sketches are added after a run without them
/// (both via `species/<slug>/sketches.bin` and via `species-check/sketches/<id>.json`),
/// resuming `grm learn --exp-selective` without `--force` against the current standard
/// report detects the `sketch_inputs_sha256` change and rewrites both `random` and
/// `lineage` `*.selective.json` files with distance policies now available.
#[test]
fn cli_resume_rewrites_selective_when_sketches_added_after_no_sketch_run() {
    let tmp = tempfile::tempdir().unwrap();
    let root_bin = tmp.path().join("r_bin");
    let root_fresh_bin = tmp.path().join("r_fresh_bin");
    let root_cache = tmp.path().join("r_cache");
    let fx = write_cli_fixture(&root_bin);
    write_cli_fixture(&root_fresh_bin);
    write_cli_fixture(&root_cache);

    let all_active = Bits::ones(fx.genomes.len());
    let bin_path = Layout::new(&root_bin)
        .species_dir("synth")
        .join("sketches.bin");
    let saved_bin_bytes = std::fs::read(&bin_path).unwrap();
    std::fs::remove_file(&bin_path).unwrap();

    // 1. Initial run with NO sketches -> distances unavailable, sketch_inputs_sha256 recorded.
    let sel_bin = tmp.path().join("sel_bin");
    let out_no_sketch = run_grm(
        &[
            "--data",
            root_bin.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel_bin.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_no_sketch.status.success(),
        "no-sketch run failed: {}",
        String::from_utf8_lossy(&out_no_sketch.stderr)
    );

    let rep_path = Layout::new(&root_bin)
        .results_dir("synth")
        .join("synth__meropenem.json");
    let rep_before = std::fs::read(&rep_path).unwrap();
    let rnd_path = sel_bin.join("synth__meropenem.random-s42.selective.json");
    let lin_path = sel_bin.join("synth__meropenem.lineage-s42.selective.json");
    let no_rnd_bytes = std::fs::read(&rnd_path).unwrap();
    let no_lin_bytes = std::fs::read(&lin_path).unwrap();
    assert_no_genome_ids(&no_rnd_bytes, &fx.genomes, "no-sketch random");
    assert_no_genome_ids(&no_lin_bytes, &fx.genomes, "no-sketch lineage");

    let want_sha_none =
        cohort_sketch_inputs_sha256(&Layout::new(&root_bin), "synth", &fx.genomes, &all_active)
            .unwrap();
    for (label, bytes) in [("random", &no_rnd_bytes), ("lineage", &no_lin_bytes)] {
        let parsed: SelectiveResult = serde_json::from_slice(bytes).unwrap();
        assert!(!parsed.distances.available, "{label}: expected unavailable");
        let sha = assert_sha256_hex(parsed.sketch_inputs_sha256.as_deref(), label);
        assert_eq!(sha, want_sha_none);
        for lr in &parsed.learners {
            for pname in ["mash_distance", "margin_plus_distance"] {
                let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
                assert!(
                    !pol.available,
                    "{label}/{}/{pname}: must be unavailable without sketches",
                    lr.learner
                );
            }
        }
    }

    // 2. Unchanged resume WITHOUT --force: outputs_exist_drawn returns true and skips rewrite.
    let out_unchanged = run_grm(
        &[
            "--data",
            root_bin.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel_bin.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_unchanged.status.success(),
        "unchanged resume failed: {}",
        String::from_utf8_lossy(&out_unchanged.stderr)
    );
    let unchanged_stderr = String::from_utf8_lossy(&out_unchanged.stderr);
    assert!(
        !unchanged_stderr.contains("selective results written"),
        "unchanged resume unexpectedly rewrote selective results: {unchanged_stderr}"
    );
    assert_eq!(std::fs::read(&rep_path).unwrap(), rep_before);
    assert_eq!(std::fs::read(&rnd_path).unwrap(), no_rnd_bytes);
    assert_eq!(std::fs::read(&lin_path).unwrap(), no_lin_bytes);

    // 3. Add valid species/synth/sketches.bin and resume WITHOUT --force -> MUST rewrite both!
    std::fs::write(&bin_path, &saved_bin_bytes).unwrap();
    let want_sha_bin =
        cohort_sketch_inputs_sha256(&Layout::new(&root_bin), "synth", &fx.genomes, &all_active)
            .unwrap();
    assert_ne!(want_sha_bin, want_sha_none);

    let out_added_bin = run_grm(
        &[
            "--data",
            root_bin.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel_bin.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_added_bin.status.success(),
        "resume after adding sketches.bin failed: {}",
        String::from_utf8_lossy(&out_added_bin.stderr)
    );
    assert_eq!(
        std::fs::read(&rep_path).unwrap(),
        rep_before,
        "standard report must stay untouched on resume"
    );

    let added_rnd_bytes = std::fs::read(&rnd_path).unwrap();
    let added_lin_bytes = std::fs::read(&lin_path).unwrap();
    assert!(
        added_rnd_bytes != no_rnd_bytes,
        "random selective file was not rewritten after adding sketches.bin"
    );
    assert!(
        added_lin_bytes != no_lin_bytes,
        "lineage selective file was not rewritten after adding sketches.bin"
    );
    let added_bin_stderr = String::from_utf8_lossy(&out_added_bin.stderr);
    assert!(
        added_bin_stderr.contains("report current, selective results written"),
        "expected current-report selective rewrite after adding sketches.bin, stderr: {added_bin_stderr}"
    );
    assert_no_genome_ids(&added_rnd_bytes, &fx.genomes, "added-bin random");
    assert_no_genome_ids(&added_lin_bytes, &fx.genomes, "added-bin lineage");

    for (label, bytes) in [("random", &added_rnd_bytes), ("lineage", &added_lin_bytes)] {
        let parsed: SelectiveResult = serde_json::from_slice(bytes).unwrap();
        assert!(
            parsed.distances.available,
            "{label}: distances must become available after adding sketches.bin"
        );
        assert_eq!(
            parsed.distances.source.as_deref(),
            Some("species_sketches_bin")
        );
        assert_eq!(
            parsed.sketch_inputs_sha256.as_deref(),
            Some(want_sha_bin.as_str()),
            "{label}: sketch_inputs_sha256 was not updated"
        );
        for lr in &parsed.learners {
            for pname in ["mash_distance", "margin_plus_distance"] {
                let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
                assert!(
                    pol.available,
                    "{label}/{}/{pname}: must become available after adding sketches.bin",
                    lr.learner
                );
            }
        }
    }

    // Rewritten files must match a fresh run with sketches.bin byte-for-byte.
    let sel_fresh_bin = tmp.path().join("sel_fresh_bin");
    let out_fresh_bin = run_grm(
        &[
            "--data",
            root_fresh_bin.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel_fresh_bin.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(out_fresh_bin.status.success());
    assert_eq!(
        added_rnd_bytes,
        std::fs::read(sel_fresh_bin.join("synth__meropenem.random-s42.selective.json")).unwrap()
    );
    assert_eq!(
        added_lin_bytes,
        std::fs::read(sel_fresh_bin.join("synth__meropenem.lineage-s42.selective.json")).unwrap()
    );

    // 4. Companion check: adding species-check/sketches/<id>.json after a no-sketch run also rewrites!
    let cache_layout = Layout::new(&root_cache);
    std::fs::remove_file(cache_layout.species_dir("synth").join("sketches.bin")).unwrap();
    let sel_cache = tmp.path().join("sel_cache");
    let out_cache_init = run_grm(
        &[
            "--data",
            root_cache.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel_cache.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(out_cache_init.status.success());
    let rep_cache_path = cache_layout
        .results_dir("synth")
        .join("synth__meropenem.json");
    let rep_cache_before = std::fs::read(&rep_cache_path).unwrap();

    for (i, id) in fx.genomes.iter().enumerate() {
        let base = (fx.groups[i] as u64) * 500 + (i as u64 % 5) * 3;
        let hashes: Vec<u64> = (0..25).map(|k| base + k * 7 + 1).collect();
        let cp = species_check::sketch_path(&cache_layout, id);
        std::fs::create_dir_all(cp.parent().unwrap()).unwrap();
        let gs = GenomeSketch {
            genome_id: id.clone(),
            k: species_check::K,
            sketch_size: species_check::SKETCH,
            length: 1000,
            gc: 0.5,
            sketch: hashes,
        };
        std::fs::write(&cp, serde_json::to_vec(&gs).unwrap()).unwrap();
    }
    let want_sha_cache =
        cohort_sketch_inputs_sha256(&cache_layout, "synth", &fx.genomes, &all_active).unwrap();
    assert_ne!(want_sha_cache, want_sha_none);
    assert_ne!(
        want_sha_cache, want_sha_bin,
        "identical hashes from species_check_cache vs species_sketches_bin must hash differently"
    );

    let out_cache_resume = run_grm(
        &[
            "--data",
            root_cache.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel_cache.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_cache_resume.status.success(),
        "resume after adding species-check cache failed: {}",
        String::from_utf8_lossy(&out_cache_resume.stderr)
    );
    assert_eq!(std::fs::read(&rep_cache_path).unwrap(), rep_cache_before);
    for scheme in ["random", "lineage"] {
        let p = sel_cache.join(format!("synth__meropenem.{scheme}-s42.selective.json"));
        let bytes = std::fs::read(&p).unwrap();
        assert_no_genome_ids(&bytes, &fx.genomes, scheme);
        let parsed: SelectiveResult = serde_json::from_slice(&bytes).unwrap();
        assert!(parsed.distances.available);
        assert_eq!(
            parsed.distances.source.as_deref(),
            Some("species_check_cache")
        );
        assert_eq!(
            parsed.sketch_inputs_sha256.as_deref(),
            Some(want_sha_cache.as_str())
        );
        for lr in &parsed.learners {
            for pname in ["mash_distance", "margin_plus_distance"] {
                let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
                assert!(pol.available, "{scheme}/{}/{pname}", lr.learner);
            }
        }
    }
}

/// Ruling 121 Step 2 (Test 2): when `species/<slug>/sketches.bin` is replaced with
/// different valid sketches after a run with sketches, resuming `grm learn --exp-selective`
/// without `--force` against the current standard report detects the `sketch_inputs_sha256`
/// change and rewrites both `random` and `lineage` `*.selective.json` files so they reflect
/// the replaced sketches rather than the stale old results.
#[test]
fn cli_resume_rewrites_selective_when_sketches_bin_replaced() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().join("r");
    let root_fresh_v2 = tmp.path().join("r_fresh_v2");
    let fx = write_cli_fixture(&root);
    write_cli_fixture(&root_fresh_v2);

    let all_active = Bits::ones(fx.genomes.len());
    let layout = Layout::new(&root);
    let bin_path = layout.species_dir("synth").join("sketches.bin");
    let bin_path_fresh_v2 = Layout::new(&root_fresh_v2)
        .species_dir("synth")
        .join("sketches.bin");

    // Sketches v1: moderate overlap across lineages (every genome shares 15 core hashes +
    // 10 lineage/sample hashes so both random and lineage have finite sub-cap Mash distances).
    let v1_entries: Vec<(String, Vec<u64>)> = fx
        .genomes
        .iter()
        .enumerate()
        .map(|(i, id)| {
            let mut hashes: Vec<u64> = (1..=15).map(|h| h * 10).collect();
            let base = 1_000 + (fx.groups[i] as u64) * 40 + (i as u64 % 5) * 3;
            hashes.extend((0..10).map(|k| base + k * 2));
            hashes.sort_unstable();
            hashes.dedup();
            (id.clone(), hashes)
        })
        .collect();
    // Sketches v2: very different distance geometry (small 3-hash backbone + wide spread
    // modulated by genome index, shifting nearest-neighbor distances and calibrated thresholds).
    let v2_entries: Vec<(String, Vec<u64>)> = fx
        .genomes
        .iter()
        .enumerate()
        .map(|(i, id)| {
            let mut hashes: Vec<u64> = vec![10, 20, 30];
            let bucket = (i as u64 * 7) % 11;
            let base = 50_000 + bucket * 200 + (i as u64) * 5;
            hashes.extend((0..22).map(|k| base + k * 13));
            hashes.sort_unstable();
            hashes.dedup();
            (id.clone(), hashes)
        })
        .collect();

    write_sketches_bin(
        &bin_path,
        species_check::K,
        species_check::SKETCH,
        &v1_entries,
    )
    .unwrap();
    write_sketches_bin(
        &bin_path_fresh_v2,
        species_check::K,
        species_check::SKETCH,
        &v2_entries,
    )
    .unwrap();

    let want_sha_v1 =
        cohort_sketch_inputs_sha256(&layout, "synth", &fx.genomes, &all_active).unwrap();
    let want_sha_v2 = cohort_sketch_inputs_sha256(
        &Layout::new(&root_fresh_v2),
        "synth",
        &fx.genomes,
        &all_active,
    )
    .unwrap();
    assert_ne!(want_sha_v1, want_sha_v2);

    // 1. Initial run with sketches.bin v1.
    let sel = tmp.path().join("sel");
    let out_v1 = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_v1.status.success(),
        "v1 run failed: {}",
        String::from_utf8_lossy(&out_v1.stderr)
    );

    let rep_path = layout.results_dir("synth").join("synth__meropenem.json");
    let rep_before = std::fs::read(&rep_path).unwrap();
    let rnd_path = sel.join("synth__meropenem.random-s42.selective.json");
    let lin_path = sel.join("synth__meropenem.lineage-s42.selective.json");
    let v1_rnd_bytes = std::fs::read(&rnd_path).unwrap();
    let v1_lin_bytes = std::fs::read(&lin_path).unwrap();
    let v1_rnd: SelectiveResult = serde_json::from_slice(&v1_rnd_bytes).unwrap();
    let v1_lin: SelectiveResult = serde_json::from_slice(&v1_lin_bytes).unwrap();

    for (label, res) in [("random", &v1_rnd), ("lineage", &v1_lin)] {
        assert!(res.distances.available, "{label} v1 must be available");
        assert_eq!(
            res.distances.source.as_deref(),
            Some("species_sketches_bin")
        );
        assert_eq!(
            res.sketch_inputs_sha256.as_deref(),
            Some(want_sha_v1.as_str())
        );
        for lr in &res.learners {
            for pname in ["mash_distance", "margin_plus_distance"] {
                let pol = lr.policies.iter().find(|p| p.policy == pname).unwrap();
                assert!(pol.available, "{label} v1 {}/{pname}", lr.learner);
            }
        }
    }

    // 2. Unchanged resume with v1 skips rewriting.
    let out_same = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(out_same.status.success());
    assert!(
        !String::from_utf8_lossy(&out_same.stderr).contains("selective results written"),
        "unchanged v1 resume should skip rewrite"
    );
    assert_eq!(std::fs::read(&rnd_path).unwrap(), v1_rnd_bytes);
    assert_eq!(std::fs::read(&lin_path).unwrap(), v1_lin_bytes);

    // 3. Replace sketches.bin with v2 and resume WITHOUT --force -> MUST rewrite both!
    write_sketches_bin(
        &bin_path,
        species_check::K,
        species_check::SKETCH,
        &v2_entries,
    )
    .unwrap();
    assert_eq!(
        cohort_sketch_inputs_sha256(&layout, "synth", &fx.genomes, &all_active).unwrap(),
        want_sha_v2
    );

    let out_v2_resume = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_v2_resume.status.success(),
        "resume after replacing sketches.bin failed: {}",
        String::from_utf8_lossy(&out_v2_resume.stderr)
    );
    assert_eq!(
        std::fs::read(&rep_path).unwrap(),
        rep_before,
        "standard report must stay untouched on resume"
    );

    let v2_rnd_bytes = std::fs::read(&rnd_path).unwrap();
    let v2_lin_bytes = std::fs::read(&lin_path).unwrap();
    assert!(
        v2_rnd_bytes != v1_rnd_bytes,
        "random selective file was not rewritten after replacing sketches.bin"
    );
    assert!(
        v2_lin_bytes != v1_lin_bytes,
        "lineage selective file was not rewritten after replacing sketches.bin"
    );
    let v2_stderr = String::from_utf8_lossy(&out_v2_resume.stderr);
    assert!(
        v2_stderr.contains("report current, selective results written"),
        "expected current-report selective rewrite after replacing sketches.bin, stderr: {v2_stderr}"
    );
    assert_no_genome_ids(&v2_rnd_bytes, &fx.genomes, "v2 random");
    assert_no_genome_ids(&v2_lin_bytes, &fx.genomes, "v2 lineage");

    let v2_rnd: SelectiveResult = serde_json::from_slice(&v2_rnd_bytes).unwrap();
    let v2_lin: SelectiveResult = serde_json::from_slice(&v2_lin_bytes).unwrap();

    // Verify distance calibrations and distance-based policies actually changed between v1 and v2.
    for (label, old_res, new_res) in [("random", &v1_rnd, &v2_rnd), ("lineage", &v1_lin, &v2_lin)] {
        assert!(new_res.distances.available);
        assert_eq!(
            new_res.sketch_inputs_sha256.as_deref(),
            Some(want_sha_v2.as_str()),
            "{label}: sketch_inputs_sha256 must match replaced sketches.bin"
        );
        let old_taus: Vec<Option<f64>> = old_res.learners[0]
            .calibrations
            .iter()
            .flat_map(|c| c.thresholds.iter().map(|t| t.tau_distance))
            .collect();
        let new_taus: Vec<Option<f64>> = new_res.learners[0]
            .calibrations
            .iter()
            .flat_map(|c| c.thresholds.iter().map(|t| t.tau_distance))
            .collect();
        assert_ne!(
            old_taus, new_taus,
            "{label}: tau_distance calibration should reflect replaced sketches"
        );
        let old_md = old_res.learners[0]
            .policies
            .iter()
            .find(|p| p.policy == "mash_distance")
            .unwrap();
        let new_md = new_res.learners[0]
            .policies
            .iter()
            .find(|p| p.policy == "mash_distance")
            .unwrap();
        let old_mpd = old_res.learners[0]
            .policies
            .iter()
            .find(|p| p.policy == "margin_plus_distance")
            .unwrap();
        let new_mpd = new_res.learners[0]
            .policies
            .iter()
            .find(|p| p.policy == "margin_plus_distance")
            .unwrap();
        assert!(new_md.available && new_mpd.available);
        assert!(
            old_md != new_md || old_mpd != new_mpd,
            "{label}: distance policies should differ after replacing sketches.bin"
        );
    }

    // Rewritten files must match a fresh run with sketches.bin v2 byte-for-byte.
    let sel_fresh_v2 = tmp.path().join("sel_fresh_v2");
    let out_fresh_v2 = run_grm(
        &[
            "--data",
            root_fresh_v2.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--only",
            "meropenem",
            "--exp-selective",
            sel_fresh_v2.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(out_fresh_v2.status.success());
    assert_eq!(
        v2_rnd_bytes,
        std::fs::read(sel_fresh_v2.join("synth__meropenem.random-s42.selective.json")).unwrap()
    );
    assert_eq!(
        v2_lin_bytes,
        std::fs::read(sel_fresh_v2.join("synth__meropenem.lineage-s42.selective.json")).unwrap()
    );
}

/// Ruling 129: when a dataset falls below its class minimum on a later run,
/// `grm learn --exp-selective` removes both its earlier standard report and its
/// earlier `*.selective.json` files (without touching other datasets' selective
/// files) and prints one line naming the dataset and how many selective files
/// were removed. Orphaned selective files are also removed when the report is
/// already absent.
#[test]
fn cli_removes_selective_outputs_and_logs_count_when_dataset_falls_below_min_class() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().join("r");
    let sel = tmp.path().join("sel");
    let _fx = write_cli_fixture(&root);
    let layout = Layout::new(&root);

    // 1. Initial run produces reports and both selective files for both datasets.
    let out_init = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_init.status.success(),
        "initial run failed: {}",
        String::from_utf8_lossy(&out_init.stderr)
    );

    let mero_rep = layout.results_dir("synth").join("synth__meropenem.json");
    let cipro_rep = layout
        .results_dir("synth")
        .join("synth__ciprofloxacin.json");
    let mero_rnd = sel.join("synth__meropenem.random-s42.selective.json");
    let mero_lin = sel.join("synth__meropenem.lineage-s42.selective.json");
    let cipro_rnd = sel.join("synth__ciprofloxacin.random-s42.selective.json");
    let cipro_lin = sel.join("synth__ciprofloxacin.lineage-s42.selective.json");
    let unrelated = sel.join("unrelated__drug.random-s42.selective.json");

    assert!(mero_rep.exists(), "initial meropenem report missing");
    assert!(cipro_rep.exists(), "initial ciprofloxacin report missing");
    assert!(
        mero_rnd.exists(),
        "initial meropenem random selective missing"
    );
    assert!(
        mero_lin.exists(),
        "initial meropenem lineage selective missing"
    );
    assert!(
        cipro_rnd.exists(),
        "initial ciprofloxacin random selective missing"
    );
    assert!(
        cipro_lin.exists(),
        "initial ciprofloxacin lineage selective missing"
    );

    std::fs::write(&unrelated, br#"{"keep":true}"#).unwrap();
    // Place a 3rd synthetic matching selective file so the fallen run logs
    // count 3 (catching any hardcoded 2 or clamp on plural removal counts).
    let mero_extra = sel.join("synth__meropenem.extra-s42.selective.json");
    std::fs::write(&mero_extra, br#"{"synthetic_extra":true}"#).unwrap();
    assert!(mero_extra.exists());
    let cipro_rep_bytes = std::fs::read(&cipro_rep).unwrap();
    let cipro_rnd_bytes = std::fs::read(&cipro_rnd).unwrap();
    let cipro_lin_bytes = std::fs::read(&cipro_lin).unwrap();
    let unrelated_bytes = std::fs::read(&unrelated).unwrap();
    let saved_mero_rnd = std::fs::read(&mero_rnd).unwrap();

    // 2. Shrink meropenem below its class minimum (min_class = 25): drop 10 R rows
    // so only 20 R remain, while ciprofloxacin keeps all 30 R and 60 S.
    let pheno_path = layout.curated().join("phenotypes.jsonl");
    let pheno_text = std::fs::read_to_string(&pheno_path).unwrap();
    let mut dropped_r = 0usize;
    let mut kept_lines = Vec::new();
    for line in pheno_text.lines() {
        let p: Phenotype = serde_json::from_str(line).unwrap();
        if p.antibiotic == "meropenem" && p.reported == Some(Call::R) && dropped_r < 10 {
            dropped_r += 1;
            continue;
        }
        kept_lines.push(line.to_string());
    }
    assert_eq!(dropped_r, 10);
    std::fs::write(&pheno_path, kept_lines.join("\n")).unwrap();

    // 3. Re-run without --force: meropenem falls below min_class, removing
    // its report and all 3 selective files, and printing one line with count 3.
    let out_below = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_below.status.success(),
        "below-min-class rerun failed: {}",
        String::from_utf8_lossy(&out_below.stderr)
    );

    assert!(
        !mero_rep.exists(),
        "below-min-class dataset report must be removed"
    );
    assert!(
        !mero_rnd.exists(),
        "below-min-class dataset random selective file must be removed"
    );
    assert!(
        !mero_lin.exists(),
        "below-min-class dataset lineage selective file must be removed"
    );
    assert!(
        !mero_extra.exists(),
        "below-min-class dataset extra selective file must be removed"
    );
    let remaining_mero: Vec<String> = std::fs::read_dir(&sel)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with("synth__meropenem.") && name.ends_with(".selective.json"))
        .collect();
    assert!(
        remaining_mero.is_empty(),
        "expected 0 selective files for synth__meropenem, found: {remaining_mero:?}"
    );

    assert_eq!(
        std::fs::read(&cipro_rep).unwrap(),
        cipro_rep_bytes,
        "unrelated ciprofloxacin report must stay intact"
    );
    assert_eq!(
        std::fs::read(&cipro_rnd).unwrap(),
        cipro_rnd_bytes,
        "unrelated ciprofloxacin random selective file must stay intact"
    );
    assert_eq!(
        std::fs::read(&cipro_lin).unwrap(),
        cipro_lin_bytes,
        "unrelated ciprofloxacin lineage selective file must stay intact"
    );
    assert_eq!(
        std::fs::read(&unrelated).unwrap(),
        unrelated_bytes,
        "unrelated dataset selective file must stay intact"
    );

    let stderr_below = String::from_utf8_lossy(&out_below.stderr);
    assert!(
        stderr_below.contains("synth__meropenem: removed its earlier report"),
        "expected report removal line in stderr:\n{stderr_below}"
    );
    let selective_lines: Vec<&str> = stderr_below
        .lines()
        .filter(|line| line.contains("synth__meropenem") && line.contains("selective"))
        .collect();
    assert_eq!(
        selective_lines,
        vec!["    synth__meropenem: removed 3 earlier selective files"],
        "expected one stderr line naming synth__meropenem and 3 removed selective files:\n{stderr_below}"
    );

    // 4. Orphaned selective file with report already absent: still removed and
    // logs singular count 1 without claiming a report was removed.
    std::fs::write(&mero_rnd, &saved_mero_rnd).unwrap();
    let out_orphan = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(
        out_orphan.status.success(),
        "orphan cleanup rerun failed: {}",
        String::from_utf8_lossy(&out_orphan.stderr)
    );
    assert!(
        !mero_rnd.exists(),
        "orphaned selective file must be removed even when report is already absent"
    );
    assert_eq!(std::fs::read(&unrelated).unwrap(), unrelated_bytes);
    let stderr_orphan = String::from_utf8_lossy(&out_orphan.stderr);
    assert!(
        !stderr_orphan.contains("removed its earlier report"),
        "must not log report removal when report was already absent:\n{stderr_orphan}"
    );
    let orphan_lines: Vec<&str> = stderr_orphan
        .lines()
        .filter(|line| line.contains("synth__meropenem") && line.contains("selective"))
        .collect();
    assert_eq!(
        orphan_lines,
        vec!["    synth__meropenem: removed 1 earlier selective file"],
        "expected one stderr line naming synth__meropenem and 1 removed selective file:\n{stderr_orphan}"
    );

    // 5. Re-run with nothing left to remove prints no selective removal line.
    let out_clean = run_grm(
        &[
            "--data",
            root.to_str().unwrap(),
            "learn",
            "--species",
            "synth",
            "--exp-selective",
            sel.to_str().unwrap(),
        ],
        Some("1"),
    );
    assert!(out_clean.status.success());
    let stderr_clean = String::from_utf8_lossy(&out_clean.stderr);
    assert!(
        !stderr_clean.contains("earlier selective"),
        "must not log selective removal when 0 files were removed:\n{stderr_clean}"
    );
}

/// Ruling 135, G07: a directory named like a selective file of a dataset that
/// fell below its class minimum stops the run with exit code 1 and names the
/// path. The error is not swallowed. The two real selective files sort before
/// the directory, so they are already gone when it hits.
#[test]
fn cli_stops_naming_the_path_when_a_fallen_datasets_selective_name_is_a_directory() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path().join("r");
    let sel = tmp.path().join("sel");
    let _fx = write_cli_fixture(&root);
    let layout = Layout::new(&root);
    let learn_args = [
        "--data",
        root.to_str().unwrap(),
        "learn",
        "--species",
        "synth",
        "--exp-selective",
        sel.to_str().unwrap(),
    ];

    let out_init = run_grm(&learn_args, Some("1"));
    assert!(
        out_init.status.success(),
        "initial run failed: {}",
        String::from_utf8_lossy(&out_init.stderr)
    );
    let mero_rep = layout.results_dir("synth").join("synth__meropenem.json");
    let mero_rnd = sel.join("synth__meropenem.random-s42.selective.json");
    let mero_lin = sel.join("synth__meropenem.lineage-s42.selective.json");
    assert!(mero_rep.exists(), "initial meropenem report missing");
    assert!(mero_rnd.exists() && mero_lin.exists());

    // Shrink meropenem below its class minimum (25): 20 R rows remain.
    let pheno_path = layout.curated().join("phenotypes.jsonl");
    let pheno_text = std::fs::read_to_string(&pheno_path).unwrap();
    let mut dropped_r = 0usize;
    let mut kept_lines = Vec::new();
    for line in pheno_text.lines() {
        let p: Phenotype = serde_json::from_str(line).unwrap();
        if p.antibiotic == "meropenem" && p.reported == Some(Call::R) && dropped_r < 10 {
            dropped_r += 1;
            continue;
        }
        kept_lines.push(line.to_string());
    }
    assert_eq!(dropped_r, 10);
    std::fs::write(&pheno_path, kept_lines.join("\n")).unwrap();

    // `x` holds no dot and is not empty, so this name matches, and removing
    // a directory with a file call fails.
    let bad = sel.join("synth__meropenem.x.selective.json");
    std::fs::create_dir(&bad).unwrap();

    let out = run_grm(&learn_args, Some("1"));
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(
        out.status.code(),
        Some(1),
        "a directory named like a selective file must stop the run with exit 1:\n{stderr}"
    );
    assert!(
        stderr.contains(bad.to_str().unwrap()),
        "stderr must name {}:\n{stderr}",
        bad.display()
    );
    assert!(
        !mero_rep.exists(),
        "the earlier report must already be removed even when selective removal stops on a bad entry"
    );
    assert!(bad.is_dir(), "the directory must be left alone");
    assert!(
        !mero_lin.exists() && !mero_rnd.exists(),
        "the selective files sorting before the directory must already be removed"
    );
}
