use super::*;
use crate::learn::BinaryMetrics;
use crate::learn::eval::{
    FinalModels, FinalScm, FoldScm, FoldSplit, LearnerResult, WeightedFeature,
};
use crate::learn::gbt::{self, GbtParams, Objective};
use crate::learn::lasso::LassoModel;
use crate::learn::scm::{Kind, Rule};
use crate::learn::tree::{self, ForestParams, Node, Split, Tree, TreeParams};
use rand::{Rng, SeedableRng, seq::SliceRandom};
use rand_chacha::ChaCha8Rng;

fn names(n: usize) -> Vec<String> {
    (0..n).map(|i| format!("f{i:03}")).collect()
}

fn approx(actual: Option<f64>, expected: f64) {
    assert!(
        (actual.unwrap() - expected).abs() < 1e-12,
        "{actual:?} vs {expected}"
    );
}

/// Ten aliases (half inverted), one 19/20 peer and ten unrelated rows.
fn board() -> BitMatrix {
    let mut x = BitMatrix::with_cols(73);
    let a = Bits::from_indices(73, 1..=20);
    for _ in 0..5 {
        x.push_row(a.words());
        x.push_row(a.not().words());
    }
    x.push_row(Bits::from_indices(73, 1..=19).words());
    for i in 30..40 {
        x.push_row(Bits::from_indices(73, [i]).words());
    }
    x
}

fn dictionary<'a>(x: &BitMatrix, labels: &'a [String]) -> BundleDictionary<'a> {
    BundleDictionary::new(
        x,
        &Bits::ones(x.cols),
        labels,
        0,
        &(0..=10).collect::<Vec<_>>(),
        0.95,
    )
    .unwrap()
}

#[test]
fn ten_aliases_are_one_canonical_bundle_under_random_feature_permutations() {
    let x = board();
    let labels = names(x.rows);
    let d = dictionary(&x, &labels);
    let folds: Vec<_> = (0..10).map(|i| vec![i]).collect();
    let expected = d.report(&folds).unwrap();
    assert_eq!(expected.exact_bundles.len(), 1);
    assert_eq!(expected.exact_bundles[0].members, labels[..10]);
    assert!(!expected.exact_bundles[0].identifiable_single_feature);
    assert_eq!(expected.equivalence_bundle_jaccard().mean, Some(1.0));
    assert_eq!(expected.all_named_raw_jaccard.mean, Some(0.0));
    let mut rng = ChaCha8Rng::seed_from_u64(510);
    let mut order: Vec<_> = (0..x.rows).collect();
    let mut winners = BTreeSet::new();
    for _ in 0..64 {
        order.shuffle(&mut rng);
        let mut permuted = BitMatrix::with_cols(x.cols);
        let mut inverse = vec![0; x.rows];
        let mut shuffled_labels = Vec::new();
        for (new, &old) in order.iter().enumerate() {
            permuted.push_row(x.row(old));
            inverse[old] = new as u32;
            shuffled_labels.push(labels[old].clone());
        }
        let index = BundleDictionary::new(
            &permuted,
            &Bits::ones(x.cols),
            &shuffled_labels,
            0,
            &inverse[..11],
            0.95,
        )
        .unwrap();
        let first = *inverse[..10].iter().min().unwrap();
        winners.insert(order[first as usize]);
        assert_eq!(index.bundles(&[first]).unwrap(), expected.exact_bundles);
        let permuted_folds: Vec<_> = inverse[..10].iter().map(|&i| vec![i]).collect();
        assert_eq!(
            serde_json::to_vec(&index.report(&permuted_folds).unwrap()).unwrap(),
            serde_json::to_vec(&expected).unwrap()
        );
    }
    assert!(winners.len() > 1);
}

#[test]
fn exact_and_mixed_displays_reproduce_the_four_r2_scopes() {
    let x = board();
    let labels = names(x.rows);
    let d = dictionary(&x, &labels);
    for (last, all_exact, tied_exact) in [(4, 0.20, 1.0), (10, 0.12, 0.60)] {
        let displays = [0, 0, 3, 3, last]
            .into_iter()
            .enumerate()
            .map(|(i, f)| vec![f, 11 + 2 * i as u32, 12 + 2 * i as u32])
            .collect::<Vec<_>>();
        let r = d.report(&displays).unwrap();
        assert_eq!(r.displays.len(), 5);
        assert!(r.displays.iter().all(|s| s.unrelated_names == 2));
        approx(r.all_named_raw_jaccard.mean, 0.04);
        approx(r.all_named_exact_bundle_jaccard.mean, all_exact);
        approx(r.tied_only_raw_jaccard.mean, 0.20);
        approx(r.tied_only_exact_bundle_jaccard.mean, tied_exact);
        assert_eq!(r.all_named_raw_jaccard.defined_pairs, 10);
        assert_eq!(r.tied_only_exact_bundle_jaccard.possible_pairs, 10);
        for b in &r.near_bundle_jaccard {
            approx(
                b.overlap.mean,
                if b.band == 0.975 { tied_exact } else { 1.0 },
            );
        }
        assert!(!r.primary_means_above_085());
        let b = &r.exact_bundles[0];
        assert_eq!(b.near_peers.len(), 1);
        assert_eq!(b.near_peers[0].members, [labels[10].clone()]);
        assert_eq!(
            b.near_peers[0].similarity,
            Similarity {
                intersection: 19,
                union: 20,
                jaccard: 0.95
            }
        );
    }
}

#[test]
fn near_scores_retain_exact_counts_and_bands_include_their_boundaries() {
    let mut x = BitMatrix::with_cols(205);
    for active in [200, 195, 192, 190, 180, 170, 169] {
        x.push_row(Bits::from_indices(205, 1..=active).words());
    }
    let labels = names(x.rows);
    // The restricted universe does not limit the search for alternative names.
    let d = BundleDictionary::new(&x, &Bits::ones(205), &labels, 0, &[], 0.975).unwrap();
    let b = d.bundles(&[0]).unwrap().pop().unwrap();
    assert_eq!(b.neighborhoods.each_ref().map(|n| n.peers), [1, 3, 4, 5]);
    assert_eq!(
        b.near_peers
            .iter()
            .map(|p| p.similarity.intersection)
            .collect::<Vec<_>>(),
        [195, 192, 190, 180, 170]
    );
    assert_eq!(b.near_peers[1].similarity.jaccard, 0.96);
    assert!(!b.identifiable_single_feature);
    let mut pair = BitMatrix::with_cols(205);
    pair.push_row(x.row(0));
    pair.push_row(x.row(2));
    for (band, unique) in [(0.975, true), (0.95, false)] {
        let d = BundleDictionary::new(&pair, &Bits::ones(205), &labels[..2], 0, &[], band).unwrap();
        assert_eq!(
            d.bundles(&[0]).unwrap()[0].identifiable_single_feature,
            unique
        );
    }
}

#[test]
fn near_groups_are_complete_link_and_fixed_before_seeing_displays() {
    // B bridges A and C. In lexical order B joins A, so C must stay out
    // at .95 even when A is never displayed. Physical order is C, B, A.
    let mut x = BitMatrix::with_cols(21);
    for r in [2..=20, 1..=20, 1..=19] {
        x.push_row(Bits::from_indices(21, r).words());
    }
    let labels = ["C".into(), "B".into(), "A".into()];
    let d = BundleDictionary::new(&x, &Bits::ones(21), &labels, 0, &[0, 1, 2], 0.95).unwrap();
    let r = d.report(&[vec![1], vec![0]]).unwrap();
    assert_eq!(r.near_bundle_jaccard[1].overlap.mean, Some(0.0));
    assert_eq!(r.near_bundle_jaccard[2].overlap.mean, Some(1.0));
    assert_eq!(
        d.report(&[vec![1], vec![2]]).unwrap().near_bundle_jaccard[1]
            .overlap
            .mean,
        Some(1.0)
    );
    // Pairwise neighborhoods still disclose both close peers for B.
    assert_eq!(d.bundles(&[1]).unwrap()[0].neighborhoods[1].peers, 2);
}

#[test]
fn masked_keys_agree_with_same_partition_and_ignore_held_out_bits() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xadd1);
    for n in [5, 64, 65, 137] {
        let fit = Bits::from_indices(n, (1..n).filter(|i| i % 3 != 0));
        let off = fit.iter_ones().last().unwrap();
        for _ in 0..50 {
            let a = Bits::from_indices(n, (0..n).filter(|_| rng.random_bool(0.5)));
            let b = Bits::from_indices(n, (0..n).filter(|_| rng.random_bool(0.5)));
            let present = fit.and(&a);
            let oriented = tie::oriented_partition(&fit, a.words(), off);
            for other in [&b, &a.not(), &present, &present.not()] {
                let key = tie::oriented_partition(&fit, other.words(), off);
                assert_eq!(
                    oriented == key,
                    tie::same_partition(fit.words(), other.words(), present.words())
                );
            }
        }
    }
    let x = board();
    let labels = names(x.rows);
    let fit = Bits::from_indices(x.cols, 0..55);
    let mut changed = BitMatrix::with_cols(x.cols);
    for i in 0..x.rows {
        let mut row = fit.and_slice(x.row(i));
        row.insert(55 + i % 18);
        changed.push_row(row.words());
    }
    let report = |x| {
        BundleDictionary::new(x, &fit, &labels, 0, &[0, 1, 10], 0.95)
            .unwrap()
            .report(&[vec![0, 11], vec![1, 10]])
            .unwrap()
    };
    assert_eq!(report(&x), report(&changed));
}

#[test]
fn an_empty_pair_is_undefined_and_a_single_empty_display_scores_zero() {
    let x = board();
    let labels = names(x.rows);
    let d = dictionary(&x, &labels);
    let r = d.report(&[vec![0, 0], vec![11], vec![], vec![]]).unwrap();
    assert_eq!(r.displays[0].names.len(), 1);
    assert_eq!(
        r.all_named_raw_jaccard,
        Overlap {
            possible_pairs: 6,
            defined_pairs: 5,
            both_empty_pairs: 1,
            empty_displays: 2,
            mean: Some(0.0)
        }
    );
    assert_eq!(
        r.tied_only_exact_bundle_jaccard,
        Overlap {
            possible_pairs: 6,
            defined_pairs: 3,
            both_empty_pairs: 3,
            empty_displays: 3,
            mean: Some(0.0)
        }
    );
    let none = d.report(&[vec![11], vec![11]]).unwrap();
    assert_eq!(none.all_named_raw_jaccard.mean, Some(1.0));
    assert_eq!(none.equivalence_bundle_jaccard().mean, None);
    assert_eq!(none.near_bundle_jaccard[0].overlap.mean, None);
    assert!(!none.primary_means_above_085());
    assert_eq!(d.report(&[]).unwrap().all_named_raw_jaccard.mean, None);
    assert_eq!(
        d.report(&[vec![0]]).unwrap().all_named_raw_jaccard.mean,
        None
    );
    assert!(
        d.report(&[vec![0], vec![0]])
            .unwrap()
            .primary_means_above_085()
    );
}

#[test]
fn the_primary_screen_requires_strictly_more_than_085_in_every_scope() {
    let mut x = BitMatrix::with_cols(21);
    for i in 1..=20 {
        x.push_row(Bits::from_indices(21, [i]).words());
    }
    let labels = names(x.rows);
    let all: Vec<u32> = (0..20).collect();
    let d = BundleDictionary::new(&x, &Bits::ones(21), &labels, 0, &all, 0.95).unwrap();
    let score = |n| d.report(&[all.clone(), all[..n].to_vec()]).unwrap();
    let boundary = score(17);
    assert_eq!(boundary.tied_only_exact_bundle_jaccard.mean, Some(0.85));
    assert!(!boundary.primary_means_above_085());
    assert!(score(18).primary_means_above_085());
}

#[test]
fn invalid_dictionary_inputs_and_indices_are_rejected() {
    let mut x = BitMatrix::with_cols(3);
    x.push_row(&[0]);
    x.push_row(&[1]);
    let names = names(2);
    let fit = Bits::from_indices(3, [1, 2]);
    assert!(BundleDictionary::new(&x, &fit, &names, 0, &[], 0.95).is_err());
    assert!(BundleDictionary::new(&x, &Bits::ones(4), &names, 1, &[], 0.95).is_err());
    assert!(BundleDictionary::new(&x, &fit, &names, 1, &[2], 0.95).is_err());
    assert!(BundleDictionary::new(&x, &fit, &names[..1], 1, &[], 0.95).is_err());
    assert!(BundleDictionary::new(&x, &fit, &["a".into(), "a".into()], 1, &[], 0.95).is_err());
    assert!(BundleDictionary::new(&x, &fit, &names, 1, &[], f64::NAN).is_err());
    let d = BundleDictionary::new(&x, &fit, &names, 1, &[0, 1], 0.95).unwrap();
    assert!(d.report(&[vec![2]]).is_err());
    let bundles = d.bundles(&[0]).unwrap();
    assert_eq!(bundles[0].members, names);
    assert_eq!(bundles[0].active_samples, 0);
    assert!(!bundles[0].identifiable_single_feature);
    assert!(bundles[0].near_peers.is_empty());
    x.data.pop();
    assert!(BundleDictionary::new(&x, &fit, &names, 1, &[], 0.95).is_err());
}

fn fold_models() -> FoldSplit {
    let scm = |feature| FoldScm {
        kind: Kind::Conjunction,
        p: 1.0,
        rules: vec![Rule {
            feature,
            presence: true,
        }],
    };
    let cart = |feature| Tree {
        nodes: vec![Node {
            value: 0.5,
            n: 8,
            n_resistant: 4,
            depth: 0,
            split: Some(Split {
                feature,
                gain: 0.25,
                absent: 1,
                present: 2,
            }),
        }],
    };
    let weighted = |feature| {
        vec![WeightedFeature {
            feature,
            weight: 0.5,
        }]
    };
    let lasso = LassoModel {
        intercept: 0.0,
        coef: vec![(8, -0.3)],
        lambda: 0.2,
    };
    FoldSplit {
        scheme: "example".into(),
        scm: vec![scm(0), scm(1)],
        cart: vec![cart(2), cart(3)],
        rf: vec![weighted(4), weighted(5)],
        gbt: vec![weighted(6), vec![]],
        lasso: vec![Some(lasso), None],
    }
}

#[test]
fn optional_companions_read_all_five_displays_and_leave_model_json_untouched() {
    let x = board();
    let labels = names(x.rows);
    let d = dictionary(&x, &labels);
    let mut models = fold_models();
    let before = serde_json::to_vec(&models).unwrap();
    let companion = models.bundle_report(&d).unwrap();
    assert!(companion.tie_sensitivity_summary.is_none());
    let reports = companion.learners;
    assert_eq!(reports.len(), LEARNERS.len());
    for (i, row) in reports.iter().enumerate() {
        assert_eq!(row.learner, LEARNERS[i]);
        assert_eq!(row.importance_limit, matches!(i, 2 | 3).then_some(50));
        assert_eq!(row.report.displays[0].names, [labels[2 * i].clone()]);
        assert_eq!(row.report.all_named_raw_jaccard.mean, Some(0.0));
        assert_eq!(
            row.report.equivalence_bundle_jaccard().mean,
            Some(if i < 3 { 1.0 } else { 0.0 })
        );
        assert_eq!(
            row.report.all_named_raw_jaccard.empty_displays,
            usize::from(i >= 3)
        );
    }
    assert_eq!(serde_json::to_vec(&models).unwrap(), before);
    let finals = FinalModels {
        scm: FinalScm {
            kind: Kind::Conjunction,
            p: 1.0,
            cv_error: 0.0,
            rules: models.scm[0].rules.clone(),
            steps: vec![],
            importance: vec![1.0],
        },
        cart: models.cart[0].clone(),
        cart_depth: 1,
        lasso: models.lasso[0].clone(),
        lasso_fit: None,
        rf_importance: models.rf[0].clone(),
        gbt_importance: models.gbt[0].clone(),
    };
    let before = serde_json::to_vec(&finals).unwrap();
    let final_reports = finals.bundle_report(&d).unwrap();
    for (a, b) in reports.iter().zip(&final_reports) {
        assert_eq!(a.report.displays[0], b.report.displays[0]);
        assert_eq!(b.report.all_named_raw_jaccard.mean, None);
    }
    assert_eq!(serde_json::to_vec(&finals).unwrap(), before);
    let json = serde_json::to_value(&final_reports).unwrap();
    assert_eq!(
        json[0]["report"]["exact_bundles"][0]["identifiable_single_feature"],
        false
    );
    assert!(json[0]["report"]["all_named_raw_jaccard"]["mean"].is_null());
    models.lasso.pop();
    assert!(models.bundle_report(&d).is_err());
}

#[test]
fn sensitivity_companion_requires_the_same_display_roster() {
    let x = board();
    let labels = names(x.rows);
    let d = dictionary(&x, &labels);
    let models = fold_models();
    let original = scored([0.5, 0.75, 0.6875, 0.375, 0.25]);
    let exact = scored([0.5, 0.703125, 0.734375, 0.375, 0.25]);
    let joined = models
        .bundle_report(&d)
        .unwrap()
        .with_tie_sensitivity(&original, &exact, &[])
        .unwrap();
    let json = serde_json::to_value(&joined).unwrap();
    assert_eq!(json["scheme"], "example");
    assert_eq!(json["folds"], 2);
    assert_eq!(
        json["learners"][0]["report"]["all_named_raw_jaccard"]["mean"],
        0.0
    );
    assert_eq!(json["tie_sensitivity_summary"]["winner_changed"], true);
    for wrong in [
        SplitResult {
            scheme: "other".into(),
            ..original.clone()
        },
        SplitResult {
            folds: 4,
            test_fold: (0..128).map(|i| i % 4).collect(),
            ..original
        },
    ] {
        assert!(
            models
                .bundle_report(&d)
                .unwrap()
                .with_tie_sensitivity(&wrong, &wrong, &[])
                .is_err()
        );
    }
}

fn scored(ba: [f64; 5]) -> SplitResult {
    let learners = LEARNERS
        .into_iter()
        .zip(ba)
        .map(|(name, balanced_accuracy)| LearnerResult {
            learner: name.into(),
            metrics: Some(BinaryMetrics {
                n: 128,
                balanced_accuracy,
                ..Default::default()
            }),
            called_metrics: None,
            fold_balanced_accuracy: vec![balanced_accuracy; 2],
            roc: vec![],
            scores: vec![0.5; 128],
            conformal: vec![],
            fold_complexity: vec![1.0; 2],
            seconds: 0.0,
            no_call: None,
            lasso_fits: None,
        })
        .collect();
    SplitResult {
        scheme: "example".into(),
        folds: 2,
        n_groups: 2,
        test_fold: (0..128).map(|i| i % 2).collect(),
        learners,
        unavailable_reason: None,
    }
}

#[test]
fn winner_flip_and_positive_effect_at_least_gap_are_independent() {
    let original = scored([0.5, 0.75, 0.6875, 0.375, 0.25]);
    let report = |cart, rf, gbt| {
        tie_sensitivity_summary(&original, &scored([0.5, cart, rf, gbt, 0.25]), &[]).unwrap()
    };
    let narrow = report(0.75, 0.71875, 0.375);
    assert!(narrow.margin_narrowed);
    assert!(!narrow.winner_changed && !narrow.tie_effect_at_least_gap);
    assert_eq!(
        (narrow.original_margin, narrow.exact_margin),
        (0.0625, 0.03125)
    );
    let flip = report(0.703125, 0.734375, 0.375);
    assert_eq!((flip.original_winner, flip.exact_winner), ("cart", "rf"));
    assert!(flip.winner_changed && !flip.tie_effect_at_least_gap);
    assert!(flip.withhold_decisive_winner);
    // A non-winning learner moves by exactly the gap.
    let effect = report(0.75, 0.6875, 0.4375);
    assert_eq!(effect.tie_effect, effect.original_margin);
    assert!(effect.tie_effect_at_least_gap && !effect.winner_changed && !effect.margin_narrowed);
    assert!(effect.withhold_decisive_winner);
    assert_eq!(effect.learners[3].change, 0.0625);
}

#[test]
fn zero_effect_at_zero_margin_does_not_count_and_winner_order_is_frozen() {
    let a = scored([0.5, 0.75, 0.75, 0.5, 0.5]);
    let mut b = a.clone();
    b.learners.reverse();
    let s = tie_sensitivity_summary(&a, &b, &[]).unwrap();
    assert_eq!(s.original_winner, "rf");
    assert!(!s.winner_changed && !s.tie_effect_at_least_gap && !s.margin_narrowed);
    assert!(s.withhold_decisive_winner);
    assert!(
        s.learners
            .iter()
            .all(|r| r.original_split_ties.is_none() && r.exact_split_ties.is_none())
    );
    let c = scored([0.5, 0.75, 0.75, 0.51, 0.5]);
    assert!(
        tie_sensitivity_summary(&a, &c, &[])
            .unwrap()
            .tie_effect_at_least_gap
    );
}

fn trace(learner: &'static str, rule: TieRule, splits: u64, tied_splits: u64) -> TraceSplits {
    let rec = tie::FitRecord {
        learner,
        rule,
        objective: (learner == "gbt").then_some("logistic"),
        seed: 11,
        fit_samples: 64,
        max_depth: 2,
        rounds: None,
        trees: vec![],
        tally: tie::Tally {
            searched: splits + 2,
            ..Default::default()
        },
        split_ties: tie::SplitTies {
            splits,
            tied_splits,
            basis: if learner == "gbt" {
                TieBasis::SamePartition
            } else {
                TieBasis::BestExactGain
            },
        },
    };
    serde_json::from_slice(&serde_json::to_vec(&rec).unwrap()).unwrap()
}

#[test]
fn tied_split_counts_are_pooled_by_rule_and_missing_counts_stay_missing() {
    let a = scored([0.5, 0.75, 0.625, 0.375, 0.25]);
    let traces = [
        trace("rf", TieRule::Float, 1, 1),
        trace("rf", TieRule::Float, 9, 2),
        trace("rf", TieRule::Exact, 4, 1),
        trace("gbt", TieRule::Float, 2, 1),
        trace("cart", TieRule::Float, 0, 0),
    ];
    let s = tie_sensitivity_summary(&a, &a, &traces).unwrap();
    assert_eq!(
        s.learners[2].original_split_ties,
        Some(SplitTieSummary {
            basis: TieBasis::BestExactGain,
            fits: 2,
            splits: 10,
            tied_splits: 3,
            tied_fraction: Some(0.3),
        })
    );
    assert_eq!(
        s.learners[2]
            .exact_split_ties
            .as_ref()
            .unwrap()
            .tied_fraction,
        Some(0.25)
    );
    assert_eq!(
        s.learners[3].original_split_ties.as_ref().unwrap().basis,
        TieBasis::SamePartition
    );
    let j = serde_json::to_value(&s).unwrap();
    assert!(j["learners"][1]["original_split_ties"]["tied_fraction"].is_null());
    assert_eq!(j["learners"][1]["original_split_ties"]["splits"], 0);
    assert!(j["learners"][1]["exact_split_ties"].is_null());
    assert!(j["learners"][4]["original_split_ties"].is_null());
}

#[test]
fn trace_round_trip_preserves_models_and_reports_actual_split_counts() {
    // start_trace is process-wide. Keep it out of every other test,
    // including tests running concurrently on the same thread pool.
    const CHILD: &str = "GRM_BUNDLE_TRACE_TEST_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let result = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "learn::bundle_report::tests::trace_round_trip_preserves_models_and_reports_actual_split_counts"])
            .env(CHILD, "1")
            .output()
            .unwrap();
        let stdout = String::from_utf8_lossy(&result.stdout);
        assert!(
            result.status.success() && stdout.contains("1 passed;"),
            "{stdout}{}",
            String::from_utf8_lossy(&result.stderr)
        );
        return;
    }

    let mut x = BitMatrix::with_cols(32);
    let y = Bits::from_indices(32, (0..32).step_by(2));
    for _ in 0..4 {
        x.push_row(y.words());
    }
    let fit = Bits::from_indices(32, 0..24);
    let run = |tie| {
        let t = tree::fit_tree(
            &x,
            &y,
            &fit,
            &TreeParams {
                max_depth: 1,
                min_leaf: 1,
                max_features: None,
                seed: 0,
                tie,
            },
        );
        let forest = tree::fit_forest(
            &x,
            &y,
            &fit,
            &ForestParams {
                n_trees: 3,
                subsample: 1.0,
                max_depth: 1,
                tie,
                ..Default::default()
            },
        );
        let boosted = gbt::fit(
            &x,
            &Objective::Logistic { y: &y },
            &fit,
            &fit.not(),
            &[0, 1, 2, 3],
            &GbtParams {
                rounds: 2,
                colsample: 1.0,
                max_depth: 1,
                tie,
                ..Default::default()
            },
        );
        serde_json::to_vec(&(t, forest.trees, boosted)).unwrap()
    };
    let rules = [TieRule::Float, TieRule::Exact];
    let plain = rules.map(run);
    let dir = tempfile::tempdir().unwrap();
    let file = dir.path().join("trace.jsonl");
    tie::start_trace(&file).unwrap();
    assert_eq!(rules.map(run), plain);
    let lines = std::fs::read_to_string(file).unwrap();
    let traces = lines
        .lines()
        .map(|line| serde_json::from_str::<TraceSplits>(line).unwrap())
        .collect::<Vec<_>>();
    assert_eq!(traces.len(), 6);
    for rule in rules {
        for (name, n) in [("cart", 1), ("rf", 3), ("gbt", 2)] {
            let t = split_ties(&traces, name, rule).unwrap().unwrap();
            assert_eq!(
                (t.fits, t.splits, t.tied_splits, t.tied_fraction),
                (1, n, n, Some(1.0))
            );
        }
    }
}

#[test]
fn unmatched_rosters_invalid_scores_and_impossible_tallies_are_rejected() {
    let a = scored([0.6; 5]);
    let invalid = |b: &SplitResult| tie_sensitivity_summary(&a, b, &[]).is_err();
    let mut b = a.clone();
    b.test_fold.swap(0, 1);
    assert!(invalid(&b));
    b.test_fold.fill(0);
    assert!(tie_sensitivity_summary(&b, &b, &[]).is_err());
    let mut b = a.clone();
    b.learners[0].learner = "rf".into();
    assert!(invalid(&b));
    let mut b = a.clone();
    b.learners[0].metrics.as_mut().unwrap().n -= 1;
    assert!(invalid(&b));
    b.learners[0].metrics = None;
    assert!(invalid(&b));
    assert!(invalid(&scored([f64::NAN; 5])));
    assert!(invalid(&scored([1.01; 5])));
    assert!(tie_sensitivity_summary(&a, &a, &[trace("gbt", TieRule::Float, 1, 2)]).is_err());
    let mut bad = trace("gbt", TieRule::Float, 2, 1);
    bad.objective = Some("other".into());
    assert!(tie_sensitivity_summary(&a, &a, &[bad]).is_err());
}

#[test]
fn standalone_spec_supports_dense_sparse_and_base64_matrices_identically() {
    let x = board();
    let labels = names(x.rows);
    let dense: Vec<Vec<u8>> = (0..x.rows)
        .map(|r| (0..x.cols).map(|c| u8::from(x.get(r, c))).collect())
        .collect();
    let sparse: Vec<Vec<usize>> = (0..x.rows)
        .map(|r| (0..x.cols).filter(|&c| x.get(r, c)).collect())
        .collect();
    let b64: Vec<String> = (0..x.rows)
        .map(|r| crate::analysis::base64(x.row(r)))
        .collect();
    let displays = vec![vec![0, 11], vec![1, 12], vec![2, 13]];
    let display_names: Vec<Vec<String>> = displays
        .iter()
        .map(|f| f.iter().map(|&i| labels[i as usize].clone()).collect())
        .collect();

    let run = |spec: BundleReportSpec| {
        serde_json::to_vec(&run_standalone_spec(spec, None).unwrap()).unwrap()
    };
    let dense_out = run(BundleReportSpec {
        n_samples: x.cols,
        names: labels.clone(),
        matrix_rows: Some(dense),
        row_indices: None,
        row_bits_base64: None,
        fit_mask: None,
        off_sample: Some(0),
        tied: Some((0..=10).collect()),
        tied_names: None,
        band: 0.95,
        displays: Some(displays.clone()),
        display_names: None,
        learners: None,
        scheme: Some("synthetic".into()),
        tie_sensitivity: None,
    });
    let sparse_out = run(BundleReportSpec {
        n_samples: x.cols,
        names: labels.clone(),
        matrix_rows: None,
        row_indices: Some(sparse),
        row_bits_base64: None,
        fit_mask: Some((0..x.cols).collect()),
        off_sample: None,
        tied: None,
        tied_names: Some(labels[..=10].to_vec()),
        band: 0.95,
        displays: None,
        display_names: Some(display_names),
        learners: None,
        scheme: Some("synthetic".into()),
        tie_sensitivity: None,
    });
    let b64_out = run(BundleReportSpec {
        n_samples: x.cols,
        names: labels,
        matrix_rows: None,
        row_indices: None,
        row_bits_base64: Some(b64),
        fit_mask: None,
        off_sample: Some(0),
        tied: Some((0..=10).collect()),
        tied_names: None,
        band: 0.95,
        displays: Some(displays),
        display_names: None,
        learners: None,
        scheme: Some("synthetic".into()),
        tie_sensitivity: None,
    });
    assert_eq!(dense_out, sparse_out);
    assert_eq!(dense_out, b64_out);

    let v: serde_json::Value = serde_json::from_slice(&dense_out).unwrap();
    assert_eq!(v["format"], STANDALONE_FORMAT);
    assert_eq!(v["exact_bundles"].as_array().unwrap().len(), 4);
    assert_eq!(v["exact_bundles"][0]["identifiable_single_feature"], false);
    assert_eq!(v["all_named_raw_jaccard"]["mean"], 0.0);
    assert_eq!(v["tied_only_exact_bundle_jaccard"]["mean"], 1.0);
}

#[test]
fn standalone_spec_is_row_permutation_invariant() {
    let x = board();
    let labels = names(x.rows);
    let tied_names = labels[..=10].to_vec();
    let display_names = vec![
        vec![labels[0].clone(), labels[11].clone()],
        vec![labels[1].clone(), labels[11].clone()],
        vec![labels[2].clone(), labels[12].clone()],
    ];
    let make = |perm: &[usize]| -> serde_json::Value {
        let perm_names: Vec<String> = perm.iter().map(|&i| labels[i].clone()).collect();
        let perm_rows: Vec<Vec<usize>> = perm
            .iter()
            .map(|&r| (0..x.cols).filter(|&c| x.get(r, c)).collect())
            .collect();
        let out = run_standalone_spec(
            BundleReportSpec {
                n_samples: x.cols,
                names: perm_names,
                matrix_rows: None,
                row_indices: Some(perm_rows),
                row_bits_base64: None,
                fit_mask: None,
                off_sample: Some(0),
                tied: None,
                tied_names: Some(tied_names.clone()),
                band: 0.95,
                displays: None,
                display_names: Some(display_names.clone()),
                learners: None,
                scheme: None,
                tie_sensitivity: None,
            },
            None,
        )
        .unwrap();
        serde_json::to_value(out).unwrap()
    };

    let identity: Vec<usize> = (0..x.rows).collect();
    let baseline = make(&identity);
    let mut rng = ChaCha8Rng::seed_from_u64(0x9e37_79b9);
    let mut order = identity;
    for _ in 0..16 {
        order.shuffle(&mut rng);
        let permuted = make(&order);
        assert_eq!(permuted, baseline);
    }
}

#[test]
fn standalone_spec_rejects_planted_faults() {
    let valid_json = || {
        serde_json::json!({
            "n_samples": 4,
            "names": ["f0", "f1"],
            "matrix_rows": [[1, 1, 0, 0], [0, 0, 1, 1]],
            "displays": [[0], [1]]
        })
    };
    let run = |v: serde_json::Value| {
        let spec: BundleReportSpec = serde_json::from_value(v)?;
        run_standalone_spec(spec, None)
    };
    assert!(run(valid_json()).is_ok());

    // 1. Invalid bit value 2 in matrix_rows.
    let mut bad = valid_json();
    bad["matrix_rows"][0][0] = 2.into();
    assert!(run(bad).is_err());

    // 2. Row length mismatch.
    let mut bad = valid_json();
    bad["matrix_rows"][0] = serde_json::json!([1, 0, 0]);
    assert!(run(bad).is_err());

    // 3. Multiple matrix formats specified simultaneously.
    let mut bad = valid_json();
    bad["row_indices"] = serde_json::json!([[0, 1], [2, 3]]);
    assert!(run(bad).is_err());

    // 4. Out-of-bounds sample in row_indices.
    let mut bad = valid_json();
    bad.as_object_mut().unwrap().remove("matrix_rows");
    bad["row_indices"] = serde_json::json!([[0, 4], [2, 3]]);
    assert!(run(bad).is_err());

    // 5. Corrupt base64 & stray high bits beyond n_samples.
    let mut bad = valid_json();
    bad.as_object_mut().unwrap().remove("matrix_rows");
    bad["row_bits_base64"] = serde_json::json!(["not-valid-base64!", "AAAAAAAAAAA="]);
    assert!(run(bad).is_err());
    let mut bad = valid_json();
    bad.as_object_mut().unwrap().remove("matrix_rows");
    // Bit 4 set (value 16) when n_samples = 4.
    bad["row_bits_base64"] = serde_json::json!([
        crate::analysis::base64(&[0b1_0000]),
        crate::analysis::base64(&[0b0_1100])
    ]);
    assert!(run(bad).is_err());

    // 6. Unknown band.
    let mut bad = valid_json();
    bad["band"] = 0.80.into();
    assert!(run(bad).is_err());

    // 7. Unknown feature name in display_names or tied_names.
    let mut bad = valid_json();
    bad.as_object_mut().unwrap().remove("displays");
    bad["display_names"] = serde_json::json!([["f0"], ["missing_kmer"]]);
    assert!(run(bad).is_err());

    let mut bad = valid_json();
    bad["tied_names"] = serde_json::json!(["f0", "ghost"]);
    assert!(run(bad).is_err());

    // 8. Both tied and tied_names.
    let mut bad = valid_json();
    bad["tied"] = serde_json::json!([0]);
    bad["tied_names"] = serde_json::json!(["f0"]);
    assert!(run(bad).is_err());

    // 9. Unknown field rejected by deny_unknown_fields.
    let mut bad = valid_json();
    bad["unexpected_extra_key"] = true.into();
    assert!(run(bad).is_err());

    // 10. Mismatched tie_sensitivity fold count or scheme rejected.
    let orig = scored([0.5, 0.75, 0.6875, 0.375, 0.25]);
    let exact = scored([0.5, 0.703125, 0.734375, 0.375, 0.25]);
    let mut bad = valid_json();
    bad["scheme"] = "wrong-scheme".into();
    bad["tie_sensitivity"] = serde_json::json!({
        "original": orig,
        "exact": exact,
    });
    assert!(run(bad).is_err());

    let mut bad = valid_json();
    bad["displays"] = serde_json::json!([[0], [1], [0]]);
    bad["tie_sensitivity"] = serde_json::json!({
        "original": orig,
        "exact": exact,
    });
    assert!(run(bad).is_err());
}

#[test]
fn tie_check_split_matches_exact_evaluate_and_populates_split_ties() {
    use crate::learn::eval::{self, EvalConfig};
    use crate::learn::fold_masks;

    // 40 samples, 10 lineages of 4, 20 R / 20 S. Features 0 and 1 are exact
    // bitwise complements encoding y, so every tree learner encounters tied
    // splits at every fold, plus 6 noisy features so screening and forests run.
    let n = 40;
    let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
    let groups: Vec<u32> = (0..n).map(|i| (i / 4) as u32).collect();
    let mut x = BitMatrix::with_cols(n);
    x.push_row(y.words());
    x.push_row(y.not().words());
    let mut rng = ChaCha8Rng::seed_from_u64(77);
    for _ in 0..8 {
        let row = Bits::from_indices(n, (0..n).filter(|_| rng.random_bool(0.5)));
        x.push_row(row.words());
    }

    let float_cfg = EvalConfig {
        folds: 4,
        inner_folds: 2,
        forest: ForestParams {
            n_trees: 8,
            ..Default::default()
        },
        gbt: GbtParams {
            rounds: 4,
            ..Default::default()
        },
        lasso_lambdas: 8,
        tie_rule: TieRule::Float,
        ..Default::default()
    };
    let exact_cfg = EvalConfig {
        tie_rule: TieRule::Exact,
        ..float_cfg.clone()
    };
    let float_out = eval::evaluate("syn", &x, &y, &groups, &[], 3, None, &float_cfg).unwrap();
    let exact_out = eval::evaluate("syn", &x, &y, &groups, &[], 3, None, &exact_cfg).unwrap();

    let labels = names(x.rows);
    let dict = BundleDictionary::new(
        &x,
        &Bits::ones(n),
        &labels,
        0,
        &(0..x.rows as u32).collect::<Vec<_>>(),
        0.95,
    )
    .unwrap();
    let all_tested: Vec<usize> = (0..n).collect();

    for (fold_split, orig_split) in float_out.fold_models.iter().zip(&float_out.splits) {
        assert!(orig_split.unavailable_reason.is_none());
        let trains: Vec<Bits> = fold_masks(&orig_split.test_fold, orig_split.folds)
            .into_iter()
            .map(|(t, _)| t)
            .collect();
        let tuning = eval::tuning_groups(&orig_split.scheme, &groups, &[]);
        let (exact_split, traces) = eval::tie_check_split(
            "syn",
            orig_split,
            &x,
            &y,
            &trains,
            &all_tested,
            tuning.as_deref(),
            3,
            &float_cfg,
        )
        .unwrap();

        // Exact balanced accuracies match an independent TieRule::Exact run.
        let ref_exact = exact_out
            .splits
            .iter()
            .find(|s| s.scheme == orig_split.scheme)
            .unwrap();
        for (a, b) in exact_split.learners.iter().zip(&ref_exact.learners) {
            assert_eq!(a.learner, b.learner);
            assert_eq!(
                a.metrics.as_ref().unwrap().balanced_accuracy,
                b.metrics.as_ref().unwrap().balanced_accuracy,
                "{} {}",
                orig_split.scheme,
                a.learner
            );
        }

        let joined = fold_split
            .bundle_report(&dict)
            .unwrap()
            .with_tie_sensitivity(orig_split, &exact_split, &traces)
            .unwrap();
        let summary = joined.tie_sensitivity_summary.as_ref().unwrap();
        assert_eq!(summary.scheme, orig_split.scheme);
        // Twin complement features guarantee tied splits for cart, rf, and gbt.
        for learner in ["cart", "rf", "gbt"] {
            let row = summary
                .learners
                .iter()
                .find(|l| l.learner == learner)
                .unwrap();
            let orig_ties = row.original_split_ties.as_ref().unwrap();
            let exact_ties = row.exact_split_ties.as_ref().unwrap();
            assert!(
                orig_ties.splits > 0 && orig_ties.tied_splits > 0,
                "{learner}: {orig_ties:?}"
            );
            assert!(
                exact_ties.splits > 0 && exact_ties.tied_splits > 0,
                "{learner}: {exact_ties:?}"
            );
        }
        for learner in ["scm", "lasso"] {
            let row = summary
                .learners
                .iter()
                .find(|l| l.learner == learner)
                .unwrap();
            assert!(row.original_split_ties.is_none());
            assert!(row.exact_split_ties.is_none());
            assert_eq!(row.change, 0.0);
        }
    }
}
