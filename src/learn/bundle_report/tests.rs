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
    let mut x = BitMatrix::with_cols(405);
    for active in [200, 195, 192, 190, 180, 170, 169] {
        x.push_row(Bits::from_indices(405, 1..=active).words());
    }
    let labels = names(x.rows);
    // The restricted universe does not limit the search for alternative names.
    let d = BundleDictionary::new(&x, &Bits::ones(405), &labels, 0, &[], 0.975).unwrap();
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
    let mut pair = BitMatrix::with_cols(405);
    pair.push_row(x.row(0));
    pair.push_row(x.row(2));
    for (band, unique) in [(0.975, true), (0.95, false)] {
        let d = BundleDictionary::new(&pair, &Bits::ones(405), &labels[..2], 0, &[], band).unwrap();
        assert_eq!(
            d.bundles(&[0]).unwrap()[0].identifiable_single_feature,
            unique
        );
    }
}

#[test]
fn near_groups_are_complete_link_and_fixed_before_seeing_displays() {
    // B bridges A and C at 0.95 (sim(A, B) = sim(B, C) = 19/20 = 0.95,
    // sim(A, C) = 18/20 = 0.90). Complete-linkage grouping keeps A and C apart
    // at 0.95 even when B is in the frozen tied universe, and merges all three
    // only at 0.90 where every pair satisfies >= 0.90.
    let mut x = BitMatrix::with_cols(41);
    for r in [2..=20, 1..=20, 1..=19] {
        x.push_row(Bits::from_indices(41, r).words());
    }
    let labels = ["C".into(), "B".into(), "A".into()];
    let d = BundleDictionary::new(&x, &Bits::ones(41), &labels, 0, &[0, 1, 2], 0.95).unwrap();
    // Displaying C and A stays apart at 0.975 and 0.95, and merges at 0.90.
    let r = d.report(&[vec![0], vec![2]]).unwrap();
    assert_eq!(r.near_bundle_jaccard[0].overlap.mean, Some(0.0));
    assert_eq!(r.near_bundle_jaccard[1].overlap.mean, Some(0.0));
    assert_eq!(r.near_bundle_jaccard[2].overlap.mean, Some(1.0));
    assert_eq!(r.near_bundle_jaccard[0].min_pairwise_similarity, Some(1.0));
    approx(r.near_bundle_jaccard[1].min_pairwise_similarity, 0.95);
    approx(r.near_bundle_jaccard[2].min_pairwise_similarity, 0.90);
    // At 0.95, B pairs with A (min pairwise sim = 0.95) and C stays a singleton (1.0).
    assert_eq!(r.near_bundles.len(), 2);
    assert_eq!(r.near_bundles[0].members, ["A", "B"]);
    assert_eq!(r.near_bundles[0].exact_classes, 2);
    approx(Some(r.near_bundles[0].min_pairwise_similarity), 0.95);
    assert_eq!(r.near_bundles[1].members, ["C"]);
    assert_eq!(r.near_bundles[1].exact_classes, 1);
    assert_eq!(r.near_bundles[1].min_pairwise_similarity, 1.0);
    // B joins A at 0.95, leaving C out even when A is not displayed.
    assert_eq!(
        d.report(&[vec![1], vec![0]]).unwrap().near_bundle_jaccard[1]
            .overlap
            .mean,
        Some(0.0)
    );
    assert_eq!(
        d.report(&[vec![1], vec![0]]).unwrap().near_bundle_jaccard[2]
            .overlap
            .mean,
        Some(1.0)
    );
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
    let (_, mut captured) = tie::capture_splits(|| tie::record(&rec));
    captured.pop().unwrap()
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
    let (traced, traces) = tie::capture_splits(|| rules.map(run));
    assert_eq!(traced, plain);
    let lines = std::fs::read_to_string(file).unwrap();
    let json_lines: Vec<serde_json::Value> = lines
        .lines()
        .map(|line| {
            assert!(
                !line.contains("split_ties"),
                "legacy trace line must not contain split_ties: {line}"
            );
            serde_json::from_str::<serde_json::Value>(line).unwrap()
        })
        .collect();
    assert_eq!(json_lines.len(), 6);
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
        cohort_feature_count: None,
        subset_note: None,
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
        cohort_feature_count: None,
        subset_note: None,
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
        cohort_feature_count: None,
        subset_note: None,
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
                cohort_feature_count: None,
                subset_note: None,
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

#[test]
fn unrelated_rare_columns_carrying_off_sample_are_not_grouped() {
    let n = 1000;
    let mut x = BitMatrix::with_cols(n);
    // Two unrelated 30-carrier rare variants that both carry sample 0.
    x.push_row(Bits::from_indices(n, 0..30).words());
    x.push_row(Bits::from_indices(n, std::iter::once(0).chain(30..59)).words());
    // Two true near-twin rare variants that both carry sample 0 (29/30 = 0.9667).
    x.push_row(Bits::from_indices(n, std::iter::once(0).chain(100..129)).words());
    x.push_row(Bits::from_indices(n, std::iter::once(0).chain(100..128)).words());
    // Two true near-twin rare variants disagreeing at sample 0 (29/30 = 0.9667).
    x.push_row(Bits::from_indices(n, std::iter::once(0).chain(200..229)).words());
    x.push_row(Bits::from_indices(n, 200..229).words());

    let labels = names(x.rows);
    let fit = Bits::ones(n);
    let tied: Vec<u32> = (0..x.rows as u32).collect();
    let d0 = BundleDictionary::new(&x, &fit, &labels, 0, &tied, 0.95).unwrap();

    // Unrelated rare variants carrying off_sample=0 must NOT be grouped.
    let b0 = d0.bundles(&[0]).unwrap().pop().unwrap();
    let b1 = d0.bundles(&[1]).unwrap().pop().unwrap();
    assert!(b0.identifiable_single_feature);
    assert!(b1.identifiable_single_feature);
    assert!(b0.near_peers.is_empty());
    assert!(b1.near_peers.is_empty());
    let unrelated_rep = d0.report(&[vec![0], vec![1]]).unwrap();
    for band in &unrelated_rep.near_bundle_jaccard {
        assert_eq!(band.overlap.mean, Some(0.0), "band {}", band.band);
    }

    // Both near-twin pairs must still be recognized with exact minority similarity 29/30.
    let want = Similarity {
        intersection: 29,
        union: 30,
        jaccard: 29.0 / 30.0,
    };
    for (a, b) in [(2u32, 3u32), (4u32, 5u32)] {
        let ba = d0.bundles(&[a]).unwrap().pop().unwrap();
        assert!(!ba.identifiable_single_feature);
        assert_eq!(ba.near_peers.len(), 1);
        assert_eq!(ba.near_peers[0].members, [labels[b as usize].clone()]);
        assert_eq!(ba.near_peers[0].similarity, want);
    }

    // Similarity, identifiability, and overlaps must be invariant to `off_sample`.
    let folds = vec![vec![0, 2, 4], vec![1, 3, 5]];
    let ref_rep = d0.report(&folds).unwrap();
    for off in [1usize, 100, 200, 999] {
        let d_off = BundleDictionary::new(&x, &fit, &labels, off, &tied, 0.95).unwrap();
        let rep = d_off.report(&folds).unwrap();
        assert_eq!(rep.near_bundle_jaccard, ref_rep.near_bundle_jaccard);
        for (a, b) in rep.exact_bundles.iter().zip(&ref_rep.exact_bundles) {
            assert_eq!(a.members, b.members);
            assert_eq!(a.identifiable_single_feature, b.identifiable_single_feature);
            assert_eq!(a.near_peers, b.near_peers);
            assert_eq!(a.neighborhoods, b.neighborhoods);
        }
    }
}

#[test]
fn renaming_features_produces_identical_bundle_partitions() {
    let n = 100;
    let mut x = BitMatrix::with_cols(n);
    // Symmetric chain A-B-C at 0.95 (sim(A, B) = sim(B, C) = 19/20, sim(A, C) = 18/20).
    x.push_row(Bits::from_indices(n, 1..=19).words());
    x.push_row(Bits::from_indices(n, 1..=20).words());
    x.push_row(Bits::from_indices(n, 2..=20).words());
    // Asymmetric chain D-E-F (sim(D, E) = 39/40 = 0.975, sim(E, F) = 38/40 = 0.95).
    x.push_row(Bits::from_indices(n, 40..=78).words());
    x.push_row(Bits::from_indices(n, 40..=79).words());
    x.push_row(Bits::from_indices(n, 42..=79).words());
    // Exact complement alias of D plus an isolated singleton.
    x.push_row(Bits::from_indices(n, 40..=78).not().words());
    x.push_row(Bits::from_indices(n, 90..=95).words());

    let fit = Bits::ones(n);
    let tied: Vec<u32> = (0..x.rows as u32).collect();
    let folds = vec![vec![0, 3, 7], vec![1, 5, 7], vec![2, 6, 7]];
    let base_names = names(x.rows);
    let base_dict = BundleDictionary::new(&x, &fit, &base_names, 0, &tied, 0.95).unwrap();
    let base_rep = base_dict.report(&folds).unwrap();

    let pair_matrix = |d: &BundleDictionary<'_>, band_idx: usize| -> Vec<Vec<bool>> {
        (0..x.rows)
            .map(|i| {
                let gi = d.near[band_idx][&d.class[i]];
                (0..x.rows)
                    .map(|j| gi == d.near[band_idx][&d.class[j]])
                    .collect()
            })
            .collect()
    };
    let eq_matrix = |d: &BundleDictionary<'_>| -> Vec<Vec<bool>> {
        (0..x.rows)
            .map(|i| (0..x.rows).map(|j| d.class[i] == d.class[j]).collect())
            .collect()
    };
    let base_exact = eq_matrix(&base_dict);
    let base_near: Vec<Vec<Vec<bool>>> = (0..BANDS.len())
        .map(|b| pair_matrix(&base_dict, b))
        .collect();

    let mut rng = ChaCha8Rng::seed_from_u64(0x51a7);
    let mut tags: Vec<String> = (0..x.rows).map(|i| format!("renamed_{i:02}")).collect();
    for _ in 0..32 {
        tags.shuffle(&mut rng);
        let d = BundleDictionary::new(&x, &fit, &tags, 0, &tied, 0.95).unwrap();
        let rep = d.report(&folds).unwrap();
        assert_eq!(eq_matrix(&d), base_exact);
        for (b, want) in base_near.iter().enumerate() {
            assert_eq!(pair_matrix(&d, b), *want, "band {}", BANDS[b]);
        }
        assert_eq!(rep.all_named_raw_jaccard, base_rep.all_named_raw_jaccard);
        assert_eq!(
            rep.all_named_exact_bundle_jaccard,
            base_rep.all_named_exact_bundle_jaccard
        );
        assert_eq!(rep.tied_only_raw_jaccard, base_rep.tied_only_raw_jaccard);
        assert_eq!(
            rep.tied_only_exact_bundle_jaccard,
            base_rep.tied_only_exact_bundle_jaccard
        );
        assert_eq!(rep.near_bundle_jaccard, base_rep.near_bundle_jaccard);
    }
}

#[test]
fn outputs_exist_drawn_and_assigned_file_name_behavior() {
    let a = assigned_file_name("sp__abx", "study", 42, "0123456789abcdef9999");
    let b = assigned_file_name("sp__abx", "study", 42, "fedcba98765432109999");
    assert_eq!(a, "sp__abx.study-s42-f0123456789ab.bundles.json");
    assert_eq!(b, "sp__abx.study-s42-ffedcba987654.bundles.json");
    assert_ne!(a, b);
    assert_eq!(
        assigned_file_name("sp__abx", "random", 42, "abc"),
        "sp__abx.random-s42-fabc.bundles.json"
    );
    assert_ne!(
        assigned_file_name("sp__abx", "random", 42, "abc"),
        file_name("sp__abx", "random", 42)
    );

    let dir = tempfile::tempdir().unwrap();
    assert!(!outputs_exist_drawn(dir.path(), "sp__abx", 42, &[]));
    assert!(!outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));

    let write_doc = |scheme: &str, band: f64, with_tie: bool, fold_sha: Option<&str>| {
        let path = dir.path().join(file_name("sp__abx", scheme, 42));
        let tie = if with_tie {
            serde_json::json!({ "scheme": scheme })
        } else {
            serde_json::Value::Null
        };
        let mut doc = serde_json::json!({
            "format": FORMAT,
            "evaluation_revision": crate::analysis::EVALUATION_REVISION,
            "dataset": "sp__abx",
            "scheme": scheme,
            "seed": 42,
            "tie_rule": "float",
            "identifiability_band": band,
            "learners": [],
            "tie_sensitivity_summary": tie,
        });
        if let Some(sha) = fold_sha {
            let obj = doc.as_object_mut().unwrap();
            obj.insert("fold_file_sha256".into(), sha.into());
        }
        std::fs::write(&path, serde_json::to_vec(&doc).unwrap()).unwrap();
    };

    write_doc("random", 0.95, false, None);
    assert!(!outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));
    write_doc("final", 0.95, false, None);
    assert!(outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));
    assert!(!outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        99,
        &["random", "final"]
    ));

    // With an active LearnBundleConfig, band and tie_check must match.
    let _guard = install_learn_config(LearnBundleConfig {
        out_dir: dir.path().to_path_buf(),
        band: 0.95,
        tie_check: false,
    })
    .unwrap();
    assert!(outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));
    let _guard_band = install_learn_config(LearnBundleConfig {
        out_dir: dir.path().to_path_buf(),
        band: 0.90,
        tie_check: false,
    })
    .unwrap();
    assert!(!outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));
    drop(_guard_band);
    let _guard_tie = install_learn_config(LearnBundleConfig {
        out_dir: dir.path().to_path_buf(),
        band: 0.95,
        tie_check: true,
    })
    .unwrap();
    assert!(!outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));
    write_doc("random", 0.95, true, None);
    assert!(outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));

    // A fold-file report or corrupt JSON does not satisfy outputs_exist_drawn.
    write_doc("random", 0.95, true, Some("deadbeef"));
    assert!(!outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));
    std::fs::write(dir.path().join(file_name("sp__abx", "random", 42)), b"{").unwrap();
    assert!(!outputs_exist_drawn(
        dir.path(),
        "sp__abx",
        42,
        &["random", "final"]
    ));
}

#[test]
fn outputs_exist_drawn_matching_validates_provenance_and_writer_round_trip() {
    use crate::learn::eval::{EvalConfig, Role};

    let x = board();
    let y = Bits::from_indices(x.cols, 0..20);
    let groups = vec![0u32; x.cols];
    let labels = names(x.rows);
    let dict = dictionary(&x, &labels);
    let models = fold_models();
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
    let dir = tempfile::tempdir().unwrap();
    let bcfg = LearnBundleConfig {
        out_dir: dir.path().to_path_buf(),
        band: 0.95,
        tie_check: false,
    };
    let cfg = EvalConfig {
        seed: 42,
        screened_features: 500,
        ..Default::default()
    };
    let sha = "a".repeat(64);
    let written = write_drawn_reports(
        &bcfg,
        &dict,
        "all_features",
        "sp__abx",
        "sp",
        "abx",
        &x,
        &y,
        &groups,
        &[],
        7,
        &cfg,
        &[],
        std::slice::from_ref(&models),
        &finals,
        Some(sha.clone()),
    )
    .unwrap();
    assert_eq!(written.len(), 2);
    for path in &written {
        let doc: serde_json::Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
        assert_eq!(doc["companion_report_sha256"], sha);
        assert_eq!(doc["screened_features"], 500);
        assert_eq!(doc["min_support"], 7);
    }

    let schemes = ["example", "final"];
    let matches = |report_sha: &str, screened: usize, support: usize| {
        outputs_exist_drawn_matching(
            dir.path(),
            "sp__abx",
            42,
            &schemes,
            report_sha,
            screened,
            support,
        )
    };
    assert!(matches(&sha, 500, 7));
    let other_sha = "b".repeat(64);
    assert!(!matches(&other_sha, 500, 7));
    assert!(!matches(&sha, 250, 7));
    assert!(!matches(&sha, 500, 3));

    // Active LearnBundleConfig constraints still apply alongside provenance checks.
    let _guard = install_learn_config(bcfg.clone()).unwrap();
    assert!(matches(&sha, 500, 7));
    let _guard_band = install_learn_config(LearnBundleConfig {
        band: 0.90,
        ..bcfg.clone()
    })
    .unwrap();
    assert!(!matches(&sha, 500, 7));
    drop(_guard_band);
    drop(_guard);

    // Removing any single provenance field from one file invalidates the cache.
    let final_path = dir.path().join(file_name("sp__abx", "final", 42));
    let original_final = std::fs::read(&final_path).unwrap();
    for field in [
        "companion_report_sha256",
        "screened_features",
        "min_support",
    ] {
        let mut doc: serde_json::Value = serde_json::from_slice(&original_final).unwrap();
        doc.as_object_mut().unwrap().remove(field);
        std::fs::write(&final_path, serde_json::to_vec(&doc).unwrap()).unwrap();
        assert!(!matches(&sha, 500, 7), "missing {field} must invalidate");
    }
    std::fs::write(&final_path, &original_final).unwrap();
    assert!(matches(&sha, 500, 7));

    // Assigned fold-file bundle reports also record provenance fields.
    let roles = vec![Role::Train; x.cols];
    let assigned_sha = "c".repeat(64);
    let assigned_split = scored([0.5; 5]);
    let assigned_path = write_assigned_report(
        &bcfg,
        &dict,
        "all_features",
        "sp__abx",
        "sp",
        "abx",
        "0123456789abcdef",
        &x,
        &y,
        &groups,
        &[],
        &roles,
        &models,
        &assigned_split,
        &[],
        5,
        &cfg,
        Some(assigned_sha.clone()),
    )
    .unwrap();
    let assigned_doc: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&assigned_path).unwrap()).unwrap();
    assert_eq!(assigned_doc["fold_file_sha256"], "0123456789abcdef");
    assert_eq!(assigned_doc["companion_report_sha256"], assigned_sha);
    assert_eq!(assigned_doc["screened_features"], 500);
    assert_eq!(assigned_doc["min_support"], 5);
}

#[test]
fn standalone_spec_accepts_six_learner_splits_with_catalog() {
    let orig = scored([0.5, 0.75, 0.6875, 0.375, 0.25]);
    let exact = scored([0.5, 0.703125, 0.734375, 0.375, 0.25]);
    let catalog_row = LearnerResult {
        learner: "catalog".into(),
        metrics: Some(BinaryMetrics {
            n: 128,
            balanced_accuracy: 0.99,
            ..Default::default()
        }),
        called_metrics: None,
        fold_balanced_accuracy: vec![],
        roc: vec![],
        scores: vec![0.5; 128],
        conformal: vec![],
        fold_complexity: vec![],
        seconds: 0.0,
        no_call: None,
        lasso_fits: None,
    };
    let mut orig_6 = orig.clone();
    orig_6.learners.push(catalog_row.clone());
    let mut exact_6 = exact.clone();
    exact_6.learners.push(catalog_row);

    let run = |original: SplitResult, exact: SplitResult| {
        run_standalone_spec(
            BundleReportSpec {
                n_samples: 4,
                names: vec!["f0".into(), "f1".into()],
                matrix_rows: Some(vec![vec![1, 1, 0, 0], vec![0, 0, 1, 1]]),
                row_indices: None,
                row_bits_base64: None,
                fit_mask: None,
                off_sample: Some(0),
                tied: None,
                tied_names: None,
                band: 0.95,
                displays: Some(vec![vec![0], vec![1]]),
                display_names: None,
                learners: None,
                scheme: Some("example".into()),
                tie_sensitivity: Some(TieSensitivitySpec {
                    original,
                    exact,
                    traces: vec![
                        trace("cart", TieRule::Float, 4, 2),
                        trace("cart", TieRule::Exact, 4, 1),
                    ],
                    trace_files: vec![],
                }),
                cohort_feature_count: None,
                subset_note: None,
            },
            None,
        )
    };

    let base = run(orig, exact.clone()).unwrap();
    let both_six = run(orig_6.clone(), exact_6).unwrap();
    let mixed = run(orig_6.clone(), exact.clone()).unwrap();
    let base_val = serde_json::to_value(&base).unwrap();
    assert_eq!(serde_json::to_value(&both_six).unwrap(), base_val);
    assert_eq!(serde_json::to_value(&mixed).unwrap(), base_val);
    let summary = both_six.tie_sensitivity_summary.as_ref().unwrap();
    assert_eq!(summary.learners.len(), LEARNERS.len());
    assert_eq!(summary.original_winner, "cart");
    assert_eq!(summary.exact_winner, "rf");
    assert!(summary.winner_changed);

    // Dropping a core learner while keeping "catalog" must still be rejected.
    let mut missing_core = orig_6;
    missing_core.learners.retain(|r| r.learner != "lasso");
    assert!(run(missing_core, exact).is_err());
}

#[test]
fn remove_dataset_outputs_prunes_only_matching_dataset_bundle_files() {
    fn write_bundle(
        dir: &std::path::Path,
        name: &str,
        format: &str,
        dataset: &str,
        scheme: &str,
        seed: u64,
        fold_sha: Option<&str>,
    ) {
        let mut doc = serde_json::json!({
            "format": format,
            "dataset": dataset,
            "scheme": scheme,
            "seed": seed,
            "learners": [],
        });
        if let Some(sha) = fold_sha {
            let obj = doc.as_object_mut().unwrap();
            obj.insert("fold_file_sha256".into(), sha.into());
        }
        std::fs::write(dir.join(name), serde_json::to_vec(&doc).unwrap()).unwrap();
    }

    let dir = tempfile::tempdir().unwrap();
    let missing = dir.path().join("does_not_exist");
    assert_eq!(remove_dataset_outputs(&missing, "sp__abx").unwrap(), 0);

    // (a) Real FORMAT bundles matching the active default seed (42): DELETED.
    let active_random = file_name("sp__abx", "random", 42);
    let active_final = file_name("sp__abx", "final", 42);
    write_bundle(
        dir.path(),
        &active_random,
        FORMAT,
        "sp__abx",
        "random",
        42,
        None,
    );
    write_bundle(
        dir.path(),
        &active_final,
        FORMAT,
        "sp__abx",
        "final",
        42,
        None,
    );

    // (b) Another seed's real FORMAT bundle (seed 7): PRESERVED.
    let other_seed = file_name("sp__abx", "random", 7);
    write_bundle(
        dir.path(),
        &other_seed,
        FORMAT,
        "sp__abx",
        "random",
        7,
        None,
    );

    // (c) Fold-file real FORMAT bundles (seed 42): PRESERVED.
    let fold_file_study = assigned_file_name("sp__abx", "study", 42, "0123456789abcdef");
    let fold_file_random = assigned_file_name("sp__abx", "random", 42, "0123456789abcdef");
    write_bundle(
        dir.path(),
        &fold_file_study,
        FORMAT,
        "sp__abx",
        "study",
        42,
        Some("0123456789abcdef"),
    );
    write_bundle(
        dir.path(),
        &fold_file_random,
        FORMAT,
        "sp__abx",
        "random",
        42,
        Some("0123456789abcdef"),
    );

    // (d) Standalone `{}` file at a matching drawn filename and a standalone-format
    // bundle: BOTH PRESERVED.
    let empty_lineage = file_name("sp__abx", "lineage", 42);
    std::fs::write(dir.path().join(&empty_lineage), b"{}").unwrap();
    let standalone_other = "sp__abx.custom-s42.bundles.json".to_string();
    write_bundle(
        dir.path(),
        &standalone_other,
        STANDALONE_FORMAT,
        "sp__abx",
        "custom",
        42,
        None,
    );

    // Unrelated dataset and non-bundle files: PRESERVED.
    let other_dataset = file_name("sp__abx2", "random", 42);
    write_bundle(
        dir.path(),
        &other_dataset,
        FORMAT,
        "sp__abx2",
        "random",
        42,
        None,
    );
    let selective_file = "sp__abx.random-s42.selective.json".to_string();
    let extra_dot_file = "sp__abx.extra.dot-s42.bundles.json".to_string();
    let readme_file = "README.txt".to_string();
    for name in [&selective_file, &extra_dot_file, &readme_file] {
        std::fs::write(dir.path().join(name), b"{}").unwrap();
    }

    let removed = remove_dataset_outputs(dir.path(), "sp__abx").unwrap();
    assert_eq!(removed, 2);
    assert!(!dir.path().join(&active_random).exists());
    assert!(!dir.path().join(&active_final).exists());

    for keep in [
        &other_seed,
        &fold_file_study,
        &fold_file_random,
        &empty_lineage,
        &standalone_other,
        &other_dataset,
        &selective_file,
        &extra_dot_file,
        &readme_file,
    ] {
        assert!(dir.path().join(keep).exists(), "{keep} should stay");
    }
    assert_eq!(remove_dataset_outputs(dir.path(), "sp__abx").unwrap(), 0);

    // Replacing lineage s42 with a STANDALONE_FORMAT file still preserves it.
    write_bundle(
        dir.path(),
        &empty_lineage,
        STANDALONE_FORMAT,
        "sp__abx",
        "lineage",
        42,
        None,
    );
    assert_eq!(remove_dataset_outputs(dir.path(), "sp__abx").unwrap(), 0);
    assert!(dir.path().join(&empty_lineage).exists());

    // Scoped seed-7 cleanup deletes only seed-7's drawn bundle and keeps
    // fold-file and other-dataset outputs intact.
    let removed_s7 = remove_dataset_outputs_for(dir.path(), "sp__abx", 7, &DRAWN_SCHEMES).unwrap();
    assert_eq!(removed_s7, 1);
    assert!(!dir.path().join(&other_seed).exists());
    assert!(dir.path().join(&fold_file_study).exists());
    assert!(dir.path().join(&other_dataset).exists());

    // Assigned cleanup deletes only the exact matching fold-file bundle.
    assert!(
        !remove_assigned_output(dir.path(), "sp__abx", "study", 42, "wrongsha00000000").unwrap()
    );
    assert!(dir.path().join(&fold_file_study).exists());
    assert!(
        remove_assigned_output(dir.path(), "sp__abx", "study", 42, "0123456789abcdef").unwrap()
    );
    assert!(!dir.path().join(&fold_file_study).exists());
    assert!(dir.path().join(&fold_file_random).exists());
}

#[test]
fn remove_dataset_outputs_for_seed_drops_only_active_seed_without_prior_write() {
    let dir = tempfile::tempdir().unwrap();
    // Simulate a `--seed 7 --exp-bundle-report DIR` run where a dataset is
    // dropped before any write path sets the thread-local ACTIVE_SEED.
    let _guard = install_learn_config(LearnBundleConfig {
        out_dir: dir.path().to_path_buf(),
        band: 0.95,
        tie_check: false,
    })
    .unwrap();
    let write_bundle = |name: &str, scheme: &str, seed: u64| {
        let val = serde_json::json!({
            "format": FORMAT,
            "dataset": "sp__abx",
            "scheme": scheme,
            "seed": seed,
            "fold_file_sha256": serde_json::Value::Null,
        });
        std::fs::write(dir.path().join(name), serde_json::to_vec(&val).unwrap()).unwrap();
    };
    let s42_random = file_name("sp__abx", "random", 42);
    let s42_final = file_name("sp__abx", "final", 42);
    let s7_random = file_name("sp__abx", "random", 7);
    let s7_final = file_name("sp__abx", "final", 7);
    write_bundle(&s42_random, "random", 42);
    write_bundle(&s42_final, "final", 42);
    write_bundle(&s7_random, "random", 7);
    write_bundle(&s7_final, "final", 7);

    let removed = remove_dataset_outputs_for_seed(dir.path(), "sp__abx", 7).unwrap();
    assert_eq!(removed, 2);
    assert!(!dir.path().join(&s7_random).exists());
    assert!(!dir.path().join(&s7_final).exists());
    assert!(dir.path().join(&s42_random).exists());
    assert!(dir.path().join(&s42_final).exists());
}

#[test]
fn complete_linkage_near_groups_prevent_chaining_and_report_min_similarity() {
    // 6-node chain on 120 samples: row k is active on (1 + k)..=(40 + k).
    // Pairwise minority Jaccard for distance d = |a - b| is (40 - d) / (40 + d):
    //   d = 1: 39/41 = 0.9512 >= 0.95
    //   d = 2: 38/42 = 0.9048 >= 0.90 (< 0.95)
    //   d = 3: 37/43 = 0.8605 >= 0.85 (< 0.90)
    //   d = 4: 36/44 = 0.8182 < 0.85
    //   d = 5: 35/45 = 0.7778 < 0.85
    let n = 120;
    let mut x = BitMatrix::with_cols(n);
    for k in 0..6usize {
        x.push_row(Bits::from_indices(n, (1 + k)..=(40 + k)).words());
    }
    let labels = names(x.rows);
    let fit = Bits::ones(n);
    let tied: Vec<u32> = (0..x.rows as u32).collect();
    let d = BundleDictionary::new(&x, &fit, &labels, 0, &tied, 0.95).unwrap();

    // Endpoints r0 and r5 have similarity 35/45 < 0.85 and must never merge at any band.
    let end_rep = d.report(&[vec![0], vec![5]]).unwrap();
    for bo in &end_rep.near_bundle_jaccard {
        assert_eq!(bo.overlap.mean, Some(0.0), "band {}", bo.band);
    }

    // Every near group at every band must satisfy complete-linkage diameter >= band
    // and report its exact min_pairwise_similarity (1.0 for singletons).
    for band in BANDS {
        let groups = d.near_bundles(band).unwrap();
        let total_members: usize = groups.iter().map(|g| g.members.len()).sum();
        assert_eq!(total_members, x.rows);
        for g in &groups {
            if g.exact_classes == 1 {
                assert_eq!(g.min_pairwise_similarity, 1.0);
            } else {
                assert!(
                    g.min_pairwise_similarity >= band,
                    "band {band}: group {:?} min_sim {} < band",
                    g.members,
                    g.min_pairwise_similarity
                );
                let mut observed_min = 1.0_f64;
                for (ai, a_name) in g.members.iter().enumerate() {
                    let a_idx = labels.iter().position(|s| s == a_name).unwrap();
                    let pa = &d.partitions[d.class[a_idx]];
                    for b_name in &g.members[(ai + 1)..] {
                        let b_idx = labels.iter().position(|s| s == b_name).unwrap();
                        let pb = &d.partitions[d.class[b_idx]];
                        let sim = pa.similarity(pb, n as u32).unwrap().jaccard;
                        assert!(
                            sim >= band,
                            "band {band}: pair ({a_name}, {b_name}) sim {sim} < band"
                        );
                        observed_min = observed_min.min(sim);
                    }
                }
                approx(Some(g.min_pairwise_similarity), observed_min);
            }
        }
    }

    // Complete-linkage groups are invariant to off_sample.
    let ref_groups = d.near_bundles(0.95).unwrap();
    for off in [1usize, 20, 45, 119] {
        let d_off = BundleDictionary::new(&x, &fit, &labels, off, &tied, 0.95).unwrap();
        assert_eq!(d_off.near_bundles(0.95).unwrap(), ref_groups);
    }
}

#[test]
fn tied_universe_policy_exposes_exact_twin_filter_and_cap_above_4096() {
    use crate::learn::eval::{EvalConfig, Role};

    let n = 16usize;
    let fit = Bits::ones(n);

    // 1. At or below TIED_UNIVERSE_CAP (4096): all_features, filter inactive.
    let mut x_small = BitMatrix::with_cols(n);
    for i in 1..=10u64 {
        x_small.push_row(&[i << 1]);
    }
    let (tied_small, policy_small) = prespecified_tied_universe(&x_small, &fit, 0);
    assert_eq!(policy_small, "all_features");
    assert_eq!(tied_small.len(), 10);
    assert!(!is_exact_twin_filter_active(policy_small));

    // 2. Above TIED_UNIVERSE_CAP with <= 4096 exact-twin classes: exact_ties_only, filter active.
    let mut x_above = BitMatrix::with_cols(n);
    x_above.push_row(&[1u64 << 1]);
    x_above.push_row(&[1u64 << 1]);
    for i in 2..=(TIED_UNIVERSE_CAP as u64) {
        x_above.push_row(&[i << 1]);
    }
    assert_eq!(x_above.rows, TIED_UNIVERSE_CAP + 1);
    let (tied_above, policy_above) = prespecified_tied_universe(&x_above, &fit, 0);
    assert_eq!(policy_above, "exact_ties_only");
    assert_eq!(tied_above, vec![0, 1]);
    assert!(is_exact_twin_filter_active(policy_above));

    // 3. Above TIED_UNIVERSE_CAP with > 4096 exact-twin classes: empty_above_cap, filter active.
    let mut x_huge = BitMatrix::with_cols(n);
    for i in 1..=(TIED_UNIVERSE_CAP as u64 + 1) {
        x_huge.push_row(&[i << 1]);
        x_huge.push_row(&[i << 1]);
    }
    let (tied_huge, policy_huge) = prespecified_tied_universe(&x_huge, &fit, 0);
    assert_eq!(policy_huge, "empty_above_cap");
    assert!(tied_huge.is_empty());
    assert!(is_exact_twin_filter_active(policy_huge));

    // 4. Written DatasetBundleReport JSON carries exact_twin_filter_active and tied_universe_cap.
    let x = board();
    let y = Bits::from_indices(x.cols, 0..20);
    let groups = vec![0u32; x.cols];
    let labels = names(x.rows);
    let dict = dictionary(&x, &labels);
    let models = fold_models();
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
    let dir = tempfile::tempdir().unwrap();
    let bcfg = LearnBundleConfig {
        out_dir: dir.path().to_path_buf(),
        band: 0.95,
        tie_check: false,
    };
    let cfg = EvalConfig {
        seed: 42,
        ..Default::default()
    };

    let drawn_paths = write_drawn_reports(
        &bcfg,
        &dict,
        "exact_ties_only",
        "sp__abx",
        "sp",
        "abx",
        &x,
        &y,
        &groups,
        &[],
        3,
        &cfg,
        &[],
        std::slice::from_ref(&models),
        &finals,
        None,
    )
    .unwrap();
    for path in &drawn_paths {
        let doc: serde_json::Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
        assert_eq!(doc["tied_universe_policy"], "exact_ties_only");
        assert_eq!(doc["exact_twin_filter_active"], true);
        assert_eq!(doc["tied_universe_cap"], TIED_UNIVERSE_CAP);
    }

    let roles = vec![Role::Train; x.cols];
    let assigned_path = write_assigned_report(
        &bcfg,
        &dict,
        "all_features",
        "sp__abx",
        "sp",
        "abx",
        "0123456789abcdef",
        &x,
        &y,
        &groups,
        &[],
        &roles,
        &models,
        &scored([0.5; 5]),
        &[],
        3,
        &cfg,
        None,
    )
    .unwrap();
    let assigned_doc: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&assigned_path).unwrap()).unwrap();
    assert_eq!(assigned_doc["tied_universe_policy"], "all_features");
    assert_eq!(assigned_doc["exact_twin_filter_active"], false);
    assert_eq!(assigned_doc["tied_universe_cap"], TIED_UNIVERSE_CAP);
}

#[test]
fn standalone_spec_discloses_subset_cohort_feature_count_and_rejects_invalid() {
    let base_json = || {
        serde_json::json!({
            "n_samples": 4,
            "names": ["f0", "f1"],
            "matrix_rows": [[1, 1, 0, 0], [0, 0, 1, 1]],
            "displays": [[0], [1]]
        })
    };

    // Without cohort_feature_count, subset fields are omitted cleanly.
    let plain_spec: BundleReportSpec = serde_json::from_value(base_json()).unwrap();
    let plain = run_standalone_spec(plain_spec, None).unwrap();
    assert_eq!(plain.cohort_feature_count, None);
    assert!(!plain.is_subset);
    assert_eq!(plain.subset_note, None);
    let plain_val = serde_json::to_value(&plain).unwrap();
    assert!(plain_val.get("cohort_feature_count").is_none());
    assert!(plain_val.get("is_subset").is_none());
    assert!(plain_val.get("subset_note").is_none());

    // Equal cohort_feature_count == names.len() is not a subset.
    let mut full_json = base_json();
    full_json["cohort_feature_count"] = 2.into();
    let full_spec: BundleReportSpec = serde_json::from_value(full_json).unwrap();
    let full = run_standalone_spec(full_spec, None).unwrap();
    assert_eq!(full.cohort_feature_count, Some(2));
    assert!(!full.is_subset);
    let full_val = serde_json::to_value(&full).unwrap();
    assert_eq!(full_val["cohort_feature_count"], 2);
    assert!(full_val.get("is_subset").is_none());

    // Larger cohort_feature_count discloses is_subset: true and carries subset_note.
    let mut sub_json = base_json();
    sub_json["cohort_feature_count"] = 203_131.into();
    sub_json["subset_note"] = "top screened subset of full cohort".into();
    let sub_spec: BundleReportSpec = serde_json::from_value(sub_json).unwrap();
    let sub = run_standalone_spec(sub_spec, None).unwrap();
    assert_eq!(sub.cohort_feature_count, Some(203_131));
    assert!(sub.is_subset);
    assert_eq!(
        sub.subset_note.as_deref(),
        Some("top screened subset of full cohort")
    );
    let sub_val = serde_json::to_value(&sub).unwrap();
    assert_eq!(sub_val["feature_count"], 2);
    assert_eq!(sub_val["cohort_feature_count"], 203_131);
    assert_eq!(sub_val["is_subset"], true);
    assert_eq!(sub_val["subset_note"], "top screened subset of full cohort");

    // cohort_feature_count < names.len() is rejected.
    let mut bad_json = base_json();
    bad_json["cohort_feature_count"] = 1.into();
    let bad_spec: BundleReportSpec = serde_json::from_value(bad_json).unwrap();
    assert!(run_standalone_spec(bad_spec, None).is_err());
}
