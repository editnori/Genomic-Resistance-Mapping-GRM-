"""Pure-NumPy unit, stress-immunity, zero-batch-drift, and 5/5 grouped-fold
held-out label-perturbation invariance tests for zero-clone archetype-quota
view selection and inner-OOF locked asymmetric clinical payoff matrices in
`scripts/selective/prob_combiner.py`.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "selective"))

from prob_combiner import (  # noqa: E402
    DEFAULT_MIN_L1_DEDUP,
    PROB_COMBINER_SCHEMA,
    VALID_PAYOFF_MODES,
    CalibratedProbCombiner,
    apply_locked_payoff,
    calibrate_oof_threshold,
    deduplicate_and_quota_views,
    fit_locked_asymmetric_payoff,
)


def _balanced_accuracy(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    y = (np.asarray(y_true) > 0.5).astype(np.int8)
    yh = (np.asarray(y_pred) > 0.5).astype(np.int8)
    tpr = float(np.mean(yh[y == 1] == 1))
    tnr = float(np.mean(yh[y == 0] == 0))
    return 0.5 * (tpr + tnr)


def _vme_rate(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    y = (np.asarray(y_true) > 0.5).astype(np.int8)
    yh = (np.asarray(y_pred) > 0.5).astype(np.int8)
    return float(np.mean(yh[y == 1] == 0))


def _sigmoid(z: np.ndarray) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    return 1.0 / (1.0 + np.exp(-arr))


class TestZeroCloneQuotaAndLockedPayoff(unittest.TestCase):
    def test_deduplicate_and_quota_drops_near_clones_and_keeps_distinct_views(self):
        rng = np.random.default_rng(13101)
        n = 500
        y = (rng.random(n) < 0.30).astype(np.int8)
        base = np.where(y == 1, rng.normal(1.5, 0.9, size=n), rng.normal(-1.5, 0.9, size=n))

        p_strong = _sigmoid(base)
        p_clone_a = _sigmoid(base + 1.5e-3)
        p_clone_b = _sigmoid(base - 1.5e-3)
        p_clone_c = _sigmoid(base + 3.0e-3)
        p_distinct_tree = _sigmoid(0.9 * base + rng.normal(0.0, 0.55, size=n))
        p_distinct_kmer = _sigmoid(0.75 * base + rng.normal(0.0, 0.70, size=n))

        # Verify injected clones strictly satisfy mean L1 < 1e-3 against strongest view.
        for clone in (p_clone_a, p_clone_b, p_clone_c):
            self.assertLess(float(np.mean(np.abs(clone - p_strong))), 1e-3)

        P = np.column_stack([p_strong, p_distinct_tree, p_distinct_kmer, p_clone_a, p_clone_b, p_clone_c])
        fams = ["block_linear", "tree_gbdt", "kmer_linear", "block_linear", "block_linear", "block_linear"]

        sel, diag = deduplicate_and_quota_views(
            P, y, families=fams, min_l1_dedup=DEFAULT_MIN_L1_DEDUP, max_per_family=2
        )
        self.assertEqual(diag["n_input_views"], 6)
        self.assertEqual(diag["n_dropped_clone"], 3)
        self.assertEqual(diag["n_selected_views"], 3)
        sel_set = set(sel.tolist())
        self.assertIn(1, sel_set)
        self.assertIn(2, sel_set)
        # Exactly one representative from the 4-member clone cluster {0, 3, 4, 5} survives,
        # and it must be the lowest-OOF-log-loss member of that cluster.
        cluster = [0, 3, 4, 5]
        surviving_cluster = [idx for idx in cluster if idx in sel_set]
        self.assertEqual(len(surviving_cluster), 1)
        best_cluster_member = min(cluster, key=lambda j: (round(diag["model_oof_log_losses"][j], 12), j))
        self.assertEqual(surviving_cluster[0], best_cluster_member)
        self.assertEqual(diag["selected_family_counts"], {"block_linear": 1, "kmer_linear": 1, "tree_gbdt": 1})

        # Exact duplicate copies must deterministically keep the earliest column index [0, 1, 2].
        P_exact = np.column_stack([p_strong, p_distinct_tree, p_distinct_kmer, p_strong.copy(), p_strong.copy()])
        sel_exact, diag_exact = deduplicate_and_quota_views(
            P_exact, y, families=fams[:5], min_l1_dedup=DEFAULT_MIN_L1_DEDUP, max_per_family=2
        )
        self.assertEqual(diag_exact["n_dropped_clone"], 2)
        self.assertEqual(sorted(sel_exact.tolist()), [0, 1, 2])

    def test_diversity_quota_blocks_correlated_same_family_flooding(self):
        rng = np.random.default_rng(13102)
        n = 450
        y = (rng.random(n) < 0.40).astype(np.int8)
        base = np.where(y == 1, rng.normal(1.4, 0.8, size=n), rng.normal(-1.4, 0.8, size=n))

        # Four distinct variants of the same family with pairwise mean L1 > 2e-3 (above clone floor).
        p_lin_best = _sigmoid(base)
        p_lin_v2 = _sigmoid(base + 0.08)
        p_lin_v3 = _sigmoid(base - 0.08)
        p_lin_v4 = _sigmoid(base + 0.14)
        p_tree = _sigmoid(0.85 * base + rng.normal(0.0, 0.6, size=n))
        p_kmer = _sigmoid(0.70 * base + rng.normal(0.0, 0.8, size=n))

        for alt in (p_lin_v2, p_lin_v3, p_lin_v4):
            self.assertGreater(float(np.mean(np.abs(alt - p_lin_best))), DEFAULT_MIN_L1_DEDUP)

        P = np.column_stack([p_lin_best, p_lin_v2, p_lin_v3, p_lin_v4, p_tree, p_kmer])
        fams = ["linear", "linear", "linear", "linear", "tree", "kmer"]

        sel_q1, diag_q1 = deduplicate_and_quota_views(
            P, y, families=fams, min_l1_dedup=DEFAULT_MIN_L1_DEDUP, max_per_family=1
        )
        self.assertEqual(diag_q1["n_dropped_quota"], 3)
        self.assertEqual(diag_q1["n_selected_views"], 3)
        self.assertEqual(diag_q1["selected_family_counts"], {"kmer": 1, "linear": 1, "tree": 1})
        self.assertIn(4, sel_q1.tolist())
        self.assertIn(5, sel_q1.tolist())

        sel_q2, diag_q2 = deduplicate_and_quota_views(
            P, y, families=fams, min_l1_dedup=DEFAULT_MIN_L1_DEDUP, max_per_family=2, top_k=4
        )
        self.assertEqual(diag_q2["n_selected_views"], 4)
        self.assertEqual(diag_q2["selected_family_counts"]["linear"], 2)
        self.assertEqual(len(sel_q2), 4)

    def test_combiner_clone_stress_immunity_zero_drift(self):
        rng = np.random.default_rng(13103)
        n_tr, n_te = 600, 300
        y_all = (rng.random(n_tr + n_te) < 0.25).astype(np.int8)
        sig = np.where(y_all == 1, rng.normal(1.6, 0.85, size=n_tr + n_te), rng.normal(-1.6, 0.85, size=n_tr + n_te))

        p0 = _sigmoid(sig)
        p1 = _sigmoid(0.95 * sig + rng.normal(0.0, 0.45, size=n_tr + n_te))
        p2 = _sigmoid(0.80 * sig + rng.normal(0.0, 0.60, size=n_tr + n_te))
        P_clean = np.column_stack([p0, p1, p2])
        fams_clean = ["block_linear", "tree_gbdt", "kmer_linear"]

        # Inject 3 near-duplicate copies of the strongest model (mean L1 < 1e-3).
        clones = [_sigmoid(sig + s) for s in (1.5e-3, -1.5e-3, 3.0e-3)]
        P_stress = np.column_stack([P_clean] + clones)
        fams_stress = fams_clean + ["block_linear"] * 3

        # Unhardened baseline drifts noticeably under 3 injected clones.
        base_clean = CalibratedProbCombiner(
            method="fisher_rao_l2", weighting="oof_log_loss", log_loss_temperature=0.25
        ).fit(P_clean[:n_tr], y_all[:n_tr])
        base_stress = CalibratedProbCombiner(
            method="fisher_rao_l2", weighting="oof_log_loss", log_loss_temperature=0.25
        ).fit(P_stress[:n_tr], y_all[:n_tr])
        base_drift = float(np.max(np.abs(base_clean.predict_proba(P_clean[n_tr:]) - base_stress.predict_proba(P_stress[n_tr:]))))
        self.assertGreater(base_drift, 1e-2)

        # Hardened zero-clone + diversity-quota combiner is immune to injected clones.
        zc_clean = CalibratedProbCombiner(
            method="fisher_rao_l2",
            weighting="oof_log_loss",
            log_loss_temperature=0.25,
            min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
            max_per_family=2,
        ).fit(P_clean[:n_tr], y_all[:n_tr], families=fams_clean)
        zc_stress = CalibratedProbCombiner(
            method="fisher_rao_l2",
            weighting="oof_log_loss",
            log_loss_temperature=0.25,
            min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
            max_per_family=2,
        ).fit(P_stress[:n_tr], y_all[:n_tr], families=fams_stress)

        self.assertEqual(zc_stress.selection_diagnostics_["n_dropped_clone"], 3)
        self.assertEqual(zc_stress.n_selected_models_, 3)
        p_c = zc_clean.predict_proba(P_clean[n_tr:])
        p_s = zc_stress.predict_proba(P_stress[n_tr:])
        zc_drift = float(np.max(np.abs(p_c - p_s)))
        self.assertLess(zc_drift, 5e-4)
        self.assertLess(zc_drift, 0.05 * base_drift)

        # Exact duplicate clones must produce bit-for-bit zero drift (0.0).
        P_exact_stress = np.column_stack([P_clean, p0.copy(), p0.copy(), p0.copy()])
        zc_exact = CalibratedProbCombiner(
            method="fisher_rao_l2",
            weighting="oof_log_loss",
            log_loss_temperature=0.25,
            min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
            max_per_family=2,
        ).fit(P_exact_stress[:n_tr], y_all[:n_tr], families=fams_stress)
        self.assertEqual(zc_exact.selection_diagnostics_["n_dropped_clone"], 3)
        self.assertEqual(
            float(np.max(np.abs(p_c - zc_exact.predict_proba(P_exact_stress[n_tr:])))),
            0.0,
        )
        self.assertEqual(zc_clean.to_dict()["schema"], PROB_COMBINER_SCHEMA)

    def test_locked_payoff_equivalence_and_cost_monotonicity(self):
        rng = np.random.default_rng(13104)
        n_tr, n_te = 1000, 600
        pi = 0.20
        y_all = (rng.random(n_tr + n_te) < pi).astype(np.int8)
        llr = np.where(y_all == 1, rng.normal(1.2, 0.9, size=n_tr + n_te), rng.normal(-1.2, 0.9, size=n_tr + n_te))
        probs = _sigmoid(llr + float(np.log(pi / (1.0 - pi))))

        p_tr, y_tr = probs[:n_tr], y_all[:n_tr]
        p_te, y_te = probs[n_tr:], y_all[n_tr:]

        # Exact equivalence between balanced_bayes_cost payoff matrix and calibrate_oof_threshold.
        for ratio in (1.0, 1.5, 2.0, 3.0):
            M, diag = fit_locked_asymmetric_payoff(
                p_tr, y_tr, cost_fn=ratio, cost_fp=1.0, mode="balanced_bayes_cost", return_diagnostics=True
            )
            thr = calibrate_oof_threshold(p_tr, y_tr, mode="balanced_bayes_cost", vme_cost=ratio, me_cost=1.0)
            self.assertAlmostEqual(diag["effective_threshold"], thr, places=12)
            calls_m = apply_locked_payoff(p_te, M)
            calls_t = (p_te >= thr).astype(np.int8)
            self.assertTrue(np.array_equal(calls_m, calls_t))

        # Monotonicity of effective threshold and held-out VME across all cost-ratio modes.
        ratios = [0.5, 1.0, 1.5, 2.0, 3.0, 5.0]
        for mode in ("balanced_bayes_cost", "analytic_balanced", "bayes_cost", "analytic_bayes"):
            thrs = []
            vmes = []
            for ratio in ratios:
                M, diag = fit_locked_asymmetric_payoff(
                    p_tr, y_tr, cost_fn=ratio, cost_fp=1.0, mode=mode, return_diagnostics=True
                )
                thrs.append(float(diag["effective_threshold"]))
                vmes.append(_vme_rate(y_te, apply_locked_payoff(p_te, M)))
            for a, b in zip(thrs[:-1], thrs[1:]):
                self.assertLessEqual(b, a + 1e-12, f"Non-monotone threshold in {mode}: {thrs}")
            self.assertLess(vmes[-1], vmes[1], f"Expected lower VME at 5:1 vs 1:1 in {mode}")

        # Prevalence-normalized analytic_balanced at 1:1 beats fixed 0.50 on imbalanced pi = 0.20.
        M_bal1 = fit_locked_asymmetric_payoff(p_tr, y_tr, cost_fn=1.0, cost_fp=1.0, mode="analytic_balanced")
        ba_bal = _balanced_accuracy(y_te, apply_locked_payoff(p_te, M_bal1))
        ba_050 = _balanced_accuracy(y_te, (p_te >= 0.50).astype(np.int8))
        self.assertGreater(ba_bal, ba_050 + 0.05)

    def test_locked_payoff_zero_transductive_test_batch_drift(self):
        rng = np.random.default_rng(13105)
        n_tr, n_te = 500, 200
        y_tr = (rng.random(n_tr) < 0.30).astype(np.int8)
        p_tr = _sigmoid(np.where(y_tr == 1, rng.normal(1.2, 0.9, size=n_tr), rng.normal(-1.2, 0.9, size=n_tr)))
        p_te = rng.uniform(0.01, 0.99, size=n_te)

        for mode in VALID_PAYOFF_MODES:
            M = fit_locked_asymmetric_payoff(p_tr, y_tr, cost_fn=1.5, cost_fp=1.0, mode=mode)
            full_calls = apply_locked_payoff(p_te, M)

            # 1. Single-isolate streaming scoring must match full-batch scoring bit-for-bit.
            single_calls = np.array(
                [int(apply_locked_payoff(p_te[i : i + 1], M)[0]) for i in range(n_te)],
                dtype=np.int8,
            )
            self.assertTrue(np.array_equal(full_calls, single_calls), f"Single-sample drift in {mode}")

            # 2. Reordered batch scoring must match bit-for-bit after un-permuting.
            perm = rng.permutation(n_te)
            perm_calls = apply_locked_payoff(p_te[perm], M)
            self.assertTrue(np.array_equal(perm_calls, full_calls[perm]), f"Permutation drift in {mode}")

            # 3. Skewed sub-batch (high-probability slice only) must match full-batch calls identically.
            high_mask = p_te > 0.60
            if np.any(high_mask):
                sub_calls = apply_locked_payoff(p_te[high_mask], M)
                self.assertTrue(np.array_equal(sub_calls, full_calls[high_mask]), f"Sub-batch drift in {mode}")

    def test_multiclass_locked_emcc_payoff_zero_batch_drift(self):
        rng = np.random.default_rng(13106)
        logits_tr = rng.normal(0.0, 1.3, size=(400, 3))
        logits_te = rng.normal(0.0, 1.3, size=(120, 3))
        P_tr = np.exp(logits_tr - np.max(logits_tr, axis=1, keepdims=True))
        P_tr /= np.sum(P_tr, axis=1, keepdims=True)
        P_te = np.exp(logits_te - np.max(logits_te, axis=1, keepdims=True))
        P_te /= np.sum(P_te, axis=1, keepdims=True)

        M, diag = fit_locked_asymmetric_payoff(P_tr, mode="emcc", return_diagnostics=True)
        self.assertEqual(M.shape, (3, 3))
        self.assertTrue(np.all(np.isfinite(M)))
        self.assertEqual(diag["n_classes"], 3)

        batch_calls = apply_locked_payoff(P_te, M)
        self.assertTrue(set(np.unique(batch_calls).tolist()).issubset({0, 1, 2}))
        single_calls = np.array(
            [int(apply_locked_payoff(P_te[i : i + 1], M)[0]) for i in range(P_te.shape[0])],
            dtype=np.int8,
        )
        self.assertTrue(np.array_equal(batch_calls, single_calls))

    def test_five_fold_grouped_outer_label_perturbation_invariance_zero_diff(self):
        rng = np.random.default_rng(13107)
        n_groups = 30
        per_group = 15
        n_total = n_groups * per_group
        groups = np.repeat(np.arange(n_groups), per_group)
        y_all = (rng.random(n_total) < 0.28).astype(np.int8)
        base = np.where(y_all == 1, rng.normal(1.4, 0.9, size=n_total), rng.normal(-1.4, 0.9, size=n_total))

        p0 = _sigmoid(base)
        p1 = _sigmoid(0.9 * base + rng.normal(0.0, 0.45, size=n_total))
        p2 = _sigmoid(0.8 * base + rng.normal(0.0, 0.55, size=n_total))
        p3 = _sigmoid(base + 1.2e-3)
        p4 = _sigmoid(base - 1.2e-3)
        P_all = np.column_stack([p0, p1, p2, p3, p4])
        fams = ["block_linear", "tree_gbdt", "kmer_linear", "block_linear", "block_linear"]

        configs = [
            dict(
                method="fisher_rao_l2",
                weighting="oof_log_loss",
                log_loss_temperature=0.25,
                min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
                max_per_family=2,
                payoff_mode="balanced_bayes_cost",
                vme_cost=1.5,
                me_cost=1.0,
            ),
            dict(
                method="fisher_rao_l2",
                weighting="oof_log_loss",
                log_loss_temperature=0.25,
                min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
                max_per_family=1,
                payoff_mode="analytic_balanced",
                vme_cost=2.0,
                me_cost=1.0,
            ),
            dict(
                method="pseudo_huber_logit",
                weighting="oof_log_loss",
                min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
                max_per_family=2,
                payoff_mode="bayes_cost",
                vme_cost=1.5,
                me_cost=1.0,
            ),
            dict(
                method="fisher_rao_l2",
                weighting="equal",
                min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
                max_per_family=2,
                payoff_mode="emcc",
            ),
        ]

        for cfg in configs:
            folds_ok = 0
            for fold in range(5):
                test_mask = (groups % 5) == fold
                train_mask = ~test_mask

                y_pert = y_all.copy()
                y_pert[test_mask] = 1 - y_pert[test_mask]
                P_pert = P_all.copy()
                P_pert[test_mask] = 999.0

                c_clean = CalibratedProbCombiner(**cfg).fit(P_all[train_mask], y_all[train_mask], families=fams)
                c_pert = CalibratedProbCombiner(**cfg).fit(P_pert[train_mask], y_pert[train_mask], families=fams)

                self.assertEqual(c_clean.state_fingerprint(), c_pert.state_fingerprint())
                self.assertTrue(np.array_equal(c_clean.selected_indices_, c_pert.selected_indices_))
                self.assertEqual(float(np.max(np.abs(c_clean.payoff_matrix_ - c_pert.payoff_matrix_))), 0.0)

                pr_a = c_clean.predict_proba(P_all[test_mask])
                pr_b = c_pert.predict_proba(P_all[test_mask])
                ca = c_clean.predict(P_all[test_mask])
                cb = c_pert.predict(P_all[test_mask])
                self.assertEqual(float(np.max(np.abs(pr_a - pr_b))), 0.0)
                self.assertEqual(int(np.sum(ca != cb)), 0)
                folds_ok += 1
            self.assertEqual(folds_ok, 5)

    def test_combiner_end_to_end_locked_payoff_and_serialization(self):
        rng = np.random.default_rng(13108)
        n_tr, n_te = 500, 250
        y_all = (rng.random(n_tr + n_te) < 0.25).astype(np.int8)
        sig = np.where(y_all == 1, rng.normal(1.3, 0.9, size=n_tr + n_te), rng.normal(-1.3, 0.9, size=n_tr + n_te))
        P = np.column_stack([
            _sigmoid(sig),
            _sigmoid(0.85 * sig + rng.normal(0.0, 0.5, size=n_tr + n_te)),
            _sigmoid(sig + 1e-3),
        ])
        fams = ["linear", "tree", "linear"]

        comb = CalibratedProbCombiner(
            method="fisher_rao_l2",
            weighting="oof_log_loss",
            min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
            max_per_family=2,
            payoff_mode="analytic_balanced",
            vme_cost=1.5,
            me_cost=1.0,
        ).fit(P[:n_tr], y_all[:n_tr], families=fams)

        doc = comb.to_dict()
        self.assertEqual(doc["schema"], PROB_COMBINER_SCHEMA)
        self.assertEqual(doc["payoff_mode"], "analytic_balanced")
        self.assertEqual(doc["n_models"], 3)
        self.assertEqual(doc["n_selected_models"], 2)
        self.assertEqual(len(doc["payoff_matrix"]), 2)
        self.assertEqual(len(doc["payoff_matrix"][0]), 2)
        for forbidden in ("sample_id", "genome_id", "accession", "record_id"):
            self.assertNotIn(forbidden, doc)

        preds = comb.predict(P[n_tr:])
        direct = apply_locked_payoff(comb.predict_proba(P[n_tr:]), comb.payoff_matrix_)
        self.assertTrue(np.array_equal(preds, direct))

    def test_validation_guards_and_single_class_edge_cases(self):
        p = np.array([0.1, 0.3, 0.7, 0.9], dtype=np.float64)
        y_zero = np.zeros(4, dtype=np.int8)
        M_deg, diag_deg = fit_locked_asymmetric_payoff(
            p, y_zero, cost_fn=2.0, cost_fp=1.0, mode="analytic_balanced", return_diagnostics=True
        )
        self.assertTrue(diag_deg["degenerate_single_class"])
        self.assertEqual(M_deg.shape, (2, 2))
        self.assertAlmostEqual(diag_deg["effective_threshold"], 1.0 / 3.0, places=12)

        with self.assertRaises(ValueError):
            deduplicate_and_quota_views(np.array([[0.2, 0.8], [0.3, 0.7]]), [0, 1], min_l1_dedup=-1e-3)
        with self.assertRaises(ValueError):
            deduplicate_and_quota_views(np.array([[0.2, 0.8], [0.3, 0.7]]), [0, 1], max_per_family=0)
        with self.assertRaises(ValueError):
            deduplicate_and_quota_views(
                np.array([[0.2, 0.8], [0.3, 0.7]]), [0, 1], families=["only_one"]
            )
        with self.assertRaises(ValueError):
            fit_locked_asymmetric_payoff(p, y_zero, mode="unknown_mode")
        with self.assertRaises(ValueError):
            fit_locked_asymmetric_payoff(p, None, mode="balanced_bayes_cost")
        with self.assertRaises(ValueError):
            fit_locked_asymmetric_payoff(p, y_zero, cost_fn=0.0, mode="analytic_balanced")
        with self.assertRaises(ValueError):
            apply_locked_payoff(p, np.eye(3))
        with self.assertRaises(ValueError):
            CalibratedProbCombiner(payoff_mode="invalid")
        with self.assertRaises(ValueError):
            CalibratedProbCombiner(min_l1_dedup=-0.1)

        # Multiclass indices > 127 must remain exact integer indices without int8 wrap.
        p_129 = np.zeros((2, 129), dtype=np.float64)
        p_129[0, 128] = 1.0
        p_129[1, 0] = 1.0
        pred_129 = apply_locked_payoff(p_129, np.eye(129, dtype=np.float64))
        self.assertEqual(pred_129.dtype, np.int64)
        self.assertEqual(pred_129.tolist(), [128, 0])

    def test_hardened_contracts_cover_all_six_audit_edge_cases(self):
        import json

        P_oof = np.array(
            [
                [0.10, 0.25, 0.80],
                [0.20, 0.35, 0.70],
                [0.85, 0.75, 0.20],
                [0.90, 0.80, 0.15],
            ],
            dtype=np.float64,
        )
        y_oof = np.array([0, 0, 1, 1], dtype=np.int8)

        # 1. Missing family metadata when max_per_family is set must fail closed (not bypass quota).
        with self.assertRaises(ValueError):
            deduplicate_and_quota_views(P_oof, y_oof, max_per_family=1)
        with self.assertRaises(ValueError):
            CalibratedProbCombiner(max_per_family=1).fit(P_oof, y_oof)
        with self.assertRaises(ValueError):
            deduplicate_and_quota_views(P_oof, y_oof, families=["lin", "  ", "tree"], max_per_family=1)

        # 2. Fractional or non-integer top_k / max_per_family / huber_n_iter must fail closed.
        for bad in (1.7, 2.0, "2", True):
            with self.assertRaises(ValueError):
                deduplicate_and_quota_views(P_oof, y_oof, top_k=bad)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                deduplicate_and_quota_views(
                    P_oof, y_oof, families=["a", "b", "c"], max_per_family=bad  # type: ignore[arg-type]
                )
            with self.assertRaises(ValueError):
                CalibratedProbCombiner(top_k=bad)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                CalibratedProbCombiner(max_per_family=bad)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                CalibratedProbCombiner(huber_n_iter=bad)  # type: ignore[arg-type]

        # 3. Invalid probability matrices (all-zero row, negative entry, non-unit sum, out-of-range 1D).
        M_id = np.eye(2, dtype=np.float64)
        for bad_probs in (
            np.array([[0.0, 0.0]], dtype=np.float64),
            np.array([[-0.1, 1.1]], dtype=np.float64),
            np.array([[0.3, 0.3]], dtype=np.float64),
            np.array([-0.05, 0.5], dtype=np.float64),
            np.array([0.5, 1.05], dtype=np.float64),
        ):
            with self.assertRaises(ValueError):
                apply_locked_payoff(bad_probs, M_id)
            with self.assertRaises(ValueError):
                fit_locked_asymmetric_payoff(bad_probs, mode="emcc")

        # 4. Exact boundary precision: nextafter(t, 0.0) must NOT flip positive at threshold t.
        for t in (0.1, 0.3, 0.5, 0.7, 0.9):
            M_t = np.array([[t, 0.0], [0.0, 1.0 - t]], dtype=np.float64)
            p_edge = np.array([np.nextafter(t, 0.0), t, np.nextafter(t, 1.0)], dtype=np.float64)
            calls = apply_locked_payoff(p_edge, M_t)
            self.assertEqual(calls.tolist(), [0, 1, 1], f"Boundary mismatch at threshold={t}")

        # 5. State fingerprint must distinguish different eps and Huber parameters that alter predictions.
        P_ext = np.array([[0.0, 0.99], [0.99, 0.0]], dtype=np.float64)
        c_eps_a = CalibratedProbCombiner(
            method="fisher_rao_l2", weighting="equal", eps=1e-6, payoff_mode="analytic_bayes"
        ).fit(P_oof[:, :2], y_oof)
        c_eps_b = CalibratedProbCombiner(
            method="fisher_rao_l2", weighting="equal", eps=1e-2, payoff_mode="analytic_bayes"
        ).fit(P_oof[:, :2], y_oof)
        self.assertNotEqual(c_eps_a.state_fingerprint(), c_eps_b.state_fingerprint())
        self.assertGreater(
            float(np.max(np.abs(c_eps_a.predict_proba(P_ext) - c_eps_b.predict_proba(P_ext)))), 1e-2
        )

        c_hub_a = CalibratedProbCombiner(
            method="pseudo_huber_logit", weighting="equal", huber_delta=0.5, huber_n_iter=5
        ).fit(P_oof[:, :2], y_oof)
        c_hub_b = CalibratedProbCombiner(
            method="pseudo_huber_logit", weighting="equal", huber_delta=2.0, huber_n_iter=5
        ).fit(P_oof[:, :2], y_oof)
        self.assertNotEqual(c_hub_a.state_fingerprint(), c_hub_b.state_fingerprint())

        # 6. Zero-ID serialization: caller-supplied family names must never appear verbatim in to_dict().
        sensitive_fams = ["SAMN99999999", "GCF_000001405.40", "PRJNA123456"]
        c_zero = CalibratedProbCombiner(
            method="fisher_rao_l2",
            weighting="equal",
            min_l1_dedup=DEFAULT_MIN_L1_DEDUP,
            max_per_family=1,
        ).fit(P_oof, y_oof, families=sensitive_fams)
        serialized = json.dumps(c_zero.to_dict(), sort_keys=True)
        for forbidden in sensitive_fams:
            self.assertNotIn(forbidden, serialized)
        sel_diag = c_zero.to_dict()["selection_diagnostics"]
        self.assertNotIn("selected_family_counts", sel_diag)
        self.assertEqual(sel_diag["n_selected_families"], 3)
        self.assertEqual(sum(sel_diag["selected_family_counts_hashed"].values()), 3)

    def test_pure_numpy_module_has_zero_scipy_dependency(self):
        source = (REPO / "scripts" / "selective" / "prob_combiner.py").read_text(encoding="utf-8")
        self.assertNotIn("import scipy", source)
        self.assertNotIn("from scipy", source)


if __name__ == "__main__":
    unittest.main()
