"""Unit, numerical-optimality, and zero-leakage tests for multi-block L2,
strict nested OOF simplex stacking, and residue site-context features.

All inputs, locus labels, and variant tokens are purely synthetic and built at
run time from seeded generators; no real genome, gene, variant, or residue
coordinate is referenced.
"""

from __future__ import annotations

import copy
import tempfile
import unittest
from pathlib import Path
from typing import Any

import numpy as np

from tests.point_mutations.common import (
    CMP,
    FT,
    build_synthetic_dataset,
    synthetic_change,
    synthetic_locus,
)
from tests.point_mutations.test_leakage import _mutate_outer_test_fold


class BlockL2LogisticTests(unittest.TestCase):
    def test_equal_block_lambdas_match_isotropic_fit_l2_logistic(self):
        rng = np.random.default_rng(20261217)
        for case, n_rows, p_a, p_b in (("primal", 80, 10, 8), ("woodbury", 40, 90, 25)):
            with self.subTest(case=case):
                X_a = rng.normal(size=(n_rows, p_a))
                X_b = rng.normal(size=(n_rows, p_b))
                logits = 0.7 * X_a[:, 0] - 0.9 * X_b[:, 0]
                y = (logits + rng.normal(scale=0.5, size=n_rows)) > 0.0
                X_all = np.concatenate([X_a, X_b], axis=1)
                for lam in (0.01, 1.0, 100.0):
                    iso = CMP.fit_l2_logistic(X_all, y, lam)
                    blk = CMP.fit_block_l2_logistic([X_a, X_b], y, [lam, lam])
                    self.assertTrue(iso["converged"])
                    self.assertTrue(blk["converged"])
                    self.assertLessEqual(blk["grad_norm"], CMP.DEFAULT_TOL)
                    np.testing.assert_allclose(blk["coef"], iso["coef"], atol=1e-10, rtol=1e-10)
                    self.assertAlmostEqual(blk["intercept"], iso["intercept"], places=10)

    def test_primal_and_woodbury_block_l2_satisfy_kkt_and_gram_parity(self):
        rng = np.random.default_rng(20261218)
        for case, n_rows, p_a, p_b in (("primal", 60, 20, 12), ("woodbury", 36, 120, 16)):
            with self.subTest(case=case):
                X_a = rng.normal(size=(n_rows, p_a))
                X_b = rng.normal(size=(n_rows, p_b))
                y = (0.4 * X_a[:, 0] - 1.2 * X_b[:, 0] + rng.normal(scale=0.4, size=n_rows)) > 0.0
                for lam_pair in ((1e5, 1e-3), (10.0, 0.01), (0.1, 1000.0)):
                    grams = [X_a @ X_a.T, X_b @ X_b.T] if (p_a + p_b) > n_rows else None
                    fit_auto = CMP.fit_block_l2_logistic([X_a, X_b], y, lam_pair)
                    fit_gram = CMP.fit_block_l2_logistic([X_a, X_b], y, lam_pair, block_grams=grams)
                    self.assertTrue(fit_auto["converged"])
                    self.assertLessEqual(fit_auto["grad_norm"], CMP.DEFAULT_TOL)
                    np.testing.assert_allclose(fit_auto["coef"], fit_gram["coef"], atol=1e-12, rtol=1e-12)
                    self.assertAlmostEqual(fit_auto["intercept"], fit_gram["intercept"], places=12)

                    # Independently verify first-order KKT optimality condition.
                    X_all = np.concatenate([X_a, X_b], axis=1)
                    w_norm = CMP.class_balanced_weights(y) / float(n_rows)
                    prob = CMP._sigmoid(X_all @ fit_auto["coef"] + fit_auto["intercept"])
                    resid = w_norm * (prob - y.astype(np.float64))
                    lam_vec = np.concatenate([np.full(p_a, lam_pair[0]), np.full(p_b, lam_pair[1])])
                    g_w = X_all.T @ resid + lam_vec * fit_auto["coef"]
                    g_b = float(np.sum(resid))
                    self.assertLessEqual(float(np.max(np.abs(g_w))), 1e-8)
                    self.assertLessEqual(abs(g_b), 1e-8)

    def test_block_l2_handles_empty_block_and_null_fit(self):
        rng = np.random.default_rng(20261219)
        n_rows = 30
        y = np.array([i % 2 == 0 for i in range(n_rows)], dtype=bool)
        X_empty = np.zeros((n_rows, 0), dtype=np.float64)
        X_sig = rng.normal(size=(n_rows, 4))

        fit_one_empty = CMP.fit_block_l2_logistic([X_empty, X_sig], y, [10.0, 1.0])
        fit_ref = CMP.fit_l2_logistic(X_sig, y, 1.0)
        self.assertEqual(fit_one_empty["block_widths"], (0, 4))
        np.testing.assert_allclose(fit_one_empty["coef"], fit_ref["coef"], atol=1e-11)

        fit_all_empty = CMP.fit_block_l2_logistic([X_empty, X_empty], y, [1.0, 1.0])
        self.assertTrue(fit_all_empty["null_fit"])
        self.assertTrue(fit_all_empty["converged"])

        X_zero = np.zeros((n_rows, 5), dtype=np.float64)
        fit_zero = CMP.fit_block_l2_logistic([X_zero, X_zero], y, [1.0, 10.0])
        self.assertTrue(fit_zero["null_fit"])
        self.assertTrue(fit_zero["converged"])

    def test_block_l2_rescues_compact_signal_from_high_dim_dilution(self):
        rng = np.random.default_rng(20261220)
        # 4 lineage clades (3 inner training clades + 1 held-out outer test clade), 30 isolates each.
        # Compact 4-feature causal signal transfers across all clades; 800-feature clade-background
        # block correlates with clade prevalence inside training folds but fails across clades.
        clade_n = 30
        n_clades = 4
        n_all = clade_n * n_clades
        n_tr = clade_n * 3
        X_sig = rng.normal(size=(n_all, 4))
        clade_bias = np.repeat(np.array([1.2, -1.2, 1.0, -1.0]), clade_n)
        y = (2.6 * X_sig[:, 0] - 2.2 * X_sig[:, 1] + 0.5 * clade_bias + rng.normal(scale=0.35, size=n_all)) > 0.0
        X_noise = rng.normal(scale=1.0, size=(n_all, 800))
        for c_idx in range(n_clades):
            sl = slice(c_idx * clade_n, (c_idx + 1) * clade_n)
            clade_proto = rng.normal(scale=1.2, size=(1, 800))
            X_noise[sl] += clade_proto

        train_mask = np.zeros(n_all, dtype=bool)
        train_mask[:n_tr] = True
        test_mask = ~train_mask
        inner = np.full(n_all, -1, dtype=np.int64)
        inner[:n_tr] = np.repeat(np.array([0, 1, 2], dtype=np.int64), clade_n)
        fo = {"fold": 0, "train": train_mask, "test": test_mask, "inner": inner}

        arm_hi = CMP.ArmSpec("hi_dim", "synthetic", lambda tr, ev, yt: (X_noise[tr], X_noise[ev], None))
        arm_lo = CMP.ArmSpec("lo_sig", "synthetic", lambda tr, ev, yt: (X_sig[tr], X_sig[ev], None))
        flat_arm = CMP.make_concat_arm("flat", [arm_hi, arm_lo])

        flat_row, _, _ = CMP._evaluate_arm_fold(
            flat_arm, y, fo, 3, CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        blk_row, _, blk_state = CMP.evaluate_block_l2_fold(
            [arm_hi, arm_lo], y, fo, 3, CMP.BLOCK_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        flat_ba = CMP.pooled_metrics([flat_row])["balanced_accuracy"]
        blk_ba = CMP.pooled_metrics([blk_row])["balanced_accuracy"]
        self.assertGreater(blk_state["picked_lambdas"][0], blk_state["picked_lambdas"][1])
        self.assertGreater(blk_ba, flat_ba + 0.10)

    def test_inner_cv_1se_guard_math_and_single_fold_rejection(self):
        # 5 lineage-clustered inner folds, 20 samples per fold (10 R, 10 S).
        n_folds = 5
        per_fold = 20
        y = np.tile(np.array([True] * 10 + [False] * 10, dtype=bool), n_folds)
        folds = np.repeat(np.arange(n_folds, dtype=np.int64), per_fold)
        # Base predicts 60% recall / 100% spec -> BA = 0.80 on every fold.
        base_p = np.zeros_like(y, dtype=np.float64)
        for f in range(n_folds):
            base_p[f * per_fold : f * per_fold + 6] = 0.9

        # Case 1: Improvement on ONLY 1 inner fold (+0.20, 0, 0, 0, 0) -> mean == SE -> REJECTED!
        aug_one_fold = base_p.copy()
        aug_one_fold[6:10] = 0.9
        g_one = CMP.inner_cv_balanced_accuracy_1se_guard(base_p, aug_one_fold, y, folds, se_mult=1.0)
        self.assertTrue(g_one["guard_applied"])
        self.assertFalse(g_one["admitted"])
        self.assertAlmostEqual(g_one["mean_fold_delta_ba"], g_one["se_fold_delta_ba"], places=12)

        # Case 2: Consistent improvement across all 5 inner folds -> ADMITTED!
        aug_all = base_p.copy()
        for f in range(n_folds):
            aug_all[f * per_fold + 6 : f * per_fold + 9] = 0.9
        g_all = CMP.inner_cv_balanced_accuracy_1se_guard(base_p, aug_all, y, folds, se_mult=1.0)
        self.assertTrue(g_all["admitted"])
        self.assertGreater(g_all["mean_fold_delta_ba"], 0.10)

        # Case 3: Fewer than 2 polymorphic inner folds -> fail-closed REJECTED!
        g_mono = CMP.inner_cv_balanced_accuracy_1se_guard(
            base_p[:per_fold], aug_all[:per_fold], y[:per_fold], folds[:per_fold], se_mult=1.0
        )
        self.assertFalse(g_mono["admitted"])
        self.assertEqual(g_mono["valid_inner_folds"], 1)

    def test_evaluate_block_l2_fold_1se_guard_rejects_noise_and_passes_5of5_poisoning(self):
        rng = np.random.default_rng(20261226)
        n_groups = 15
        per_group = 10
        n_all = n_groups * per_group
        groups = np.repeat(np.arange(n_groups, dtype=np.int64), per_group)
        outer_folds = groups % 5

        x_b0 = (rng.random((n_all, 1)) < 0.5).astype(np.float64)
        x_b1 = rng.normal(scale=0.5, size=(n_all, 20))
        x_b2_noise = rng.normal(scale=1.0, size=(n_all, 120))
        y = np.where(rng.random(n_all) < 0.05, x_b0[:, 0] < 0.5, x_b0[:, 0] > 0.5)

        arm_b0 = CMP.ArmSpec("block0", "synthetic", lambda tr, ev, yt: (x_b0[tr], x_b0[ev], None))
        arm_b1 = CMP.ArmSpec("block1", "synthetic", lambda tr, ev, yt: (x_b1[tr], x_b1[ev], None))
        arm_b2 = CMP.ArmSpec("block2_noise", "synthetic", lambda tr, ev, yt: (x_b2_noise[tr], x_b2_noise[ev], None))

        small_grid = (0.01, 0.1, 1.0, 10.0, 100.0, 1e4)
        rejected_folds = 0
        global_max_abs_diff = 0.0
        for fold_id in range(5):
            test_mask = outer_folds == fold_id
            train_mask = ~test_mask
            inner = np.full(n_all, -1, dtype=np.int64)
            tr_groups = sorted(int(g) for g in np.unique(groups[train_mask]))
            grp_to_in = {g: i % 4 for i, g in enumerate(tr_groups)}
            for idx in np.flatnonzero(train_mask):
                inner[idx] = grp_to_in[int(groups[idx])]
            fo = {"fold": fold_id, "train": train_mask, "test": test_mask, "inner": inner}

            _, te_clean, st_clean = CMP.evaluate_block_l2_fold(
                [arm_b0, arm_b1, arm_b2],
                y,
                fo,
                4,
                small_grid,
                guarded_from_index=2,
                guard_se_mult=1.0,
            )
            _, te_base, _ = CMP.evaluate_block_l2_fold(
                [arm_b0, arm_b1], y, fo, 4, small_grid
            )
            if not st_clean["guard"]["admitted"]:
                rejected_folds += 1
                self.assertEqual(st_clean["active_block_names"], ("block0", "block1"))
                self.assertEqual(float(np.max(np.abs(te_clean - te_base))), 0.0)

            y_poison = y.copy()
            y_poison[test_mask] = ~y_poison[test_mask]
            _, te_poison, st_poison = CMP.evaluate_block_l2_fold(
                [arm_b0, arm_b1, arm_b2],
                y_poison,
                fo,
                4,
                small_grid,
                guarded_from_index=2,
                guard_se_mult=1.0,
            )
            diff = float(np.max(np.abs(te_clean - te_poison)))
            global_max_abs_diff = max(global_max_abs_diff, diff)
            self.assertEqual(diff, 0.0)
            self.assertEqual(st_clean["picked_lambdas"], st_poison["picked_lambdas"])
            self.assertEqual(st_clean["guard"], st_poison["guard"])

        self.assertEqual(global_max_abs_diff, 0.0)
        self.assertGreaterEqual(rejected_folds, 4)


class SimplexStackingTests(unittest.TestCase):
    def test_project_simplex_properties_and_edges(self):
        rng = np.random.default_rng(20261221)
        for vec in (
            np.array([0.2, 0.3, 0.5]),
            np.array([-5.0, -2.0, -10.0, -2.0]),
            np.array([100.0, 0.0, 0.0, -50.0]),
            rng.normal(scale=3.0, size=7),
        ):
            w = CMP.project_simplex(vec)
            self.assertTrue(bool(np.all(w >= 0.0)))
            self.assertAlmostEqual(float(np.sum(w)), 1.0, places=12)
            # Idempotence on the simplex.
            np.testing.assert_allclose(CMP.project_simplex(w), w, atol=1e-12)
            # Variational optimality: <vec - w, u - w> <= 0 for every corner u = e_i.
            for idx in range(vec.shape[0]):
                corner = np.zeros_like(w)
                corner[idx] = 1.0
                self.assertLessEqual(float(np.dot(vec - w, corner - w)), 1e-11)

    def test_fit_simplex_weights_logit_and_prob_global_optimality(self):
        rng = np.random.default_rng(20261222)
        n_rows = 240
        y = rng.random(n_rows) < 0.65
        # Arm 0: strong calibrated; Arm 1: complementary moderate; Arm 2: pure noise; Arm 3: inverted bad arm.
        z_good = np.where(y, 2.0, -2.0) + rng.normal(scale=0.8, size=n_rows)
        z_mid = np.where(y, 1.2, -1.2) + rng.normal(scale=1.1, size=n_rows)
        z_noise = rng.normal(scale=0.5, size=n_rows)
        z_bad = np.where(y, -1.5, 1.5) + rng.normal(scale=0.7, size=n_rows)
        P_oof = np.column_stack([
            CMP._sigmoid(z_good),
            CMP._sigmoid(z_mid),
            CMP._sigmoid(z_noise),
            CMP._sigmoid(z_bad),
        ])

        for space in ("logit", "prob"):
            with self.subTest(space=space):
                res = CMP.fit_simplex_weights(P_oof, y, space=space)
                w = res["weights"]
                self.assertTrue(res["converged"])
                self.assertLessEqual(res["duality_gap"], CMP.SIMPLEX_DEFAULT_TOL)
                self.assertTrue(bool(np.all(w >= 0.0)))
                self.assertAlmostEqual(float(np.sum(w)), 1.0, places=12)
                # Noise and inverted arms should receive near-zero weight.
                self.assertLess(w[2], 0.05)
                self.assertLess(w[3], 1e-6)
                # Must beat every corner and random simplex points.
                opt_preds = CMP.predict_simplex_stack(P_oof, w, space=space)
                opt_loss = CMP.inner_balanced_log_loss(opt_preds, y)
                for m_idx in range(4):
                    corner = np.zeros(4, dtype=np.float64)
                    corner[m_idx] = 1.0
                    c_loss = CMP.inner_balanced_log_loss(
                        CMP.predict_simplex_stack(P_oof, corner, space=space), y
                    )
                    self.assertLessEqual(opt_loss, c_loss + 1e-8)

    def test_simplex_stack_equal_weight_symmetry_on_identical_arms(self):
        rng = np.random.default_rng(20261223)
        y = rng.random(80) < 0.5
        p_col = CMP._sigmoid(np.where(y, 1.0, -1.0) + rng.normal(scale=0.8, size=80))
        P_dup = np.column_stack([p_col, p_col, p_col])
        for space in ("logit", "prob"):
            res = CMP.fit_simplex_weights(P_dup, y, space=space)
            np.testing.assert_allclose(res["weights"], np.full(3, 1.0 / 3.0), atol=1e-12)

    def test_nested_oof_outer_predictions_match_evaluate_arm_fold(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            plan_info, folds, floor, _ = CMP.load_folds(export, "lineage", 42)
            fo = folds[0]
            arm = CMP.make_kmer31_arm(export, floor=floor)
            row_std, te_std, state_std = CMP._evaluate_arm_fold(
                arm, export.y, fo, plan_info["inner_k"], CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
            )
            oof_p, te_nest, _, state_nest = CMP._strict_nested_arm_oof_and_outer(
                arm, export.y, fo, plan_info["inner_k"], CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
            )
            self.assertEqual(oof_p.shape[0], int(np.sum(fo["train"])))
            self.assertTrue(bool(np.all(np.isfinite(oof_p))))
            self.assertEqual(row_std["picked_lambda"], state_nest["picked_lambda"])
            np.testing.assert_array_equal(te_std, te_nest)
            self.assertEqual(state_std["coef"].tobytes(), state_nest["coef"].tobytes())


class SiteContextEncoderTests(unittest.TestCase):
    def test_site_and_window_generalizes_to_oov_alternate_substitutions(self):
        loc_a = synthetic_locus(1)
        loc_b = synthetic_locus(2)
        train_isos = [
            [{"gene": loc_a, "change": synthetic_change("alt_a", 45), "pos": 45, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("alt_a", 45), "pos": 45, "kind": "missense"}],
            [{"gene": loc_b, "change": synthetic_change("syn_b", 12), "pos": 12, "kind": "synonymous"}],
            [],
        ]
        # Test isolate 0: unseen change at exact training site 45 (hits site + window, unseen_site=0).
        # Test isolate 1: unseen change at adjacent site 48 (misses exact site, hits window [41..60], unseen_site=1).
        # Test isolate 2: unseen change far away at site 210 (misses site and window, unseen_site=1).
        test_isos = [
            [{"gene": loc_a, "change": synthetic_change("novel_x", 45), "pos": 45, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("novel_y", 48), "pos": 48, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("novel_z", 210), "pos": 210, "kind": "missense"}],
        ]
        enc = FT.SiteContextEncoder(
            [loc_a, loc_b],
            window_size=20,
            window_stride=10,
            min_site_support=2,
            min_window_support=2,
            include_synonymous=False,
            include_unseen_side_feature=True,
            standardize=False,
        )
        enc.fit(train_isos)
        self.assertEqual(enc.site_vocab_, ((loc_a, 45),))
        X_te = enc.transform(test_isos)
        names = list(enc.feature_names_)
        site_col = names.index(f"site:{loc_a}:45")
        unseen_col = names.index("unseen_site_count")
        win_cols = [i for i, n in enumerate(names) if n.startswith(f"win:{loc_a}:")]
        self.assertGreaterEqual(len(win_cols), 1)

        # Isolate 0: exact site hit, window hit, zero unseen sites.
        self.assertEqual(X_te[0, site_col], 1.0)
        self.assertTrue(any(X_te[0, wc] == 1.0 for wc in win_cols))
        self.assertEqual(X_te[0, unseen_col], 0.0)
        # Isolate 1: adjacent pocket position misses exact site but fires training window.
        self.assertEqual(X_te[1, site_col], 0.0)
        self.assertTrue(any(X_te[1, wc] == 1.0 for wc in win_cols))
        self.assertEqual(X_te[1, unseen_col], 1.0)
        # Isolate 2: distant site fires neither site nor window, increments unseen_site_count.
        self.assertEqual(X_te[2, site_col], 0.0)
        self.assertTrue(all(X_te[2, wc] == 0.0 for wc in win_cols))
        self.assertEqual(X_te[2, unseen_col], 1.0)

    def test_site_context_standardization_and_fingerprint_determinism(self):
        loc_a = synthetic_locus(1)
        isos = [
            [{"gene": loc_a, "change": synthetic_change("sub_a", 15), "pos": 15, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("sub_b", 15), "pos": 15, "kind": "missense"}],
            [],
            [],
        ]
        enc_a = FT.SiteContextEncoder([loc_a], min_site_support=2, min_window_support=2, standardize=True).fit(isos)
        enc_b = FT.SiteContextEncoder([loc_a], min_site_support=2, min_window_support=2, standardize=True).fit(isos)
        self.assertEqual(enc_a.state_fingerprint(), enc_b.state_fingerprint())
        X_tr = enc_a.transform(isos)
        np.testing.assert_allclose(np.mean(X_tr, axis=0), 0.0, atol=1e-12)


class BlockAndStackingLeakageTests(unittest.TestCase):
    def _run_fusion_fold(
        self,
        export: CMP.ExportDataset,
        isolates_variants: list[list[dict[str, Any]]],
        foundation_doc: dict[str, Any],
        target_genes: list[str],
        regions: list[dict[str, Any]],
        scheme: str,
        fold_file: Path | None,
        fold_doc: dict[str, Any] | None,
        target_fold: int,
    ) -> dict[str, Any]:
        plan_info, folds, floor, _ = CMP.load_folds(export, scheme, 42, fold_file=fold_file)
        fo = folds[target_fold]
        arm_kmer = CMP.make_kmer31_arm(export, floor=floor)
        arm_pvar = CMP.make_protein_variant_arm(isolates_variants, target_genes=target_genes)
        arm_burd = CMP.make_burden_arm(isolates_variants, target_genes=target_genes, regions=regions, standardize=True)
        arm_fnd = CMP.make_foundation_arm(
            FT.FoundationScoreAdapter(
                foundation_doc,
                export_meta=export.meta,
                fold_doc=fold_doc if fold_file is not None else None,
                standardize=True,
                pca_components=4,
            )
        )
        arm_site = CMP.make_site_context_arm(
            isolates_variants, target_genes=target_genes, min_site_support=1, min_window_support=1
        )
        arm_burd_fnd = CMP.make_concat_arm("burden_plus_fnd", [arm_burd, arm_fnd])

        small_grid = (0.01, 1.0, 100.0, 1e4)
        _, _, st_blk_two = CMP.evaluate_block_l2_fold(
            [arm_kmer, arm_burd_fnd], export.y, fo, plan_info["inner_k"], small_grid, search="grid"
        )
        _, _, st_blk_four = CMP.evaluate_block_l2_fold(
            [arm_kmer, arm_pvar, arm_burd, arm_fnd], export.y, fo, plan_info["inner_k"], small_grid, search="coordinate"
        )
        _, _, st_blk_five = CMP.evaluate_block_l2_fold(
            [arm_kmer, arm_pvar, arm_burd, arm_site, arm_fnd],
            export.y,
            fo,
            plan_info["inner_k"],
            small_grid,
            search="coordinate",
        )
        _, _, st_stack_logit = CMP.evaluate_simplex_stack_fold(
            [arm_kmer, arm_pvar, arm_burd, arm_fnd],
            export.y,
            fo,
            plan_info["inner_k"],
            CMP.DEFAULT_LAMBDA_GRID,
            space="logit",
        )
        _, _, st_stack_prob = CMP.evaluate_simplex_stack_fold(
            [arm_kmer, arm_pvar, arm_burd, arm_fnd],
            export.y,
            fo,
            plan_info["inner_k"],
            CMP.DEFAULT_LAMBDA_GRID,
            space="prob",
        )
        return {
            "blk_two": st_blk_two,
            "blk_four": st_blk_four,
            "blk_five": st_blk_five,
            "stack_logit": st_stack_logit,
            "stack_prob": st_stack_prob,
        }

    def test_mutating_outer_test_fold_leaves_block_l2_and_simplex_stack_bit_identical(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])

            for scheme, fold_file in (("lineage", None), ("study-whole", fx["fold_file"])):
                _, folds, _, _ = CMP.load_folds(export, scheme, 42, fold_file=fold_file)
                fo = folds[0]
                with self.subTest(scheme=scheme):
                    clean = self._run_fusion_fold(
                        export,
                        fx["isolates_variants"],
                        fx["foundation_doc"],
                        fx["target_genes"],
                        fx["regions"],
                        scheme,
                        fold_file,
                        fx["fold_doc"],
                        target_fold=0,
                    )
                    mut_export, mut_vars, mut_fdoc = _mutate_outer_test_fold(
                        export, fx["isolates_variants"], fx["foundation_doc"], fo["test"]
                    )
                    mutated = self._run_fusion_fold(
                        mut_export,
                        mut_vars,
                        mut_fdoc,
                        fx["target_genes"],
                        fx["regions"],
                        scheme,
                        fold_file,
                        fx["fold_doc"],
                        target_fold=0,
                    )

                    for blk_key in ("blk_two", "blk_four", "blk_five"):
                        c_b = clean[blk_key]
                        m_b = mutated[blk_key]
                        self.assertEqual(c_b["picked_lambdas"], m_b["picked_lambdas"])
                        self.assertEqual(c_b["intercept"], m_b["intercept"])
                        self.assertEqual(c_b["coef"].tobytes(), m_b["coef"].tobytes())
                        for name, enc_c in c_b["encoders"].items():
                            enc_m = m_b["encoders"][name]
                            if isinstance(enc_c, dict):
                                for sub_k in sorted(enc_c):
                                    self.assertEqual(enc_c[sub_k].state_fingerprint(), enc_m[sub_k].state_fingerprint())
                            else:
                                self.assertEqual(enc_c.state_fingerprint(), enc_m.state_fingerprint())

                    for st_key in ("stack_logit", "stack_prob"):
                        c_s = clean[st_key]
                        m_s = mutated[st_key]
                        self.assertEqual(c_s["weights"].tobytes(), m_s["weights"].tobytes())
                        self.assertEqual(c_s["P_oof"].tobytes(), m_s["P_oof"].tobytes())
                        self.assertEqual(c_s["oof_objective"], m_s["oof_objective"])
                        for b_name, b_c in c_s["base_states"].items():
                            b_m = m_s["base_states"][b_name]
                            self.assertEqual(b_c["picked_lambda"], b_m["picked_lambda"])
                            self.assertEqual(b_c["nested_inner_lambdas"], b_m["nested_inner_lambdas"])
                            self.assertEqual(b_c["coef"].tobytes(), b_m["coef"].tobytes())
                            self.assertEqual(b_c["encoder"].state_fingerprint(), b_m["encoder"].state_fingerprint())

    def test_leaky_simplex_meta_fit_control_is_detected(self):
        rng = np.random.default_rng(20261224)
        n_te = 60
        y_te = rng.random(n_te) < 0.5
        P_te = np.column_stack([
            CMP._sigmoid(np.where(y_te, 1.5, -1.5) + rng.normal(scale=0.6, size=n_te)),
            CMP._sigmoid(np.where(y_te, -1.2, 1.2) + rng.normal(scale=0.6, size=n_te)),
        ])
        w_clean = CMP.fit_simplex_weights(P_te, y_te, space="logit")["weights"]
        w_flipped = CMP.fit_simplex_weights(P_te, ~y_te, space="logit")["weights"]
        self.assertNotEqual(w_clean.tobytes(), w_flipped.tobytes())

    def test_leaky_block_lambda_selection_control_is_detected(self):
        rng = np.random.default_rng(20261225)
        n_tr = 50
        n_te = 40
        X_a = rng.normal(size=(n_tr + n_te, 8))
        X_b = rng.normal(size=(n_tr + n_te, 8))
        y = (1.5 * X_a[:, 0] + rng.normal(scale=0.4, size=n_tr + n_te)) > 0.0

        def leaky_pick(y_te_eval: np.ndarray) -> tuple[float, float]:
            best = None
            for lam_a in (0.01, 1000.0):
                for lam_b in (0.01, 1000.0):
                    fit = CMP.fit_block_l2_logistic([X_a[:n_tr], X_b[:n_tr]], y[:n_tr], [lam_a, lam_b])
                    preds = CMP.predict_l2_logistic(
                        np.concatenate([X_a[n_tr:], X_b[n_tr:]], axis=1), fit["coef"], fit["intercept"]
                    )
                    loss = CMP.inner_balanced_log_loss(preds, y_te_eval)
                    key = (round(loss, 12), -(lam_a + lam_b))
                    if best is None or key < best[0]:
                        best = (key, (lam_a, lam_b))
            assert best is not None
            return best[1]

        self.assertNotEqual(leaky_pick(y[n_tr:]), leaky_pick(~y[n_tr:]))


if __name__ == "__main__":
    unittest.main()
