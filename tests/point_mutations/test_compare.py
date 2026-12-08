"""End-to-end unit tests for fixed-learner comparator (`compare.py`).

All test inputs, locus labels, region labels, and variant tokens used in this
module are made up and constructed at run time; no real genome, gene, variant,
or residue coordinate is used.
"""

from __future__ import annotations

import array
import asyncio
import collections
import collections.abc
import concurrent.futures
import contextvars
import copy
import hashlib
import io
import json
import math
import os
import struct
import subprocess
import sys
import tempfile
import threading
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numpy as np

from tests.point_mutations.common import (
    C7_SCAN,
    CMP,
    EA,
    FT,
    SCAN_SCRIPT,
    SCRIPTS_DIR,
    _pack_binary_matrix,
    build_synthetic_dataset,
    sample_exposure_audit,
    synthetic_genome_shape_ids,
    synthetic_sample_ids,
)


class L2LogisticSolverAndScreeningTests(unittest.TestCase):
    def _assert_grad_below_tol(self, X: np.ndarray, y: np.ndarray, lam: float, res: dict):
        self.assertTrue(res["converged"], f"solver did not converge: grad_norm={res['grad_norm']}")
        w_norm = CMP.class_balanced_weights(y) / float(X.shape[0])
        p = CMP.predict_l2_logistic(X, res["coef"], res["intercept"])
        resid = w_norm * (p - y.astype(np.float64))
        g_w = X.T @ resid + lam * res["coef"]
        g_b = float(np.sum(resid))
        self.assertLess(float(np.max(np.abs(g_w))), 1e-7)
        self.assertLess(abs(g_b), 1e-7)

    def test_primal_and_woodbury_solvers_converge_below_tol_and_agree(self):
        rng = np.random.default_rng(12345)
        X_small = rng.normal(0.0, 1.0, size=(60, 12))
        y_small = (X_small[:, 0] - 0.5 * X_small[:, 1] + rng.normal(0.0, 0.4, 60)) > 0.0
        for lam in (1e-3, 1e-1, 10.0):
            res = CMP.fit_l2_logistic(X_small, y_small, lam)
            self._assert_grad_below_tol(X_small, y_small, lam, res)

        X_wide = rng.normal(0.0, 1.0, size=(28, 120))
        y_wide = (X_wide[:, 0] + X_wide[:, 5] > 0.0)
        for lam in (1e-2, 1.0, 50.0):
            res_wide = CMP.fit_l2_logistic(X_wide, y_wide, lam)
            self._assert_grad_below_tol(X_wide, y_wide, lam, res_wide)

        X_eq = rng.normal(0.0, 1.0, size=(20, 21))
        y_eq = (X_eq[:, 0] > 0.0)
        res_wb = CMP.fit_l2_logistic(X_eq, y_eq, 0.5)
        self._assert_grad_below_tol(X_eq, y_eq, 0.5, res_wb)

        X_20 = X_eq[:, :20]
        res_primal = CMP.fit_l2_logistic(X_20, y_eq, 0.5)
        X_20_pad = np.hstack([X_20, np.zeros((20, 1), dtype=np.float64)])
        res_woodbury = CMP.fit_l2_logistic(X_20_pad, y_eq, 0.5)
        np.testing.assert_allclose(res_primal["coef"], res_woodbury["coef"][:20], atol=1e-10, rtol=1e-10)
        self.assertAlmostEqual(res_primal["intercept"], res_woodbury["intercept"], places=10)
        self.assertEqual(res_woodbury["coef"][20], 0.0)

    def test_zero_feature_matrix_returns_null_fit(self):
        X = np.zeros((16, 0), dtype=np.float64)
        y = np.array([i % 2 == 0 for i in range(16)], dtype=bool)
        res = CMP.fit_l2_logistic(X, y, 1.0)
        self.assertTrue(res["null_fit"])
        self.assertTrue(res["converged"])

    def test_class_balanced_weights_on_unbalanced_fold(self):
        y = np.array([True, False, False, False], dtype=bool)
        w = CMP.class_balanced_weights(y)
        np.testing.assert_allclose(w, np.array([2.0, 2.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0]), atol=1e-12)
        self.assertAlmostEqual(float(np.sum(w)), 4.0, places=12)

    def test_chi_square_screen_support_bounds_dedupe_and_tie_order(self):
        # 8 rows (4 R, 4 S), floor = 2 -> valid support range is [2, 6].
        y = np.array([True, True, True, True, False, False, False, False], dtype=bool)
        col_all = np.ones(8, dtype=np.uint8)                            # support 8 > hi=6 (excluded)
        col_hi_plus = np.array([1, 1, 1, 1, 1, 1, 1, 0], dtype=np.uint8)  # support 7 > hi=6 (excluded)
        col_hi = np.array([1, 1, 1, 1, 1, 1, 0, 0], dtype=np.uint8)     # support 6 == hi (kept)
        col_lo = np.array([1, 1, 0, 0, 0, 0, 0, 0], dtype=np.uint8)     # support 2 == floor (kept)
        col_lo_minus = np.array([1, 0, 0, 0, 0, 0, 0, 0], dtype=np.uint8)  # support 1 < floor (excluded)
        col_lo_dup = col_lo.copy()                                      # exact duplicate of col_lo (dropped)
        X = np.column_stack([col_all, col_hi_plus, col_hi, col_lo, col_lo_minus, col_lo_dup])
        chosen = CMP._chi_square_screen(X, y, floor=2, max_features=10)
        np.testing.assert_array_equal(chosen, np.array([2, 3], dtype=np.int64))

        # Four distinct columns with identical chi-square scores: ties must pick lowest indices [0, 1].
        t_a = np.array([1, 1, 0, 0, 0, 0, 0, 0], dtype=np.uint8)
        t_b = np.array([0, 0, 1, 1, 0, 0, 0, 0], dtype=np.uint8)
        t_c = np.array([1, 0, 1, 0, 0, 0, 0, 0], dtype=np.uint8)
        t_d = np.array([0, 1, 0, 1, 0, 0, 0, 0], dtype=np.uint8)
        X_ties = np.column_stack([t_a, t_b, t_c, t_d])
        chosen_ties = CMP._chi_square_screen(X_ties, y, floor=2, max_features=2)
        np.testing.assert_array_equal(chosen_ties, np.array([0, 1], dtype=np.int64))

    def test_fold_calls_exact_cutoff_and_pooled_metrics_asymmetric_vme(self):
        # Score of exactly 0.5 must be called resistant (>= 0.5).
        calls = CMP.fold_calls(np.array([0.5, 0.5, 0.499999999], dtype=np.float64), np.array([True, False, True]))
        self.assertEqual(calls["tp"], 1)
        self.assertEqual(calls["fp"], 1)
        self.assertEqual(calls["tn"], 0)
        self.assertEqual(calls["fn"], 1)

        # Asymmetric counts: n_pos=10 (tp=7, fn=3), n_neg=20 (tn=16, fp=4).
        # VME = fn / n_pos = 3/10 = 0.3 (NOT fn / n_neg = 0.15!).
        pooled = CMP.pooled_metrics([
            {"calls": {"n": 30, "tp": 7, "fp": 4, "tn": 16, "fn": 3, "loss_sum": 15.0}},
        ])
        self.assertAlmostEqual(pooled["recall"], 0.7, places=12)
        self.assertAlmostEqual(pooled["specificity"], 0.8, places=12)
        self.assertAlmostEqual(pooled["balanced_accuracy"], 0.75, places=12)
        self.assertAlmostEqual(pooled["vme"], 0.3, places=12)
        self.assertAlmostEqual(pooled["me"], 0.2, places=12)
        self.assertAlmostEqual(pooled["log_loss"], 0.5, places=12)

    def test_fold_calls_and_pooled_log_loss_pin_outer_1e4_clip(self):
        # Predicted scores past the 1e-4 clip must clip to [1e-4, 1 - 1e-4], NOT 1e-9.
        scores_extreme = np.array([1e-12, 1.0 - 1e-12], dtype=np.float64)
        labels = np.array([True, False], dtype=bool)
        calls = CMP.fold_calls(scores_extreme, labels)
        expected_one = -math.log(1e-4)
        self.assertAlmostEqual(calls["loss_sum"], 2.0 * expected_one, places=10)
        pooled = CMP.pooled_metrics([{"calls": calls}])
        self.assertAlmostEqual(pooled["log_loss"], expected_one, places=10)

        # Boundary scores 0.0 and 1.0 on both wrong and right labels clip to [1e-4, 1 - 1e-4].
        calls_right = CMP.fold_calls(np.array([1.0, 0.0], dtype=np.float64), labels)
        self.assertAlmostEqual(calls_right["loss_sum"], 2.0 * (-math.log(1.0 - 1e-4)), places=10)

        # Inner balanced log loss pins the 1e-9 inner clip (exact float64 evaluation at 1 - (1 - 1e-9)).
        inner_extreme = CMP.inner_balanced_log_loss(np.array([0.0, 1.0], dtype=np.float64), labels)
        self.assertAlmostEqual(inner_extreme, -math.log(1e-9), places=6)

    def test_inner_grid_rejects_unconverged_lambda_point(self):
        # Construct a balanced separable fold where lam=1e-3 fails to converge in max_iter=3
        # yet has much lower inner loss than converged lam=10.0 and lam=100.0.
        n_tr = 24
        n_te = 12
        n_all = n_tr + n_te
        y = np.array([i % 2 == 0 for i in range(n_all)], dtype=bool)
        x = np.where(y, 2.0, -2.0)[:, None]
        train_mask = np.zeros(n_all, dtype=bool)
        train_mask[:n_tr] = True
        test_mask = ~train_mask
        inner = np.full(n_all, -1, dtype=np.int64)
        for j in range(3):
            inner[j * 8 : (j + 1) * 8] = j
        fo = {"fold": 0, "train": train_mask, "test": test_mask, "inner": inner}

        # Verify prerequisites directly on inner split 0.
        in_tr_0 = np.flatnonzero(train_mask & (inner != 0))
        in_va_0 = np.flatnonzero(train_mask & (inner == 0))
        fit_small = CMP.fit_l2_logistic(x[in_tr_0], y[in_tr_0], 1e-3, tol=CMP.DEFAULT_TOL, max_iter=3)
        fit_mid = CMP.fit_l2_logistic(x[in_tr_0], y[in_tr_0], 10.0, tol=CMP.DEFAULT_TOL, max_iter=3)
        fit_big = CMP.fit_l2_logistic(x[in_tr_0], y[in_tr_0], 100.0, tol=CMP.DEFAULT_TOL, max_iter=3)
        self.assertFalse(fit_small["converged"])
        self.assertTrue(fit_mid["converged"])
        self.assertTrue(fit_big["converged"])
        loss_small = CMP.inner_balanced_log_loss(
            CMP.predict_l2_logistic(x[in_va_0], fit_small["coef"], fit_small["intercept"]),
            y[in_va_0],
        )
        loss_mid = CMP.inner_balanced_log_loss(
            CMP.predict_l2_logistic(x[in_va_0], fit_mid["coef"], fit_mid["intercept"]),
            y[in_va_0],
        )
        self.assertLess(loss_small, loss_mid)

        arm = CMP.ArmSpec(
            "separable_probe",
            "synthetic_probe",
            lambda tr, ev, y_tr: (x[tr], x[ev], None),
        )
        row, _, _ = CMP._evaluate_arm_fold(
            arm,
            y,
            fo,
            3,
            (1e-3, 10.0, 100.0),
            CMP.DEFAULT_TOL,
            max_iter=3,
        )
        # Unconverged 1e-3 must be rejected; converged 10.0 beats converged 100.0.
        self.assertEqual(row["picked_lambda"], 10.0)
        self.assertEqual(row["converged"], 1)
        self.assertEqual(row["inner_failed_grid_points"], 1)
        self.assertEqual(row["inner_all_grid_failed"], 0)

    def test_fit_l2_logistic_refuses_bool_lambda_and_tol(self):
        X = np.array([[1.0], [-1.0], [1.0], [-1.0]], dtype=np.float64)
        y = np.array([True, False, True, False], dtype=bool)
        for bad_lam in (True, False):
            with self.subTest(bad_lam=bad_lam):
                with self.assertRaisesRegex(CMP.Refuse, "lambda must be finite"):
                    CMP.fit_l2_logistic(X, y, bad_lam)
        for bad_tol in (True, False):
            with self.subTest(bad_tol=bad_tol):
                with self.assertRaisesRegex(CMP.Refuse, "tol must be finite"):
                    CMP.fit_l2_logistic(X, y, 1.0, tol=bad_tol)

        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            arm = CMP.make_kmer31_arm(export, floor=3)
            with self.assertRaisesRegex(CMP.Refuse, "lambda_grid"):
                CMP.compare_representations(export, "lineage", 42, [arm], lambda_grid=(True,))
            with self.assertRaisesRegex(CMP.Refuse, "tol must be finite"):
                CMP.compare_representations(export, "lineage", 42, [arm], tol=True)

    def test_inner_grid_failure_counts_partial_and_all_failed_fallback(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])

            # Case 1: 1 of 7 inner grid points fails convergence (1e-3 at max_iter=7); remaining 6 converge.
            x_partial = np.where(export.y, 2.0, -2.0)[:, None]
            _, folds, _, _ = CMP.load_folds(export, "lineage", 42)
            in_tr_0 = np.flatnonzero(folds[0]["train"] & (folds[0]["inner"] != 0))
            self.assertFalse(CMP.fit_l2_logistic(x_partial[in_tr_0], export.y[in_tr_0], 1e-3, max_iter=7)["converged"])
            for lam in CMP.DEFAULT_LAMBDA_GRID[1:]:
                self.assertTrue(CMP.fit_l2_logistic(x_partial[in_tr_0], export.y[in_tr_0], lam, max_iter=7)["converged"])

            arm_partial = CMP.ArmSpec(
                "partial_grid_fail",
                "synthetic_probe",
                lambda tr, ev, y_tr: (x_partial[tr], x_partial[ev], None),
            )
            rep_partial, _ = CMP.compare_representations(
                export, "lineage", 42, [arm_partial], max_iter=7
            )
            arm_p_rep = rep_partial["arms"][0]
            self.assertEqual(arm_p_rep["inner_all_grid_failed_folds"], 0)
            for frow in arm_p_rep["folds"]:
                self.assertEqual(frow["inner_failed_grid_points"], 1)
                self.assertEqual(frow["inner_all_grid_failed"], 0)
                self.assertEqual(frow["picked_lambda"], 1e-2)

            # Case 2: all 7 of 7 inner grid points fail convergence (scale=10 at max_iter=1);
            # deterministic lowest-loss fallback still picks lambda cleanly.
            x_all = np.where(export.y, 10.0, -10.0)[:, None]
            for lam in CMP.DEFAULT_LAMBDA_GRID:
                self.assertFalse(CMP.fit_l2_logistic(x_all[in_tr_0], export.y[in_tr_0], lam, max_iter=1)["converged"])

            arm_all = CMP.ArmSpec(
                "all_grid_fail",
                "synthetic_probe",
                lambda tr, ev, y_tr: (x_all[tr], x_all[ev], None),
            )
            rep_all_a, _ = CMP.compare_representations(
                export, "lineage", 42, [arm_all], max_iter=1
            )
            rep_all_b, _ = CMP.compare_representations(
                export, "lineage", 42, [arm_all], max_iter=1
            )
            self.assertEqual(CMP.dump_report(rep_all_a), CMP.dump_report(rep_all_b))
            arm_a_rep = rep_all_a["arms"][0]
            self.assertEqual(arm_a_rep["inner_all_grid_failed_folds"], len(folds))
            self.assertGreaterEqual(arm_a_rep["inner_all_grid_failed_folds"], 1)
            for frow in arm_a_rep["folds"]:
                self.assertEqual(frow["inner_failed_grid_points"], 7)
                self.assertEqual(frow["inner_all_grid_failed"], 1)
                self.assertEqual(frow["picked_lambda"], 1e-3)

            # Case 3: all 7 grid points fail with tied losses -> fallback tie rule picks largest lambda (1000.0).
            def _all_fail_null(X_in, y_in, lam, **kwargs):
                del y_in, lam, kwargs
                return {
                    "coef": np.zeros(X_in.shape[1], dtype=np.float64),
                    "intercept": 0.0,
                    "converged": False,
                    "n_iter": 1,
                    "null_fit": True,
                    "grad_norm": 1.0,
                }

            with mock.patch.object(CMP, "fit_l2_logistic", side_effect=_all_fail_null):
                rep_tied, _ = CMP.compare_representations(export, "lineage", 42, [arm_all], max_iter=1)
            arm_t_rep = rep_tied["arms"][0]
            self.assertEqual(arm_t_rep["inner_all_grid_failed_folds"], len(folds))
            for frow in arm_t_rep["folds"]:
                self.assertEqual(frow["inner_failed_grid_points"], 7)
                self.assertEqual(frow["inner_all_grid_failed"], 1)
                self.assertEqual(frow["picked_lambda"], 1000.0)

            # validate_report must refuse reports missing any of the three new inner-failure count keys.
            missing_arm_key = copy.deepcopy(rep_partial)
            del missing_arm_key["arms"][0]["inner_all_grid_failed_folds"]
            with self.assertRaisesRegex(CMP.Refuse, "arm keys mismatch"):
                CMP.validate_report(missing_arm_key, forbidden_ids=export.samples)

            for fold_key in ("inner_failed_grid_points", "inner_all_grid_failed"):
                with self.subTest(missing_fold_key=fold_key):
                    missing_f = copy.deepcopy(rep_partial)
                    del missing_f["arms"][0]["folds"][0][fold_key]
                    with self.assertRaisesRegex(CMP.Refuse, "fold keys mismatch"):
                        CMP.validate_report(missing_f, forbidden_ids=export.samples)

    def test_predict_l2_logistic_underflow_returns_half_without_warning(self):
        X_tiny = np.array([[1e-200, 1e-200]], dtype=np.float64)
        coef_tiny = np.array([1e-200, 1e-200], dtype=np.float64)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            probs = CMP.predict_l2_logistic(X_tiny, coef_tiny, 0.0)
        self.assertEqual(probs.shape, (1,))
        self.assertEqual(probs.dtype, np.float64)
        self.assertEqual(probs.tolist(), [0.5])


class CompareEndToEndTests(unittest.TestCase):
    def test_multi_arm_comparison_on_lineage_and_study_whole_with_floors_null_tie_and_delta_sign(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            for scheme, fold_file in (("lineage", None), ("study-whole", fx["fold_file"])):
                with self.subTest(scheme=scheme):
                    _, _, floor, _ = CMP.load_folds(export, scheme, 42, fold_file=fold_file)
                    # Study-whole floor on 45-sample cohort must be 3 (max(3, 45 // 200)), not 2.
                    self.assertEqual(floor, 3)

                    arm_kmer = CMP.make_kmer31_arm(export, floor=floor)
                    arm_var = CMP.make_protein_variant_arm(
                        fx["isolates_variants"],
                        target_genes=fx["target_genes"],
                    )
                    arm_burden = CMP.make_burden_arm(
                        fx["isolates_variants"],
                        target_genes=fx["target_genes"],
                        regions=fx["regions"],
                    )
                    adapter = FT.FoundationScoreAdapter(
                        fx["foundation_file"],
                        export_meta=export.meta,
                        fold_doc=fx["fold_doc"] if fold_file is not None else None,
                        pca_components=4,
                    )
                    arm_esm = CMP.make_foundation_arm(adapter)
                    arm_hybrid = CMP.make_concat_arm("hybrid_kmer31_esm2", [arm_kmer, arm_esm])

                    # Also include a 0-feature null arm to verify ties pick the largest lambda (1000.0).
                    arm_null = CMP.ArmSpec(
                        "null_zero_feat",
                        "synthetic_null",
                        lambda tr, ev, y_tr: (
                            np.zeros((tr.shape[0], 0), dtype=np.float64),
                            np.zeros((ev.shape[0], 0), dtype=np.float64),
                            None,
                        ),
                    )
                    # Include an inverted-signal arm (learns +w on train, predicts opposite on eval -> vme = 1.0)
                    # to verify exact non-zero delta_vme sign vs baseline.
                    arm_inverted = CMP.ArmSpec(
                        "signal_inverted",
                        "synthetic_inverted",
                        lambda tr, ev, y_tr: (
                            np.where(export.y[tr], 2.0, -2.0)[:, None],
                            np.where(export.y[ev], -2.0, 2.0)[:, None],
                            None,
                        ),
                    )

                    report, _ = CMP.compare_representations(
                        export,
                        scheme,
                        42,
                        [arm_kmer, arm_var, arm_burden, arm_esm, arm_hybrid, arm_null, arm_inverted],
                        fold_file=fold_file,
                    )
                    self.assertEqual(report["format"], "grm-rep-compare-v1")
                    self.assertEqual(report["evaluation_revision"], 14)
                    self.assertEqual(report["baseline_arm"], "kmer31")
                    self.assertEqual(report["min_support"], 3)
                    self.assertEqual(len(report["arms"]), 7)
                    self.assertEqual(len(report["pairwise_vs_baseline"]), 6)

                    by_name = {a["arm"]: a for a in report["arms"]}
                    self.assertEqual(by_name["kmer31"]["claim_ceiling"], "retrospective_internal_split")
                    self.assertEqual(by_name["foundation_esm2"]["claim_ceiling"], "retrospective_only")
                    self.assertEqual(by_name["hybrid_kmer31_esm2"]["claim_ceiling"], "retrospective_only")
                    self.assertEqual(len(by_name["hybrid_kmer31_esm2"]["exposure_audits"]), 1)

                    # Null arm must pick largest lambda (1000.0) on every fold.
                    for fo_row in by_name["null_zero_feat"]["folds"]:
                        self.assertEqual(fo_row["picked_lambda"], 1000.0)
                        self.assertEqual(fo_row["null_fit"], 1)

                    # Verify pairwise delta_vme exact value and positive sign (signal_inverted has vme=1.0 > base_vme).
                    pw_by_arm = {p["arm"]: p for p in report["pairwise_vs_baseline"]}
                    base_vme = by_name["kmer31"]["pooled_metrics"]["vme"]
                    inv_vme = by_name["signal_inverted"]["pooled_metrics"]["vme"]
                    self.assertEqual(inv_vme, 1.0)
                    self.assertLess(base_vme, inv_vme)
                    self.assertAlmostEqual(
                        pw_by_arm["signal_inverted"]["delta_vme"],
                        round(inv_vme - base_vme, 12),
                        places=12,
                    )
                    self.assertGreater(pw_by_arm["signal_inverted"]["delta_vme"], 0.0)

                    for arm in report["arms"]:
                        self.assertEqual(arm["pooled_metrics"]["n"], report["tested"])
                        tp = sum(f["calls"]["tp"] for f in arm["folds"])
                        fn = sum(f["calls"]["fn"] for f in arm["folds"])
                        tn = sum(f["calls"]["tn"] for f in arm["folds"])
                        fp = sum(f["calls"]["fp"] for f in arm["folds"])
                        ba = 0.5 * (tp / (tp + fn) + tn / (tn + fp))
                        self.assertAlmostEqual(arm["pooled_metrics"]["balanced_accuracy"], ba, places=12)

                    # Verify report passes scripts/c7-outside/scan.py with 0 genome IDs (10-digit prefix cohort).
                    out_file = td_path / f"report_{scheme}.json"
                    CMP.write_atomic(out_file, CMP.dump_report(report))
                    ids = C7_SCAN.ids_of(str(fx["species_file"]))
                    hits, n_files = C7_SCAN.scan(ids, [str(out_file)])
                    self.assertEqual(hits, 0)
                    self.assertEqual(n_files, 1)

    def test_validate_report_zero_id_scan_catches_all_four_id_plants_and_allows_numeric_ratios(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="non_db")
            export = CMP.ExportDataset(fx["export_dir"])
            _, _, floor, _ = CMP.load_folds(export, "lineage", 42)
            arm_kmer = CMP.make_kmer31_arm(export, floor=floor)
            adapter = FT.FoundationScoreAdapter(fx["foundation_file"], export_meta=export.meta, pca_components=4)
            arm_esm = CMP.make_foundation_arm(adapter)
            report, _ = CMP.compare_representations(export, "lineage", 42, [arm_kmer, arm_esm])

            non_db_id = export.samples[0]
            genome_id_10 = synthetic_genome_shape_ids(2, seed=888)

            # Plant 1: export ID glued after `zq_` in `dataset` (tested on both genome-shape and non-db IDs).
            p1 = copy.deepcopy(report)
            p1["dataset"] = f"zq_{genome_id_10[0]}"
            with self.assertRaises(CMP.Refuse):
                CMP.validate_report(p1, forbidden_ids=[genome_id_10[0]])

            # Plant 2: unlisted genome-shaped ID (10 digits before dot) in `checkpoint_id`.
            p2 = copy.deepcopy(report)
            p2["arms"][1]["exposure_audits"][0]["checkpoint_id"] = f"org/{genome_id_10[1]}"
            with self.assertRaisesRegex(CMP.Refuse, "genome-id shape"):
                CMP.validate_report(p2, forbidden_ids=export.samples)

            # Plant 3: non-genome-shaped export sample ID embedded in a string field.
            p3 = copy.deepcopy(report)
            p3["dataset"] = f"cohort_{non_db_id}_run"
            with self.assertRaisesRegex(CMP.Refuse, "export id substring"):
                CMP.validate_report(p3, forbidden_ids=export.samples)

            # Plant 4: `zq/` + export ID in `dataset`.
            p4 = copy.deepcopy(report)
            p4["dataset"] = f"zq/{genome_id_10[0]}"
            with self.assertRaises(CMP.Refuse):
                CMP.validate_report(p4, forbidden_ids=[genome_id_10[0]])

            # Numeric ratio holding an export ID's exact digits must pass (numbers stay unread).
            numeric_ok = copy.deepcopy(report)
            numeric_ok["arms"][0]["pooled_metrics"]["log_loss"] = float(genome_id_10[0])
            CMP.validate_report(numeric_ok, forbidden_ids=[genome_id_10[0], non_db_id])

            # End-to-end refusal when dataset ID itself leaks an export sample ID.
            leaky_export = copy.deepcopy(export)
            leaky_export.meta["id"] = f"zq_{non_db_id}"
            with self.assertRaisesRegex(CMP.Refuse, "export id substring"):
                CMP.compare_representations(leaky_export, "lineage", 42, [arm_kmer])

    def test_validate_report_refuses_genome_id_as_dict_key_and_glued_unlisted_shapes(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="non_db")
            export = CMP.ExportDataset(fx["export_dir"])
            _, _, floor, _ = CMP.load_folds(export, "lineage", 42)
            arm_kmer = CMP.make_kmer31_arm(export, floor=floor)
            adapter = FT.FoundationScoreAdapter(fx["foundation_file"], export_meta=export.meta, pca_components=4)
            arm_esm = CMP.make_foundation_arm(adapter)
            report, _ = CMP.compare_representations(export, "lineage", 42, [arm_kmer, arm_esm])

            non_db_id = export.samples[0]
            unlisted_id = synthetic_genome_shape_ids(2, seed=911)[1]

            # Dict-key plants inside dicts without fixed-key schema checks (value is numeric 0, not a string).
            p_key_lc = copy.deepcopy(report)
            p_key_lc["learner_control"][unlisted_id] = 0
            with self.assertRaisesRegex(CMP.Refuse, "genome-id shape"):
                CMP.validate_report(p_key_lc, forbidden_ids=export.samples)

            p_key_audit = copy.deepcopy(report)
            p_key_audit["arms"][1]["exposure_audits"][0][unlisted_id] = 0
            with self.assertRaisesRegex(CMP.Refuse, "genome-id shape"):
                CMP.validate_report(p_key_audit, forbidden_ids=export.samples)

            p_key_export = copy.deepcopy(report)
            p_key_export["learner_control"][non_db_id] = 0
            with self.assertRaisesRegex(CMP.Refuse, "export id substring"):
                CMP.validate_report(p_key_export, forbidden_ids=export.samples)

            # Unlisted genome-shaped tokens glued after a letter, after '_', before letters, and between letters.
            glued_forms = (
                ("after_letter", f"prefix{unlisted_id}"),
                ("after_underscore", f"zq_{unlisted_id}"),
                ("before_letters", f"{unlisted_id}suffix"),
                ("between_letters", f"a{unlisted_id}b"),
            )
            for label, glued in glued_forms:
                with self.subTest(glued_form=label):
                    p_glued = copy.deepcopy(report)
                    p_glued["arms"][1]["exposure_audits"][0]["checkpoint_id"] = glued
                    with self.assertRaisesRegex(CMP.Refuse, "genome-id shape"):
                        CMP.validate_report(p_glued, forbidden_ids=export.samples)

    def test_dotted_version_in_audit_refused_at_manifest_load_before_any_fit(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            dotted_cases = (
                ("corpus_version", lambda a: a["training_corpus"].__setitem__("version_or_cutoff", "2021.04")),
                ("checkpoint_version", lambda a: a.__setitem__("checkpoint_id", "synthetic/esm2_v1.5")),
                ("corpus_name", lambda a: a["training_corpus"].__setitem__("name", "Corpus 2.0")),
                ("corpus_source", lambda a: a["training_corpus"].__setitem__("sources", ["UniRef50", "RefSeq 2021.04"])),
                ("audit_notes", lambda a: a["audit_evidence"].__setitem__("notes", "Audit v1.5 record.")),
            )
            for label, mutator in dotted_cases:
                with self.subTest(case=label):
                    bad_fdoc = copy.deepcopy(fx["foundation_doc"])
                    mutator(bad_fdoc["exposure_audit"])
                    bad_path = td_path / f"dotted_{label}.json"
                    bad_path.write_text(json.dumps(bad_fdoc), encoding="utf-8")
                    out_path = td_path / f"out_{label}.json"

                    # Prove refusal occurs during manifest load before fit_l2_logistic is ever invoked.
                    err_chunks: list[str] = []

                    class _ErrSink:
                        def write(self, s: str) -> int:
                            err_chunks.append(s)
                            return len(s)

                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with mock.patch.object(sys, "stderr", _ErrSink()):
                            rc = CMP.main([
                                "run",
                                "--export",
                                str(fx["export_dir"]),
                                "--scheme",
                                "lineage",
                                "--seed",
                                "42",
                                "--foundation",
                                str(bad_path),
                                "--out",
                                str(out_path),
                            ])
                        self.assertEqual(rc, 1)
                        self.assertEqual(fit_spy.call_count, 0)
                        self.assertFalse(out_path.exists())
                        err_text = "".join(err_chunks)
                        self.assertTrue(err_text.startswith("compare.py: refused: "))
                        self.assertIn("genome-id shape", err_text)
                        self.assertNotIn("Traceback", err_text)

            # Also verify via CLI subprocess for corpus 2021.04 and checkpoint v1.5.
            for label in ("corpus_version", "checkpoint_version"):
                with self.subTest(cli_case=label):
                    bad_path = td_path / f"dotted_{label}.json"
                    out_path = td_path / f"cli_out_{label}.json"
                    done = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            str(script),
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--foundation",
                            str(bad_path),
                            "--out",
                            str(out_path),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1)
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                    self.assertIn("genome-id shape", done.stderr)
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_path.exists())

            # Direct compare_representations call with dotted audit also refuses before any arm builds/fits.
            export = CMP.ExportDataset(fx["export_dir"])
            bad_audit = EA.validate_exposure_audit(fx["foundation_doc"]["exposure_audit"])
            bad_audit["training_corpus"]["version_or_cutoff"] = "2021.04"
            build_calls = []

            def _should_not_run(tr, ev, y_tr):
                build_calls.append(1)
                return np.zeros((tr.shape[0], 0), dtype=np.float64), np.zeros((ev.shape[0], 0), dtype=np.float64), None

            arm_bad = CMP.ArmSpec("bad_audit_arm", "foundation", _should_not_run, exposure_audits=[bad_audit])
            with self.assertRaisesRegex(CMP.Refuse, "genome-id shape"):
                CMP.compare_representations(export, "lineage", 42, [arm_bad])
            self.assertEqual(build_calls, [])

    def test_load_folds_refuses_split_duplicate_group_and_one_class_test_fold(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            export = CMP.ExportDataset(fx["export_dir"])

            # Study-whole outer fold splitting a k-mer-identical duplicate group must be refused.
            # Sample 0 is in fold 0; sample 5 is in fold 1.
            dup_export = copy.deepcopy(export)
            dup_export.meta["duplicates"] = [[0, 5]]
            with self.assertRaisesRegex(CMP.Refuse, "splits a k-mer-identical duplicate group"):
                CMP.load_folds(dup_export, "study-whole", 42, fold_file=fx["fold_file"])

            # One-class outer test fold must be refused (both lineage and study-whole).
            _, folds_lin, _, _ = CMP.load_folds(export, "lineage", 42)
            one_cls_export = copy.deepcopy(export)
            one_cls_export.y[folds_lin[0]["test"]] = True
            with self.assertRaisesRegex(CMP.Refuse, "test rows lack a class"):
                CMP.load_folds(one_cls_export, "lineage", 42)
            with self.assertRaisesRegex(CMP.Refuse, "test rows lack a class"):
                CMP.load_folds(one_cls_export, "study-whole", 42, fold_file=fx["fold_file"])

    def test_hybrid_concat_arm_takes_strictest_claim_ceiling(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])

            doc_cert = copy.deepcopy(fx["foundation_doc"])
            doc_cert["exposure_audit"] = sample_exposure_audit(
                model_family="esm2",
                sequence_overlap_status="verified_disjoint",
                phenotype_annotation_status="none_verified",
                eval_tuning_status="frozen_preregistered",
                checked_at_utc="2026-11-27T00:00:00Z",
            )
            doc_retro = copy.deepcopy(fx["foundation_doc"])
            doc_retro["exposure_audit"] = sample_exposure_audit(
                model_family="evo2",
                sequence_overlap_status="unknown",
                phenotype_annotation_status="none_verified",
                eval_tuning_status="frozen_preregistered",
            )
            arm_cert = CMP.make_foundation_arm(FT.FoundationScoreAdapter(doc_cert, export_meta=export.meta), name="f_cert")
            arm_retro = CMP.make_foundation_arm(FT.FoundationScoreAdapter(doc_retro, export_meta=export.meta), name="f_retro")
            hybrid = CMP.make_concat_arm("hybrid_two_ceilings", [arm_cert, arm_retro])
            self.assertEqual(arm_cert.claim_ceiling, "certified_unseen_sequence")
            self.assertEqual(arm_retro.claim_ceiling, "retrospective_only")
            self.assertEqual(hybrid.claim_ceiling, "retrospective_only")

    def test_cli_determinism_and_refusal_on_corrupted_plan_sha(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            out_a = td_path / "run_a.json"
            out_b = td_path / "run_b.json"
            for out_path in (out_a, out_b):
                done = subprocess.run(
                    [
                        sys.executable,
                        "-I",
                        "-B",
                        str(script),
                        "run",
                        "--export",
                        str(fx["export_dir"]),
                        "--scheme",
                        "lineage",
                        "--seed",
                        "42",
                        "--variants",
                        str(fx["variants_file"]),
                        "--foundation",
                        str(fx["foundation_file"]),
                        "--pca-components",
                        "4",
                        "--out",
                        str(out_path),
                    ],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(done.returncode, 0, done.stderr)
            self.assertEqual(out_a.read_bytes(), out_b.read_bytes())

            # Run scripts/c7-outside/scan.py CLI on the generated report.
            scan_run = subprocess.run(
                [sys.executable, "-I", "-B", str(SCAN_SCRIPT), str(fx["species_file"]), str(out_a)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(scan_run.returncode, 0, scan_run.stderr)
            self.assertIn("genome ids: 0 in 1 files", scan_run.stdout)

            # Corrupt plan sha256 and confirm refusal.
            meta_path = fx["export_dir"] / "dataset.json"
            bad_meta = json.loads(meta_path.read_text(encoding="utf-8"))
            bad_meta["splits"][0]["plan"]["sha256"] = "0" * 64
            meta_path.write_text(json.dumps(bad_meta), encoding="utf-8")
            done_bad = subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-B",
                    str(script),
                    "run",
                    "--export",
                    str(fx["export_dir"]),
                    "--scheme",
                    "lineage",
                    "--seed",
                    "42",
                    "--out",
                    str(td_path / "should_fail.json"),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done_bad.returncode, 1)
            self.assertIn("sha256 mismatch", done_bad.stderr)

    def test_cli_refuses_all_broken_input_file_shapes_without_traceback(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_matrix = (fx["export_dir"] / "matrix.bin").read_bytes()
            base_fold = json.loads(fx["fold_file"].read_text(encoding="utf-8"))
            base_vars = json.loads(fx["variants_file"].read_text(encoding="utf-8"))
            base_found = json.loads(fx["foundation_file"].read_text(encoding="utf-8"))
            first_sample = fx["samples"][0]
            first_locus = fx["target_genes"][0]

            def _make_export(
                tag: str,
                meta_bytes: bytes | None,
                *,
                include_matrix: bool = True,
                matrix_bytes: bytes | None = None,
                meta_is_dir: bool = False,
            ) -> Path:
                edir = td_path / f"exp_{tag}"
                edir.mkdir(parents=True, exist_ok=True)
                if include_matrix:
                    (edir / "matrix.bin").write_bytes(base_matrix if matrix_bytes is None else matrix_bytes)
                if meta_is_dir:
                    (edir / "dataset.json").mkdir()
                elif meta_bytes is not None:
                    (edir / "dataset.json").write_bytes(meta_bytes)
                return edir

            def _meta_with(mutator) -> bytes:
                m = copy.deepcopy(base_meta)
                mutator(m)
                return json.dumps(m).encode("utf-8")

            def _meta_drop(key: str) -> bytes:
                return _meta_with(lambda m: m.pop(key, None))

            def _write_bytes(name: str, payload: bytes) -> Path:
                p = td_path / name
                p.write_bytes(payload)
                return p

            def _write_json(name: str, obj) -> Path:
                return _write_bytes(name, json.dumps(obj).encode("utf-8"))

            def _run_expect_refused(
                case_name: str,
                extra_args: list[str],
                *,
                out_path: Path | None = None,
            ) -> subprocess.CompletedProcess[str]:
                target_out = out_path if out_path is not None else (td_path / f"refused_{case_name}.json")
                try:
                    done = subprocess.run(
                        [sys.executable, "-I", "-B", "-W", "error", str(script), "run", *extra_args, "--out", str(target_out)],
                        capture_output=True,
                        text=True,
                        check=False,
                        timeout=15,
                    )
                except subprocess.TimeoutExpired:
                    self.fail(f"{case_name}: compare.py timed out after 15 s")
                self.assertEqual(done.returncode, 1, f"{case_name}: expected rc=1, got {done.returncode}; stderr={done.stderr!r}")
                self.assertEqual(done.stdout, "", f"{case_name}: unexpected stdout={done.stdout!r}")
                self.assertNotIn("Traceback", done.stderr, f"{case_name}: leaked traceback:\n{done.stderr}")
                self.assertNotIn("Traceback", done.stdout, f"{case_name}: leaked traceback:\n{done.stdout}")
                self.assertTrue(
                    done.stderr.startswith("compare.py: refused: "),
                    f"{case_name}: unexpected refusal format: {done.stderr!r}",
                )
                self.assertEqual(
                    len(done.stderr.strip().splitlines()),
                    1,
                    f"{case_name}: expected single refusal line, got {done.stderr!r}",
                )
                if out_path is None:
                    self.assertFalse(target_out.exists(), f"{case_name}: refused run wrote output file")
                return done

            # Build 40+ broken input file cases across export, matrix, fold-file, variants, foundation, and out.
            broken_cases: list[tuple[str, list[str], Path | None]] = []

            # --- Export dataset.json & matrix.bin cases ---
            broken_cases.append(("export_missing_dir", ["--export", str(td_path / "no_such_dir"), "--scheme", "lineage", "--seed", "42"], None))
            broken_cases.append(("export_missing_meta", ["--export", str(_make_export("no_meta", None)), "--scheme", "lineage", "--seed", "42"], None))
            broken_cases.append(("export_meta_is_dir", ["--export", str(_make_export("meta_dir", None, meta_is_dir=True)), "--scheme", "lineage", "--seed", "42"], None))
            broken_cases.append(("export_non_utf8", ["--export", str(_make_export("non_utf8", b"\xff\xfe\x00\x80")), "--scheme", "lineage", "--seed", "42"], None))
            broken_cases.append(("export_not_json", ["--export", str(_make_export("not_json", b"{broken json")), "--scheme", "lineage", "--seed", "42"], None))
            for top_label, top_bytes in (
                ("top_list", b"[1, 2, 3]\n"),
                ("top_int", b"123\n"),
                ("top_str", b'"text"\n'),
                ("top_bool", b"true\n"),
                ("top_null", b"null\n"),
            ):
                edir = _make_export(f"meta_{top_label}", top_bytes)
                broken_cases.append((f"export_{top_label}", ["--export", str(edir), "--scheme", "lineage", "--seed", "42"], None))

            for missing_key in (
                "id",
                "input_fingerprint",
                "samples",
                "resistant",
                "rows",
                "cols",
                "words",
                "matrix_sha256",
                "min_support",
                "inner_folds",
            ):
                edir = _make_export(f"drop_{missing_key}", _meta_drop(missing_key))
                broken_cases.append((f"export_missing_{missing_key}", ["--export", str(edir), "--scheme", "lineage", "--seed", "42"], None))

            def _rehash_plan(m: dict) -> None:
                p = m["splits"][0]["plan"]
                p["sha256"] = CMP.canonical_plan_sha256(p)

            def _set_plan_field(m: dict, key: str, val) -> None:
                m["splits"][0]["plan"][key] = val
                _rehash_plan(m)

            def _shorten_first_inner_row(m: dict) -> None:
                m["splits"][0]["plan"]["inner"][0] = m["splits"][0]["plan"]["inner"][0][:-1]
                _rehash_plan(m)

            bad_meta_mutations = (
                ("rev_bool", lambda m: m.__setitem__("evaluation_revision", True)),
                ("rev_float", lambda m: m.__setitem__("evaluation_revision", 14.0)),
                ("id_empty", lambda m: m.__setitem__("id", "")),
                ("id_blank", lambda m: m.__setitem__("id", "   ")),
                ("samples_int", lambda m: m.__setitem__("samples", 123)),
                ("samples_elem_int", lambda m: m["samples"].__setitem__(0, 999)),
                ("samples_duplicate", lambda m: m["samples"].__setitem__(1, m["samples"][0])),
                ("resistant_int", lambda m: m.__setitem__("resistant", 123)),
                ("resistant_str_elem", lambda m: m["resistant"].__setitem__(0, "true")),
                ("rows_bool", lambda m: m.__setitem__("rows", True)),
                ("rows_str", lambda m: m.__setitem__("rows", "80")),
                ("cols_bool", lambda m: m.__setitem__("cols", True)),
                ("cols_float", lambda m: m.__setitem__("cols", float(len(m["samples"])))),
                ("words_bool", lambda m: m.__setitem__("words", True)),
                ("min_support_zero", lambda m: m.__setitem__("min_support", 0)),
                ("splits_int", lambda m: m.__setitem__("splits", 123)),
                ("splits_elem_str", lambda m: m.__setitem__("splits", ["not-a-split-object"])),
                ("splits_plan_null", lambda m: m.__setitem__("splits", [{"plan": None}])),
                ("plan_k_bool", lambda m: _set_plan_field(m, "k", True)),
                ("plan_seed_float", lambda m: _set_plan_field(m, "seed", 42.0)),
                ("plan_repeat_false", lambda m: _set_plan_field(m, "repeat", False)),
                ("plan_outer_bad", lambda m: _set_plan_field(m, "outer", ["bad"] * len(m["samples"]))),
                ("plan_outer_short", lambda m: _set_plan_field(m, "outer", m["splits"][0]["plan"]["outer"][:-1])),
                ("plan_inner_bad", lambda m: _set_plan_field(m, "inner", "bad")),
                ("plan_inner_extra", lambda m: _set_plan_field(m, "inner", m["splits"][0]["plan"]["inner"] + [list(m["splits"][0]["plan"]["inner"][0])])),
                ("plan_inner_short", lambda m: _set_plan_field(m, "inner", m["splits"][0]["plan"]["inner"][:-1])),
                ("plan_inner_row_short", _shorten_first_inner_row),
                ("dups_number", lambda m: m.__setitem__("duplicates", 5)),
                ("dups_num_group", lambda m: m.__setitem__("duplicates", [5])),
                ("dups_bool_idx", lambda m: m.__setitem__("duplicates", [[True, 1]])),
                ("dups_oob_idx", lambda m: m.__setitem__("duplicates", [[0, 9999]])),
            )
            for tag, fn in bad_meta_mutations:
                edir = _make_export(f"mut_{tag}", _meta_with(fn))
                broken_cases.append((f"export_{tag}", ["--export", str(edir), "--scheme", "lineage", "--seed", "42"], None))

            # Export with 1 word too many per row + matching padded matrix.bin size and sha256.
            extra_words = int(base_meta["words"]) + 1
            padded_mat = b"\x00" * (int(base_meta["rows"]) * extra_words * 8)
            extra_words_meta = copy.deepcopy(base_meta)
            extra_words_meta["words"] = extra_words
            extra_words_meta["matrix_sha256"] = hashlib.sha256(padded_mat).hexdigest()
            edir_extra_words = _make_export(
                "words_extra",
                json.dumps(extra_words_meta).encode("utf-8"),
                matrix_bytes=padded_mat,
            )
            broken_cases.append(("export_words_extra", ["--export", str(edir_extra_words), "--scheme", "lineage", "--seed", "42"], None))

            # Export with 8-byte matrix.bin and matching sha256 (size mismatch must stop before reshape).
            short_mat = b"\x00" * 8
            short_mat_meta = copy.deepcopy(base_meta)
            short_mat_meta["matrix_sha256"] = hashlib.sha256(short_mat).hexdigest()
            edir_short_mat = _make_export(
                "matrix_short_matching_sha",
                json.dumps(short_mat_meta).encode("utf-8"),
                matrix_bytes=short_mat,
            )
            broken_cases.append(("export_matrix_short_matching_sha", ["--export", str(edir_short_mat), "--scheme", "lineage", "--seed", "42"], None))

            # Export with matrix.bin 1 byte too long and matching sha256 (size mismatch must refuse).
            long_mat = base_matrix + b"\x00"
            long_mat_meta = copy.deepcopy(base_meta)
            long_mat_meta["matrix_sha256"] = hashlib.sha256(long_mat).hexdigest()
            edir_long_mat = _make_export(
                "matrix_one_byte_too_long",
                json.dumps(long_mat_meta).encode("utf-8"),
                matrix_bytes=long_mat,
            )
            broken_cases.append(("export_matrix_one_byte_too_long", ["--export", str(edir_long_mat), "--scheme", "lineage", "--seed", "42"], None))

            # Export with a named pipe at matrix.bin (must refuse promptly without blocking).
            edir_pipe = _make_export("matrix_named_pipe", json.dumps(base_meta).encode("utf-8"), include_matrix=False)
            os.mkfifo(edir_pipe / "matrix.bin")
            broken_cases.append(("export_matrix_named_pipe", ["--export", str(edir_pipe), "--scheme", "lineage", "--seed", "42"], None))

            # Zero-row export whose matrix.bin is symlinked to /dev/null (non-regular device must refuse).
            devnull_meta = copy.deepcopy(base_meta)
            devnull_meta["rows"] = 0
            devnull_meta["matrix_sha256"] = hashlib.sha256(b"").hexdigest()
            edir_devnull = _make_export("zero_row_devnull", json.dumps(devnull_meta).encode("utf-8"), include_matrix=False)
            os.symlink("/dev/null", edir_devnull / "matrix.bin")
            broken_cases.append(("export_zero_row_devnull_symlink", ["--export", str(edir_devnull), "--scheme", "lineage", "--seed", "42"], None))

            # Export with 1 bit flipped in matrix.bin (digest mismatch).
            flipped_mat = bytes([base_matrix[0] ^ 1]) + base_matrix[1:]
            edir_bitflip = _make_export(
                "matrix_bit_flip",
                json.dumps(base_meta).encode("utf-8"),
                matrix_bytes=flipped_mat,
            )
            broken_cases.append(("export_matrix_bit_flip", ["--export", str(edir_bitflip), "--scheme", "lineage", "--seed", "42"], None))

            edir_no_mat = _make_export("no_matrix", json.dumps(base_meta).encode("utf-8"), include_matrix=False)
            broken_cases.append(("export_missing_matrix", ["--export", str(edir_no_mat), "--scheme", "lineage", "--seed", "42"], None))

            # --- Fold-file (study-whole) broken cases ---
            ff_dir = td_path / "fold_is_dir"
            ff_dir.mkdir()
            # Fold file with empty test: [] (all samples placed in train so omission check alone cannot hide it).
            ff_empty_test = {**base_fold, "test": [], "train": list(fx["samples"]), "unused": []}
            # Fold file listing a cohort sample twice while covering every sample.
            ff_dup_sample = copy.deepcopy(base_fold)
            ff_dup_sample["test"][0].append(first_sample)
            # Fold file omitting one cohort sample while keeping remaining folds class-balanced.
            ff_omit_sample = copy.deepcopy(base_fold)
            ff_omit_sample["test"][-1] = ff_omit_sample["test"][-1][:-1]

            ff_cases = (
                ("missing", td_path / "missing_fold.json"),
                ("dir", ff_dir),
                ("non_utf8", _write_bytes("fold_non_utf8.json", b"\xff\xfe\x00\x80")),
                ("not_json", _write_bytes("fold_not_json.json", b"{not json")),
                ("top_list", _write_bytes("fold_list.json", b"[]\n")),
                ("top_null", _write_bytes("fold_null.json", b"null\n")),
                ("missing_test", _write_json("fold_no_test.json", {k: v for k, v in base_fold.items() if k != "test"})),
                ("missing_train", _write_json("fold_no_train.json", {k: v for k, v in base_fold.items() if k != "train"})),
                ("missing_unused", _write_json("fold_no_unused.json", {k: v for k, v in base_fold.items() if k != "unused"})),
                ("test_empty", _write_json("fold_test_empty.json", ff_empty_test)),
                ("duplicate_sample", _write_json("fold_dup_sample.json", ff_dup_sample)),
                ("omits_sample", _write_json("fold_omit_sample.json", ff_omit_sample)),
                ("test_int", _write_json("fold_test_int.json", {**base_fold, "test": 123})),
                ("test_elem_int", _write_json("fold_test_elem_int.json", {**base_fold, "test": [123]})),
                ("test_flat_str", _write_json("fold_test_flat.json", {**base_fold, "test": [first_sample]})),
                ("train_null", _write_json("fold_train_null.json", {**base_fold, "train": None})),
                ("unused_elem_int", _write_json("fold_unused_int.json", {**base_fold, "unused": [123]})),
            )
            for tag, fpath in ff_cases:
                broken_cases.append((
                    f"fold_{tag}",
                    ["--export", str(fx["export_dir"]), "--scheme", "study-whole", "--seed", "42", "--fold-file", str(fpath)],
                    None,
                ))

            # --- Variants manifest broken cases ---
            v_iso_null = copy.deepcopy(base_vars)
            v_iso_null["isolates"][first_sample] = None
            v_iso_int = copy.deepcopy(base_vars)
            v_iso_int["isolates"][first_sample] = 123
            v_iso_bad_entry = copy.deepcopy(base_vars)
            v_iso_bad_entry["isolates"][first_sample] = [{"gene": first_locus, "change": "syn-mis-0010", "pos": True, "kind": "missense"}]
            v_tg_int = copy.deepcopy(base_vars)
            v_tg_int["target_genes"] = 123
            v_reg_int = copy.deepcopy(base_vars)
            v_reg_int["regions"] = 123

            # All three variant manifest shapes (full target+regions, target_genes only, minimal) with bad dataset / isolates.
            v_shape_full = copy.deepcopy(base_vars)
            v_shape_genes = {k: v for k, v in copy.deepcopy(base_vars).items() if k != "regions"}
            v_shape_minimal = {"dataset": base_vars["dataset"], "isolates": copy.deepcopy(base_vars["isolates"])}
            var_shape_cases: list[tuple[str, Path]] = []
            for shape_tag, shape_doc in (
                ("full", v_shape_full),
                ("genes_only", v_shape_genes),
                ("minimal", v_shape_minimal),
            ):
                bad_ds = copy.deepcopy(shape_doc)
                bad_ds["dataset"] = "other_synthetic_dataset"
                var_shape_cases.append((f"dataset_mismatch_{shape_tag}", _write_json(f"vars_ds_mismatch_{shape_tag}.json", bad_ds)))

                no_iso = copy.deepcopy(shape_doc)
                del no_iso["isolates"]
                var_shape_cases.append((f"isolates_missing_{shape_tag}", _write_json(f"vars_iso_missing_{shape_tag}.json", no_iso)))

                list_iso = copy.deepcopy(shape_doc)
                list_iso["isolates"] = []
                var_shape_cases.append((f"isolates_list_{shape_tag}", _write_json(f"vars_iso_list_{shape_tag}.json", list_iso)))

                int_iso = copy.deepcopy(shape_doc)
                int_iso["isolates"] = 123
                var_shape_cases.append((f"isolates_int_{shape_tag}", _write_json(f"vars_iso_num_{shape_tag}.json", int_iso)))

            v_ds_missing = {k: v for k, v in copy.deepcopy(base_vars).items() if k != "dataset"}
            v_ds_int = {**copy.deepcopy(base_vars), "dataset": 123}

            var_cases = (
                ("missing", td_path / "missing_vars.json"),
                ("non_utf8", _write_bytes("vars_non_utf8.json", b"\xff\xfe\x00\x80")),
                ("not_json", _write_bytes("vars_not_json.json", b"{not json")),
                ("top_list", _write_bytes("vars_list.json", b"[]\n")),
                ("dataset_missing", _write_json("vars_ds_missing.json", v_ds_missing)),
                ("dataset_int", _write_json("vars_ds_int.json", v_ds_int)),
                ("iso_null", _write_json("vars_iso_null.json", v_iso_null)),
                ("iso_int", _write_json("vars_iso_int.json", v_iso_int)),
                ("iso_pos_bool", _write_json("vars_iso_pos_bool.json", v_iso_bad_entry)),
                ("tg_int", _write_json("vars_tg_int.json", v_tg_int)),
                ("regions_int", _write_json("vars_reg_int.json", v_reg_int)),
                *var_shape_cases,
            )
            for tag, vpath in var_cases:
                broken_cases.append((
                    f"variants_{tag}",
                    ["--export", str(fx["export_dir"]), "--scheme", "lineage", "--seed", "42", "--variants", str(vpath)],
                    None,
                ))

            # --- Foundation manifest broken cases ---
            f_val_bool = copy.deepcopy(base_found)
            f_val_bool["values"][0][0] = True
            bad_zip_npy = _write_bytes("cli_corrupt.npy", b"PK\x03\x04corrupt")
            f_bad_npy = copy.deepcopy(base_found)
            del f_bad_npy["values"]
            f_bad_npy["values_npy"] = bad_zip_npy.name
            f_bad_npy["values_sha256"] = hashlib.sha256(bad_zip_npy.read_bytes()).hexdigest()

            # Truncated .npy headers (raises ValueError inside numpy.lib.format without header guard).
            trunc_hdr_magic = _write_bytes("cli_trunc_magic.npy", b"\x93NUMPY\x01")
            trunc_hdr_len = _write_bytes("cli_trunc_len.npy", b"\x93NUMPY\x01\x00")
            trunc_hdr_body = _write_bytes("cli_trunc_body.npy", b"\x93NUMPY\x01\x00\x40\x00{'descr':")
            f_trunc_magic = {
                **{k: v for k, v in copy.deepcopy(base_found).items() if k != "values"},
                "values_npy": trunc_hdr_magic.name,
                "values_sha256": hashlib.sha256(trunc_hdr_magic.read_bytes()).hexdigest(),
            }
            f_trunc_len = {
                **{k: v for k, v in copy.deepcopy(base_found).items() if k != "values"},
                "values_npy": trunc_hdr_len.name,
                "values_sha256": hashlib.sha256(trunc_hdr_len.read_bytes()).hexdigest(),
            }
            f_trunc_body = {
                **{k: v for k, v in copy.deepcopy(base_found).items() if k != "values"},
                "values_npy": trunc_hdr_body.name,
                "values_sha256": hashlib.sha256(trunc_hdr_body.read_bytes()).hexdigest(),
            }

            f_dup_feat = copy.deepcopy(base_found)
            f_dup_feat["feature_names"][1] = f_dup_feat["feature_names"][0]

            valid_npy_path = td_path / "cli_valid_emb.npy"
            np.save(valid_npy_path, np.asarray(base_found["values"], dtype=np.float64))
            f_both_vals_npy = copy.deepcopy(base_found)
            f_both_vals_npy["values_npy"] = valid_npy_path.name
            f_both_vals_npy["values_sha256"] = hashlib.sha256(valid_npy_path.read_bytes()).hexdigest()

            f_short_row = copy.deepcopy(base_found)
            f_short_row["values"][0] = f_short_row["values"][0][:-1]

            f_huge_cell = copy.deepcopy(base_found)
            f_huge_cell["values"][0][0] = 10 ** 400

            f_audit_checked_num = copy.deepcopy(base_found)
            f_audit_checked_num["exposure_audit"]["audit_evidence"]["checked_at_utc"] = 12345
            f_audit_checked_list = copy.deepcopy(base_found)
            f_audit_checked_list["exposure_audit"]["audit_evidence"]["checked_at_utc"] = ["2026-11-27T00:00:00Z"]
            f_audit_claimed_list = copy.deepcopy(base_found)
            f_audit_claimed_list["exposure_audit"]["claimed_ceiling"] = ["retrospective_only"]

            found_cases = (
                ("missing", td_path / "missing_found.json"),
                ("non_utf8", _write_bytes("found_non_utf8.json", b"\xff\xfe\x00\x80")),
                ("not_json", _write_bytes("found_not_json.json", b"{not json")),
                ("top_list", _write_bytes("found_list.json", b"[]\n")),
                ("val_bool", _write_json("found_val_bool.json", f_val_bool)),
                ("corrupt_npy", _write_json("found_corrupt_npy.json", f_bad_npy)),
                ("trunc_npy_magic", _write_json("found_trunc_magic.json", f_trunc_magic)),
                ("trunc_npy_len", _write_json("found_trunc_len.json", f_trunc_len)),
                ("trunc_npy_body", _write_json("found_trunc_body.json", f_trunc_body)),
                ("dup_feature_names", _write_json("found_dup_feat.json", f_dup_feat)),
                ("both_values_and_npy", _write_json("found_both_vals_npy.json", f_both_vals_npy)),
                ("short_inline_row", _write_json("found_short_row.json", f_short_row)),
                ("huge_int_cell", _write_json("found_huge_cell.json", f_huge_cell)),
                ("audit_checked_num", _write_json("found_audit_checked_num.json", f_audit_checked_num)),
                ("audit_checked_list", _write_json("found_audit_checked_list.json", f_audit_checked_list)),
                ("audit_claimed_list", _write_json("found_audit_claimed_list.json", f_audit_claimed_list)),
            )
            for tag, fpath in found_cases:
                broken_cases.append((
                    f"foundation_{tag}",
                    ["--export", str(fx["export_dir"]), "--scheme", "lineage", "--seed", "42", "--foundation", str(fpath)],
                    None,
                ))

            # --- Output path is an existing directory (OSError on write_atomic) ---
            out_dir = td_path / "out_is_dir"
            out_dir.mkdir()
            broken_cases.append((
                "out_is_dir",
                ["--export", str(fx["export_dir"]), "--scheme", "lineage", "--seed", "42"],
                out_dir,
            ))

            expected_stderr_messages = {
                "export_words_extra": "export words count does not match samples",
                "export_matrix_short_matching_sha": "matrix.bin size mismatch",
                "export_matrix_one_byte_too_long": "matrix.bin size mismatch",
                "export_matrix_bit_flip": "matrix.bin sha256 mismatch",
                "export_matrix_named_pipe": "missing matrix.bin in",
                "export_zero_row_devnull_symlink": "missing matrix.bin in",
            }
            self.assertEqual(len(broken_cases), 115)
            for case_name, extra_args, out_override in broken_cases:
                with self.subTest(broken_case=case_name):
                    done = _run_expect_refused(case_name, extra_args, out_path=out_override)
                    if case_name in expected_stderr_messages:
                        self.assertIn(expected_stderr_messages[case_name], done.stderr)

            # Direct Python API loaders must also convert decode/parse/schema errors into Refuse or FeatureError at load time.
            clean_export = CMP.ExportDataset(fx["export_dir"])
            with self.assertRaisesRegex(CMP.Refuse, "not valid UTF-8"):
                CMP.ExportDataset(td_path / "exp_non_utf8")
            with self.assertRaisesRegex(CMP.Refuse, "not valid JSON"):
                CMP.ExportDataset(td_path / "exp_not_json")
            with self.assertRaises(FT.FeatureError):
                CMP._load_variants_manifest(td_path / "vars_iso_pos_bool.json", clean_export)
            with self.assertRaisesRegex(CMP.Refuse, "target_genes"):
                CMP._load_variants_manifest(td_path / "vars_tg_int.json", clean_export)

    def test_cli_and_export_open_matrix_bin_with_o_nonblock(self):
        """Each open of matrix.bin sets O_NONBLOCK where the platform has it, so a named pipe there cannot block the load."""
        nonblock = getattr(os, "O_NONBLOCK", 0)
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            mpath = fx["export_dir"] / "matrix.bin"
            out_path = td_path / "report_nonblock.json"
            real_open = os.open
            matrix_open_flags: list[int] = []

            def _record_open(path, flags, *args, **kwargs):
                if os.fspath(path) == os.fspath(mpath):
                    matrix_open_flags.append(flags)
                return real_open(path, flags, *args, **kwargs)

            with mock.patch.object(CMP.os, "open", side_effect=_record_open):
                with CMP.ExportDataset(fx["export_dir"]):
                    pass
                with mock.patch.object(sys, "stdout", io.StringIO()), mock.patch.object(sys, "stderr", io.StringIO()):
                    rc = CMP.main([
                        "run",
                        "--export",
                        str(fx["export_dir"]),
                        "--scheme",
                        "lineage",
                        "--seed",
                        "42",
                        "--out",
                        str(out_path),
                    ])
            self.assertEqual(rc, 0)
            self.assertEqual(len(matrix_open_flags), 2, "expected 1 open of matrix.bin per load")
            for flags in matrix_open_flags:
                self.assertEqual(flags & nonblock, nonblock, f"matrix.bin opened without O_NONBLOCK: flags={flags:#o}")

    def test_cli_and_export_say_unreadable_matrix_bin_cannot_be_read(self):
        """A matrix.bin the user cannot read is refused as cannot read, with the error's type, not as missing."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            mpath = fx["export_dir"] / "matrix.bin"
            out_path = td_path / "report_unreadable.json"
            expected = f"cannot read matrix.bin in {fx['export_dir']}: PermissionError"
            os.chmod(mpath, 0)
            # User 0 reads a file with no read permission, so for user 0 this hook makes the open fail instead.
            as_user_0 = os.geteuid() == 0
            real_open = os.open

            def _open(path, *args, **kwargs):
                if as_user_0 and os.fspath(path) == os.fspath(mpath):
                    raise PermissionError(f"no read permission: {path}")
                return real_open(path, *args, **kwargs)

            with mock.patch.object(CMP.os, "open", side_effect=_open):
                with self.assertRaises(CMP.Refuse) as caught:
                    CMP.ExportDataset(fx["export_dir"])
                err_buf = io.StringIO()
                with mock.patch.object(sys, "stderr", err_buf), mock.patch.object(sys, "stdout", io.StringIO()) as out_buf:
                    rc = CMP.main([
                        "run",
                        "--export",
                        str(fx["export_dir"]),
                        "--scheme",
                        "lineage",
                        "--seed",
                        "42",
                        "--out",
                        str(out_path),
                    ])
            self.assertEqual(str(caught.exception), expected)
            self.assertEqual(rc, 1)
            self.assertEqual(err_buf.getvalue(), f"compare.py: refused: {expected}\n")
            self.assertEqual(out_buf.getvalue(), "")
            self.assertFalse(out_path.exists())

    def _assert_matrix_bin_refused(self, export_dir: Path, out_path: Path, expected: str) -> None:
        """ExportDataset and main() each refuse the export with exactly `expected`; main() exits 1 with no stdout and no report."""
        with self.assertRaises(CMP.Refuse) as caught:
            CMP.ExportDataset(export_dir)
        self.assertEqual(str(caught.exception), expected)
        err_buf = io.StringIO()
        with mock.patch.object(sys, "stderr", err_buf), mock.patch.object(sys, "stdout", io.StringIO()) as out_buf:
            rc = CMP.main([
                "run",
                "--export",
                str(export_dir),
                "--scheme",
                "lineage",
                "--seed",
                "42",
                "--out",
                str(out_path),
            ])
        self.assertEqual(rc, 1)
        self.assertEqual(err_buf.getvalue(), f"compare.py: refused: {expected}\n")
        self.assertEqual(out_buf.getvalue(), "")
        self.assertFalse(out_path.exists())

    def test_cli_and_export_say_matrix_bin_that_is_there_but_will_not_open_cannot_be_read(self):
        """A matrix.bin link to itself, through a regular file or to a 300-letter name, a node open refuses, or a file another process holds a write lease on, is refused as cannot read, with the error's type."""
        # The kernel refuses each open in this test for any user, user 0 included, so no hook stands in for the error.
        cases = (
            ("link_loop", "matrix.bin", "OSError"),
            ("link_through_file", "dataset.json/matrix.bin", "NotADirectoryError"),
            ("link_to_long_name", "n" * 300, "OSError"),
            ("mknod_node", None, "OSError"),
        )
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            for case_name, link_target, error_type in cases:
                with self.subTest(case=case_name):
                    fx = build_synthetic_dataset(td_path / case_name)
                    mpath = fx["export_dir"] / "matrix.bin"
                    mpath.unlink()
                    if link_target is None:
                        # File type 0o140000 makes a node that any open refuses with ENXIO, errno 6.
                        os.mknod(mpath, 0o140000 | 0o600)
                    else:
                        os.symlink(link_target, mpath)
                    self._assert_matrix_bin_refused(
                        fx["export_dir"],
                        td_path / f"report_{case_name}.json",
                        f"cannot read matrix.bin in {fx['export_dir']}: {error_type}",
                    )
            with self.subTest(case="write_lease"):
                fx = build_synthetic_dataset(td_path / "write_lease")
                mpath = fx["export_dir"] / "matrix.bin"
                # A child holds a write lease on matrix.bin through both opens, so each O_NONBLOCK open fails at once
                # with EAGAIN, errno 11. The kernel signals the child at the first open, and the child ignores the signal.
                holder_code = (
                    "import fcntl, os, signal, sys\n"
                    "signal.signal(signal.SIGIO, signal.SIG_IGN)\n"
                    "f = open(sys.argv[1], 'r+b')\n"
                    "fcntl.fcntl(f.fileno(), fcntl.F_SETLEASE, fcntl.F_WRLCK)\n"
                    "os.write(1, b'held')\n"
                    "os.read(0, 1)\n"
                )
                ready_r, ready_w = os.pipe()
                release_r, release_w = os.pipe()
                holder = subprocess.Popen(
                    [sys.executable, "-I", "-c", holder_code, str(mpath)], stdin=release_r, stdout=ready_w
                )
                os.close(ready_w)
                try:
                    # A child that stalls before it writes held is killed after 15 s. Its end of the pipe closes, the
                    # read returns no bytes, and the case fails instead of hanging.
                    stall_limit = threading.Timer(15, holder.kill)
                    stall_limit.start()
                    try:
                        held = os.read(ready_r, 4)
                    finally:
                        stall_limit.cancel()
                        stall_limit.join()
                    self.assertEqual(held, b"held")
                    self._assert_matrix_bin_refused(
                        fx["export_dir"],
                        td_path / "report_write_lease.json",
                        f"cannot read matrix.bin in {fx['export_dir']}: BlockingIOError",
                    )
                finally:
                    # 1 byte tells the child to let go. The test still holds the read end, so the write cannot fail.
                    os.write(release_w, b"x")
                    for fd in (ready_r, release_r, release_w):
                        os.close(fd)
                    try:
                        self.assertEqual(holder.wait(timeout=15), 0)
                    finally:
                        holder.kill()
                        holder.wait()

    def test_cli_and_export_say_absent_matrix_bin_or_link_to_nothing_is_missing(self):
        """A matrix.bin that is not there, or a link to a file that is not there, is refused as missing."""
        cases = (
            ("absent", None),
            ("link_to_nothing", "no_such_matrix.bin"),
        )
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            for case_name, link_target in cases:
                with self.subTest(case=case_name):
                    fx = build_synthetic_dataset(td_path / case_name)
                    mpath = fx["export_dir"] / "matrix.bin"
                    mpath.unlink()
                    if link_target is not None:
                        os.symlink(link_target, mpath)
                    self._assert_matrix_bin_refused(
                        fx["export_dir"],
                        td_path / f"report_{case_name}.json",
                        f"missing matrix.bin in {fx['export_dir']}",
                    )

    def test_cli_and_loaders_refuse_huge_int_and_deep_nesting_without_traceback(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_matrix = (fx["export_dir"] / "matrix.bin").read_bytes()

            huge_int_bytes = ("9" * 5000).encode("utf-8")
            huge_int_obj_bytes = ('{"n": ' + ("9" * 5000) + "}").encode("utf-8")
            deep_brackets_bytes = (("[" * 100_000) + ("]" * 100_000)).encode("utf-8")
            payloads = (
                ("huge_int_top", huge_int_bytes, "9" * 50),
                ("huge_int_obj", huge_int_obj_bytes, "9" * 50),
                ("deep_brackets", deep_brackets_bytes, "[" * 50),
            )

            # Direct Python JSON loader (_read_json_object / ExportDataset) must raise Refuse (not ValueError/RecursionError).
            for plabel, pbytes, forbidden_echo in payloads:
                edir = td_path / f"exp_{plabel}"
                edir.mkdir()
                (edir / "matrix.bin").write_bytes(base_matrix)
                (edir / "dataset.json").write_bytes(pbytes)
                with self.subTest(direct_export=plabel):
                    with self.assertRaises(CMP.Refuse) as ctx:
                        CMP.ExportDataset(edir)
                    self.assertNotIn(forbidden_echo, str(ctx.exception))

            # CLI compare.py run across dataset, fold-file, variants, and foundation JSON inputs.
            cli_cases: list[tuple[str, list[str], str]] = []
            for plabel, pbytes, forbidden_echo in payloads:
                edir = td_path / f"exp_{plabel}"
                cli_cases.append((
                    f"export_{plabel}",
                    ["--export", str(edir), "--scheme", "lineage", "--seed", "42"],
                    forbidden_echo,
                ))
                ff_path = td_path / f"fold_{plabel}.json"
                ff_path.write_bytes(pbytes)
                cli_cases.append((
                    f"fold_{plabel}",
                    ["--export", str(fx["export_dir"]), "--scheme", "study-whole", "--seed", "42", "--fold-file", str(ff_path)],
                    forbidden_echo,
                ))
                var_path = td_path / f"vars_{plabel}.json"
                var_path.write_bytes(pbytes)
                cli_cases.append((
                    f"variants_{plabel}",
                    ["--export", str(fx["export_dir"]), "--scheme", "lineage", "--seed", "42", "--variants", str(var_path)],
                    forbidden_echo,
                ))
                fnd_path = td_path / f"found_{plabel}.json"
                fnd_path.write_bytes(pbytes)
                cli_cases.append((
                    f"foundation_{plabel}",
                    ["--export", str(fx["export_dir"]), "--scheme", "lineage", "--seed", "42", "--foundation", str(fnd_path)],
                    forbidden_echo,
                ))

            # Also test 5,000-digit integer embedded inside foundation exposure_audit JSON.
            audit_huge_path = td_path / "found_audit_huge_int.json"
            raw_found = json.dumps(fx["foundation_doc"])
            audit_huge_path.write_text(
                raw_found.replace('"checked_at_utc": "unverified"', '"checked_at_utc": ' + ("9" * 5000)),
                encoding="utf-8",
            )
            cli_cases.append((
                "foundation_audit_huge_int",
                ["--export", str(fx["export_dir"]), "--scheme", "lineage", "--seed", "42", "--foundation", str(audit_huge_path)],
                "9" * 50,
            ))

            for case_name, extra_args, forbidden_echo in cli_cases:
                with self.subTest(cli_case=case_name):
                    out_path = td_path / f"out_{case_name}.json"
                    done = subprocess.run(
                        [sys.executable, "-I", "-B", str(script), "run", *extra_args, "--out", str(out_path)],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1, f"{case_name}: stderr={done.stderr!r}")
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertNotIn("Traceback", done.stdout)
                    self.assertNotIn(forbidden_echo, done.stderr)
                    self.assertNotIn(forbidden_echo, done.stdout)
                    self.assertTrue(
                        done.stderr.startswith("compare.py: refused: "),
                        f"{case_name}: unexpected stderr={done.stderr!r}",
                    )
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_path.exists())

            # JSON parse boundary in _read_json_object converts ValueError/RecursionError into Refuse without echoing raw text.
            for exc_cls in (ValueError, RecursionError):
                with self.subTest(parse_boundary=exc_cls.__name__):
                    err_chunks: list[str] = []

                    class _ErrSink:
                        def write(self, s: str) -> int:
                            err_chunks.append(s)
                            return len(s)

                    with mock.patch.object(CMP.json, "loads", side_effect=exc_cls("sentinel-raw-parse-err")):
                        with mock.patch.object(sys, "stderr", _ErrSink()):
                            rc = CMP.main([
                                "run",
                                "--export",
                                str(fx["export_dir"]),
                                "--scheme",
                                "lineage",
                                "--seed",
                                "42",
                                "--out",
                                str(td_path / "guard_out.json"),
                            ])
                    self.assertEqual(rc, 1)
                    err_text = "".join(err_chunks)
                    self.assertTrue(err_text.startswith("compare.py: refused: "))
                    self.assertNotIn("sentinel-raw-parse-err", err_text)
                    self.assertNotIn("Traceback", err_text)

    def test_refusal_messages_omit_raw_duplicates_and_metadata_values(self):
        script = SCRIPTS_DIR / "compare.py"
        sentinel = "sentinel-unredacted-compare-probe"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_matrix = (fx["export_dir"] / "matrix.bin").read_bytes()

            # Direct _validate_duplicates reports group/entry indices and counts only, never the bad entry value.
            with self.assertRaises(CMP.Refuse) as ctx_dup:
                CMP._validate_duplicates([[0, sentinel]], len(fx["samples"]))
            msg_dup = str(ctx_dup.exception)
            self.assertIn("group 0 of 1", msg_dup)
            self.assertIn("entry 1 of 2", msg_dup)
            self.assertNotIn(sentinel, msg_dup)

            # Export dataset.json containing sentinel in duplicates -> CLI refusal must not echo sentinel.
            dup_dir = td_path / "exp_dup_sentinel"
            dup_dir.mkdir()
            (dup_dir / "matrix.bin").write_bytes(base_matrix)
            dup_meta = copy.deepcopy(base_meta)
            dup_meta["duplicates"] = [[0, sentinel]]
            (dup_dir / "dataset.json").write_text(json.dumps(dup_meta), encoding="utf-8")

            with self.assertRaises(CMP.Refuse) as ctx_exp_dup:
                CMP.ExportDataset(dup_dir)
            self.assertNotIn(sentinel, str(ctx_exp_dup.exception))

            out_dup = td_path / "out_dup_sentinel.json"
            done_dup = subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-B",
                    str(script),
                    "run",
                    "--export",
                    str(dup_dir),
                    "--scheme",
                    "lineage",
                    "--seed",
                    "42",
                    "--out",
                    str(out_dup),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done_dup.returncode, 1)
            self.assertEqual(done_dup.stdout, "")
            self.assertNotIn("Traceback", done_dup.stderr)
            self.assertNotIn(sentinel, done_dup.stderr)
            self.assertNotIn(sentinel, done_dup.stdout)
            self.assertIn("group 0 of 1", done_dup.stderr)
            self.assertIn("entry 1 of 2", done_dup.stderr)
            self.assertEqual(len(done_dup.stderr.strip().splitlines()), 1)
            self.assertFalse(out_dup.exists())

            # Foundation manifest with invalid checked_at_utc sentinel run via compare.py CLI omits sentinel.
            bad_fdoc = copy.deepcopy(fx["foundation_doc"])
            bad_fdoc["exposure_audit"]["audit_evidence"]["checked_at_utc"] = sentinel
            bad_fpath = td_path / "found_ts_sentinel.json"
            bad_fpath.write_text(json.dumps(bad_fdoc), encoding="utf-8")
            done_f = subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-B",
                    str(script),
                    "run",
                    "--export",
                    str(fx["export_dir"]),
                    "--scheme",
                    "lineage",
                    "--seed",
                    "42",
                    "--foundation",
                    str(bad_fpath),
                    "--out",
                    str(td_path / "out_found_ts_sentinel.json"),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done_f.returncode, 1)
            self.assertEqual(done_f.stdout, "")
            self.assertNotIn("Traceback", done_f.stderr)
            self.assertNotIn(sentinel, done_f.stderr)
            self.assertNotIn(sentinel, done_f.stdout)
            self.assertEqual(len(done_f.stderr.strip().splitlines()), 1)

            # Other export/fold refusal paths omit raw file values.
            rev_dir = td_path / "exp_rev_sentinel"
            rev_dir.mkdir()
            (rev_dir / "matrix.bin").write_bytes(base_matrix)
            rev_meta = copy.deepcopy(base_meta)
            rev_meta["evaluation_revision"] = sentinel
            (rev_dir / "dataset.json").write_text(json.dumps(rev_meta), encoding="utf-8")
            with self.assertRaises(CMP.Refuse) as ctx_rev:
                CMP.ExportDataset(rev_dir)
            self.assertNotIn(sentinel, str(ctx_rev.exception))

            unavail_dir = td_path / "exp_unavail_sentinel"
            unavail_dir.mkdir()
            (unavail_dir / "matrix.bin").write_bytes(base_matrix)
            unavail_meta = copy.deepcopy(base_meta)
            unavail_meta["splits"][0]["plan"]["unavailable_reason"] = sentinel
            unavail_meta["splits"][0]["plan"]["sha256"] = CMP.canonical_plan_sha256(unavail_meta["splits"][0]["plan"])
            (unavail_dir / "dataset.json").write_text(json.dumps(unavail_meta), encoding="utf-8")
            unavail_exp = CMP.ExportDataset(unavail_dir)
            with self.assertRaises(CMP.Refuse) as ctx_unavail:
                CMP.load_folds(unavail_exp, "lineage", 42)
            self.assertNotIn(sentinel, str(ctx_unavail.exception))

            bad_fold = copy.deepcopy(fx["fold_doc"])
            bad_fold["scheme"] = sentinel
            bad_fold_path = td_path / "fold_scheme_sentinel.json"
            bad_fold_path.write_text(json.dumps(bad_fold), encoding="utf-8")
            clean_export = CMP.ExportDataset(fx["export_dir"])
            with self.assertRaises(CMP.Refuse) as ctx_ff:
                CMP.load_folds(clean_export, "study-whole", 42, fold_file=bad_fold_path)
            self.assertNotIn(sentinel, str(ctx_ff.exception))

    def test_main_propagates_internal_fit_value_error_instead_of_refusing(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            out_path = td_path / "fit_bug_out.json"
            err_chunks: list[str] = []

            class _ErrSink:
                def write(self, s: str) -> int:
                    err_chunks.append(s)
                    return len(s)

            with mock.patch.object(CMP, "fit_l2_logistic", side_effect=ValueError("synthetic fit bug")):
                with mock.patch.object(sys, "stderr", _ErrSink()):
                    with self.assertRaisesRegex(ValueError, "synthetic fit bug"):
                        CMP.main([
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--out",
                            str(out_path),
                        ])

            self.assertEqual("".join(err_chunks), "")
            self.assertFalse(out_path.exists())

    def test_cli_refuses_forged_huge_npy_wrong_shape_truncated_and_trailing_bytes(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            arr = np.asarray(fx["foundation_doc"]["values"], dtype=np.float64)
            n_rows, n_cols = arr.shape

            def _craft_npy(header_text: str, payload: bytes) -> bytes:
                hdr_raw = header_text.encode("latin1")
                pad = (64 - ((10 + len(hdr_raw) + 1) % 64)) % 64
                hdr_padded = hdr_raw + (b" " * pad) + b"\n"
                return b"\x93NUMPY\x01\x00" + len(hdr_padded).to_bytes(2, "little") + hdr_padded + payload

            def _save_npy(data: np.ndarray) -> bytes:
                buf = io.BytesIO()
                np.save(buf, data)
                return buf.getvalue()

            def _write_manifest(tag: str, raw_npy: bytes, *, extra_sample: bool = False) -> Path:
                npy_name = f"cli_{tag}.npy"
                (td_path / npy_name).write_bytes(raw_npy)
                doc = copy.deepcopy(fx["foundation_doc"])
                del doc["values"]
                if extra_sample:
                    doc["samples"].append(synthetic_sample_ids(1, seed=9922)[0])
                doc["values_npy"] = npy_name
                doc["values_sha256"] = hashlib.sha256(raw_npy).hexdigest()
                mpath = td_path / f"manifest_{tag}.json"
                mpath.write_text(json.dumps(doc), encoding="utf-8")
                return mpath

            valid_bytes = _save_npy(arr)
            cli_npy_cases = (
                (
                    "forged_over_20gib",
                    _write_manifest(
                        "forged_over_20gib",
                        _craft_npy(
                            "{'descr': '<f4', 'fortran_order': False, 'shape': (100000, 60000), }",
                            b"\x00" * 16,
                        ),
                    ),
                ),
                ("wrong_rows", _write_manifest("wrong_rows", _save_npy(np.zeros((n_rows + 1, n_cols), dtype=np.float64)))),
                ("wrong_cols", _write_manifest("wrong_cols", _save_npy(np.zeros((n_rows, n_cols + 1), dtype=np.float64)))),
                ("one_dimensional", _write_manifest("one_dimensional", _save_npy(np.zeros((n_rows * n_cols,), dtype=np.float64)))),
                ("three_dimensional", _write_manifest("three_dimensional", _save_npy(np.zeros((n_rows, n_cols, 1), dtype=np.float64)))),
                (
                    "extra_sample_export_mismatch",
                    _write_manifest(
                        "extra_sample_export_mismatch",
                        _save_npy(np.zeros((n_rows + 1, n_cols), dtype=np.float64)),
                        extra_sample=True,
                    ),
                ),
                ("truncated_payload", _write_manifest("truncated_payload", valid_bytes[:-16])),
                ("extra_trailing_bytes", _write_manifest("extra_trailing_bytes", valid_bytes + (b"\x00" * 8))),
                ("unsupported_version", _write_manifest("unsupported_version", b"\x93NUMPY\x04\x00" + b"\x00" * 16)),
                ("corrupt_header", _write_manifest("corrupt_header", _craft_npy("{corrupt header", b"\x00" * 16))),
            )

            for tag, mpath in cli_npy_cases:
                with self.subTest(cli_npy_case=tag):
                    out_path = td_path / f"out_npy_{tag}.json"
                    done = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            str(script),
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--foundation",
                            str(mpath),
                            "--out",
                            str(out_path),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1, f"{tag}: stderr={done.stderr!r}")
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertNotIn("MemoryError", done.stderr)
                    self.assertTrue(
                        done.stderr.startswith("compare.py: refused: "),
                        f"{tag}: unexpected stderr={done.stderr!r}",
                    )
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_path.exists())

    def test_surrogate_strings_refused_at_load_on_lineage_and_study_whole(self):
        script = SCRIPTS_DIR / "compare.py"
        surrogate = "\ud800"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_matrix = (fx["export_dir"] / "matrix.bin").read_bytes()
            base_fold = json.loads(fx["fold_file"].read_text(encoding="utf-8"))

            def _make_surrogate_case(tag: str, meta_mutator, fold_mutator=None) -> tuple[Path, Path]:
                edir = td_path / f"sur_exp_{tag}"
                edir.mkdir()
                (edir / "matrix.bin").write_bytes(base_matrix)
                m = copy.deepcopy(base_meta)
                meta_mutator(m)
                (edir / "dataset.json").write_text(json.dumps(m, ensure_ascii=True), encoding="utf-8")
                fdoc = copy.deepcopy(base_fold)
                if fold_mutator is not None:
                    fold_mutator(fdoc)
                fpath = td_path / f"sur_fold_{tag}.json"
                fpath.write_text(json.dumps(fdoc, ensure_ascii=True), encoding="utf-8")
                return edir, fpath

            export_surrogate_cases = (
                (
                    "export_id",
                    lambda m: m.__setitem__("id", f"syn_{surrogate}_ds"),
                    lambda f: f.__setitem__("dataset", f"syn_{surrogate}_ds"),
                ),
                (
                    "sample_zero",
                    lambda m: m["samples"].__setitem__(0, f"syn_{surrogate}_iso"),
                    lambda f: f["test"][0].__setitem__(0, f"syn_{surrogate}_iso"),
                ),
                (
                    "input_fingerprint",
                    lambda m: m.__setitem__("input_fingerprint", f"fp_{surrogate}_hex"),
                    None,
                ),
                (
                    "dataset_field",
                    lambda m: m.__setitem__("dataset", f"syn_{surrogate}_meta"),
                    None,
                ),
            )
            for tag, meta_mut, fold_mut in export_surrogate_cases:
                edir, fpath = _make_surrogate_case(tag, meta_mut, fold_mut)
                with self.subTest(direct_export=tag):
                    with self.assertRaisesRegex(CMP.Refuse, "not valid UTF-8"):
                        CMP.ExportDataset(edir)
                for scheme, fold_args in (
                    ("lineage", []),
                    ("study-whole", ["--fold-file", str(fpath)]),
                ):
                    with self.subTest(cli_case=tag, scheme=scheme):
                        out_path = td_path / f"out_sur_{tag}_{scheme}.json"
                        done = subprocess.run(
                            [
                                sys.executable,
                                "-I",
                                "-B",
                                "-W",
                                "error",
                                str(script),
                                "run",
                                "--export",
                                str(edir),
                                "--scheme",
                                scheme,
                                "--seed",
                                "42",
                                *fold_args,
                                "--out",
                                str(out_path),
                            ],
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(done.returncode, 1, f"{tag}/{scheme}: stderr={done.stderr!r}")
                        self.assertEqual(done.stdout, "")
                        self.assertNotIn("Traceback", done.stderr)
                        self.assertNotIn("UnicodeEncodeError", done.stderr)
                        self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                        self.assertIn("not valid UTF-8", done.stderr)
                        self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                        self.assertFalse(out_path.exists())

            # Clean export with lone surrogate in fold-file sample IDs (test, train, unused) and in scheme.
            clean_export = CMP.ExportDataset(fx["export_dir"])
            with self.assertRaisesRegex(CMP.Refuse, "not valid UTF-8"):
                CMP.load_folds(clean_export, f"lineage{surrogate}", 42)

            for ftag, fmut in (
                ("test_sample", lambda f: f["test"][0].__setitem__(0, f"syn_{surrogate}_fold")),
                ("train_sample", lambda f: f.__setitem__("train", [f"syn_{surrogate}_train"])),
                ("unused_sample", lambda f: f.__setitem__("unused", [f"syn_{surrogate}_unused"])),
            ):
                fdoc = copy.deepcopy(base_fold)
                fmut(fdoc)
                fpath = td_path / f"sur_only_fold_{ftag}.json"
                fpath.write_text(json.dumps(fdoc, ensure_ascii=True), encoding="utf-8")
                with self.subTest(fold_surrogate=ftag):
                    with self.assertRaisesRegex(CMP.Refuse, "not valid UTF-8"):
                        CMP.load_folds(clean_export, "study-whole", 42, fold_file=fpath)
                    out_path = td_path / f"out_sur_fold_{ftag}.json"
                    done = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            "-W",
                            "error",
                            str(script),
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "study-whole",
                            "--seed",
                            "42",
                            "--fold-file",
                            str(fpath),
                            "--out",
                            str(out_path),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1)
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                    self.assertIn("not valid UTF-8", done.stderr)
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_path.exists())

    def test_export_id_and_input_fingerprint_genome_shape_refused_before_any_fit(self):
        script = SCRIPTS_DIR / "compare.py"
        gids = synthetic_genome_shape_ids(2, seed=777)
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_matrix = (fx["export_dir"] / "matrix.bin").read_bytes()

            non_ascii_ver = chr(0x0662) + "." + chr(0x0660)
            cases = (
                ("export_id_ascii", "id", f"cohort_{gids[0]}", gids[0]),
                ("fingerprint_ascii", "input_fingerprint", f"fp_{gids[1]}", gids[1]),
                ("export_id_non_ascii_digits", "id", f"cohort_{non_ascii_ver}", non_ascii_ver),
                ("fingerprint_non_ascii_digits", "input_fingerprint", f"fp_{non_ascii_ver}", non_ascii_ver),
            )
            for tag, field, bad_val, forbidden_echo in cases:
                edir = td_path / f"shape_exp_{tag}"
                edir.mkdir()
                (edir / "matrix.bin").write_bytes(base_matrix)
                meta = copy.deepcopy(base_meta)
                meta[field] = bad_val
                (edir / "dataset.json").write_text(json.dumps(meta), encoding="utf-8")

                with self.subTest(case=tag):
                    with self.assertRaisesRegex(CMP.Refuse, "genome-ID shape") as ctx:
                        CMP.ExportDataset(edir)
                    self.assertNotIn(forbidden_echo, str(ctx.exception))

                    out_path = td_path / f"out_shape_{tag}.json"
                    err_chunks: list[str] = []

                    class _ErrSink:
                        def write(self, s: str) -> int:
                            err_chunks.append(s)
                            return len(s)

                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with mock.patch.object(sys, "stderr", _ErrSink()):
                            rc = CMP.main([
                                "run",
                                "--export",
                                str(edir),
                                "--scheme",
                                "lineage",
                                "--seed",
                                "42",
                                "--out",
                                str(out_path),
                            ])
                    self.assertEqual(rc, 1)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertFalse(out_path.exists())
                    err_text = "".join(err_chunks)
                    self.assertTrue(err_text.startswith("compare.py: refused: "))
                    self.assertIn("genome-ID shape", err_text)
                    self.assertNotIn(forbidden_echo, err_text)
                    self.assertNotIn("Traceback", err_text)

                    cli_out = td_path / f"cli_shape_{tag}.json"
                    done = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            "-W",
                            "error",
                            str(script),
                            "run",
                            "--export",
                            str(edir),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--out",
                            str(cli_out),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1)
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertNotIn(forbidden_echo, done.stderr)
                    self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(cli_out.exists())

    def test_cli_refuses_scaling_overflow_with_and_without_pca_under_w_error(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            overflow_doc = copy.deepcopy(fx["foundation_doc"])
            n_rows = len(overflow_doc["samples"])
            n_cols = len(overflow_doc["feature_names"])
            overflow_doc["values"] = [
                [(-1e308 if (r + c) % 2 == 0 else 1e308) for c in range(n_cols)]
                for r in range(n_rows)
            ]
            f_path = td_path / "found_overflow.json"
            f_path.write_text(json.dumps(overflow_doc), encoding="utf-8")

            for label, pca_args in (("with_pca", ["--pca-components", "2"]), ("without_pca", [])):
                with self.subTest(mode=label):
                    out_path = td_path / f"out_overflow_{label}.json"
                    done = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            "-W",
                            "error",
                            str(script),
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--foundation",
                            str(f_path),
                            *pca_args,
                            "--out",
                            str(out_path),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1, f"{label}: stderr={done.stderr!r}")
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertNotIn("RuntimeWarning", done.stderr)
                    self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                    self.assertIn("non-finite during scaling", done.stderr)
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_path.exists())

    def test_cli_refuses_values_npy_digest_mismatch_redacted_and_timedelta_dtype(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            arr = np.asarray(fx["foundation_doc"]["values"], dtype=np.float64)
            n_rows, n_cols = arr.shape

            # Case 1: values_npy digest mismatch must echo neither expected nor actual sha256.
            npy_path = td_path / "emb_valid.npy"
            np.save(npy_path, arr)
            actual_sha = hashlib.sha256(npy_path.read_bytes()).hexdigest()
            expected_sha = hashlib.sha256(b"wrong-expected-digest").hexdigest()
            self.assertNotEqual(actual_sha, expected_sha)

            m_mismatch = copy.deepcopy(fx["foundation_doc"])
            del m_mismatch["values"]
            m_mismatch["values_npy"] = npy_path.name
            m_mismatch["values_sha256"] = expected_sha
            m_mismatch_path = td_path / "found_sha_mismatch.json"
            m_mismatch_path.write_text(json.dumps(m_mismatch), encoding="utf-8")

            out_sha = td_path / "out_sha_mismatch.json"
            done_sha = subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-B",
                    "-W",
                    "error",
                    str(script),
                    "run",
                    "--export",
                    str(fx["export_dir"]),
                    "--scheme",
                    "lineage",
                    "--seed",
                    "42",
                    "--foundation",
                    str(m_mismatch_path),
                    "--out",
                    str(out_sha),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done_sha.returncode, 1)
            self.assertEqual(done_sha.stdout, "")
            self.assertNotIn("Traceback", done_sha.stderr)
            self.assertTrue(done_sha.stderr.startswith("compare.py: refused: "))
            self.assertIn("sha256 mismatch", done_sha.stderr)
            self.assertNotIn(expected_sha, done_sha.stderr)
            self.assertNotIn(actual_sha, done_sha.stderr)
            self.assertEqual(len(done_sha.stderr.strip().splitlines()), 1)
            self.assertFalse(out_sha.exists())

            # Case 2: timedelta64 and datetime64 .npy arrays with matching sha256 must refuse cleanly.
            for dtag, np_dtype in (
                ("timedelta64", np.dtype("timedelta64[ns]")),
                ("datetime64", np.dtype("datetime64[ns]")),
            ):
                with self.subTest(dtype=dtag):
                    dt_path = td_path / f"emb_{dtag}.npy"
                    np.save(dt_path, np.zeros((n_rows, n_cols), dtype=np_dtype))
                    m_dt = copy.deepcopy(fx["foundation_doc"])
                    del m_dt["values"]
                    m_dt["values_npy"] = dt_path.name
                    m_dt["values_sha256"] = hashlib.sha256(dt_path.read_bytes()).hexdigest()
                    m_dt_path = td_path / f"found_{dtag}.json"
                    m_dt_path.write_text(json.dumps(m_dt), encoding="utf-8")
                    out_dt = td_path / f"out_{dtag}.json"
                    done_dt = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            "-W",
                            "error",
                            str(script),
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--foundation",
                            str(m_dt_path),
                            "--out",
                            str(out_dt),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done_dt.returncode, 1)
                    self.assertEqual(done_dt.stdout, "")
                    self.assertNotIn("Traceback", done_dt.stderr)
                    self.assertTrue(done_dt.stderr.startswith("compare.py: refused: "))
                    self.assertIn("dtype must be numeric", done_dt.stderr)
                    self.assertEqual(len(done_dt.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_dt.exists())

    def test_cli_and_predict_refuse_linear_score_overflow_under_w_error(self):
        # Direct predict_l2_logistic refusal on positive/negative/intercept overflow and inf-inf NaN.
        direct_cases = (
            ("pos_matmul", np.array([[1.79e308]], dtype=np.float64), np.array([2.0], dtype=np.float64), 0.0),
            ("neg_matmul", np.array([[1.79e308]], dtype=np.float64), np.array([-2.0], dtype=np.float64), 0.0),
            ("intercept_add", np.array([[1.79e308]], dtype=np.float64), np.array([1.0], dtype=np.float64), 1.79e308),
            (
                "inf_cancel_nan",
                np.array([[1.79e308, -1.79e308]], dtype=np.float64),
                np.array([2.0, 2.0], dtype=np.float64),
                0.0,
            ),
        )
        for label, X_in, coef_in, b_in in direct_cases:
            with self.subTest(direct_case=label):
                with self.assertRaisesRegex(CMP.Refuse, "non-finite") as ctx:
                    CMP.predict_l2_logistic(X_in, coef_in, b_in)
                self.assertEqual(len(str(ctx.exception).splitlines()), 1)

        # CLI run on a single made-up 1.79e308 cell with no PCA and with PCA under both -s -P and -I with -W error.
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            overflow_doc = copy.deepcopy(fx["foundation_doc"])
            overflow_doc["values"][0][0] = 1.79e308
            f_path = td_path / "found_single_cell_overflow.json"
            f_path.write_text(json.dumps(overflow_doc), encoding="utf-8")

            for flag_label, py_flags in (
                ("site_safe", ["-s", "-P", "-B", "-W", "error"]),
                ("isolated", ["-I", "-B", "-W", "error"]),
            ):
                for pca_label, pca_args in (("without_pca", []), ("with_pca", ["--pca-components", "2"])):
                    with self.subTest(flags=flag_label, mode=pca_label):
                        out_path = td_path / f"out_pred_overflow_{flag_label}_{pca_label}.json"
                        done = subprocess.run(
                            [
                                sys.executable,
                                *py_flags,
                                str(script),
                                "run",
                                "--export",
                                str(fx["export_dir"]),
                                "--scheme",
                                "lineage",
                                "--seed",
                                "42",
                                "--foundation",
                                str(f_path),
                                *pca_args,
                                "--out",
                                str(out_path),
                            ],
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(done.returncode, 1, f"{flag_label}/{pca_label}: stderr={done.stderr!r}")
                        self.assertEqual(done.stdout, "")
                        self.assertNotIn("Traceback", done.stderr)
                        self.assertNotIn("RuntimeWarning", done.stderr)
                        self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                        self.assertIn("linear prediction scores became non-finite", done.stderr)
                        self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                        self.assertFalse(out_path.exists())

    def test_cli_refuses_longdouble_npy_overflow_naming_float64_range_under_w_error(self):
        self.assertGreater(np.finfo(np.longdouble).max, np.longdouble("1e500"))
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_ld = np.asarray(fx["foundation_doc"]["values"], dtype=np.longdouble)

            for val_label, extreme_val in (
                ("pos_overflow", np.longdouble("1e500")),
                ("neg_overflow", -np.longdouble("1e500")),
            ):
                arr_ld = base_ld.copy()
                arr_ld[0, 0] = extreme_val
                npy_path = td_path / f"cli_ld_{val_label}.npy"
                np.save(npy_path, arr_ld)
                doc = copy.deepcopy(fx["foundation_doc"])
                del doc["values"]
                doc["values_npy"] = npy_path.name
                doc["values_sha256"] = hashlib.sha256(npy_path.read_bytes()).hexdigest()
                m_path = td_path / f"found_ld_{val_label}.json"
                m_path.write_text(json.dumps(doc), encoding="utf-8")

                for flag_label, py_flags in (
                    ("site_safe", ["-s", "-P", "-B", "-W", "error"]),
                    ("isolated", ["-I", "-B", "-W", "error"]),
                ):
                    with self.subTest(value=val_label, flags=flag_label):
                        out_path = td_path / f"out_ld_{val_label}_{flag_label}.json"
                        done = subprocess.run(
                            [
                                sys.executable,
                                *py_flags,
                                str(script),
                                "run",
                                "--export",
                                str(fx["export_dir"]),
                                "--scheme",
                                "lineage",
                                "--seed",
                                "42",
                                "--foundation",
                                str(m_path),
                                "--out",
                                str(out_path),
                            ],
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(done.returncode, 1, f"{val_label}/{flag_label}: stderr={done.stderr!r}")
                        self.assertEqual(done.stdout, "")
                        self.assertNotIn("Traceback", done.stderr)
                        self.assertNotIn("RuntimeWarning", done.stderr)
                        self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                        self.assertIn("float64 range", done.stderr)
                        self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                        self.assertFalse(out_path.exists())

    @unittest.skipIf(np.finfo(np.longdouble).nmant != 63, "requires 80-bit extended longdouble")
    def test_cli_refuses_longdouble_pseudo_nan_with_missing_values_message_under_w_error(self):
        raw = struct.pack("<QH", 0x4000000000000000, 0x7FFF) + bytes(6)
        self.assertEqual(len(raw), np.dtype(np.longdouble).itemsize)
        pseudo_nan = np.frombuffer(raw, dtype=np.longdouble)[0]

        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            arr_ld = np.asarray(fx["foundation_doc"]["values"], dtype=np.longdouble)
            arr_ld[0, 0] = pseudo_nan
            npy_path = td_path / "cli_ld_pseudo_nan.npy"
            np.save(npy_path, arr_ld)

            doc = copy.deepcopy(fx["foundation_doc"])
            del doc["values"]
            doc["values_npy"] = npy_path.name
            doc["values_sha256"] = hashlib.sha256(npy_path.read_bytes()).hexdigest()
            m_path = td_path / "found_ld_pseudo_nan.json"
            m_path.write_text(json.dumps(doc), encoding="utf-8")

            for flag_label, py_flags in (
                ("site_safe", ["-s", "-P", "-B", "-W", "error"]),
                ("isolated", ["-I", "-B", "-W", "error"]),
            ):
                with self.subTest(flags=flag_label):
                    out_path = td_path / f"out_ld_pseudo_nan_{flag_label}.json"
                    done = subprocess.run(
                        [
                            sys.executable,
                            *py_flags,
                            str(script),
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--foundation",
                            str(m_path),
                            "--out",
                            str(out_path),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1, f"{flag_label}: stderr={done.stderr!r}")
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertNotIn("RuntimeWarning", done.stderr)
                    self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                    self.assertIn(
                        "foundation manifest contains missing/NaN values with impute_missing=False",
                        done.stderr,
                    )
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_path.exists())

    def test_inner_grid_six_of_seven_failed_keeps_all_failed_flag_zero(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            _, folds, _, _ = CMP.load_folds(export, "lineage", 42)
            x_six_fail = np.where(export.y, 2.0, -2.0)[:, None]

            # Verify prerequisites directly: 6 of 7 grid points fail at max_iter=1, only 1000.0 converges.
            in_tr_first = np.flatnonzero(folds[0]["train"] & (folds[0]["inner"] != 0))
            for lam in CMP.DEFAULT_LAMBDA_GRID[:-1]:
                self.assertFalse(
                    CMP.fit_l2_logistic(x_six_fail[in_tr_first], export.y[in_tr_first], lam, max_iter=1)["converged"]
                )
            self.assertTrue(
                CMP.fit_l2_logistic(
                    x_six_fail[in_tr_first], export.y[in_tr_first], CMP.DEFAULT_LAMBDA_GRID[-1], max_iter=1
                )["converged"]
            )

            arm = CMP.ArmSpec(
                "six_of_seven_grid_fail",
                "synthetic_probe",
                lambda tr, ev, y_tr: (x_six_fail[tr], x_six_fail[ev], None),
            )
            rep, _ = CMP.compare_representations(export, "lineage", 42, [arm], max_iter=1)
            arm_rep = rep["arms"][0]
            self.assertEqual(arm_rep["inner_all_grid_failed_folds"], 0)
            for frow in arm_rep["folds"]:
                self.assertEqual(frow["inner_failed_grid_points"], 6)
                self.assertEqual(frow["inner_all_grid_failed"], 0)
                self.assertEqual(frow["picked_lambda"], 1000.0)
                self.assertEqual(frow["converged"], 1)

    def test_inner_grid_single_inner_fold_failure_rejects_point(self):
        n_tr = 24
        n_te = 12
        n_all = n_tr + n_te
        y = np.array([i % 2 == 0 for i in range(n_all)], dtype=bool)
        train_mask = np.zeros(n_all, dtype=bool)
        train_mask[:n_tr] = True
        test_mask = ~train_mask
        inner = np.full(n_all, -1, dtype=np.int64)
        for j in range(3):
            inner[j * 8 : (j + 1) * 8] = j
        fo = {"fold": 0, "train": train_mask, "test": test_mask, "inner": inner}
        tr_idx = np.flatnonzero(train_mask)
        local_pos = {int(g_i): l_i for l_i, g_i in enumerate(tr_idx)}

        for failing_inner in (0, 1, 2):
            with self.subTest(failing_inner_fold=failing_inner):
                x_fold = (np.where(inner == failing_inner, 0.2, 2.5) * np.where(y, 1.0, -1.0))[:, None]
                preds_small = np.empty(tr_idx.shape[0], dtype=np.float64)
                preds_mid = np.empty(tr_idx.shape[0], dtype=np.float64)
                for j in range(3):
                    in_tr = np.flatnonzero(train_mask & (inner != j))
                    in_va = np.flatnonzero(train_mask & (inner == j))
                    va_local = np.array([local_pos[int(g_i)] for g_i in in_va], dtype=np.int64)
                    fit_small = CMP.fit_l2_logistic(x_fold[in_tr], y[in_tr], 1e-3, max_iter=8)
                    fit_mid = CMP.fit_l2_logistic(x_fold[in_tr], y[in_tr], 10.0, max_iter=8)
                    fit_big = CMP.fit_l2_logistic(x_fold[in_tr], y[in_tr], 100.0, max_iter=8)
                    # lam=1e-3 fails ONLY on inner fold failing_inner and converges on the other two.
                    self.assertEqual(fit_small["converged"], j != failing_inner)
                    self.assertTrue(fit_mid["converged"])
                    self.assertTrue(fit_big["converged"])
                    preds_small[va_local] = CMP.predict_l2_logistic(
                        x_fold[in_va], fit_small["coef"], fit_small["intercept"]
                    )
                    preds_mid[va_local] = CMP.predict_l2_logistic(
                        x_fold[in_va], fit_mid["coef"], fit_mid["intercept"]
                    )

                # Verify lam=1e-3 would win on inner loss if its single-fold failure were ignored.
                loss_small = CMP.inner_balanced_log_loss(preds_small, y[tr_idx])
                loss_mid = CMP.inner_balanced_log_loss(preds_mid, y[tr_idx])
                self.assertLess(loss_small, loss_mid)

                arm = CMP.ArmSpec(
                    "single_inner_fail_probe",
                    "synthetic_probe",
                    lambda tr, ev, y_tr, arr=x_fold: (arr[tr], arr[ev], None),
                )
                row, _, _ = CMP._evaluate_arm_fold(
                    arm,
                    y,
                    fo,
                    3,
                    (1e-3, 10.0, 100.0),
                    CMP.DEFAULT_TOL,
                    max_iter=8,
                )
                self.assertEqual(row["inner_failed_grid_points"], 1)
                self.assertEqual(row["inner_all_grid_failed"], 0)
                self.assertEqual(row["picked_lambda"], 10.0)

    def test_export_three_space_sample_id_stops_in_one_line(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_matrix = (fx["export_dir"] / "matrix.bin").read_bytes()

            edir = td_path / "exp_three_space_sample"
            edir.mkdir()
            (edir / "matrix.bin").write_bytes(base_matrix)
            bad_meta = copy.deepcopy(base_meta)
            bad_meta["samples"][0] = "   "
            (edir / "dataset.json").write_text(json.dumps(bad_meta), encoding="utf-8")

            with self.assertRaisesRegex(CMP.Refuse, "non-empty strings") as ctx:
                CMP.ExportDataset(edir)
            self.assertEqual(len(str(ctx.exception).splitlines()), 1)

            for flag_label, py_flags in (
                ("site_safe", ["-s", "-P", "-B", "-W", "error"]),
                ("isolated", ["-I", "-B", "-W", "error"]),
            ):
                with self.subTest(flags=flag_label):
                    out_path = td_path / f"out_three_space_{flag_label}.json"
                    done = subprocess.run(
                        [
                            sys.executable,
                            *py_flags,
                            str(script),
                            "run",
                            "--export",
                            str(edir),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--out",
                            str(out_path),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1, f"{flag_label}: stderr={done.stderr!r}")
                    self.assertEqual(done.stdout, "")
                    self.assertNotIn("Traceback", done.stderr)
                    self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                    self.assertIn("non-empty strings", done.stderr)
                    self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                    self.assertFalse(out_path.exists())

    def test_fold_file_number_in_test_list_stops_in_one_line(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            clean_export = CMP.ExportDataset(fx["export_dir"])
            base_fold = json.loads(fx["fold_file"].read_text(encoding="utf-8"))

            for case_label, bad_item in (("number_in_test", 123), ("spaces_in_test", "   ")):
                bad_fold = copy.deepcopy(base_fold)
                bad_fold["test"][0][0] = bad_item
                fpath = td_path / f"fold_{case_label}.json"
                fpath.write_text(json.dumps(bad_fold), encoding="utf-8")

                with self.subTest(direct_case=case_label):
                    with self.assertRaisesRegex(CMP.Refuse, "list of non-empty strings") as ctx:
                        CMP.load_folds(clean_export, "study-whole", 42, fold_file=fpath)
                    self.assertEqual(len(str(ctx.exception).splitlines()), 1)

                for flag_label, py_flags in (
                    ("site_safe", ["-s", "-P", "-B", "-W", "error"]),
                    ("isolated", ["-I", "-B", "-W", "error"]),
                ):
                    with self.subTest(cli_case=case_label, flags=flag_label):
                        out_path = td_path / f"out_{case_label}_{flag_label}.json"
                        done = subprocess.run(
                            [
                                sys.executable,
                                *py_flags,
                                str(script),
                                "run",
                                "--export",
                                str(fx["export_dir"]),
                                "--scheme",
                                "study-whole",
                                "--seed",
                                "42",
                                "--fold-file",
                                str(fpath),
                                "--out",
                                str(out_path),
                            ],
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(done.returncode, 1, f"{case_label}/{flag_label}: stderr={done.stderr!r}")
                        self.assertEqual(done.stdout, "")
                        self.assertNotIn("Traceback", done.stderr)
                        self.assertNotIn("AttributeError", done.stderr)
                        self.assertTrue(done.stderr.startswith("compare.py: refused: "))
                        self.assertIn("list of non-empty strings", done.stderr)
                        self.assertEqual(len(done.stderr.strip().splitlines()), 1)
                        self.assertFalse(out_path.exists())

    def _build_unsorted_export(self, fx: dict, out_dir: Path) -> CMP.ExportDataset:
        """Build a valid export with reversed (unsorted) sample order on the exact same cohort."""
        orig_export = CMP.ExportDataset(fx["export_dir"])
        meta = copy.deepcopy(fx["export_meta"])
        meta["samples"] = list(reversed(meta["samples"]))
        meta["resistant"] = list(reversed(meta["resistant"]))
        meta["lineage"] = list(reversed(meta["lineage"]))
        plan = meta["splits"][0]["plan"]
        plan["outer"] = list(reversed(plan["outer"]))
        plan["inner"] = [list(reversed(row)) for row in plan["inner"]]
        plan["sha256"] = CMP.canonical_plan_sha256(plan)

        rev_dense = np.ascontiguousarray(orig_export.kmer_dense[::-1, :], dtype=np.uint8)
        mbytes = _pack_binary_matrix(rev_dense)
        meta["matrix_sha256"] = hashlib.sha256(mbytes).hexdigest()

        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "matrix.bin").write_bytes(mbytes)
        (out_dir / "dataset.json").write_text(json.dumps(meta, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        return CMP.ExportDataset(out_dir)

    def test_foundation_fold_file_only_misordered_refused_before_fit_with_zero_ids(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            unsorted_export = self._build_unsorted_export(fx, td_path / "unsorted_export")
            self.assertNotEqual(list(unsorted_export.samples), sorted(unsorted_export.samples))

            adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                fold_doc=fx["fold_doc"],
                pca_components=4,
            )
            self.assertEqual(adapter.samples, tuple(sorted(unsorted_export.samples)))
            self.assertEqual(set(adapter.samples), set(unsorted_export.samples))
            self.assertNotEqual(tuple(adapter.samples), tuple(unsorted_export.samples))

            arm_esm = CMP.make_foundation_arm(adapter)
            self.assertEqual(arm_esm.sample_order, tuple(adapter.samples))
            arm_kmer = CMP.make_kmer31_arm(unsorted_export, floor=3)
            arm_hybrid = CMP.make_concat_arm("hybrid_misordered_fold", [arm_kmer, arm_esm])

            cases = (
                ("direct_lineage", "lineage", None, [arm_esm]),
                ("direct_study", "study-whole", fx["fold_file"], [arm_esm]),
                ("second_arm_lineage", "lineage", None, [arm_kmer, arm_esm]),
                ("concat_lineage", "lineage", None, [arm_hybrid]),
            )
            for label, scheme, fold_file, arms in cases:
                with self.subTest(case=label):
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy, mock.patch.object(
                        adapter, "clone_unfitted", wraps=adapter.clone_unfitted
                    ) as clone_spy:
                        with self.assertRaisesRegex(
                            CMP.Refuse, "foundation arm sample order does not match export.samples"
                        ) as ctx:
                            CMP.compare_representations(unsorted_export, scheme, 42, arms, fold_file=fold_file)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertEqual(clone_spy.call_count, 0)
                    msg = str(ctx.exception)
                    self.assertEqual(len(msg.splitlines()), 1)
                    self.assertIsNone(CMP.GENOME_ID_SHAPE_RE.search(msg))
                    for sid in unsorted_export.samples:
                        self.assertNotIn(sid, msg)

    def test_foundation_manifest_only_misordered_refused_before_fit_with_zero_ids(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertEqual(set(adapter.samples), set(export.samples))
            self.assertNotEqual(tuple(adapter.samples), tuple(export.samples))

            arm_esm = CMP.make_foundation_arm(adapter)
            self.assertEqual(arm_esm.sample_order, tuple(adapter.samples))
            arm_kmer = CMP.make_kmer31_arm(export, floor=3)
            arm_hybrid = CMP.make_concat_arm("hybrid_misordered_manifest", [arm_kmer, arm_esm])

            cases = (
                ("direct_lineage", "lineage", None, [arm_esm]),
                ("direct_study", "study-whole", fx["fold_file"], [arm_esm]),
                ("second_arm_lineage", "lineage", None, [arm_kmer, arm_esm]),
                ("concat_lineage", "lineage", None, [arm_hybrid]),
            )
            for label, scheme, fold_file, arms in cases:
                with self.subTest(case=label):
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy, mock.patch.object(
                        adapter, "clone_unfitted", wraps=adapter.clone_unfitted
                    ) as clone_spy:
                        with self.assertRaisesRegex(
                            CMP.Refuse, "foundation arm sample order does not match export.samples"
                        ) as ctx:
                            CMP.compare_representations(export, scheme, 42, arms, fold_file=fold_file)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertEqual(clone_spy.call_count, 0)
                    msg = str(ctx.exception)
                    self.assertEqual(len(msg.splitlines()), 1)
                    self.assertIsNone(CMP.GENOME_ID_SHAPE_RE.search(msg))
                    for sid in export.samples:
                        self.assertNotIn(sid, msg)

    def test_foundation_fold_file_only_and_manifest_only_matching_export_order_match_export_loaded(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            self.assertEqual(list(export.samples), sorted(export.samples))

            src_idx = {sid: i for i, sid in enumerate(fx["foundation_doc"]["samples"])}
            ordered_manifest = copy.deepcopy(fx["foundation_doc"])
            ordered_manifest["samples"] = list(export.samples)
            ordered_manifest["values"] = [fx["foundation_doc"]["values"][src_idx[sid]] for sid in export.samples]

            ad_export = FT.FoundationScoreAdapter(
                fx["foundation_doc"], export_meta=export.meta, pca_components=4
            )
            ad_fold_only = FT.FoundationScoreAdapter(
                fx["foundation_doc"], fold_doc=fx["fold_doc"], pca_components=4
            )
            ad_manifest_only = FT.FoundationScoreAdapter(ordered_manifest, pca_components=4)

            self.assertEqual(ad_export.samples, tuple(export.samples))
            self.assertEqual(ad_fold_only.samples, tuple(export.samples))
            self.assertEqual(ad_manifest_only.samples, tuple(export.samples))

            for scheme, fold_file in (("lineage", None), ("study-whole", fx["fold_file"])):
                with self.subTest(scheme=scheme):
                    rep_exp, st_exp = CMP.compare_representations(
                        export, scheme, 42, [CMP.make_foundation_arm(ad_export)], fold_file=fold_file
                    )
                    rep_ff, st_ff = CMP.compare_representations(
                        export, scheme, 42, [CMP.make_foundation_arm(ad_fold_only)], fold_file=fold_file
                    )
                    rep_mf, st_mf = CMP.compare_representations(
                        export, scheme, 42, [CMP.make_foundation_arm(ad_manifest_only)], fold_file=fold_file
                    )
                    self.assertEqual(CMP.dump_report(rep_ff), CMP.dump_report(rep_exp))
                    self.assertEqual(CMP.dump_report(rep_mf), CMP.dump_report(rep_exp))
                    arm_name = rep_exp["arms"][0]["arm"]
                    for fold_i in range(len(st_exp[arm_name])):
                        np.testing.assert_array_equal(
                            st_ff[arm_name][fold_i]["coef"], st_exp[arm_name][fold_i]["coef"]
                        )
                        np.testing.assert_array_equal(
                            st_mf[arm_name][fold_i]["coef"], st_exp[arm_name][fold_i]["coef"]
                        )
                        self.assertEqual(
                            st_ff[arm_name][fold_i]["intercept"], st_exp[arm_name][fold_i]["intercept"]
                        )
                        self.assertEqual(
                            st_mf[arm_name][fold_i]["intercept"], st_exp[arm_name][fold_i]["intercept"]
                        )

    def test_protein_variant_arm_wrong_length_and_non_sequence_refused_before_fit(self):
        self.assertIn("export.samples", CMP.make_protein_variant_arm.__doc__ or "")
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            arm_kmer = CMP.make_kmer31_arm(export, floor=3)

            for bad_input in (None, 42, {"a": []}, "abc", b"abc", (x for x in fx["isolates_variants"])):
                with self.subTest(bad_input=type(bad_input).__name__):
                    with self.assertRaisesRegex(CMP.Refuse, "must be a sequence in export.samples order"):
                        CMP.make_protein_variant_arm(bad_input, target_genes=fx["target_genes"])

            plus_one = list(fx["isolates_variants"]) + [[]]
            minus_one = list(fx["isolates_variants"])[:-1]
            for label, bad_list in (("plus_one", plus_one), ("minus_one", minus_one)):
                arm_bad = CMP.make_protein_variant_arm(bad_list, target_genes=fx["target_genes"])
                self.assertEqual(arm_bad.expected_n_samples, len(bad_list))
                arm_hybrid = CMP.make_concat_arm(f"hybrid_bad_var_{label}", [arm_kmer, arm_bad])
                for mode, arms in (
                    ("direct", [arm_bad]),
                    ("second_arm", [arm_kmer, arm_bad]),
                    ("concat", [arm_hybrid]),
                ):
                    with self.subTest(length_case=label, mode=mode):
                        with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                            with self.assertRaisesRegex(
                                CMP.Refuse, "protein_variants arm isolate list length"
                            ) as ctx:
                                CMP.compare_representations(export, "lineage", 42, arms)
                        self.assertEqual(fit_spy.call_count, 0)
                        msg = str(ctx.exception)
                        self.assertEqual(len(msg.splitlines()), 1)
                        self.assertIsNone(CMP.GENOME_ID_SHAPE_RE.search(msg))
                        for sid in export.samples:
                            self.assertNotIn(sid, msg)

    def test_burden_arm_wrong_length_and_non_sequence_refused_before_fit(self):
        self.assertIn("export.samples", CMP.make_burden_arm.__doc__ or "")
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            arm_kmer = CMP.make_kmer31_arm(export, floor=3)

            for bad_input in (None, 42, {"a": []}, "abc", b"abc", (x for x in fx["isolates_variants"])):
                with self.subTest(bad_input=type(bad_input).__name__):
                    with self.assertRaisesRegex(CMP.Refuse, "must be a sequence in export.samples order"):
                        CMP.make_burden_arm(bad_input, target_genes=fx["target_genes"], regions=fx["regions"])

            plus_one = list(fx["isolates_variants"]) + [[]]
            minus_one = list(fx["isolates_variants"])[:-1]
            for label, bad_list in (("plus_one", plus_one), ("minus_one", minus_one)):
                arm_bad = CMP.make_burden_arm(
                    bad_list, target_genes=fx["target_genes"], regions=fx["regions"]
                )
                self.assertEqual(arm_bad.expected_n_samples, len(bad_list))
                arm_hybrid = CMP.make_concat_arm(f"hybrid_bad_burden_{label}", [arm_kmer, arm_bad])
                for mode, arms in (
                    ("direct", [arm_bad]),
                    ("second_arm", [arm_kmer, arm_bad]),
                    ("concat", [arm_hybrid]),
                ):
                    with self.subTest(length_case=label, mode=mode):
                        with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                            with self.assertRaisesRegex(
                                CMP.Refuse, "gene_burden arm isolate list length"
                            ) as ctx:
                                CMP.compare_representations(export, "lineage", 42, arms)
                        self.assertEqual(fit_spy.call_count, 0)
                        msg = str(ctx.exception)
                        self.assertEqual(len(msg.splitlines()), 1)
                        self.assertIsNone(CMP.GENOME_ID_SHAPE_RE.search(msg))
                        for sid in export.samples:
                            self.assertNotIn(sid, msg)

    def test_cli_report_bytes_match_direct_compare_representations_parity(self):
        script = SCRIPTS_DIR / "compare.py"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            for scheme, fold_file, fold_doc in (
                ("lineage", None, None),
                ("study-whole", fx["fold_file"], fx["fold_doc"]),
            ):
                with self.subTest(scheme=scheme):
                    cli_out = td_path / f"cli_parity_{scheme}.json"
                    cmd = [
                        sys.executable,
                        "-I",
                        "-B",
                        "-W",
                        "error",
                        str(script),
                        "run",
                        "--export",
                        str(fx["export_dir"]),
                        "--scheme",
                        scheme,
                        "--seed",
                        "42",
                        "--variants",
                        str(fx["variants_file"]),
                        "--foundation",
                        str(fx["foundation_file"]),
                        "--pca-components",
                        "4",
                        "--out",
                        str(cli_out),
                    ]
                    if fold_file is not None:
                        cmd.extend(["--fold-file", str(fold_file)])
                    done = subprocess.run(cmd, capture_output=True, text=True, check=False)
                    self.assertEqual(done.returncode, 0, done.stderr)

                    _, _, floor, _ = CMP.load_folds(export, scheme, 42, fold_file=fold_file)
                    arms = [
                        CMP.make_kmer31_arm(export, floor=floor),
                        CMP.make_protein_variant_arm(fx["isolates_variants"], target_genes=fx["target_genes"]),
                        CMP.make_burden_arm(
                            fx["isolates_variants"],
                            target_genes=fx["target_genes"],
                            regions=fx["regions"],
                        ),
                        CMP.make_foundation_arm(
                            FT.FoundationScoreAdapter(
                                fx["foundation_file"],
                                export_meta=export.meta,
                                fold_doc=fold_doc,
                                pca_components=4,
                            )
                        ),
                    ]
                    direct_report, _ = CMP.compare_representations(
                        export, scheme, 42, arms, fold_file=fold_file
                    )
                    self.assertEqual(cli_out.read_bytes(), CMP.dump_report(direct_report).encode("utf-8"))

    def _assert_zero_id_single_line(self, msg: str, forbidden_ids) -> None:
        self.assertEqual(len(msg.splitlines()), 1)
        self.assertIsNone(CMP.GENOME_ID_SHAPE_RE.search(msg))
        for sid in forbidden_ids:
            self.assertNotIn(sid, msg)

    def _make_counting_dummy_build(self, counter: list[int]):
        def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
            del y_train
            counter[0] += 1
            X_tr = np.zeros((train_idx.shape[0], 2), dtype=np.float64)
            X_ev = np.zeros((eval_idx.shape[0], 2), dtype=np.float64)
            X_tr[:, 0] = (train_idx % 2).astype(np.float64)
            X_ev[:, 0] = (eval_idx % 2).astype(np.float64)
            return X_tr, X_ev, {"calls": counter[0]}

        return _build

    def test_hand_built_arms_reading_misordered_adapter_stop_at_first_read_and_reset_context(self):
        expected_msg = "foundation adapter sample order does not match active export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertEqual(set(misordered_adapter.samples), set(export.samples))
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))

            outside_idx = np.arange(10, dtype=np.int64)
            baseline_outside = misordered_adapter.clone_unfitted().fit_transform(outside_idx)

            prefitted_misordered = misordered_adapter.clone_unfitted().fit(outside_idx)
            baseline_outside_transform = prefitted_misordered.transform(outside_idx)

            def _build_fit_transform(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                enc = misordered_adapter.clone_unfitted()
                X_tr = enc.fit_transform(train_idx)
                X_ev = enc.transform(eval_idx)
                return X_tr, X_ev, enc

            def _build_transform_only(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                X_tr = prefitted_misordered.transform(train_idx)
                X_ev = prefitted_misordered.transform(eval_idx)
                return X_tr, X_ev, prefitted_misordered

            hand_arms = (
                (
                    "spoofed_foundation",
                    CMP.ArmSpec(
                        "hand_spoofed_foundation",
                        "foundation",
                        _build_fit_transform,
                        exposure_audits=[misordered_adapter.exposure_audit_],
                        sample_order=tuple(export.samples),
                    ),
                ),
                (
                    "zq_custom_kind",
                    CMP.ArmSpec(
                        "hand_custom_kind",
                        "zq_custom",
                        _build_fit_transform,
                    ),
                ),
                (
                    "capital_foundation_kind",
                    CMP.ArmSpec(
                        "hand_capital_foundation",
                        "Foundation",
                        _build_fit_transform,
                    ),
                ),
                (
                    "prefitted_transform_only",
                    CMP.ArmSpec(
                        "hand_prefitted_transform",
                        "zq_custom",
                        _build_transform_only,
                    ),
                ),
            )

            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())
            orig_select_rows = FT.FoundationScoreAdapter._select_rows
            for label, bad_arm in hand_arms:
                with self.subTest(arm_case=label):
                    with mock.patch.object(
                        FT.FoundationScoreAdapter,
                        "_select_rows",
                        autospec=True,
                        side_effect=orig_select_rows,
                    ) as select_spy, mock.patch.object(
                        CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic
                    ) as fit_spy:
                        with self.assertRaises(FT.FeatureError) as ctx:
                            CMP.compare_representations(export, "lineage", 42, [bad_arm])
                    self.assertIs(type(ctx.exception), FT.FeatureError)
                    self.assertEqual(str(ctx.exception), expected_msg)
                    self._assert_zero_id_single_line(str(ctx.exception), export.samples)
                    self.assertEqual(select_spy.call_count, 1)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

                    # Outside compare_representations, the same misordered adapter still works unchanged.
                    after_exc_ft = misordered_adapter.clone_unfitted().fit_transform(outside_idx)
                    np.testing.assert_array_equal(after_exc_ft, baseline_outside)
                    after_exc_tr = prefitted_misordered.transform(outside_idx)
                    np.testing.assert_array_equal(after_exc_tr, baseline_outside_transform)

            # After a normal returning compare_representations call, context is also reset.
            ordered_adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"], export_meta=export.meta, pca_components=4
            )
            rep_ok, _ = CMP.compare_representations(
                export, "lineage", 42, [CMP.make_foundation_arm(ordered_adapter)]
            )
            self.assertEqual(len(rep_ok["arms"]), 1)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())
            after_ok = misordered_adapter.clone_unfitted().fit_transform(outside_idx)
            np.testing.assert_array_equal(after_ok, baseline_outside)

    def test_foundation_arm_snapshot_survives_adapter_reread_and_in_place_mutation(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            unsorted_export = self._build_unsorted_export(fx, td_path / "unsorted_export")
            self.assertNotEqual(list(unsorted_export.samples), sorted(unsorted_export.samples))

            adapter_base = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=unsorted_export.meta,
                pca_components=4,
            )
            rep_base, st_base = CMP.compare_representations(
                unsorted_export,
                "lineage",
                42,
                [CMP.make_foundation_arm(adapter_base)],
            )
            base_bytes = CMP.dump_report(rep_base)
            arm_name = rep_base["arms"][0]["arm"]

            # Case 1: re-read the adapter in place with a different (fold-file-only sorted) order after arm build.
            with self.subTest(case="reread_different_order"):
                adapter_reread = FT.FoundationScoreAdapter(
                    fx["foundation_doc"],
                    export_meta=unsorted_export.meta,
                    pca_components=4,
                )
                arm_from_snap = CMP.make_foundation_arm(adapter_reread)
                adapter_reread.__init__(
                    fx["foundation_doc"],
                    fold_doc=fx["fold_doc"],
                    pca_components=4,
                )
                self.assertEqual(adapter_reread.samples, tuple(sorted(unsorted_export.samples)))
                self.assertNotEqual(adapter_reread.samples, tuple(unsorted_export.samples))

                rep_after, st_after = CMP.compare_representations(
                    unsorted_export,
                    "lineage",
                    42,
                    [arm_from_snap],
                )
                self.assertEqual(rep_after, rep_base)
                self.assertEqual(CMP.dump_report(rep_after), base_bytes)
                for fold_i in range(len(st_base[arm_name])):
                    np.testing.assert_array_equal(
                        st_after[arm_name][fold_i]["coef"], st_base[arm_name][fold_i]["coef"]
                    )
                    self.assertEqual(
                        st_after[arm_name][fold_i]["intercept"], st_base[arm_name][fold_i]["intercept"]
                    )

            # Case 2: mutate matrix, settings, and audit in place (keeping sample order unchanged).
            with self.subTest(case="mutate_matrix_and_settings_in_place"):
                adapter_mut = FT.FoundationScoreAdapter(
                    fx["foundation_doc"],
                    export_meta=unsorted_export.meta,
                    pca_components=4,
                )
                arm_from_snap_mut = CMP.make_foundation_arm(adapter_mut)
                adapter_mut._raw_matrix[:] = -123.0
                adapter_mut.standardize = False
                adapter_mut.pca_components = 1
                adapter_mut.exposure_audit_["checkpoint_id"] = "tampered/checkpoint"
                adapter_mut.exposure_audit_["training_corpus"]["name"] = "tampered_nested_corpus"
                adapter_mut.exposure_audit_["training_corpus"]["version_or_cutoff"] = "2099-12"
                adapter_mut.exposure_audit_["training_corpus"]["sources"][0] = "tampered_nested_source"
                adapter_mut.exposure_audit_["audit_evidence"]["notes"] = "tampered_nested_notes"

                self.assertEqual(
                    arm_from_snap_mut.exposure_audits[0]["training_corpus"]["name"],
                    adapter_base.exposure_audit_["training_corpus"]["name"],
                )
                self.assertEqual(
                    arm_from_snap_mut.exposure_audits[0]["training_corpus"]["sources"][0],
                    adapter_base.exposure_audit_["training_corpus"]["sources"][0],
                )

                rep_mut, st_mut = CMP.compare_representations(
                    unsorted_export,
                    "lineage",
                    42,
                    [arm_from_snap_mut],
                )
                self.assertEqual(rep_mut, rep_base)
                self.assertEqual(CMP.dump_report(rep_mut), base_bytes)
                for fold_i in range(len(st_base[arm_name])):
                    np.testing.assert_array_equal(
                        st_mut[arm_name][fold_i]["coef"], st_base[arm_name][fold_i]["coef"]
                    )
                    self.assertEqual(
                        st_mut[arm_name][fold_i]["intercept"], st_base[arm_name][fold_i]["intercept"]
                    )

    def test_hand_built_foundation_arm_missing_sample_order_refused_before_fit(self):
        expected_msg = "foundation arm missing sample_order"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            arm_kmer = CMP.make_kmer31_arm(export, floor=3)

            counter = [0]
            arm_missing = CMP.ArmSpec(
                "hand_missing_order",
                "foundation",
                self._make_counting_dummy_build(counter),
                sample_order=None,
            )
            arm_concat = CMP.make_concat_arm("concat_missing_order", [arm_kmer, arm_missing])

            for mode, arms in (
                ("direct", [arm_missing]),
                ("after_valid_arm", [arm_kmer, arm_missing]),
                ("concat", [arm_concat]),
            ):
                with self.subTest(mode=mode):
                    counter[0] = 0
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with self.assertRaises(CMP.Refuse) as ctx:
                            CMP.compare_representations(export, "lineage", 42, arms)
                    self.assertIs(type(ctx.exception), CMP.Refuse)
                    self.assertEqual(str(ctx.exception), expected_msg)
                    self._assert_zero_id_single_line(str(ctx.exception), export.samples)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertEqual(counter[0], 0)

    def test_hand_built_custom_kind_arm_wrong_sample_order_refused_before_fit(self):
        expected_msg = "arm sample order does not match export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            arm_kmer = CMP.make_kmer31_arm(export, floor=3)

            counter = [0]
            arm_bad_order = CMP.ArmSpec(
                "hand_custom_order",
                "custom_order",
                self._make_counting_dummy_build(counter),
                sample_order=tuple(reversed(export.samples)),
            )
            arm_concat = CMP.make_concat_arm("concat_custom_order", [arm_kmer, arm_bad_order])

            for mode, arms in (
                ("direct", [arm_bad_order]),
                ("after_valid_arm", [arm_kmer, arm_bad_order]),
                ("concat", [arm_concat]),
            ):
                with self.subTest(mode=mode):
                    counter[0] = 0
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with self.assertRaises(CMP.Refuse) as ctx:
                            CMP.compare_representations(export, "lineage", 42, arms)
                    self.assertIs(type(ctx.exception), CMP.Refuse)
                    self.assertEqual(str(ctx.exception), expected_msg)
                    self._assert_zero_id_single_line(str(ctx.exception), export.samples)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertEqual(counter[0], 0)

    def test_hand_built_custom_kind_arm_wrong_expected_length_refused_before_fit(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            arm_kmer = CMP.make_kmer31_arm(export, floor=3)

            for label, bad_len in (("plus_one", export.n + 1), ("minus_one", export.n - 1)):
                expected_msg = (
                    f"arm isolate list length ({bad_len}) does not match export.samples ({export.n})"
                )
                counter = [0]
                arm_bad_len = CMP.ArmSpec(
                    f"hand_custom_len_{label}",
                    "custom_len",
                    self._make_counting_dummy_build(counter),
                    expected_n_samples=bad_len,
                )
                arm_concat = CMP.make_concat_arm(f"concat_custom_len_{label}", [arm_kmer, arm_bad_len])

                for mode, arms in (
                    ("direct", [arm_bad_len]),
                    ("after_valid_arm", [arm_kmer, arm_bad_len]),
                    ("concat", [arm_concat]),
                ):
                    with self.subTest(length_case=label, mode=mode):
                        counter[0] = 0
                        with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                            with self.assertRaises(CMP.Refuse) as ctx:
                                CMP.compare_representations(export, "lineage", 42, arms)
                        self.assertIs(type(ctx.exception), CMP.Refuse)
                        self.assertEqual(str(ctx.exception), expected_msg)
                        self._assert_zero_id_single_line(str(ctx.exception), export.samples)
                        self.assertEqual(fit_spy.call_count, 0)
                        self.assertEqual(counter[0], 0)

    def test_foundation_first_row_outside_export_matching_tail_refused_before_fit(self):
        expected_msg = "foundation arm sample order does not match export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            arm_kmer = CMP.make_kmer31_arm(export, floor=3)

            outsider_id = synthetic_genome_shape_ids(1, seed=9999)[0]
            self.assertNotIn(outsider_id, set(export.samples))
            self.assertIsNotNone(CMP.GENOME_ID_SHAPE_RE.search(outsider_id))

            src_idx = {sid: i for i, sid in enumerate(fx["foundation_doc"]["samples"])}
            row_zero_manifest = copy.deepcopy(fx["foundation_doc"])
            row_zero_manifest["samples"] = [outsider_id] + list(export.samples[1:])
            row_zero_manifest["values"] = [
                fx["foundation_doc"]["values"][src_idx[sid]] for sid in export.samples
            ]

            adapter_bad_head = FT.FoundationScoreAdapter(row_zero_manifest, pca_components=4)
            self.assertEqual(adapter_bad_head.samples[0], outsider_id)
            self.assertEqual(adapter_bad_head.samples[1:], tuple(export.samples[1:]))
            self.assertNotEqual(adapter_bad_head.samples, tuple(export.samples))

            arm_bad = CMP.make_foundation_arm(adapter_bad_head)
            forbidden = tuple(export.samples) + (outsider_id,)

            for mode, arms in (
                ("direct", [arm_bad]),
                ("after_valid_arm", [arm_kmer, arm_bad]),
            ):
                with self.subTest(mode=mode):
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with self.assertRaises(CMP.Refuse) as ctx:
                            CMP.compare_representations(export, "lineage", 42, arms)
                    self.assertIs(type(ctx.exception), CMP.Refuse)
                    self.assertEqual(str(ctx.exception), expected_msg)
                    self._assert_zero_id_single_line(str(ctx.exception), forbidden)
                    self.assertEqual(fit_spy.call_count, 0)

    def test_nested_concat_inside_concat_misordered_foundation_refused_before_fit(self):
        expected_msg = "foundation arm sample order does not match export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))

            arm_kmer_in = CMP.make_kmer31_arm(export, floor=3, name="kmer_inner")
            arm_bad = CMP.make_foundation_arm(misordered_adapter, name="nested_bad_foundation")
            arm_var = CMP.make_protein_variant_arm(
                fx["isolates_variants"], target_genes=fx["target_genes"], name="var_outer"
            )
            inner_concat = CMP.make_concat_arm("inner_concat", [arm_kmer_in, arm_bad])
            outer_concat = CMP.make_concat_arm("outer_concat", [inner_concat, arm_var])
            arm_kmer_top = CMP.make_kmer31_arm(export, floor=3, name="kmer_top")

            for mode, arms in (
                ("direct_nested", [outer_concat]),
                ("after_valid_arm", [arm_kmer_top, outer_concat]),
            ):
                with self.subTest(mode=mode):
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with self.assertRaises(CMP.Refuse) as ctx:
                            CMP.compare_representations(export, "lineage", 42, arms)
                    self.assertIs(type(ctx.exception), CMP.Refuse)
                    self.assertEqual(str(ctx.exception), expected_msg)
                    self._assert_zero_id_single_line(str(ctx.exception), export.samples)
                    self.assertEqual(fit_spy.call_count, 0)

    def test_concat_with_misordered_foundation_arm_first_refused_before_fit(self):
        expected_found_msg = "foundation arm sample order does not match export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))

            arm_bad = CMP.make_foundation_arm(misordered_adapter, name="first_bad_foundation")
            arm_kmer_in = CMP.make_kmer31_arm(export, floor=3, name="kmer_second")
            concat_bad_first = CMP.make_concat_arm("concat_bad_first", [arm_bad, arm_kmer_in])
            arm_kmer_top = CMP.make_kmer31_arm(export, floor=3, name="kmer_top")

            for mode, arms in (
                ("direct_concat", [concat_bad_first]),
                ("after_valid_arm", [arm_kmer_top, concat_bad_first]),
            ):
                with self.subTest(case="foundation_first", mode=mode):
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with self.assertRaises(CMP.Refuse) as ctx:
                            CMP.compare_representations(export, "lineage", 42, arms)
                    self.assertIs(type(ctx.exception), CMP.Refuse)
                    self.assertEqual(str(ctx.exception), expected_found_msg)
                    self._assert_zero_id_single_line(str(ctx.exception), export.samples)
                    self.assertEqual(fit_spy.call_count, 0)

            bad_var = CMP.make_protein_variant_arm(
                list(fx["isolates_variants"]) + [[]],
                target_genes=fx["target_genes"],
                name="first_bad_var",
            )
            concat_var_first = CMP.make_concat_arm("concat_bad_var_first", [bad_var, arm_kmer_in])
            expected_var_msg = (
                f"protein_variants arm isolate list length ({export.n + 1}) "
                f"does not match export.samples ({export.n})"
            )
            for mode, arms in (
                ("direct_concat", [concat_var_first]),
                ("after_valid_arm", [arm_kmer_top, concat_var_first]),
            ):
                with self.subTest(case="variants_first", mode=mode):
                    with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                        with self.assertRaises(CMP.Refuse) as ctx:
                            CMP.compare_representations(export, "lineage", 42, arms)
                    self.assertIs(type(ctx.exception), CMP.Refuse)
                    self.assertEqual(str(ctx.exception), expected_var_msg)
                    self._assert_zero_id_single_line(str(ctx.exception), export.samples)
                    self.assertEqual(fit_spy.call_count, 0)

    def test_cli_refuses_unknown_npy_format_versions_four_and_nine_with_exact_message(self):
        script = SCRIPTS_DIR / "compare.py"
        expected_stderr = "compare.py: refused: values_npy uses an unsupported .npy format version"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            arr = np.asarray(fx["foundation_doc"]["values"], dtype="<f8")
            n_rows, n_cols = arr.shape
            hdr_raw = f"{{'descr': '<f8', 'fortran_order': False, 'shape': ({n_rows}, {n_cols}), }}".encode("ascii")
            pad = (64 - ((12 + len(hdr_raw) + 1) % 64)) % 64
            hdr_padded = hdr_raw + (b" " * pad) + b"\n"
            payload = arr.tobytes()

            for major, minor in ((4, 0), (9, 9)):
                with self.subTest(version=(major, minor)):
                    npy_bytes = (
                        b"\x93NUMPY"
                        + bytes((major, minor))
                        + len(hdr_padded).to_bytes(4, "little")
                        + hdr_padded
                        + payload
                    )
                    npy_name = f"cli_unknown_ver_{major}_{minor}.npy"
                    (td_path / npy_name).write_bytes(npy_bytes)
                    manifest = copy.deepcopy(fx["foundation_doc"])
                    del manifest["values"]
                    manifest["values_npy"] = npy_name
                    manifest["values_sha256"] = hashlib.sha256(npy_bytes).hexdigest()
                    manifest_path = td_path / f"cli_unknown_ver_{major}_{minor}.json"
                    manifest_path.write_text(json.dumps(manifest, sort_keys=True) + "\n", encoding="utf-8")
                    out_path = td_path / f"out_unknown_ver_{major}_{minor}.json"

                    done = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            "-W",
                            "error",
                            str(script),
                            "run",
                            "--export",
                            str(fx["export_dir"]),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--foundation",
                            str(manifest_path),
                            "--out",
                            str(out_path),
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(done.returncode, 1, done.stderr)
                    self.assertEqual(done.stdout, "")
                    self.assertEqual(done.stderr.strip(), expected_stderr)
                    self._assert_zero_id_single_line(done.stderr.strip(), fx["samples"])
                    self.assertFalse(out_path.exists())

    def test_numpy_sample_order_accepted_and_misordered_or_invalid_samples_refused(self):
        expected_order_msg = "foundation adapter sample order does not match active export.samples"
        expected_invalid_msg = "foundation adapter samples_ must be a 1-D sequence or 1-D numpy array of strings"
        expected_arm_order_msg = "foundation arm sample order does not match export.samples"
        self.assertNotEqual(expected_invalid_msg, expected_order_msg)

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            outside_idx = np.arange(10, dtype=np.int64)

            adapter_base = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            rep_base, _ = CMP.compare_representations(
                export,
                "lineage",
                42,
                [CMP.make_foundation_arm(adapter_base)],
            )
            base_bytes = CMP.dump_report(rep_base)
            baseline_outside = adapter_base.clone_unfitted().fit_transform(outside_idx)

            # 1-D numpy array matching export.samples runs cleanly via hand-built arm and make_foundation_arm.
            adapter_np_ok = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            adapter_np_ok.samples_ = np.array(export.samples)
            self.assertIsInstance(adapter_np_ok.samples_, np.ndarray)
            self.assertEqual(adapter_np_ok.samples, tuple(export.samples))
            self.assertIsInstance(adapter_np_ok.samples, tuple)
            np.testing.assert_array_equal(
                adapter_np_ok.clone_unfitted().fit_transform(outside_idx),
                baseline_outside,
            )

            def _build_from_np_ok(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                enc = adapter_np_ok.clone_unfitted()
                self.assertIsInstance(enc.samples_, np.ndarray)
                X_tr = enc.fit_transform(train_idx)
                X_ev = enc.transform(eval_idx)
                return X_tr, X_ev, enc

            hand_np_ok = CMP.ArmSpec(
                rep_base["arms"][0]["arm"],
                "foundation",
                _build_from_np_ok,
                exposure_audits=[adapter_np_ok.exposure_audit_],
                sample_order=tuple(export.samples),
            )
            rep_hand_ok, _ = CMP.compare_representations(export, "lineage", 42, [hand_np_ok])
            self.assertEqual(rep_hand_ok, rep_base)
            self.assertEqual(CMP.dump_report(rep_hand_ok), base_bytes)

            rep_make_ok, _ = CMP.compare_representations(
                export,
                "lineage",
                42,
                [CMP.make_foundation_arm(adapter_np_ok)],
            )
            self.assertEqual(rep_make_ok, rep_base)
            self.assertEqual(CMP.dump_report(rep_make_ok), base_bytes)

            # 1-D numpy array in reversed order is refused with zero-ID order-mismatch error.
            adapter_np_rev = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            adapter_np_rev.samples_ = np.array(list(reversed(export.samples)))
            self.assertNotEqual(adapter_np_rev.samples, tuple(export.samples))

            def _build_from_np_rev(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                enc = adapter_np_rev.clone_unfitted()
                X_tr = enc.fit_transform(train_idx)
                X_ev = enc.transform(eval_idx)
                return X_tr, X_ev, enc

            orig_select_rows = FT.FoundationScoreAdapter._select_rows
            hand_np_rev = CMP.ArmSpec("hand_np_rev", "zq_custom", _build_from_np_rev)
            with mock.patch.object(
                FT.FoundationScoreAdapter,
                "_select_rows",
                autospec=True,
                side_effect=orig_select_rows,
            ) as select_spy, mock.patch.object(
                CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic
            ) as fit_spy:
                with self.assertRaises(FT.FeatureError) as ctx_rev:
                    CMP.compare_representations(export, "lineage", 42, [hand_np_rev])
            self.assertIs(type(ctx_rev.exception), FT.FeatureError)
            self.assertEqual(str(ctx_rev.exception), expected_order_msg)
            self._assert_zero_id_single_line(str(ctx_rev.exception), export.samples)
            self.assertEqual(select_spy.call_count, 1)
            self.assertEqual(fit_spy.call_count, 0)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

            arm_make_rev = CMP.make_foundation_arm(adapter_np_rev)
            with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                with self.assertRaises(CMP.Refuse) as ctx_make_rev:
                    CMP.compare_representations(export, "lineage", 42, [arm_make_rev])
            self.assertIs(type(ctx_make_rev.exception), CMP.Refuse)
            self.assertEqual(str(ctx_make_rev.exception), expected_arm_order_msg)
            self._assert_zero_id_single_line(str(ctx_make_rev.exception), export.samples)
            self.assertEqual(fit_spy.call_count, 0)

            # Invalid samples_ shapes, non-string element containers, and text/byte/array types are refused
            # with their own distinct zero-ID message across samples, snapshot, and _select_rows.
            def _make_char_array() -> array.array:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", DeprecationWarning)
                    return array.array("u", "".join(export.samples))

            def _make_object_user_string() -> np.ndarray:
                arr = np.empty(len(export.samples), dtype=object)
                arr[0] = collections.UserString(export.samples[0])
                for idx in range(1, len(export.samples)):
                    arr[idx] = export.samples[idx]
                return arr

            class _BareIndexedSamples:
                def __init__(self, items: list[str]) -> None:
                    self._items = tuple(items)

                def __len__(self) -> int:
                    return len(self._items)

                def __getitem__(self, idx: int) -> str:
                    return self._items[idx]

            self.assertNotIsInstance(_BareIndexedSamples(export.samples), collections.abc.Sequence)
            self.assertGreaterEqual(len(export.samples), 3)

            invalid_case_builders = (
                ("str", lambda: ",".join(export.samples)),
                ("bytes", lambda: export.samples[0].encode("utf-8")),
                ("bytearray", lambda: bytearray(export.samples[0].encode("utf-8"))),
                ("memoryview", lambda: memoryview(export.samples[0].encode("utf-8"))),
                ("user_string", lambda: collections.UserString(",".join(export.samples))),
                ("array_char", _make_char_array),
                ("array_byte", lambda: array.array("B", export.samples[0].encode("ascii"))),
                ("array_byte_empty", lambda: array.array("B", b"")),
                ("range", lambda: range(len(export.samples))),
                ("list_int", lambda: list(range(len(export.samples)))),
                (
                    "list_int_middle",
                    lambda: [*export.samples[: len(export.samples) // 2], 42, *export.samples[len(export.samples) // 2 + 1 :]],
                ),
                ("tuple_bytes", lambda: tuple(sid.encode("ascii") for sid in export.samples)),
                ("list_user_string", lambda: [collections.UserString(export.samples[0]), *export.samples[1:]]),
                ("tuple_none", lambda: (None, *export.samples[1:])),
                ("bare_indexed", lambda: _BareIndexedSamples(export.samples)),
                ("numpy_bytes", lambda: np.array([sid.encode("ascii") for sid in export.samples])),
                ("numpy_bytes_empty", lambda: np.array([], dtype="S1")),
                ("numpy_int", lambda: np.arange(len(export.samples), dtype=np.int64)),
                ("numpy_int_empty", lambda: np.array([], dtype=np.int64)),
                ("numpy_object_int", lambda: np.array([1, *export.samples[1:]], dtype=object)),
                ("numpy_object_bytes", lambda: np.array([export.samples[0].encode("ascii"), *export.samples[1:]], dtype=object)),
                ("numpy_object_user_string", _make_object_user_string),
                ("numpy_object_none", lambda: np.array([None, *export.samples[1:]], dtype=object)),
                ("numpy_object_none_last", lambda: np.array([*export.samples[:-1], None], dtype=object)),
                ("numpy_0d", lambda: np.array(export.samples[0])),
                ("numpy_2d_row", lambda: np.array([export.samples])),
                ("numpy_2d_col", lambda: np.array(export.samples).reshape(-1, 1)),
                ("set", lambda: set(export.samples)),
                ("dict", lambda: {sid: idx for idx, sid in enumerate(export.samples)}),
                ("generator", lambda: (sid for sid in export.samples)),
                ("none", lambda: None),
                ("int_scalar", lambda: 42),
            )
            for label, make_bad_samples in invalid_case_builders:
                with self.subTest(invalid_samples=label):
                    adapter_bad = FT.FoundationScoreAdapter(
                        fx["foundation_doc"],
                        export_meta=export.meta,
                        pca_components=4,
                    )
                    adapter_bad.samples_ = make_bad_samples()

                    # Outside compare_representations, row selection remains unchanged.
                    np.testing.assert_array_equal(
                        adapter_bad.clone_unfitted().fit_transform(outside_idx),
                        baseline_outside,
                    )

                    # adapter.samples rejects all invalid text/byte/non-1D forms with the type message.
                    adapter_bad.samples_ = make_bad_samples()
                    with self.assertRaises(FT.FeatureError) as ctx_prop:
                        _ = adapter_bad.samples
                    self.assertIs(type(ctx_prop.exception), FT.FeatureError)
                    self.assertEqual(str(ctx_prop.exception), expected_invalid_msg)
                    self.assertNotEqual(str(ctx_prop.exception), expected_order_msg)
                    self._assert_zero_id_single_line(str(ctx_prop.exception), export.samples)

                    # adapter.snapshot() rejects all invalid forms with the same type message.
                    adapter_bad.samples_ = make_bad_samples()
                    with self.assertRaises(FT.FeatureError) as ctx_snap:
                        adapter_bad.snapshot()
                    self.assertIs(type(ctx_snap.exception), FT.FeatureError)
                    self.assertEqual(str(ctx_snap.exception), expected_invalid_msg)
                    self.assertNotEqual(str(ctx_snap.exception), expected_order_msg)
                    self._assert_zero_id_single_line(str(ctx_snap.exception), export.samples)

                    # compare_representations / _select_rows rejects all invalid forms with the same type message.
                    adapter_bad.samples_ = make_bad_samples()

                    def _build_bad_samples(
                        train_idx: np.ndarray,
                        eval_idx: np.ndarray,
                        y_train: np.ndarray,
                        *,
                        _ad=adapter_bad,
                    ):
                        del y_train
                        enc = _ad.clone_unfitted()
                        X_tr = enc.fit_transform(train_idx)
                        X_ev = enc.transform(eval_idx)
                        return X_tr, X_ev, enc

                    hand_bad = CMP.ArmSpec(f"hand_bad_{label}", "zq_custom", _build_bad_samples)
                    with mock.patch.object(
                        FT.FoundationScoreAdapter,
                        "_select_rows",
                        autospec=True,
                        side_effect=orig_select_rows,
                    ) as select_spy, mock.patch.object(
                        CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic
                    ) as fit_spy:
                        with self.assertRaises(FT.FeatureError) as ctx_bad:
                            CMP.compare_representations(export, "lineage", 42, [hand_bad])
                    self.assertIs(type(ctx_bad.exception), FT.FeatureError)
                    self.assertEqual(str(ctx_bad.exception), expected_invalid_msg)
                    self.assertNotEqual(str(ctx_bad.exception), expected_order_msg)
                    self._assert_zero_id_single_line(str(ctx_bad.exception), export.samples)
                    self.assertEqual(select_spy.call_count, 1)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_copied_context_thread_pool_read_refuses_misordered_adapter_and_accepts_ordered(self):
        expected_msg = "foundation adapter sample order does not match active export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))

            ordered_adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"], export_meta=export.meta, pca_components=4
            )
            rep_base, _ = CMP.compare_representations(
                export, "lineage", 42, [CMP.make_foundation_arm(ordered_adapter)]
            )

            def _build_misordered_in_pool(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                copied_ctx = contextvars.copy_context()

                def _worker():
                    enc = misordered_adapter.clone_unfitted()
                    return enc.fit_transform(train_idx), enc.transform(eval_idx), enc

                with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
                    fut = pool.submit(copied_ctx.run, _worker)
                    return fut.result()

            orig_select_rows = FT.FoundationScoreAdapter._select_rows
            arm_bad_pool = CMP.ArmSpec("hand_pool_misordered", "zq_custom", _build_misordered_in_pool)
            with mock.patch.object(
                FT.FoundationScoreAdapter,
                "_select_rows",
                autospec=True,
                side_effect=orig_select_rows,
            ) as select_spy, mock.patch.object(
                CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic
            ) as fit_spy:
                with self.assertRaises(FT.FeatureError) as ctx_pool:
                    CMP.compare_representations(export, "lineage", 42, [arm_bad_pool])
            self.assertIs(type(ctx_pool.exception), FT.FeatureError)
            self.assertEqual(str(ctx_pool.exception), expected_msg)
            self._assert_zero_id_single_line(str(ctx_pool.exception), export.samples)
            self.assertEqual(select_spy.call_count, 1)
            self.assertEqual(fit_spy.call_count, 0)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

            def _build_ordered_in_pool(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                copied_ctx = contextvars.copy_context()

                def _worker():
                    enc = ordered_adapter.clone_unfitted()
                    return enc.fit_transform(train_idx), enc.transform(eval_idx), enc

                with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
                    fut = pool.submit(copied_ctx.run, _worker)
                    return fut.result()

            arm_ok_pool = CMP.ArmSpec(
                rep_base["arms"][0]["arm"],
                "foundation",
                _build_ordered_in_pool,
                exposure_audits=[ordered_adapter.exposure_audit_],
                sample_order=tuple(export.samples),
            )
            rep_pool_ok, _ = CMP.compare_representations(export, "lineage", 42, [arm_ok_pool])
            self.assertEqual(rep_pool_ok, rep_base)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_hand_built_arm_first_id_only_mismatch_refused_in_select_rows(self):
        expected_msg = "foundation adapter sample order does not match active export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            outsider_id = synthetic_genome_shape_ids(1, seed=9999)[0]
            self.assertNotIn(outsider_id, set(export.samples))
            self.assertIsNotNone(CMP.GENOME_ID_SHAPE_RE.search(outsider_id))

            src_idx = {sid: i for i, sid in enumerate(fx["foundation_doc"]["samples"])}
            first_id_manifest = copy.deepcopy(fx["foundation_doc"])
            first_id_manifest["samples"] = [outsider_id] + list(export.samples[1:])
            first_id_manifest["values"] = [
                fx["foundation_doc"]["values"][src_idx[sid]] for sid in export.samples
            ]

            adapter_bad_first = FT.FoundationScoreAdapter(first_id_manifest, pca_components=4)
            self.assertEqual(adapter_bad_first.samples[0], outsider_id)
            self.assertEqual(adapter_bad_first.samples[1:], tuple(export.samples[1:]))
            self.assertNotEqual(adapter_bad_first.samples, tuple(export.samples))

            adapter_bad_first_np = FT.FoundationScoreAdapter(first_id_manifest, pca_components=4)
            adapter_bad_first_np.samples_ = np.array(adapter_bad_first_np.samples_)

            forbidden = tuple(export.samples) + (outsider_id,)
            orig_select_rows = FT.FoundationScoreAdapter._select_rows
            cases = (
                ("zq_custom_tuple", adapter_bad_first, "zq_custom", None),
                ("spoofed_foundation_tuple", adapter_bad_first, "foundation", tuple(export.samples)),
                ("zq_custom_numpy", adapter_bad_first_np, "zq_custom", None),
            )
            for label, bad_adapter, kind, spoofed_order in cases:
                with self.subTest(case=label):
                    def _build(
                        train_idx: np.ndarray,
                        eval_idx: np.ndarray,
                        y_train: np.ndarray,
                        *,
                        _ad=bad_adapter,
                    ):
                        del y_train
                        enc = _ad.clone_unfitted()
                        X_tr = enc.fit_transform(train_idx)
                        X_ev = enc.transform(eval_idx)
                        return X_tr, X_ev, enc

                    hand_arm = CMP.ArmSpec(
                        f"hand_first_id_{label}",
                        kind,
                        _build,
                        sample_order=spoofed_order,
                    )
                    with mock.patch.object(
                        FT.FoundationScoreAdapter,
                        "_select_rows",
                        autospec=True,
                        side_effect=orig_select_rows,
                    ) as select_spy, mock.patch.object(
                        CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic
                    ) as fit_spy:
                        with self.assertRaises(FT.FeatureError) as ctx_head:
                            CMP.compare_representations(export, "lineage", 42, [hand_arm])
                    self.assertIs(type(ctx_head.exception), FT.FeatureError)
                    self.assertEqual(str(ctx_head.exception), expected_msg)
                    self._assert_zero_id_single_line(str(ctx_head.exception), forbidden)
                    self.assertEqual(select_spy.call_count, 1)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_nested_compare_representations_restores_outer_export_context_after_inner_returns(self):
        expected_msg = "foundation adapter sample order does not match active export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            unsorted_export = self._build_unsorted_export(fx, td_path / "unsorted_nested_export")
            self.assertNotEqual(tuple(unsorted_export.samples), tuple(export.samples))

            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))
            inner_ordered_adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"], export_meta=export.meta, pca_components=4
            )

            with self.subTest(case="same_export_inner_kmer"):
                inner_runs = [0]

                def _build_outer_same(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                    del y_train
                    inner_rep, _ = CMP.compare_representations(
                        export,
                        "lineage",
                        42,
                        [CMP.make_kmer31_arm(export, floor=3)],
                    )
                    self.assertEqual(len(inner_rep["arms"]), 1)
                    inner_runs[0] += 1
                    enc = misordered_adapter.clone_unfitted()
                    X_tr = enc.fit_transform(train_idx)
                    X_ev = enc.transform(eval_idx)
                    return X_tr, X_ev, enc

                orig_select_rows = FT.FoundationScoreAdapter._select_rows
                outer_arm = CMP.ArmSpec("outer_nested_same", "zq_custom", _build_outer_same)
                with mock.patch.object(
                    FT.FoundationScoreAdapter,
                    "_select_rows",
                    autospec=True,
                    side_effect=orig_select_rows,
                ) as select_spy:
                    with self.assertRaises(FT.FeatureError) as ctx_same:
                        CMP.compare_representations(export, "lineage", 42, [outer_arm])
                self.assertEqual(inner_runs[0], 1)
                self.assertEqual(select_spy.call_count, 1)
                self.assertIs(type(ctx_same.exception), FT.FeatureError)
                self.assertEqual(str(ctx_same.exception), expected_msg)
                self._assert_zero_id_single_line(str(ctx_same.exception), export.samples)
                self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

            with self.subTest(case="distinct_order_inner_foundation"):
                inner_runs = [0]

                def _build_outer_diff(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                    del y_train
                    inner_rep, _ = CMP.compare_representations(
                        export,
                        "lineage",
                        42,
                        [CMP.make_foundation_arm(inner_ordered_adapter)],
                    )
                    self.assertEqual(len(inner_rep["arms"]), 1)
                    inner_runs[0] += 1
                    # Matches inner export, not outer unsorted_export: must fail after inner restores outer context.
                    enc = inner_ordered_adapter.clone_unfitted()
                    X_tr = enc.fit_transform(train_idx)
                    X_ev = enc.transform(eval_idx)
                    return X_tr, X_ev, enc

                outer_arm_diff = CMP.ArmSpec("outer_nested_diff", "zq_custom", _build_outer_diff)
                with self.assertRaises(FT.FeatureError) as ctx_diff:
                    CMP.compare_representations(unsorted_export, "lineage", 42, [outer_arm_diff])
                self.assertEqual(inner_runs[0], 1)
                self.assertIs(type(ctx_diff.exception), FT.FeatureError)
                self.assertEqual(str(ctx_diff.exception), expected_msg)
                self._assert_zero_id_single_line(str(ctx_diff.exception), unsorted_export.samples)
                self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_foundation_arm_snapshot_preserves_standardize_false_on_unscaled_features(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            rng = np.random.default_rng(20261205)
            n_samples = export.n
            y_arr = export.y
            mat = np.zeros((n_samples, 6), dtype=np.float64)
            mat[:, 0] = (np.where(y_arr, 2.5, -2.5) + rng.normal(0.0, 0.25, n_samples)) * 1e-3
            mat[:, 1:] = rng.normal(0.0, 1.0, size=(n_samples, 5)) * 1e2

            unscaled_manifest = copy.deepcopy(fx["foundation_doc"])
            unscaled_manifest["samples"] = list(export.samples)
            unscaled_manifest["feature_names"] = [f"scale_dim_{idx}" for idx in range(6)]
            unscaled_manifest["values"] = [[round(float(v), 8) for v in row] for row in mat]

            adapter_unscaled = FT.FoundationScoreAdapter(
                unscaled_manifest,
                export_meta=export.meta,
                standardize=False,
                pca_components=None,
            )
            adapter_scaled = FT.FoundationScoreAdapter(
                unscaled_manifest,
                export_meta=export.meta,
                standardize=True,
                pca_components=None,
            )

            arm_name = f"foundation_{adapter_unscaled.exposure_audit_['model_family']}"

            def _build_direct_unscaled(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                enc = adapter_unscaled.clone_unfitted()
                X_tr = enc.fit_transform(train_idx)
                X_ev = enc.transform(eval_idx)
                return X_tr, X_ev, enc

            arm_direct = CMP.ArmSpec(
                arm_name,
                "foundation",
                _build_direct_unscaled,
                exposure_audits=[adapter_unscaled.exposure_audit_],
                sample_order=tuple(adapter_unscaled.samples),
            )
            rep_direct, st_direct = CMP.compare_representations(export, "lineage", 42, [arm_direct])
            rep_arm, st_arm = CMP.compare_representations(
                export, "lineage", 42, [CMP.make_foundation_arm(adapter_unscaled)]
            )
            rep_scaled, _ = CMP.compare_representations(
                export, "lineage", 42, [CMP.make_foundation_arm(adapter_scaled)]
            )

            self.assertEqual(rep_arm, rep_direct)
            self.assertEqual(CMP.dump_report(rep_arm), CMP.dump_report(rep_direct))
            self.assertNotEqual(
                rep_arm["arms"][0]["pooled_metrics"],
                rep_scaled["arms"][0]["pooled_metrics"],
            )
            for fold_i in range(len(st_direct[arm_name])):
                self.assertFalse(st_arm[arm_name][fold_i]["encoder"].standardize)
                np.testing.assert_array_equal(
                    st_arm[arm_name][fold_i]["coef"], st_direct[arm_name][fold_i]["coef"]
                )
                self.assertEqual(
                    st_arm[arm_name][fold_i]["intercept"], st_direct[arm_name][fold_i]["intercept"]
                )

    def test_foundation_arm_snapshot_preserves_impute_missing_true_on_blank_cells(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            missing_manifest = copy.deepcopy(fx["foundation_doc"])
            n_cols = len(missing_manifest["feature_names"])
            for row_i in range(0, len(missing_manifest["values"]), 4):
                missing_manifest["values"][row_i][row_i % n_cols] = None

            adapter_impute = FT.FoundationScoreAdapter(
                missing_manifest,
                export_meta=export.meta,
                impute_missing=True,
                pca_components=4,
            )
            self.assertTrue(bool(np.isnan(adapter_impute._raw_matrix).any()))

            arm_name = f"foundation_{adapter_impute.exposure_audit_['model_family']}"

            def _build_direct_impute(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                enc = adapter_impute.clone_unfitted()
                X_tr = enc.fit_transform(train_idx)
                X_ev = enc.transform(eval_idx)
                return X_tr, X_ev, enc

            arm_direct = CMP.ArmSpec(
                arm_name,
                "foundation",
                _build_direct_impute,
                exposure_audits=[adapter_impute.exposure_audit_],
                sample_order=tuple(adapter_impute.samples),
            )
            rep_direct, st_direct = CMP.compare_representations(export, "lineage", 42, [arm_direct])
            rep_arm, st_arm = CMP.compare_representations(
                export, "lineage", 42, [CMP.make_foundation_arm(adapter_impute)]
            )

            self.assertEqual(rep_arm, rep_direct)
            self.assertEqual(CMP.dump_report(rep_arm), CMP.dump_report(rep_direct))
            for fold_i in range(len(st_direct[arm_name])):
                self.assertTrue(st_arm[arm_name][fold_i]["encoder"].impute_missing)
                np.testing.assert_array_equal(
                    st_arm[arm_name][fold_i]["coef"], st_direct[arm_name][fold_i]["coef"]
                )
                self.assertEqual(
                    st_arm[arm_name][fold_i]["intercept"], st_direct[arm_name][fold_i]["intercept"]
                )

    def test_hand_built_arm_last_id_only_mismatch_refused_in_select_rows(self):
        expected_msg = "foundation adapter sample order does not match active export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            outsider_id = synthetic_genome_shape_ids(1, seed=9998)[0]
            self.assertNotIn(outsider_id, set(export.samples))
            self.assertIsNotNone(CMP.GENOME_ID_SHAPE_RE.search(outsider_id))

            src_idx = {sid: i for i, sid in enumerate(fx["foundation_doc"]["samples"])}
            last_id_manifest = copy.deepcopy(fx["foundation_doc"])
            last_id_manifest["samples"] = list(export.samples[:-1]) + [outsider_id]
            last_id_manifest["values"] = [
                fx["foundation_doc"]["values"][src_idx[sid]] for sid in export.samples
            ]

            adapter_bad_last = FT.FoundationScoreAdapter(last_id_manifest, pca_components=4)
            self.assertEqual(adapter_bad_last.samples[:-1], tuple(export.samples[:-1]))
            self.assertEqual(adapter_bad_last.samples[-1], outsider_id)
            self.assertNotEqual(adapter_bad_last.samples[-1], export.samples[-1])
            self.assertNotEqual(adapter_bad_last.samples, tuple(export.samples))

            adapter_bad_last_np = FT.FoundationScoreAdapter(last_id_manifest, pca_components=4)
            adapter_bad_last_np.samples_ = np.array(adapter_bad_last_np.samples_)

            forbidden = tuple(export.samples) + (outsider_id,)
            orig_select_rows = FT.FoundationScoreAdapter._select_rows
            cases = (
                ("zq_custom_tuple", adapter_bad_last, "zq_custom", None),
                ("spoofed_foundation_tuple", adapter_bad_last, "foundation", tuple(export.samples)),
                ("zq_custom_numpy", adapter_bad_last_np, "zq_custom", None),
            )
            for label, bad_adapter, kind, spoofed_order in cases:
                with self.subTest(case=label):
                    def _build(
                        train_idx: np.ndarray,
                        eval_idx: np.ndarray,
                        y_train: np.ndarray,
                        *,
                        _ad=bad_adapter,
                    ):
                        del y_train
                        enc = _ad.clone_unfitted()
                        X_tr = enc.fit_transform(train_idx)
                        X_ev = enc.transform(eval_idx)
                        return X_tr, X_ev, enc

                    hand_arm = CMP.ArmSpec(
                        f"hand_last_id_{label}",
                        kind,
                        _build,
                        sample_order=spoofed_order,
                    )
                    with mock.patch.object(
                        FT.FoundationScoreAdapter,
                        "_select_rows",
                        autospec=True,
                        side_effect=orig_select_rows,
                    ) as select_spy, mock.patch.object(
                        CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic
                    ) as fit_spy:
                        with self.assertRaises(FT.FeatureError) as ctx_tail:
                            CMP.compare_representations(export, "lineage", 42, [hand_arm])
                    self.assertIs(type(ctx_tail.exception), FT.FeatureError)
                    self.assertEqual(str(ctx_tail.exception), expected_msg)
                    self._assert_zero_id_single_line(str(ctx_tail.exception), forbidden)
                    self.assertEqual(select_spy.call_count, 1)
                    self.assertEqual(fit_spy.call_count, 0)
                    self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_foundation_arm_snapshot_isolated_from_in_place_reversed_numpy_samples(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            adapter_untouched = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            rep_base, _ = CMP.compare_representations(
                export,
                "lineage",
                42,
                [CMP.make_foundation_arm(adapter_untouched)],
            )
            base_bytes = CMP.dump_report(rep_base)
            arm_name = rep_base["arms"][0]["arm"]

            adapter_np = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            samples_arr = np.array(export.samples)
            adapter_np.samples_ = samples_arr
            arm_np = CMP.make_foundation_arm(adapter_np)
            samples_arr[:] = samples_arr[::-1]
            self.assertEqual(tuple(adapter_np.samples_.tolist()), tuple(reversed(export.samples)))

            rep_after_np, st_after_np = CMP.compare_representations(export, "lineage", 42, [arm_np])
            self.assertEqual(rep_after_np, rep_base)
            self.assertEqual(CMP.dump_report(rep_after_np), base_bytes)
            for fold_st in st_after_np[arm_name]:
                self.assertIsInstance(fold_st["encoder"].samples_, tuple)
                self.assertEqual(fold_st["encoder"].samples_, tuple(export.samples))

            adapter_list = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            samples_list = list(export.samples)
            adapter_list.samples_ = samples_list
            arm_list = CMP.make_foundation_arm(adapter_list)
            samples_list.reverse()
            self.assertEqual(tuple(adapter_list.samples_), tuple(reversed(export.samples)))

            rep_after_list, _ = CMP.compare_representations(export, "lineage", 42, [arm_list])
            self.assertEqual(rep_after_list, rep_base)
            self.assertEqual(CMP.dump_report(rep_after_list), base_bytes)

    def test_asyncio_to_thread_off_main_thread_ordered_and_misordered_reads(self):
        expected_msg = "foundation adapter sample order does not match active export.samples"
        main_thread_id = threading.get_ident()
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            ordered_adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            rep_base, _ = CMP.compare_representations(
                export,
                "lineage",
                42,
                [CMP.make_foundation_arm(ordered_adapter)],
            )
            base_bytes = CMP.dump_report(rep_base)

            ok_off_main: list[bool] = []

            def _build_ordered_to_thread(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train

                def _worker():
                    ok_off_main.append(threading.get_ident() != main_thread_id)
                    enc = ordered_adapter.clone_unfitted()
                    return enc.fit_transform(train_idx), enc.transform(eval_idx), enc

                return asyncio.run(asyncio.to_thread(_worker))

            arm_async_ok = CMP.ArmSpec(
                rep_base["arms"][0]["arm"],
                "foundation",
                _build_ordered_to_thread,
                exposure_audits=[ordered_adapter.exposure_audit_],
                sample_order=tuple(export.samples),
            )
            rep_async_ok, _ = CMP.compare_representations(export, "lineage", 42, [arm_async_ok])
            self.assertTrue(ok_off_main)
            self.assertTrue(all(ok_off_main))
            self.assertEqual(rep_async_ok, rep_base)
            self.assertEqual(CMP.dump_report(rep_async_ok), base_bytes)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))
            bad_off_main: list[bool] = []

            def _build_misordered_to_thread(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train

                def _worker():
                    bad_off_main.append(threading.get_ident() != main_thread_id)
                    enc = misordered_adapter.clone_unfitted()
                    return enc.fit_transform(train_idx), enc.transform(eval_idx), enc

                return asyncio.run(asyncio.to_thread(_worker))

            orig_select_rows = FT.FoundationScoreAdapter._select_rows
            arm_async_bad = CMP.ArmSpec("hand_async_misordered", "zq_custom", _build_misordered_to_thread)
            with mock.patch.object(
                FT.FoundationScoreAdapter,
                "_select_rows",
                autospec=True,
                side_effect=orig_select_rows,
            ) as select_spy, mock.patch.object(
                CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic
            ) as fit_spy:
                with self.assertRaises(FT.FeatureError) as ctx_async:
                    CMP.compare_representations(export, "lineage", 42, [arm_async_bad])
            self.assertEqual(bad_off_main, [True])
            self.assertIs(type(ctx_async.exception), FT.FeatureError)
            self.assertEqual(str(ctx_async.exception), expected_msg)
            self._assert_zero_id_single_line(str(ctx_async.exception), export.samples)
            self.assertEqual(select_spy.call_count, 1)
            self.assertEqual(fit_spy.call_count, 0)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_copied_context_keeps_select_rows_check_after_compare_returns(self):
        expected_msg = "foundation adapter sample order does not match active export.samples"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            probe_idx = np.arange(10, dtype=np.int64)

            ordered_adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))

            baseline_ordered = ordered_adapter.clone_unfitted().fit_transform(probe_idx)
            baseline_misordered = misordered_adapter.clone_unfitted().fit_transform(probe_idx)

            captured_contexts: list[contextvars.Context] = []

            def _build_and_capture(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train
                if not captured_contexts:
                    captured_contexts.append(contextvars.copy_context())
                enc = ordered_adapter.clone_unfitted()
                return enc.fit_transform(train_idx), enc.transform(eval_idx), enc

            arm_capture = CMP.ArmSpec(
                f"foundation_{ordered_adapter.exposure_audit_['model_family']}",
                "foundation",
                _build_and_capture,
                exposure_audits=[ordered_adapter.exposure_audit_],
                sample_order=tuple(export.samples),
            )
            rep_cap, _ = CMP.compare_representations(export, "lineage", 42, [arm_capture])
            self.assertEqual(len(rep_cap["arms"]), 1)
            self.assertEqual(len(captured_contexts), 1)
            saved_ctx = captured_contexts[0]

            # Main context is reset after return, so a direct misordered read is unchecked.
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())
            np.testing.assert_array_equal(
                misordered_adapter.clone_unfitted().fit_transform(probe_idx),
                baseline_misordered,
            )

            # The context copied during compare_representations still keeps the check after return.
            with self.assertRaises(FT.FeatureError) as ctx_after:
                saved_ctx.run(lambda: misordered_adapter.clone_unfitted().fit_transform(probe_idx))
            self.assertIs(type(ctx_after.exception), FT.FeatureError)
            self.assertEqual(str(ctx_after.exception), expected_msg)
            self._assert_zero_id_single_line(str(ctx_after.exception), export.samples)

            # An ordered read in that saved context still matches the baseline, and main stays reset.
            np.testing.assert_array_equal(
                saved_ctx.run(lambda: ordered_adapter.clone_unfitted().fit_transform(probe_idx)),
                baseline_ordered,
            )
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_copied_context_from_study_whole_asyncio_worker_retains_check_after_return(self):
        expected_order_msg = "foundation adapter sample order does not match active export.samples"
        expected_invalid_msg = "foundation adapter samples_ must be a 1-D sequence or 1-D numpy array of strings"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])
            probe_idx = np.arange(10, dtype=np.int64)

            ordered_adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            misordered_adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], pca_components=4)
            self.assertNotEqual(tuple(misordered_adapter.samples), tuple(export.samples))

            baseline_ordered = ordered_adapter.clone_unfitted().fit_transform(probe_idx)
            baseline_misordered = misordered_adapter.clone_unfitted().fit_transform(probe_idx)

            captured_contexts: list[contextvars.Context] = []
            off_main_flags: list[bool] = []

            def _build_in_asyncio_worker(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
                del y_train

                def _worker():
                    off_main_flags.append(threading.current_thread() is not threading.main_thread())
                    if not captured_contexts:
                        captured_contexts.append(contextvars.copy_context())
                    enc = ordered_adapter.clone_unfitted()
                    return enc.fit_transform(train_idx), enc.transform(eval_idx), enc

                async def _run():
                    return await asyncio.to_thread(_worker)

                return asyncio.run(_run())

            arm_capture = CMP.ArmSpec(
                f"foundation_{ordered_adapter.exposure_audit_['model_family']}",
                "foundation",
                _build_in_asyncio_worker,
                exposure_audits=[ordered_adapter.exposure_audit_],
                sample_order=tuple(export.samples),
            )
            rep_cap, _ = CMP.compare_representations(
                export,
                "study-whole",
                42,
                [arm_capture],
                fold_file=fx["fold_file"],
            )
            self.assertEqual(len(rep_cap["arms"]), 1)
            self.assertTrue(off_main_flags and all(off_main_flags))
            self.assertEqual(len(captured_contexts), 1)
            saved_ctx = captured_contexts[0]

            # Main context is reset on return, so direct misordered read runs unchecked.
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())
            np.testing.assert_array_equal(
                misordered_adapter.clone_unfitted().fit_transform(probe_idx),
                baseline_misordered,
            )

            # Context copied on the asyncio worker during study-whole keeps the check after return,
            # both on the main thread and when invoked on a separate pool thread.
            with self.assertRaises(FT.FeatureError) as ctx_main:
                saved_ctx.run(lambda: misordered_adapter.clone_unfitted().fit_transform(probe_idx))
            self.assertIs(type(ctx_main.exception), FT.FeatureError)
            self.assertEqual(str(ctx_main.exception), expected_order_msg)
            self._assert_zero_id_single_line(str(ctx_main.exception), export.samples)

            with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
                with self.assertRaises(FT.FeatureError) as ctx_pool:
                    pool.submit(
                        saved_ctx.run,
                        lambda: misordered_adapter.clone_unfitted().fit_transform(probe_idx),
                    ).result()
            self.assertIs(type(ctx_pool.exception), FT.FeatureError)
            self.assertEqual(str(ctx_pool.exception), expected_order_msg)
            self._assert_zero_id_single_line(str(ctx_pool.exception), export.samples)

            # Invalid samples_ type is also refused in that retained copied context after return.
            bad_type_adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                pca_components=4,
            )
            bad_type_adapter.samples_ = array.array("B", export.samples[0].encode("ascii"))
            with self.assertRaises(FT.FeatureError) as ctx_bad_type:
                saved_ctx.run(lambda: bad_type_adapter.clone_unfitted().fit_transform(probe_idx))
            self.assertIs(type(ctx_bad_type.exception), FT.FeatureError)
            self.assertEqual(str(ctx_bad_type.exception), expected_invalid_msg)
            self._assert_zero_id_single_line(str(ctx_bad_type.exception), export.samples)

            # Ordered reads in that retained context still match baseline and main stays reset.
            np.testing.assert_array_equal(
                saved_ctx.run(lambda: ordered_adapter.clone_unfitted().fit_transform(probe_idx)),
                baseline_ordered,
            )
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_foundation_arm_snapshot_preserves_impute_missing_false_and_refuses_nan(self):
        expected_nan_msg = "non-finite values in training foundation matrix"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            export = CMP.ExportDataset(fx["export_dir"])

            adapter_clean = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                impute_missing=False,
                pca_components=4,
            )
            arm_clean = CMP.make_foundation_arm(adapter_clean)
            arm_name = arm_clean.name

            # Mutating the original adapter after make_foundation_arm must not flip the snapshot.
            adapter_clean.impute_missing = True
            adapter_clean._raw_matrix[0, 0] = np.nan

            rep_clean, st_clean = CMP.compare_representations(export, "lineage", 42, [arm_clean])
            self.assertEqual(len(rep_clean["arms"]), 1)
            self.assertTrue(len(st_clean[arm_name]) > 0)
            for fold_state in st_clean[arm_name]:
                self.assertFalse(fold_state["encoder"].impute_missing)

            # A snapshot taken with impute_missing=False on a matrix containing NaN cells
            # keeps impute_missing=False and refuses NaN even after the original is flipped to True.
            adapter_nan = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=export.meta,
                impute_missing=False,
                pca_components=4,
            )
            n_cols = adapter_nan._raw_matrix.shape[1]
            for row_i in range(0, adapter_nan._raw_matrix.shape[0], 4):
                adapter_nan._raw_matrix[row_i, row_i % n_cols] = np.nan
            self.assertTrue(bool(np.isnan(adapter_nan._raw_matrix).any()))

            arm_nan = CMP.make_foundation_arm(adapter_nan)
            adapter_nan.impute_missing = True

            with mock.patch.object(CMP, "fit_l2_logistic", wraps=CMP.fit_l2_logistic) as fit_spy:
                with self.assertRaises(FT.FeatureError) as ctx_nan:
                    CMP.compare_representations(export, "lineage", 42, [arm_nan])
            self.assertIs(type(ctx_nan.exception), FT.FeatureError)
            self.assertEqual(str(ctx_nan.exception), expected_nan_msg)
            self._assert_zero_id_single_line(str(ctx_nan.exception), export.samples)
            self.assertEqual(fit_spy.call_count, 0)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_packed_screen_matches_dense_with_ties_repeated_patterns_and_padding_bits(self):
        """Packed bit-word screening matches dense screening bit-for-bit across ties, duplicates, chunks, last bytes, and padding."""
        for n_samples, extra_rows, seed in ((67, 80, 101), (128, 120, 155), (131, 4120, 202)):
            with self.subTest(n_samples=n_samples, extra_rows=extra_rows):
                with tempfile.TemporaryDirectory() as td:
                    td_path = Path(td)
                    rng = np.random.default_rng(20261205 + seed)
                    n_outer = 3
                    n_inner = 3
                    words = (n_samples + 63) // 64
                    rem_bits = n_samples % 64
                    if n_samples == 128:
                        self.assertEqual(words * 64, n_samples)
                        self.assertEqual(rem_bits, 0)
                    else:
                        self.assertGreater(words * 64, n_samples)
                        self.assertGreater(rem_bits, 0)

                    samples = synthetic_sample_ids(n_samples, seed=seed)
                    n_lineages = 9
                    lineages = [f"lin-{i % n_lineages:02d}" for i in range(n_samples)]
                    outer = np.array([(i % n_lineages) % n_outer for i in range(n_samples)], dtype=np.int64)
                    y = np.array([(i % 2 == 0) for i in range(n_samples)], dtype=bool)
                    for flip_i in range(3, n_samples, 11):
                        y[flip_i] = not y[flip_i]

                    inner_plans: list[list[int | None]] = []
                    for f in range(n_outer):
                        tr_lins = sorted({lineages[i] for i in range(n_samples) if outer[i] != f})
                        lin_to_in = {lin: idx % n_inner for idx, lin in enumerate(tr_lins)}
                        inner_plans.append(
                            [None if outer[i] == f else lin_to_in[lineages[i]] for i in range(n_samples)]
                        )

                    plan_body = {
                        "scheme": "lineage",
                        "seed": 42,
                        "repeat": 0,
                        "repeat_seed": 42,
                        "k": n_outer,
                        "outer": [int(v) for v in outer],
                        "inner": inner_plans,
                        "holdouts": [{"gbt": [], "lasso": []} for _ in range(n_outer)],
                        "unavailable_reason": None,
                    }
                    plan_body["sha256"] = CMP.canonical_plan_sha256(plan_body)

                    # Construct columns targeting fold 0 training/eval boundaries, exact ties, last bytes, and repeated patterns.
                    floor = 3
                    tr_zero = np.flatnonzero(outer != 0)
                    ev_zero = np.flatnonzero(outer == 0)
                    tr_pos = tr_zero[y[tr_zero]]
                    tr_neg = tr_zero[~y[tr_zero]]
                    n_tr_zero = int(tr_zero.shape[0])

                    cols: list[np.ndarray] = []
                    # Exact high-scoring tie group: 8 distinct patterns with identical (a, b) on fold 0 train.
                    k_pos = max(floor + 2, int(tr_pos.shape[0]) - 2)
                    tie_patterns: list[np.ndarray] = []
                    for offset in range(8):
                        col = np.zeros(n_samples, dtype=np.uint8)
                        chosen_pos = np.roll(tr_pos, offset)[:k_pos]
                        col[chosen_pos] = 1
                        col[tr_neg[offset % tr_neg.shape[0]]] = 1
                        col[ev_zero[offset % ev_zero.shape[0]]] = 1
                        tie_patterns.append(col)

                    # Floor boundary columns on fold 0 training samples.
                    col_below_lo = np.zeros(n_samples, dtype=np.uint8)
                    col_below_lo[tr_pos[: floor - 1]] = 1

                    col_at_lo = np.zeros(n_samples, dtype=np.uint8)
                    col_at_lo[tr_pos[:floor]] = 1

                    col_at_hi = np.zeros(n_samples, dtype=np.uint8)
                    col_at_hi[tr_zero[: n_tr_zero - floor]] = 1

                    col_above_hi = np.zeros(n_samples, dtype=np.uint8)
                    col_above_hi[tr_zero[: n_tr_zero - floor + 1]] = 1

                    # Duplicate on fold 0 training that differs on fold 0 eval.
                    dup_train_base = tie_patterns[0].copy()
                    dup_train_eval_diff = dup_train_base.copy()
                    dup_train_eval_diff[ev_zero] = 1 - dup_train_eval_diff[ev_zero]

                    # Duplicate across all 0..n-1 samples that will differ ONLY in padding bits when rem_bits > 0.
                    dup_pad_base = tie_patterns[1].copy()
                    dup_pad_clone = dup_pad_base.copy()

                    # Interleave ties, boundaries, duplicates, and random columns across chunk boundaries.
                    cols.extend([col_below_lo, col_at_lo, col_at_hi, col_above_hi])
                    cols.append(dup_train_base)
                    dup_pad_base_row = len(cols)
                    cols.append(dup_pad_base)
                    for idx_t in range(4):
                        cols.append(tie_patterns[idx_t])

                    row_last_byte_idx: int | None = None
                    if n_samples == 128:
                        tr_w0_last = tr_zero[(tr_zero >= 56) & (tr_zero < 64)]
                        tr_w1_last = tr_zero[(tr_zero >= 120) & (tr_zero < 128)]
                        self.assertGreaterEqual(tr_w0_last.shape[0], floor)
                        self.assertGreaterEqual(tr_w1_last.shape[0], floor)
                        col_w0_last = np.zeros(n_samples, dtype=np.uint8)
                        col_w0_last[tr_w0_last] = 1
                        cols.append(col_w0_last)
                        col_w1_last = np.zeros(n_samples, dtype=np.uint8)
                        col_w1_last[tr_w1_last] = 1
                        row_last_byte_idx = len(cols)
                        cols.append(col_w1_last)

                    bg_first = (rng.random((n_samples, extra_rows // 2)) < 0.45).astype(np.uint8)
                    for j in range(bg_first.shape[1]):
                        cols.append(bg_first[:, j])

                    # Place second half of ties and later duplicates after background rows (across chunks).
                    cols.append(dup_train_eval_diff)
                    dup_pad_clone_row = len(cols)
                    cols.append(dup_pad_clone)
                    cols.append(col_at_lo.copy())
                    for idx_t in range(4, 8):
                        cols.append(tie_patterns[idx_t])

                    bg_second = (rng.random((n_samples, extra_rows - bg_first.shape[1])) < 0.45).astype(np.uint8)
                    for j in range(bg_second.shape[1]):
                        cols.append(bg_second[:, j])

                    # Place a uniquely top-scoring candidate at the highest row index so it must be kept in top-k.
                    col_last_best = np.zeros(n_samples, dtype=np.uint8)
                    col_last_best[tr_pos] = 1
                    last_best_row = len(cols)
                    cols.append(col_last_best)

                    X_bin = np.column_stack(cols).astype(np.uint8)
                    m_rows = int(X_bin.shape[1])
                    self.assertEqual(last_best_row, m_rows - 1)

                    # Pack rows into uint64 words and explicitly plant non-zero padding bits >= n_samples when present.
                    packed_u8 = np.packbits(X_bin.T, axis=1, bitorder="little")
                    pad_bytes = words * 8 - packed_u8.shape[1]
                    if pad_bytes > 0:
                        packed_u8 = np.concatenate(
                            [packed_u8, np.zeros((m_rows, pad_bytes), dtype=np.uint8)],
                            axis=1,
                        )
                    packed_u8 = np.ascontiguousarray(packed_u8, dtype=np.uint8)
                    packed_u64 = np.ascontiguousarray(packed_u8.view("<u8"), dtype="<u8")
                    if rem_bits > 0:
                        pad_mask = np.uint64(~((1 << rem_bits) - 1) & 0xFFFFFFFFFFFFFFFF)
                        self.assertNotEqual(int(pad_mask), 0)
                        # Plant all-ones padding on floor-boundary rows and alternating patterns across all rows.
                        packed_u64[0:4, -1] |= pad_mask
                        for r_i in range(4, m_rows):
                            if r_i % 2 == 0:
                                packed_u64[r_i, -1] |= pad_mask
                            else:
                                low_pad_bit = np.uint64(1) << np.uint64(rem_bits)
                                packed_u64[r_i, -1] |= low_pad_bit
                        # Ensure dup_pad_base and dup_pad_clone have different padding bits.
                        packed_u64[dup_pad_base_row, -1] = (
                            packed_u64[dup_pad_base_row, -1] & ~pad_mask
                        ) | (np.uint64(1) << np.uint64(rem_bits))
                        packed_u64[dup_pad_clone_row, -1] = (
                            packed_u64[dup_pad_clone_row, -1] & ~pad_mask
                        ) | pad_mask

                    export_dir = td_path / f"exp_{n_samples}"
                    export_dir.mkdir(parents=True, exist_ok=True)
                    mbytes = packed_u64.tobytes()
                    (export_dir / "matrix.bin").write_bytes(mbytes)
                    meta = {
                        "format": "grm-dataset-export-v1",
                        "evaluation_revision": 14,
                        "id": f"synthetic_species__packed_{n_samples}",
                        "input_fingerprint": hashlib.sha256(f"fp-packed-{n_samples}".encode("utf-8")).hexdigest(),
                        "screened_features": 4000,
                        "folds": n_outer,
                        "inner_folds": n_inner,
                        "seed": 42,
                        "min_support": floor,
                        "samples": samples,
                        "resistant": [bool(v) for v in y],
                        "lineage": lineages,
                        "duplicates": [],
                        "rows": m_rows,
                        "cols": n_samples,
                        "words": words,
                        "matrix_sha256": hashlib.sha256(mbytes).hexdigest(),
                        "splits": [{"plan": plan_body, "screens": []}],
                    }
                    (export_dir / "dataset.json").write_text(
                        json.dumps(meta, sort_keys=True, indent=2) + "\n",
                        encoding="utf-8",
                    )

                    # Verify ExportDataset.__init__, make_kmer31_arm, and compare_representations never access kmer_dense.
                    with mock.patch.object(
                        CMP.ExportDataset,
                        "kmer_dense",
                        new_callable=mock.PropertyMock,
                        side_effect=AssertionError("kmer_dense must not be accessed"),
                    ):
                        with CMP.ExportDataset(export_dir) as no_dense_exp:
                            self.assertIsInstance(no_dense_exp.kmer_packed, np.ndarray)
                            self.assertNotIsInstance(no_dense_exp.kmer_packed, np.memmap)
                            self.assertFalse(no_dense_exp.kmer_packed.flags.writeable)
                            with self.assertRaises(ValueError):
                                no_dense_exp.kmer_packed[0, 0] = 1
                            with self.assertRaises(ValueError):
                                no_dense_exp.kmer_packed.flags.writeable = True
                            with self.assertRaises(ValueError):
                                no_dense_exp.kmer_packed.setflags(write=True)
                            arm_no_dense = CMP.make_kmer31_arm(no_dense_exp, floor=floor, max_features=6)
                            rep_packed, _ = CMP.compare_representations(
                                no_dense_exp,
                                "lineage",
                                42,
                                [arm_no_dense],
                                lambda_grid=(0.1, 1.0, 10.0),
                            )

                    with CMP.ExportDataset(export_dir) as export:
                        np.testing.assert_array_equal(export.kmer_dense, X_bin)
                        _, folds, loaded_floor, _ = CMP.load_folds(export, "lineage", 42)
                        self.assertEqual(loaded_floor, floor)

                        # Compare packed vs dense screening and Kmer31FoldEncoder on every outer fold.
                        for fo in folds:
                            tr_idx = np.flatnonzero(fo["train"])
                            ev_idx = np.flatnonzero(fo["test"])
                            y_tr = export.y[tr_idx]
                            for max_feat in (4, 12, 200):
                                dense_cols = CMP._chi_square_screen(X_bin[tr_idx], y_tr, floor, max_feat)
                                packed_cols = CMP._chi_square_screen_packed(
                                    export.kmer_packed,
                                    export.n,
                                    tr_idx,
                                    y_tr,
                                    floor,
                                    max_feat,
                                )
                                np.testing.assert_array_equal(packed_cols, dense_cols)
                                if fo["fold"] == 0:
                                    self.assertIn(last_best_row, packed_cols.tolist())
                                    if row_last_byte_idx is not None and max_feat == 200:
                                        self.assertIn(row_last_byte_idx, packed_cols.tolist())

                                # Also verify small chunk boundaries splitting ties and repeated patterns.
                                with mock.patch.object(CMP, "_SCREEN_ROW_CHUNK", 17):
                                    chunked_cols = CMP._chi_square_screen_packed(
                                        export.kmer_packed,
                                        export.n,
                                        tr_idx,
                                        y_tr,
                                        floor,
                                        max_feat,
                                    )
                                np.testing.assert_array_equal(chunked_cols, dense_cols)

                                # Verify packed and dense encoders match bit for bit.
                                enc_packed = CMP.Kmer31FoldEncoder(
                                    kmer_packed=export.kmer_packed,
                                    n_samples=export.n,
                                    floor=floor,
                                    max_features=max_feat,
                                ).fit(tr_idx, y_tr)
                                enc_dense = CMP.Kmer31FoldEncoder(
                                    X_bin,
                                    floor=floor,
                                    max_features=max_feat,
                                ).fit(tr_idx, y_tr)
                                np.testing.assert_array_equal(enc_packed.selected_cols_, enc_dense.selected_cols_)
                                self.assertEqual(enc_packed.mean_.tobytes(), enc_dense.mean_.tobytes())
                                self.assertEqual(enc_packed.scale_.tobytes(), enc_dense.scale_.tobytes())
                                self.assertEqual(enc_packed.state_fingerprint(), enc_dense.state_fingerprint())
                                self.assertEqual(
                                    enc_packed.transform(tr_idx).tobytes(),
                                    enc_dense.transform(tr_idx).tobytes(),
                                )
                                self.assertEqual(
                                    enc_packed.transform(ev_idx).tobytes(),
                                    enc_dense.transform(ev_idx).tobytes(),
                                )

                        # On the smaller export, also verify exact deduplication under forced 128-bit hash collisions.
                        if n_samples == 67:
                            with mock.patch.object(
                                CMP,
                                "_row_hash_u64",
                                side_effect=lambda arr: np.zeros((arr.shape[0], 2), dtype=np.uint64),
                            ):
                                collided_cols = CMP._chi_square_screen_packed(
                                    export.kmer_packed,
                                    export.n,
                                    tr_zero,
                                    export.y[tr_zero],
                                    floor,
                                    200,
                                )
                            expected_cols = CMP._chi_square_screen(X_bin[tr_zero], export.y[tr_zero], floor, 200)
                            np.testing.assert_array_equal(collided_cols, expected_cols)

                        # Compare full compare_representations JSON output byte for byte against dense encoder.
                        def _build_dense(tr_idx: np.ndarray, ev_idx: np.ndarray, y_tr: np.ndarray):
                            enc = CMP.Kmer31FoldEncoder(X_bin, floor=floor, max_features=6).fit(tr_idx, y_tr)
                            return enc.transform(tr_idx), enc.transform(ev_idx), enc

                        dense_arm = CMP.ArmSpec(name="kmer31", kind="kmer31", build_fn=_build_dense)
                        rep_dense, _ = CMP.compare_representations(
                            export,
                            "lineage",
                            42,
                            [dense_arm],
                            lambda_grid=(0.1, 1.0, 10.0),
                        )
                        self.assertEqual(CMP.dump_report(rep_packed), CMP.dump_report(rep_dense))

                    # Empty matrix.bin (rows == 0) must load, screen, and run cleanly as null-fit.
                    if n_samples == 67:
                        empty_dir = td_path / "exp_empty"
                        empty_dir.mkdir(parents=True, exist_ok=True)
                        (empty_dir / "matrix.bin").write_bytes(b"")
                        empty_meta = copy.deepcopy(meta)
                        empty_meta["rows"] = 0
                        empty_meta["matrix_sha256"] = hashlib.sha256(b"").hexdigest()
                        (empty_dir / "dataset.json").write_text(
                            json.dumps(empty_meta, sort_keys=True, indent=2) + "\n",
                            encoding="utf-8",
                        )
                        with CMP.ExportDataset(empty_dir) as empty_exp:
                            self.assertEqual(empty_exp.n_rows, 0)
                            self.assertIsInstance(empty_exp.kmer_packed, np.ndarray)
                            self.assertNotIsInstance(empty_exp.kmer_packed, np.memmap)
                            self.assertEqual(empty_exp.kmer_packed.shape, (0, words))
                            self.assertFalse(empty_exp.kmer_packed.flags.writeable)
                            with self.assertRaises(ValueError):
                                empty_exp.kmer_packed.flags.writeable = True
                            with self.assertRaises(ValueError):
                                empty_exp.kmer_packed.setflags(write=True)
                            self.assertEqual(empty_exp.kmer_dense.shape, (n_samples, 0))
                            empty_cols = CMP._chi_square_screen_packed(
                                empty_exp.kmer_packed,
                                empty_exp.n,
                                tr_zero,
                                empty_exp.y[tr_zero],
                                floor,
                                10,
                            )
                            self.assertEqual(empty_cols.shape, (0,))
                            rep_empty, _ = CMP.compare_representations(
                                empty_exp,
                                "lineage",
                                42,
                                [CMP.make_kmer31_arm(empty_exp, floor=floor, max_features=10)],
                                lambda_grid=(1.0,),
                            )
                            self.assertEqual(rep_empty["arms"][0]["null_fit_folds"], n_outer)
                            self.assertTrue(all(f["n_features"] == 0 for f in rep_empty["arms"][0]["folds"]))

    def test_packed_export_and_kmer_screen_cap_peak_memory(self):
        """Loading and screening a 120,000 x 1,024 packed matrix stays under the peak resident memory cap."""
        with tempfile.TemporaryDirectory() as td:
            export_dir = Path(td) / "packed_mem_export"
            export_dir.mkdir(parents=True, exist_ok=True)
            n_samples = 1024
            words = n_samples // 64
            m_rows = 120_000
            chunk_rows = 10_000
            rng = np.random.default_rng(20261205)
            hasher = hashlib.sha256()
            with open(export_dir / "matrix.bin", "wb") as fh:
                for _ in range(m_rows // chunk_rows):
                    block = rng.bytes(chunk_rows * words * 8)
                    fh.write(block)
                    hasher.update(block)

            samples = synthetic_sample_ids(n_samples, seed=77)
            y = [(i % 2 == 0) for i in range(n_samples)]
            meta = {
                "format": "grm-dataset-export-v1",
                "evaluation_revision": 14,
                "id": "synthetic_species__packed_mem_cap",
                "input_fingerprint": hashlib.sha256(b"packed-mem-cap").hexdigest(),
                "screened_features": 64,
                "folds": 1,
                "inner_folds": 3,
                "seed": 42,
                "min_support": 5,
                "samples": samples,
                "resistant": y,
                "duplicates": [],
                "rows": m_rows,
                "cols": n_samples,
                "words": words,
                "matrix_sha256": hasher.hexdigest(),
                "splits": [],
            }
            (export_dir / "dataset.json").write_text(
                json.dumps(meta, sort_keys=True, indent=2) + "\n",
                encoding="utf-8",
            )

            child_script = (
                "import importlib.util, json, os, sys\n"
                "import numpy as np\n"
                "export_dir, compare_path = sys.argv[1], sys.argv[2]\n"
                "spec = importlib.util.spec_from_file_location('cmp_mem_probe', compare_path)\n"
                "mod = importlib.util.module_from_spec(spec)\n"
                "sys.modules['cmp_mem_probe'] = mod\n"
                "spec.loader.exec_module(mod)\n"
                "def _deny_dense(self):\n"
                "    raise AssertionError('kmer_dense must not be accessed')\n"
                "mod.ExportDataset.kmer_dense = property(_deny_dense)\n"
                "with mod.ExportDataset(export_dir) as exp:\n"
                "    assert isinstance(exp.kmer_packed, np.ndarray)\n"
                "    assert not isinstance(exp.kmer_packed, np.memmap)\n"
                "    assert exp.kmer_packed.flags.writeable is False\n"
                "    try:\n"
                "        exp.kmer_packed.flags.writeable = True\n"
                "    except ValueError:\n"
                "        pass\n"
                "    else:\n"
                "        raise AssertionError('kmer_packed.flags.writeable must not flip to True')\n"
                "    try:\n"
                "        exp.kmer_packed.setflags(write=True)\n"
                "    except ValueError:\n"
                "        pass\n"
                "    else:\n"
                "        raise AssertionError('kmer_packed.setflags(write=True) must raise ValueError')\n"
                "    assert exp.kmer_packed.shape == (120000, 16)\n"
                "    arm = mod.make_kmer31_arm(exp, floor=5, max_features=64)\n"
                "    tr_idx = np.arange(768, dtype=np.int64)\n"
                "    ev_idx = np.arange(768, 1024, dtype=np.int64)\n"
                "    X_tr, X_ev, enc = arm.fit_transform_pair(tr_idx, ev_idx, exp.y[tr_idx])\n"
                "peak_kib = None\n"
                "status_path = '/proc/self/status'\n"
                "if not os.path.isfile(status_path):\n"
                "    raise RuntimeError('Linux /proc/self/status is unavailable for VmHWM measurement')\n"
                "with open(status_path, encoding='utf-8') as sf:\n"
                "    for line in sf:\n"
                "        if line.startswith('VmHWM:'):\n"
                "            peak_kib = int(line.split()[1])\n"
                "            break\n"
                "if peak_kib is None:\n"
                "    raise RuntimeError('VmHWM entry missing from /proc/self/status')\n"
                "print(json.dumps({\n"
                "    'peak_rss_kib': peak_kib,\n"
                "    'tr_shape': list(X_tr.shape),\n"
                "    'ev_shape': list(X_ev.shape),\n"
                "    'n_selected': int(enc.selected_cols_.shape[0]),\n"
                "}))\n"
            )
            done = subprocess.run(
                [sys.executable, "-I", "-B", "-W", "error", "-c", child_script, str(export_dir), str(SCRIPTS_DIR / "compare.py")],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done.returncode, 0, msg=done.stderr)
            payload = json.loads(done.stdout)
            self.assertEqual(payload["tr_shape"], [768, 64])
            self.assertEqual(payload["ev_shape"], [256, 64])
            self.assertEqual(payload["n_selected"], 64)
            peak_kib = int(payload["peak_rss_kib"])
            cap_kib = 110 * 1024
            self.assertGreater(peak_kib, 0)
            self.assertLess(
                peak_kib,
                cap_kib,
                f"peak RSS {peak_kib / 1024.0:.2f} MiB exceeded {cap_kib / 1024.0:.0f} MiB cap",
            )

    def test_main_private_buffer_survives_in_place_sandwich_write_and_truncation(self):
        """Private read-only buffer isolates fits from in-place sandwich writes and post-load truncation."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, n_kmers=2048)
            orig_meta = (fx["export_dir"] / "dataset.json").read_bytes()
            orig_mat = (fx["export_dir"] / "matrix.bin").read_bytes()
            self.assertEqual(len(orig_mat), 2048 * 8)

            base_out = td_path / "baseline_private_report.json"
            with mock.patch.object(sys, "stdout", io.StringIO()), mock.patch.object(sys, "stderr", io.StringIO()):
                rc_base = CMP.main([
                    "run",
                    "--export",
                    str(fx["export_dir"]),
                    "--scheme",
                    "lineage",
                    "--seed",
                    "42",
                    "--out",
                    str(base_out),
                ])
            self.assertEqual(rc_base, 0)
            baseline_bytes = base_out.read_bytes()
            baseline_doc = json.loads(baseline_bytes.decode("utf-8"))
            self.assertEqual(baseline_doc["arms"][0]["null_fit_folds"], 0)
            self.assertGreater(baseline_doc["arms"][0]["folds"][0]["n_features"], 0)

            # Case 1: overwrite matrix.bin in place during fits and restore original bytes before main() returns.
            with self.subTest(case="in_place_sandwich_write"):
                exp_sandwich = td_path / "exp_sandwich"
                exp_sandwich.mkdir(parents=True, exist_ok=True)
                (exp_sandwich / "dataset.json").write_bytes(orig_meta)
                mpath_sandwich = exp_sandwich / "matrix.bin"
                mpath_sandwich.write_bytes(orig_mat)
                out_sandwich = td_path / "out_sandwich.json"
                zero_mat = b"\x00" * len(orig_mat)

                real_compare = CMP.compare_representations
                sandwiched = [False]

                def _compare_with_sandwich_write(*args, **kwargs):
                    with open(mpath_sandwich, "r+b") as fh:
                        fh.write(zero_mat)
                        fh.flush()
                    try:
                        return real_compare(*args, **kwargs)
                    finally:
                        with open(mpath_sandwich, "r+b") as fh:
                            fh.write(orig_mat)
                            fh.flush()
                        sandwiched[0] = True

                err_buf = io.StringIO()
                out_buf = io.StringIO()
                with mock.patch.object(CMP, "compare_representations", side_effect=_compare_with_sandwich_write):
                    with mock.patch.object(sys, "stderr", err_buf), mock.patch.object(sys, "stdout", out_buf):
                        rc_sandwich = CMP.main([
                            "run",
                            "--export",
                            str(exp_sandwich),
                            "--scheme",
                            "lineage",
                            "--seed",
                            "42",
                            "--out",
                            str(out_sandwich),
                        ])
                self.assertTrue(sandwiched[0])
                self.assertEqual(rc_sandwich, 0, err_buf.getvalue())
                self.assertEqual(err_buf.getvalue(), "")
                self.assertEqual(out_sandwich.read_bytes(), baseline_bytes)
                self.assertEqual(mpath_sandwich.read_bytes(), orig_mat)

            # Case 2: truncate matrix.bin to half right after load in a child process (no signal 7 crash).
            with self.subTest(case="post_load_truncate_half"):
                exp_trunc = td_path / "exp_truncate"
                exp_trunc.mkdir(parents=True, exist_ok=True)
                (exp_trunc / "dataset.json").write_bytes(orig_meta)
                mpath_trunc = exp_trunc / "matrix.bin"
                mpath_trunc.write_bytes(orig_mat)
                out_trunc = td_path / "out_truncate.json"
                half_size = len(orig_mat) // 2

                trunc_script = (
                    "import importlib.util, os, sys\n"
                    "export_dir, out_path, compare_path, mpath_str, half_str = sys.argv[1:6]\n"
                    "half_size = int(half_str)\n"
                    "spec = importlib.util.spec_from_file_location('cmp_trunc_probe', compare_path)\n"
                    "mod = importlib.util.module_from_spec(spec)\n"
                    "sys.modules['cmp_trunc_probe'] = mod\n"
                    "spec.loader.exec_module(mod)\n"
                    "real_compare = mod.compare_representations\n"
                    "def _compare_after_truncate(*args, **kwargs):\n"
                    "    os.truncate(mpath_str, half_size)\n"
                    "    return real_compare(*args, **kwargs)\n"
                    "mod.compare_representations = _compare_after_truncate\n"
                    "rc = mod.main([\n"
                    "    'run', '--export', export_dir, '--scheme', 'lineage', '--seed', '42', '--out', out_path,\n"
                    "])\n"
                    "sys.exit(rc)\n"
                )
                done_trunc = subprocess.run(
                    [
                        sys.executable,
                        "-I",
                        "-B",
                        "-W",
                        "error",
                        "-c",
                        trunc_script,
                        str(exp_trunc),
                        str(out_trunc),
                        str(SCRIPTS_DIR / "compare.py"),
                        str(mpath_trunc),
                        str(half_size),
                    ],
                    capture_output=True,
                    text=True,
                    check=False,
                    timeout=15,
                )
                self.assertEqual(
                    done_trunc.returncode,
                    0,
                    msg=f"rc={done_trunc.returncode}, stderr={done_trunc.stderr!r}",
                )
                self.assertEqual(done_trunc.stderr, "")
                self.assertEqual(out_trunc.read_bytes(), baseline_bytes)
                self.assertEqual(mpath_trunc.stat().st_size, half_size)

    def test_main_survives_atomic_rename_over_matrix_during_load_and_after_load(self):
        """Atomic rename of a different-size file over matrix.bin right after os.open or after load keeps the checked bytes."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            orig_meta = (fx["export_dir"] / "dataset.json").read_bytes()
            orig_mat = (fx["export_dir"] / "matrix.bin").read_bytes()
            decoy_diff = bytes(b ^ 0xFF for b in orig_mat) + (b"\x55" * 17)
            self.assertNotEqual(len(orig_mat), len(decoy_diff))

            base_out = td_path / "baseline_report.json"
            with mock.patch.object(sys, "stdout", io.StringIO()), mock.patch.object(sys, "stderr", io.StringIO()):
                rc_base = CMP.main([
                    "run",
                    "--export",
                    str(fx["export_dir"]),
                    "--scheme",
                    "lineage",
                    "--seed",
                    "42",
                    "--out",
                    str(base_out),
                ])
            self.assertEqual(rc_base, 0)
            baseline_bytes = base_out.read_bytes()

            # Case A: atomic rename of a different-size file over matrix.bin after load (during fit).
            exp_after = td_path / "exp_rename_after"
            exp_after.mkdir(parents=True, exist_ok=True)
            (exp_after / "dataset.json").write_bytes(orig_meta)
            mpath_after = exp_after / "matrix.bin"
            mpath_after.write_bytes(orig_mat)
            decoy_after = td_path / "decoy_after.bin"
            decoy_after.write_bytes(decoy_diff)
            out_after = td_path / "report_rename_after.json"

            real_compare = CMP.compare_representations
            renamed_after = [False]

            def _compare_with_rename(*args, **kwargs):
                os.replace(decoy_after, mpath_after)
                renamed_after[0] = True
                return real_compare(*args, **kwargs)

            with mock.patch.object(CMP, "compare_representations", side_effect=_compare_with_rename):
                with mock.patch.object(sys, "stdout", io.StringIO()), mock.patch.object(sys, "stderr", io.StringIO()):
                    rc_after = CMP.main([
                        "run",
                        "--export",
                        str(exp_after),
                        "--scheme",
                        "lineage",
                        "--seed",
                        "42",
                        "--out",
                        str(out_after),
                    ])
            self.assertTrue(renamed_after[0])
            self.assertEqual(rc_after, 0)
            self.assertEqual(out_after.read_bytes(), baseline_bytes)
            self.assertEqual(mpath_after.read_bytes(), decoy_diff)

            # Case B: atomic rename of a different-size file right after os.open (before fstat and read).
            exp_race = td_path / "exp_rename_during_open"
            exp_race.mkdir(parents=True, exist_ok=True)
            (exp_race / "dataset.json").write_bytes(orig_meta)
            mpath_race = exp_race / "matrix.bin"
            mpath_race.write_bytes(orig_mat)
            decoy_race = td_path / "decoy_race.bin"
            decoy_race.write_bytes(decoy_diff)
            out_race = td_path / "report_rename_during_open.json"

            real_open = os.open
            renamed_race = [False]

            def _open_then_rename(path, *args, **kwargs):
                fd = real_open(path, *args, **kwargs)
                if not renamed_race[0] and os.fspath(path) == str(mpath_race):
                    renamed_race[0] = True
                    os.replace(decoy_race, mpath_race)
                return fd

            with mock.patch.object(CMP.os, "open", side_effect=_open_then_rename):
                with mock.patch.object(sys, "stdout", io.StringIO()), mock.patch.object(sys, "stderr", io.StringIO()):
                    rc_race = CMP.main([
                        "run",
                        "--export",
                        str(exp_race),
                        "--scheme",
                        "lineage",
                        "--seed",
                        "42",
                        "--out",
                        str(out_race),
                    ])
            self.assertTrue(renamed_race[0])
            self.assertEqual(rc_race, 0)
            self.assertEqual(out_race.read_bytes(), baseline_bytes)
            self.assertEqual(mpath_race.read_bytes(), decoy_diff)

    def test_export_close_keeps_fitted_encoder_and_packed_view_safe_in_child_process(self):
        """Closing ExportDataset keeps fitted encoders valid while refusing post-close dataset access and arm creation."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            with CMP.ExportDataset(fx["export_dir"]) as ref_exp:
                _, folds, floor, _ = CMP.load_folds(ref_exp, "lineage", 42)
                tr_idx = np.flatnonzero(folds[0]["train"])
                ev_idx = np.flatnonzero(folds[0]["test"])
                dense_ref = ref_exp.kmer_dense
                packed_ref_sha = hashlib.sha256(
                    np.ascontiguousarray(ref_exp.kmer_packed, dtype="<u8").tobytes()
                ).hexdigest()
                enc_ref = CMP.Kmer31FoldEncoder(dense_ref, floor=floor, max_features=12).fit(
                    tr_idx, ref_exp.y[tr_idx]
                )
                expected_sel = enc_ref.selected_cols_.tolist()
                expected_ev_sha = hashlib.sha256(
                    np.ascontiguousarray(enc_ref.transform(ev_idx), dtype="<f8").tobytes()
                ).hexdigest()

            child_script = (
                "import gc, hashlib, importlib.util, json, sys\n"
                "import numpy as np\n"
                "export_dir, compare_path = sys.argv[1], sys.argv[2]\n"
                "spec = importlib.util.spec_from_file_location('cmp_close_probe', compare_path)\n"
                "mod = importlib.util.module_from_spec(spec)\n"
                "sys.modules['cmp_close_probe'] = mod\n"
                "spec.loader.exec_module(mod)\n"
                "with mod.ExportDataset(export_dir) as ds:\n"
                "    _, folds, floor, _ = mod.load_folds(ds, 'lineage', 42)\n"
                "    tr_idx = np.flatnonzero(folds[0]['train'])\n"
                "    ev_idx = np.flatnonzero(folds[0]['test'])\n"
                "    held_packed = ds.kmer_packed\n"
                "    arm_before = mod.make_kmer31_arm(ds, floor=floor, max_features=12)\n"
                "    enc = mod.Kmer31FoldEncoder(\n"
                "        kmer_packed=ds.kmer_packed, n_samples=ds.n, floor=floor, max_features=12\n"
                "    ).fit(tr_idx, ds.y[tr_idx])\n"
                "ds.close()\n"
                "closed_msgs = []\n"
                "for fn in (\n"
                "    lambda: ds.kmer_packed,\n"
                "    lambda: ds.kmer_dense,\n"
                "    lambda: mod.make_kmer31_arm(ds, floor=floor, max_features=12),\n"
                "    lambda: arm_before.fit_transform_pair(tr_idx, ev_idx, ds.y[tr_idx]),\n"
                "):\n"
                "    try:\n"
                "        fn()\n"
                "    except ValueError as exc:\n"
                "        closed_msgs.append(str(exc))\n"
                "    else:\n"
                "        raise AssertionError('closed ExportDataset access must raise ValueError')\n"
                "gc.collect()\n"
                "got_ev = enc.transform(ev_idx)\n"
                "ev_sha = hashlib.sha256(np.ascontiguousarray(got_ev, dtype='<f8').tobytes()).hexdigest()\n"
                "packed_sha = hashlib.sha256(np.ascontiguousarray(held_packed, dtype='<u8').tobytes()).hexdigest()\n"
                "selected = enc.selected_cols_.tolist()\n"
                "del got_ev, enc, held_packed, arm_before, ds\n"
                "gc.collect()\n"
                "print(json.dumps({\n"
                "    'selected': selected,\n"
                "    'ev_sha': ev_sha,\n"
                "    'packed_sha': packed_sha,\n"
                "    'closed_msgs': closed_msgs,\n"
                "}))\n"
            )
            done = subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-B",
                    "-W",
                    "error",
                    "-c",
                    child_script,
                    str(fx["export_dir"]),
                    str(SCRIPTS_DIR / "compare.py"),
                ],
                capture_output=True,
                text=True,
                check=False,
                timeout=15,
            )
            self.assertEqual(done.returncode, 0, msg=f"rc={done.returncode}, stderr={done.stderr!r}")
            self.assertEqual(done.stderr, "")
            payload = json.loads(done.stdout)
            self.assertEqual(payload["selected"], expected_sel)
            self.assertEqual(payload["ev_sha"], expected_ev_sha)
            self.assertEqual(payload["packed_sha"], packed_ref_sha)
            self.assertEqual(payload["closed_msgs"], ["ExportDataset is closed"] * 4)

    def test_matrix_sha256_multi_block_and_make_kmer31_arm_exact_floor_and_readonly(self):
        """Multi-block SHA-256 hashes all blocks, kmer_packed refuses writeable flip-back, and make_kmer31_arm keeps exact floor support."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = (fx["export_dir"] / "dataset.json").read_bytes()
            base_mat = (fx["export_dir"] / "matrix.bin").read_bytes()
            self.assertGreater(len(base_mat), 256)

            # Part A: multi-block hashing with small block size (64 bytes on >256-byte matrix.bin).
            out_intact = td_path / "out_multiblock_ok.json"
            with mock.patch.object(CMP, "_MATRIX_STREAM_BYTES", 64):
                with CMP.ExportDataset(fx["export_dir"]) as ds_ok:
                    self.assertIsInstance(ds_ok.kmer_packed, np.ndarray)
                    self.assertNotIsInstance(ds_ok.kmer_packed, np.memmap)
                    self.assertFalse(ds_ok.kmer_packed.flags.writeable)
                    with self.assertRaises(ValueError):
                        ds_ok.kmer_packed[0, 0] = 1
                    with self.assertRaises(ValueError):
                        ds_ok.kmer_packed.flags.writeable = True
                    with self.assertRaises(ValueError):
                        ds_ok.kmer_packed.setflags(write=True)
                with mock.patch.object(sys, "stdout", io.StringIO()), mock.patch.object(sys, "stderr", io.StringIO()):
                    rc_ok = CMP.main([
                        "run",
                        "--export",
                        str(fx["export_dir"]),
                        "--scheme",
                        "lineage",
                        "--seed",
                        "42",
                        "--out",
                        str(out_intact),
                    ])
            self.assertEqual(rc_ok, 0)
            self.assertTrue(out_intact.exists())

            for tag, flip_pos in (("after_block_first", 200), ("final_byte", len(base_mat) - 1)):
                with self.subTest(multi_block_flip=tag):
                    bad_dir = td_path / f"exp_flip_{tag}"
                    bad_dir.mkdir(parents=True, exist_ok=True)
                    (bad_dir / "dataset.json").write_bytes(base_meta)
                    flipped = bytearray(base_mat)
                    flipped[flip_pos] ^= 0x01
                    (bad_dir / "matrix.bin").write_bytes(bytes(flipped))
                    out_bad = td_path / f"out_flip_{tag}.json"
                    err_buf = io.StringIO()
                    with mock.patch.object(CMP, "_MATRIX_STREAM_BYTES", 64):
                        with self.assertRaisesRegex(CMP.Refuse, "matrix.bin sha256 mismatch"):
                            CMP.ExportDataset(bad_dir)
                        with mock.patch.object(sys, "stderr", err_buf), mock.patch.object(sys, "stdout", io.StringIO()):
                            rc_bad = CMP.main([
                                "run",
                                "--export",
                                str(bad_dir),
                                "--scheme",
                                "lineage",
                                "--seed",
                                "42",
                                "--out",
                                str(out_bad),
                            ])
                    self.assertEqual(rc_bad, 1)
                    self.assertIn("matrix.bin sha256 mismatch", err_buf.getvalue())
                    self.assertNotIn("Traceback", err_buf.getvalue())
                    self.assertFalse(out_bad.exists())

            # Part B: make_kmer31_arm keeps a predictive row whose training support equals the exact min_support floor.
            meta_doc = json.loads(base_meta.decode("utf-8"))
            n_samples = len(meta_doc["samples"])
            words = (n_samples + 63) // 64
            y = np.array(meta_doc["resistant"], dtype=bool)
            outer = np.array(meta_doc["splits"][0]["plan"]["outer"], dtype=np.int64)
            floor = int(meta_doc["min_support"])
            tr_idx = np.flatnonzero(outer != 0)
            ev_idx = np.flatnonzero(outer == 0)
            tr_pos = tr_idx[y[tr_idx]]
            tr_neg = tr_idx[~y[tr_idx]]
            n_tr = int(tr_idx.shape[0])

            col_below = np.zeros(n_samples, dtype=np.uint8)
            col_below[tr_pos[: floor - 1]] = 1

            col_exact_lo = np.zeros(n_samples, dtype=np.uint8)
            col_exact_lo[tr_pos[:floor]] = 1

            col_exact_hi = np.zeros(n_samples, dtype=np.uint8)
            col_exact_hi[tr_idx] = 1
            col_exact_hi[tr_neg[:floor]] = 0

            col_above = np.zeros(n_samples, dtype=np.uint8)
            col_above[tr_idx] = 1
            col_above[tr_neg[: floor - 1]] = 0

            col_mid = np.zeros(n_samples, dtype=np.uint8)
            col_mid[tr_pos[: floor + 3]] = 1

            X_floor = np.column_stack([col_below, col_exact_lo, col_exact_hi, col_above, col_mid]).astype(np.uint8)
            floor_bytes = _pack_binary_matrix(X_floor)
            floor_dir = td_path / "exp_exact_floor"
            floor_dir.mkdir(parents=True, exist_ok=True)
            (floor_dir / "matrix.bin").write_bytes(floor_bytes)
            floor_meta = copy.deepcopy(meta_doc)
            floor_meta["rows"] = int(X_floor.shape[1])
            floor_meta["words"] = words
            floor_meta["matrix_sha256"] = hashlib.sha256(floor_bytes).hexdigest()
            (floor_dir / "dataset.json").write_text(
                json.dumps(floor_meta, sort_keys=True, indent=2) + "\n",
                encoding="utf-8",
            )

            with CMP.ExportDataset(floor_dir) as floor_exp:
                self.assertIsInstance(floor_exp.kmer_packed, np.ndarray)
                self.assertNotIsInstance(floor_exp.kmer_packed, np.memmap)
                self.assertFalse(floor_exp.kmer_packed.flags.writeable)
                with self.assertRaises(ValueError):
                    floor_exp.kmer_packed[0, 0] = 1
                with self.assertRaises(ValueError):
                    floor_exp.kmer_packed.flags.writeable = True
                with self.assertRaises(ValueError):
                    floor_exp.kmer_packed.setflags(write=True)
                arm_floor = CMP.make_kmer31_arm(floor_exp, floor=floor, max_features=10)
                X_tr_arm, X_ev_arm, enc_arm = arm_floor.fit_transform_pair(tr_idx, ev_idx, y[tr_idx])
                dense_expected = CMP._chi_square_screen(X_floor[tr_idx], y[tr_idx], floor, 10)
                np.testing.assert_array_equal(enc_arm.selected_cols_, dense_expected)
                self.assertEqual(enc_arm.selected_cols_.tolist(), [1, 2, 4])
                self.assertEqual(X_tr_arm.shape, (n_tr, 3))
                self.assertEqual(X_ev_arm.shape, (ev_idx.shape[0], 3))

                rep_packed, _ = CMP.compare_representations(
                    floor_exp,
                    "lineage",
                    42,
                    [arm_floor],
                    lambda_grid=(1.0,),
                )
                def _dense_floor(tr_i: np.ndarray, ev_i: np.ndarray, y_t: np.ndarray):
                    enc_d = CMP.Kmer31FoldEncoder(X_floor, floor=floor, max_features=10).fit(tr_i, y_t)
                    return enc_d.transform(tr_i), enc_d.transform(ev_i), enc_d
                rep_dense, _ = CMP.compare_representations(
                    floor_exp,
                    "lineage",
                    42,
                    [CMP.ArmSpec(name="kmer31", kind="kmer31", build_fn=_dense_floor)],
                    lambda_grid=(1.0,),
                )
                self.assertEqual(CMP.dump_report(rep_packed), CMP.dump_report(rep_dense))

    def test_main_loads_clean_export_past_one_real_hash_block(self):
        """A clean export over 1 real hash block loads through main(), and its report equals the small export's."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_mat = (fx["export_dir"] / "matrix.bin").read_bytes()
            row_bytes = int(meta["words"]) * 8
            block = int(CMP._MATRIX_STREAM_BYTES)

            # All-zero rows fill the first block, so the fixture's own rows sit in the second.
            big_mat = bytes((block // row_bytes) * row_bytes) + base_mat
            self.assertGreater(len(big_mat), block)
            big_meta = copy.deepcopy(meta)
            big_meta["rows"] = len(big_mat) // row_bytes
            big_meta["matrix_sha256"] = hashlib.sha256(big_mat).hexdigest()
            big_dir = td_path / "exp_past_one_block"
            big_dir.mkdir()
            (big_dir / "matrix.bin").write_bytes(big_mat)
            (big_dir / "dataset.json").write_text(json.dumps(big_meta), encoding="utf-8")

            reports = {}
            for tag, export_dir in (("small", fx["export_dir"]), ("big", big_dir)):
                out_path = td_path / f"report_{tag}.json"
                err_buf = io.StringIO()
                with mock.patch.object(sys, "stderr", err_buf), mock.patch.object(sys, "stdout", io.StringIO()):
                    rc = CMP.main([
                        "run",
                        "--export",
                        str(export_dir),
                        "--scheme",
                        "lineage",
                        "--seed",
                        "42",
                        "--out",
                        str(out_path),
                    ])
                self.assertEqual((rc, err_buf.getvalue()), (0, ""), f"{tag} export")
                reports[tag] = json.loads(out_path.read_text(encoding="utf-8"))
            self.assertEqual(reports["big"], {**reports["small"], "matrix_sha256": big_meta["matrix_sha256"]})

    def test_export_refuses_post_fstat_short_read_and_extra_byte(self):
        """Short reads or extra bytes appearing past fstat size are refused cleanly in bounded child runs."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_mat = (fx["export_dir"] / "matrix.bin").read_bytes()
            row_bytes = int(base_meta["words"]) * 8

            # Append one all-zero final row so the last byte is 0x00 (a skipped short-read check would pass SHA-256).
            mat_zero_tail = base_mat + (b"\x00" * row_bytes)
            self.assertEqual(mat_zero_tail[-1], 0)
            meta_zero_tail = copy.deepcopy(base_meta)
            meta_zero_tail["rows"] = int(base_meta["rows"]) + 1
            meta_zero_tail["matrix_sha256"] = hashlib.sha256(mat_zero_tail).hexdigest()

            meta_empty = copy.deepcopy(base_meta)
            meta_empty["rows"] = 0
            meta_empty["matrix_sha256"] = hashlib.sha256(b"").hexdigest()

            child_script = (
                "import importlib.util, io, os, sys\n"
                "from pathlib import Path\n"
                "from unittest import mock\n"
                "compare_path, export_dir_str, out_path_str, mutation_mode = sys.argv[1:5]\n"
                "exp_dir = Path(export_dir_str)\n"
                "out_path = Path(out_path_str)\n"
                "mpath = exp_dir / 'matrix.bin'\n"
                "initial_bytes = mpath.read_bytes()\n"
                "spec = importlib.util.spec_from_file_location('cmp_post_fstat_probe', compare_path)\n"
                "mod = importlib.util.module_from_spec(spec)\n"
                "sys.modules['cmp_post_fstat_probe'] = mod\n"
                "spec.loader.exec_module(mod)\n"
                "real_fstat = os.fstat\n"
                "def _apply_mutation(target: Path) -> None:\n"
                "    if mutation_mode == 'truncate_one':\n"
                "        os.truncate(target, len(initial_bytes) - 1)\n"
                "    elif mutation_mode == 'append_one':\n"
                "        with target.open('ab') as af:\n"
                "            af.write(bytes([1]))\n"
                "    else:\n"
                "        raise AssertionError(f'unknown mutation_mode: {mutation_mode!r}')\n"
                "orig_st = os.stat(mpath)\n"
                "mutated = [False]\n"
                "def _fstat_then_mutate(fd: int):\n"
                "    st = real_fstat(fd)\n"
                "    if not mutated[0] and st.st_dev == orig_st.st_dev and st.st_ino == orig_st.st_ino:\n"
                "        mutated[0] = True\n"
                "        _apply_mutation(mpath)\n"
                "    return st\n"
                "with mock.patch.object(mod.os, 'fstat', side_effect=_fstat_then_mutate):\n"
                "    try:\n"
                "        with mod.ExportDataset(exp_dir):\n"
                "            pass\n"
                "    except mod.Refuse as exc:\n"
                "        if 'matrix.bin size mismatch' not in str(exc):\n"
                "            raise AssertionError(f'unexpected Refuse message: {exc!r}') from exc\n"
                "    else:\n"
                "        raise AssertionError('ExportDataset unexpectedly accepted post-fstat mutation')\n"
                "if not mutated[0]:\n"
                "    raise AssertionError('fstat mutation hook did not fire during ExportDataset')\n"
                "mpath.write_bytes(initial_bytes)\n"
                "orig_st_cli = os.stat(mpath)\n"
                "mutated_cli = [False]\n"
                "def _fstat_then_mutate_cli(fd: int):\n"
                "    st = real_fstat(fd)\n"
                "    if not mutated_cli[0] and st.st_dev == orig_st_cli.st_dev and st.st_ino == orig_st_cli.st_ino:\n"
                "        mutated_cli[0] = True\n"
                "        _apply_mutation(mpath)\n"
                "    return st\n"
                "err_buf = io.StringIO()\n"
                "with mock.patch.object(mod.os, 'fstat', side_effect=_fstat_then_mutate_cli):\n"
                "    with mock.patch.object(sys, 'stderr', err_buf), mock.patch.object(sys, 'stdout', io.StringIO()):\n"
                "        rc = mod.main([\n"
                "            'run', '--export', str(exp_dir), '--scheme', 'lineage', '--seed', '42', '--out', str(out_path),\n"
                "        ])\n"
                "if not mutated_cli[0]:\n"
                "    raise AssertionError('fstat mutation hook did not fire during main')\n"
                "if rc != 1:\n"
                "    raise AssertionError(f'expected rc=1, got {rc}; stderr={err_buf.getvalue()!r}')\n"
                "err_text = err_buf.getvalue()\n"
                "if 'matrix.bin size mismatch' not in err_text:\n"
                "    raise AssertionError(f'missing size mismatch message in stderr: {err_text!r}')\n"
                "if 'Traceback' in err_text:\n"
                "    raise AssertionError(f'traceback leaked in stderr: {err_text!r}')\n"
                "if out_path.exists():\n"
                "    raise AssertionError('refused run unexpectedly wrote output file')\n"
                "print('post_fstat_child_ok', flush=True)\n"
            )

            def _run_case(
                case_name: str,
                tag: str,
                meta_doc: dict,
                initial_bytes: bytes,
                mutation_mode: str,
            ) -> None:
                exp_dir = td_path / f"exp_post_fstat_{tag}"
                exp_dir.mkdir(parents=True, exist_ok=True)
                (exp_dir / "dataset.json").write_text(json.dumps(meta_doc), encoding="utf-8")
                (exp_dir / "matrix.bin").write_bytes(initial_bytes)
                out_path = td_path / f"out_post_fstat_{tag}.json"
                try:
                    done = subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-B",
                            "-W",
                            "error",
                            "-c",
                            child_script,
                            str(SCRIPTS_DIR / "compare.py"),
                            str(exp_dir),
                            str(out_path),
                            mutation_mode,
                        ],
                        capture_output=True,
                        text=True,
                        check=False,
                        timeout=15,
                    )
                except subprocess.TimeoutExpired:
                    self.fail(f"{case_name} timed out after 15 s")
                self.assertEqual(
                    done.returncode,
                    0,
                    msg=(
                        f"{case_name}: rc={done.returncode}, "
                        f"stdout={done.stdout!r}, stderr={done.stderr!r}"
                    ),
                )
                self.assertEqual(
                    done.stdout,
                    "post_fstat_child_ok\n",
                    msg=f"{case_name}: unexpected stdout={done.stdout!r}, stderr={done.stderr!r}",
                )
                self.assertEqual(done.stderr, "", msg=f"{case_name}: unexpected stderr={done.stderr!r}")
                self.assertFalse(out_path.exists(), msg=f"{case_name}: refused run wrote output file")

            with self.subTest(case="short_read_trailing_zero"):
                _run_case(
                    "short_read_trailing_zero",
                    "short_read",
                    meta_zero_tail,
                    mat_zero_tail,
                    "truncate_one",
                )

            with self.subTest(case="extra_byte_nonempty"):
                _run_case(
                    "extra_byte_nonempty",
                    "extra_nonempty",
                    meta_zero_tail,
                    mat_zero_tail,
                    "append_one",
                )

            with self.subTest(case="extra_byte_zero_rows"):
                _run_case(
                    "extra_byte_zero_rows",
                    "extra_zero_rows",
                    meta_empty,
                    b"",
                    "append_one",
                )

    def test_cli_refuses_matrix_bin_cut_or_grown_after_size_check(self):
        """A matrix.bin cut or grown by 1 byte after its size check ends the command line with exit 1 and 1 refusal line."""
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_meta = json.loads((fx["export_dir"] / "dataset.json").read_text(encoding="utf-8"))
            base_mat = (fx["export_dir"] / "matrix.bin").read_bytes()

            # A last row of zeros: a read that stops 1 byte short still matches the SHA-256.
            mat_zero_tail = base_mat + bytes(int(base_meta["words"]) * 8)
            meta_zero_tail = copy.deepcopy(base_meta)
            meta_zero_tail["rows"] = int(base_meta["rows"]) + 1
            meta_zero_tail["matrix_sha256"] = hashlib.sha256(mat_zero_tail).hexdigest()
            meta_empty = copy.deepcopy(base_meta)
            meta_empty["rows"] = 0
            meta_empty["matrix_sha256"] = hashlib.sha256(b"").hexdigest()

            # The child runs compare.py as the command line. Its os.fdopen hook cuts or grows matrix.bin
            # by 1 byte after the size check and before the read.
            child_script = (
                "import os, runpy, sys\n"
                "compare_path, matrix_path, change, fired_path = sys.argv[1:5]\n"
                "sys.argv = [compare_path, *sys.argv[5:]]\n"
                "target = os.stat(matrix_path)\n"
                "real_fdopen = os.fdopen\n"
                "def fdopen_then_change(fd, *args, **kwargs):\n"
                "    st = os.fstat(fd)\n"
                "    if (st.st_dev, st.st_ino) == (target.st_dev, target.st_ino) and not os.path.exists(fired_path):\n"
                "        open(fired_path, 'x').close()\n"
                "        if change == 'cut':\n"
                "            os.truncate(matrix_path, st.st_size - 1)\n"
                "        else:\n"
                "            with open(matrix_path, 'ab') as grow:\n"
                "                grow.write(b'\\x01')\n"
                "    return real_fdopen(fd, *args, **kwargs)\n"
                "os.fdopen = fdopen_then_change\n"
                "runpy.run_path(compare_path, run_name='__main__')\n"
            )

            for case_name, meta_doc, matrix_bytes, change in (
                ("short_read_trailing_zero", meta_zero_tail, mat_zero_tail, "cut"),
                ("extra_byte_nonempty", meta_zero_tail, mat_zero_tail, "grow"),
                ("extra_byte_zero_rows", meta_empty, b"", "grow"),
            ):
                with self.subTest(case=case_name):
                    exp_dir = td_path / f"exp_cli_{case_name}"
                    exp_dir.mkdir()
                    (exp_dir / "dataset.json").write_text(json.dumps(meta_doc), encoding="utf-8")
                    (exp_dir / "matrix.bin").write_bytes(matrix_bytes)
                    out_path = td_path / f"report_cli_{case_name}.json"
                    fired_path = td_path / f"fired_cli_{case_name}"
                    try:
                        done = subprocess.run(
                            [
                                sys.executable,
                                "-I",
                                "-B",
                                "-W",
                                "error",
                                "-c",
                                child_script,
                                str(SCRIPTS_DIR / "compare.py"),
                                str(exp_dir / "matrix.bin"),
                                change,
                                str(fired_path),
                                "run",
                                "--export",
                                str(exp_dir),
                                "--scheme",
                                "lineage",
                                "--seed",
                                "42",
                                "--out",
                                str(out_path),
                            ],
                            capture_output=True,
                            text=True,
                            check=False,
                            timeout=15,
                        )
                    except subprocess.TimeoutExpired:
                        self.fail(f"{case_name}: compare.py timed out after 15 s")
                    self.assertTrue(fired_path.exists(), f"{case_name}: the os.fdopen hook did not fire")
                    self.assertEqual(
                        (done.returncode, done.stdout, done.stderr),
                        (1, "", "compare.py: refused: matrix.bin size mismatch\n"),
                        case_name,
                    )
                    self.assertFalse(out_path.exists(), f"{case_name}: refused run wrote a report")


if __name__ == "__main__":
    unittest.main()
