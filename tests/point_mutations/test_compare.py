"""End-to-end unit tests for fixed-learner comparator (`compare.py`).

All test inputs, locus labels, region labels, and variant tokens used in this
module are made up and constructed at run time; no real genome, gene, variant,
or residue coordinate is used.
"""

from __future__ import annotations

import copy
import hashlib
import io
import json
import math
import subprocess
import sys
import tempfile
import unittest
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

            def _make_export(tag: str, meta_bytes: bytes | None, *, include_matrix: bool = True, meta_is_dir: bool = False) -> Path:
                edir = td_path / f"exp_{tag}"
                edir.mkdir(parents=True, exist_ok=True)
                if include_matrix:
                    (edir / "matrix.bin").write_bytes(base_matrix)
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

            def _run_expect_refused(case_name: str, extra_args: list[str], *, out_path: Path | None = None) -> None:
                target_out = out_path if out_path is not None else (td_path / f"refused_{case_name}.json")
                done = subprocess.run(
                    [sys.executable, "-I", "-B", str(script), "run", *extra_args, "--out", str(target_out)],
                    capture_output=True,
                    text=True,
                    check=False,
                )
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

            bad_meta_mutations = (
                ("rev_bool", lambda m: m.__setitem__("evaluation_revision", True)),
                ("samples_int", lambda m: m.__setitem__("samples", 123)),
                ("samples_elem_int", lambda m: m["samples"].__setitem__(0, 999)),
                ("resistant_int", lambda m: m.__setitem__("resistant", 123)),
                ("resistant_str_elem", lambda m: m["resistant"].__setitem__(0, "true")),
                ("rows_bool", lambda m: m.__setitem__("rows", True)),
                ("rows_str", lambda m: m.__setitem__("rows", "80")),
                ("cols_bool", lambda m: m.__setitem__("cols", True)),
                ("words_bool", lambda m: m.__setitem__("words", True)),
                ("splits_int", lambda m: m.__setitem__("splits", 123)),
                ("splits_plan_null", lambda m: m.__setitem__("splits", [{"plan": None}])),
                ("plan_k_bool", lambda m: (m["splits"][0]["plan"].__setitem__("k", True), m["splits"][0]["plan"].__setitem__("sha256", CMP.canonical_plan_sha256(m["splits"][0]["plan"])))),
                ("plan_outer_bad", lambda m: (m["splits"][0]["plan"].__setitem__("outer", ["bad"] * len(m["samples"])), m["splits"][0]["plan"].__setitem__("sha256", CMP.canonical_plan_sha256(m["splits"][0]["plan"])))),
                ("plan_inner_bad", lambda m: (m["splits"][0]["plan"].__setitem__("inner", "bad"), m["splits"][0]["plan"].__setitem__("sha256", CMP.canonical_plan_sha256(m["splits"][0]["plan"])))),
                ("dups_bool_idx", lambda m: m.__setitem__("duplicates", [[True, 1]])),
                ("dups_oob_idx", lambda m: m.__setitem__("duplicates", [[0, 9999]])),
            )
            for tag, fn in bad_meta_mutations:
                edir = _make_export(f"mut_{tag}", _meta_with(fn))
                broken_cases.append((f"export_{tag}", ["--export", str(edir), "--scheme", "lineage", "--seed", "42"], None))

            edir_no_mat = _make_export("no_matrix", json.dumps(base_meta).encode("utf-8"), include_matrix=False)
            broken_cases.append(("export_missing_matrix", ["--export", str(edir_no_mat), "--scheme", "lineage", "--seed", "42"], None))

            # --- Fold-file (study-whole) broken cases ---
            ff_dir = td_path / "fold_is_dir"
            ff_dir.mkdir()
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

            var_cases = (
                ("missing", td_path / "missing_vars.json"),
                ("non_utf8", _write_bytes("vars_non_utf8.json", b"\xff\xfe\x00\x80")),
                ("not_json", _write_bytes("vars_not_json.json", b"{not json")),
                ("top_list", _write_bytes("vars_list.json", b"[]\n")),
                ("iso_null", _write_json("vars_iso_null.json", v_iso_null)),
                ("iso_int", _write_json("vars_iso_int.json", v_iso_int)),
                ("iso_pos_bool", _write_json("vars_iso_pos_bool.json", v_iso_bad_entry)),
                ("tg_int", _write_json("vars_tg_int.json", v_tg_int)),
                ("regions_int", _write_json("vars_reg_int.json", v_reg_int)),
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

            found_cases = (
                ("missing", td_path / "missing_found.json"),
                ("non_utf8", _write_bytes("found_non_utf8.json", b"\xff\xfe\x00\x80")),
                ("not_json", _write_bytes("found_not_json.json", b"{not json")),
                ("top_list", _write_bytes("found_list.json", b"[]\n")),
                ("val_bool", _write_json("found_val_bool.json", f_val_bool)),
                ("corrupt_npy", _write_json("found_corrupt_npy.json", f_bad_npy)),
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

            self.assertGreaterEqual(len(broken_cases), 50)
            for case_name, extra_args, out_override in broken_cases:
                with self.subTest(broken_case=case_name):
                    _run_expect_refused(case_name, extra_args, out_path=out_override)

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


if __name__ == "__main__":
    unittest.main()
