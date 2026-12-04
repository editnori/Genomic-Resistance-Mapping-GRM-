"""End-to-end unit tests for fixed-learner comparator (`compare.py`).

All test inputs, locus labels, region labels, and variant tokens used in this
module are made up and constructed at run time; no real genome, gene, variant,
or residue coordinate is used.
"""

from __future__ import annotations

import copy
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from tests.point_mutations.common import (
    C7_SCAN,
    CMP,
    FT,
    SCAN_SCRIPT,
    SCRIPTS_DIR,
    build_synthetic_dataset,
    sample_exposure_audit,
    synthetic_genome_shape_ids,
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


if __name__ == "__main__":
    unittest.main()
