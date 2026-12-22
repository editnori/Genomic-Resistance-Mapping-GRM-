"""Wave 12B Track 1 unit & zero-leakage tests:
- S03 7-assertion pre-ingestion & plate-edge spike gate (`data_hygiene_gate.py`)
- True fold-isolated Gram-trace Anchor 2 scaling (`scripts/point-mutations/compare.py`)
- Fold-isolated M02 residual variance + M03 clonal confounding gate (`feature_admission_gate.py`)
"""

from __future__ import annotations

import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[2]
BLOCK_T1_DIR = REPO_ROOT / "scripts" / "block-t1"
PM_DIR = REPO_ROOT / "scripts" / "point-mutations"
for _p in (str(BLOCK_T1_DIR), str(PM_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import compare as CMP  # noqa: E402
import data_hygiene_gate as DHG  # noqa: E402
import feature_admission_gate as FAG  # noqa: E402


def _make_clean_hygiene_inputs(seed: int = 1201, n: int = 120):
    rng = np.random.default_rng(seed)
    # 5 balanced studies, 5 balanced CV folds, quantitative values distributed across [-2..4]
    # with median strictly interior (0.0 or 1.0) so no plate-edge spike occurs.
    steps = np.array([-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0], dtype=np.float64)
    y_quant = rng.choice(steps, size=n, p=[0.12, 0.14, 0.18, 0.18, 0.14, 0.12, 0.12])
    censor = ["Exact"] * n
    for i in range(0, n, 15):
        censor[i] = "AtMost"
        y_quant[i] = -2.0
    for i in range(5, n, 15):
        censor[i] = "Above"
        y_quant[i] = 4.0

    bp = 1.0
    y_binary = y_quant >= bp
    concentrations = np.power(2.0, y_quant)
    lower_bounds = np.full(n, -2.0, dtype=np.float64)
    upper_bounds = np.full(n, 4.0, dtype=np.float64)
    weights = np.ones(n, dtype=np.float64)
    X = rng.normal(size=(n, 8))
    cohort_labels = ["syn_cohort_a" if i < n // 2 else "syn_cohort_b" for i in range(n)]
    # Assign balanced studies & folds stratified across y_binary to prevent accidental site shift
    # or single-class fold collapse.
    order = np.argsort(y_quant, kind="mergesort")
    study_labels = np.empty(n, dtype=object)
    fold_labels = np.empty(n, dtype=np.int64)
    for rank, idx in enumerate(order):
        study_labels[idx] = f"PRJNA{100000 + (rank % 4)}"
        fold_labels[idx] = rank % 5
    obs_keys = [f"SAMN{9000000 + i}" for i in range(n)]
    return dict(
        y_quant=y_quant,
        y_binary=y_binary,
        censor=censor,
        concentrations=concentrations,
        lower_bounds=lower_bounds,
        upper_bounds=upper_bounds,
        weights=weights,
        X=X,
        cohort_labels=cohort_labels,
        breakpoint=bp,
        study_labels=study_labels.tolist(),
        fold_labels=fold_labels,
        observation_keys=obs_keys,
    )


class TestDataHygieneGate(unittest.TestCase):
    def test_cli_report_digest_is_independent_of_elapsed_time(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "input.json"
            source.write_text(json.dumps({"y_binary": [0, 1] * 60}), encoding="utf-8")
            reports = []
            for run, duration in enumerate((0.125, 0.75)):
                output = Path(tmp) / f"report-{run}.json"
                with patch.object(DHG.time, "perf_counter", side_effect=[0.0, duration]):
                    self.assertEqual(DHG.main(["--input", str(source), "--out-json", str(output)]), 0)
                reports.append(output.read_bytes())
            self.assertEqual(hashlib.sha256(reports[0]).digest(), hashlib.sha256(reports[1]).digest())
            self.assertEqual(reports[0], reports[1])

    def test_clean_dataset_passes_all_7_assertions_and_zero_id_hygiene(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        report = DHG.run_data_hygiene_gate(**inputs)
        self.assertTrue(report.passed, msg=json.dumps(report.to_dict(), indent=2))
        self.assertEqual(len(report.assertions), 7)
        self.assertEqual(
            [a.name for a in report.assertions],
            [
                "finite_values",
                "censor_bound_ordering",
                "plate_edge_spike_check",
                "breakpoint_concordance",
                "study_shift_aumcd",
                "fold_class_support",
                "label_conflict_integrity",
            ],
        )
        self.assertEqual(report.flagged_cohorts, [])
        self.assertLess(report.elapsed_seconds, 15.0)
        DHG.assert_zero_id_hygiene(
            report,
            forbidden_ids=inputs["observation_keys"] + inputs["study_labels"],
        )

    def test_assertion_1_finite_values_catches_nan_inf_and_sparse(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        inputs["y_quant"] = inputs["y_quant"].copy()
        inputs["y_quant"][3] = np.nan
        inputs["weights"] = inputs["weights"].copy()
        inputs["weights"][7] = np.inf
        X_sp = sparse.csr_matrix(inputs["X"])
        X_sp.data[0] = np.nan
        inputs["X"] = X_sp

        report = DHG.run_data_hygiene_gate(**inputs)
        a1 = report.assertion_by_name("finite_values")
        self.assertFalse(report.passed)
        self.assertFalse(a1.passed)
        self.assertEqual(a1.severity, "FAIL")
        self.assertEqual(a1.metrics["non_finite_targets"], 1)
        self.assertEqual(a1.metrics["non_finite_weights"], 1)
        self.assertEqual(a1.metrics["non_finite_features"], 1)

    def test_assertion_2_censor_bound_ordering_catches_invalid_codes_bounds_and_conc(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        inputs["censor"] = list(inputs["censor"])
        inputs["censor"][2] = "UnknownCensor"
        inputs["concentrations"] = inputs["concentrations"].copy()
        inputs["concentrations"][4] = 0.0
        inputs["concentrations"][6] = -1.5
        inputs["lower_bounds"] = inputs["lower_bounds"].copy()
        inputs["lower_bounds"][10] = 5.0  # > upper_bounds (4.0)

        report = DHG.run_data_hygiene_gate(**inputs)
        a2 = report.assertion_by_name("censor_bound_ordering")
        self.assertFalse(report.passed)
        self.assertFalse(a2.passed)
        self.assertEqual(a2.severity, "FAIL")
        self.assertEqual(a2.metrics["invalid_censor_count"], 1)
        self.assertEqual(a2.metrics["non_positive_concentration_count"], 2)
        self.assertEqual(a2.metrics["inverted_bound_count"], 1)

    def test_assertion_3_plate_edge_spike_catches_min_and_max_exact_pileups(self) -> None:
        # Cohort A: clean interior distribution
        # Cohort B: 65% of exact rows piled up on min_exact (-2.0) -> median == min_exact
        # Cohort C: 70% of exact rows piled up on max_exact (4.0) -> median == max_exact
        yq_a = np.array([-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0] * 4, dtype=np.float64)
        yq_b = np.array([-2.0] * 13 + [-1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0], dtype=np.float64)
        yq_c = np.array([4.0] * 14 + [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0], dtype=np.float64)
        y_quant = np.concatenate([yq_a, yq_b, yq_c])
        censor = ["Exact"] * y_quant.shape[0]
        cohorts = (
            ["cohort_clean"] * yq_a.shape[0]
            + ["cohort_min_spike"] * yq_b.shape[0]
            + ["cohort_max_spike"] * yq_c.shape[0]
        )

        report = DHG.run_data_hygiene_gate(
            y_quant=y_quant,
            censor=censor,
            cohort_labels=cohorts,
            edge_fraction_threshold=0.25,
        )
        a3 = report.assertion_by_name("plate_edge_spike_check")
        self.assertFalse(report.passed)
        self.assertFalse(a3.passed)
        self.assertEqual(a3.severity, "FAIL")
        self.assertEqual(a3.metrics["n_cohorts_checked"], 3)
        self.assertEqual(a3.metrics["n_flagged_cohorts"], 2)

        by_coh = {fc["cohort"]: fc for fc in report.flagged_cohorts}
        self.assertNotIn("cohort_clean", by_coh)
        self.assertEqual(by_coh["cohort_min_spike"]["edge_side"], "min_exact")
        self.assertAlmostEqual(by_coh["cohort_min_spike"]["edge_fraction"], 13.0 / 20.0, places=6)
        self.assertEqual(by_coh["cohort_min_spike"]["severity"], "FAIL")
        self.assertEqual(by_coh["cohort_max_spike"]["edge_side"], "max_exact")
        self.assertAlmostEqual(by_coh["cohort_max_spike"]["edge_fraction"], 14.0 / 20.0, places=6)

        # Verify WARN severity when edge_fail_threshold is raised above pile-up fraction.
        report_warn = DHG.run_data_hygiene_gate(
            y_quant=y_quant,
            censor=censor,
            cohort_labels=cohorts,
            edge_fraction_threshold=0.25,
            edge_fail_threshold=0.80,
        )
        a3_warn = report_warn.assertion_by_name("plate_edge_spike_check")
        self.assertEqual(a3_warn.severity, "WARN")
        self.assertTrue(a3_warn.passed)
        self.assertEqual(len(report_warn.flagged_cohorts), 2)
        self.assertTrue(all(fc["severity"] == "WARN" for fc in report_warn.flagged_cohorts))

    def test_assertion_4_breakpoint_concordance_catches_discordant_labels(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        y_bin = inputs["y_binary"].copy()
        # Flip 5 exact rows -> concordance ~ 1 - 5/104 < 0.99
        exact_idx = [i for i, c in enumerate(inputs["censor"]) if c == "Exact"]
        for i in exact_idx[:5]:
            y_bin[i] = not y_bin[i]
        inputs["y_binary"] = y_bin

        report = DHG.run_data_hygiene_gate(**inputs)
        a4 = report.assertion_by_name("breakpoint_concordance")
        self.assertFalse(report.passed)
        self.assertFalse(a4.passed)
        self.assertEqual(a4.severity, "FAIL")
        self.assertEqual(a4.metrics["n_discordant"], 5)
        self.assertLess(a4.metrics["concordance"], 0.99)

    def test_assertion_5_study_shift_catches_site_effect_without_leaking_project_ids(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        n = inputs["y_quant"].shape[0]
        # Plant a strong site shift: PRJNA_HIGH has all high targets, PRJNA_LOW has all low targets.
        y_q = np.concatenate([np.full(n // 2, -2.0), np.full(n - n // 2, 4.0)])
        studies = ["PRJNA888111"] * (n // 2) + ["PRJNA888222"] * (n - n // 2)
        inputs["y_quant"] = y_q
        inputs["y_binary"] = y_q >= 1.0
        inputs["concentrations"] = np.power(2.0, y_q)
        inputs["study_labels"] = studies

        report = DHG.run_data_hygiene_gate(**inputs)
        a5 = report.assertion_by_name("study_shift_aumcd")
        self.assertFalse(a5.passed)
        self.assertEqual(a5.severity, "FAIL")
        self.assertGreater(a5.metrics["max_abs_rho"], 0.15)
        self.assertGreaterEqual(a5.metrics["n_rho_flagged_studies"], 1)
        # Zero-ID check: BioProject IDs must NEVER appear anywhere in report output.
        serialized = json.dumps(report.to_dict())
        self.assertNotIn("PRJNA888111", serialized)
        self.assertNotIn("PRJNA888222", serialized)
        DHG.assert_zero_id_hygiene(report, forbidden_ids=["PRJNA888111", "PRJNA888222"])

    def test_assertion_6_fold_class_support_catches_single_class_collapse(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        # Force fold 0 to be all-Susceptible (single-class collapse).
        folds = inputs["fold_labels"].copy()
        y_bin = inputs["y_binary"].copy()
        y_bin[folds == 0] = False
        inputs["y_binary"] = y_bin
        inputs["breakpoint"] = None  # isolate fold_class_support

        report = DHG.run_data_hygiene_gate(**inputs)
        a6 = report.assertion_by_name("fold_class_support")
        self.assertFalse(report.passed)
        self.assertFalse(a6.passed)
        self.assertEqual(a6.severity, "FAIL")
        self.assertEqual(a6.metrics["n_collapsed_folds"], 1)
        self.assertEqual(a6.metrics["min_fold_pos"], 0)

    def test_assertion_7_label_conflict_integrity_and_zero_id_emission(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        keys = list(inputs["observation_keys"])
        secret_id_1 = "SAMN7770001"
        secret_id_2 = "GCA_000999888.1"
        # Plant a conflicting duplicate binary + quantitative observation under secret_id_1,
        # and a consistent (non-conflicting) duplicate under secret_id_2.
        keys[0] = secret_id_1
        keys[1] = secret_id_1
        inputs["y_binary"] = inputs["y_binary"].copy()
        inputs["y_binary"][0] = True
        inputs["y_binary"][1] = False
        inputs["y_quant"] = inputs["y_quant"].copy()
        inputs["y_quant"][0] = 3.0
        inputs["y_quant"][1] = -1.0
        inputs["censor"] = list(inputs["censor"])
        inputs["censor"][0] = "Exact"
        inputs["censor"][1] = "Exact"

        keys[2] = secret_id_2
        keys[3] = secret_id_2
        inputs["y_binary"][2] = inputs["y_binary"][3]
        inputs["y_quant"][2] = inputs["y_quant"][3]
        inputs["censor"][2] = inputs["censor"][3]
        inputs["observation_keys"] = keys

        report = DHG.run_data_hygiene_gate(**inputs)
        a7 = report.assertion_by_name("label_conflict_integrity")
        self.assertFalse(report.passed)
        self.assertFalse(a7.passed)
        self.assertEqual(a7.severity, "FAIL")
        self.assertEqual(a7.metrics["n_duplicate_keys"], 2)
        self.assertEqual(a7.metrics["n_conflict_keys"], 1)
        self.assertEqual(a7.metrics["n_conflict_rows"], 2)

        serialized = json.dumps(report.to_dict())
        self.assertNotIn(secret_id_1, serialized)
        self.assertNotIn(secret_id_2, serialized)
        DHG.assert_zero_id_hygiene(report, forbidden_ids=[secret_id_1, secret_id_2])

    def test_cli_roundtrip_pass_and_fail(self) -> None:
        inputs = _make_clean_hygiene_inputs()
        payload = {
            "y_quant": inputs["y_quant"].tolist(),
            "y_binary": inputs["y_binary"].tolist(),
            "censor": inputs["censor"],
            "concentrations": inputs["concentrations"].tolist(),
            "lower_bounds": inputs["lower_bounds"].tolist(),
            "upper_bounds": inputs["upper_bounds"].tolist(),
            "weights": inputs["weights"].tolist(),
            "X": inputs["X"].tolist(),
            "cohort_labels": inputs["cohort_labels"],
            "breakpoint": inputs["breakpoint"],
            "study_labels": inputs["study_labels"],
            "fold_labels": inputs["fold_labels"].tolist(),
            "observation_keys": inputs["observation_keys"],
        }
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            in_pass = td / "pass.json"
            out_pass = td / "out_pass.json"
            in_pass.write_text(json.dumps(payload), encoding="utf-8")
            rc_pass = DHG.main(["--input", str(in_pass), "--out-json", str(out_pass)])
            self.assertEqual(rc_pass, 0)
            doc = json.loads(out_pass.read_text(encoding="utf-8"))
            self.assertTrue(doc["passed"])
            self.assertEqual(len(doc["assertions"]), 7)

            payload_fail = dict(payload)
            payload_fail["censor"] = ["InvalidCode"] + list(payload["censor"][1:])
            in_fail = td / "fail.json"
            out_fail = td / "out_fail.json"
            in_fail.write_text(json.dumps(payload_fail), encoding="utf-8")
            rc_fail = DHG.main(["--input", str(in_fail), "--out-json", str(out_fail)])
            self.assertEqual(rc_fail, 1)
            doc_fail = json.loads(out_fail.read_text(encoding="utf-8"))
            self.assertFalse(doc_fail["passed"])


class TestAnchor2GramTraceScaling(unittest.TestCase):
    def test_gram_trace_penalizes_dense_continuous_10x_more_than_sparse_binary_equal_width(self) -> None:
        # Both blocks have IDENTICAL column width (p = 10), but:
        # - Block 0 (standardized continuous): each entry has unit variance -> mean_i ||x_i||^2 = 10.0
        # - Block 1 (sparse binary, 10% density): exactly 1 out of 10 rows is 1 per column -> mean_i ||x_i||^2 = 1.0
        n_rows = 100
        p = 10
        rng = np.random.default_rng(20261230)
        X_cont = rng.normal(size=(n_rows, p))
        X_cont = (X_cont - X_cont.mean(axis=0, keepdims=True)) / X_cont.std(axis=0, keepdims=True)

        X_bin = np.zeros((n_rows, p), dtype=np.float64)
        for j in range(p):
            X_bin[j * 10 : (j + 1) * 10, j] = 1.0  # exact 10% ones per column -> sum(x^2)/n = 1.0

        sub_cache = [
            {"tr_blocks": [X_cont, X_bin], "block_grams": None},
            {"tr_blocks": [X_cont, X_bin], "block_grams": [X_cont @ X_cont.T, X_bin @ X_bin.T]},
        ]

        scales_trace = CMP.compute_anchor2_block_scales(sub_cache, 2, scaling="gram_trace")
        scales_width = CMP.compute_anchor2_block_scales(sub_cache, 2, scaling="column_width")

        # Legacy column_width sees equal column counts -> 1:1 ratio!
        self.assertEqual(scales_width, (1.0, 1.0))
        # True gram_trace sees 10.0 vs 1.0 -> exact 10:1 ratio!
        self.assertAlmostEqual(scales_trace[0], 10.0, places=10)
        self.assertAlmostEqual(scales_trace[1], 1.0, places=10)

    def test_invalid_anchor2_scaling_raises_value_error(self) -> None:
        with self.assertRaises(ValueError):
            CMP.compute_anchor2_block_scales([], 2, scaling="unknown_mode")

        n = 30
        X = np.ones((n, 2), dtype=np.float64)
        y = np.array([i % 2 == 0 for i in range(n)], dtype=bool)
        fo = {
            "fold": 0,
            "train": np.arange(n) < 20,
            "test": np.arange(n) >= 20,
            "inner": np.where(np.arange(n) < 20, np.arange(n) % 2, -1),
        }
        arm = CMP.ArmSpec("b0", "synthetic", lambda tr, ev, yt: (X[tr], X[ev], None))
        with self.assertRaises(ValueError):
            CMP.evaluate_block_l2_fold([arm], y, fo, 2, anchor2_scaling="bad_mode")

    def test_gram_trace_floor_handles_empty_block_and_matches_evaluate_block_l2_fold_ab(self) -> None:
        n_all = 120
        p = 10
        rng = np.random.default_rng(20261231)

        # Build 3 equal-width blocks:
        # b0: standardized dense continuous (per-col mean sq norm = 1.0 -> trace = 10.0)
        # b1: sparse binary with 10% density (per-col mean sq norm = 0.1 -> trace = 1.0)
        # b2: sparse binary with 10% density (per-col mean sq norm = 0.1 -> trace = 1.0)
        X_cont = rng.normal(size=(n_all, p))
        X_cont = (X_cont - X_cont.mean(axis=0, keepdims=True)) / X_cont.std(axis=0, keepdims=True)
        X_bin1 = np.zeros((n_all, p), dtype=np.float64)
        X_bin2 = np.zeros((n_all, p), dtype=np.float64)
        for i in range(n_all):
            X_bin1[i, i % p] = 1.0
            X_bin2[i, (i * 3) % p] = 1.0
        y = (1.8 * X_bin1[:, 0] - 1.5 * X_bin1[:, 1] + 0.5 * X_cont[:, 0] + rng.normal(scale=0.3, size=n_all)) > 0.0

        arm0 = CMP.ArmSpec("dense_cont", "synthetic", lambda tr, ev, yt: (X_cont[tr], X_cont[ev], None))
        arm1 = CMP.ArmSpec("sparse_bin1", "synthetic", lambda tr, ev, yt: (X_bin1[tr], X_bin1[ev], None))
        arm2 = CMP.ArmSpec("sparse_bin2", "synthetic", lambda tr, ev, yt: (X_bin2[tr], X_bin2[ev], None))

        groups = np.repeat(np.arange(15, dtype=np.int64), n_all // 15)
        outer_folds = groups % 5
        small_grid = (0.01, 0.1, 1.0, 10.0, 100.0)

        # Verify A/B scaling modes AND 5/5 fold outer-label poisoning invariance.
        max_abs_diff = 0.0
        for fold_id in range(5):
            test_mask = outer_folds == fold_id
            train_mask = ~test_mask
            inner = np.full(n_all, -1, dtype=np.int64)
            tr_groups = sorted(int(g) for g in np.unique(groups[train_mask]))
            grp_to_in = {g: idx % 3 for idx, g in enumerate(tr_groups)}
            for idx in np.flatnonzero(train_mask):
                inner[idx] = grp_to_in[int(groups[idx])]
            fo = {"fold": fold_id, "train": train_mask, "test": test_mask, "inner": inner}

            _, te_gt, st_gt = CMP.evaluate_block_l2_fold(
                [arm0, arm1, arm2], y, fo, 3, small_grid, search="coordinate", anchor2_scaling="gram_trace"
            )
            _, _, st_cw = CMP.evaluate_block_l2_fold(
                [arm0, arm1, arm2], y, fo, 3, small_grid, search="coordinate", anchor2_scaling="column_width"
            )
            self.assertEqual(st_gt["anchor2_scaling"], "gram_trace")
            self.assertEqual(st_cw["anchor2_scaling"], "column_width")
            self.assertEqual(st_cw["anchor2_block_scales"], (1.0, 1.0, 1.0))
            # Continuous dense block gets ~10x larger Gram-trace scale than the 10%-density binary blocks.
            self.assertGreater(st_gt["anchor2_block_scales"][0], 7.0)
            self.assertAlmostEqual(min(st_gt["anchor2_block_scales"][1:]), 1.0, places=6)

            # Outer-label poisoning invariance: flipping outer test labels must produce 0.0 diff.
            y_poison = y.copy()
            y_poison[test_mask] = ~y_poison[test_mask]
            _, te_poison, st_poison = CMP.evaluate_block_l2_fold(
                [arm0, arm1, arm2], y_poison, fo, 3, small_grid, search="coordinate", anchor2_scaling="gram_trace"
            )
            diff = float(np.max(np.abs(te_gt - te_poison)))
            max_abs_diff = max(max_abs_diff, diff)
            self.assertEqual(diff, 0.0)
            self.assertEqual(st_gt["anchor2_block_scales"], st_poison["anchor2_block_scales"])
            self.assertEqual(st_gt["picked_lambdas"], st_poison["picked_lambdas"])

        self.assertEqual(max_abs_diff, 0.0)

        # Positive floor guard check on all-zero / empty block.
        X_empty = np.zeros((20, 0), dtype=np.float64)
        X_unit = np.ones((20, 2), dtype=np.float64)
        scales_empty = CMP.compute_anchor2_block_scales(
            [{"tr_blocks": [X_empty, X_unit], "block_grams": None}],
            2,
            scaling="gram_trace",
            trace_floor=1e-12,
        )
        self.assertEqual(scales_empty[0], 1.0)
        self.assertAlmostEqual(scales_empty[1], 2.0 / 1e-12, delta=1.0)


class TestFeatureAdmissionGate(unittest.TestCase):
    def test_m02_primal_dual_and_sparse_dense_parity(self) -> None:
        rng = np.random.default_rng(4201)
        # Case 1: Primal (p_base <= n)
        X_base_p = rng.binomial(1, 0.2, size=(120, 15)).astype(np.float64)
        X_cand_p = rng.binomial(1, 0.15, size=(120, 12)).astype(np.float64)
        res_dense_p = FAG.compute_m02_residual_variance(X_base_p, X_cand_p, ridge_alpha=1.5)
        res_csr_p = FAG.compute_m02_residual_variance(
            sparse.csr_matrix(X_base_p), sparse.csc_matrix(X_cand_p), ridge_alpha=1.5
        )
        self.assertEqual(res_dense_p.solver_mode, "primal")
        self.assertEqual(res_csr_p.solver_mode, "primal")
        self.assertAlmostEqual(res_dense_p.residual_var_frac, res_csr_p.residual_var_frac, places=10)
        np.testing.assert_allclose(
            res_dense_p.per_feature_residual_var_frac,
            res_csr_p.per_feature_residual_var_frac,
            atol=1e-10,
        )

        # Case 2: Dual (p_base > n) — verify exact parity between dense and sparse AND direct formula.
        X_base_d = rng.binomial(1, 0.1, size=(50, 180)).astype(np.float64)
        X_cand_d = rng.binomial(1, 0.15, size=(50, 20)).astype(np.float64)
        res_dense_d = FAG.compute_m02_residual_variance(X_base_d, X_cand_d, ridge_alpha=2.0)
        res_sparse_d = FAG.compute_m02_residual_variance(
            sparse.csr_matrix(X_base_d), sparse.csr_matrix(X_cand_d), ridge_alpha=2.0
        )
        self.assertEqual(res_dense_d.solver_mode, "dual")
        self.assertEqual(res_sparse_d.solver_mode, "dual")
        self.assertAlmostEqual(res_dense_d.residual_var_frac, res_sparse_d.residual_var_frac, places=10)
        np.testing.assert_allclose(
            res_dense_d.per_feature_residual_var_frac,
            res_sparse_d.per_feature_residual_var_frac,
            atol=1e-10,
        )

        # Independent primal reference check for dual case:
        Xb_c = X_base_d - X_base_d.mean(axis=0, keepdims=True)
        Xc_c = X_cand_d - X_cand_d.mean(axis=0, keepdims=True)
        W_ref = np.linalg.solve(Xb_c.T @ Xb_c + 2.0 * np.eye(Xb_c.shape[1]), Xb_c.T @ Xc_c)
        R_ref = Xc_c - Xb_c @ W_ref
        expected_frac = float(np.sum(R_ref ** 2) / np.sum(Xc_c ** 2))
        self.assertAlmostEqual(res_sparse_d.residual_var_frac, expected_frac, places=10)

    def test_m02_rejects_collinear_and_admits_orthogonal_and_handles_large_sparse(self) -> None:
        rng = np.random.default_rng(4202)
        n = 150
        X_base = rng.normal(size=(n, 10))
        # Candidate A: linear combination of base + tiny noise -> residual_var_frac << 0.25 -> rejected
        W_true = rng.normal(size=(10, 6))
        X_redundant = X_base @ W_true + rng.normal(scale=0.05, size=(n, 6))
        res_red = FAG.compute_m02_residual_variance(X_base, X_redundant, ridge_alpha=1.0)
        self.assertFalse(res_red.admitted)
        self.assertTrue(res_red.collinearity_flag)
        self.assertLess(res_red.residual_var_frac, 0.05)

        # Candidate B: independent novel features -> residual_var_frac >> 0.25 -> admitted
        X_novel = rng.normal(size=(n, 6))
        res_nov = FAG.compute_m02_residual_variance(X_base, X_novel, ridge_alpha=1.0)
        self.assertTrue(res_nov.admitted)
        self.assertFalse(res_nov.collinearity_flag)
        self.assertGreater(res_nov.residual_var_frac, 0.70)

        # Large sparse matrices (dual regime, p_base=3000, p_cand=1200, n=60): fast & sparse-safe.
        X_base_big = sparse.random(60, 3000, density=0.02, format="csr", random_state=7)
        X_cand_big = sparse.random(60, 1200, density=0.02, format="csc", random_state=8)
        res_big = FAG.compute_m02_residual_variance(X_base_big, X_cand_big, ridge_alpha=10.0)
        self.assertEqual(res_big.solver_mode, "dual")
        self.assertGreaterEqual(res_big.residual_var_frac, 0.0)
        self.assertLessEqual(res_big.residual_var_frac, 1.0)
        self.assertEqual(res_big.per_feature_residual_var_frac.shape, (1200,))

    def test_m03_cluster_confounding_exact_anova_r2_dense_and_sparse(self) -> None:
        rng = np.random.default_rng(4203)
        n_clusters = 6
        per_cluster = 20
        n = n_clusters * per_cluster
        clusters = np.repeat(np.array([f"CLADE_{k}" for k in range(n_clusters)]), per_cluster)

        # Col 0: pure clade marker (identical within cluster, varies across clusters) -> r2 == 1.0 (dropped)
        col_clade = np.repeat(np.array([0.0, 1.0, 0.0, 1.0, 0.0, 1.0]), per_cluster)
        # Col 1: strong clade confounding (~0.95) -> dropped
        col_strong = col_clade + rng.normal(scale=0.05, size=n)
        # Col 2: within-clade signal independent of cluster -> low r2 -> kept
        col_indep = np.tile(np.array([0.0, 1.0] * (per_cluster // 2)), n_clusters)
        # Col 3: random binary within clades -> low r2 -> kept
        col_rand = rng.binomial(1, 0.4, size=n).astype(np.float64)

        X_cand = np.column_stack([col_clade, col_strong, col_indep, col_rand])
        res_dense = FAG.compute_m03_cluster_confounding(X_cand, clusters, max_cluster_r2=0.85)
        res_sparse = FAG.compute_m03_cluster_confounding(
            sparse.csr_matrix(X_cand), clusters, max_cluster_r2=0.85
        )

        np.testing.assert_allclose(res_dense.per_feature_r2, res_sparse.per_feature_r2, atol=1e-10)
        np.testing.assert_array_equal(res_dense.keep_mask, res_sparse.keep_mask)

        self.assertAlmostEqual(res_dense.per_feature_r2[0], 1.0, places=10)
        self.assertGreater(res_dense.per_feature_r2[1], 0.90)
        self.assertAlmostEqual(res_dense.per_feature_r2[2], 0.0, places=10)
        self.assertLess(res_dense.per_feature_r2[3], 0.30)
        self.assertEqual(res_dense.keep_mask.tolist(), [False, False, True, True])
        self.assertEqual(res_dense.n_kept, 2)
        self.assertEqual(res_dense.n_dropped, 2)
        # Zero cluster-ID emission in report dict.
        self.assertNotIn("CLADE_0", json.dumps(res_dense.to_dict()))

    def test_combined_gate_and_5of5_fold_outer_label_and_feature_poisoning_invariance(self) -> None:
        rng = np.random.default_rng(4204)
        n_clusters = 15
        per_cluster = 12
        n_all = n_clusters * per_cluster
        clusters = np.repeat(np.arange(n_clusters, dtype=np.int64), per_cluster)
        outer_folds = clusters % 5

        X_base = rng.normal(size=(n_all, 8))
        # Candidate block with 2 clade-confounded features + 4 genuinely novel features + 2 base-collinear features.
        clade_vals = (clusters % 3).astype(np.float64)
        X_cand = np.column_stack([
            clade_vals,
            clade_vals * 2.0 + rng.normal(scale=0.02, size=n_all),
            rng.normal(size=(n_all, 4)),
            X_base[:, 0] + rng.normal(scale=0.02, size=n_all),
            X_base[:, 1] - X_base[:, 2] + rng.normal(scale=0.02, size=n_all),
        ])
        y = (1.5 * X_base[:, 0] + 1.2 * X_cand[:, 2] + rng.normal(scale=0.4, size=n_all)) > 0.0

        # Also test a deceptive block: clade-confounded cols + base-collinear cols ONLY (no novel non-clade cols).
        # M03 drops the clade cols, and recomputing M02 on surviving cols rejects the block!
        X_deceptive = np.column_stack([
            clade_vals,
            clade_vals + rng.normal(scale=0.01, size=n_all),
            X_base[:, 0] + rng.normal(scale=0.01, size=n_all),
            X_base[:, 1] + rng.normal(scale=0.01, size=n_all),
        ])

        global_max_abs_diff = 0.0
        folds_checked = 0
        for fold_id in range(5):
            test_mask = outer_folds == fold_id
            train_mask = ~test_mask
            tr_idx = np.flatnonzero(train_mask)

            # Clean evaluation on train_idx only
            gate_clean = FAG.evaluate_candidate_block_gate(
                X_base,
                X_cand,
                clusters,
                train_idx=tr_idx,
                ridge_alpha=1.0,
                min_residual_var=0.25,
                max_cluster_r2=0.85,
                block_name="cand_mixed",
            )
            self.assertTrue(gate_clean.admitted)
            self.assertFalse(gate_clean.keep_mask[0])
            self.assertFalse(gate_clean.keep_mask[1])
            self.assertTrue(bool(np.all(gate_clean.keep_mask[2:])))

            # Deceptive block must be rejected once M03 strips clade markers and M02 sees collinearity.
            gate_decep = FAG.evaluate_candidate_block_gate(
                X_base,
                X_deceptive,
                clusters,
                train_idx=tr_idx,
                ridge_alpha=1.0,
                min_residual_var=0.25,
                max_cluster_r2=0.85,
                block_name="cand_deceptive",
            )
            self.assertFalse(gate_decep.admitted)
            self.assertFalse(gate_decep.m02_passed)

            # Poison outer test fold labels, features, AND cluster labels aggressively!
            y_poison = y.copy()
            y_poison[test_mask] = ~y_poison[test_mask]
            X_base_poison = X_base.copy()
            X_base_poison[test_mask] = 999.0
            X_cand_poison = X_cand.copy()
            X_cand_poison[test_mask] = -777.0
            clusters_poison = clusters.copy()
            clusters_poison[test_mask] = 99999

            # Run downstream train-fold model fit using gated candidate features to verify end-to-end 0.0 diff.
            gate_poison = FAG.evaluate_candidate_block_gate(
                X_base_poison,
                X_cand_poison,
                clusters_poison,
                train_idx=tr_idx,
                ridge_alpha=1.0,
                min_residual_var=0.25,
                max_cluster_r2=0.85,
                block_name="cand_mixed",
            )

            r2_diff = float(np.max(np.abs(gate_clean.m03.per_feature_r2 - gate_poison.m03.per_feature_r2)))
            m02_diff = float(
                np.max(
                    np.abs(
                        gate_clean.m02.per_feature_residual_var_frac
                        - gate_poison.m02.per_feature_residual_var_frac
                    )
                )
            )
            frac_diff = abs(gate_clean.m02.residual_var_frac - gate_poison.m02.residual_var_frac)

            # Verify downstream fit on training fold using gated features is also bit-identical under y_poison.
            fit_clean = CMP.fit_block_l2_logistic(
                [X_base[tr_idx], gate_clean.transform(X_cand[tr_idx])],
                y[tr_idx],
                [1.0, 1.0],
            )
            fit_poison = CMP.fit_block_l2_logistic(
                [X_base_poison[tr_idx], gate_poison.transform(X_cand_poison[tr_idx])],
                y_poison[tr_idx],
                [1.0, 1.0],
            )
            coef_diff = float(np.max(np.abs(fit_clean["coef"] - fit_poison["coef"])))

            fold_max = max(r2_diff, m02_diff, frac_diff, coef_diff)
            global_max_abs_diff = max(global_max_abs_diff, fold_max)
            self.assertEqual(fold_max, 0.0)
            self.assertEqual(gate_clean.admitted, gate_poison.admitted)
            np.testing.assert_array_equal(gate_clean.keep_mask, gate_poison.keep_mask)
            folds_checked += 1

        self.assertEqual(folds_checked, 5)
        self.assertEqual(global_max_abs_diff, 0.0)


if __name__ == "__main__":
    unittest.main()
