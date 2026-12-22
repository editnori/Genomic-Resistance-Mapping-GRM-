"""Comprehensive unit, mathematical-invariance, zero-ID, XSS, and SciPy-free tests
for the Wave 15 Track 1 Unified Tabular Triage Engine & Diagnostic Card CLI:
- `scripts/selective/triage_card.py`
- `scripts/rawread-triage/rawread_triage/cli.py` (`render-card` / `triage-card`)
"""

from __future__ import annotations

from html.parser import HTMLParser
import importlib.util
import json
import math
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest
from typing import Any, Dict, List, Tuple

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[2]
SELECTIVE_DIR = REPO / "scripts" / "selective"
RAWREAD_DIR = REPO / "scripts" / "rawread-triage"
CLI_SCRIPT = RAWREAD_DIR / "triage_cli.py"

for _p in (str(SELECTIVE_DIR), str(RAWREAD_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import calibration as cal  # noqa: E402
import triage_card as tc  # noqa: E402
from rawread_triage.sanitize import ZeroIdViolationError, assert_zero_id_payload  # noqa: E402


def _load_mic_clinical_prob_module():
    spec = importlib.util.spec_from_file_location(
        "mic_clinical_prob_ref", REPO / "scripts" / "block-t1" / "mic_clinical_prob.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _make_mode_a_bundle(
    *,
    seed: int = 1501,
    n_cal: int = 120,
    n_records: int = 6,
    prior_status: str = "prior_recalibrated_native",
    apply_prior_odds_shift: bool = False,
    combiner_method: str = "fisher_rao_l2",
    payoff_mode: str | None = "analytic_balanced",
    conformal_preset: str = "asymmetric_clinical",
    include_gp: bool = True,
    include_mic: bool = True,
) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)
    y_cal = (rng.random(n_cal) < 0.30).astype(int)
    y_cal[:6] = [1, 1, 1, 0, 0, 0]
    logits = np.where(y_cal == 1, rng.normal(1.6, 0.9, n_cal), rng.normal(-1.6, 0.9, n_cal))
    v0 = cal.sigmoid(logits)
    v1 = v0.copy()  # exact clone -> must be dropped by Zero-Clone L1 dedup
    v2 = cal.sigmoid(0.85 * logits + rng.normal(0.0, 0.45, n_cal))
    v3 = cal.sigmoid(0.75 * logits + rng.normal(0.0, 0.65, n_cal))
    oof_mat = np.column_stack([v0, v1, v2, v3])

    ref_cal: Dict[str, Any] = {
        "oof_probs": oof_mat.tolist(),
        "oof_labels": y_cal.tolist(),
        "view_families": ["amr_linear", "amr_linear", "kmer_linear", "tree_gbdt"],
    }
    if include_gp:
        X_uq = np.maximum(rng.normal(2.0, 0.25, size=(40, 6)), 0.05)
        ref_cal["X_uq_train"] = X_uq.tolist()
        ref_cal["gp_uq_config"] = {
            "allow_conformal_rescaling": False,
            "random_state": 42,
            "borderline_quantile": 0.80,
            "ood_quantile": 0.95,
        }
    if include_mic:
        y_mic = rng.integers(-3, 5, size=30).astype(float)
        mu_mic = y_mic + rng.normal(0.0, 0.75, size=30)
        ref_cal["mic_oof"] = {
            "y_exact_oof": y_mic.tolist(),
            "mu_oof": mu_mic.tolist(),
            "r_above_threshold": 0.0,
            "scale_match_variance": False,
            "unit": "mg/L",
            "censor_labels": ["Exact", "AtMost", "Above", "Exact"],
        }

    records: List[Dict[str, Any]] = []
    for i in range(n_records):
        base_z = 2.4 if i % 3 == 0 else (-2.2 if i % 3 == 1 else 0.05)
        vp = [
            float(cal.sigmoid(np.array([base_z]))[0]),
            float(cal.sigmoid(np.array([base_z]))[0]),
            float(cal.sigmoid(np.array([base_z * 0.9 + 0.1]))[0]),
            float(cal.sigmoid(np.array([base_z * 0.8 - 0.1]))[0]),
        ]
        pred: Dict[str, Any] = {
            "target_id": "ciprofloxacin",
            "view_probs": vp,
            "catalog_marker_present": (i % 3 == 0),
        }
        if i % 3 == 0:
            pred["catalog_marker_count"] = 2
            pred["catalog_markers"] = ["gyrA_S83L", "parC_S80I"]
        if include_gp:
            if i == n_records - 1:
                pred["x_uq"] = [9.5, 0.01, 8.2, 0.01, 7.1, 0.02]  # clear OOD
            else:
                pred["x_uq"] = np.maximum(rng.normal(2.0, 0.20, size=6), 0.05).tolist()
        if include_mic:
            mu_val = 2.5 if i % 3 == 0 else (-2.0 if i % 3 == 1 else 0.4)
            pred["quantitative_mic"] = {"mu_latent": mu_val}
        records.append({"record_label": f"SYN-REC-{i + 1:02d}", "predictions": [pred]})

    return {
        "schema": tc.TRIAGE_BUNDLE_SCHEMA,
        "bundle_label": "Synthetic Multi-View Diagnostic Panel",
        "panel_context": {
            "organism": "Escherichia coli",
            "assay_panel": "Synthetic Tabular Panel v1",
            "model_version": "w15-test",
            "notes": "Anonymous synthetic validation bundle.",
        },
        "guardrails": {
            "verify_streaming_invariance": True,
            "defer_on_ood": True,
            "defer_on_policy_disagreement": True,
            "discovery_indices": [0, 1, 2, 3],
            "confirmation_indices": [4, 5, 6, 7],
        },
        "targets": [
            {
                "target_id": "ciprofloxacin",
                "target_name": "Ciprofloxacin",
                "species": "Escherichia coli",
                "prior_calibration_status": prior_status,
                "apply_prior_odds_shift": apply_prior_odds_shift,
                "conformal": {
                    "policy": "v2_nonempty_mondrian",
                    "preset": conformal_preset,
                },
                "combiner": {
                    "method": combiner_method,
                    "weighting": "oof_log_loss",
                    "log_loss_temperature": 0.25,
                    "min_l1_dedup": 2e-3,
                    "max_per_family": 2,
                    "payoff_mode": payoff_mode,
                    "vme_cost": 1.5,
                    "me_cost": 1.0,
                },
                "reference_calibration": ref_cal,
            }
        ],
        "records": records,
    }


class _DomSecurityInspector(HTMLParser):
    """Strict HTML DOM inspector checking script blocks, event handlers, and URL attributes."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.scripts: List[str] = []
        self.styles: List[str] = []
        self._in_script = False
        self._in_style = False
        self._buf: List[str] = []
        self.event_attrs: List[Tuple[str, str]] = []
        self.url_attrs: List[Tuple[str, str, str]] = []
        self.link_tags: List[Dict[str, str | None]] = []
        self.text_nodes: List[str] = []

    def handle_starttag(self, tag: str, attrs: List[Tuple[str, str | None]]) -> None:
        t = tag.lower()
        attr_map = dict(attrs)
        if t == "link":
            self.link_tags.append(attr_map)
        for k, v in attrs:
            kl = k.lower()
            val = "" if v is None else str(v)
            if kl.startswith("on"):
                self.event_attrs.append((t, kl))
            if kl in ("href", "src", "action", "formaction", "xlink:href", "data"):
                self.url_attrs.append((t, kl, val))
        if t == "script":
            self._in_script = True
            self._buf = []
        elif t == "style":
            self._in_style = True
            self._buf = []

    def handle_endtag(self, tag: str) -> None:
        t = tag.lower()
        if t == "script" and self._in_script:
            self.scripts.append("".join(self._buf))
            self._in_script = False
            self._buf = []
        elif t == "style" and self._in_style:
            self.styles.append("".join(self._buf))
            self._in_style = False
            self._buf = []

    def handle_data(self, data: str) -> None:
        if self._in_script or self._in_style:
            self._buf.append(data)
        else:
            self.text_nodes.append(data)


class TestStreamingInvarianceAndParity(unittest.TestCase):
    def test_exact_batch_size_1_vs_batched_permuted_and_unrelated_records_invariance(self) -> None:
        bundle = _make_mode_a_bundle(seed=1501, n_records=6)
        rep_batch = tc.evaluate_triage_bundle(bundle)

        # Verify built-in exhaustive streaming attestation
        st = rep_batch["guardrails_audit"]["streaming_invariance"]
        self.assertEqual(st["status"], "VERIFIED_ZERO_DIFF")
        self.assertEqual(st["verification_scope"], "exhaustive")
        self.assertEqual(st["max_abs_prob_diff"], 0.0)
        self.assertEqual(st["max_abs_sigma_gp_diff"], 0.0)
        self.assertEqual(st["max_abs_mic_prob_diff"], 0.0)
        self.assertEqual(st["n_discrete_diffs"], 0)
        self.assertEqual(rep_batch["guardrails_audit"]["zero_clone_deduplication"]["total_clones_dropped"], 1)

        by_label_batch = {r["record_label"]: r for r in rep_batch["records"]}

        # 1. Exact batch_size = 1 isolated runs
        for rec in bundle["records"]:
            single_bundle = {**bundle, "records": [rec]}
            rep_single = tc.evaluate_triage_bundle(single_bundle)
            self.assertEqual(
                rep_single["guardrails_audit"]["streaming_invariance"]["verification_scope"],
                "synthetic_batch2_probe",
            )
            self.assertEqual(rep_single["records"][0], by_label_batch[rec["record_label"]])

        # 2. Reversed / permuted record order
        perm_bundle = {**bundle, "records": list(reversed(bundle["records"]))}
        rep_perm = tc.evaluate_triage_bundle(perm_bundle)
        for rec_out in rep_perm["records"]:
            self.assertEqual(rec_out, by_label_batch[rec_out["record_label"]])

        # 3. Adding unrelated extreme records must cause 0.000e+00 drift on existing records
        extra_rec = {
            "record_label": "SYN-EXTRA-99",
            "predictions": [
                {
                    "target_id": "ciprofloxacin",
                    "view_probs": [0.999999, 0.999999, 0.000001, 0.5],
                    "catalog_marker_present": False,
                    "x_uq": [50.0, 50.0, 50.0, 50.0, 50.0, 50.0],
                    "quantitative_mic": {"mu_latent": 12.0},
                }
            ],
        }
        aug_bundle = {**bundle, "records": [extra_rec, *bundle["records"]]}
        rep_aug = tc.evaluate_triage_bundle(aug_bundle)
        for rec_out in rep_aug["records"]:
            if rec_out["record_label"] in by_label_batch:
                self.assertEqual(rec_out, by_label_batch[rec_out["record_label"]])

    def test_mode_a_export_to_mode_b_exact_roundtrip_parity(self) -> None:
        configs = [
            ("fisher_rao_l2", "analytic_balanced", "prior_recalibrated_native", False),
            ("pseudo_huber_logit", "balanced_bayes_cost", "balanced_50_50_raw", True),
            ("linear_mean", None, "balanced_50_50_raw", False),
        ]
        for method, pmode, prior_st, do_shift in configs:
            with self.subTest(method=method, payoff_mode=pmode, shift=do_shift):
                b_a = _make_mode_a_bundle(
                    seed=1502,
                    n_records=4,
                    prior_status=prior_st,
                    apply_prior_odds_shift=do_shift,
                    combiner_method=method,
                    payoff_mode=pmode,
                )
                fitted_map, _ = tc.prepare_target_calibrations(b_a)
                ft = fitted_map["ciprofloxacin"]
                frozen_art = json.loads(json.dumps(tc.export_frozen_target_calibration(ft), allow_nan=False))
                rep_a = tc.evaluate_triage_bundle(b_a)

                # Build matching Mode B bundle with exact sigma_gp from fitted GP model
                b_b_records = []
                for rec_raw in b_a["records"]:
                    p_raw = dict(rec_raw["predictions"][0])
                    x_vec = np.asarray(p_raw.pop("x_uq"), dtype=np.float64).reshape(1, -1)
                    assert ft.gp_model is not None
                    p_raw["sigma_gp"] = float(ft.gp_model.predict_sigma(x_vec)[0])
                    b_b_records.append({"record_label": rec_raw["record_label"], "predictions": [p_raw]})

                t_b = dict(b_a["targets"][0])
                t_b.pop("reference_calibration")
                t_b["frozen_calibration"] = frozen_art
                b_b = {**b_a, "targets": [t_b], "records": b_b_records}
                fitted_map_b, _ = tc.prepare_target_calibrations(b_b)
                ft_b = fitted_map_b["ciprofloxacin"]
                rep_b = tc.evaluate_triage_bundle(b_b)

                # Compare BOTH rounded reports AND unrounded float64 raw kernel outputs (<= 1e-15)
                for rec_a_raw, rec_b_raw, ra, rb in zip(b_a["records"], b_b["records"], rep_a["records"], rep_b["records"]):
                    _, raw_a = tc._score_single_prediction(
                        ft,
                        rec_a_raw["predictions"][0],
                        defer_on_ood=True,
                        defer_on_policy_disagreement=True,
                        censor_audits=[],
                    )
                    _, raw_b = tc._score_single_prediction(
                        ft_b,
                        rec_b_raw["predictions"][0],
                        defer_on_ood=True,
                        defer_on_policy_disagreement=True,
                        censor_audits=[],
                    )
                    for k in ("p_pooled", "p_point", "p_conformal_platt", "sigma_gp", "p_resistant_student_t4"):
                        self.assertLessEqual(abs(float(raw_a[k]) - float(raw_b[k])), 1e-15, msg=f"unrounded diff on {k}")

                    pa = ra["predictions"][0]
                    pb = rb["predictions"][0]
                    self.assertEqual(pa["triage_decision"], pb["triage_decision"])
                    self.assertEqual(pa["locked_risk_tier"], pb["locked_risk_tier"])
                    self.assertEqual(pa["deferral_reasons"], pb["deferral_reasons"])
                    self.assertEqual(pa["warning_flags"], pb["warning_flags"])
                    self.assertEqual(pa["conformal"]["conformal_set"], pb["conformal"]["conformal_set"])
                    self.assertEqual(pa["probabilities"], pb["probabilities"])
                    self.assertEqual(pa["gp_applicability"]["tier"], pb["gp_applicability"]["tier"])
                    self.assertEqual(pa["gp_applicability"]["sigma_gp"], pb["gp_applicability"]["sigma_gp"])
                    self.assertEqual(pa["quantitative_mic"]["p_resistant_student_t4"], pb["quantitative_mic"]["p_resistant_student_t4"])

    def test_prior_shift_fits_decision_rule_on_shifted_native_scale(self) -> None:
        # Directly verifies Gate A Astra P0-1: when apply_prior_odds_shift=True on 50/50 raw
        # scores with pi_train=0.20, the threshold/payoff is fitted strictly on shifted oof_point.
        rng = np.random.default_rng(1503)
        n_pos, n_neg = 20, 80
        y_cal = np.array([1] * n_pos + [0] * n_neg, dtype=int)
        # 50/50-balanced raw scores centered around 0.5
        s_pos = cal.sigmoid(rng.normal(1.8, 0.6, size=n_pos))
        s_neg = cal.sigmoid(rng.normal(-1.8, 0.6, size=n_neg))
        oof_raw = np.concatenate([s_pos, s_neg])

        bundle = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "targets": [
                {
                    "target_id": "ampicillin",
                    "species": "Escherichia coli",
                    "prior_calibration_status": "balanced_50_50_raw",
                    "apply_prior_odds_shift": True,
                    "conformal": {"policy": "v2_nonempty_mondrian", "preset": "symmetric"},
                    "combiner": {
                        "payoff_mode": None,
                        "threshold_mode": "balanced_accuracy",
                        "min_threshold": 0.05,
                        "max_threshold": 0.95,
                    },
                    "reference_calibration": {
                        "oof_probs": oof_raw.tolist(),
                        "oof_labels": y_cal.tolist(),
                    },
                }
            ],
            "records": [
                {
                    "record_label": "SYN-PRIOR-01",
                    "predictions": [
                        {
                            "target_id": "ampicillin",
                            "prob": 0.50,
                            "catalog_marker_present": False,
                        }
                    ],
                }
            ],
        }
        rep = tc.evaluate_triage_bundle(bundle)
        pred = rep["records"][0]["predictions"][0]
        # 0.50 on 50/50 scale shifts to exact native prevalence 0.20!
        self.assertAlmostEqual(pred["probabilities"]["p_pooled"], 0.50, places=6)
        self.assertAlmostEqual(pred["probabilities"]["p_point"], 0.20, places=6)
        self.assertTrue(pred["prior_calibration"]["point_score_prior_recalibrated"])
        self.assertEqual(pred["prior_calibration"]["threshold_risk_badge_status"], "CALIBRATED_NATIVE_PRIOR")
        # Threshold fitted on shifted native scale must be far below 0.50 (~0.20), NOT ~0.50
        self.assertLess(pred["probabilities"]["effective_threshold"], 0.35)


class TestConformalStudentT4AndRiskTiers(unittest.TestCase):
    def test_v2_nonempty_mondrian_zero_empty_sets_and_forbidden_policies_blocked(self) -> None:
        rng = np.random.default_rng(1504)
        # Tightly separated OOF so q_r + q_s < 1.0 (dead zone at p = 0.50)
        y_cal = np.array([1] * 100 + [0] * 100, dtype=int)
        oof = np.concatenate([rng.uniform(0.88, 0.99, 100), rng.uniform(0.01, 0.12, 100)])

        bundle = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "targets": [
                {
                    "target_id": "meropenem",
                    "species": "Klebsiella pneumoniae",
                    "prior_calibration_status": "prior_recalibrated_native",
                    "conformal": {"policy": "v2_nonempty_mondrian", "preset": "high_sensitivity_vme"},
                    "reference_calibration": {"oof_probs": oof.tolist(), "oof_labels": y_cal.tolist()},
                }
            ],
            "records": [
                {
                    "record_label": "SYN-DEADZONE-01",
                    "predictions": [
                        {"target_id": "meropenem", "prob": 0.50, "catalog_marker_present": False}
                    ],
                },
                {
                    "record_label": "SYN-DEADZONE-02",
                    "predictions": [
                        {"target_id": "meropenem", "prob": 0.50, "catalog_marker_present": True}
                    ],
                },
            ],
        }
        rep = tc.evaluate_triage_bundle(bundle)
        self.assertEqual(rep["summary"]["n_conformal_empty"], 0)
        self.assertEqual(rep["summary"]["conformal_empty_rate"], 0.0)
        p0 = rep["records"][0]["predictions"][0]
        p1 = rep["records"][1]["predictions"][0]
        self.assertEqual(p0["conformal"]["conformal_set"], ["R", "S"])
        self.assertEqual(p1["conformal"]["conformal_set"], ["R", "S"])
        self.assertEqual(p0["triage_decision"], "DEFER_TO_LAB")
        # S=0 vs S=1 NEVER changes Mondrian thresholds or sets
        self.assertEqual(p0["conformal"]["q_r"], p1["conformal"]["q_r"])
        self.assertEqual(p0["conformal"]["q_s"], p1["conformal"]["q_s"])
        self.assertEqual(p0["conformal"]["alpha_r"], 0.02)
        self.assertEqual(p0["conformal"]["alpha_s"], 0.10)

        # Forbidden conformal policies must fail closed
        for bad_pol in (
            "ys_stratified_mondrian",
            "y_s_stratified",
            "cat_strat_mondrian",
            "stratified_mondrian",
            "online_aci",
            "online_aci_mondrian",
            "legacy_mondrian",
            "mondrian",
            "lswc",
        ):
            bad = json.loads(json.dumps(bundle))
            bad["targets"][0]["conformal"]["policy"] = bad_pol
            with self.subTest(policy=bad_pol):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(bad)

        # Forbidden oracle/stratification/rescaling keys fail closed at every level
        for bad_key in ("pi_target", "test_prevalence", "allow_oracle_diagnostic", "stratify_by_catalog", "sigma_gp_rescale"):
            bad = json.loads(json.dumps(bundle))
            bad["targets"][0]["conformal"][bad_key] = 0.2
            with self.subTest(key=bad_key):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(bad)

    def test_student_t4_exact_cdf_parity_tails_and_gray_zone_boundaries(self) -> None:
        mic_ref = _load_mic_clinical_prob_module()

        # Exact closed-form analytical points for Student-t(nu=4):
        # F(0) = 0.5; at z = 2, u = 1/sqrt(2), F(2) = 0.5 + 0.25*(1/sqrt(2))*(2.5) = 0.5 + 5/(8*sqrt(2))
        self.assertEqual(tc.student_t4_cdf(0.0), 0.5)
        expected_2 = 0.5 + 5.0 / (8.0 * math.sqrt(2.0))
        self.assertAlmostEqual(tc.student_t4_cdf(2.0), expected_2, places=15)
        self.assertAlmostEqual(tc.student_t4_cdf(-2.0), 1.0 - expected_2, places=15)
        self.assertEqual(tc.student_t4_cdf(float("-inf")), 0.0)
        self.assertEqual(tc.student_t4_cdf(float("inf")), 1.0)
        self.assertTrue(math.isnan(tc.student_t4_cdf(float("nan"))))

        # Deep tails, symmetry, monotonicity, and <= 1e-15 parity vs scripts/block-t1/mic_clinical_prob.py
        grid = np.array(
            [-1e155, -1e150, -1e12, -1e6, -100.0, -10.0, -2.0, -0.5, 0.0, 0.5, 2.0, 10.0, 100.0, 1e6, 1e12, 1e150, 1e155],
            dtype=np.float64,
        )
        got = tc.student_t4_cdf(grid)
        ref = mic_ref.student_t4_cdf(grid)
        self.assertLessEqual(float(np.max(np.abs(got - ref))), 1e-15)
        self.assertTrue(np.all(np.diff(got) >= 0.0))
        # Exact left-tail non-zero precision at z = -1e6: F(-z) ~= 3 / z^4 = 3.0e-24
        self.assertAlmostEqual(tc.student_t4_cdf(-1e6) / 3.0e-24, 1.0, places=9)
        for z in (0.25, 1.5, 8.0, 50.0):
            self.assertAlmostEqual(tc.student_t4_cdf(-z) + tc.student_t4_cdf(z), 1.0, places=15)

        # forward_noise_prob_resistant parity (both scale_match_variance False and True)
        mus = np.array([-3.0, -0.5, 0.5, 1.25, 4.0], dtype=np.float64)
        for smv in (False, True):
            p_got = tc.student_t4_prob_resistant(mus, 0.85, 0.0, scale_match_variance=smv)
            p_ref = mic_ref.forward_noise_prob_resistant(
                mus, 0.85, 0.0, kernel="student_t4", scale_match_variance=smv
            )
            self.assertLessEqual(float(np.max(np.abs(p_got - p_ref))), 1e-15)

        # calibrate_kernel_scale_oof parity
        rng = np.random.default_rng(1505)
        y_ex = rng.integers(-2, 4, size=40).astype(float)
        mu_ex = y_ex + rng.normal(0.0, 0.9, size=40)
        c_got = tc.calibrate_student_t4_scale_oof(y_ex, mu_ex)
        c_ref = mic_ref.calibrate_kernel_scale_oof(y_ex, mu_ex, kernel="student_t4")
        self.assertLessEqual(abs(c_got["sigma"] - c_ref["sigma"]), 1e-15)
        self.assertLessEqual(abs(c_got["mean_nll"] - c_ref["mean_nll"]), 1e-15)

        # Exact +/-1.5 gray-zone & +/-0.5 flanking boundary tests around r_above + 0.5 = 0.5
        b = _make_mode_a_bundle(seed=1506, n_records=4, include_gp=False, include_mic=True)
        for rec, mu_val in zip(b["records"], (1.0, 1.0001, 2.0, 2.0001)):
            rec["predictions"][0]["quantitative_mic"] = {"mu_latent": mu_val}
        rep = tc.evaluate_triage_bundle(b)
        mics = [r["predictions"][0]["quantitative_mic"] for r in rep["records"]]
        # mu=1.0 -> dist=0.5 (both flanking and gray zone); mu=1.0001 -> gray zone only
        self.assertTrue(mics[0]["in_immediate_flanking_pm0p5"])
        self.assertTrue(mics[0]["in_breakpoint_gray_zone_pm1p5"])
        self.assertFalse(mics[1]["in_immediate_flanking_pm0p5"])
        self.assertTrue(mics[1]["in_breakpoint_gray_zone_pm1p5"])
        # mu=2.0 -> dist=1.5 (gray zone); mu=2.0001 -> outside gray zone
        self.assertTrue(mics[2]["in_breakpoint_gray_zone_pm1p5"])
        self.assertFalse(mics[3]["in_breakpoint_gray_zone_pm1p5"])
        # Exact +/-1 two-fold dilution interval check for mu=2.0 -> [2^1=2, 2^3=8]
        self.assertEqual(mics[2]["predicted_concentration"], 4.0)
        self.assertEqual(mics[2]["concentration_interval_pm1"], [2.0, 8.0])

    def test_exhaustive_risk_tier_precedence_and_prior_warnings(self) -> None:
        base_target: Dict[str, Any] = {
            "target_id": "ceftriaxone",
            "species": "Escherichia coli",
            "prior_calibration_status": "prior_recalibrated_native",
            "conformal": {"policy": "v2_nonempty_mondrian", "preset": "asymmetric_clinical"},
            "frozen_calibration": {
                "prior_calibration_status": "prior_recalibrated_native",
                "combiner_method": "identity",
                "n_input_views": 1,
                "decision_rule_type": "threshold",
                "threshold": 0.40,
                "platt_applied": False,
                "conformal_q_r": 0.30,  # in_R iff p >= 0.70
                "conformal_q_s": 0.25,  # in_S iff p <= 0.25
                "gp_uq": {
                    "borderline_threshold": 0.35,
                    "ood_threshold": 0.55,
                    "allow_conformal_rescaling": False,
                },
            },
        }
        bundle = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "targets": [base_target],
            "records": [
                # High-confidence Auto-R (S=1, in-domain, native prior)
                {"record_label": "SYN-TIER-01", "predictions": [{"target_id": "ceftriaxone", "prob": 0.90, "catalog_marker_present": True, "sigma_gp": 0.20}]},
                # Caution Auto-R (borderline GP)
                {"record_label": "SYN-TIER-02", "predictions": [{"target_id": "ceftriaxone", "prob": 0.90, "catalog_marker_present": True, "sigma_gp": 0.42}]},
                # High-confidence Auto-S (S=1, in-domain)
                {"record_label": "SYN-TIER-03", "predictions": [{"target_id": "ceftriaxone", "prob": 0.10, "catalog_marker_present": True, "sigma_gp": 0.20}]},
                # Caution Auto-S (S=1, borderline GP)
                {"record_label": "SYN-TIER-04", "predictions": [{"target_id": "ceftriaxone", "prob": 0.10, "catalog_marker_present": True, "sigma_gp": 0.42}]},
                # Elevated-caution Auto-S (S=0 catalog-blind)
                {"record_label": "SYN-TIER-05", "predictions": [{"target_id": "ceftriaxone", "prob": 0.10, "catalog_marker_present": False, "sigma_gp": 0.20}]},
                # Defer via GP OOD (conformal singleton {R} overridden to DEFER_TO_LAB)
                {"record_label": "SYN-TIER-06", "predictions": [{"target_id": "ceftriaxone", "prob": 0.90, "catalog_marker_present": True, "sigma_gp": 0.70}]},
                # Defer via conformal abstain (dead-zone 0.50 -> {R, S})
                {"record_label": "SYN-TIER-07", "predictions": [{"target_id": "ceftriaxone", "prob": 0.50, "catalog_marker_present": False, "sigma_gp": 0.20}]},
            ],
        }
        rep = tc.evaluate_triage_bundle(bundle)
        tiers = [r["predictions"][0]["locked_risk_tier"] for r in rep["records"]]
        self.assertEqual(
            tiers,
            [
                "AUTO_CALL_R_HIGH_CONFIDENCE",
                "AUTO_CALL_R_CAUTION",
                "AUTO_CALL_S_HIGH_CONFIDENCE",
                "AUTO_CALL_S_CAUTION",
                "AUTO_CALL_S_ELEVATED_CAUTION",
                "DEFER_TO_LAB",
                "DEFER_TO_LAB",
            ],
        )
        # Confirm OOD deferral did NOT mutate conformal set
        ood_pred = rep["records"][5]["predictions"][0]
        self.assertEqual(ood_pred["conformal"]["conformal_set"], ["R"])
        self.assertIn("gp_out_of_domain", ood_pred["deferral_reasons"])

        # Uncalibrated 50/50 prior warning test
        raw_t = json.loads(json.dumps(base_target))
        raw_t["prior_calibration_status"] = "balanced_50_50_raw"
        raw_t["frozen_calibration"]["prior_calibration_status"] = "balanced_50_50_raw"
        raw_t["frozen_calibration"]["prior_odds_shift_applied"] = False
        rep_raw = tc.evaluate_triage_bundle({**bundle, "targets": [raw_t], "records": [bundle["records"][0]]})
        self.assertFalse(rep_raw["summary"]["all_targets_prior_recalibrated"])
        p_raw = rep_raw["records"][0]["predictions"][0]
        self.assertEqual(p_raw["prior_calibration"]["threshold_risk_badge_status"], "WARNING_UNRECALIBRATED_PRIOR")
        self.assertIn("prior_not_native_recalibrated", p_raw["warning_flags"])
        self.assertEqual(p_raw["locked_risk_tier"], "AUTO_CALL_R_CAUTION")
        html_raw = tc.render_triage_card_html(rep_raw)
        self.assertIn("Prior-Calibration Warning", html_raw)


class TestFailClosedValidationZeroIdAndXss(unittest.TestCase):
    def test_fail_closed_invalid_nan_bool_degenerate_and_unknown_keys(self) -> None:
        # 1. Duplicate JSON keys and NaN/Infinity JSON constants
        with self.assertRaises(tc.DuplicateJsonKeyError):
            tc.loads_triage_bundle_json('{"schema": "grm-triage-bundle-v1", "schema": "grm-triage-bundle-v1"}')
        with self.assertRaises(ValueError):
            tc.loads_triage_bundle_json('{"prob": NaN}')
        with self.assertRaises(ValueError):
            tc.loads_triage_bundle_json('{"prob": Infinity}')

        base = _make_mode_a_bundle(seed=1507, n_records=2)

        # 2. Unknown key at top level / nested blocks
        bad = json.loads(json.dumps(base))
        bad["unexpected_key"] = 123
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad)

        # 3. Out-of-range / NaN / bool probabilities
        for bad_val in (-0.01, 1.01, float("nan"), float("inf"), True):
            bad = json.loads(json.dumps(base))
            bad["records"][0]["predictions"][0]["view_probs"][0] = bad_val
            with self.subTest(bad_val=bad_val):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(bad)

        # 4. Single-class OOF and constant zero-variance OOF fail closed
        bad_sc = json.loads(json.dumps(base))
        bad_sc["targets"][0]["reference_calibration"]["oof_labels"] = [0] * len(bad_sc["targets"][0]["reference_calibration"]["oof_labels"])
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_sc)

        bad_const = json.loads(json.dumps(base))
        bad_const["targets"][0]["reference_calibration"]["oof_probs"] = [
            [0.0, 0.0, 0.0, 0.0] for _ in bad_const["targets"][0]["reference_calibration"]["oof_labels"]
        ]
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_const)

        # 5. PlattScaler overflow fix under -W error on extreme skewed probabilities
        p_skew = np.array([0.0] * 19 + [1e-4], dtype=np.float64)
        y_skew = np.array([0] * 10 + [1] * 10, dtype=np.int8)
        ps = cal.PlattScaler().fit(p_skew, y_skew)
        self.assertTrue(math.isfinite(ps.slope_) and math.isfinite(ps.intercept_))

        # 6. GP conformal rescaling guard (Mode A and Mode B)
        bad_gp = json.loads(json.dumps(base))
        bad_gp["targets"][0]["reference_calibration"]["gp_uq_config"]["allow_conformal_rescaling"] = True
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_gp)

        # 7. Contradictory catalog_marker_present vs count / markers
        bad_cat = json.loads(json.dumps(base))
        bad_cat["records"][0]["predictions"][0]["catalog_marker_present"] = False
        bad_cat["records"][0]["predictions"][0]["catalog_markers"] = ["gyrA_S83L"]
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_cat)

        # 8. Invalid censor labels & invalid/overlapping/boolean discovery_indices
        bad_cen = json.loads(json.dumps(base))
        bad_cen["guardrails"]["censor_labels"] = ["Exact", "Below"]
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_cen)

        for bad_idx in ([True, 1], [1.5, 2], [-1, 2], [0, 4]):
            bad_dis = json.loads(json.dumps(base))
            bad_dis["guardrails"]["discovery_indices"] = bad_idx
            with self.subTest(bad_idx=bad_idx):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(bad_dis)

        # 9. Mode B non-monotone reversed payoff matrix & mismatched overrides fail closed
        bad_payoff = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "targets": [
                {
                    "target_id": "t1",
                    "species": "Escherichia coli",
                    "prior_calibration_status": "prior_recalibrated_native",
                    "conformal": {"policy": "v2_nonempty_mondrian"},
                    "frozen_calibration": {
                        "prior_calibration_status": "prior_recalibrated_native",
                        "combiner_method": "identity",
                        "n_input_views": 1,
                        "decision_rule_type": "payoff_matrix",
                        "payoff_matrix": [[0.0, 0.7], [0.3, 0.0]],  # reversed! higher p calls S
                        "platt_applied": False,
                        "conformal_q_r": 0.2,
                        "conformal_q_s": 0.2,
                    },
                }
            ],
            "records": [{"record_label": "R1", "predictions": [{"target_id": "t1", "prob": 0.8, "catalog_marker_present": True}]}],
        }
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_payoff)

        # 10. Double prior shift on already native-recalibrated scores fails closed
        bad_shift = json.loads(json.dumps(base))
        bad_shift["targets"][0]["prior_calibration_status"] = "prior_recalibrated_native"
        bad_shift["targets"][0]["apply_prior_odds_shift"] = True
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_shift)

        # 11. Empty / single-row / NaN mic_oof and contradictory per-record MIC overrides fail closed
        for bad_y, bad_mu in (([], []), ([1.0], [1.0]), ([1.0, float("nan")], [1.0, 1.0])):
            bad_mic = json.loads(json.dumps(base))
            bad_mic["targets"][0]["reference_calibration"]["mic_oof"]["y_exact_oof"] = bad_y
            bad_mic["targets"][0]["reference_calibration"]["mic_oof"]["mu_oof"] = bad_mu
            with self.assertRaises(ValueError):
                tc.evaluate_triage_bundle(bad_mic)

        bad_mic_ovr = json.loads(json.dumps(base))
        bad_mic_ovr["records"][0]["predictions"][0]["quantitative_mic"]["sigma_oof"] = 2.5
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_mic_ovr)

        bad_mic_bp = json.loads(json.dumps(base))
        bad_mic_bp["records"][0]["predictions"][0]["quantitative_mic"]["r_above_threshold"] = 3.0
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_mic_bp)

        # 12. Mode B invalid selected_indices, bad weight sum, allow_conformal_rescaling=True, bad GP thresholds
        for mut_name, mut_patch in (
            ("dup_sel", {"combiner_method": "fisher_rao_l2", "n_input_views": 3, "selected_indices": [0, 0], "combiner_weights": [0.5, 0.5]}),
            ("bad_wsum", {"combiner_method": "fisher_rao_l2", "n_input_views": 2, "selected_indices": [0, 1], "combiner_weights": [0.6, 0.6]}),
            ("bad_qr", {"conformal_q_r": 1.2}),
            ("gp_rescale", {"gp_uq": {"borderline_threshold": 0.2, "ood_threshold": 0.5, "allow_conformal_rescaling": True}}),
            ("gp_inv", {"gp_uq": {"borderline_threshold": 0.6, "ood_threshold": 0.5, "allow_conformal_rescaling": False}}),
        ):
            mb = {
                "schema": tc.TRIAGE_BUNDLE_SCHEMA,
                "targets": [
                    {
                        "target_id": "t1",
                        "species": "Escherichia coli",
                        "prior_calibration_status": "prior_recalibrated_native",
                        "conformal": {"policy": "v2_nonempty_mondrian"},
                        "frozen_calibration": {
                            "prior_calibration_status": "prior_recalibrated_native",
                            "combiner_method": "identity",
                            "n_input_views": 1,
                            "decision_rule_type": "threshold",
                            "threshold": 0.5,
                            "platt_applied": False,
                            "conformal_q_r": 0.2,
                            "conformal_q_s": 0.2,
                            **mut_patch,
                        },
                    }
                ],
                "records": [{"record_label": "R1", "predictions": [{"target_id": "t1", "prob": 0.8, "catalog_marker_present": True}]}],
            }
            with self.subTest(mode_b_invalid=mut_name):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(mb)

        # 13. Advisory flags when defer_on_ood=False and defer_on_policy_disagreement=False
        adv_b = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "guardrails": {"defer_on_ood": False, "defer_on_policy_disagreement": False},
            "targets": [
                {
                    "target_id": "t1",
                    "species": "Escherichia coli",
                    "prior_calibration_status": "uncalibrated_unknown",
                    "conformal": {"policy": "v2_nonempty_mondrian"},
                    "frozen_calibration": {
                        "prior_calibration_status": "uncalibrated_unknown",
                        "combiner_method": "identity",
                        "n_input_views": 1,
                        "decision_rule_type": "threshold",
                        "threshold": 0.85,  # calls S at p=0.80
                        "platt_applied": False,
                        "conformal_q_r": 0.25,  # in_R at p=0.80 (nc_r=0.20)
                        "conformal_q_s": 0.25,  # not in_S at p=0.80 (nc_s=0.80) -> singleton {R}
                        "gp_uq": {"borderline_threshold": 0.3, "ood_threshold": 0.5, "allow_conformal_rescaling": False},
                    },
                }
            ],
            "records": [
                {
                    "record_label": "ADV-01",
                    "predictions": [
                        {"target_id": "t1", "prob": 0.80, "catalog_marker_present": True, "sigma_gp": 0.90}
                    ],
                }
            ],
        }
        rep_adv = tc.evaluate_triage_bundle(adv_b)
        p_adv = rep_adv["records"][0]["predictions"][0]
        self.assertEqual(p_adv["triage_decision"], "AUTO_CALL_R")
        self.assertEqual(p_adv["locked_risk_tier"], "AUTO_CALL_R_CAUTION")
        self.assertIn("gp_out_of_domain_advisory", p_adv["warning_flags"])
        self.assertIn("conformal_payoff_disagreement_advisory", p_adv["warning_flags"])
        self.assertIn("prior_not_native_recalibrated", p_adv["warning_flags"])
        self.assertEqual(p_adv["prior_calibration"]["threshold_risk_badge_status"], "WARNING_UNVERIFIED_PRIOR")

    def test_zero_id_sanitization_numeric_false_positive_immunity_and_cli_strict(self) -> None:
        # Build synthetic forbidden IDs at runtime so source text remains clean
        bs = "SAMN" + "01234567"
        sra = "SRR" + "9876543"
        prj = "PRJNA" + "000123"
        asm = "GCA_" + "000123456.1"
        portal_long = "562" + ".12345"
        portal_short = "562" + ".11"

        bundle = _make_mode_a_bundle(seed=1508, n_records=2)
        bundle["bundle_label"] = f"Panel {prj} {portal_long}"
        bundle["panel_context"]["notes"] = f"Run {sra} asm {asm}"
        bundle["records"][0]["record_label"] = bs
        bundle["records"][1]["record_label"] = portal_short
        # Extreme concentrations landing in [100..9,999,999] (548.75 and 16384 and 322739)
        bundle["records"][0]["predictions"][0]["quantitative_mic"] = {"mu_latent": 9.1}
        bundle["records"][1]["predictions"][0]["quantitative_mic"] = {"mu_latent": 14.0}
        bundle["targets"][0]["combiner"]["vme_cost"] = 123.456

        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            in_p = tmp / "dirty_bundle.json"
            out_json = tmp / "card_report.json"
            out_html = tmp / "card.html"
            in_p.write_text(json.dumps(bundle), encoding="utf-8")

            # 1. Default render-card sanitizes dirty labels and passes sanitize --strict (exit 0)
            proc = subprocess.run(
                [
                    sys.executable,
                    str(CLI_SCRIPT),
                    "render-card",
                    "--input",
                    str(in_p),
                    "--out-json",
                    str(out_json),
                    "--out-html",
                    str(out_html),
                ],
                capture_output=True,
                text=True,
            )
            # Distinct dirty labels SAMN... and 562.11 BOTH redact to [REDACTED_ID] -> MUST fail closed on collision!
            self.assertEqual(proc.returncode, 2)
            for secret in (bs, sra, prj, asm, portal_long, portal_short):
                self.assertNotIn(secret, proc.stderr)

            # Give second record a distinct anonymous prefix alongside the short portal ID so no collision
            bundle["records"][1]["record_label"] = f"REC-B-{portal_short}"
            in_p.write_text(json.dumps(bundle), encoding="utf-8")

            proc_ok = subprocess.run(
                [
                    sys.executable,
                    str(CLI_SCRIPT),
                    "triage-card",
                    "--input",
                    str(in_p),
                    "--out-json",
                    str(out_json),
                    "--out-html",
                    str(out_html),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_ok.returncode, 0, f"CLI failed: {proc_ok.stderr}")
            json_txt = out_json.read_text(encoding="utf-8")
            html_txt = out_html.read_text(encoding="utf-8")
            for secret in (bs, sra, prj, asm, portal_long, portal_short):
                self.assertNotIn(secret, json_txt)
                self.assertNotIn(secret, html_txt)

            # Both JSON and HTML MUST pass `triage_cli.py sanitize --strict` with exit 0!
            for fpath in (out_json, out_html):
                san = subprocess.run(
                    [sys.executable, str(CLI_SCRIPT), "sanitize", "--input", str(fpath), "--strict"],
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(san.returncode, 0, f"Strict sanitize failed on {fpath.name}: {san.stderr}")

            # 2. --reject-input-ids rejects dirty input (including short-suffix portal ID) without echoing raw IDs
            proc_rej = subprocess.run(
                [
                    sys.executable,
                    str(CLI_SCRIPT),
                    "render-card",
                    "--input",
                    str(in_p),
                    "--reject-input-ids",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_rej.returncode, 2)
            for secret in (bs, sra, prj, asm, portal_long, portal_short):
                self.assertNotIn(secret, proc_rej.stderr)

        # 3. Sweep mu_latent across 100..9,999,999 concentration range verifying zero false positives
        sweep_b = _make_mode_a_bundle(seed=1509, n_records=5, include_gp=False, include_mic=True)
        for rec, mu_v in zip(sweep_b["records"], (6.95, 9.1, 14.0, 16.0, 19.3)):
            rec["predictions"][0]["quantitative_mic"] = {"mu_latent": mu_v}
        rep_sw, json_sw, html_sw = tc.run_triage_card_pipeline(sweep_b)
        assert_zero_id_payload(rep_sw)
        assert_zero_id_payload(json_sw)
        assert_zero_id_payload(html_sw)

    def test_xss_html_escaping_dom_safety_and_zero_external_cdn(self) -> None:
        payloads = [
            '<script>alert("xss1")</script>',
            '" onmouseover="alert(2)" data-x="',
            "</style><img src=x onerror=alert(3)>",
            "javascript:alert(4)",
            "https://cdn.evil.example/lib.js",
        ]
        bundle = _make_mode_a_bundle(seed=1510, n_records=1, include_gp=True, include_mic=True)
        bundle["bundle_label"] = payloads[0]
        bundle["panel_context"]["organism"] = payloads[1]
        bundle["panel_context"]["notes"] = payloads[2]
        bundle["targets"][0]["target_name"] = payloads[3]
        bundle["targets"][0]["species"] = payloads[4]
        bundle["records"][0]["record_label"] = f"REC-{payloads[0]}"
        bundle["records"][0]["predictions"][0]["catalog_markers"] = [payloads[1], payloads[2]]
        bundle["targets"][0]["reference_calibration"]["mic_oof"]["unit"] = payloads[0]
        bundle["records"][0]["predictions"][0]["quantitative_mic"]["unit"] = payloads[0]

        _, _, html_out = tc.run_triage_card_pipeline(bundle, title=payloads[2])

        # Parse DOM cleanly with stdlib HTMLParser
        parser = _DomSecurityInspector()
        parser.feed(html_out)
        parser.close()

        # Exactly one static script matching _STATIC_CARD_JS verbatim (zero user payload inside <script>)
        self.assertEqual(len(parser.scripts), 1)
        self.assertEqual(parser.scripts[0], tc._STATIC_CARD_JS)
        for p in payloads:
            self.assertNotIn(p, parser.scripts[0])

        # Zero inline event handler attributes (on*) and zero external/javascript URLs in attributes or CSS
        self.assertEqual(parser.event_attrs, [])
        self.assertEqual(parser.link_tags, [])
        for tag, attr, val in parser.url_attrs:
            low = val.strip().lower()
            self.assertFalse(low.startswith(("http://", "https://", "javascript:", "//")), msg=f"{tag}.{attr}={val}")
        for css in parser.styles:
            self.assertNotIn("http://", css.lower())
            self.assertNotIn("https://", css.lower())
            self.assertNotIn("@import", css.lower())
            self.assertNotIn("onerror=", css.lower())

        # Raw unescaped <script>alert or <img src=x must never appear in HTML source
        self.assertNotIn('<script>alert("xss1")</script>', html_out)
        self.assertNotIn("<img src=x onerror=alert(3)>", html_out)


class TestSciPyFreeAndStdlibCliIsolation(unittest.TestCase):
    def test_triage_card_source_has_zero_scipy_imports(self) -> None:
        src = (SELECTIVE_DIR / "triage_card.py").read_text(encoding="utf-8")
        self.assertNotIn("import scipy", src)
        self.assertNotIn("from scipy", src)

    def test_full_pipeline_runs_with_scipy_blocked_and_warnings_as_errors(self) -> None:
        probe = (
            "import sys, pathlib, numpy as np\n"
            "class _BlockSciPy:\n"
            "    def find_spec(self, fullname, path=None, target=None):\n"
            "        if fullname == 'scipy' or fullname.startswith('scipy.'):\n"
            "            raise ModuleNotFoundError('scipy blocked by test')\n"
            "        return None\n"
            "sys.meta_path.insert(0, _BlockSciPy())\n"
            "sys.modules['scipy'] = None\n"
            f"sys.path.insert(0, {str(SELECTIVE_DIR)!r})\n"
            "import triage_card as tc\n"
            "rng = np.random.default_rng(77)\n"
            "y = np.array([1]*25 + [0]*25, dtype=int)\n"
            "v0 = np.where(y==1, rng.uniform(0.7, 0.95, 50), rng.uniform(0.05, 0.3, 50))\n"
            "v1 = v0.copy()\n"
            "v2 = np.clip(v0 + rng.normal(0.0, 0.08, 50), 0.01, 0.99)\n"
            "X = np.maximum(rng.normal(1.5, 0.3, size=(24, 5)), 0.05)\n"
            "b = {\n"
            "  'schema': tc.TRIAGE_BUNDLE_SCHEMA,\n"
            "  'targets': [{\n"
            "    'target_id': 'drugA', 'species': 'Escherichia coli',\n"
            "    'prior_calibration_status': 'prior_recalibrated_native',\n"
            "    'conformal': {'policy': 'v2_nonempty_mondrian', 'preset': 'asymmetric_clinical'},\n"
            "    'reference_calibration': {\n"
            "      'oof_probs': np.column_stack([v0, v1, v2]).tolist(),\n"
            "      'oof_labels': y.tolist(),\n"
            "      'view_families': ['f1', 'f1', 'f2'],\n"
            "      'X_uq_train': X.tolist(),\n"
            "      'mic_oof': {'y_exact_oof': [-1, 0, 1, 2, -1, 0], 'mu_oof': [-0.8, 0.2, 0.9, 2.3, -1.2, 0.1], 'r_above_threshold': 0.0}\n"
            "    }\n"
            "  }],\n"
            "  'records': [\n"
            "    {'record_label': 'S1', 'predictions': [{'target_id': 'drugA', 'view_probs': [0.9, 0.9, 0.85], 'catalog_marker_present': True, 'x_uq': [1.5]*5, 'quantitative_mic': {'mu_latent': 1.8}}]},\n"
            "    {'record_label': 'S2', 'predictions': [{'target_id': 'drugA', 'view_probs': [0.1, 0.1, 0.15], 'catalog_marker_present': False, 'x_uq': [8.0, 0.1, 7.0, 0.1, 6.0], 'quantitative_mic': {'mu_latent': 0.4}}]}\n"
            "  ]\n"
            "}\n"
            "rep, js, ht = tc.run_triage_card_pipeline(b)\n"
            "assert rep['guardrails_audit']['streaming_invariance']['status'] == 'VERIFIED_ZERO_DIFF'\n"
            "assert rep['summary']['n_conformal_empty'] == 0\n"
            "assert '<!DOCTYPE html>' in ht\n"
            "print('SCIPY_FREE_OK')\n"
        )
        proc = subprocess.run(
            [sys.executable, "-W", "error", "-c", probe],
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, f"SciPy-free probe failed: {proc.stderr}")
        self.assertIn("SCIPY_FREE_OK", proc.stdout)

    def test_existing_rawread_triage_cli_stays_numpy_free_at_import(self) -> None:
        probe = (
            "import sys\n"
            "class _BlockNumPy:\n"
            "    def find_spec(self, fullname, path=None, target=None):\n"
            "        if fullname == 'numpy' or fullname.startswith('numpy.'):\n"
            "            raise ModuleNotFoundError('numpy blocked')\n"
            "        return None\n"
            "sys.meta_path.insert(0, _BlockNumPy())\n"
            f"sys.path.insert(0, {str(RAWREAD_DIR)!r})\n"
            "from rawread_triage.cli import build_parser\n"
            "p = build_parser()\n"
            "args = p.parse_args(['sanitize', '--input', 'dummy.txt', '--strict'])\n"
            "assert args.command == 'sanitize'\n"
            "print('STDLIB_CLI_OK')\n"
        )
        proc = subprocess.run(
            [sys.executable, "-W", "error", "-c", probe],
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, f"Stdlib CLI isolation failed: {proc.stderr}")
        self.assertIn("STDLIB_CLI_OK", proc.stdout)


class TestGateBRegressionHardening(unittest.TestCase):
    """Targeted regression tests for every Gate B P0/P1/P2 audit finding."""

    @staticmethod
    def _minimal_mode_b_bundle(**overrides: Any) -> Dict[str, Any]:
        frz: Dict[str, Any] = {
            "prior_calibration_status": "prior_recalibrated_native",
            "combiner_method": "identity",
            "n_input_views": 1,
            "decision_rule_type": "threshold",
            "threshold": 0.50,
            "platt_applied": False,
            "conformal_q_r": 0.25,
            "conformal_q_s": 0.25,
        }
        frz.update(overrides.pop("frozen_patch", {}))
        tgt: Dict[str, Any] = {
            "target_id": "t1",
            "target_name": "Target One",
            "species": "Escherichia coli",
            "prior_calibration_status": "prior_recalibrated_native",
            "conformal": {"policy": "v2_nonempty_mondrian", "preset": "asymmetric_clinical"},
            "frozen_calibration": frz,
        }
        tgt.update(overrides.pop("target_patch", {}))
        pred: Dict[str, Any] = {"target_id": "t1", "prob": 0.85, "catalog_marker_present": True}
        pred.update(overrides.pop("pred_patch", {}))
        out: Dict[str, Any] = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "targets": [tgt],
            "records": [{"record_label": "SYN-B-01", "predictions": [pred]}],
        }
        out.update(overrides)
        return out

    def test_p0_1_frozen_source_prior_and_prior_status_persistence(self) -> None:
        # Arbitrary source_prior (!= 0.5) on balanced_50_50_raw must fail closed
        for bad_sp in (0.01, 0.25, 0.99):
            b_bad = self._minimal_mode_b_bundle(
                target_patch={
                    "prior_calibration_status": "balanced_50_50_raw",
                    "apply_prior_odds_shift": True,
                    "native_prevalence": 0.20,
                },
                frozen_patch={
                    "prior_calibration_status": "balanced_50_50_raw",
                    "prior_odds_shift_applied": True,
                    "source_prior": bad_sp,
                    "pi_train": 0.20,
                },
                pred_patch={"prob": 0.50},
            )
            with self.subTest(source_prior=bad_sp):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b_bad)

        # Valid source_prior == 0.5 succeeds and maps p=0.50 -> exact native prevalence 0.20
        b_ok = self._minimal_mode_b_bundle(
            target_patch={
                "prior_calibration_status": "balanced_50_50_raw",
                "apply_prior_odds_shift": True,
                "native_prevalence": 0.20,
            },
            frozen_patch={
                "prior_calibration_status": "balanced_50_50_raw",
                "prior_odds_shift_applied": True,
                "source_prior": 0.50,
                "pi_train": 0.20,
            },
            pred_patch={"prob": 0.50},
        )
        rep_ok = tc.evaluate_triage_bundle(b_ok)
        self.assertAlmostEqual(rep_ok["records"][0]["predictions"][0]["probabilities"]["p_point"], 0.20, places=6)

        # Exported unshifted balanced_50_50_raw artifact persists prior_calibration_status and cannot be relabeled native
        b_raw = _make_mode_a_bundle(
            seed=1601,
            n_records=2,
            prior_status="balanced_50_50_raw",
            apply_prior_odds_shift=False,
            include_gp=False,
            include_mic=False,
        )
        fitted_map, _ = tc.prepare_target_calibrations(b_raw)
        exported = tc.export_frozen_target_calibration(fitted_map["ciprofloxacin"])
        self.assertEqual(exported["prior_calibration_status"], "balanced_50_50_raw")
        self.assertFalse(exported["prior_odds_shift_applied"])

        t_relabel = dict(b_raw["targets"][0])
        t_relabel.pop("reference_calibration")
        t_relabel["prior_calibration_status"] = "prior_recalibrated_native"
        t_relabel["frozen_calibration"] = exported
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle({**b_raw, "targets": [t_relabel]})

        # Omitting prior_calibration_status in frozen_calibration also fails closed
        exported_stripped = dict(exported)
        exported_stripped.pop("prior_calibration_status")
        t_strip = dict(t_relabel)
        t_strip["frozen_calibration"] = exported_stripped
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle({**b_raw, "targets": [t_strip]})

    def test_p0_2_impossible_frozen_mondrian_quantiles_rejected(self) -> None:
        # n_cal = 2 or 0 at alpha_r=0.05, alpha_s=0.10 CANNOT support finite quantiles
        for n_r, n_s, qr, qs in (
            (2, 2, 0.3, 0.3),
            (0, 0, 0.3, 0.3),
            (18, 50, 0.3, 0.3),  # alpha_r=0.05 requires n_r >= 19
            (50, 8, 0.3, 0.3),   # alpha_s=0.10 requires n_s >= 9
            (50, 50, None, 0.3),  # feasible finite quantile contradicts null
            (50, None, 0.3, 0.3),  # half-specified counts
        ):
            b = self._minimal_mode_b_bundle(
                frozen_patch={"n_cal_r": n_r, "n_cal_s": n_s, "conformal_q_r": qr, "conformal_q_s": qs},
                pred_patch={"prob": 0.95},
            )
            with self.subTest(n_r=n_r, n_s=n_s, qr=qr, qs=qs):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b)

        # n_cal = 2 with null quantiles is valid and conservatively defers to lab
        b_null = self._minimal_mode_b_bundle(
            frozen_patch={"n_cal_r": 2, "n_cal_s": 2, "conformal_q_r": None, "conformal_q_s": None},
            pred_patch={"prob": 0.95},
        )
        rep_null = tc.evaluate_triage_bundle(b_null)
        self.assertEqual(rep_null["records"][0]["predictions"][0]["triage_decision"], "DEFER_TO_LAB")
        self.assertEqual(rep_null["records"][0]["predictions"][0]["conformal"]["conformal_set"], ["R", "S"])

        # Exact threshold boundary: n_r=19 (alpha_r=0.05), n_s=9 (alpha_s=0.10) is feasible
        b_edge = self._minimal_mode_b_bundle(
            frozen_patch={"n_cal_r": 19, "n_cal_s": 9, "conformal_q_r": 0.3, "conformal_q_s": 0.3},
            pred_patch={"prob": 0.95},
        )
        rep_edge = tc.evaluate_triage_bundle(b_edge)
        self.assertEqual(rep_edge["records"][0]["predictions"][0]["triage_decision"], "AUTO_CALL_R")

    def test_p1_1_single_view_combiner_consistency_and_roundtrip(self) -> None:
        rng = np.random.default_rng(1602)
        y_cal = np.array([1] * 25 + [0] * 25, dtype=int)
        oof = np.where(y_cal == 1, rng.uniform(0.70, 0.95, 50), rng.uniform(0.05, 0.30, 50))

        base_sv = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "targets": [
                {
                    "target_id": "sv_drug",
                    "species": "Escherichia coli",
                    "prior_calibration_status": "prior_recalibrated_native",
                    "conformal": {"policy": "v2_nonempty_mondrian", "preset": "symmetric"},
                    "combiner": {"payoff_mode": None, "threshold_mode": "balanced_accuracy"},
                    "reference_calibration": {"oof_probs": oof.tolist(), "oof_labels": y_cal.tolist()},
                }
            ],
            "records": [{"record_label": "SV-1", "predictions": [{"target_id": "sv_drug", "prob": 0.85, "catalog_marker_present": True}]}],
        }

        # Mode A rejects explicit multi-view combiner keys on 1D scalar OOF
        for mv_patch in ({"method": "fisher_rao_l2"}, {"min_l1_dedup": 0.01}, {"huber_delta": 1.0}):
            bad_a = json.loads(json.dumps(base_sv))
            bad_a["targets"][0]["combiner"].update(mv_patch)
            with self.subTest(mode_a_mv=mv_patch):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(bad_a)

        # Valid single-view Mode A exports identity and round-trips cleanly into Mode B with <= 1e-15 unrounded parity
        fm_a, _ = tc.prepare_target_calibrations(base_sv)
        ft_a = fm_a["sv_drug"]
        art = json.loads(json.dumps(tc.export_frozen_target_calibration(ft_a), allow_nan=False))
        self.assertEqual(art["combiner_method"], "identity")

        b_sv_b = json.loads(json.dumps(base_sv))
        b_sv_b["targets"][0].pop("reference_calibration")
        b_sv_b["targets"][0]["frozen_calibration"] = art
        fm_b, _ = tc.prepare_target_calibrations(b_sv_b)
        _, raw_a = tc._score_single_prediction(ft_a, base_sv["records"][0]["predictions"][0], defer_on_ood=True, defer_on_policy_disagreement=True, censor_audits=[])
        _, raw_b = tc._score_single_prediction(fm_b["sv_drug"], b_sv_b["records"][0]["predictions"][0], defer_on_ood=True, defer_on_policy_disagreement=True, censor_audits=[])
        for k in ("p_pooled", "p_point", "p_conformal_platt"):
            self.assertLessEqual(abs(float(raw_a[k]) - float(raw_b[k])), 1e-15)

        # Mode B identity also rejects multi-view combiner keys consistently
        bad_b = json.loads(json.dumps(b_sv_b))
        bad_b["targets"][0]["combiner"]["method"] = "fisher_rao_l2"
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_b)

    def test_p1_2_student_t4_scale_semantics_oof_variance_matching(self) -> None:
        b_nat = _make_mode_a_bundle(seed=1603, n_records=2, include_gp=False, include_mic=True)
        b_vm = json.loads(json.dumps(b_nat))
        b_vm["targets"][0]["reference_calibration"]["mic_oof"]["scale_match_variance"] = True

        fm_nat, _ = tc.prepare_target_calibrations(b_nat)
        fm_vm, _ = tc.prepare_target_calibrations(b_vm)
        ft_nat = fm_nat["ciprofloxacin"]
        ft_vm = fm_vm["ciprofloxacin"]

        self.assertEqual(ft_nat.mic_sigma_semantics, "native_kernel_scale")
        self.assertEqual(ft_vm.mic_sigma_semantics, "residual_std_variance_matched")
        assert ft_nat.mic_sigma_oof is not None and ft_vm.mic_sigma_oof is not None
        self.assertAlmostEqual(ft_vm.mic_sigma_oof, ft_nat.mic_sigma_oof * math.sqrt(2.0), places=14)

        _, raw_nat = tc._score_single_prediction(ft_nat, b_nat["records"][0]["predictions"][0], defer_on_ood=True, defer_on_policy_disagreement=True, censor_audits=[])
        _, raw_vm = tc._score_single_prediction(ft_vm, b_vm["records"][0]["predictions"][0], defer_on_ood=True, defer_on_policy_disagreement=True, censor_audits=[])
        self.assertLessEqual(abs(float(raw_nat["p_resistant_student_t4"]) - float(raw_vm["p_resistant_student_t4"])), 1e-15)

        # Mode B rejects mismatched sigma_semantics vs scale_match_variance
        bad_sem = self._minimal_mode_b_bundle(
            frozen_patch={
                "mic": {
                    "sigma_oof": 0.8,
                    "r_above_threshold": 0.0,
                    "scale_match_variance": True,
                    "sigma_semantics": "native_kernel_scale",
                }
            }
        )
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(bad_sem)

    def test_p1_3_short_portal_id_blocked_across_all_display_fields(self) -> None:
        short_id = "562" + ".11"
        mutations: List[Tuple[str, Any]] = [
            ("species", lambda b: b["targets"][0].__setitem__("species", f"Species {short_id}")),
            ("notes", lambda b: b["panel_context"].__setitem__("notes", f"Note {short_id}")),
            ("model_version", lambda b: b["panel_context"].__setitem__("model_version", f"v-{short_id}")),
            ("unit", lambda b: b["targets"][0]["frozen_calibration"]["mic"].__setitem__("unit", f"mg/{short_id}")),
            ("conformal_fp", lambda b: b["targets"][0]["frozen_calibration"].__setitem__("conformal_fingerprint", f"fp-{short_id}")),
            ("uq_fp", lambda b: b["targets"][0]["frozen_calibration"]["gp_uq"].__setitem__("uq_fingerprint", f"gp-{short_id}")),
        ]
        for label, mutate in mutations:
            b = self._minimal_mode_b_bundle(
                panel_context={"organism": "Org", "assay_panel": "P1", "model_version": "v1", "notes": "Clean"},
                frozen_patch={
                    "conformal_fingerprint": "abcdef123456",
                    "gp_uq": {"borderline_threshold": 0.3, "ood_threshold": 0.5, "allow_conformal_rescaling": False, "uq_fingerprint": "fedcba654321"},
                    "mic": {"sigma_oof": 0.7, "r_above_threshold": 0.0, "unit": "mg/L"},
                },
                pred_patch={"sigma_gp": 0.2, "quantitative_mic": {"mu_latent": 1.0}},
            )
            mutate(b)
            with self.subTest(field=label):
                with self.assertRaises(ZeroIdViolationError):
                    tc.run_triage_card_pipeline(b, reject_input_ids=True)
                _, js, ht = tc.run_triage_card_pipeline(b, reject_input_ids=False)
                self.assertNotIn(short_id, js)
                self.assertNotIn(short_id, ht)
                assert_zero_id_payload(js)
                assert_zero_id_payload(ht)

        # Title with short portal ID also fails closed under reject_input_ids=True
        clean_b = self._minimal_mode_b_bundle()
        with self.assertRaises(ZeroIdViolationError):
            tc.run_triage_card_pipeline(clean_b, reject_input_ids=True, title=f"Card {short_id}")

    def test_p1_4_post_redaction_target_name_collision_and_distinct_target_id_rendered(self) -> None:
        id1 = "SAMN" + "01234567"
        id2 = "562" + ".11"
        b_col = {
            "schema": tc.TRIAGE_BUNDLE_SCHEMA,
            "targets": [
                {
                    "target_id": "t_alpha",
                    "target_name": id1,
                    "species": "Escherichia coli",
                    "prior_calibration_status": "prior_recalibrated_native",
                    "conformal": {"policy": "v2_nonempty_mondrian"},
                    "frozen_calibration": {
                        "prior_calibration_status": "prior_recalibrated_native",
                        "combiner_method": "identity",
                        "n_input_views": 1,
                        "decision_rule_type": "threshold",
                        "threshold": 0.5,
                        "platt_applied": False,
                        "conformal_q_r": 0.25,
                        "conformal_q_s": 0.25,
                    },
                },
                {
                    "target_id": "t_beta",
                    "target_name": id2,
                    "species": "Escherichia coli",
                    "prior_calibration_status": "prior_recalibrated_native",
                    "conformal": {"policy": "v2_nonempty_mondrian"},
                    "frozen_calibration": {
                        "prior_calibration_status": "prior_recalibrated_native",
                        "combiner_method": "identity",
                        "n_input_views": 1,
                        "decision_rule_type": "threshold",
                        "threshold": 0.5,
                        "platt_applied": False,
                        "conformal_q_r": 0.25,
                        "conformal_q_s": 0.25,
                    },
                },
            ],
            "records": [{"record_label": "R1", "predictions": [{"target_id": "t_alpha", "prob": 0.9, "catalog_marker_present": True}]}],
        }
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_col)

        # Valid target renders distinct target_id chip in HTML
        _, _, ht = tc.run_triage_card_pipeline(self._minimal_mode_b_bundle())
        self.assertIn('<code class="tc-tid-chip">t1</code>', ht)

    def test_p1_5_direct_html_renderer_boundary_validation_and_escaping(self) -> None:
        rep = tc.evaluate_triage_bundle(self._minimal_mode_b_bundle())

        for mut_name, mut_fn in (
            ("summary_count_markup", lambda r: r["summary"].__setitem__("n_auto_call_r", "<b>1</b>")),
            ("record_count_markup", lambda r: r["records"][0]["summary"].__setitem__("n_targets", "<img src=x>")),
            ("views_markup", lambda r: r["records"][0]["predictions"][0]["combiner_provenance"].__setitem__("n_selected_views", "<b>1</b>")),
            ("bool_markup", lambda r: r["guardrails_audit"]["gp_applicability_guard"].__setitem__("defer_on_ood", "<script>1</script>")),
            ("bad_decision_enum", lambda r: r["records"][0]["predictions"][0].__setitem__("triage_decision", "INVALID")),
        ):
            crafted = json.loads(json.dumps(rep))
            mut_fn(crafted)
            with self.subTest(crafted=mut_name):
                with self.assertRaises(ValueError):
                    tc.render_triage_card_html(crafted)

        # Direct renderer also rejects short portal IDs in display text
        crafted_id = json.loads(json.dumps(rep))
        crafted_id["records"][0]["predictions"][0]["species"] = "Species " + "562" + ".11"
        with self.assertRaises(ZeroIdViolationError):
            tc.render_triage_card_html(crafted_id)

    def test_p1_6_numeric_boundary_rounding_and_tiny_positive_concentrations(self) -> None:
        b = self._minimal_mode_b_bundle(
            frozen_patch={
                "gp_uq": {"borderline_threshold": 99.99999, "ood_threshold": 9999.999, "allow_conformal_rescaling": False},
                "mic": {"sigma_oof": 0.7, "r_above_threshold": 0.0, "unit": "mg/L"},
            },
            pred_patch={"sigma_gp": 99.99999, "quantitative_mic": {"mu_latent": -30.0}},
        )
        rep, js, ht = tc.run_triage_card_pipeline(b)
        assert_zero_id_payload(rep)
        assert_zero_id_payload(js)
        assert_zero_id_payload(ht)
        mic = rep["records"][0]["predictions"][0]["quantitative_mic"]
        self.assertGreater(mic["predicted_concentration"], 0.0)
        self.assertGreater(mic["concentration_interval_pm1"][0], 0.0)
        self.assertGreater(mic["concentration_interval_pm1"][1], 0.0)
        self.assertNotIn("100.000", ht)

    def test_p1_7_frozen_inactive_branch_and_bool_gp_weight_validation(self) -> None:
        for bad_sel in ([False], [0.0], [True]):
            b = self._minimal_mode_b_bundle(frozen_patch={"selected_indices": bad_sel})
            with self.subTest(identity_sel=bad_sel):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b)

        for bad_zc in ({"pi_target": 0.2}, {"unknown_key": 1}, {"status": "PRE_FROZEN_ATTESTED"}):
            b = self._minimal_mode_b_bundle(frozen_patch={"zero_clone_status": bad_zc})
            with self.subTest(identity_zc=bad_zc):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b)

        b_huber_bad = self._minimal_mode_b_bundle(frozen_patch={"huber_delta": 1.0})
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_huber_bad)

        # Boolean GP kernel weights rejected in Mode A
        for bad_kw in ([True, False, True], {"rbf_log_linear": True}):
            ba = _make_mode_a_bundle(seed=1604, n_records=1, include_gp=True, include_mic=False)
            ba["targets"][0]["reference_calibration"]["gp_uq_config"]["kernel_weights"] = bad_kw
            with self.subTest(gp_kw=bad_kw):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(ba)

    def test_p1_8_zero_clone_audit_integrity_mode_b_and_panel_summary(self) -> None:
        mv_base = self._minimal_mode_b_bundle(
            frozen_patch={
                "combiner_method": "fisher_rao_l2",
                "n_input_views": 2,
                "selected_indices": [0, 1],
                "combiner_weights": [0.5, 0.5],
            },
            pred_patch={"prob": None, "view_probs": [0.85, 0.80]},
        )
        mv_base["records"][0]["predictions"][0].pop("prob")

        # Omitted zero_clone_status stays PRE_FROZEN_UNATTESTED in panel summary (never promoted!)
        rep_un = tc.evaluate_triage_bundle(mv_base)
        zc_panel = rep_un["guardrails_audit"]["zero_clone_deduplication"]
        self.assertEqual(zc_panel["status"], "PRE_FROZEN_UNATTESTED")
        self.assertEqual(zc_panel["n_targets_pre_frozen_unattested"], 1)
        self.assertEqual(zc_panel["n_targets_pre_frozen_attested"], 0)
        self.assertEqual(zc_panel["n_targets_active_verified"], 0)

        # Mode B rejects ACTIVE_VERIFIED and impossible drop counts (e.g. 50 clones on 2 views)
        for bad_zc in (
            {"status": "ACTIVE_VERIFIED", "n_dropped_clone": 0},
            {"status": "PRE_FROZEN_ATTESTED", "n_dropped_clone": 50},
            {"status": "DISABLED_BY_CONFIG", "n_dropped_clone": 1},
        ):
            b_bad = json.loads(json.dumps(mv_base))
            b_bad["targets"][0]["frozen_calibration"]["zero_clone_status"] = bad_zc
            with self.subTest(bad_zc=bad_zc):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b_bad)

        # Mode A export maps ACTIVE_VERIFIED -> PRE_FROZEN_ATTESTED cleanly
        ba = _make_mode_a_bundle(seed=1605, n_records=1, include_gp=False, include_mic=False)
        fm, _ = tc.prepare_target_calibrations(ba)
        art = tc.export_frozen_target_calibration(fm["ciprofloxacin"])
        self.assertEqual(art["zero_clone_status"]["status"], "PRE_FROZEN_ATTESTED")

    def test_p2_censor_duplicates_mic_unit_gp_labels_and_cli_destinations(self) -> None:
        # P2-1: Dict / scalar bool censor_labels and duplicate indices rejected with ValueError
        for bad_cen in ({"Exact": False}, True, "Exact", []):
            b = self._minimal_mode_b_bundle(guardrails={"censor_labels": bad_cen})
            with self.subTest(bad_cen=bad_cen):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b)

        b_dup = self._minimal_mode_b_bundle(
            guardrails={"discovery_indices": [0, 0, 1], "confirmation_indices": [2, 3]}
        )
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_dup)

        # P2-2: Conflicting record MIC unit vs target unit rejected
        b_unit = self._minimal_mode_b_bundle(
            frozen_patch={"mic": {"sigma_oof": 0.7, "r_above_threshold": 0.0, "unit": "mg/L"}},
            pred_patch={"quantitative_mic": {"mu_latent": 1.0, "unit": "g/L"}},
        )
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_unit)

        # P2-3: Custom GP quantiles (0.60, 0.90) render q60/q90; omitted quantiles render bdl/ood
        b_q60 = self._minimal_mode_b_bundle(
            frozen_patch={
                "gp_uq": {
                    "borderline_threshold": 0.25,
                    "ood_threshold": 0.45,
                    "borderline_quantile": 0.60,
                    "ood_quantile": 0.90,
                    "allow_conformal_rescaling": False,
                }
            },
            pred_patch={"sigma_gp": 0.30},
        )
        _, _, ht_q60 = tc.run_triage_card_pipeline(b_q60)
        self.assertIn("q60=0.250", ht_q60)
        self.assertIn("q90=0.450", ht_q60)
        self.assertNotIn("q80=", ht_q60)

        b_noq = self._minimal_mode_b_bundle(
            frozen_patch={"gp_uq": {"borderline_threshold": 0.25, "ood_threshold": 0.45, "allow_conformal_rescaling": False}},
            pred_patch={"sigma_gp": 0.30},
        )
        _, _, ht_noq = tc.run_triage_card_pipeline(b_noq)
        self.assertIn("bdl=0.250", ht_noq)
        self.assertIn("ood=0.450", ht_noq)
        self.assertNotIn("q80=", ht_noq)

        # P2-4: CLI rejects identical --out-json / --out-html destinations and handles write OSError cleanly
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            in_p = tmp / "in.json"
            in_p.write_text(json.dumps(self._minimal_mode_b_bundle()), encoding="utf-8")
            same_p = tmp / "same.out"
            proc_same = subprocess.run(
                [sys.executable, str(CLI_SCRIPT), "render-card", "--input", str(in_p), "--out-json", str(same_p), "--out-html", str(same_p)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_same.returncode, 2)
            self.assertFalse(same_p.exists())

            # Writing JSON to an existing directory triggers handled exit 2 (not uncaught traceback)
            dir_p = tmp / "existing_dir"
            dir_p.mkdir()
            proc_dir = subprocess.run(
                [sys.executable, str(CLI_SCRIPT), "render-card", "--input", str(in_p), "--out-json", str(dir_p)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_dir.returncode, 2)
            self.assertIn("ERROR:", proc_dir.stderr)
            self.assertNotIn("Traceback", proc_dir.stderr)

    def test_r2_p0_exact_source_prior_and_canonical_native_prevalence(self) -> None:
        # Deviation within 1e-12 of 0.5 MUST fail closed (exact equality required)
        b_sp_drift = self._minimal_mode_b_bundle(
            target_patch={
                "prior_calibration_status": "balanced_50_50_raw",
                "apply_prior_odds_shift": True,
                "native_prevalence": 0.20,
            },
            frozen_patch={
                "prior_calibration_status": "balanced_50_50_raw",
                "prior_odds_shift_applied": True,
                "source_prior": 0.4999999999991,
                "native_prevalence": 0.20,
            },
            pred_patch={"prob": 0.50},
        )
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_sp_drift)

        # Conflicting native_prevalence within 1e-12 MUST also fail closed
        b_prev_drift = self._minimal_mode_b_bundle(
            target_patch={
                "prior_calibration_status": "balanced_50_50_raw",
                "apply_prior_odds_shift": True,
                "native_prevalence": 0.2000000000001,
            },
            frozen_patch={
                "prior_calibration_status": "balanced_50_50_raw",
                "prior_odds_shift_applied": True,
                "source_prior": 0.5,
                "native_prevalence": 0.20,
            },
            pred_patch={"prob": 0.50},
        )
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_prev_drift)

        # Export preserves BOTH explicit native_prevalence AND actual OOF pi_train separately
        ba = _make_mode_a_bundle(seed=1610, n_records=2, include_gp=False, include_mic=False)
        ba["targets"][0]["native_prevalence"] = 0.12
        fm, _ = tc.prepare_target_calibrations(ba)
        exp = tc.export_frozen_target_calibration(fm["ciprofloxacin"])
        self.assertEqual(exp["native_prevalence"], 0.12)
        self.assertNotAlmostEqual(exp["pi_train"], 0.12, places=2)
        # Reloading in Mode B succeeds with exact target.native_prevalence == 0.12
        tb = dict(ba["targets"][0])
        tb.pop("reference_calibration")
        tb["frozen_calibration"] = exp
        rep_b = tc.evaluate_triage_bundle({**ba, "targets": [tb]})
        self.assertAlmostEqual(
            rep_b["records"][0]["predictions"][0]["prior_calibration"]["frozen_native_prevalence"], 0.12, places=6
        )

    def test_r2_p1_renderer_enums_fingerprint_truncation_and_audit_integrity(self) -> None:
        short_id = "562" + ".11"
        rep = tc.evaluate_triage_bundle(self._minimal_mode_b_bundle())

        # Direct renderer rejects short portal IDs / invalid enum values across all enum fields
        for name, mut in (
            ("risk_tier", lambda r: r["records"][0]["predictions"][0].__setitem__("locked_risk_tier", short_id)),
            ("warning_flags", lambda r: r["records"][0]["predictions"][0].__setitem__("warning_flags", [short_id])),
            ("deferral_reasons", lambda r: r["records"][0]["predictions"][0].__setitem__("deferral_reasons", [short_id])),
            ("conf_policy", lambda r: r["records"][0]["predictions"][0]["conformal"].__setitem__("policy", short_id)),
            ("conf_preset", lambda r: r["records"][0]["predictions"][0]["conformal"].__setitem__("preset", short_id)),
            ("gp_status", lambda r: r["records"][0]["predictions"][0]["gp_applicability"].__setitem__("status", short_id)),
            ("zc_status", lambda r: r["records"][0]["predictions"][0]["combiner_provenance"]["zero_clone_status"].__setitem__("status", short_id)),
            ("audit_online_aci", lambda r: r["guardrails_audit"]["conformal_guard"].__setitem__("policy", "online_aci")),
            ("audit_empty_sets", lambda r: r["guardrails_audit"]["conformal_guard"].__setitem__("empty_sets_observed", 1)),
            ("audit_ys_false", lambda r: r["guardrails_audit"]["conformal_guard"].__setitem__("ys_stratified_mondrian_blocked", False)),
            ("audit_gp_rescale", lambda r: r["guardrails_audit"]["gp_applicability_guard"].__setitem__("conformal_rescaling_allowed", True)),
        ):
            crafted = json.loads(json.dumps(rep))
            mut(crafted)
            with self.subTest(crafted_renderer=name):
                with self.assertRaises((ValueError, ZeroIdViolationError)):
                    tc.render_triage_card_html(crafted)

        # Fingerprint truncation trap: "abcde_562.11x"[:12] == "abcde_562.11"
        tricky_fp = "abcde_" + short_id + "x"
        b_fp = self._minimal_mode_b_bundle(frozen_patch={"conformal_fingerprint": tricky_fp})
        with self.assertRaises(ZeroIdViolationError):
            tc.run_triage_card_pipeline(b_fp, reject_input_ids=True)
        _, js_fp, ht_fp = tc.run_triage_card_pipeline(b_fp, reject_input_ids=False)
        self.assertNotIn(short_id, ht_fp)
        assert_zero_id_payload(js_fp)
        assert_zero_id_payload(ht_fp)

        # Direct renderer also rejects tricky_fp before truncation can expose 562.11
        crafted_fp = json.loads(json.dumps(rep))
        crafted_fp["records"][0]["predictions"][0]["conformal"]["conformal_fingerprint"] = tricky_fp
        with self.assertRaises(ZeroIdViolationError):
            tc.render_triage_card_html(crafted_fp)

    def test_r2_p1_frozen_zc_empty_dict_and_combiner_config_consistency(self) -> None:
        mv = self._minimal_mode_b_bundle(
            frozen_patch={
                "combiner_method": "fisher_rao_l2",
                "n_input_views": 3,
                "selected_indices": [0, 2],
                "combiner_weights": [0.7, 0.3],
                "zero_clone_status": {
                    "status": "PRE_FROZEN_ATTESTED",
                    "n_dropped_clone": 1,
                    "n_dropped_quota": 0,
                    "min_l1_dedup": 0.002,
                    "combiner_fingerprint": "a1b2c3d4e5f6",
                },
            },
            pred_patch={"view_probs": [0.85, 0.85, 0.80]},
        )
        mv["records"][0]["predictions"][0].pop("prob")

        # Empty {} zero_clone_status or unattested PRE_FROZEN_ATTESTED missing evidence fails closed
        for bad_zc in ({}, {"status": "PRE_FROZEN_ATTESTED"}, {"status": "PRE_FROZEN_ATTESTED", "n_dropped_clone": 1, "n_dropped_quota": 0}):
            b = json.loads(json.dumps(mv))
            b["targets"][0]["frozen_calibration"]["zero_clone_status"] = bad_zc
            with self.subTest(bad_zc=bad_zc):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b)

        # Contradictory explicit combiner configs in Mode B fail closed
        for name, comb_patch in (
            ("bad_fixed_weights", {"weighting": "fixed", "model_weights": [0.2, 0.2, 0.6]}),
            ("bad_equal_weights", {"weighting": "equal"}),
            ("bad_top_k", {"top_k": 1}),
            ("bad_min_thr", {"min_threshold": 0.60, "max_threshold": 0.90}),
            ("bad_max_thr", {"min_threshold": 0.05, "max_threshold": 0.40}),
            ("bad_payoff_mode_on_thr", {"payoff_mode": "analytic_balanced"}),
            ("bad_min_l1_mismatch", {"min_l1_dedup": 0.05}),
        ):
            b = json.loads(json.dumps(mv))
            b["targets"][0]["combiner"] = comb_patch
            with self.subTest(bad_combiner=name):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b)

    def test_r2_p1_cli_input_overwrite_hardlink_recursion_and_overflow(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            in_p = tmp / "bundle.json"
            orig_txt = json.dumps(self._minimal_mode_b_bundle())
            in_p.write_text(orig_txt, encoding="utf-8")

            # 1. --out-json == --input and --out-html == --input must fail without overwriting input
            for flag in ("--out-json", "--out-html"):
                proc = subprocess.run(
                    [sys.executable, str(CLI_SCRIPT), "render-card", "--input", str(in_p), flag, str(in_p)],
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(proc.returncode, 2)
                self.assertEqual(in_p.read_text(encoding="utf-8"), orig_txt)

            # 2. Hard-linked --out-json and --out-html must fail closed
            hl_a = tmp / "out_a.json"
            hl_b = tmp / "out_b.html"
            hl_a.write_text("sentinel", encoding="utf-8")
            os.link(hl_a, hl_b)
            proc_hl = subprocess.run(
                [sys.executable, str(CLI_SCRIPT), "render-card", "--input", str(in_p), "--out-json", str(hl_a), "--out-html", str(hl_b)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_hl.returncode, 2)
            self.assertEqual(hl_a.read_text(encoding="utf-8"), "sentinel")

            # 3. Deeply nested JSON (100k brackets) fails cleanly with exit 2 (no RecursionError traceback)
            deep_p = tmp / "deep.json"
            deep_p.write_text("[" * 100000, encoding="utf-8")
            with self.assertRaises(ValueError):
                tc.load_triage_bundle(deep_p)
            proc_deep = subprocess.run(
                [sys.executable, str(CLI_SCRIPT), "render-card", "--input", str(deep_p)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_deep.returncode, 2)
            self.assertNotIn("Traceback", proc_deep.stderr)

            # 4. 401-digit integer in prob fails cleanly with ValueError / CLI exit 2 (no OverflowError traceback)
            huge_b = self._minimal_mode_b_bundle(pred_patch={"prob": 10**400})
            with self.assertRaises(ValueError):
                tc.evaluate_triage_bundle(huge_b)
            huge_p = tmp / "huge.json"
            huge_p.write_text(json.dumps(huge_b), encoding="utf-8")
            proc_huge = subprocess.run(
                [sys.executable, str(CLI_SCRIPT), "render-card", "--input", str(huge_p)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_huge.returncode, 2)
            self.assertNotIn("Traceback", proc_huge.stderr)

    def test_r2_p1_zero_scipy_modules_loaded_in_normal_python_process(self) -> None:
        probe = (
            "import sys, numpy as np\n"
            f"sys.path.insert(0, {str(SELECTIVE_DIR)!r})\n"
            "import triage_card as tc\n"
            "rng = np.random.default_rng(91)\n"
            "y = np.array([1]*25 + [0]*25, dtype=int)\n"
            "v0 = np.where(y==1, rng.uniform(0.7, 0.95, 50), rng.uniform(0.05, 0.3, 50))\n"
            "v1 = np.clip(v0 + rng.normal(0.0, 0.08, 50), 0.01, 0.99)\n"
            "X = np.maximum(rng.normal(1.5, 0.3, size=(20, 4)), 0.05)\n"
            "b = {\n"
            "  'schema': tc.TRIAGE_BUNDLE_SCHEMA,\n"
            "  'targets': [{\n"
            "    'target_id': 't1', 'species': 'Escherichia coli',\n"
            "    'prior_calibration_status': 'prior_recalibrated_native',\n"
            "    'conformal': {'policy': 'v2_nonempty_mondrian', 'preset': 'asymmetric_clinical'},\n"
            "    'reference_calibration': {\n"
            "      'oof_probs': np.column_stack([v0, v1]).tolist(),\n"
            "      'oof_labels': y.tolist(),\n"
            "      'X_uq_train': X.tolist(),\n"
            "      'mic_oof': {'y_exact_oof': [-1, 0, 1, 2], 'mu_oof': [-0.9, 0.1, 0.9, 2.2], 'r_above_threshold': 0.0},\n"
            "    }\n"
            "  }],\n"
            "  'records': [{'record_label': 'R1', 'predictions': [{'target_id': 't1', 'view_probs': [0.9, 0.85], 'catalog_marker_present': True, 'x_uq': [1.5]*4, 'quantitative_mic': {'mu_latent': 1.5}}]}]\n"
            "}\n"
            "tc.run_triage_card_pipeline(b)\n"
            "loaded = [m for m in sys.modules if m == 'scipy' or m.startswith('scipy.')]\n"
            "assert not loaded, f'SciPy modules loaded: {loaded[:5]} (total {len(loaded)})'\n"
            "print('ZERO_SCIPY_IMPORTED_OK')\n"
        )
        proc = subprocess.run([sys.executable, "-W", "error", "-c", probe], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, f"Zero-SciPy normal import check failed: {proc.stderr}")
        self.assertIn("ZERO_SCIPY_IMPORTED_OK", proc.stdout)

    def test_r2_p2_extreme_small_alpha_quantile_scale_and_standalone_dark_css(self) -> None:
        b = self._minimal_mode_b_bundle(
            target_patch={"conformal": {"policy": "v2_nonempty_mondrian", "alpha_r": 1e-7, "alpha_s": 1e-7}},
            frozen_patch={
                "gp_uq": {
                    "borderline_threshold": 0.25,
                    "ood_threshold": 0.45,
                    "borderline_quantile": 0.50,
                    "ood_quantile": 0.9999999,
                    "allow_conformal_rescaling": False,
                },
                "mic": {"sigma_oof": 1e-7, "r_above_threshold": 0.0, "unit": "mg/L"},
            },
            pred_patch={"sigma_gp": 0.30, "quantitative_mic": {"mu_latent": -10.0}},
        )
        rep, js, ht = tc.run_triage_card_pipeline(b)
        assert_zero_id_payload(js)
        assert_zero_id_payload(ht)
        pred = rep["records"][0]["predictions"][0]
        self.assertGreater(pred["conformal"]["alpha_r"], 0.0)
        self.assertLess(pred["gp_applicability"]["ood_quantile"], 1.0)
        self.assertGreater(pred["quantitative_mic"]["sigma_oof"], 0.0)
        self.assertIn("q99.99+=", ht)
        # Standalone dark-mode CSS & transparent replay attestation
        self.assertIn("color-scheme: light dark;", ht)
        self.assertIn("background: var(--tc-bg);", ht)
        self.assertIn("1e-07", ht)
        self.assertEqual(
            rep["guardrails_audit"]["streaming_invariance"]["verification_method"],
            "isolated_single_record_replay",
        )

    def test_r3_p0_and_p1_frozen_prevalence_attestation_combiner_and_renderer_guards(self) -> None:
        # 1. P0: Missing both frozen native_prevalence and pi_train with apply_prior_odds_shift=True MUST fail closed
        for target_prev in (0.20, 0.80):
            b_no_frz_prev = self._minimal_mode_b_bundle(
                target_patch={
                    "prior_calibration_status": "balanced_50_50_raw",
                    "apply_prior_odds_shift": True,
                    "native_prevalence": target_prev,
                },
                frozen_patch={
                    "prior_calibration_status": "balanced_50_50_raw",
                    "prior_odds_shift_applied": True,
                    "source_prior": 0.50,
                },
                pred_patch={"prob": 0.50},
            )
            with self.subTest(missing_frozen_prev=target_prev):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b_no_frz_prev)

        # 2. P1-1: Renderer rejects VERIFIED_ZERO_DIFF with non-zero diffs, contradictory per-prediction guards, and bad eval_guardrails_checks
        rep = tc.evaluate_triage_bundle(self._minimal_mode_b_bundle())
        for name, mut in (
            ("stream_12_flips", lambda r: r["guardrails_audit"]["streaming_invariance"].__setitem__("n_discrete_diffs", 12)),
            ("stream_nonzero_prob", lambda r: r["guardrails_audit"]["streaming_invariance"].__setitem__("max_abs_prob_diff", 1e-4)),
            ("pred_empty_set", lambda r: r["records"][0]["predictions"][0]["conformal"].__setitem__("conformal_set", [])),
            ("pred_ys_false", lambda r: r["records"][0]["predictions"][0]["conformal"].__setitem__("ys_stratified_mondrian_blocked", False)),
            ("pred_oracle_true", lambda r: r["records"][0]["predictions"][0]["conformal"].__setitem__("oracle_prevalence_used", True)),
            ("pred_gp_rescale", lambda r: r["records"][0]["predictions"][0]["gp_applicability"].__setitem__("conformal_rescaling_allowed", True)),
            ("bad_censor_status", lambda r: r["guardrails_audit"]["eval_guardrails_checks"]["rust_censor_parity"].__setitem__("status", "FAILED")),
            ("bad_disjoint_status", lambda r: r["guardrails_audit"]["eval_guardrails_checks"]["disjoint_discovery_confirmation"].__setitem__("status", "OVERLAP")),
        ):
            crafted = json.loads(json.dumps(rep))
            mut(crafted)
            with self.subTest(renderer_guard=name):
                with self.assertRaises(ValueError):
                    tc.render_triage_card_html(crafted)

        # 3. P1-2: Frozen zero_clone_status rejects drop counts without active rule & DISABLED_BY_CONFIG with active rule
        mv_base = self._minimal_mode_b_bundle(
            frozen_patch={
                "combiner_method": "fisher_rao_l2",
                "combiner_weighting": "oof_log_loss",
                "log_loss_temperature": 0.25,
                "n_input_views": 3,
                "selected_indices": [0, 2],
                "combiner_weights": [0.7, 0.3],
            },
            pred_patch={"view_probs": [0.85, 0.85, 0.80]},
        )
        mv_base["records"][0]["predictions"][0].pop("prob")
        for name, zc_bad in (
            ("quota_drop_no_quota", {"status": "PRE_FROZEN_ATTESTED", "n_dropped_clone": 0, "n_dropped_quota": 1, "min_l1_dedup": 0.002, "max_per_family": None, "combiner_fingerprint": "abcdef123456"}),
            ("clone_drop_no_dedup", {"status": "PRE_FROZEN_ATTESTED", "n_dropped_clone": 1, "n_dropped_quota": 0, "min_l1_dedup": 0.0, "max_per_family": 2, "combiner_fingerprint": "abcdef123456"}),
            ("disabled_with_dedup", {"status": "DISABLED_BY_CONFIG", "n_dropped_clone": 0, "n_dropped_quota": 0, "min_l1_dedup": 0.002}),
            ("disabled_with_quota", {"status": "DISABLED_BY_CONFIG", "n_dropped_clone": 0, "n_dropped_quota": 0, "max_per_family": 2}),
        ):
            b = json.loads(json.dumps(mv_base))
            b["targets"][0]["frozen_calibration"]["zero_clone_status"] = zc_bad
            with self.subTest(zc_bad=name):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b)

        # 4. P1-3: Changing log_loss_temperature in Mode B fails closed, and Mode A <-> Mode B combiner matrix round-trips cleanly
        b_bad_temp = json.loads(json.dumps(mv_base))
        b_bad_temp["targets"][0]["combiner"] = {"method": "fisher_rao_l2", "weighting": "oof_log_loss", "log_loss_temperature": 123.0}
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_bad_temp)

        # Mode A -> Export -> Mode B round-trip with explicit max_per_family=None, fixed weights, equal weights, and disabled dedup
        for case_name, comb_cfg in (
            ("explicit_no_quota", {"method": "fisher_rao_l2", "min_l1_dedup": 0.0, "max_per_family": None, "payoff_mode": "analytic_balanced"}),
            ("equal_weights", {"method": "linear_mean", "weighting": "equal", "min_l1_dedup": 2e-3, "payoff_mode": "analytic_balanced"}),
            ("fixed_weights", {"method": "fisher_rao_l2", "weighting": "fixed", "model_weights": [0.4, 0.2, 0.2, 0.2], "min_l1_dedup": 2e-3, "payoff_mode": "analytic_balanced"}),
        ):
            ba = _make_mode_a_bundle(seed=1620, n_records=2, include_gp=False, include_mic=False)
            ba["targets"][0]["combiner"] = comb_cfg
            with self.subTest(roundtrip_case=case_name):
                fm, _ = tc.prepare_target_calibrations(ba)
                art = json.loads(json.dumps(tc.export_frozen_target_calibration(fm["ciprofloxacin"]), allow_nan=False))
                tb = dict(ba["targets"][0])
                tb.pop("reference_calibration")
                tb["frozen_calibration"] = art
                rep_a = tc.evaluate_triage_bundle(ba)
                rep_b = tc.evaluate_triage_bundle({**ba, "targets": [tb]})
                self.assertEqual(rep_a["records"][0]["predictions"][0]["probabilities"], rep_b["records"][0]["predictions"][0]["probabilities"])

        # 5. P2-1: Spearman on n=2 nonconstant observations returns p-value 1.0 (not 0.0)
        import gp_applicability_uq as gp_uq_mod
        rho2, p2 = gp_uq_mod._spearman_rho_and_pvalue(np.array([1.0, 2.0]), np.array([3.0, 4.0]))
        self.assertAlmostEqual(rho2, 1.0, places=12)
        self.assertEqual(p2, 1.0)

        # 6. Round 4 closure: removing required renderer guard keys, inconsistent streaming metadata,
        #    missing n_overlap on DISJOINT_PASS, and frozen combiner_weighting=="equal" with unequal weights
        rep_disj = tc.evaluate_triage_bundle(
            self._minimal_mode_b_bundle(guardrails={"discovery_indices": [0, 1], "confirmation_indices": [2, 3]})
        )
        for name, mut in (
            ("del_conformal_set", lambda r: r["records"][0]["predictions"][0]["conformal"].pop("conformal_set")),
            ("del_empty_zero", lambda r: r["records"][0]["predictions"][0]["conformal"].pop("empty_set_guaranteed_zero")),
            ("del_ys_blocked", lambda r: r["records"][0]["predictions"][0]["conformal"].pop("ys_stratified_mondrian_blocked")),
            ("del_oracle_used", lambda r: r["records"][0]["predictions"][0]["conformal"].pop("oracle_prevalence_used")),
            ("del_gp_rescale", lambda r: r["records"][0]["predictions"][0]["gp_applicability"].pop("conformal_rescaling_allowed")),
            ("del_eval_checks", lambda r: r["guardrails_audit"].pop("eval_guardrails_checks")),
            ("del_runtime_iso", lambda r: r["guardrails_audit"].pop("runtime_isolation")),
            ("del_n_overlap", lambda r: r["guardrails_audit"]["eval_guardrails_checks"]["disjoint_discovery_confirmation"].pop("n_overlap")),
            ("stream_method_disabled", lambda r: r["guardrails_audit"]["streaming_invariance"].__setitem__("verification_method", "disabled")),
            ("stream_checked_zero", lambda r: r["guardrails_audit"]["streaming_invariance"].__setitem__("n_records_checked", 0)),
            ("stream_exhaustive_on_single", lambda r: r["guardrails_audit"]["streaming_invariance"].__setitem__("verification_scope", "exhaustive")),
            ("del_gp_uq_role", lambda r: r["guardrails_audit"]["gp_applicability_guard"].pop("uq_role")),
            ("prior_banner_mismatch", lambda r: r["summary"].__setitem__("all_targets_prior_recalibrated", False)),
        ):
            crafted = json.loads(json.dumps(rep_disj))
            mut(crafted)
            with self.subTest(r4_renderer=name):
                with self.assertRaises(ValueError):
                    tc.render_triage_card_html(crafted)

        # Frozen log_loss_temperature without combiner_weighting and model_weights without combiner_weighting=="fixed" fail closed
        for name, t_patch, f_patch in (
            (
                "ll_temp_without_weighting",
                {},
                {"combiner_method": "fisher_rao_l2", "log_loss_temperature": 0.25, "n_input_views": 2, "selected_indices": [0, 1], "combiner_weights": [0.5, 0.5]},
            ),
            (
                "model_weights_vs_equal_frozen",
                {"combiner": {"method": "fisher_rao_l2", "model_weights": [0.5, 0.5]}},
                {"combiner_method": "fisher_rao_l2", "combiner_weighting": "equal", "n_input_views": 2, "selected_indices": [0, 1], "combiner_weights": [0.5, 0.5]},
            ),
        ):
            b_edge = self._minimal_mode_b_bundle(
                target_patch=t_patch,
                frozen_patch=f_patch,
                pred_patch={"view_probs": [0.8, 0.7]},
            )
            b_edge["records"][0]["predictions"][0].pop("prob")
            with self.subTest(r4_frozen_edge=name):
                with self.assertRaises(ValueError):
                    tc.evaluate_triage_bundle(b_edge)

        # Frozen combiner_weighting=="equal" with unequal weights fails even when target.combiner is omitted
        b_eq_bad = self._minimal_mode_b_bundle(
            frozen_patch={
                "combiner_method": "fisher_rao_l2",
                "combiner_weighting": "equal",
                "n_input_views": 3,
                "selected_indices": [0, 1, 2],
                "combiner_weights": [0.4014, 0.3401, 0.2585],
            },
            pred_patch={"view_probs": [0.8, 0.7, 0.6]},
        )
        b_eq_bad["records"][0]["predictions"][0].pop("prob")
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_eq_bad)

        # Explicit target combiner.weighting without frozen_calibration.combiner_weighting fails closed
        b_w_missing = self._minimal_mode_b_bundle(
            target_patch={"combiner": {"method": "fisher_rao_l2", "weighting": "equal"}},
            frozen_patch={
                "combiner_method": "fisher_rao_l2",
                "n_input_views": 2,
                "selected_indices": [0, 1],
                "combiner_weights": [0.5, 0.5],
            },
            pred_patch={"view_probs": [0.8, 0.7]},
        )
        b_w_missing["records"][0]["predictions"][0].pop("prob")
        with self.assertRaises(ValueError):
            tc.evaluate_triage_bundle(b_w_missing)

        # 7. Round 5 closure: coordinated prior-banner lie, 33-record streaming scope/count bounds,
        #    and missing-key vs explicit-null distinction on disabled streaming & NOT_APPLICABLE disjoint checks
        b_raw50 = self._minimal_mode_b_bundle(
            target_patch={"prior_calibration_status": "balanced_50_50_raw", "apply_prior_odds_shift": False},
            frozen_patch={"prior_calibration_status": "balanced_50_50_raw", "prior_odds_shift_applied": False},
        )
        rep_raw50 = tc.evaluate_triage_bundle(b_raw50)
        # Coordinated summary lie: claim all recalibrated while target/prediction is raw 50/50
        lie_summary = json.loads(json.dumps(rep_raw50))
        lie_summary["summary"]["all_targets_prior_recalibrated"] = True
        lie_summary["summary"]["unrecalibrated_target_ids"] = []
        with self.assertRaises(ValueError):
            tc.render_triage_card_html(lie_summary)
        # Coordinated summary + target lie while prediction still says balanced_50_50_raw
        lie_tgt = json.loads(json.dumps(lie_summary))
        tid_lie = next(iter(lie_tgt["targets"]))
        lie_tgt["targets"][tid_lie]["prior_calibration_status"] = "prior_recalibrated_native"
        lie_tgt["targets"][tid_lie]["point_score_prior_recalibrated"] = True
        with self.assertRaises(ValueError):
            tc.render_triage_card_html(lie_tgt)

        # 33-record streaming scope boundaries: exhaustive 33/33 and sampled 1/33 both fail; sampled 32/33 passes
        b_33 = self._minimal_mode_b_bundle()
        base_rec = b_33["records"][0]
        b_33["records"] = [{**base_rec, "record_label": f"SYN-R-{i:02d}"} for i in range(33)]
        rep_33 = tc.evaluate_triage_bundle(b_33)
        self.assertEqual(rep_33["guardrails_audit"]["streaming_invariance"]["verification_scope"], "sampled")
        self.assertEqual(rep_33["guardrails_audit"]["streaming_invariance"]["n_records_checked"], 32)
        tc.render_triage_card_html(rep_33)  # valid control
        for bad_scope, bad_nchk in (("exhaustive", 33), ("sampled", 1), ("sampled", 33)):
            crafted_33 = json.loads(json.dumps(rep_33))
            crafted_33["guardrails_audit"]["streaming_invariance"]["verification_scope"] = bad_scope
            crafted_33["guardrails_audit"]["streaming_invariance"]["n_records_checked"] = bad_nchk
            with self.subTest(stream33=(bad_scope, bad_nchk)):
                with self.assertRaises(ValueError):
                    tc.render_triage_card_html(crafted_33)

        # Disabled streaming verification: missing diff keys must fail (only explicit nulls pass)
        b_dis = self._minimal_mode_b_bundle(guardrails={"verify_streaming_invariance": False})
        rep_dis = tc.evaluate_triage_bundle(b_dis)
        tc.render_triage_card_html(rep_dis)  # valid control
        for dk in ("max_abs_prob_diff", "max_abs_sigma_gp_diff", "max_abs_mic_prob_diff", "n_discrete_diffs"):
            crafted_dk = json.loads(json.dumps(rep_dis))
            crafted_dk["guardrails_audit"]["streaming_invariance"].pop(dk)
            with self.subTest(missing_disabled_diff_key=dk):
                with self.assertRaises(ValueError):
                    tc.render_triage_card_html(crafted_dk)

        # NOT_APPLICABLE disjoint check must reject explicit null count keys
        crafted_na_null = json.loads(json.dumps(rep_dis))
        crafted_na_null["guardrails_audit"]["eval_guardrails_checks"]["disjoint_discovery_confirmation"]["n_overlap"] = None
        with self.assertRaises(ValueError):
            tc.render_triage_card_html(crafted_na_null)


if __name__ == "__main__":
    unittest.main()
