"""Synthetic unit, calibration-invariance, and outer-label poisoning tests for
Wave 8D opt-in clinical calibration and fixed-temperature Mondrian/LSWC layer.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
from typing import Tuple

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "selective"))

from calibration import (  # noqa: E402
    ASYMMETRIC_CLINICAL_CONFORMAL_ALPHAS,
    CALIBRATION_SCHEMA_V2,
    CONFORMAL_RISK_PRESETS,
    DEFAULT_CONFORMAL_ALPHA,
    DEFAULT_CONFORMAL_MODE,
    HIGH_ACUITY_COST_RATIO,
    MASH_DEFERRAL_DISABLED_FOR_PROBABILISTIC,
    ONLINE_ACI_DEFAULT_ENABLED,
    PRIMARY_CLINICAL_COST_RATIO,
    SYMMETRIC_CONFORMAL_ALPHAS,
    FixedTempConformalPredictor,
    PlattScaler,
    apply_nonempty_conformal_guard,
    asymmetric_cost_threshold,
    bayes_prior_odds_shift,
    calibrate_clinical_conformal_v2,
    logit,
    lswc_weighted_quantile,
    resolve_conformal_alphas,
    sigmoid,
)


class TestWave8DClinicalCalibration(unittest.TestCase):
    def test_asymmetric_cost_thresholds_match_wave8d_spec(self):
        self.assertAlmostEqual(asymmetric_cost_threshold(PRIMARY_CLINICAL_COST_RATIO), 0.25, places=12)
        self.assertAlmostEqual(asymmetric_cost_threshold(HIGH_ACUITY_COST_RATIO), 1.0 / 6.0, places=12)
        self.assertTrue(MASH_DEFERRAL_DISABLED_FOR_PROBABILISTIC)

    def test_bayes_prior_odds_identity_and_exact_posterior_shift(self):
        p = np.array([0.05, 0.25, 0.5, 0.75, 0.95], dtype=np.float64)
        # Identity invariant: pi_target == pi_source returns p unchanged.
        p_same = bayes_prior_odds_shift(p, 0.40, 0.40)
        np.testing.assert_allclose(p_same, p, atol=1e-12)

        # Exact Bayes formula check: odds(p_t) = odds(p_s) * odds(pi_t) / odds(pi_s)
        pi_s, pi_t = 0.50, 0.10
        p_shifted = bayes_prior_odds_shift(p, pi_s, pi_t)
        expected_odds = (p / (1.0 - p)) * (pi_t / (1.0 - pi_t)) / (pi_s / (1.0 - pi_s))
        expected_p = expected_odds / (1.0 + expected_odds)
        np.testing.assert_allclose(p_shifted, expected_p, atol=1e-12)
        # Downward prevalence shift strictly lowers every posterior probability.
        self.assertTrue(np.all(p_shifted < p))

    def test_platt_scaler_improves_brier_under_miscalibrated_logits_and_prior_shift(self):
        rng = np.random.default_rng(8841)
        n = 1200
        # Source domain: pi_s = 0.50, over-confident logit temperature (true logit = 0.45 * raw - 0.35).
        raw_logits = rng.normal(0.0, 2.2, size=n)
        true_p_src = sigmoid(0.45 * raw_logits - 0.35)
        y = (rng.random(n) < true_p_src).astype(np.int8)
        raw_p = sigmoid(raw_logits)

        scaler = PlattScaler().fit(raw_p[:800], y[:800])
        self.assertGreater(scaler.slope_, 0.20)
        self.assertLess(scaler.slope_, 0.80)
        p_cal_test = scaler.transform(raw_p[800:])
        brier_raw = float(np.mean((raw_p[800:] - y[800:]) ** 2))
        brier_cal = float(np.mean((p_cal_test - y[800:]) ** 2))
        self.assertLess(brier_cal, brier_raw)

        # Target-prevalence shift invariance: mean shifted probability tracks pi_target on
        # importance-reweighted target distribution.
        pi_t = 0.12
        p_target = scaler.transform(raw_p[800:], pi_target=pi_t)
        w1 = pi_t / max(float(y[800:].mean()), 1e-6)
        w0 = (1.0 - pi_t) / max(1.0 - float(y[800:].mean()), 1e-6)
        w = np.where(y[800:] == 1, w1, w0)
        weighted_brier_raw = float(np.average((raw_p[800:] - y[800:]) ** 2, weights=w))
        weighted_brier_shift = float(np.average((p_target - y[800:]) ** 2, weights=w))
        self.assertLess(weighted_brier_shift, weighted_brier_raw)

    def test_fixed_temp_mondrian_and_lswc_coverage_and_outer_poisoning_zero_diff(self):
        rng = np.random.default_rng(8842)
        n_train, n_test = 600, 400
        y_all = (rng.random(n_train + n_test) < 0.35).astype(np.int8)
        logits_all = np.where(y_all == 1, rng.normal(1.6, 1.0, size=n_train + n_test), rng.normal(-1.6, 1.0, size=n_train + n_test))
        scores_all = sigmoid(logits_all)

        pred_a = FixedTempConformalPredictor().fit(scores_all[:n_train], y_all[:n_train])
        summ_m = pred_a.evaluate_sets(
            scores_all[n_train:],
            y_all[n_train:],
            mode="mondrian",
            alpha_r=0.05,
            alpha_s=0.05,
        )
        # Finite-sample Mondrian coverage >= 0.90 (nominal 0.95) and Mash deferral disabled.
        self.assertGreaterEqual(summ_m.set_coverage, 0.90)
        self.assertTrue(summ_m.mash_deferral_disabled)

        summ_lswc = pred_a.evaluate_sets(
            scores_all[n_train:],
            y_all[n_train:],
            mode="lswc",
            alpha=0.10,
            pi_target=0.15,
            allow_oracle_diagnostic=True,
        )
        self.assertGreaterEqual(summ_lswc.set_coverage, 0.85)

        # Weighted quantile reduces to standard unweighted finite-sample quantile when weights=1.
        arr = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
        q_unw = lswc_weighted_quantile(arr, np.ones_like(arr), alpha=0.10, test_weight=1.0)
        self.assertAlmostEqual(q_unw, 0.9, places=12)

        # Gate 4 Outer-Label Poisoning Proof (+999.0 on test slice):
        y_poison = y_all.copy()
        y_poison[n_train:] = 1 - y_poison[n_train:]
        scores_poison = scores_all.copy()
        scores_poison[n_train:] = 999.0

        pred_b = FixedTempConformalPredictor().fit(scores_poison[:n_train], y_poison[:n_train])
        self.assertEqual(pred_a.state_fingerprint(), pred_b.state_fingerprint())
        p_a = pred_a.scaler.transform(scores_all[n_train:], pi_target=0.15)
        p_b = pred_b.scaler.transform(scores_all[n_train:], pi_target=0.15)
        self.assertEqual(float(np.max(np.abs(p_a - p_b))), 0.0)


class TestArea4Bv2ConformalClinicalAbstention(unittest.TestCase):
    @staticmethod
    def _make_well_separated_train_and_shifted_test() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Well-separated training OOF scores (so q_r + q_s < 1.0) paired with an
        extreme-shift test cohort concentrated in the mid-probability dead zone."""
        rng = np.random.default_rng(112026)
        n_r_tr, n_s_tr = 200, 200
        y_tr = np.concatenate([np.ones(n_r_tr, dtype=np.int8), np.zeros(n_s_tr, dtype=np.int8)])
        # Tight separation so Platt-calibrated nonconformity quantiles satisfy q_r + q_s < 1.0.
        s_tr = np.concatenate([
            rng.uniform(0.86, 0.99, size=n_r_tr),
            rng.uniform(0.01, 0.14, size=n_s_tr),
        ])
        # Shifted test set with heavy mid-range density (where both nonconformity thresholds fail)
        # plus clear singletons and an inverted prevalence (pi_test = 0.20 vs pi_train = 0.50).
        n_te = 300
        y_te = (rng.random(n_te) < 0.20).astype(np.int8)
        s_te = np.empty(n_te, dtype=np.float64)
        for i in range(n_te):
            if i % 3 == 0:
                s_te[i] = float(rng.uniform(0.42, 0.58))
            elif y_te[i] == 1:
                s_te[i] = float(rng.uniform(0.70, 0.98))
            else:
                s_te[i] = float(rng.uniform(0.02, 0.30))
        return s_tr, y_tr, s_te, y_te

    def test_defaults_presets_and_online_aci_nogo(self):
        self.assertEqual(DEFAULT_CONFORMAL_MODE, "nonempty_mondrian")
        self.assertAlmostEqual(DEFAULT_CONFORMAL_ALPHA, 0.10, places=12)
        self.assertEqual(SYMMETRIC_CONFORMAL_ALPHAS, (0.10, 0.10))
        self.assertEqual(ASYMMETRIC_CLINICAL_CONFORMAL_ALPHAS, (0.05, 0.10))
        self.assertEqual(CONFORMAL_RISK_PRESETS["symmetric"], (0.10, 0.10))
        self.assertEqual(CONFORMAL_RISK_PRESETS["asymmetric_clinical"], (0.05, 0.10))
        self.assertFalse(ONLINE_ACI_DEFAULT_ENABLED)

        self.assertEqual(resolve_conformal_alphas(), (0.10, 0.10, "symmetric"))
        self.assertEqual(resolve_conformal_alphas(preset="symmetric"), (0.10, 0.10, "symmetric"))
        self.assertEqual(
            resolve_conformal_alphas(preset="asymmetric_clinical"),
            (0.05, 0.10, "asymmetric_clinical"),
        )
        with self.assertRaises(ValueError):
            resolve_conformal_alphas(preset="online_aci_mondrian")

        s_tr, y_tr, s_te, y_te = self._make_well_separated_train_and_shifted_test()
        pred = FixedTempConformalPredictor().fit(s_tr, y_tr)
        with self.assertRaises(ValueError):
            pred.predict_sets(s_te, mode="online_aci_mondrian")
        with self.assertRaises(ValueError):
            calibrate_clinical_conformal_v2(s_te, y_te, predictor=pred, mode="online_aci_mondrian")

    def test_empty_rate_zero_under_extreme_shift_and_beats_legacy_without_oracle(self):
        s_tr, y_tr, s_te, y_te = self._make_well_separated_train_and_shifted_test()
        pred = FixedTempConformalPredictor().fit(s_tr, y_tr)

        q_r, q_s = pred.mondrian_thresholds(0.10, 0.10)
        self.assertIsNotNone(q_r)
        self.assertIsNotNone(q_s)
        # Confirm both thresholds are tight enough to create an empty dead zone under shift.
        self.assertLess(q_r + q_s, 1.0)

        legacy = pred.evaluate_sets(s_te, y_te, mode="mondrian", alpha=0.10)
        nonempty = pred.evaluate_sets(s_te, y_te)  # defaults to nonempty_mondrian, alpha=0.10

        # Legacy empty-set bug triggers substantial empties; nonempty_mondrian guarantees 0.0 identically.
        self.assertGreater(legacy.empty_rate, 0.15)
        self.assertEqual(nonempty.empty_rate, 0.0)
        self.assertAlmostEqual(nonempty.singleton_rate + nonempty.abstain_rate, 1.0, places=12)

        # Singletons and called clinical error rates are preserved verbatim; coverage strictly beats legacy!
        self.assertAlmostEqual(nonempty.singleton_rate, legacy.singleton_rate, places=12)
        self.assertAlmostEqual(nonempty.abstain_rate, legacy.abstain_rate + legacy.empty_rate, places=12)
        self.assertEqual(nonempty.vme_called, legacy.vme_called)
        self.assertEqual(nonempty.me_called, legacy.me_called)
        self.assertGreater(nonempty.set_coverage, legacy.set_coverage)
        self.assertGreater(nonempty.cov_r, legacy.cov_r)
        self.assertGreater(nonempty.cov_s, legacy.cov_s)

        # Extreme pathological shift: ALL test points sit dead-center at p_cal = 0.50 where both thresholds fail.
        extreme_scores = np.full(120, 0.50, dtype=np.float64)
        extreme_y = np.array([i % 2 for i in range(120)], dtype=np.int8)
        in_r_leg, in_s_leg = pred.predict_sets(extreme_scores, mode="legacy_mondrian", alpha=0.10)
        self.assertTrue(np.all((~in_r_leg) & (~in_s_leg)))

        in_r_ne, in_s_ne = pred.predict_sets(extreme_scores, mode="nonempty_mondrian", alpha=0.10)
        self.assertTrue(np.all(in_r_ne & in_s_ne))
        ext_summary = pred.evaluate_sets(extreme_scores, extreme_y)
        self.assertEqual(ext_summary.empty_rate, 0.0)
        self.assertEqual(ext_summary.abstain_rate, 1.0)
        self.assertEqual(ext_summary.set_coverage, 1.0)

        # Guard helper unit check on all 4 truth-table states.
        g_r, g_s = apply_nonempty_conformal_guard(
            np.array([False, True, False, True]),
            np.array([False, False, True, True]),
        )
        np.testing.assert_array_equal(g_r, np.array([True, True, False, True]))
        np.testing.assert_array_equal(g_s, np.array([True, False, True, True]))

    def test_oracle_prevalence_guard_raises_value_error_unless_explicitly_enabled(self):
        s_tr, y_tr, s_te, y_te = self._make_well_separated_train_and_shifted_test()
        pred = FixedTempConformalPredictor().fit(s_tr, y_tr)
        pi_oracle = float(np.mean(y_te))

        # 1. lswc_thresholds with pi_target and default allow_oracle_diagnostic=False MUST raise ValueError.
        with self.assertRaises(ValueError):
            pred.lswc_thresholds(0.10, pi_oracle)
        with self.assertRaises(ValueError):
            pred.lswc_thresholds(0.10, pi_oracle, allow_oracle_diagnostic=False)

        # 2. predict_sets / evaluate_sets with pi_target without allow_oracle_diagnostic=True MUST raise ValueError.
        with self.assertRaises(ValueError):
            pred.predict_sets(s_te, mode="lswc", alpha=0.10, pi_target=pi_oracle)
        with self.assertRaises(ValueError):
            pred.evaluate_sets(s_te, y_te, mode="lswc", alpha=0.10, pi_target=pi_oracle)
        with self.assertRaises(ValueError):
            pred.predict_sets(s_te, mode="nonempty_mondrian", pi_target=pi_oracle)

        # 3. Drop-in entry point calibrate_clinical_conformal_v2 MUST raise ValueError if pi_target passed blindly.
        with self.assertRaises(ValueError):
            calibrate_clinical_conformal_v2(
                s_te,
                y_te,
                predictor=pred,
                mode="lswc",
                alpha=0.10,
                pi_target=pi_oracle,
            )

        # 4. Explicit allow_oracle_diagnostic=True permits diagnostic LSWC and marks oracle_prevalence_used=True.
        diag = calibrate_clinical_conformal_v2(
            s_te,
            y_te,
            predictor=pred,
            mode="lswc",
            alpha=0.10,
            pi_target=pi_oracle,
            allow_oracle_diagnostic=True,
        )
        self.assertTrue(diag["oracle_prevalence_used"])
        self.assertEqual(diag["preset"], "lswc_oracle_diagnostic")

        # 5. Blind LSWC (pi_target=None) uses training prevalence only without raising.
        blind_lswc = pred.evaluate_sets(s_te, y_te, mode="lswc", alpha=0.10)
        self.assertEqual(blind_lswc.n, y_te.size)

        # 6. Mondrian refuses pi_target even if allow_oracle_diagnostic=True (strictly prevalence-free).
        with self.assertRaises(ValueError):
            pred.predict_sets(s_te, mode="nonempty_mondrian", pi_target=pi_oracle, allow_oracle_diagnostic=True)

    def test_symmetric_and_asymmetric_clinical_presets_and_v2_entrypoint_side_by_side_metrics(self):
        rng = np.random.default_rng(4488)
        n_tr, n_te = 800, 600
        y_all = (rng.random(n_tr + n_te) < 0.35).astype(np.int8)
        logits = np.where(
            y_all == 1,
            rng.normal(1.25, 1.05, size=n_tr + n_te),
            rng.normal(-1.25, 1.05, size=n_tr + n_te),
        )
        scores = sigmoid(logits)

        res_sym = calibrate_clinical_conformal_v2(
            scores[n_tr:],
            y_all[n_tr:],
            oof_scores_train=scores[:n_tr],
            y_train=y_all[:n_tr],
            alphas=(0.05, 0.10, 0.20),
            include_asymmetric_clinical=True,
        )
        self.assertEqual(res_sym["schema"], CALIBRATION_SCHEMA_V2)
        self.assertEqual(res_sym["policy"], "nonempty_mondrian")
        self.assertEqual(res_sym["preset"], "symmetric")
        self.assertFalse(res_sym["oracle_prevalence_used"])
        self.assertFalse(res_sym["online_aci_enabled"])
        self.assertEqual(res_sym["alpha_r"], 0.10)
        self.assertEqual(res_sym["alpha_s"], 0.10)
        self.assertEqual(res_sym["empty_rate"], 0.0)

        # Verify all Opus §2.3 side-by-side keys are present (never coverage without singleton_rate!).
        required_keys = {
            "coverage",
            "cov_r",
            "cov_s",
            "class_gap",
            "empty_rate",
            "singleton_rate",
            "abstain_rate",
            "vme_called",
            "me_called",
        }
        self.assertTrue(required_keys.issubset(res_sym.keys()))
        self.assertTrue(required_keys.issubset(res_sym["asymmetric_clinical"].keys()))
        self.assertEqual(set(res_sym["by_alpha"].keys()), {"a05", "a10", "a20"})
        for k in ("a05", "a10", "a20"):
            entry = res_sym["by_alpha"][k]["nonempty_mondrian"]
            self.assertTrue(required_keys.issubset(entry.keys()))
            self.assertEqual(entry["empty_rate"], 0.0)

        # Asymmetric clinical preset (alpha_r=0.05, alpha_s=0.10) tightens resistant protection:
        # cov_r >= symmetric cov_r and vme_called <= symmetric vme_called (with empty_rate == 0.0).
        res_asym = calibrate_clinical_conformal_v2(
            scores[n_tr:],
            y_all[n_tr:],
            oof_scores_train=scores[:n_tr],
            y_train=y_all[:n_tr],
            preset="asymmetric_clinical",
        )
        self.assertEqual(res_asym["alpha_r"], 0.05)
        self.assertEqual(res_asym["alpha_s"], 0.10)
        self.assertEqual(res_asym["empty_rate"], 0.0)
        self.assertAlmostEqual(res_asym["cov_r"], res_sym["asymmetric_clinical"]["cov_r"], places=12)
        self.assertGreaterEqual(res_asym["cov_r"], res_sym["cov_r"])
        self.assertLessEqual(res_asym["vme_called"], res_sym["vme_called"])
        self.assertAlmostEqual(res_asym["class_gap"], abs(res_asym["cov_r"] - res_asym["cov_s"]), places=12)

    def test_outer_label_poisoning_bit_for_bit_invariance(self):
        rng = np.random.default_rng(9911)
        n_tr, n_te = 500, 300
        y_all = (rng.random(n_tr + n_te) < 0.30).astype(np.int8)
        scores_all = sigmoid(
            np.where(
                y_all == 1,
                rng.normal(1.4, 1.0, size=n_tr + n_te),
                rng.normal(-1.4, 1.0, size=n_tr + n_te),
            )
        )

        # Clean run vs poisoned outer test slice (flipped labels + +999.0 scores on test rows).
        y_poison = y_all.copy()
        y_poison[n_tr:] = 1 - y_poison[n_tr:]
        scores_poison = scores_all.copy()
        scores_poison[n_tr:] = 999.0

        pred_clean = FixedTempConformalPredictor().fit(scores_all[:n_tr], y_all[:n_tr])
        pred_poison = FixedTempConformalPredictor().fit(scores_poison[:n_tr], y_poison[:n_tr])
        self.assertEqual(pred_clean.state_fingerprint(), pred_poison.state_fingerprint())

        for preset in ("symmetric", "asymmetric_clinical"):
            ar, as_, _ = resolve_conformal_alphas(preset=preset)
            q_clean = pred_clean.mondrian_thresholds(ar, as_)
            q_poison = pred_poison.mondrian_thresholds(ar, as_)
            self.assertEqual(q_clean, q_poison)

            in_r_a, in_s_a = pred_clean.predict_sets(scores_all[n_tr:], preset=preset)
            in_r_b, in_s_b = pred_poison.predict_sets(scores_all[n_tr:], preset=preset)
            max_abs_diff = max(
                float(np.max(np.abs(in_r_a.astype(np.float64) - in_r_b.astype(np.float64)))),
                float(np.max(np.abs(in_s_a.astype(np.float64) - in_s_b.astype(np.float64)))),
            )
            self.assertEqual(max_abs_diff, 0.0)

        # Also prove calibrate_clinical_conformal_v2 produces bit-for-bit identical predictor_fingerprint
        # and singleton/abstain/empty rates (which depend only on predicted sets, NOT y_test) when y_test is flipped!
        out_clean = calibrate_clinical_conformal_v2(
            scores_all[n_tr:],
            y_all[n_tr:],
            oof_scores_train=scores_all[:n_tr],
            y_train=y_all[:n_tr],
            include_asymmetric_clinical=True,
        )
        out_flipped = calibrate_clinical_conformal_v2(
            scores_all[n_tr:],
            y_poison[n_tr:],
            oof_scores_train=scores_poison[:n_tr],
            y_train=y_poison[:n_tr],
            include_asymmetric_clinical=True,
        )
        self.assertEqual(out_clean["predictor_fingerprint"], out_flipped["predictor_fingerprint"])
        for metric in ("singleton_rate", "abstain_rate", "empty_rate"):
            self.assertEqual(abs(out_clean[metric] - out_flipped[metric]), 0.0)
            self.assertEqual(
                abs(out_clean["asymmetric_clinical"][metric] - out_flipped["asymmetric_clinical"][metric]),
                0.0,
            )


if __name__ == "__main__":
    unittest.main()
