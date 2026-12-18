"""Synthetic unit, calibration-invariance, and outer-label poisoning tests for
Wave 8D opt-in clinical calibration and fixed-temperature Mondrian/LSWC layer.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "selective"))

from calibration import (  # noqa: E402
    HIGH_ACUITY_COST_RATIO,
    MASH_DEFERRAL_DISABLED_FOR_PROBABILISTIC,
    PRIMARY_CLINICAL_COST_RATIO,
    FixedTempConformalPredictor,
    PlattScaler,
    asymmetric_cost_threshold,
    bayes_prior_odds_shift,
    logit,
    lswc_weighted_quantile,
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


if __name__ == "__main__":
    unittest.main()
