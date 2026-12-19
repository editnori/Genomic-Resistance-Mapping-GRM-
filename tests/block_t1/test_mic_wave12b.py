"""Wave 12B Track 2 tests for forward-noise clinical probabilities & multi-head MIC combiner.

Verifies:
1. Exact `student_t4_cdf` parity against `scipy.stats.t.cdf(z, df=4)` to `< 1e-12`
   (when SciPy is available) plus closed-form analytic reference checks.
2. Exact symmetry, monotonicity, extreme-tail stability (`|z| -> inf`), and NaN handling.
3. Clinical breakpoint boundary parity strictly at `r_above + 0.5` across
   `normal`, `logistic`, and `student_t4`, with and without `scale_match_variance`.
4. Fold-isolated OOF interval NLL scale calibration convergence on heavy-tailed
   synthetic residuals (plus exact parity with Rust/aggregate_t1 Logistic-AFT NLL).
5. Multi-head combiner robustness (`mean`, `median`, `inv_mae_weighted`,
   `pseudo_huber_m_estimator` / `pseudo_huber_mean`) and `5/5` fold outer-label
   poisoning invariance (`max_abs_diff == 0.0` bit-for-bit).
"""

from __future__ import annotations

import math
import sys
import unittest
import warnings
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
BLOCK_T1_DIR = REPO_ROOT / "scripts" / "block-t1"
if str(BLOCK_T1_DIR) not in sys.path:
    sys.path.insert(0, str(BLOCK_T1_DIR))

import aggregate_t1 as agg  # noqa: E402
import mic_clinical_prob as mcp  # noqa: E402

try:
    from scipy import stats as scipy_stats
except ImportError:  # pragma: no cover
    scipy_stats = None


def _direct_student_t4_cdf(z: float) -> float:
    u = z / math.sqrt(4.0 + z * z)
    return 0.5 + 0.25 * u * (3.0 - u * u)


class TestMicWave12bClinicalProb(unittest.TestCase):
    def test_student_t4_cdf_exact_parity_with_scipy_and_closed_form(self) -> None:
        """Exact `student_t4_cdf` values match `scipy.stats.t.cdf(z, df=4)` to `< 1e-12`."""
        grid = np.array(
            [
                -100.0,
                -25.0,
                -10.0,
                -4.0,
                -2.0,
                -1.0,
                -0.5,
                -1e-6,
                0.0,
                1e-6,
                0.5,
                1.0,
                2.0,
                4.0,
                10.0,
                25.0,
                100.0,
            ],
            dtype=np.float64,
        )
        got = mcp.student_t4_cdf(grid)
        self.assertIsInstance(got, np.ndarray)
        self.assertEqual(got.shape, grid.shape)

        # Direct closed-form algebraic parity on moderate |z|
        for z_val, g_val in zip(grid.tolist(), got.tolist()):
            if abs(z_val) <= 25.0:
                self.assertAlmostEqual(g_val, _direct_student_t4_cdf(z_val), delta=1e-14)
            # Scalar input matches vectorized array entry bit-for-bit
            self.assertEqual(mcp.student_t4_cdf(z_val), g_val)

        # Exact SciPy reference check (< 1e-12) across dense grid + tails
        if scipy_stats is not None:
            dense = np.concatenate(
                [np.linspace(-20.0, 20.0, 401), np.array([-500.0, -50.0, 50.0, 500.0])]
            )
            ref = scipy_stats.t.cdf(dense, df=4)
            est = mcp.student_t4_cdf(dense)
            max_err = float(np.max(np.abs(est - ref)))
            self.assertLess(max_err, 1e-12, f"max error vs scipy.stats.t.cdf(df=4): {max_err}")

            # Also verify normal_cdf & logistic_cdf against SciPy to < 1e-12
            self.assertLess(
                float(np.max(np.abs(mcp.normal_cdf(dense) - scipy_stats.norm.cdf(dense)))),
                1e-12,
            )
            self.assertLess(
                float(np.max(np.abs(mcp.logistic_cdf(dense) - scipy_stats.logistic.cdf(dense)))),
                1e-12,
            )

    def test_student_t4_cdf_symmetry_monotonicity_limits_and_stability(self) -> None:
        """Verify exact symmetry, strict monotonicity, extreme-tail stability, and NaN propagation."""
        # Center and exact symmetry F(z) + F(-z) == 1.0
        self.assertEqual(mcp.student_t4_cdf(0.0), 0.5)
        for z in (1e-9, 0.1, 0.75, 1.5, 3.0, 10.0, 100.0, 1e4):
            pos = mcp.student_t4_cdf(z)
            neg = mcp.student_t4_cdf(-z)
            self.assertAlmostEqual(pos + neg, 1.0, places=14)
            self.assertGreater(pos, 0.5)
            self.assertLess(neg, 0.5)
            self.assertGreater(neg, 0.0)

        # Strict monotonicity across [-50, 50]
        grid = np.linspace(-50.0, 50.0, 501)
        cdf_vals = mcp.student_t4_cdf(grid)
        self.assertTrue(bool(np.all(np.diff(cdf_vals) > 0.0)))

        # Deep tail non-cancellation: F(-z) = 3/z^4 - 20/z^6 + O(z^-8), so F(-1e4) ~= 3e-16 - 2e-23
        deep_neg = mcp.student_t4_cdf(-1e4)
        self.assertGreater(deep_neg, 0.0)
        self.assertAlmostEqual(deep_neg, 3.0e-16 - 20.0e-24, delta=1e-26)

        # Extreme values, +-inf, NaN, and 2D arrays emit zero RuntimeWarnings
        extremes = np.array(
            [
                [-np.inf, -1e300, -1e100],
                [0.0, np.nan, 1e100],
                [1e300, np.inf, 2.0],
            ],
            dtype=np.float64,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res = mcp.student_t4_cdf(extremes)
        self.assertEqual(len(caught), 0, f"unexpected warnings: {[str(w.message) for w in caught]}")
        self.assertEqual(res.shape, (3, 3))
        self.assertEqual(res[0, 0], 0.0)
        self.assertEqual(res[0, 1], 0.0)
        self.assertEqual(res[0, 2], 0.0)
        self.assertEqual(res[1, 0], 0.5)
        self.assertTrue(math.isnan(res[1, 1]))
        self.assertEqual(res[1, 2], 1.0)
        self.assertEqual(res[2, 0], 1.0)
        self.assertEqual(res[2, 1], 1.0)

    def test_forward_noise_prob_resistant_boundary_parity_at_r_above_plus_half(self) -> None:
        """Clinical probability strictly respects GRM's `r_above + 0.5` dilution boundary."""
        for kernel in mcp.SUPPORTED_KERNELS:
            for scale_match in (False, True):
                for r_above in (-3, -1, 0, 2, 4):
                    boundary = float(r_above) + 0.5
                    for sigma in (0.35, 1.0, 2.5):
                        # Exact boundary -> P(R | x) == 0.5 identically
                        p_mid = mcp.forward_noise_prob_resistant(
                            boundary,
                            sigma,
                            r_above,
                            kernel=kernel,
                            scale_match_variance=scale_match,
                        )
                        self.assertEqual(p_mid, 0.5)

                        # Strictly susceptible side (< r_above + 0.5) -> P(R | x) < 0.5
                        # Including the critical half-dilution interval [r_above, r_above + 0.5)!
                        mus_s = np.array([r_above - 2.0, float(r_above), r_above + 0.25, r_above + 0.499])
                        ps = mcp.forward_noise_prob_resistant(
                            mus_s,
                            sigma,
                            r_above,
                            kernel=kernel,
                            scale_match_variance=scale_match,
                        )
                        self.assertTrue(bool(np.all((ps > 0.0) & (ps < 0.5))))
                        self.assertTrue(bool(np.all(np.diff(ps) > 0.0)))

                        # Strictly resistant side (> r_above + 0.5) -> P(R | x) > 0.5
                        mus_r = np.array([r_above + 0.501, r_above + 0.75, r_above + 1.0, r_above + 3.0])
                        pr = mcp.forward_noise_prob_resistant(
                            mus_r,
                            sigma,
                            r_above,
                            kernel=kernel,
                            scale_match_variance=scale_match,
                        )
                        self.assertTrue(bool(np.all((pr > 0.5) & (pr < 1.0))))
                        self.assertTrue(bool(np.all(np.diff(pr) > 0.0)))

        # At equal predictive variance (scale_match_variance=True), Student-t4 puts
        # strictly heavier probability mass in extreme tails (|z| = 5 SD) than Normal.
        p_t4_far_s = mcp.forward_noise_prob_resistant(
            2.5 - 5.0, 1.0, 2, kernel="student_t4", scale_match_variance=True
        )
        p_norm_far_s = mcp.forward_noise_prob_resistant(
            2.5 - 5.0, 1.0, 2, kernel="normal", scale_match_variance=True
        )
        self.assertGreater(p_t4_far_s, p_norm_far_s * 100.0)

        # Invalid kernel / non-positive sigma fail closed
        with self.assertRaises(ValueError):
            mcp.forward_noise_prob_resistant(1.0, 1.0, 2, kernel="laplace")
        with self.assertRaises(ValueError):
            mcp.forward_noise_prob_resistant(1.0, 0.0, 2, kernel="student_t4")
        with self.assertRaises(ValueError):
            mcp.forward_noise_prob_resistant(1.0, -0.5, 2, kernel="normal")

    def test_calibrate_kernel_scale_oof_convergence_and_heavy_tail_advantage(self) -> None:
        """OOF interval NLL calibration converges accurately across kernels and handles heavy tails."""
        # 1. Exact parity between `exact_interval_nll(..., kernel="logistic")` and `aggregate_t1.aft_interval_nll`.
        for sigma in (0.3, 0.85, 1.5, 3.0):
            ys = np.array([-4.0, -1.0, 0.0, 2.0, 5.0])
            mus = np.array([-4.2, 0.8, -12.0, 2.0, 25.0])
            nlls = mcp.exact_interval_nll(ys, mus, sigma, kernel="logistic")
            refs = np.array(
                [agg.aft_interval_nll(float(m), float(y), "exact", sigma) for m, y in zip(mus, ys)]
            )
            self.assertLess(float(np.max(np.abs(nlls - refs))), 1e-12)

        # 2. Synthetic heavy-tailed Student-t(df=4) rounded dilution residuals with true scale s_true = 0.75.
        rng = np.random.default_rng(20261219)
        n = 4000
        s_true = 0.75
        mu_oof = rng.uniform(-3.0, 5.0, size=n)
        # Generate exact Student-t4 via Normal / sqrt(Chi2(4) / 4) (zero SciPy dependency!).
        z_norm = rng.standard_normal(size=n)
        chi2_4 = rng.chisquare(df=4.0, size=n)
        eps_t4 = z_norm / np.sqrt(chi2_4 / 4.0)
        y_exact = np.rint(mu_oof + s_true * eps_t4)

        fit_t4 = mcp.calibrate_kernel_scale_oof(y_exact, mu_oof, kernel="student_t4")
        fit_log = mcp.calibrate_kernel_scale_oof(y_exact, mu_oof, kernel="logistic")
        fit_norm = mcp.calibrate_kernel_scale_oof(y_exact, mu_oof, kernel="normal")

        # Student-t4 recovers the true scale within tight Monte Carlo error.
        self.assertEqual(fit_t4["n_exact"], n)
        self.assertAlmostEqual(fit_t4["sigma"], s_true, delta=0.06)

        # Every kernel's calibrated sigma strictly beats perturbed sigmas on its own exact interval NLL.
        for fit in (fit_t4, fit_log, fit_norm):
            k = fit["kernel"]
            s_opt = fit["sigma"]
            self.assertGreaterEqual(s_opt, mcp.DEFAULT_SIGMA_MIN)
            self.assertLessEqual(s_opt, mcp.DEFAULT_SIGMA_MAX)
            for alt in (0.25, max(0.25, s_opt * 0.6), min(4.0, s_opt * 1.5), 4.0):
                alt_nll = float(np.mean(mcp.exact_interval_nll(y_exact, mu_oof, alt, kernel=k)))
                self.assertLessEqual(fit["mean_nll"], alt_nll + 1e-9)

        # On heavy-tailed t4 residuals, calibrated Student-t4 achieves strictly better
        # (lower) apples-to-apples exact-row interval NLL than calibrated Gaussian.
        self.assertLess(fit_t4["mean_nll"], fit_norm["mean_nll"] - 0.01)

        # Extreme-outlier stress test: single +40 dilution outlier must keep Normal NLL finite & convex.
        y_ext = np.array([0.0, 1.0, 2.0, 40.0])
        mu_ext = np.array([0.1, 0.9, 2.1, 0.0])
        for kernel in mcp.SUPPORTED_KERNELS:
            fit_ext = mcp.calibrate_kernel_scale_oof(y_ext, mu_ext, kernel=kernel)
            self.assertTrue(math.isfinite(fit_ext["sigma"]))
            self.assertTrue(math.isfinite(fit_ext["mean_nll"]))

        # Graceful fallback when 0 exact rows exist (all NaN)
        fit_empty = mcp.calibrate_kernel_scale_oof(
            np.array([np.nan, np.nan]), np.array([1.0, 2.0]), kernel="student_t4"
        )
        self.assertEqual(fit_empty["n_exact"], 0)
        self.assertEqual(fit_empty["sigma"], 1.0)
        self.assertTrue(math.isnan(fit_empty["mean_nll"]))

    def test_combine_multihead_mic_methods_and_outlier_resistance(self) -> None:
        """All combiner methods work cleanly and `pseudo_huber_m_estimator` resists an exploding head."""
        rng = np.random.default_rng(77)
        n_tr = 120
        y_tr = rng.integers(-2, 5, size=n_tr).astype(np.float64)
        # Head 0 (accurate), Head 1 (accurate), Head 2 (noisier)
        h0_tr = y_tr + rng.normal(0.0, 0.35, size=n_tr)
        h1_tr = y_tr + rng.normal(0.0, 0.40, size=n_tr)
        h2_tr = y_tr + rng.normal(0.0, 1.20, size=n_tr)
        tr_mat = np.column_stack([h0_tr, h1_tr, h2_tr])

        # Test samples: sample 0 has Head 2 wildly blowing up (+18 vs +3.0 / +3.2).
        te_mat = np.array(
            [
                [3.0, 3.2, 18.0],
                [-1.0, -1.1, -0.9],
                [2.0, 2.4, 2.2],
            ],
            dtype=np.float64,
        )

        p_mean = mcp.combine_multihead_mic(tr_mat, y_tr, te_mat, method="mean")
        p_med = mcp.combine_multihead_mic(tr_mat, y_tr, te_mat, method="median")
        p_inv, d_inv = mcp.combine_multihead_mic(
            tr_mat, y_tr, te_mat, method="inv_mae_weighted", return_details=True
        )
        p_ph, d_ph = mcp.combine_multihead_mic(
            tr_mat, y_tr, te_mat, method="pseudo_huber_m_estimator", return_details=True
        )
        p_ph_alias = mcp.combine_multihead_mic(
            tr_mat, y_tr, te_mat, method="pseudo_huber_mean"
        )

        np.testing.assert_array_equal(p_ph, p_ph_alias)
        self.assertEqual(p_mean.shape, (3,))
        self.assertAlmostEqual(float(p_med[0]), 3.2, places=12)

        # Bounded weights in [0.15, 0.60] summing to 1.0, downweighting noisy Head 2.
        for det in (d_inv, d_ph):
            w = det["weights"]
            self.assertAlmostEqual(sum(w), 1.0, places=12)
            for wk in w:
                self.assertGreaterEqual(wk, 0.15 - 1e-12)
                self.assertLessEqual(wk, 0.60 + 1e-12)
            self.assertLess(w[2], w[0])

        # On the exploding-head isolate (row 0), Pseudo-Huber M-estimator stays close to [3.0, 3.2]
        # and dramatically resists the +18 outlier compared to linear mean and linear inv-MAE.
        self.assertLess(abs(float(p_ph[0]) - 3.1), 0.5)
        self.assertLess(abs(float(p_ph[0]) - 3.1), abs(float(p_inv[0]) - 3.1))
        self.assertLess(abs(float(p_ph[0]) - 3.1), abs(float(p_mean[0]) - 3.1))

        # Dict input and (n_heads, n_samples) input produce bit-for-bit identical output.
        p_t = mcp.combine_multihead_mic(tr_mat.T, y_tr, te_mat.T, method="pseudo_huber_mean")
        p_dict = mcp.combine_multihead_mic(
            {"a_al": h0_tr, "b_ph": h1_tr, "c_l1": h2_tr},
            y_tr,
            {"a_al": te_mat[:, 0], "b_ph": te_mat[:, 1], "c_l1": te_mat[:, 2]},
            method="pseudo_huber_mean",
        )
        np.testing.assert_array_equal(p_ph, p_t)
        np.testing.assert_array_equal(p_ph, p_dict)

    def test_five_fold_outer_label_poisoning_invariance_zero_diff(self) -> None:
        """5/5 fold outer-label poisoning invariance (`max_abs_diff == 0.0` bit-for-bit)."""
        rng = np.random.default_rng(20261221)
        n_folds = 5
        n_per_fold = 60
        n = n_folds * n_per_fold
        folds = np.repeat(np.arange(n_folds), n_per_fold)

        # Synthetic 3-head latent predictions (with some NaN censored targets in y_exact)
        y_exact_clean = rng.integers(-2, 5, size=n).astype(np.float64)
        cens_mask = (np.arange(n) % 4) == 0
        y_exact_clean[cens_mask] = np.nan

        signal = np.where(np.isfinite(y_exact_clean), y_exact_clean, rng.uniform(-2.0, 5.0, size=n))
        head_preds = np.column_stack(
            [
                signal + rng.normal(0.0, 0.55, size=n),
                signal + rng.normal(0.0, 0.45, size=n),
                signal + rng.normal(0.0, 0.65, size=n),
            ]
        )
        r_above = 1

        def run_fold(fold_id: int, y_vec: np.ndarray, kernel: str, method: str) -> tuple[np.ndarray, float, np.ndarray]:
            tr_idx = folds != fold_id
            te_idx = folds == fold_id
            # Strictly fit combiner on outer training fold ONLY (never reading te_idx labels).
            mu_te = mcp.combine_multihead_mic(
                head_preds[tr_idx], y_vec[tr_idx], head_preds[te_idx], method=method
            )
            mu_tr_oof = mcp.combine_multihead_mic(
                head_preds[tr_idx], y_vec[tr_idx], head_preds[tr_idx], method=method
            )
            cal = mcp.calibrate_kernel_scale_oof(
                y_vec[tr_idx], mu_tr_oof, kernel=kernel
            )
            probs_te = mcp.forward_noise_prob_resistant(
                mu_te, cal["sigma"], r_above, kernel=kernel
            )
            return mu_te, cal["sigma"], np.asarray(probs_te, dtype=np.float64)

        checked_folds = 0
        for f in range(n_folds):
            # Poison ONLY outer test fold `f` labels with extreme +/-999 and NaN flips!
            y_poison = y_exact_clean.copy()
            te_mask = folds == f
            te_positions = np.flatnonzero(te_mask)
            y_poison[te_positions[0::3]] = 999.0
            y_poison[te_positions[1::3]] = -999.0
            y_poison[te_positions[2::3]] = np.nan

            for kernel in mcp.SUPPORTED_KERNELS:
                for method in ("mean", "median", "inv_mae_weighted", "pseudo_huber_mean"):
                    mu_c, sig_c, prob_c = run_fold(f, y_exact_clean, kernel, method)
                    mu_p, sig_p, prob_p = run_fold(f, y_poison, kernel, method)

                    max_mu_diff = float(np.max(np.abs(mu_c - mu_p)))
                    max_prob_diff = float(np.max(np.abs(prob_c - prob_p)))
                    self.assertEqual(max_mu_diff, 0.0, f"fold {f} {kernel} {method} mu drifted")
                    self.assertEqual(sig_c, sig_p, f"fold {f} {kernel} {method} sigma drifted")
                    self.assertEqual(max_prob_diff, 0.0, f"fold {f} {kernel} {method} prob drifted")
            checked_folds += 1

        self.assertEqual(checked_folds, 5)


if __name__ == "__main__":
    unittest.main()
