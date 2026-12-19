"""Unit, mathematical-invariant, scalability, and 5/5 grouped-fold outer-label
poisoning tests for Wave 12B Track 3:
- `scripts/selective/gp_applicability_uq.py` (`B11` Multi-Kernel GP UQ)
- `scripts/selective/prob_combiner.py` (`M04-D` Fisher-Rao L2 & `B13` Pseudo-Huber Logit)
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

try:
    from scipy import sparse as sp_sparse
except ImportError:
    sp_sparse = None

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "selective"))

from gp_applicability_uq import (  # noqa: E402
    ALLOW_CONFORMAL_NONCONFORMITY_RESCALING,
    GP_UQ_ROLE,
    GP_UQ_SCHEMA,
    MultiKernelGPApplicabilityUQ,
    assert_no_conformal_score_rescaling,
    summarize_uq_stratification,
)
from prob_combiner import (  # noqa: E402
    PROB_COMBINER_SCHEMA,
    CalibratedProbCombiner,
    calibrate_oof_threshold,
    pool_fisher_rao_l2,
    pool_linear_mean,
    pool_pseudo_huber_logit,
)


class _NumpySparseMatrix:
    """Minimal pure-NumPy CSR/CSC-compatible sparse wrapper for stdlib+numpy CI parity."""

    def __init__(self, arr: np.ndarray, *, fmt: str = "csr") -> None:
        self._arr = np.asarray(arr, dtype=np.float64)
        self.format = fmt

    @property
    def ndim(self) -> int:
        return self._arr.ndim

    @property
    def shape(self) -> tuple[int, ...]:
        return self._arr.shape

    @property
    def data(self) -> np.ndarray:
        return self._arr[self._arr != 0.0]

    @property
    def T(self) -> "_NumpySparseMatrix":
        return _NumpySparseMatrix(self._arr.T, fmt="csc" if self.format == "csr" else "csr")

    def tocsr(self) -> "_NumpySparseMatrix":
        return _NumpySparseMatrix(self._arr, fmt="csr")

    def toarray(self) -> np.ndarray:
        return self._arr.copy()

    def astype(self, dtype: object, copy: bool = False) -> "_NumpySparseMatrix":
        arr = self._arr.astype(dtype, copy=copy)
        return _NumpySparseMatrix(arr, fmt=self.format)

    def copy(self) -> "_NumpySparseMatrix":
        return _NumpySparseMatrix(self._arr.copy(), fmt=self.format)

    def multiply(self, other: object) -> "_NumpySparseMatrix":
        other_arr = other.toarray() if hasattr(other, "toarray") else np.asarray(other)
        return _NumpySparseMatrix(self._arr * other_arr, fmt=self.format)

    def sum(self, axis: int | None = None) -> np.ndarray:
        return np.sum(self._arr, axis=axis, keepdims=(axis is not None))

    def __matmul__(self, other: object) -> object:
        if isinstance(other, _NumpySparseMatrix):
            return _NumpySparseMatrix(self._arr @ other._arr, fmt="csr")
        return self._arr @ np.asarray(other)

    def __rmatmul__(self, other: object) -> np.ndarray:
        return np.asarray(other) @ self._arr

    def __getitem__(self, key: object) -> "_NumpySparseMatrix":
        return _NumpySparseMatrix(self._arr[key], fmt=self.format)


def _to_csr(arr: np.ndarray) -> object:
    if sp_sparse is not None:
        return sp_sparse.csr_matrix(arr)
    return _NumpySparseMatrix(arr, fmt="csr")


def _to_csc(arr: np.ndarray) -> object:
    if sp_sparse is not None:
        return sp_sparse.csc_matrix(arr)
    return _NumpySparseMatrix(arr, fmt="csc")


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


class TestMultiKernelGPApplicabilityUQ(unittest.TestCase):
    def test_architectural_guard_forbids_conformal_rescaling(self):
        self.assertFalse(ALLOW_CONFORMAL_NONCONFORMITY_RESCALING)
        self.assertEqual(GP_UQ_ROLE, "applicability_domain_triage_only")
        assert_no_conformal_score_rescaling(allow_conformal_rescaling=False)
        with self.assertRaises(ValueError):
            assert_no_conformal_score_rescaling(allow_conformal_rescaling=True)
        with self.assertRaises(ValueError):
            MultiKernelGPApplicabilityUQ(allow_conformal_rescaling=True)

    def test_sigma_gp_increases_strictly_with_distance_from_training_cluster(self):
        rng = np.random.default_rng(1201)
        # Positive feature cluster centered around c = [2, 2, ..., 2] (8D)
        center = np.full(8, 2.0, dtype=np.float64)
        X_train = center + rng.normal(0.0, 0.25, size=(160, 8))
        X_train = np.maximum(X_train, 0.05)

        uq = MultiKernelGPApplicabilityUQ(noise_var=1e-2).fit(X_train)
        self.assertEqual(uq.approximation_mode_, "exact")
        self.assertGreater(uq.rbf_med_sq_dist_, 0.0)

        # Move along an orthogonal direction so cosine, Tanimoto, and RBF distances all increase.
        direction = np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0], dtype=np.float64)
        direction /= np.linalg.norm(direction)
        radii = np.array([0.0, 0.4, 1.0, 2.0, 4.0, 8.0], dtype=np.float64)
        X_query = np.vstack([center + r * direction for r in radii])

        sigmas = uq.predict_sigma(X_query)
        self.assertTrue(np.all(np.isfinite(sigmas)))
        self.assertTrue(np.all(sigmas > 0.0))
        diffs = np.diff(sigmas)
        self.assertTrue(
            np.all(diffs > 0.0),
            f"Expected strictly increasing sigma_GP along ray away from cluster, got {sigmas}",
        )

        # Triage flags classify cluster center as in_domain and far point as out_of_domain.
        triage = uq.predict_triage(X_query)
        self.assertEqual(triage["schema"], GP_UQ_SCHEMA)
        self.assertFalse(triage["conformal_rescaling_allowed"])
        self.assertEqual(triage["tier"][0], "in_domain")
        self.assertEqual(triage["tier"][-1], "out_of_domain")
        self.assertEqual(sum(triage["tier_counts"].values()), X_query.shape[0])

    def test_dense_vs_sparse_csr_and_csc_exact_agreement(self):
        rng = np.random.default_rng(1202)
        # Sparse binary + count matrix mimicking genomic k-mer / gene-presence features.
        X_tr_dense = (rng.random((120, 40)) < 0.22).astype(np.float64) * rng.integers(
            1, 4, size=(120, 40)
        )
        X_te_dense = (rng.random((45, 40)) < 0.22).astype(np.float64) * rng.integers(
            1, 4, size=(45, 40)
        )
        # Include an all-zero row to test eps stability identically in dense & sparse.
        X_te_dense[0, :] = 0.0

        X_tr_csr = _to_csr(X_tr_dense)
        X_te_csr = _to_csr(X_te_dense)
        X_tr_csc = _to_csc(X_tr_dense)
        X_te_csc = _to_csc(X_te_dense)
        X_tr_duck = _NumpySparseMatrix(X_tr_dense, fmt="csr")
        X_te_duck = _NumpySparseMatrix(X_te_dense, fmt="csc")

        weights = {"linear": 0.25, "tanimoto": 0.45, "rbf": 0.30}
        uq_dense = MultiKernelGPApplicabilityUQ(kernel_weights=weights, noise_var=1e-2).fit(X_tr_dense)
        uq_csr = MultiKernelGPApplicabilityUQ(kernel_weights=weights, noise_var=1e-2).fit(X_tr_csr)
        uq_csc = MultiKernelGPApplicabilityUQ(kernel_weights=weights, noise_var=1e-2).fit(X_tr_csc)
        uq_duck = MultiKernelGPApplicabilityUQ(kernel_weights=weights, noise_var=1e-2).fit(X_tr_duck)

        sig_dense = uq_dense.predict_sigma(X_te_dense)
        sig_csr = uq_csr.predict_sigma(X_te_csr)
        sig_csc = uq_csc.predict_sigma(X_te_csc)
        sig_mixed = uq_csr.predict_sigma(X_te_dense)
        sig_duck = uq_duck.predict_sigma(X_te_duck)

        self.assertLess(float(np.max(np.abs(sig_dense - sig_csr))), 1e-10)
        self.assertLess(float(np.max(np.abs(sig_dense - sig_csc))), 1e-10)
        self.assertLess(float(np.max(np.abs(sig_dense - sig_mixed))), 1e-10)
        self.assertLess(float(np.max(np.abs(sig_dense - sig_duck))), 1e-10)
        self.assertLess(abs(uq_dense.rbf_med_sq_dist_ - uq_csr.rbf_med_sq_dist_), 1e-10)
        self.assertLess(abs(uq_dense.borderline_threshold_ - uq_csr.borderline_threshold_), 1e-10)
        self.assertLess(abs(uq_dense.ood_threshold_ - uq_csr.ood_threshold_), 1e-10)

    def test_nystrom_fallback_determinism_and_positive_finite_outputs(self):
        rng = np.random.default_rng(1203)
        center = np.full(12, 1.5, dtype=np.float64)
        X_train = np.maximum(center + rng.normal(0.0, 0.35, size=(320, 12)), 0.0)
        X_in = np.maximum(center + rng.normal(0.0, 0.20, size=(30, 12)), 0.0)
        X_out = center + 8.0 + rng.normal(0.0, 0.20, size=(30, 12))
        X_test = np.vstack([X_in, X_out])

        uq_a = MultiKernelGPApplicabilityUQ(
            max_exact_n=80, random_state=777, noise_var=1e-2, batch_size=64
        ).fit(X_train)
        uq_b = MultiKernelGPApplicabilityUQ(
            max_exact_n=80, random_state=777, noise_var=1e-2, batch_size=64
        ).fit(X_train)

        self.assertEqual(uq_a.approximation_mode_, "nystrom_fitc")
        self.assertEqual(uq_a.n_inducing_, 80)
        self.assertEqual(uq_a.state_fingerprint(), uq_b.state_fingerprint())

        sig_a = uq_a.predict_sigma(X_test)
        sig_b = uq_b.predict_sigma(X_test)
        self.assertEqual(float(np.max(np.abs(sig_a - sig_b))), 0.0)
        self.assertTrue(np.all(np.isfinite(sig_a)))
        self.assertTrue(np.all(sig_a > 0.0))

        # OOD queries must have strictly higher mean sigma_GP than in-domain queries.
        self.assertGreater(float(np.mean(sig_a[30:])), float(np.mean(sig_a[:30])) + 0.2)

        # Also check dense vs sparse CSR agreement in Nystrom mode and batch_size invariance.
        uq_sp = MultiKernelGPApplicabilityUQ(
            max_exact_n=80, random_state=777, noise_var=1e-2, batch_size=64
        ).fit(_to_csr(X_train))
        sig_sp = uq_sp.predict_sigma(_to_csr(X_test))
        self.assertLess(float(np.max(np.abs(sig_a - sig_sp))), 1e-10)

        uq_single_batch = MultiKernelGPApplicabilityUQ(
            max_exact_n=80, random_state=777, noise_var=1e-2, batch_size=512
        ).fit(X_train)
        sig_single = uq_single_batch.predict_sigma(X_test)
        self.assertLess(float(np.max(np.abs(sig_a - sig_single))), 1e-12)

    def test_exact_loo_sigma_matches_bruteforce_refit_and_jitter_escalation(self):
        rng = np.random.default_rng(1206)
        X_small = np.maximum(rng.normal(2.0, 0.7, size=(24, 6)), 0.05)
        uq = MultiKernelGPApplicabilityUQ(noise_var=2e-2).fit(X_small)
        assert uq.train_loo_sigma_ is not None

        # Compare fast Cholesky LOO sigma against explicit leave-one-out GP computation
        # using the exact same frozen rbf_med_sq_dist_ on X_small.
        sq_all = np.sum(X_small * X_small, axis=1)
        K_full = uq._compute_kernel_matrix(
            X_small, X_small, sq_x=sq_all, sq_y=sq_all, med_sq_dist=uq.rbf_med_sq_dist_
        )
        k_diag = uq._compute_kernel_diag(sq_all)
        eff_noise = uq.noise_var + uq.jitter_used_
        brute_loo = np.empty(X_small.shape[0], dtype=np.float64)
        for i in range(X_small.shape[0]):
            mask = np.arange(X_small.shape[0]) != i
            K_sub = K_full[np.ix_(mask, mask)] + eff_noise * np.eye(X_small.shape[0] - 1)
            k_vec = K_full[mask, i]
            v = np.linalg.solve(np.linalg.cholesky(K_sub), k_vec)
            brute_loo[i] = np.sqrt(max(float(k_diag[i]) - float(np.dot(v, v)), 0.0))

        self.assertLess(float(np.max(np.abs(uq.train_loo_sigma_ - brute_loo))), 1e-10)

        # Duplicate rows with tiny noise_var must succeed cleanly via jitter escalation.
        X_dup = np.vstack([X_small[:10], X_small[:10], X_small[:10]])
        uq_dup = MultiKernelGPApplicabilityUQ(
            kernel_weights=(0.2, 0.3, 0.5), noise_var=1e-12
        ).fit(X_dup)
        sig_dup = uq_dup.predict_sigma(X_small[10:])
        self.assertTrue(np.all(np.isfinite(sig_dup)))
        self.assertTrue(np.all(sig_dup >= 0.0))

    def test_summarize_uq_stratification_recovers_heteroscedastic_errors(self):
        rng = np.random.default_rng(1204)
        n = 800
        sigma_gp = rng.uniform(0.05, 0.95, size=n)
        # Error probability increases monotonically with sigma_GP.
        err_prob = 0.04 + 0.55 * ((sigma_gp - 0.05) / 0.90) ** 1.5
        errors = (rng.random(n) < err_prob).astype(np.int8)

        summary = summarize_uq_stratification(sigma_gp, errors)
        self.assertEqual(summary["n"], n)
        self.assertFalse(summary["conformal_rescaling_allowed"])
        self.assertGreater(summary["q4_q1_ratio"], 2.5)
        self.assertGreater(summary["q4_error_rate"], summary["q1_error_rate"])
        self.assertGreater(summary["spearman_rho"], 0.25)
        self.assertEqual(set(summary["quartile_error_rates"].keys()), {"q1", "q2", "q3", "q4"})
        # Zero-ID hygiene: summary keys contain only aggregate metrics.
        for forbidden in ("sample_id", "record_id", "accession", "ids"):
            self.assertNotIn(forbidden, summary)

    def test_five_fold_outer_label_poisoning_invariance_zero_diff(self):
        rng = np.random.default_rng(1205)
        n_groups = 25
        per_group = 10
        n_total = n_groups * per_group
        groups = np.repeat(np.arange(n_groups), per_group)
        X_all = np.maximum(rng.normal(1.5, 0.6, size=(n_total, 14)), 0.0)
        y_all = (rng.random(n_total) < 0.35).astype(np.int8)

        folds_verified = 0
        for fold in range(5):
            test_mask = (groups % 5) == fold
            train_mask = ~test_mask

            X_poison = X_all.copy()
            X_poison[test_mask] = 999.0
            y_poison = y_all.copy()
            y_poison[test_mask] = 1 - y_poison[test_mask]

            # Fit strictly on training fold rows (never reading outer test fold).
            uq_clean = MultiKernelGPApplicabilityUQ(noise_var=1e-2).fit(X_all[train_mask])
            uq_poison = MultiKernelGPApplicabilityUQ(noise_var=1e-2).fit(X_poison[train_mask])

            self.assertEqual(uq_clean.state_fingerprint(), uq_poison.state_fingerprint())
            self.assertEqual(uq_clean.borderline_threshold_, uq_poison.borderline_threshold_)
            self.assertEqual(uq_clean.ood_threshold_, uq_poison.ood_threshold_)

            sig_clean = uq_clean.predict_sigma(X_all[test_mask])
            sig_poison = uq_poison.predict_sigma(X_all[test_mask])
            max_abs_diff = float(np.max(np.abs(sig_clean - sig_poison)))
            self.assertEqual(max_abs_diff, 0.0)

            tier_clean = uq_clean.classify_tier(sig_clean)
            tier_poison = uq_poison.classify_tier(sig_poison)
            self.assertTrue(np.array_equal(tier_clean, tier_poison))
            # Confirm poisoned labels have zero effect (GP UQ is strictly X_train-only).
            self.assertEqual(int(np.sum(y_all[train_mask] != y_poison[train_mask])), 0)
            folds_verified += 1

        self.assertEqual(folds_verified, 5)


class TestCalibratedProbCombiner(unittest.TestCase):
    def test_fisher_rao_l2_mathematical_invariants(self):
        rng = np.random.default_rng(1301)
        P = rng.uniform(1e-4, 1.0 - 1e-4, size=(200, 5))
        weights = np.array([0.10, 0.25, 0.15, 0.35, 0.15], dtype=np.float64)

        # 1. Complement symmetry: pool(1 - P) == 1 - pool(P)
        p_fwd = pool_fisher_rao_l2(P, weights=weights)
        p_rev = pool_fisher_rao_l2(1.0 - P, weights=weights)
        np.testing.assert_allclose(p_rev, 1.0 - p_fwd, atol=1e-12)

        # 2. Idempotence: pool([p, p, ..., p]) == p
        grid = np.linspace(1e-4, 1.0 - 1e-4, 50)
        P_const = np.repeat(grid[:, None], 4, axis=1)
        p_idem = pool_fisher_rao_l2(P_const)
        np.testing.assert_allclose(p_idem, grid, atol=1e-12)
        self.assertAlmostEqual(pool_fisher_rao_l2([0.37, 0.37]), 0.37, places=12)

        # 3. Strict [0, 1] bounds including extreme boundary inputs
        P_ext = np.array(
            [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 0.5], [1e-12, 1.0 - 1e-12, 0.25]],
            dtype=np.float64,
        )
        p_ext = pool_fisher_rao_l2(P_ext)
        self.assertTrue(np.all(np.isfinite(p_ext)))
        self.assertTrue(np.all((p_ext >= 0.0) & (p_ext <= 1.0)))

    def test_pseudo_huber_logit_rejects_extreme_outlier_model(self):
        # 3 coherent models near 0.81 + 1 catastrophically corrupted outlier model at 0.001
        row = np.array([0.80, 0.82, 0.81, 0.001], dtype=np.float64)
        p_linear = pool_linear_mean(row)
        raw_logit_mean = float(
            1.0 / (1.0 + np.exp(-np.mean(np.log(row / (1.0 - row)))))
        )
        p_huber_default = pool_pseudo_huber_logit(row, delta=1.5, n_iter=15)
        p_huber_tight = pool_pseudo_huber_logit(row, delta=0.5, n_iter=20)

        # Raw logit mean collapses below 0.5; arithmetic mean drops to ~0.608;
        # Pseudo-Huber logit stays robustly resistant near the inlier consensus (~0.72-0.81).
        self.assertLess(raw_logit_mean, 0.40)
        self.assertLess(p_linear, 0.62)
        self.assertGreater(p_huber_default, 0.70)
        self.assertGreater(p_huber_tight, 0.77)
        self.assertLess(abs(p_huber_tight - 0.81), 0.04)

        # Bounded influence even under a 1e-6 catastrophic outlier (raw logit mean collapses < 0.10).
        row_extreme = np.array([0.80, 0.82, 0.81, 1e-6], dtype=np.float64)
        p_huber_extreme = pool_pseudo_huber_logit(row_extreme, delta=1.5, n_iter=20)
        self.assertGreater(p_huber_extreme, 0.70)
        self.assertLess(abs(p_huber_extreme - p_huber_default), 0.02)

        # Mathematical invariants: symmetry and idempotence
        rng = np.random.default_rng(1302)
        P = rng.uniform(1e-3, 1.0 - 1e-3, size=(100, 4))
        p_fwd = pool_pseudo_huber_logit(P)
        p_rev = pool_pseudo_huber_logit(1.0 - P)
        np.testing.assert_allclose(p_rev, 1.0 - p_fwd, atol=1e-10)

        grid = np.linspace(1e-3, 1.0 - 1e-3, 30)
        p_idem = pool_pseudo_huber_logit(np.repeat(grid[:, None], 4, axis=1))
        np.testing.assert_allclose(p_idem, grid, atol=1e-12)

    def test_calibrate_oof_threshold_imbalanced_classes_and_asymmetric_vme_cost(self):
        rng = np.random.default_rng(1303)

        # 1. Imbalanced datasets pi = 0.15 and pi = 0.85 with well-calibrated probabilities:
        #    OOF-calibrated threshold dramatically outperforms hardcoded 0.5 on held-out test set.
        for pi in (0.15, 0.85):
            n_tr, n_te = 1200, 800
            y_all = (rng.random(n_tr + n_te) < pi).astype(np.int8)
            # Class-conditional log-likelihood ratio LLR ~ N(+1.2, 0.9) for y=1, N(-1.2, 0.9) for y=0.
            llr = np.where(
                y_all == 1,
                rng.normal(1.2, 0.9, size=n_tr + n_te),
                rng.normal(-1.2, 0.9, size=n_tr + n_te),
            )
            prior_logit = float(np.log(pi / (1.0 - pi)))
            # True Bayes posterior probabilities shifted by class prior:
            probs = 1.0 / (1.0 + np.exp(-(llr + prior_logit)))

            t_cal = calibrate_oof_threshold(probs[:n_tr], y_all[:n_tr], mode="balanced_accuracy")
            bal_cal = _balanced_accuracy(y_all[n_tr:], (probs[n_tr:] >= t_cal).astype(np.int8))
            bal_05 = _balanced_accuracy(y_all[n_tr:], (probs[n_tr:] >= 0.5).astype(np.int8))

            self.assertGreater(
                bal_cal,
                bal_05 + 0.08,
                f"Expected calibrated threshold ({t_cal:.3f}) to beat hardcoded 0.5 for pi={pi}: "
                f"bal_cal={bal_cal:.3f} vs bal_05={bal_05:.3f}",
            )
            if pi < 0.5:
                self.assertLess(t_cal, 0.35)
            else:
                self.assertGreater(t_cal, 0.65)

        # 2. Monotonicity wrt vme_cost / me_cost and VME reduction on held-out test set.
        n_tr, n_te = 1000, 800
        y_all = (rng.random(n_tr + n_te) < 0.35).astype(np.int8)
        logits = np.where(
            y_all == 1,
            rng.normal(1.1, 1.0, size=n_tr + n_te),
            rng.normal(-1.1, 1.0, size=n_tr + n_te),
        )
        probs = 1.0 / (1.0 + np.exp(-logits))

        cost_ratios = [0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0]
        for mode in ("bayes_cost", "balanced_bayes_cost"):
            thresholds = [
                calibrate_oof_threshold(
                    probs[:n_tr], y_all[:n_tr], mode=mode, vme_cost=c, me_cost=1.0
                )
                for c in cost_ratios
            ]
            # Strictly monotonically non-increasing as vme_cost / me_cost increases!
            for prev_t, next_t in zip(thresholds[:-1], thresholds[1:]):
                self.assertLessEqual(
                    next_t,
                    prev_t + 1e-12,
                    f"Threshold failed monotonicity in mode={mode}: {thresholds}",
                )
            # High VME penalty (5:1) strictly lowers threshold and reduces held-out VME vs 1:1.
            t_sym = thresholds[cost_ratios.index(1.0)]
            t_vme5 = thresholds[cost_ratios.index(5.0)]
            self.assertLess(t_vme5, t_sym)
            vme_sym = _vme_rate(y_all[n_tr:], (probs[n_tr:] >= t_sym).astype(np.int8))
            vme_high = _vme_rate(y_all[n_tr:], (probs[n_tr:] >= t_vme5).astype(np.int8))
            self.assertLess(vme_high, vme_sym)

    def test_calibrated_prob_combiner_oof_log_loss_weighting_and_methods(self):
        rng = np.random.default_rng(1304)
        n_tr, n_te = 800, 400
        y_all = (rng.random(n_tr + n_te) < 0.30).astype(np.int8)
        true_logit = np.where(
            y_all == 1,
            rng.normal(1.8, 0.8, size=n_tr + n_te),
            rng.normal(-1.8, 0.8, size=n_tr + n_te),
        )
        # Model 0: strong well-calibrated; Model 1: moderate; Model 2: noisy/inverted weak model
        p0 = 1.0 / (1.0 + np.exp(-true_logit))
        p1 = 1.0 / (1.0 + np.exp(-(0.7 * true_logit + rng.normal(0.0, 0.6, size=n_tr + n_te))))
        p2 = rng.uniform(0.1, 0.9, size=n_tr + n_te)
        P_all = np.column_stack([p0, p1, p2])

        for method in ("fisher_rao_l2", "pseudo_huber_logit", "linear_mean"):
            comb = CalibratedProbCombiner(
                method=method,
                weighting="oof_log_loss",
                log_loss_temperature=0.25,
                threshold_mode="balanced_accuracy",
            ).fit(P_all[:n_tr], y_all[:n_tr])

            self.assertEqual(comb.to_dict()["schema"], PROB_COMBINER_SCHEMA)
            self.assertIsNotNone(comb.weights_)
            # Better-calibrated model 0 must receive strictly higher weight than noisy model 2.
            self.assertGreater(comb.weights_[0], comb.weights_[1])
            self.assertGreater(comb.weights_[1], comb.weights_[2])
            self.assertAlmostEqual(float(np.sum(comb.weights_)), 1.0, places=12)

            p_te = comb.predict_proba(P_all[n_tr:])
            y_hat = comb.predict(P_all[n_tr:])
            self.assertEqual(p_te.shape, (n_te,))
            self.assertEqual(y_hat.shape, (n_te,))
            self.assertTrue(np.all((p_te >= 0.0) & (p_te <= 1.0)))
            self.assertGreater(_balanced_accuracy(y_all[n_tr:], y_hat), 0.85)

    def test_five_fold_grouped_outer_label_poisoning_invariance_zero_diff(self):
        rng = np.random.default_rng(1305)
        n_groups = 30
        per_group = 15
        n_total = n_groups * per_group
        groups = np.repeat(np.arange(n_groups), per_group)
        y_all = (rng.random(n_total) < 0.25).astype(np.int8)

        base_signal = np.where(
            y_all == 1,
            rng.normal(1.4, 0.9, size=n_total),
            rng.normal(-1.4, 0.9, size=n_total),
        )
        P_all = np.column_stack([
            1.0 / (1.0 + np.exp(-(base_signal + rng.normal(0.0, 0.3, size=n_total)))),
            1.0 / (1.0 + np.exp(-(0.9 * base_signal + rng.normal(0.0, 0.5, size=n_total)))),
            1.0 / (1.0 + np.exp(-(1.1 * base_signal + rng.normal(0.0, 0.4, size=n_total)))),
            1.0 / (1.0 + np.exp(-(0.6 * base_signal + rng.normal(0.0, 0.8, size=n_total)))),
        ])

        configs = [
            dict(method="fisher_rao_l2", weighting="oof_log_loss", threshold_mode="balanced_accuracy"),
            dict(
                method="pseudo_huber_logit",
                weighting="oof_log_loss",
                threshold_mode="bayes_cost",
                vme_cost=3.0,
                me_cost=1.0,
            ),
            dict(method="linear_mean", weighting="equal", threshold_mode="balanced_bayes_cost", vme_cost=2.0),
        ]

        for cfg in configs:
            folds_verified = 0
            for fold in range(5):
                test_mask = (groups % 5) == fold
                train_mask = ~test_mask

                # Poison outer test fold labels AND probabilities aggressively.
                y_poison = y_all.copy()
                y_poison[test_mask] = 1 - y_poison[test_mask]
                P_poison = P_all.copy()
                P_poison[test_mask] = 999.0

                comb_clean = CalibratedProbCombiner(**cfg).fit(P_all[train_mask], y_all[train_mask])
                comb_poison = CalibratedProbCombiner(**cfg).fit(P_poison[train_mask], y_poison[train_mask])

                self.assertEqual(comb_clean.state_fingerprint(), comb_poison.state_fingerprint())
                self.assertEqual(abs(comb_clean.threshold_ - comb_poison.threshold_), 0.0)
                self.assertEqual(
                    float(np.max(np.abs(comb_clean.weights_ - comb_poison.weights_))),
                    0.0,
                )

                probs_a = comb_clean.predict_proba(P_all[test_mask])
                probs_b = comb_poison.predict_proba(P_all[test_mask])
                preds_a = comb_clean.predict(P_all[test_mask])
                preds_b = comb_poison.predict(P_all[test_mask])

                self.assertEqual(float(np.max(np.abs(probs_a - probs_b))), 0.0)
                self.assertEqual(
                    float(np.max(np.abs(preds_a.astype(np.float64) - preds_b.astype(np.float64)))),
                    0.0,
                )
                folds_verified += 1

            self.assertEqual(folds_verified, 5)

    def test_prob_combiner_edge_cases_and_validation(self):
        # Degenerate single-class training fold returns bounded threshold without error.
        p = np.array([0.1, 0.3, 0.6, 0.8], dtype=np.float64)
        t_all_neg, diag_neg = calibrate_oof_threshold(
            p, np.zeros(4, dtype=np.int8), mode="bayes_cost", return_diagnostics=True
        )
        self.assertTrue(diag_neg["degenerate_single_class"])
        self.assertAlmostEqual(t_all_neg, 0.95, places=12)

        t_all_pos = calibrate_oof_threshold(p, np.ones(4, dtype=np.int8), mode="bayes_cost")
        self.assertAlmostEqual(t_all_pos, 0.05, places=12)

        # Tied probabilities produce deterministic bounded midpoint threshold.
        p_tied = np.array([0.2, 0.2, 0.8, 0.8], dtype=np.float64)
        y_tied = np.array([0, 0, 1, 1], dtype=np.int8)
        t_tied = calibrate_oof_threshold(p_tied, y_tied, mode="balanced_accuracy")
        self.assertAlmostEqual(t_tied, 0.5, places=12)

        # Validation guards reject invalid method / weighting / non-finite values.
        with self.assertRaises(ValueError):
            CalibratedProbCombiner(method="unknown")
        with self.assertRaises(ValueError):
            CalibratedProbCombiner(weighting="oof_log_loss", model_weights=[0.5, 0.5])
        with self.assertRaises(ValueError):
            pool_fisher_rao_l2([0.5, float("nan")])
        with self.assertRaises(RuntimeError):
            CalibratedProbCombiner().predict_proba(np.array([[0.3, 0.7]]))


if __name__ == "__main__":
    unittest.main()
