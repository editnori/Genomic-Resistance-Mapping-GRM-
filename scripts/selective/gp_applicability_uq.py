"""Wave 12B Track 3 (`B11`): Strictly fold-isolated Multi-Kernel Gaussian Process
Applicability-Domain Uncertainty Flag (`sigma_GP(x)`).

CRITICAL ARCHITECTURAL CONTRACT (Wave 12A NO-GO Guard)
======================================================
`sigma_GP(x)` is STRICTLY an applicability-domain uncertainty quantification (UQ)
and clinical triage flag (`in_domain` / `borderline` / `out_of_domain`).
It MUST NOT be used to divide, normalize, or rescale Mondrian conformal
nonconformity scores (verified NO-GO in Wave 12A due to coverage/call-rate
degradation). Attempting to opt into conformal nonconformity score rescaling
raises `ValueError` via `assert_no_conformal_score_rescaling()`.

Design & Leakage Guarantees
===========================
- Fits strictly on `X_train` (dense NumPy arrays or SciPy sparse CSR/CSC
  matrices), freezing the RBF median squared distance `med_sq_dist`, kernel
  Gram Cholesky factors, and leave-one-out `sigma_GP` triage quantile
  thresholds inside each training fold.
- Combines three normalized kernels via convex weights:
  1. Linear/cosine normalized kernel:
     `K_lin(x, x') = <x, x'> / (||x|| ||x'|| + eps)`
  2. Tanimoto/Jaccard kernel:
     `K_tan(x, x') = <x, x'> / (||x||^2 + ||x'||^2 - <x, x'> + eps)`
  3. RBF kernel with median heuristic fit strictly on `X_train`:
     `K_rbf(x, x') = exp(-||x - x'||^2 / (2 * med_sq_dist))`
- Exact Cholesky posterior standard deviation for `n_train <= max_exact_n`
  (default `2000`):
  `sigma_GP(x_test) = sqrt(max(k(x, x) - v^T v, 0.0))`, `L v = k(X_train, x_test)`.
- Automatic deterministic seed-fixed Nystrom / FITC inducing approximation when
  `n_train > max_exact_n` so memory and wall time stay strictly bounded while
  using all training points.
- Zero-ID hygiene: never stores or emits sample, record, or accession IDs.
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

import numpy as np

try:
    from scipy import linalg as sp_linalg
except ImportError:
    sp_linalg = None

try:
    from scipy import sparse as sp_sparse
except ImportError:
    sp_sparse = None

try:
    from scipy import stats as sp_stats
except ImportError:
    sp_stats = None

GP_UQ_SCHEMA = "grm-gp-applicability-uq-v1"
GP_UQ_ROLE = "applicability_domain_triage_only"
ALLOW_CONFORMAL_NONCONFORMITY_RESCALING = False

KERNEL_NAMES: Tuple[str, str, str] = ("linear", "tanimoto", "rbf")
DEFAULT_KERNEL_WEIGHTS: Dict[str, float] = {
    "linear": 1.0 / 3.0,
    "tanimoto": 1.0 / 3.0,
    "rbf": 1.0 / 3.0,
}
DEFAULT_MAX_EXACT_N = 2000
DEFAULT_NOISE_VAR = 1e-2
DEFAULT_EPS = 1e-12
DEFAULT_BORDERLINE_QUANTILE = 0.80
DEFAULT_OOD_QUANTILE = 0.95
_JITTER_SCHEDULE: Tuple[float, ...] = (0.0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1.0)
_NYSTROM_BASE_NUGGET = 1e-6

MatrixLike = Any


def _is_sparse_matrix(X: Any) -> bool:
    """Return True for SciPy sparse matrices/arrays or duck-typed sparse CSR/CSC objects."""
    if sp_sparse is not None and sp_sparse.issparse(X):
        return True
    return (
        not isinstance(X, np.ndarray)
        and hasattr(X, "tocsr")
        and hasattr(X, "toarray")
        and hasattr(X, "multiply")
        and hasattr(X, "data")
    )


def _solve_lower_triangular(L: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Solve `L X = B` for lower-triangular `L` using SciPy if available, else NumPy."""
    if sp_linalg is not None:
        return sp_linalg.solve_triangular(L, B, lower=True, check_finite=False)
    return np.linalg.solve(L, B)


def _average_ranks(x: np.ndarray) -> np.ndarray:
    """Compute exact 1-based average ranks (midranks for ties) in pure NumPy."""
    n = x.size
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and xs[j] == xs[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def _betacf(a: float, b: float, x: float) -> float:
    """Evaluate continued fraction for regularized incomplete beta via Lentz's method."""
    max_iter = 200
    eps = 3.0e-12
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _betainc(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function `I_x(a, b)` in pure Python math."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _spearman_rho_and_pvalue(x: np.ndarray, y: np.ndarray) -> Tuple[float, float]:
    """Compute Spearman rank correlation and two-sided p-value with pure-NumPy fallback."""
    if sp_stats is not None:
        res = sp_stats.spearmanr(x, y)
        return float(res.statistic), float(res.pvalue)
    n = int(x.size)
    rx = _average_ranks(x)
    ry = _average_ranks(y)
    dx = rx - float(np.mean(rx))
    dy = ry - float(np.mean(ry))
    denom = float(math.sqrt(float(np.dot(dx, dx)) * float(np.dot(dy, dy))))
    if denom <= 0.0:
        return 0.0, 1.0
    rho = float(np.clip(float(np.dot(dx, dy)) / denom, -1.0, 1.0))
    if abs(rho) >= 1.0:
        return rho, 0.0
    if n <= 2:
        return rho, 1.0
    df = float(n - 2)
    t_sq = (rho * rho * df) / max(1.0 - rho * rho, 1e-300)
    pval = float(np.clip(_betainc(0.5 * df, 0.5, df / (df + t_sq)), 0.0, 1.0))
    return rho, pval


def assert_no_conformal_score_rescaling(*, allow_conformal_rescaling: bool = False) -> None:
    """Enforce the Wave 12A architectural guard prohibiting `sigma_GP` conformal rescaling.

    `sigma_GP(x)` may only be used as an applicability-domain UQ / triage flag.
    """
    if allow_conformal_rescaling:
        raise ValueError(
            "Conformal nonconformity score rescaling with sigma_GP(x) is forbidden "
            "(verified NO-GO in Wave 12A). Use sigma_GP(x) strictly as an "
            "applicability-domain UQ / triage flag alongside unrescaled Mondrian conformal sets."
        )


def _normalize_kernel_weights(
    kernel_weights: Optional[Union[Mapping[str, float], Sequence[float]]],
) -> Dict[str, float]:
    """Validate and normalize convex kernel weights over `(linear, tanimoto, rbf)`."""
    if kernel_weights is None:
        return dict(DEFAULT_KERNEL_WEIGHTS)

    if isinstance(kernel_weights, Mapping):
        unknown = set(kernel_weights.keys()) - set(KERNEL_NAMES)
        if unknown:
            raise ValueError(
                f"Unknown kernel weight keys {sorted(unknown)}; expected subset of {list(KERNEL_NAMES)}"
            )
        raw = {name: float(kernel_weights.get(name, 0.0)) for name in KERNEL_NAMES}
    else:
        arr = np.asarray(list(kernel_weights), dtype=np.float64)
        if arr.ndim != 1 or arr.size != len(KERNEL_NAMES):
            raise ValueError(
                f"Sequence kernel_weights must have length {len(KERNEL_NAMES)} "
                f"for {KERNEL_NAMES}, got shape {arr.shape}"
            )
        raw = {name: float(val) for name, val in zip(KERNEL_NAMES, arr)}

    for name, val in raw.items():
        if not math.isfinite(val) or val < 0.0:
            raise ValueError(f"Kernel weight for {name!r} must be finite and >= 0, got {val}")

    total = sum(raw.values())
    if not math.isfinite(total) or total <= 0.0:
        raise ValueError(f"Kernel weights must have strictly positive sum, got {raw}")

    return {name: val / total for name, val in raw.items()}


def _validate_feature_matrix(
    X: MatrixLike,
    *,
    expected_n_features: Optional[int] = None,
    name: str = "X",
) -> MatrixLike:
    """Validate dense or sparse 2D feature matrix and return float64 representation."""
    if _is_sparse_matrix(X):
        if X.ndim != 2:
            raise ValueError(f"{name} must be 2D, got ndim={X.ndim}")
        mat = X.tocsr().astype(np.float64, copy=False)
        if mat.shape[0] < 1 or mat.shape[1] < 1:
            raise ValueError(f"{name} must be non-empty 2D matrix, got shape {mat.shape}")
        if mat.data.size > 0 and not np.all(np.isfinite(mat.data)):
            raise ValueError(f"{name} contains non-finite values")
    else:
        mat = np.asarray(X, dtype=np.float64)
        if mat.ndim != 2:
            raise ValueError(f"{name} must be 2D, got shape {mat.shape}")
        if mat.shape[0] < 1 or mat.shape[1] < 1:
            raise ValueError(f"{name} must be non-empty 2D matrix, got shape {mat.shape}")
        if not np.all(np.isfinite(mat)):
            raise ValueError(f"{name} contains non-finite values")

    if expected_n_features is not None and mat.shape[1] != expected_n_features:
        raise ValueError(
            f"{name} has {mat.shape[1]} features, expected {expected_n_features}"
        )
    return mat


def _row_sq_norms(X: MatrixLike) -> np.ndarray:
    """Compute squared L2 norm per row identically for dense and sparse matrices."""
    if _is_sparse_matrix(X):
        sq = np.asarray(X.multiply(X).sum(axis=1), dtype=np.float64).ravel()
    else:
        sq = np.sum(X * X, axis=1, dtype=np.float64)
    return np.maximum(sq, 0.0)


def _dot_matrix(
    X: MatrixLike,
    Y: MatrixLike,
) -> np.ndarray:
    """Compute dense float64 inner-product matrix `X @ Y.T` for dense/sparse combinations."""
    x_sp = _is_sparse_matrix(X)
    y_sp = _is_sparse_matrix(Y)
    if x_sp and y_sp:
        prod = X @ Y.T
        return np.asarray(prod.toarray() if hasattr(prod, "toarray") else prod, dtype=np.float64)
    if x_sp and not y_sp:
        return np.asarray(X @ Y.T, dtype=np.float64)
    if not x_sp and y_sp:
        return np.asarray((Y @ X.T).T, dtype=np.float64)
    return np.asarray(X @ Y.T, dtype=np.float64)


def _cholesky_with_jitter(
    gram: np.ndarray,
    *,
    base_diag_add: float = 0.0,
) -> Tuple[np.ndarray, float]:
    """Compute lower Cholesky factor of symmetric matrix with automatic jitter escalation."""
    n = gram.shape[0]
    sym = 0.5 * (gram + gram.T)
    diag_idx = np.arange(n)
    chol_errors: Tuple[type[BaseException], ...] = (
        (np.linalg.LinAlgError, sp_linalg.LinAlgError)
        if sp_linalg is not None
        else (np.linalg.LinAlgError,)
    )

    last_err: Optional[Exception] = None
    for jitter in _JITTER_SCHEDULE:
        work = sym.copy()
        work[diag_idx, diag_idx] += float(base_diag_add) + float(jitter)
        try:
            if sp_linalg is not None:
                L = sp_linalg.cholesky(work, lower=True, check_finite=False)
            else:
                L = np.linalg.cholesky(work)
            return L, float(jitter)
        except chol_errors as exc:
            last_err = exc
            continue

    raise np.linalg.LinAlgError(
        f"Multi-kernel Gram matrix failed Cholesky decomposition after jitter escalation: {last_err}"
    )


def summarize_uq_stratification(
    sigma_gp: np.ndarray,
    errors: np.ndarray,
) -> Dict[str, Any]:
    """Evaluate applicability-domain stratification of `sigma_GP(x)` against observed errors.

    Partitions samples deterministically by `sigma_GP(x)` into four quartiles
    (`q1` lowest uncertainty to `q4` highest uncertainty) and returns aggregate,
    zero-ID stratification diagnostics (`q4_q1_ratio`, quartile error rates,
    and Spearman rank correlation).
    """
    sig = np.asarray(sigma_gp, dtype=np.float64).ravel()
    err = np.asarray(errors, dtype=np.float64).ravel()
    if sig.size == 0 or sig.size != err.size:
        raise ValueError(
            f"sigma_gp and errors must be non-empty and equal length, got {sig.size} vs {err.size}"
        )
    if not (np.all(np.isfinite(sig)) and np.all(np.isfinite(err))):
        raise ValueError("sigma_gp and errors must contain only finite values")

    n = int(sig.size)
    order = np.argsort(sig, kind="mergesort")
    splits = np.array_split(order, 4)

    quartile_error_rates: Dict[str, float] = {}
    quartile_counts: Dict[str, int] = {}
    quartile_mean_sigma: Dict[str, float] = {}
    for q_idx, idxs in enumerate(splits, start=1):
        key = f"q{q_idx}"
        quartile_counts[key] = int(idxs.size)
        if idxs.size > 0:
            quartile_error_rates[key] = float(np.mean(err[idxs]))
            quartile_mean_sigma[key] = float(np.mean(sig[idxs]))
        else:
            quartile_error_rates[key] = float("nan")
            quartile_mean_sigma[key] = float("nan")

    q1_err = quartile_error_rates["q1"]
    q4_err = quartile_error_rates["q4"]
    if math.isnan(q1_err) or math.isnan(q4_err):
        q4_q1_ratio = float("nan")
        q4_minus_q1 = float("nan")
    else:
        q4_minus_q1 = float(q4_err - q1_err)
        if q1_err == 0.0:
            q4_q1_ratio = 1.0 if q4_err == 0.0 else float("inf")
        else:
            q4_q1_ratio = float(q4_err / q1_err)

    if n < 2 or float(np.std(sig)) == 0.0 or float(np.std(err)) == 0.0:
        spearman_rho = 0.0
        spearman_pvalue = 1.0
    else:
        rho, pval = _spearman_rho_and_pvalue(sig, err)
        spearman_rho = 0.0 if not math.isfinite(rho) else rho
        spearman_pvalue = 1.0 if not math.isfinite(pval) else pval

    return {
        "schema": GP_UQ_SCHEMA,
        "uq_role": GP_UQ_ROLE,
        "conformal_rescaling_allowed": ALLOW_CONFORMAL_NONCONFORMITY_RESCALING,
        "n": n,
        "mean_error": float(np.mean(err)),
        "mean_sigma_gp": float(np.mean(sig)),
        "quartile_error_rates": quartile_error_rates,
        "quartile_counts": quartile_counts,
        "quartile_mean_sigma": quartile_mean_sigma,
        "q1_error_rate": q1_err,
        "q4_error_rate": q4_err,
        "q4_q1_ratio": q4_q1_ratio,
        "q4_minus_q1": q4_minus_q1,
        "spearman_rho": spearman_rho,
        "spearman_pvalue": spearman_pvalue,
    }


class MultiKernelGPApplicabilityUQ:
    """Strictly fold-isolated multi-kernel GP applicability-domain UQ estimator.

    Computes posterior standard deviation `sigma_GP(x)` over a convex combination
    of normalized linear/cosine, Tanimoto/Jaccard, and median-heuristic RBF
    kernels, plus applicability-domain triage flags (`in_domain`, `borderline`,
    `out_of_domain`) calibrated strictly from training leave-one-out `sigma_GP`
    quantiles.

    Architectural Guard
    -------------------
    `sigma_GP(x)` is ONLY an applicability-domain UQ / triage flag and MUST NOT
    be used to divide or rescale Mondrian conformal nonconformity scores
    (verified NO-GO in Wave 12A).
    """

    def __init__(
        self,
        *,
        kernel_weights: Optional[Union[Mapping[str, float], Sequence[float]]] = None,
        noise_var: float = DEFAULT_NOISE_VAR,
        max_exact_n: int = DEFAULT_MAX_EXACT_N,
        random_state: int = 42,
        eps: float = DEFAULT_EPS,
        borderline_quantile: float = DEFAULT_BORDERLINE_QUANTILE,
        ood_quantile: float = DEFAULT_OOD_QUANTILE,
        batch_size: int = 1024,
        allow_conformal_rescaling: bool = False,
    ) -> None:
        assert_no_conformal_score_rescaling(allow_conformal_rescaling=allow_conformal_rescaling)

        self.kernel_weights_: Dict[str, float] = _normalize_kernel_weights(kernel_weights)
        if not math.isfinite(noise_var) or float(noise_var) <= 0.0:
            raise ValueError(f"noise_var must be finite and > 0, got {noise_var}")
        if int(max_exact_n) < 2:
            raise ValueError(f"max_exact_n must be >= 2, got {max_exact_n}")
        if not math.isfinite(eps) or float(eps) <= 0.0:
            raise ValueError(f"eps must be finite and > 0, got {eps}")
        if not (0.0 < float(borderline_quantile) < float(ood_quantile) < 1.0):
            raise ValueError(
                "Quantiles must satisfy 0 < borderline_quantile < ood_quantile < 1, "
                f"got ({borderline_quantile}, {ood_quantile})"
            )
        if int(batch_size) < 1:
            raise ValueError(f"batch_size must be >= 1, got {batch_size}")

        self.noise_var: float = float(noise_var)
        self.max_exact_n: int = int(max_exact_n)
        self.random_state: int = int(random_state)
        self.eps: float = float(eps)
        self.borderline_quantile: float = float(borderline_quantile)
        self.ood_quantile: float = float(ood_quantile)
        self.batch_size: int = int(batch_size)

        # Fitted state (populated strictly from X_train during fit)
        self.fitted_: bool = False
        self.n_train_: int = 0
        self.n_features_: int = 0
        self.n_inducing_: int = 0
        self.approximation_mode_: str = "exact"
        self.rbf_med_sq_dist_: float = 1.0
        self.jitter_used_: float = 0.0
        self.borderline_threshold_: float = 0.0
        self.ood_threshold_: float = 0.0
        self.train_loo_sigma_: Optional[np.ndarray] = None
        self.train_loo_sigma_summary_: Dict[str, float] = {}

        self._X_ref: Optional[MatrixLike] = None
        self._ref_sq_norms: Optional[np.ndarray] = None
        self._L_exact: Optional[np.ndarray] = None
        self._L_m: Optional[np.ndarray] = None
        self._L_b: Optional[np.ndarray] = None

    def _compute_kernel_diag(self, sq_norms: np.ndarray) -> np.ndarray:
        """Compute combined self-kernel diagonal `k(x, x)` from row squared norms."""
        w_lin = self.kernel_weights_["linear"]
        w_tan = self.kernel_weights_["tanimoto"]
        w_rbf = self.kernel_weights_["rbf"]

        diag = np.zeros(sq_norms.shape[0], dtype=np.float64)
        if w_lin > 0.0:
            diag += w_lin * (sq_norms / (sq_norms + self.eps))
        if w_tan > 0.0:
            diag += w_tan * (sq_norms / (sq_norms + self.eps))
        if w_rbf > 0.0:
            diag += w_rbf
        return diag

    def _compute_kernel_matrix(
        self,
        X: MatrixLike,
        Y: MatrixLike,
        *,
        sq_x: Optional[np.ndarray] = None,
        sq_y: Optional[np.ndarray] = None,
        med_sq_dist: Optional[float] = None,
    ) -> np.ndarray:
        """Compute convex multi-kernel matrix `K(X, Y)` identically for dense and sparse inputs."""
        sx = _row_sq_norms(X) if sq_x is None else sq_x
        sy = _row_sq_norms(Y) if sq_y is None else sq_y
        dot = _dot_matrix(X, Y)

        w_lin = self.kernel_weights_["linear"]
        w_tan = self.kernel_weights_["tanimoto"]
        w_rbf = self.kernel_weights_["rbf"]

        K = np.zeros(dot.shape, dtype=np.float64)

        if w_lin > 0.0:
            nx = np.sqrt(sx)
            ny = np.sqrt(sy)
            K += w_lin * (dot / (nx[:, None] * ny[None, :] + self.eps))

        if w_tan > 0.0:
            denom = np.maximum(sx[:, None] + sy[None, :] - dot, 0.0) + self.eps
            K += w_tan * (dot / denom)

        if w_rbf > 0.0:
            scale = self.rbf_med_sq_dist_ if med_sq_dist is None else float(med_sq_dist)
            sq_dist = np.maximum(sx[:, None] + sy[None, :] - 2.0 * dot, 0.0)
            K += w_rbf * np.exp(-sq_dist / (2.0 * scale))

        return K

    def _estimate_rbf_med_sq_dist(
        self,
        X_ref: MatrixLike,
        sq_ref: np.ndarray,
    ) -> float:
        """Compute pairwise median squared distance strictly on `X_ref` (subset of `X_train`)."""
        m = X_ref.shape[0]
        if m < 2:
            return 1.0
        dot = _dot_matrix(X_ref, X_ref)
        sq_dist = np.maximum(sq_ref[:, None] + sq_ref[None, :] - 2.0 * dot, 0.0)
        triu = sq_dist[np.triu_indices(m, k=1)]
        pos = triu[triu > 0.0]
        if pos.size == 0:
            return 1.0
        return float(max(float(np.median(pos)), self.eps))

    def fit(self, X_train: MatrixLike) -> "MultiKernelGPApplicabilityUQ":
        """Fit multi-kernel GP and training LOO applicability triage thresholds strictly on `X_train`."""
        X_mat = _validate_feature_matrix(X_train, name="X_train")
        n_train, n_features = X_mat.shape

        self.n_train_ = int(n_train)
        self.n_features_ = int(n_features)
        self._L_exact = None
        self._L_m = None
        self._L_b = None

        if n_train <= self.max_exact_n:
            self.approximation_mode_ = "exact"
            self.n_inducing_ = int(n_train)
            X_ref = X_mat.copy()
            sq_ref = _row_sq_norms(X_ref)
            self.rbf_med_sq_dist_ = self._estimate_rbf_med_sq_dist(X_ref, sq_ref)

            K_train = self._compute_kernel_matrix(
                X_ref,
                X_ref,
                sq_x=sq_ref,
                sq_y=sq_ref,
                med_sq_dist=self.rbf_med_sq_dist_,
            )
            L, jitter = _cholesky_with_jitter(K_train, base_diag_add=self.noise_var)
            self._X_ref = X_ref
            self._ref_sq_norms = sq_ref
            self._L_exact = L
            self.jitter_used_ = float(jitter)

            # Exact GP leave-one-out latent predictive standard deviation on X_train:
            # var_LOO(x_i) = 1 / (C^{-1})_{ii} - (noise_var + jitter).
            L_inv = _solve_lower_triangular(L, np.eye(n_train, dtype=np.float64))
            diag_c_inv = np.sum(L_inv * L_inv, axis=0)
            eff_noise = self.noise_var + float(jitter)
            loo_var = np.maximum(1.0 / np.maximum(diag_c_inv, 1e-30) - eff_noise, 0.0)
            loo_sigma = np.sqrt(loo_var)
        else:
            self.approximation_mode_ = "nystrom_fitc"
            m = int(self.max_exact_n)
            self.n_inducing_ = m
            rng = np.random.default_rng(self.random_state)
            inducing_idx = np.sort(rng.choice(n_train, size=m, replace=False))
            X_u = X_mat[inducing_idx].copy()
            sq_u = _row_sq_norms(X_u)
            self.rbf_med_sq_dist_ = self._estimate_rbf_med_sq_dist(X_u, sq_u)

            K_mm = self._compute_kernel_matrix(
                X_u,
                X_u,
                sq_x=sq_u,
                sq_y=sq_u,
                med_sq_dist=self.rbf_med_sq_dist_,
            )
            L_m, jitter_m = _cholesky_with_jitter(K_mm, base_diag_add=_NYSTROM_BASE_NUGGET)

            # Chunked FITC accumulation: B = I_m + A diag(1 / lambda) A^T
            B = np.eye(m, dtype=np.float64)
            for start in range(0, n_train, self.batch_size):
                end = min(start + self.batch_size, n_train)
                X_c = X_mat[start:end]
                sq_c = _row_sq_norms(X_c)
                K_mc = self._compute_kernel_matrix(
                    X_u,
                    X_c,
                    sq_x=sq_u,
                    sq_y=sq_c,
                    med_sq_dist=self.rbf_med_sq_dist_,
                )
                A_c = _solve_lower_triangular(L_m, K_mc)
                k_cc = self._compute_kernel_diag(sq_c)
                q_diag = np.sum(A_c * A_c, axis=0)
                lam_c = self.noise_var + np.maximum(k_cc - q_diag, 0.0)
                A_scaled = A_c / np.sqrt(lam_c)[None, :]
                B += A_scaled @ A_scaled.T

            L_b, jitter_b = _cholesky_with_jitter(B, base_diag_add=0.0)
            self._X_ref = X_u
            self._ref_sq_norms = sq_u
            self._L_m = L_m
            self._L_b = L_b
            self.jitter_used_ = float(_NYSTROM_BASE_NUGGET + jitter_m + jitter_b)

            # Chunked FITC leave-one-out latent sigma_GP on X_train:
            # (C_approx^{-1})_{ii} = (1 / lam_i) * (1 - ||L_b^{-1} a_i||^2 / lam_i).
            loo_sigma = np.empty(n_train, dtype=np.float64)
            for start in range(0, n_train, self.batch_size):
                end = min(start + self.batch_size, n_train)
                X_c = X_mat[start:end]
                sq_c = _row_sq_norms(X_c)
                K_mc = self._compute_kernel_matrix(
                    X_u,
                    X_c,
                    sq_x=sq_u,
                    sq_y=sq_c,
                    med_sq_dist=self.rbf_med_sq_dist_,
                )
                A_c = _solve_lower_triangular(L_m, K_mc)
                k_cc = self._compute_kernel_diag(sq_c)
                q_diag = np.sum(A_c * A_c, axis=0)
                lam_c = self.noise_var + np.maximum(k_cc - q_diag, 0.0)
                W_c = _solve_lower_triangular(L_b, A_c)
                w_sq = np.sum(W_c * W_c, axis=0)
                diag_c_inv = (1.0 / lam_c) * np.maximum(1.0 - w_sq / lam_c, 1e-12)
                loo_var_c = np.maximum(1.0 / diag_c_inv - self.noise_var, 0.0)
                loo_sigma[start:end] = np.sqrt(loo_var_c)

        self.train_loo_sigma_ = loo_sigma
        self.borderline_threshold_ = float(np.quantile(loo_sigma, self.borderline_quantile))
        self.ood_threshold_ = float(np.quantile(loo_sigma, self.ood_quantile))
        self.train_loo_sigma_summary_ = {
            "min": float(np.min(loo_sigma)),
            "q25": float(np.quantile(loo_sigma, 0.25)),
            "median": float(np.quantile(loo_sigma, 0.50)),
            "q75": float(np.quantile(loo_sigma, 0.75)),
            "borderline_threshold": self.borderline_threshold_,
            "ood_threshold": self.ood_threshold_,
            "max": float(np.max(loo_sigma)),
            "mean": float(np.mean(loo_sigma)),
            "std": float(np.std(loo_sigma)),
        }
        self.fitted_ = True
        return self

    def _check_fitted(self) -> None:
        if not self.fitted_ or self._X_ref is None or self._ref_sq_norms is None:
            raise RuntimeError("MultiKernelGPApplicabilityUQ must be fitted before prediction.")

    def predict_sigma(self, X_test: MatrixLike) -> np.ndarray:
        """Predict GP applicability-domain posterior standard deviation `sigma_GP(x_test)`."""
        self._check_fitted()
        X_mat = _validate_feature_matrix(
            X_test,
            expected_n_features=self.n_features_,
            name="X_test",
        )
        n_test = X_mat.shape[0]
        sigma_out = np.empty(n_test, dtype=np.float64)

        for start in range(0, n_test, self.batch_size):
            end = min(start + self.batch_size, n_test)
            X_b = X_mat[start:end]
            sq_b = _row_sq_norms(X_b)
            K_cross = self._compute_kernel_matrix(
                self._X_ref,
                X_b,
                sq_x=self._ref_sq_norms,
                sq_y=sq_b,
                med_sq_dist=self.rbf_med_sq_dist_,
            )
            k_self = self._compute_kernel_diag(sq_b)

            if self.approximation_mode_ == "exact":
                assert self._L_exact is not None
                V = _solve_lower_triangular(self._L_exact, K_cross)
                var_b = np.maximum(k_self - np.sum(V * V, axis=0), 0.0)
            else:
                assert self._L_m is not None and self._L_b is not None
                V = _solve_lower_triangular(self._L_m, K_cross)
                W = _solve_lower_triangular(self._L_b, V)
                var_b = np.maximum(
                    k_self - np.sum(V * V, axis=0) + np.sum(W * W, axis=0),
                    0.0,
                )

            sigma_out[start:end] = np.sqrt(var_b)

        return sigma_out

    def classify_tier(self, sigma_gp: np.ndarray) -> np.ndarray:
        """Map `sigma_GP(x)` values to applicability-domain tiers using frozen training quantiles."""
        self._check_fitted()
        sig = np.asarray(sigma_gp, dtype=np.float64).ravel()
        if not np.all(np.isfinite(sig)):
            raise ValueError("sigma_gp must contain only finite values")
        return np.where(
            sig > self.ood_threshold_,
            "out_of_domain",
            np.where(sig > self.borderline_threshold_, "borderline", "in_domain"),
        )

    def predict_triage(self, X_test: MatrixLike) -> Dict[str, Any]:
        """Return zero-ID applicability-domain `sigma_GP`, triage tiers, and aggregate counts."""
        sigma_gp = self.predict_sigma(X_test)
        tier = self.classify_tier(sigma_gp)
        n = int(sigma_gp.size)
        tier_counts = {
            "in_domain": int(np.sum(tier == "in_domain")),
            "borderline": int(np.sum(tier == "borderline")),
            "out_of_domain": int(np.sum(tier == "out_of_domain")),
        }
        tier_rates = {k: float(v) / float(n) for k, v in tier_counts.items()}
        return {
            "schema": GP_UQ_SCHEMA,
            "uq_role": GP_UQ_ROLE,
            "conformal_rescaling_allowed": ALLOW_CONFORMAL_NONCONFORMITY_RESCALING,
            "approximation_mode": self.approximation_mode_,
            "sigma_gp": sigma_gp,
            "tier": tier,
            "borderline_threshold": self.borderline_threshold_,
            "ood_threshold": self.ood_threshold_,
            "tier_counts": tier_counts,
            "tier_rates": tier_rates,
            "predictor_fingerprint": self.state_fingerprint(),
        }

    def state_fingerprint(self) -> str:
        """Deterministic SHA-256 fingerprint of fitted training-fold state (zero IDs)."""
        self._check_fitted()
        payload = {
            "schema": GP_UQ_SCHEMA,
            "uq_role": GP_UQ_ROLE,
            "approximation_mode": self.approximation_mode_,
            "n_train": self.n_train_,
            "n_features": self.n_features_,
            "n_inducing": self.n_inducing_,
            "kernel_weights": self.kernel_weights_,
            "noise_var": round(self.noise_var, 12),
            "jitter_used": round(self.jitter_used_, 12),
            "rbf_med_sq_dist": round(self.rbf_med_sq_dist_, 12),
            "borderline_threshold": round(self.borderline_threshold_, 12),
            "ood_threshold": round(self.ood_threshold_, 12),
        }
        raw = json.dumps(payload, sort_keys=True).encode("utf-8")
        return hashlib.sha256(raw).hexdigest()

    def to_dict(self) -> Dict[str, Any]:
        """Serialize zero-ID metadata and fitted training-fold diagnostics."""
        self._check_fitted()
        return {
            "schema": GP_UQ_SCHEMA,
            "uq_role": GP_UQ_ROLE,
            "conformal_rescaling_allowed": ALLOW_CONFORMAL_NONCONFORMITY_RESCALING,
            "approximation_mode": self.approximation_mode_,
            "n_train": self.n_train_,
            "n_features": self.n_features_,
            "n_inducing": self.n_inducing_,
            "kernel_weights": dict(self.kernel_weights_),
            "noise_var": self.noise_var,
            "jitter_used": self.jitter_used_,
            "rbf_med_sq_dist": self.rbf_med_sq_dist_,
            "borderline_quantile": self.borderline_quantile,
            "ood_quantile": self.ood_quantile,
            "borderline_threshold": self.borderline_threshold_,
            "ood_threshold": self.ood_threshold_,
            "train_loo_sigma_summary": dict(self.train_loo_sigma_summary_),
            "predictor_fingerprint": self.state_fingerprint(),
        }
