#!/usr/bin/env python3
"""Wave 12B forward-noise clinical probability & multi-head MIC combiner utilities.

Zero-dependency (NumPy + Python stdlib `math` only; SciPy optional / not required)
module providing:
- `student_t4_cdf(z)`: exact closed-form CDF of Student-t (nu = 4), vectorized and
  overflow/cancellation-free for |z| -> inf.
- `forward_noise_prob_resistant(...)`: clinical probability
  `P(R | x) = 1 - F(((r_above_threshold + 0.5) - mu_latent) / eff_sigma)`
  across `{"normal", "logistic", "student_t4"}` strictly respecting the GRM
  `r_above + 0.5` dilution boundary.
- `calibrate_kernel_scale_oof(...)`: strictly fold-isolated 1D log-grid +
  golden-section minimizer of exact-row interval NLL
  `sum -log(F((y + 0.5 - mu)/s) - F((y - 0.5 - mu)/s))` for apples-to-apples
  Gaussian vs Logistic vs Student-t4 calibration.
- `combine_multihead_mic(...)`: fold-isolated multi-head combiner supporting
  `mean`, `median`, `inv_mae_weighted`, and `pseudo_huber_m_estimator`
  (alias `pseudo_huber_mean`).
"""

from __future__ import annotations

import math
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

import numpy as np

ArrayLike = Union[float, int, np.floating, np.ndarray, Sequence[float]]

SUPPORTED_KERNELS: Tuple[str, ...] = ("normal", "logistic", "student_t4")

# Unit-scale standard deviation SD(eps) for each standard zero-mean kernel:
# - Normal(0, 1):      SD = 1
# - Logistic(0, 1):    SD = pi / sqrt(3)
# - Student-t(nu = 4): SD = sqrt(nu / (nu - 2)) = sqrt(2)
KERNEL_UNIT_STD: Dict[str, float] = {
    "normal": 1.0,
    "logistic": math.pi / math.sqrt(3.0),
    "student_t4": math.sqrt(2.0),
}

DEFAULT_SIGMA_MIN: float = 0.25
DEFAULT_SIGMA_MAX: float = 4.0
DEFAULT_SIGMA_FALLBACK: float = 1.0

SUPPORTED_COMBINE_METHODS: Tuple[str, ...] = (
    "mean",
    "median",
    "inv_mae_weighted",
    "pseudo_huber_m_estimator",
    "pseudo_huber_mean",
)

_INV_SQRT2: float = 1.0 / math.sqrt(2.0)
_LOG_SQRT_2PI: float = 0.5 * math.log(2.0 * math.pi)
_STUDENT_T4_ASYMP_TAIL_CUTOFF: float = 1e150


def _validate_kernel(kernel: str) -> str:
    k = str(kernel).strip().lower()
    if k not in SUPPORTED_KERNELS:
        raise ValueError(
            f"Unsupported kernel {kernel!r}; expected one of {SUPPORTED_KERNELS}"
        )
    return k


def student_t4_cdf(z: ArrayLike) -> Union[float, np.ndarray]:
    """Exact closed-form CDF of Student-t with `nu = 4` degrees of freedom.

    Mathematically identical to:
        `u = z / sqrt(4.0 + z*z); F(z) = 0.5 + 0.25 * u * (3.0 - u*u)`

    Evaluated via the algebraically equivalent cancellation- and overflow-free
    factored form:
        `F(-|z|) = 0.25 * (1 - |u|)^2 * (2 + |u|)`
    with `1 - |u| = 4 / (hypot(2, |z|) * (hypot(2, |z|) + |z|))` and
    `F(+|z|) = 1 - F(-|z|)`, preserving full float64 precision in deep tails and
    returning exact limits `0.0` at `-inf`, `1.0` at `+inf`, and `nan` at `nan`.
    """
    is_scalar = np.ndim(z) == 0
    arr = np.asarray(z, dtype=np.float64)
    out = np.empty(arr.shape, dtype=np.float64)

    a = np.abs(arr)
    is_nan = np.isnan(arr)
    is_huge = (~is_nan) & (np.isinf(arr) | (a > _STUDENT_T4_ASYMP_TAIL_CUTOFF))
    is_mid = (~is_nan) & (~is_huge)

    if np.any(is_nan):
        out[is_nan] = np.nan
    if np.any(is_huge):
        out[is_huge] = np.where(arr[is_huge] >= 0.0, 1.0, 0.0)
    if np.any(is_mid):
        z_m = arr[is_mid]
        a_m = a[is_mid]
        h_m = np.hypot(2.0, a_m)
        one_minus_abs_u = 4.0 / (h_m * (h_m + a_m))
        two_plus_abs_u = 2.0 + (a_m / h_m)
        tail = 0.25 * (one_minus_abs_u * one_minus_abs_u) * two_plus_abs_u
        out[is_mid] = np.where(z_m >= 0.0, 1.0 - tail, tail)

    if is_scalar:
        return float(out.item())
    return out


def normal_cdf(z: ArrayLike) -> Union[float, np.ndarray]:
    """Exact standard normal CDF `Phi(z) = 0.5 * erfc(-z / sqrt(2))` without SciPy."""
    is_scalar = np.ndim(z) == 0
    if is_scalar:
        zv = float(z)
        if math.isnan(zv):
            return float("nan")
        return 0.5 * math.erfc(-zv * _INV_SQRT2)
    arr = np.asarray(z, dtype=np.float64)
    flat = arr.ravel()
    vals = [
        float("nan") if math.isnan(x) else 0.5 * math.erfc(-x * _INV_SQRT2)
        for x in flat.tolist()
    ]
    return np.asarray(vals, dtype=np.float64).reshape(arr.shape)


def logistic_cdf(z: ArrayLike) -> Union[float, np.ndarray]:
    """Overflow-free standard logistic CDF `1 / (1 + exp(-z))`."""
    is_scalar = np.ndim(z) == 0
    arr = np.asarray(z, dtype=np.float64)
    out = np.empty(arr.shape, dtype=np.float64)

    is_nan = np.isnan(arr)
    pos = (~is_nan) & (arr >= 0.0)
    neg = (~is_nan) & (arr < 0.0)

    if np.any(is_nan):
        out[is_nan] = np.nan
    if np.any(pos):
        with np.errstate(over="ignore", under="ignore"):
            out[pos] = 1.0 / (1.0 + np.exp(-arr[pos]))
    if np.any(neg):
        with np.errstate(over="ignore", under="ignore"):
            e = np.exp(arr[neg])
            out[neg] = e / (1.0 + e)

    if is_scalar:
        return float(out.item())
    return out


def kernel_cdf(z: ArrayLike, kernel: str = "student_t4") -> Union[float, np.ndarray]:
    """Evaluate the standardized CDF `F(z)` for `normal`, `logistic`, or `student_t4`."""
    k = _validate_kernel(kernel)
    if k == "student_t4":
        return student_t4_cdf(z)
    if k == "normal":
        return normal_cdf(z)
    return logistic_cdf(z)


def forward_noise_prob_resistant(
    mu_latent: ArrayLike,
    sigma_oof: ArrayLike,
    r_above_threshold: ArrayLike,
    kernel: str = "student_t4",
    scale_match_variance: bool = False,
) -> Union[float, np.ndarray]:
    """Forward-noise clinical probability of resistance `P(R | x)`.

    Computes:
        `P(R | x) = 1 - F(((r_above_threshold + 0.5) - mu_latent) / eff_sigma)`
                  `= F((mu_latent - (r_above_threshold + 0.5)) / eff_sigma)`
    strictly respecting GRM's centered `r_above_threshold + 0.5` log2 dilution
    boundary (where integer steps `<= r_above_threshold` are susceptible and
    steps `>= r_above_threshold + 1` are resistant).

    Parameters
    ----------
    mu_latent:
        Predicted unclamped latent log2 MIC(s).
    sigma_oof:
        Positive finite predictive noise scale (native kernel scale when
        `scale_match_variance=False`, or target residual standard deviation when
        `scale_match_variance=True`).
    r_above_threshold:
        Clinical breakpoint integer dilution threshold `r_above` (decision boundary
        at `r_above + 0.5`).
    kernel:
        One of `"normal"`, `"logistic"`, `"student_t4"` (default `"student_t4"`).
    scale_match_variance:
        When `True`, divides `sigma_oof` by `KERNEL_UNIT_STD[kernel]` (`1.0` for
        normal, `pi / sqrt(3)` for logistic, `sqrt(2)` for Student-t4) so every
        kernel yields identical predictive variance `sigma_oof ** 2`.
    """
    k = _validate_kernel(kernel)
    all_scalar = (
        np.ndim(mu_latent) == 0
        and np.ndim(sigma_oof) == 0
        and np.ndim(r_above_threshold) == 0
    )

    mu_arr = np.asarray(mu_latent, dtype=np.float64)
    sig_arr = np.asarray(sigma_oof, dtype=np.float64)
    bp_arr = np.asarray(r_above_threshold, dtype=np.float64)

    if np.any(~np.isfinite(sig_arr)) or np.any(sig_arr <= 0.0):
        raise ValueError(f"sigma_oof must be finite and strictly positive, got {sigma_oof!r}")

    eff_sigma = sig_arr / KERNEL_UNIT_STD[k] if scale_match_variance else sig_arr
    # Symmetry of all three kernels: 1 - F((boundary - mu) / eff_sigma) == F((mu - boundary) / eff_sigma).
    neg_z = (mu_arr - (bp_arr + 0.5)) / eff_sigma
    probs = kernel_cdf(neg_z, kernel=k)
    if all_scalar:
        return float(probs)
    return np.asarray(probs, dtype=np.float64)


def _softplus_arr(u: np.ndarray) -> np.ndarray:
    out = np.empty_like(u, dtype=np.float64)
    pos = u > 0.0
    out[pos] = u[pos] + np.log1p(np.exp(-u[pos]))
    out[~pos] = np.log1p(np.exp(u[~pos]))
    return out


def _normal_deep_left_tail_interval_nll(a: float, b: float) -> float:
    """Underflow-free `-log(Phi(b) - Phi(a))` for `a < b <= -25.0`.

    Factors out `exp(-0.5 * b^2) / sqrt(2*pi)` and integrates `exp(b*s - 0.5*s^2)`
    over `s in [0, min(b - a, 40 / |b|)]` via 16-panel composite Simpson quadrature.
    """
    width = min(b - a, 40.0 / abs(b))
    n_panels = 32  # even
    h = width / n_panels
    acc = 1.0  # f(0) = 1.0
    for j in range(1, n_panels):
        s = j * h
        w = 4.0 if (j % 2 == 1) else 2.0
        acc += w * math.exp(b * s - 0.5 * s * s)
    acc += math.exp(b * width - 0.5 * width * width)
    integral = acc * (h / 3.0)
    log_prob = -0.5 * b * b - _LOG_SQRT_2PI + math.log(max(integral, 1e-300))
    return max(0.0, -log_prob)


def _student_t4_deep_left_tail_interval_nll(a: float, b: float) -> float:
    """Cancellation-free `-log(F_t4(b) - F_t4(a))` for `a < b <= -1e4`.

    Uses `f_t4(t) = 12 / (4 + t^2)^(5/2)` factoring out `|b|^-5` for stable
    16-panel composite Simpson integration across `[a, b]`.
    """
    abs_b = abs(b)
    width = b - a
    n_panels = 32
    h = width / n_panels
    # Integrand scaled by |b|^5: ((b / t)^2 / (1 + 4/t^2))^(5/2) <= 1 on [a, b].
    def scaled_pdf(t: float) -> float:
        r = abs_b / abs(t)
        return math.pow((r * r) / (1.0 + 4.0 / (t * t)), 2.5)

    acc = scaled_pdf(a) + scaled_pdf(b)
    for j in range(1, n_panels):
        t = a + j * h
        w = 4.0 if (j % 2 == 1) else 2.0
        acc += w * scaled_pdf(t)
    integral_scaled = acc * (h / 3.0)
    log_prob = math.log(12.0) - 5.0 * math.log(abs_b) + math.log(max(integral_scaled, 1e-300))
    return max(0.0, -log_prob)


def exact_interval_nll(
    y_exact: ArrayLike,
    mu: ArrayLike,
    sigma: float,
    kernel: str = "student_t4",
) -> np.ndarray:
    """Exact-row interval NLL `-log(F((y + 0.5 - mu)/s) - F((y - 0.5 - mu)/s))`.

    Underflow- and overflow-free across all three kernels (`normal`, `logistic`,
    `student_t4`). For `kernel="logistic"`, matches `src/learn/gbt.rs::aft_interval_nll`
    to machine precision.
    """
    k = _validate_kernel(kernel)
    s = float(sigma)
    if not (math.isfinite(s) and s > 0.0):
        raise ValueError(f"sigma must be finite and strictly positive, got {sigma!r}")

    y_arr = np.asarray(y_exact, dtype=np.float64).ravel()
    mu_arr = np.asarray(mu, dtype=np.float64).ravel()
    if y_arr.size != mu_arr.size:
        raise ValueError(
            f"y_exact ({y_arr.size}) and mu ({mu_arr.size}) must have identical length"
        )
    if y_arr.size == 0:
        return np.empty(0, dtype=np.float64)

    inv = 1.0 / s
    a = (y_arr - 0.5 - mu_arr) * inv
    b = (y_arr + 0.5 - mu_arr) * inv

    if k == "logistic":
        # Exact parity with src/learn/gbt.rs::aft_interval_nll
        c_bin = math.log(-math.expm1(-inv))
        nll = _softplus_arr(a) + _softplus_arr(-b) - c_bin
        return np.maximum(0.0, nll)

    # Fold right-tail intervals into left tail via kernel symmetry F(-z) = 1 - F(z)
    # so F(b) - F(a) never suffers 1.0 - 1.0 cancellation.
    flip = (a + b) > 0.0
    a_sym = np.where(flip, -b, a)
    b_sym = np.where(flip, -a, b)

    if k == "student_t4":
        deep = b_sym <= -1e4
        out = np.empty_like(a_sym, dtype=np.float64)
        reg = ~deep
        if np.any(reg):
            p_reg = np.asarray(student_t4_cdf(b_sym[reg]), dtype=np.float64) - np.asarray(
                student_t4_cdf(a_sym[reg]), dtype=np.float64
            )
            out[reg] = np.maximum(0.0, -np.log(np.maximum(p_reg, 1e-300)))
        if np.any(deep):
            out[deep] = np.asarray(
                [
                    _student_t4_deep_left_tail_interval_nll(float(ai), float(bi))
                    for ai, bi in zip(a_sym[deep].tolist(), b_sym[deep].tolist())
                ],
                dtype=np.float64,
            )
        return out

    # k == "normal"
    deep = b_sym <= -25.0
    out = np.empty_like(a_sym, dtype=np.float64)
    reg = ~deep
    if np.any(reg):
        p_reg = np.asarray(normal_cdf(b_sym[reg]), dtype=np.float64) - np.asarray(
            normal_cdf(a_sym[reg]), dtype=np.float64
        )
        out[reg] = np.maximum(0.0, -np.log(np.maximum(p_reg, 1e-300)))
    if np.any(deep):
        out[deep] = np.asarray(
            [
                _normal_deep_left_tail_interval_nll(float(ai), float(bi))
                for ai, bi in zip(a_sym[deep].tolist(), b_sym[deep].tolist())
            ],
            dtype=np.float64,
        )
    return out


def calibrate_kernel_scale_oof(
    y_exact_oof: ArrayLike,
    mu_oof: ArrayLike,
    kernel: str = "student_t4",
    sigma_min: float = DEFAULT_SIGMA_MIN,
    sigma_max: float = DEFAULT_SIGMA_MAX,
) -> Dict[str, Any]:
    """Strictly fold-isolated 1D minimizer of exact-row interval NLL over `[sigma_min, sigma_max]`.

    Minimizes:
        `mean_i -log(F((y_i + 0.5 - mu_i) / s) - F((y_i - 0.5 - mu_i) / s))`
    over finite exact training OOF pairs `(y_exact_oof, mu_oof)` using a
    deterministic 32-point log-scale grid bracket followed by 48 iterations of
    golden-section search (exact algorithmic parity with Rust
    `src/learn/gbt.rs::calibrate_exact_row_sigma`).

    Returns a JSON-serializable dict:
        `{"sigma", "mean_nll", "total_nll", "n_exact", "kernel", "sigma_min", "sigma_max"}`.
    """
    k = _validate_kernel(kernel)
    s_lo = float(sigma_min)
    s_hi = float(sigma_max)
    if not (math.isfinite(s_lo) and math.isfinite(s_hi) and 0.0 < s_lo <= s_hi):
        raise ValueError(
            f"Require 0 < sigma_min <= sigma_max (finite), got ({sigma_min}, {sigma_max})"
        )

    y_all = np.asarray(y_exact_oof, dtype=np.float64).ravel()
    mu_all = np.asarray(mu_oof, dtype=np.float64).ravel()
    if y_all.size != mu_all.size:
        raise ValueError(
            f"y_exact_oof ({y_all.size}) and mu_oof ({mu_all.size}) must have identical length"
        )

    valid = np.isfinite(y_all) & np.isfinite(mu_all)
    y_v = y_all[valid]
    mu_v = mu_all[valid]
    n_exact = int(y_v.size)

    if n_exact == 0:
        fallback_sigma = float(min(max(DEFAULT_SIGMA_FALLBACK, s_lo), s_hi))
        return {
            "sigma": fallback_sigma,
            "mean_nll": float("nan"),
            "total_nll": float("nan"),
            "n_exact": 0,
            "kernel": k,
            "sigma_min": s_lo,
            "sigma_max": s_hi,
        }

    if s_lo == s_hi:
        mean_nll = float(np.mean(exact_interval_nll(y_v, mu_v, s_lo, kernel=k)))
        return {
            "sigma": s_lo,
            "mean_nll": mean_nll,
            "total_nll": mean_nll * n_exact,
            "n_exact": n_exact,
            "kernel": k,
            "sigma_min": s_lo,
            "sigma_max": s_hi,
        }

    def obj(ln_s: float) -> float:
        return float(np.mean(exact_interval_nll(y_v, mu_v, math.exp(ln_s), kernel=k)))

    n_grid = 32
    lo_ln = math.log(s_lo)
    hi_ln = math.log(s_hi)
    step = (hi_ln - lo_ln) / float(n_grid)

    best_k = 0
    best_val = float("inf")
    for idx in range(n_grid + 1):
        x = lo_ln + step * idx
        val = obj(x)
        if val < best_val:
            best_val = val
            best_k = idx

    a = lo_ln + step * max(0, best_k - 1)
    b = lo_ln + step * min(n_grid, best_k + 1)
    phi = 0.5 * (math.sqrt(5.0) - 1.0)
    c = b - phi * (b - a)
    d = a + phi * (b - a)
    fc = obj(c)
    fd = obj(d)
    for _ in range(48):
        if fc <= fd:
            b = d
            d = c
            fd = fc
            c = b - phi * (b - a)
            fc = obj(c)
        else:
            a = c
            c = d
            fc = fd
            d = a + phi * (b - a)
            fd = obj(d)

    mid = 0.5 * (a + b)
    fmid = obj(mid)
    if fc < fmid and fc <= fd:
        best_ln, best_nll = c, fc
    elif fd < fmid:
        best_ln, best_nll = d, fd
    else:
        best_ln, best_nll = mid, fmid

    sigma_opt = float(min(max(math.exp(best_ln), s_lo), s_hi))
    return {
        "sigma": sigma_opt,
        "mean_nll": float(best_nll),
        "total_nll": float(best_nll * n_exact),
        "n_exact": n_exact,
        "kernel": k,
        "sigma_min": s_lo,
        "sigma_max": s_hi,
    }


def _coerce_head_matrices(
    head_preds_train_oof: Union[Mapping[str, Sequence[float]], np.ndarray, Sequence[Sequence[float]]],
    y_exact_train: ArrayLike,
    head_preds_test: Union[Mapping[str, Sequence[float]], np.ndarray, Sequence[Sequence[float]]],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Optional[Tuple[str, ...]]]:
    """Coerce train OOF and test multi-head predictions into `(n_train, K)` and `(n_test, K)`."""
    y_tr = np.asarray(y_exact_train, dtype=np.float64).ravel()
    n_train = y_tr.size

    if isinstance(head_preds_train_oof, Mapping) or isinstance(head_preds_test, Mapping):
        if not (isinstance(head_preds_train_oof, Mapping) and isinstance(head_preds_test, Mapping)):
            raise ValueError(
                "head_preds_train_oof and head_preds_test must both be mappings when either is a mapping"
            )
        keys = tuple(sorted(head_preds_train_oof.keys()))
        if not keys:
            raise ValueError("head_preds_train_oof mapping must be non-empty")
        if tuple(sorted(head_preds_test.keys())) != keys:
            raise ValueError("head_preds_train_oof and head_preds_test must share identical head keys")
        tr_cols = [np.asarray(head_preds_train_oof[k], dtype=np.float64).ravel() for k in keys]
        te_cols = [np.asarray(head_preds_test[k], dtype=np.float64).ravel() for k in keys]
        x_tr = np.column_stack(tr_cols)
        x_te = np.column_stack(te_cols)
        if x_tr.shape[0] != n_train:
            raise ValueError(
                f"Training head predictions have {x_tr.shape[0]} rows, expected {n_train}"
            )
        return x_tr, y_tr, x_te, keys

    arr_tr = np.asarray(head_preds_train_oof, dtype=np.float64)
    arr_te = np.asarray(head_preds_test, dtype=np.float64)
    if arr_tr.ndim != 2 or arr_te.ndim != 2:
        raise ValueError(
            f"head_preds_train_oof (ndim={arr_tr.ndim}) and head_preds_test "
            f"(ndim={arr_te.ndim}) must be 2D arrays"
        )
    if arr_tr.shape[0] == n_train and arr_tr.shape[1] == arr_te.shape[1]:
        x_tr, x_te = arr_tr, arr_te
    elif arr_tr.shape[1] == n_train and arr_tr.shape[0] == arr_te.shape[0]:
        x_tr, x_te = arr_tr.T, arr_te.T
    else:
        raise ValueError(
            f"Incompatible shapes: train={arr_tr.shape}, y_train=({n_train},), test={arr_te.shape}"
        )
    if x_tr.shape[1] < 1:
        raise ValueError("At least one prediction head is required")
    return x_tr, y_tr, x_te, None


def _project_capped_simplex(
    losses: np.ndarray,
    w_min: float,
    w_max: float,
    eps: float = 1e-3,
) -> np.ndarray:
    """Bounded inverse-loss weights in `[w_min, w_max]` summing to `1.0`."""
    k = int(losses.size)
    if k == 1:
        return np.ones(1, dtype=np.float64)
    if not np.all(np.isfinite(losses)) or np.any(losses < 0.0):
        return np.full(k, 1.0 / float(k), dtype=np.float64)

    eff_min = min(float(w_min), 0.5 / float(k)) if k != 3 else float(w_min)
    eff_max = max(float(w_max), 1.0 / float(k)) if k != 3 else float(w_max)
    raw = 1.0 / (losses + eps)
    total = float(np.sum(raw))
    if not math.isfinite(total) or total <= 0.0:
        return np.full(k, 1.0 / float(k), dtype=np.float64)
    w = raw / total

    lo = -1.0
    hi = 1.0
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        s = float(np.sum(np.clip(w + mid, eff_min, eff_max)))
        if s < 1.0:
            lo = mid
        else:
            hi = mid
    tau = 0.5 * (lo + hi)
    return np.clip(w + tau, eff_min, eff_max)


def _pseudo_huber_m_estimate_rows(
    x_mat: np.ndarray,
    weights: np.ndarray,
    delta: float,
    max_iter: int = 50,
    tol: float = 1e-11,
) -> np.ndarray:
    """Solve `argmin_mu sum_k w_k * delta^2 * (sqrt(1 + ((mu - x_{i,k})/delta)^2) - 1)` per row."""
    if x_mat.shape[0] == 0:
        return np.empty(0, dtype=np.float64)
    if x_mat.shape[1] == 1:
        return x_mat[:, 0].copy()

    w = np.asarray(weights, dtype=np.float64).reshape(1, -1)
    # Initialize at weighted median-safe weighted mean (or median for high robustness).
    mu = np.median(x_mat, axis=1)
    inv_d = 1.0 / float(delta)
    for _ in range(max_iter):
        u = (mu[:, None] - x_mat) * inv_d
        alpha = w / np.hypot(1.0, u)
        denom = np.sum(alpha, axis=1)
        mu_new = np.sum(alpha * x_mat, axis=1) / np.maximum(denom, 1e-300)
        if float(np.max(np.abs(mu_new - mu))) < tol:
            mu = mu_new
            break
        mu = mu_new
    return mu


def combine_multihead_mic(
    head_preds_train_oof: Union[Mapping[str, Sequence[float]], np.ndarray, Sequence[Sequence[float]]],
    y_exact_train: ArrayLike,
    head_preds_test: Union[Mapping[str, Sequence[float]], np.ndarray, Sequence[Sequence[float]]],
    method: str = "pseudo_huber_mean",
    *,
    delta: Optional[float] = None,
    weight_min: float = 0.15,
    weight_max: float = 0.60,
    return_details: bool = False,
) -> Union[np.ndarray, Tuple[np.ndarray, Dict[str, Any]]]:
    """Fold-isolated multi-head MIC combiner.

    Learns any head weights / transition scale strictly from finite exact rows
    in `(head_preds_train_oof, y_exact_train)` (NEVER reading outer test labels)
    and applies the combiner deterministically to `head_preds_test`.

    Parameters
    ----------
    head_preds_train_oof:
        Out-of-fold training predictions of shape `(n_train, n_heads)` (or
        `(n_heads, n_train)`, or `dict[head_name, preds]`).
    y_exact_train:
        Training exact log2 MIC values of length `n_train`. Censored rows may be
        encoded as `NaN` and are excluded from exact-row weight estimation.
    head_preds_test:
        Held-out test predictions of shape `(n_test, n_heads)` (or matching format).
    method:
        One of:
        - `"mean"`: equal-weight arithmetic mean across heads.
        - `"median"`: per-sample median across heads.
        - `"inv_mae_weighted"`: bounded inverse-exact-row-MAE linear combination
          (weights projected onto `[weight_min, weight_max]`, `[0.15, 0.60]` for 3 heads).
        - `"pseudo_huber_m_estimator"` / `"pseudo_huber_mean"` (default):
          weighted Pseudo-Huber M-estimator across heads with bounded
          inverse-Pseudo-Huber-loss head weights and training-derived scale `delta`.
    delta:
        Optional positive finite Pseudo-Huber scale for `"pseudo_huber_m_estimator"`.
        When `None`, calibrated strictly from training exact-row OOF residuals
        (`clip(median(|mean_oof - y_exact|), 0.5, 2.0)`).
    weight_min, weight_max:
        Simplex bounds for learned head weights (default `[0.15, 0.60]`).
    return_details:
        When `True`, returns `(combined_test, details_dict)`.
    """
    m = str(method).strip().lower()
    if m not in SUPPORTED_COMBINE_METHODS:
        raise ValueError(
            f"Unsupported combine method {method!r}; expected one of {SUPPORTED_COMBINE_METHODS}"
        )
    if delta is not None and not (math.isfinite(float(delta)) and float(delta) > 0.0):
        raise ValueError(f"delta must be finite and positive when specified, got {delta!r}")

    x_tr, y_tr, x_te, head_keys = _coerce_head_matrices(
        head_preds_train_oof, y_exact_train, head_preds_test
    )
    k_heads = x_tr.shape[1]
    valid = np.isfinite(y_tr) & np.all(np.isfinite(x_tr), axis=1)
    x_tr_v = x_tr[valid]
    y_tr_v = y_tr[valid]
    n_exact_train = int(y_tr_v.size)

    head_train_mae = (
        np.mean(np.abs(x_tr_v - y_tr_v[:, None]), axis=0)
        if n_exact_train > 0
        else np.full(k_heads, float("nan"), dtype=np.float64)
    )

    weights = np.full(k_heads, 1.0 / float(k_heads), dtype=np.float64)
    delta_used: Optional[float] = None

    if m == "mean":
        combined_te = np.mean(x_te, axis=1)
    elif m == "median":
        combined_te = np.median(x_te, axis=1)
    elif m == "inv_mae_weighted":
        if n_exact_train > 0:
            weights = _project_capped_simplex(head_train_mae, weight_min, weight_max)
        combined_te = x_te @ weights
    else:
        # "pseudo_huber_m_estimator" / "pseudo_huber_mean"
        if delta is not None:
            delta_used = float(delta)
        elif n_exact_train > 0:
            med_abs_resid = float(np.median(np.abs(np.mean(x_tr_v, axis=1) - y_tr_v)))
            delta_used = float(min(max(med_abs_resid, 0.5), 2.0))
        else:
            delta_used = 1.0

        if n_exact_train > 0:
            u_tr = (x_tr_v - y_tr_v[:, None]) / delta_used
            ph_loss_tr = np.mean(
                (delta_used * delta_used) * (np.hypot(1.0, u_tr) - 1.0),
                axis=0,
            )
            weights = _project_capped_simplex(ph_loss_tr, weight_min, weight_max)
        combined_te = _pseudo_huber_m_estimate_rows(x_te, weights, delta=delta_used)

    combined_te = np.asarray(combined_te, dtype=np.float64).ravel()
    if not return_details:
        return combined_te

    details: Dict[str, Any] = {
        "method": m,
        "weights": weights.tolist(),
        "delta": delta_used,
        "n_exact_train": n_exact_train,
        "head_train_mae": head_train_mae.tolist(),
        "head_keys": list(head_keys) if head_keys is not None else None,
    }
    return combined_te, details
