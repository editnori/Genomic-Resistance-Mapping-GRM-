"""Wave 12B Track 3 (`M04-D` & `B13`): Strictly fold-isolated Calibrated
Probability Pooling (Fisher-Rao L2 & Pseudo-Huber Logit) with OOF Bayes
Thresholding.

Methods
=======
- `pool_fisher_rao_l2` (`M04-D`): Maps each base model's probability `p in (0, 1)`
  onto the Fisher-Rao / Hellinger sphere `theta = arcsin(sqrt(clip(p, eps, 1-eps)))`,
  computes the convex weighted mean `theta_bar = sum_m w_m * theta_m`, and maps
  back via `sin(theta_bar)^2`. Preserves exact complement symmetry
  `pool(1 - p) == 1 - pool(p)`, idempotence `pool([p, ..., p]) == p`, and
  strict `[0, 1]` bounds.
- `pool_pseudo_huber_logit` (`B13`): Robust Pseudo-Huber M-estimator in log-odds
  space solved via vectorized iteratively reweighted least squares (IRLS) with
  weights `w_m / sqrt(1 + ((z_m - z_hat) / delta)^2)`, then mapped back via
  `sigmoid(z_hat)`. Bounds the influence of extreme outlier models while
  preserving symmetry and idempotence.
- `calibrate_oof_threshold`: Strictly fold-isolated OOF threshold calibration
  (NEVER hardcoded `0.5`) supporting `"balanced_accuracy"`, `"bayes_cost"`,
  and `"balanced_bayes_cost"` with deterministic midpoint tie-breaking that
  provably guarantees monotonically non-increasing thresholds as
  `vme_cost / me_cost` increases.
- `CalibratedProbCombiner`: End-to-end fold-isolated combiner fitting optional
  OOF log-loss model weights and OOF decision threshold strictly on training
  OOF predictions `(oof_probs_matrix, y_train)`.

Zero-ID hygiene: never stores or emits sample, record, or accession IDs.
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any, Dict, Optional, Sequence, Tuple, Union

import numpy as np

PROB_COMBINER_SCHEMA = "grm-prob-combiner-v1"
DEFAULT_EPS = 1e-6
DEFAULT_HUBER_DELTA = 1.5
DEFAULT_HUBER_N_ITER = 15
VALID_POOLING_METHODS: Tuple[str, ...] = ("fisher_rao_l2", "pseudo_huber_logit", "linear_mean")
VALID_WEIGHTING_MODES: Tuple[str, ...] = ("equal", "oof_log_loss", "fixed")
VALID_THRESHOLD_MODES: Tuple[str, ...] = ("balanced_accuracy", "bayes_cost", "balanced_bayes_cost")


def _sigmoid(z: np.ndarray) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    out = np.empty_like(arr, dtype=np.float64)
    pos = arr >= 0.0
    out[pos] = 1.0 / (1.0 + np.exp(-arr[pos]))
    ez = np.exp(arr[~pos])
    out[~pos] = ez / (1.0 + ez)
    return out


def _logit(p: np.ndarray, eps: float = DEFAULT_EPS) -> np.ndarray:
    pc = np.clip(np.asarray(p, dtype=np.float64), eps, 1.0 - eps)
    return np.log(pc / (1.0 - pc))


def _validate_probs_and_weights(
    probs_matrix: Union[np.ndarray, Sequence[Any]],
    weights: Optional[Sequence[float]],
    *,
    eps: float = DEFAULT_EPS,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    """Validate 1D or 2D probability array and normalize convex model weights."""
    if not math.isfinite(eps) or not (0.0 < float(eps) < 0.5):
        raise ValueError(f"eps must lie in (0, 0.5), got {eps}")

    arr = np.asarray(probs_matrix, dtype=np.float64)
    if arr.ndim == 1:
        if arr.size == 0:
            raise ValueError("probs_matrix must be non-empty")
        is_1d = True
        mat = arr.reshape(1, -1)
    elif arr.ndim == 2:
        if arr.shape[0] == 0 or arr.shape[1] == 0:
            raise ValueError(f"probs_matrix must be non-empty 2D array, got shape {arr.shape}")
        is_1d = False
        mat = arr
    else:
        raise ValueError(f"probs_matrix must be 1D or 2D, got ndim={arr.ndim}")

    if not np.all(np.isfinite(mat)):
        raise ValueError("probs_matrix must contain only finite values")

    n_models = mat.shape[1]
    if weights is None:
        w = np.full(n_models, 1.0 / float(n_models), dtype=np.float64)
    else:
        w_arr = np.asarray(list(weights), dtype=np.float64)
        if w_arr.ndim != 1 or w_arr.size != n_models:
            raise ValueError(
                f"weights must have length {n_models}, got shape {w_arr.shape}"
            )
        if not np.all(np.isfinite(w_arr)) or np.any(w_arr < 0.0):
            raise ValueError("weights must be finite and non-negative")
        w_sum = float(np.sum(w_arr))
        if not math.isfinite(w_sum) or w_sum <= 0.0:
            raise ValueError("weights must have a strictly positive sum")
        w = w_arr / w_sum

    return mat, w, is_1d


def _symmetric_weighted_median_rows(z: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Compute exact row-wise symmetric weighted median preserving `f(-z) == -f(z)`."""
    n_samples = z.shape[0]
    order = np.argsort(z, axis=1, kind="mergesort")
    z_sorted = np.take_along_axis(z, order, axis=1)
    w_sorted = w[order]
    cw = np.cumsum(w_sorted, axis=1)

    idx_lo = np.argmax(cw >= 0.5 - 1e-15, axis=1)
    idx_hi = np.argmax(cw > 0.5 + 1e-15, axis=1)
    rows = np.arange(n_samples)
    return 0.5 * (z_sorted[rows, idx_lo] + z_sorted[rows, idx_hi])


def pool_linear_mean(
    probs_matrix: Union[np.ndarray, Sequence[Any]],
    weights: Optional[Sequence[float]] = None,
    *,
    eps: float = DEFAULT_EPS,
) -> Union[float, np.ndarray]:
    """Convex linear probability pooling `sum_m w_m * clip(p_m, 0, 1)`."""
    mat, w, is_1d = _validate_probs_and_weights(probs_matrix, weights, eps=eps)
    p_clip = np.clip(mat, 0.0, 1.0)
    pooled = np.clip(p_clip @ w, 0.0, 1.0)
    return float(pooled[0]) if is_1d else pooled


def pool_fisher_rao_l2(
    probs_matrix: Union[np.ndarray, Sequence[Any]],
    weights: Optional[Sequence[float]] = None,
    eps: float = DEFAULT_EPS,
) -> Union[float, np.ndarray]:
    """Fisher-Rao / Hellinger sphere L2 probability pooling (`M04-D`).

    Maps probabilities via `theta = arcsin(sqrt(clip(p, eps, 1 - eps)))`,
    computes `theta_bar = sum_m w_m * theta_m`, and returns `sin(theta_bar)^2`.
    """
    mat, w, is_1d = _validate_probs_and_weights(probs_matrix, weights, eps=eps)
    p_clip = np.clip(mat, float(eps), 1.0 - float(eps))
    theta = np.arcsin(np.sqrt(p_clip))
    theta_bar = theta @ w
    pooled = np.clip(np.sin(theta_bar) ** 2, 0.0, 1.0)
    return float(pooled[0]) if is_1d else pooled


def pool_pseudo_huber_logit(
    probs_matrix: Union[np.ndarray, Sequence[Any]],
    weights: Optional[Sequence[float]] = None,
    delta: float = DEFAULT_HUBER_DELTA,
    n_iter: int = DEFAULT_HUBER_N_ITER,
    eps: float = DEFAULT_EPS,
) -> Union[float, np.ndarray]:
    """Robust Pseudo-Huber M-estimator in log-odds space via vectorized IRLS (`B13`).

    Solves `min_{z_hat} sum_m w_m * delta^2 * (sqrt(1 + ((z_m - z_hat) / delta)^2) - 1)`
    using IRLS weights `w_m / sqrt(1 + ((z_m - z_hat) / delta)^2)` initialized at the
    symmetric weighted median of `z`, then maps back via `sigmoid(z_hat)`.
    """
    if not math.isfinite(delta) or float(delta) <= 0.0:
        raise ValueError(f"delta must be finite and > 0, got {delta}")
    if int(n_iter) < 1:
        raise ValueError(f"n_iter must be >= 1, got {n_iter}")

    mat, w, is_1d = _validate_probs_and_weights(probs_matrix, weights, eps=eps)
    z = _logit(mat, eps=float(eps))
    z_hat = _symmetric_weighted_median_rows(z, w)
    delta_f = float(delta)

    for _ in range(int(n_iter)):
        r = (z - z_hat[:, None]) / delta_f
        eff_w = w[None, :] / np.sqrt(1.0 + r * r)
        denom = np.sum(eff_w, axis=1)
        z_hat = np.sum(eff_w * z, axis=1) / denom

    pooled = np.clip(_sigmoid(z_hat), 0.0, 1.0)
    return float(pooled[0]) if is_1d else pooled


def calibrate_oof_threshold(
    oof_probs: Union[np.ndarray, Sequence[float]],
    y_train: Union[np.ndarray, Sequence[int]],
    mode: str = "balanced_accuracy",
    vme_cost: float = 1.0,
    me_cost: float = 1.0,
    min_threshold: float = 0.05,
    max_threshold: float = 0.95,
    *,
    return_diagnostics: bool = False,
) -> Union[float, Tuple[float, Dict[str, Any]]]:
    """Strictly fold-isolated OOF decision threshold calibration (never hardcoded `0.5`).

    Parameters
    ----------
    oof_probs : array-like of shape (n_train,)
        Out-of-fold predicted probabilities strictly from the training fold.
    y_train : array-like of shape (n_train,)
        Binary training labels (`1` = resistant / positive, `0` = susceptible / negative).
    mode : {"balanced_accuracy", "bayes_cost", "balanced_bayes_cost"}
        - `"balanced_accuracy"`: maximizes `0.5 * (TPR + TNR)` with deterministic
          midpoint tie-breaking closest to training prevalence / `0.5`.
        - `"bayes_cost"`: minimizes expected asymmetric clinical risk
          `vme_cost * FNR * pi + me_cost * FPR * (1 - pi)`.
        - `"balanced_bayes_cost"`: minimizes prevalence-normalized asymmetric risk
          `vme_cost * FNR + me_cost * FPR`.
    vme_cost : float
        Cost of a Very Major Error (false negative: resistant called susceptible).
    me_cost : float
        Cost of a Major Error (false positive: susceptible called resistant).
    min_threshold, max_threshold : float
        Bounds `[min_threshold, max_threshold]` constraining the calibrated threshold.
    return_diagnostics : bool
        If True, returns `(threshold, diagnostics_dict)` instead of just `threshold`.
    """
    if mode not in VALID_THRESHOLD_MODES:
        raise ValueError(f"Unknown mode {mode!r}; expected one of {VALID_THRESHOLD_MODES}")
    if not math.isfinite(vme_cost) or float(vme_cost) <= 0.0:
        raise ValueError(f"vme_cost must be finite and > 0, got {vme_cost}")
    if not math.isfinite(me_cost) or float(me_cost) <= 0.0:
        raise ValueError(f"me_cost must be finite and > 0, got {me_cost}")
    min_t = float(min_threshold)
    max_t = float(max_threshold)
    if not (math.isfinite(min_t) and math.isfinite(max_t) and 0.0 <= min_t <= max_t <= 1.0):
        raise ValueError(
            f"Thresholds must satisfy 0 <= min_threshold <= max_threshold <= 1, "
            f"got ({min_threshold}, {max_threshold})"
        )

    p = np.asarray(oof_probs, dtype=np.float64).ravel()
    y_raw = np.asarray(y_train, dtype=np.float64).ravel()
    if p.size == 0 or p.size != y_raw.size:
        raise ValueError(
            f"oof_probs and y_train must be non-empty and equal length, got {p.size} vs {y_raw.size}"
        )
    if not (np.all(np.isfinite(p)) and np.all(np.isfinite(y_raw))):
        raise ValueError("oof_probs and y_train must contain only finite values")

    y = (y_raw > 0.5).astype(np.int8)
    n = int(p.size)
    n_pos = int(np.sum(y == 1))
    n_neg = n - n_pos
    pi = float(n_pos) / float(n)
    vc = float(vme_cost)
    mc = float(me_cost)

    if mode == "balanced_accuracy":
        ref_raw = pi if (0 < n_pos < n) else 0.5
    elif mode == "bayes_cost":
        ref_raw = mc / (vc + mc)
    else:  # balanced_bayes_cost
        if 0 < n_pos < n:
            ref_raw = (mc * pi) / (mc * pi + vc * (1.0 - pi))
        else:
            ref_raw = mc / (vc + mc)
    t_ref = float(np.clip(ref_raw, min_t, max_t))

    # Handle degenerate single-class training folds cleanly.
    if n_pos == 0 or n_neg == 0:
        if mode == "bayes_cost":
            chosen = max_t if n_pos == 0 else min_t
        else:
            chosen = t_ref
        y_hat = (p >= chosen).astype(np.int8)
        fnr = float(np.mean(y_hat[y == 1] == 0)) if n_pos > 0 else 0.0
        fpr = float(np.mean(y_hat[y == 0] == 1)) if n_neg > 0 else 0.0
        diag = {
            "mode": mode,
            "threshold": float(chosen),
            "n_train": n,
            "n_pos": n_pos,
            "n_neg": n_neg,
            "train_prevalence": pi,
            "vme_cost": vc,
            "me_cost": mc,
            "oof_fnr": fnr,
            "oof_fpr": fpr,
            "oof_balanced_accuracy": 0.5 * ((1.0 - fnr) + (1.0 - fpr)),
            "degenerate_single_class": True,
        }
        return (float(chosen), diag) if return_diagnostics else float(chosen)

    # Exact O(n log n) sweep over every distinct partition y_hat = (p >= t) on [min_t, max_t].
    order = np.argsort(p, kind="mergesort")
    p_s = p[order]
    y_s = y[order]

    change_idx = np.flatnonzero(np.diff(p_s) > 0.0) + 1
    splits = np.concatenate([
        np.array([0], dtype=np.int64),
        change_idx.astype(np.int64),
        np.array([n], dtype=np.int64),
    ])
    cum_pos = np.concatenate([np.array([0], dtype=np.int64), np.cumsum(y_s, dtype=np.int64)])

    # For each split s: realizing interval I_s intersected with [min_t, max_t].
    valid_splits = []
    valid_mids = []
    for s in splits:
        si = int(s)
        if si == 0:
            if min_t <= p_s[0]:
                lo = min_t
                hi = min(float(p_s[0]), max_t)
                mid = 0.5 * (lo + hi)
                valid_splits.append(si)
                valid_mids.append(mid)
        elif si == n:
            if float(p_s[n - 1]) < max_t:
                lo = max(float(p_s[n - 1]), min_t)
                hi = max_t
                mid = 0.5 * (lo + hi)
                if mid <= float(p_s[n - 1]):
                    mid = hi
                valid_splits.append(si)
                valid_mids.append(mid)
        else:
            p_prev = float(p_s[si - 1])
            p_curr = float(p_s[si])
            if p_prev < max_t and p_curr >= min_t:
                lo = max(p_prev, min_t)
                hi = min(p_curr, max_t)
                mid = 0.5 * (lo + hi)
                if mid <= p_prev:
                    mid = hi
                valid_splits.append(si)
                valid_mids.append(mid)

    split_arr = np.asarray(valid_splits, dtype=np.int64)
    mid_arr = np.asarray(valid_mids, dtype=np.float64)

    fn = cum_pos[split_arr].astype(np.float64)
    tn = split_arr.astype(np.float64) - fn
    fp = float(n_neg) - tn
    fnr = fn / float(n_pos)
    fpr = fp / float(n_neg)

    if mode == "balanced_accuracy":
        risk = 0.5 * (fnr + fpr)
    elif mode == "bayes_cost":
        risk = vc * fnr * pi + mc * fpr * (1.0 - pi)
    else:  # balanced_bayes_cost
        risk = vc * fnr + mc * fpr

    min_risk = float(np.min(risk))
    opt_idx = np.flatnonzero(risk <= min_risk + 1e-12)
    opt_mids = mid_arr[opt_idx]
    dist_to_ref = np.abs(opt_mids - t_ref)

    # Deterministic tie-breaking: closest midpoint to t_ref; lower threshold breaks exact ties.
    best_rel = int(np.lexsort((opt_mids, dist_to_ref))[0])
    best_pos = int(opt_idx[best_rel])

    chosen = float(np.clip(mid_arr[best_pos], min_t, max_t))
    best_fnr = float(fnr[best_pos])
    best_fpr = float(fpr[best_pos])
    best_bal_acc = 0.5 * ((1.0 - best_fnr) + (1.0 - best_fpr))

    if not return_diagnostics:
        return chosen

    diag = {
        "mode": mode,
        "threshold": chosen,
        "reference_threshold": t_ref,
        "n_train": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "train_prevalence": pi,
        "vme_cost": vc,
        "me_cost": mc,
        "oof_fnr": best_fnr,
        "oof_fpr": best_fpr,
        "oof_balanced_accuracy": best_bal_acc,
        "oof_objective_risk": float(risk[best_pos]),
        "n_optimal_partitions": int(opt_idx.size),
        "degenerate_single_class": False,
    }
    return chosen, diag


def _binary_log_loss_per_model(
    oof_probs_matrix: np.ndarray,
    y_bin: np.ndarray,
    *,
    eps: float = DEFAULT_EPS,
) -> np.ndarray:
    """Compute per-column binary cross-entropy strictly on training OOF predictions."""
    pc = np.clip(oof_probs_matrix, float(eps), 1.0 - float(eps))
    y_col = y_bin.astype(np.float64)[:, None]
    losses = -(y_col * np.log(pc) + (1.0 - y_col) * np.log(1.0 - pc))
    return np.mean(losses, axis=0)


class CalibratedProbCombiner:
    """Fold-isolated multi-model probability combiner with OOF weight & threshold calibration.

    Fits optional OOF log-loss model weights and the OOF decision threshold strictly
    on `(oof_probs_matrix, y_train)` with zero reads from any outer test fold.
    """

    def __init__(
        self,
        *,
        method: str = "fisher_rao_l2",
        weighting: str = "equal",
        model_weights: Optional[Sequence[float]] = None,
        log_loss_temperature: float = 1.0,
        threshold_mode: str = "balanced_accuracy",
        vme_cost: float = 1.0,
        me_cost: float = 1.0,
        min_threshold: float = 0.05,
        max_threshold: float = 0.95,
        huber_delta: float = DEFAULT_HUBER_DELTA,
        huber_n_iter: int = DEFAULT_HUBER_N_ITER,
        eps: float = DEFAULT_EPS,
    ) -> None:
        if method not in VALID_POOLING_METHODS:
            raise ValueError(
                f"Unknown pooling method {method!r}; expected one of {VALID_POOLING_METHODS}"
            )
        if weighting not in VALID_WEIGHTING_MODES:
            raise ValueError(
                f"Unknown weighting mode {weighting!r}; expected one of {VALID_WEIGHTING_MODES}"
            )
        if model_weights is not None and weighting == "oof_log_loss":
            raise ValueError(
                "Cannot combine explicit model_weights with weighting='oof_log_loss'."
            )
        if model_weights is not None and weighting == "equal":
            weighting = "fixed"
        if weighting == "fixed" and model_weights is None:
            raise ValueError("weighting='fixed' requires explicit model_weights.")
        if not math.isfinite(log_loss_temperature) or float(log_loss_temperature) <= 0.0:
            raise ValueError(
                f"log_loss_temperature must be finite and > 0, got {log_loss_temperature}"
            )
        if threshold_mode not in VALID_THRESHOLD_MODES:
            raise ValueError(
                f"Unknown threshold_mode {threshold_mode!r}; expected one of {VALID_THRESHOLD_MODES}"
            )
        if not math.isfinite(vme_cost) or float(vme_cost) <= 0.0:
            raise ValueError(f"vme_cost must be finite and > 0, got {vme_cost}")
        if not math.isfinite(me_cost) or float(me_cost) <= 0.0:
            raise ValueError(f"me_cost must be finite and > 0, got {me_cost}")
        if not (0.0 <= float(min_threshold) <= float(max_threshold) <= 1.0):
            raise ValueError(
                f"Invalid threshold bounds ({min_threshold}, {max_threshold})"
            )
        if not math.isfinite(huber_delta) or float(huber_delta) <= 0.0:
            raise ValueError(f"huber_delta must be finite and > 0, got {huber_delta}")
        if int(huber_n_iter) < 1:
            raise ValueError(f"huber_n_iter must be >= 1, got {huber_n_iter}")
        if not math.isfinite(eps) or not (0.0 < float(eps) < 0.5):
            raise ValueError(f"eps must lie in (0, 0.5), got {eps}")

        self.method: str = str(method)
        self.weighting: str = str(weighting)
        self.model_weights: Optional[Tuple[float, ...]] = (
            tuple(float(v) for v in model_weights) if model_weights is not None else None
        )
        self.log_loss_temperature: float = float(log_loss_temperature)
        self.threshold_mode: str = str(threshold_mode)
        self.vme_cost: float = float(vme_cost)
        self.me_cost: float = float(me_cost)
        self.min_threshold: float = float(min_threshold)
        self.max_threshold: float = float(max_threshold)
        self.huber_delta: float = float(huber_delta)
        self.huber_n_iter: int = int(huber_n_iter)
        self.eps: float = float(eps)

        # Fitted state
        self.fitted_: bool = False
        self.n_models_: int = 0
        self.n_train_: int = 0
        self.train_prevalence_: float = 0.5
        self.weights_: Optional[np.ndarray] = None
        self.model_oof_log_losses_: Optional[np.ndarray] = None
        self.threshold_: float = 0.5
        self.threshold_diagnostics_: Dict[str, Any] = {}

    def _pool(self, probs_2d: np.ndarray, weights: np.ndarray) -> np.ndarray:
        if self.method == "fisher_rao_l2":
            out = pool_fisher_rao_l2(probs_2d, weights=weights, eps=self.eps)
        elif self.method == "pseudo_huber_logit":
            out = pool_pseudo_huber_logit(
                probs_2d,
                weights=weights,
                delta=self.huber_delta,
                n_iter=self.huber_n_iter,
                eps=self.eps,
            )
        elif self.method == "linear_mean":
            out = pool_linear_mean(probs_2d, weights=weights, eps=self.eps)
        else:
            raise ValueError(f"Unsupported pooling method: {self.method!r}")
        return np.asarray(out, dtype=np.float64)

    def fit(
        self,
        oof_probs_matrix: Union[np.ndarray, Sequence[Any]],
        y_train: Union[np.ndarray, Sequence[int]],
    ) -> "CalibratedProbCombiner":
        """Fit model weights (if configured) and OOF decision threshold strictly on training OOF."""
        arr = np.asarray(oof_probs_matrix, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[0] == 0 or arr.shape[1] == 0:
            raise ValueError(
                f"oof_probs_matrix must be non-empty 2D array (n_train, n_models), got shape {arr.shape}"
            )
        if not np.all(np.isfinite(arr)):
            raise ValueError("oof_probs_matrix must contain only finite values")

        y_raw = np.asarray(y_train, dtype=np.float64).ravel()
        if y_raw.size != arr.shape[0]:
            raise ValueError(
                f"y_train length ({y_raw.size}) does not match oof_probs_matrix rows ({arr.shape[0]})"
            )
        if not np.all(np.isfinite(y_raw)):
            raise ValueError("y_train must contain only finite values")
        y_bin = (y_raw > 0.5).astype(np.int8)

        n_train, n_models = arr.shape
        losses = _binary_log_loss_per_model(arr, y_bin, eps=self.eps)

        if self.weighting == "equal":
            w = np.full(n_models, 1.0 / float(n_models), dtype=np.float64)
        elif self.weighting == "fixed":
            _, w, _ = _validate_probs_and_weights(arr, self.model_weights, eps=self.eps)
        else:  # oof_log_loss
            shifted = -(losses - float(np.min(losses))) / self.log_loss_temperature
            logits_w = np.exp(np.clip(shifted, -500.0, 0.0))
            w = logits_w / float(np.sum(logits_w))

        oof_pooled = self._pool(arr, w)
        threshold, diag = calibrate_oof_threshold(
            oof_pooled,
            y_bin,
            mode=self.threshold_mode,
            vme_cost=self.vme_cost,
            me_cost=self.me_cost,
            min_threshold=self.min_threshold,
            max_threshold=self.max_threshold,
            return_diagnostics=True,
        )

        self.n_train_ = int(n_train)
        self.n_models_ = int(n_models)
        self.train_prevalence_ = float(np.mean(y_bin))
        self.weights_ = w
        self.model_oof_log_losses_ = losses
        self.threshold_ = float(threshold)
        self.threshold_diagnostics_ = diag
        self.fitted_ = True
        return self

    def _check_fitted(self) -> None:
        if not self.fitted_ or self.weights_ is None:
            raise RuntimeError("CalibratedProbCombiner must be fitted before prediction.")

    def predict_proba(self, test_probs_matrix: Union[np.ndarray, Sequence[Any]]) -> np.ndarray:
        """Pool base-model probabilities for `test_probs_matrix` using frozen training weights."""
        self._check_fitted()
        assert self.weights_ is not None
        arr = np.asarray(test_probs_matrix, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[0] == 0:
            raise ValueError(
                f"test_probs_matrix must be non-empty 2D array, got shape {arr.shape}"
            )
        if arr.shape[1] != self.n_models_:
            raise ValueError(
                f"test_probs_matrix has {arr.shape[1]} models, expected {self.n_models_}"
            )
        if not np.all(np.isfinite(arr)):
            raise ValueError("test_probs_matrix must contain only finite values")
        return self._pool(arr, self.weights_)

    def predict(self, test_probs_matrix: Union[np.ndarray, Sequence[Any]]) -> np.ndarray:
        """Predict binary class labels using pooled probabilities and the calibrated OOF threshold."""
        probs = self.predict_proba(test_probs_matrix)
        return (probs >= self.threshold_).astype(np.int8)

    def state_fingerprint(self) -> str:
        """Deterministic SHA-256 fingerprint of fitted combiner state (zero IDs)."""
        self._check_fitted()
        assert self.weights_ is not None
        payload = {
            "schema": PROB_COMBINER_SCHEMA,
            "method": self.method,
            "weighting": self.weighting,
            "threshold_mode": self.threshold_mode,
            "vme_cost": round(self.vme_cost, 12),
            "me_cost": round(self.me_cost, 12),
            "n_train": self.n_train_,
            "n_models": self.n_models_,
            "weights": [round(float(x), 12) for x in self.weights_],
            "threshold": round(self.threshold_, 12),
        }
        raw = json.dumps(payload, sort_keys=True).encode("utf-8")
        return hashlib.sha256(raw).hexdigest()

    def to_dict(self) -> Dict[str, Any]:
        """Serialize zero-ID fitted combiner configuration and OOF summary."""
        self._check_fitted()
        assert self.weights_ is not None and self.model_oof_log_losses_ is not None
        return {
            "schema": PROB_COMBINER_SCHEMA,
            "method": self.method,
            "weighting": self.weighting,
            "threshold_mode": self.threshold_mode,
            "vme_cost": self.vme_cost,
            "me_cost": self.me_cost,
            "n_train": self.n_train_,
            "n_models": self.n_models_,
            "train_prevalence": self.train_prevalence_,
            "weights": [float(x) for x in self.weights_],
            "model_oof_log_losses": [float(x) for x in self.model_oof_log_losses_],
            "threshold": self.threshold_,
            "threshold_diagnostics": dict(self.threshold_diagnostics_),
            "predictor_fingerprint": self.state_fingerprint(),
        }
