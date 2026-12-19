"""Wave 8D opt-in clinical probability calibration, Bayes prior-odds shift,
asymmetric clinical cost thresholding, and fixed-temperature Mondrian +
Label-Shift Weighted Conformal (LSWC) set predictor.

All calibration parameters are fitted strictly on outer training fold out-of-fold
scores `T_f` (zero reads from outer test fold `E_f`), and Mash-distance deferral
is explicitly disabled for probabilistic learners per Wave 8D / Area 4B rules.
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

CALIBRATION_SCHEMA = "grm-selective-cal-v1"
PROB_CLIP_EPS = 1e-6
PRIMARY_CLINICAL_COST_RATIO = 3.0   # C_FN : C_FP = 3:1 -> t* = 0.25
HIGH_ACUITY_COST_RATIO = 5.0        # C_FN : C_FP = 5:1 -> t* = 1/6 ~= 0.1667
MASH_DEFERRAL_DISABLED_FOR_PROBABILISTIC = True


def _clip_prob(p: np.ndarray, eps: float = PROB_CLIP_EPS) -> np.ndarray:
    return np.clip(np.asarray(p, dtype=np.float64), eps, 1.0 - eps)


def logit(p: np.ndarray, eps: float = PROB_CLIP_EPS) -> np.ndarray:
    pc = _clip_prob(p, eps=eps)
    return np.log(pc / (1.0 - pc))


def sigmoid(z: np.ndarray) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    out = np.empty_like(arr, dtype=np.float64)
    pos = arr >= 0.0
    out[pos] = 1.0 / (1.0 + np.exp(-arr[pos]))
    ez = np.exp(arr[~pos])
    out[~pos] = ez / (1.0 + ez)
    return out


def asymmetric_cost_threshold(cost_ratio_fn_to_fp: float = PRIMARY_CLINICAL_COST_RATIO) -> float:
    """Bayes-optimal decision threshold `t* = 1 / (1 + w_vme)` for `C_FN : C_FP = w_vme : 1`."""
    w = float(cost_ratio_fn_to_fp)
    if not math.isfinite(w) or w <= 0.0:
        raise ValueError(f"cost_ratio_fn_to_fp must be positive and finite, got {cost_ratio_fn_to_fp}")
    return 1.0 / (1.0 + w)


def bayes_prior_odds_shift(
    p_source: np.ndarray,
    pi_source: float,
    pi_target: float,
    *,
    eps: float = PROB_CLIP_EPS,
) -> np.ndarray:
    """Exact Bayes prior-odds shift: `logit(p_t) = logit(p_s) + logit(pi_t) - logit(pi_s)`."""
    ps = float(pi_source)
    pt = float(pi_target)
    if not (0.0 < ps < 1.0):
        raise ValueError(f"pi_source must lie in (0, 1), got {pi_source}")
    if not (0.0 < pt < 1.0):
        raise ValueError(f"pi_target must lie in (0, 1), got {pi_target}")
    delta_logit = math.log(pt / (1.0 - pt)) - math.log(ps / (1.0 - ps))
    return sigmoid(logit(p_source, eps=eps) + delta_logit)


class PlattScaler:
    """Fold-safe 2-parameter Platt logit scaler (`sigmoid(a * logit(p) + b)`, `a >= 0`).

    Uses Bayes-smoothed calibration targets (`t_+ = (n_+ + 1)/(n_+ + 2)`,
    `t_- = 1/(n_- + 2)`) and tiny L2 stabilization (`reg`) to prevent separation
    divergence on small folds.
    """

    def __init__(self, *, reg: float = 1e-4, max_iter: int = 80, tol: float = 1e-10) -> None:
        self.reg = float(reg)
        self.max_iter = int(max_iter)
        self.tol = float(tol)
        self.slope_: float = 1.0
        self.intercept_: float = 0.0
        self.pi_train_: float = 0.5
        self.n_train_: int = 0
        self.fitted_: bool = False

    def fit(self, probs_train: np.ndarray, y_train: np.ndarray) -> "PlattScaler":
        p = np.asarray(probs_train, dtype=np.float64).ravel()
        y = (np.asarray(y_train).ravel() > 0.5).astype(np.float64)
        if p.size == 0 or p.size != y.size:
            raise ValueError("probs_train and y_train must be non-empty and equal length")

        n = p.size
        n_pos = float(y.sum())
        n_neg = float(n) - n_pos
        self.n_train_ = int(n)
        self.pi_train_ = float(np.clip(n_pos / float(n), PROB_CLIP_EPS, 1.0 - PROB_CLIP_EPS))

        if n_pos == 0.0 or n_neg == 0.0:
            self.slope_ = 0.0
            self.intercept_ = float(math.log(self.pi_train_ / (1.0 - self.pi_train_)))
            self.fitted_ = True
            return self

        z = logit(p)
        t_pos = (n_pos + 1.0) / (n_pos + 2.0)
        t_neg = 1.0 / (n_neg + 2.0)
        targets = np.where(y > 0.5, t_pos, t_neg)

        a = 1.0
        b = 0.0
        reg = self.reg

        def objective(a_val: float, b_val: float) -> float:
            eta = a_val * z + b_val
            # Stable log(1 + exp(eta)) - targets * eta
            loss_vec = np.where(eta >= 0.0, eta + np.log1p(np.exp(-eta)), np.log1p(np.exp(eta))) - targets * eta
            return float(loss_vec.mean()) + 0.5 * reg * ((a_val - 1.0) ** 2 + b_val ** 2)

        for _ in range(self.max_iter):
            eta = a * z + b
            q = sigmoid(eta)
            w = np.maximum(q * (1.0 - q), 1e-12)
            diff = q - targets
            ga = float(np.mean(diff * z)) + reg * (a - 1.0)
            gb = float(np.mean(diff)) + reg * b

            haa = float(np.mean(w * z * z)) + reg
            hab = float(np.mean(w * z))
            hbb = float(np.mean(w)) + reg
            det = haa * hbb - hab * hab
            if det <= 1e-18:
                break
            da = -(hbb * ga - hab * gb) / det
            db = -(-hab * ga + haa * gb) / det
            if a <= 0.0 and da < 0.0:
                da = 0.0
                db = -gb / hbb

            cur_obj = objective(a, b)
            step = 1.0
            accepted = False
            while step >= 1e-6:
                a_try = max(0.0, a + step * da)
                b_try = b + step * db
                if objective(a_try, b_try) <= cur_obj + 1e-12:
                    a, b = a_try, b_try
                    accepted = True
                    break
                step *= 0.5
            if not accepted or (abs(step * da) + abs(step * db) < self.tol):
                break

        self.slope_ = max(0.0, float(a))
        self.intercept_ = float(b)
        self.fitted_ = True
        return self

    def transform(
        self,
        probs: np.ndarray,
        *,
        pi_target: Optional[float] = None,
    ) -> np.ndarray:
        if not self.fitted_:
            raise RuntimeError("PlattScaler must be fitted before transform()")
        p_cal = sigmoid(self.slope_ * logit(probs) + self.intercept_)
        if pi_target is None:
            return p_cal
        return bayes_prior_odds_shift(p_cal, self.pi_train_, pi_target)

    def state_fingerprint(self) -> str:
        if not self.fitted_:
            raise RuntimeError("PlattScaler is not fitted")
        payload = {
            "schema": CALIBRATION_SCHEMA,
            "slope": round(self.slope_, 12),
            "intercept": round(self.intercept_, 12),
            "pi_train": round(self.pi_train_, 12),
            "n_train": self.n_train_,
        }
        return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def lswc_weighted_quantile(
    nc_scores: np.ndarray,
    weights: np.ndarray,
    alpha: float,
    *,
    test_weight: float = 1.0,
) -> Optional[float]:
    """Tibshirani/Podkopaev finite-sample Label-Shift Weighted Conformal quantile.

    Returns the smallest score `q` such that
    `sum_{i: s_i <= q} w_i / (sum_i w_i + test_weight) >= 1 - alpha`,
    or `None` (+infinity) when the target quantile exceeds total finite mass.
    """
    scores = np.asarray(nc_scores, dtype=np.float64).ravel()
    w = np.asarray(weights, dtype=np.float64).ravel()
    if scores.size != w.size:
        raise ValueError("nc_scores and weights must have equal length")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha}")
    if scores.size == 0 or not np.isfinite(test_weight) or test_weight < 0.0:
        return None
    if not (np.all(np.isfinite(scores)) and np.all(np.isfinite(w))):
        raise ValueError("nc_scores and weights must be finite")
    if np.any(w < 0.0):
        raise ValueError("weights must be non-negative")

    total_mass = float(w.sum()) + float(test_weight)
    if total_mass <= 0.0:
        return None
    target = (1.0 - float(alpha)) * total_mass
    if float(w.sum()) + 1e-15 < target:
        return None

    order = np.argsort(scores, kind="mergesort")
    cum = 0.0
    for idx in order:
        cum += float(w[idx])
        if cum + 1e-15 >= target:
            return float(scores[idx])
    return None


@dataclass(frozen=True)
class ConformalSetSummary:
    """Aggregate zero-ID summary of a conformal prediction set evaluation."""

    n: int
    singleton_rate: float
    abstention_both_rate: float
    empty_rate: float
    set_coverage: float
    vme_all: float
    me_all: float
    vme_called: Optional[float]
    me_called: Optional[float]
    mash_deferral_disabled: bool = MASH_DEFERRAL_DISABLED_FOR_PROBABILISTIC


class FixedTempConformalPredictor:
    """Fold-safe fixed-temperature Platt + Mondrian & LSWC conformal set predictor.

    Fits a fixed-temperature `PlattScaler` on `T_f` out-of-fold scores, caches
    the training nonconformity scores `(1 - p_cal)` for resistant and `p_cal` for
    susceptible isolates, and predicts either:
    - Class-conditional Mondrian sets at `(alpha_r, alpha_s)`, OR
    - Target-prevalence Label-Shift Weighted Conformal (`LSWC`) sets at `(alpha, pi_target)`.
    """

    def __init__(self, *, reg: float = 1e-4) -> None:
        self.scaler = PlattScaler(reg=reg)
        self.nc_r_: Optional[np.ndarray] = None
        self.nc_s_: Optional[np.ndarray] = None
        self.nc_all_: Optional[np.ndarray] = None
        self.y_all_: Optional[np.ndarray] = None
        self.fitted_: bool = False

    def fit(self, oof_scores_train: np.ndarray, y_train: np.ndarray) -> "FixedTempConformalPredictor":
        y = (np.asarray(y_train).ravel() > 0.5).astype(np.int8)
        self.scaler.fit(oof_scores_train, y)
        p_cal = self.scaler.transform(oof_scores_train)
        self.nc_r_ = np.sort(1.0 - p_cal[y == 1])
        self.nc_s_ = np.sort(p_cal[y == 0])
        self.nc_all_ = np.where(y == 1, 1.0 - p_cal, p_cal)
        self.y_all_ = y.copy()
        self.fitted_ = True
        return self

    def mondrian_thresholds(self, alpha_r: float, alpha_s: float) -> Tuple[Optional[float], Optional[float]]:
        if not self.fitted_ or self.nc_r_ is None or self.nc_s_ is None:
            raise RuntimeError("FixedTempConformalPredictor must be fitted first")
        q_r = lswc_weighted_quantile(self.nc_r_, np.ones_like(self.nc_r_), alpha_r, test_weight=1.0)
        q_s = lswc_weighted_quantile(self.nc_s_, np.ones_like(self.nc_s_), alpha_s, test_weight=1.0)
        return q_r, q_s

    def lswc_thresholds(self, alpha: float, pi_target: float) -> Tuple[Optional[float], Optional[float]]:
        """Class-weighted LSWC quantiles `(q_if_R, q_if_S)` for target prevalence `pi_target`."""
        if not self.fitted_ or self.nc_all_ is None or self.y_all_ is None:
            raise RuntimeError("FixedTempConformalPredictor must be fitted first")
        pi_s = self.scaler.pi_train_
        w1 = float(pi_target) / pi_s
        w0 = (1.0 - float(pi_target)) / (1.0 - pi_s)
        weights = np.where(self.y_all_ == 1, w1, w0)
        q_if_r = lswc_weighted_quantile(self.nc_all_, weights, alpha, test_weight=w1)
        q_if_s = lswc_weighted_quantile(self.nc_all_, weights, alpha, test_weight=w0)
        return q_if_r, q_if_s

    def predict_sets(
        self,
        scores_test: np.ndarray,
        *,
        mode: str = "mondrian",
        alpha_r: float = 0.05,
        alpha_s: float = 0.05,
        alpha: float = 0.05,
        pi_target: Optional[float] = None,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Return boolean inclusion arrays `(in_R, in_S)` for each test sample."""
        if not self.fitted_:
            raise RuntimeError("FixedTempConformalPredictor must be fitted first")
        p_cal = self.scaler.transform(scores_test)
        nc_r_test = 1.0 - p_cal
        nc_s_test = p_cal
        if mode == "mondrian":
            q_r, q_s = self.mondrian_thresholds(alpha_r, alpha_s)
        elif mode == "lswc":
            pt = self.scaler.pi_train_ if pi_target is None else float(pi_target)
            q_r, q_s = self.lswc_thresholds(alpha, pt)
        else:
            raise ValueError(f"Unsupported conformal mode {mode!r}; expected 'mondrian' or 'lswc'")

        in_r = np.ones_like(nc_r_test, dtype=bool) if q_r is None else (nc_r_test <= q_r + 1e-15)
        in_s = np.ones_like(nc_s_test, dtype=bool) if q_s is None else (nc_s_test <= q_s + 1e-15)
        return in_r, in_s

    def evaluate_sets(
        self,
        scores_test: np.ndarray,
        y_test: np.ndarray,
        **kwargs,
    ) -> ConformalSetSummary:
        y = (np.asarray(y_test).ravel() > 0.5).astype(np.int8)
        in_r, in_s = self.predict_sets(scores_test, **kwargs)
        n = int(y.size)
        if n == 0:
            raise ValueError("y_test must be non-empty")
        both = in_r & in_s
        empty = (~in_r) & (~in_s)
        singleton_r = in_r & (~in_s)
        singleton_s = in_s & (~in_r)
        singleton = singleton_r | singleton_s

        covered = np.where(y == 1, in_r, in_s)
        n_r = int((y == 1).sum())
        n_s = int((y == 0).sum())
        fn = int((singleton_s & (y == 1)).sum())
        fp = int((singleton_r & (y == 0)).sum())
        called_r = int((singleton & (y == 1)).sum())
        called_s = int((singleton & (y == 0)).sum())

        return ConformalSetSummary(
            n=n,
            singleton_rate=float(singleton.mean()),
            abstention_both_rate=float(both.mean()),
            empty_rate=float(empty.mean()),
            set_coverage=float(covered.mean()),
            vme_all=float(fn) / float(max(n_r, 1)),
            me_all=float(fp) / float(max(n_s, 1)),
            vme_called=(float(fn) / float(called_r)) if called_r > 0 else None,
            me_called=(float(fp) / float(called_s)) if called_s > 0 else None,
        )

    def state_fingerprint(self) -> str:
        if not self.fitted_ or self.nc_r_ is None or self.nc_s_ is None:
            raise RuntimeError("FixedTempConformalPredictor is not fitted")
        payload = {
            "scaler_fp": self.scaler.state_fingerprint(),
            "n_r": int(self.nc_r_.size),
            "n_s": int(self.nc_s_.size),
            "nc_r_sha256": hashlib.sha256(np.round(self.nc_r_, 10).tobytes()).hexdigest(),
            "nc_s_sha256": hashlib.sha256(np.round(self.nc_s_, 10).tobytes()).hexdigest(),
        }
        return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
