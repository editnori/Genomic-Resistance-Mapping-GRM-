"""Wave 8D / Area 4B-v2 opt-in clinical probability calibration, Bayes prior-odds
shift, asymmetric clinical cost thresholding, and fixed-temperature conformal
set prediction (`nonempty_mondrian` default + quarantined oracle-diagnostic LSWC).

All calibration parameters are fitted strictly on outer training fold out-of-fold
scores `T_f` (zero reads from outer test fold `E_f`), and Mash-distance deferral
is explicitly disabled for probabilistic learners per Wave 8D / Area 4B rules.

Area 4B-v2 Conformal Policy (grounded in Wave 11 Phase 1 `11A-2`):
- Default policy: `nonempty_mondrian` (`{}` -> `{R, S}` conservative abstention
  guarantee so `empty_rate == 0.0` identically, using zero test prevalence).
- Presets: standard symmetric (`alpha_r=0.10, alpha_s=0.10`) and optional
  asymmetric clinical risk (`alpha_r=0.05, alpha_s=0.10`).
- Oracle-prevalence LSWC (`pi_target` supplied externally) is quarantined behind
  `allow_oracle_diagnostic=True` so blind clinical scoring can never accidentally
  leak test prevalence `mean(y_test)`.
- `online_aci_mondrian` is explicitly NOT enabled (`NO-GO` in Wave 11 Phase 1
  due to `-21.8 pp` singleton call-rate collapse).
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np

CALIBRATION_SCHEMA = "grm-selective-cal-v1"
CALIBRATION_SCHEMA_V2 = "grm-selective-cal-v2"
PROB_CLIP_EPS = 1e-6
PRIMARY_CLINICAL_COST_RATIO = 3.0   # C_FN : C_FP = 3:1 -> t* = 0.25
HIGH_ACUITY_COST_RATIO = 5.0        # C_FN : C_FP = 5:1 -> t* = 1/6 ~= 0.1667
MASH_DEFERRAL_DISABLED_FOR_PROBABILISTIC = True

# Area 4B-v2 Conformal Defaults & Clinical Risk Presets
DEFAULT_CONFORMAL_MODE = "nonempty_mondrian"
DEFAULT_CONFORMAL_ALPHA = 0.10
SYMMETRIC_CONFORMAL_ALPHAS: Tuple[float, float] = (0.10, 0.10)
ASYMMETRIC_CLINICAL_CONFORMAL_ALPHAS: Tuple[float, float] = (0.05, 0.10)
CONFORMAL_RISK_PRESETS: Dict[str, Tuple[float, float]] = {
    "symmetric": SYMMETRIC_CONFORMAL_ALPHAS,
    "asymmetric_clinical": ASYMMETRIC_CLINICAL_CONFORMAL_ALPHAS,
}
ONLINE_ACI_DEFAULT_ENABLED = False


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
            # Stable log(1 + exp(eta)) - targets * eta without evaluating overflowing exp branches.
            loss_vec = np.maximum(eta, 0.0) + np.log1p(np.exp(-np.abs(eta))) - targets * eta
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


def apply_nonempty_conformal_guard(
    in_r: np.ndarray,
    in_s: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Map empty conformal prediction sets `{}` to conservative abstention `{R, S}`.

    Preserves singletons `{R}`, `{S}` and abstention sets `{R, S}` verbatim while
    guaranteeing `empty_rate == 0.0` identically without using test prevalence.
    """
    inc_r = np.asarray(in_r, dtype=bool).copy()
    inc_s = np.asarray(in_s, dtype=bool).copy()
    if inc_r.shape != inc_s.shape:
        raise ValueError(f"in_r and in_s must have matching shapes, got {inc_r.shape} vs {inc_s.shape}")
    empty = (~inc_r) & (~inc_s)
    if np.any(empty):
        inc_r[empty] = True
        inc_s[empty] = True
    return inc_r, inc_s


def resolve_conformal_alphas(
    *,
    preset: Optional[str] = None,
    alpha: Optional[float] = None,
    alpha_r: Optional[float] = None,
    alpha_s: Optional[float] = None,
) -> Tuple[float, float, str]:
    """Resolve class-conditional `(alpha_r, alpha_s, preset_name)` for Mondrian conformal sets."""
    if preset is not None:
        if alpha is not None or alpha_r is not None or alpha_s is not None:
            raise ValueError("Cannot combine `preset` with explicit `alpha`, `alpha_r`, or `alpha_s`.")
        if preset in ("online_aci", "online_aci_mondrian"):
            raise ValueError(
                f"Conformal preset {preset!r} is disabled (NO-GO in Wave 11 Phase 1 due to "
                "-21.8 pp singleton call-rate collapse); use 'symmetric' or 'asymmetric_clinical'."
            )
        if preset not in CONFORMAL_RISK_PRESETS:
            raise ValueError(
                f"Unknown conformal preset {preset!r}; expected one of {sorted(CONFORMAL_RISK_PRESETS)}."
            )
        ar, as_ = CONFORMAL_RISK_PRESETS[preset]
        return float(ar), float(as_), str(preset)

    if alpha_r is not None or alpha_s is not None:
        fallback = DEFAULT_CONFORMAL_ALPHA if alpha is None else float(alpha)
        ar = fallback if alpha_r is None else float(alpha_r)
        as_ = fallback if alpha_s is None else float(alpha_s)
        name = "custom"
    elif alpha is not None:
        ar = float(alpha)
        as_ = float(alpha)
        name = "symmetric" if abs(ar - DEFAULT_CONFORMAL_ALPHA) <= 1e-15 else "custom"
    else:
        ar, as_ = SYMMETRIC_CONFORMAL_ALPHAS
        name = "symmetric"

    if not (math.isfinite(ar) and 0.0 < ar < 1.0):
        raise ValueError(f"alpha_r must be finite and lie in (0, 1), got {ar}")
    if not (math.isfinite(as_) and 0.0 < as_ < 1.0):
        raise ValueError(f"alpha_s must be finite and lie in (0, 1), got {as_}")
    return ar, as_, name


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
    cov_r: Optional[float] = None
    cov_s: Optional[float] = None
    class_gap: Optional[float] = None
    mode: str = DEFAULT_CONFORMAL_MODE
    alpha_r: Optional[float] = None
    alpha_s: Optional[float] = None

    @property
    def abstain_rate(self) -> float:
        """Fraction of isolates receiving conservative `{R, S}` abstention."""
        return self.abstention_both_rate

    def to_dict(self) -> Dict[str, Any]:
        """Serialize side-by-side coverage, singleton call rate, and clinical error metrics."""
        return {
            "n": self.n,
            "mode": self.mode,
            "alpha_r": self.alpha_r,
            "alpha_s": self.alpha_s,
            "coverage": self.set_coverage,
            "cov_r": self.cov_r,
            "cov_s": self.cov_s,
            "class_gap": self.class_gap,
            "empty_rate": self.empty_rate,
            "singleton_rate": self.singleton_rate,
            "abstain_rate": self.abstain_rate,
            "vme_called": self.vme_called,
            "me_called": self.me_called,
            "vme_all": self.vme_all,
            "me_all": self.me_all,
            "mash_deferral_disabled": self.mash_deferral_disabled,
        }


class FixedTempConformalPredictor:
    """Fold-safe fixed-temperature Platt + non-empty Mondrian & LSWC conformal set predictor.

    Fits a fixed-temperature `PlattScaler` on `T_f` out-of-fold scores, caches
    the training nonconformity scores `(1 - p_cal)` for resistant and `p_cal` for
    susceptible isolates, and predicts either:
    - Default `nonempty_mondrian`: class-conditional Mondrian sets at `(alpha_r, alpha_s)`
      with `{}` -> `{R, S}` conservative abstention guarantee (`empty_rate == 0.0`,
      zero test prevalence),
    - Legacy `mondrian` / `legacy_mondrian`: raw class-conditional Mondrian sets
      retained only for ablation comparisons against the legacy empty-set bug, OR
    - `lswc` / `nonempty_lswc`: Label-Shift Weighted Conformal (`LSWC`), where any
      external `pi_target` is strictly quarantined behind `allow_oracle_diagnostic=True`.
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

    def lswc_thresholds(
        self,
        alpha: float,
        pi_target: Optional[float] = None,
        *,
        allow_oracle_diagnostic: bool = False,
    ) -> Tuple[Optional[float], Optional[float]]:
        """Class-weighted LSWC quantiles `(q_if_R, q_if_S)`.

        Passing an explicit `pi_target` (e.g., `mean(y_test)` or any external target
        prevalence) requires `allow_oracle_diagnostic=True`; otherwise a `ValueError`
        is raised so blind clinical scoring can never accidentally leak test prevalence.
        """
        if not self.fitted_ or self.nc_all_ is None or self.y_all_ is None:
            raise RuntimeError("FixedTempConformalPredictor must be fitted first")
        if pi_target is not None:
            if not allow_oracle_diagnostic:
                raise ValueError(
                    "Passing target/test prevalence `pi_target` to LSWC is quarantined as an "
                    "oracle diagnostic; pass `allow_oracle_diagnostic=True` explicitly "
                    "(blind clinical scoring must use `mode='nonempty_mondrian'` with zero test prevalence)."
                )
            pt = float(pi_target)
            if not (math.isfinite(pt) and 0.0 < pt < 1.0):
                raise ValueError(f"pi_target must be finite and lie in (0, 1), got {pi_target}")
        else:
            pt = self.scaler.pi_train_
        pi_s = self.scaler.pi_train_
        w1 = pt / pi_s
        w0 = (1.0 - pt) / (1.0 - pi_s)
        weights = np.where(self.y_all_ == 1, w1, w0)
        q_if_r = lswc_weighted_quantile(self.nc_all_, weights, alpha, test_weight=w1)
        q_if_s = lswc_weighted_quantile(self.nc_all_, weights, alpha, test_weight=w0)
        return q_if_r, q_if_s

    def predict_sets(
        self,
        scores_test: np.ndarray,
        *,
        mode: str = DEFAULT_CONFORMAL_MODE,
        alpha_r: Optional[float] = None,
        alpha_s: Optional[float] = None,
        alpha: Optional[float] = None,
        preset: Optional[str] = None,
        pi_target: Optional[float] = None,
        allow_oracle_diagnostic: bool = False,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Return boolean inclusion arrays `(in_R, in_S)` for each test sample.

        Defaults to Area 4B-v2 `mode='nonempty_mondrian'` (`alpha_r=0.10, alpha_s=0.10`),
        mapping any empty set `{}` to conservative `{R, S}` abstention (`empty_rate == 0.0`)
        with zero test-prevalence dependence.
        """
        if not self.fitted_:
            raise RuntimeError("FixedTempConformalPredictor must be fitted first")
        if mode in ("online_aci", "online_aci_mondrian"):
            raise ValueError(
                f"Conformal mode {mode!r} is disabled (NO-GO in Wave 11 Phase 1 due to "
                "-21.8 pp singleton call-rate collapse); use 'nonempty_mondrian'."
            )
        if pi_target is not None and not allow_oracle_diagnostic:
            raise ValueError(
                "Passing target/test prevalence `pi_target` without `allow_oracle_diagnostic=True` "
                "is forbidden to prevent oracle prevalence leakage into blind clinical scoring."
            )

        p_cal = self.scaler.transform(scores_test)
        nc_r_test = 1.0 - p_cal
        nc_s_test = p_cal

        if mode in ("nonempty_mondrian", "mondrian", "legacy_mondrian"):
            if pi_target is not None:
                raise ValueError(
                    f"Mode {mode!r} is strictly prevalence-free and does not accept `pi_target`."
                )
            ar, as_, _ = resolve_conformal_alphas(
                preset=preset,
                alpha=alpha,
                alpha_r=alpha_r,
                alpha_s=alpha_s,
            )
            q_r, q_s = self.mondrian_thresholds(ar, as_)
            enforce_nonempty = mode == "nonempty_mondrian"
        elif mode in ("lswc", "nonempty_lswc"):
            if preset is not None or alpha_r is not None or alpha_s is not None:
                raise ValueError(
                    f"Mode {mode!r} accepts a single marginal `alpha` only; "
                    "use `mode='nonempty_mondrian'` for class-conditional `(alpha_r, alpha_s)` presets."
                )
            a_eff = DEFAULT_CONFORMAL_ALPHA if alpha is None else float(alpha)
            q_r, q_s = self.lswc_thresholds(
                a_eff,
                pi_target=pi_target,
                allow_oracle_diagnostic=allow_oracle_diagnostic,
            )
            enforce_nonempty = mode == "nonempty_lswc"
        else:
            raise ValueError(
                f"Unsupported conformal mode {mode!r}; expected 'nonempty_mondrian', "
                "'mondrian', 'legacy_mondrian', 'lswc', or 'nonempty_lswc'"
            )

        in_r = np.ones_like(nc_r_test, dtype=bool) if q_r is None else (nc_r_test <= q_r + 1e-15)
        in_s = np.ones_like(nc_s_test, dtype=bool) if q_s is None else (nc_s_test <= q_s + 1e-15)
        if enforce_nonempty:
            in_r, in_s = apply_nonempty_conformal_guard(in_r, in_s)
        return in_r, in_s

    def evaluate_sets(
        self,
        scores_test: np.ndarray,
        y_test: np.ndarray,
        *,
        mode: str = DEFAULT_CONFORMAL_MODE,
        alpha_r: Optional[float] = None,
        alpha_s: Optional[float] = None,
        alpha: Optional[float] = None,
        preset: Optional[str] = None,
        pi_target: Optional[float] = None,
        allow_oracle_diagnostic: bool = False,
    ) -> ConformalSetSummary:
        y = (np.asarray(y_test).ravel() > 0.5).astype(np.int8)
        in_r, in_s = self.predict_sets(
            scores_test,
            mode=mode,
            alpha_r=alpha_r,
            alpha_s=alpha_s,
            alpha=alpha,
            preset=preset,
            pi_target=pi_target,
            allow_oracle_diagnostic=allow_oracle_diagnostic,
        )
        in_r = np.asarray(in_r, dtype=bool).ravel()
        in_s = np.asarray(in_s, dtype=bool).ravel()
        n = int(y.size)
        if n == 0:
            raise ValueError("y_test must be non-empty")
        if in_r.size != n or in_s.size != n:
            raise ValueError("scores_test and y_test must have equal length")

        if mode in ("nonempty_mondrian", "mondrian", "legacy_mondrian"):
            eff_ar, eff_as, _ = resolve_conformal_alphas(
                preset=preset,
                alpha=alpha,
                alpha_r=alpha_r,
                alpha_s=alpha_s,
            )
        else:
            a_eff = DEFAULT_CONFORMAL_ALPHA if alpha is None else float(alpha)
            eff_ar, eff_as = a_eff, a_eff

        both = in_r & in_s
        empty = (~in_r) & (~in_s)
        singleton_r = in_r & (~in_s)
        singleton_s = in_s & (~in_r)
        singleton = singleton_r | singleton_s

        covered = np.where(y == 1, in_r, in_s)
        n_r = int((y == 1).sum())
        n_s = int((y == 0).sum())
        cov_r = float(covered[y == 1].mean()) if n_r > 0 else None
        cov_s = float(covered[y == 0].mean()) if n_s > 0 else None
        class_gap = abs(cov_r - cov_s) if (cov_r is not None and cov_s is not None) else None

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
            cov_r=cov_r,
            cov_s=cov_s,
            class_gap=class_gap,
            mode=mode,
            alpha_r=eff_ar,
            alpha_s=eff_as,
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


def calibrate_clinical_conformal_v2(
    scores_test: np.ndarray,
    y_test: np.ndarray,
    *,
    predictor: Optional[FixedTempConformalPredictor] = None,
    oof_scores_train: Optional[np.ndarray] = None,
    y_train: Optional[np.ndarray] = None,
    mode: str = DEFAULT_CONFORMAL_MODE,
    preset: Optional[str] = None,
    alpha: Optional[float] = None,
    alpha_r: Optional[float] = None,
    alpha_s: Optional[float] = None,
    alphas: Optional[Sequence[float]] = None,
    include_asymmetric_clinical: bool = False,
    pi_target: Optional[float] = None,
    allow_oracle_diagnostic: bool = False,
    reg: float = 1e-4,
) -> Dict[str, Any]:
    """Area 4B-v2 drop-in clinical conformal evaluation entry point.

    Defaults to zero-oracle `nonempty_mondrian` (`alpha_r=0.10, alpha_s=0.10`,
    guaranteeing `empty_rate == 0.0` identically via `{}` -> `{R, S}`) and always
    reports `coverage`, per-class coverage (`cov_r`, `cov_s`, `class_gap`),
    `empty_rate`, `singleton_rate`, `abstain_rate`, `vme_called`, and `me_called`
    side-by-side (per Opus §2.3 — never reporting coverage without singleton call rate).

    Parameters
    ----------
    scores_test, y_test:
        Held-out test scores and binary resistance labels (labels are used strictly
        for post-hoc metric accounting, NEVER for fitting thresholds or prevalence).
    predictor:
        Optional pre-fitted `FixedTempConformalPredictor`. Mutually exclusive with
        `(oof_scores_train, y_train)`.
    oof_scores_train, y_train:
        Outer training fold OOF scores and binary labels used to fit a fresh
        `FixedTempConformalPredictor` strictly on `T_f`.
    mode:
        Conformal policy, defaulting to `'nonempty_mondrian'`. `'online_aci_mondrian'`
        is explicitly rejected (NO-GO in Wave 11 Phase 1).
    preset:
        Optional risk preset: `'symmetric'` (`0.10, 0.10`) or `'asymmetric_clinical'`
        (`alpha_r=0.05, alpha_s=0.10`).
    alphas:
        Optional sequence of symmetric significance levels (e.g. `(0.05, 0.10, 0.20)`)
        evaluated under `mode` and returned under `'by_alpha'`.
    include_asymmetric_clinical:
        When `True`, also evaluates the optional asymmetric clinical risk preset
        (`alpha_r=0.05, alpha_s=0.10`) under `'asymmetric_clinical'`.
    pi_target, allow_oracle_diagnostic:
        Quarantined oracle-prevalence LSWC parameters. Passing `pi_target` without
        `allow_oracle_diagnostic=True` raises `ValueError`.
    """
    if pi_target is not None and not allow_oracle_diagnostic:
        raise ValueError(
            "Passing target/test prevalence `pi_target` to calibrate_clinical_conformal_v2 "
            "without `allow_oracle_diagnostic=True` is forbidden; blind clinical scoring "
            "must use `nonempty_mondrian` with zero test prevalence."
        )

    if predictor is not None:
        if oof_scores_train is not None or y_train is not None:
            raise ValueError("Pass either `predictor` OR `(oof_scores_train, y_train)`, not both.")
        if not predictor.fitted_:
            raise RuntimeError("Provided `predictor` must already be fitted.")
        pred = predictor
    else:
        if oof_scores_train is None or y_train is None:
            raise ValueError("Must supply either a fitted `predictor` or `(oof_scores_train, y_train)`.")
        pred = FixedTempConformalPredictor(reg=reg).fit(oof_scores_train, y_train)

    summary = pred.evaluate_sets(
        scores_test,
        y_test,
        mode=mode,
        alpha_r=alpha_r,
        alpha_s=alpha_s,
        alpha=alpha,
        preset=preset,
        pi_target=pi_target,
        allow_oracle_diagnostic=allow_oracle_diagnostic,
    )

    if mode in ("nonempty_mondrian", "mondrian", "legacy_mondrian"):
        _, _, resolved_preset = resolve_conformal_alphas(
            preset=preset,
            alpha=alpha,
            alpha_r=alpha_r,
            alpha_s=alpha_s,
        )
    else:
        resolved_preset = "lswc_oracle_diagnostic" if pi_target is not None else "lswc_blind"

    result: Dict[str, Any] = {
        "schema": CALIBRATION_SCHEMA_V2,
        "policy": mode,
        "preset": resolved_preset,
        "oracle_prevalence_used": bool(pi_target is not None),
        "online_aci_enabled": ONLINE_ACI_DEFAULT_ENABLED,
        "predictor_fingerprint": pred.state_fingerprint(),
        **summary.to_dict(),
    }

    if include_asymmetric_clinical:
        asym_mode = mode if mode in ("nonempty_mondrian", "mondrian", "legacy_mondrian") else DEFAULT_CONFORMAL_MODE
        asym_summary = pred.evaluate_sets(
            scores_test,
            y_test,
            mode=asym_mode,
            preset="asymmetric_clinical",
        )
        result["asymmetric_clinical"] = {
            "policy": asym_mode,
            "preset": "asymmetric_clinical",
            "oracle_prevalence_used": False,
            **asym_summary.to_dict(),
        }

    if alphas is not None:
        by_alpha: Dict[str, Any] = {}
        for a in alphas:
            a_val = float(a)
            key = f"a{int(round(a_val * 100)):02d}"
            s_a = pred.evaluate_sets(
                scores_test,
                y_test,
                mode=mode,
                alpha=a_val,
                pi_target=pi_target,
                allow_oracle_diagnostic=allow_oracle_diagnostic,
            )
            by_alpha[key] = {
                mode: s_a.to_dict(),
            }
        result["by_alpha"] = by_alpha

    return result
