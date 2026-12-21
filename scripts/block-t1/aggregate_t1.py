#!/usr/bin/env python3
"""Area 4B Block T1 statistical evaluator, clinical calibration scorer, and Holm (m=4) aggregator.

Evaluates binary, quantitative MIC, and clinical calibration/conformal metrics
strictly from zero-ID per-dataset summaries, applies species-clustered bootstrap
95% CIs and Holm-Bonferroni (`m = 4`, `FWER <= 0.05`) multiplicity adjustment,
evaluates unpooled per-program Vivli reference priors with verbatim Vivli
attribution (zero cross-program pooling), and verifies every emitted file via
`scripts/rawread-triage/triage_cli.py sanitize --strict`.
"""

from __future__ import annotations

import csv
import json
import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
SANITIZER_CLI = REPO_ROOT / "scripts" / "rawread-triage" / "triage_cli.py"

COMMIT_SHA_RE = re.compile(r"^[0-9a-f]{40}$")
SPECIES_SLUG_RE = re.compile(r"^[a-z0-9]+(?:_[a-z0-9]+)*$")
MIN_CLUSTER_BOOTSTRAP_SPECIES: int = 3
VALID_EVALUATION_MODES: frozenset[str] = frozenset({"sealed", "synthetic"})

VIVLI_ACKNOWLEDGMENT = (
    "This publication or presentation is based on research using data from "
    "GSK,Innoviva Specialty Therapeutics,Johnson & Johnson,Merck,Paratek,Pfizer,"
    "Shionogi,Venatorx,Venus Remedies Limited, obtained through https://amr.vivli.org"
)

CANONICAL_PREVALENCE_GRID: Tuple[float, ...] = (0.01, 0.05, 0.10, 0.25, 0.50)
CONFORMAL_ALPHAS: Tuple[float, ...] = (0.05, 0.10, 0.20)
PRIMARY_ALPHA: float = 0.10
PRIMARY_COST_RATIO: float = 3.0       # t* = 0.25
HIGH_ACUITY_COST_RATIO: float = 5.0   # t* = 1/6 ~= 0.1667


def _require_clean_species_slug(raw: Any, *, label: str = "species") -> str:
    if not isinstance(raw, str) or not raw or not SPECIES_SLUG_RE.fullmatch(raw):
        raise ValueError(f"{label} must be a lowercase alphanumeric/underscore slug, got {raw!r}")
    return raw


def _reject_duplicate_json_keys(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError("Duplicate JSON key detected")
        out[k] = v
    return out


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"Non-standard JSON constant is forbidden: {token!r}")


def _parse_strict_json_float(token: str) -> float:
    val = float(token)
    if not math.isfinite(val):
        raise ValueError("Non-finite JSON float overflow is forbidden")
    return val


def _json_loads_strict(text: str) -> Any:
    return json.loads(
        text,
        object_pairs_hook=_reject_duplicate_json_keys,
        parse_constant=_reject_json_constant,
        parse_float=_parse_strict_json_float,
    )


def validate_commit_sha(commit_sha: Any) -> str:
    """Validate a real lowercase 40-hex git commit SHA (rejects placeholders like 'unrecorded' or '0'*40)."""
    if not isinstance(commit_sha, str):
        raise ValueError(f"frozen_commit_sha must be a 40-char lowercase hex SHA, got {type(commit_sha).__name__}")
    sha = commit_sha.strip()
    if not COMMIT_SHA_RE.fullmatch(sha) or len(set(sha)) == 1:
        raise ValueError(f"frozen_commit_sha must be a real 40-char lowercase hex SHA, got {commit_sha!r}")
    return sha


def is_valid_commit_sha(commit_sha: Any) -> bool:
    try:
        validate_commit_sha(commit_sha)
        return True
    except ValueError:
        return False


def _validate_unique_nonempty_strings(items: Any, *, label: str, allow_empty_collection: bool = False) -> Tuple[str, ...]:
    if items is None or isinstance(items, (str, bytes)):
        raise ValueError(f"{label} must be a sequence of unique non-empty strings")
    out: List[str] = []
    seen: Set[str] = set()
    for raw in items:
        if not isinstance(raw, str) or not raw or raw != raw.strip() or any(ch.isspace() for ch in raw):
            raise ValueError(f"{label} contains empty, non-string, or whitespace entry: {raw!r}")
        if raw in seen:
            raise ValueError(f"{label} contains duplicate entry: {raw!r}")
        seen.add(raw)
        out.append(raw)
    if not out and not allow_empty_collection:
        raise ValueError(f"{label} must be non-empty")
    return tuple(out)


def load_expected_manifest(manifest_path: Path) -> Tuple[Tuple[str, ...], Tuple[str, ...], Tuple[str, ...]]:
    """Load prespecified JSON manifest requiring `species`, `binary_datasets`, and `mic_datasets`."""
    path = Path(manifest_path)
    if not path.is_file():
        raise FileNotFoundError(f"Expected manifest file does not exist: {path}")
    doc = _json_loads_strict(path.read_text(encoding="utf-8"))
    if not isinstance(doc, dict):
        raise ValueError(f"Expected manifest {path.name!r} must be a JSON object")
    missing = [k for k in ("species", "binary_datasets", "mic_datasets") if k not in doc]
    if missing:
        raise ValueError(f"Expected manifest {path.name!r} missing required key(s): {missing}")
    exp_sp = _validate_unique_nonempty_strings(doc["species"], label="manifest.species")
    exp_bin = _validate_unique_nonempty_strings(doc["binary_datasets"], label="manifest.binary_datasets")
    exp_mic = _validate_unique_nonempty_strings(doc["mic_datasets"], label="manifest.mic_datasets", allow_empty_collection=True)
    orphan_mic = sorted(set(exp_mic) - set(exp_bin))
    if orphan_mic:
        raise ValueError(f"Expected manifest {path.name!r} mic_datasets not in binary_datasets: {orphan_mic}")
    return exp_sp, exp_bin, exp_mic


def _json_safe(obj: Any) -> Any:
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (np.floating,)):
        f = float(obj)
        return f if math.isfinite(f) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    return obj


def binary_metrics(y_true: np.ndarray, probs: np.ndarray, threshold: float = 0.5) -> Dict[str, float]:
    """Compute balanced accuracy, VME, ME, sensitivity, specificity, PPV, NPV, Brier, ECE, log-loss."""
    yb = np.asarray(y_true, dtype=bool).ravel()
    p = np.clip(np.asarray(probs, dtype=np.float64).ravel(), 1e-6, 1.0 - 1e-6)
    pred = p >= float(threshold)

    tp = int(np.sum(pred & yb))
    fn = int(np.sum((~pred) & yb))
    fp = int(np.sum(pred & (~yb)))
    tn = int(np.sum((~pred) & (~yb)))

    n_r = tp + fn
    n_s = tn + fp
    sens = tp / float(n_r) if n_r > 0 else float("nan")
    spec = tn / float(n_s) if n_s > 0 else float("nan")
    vme = fn / float(n_r) if n_r > 0 else float("nan")
    me = fp / float(n_s) if n_s > 0 else float("nan")
    ba = 0.5 * (sens + spec) if (n_r > 0 and n_s > 0) else float("nan")
    ppv = tp / float(tp + fp) if (tp + fp) > 0 else float("nan")
    npv = tn / float(tn + fn) if (tn + fn) > 0 else float("nan")

    yf = yb.astype(np.float64)
    brier = float(np.mean((p - yf) ** 2)) if p.size > 0 else float("nan")
    logloss = float(-np.mean(yf * np.log(p) + (1.0 - yf) * np.log(1.0 - p))) if p.size > 0 else float("nan")
    ece = expected_calibration_error(yb, p, n_bins=10)

    return {
        "n": int(yb.size),
        "n_r": n_r,
        "n_s": n_s,
        "tp": tp,
        "fn": fn,
        "fp": fp,
        "tn": tn,
        "balanced_accuracy": ba,
        "sensitivity": sens,
        "specificity": spec,
        "vme": vme,
        "me": me,
        "ppv": ppv,
        "npv": npv,
        "brier": brier,
        "log_loss": logloss,
        "ece": ece,
    }


def expected_calibration_error(y_true: np.ndarray, probs: np.ndarray, n_bins: int = 10) -> float:
    """10-bin empirical Expected Calibration Error (ECE)."""
    yb = np.asarray(y_true, dtype=bool).ravel().astype(np.float64)
    p = np.clip(np.asarray(probs, dtype=np.float64).ravel(), 0.0, 1.0)
    n = yb.size
    if n == 0:
        return float("nan")
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        mask = (p >= lo) & (p <= hi if b == n_bins - 1 else p < hi)
        cnt = int(mask.sum())
        if cnt > 0:
            ece += (cnt / float(n)) * abs(float(yb[mask].mean()) - float(p[mask].mean()))
    return float(ece)


def target_prevalence_ece_and_metrics(
    y_true: np.ndarray,
    probs_source: np.ndarray,
    probs_shifted: np.ndarray,
    pi_source: float,
    pi_target: float,
    threshold: float,
    n_bins: int = 10,
) -> Dict[str, float]:
    """Importance-weighted target-prevalence ECE, Brier, PPV, NPV, VME, ME under label shift `pi_target`."""
    yb = np.asarray(y_true, dtype=bool).ravel()
    p_eval = np.clip(np.asarray(probs_shifted, dtype=np.float64).ravel(), 1e-6, 1.0 - 1e-6)
    n_r = int(np.sum(yb))
    n_s = int(np.sum(~yb))
    if n_r == 0 or n_s == 0:
        return {"ece": float("nan"), "brier": float("nan"), "ppv": float("nan"), "npv": float("nan"), "vme": float("nan"), "me": float("nan")}

    # Exact class importance weights reweighting empirical cohort to target prevalence `pi_target`.
    w = np.where(yb, pi_target / float(n_r), (1.0 - pi_target) / float(n_s))
    yf = yb.astype(np.float64)

    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        mask = (p_eval >= lo) & (p_eval <= hi if b == n_bins - 1 else p_eval < hi)
        wb = float(w[mask].sum())
        if wb > 0.0:
            acc_b = float(np.sum(w[mask] * yf[mask]) / wb)
            conf_b = float(np.sum(w[mask] * p_eval[mask]) / wb)
            ece += wb * abs(acc_b - conf_b)

    brier = float(np.sum(w * ((p_eval - yf) ** 2)))
    pred = p_eval >= float(threshold)
    sens = float(np.mean(pred[yb]))
    spec = float(np.mean(~pred[~yb]))
    vme = 1.0 - sens
    me = 1.0 - spec
    denom_pos = pi_target * sens + (1.0 - pi_target) * me
    denom_neg = (1.0 - pi_target) * spec + pi_target * vme
    ppv = (pi_target * sens / denom_pos) if denom_pos > 1e-12 else float("nan")
    npv = ((1.0 - pi_target) * spec / denom_neg) if denom_neg > 1e-12 else float("nan")
    return {"ece": float(ece), "brier": brier, "ppv": float(ppv), "npv": float(npv), "vme": vme, "me": me}


def _softplus(u: float) -> float:
    """Overflow-free `ln(1 + exp(u))`, exact parity with `src/learn/gbt.rs::softplus`."""
    if u > 0.0:
        return u + math.log1p(math.exp(-u))
    return math.log1p(math.exp(u))


def aft_interval_nll(mu: float, value: float, censor: str, sigma: float = 1.0) -> float:
    """Interval-censored Logistic-AFT NLL `-ln P(Y* in I)` matching `src/learn/gbt.rs::aft_interval_nll`.

    - `exact`:  `[v - 0.5, v + 0.5]`
    - `left` / `atmost` / `at_most`: `(-inf, v + 0.5]`
    - `right` / `above`: `(v + 0.5, +inf)` (integer dilution step `Y >= v + 1`)
    """
    if not (math.isfinite(sigma) and sigma > 0.0):
        raise ValueError(f"sigma must be finite and positive, got {sigma}")
    inv = 1.0 / float(sigma)
    c = str(censor).lower()
    if c == "exact":
        a = (float(value) - 0.5 - float(mu)) * inv
        b = (float(value) + 0.5 - float(mu)) * inv
        nll = _softplus(a) + _softplus(-b) - math.log(-math.expm1(-inv))
        return 0.0 if nll < 0.0 else float(nll)
    if c in ("left", "atmost", "at_most"):
        return float(_softplus(-((float(value) + 0.5 - float(mu)) * inv)))
    if c in ("right", "above"):
        return float(_softplus(((float(value) + 0.5 - float(mu)) * inv)))
    raise ValueError(f"Unknown MIC censor mode: {censor!r}")


def clinical_resistant_from_log2_mic(mu_log2: float, r_above: int) -> bool:
    """Continuous clinical breakpoint classification matching `src/learn/gbt.rs::clinical_resistant`.

    Integer dilution steps `<= r_above` are susceptible and `>= r_above + 1` are resistant;
    the centered continuous decision boundary is strictly `mu_log2 > r_above + 0.5`
    (never `mu_log2 > r_above`).
    """
    return bool(float(mu_log2) > float(r_above) + 0.5)


def log2_mic_to_median_mg_per_l(mu_log2: float) -> float:
    """Monotone median-invariance transform `2 ** mu_log2` in mg/L with zero Jensen bias.

    Under `Y* = mu + sigma * eps` with symmetric `eps` (`median(eps) = 0`), `2^x` is
    strictly increasing so `median(2^{Y*}) = 2^{median(Y*)} = 2^{mu}` regardless of `sigma`,
    avoiding the positive Jensen inflation (and Logistic-tail divergence) of `E[2^{Y*}]`.
    """
    mu = float(mu_log2)
    if not math.isfinite(mu):
        raise ValueError(f"mu_log2 must be finite, got {mu_log2}")
    return float(math.pow(2.0, mu))


def log2_mic_quantile_interval_mg_per_l(
    mu_log2: float,
    sigma: float,
    level: float = 0.80,
) -> Tuple[float, float]:
    """Monotone quantile-invariant predictive interval in mg/L under `Logistic(mu_log2, sigma)`."""
    mu = float(mu_log2)
    s = float(sigma)
    lv = float(level)
    if not (math.isfinite(mu) and math.isfinite(s) and s > 0.0):
        raise ValueError(f"mu_log2 must be finite and sigma > 0, got mu={mu_log2}, sigma={sigma}")
    if not (0.0 < lv < 1.0):
        raise ValueError(f"level must lie in (0, 1), got {level}")
    z = math.log((1.0 + lv) / (1.0 - lv))
    return (float(math.pow(2.0, mu - z * s)), float(math.pow(2.0, mu + z * s)))


def score_mic_predictions(
    tested_rows: Sequence[Dict[str, Any]],
    arm_field: str,
    *,
    latent_field: Optional[str] = None,
    sigma: Optional[float] = None,
    breakpoint_step: Optional[int] = None,
) -> Dict[str, float]:
    """Compute EA-exact, EA-all, censored-hinge MAE, CA, VME, ME, and interval NLL from `TestedMic` rows."""
    n_all = n_exact = ea_exact_ok = ea_all_ok = nll_cnt = nll_exact_cnt = nll_cens_cnt = 0
    hinge_sum = nll_sum = nll_exact_sum = nll_cens_sum = 0.0
    ca_ok = ca_tot = tp = fn = fp = tn = 0
    eff_sigma = float(sigma) if (sigma is not None and math.isfinite(sigma) and sigma > 0.0) else 1.0
    lat_key = latent_field or arm_field

    for row in tested_rows:
        pred, pred_lat = row.get(arm_field), row.get(lat_key)
        if pred is None or isinstance(pred, bool) or not isinstance(pred, (int, float, np.integer, np.floating)):
            continue
        pred_f = float(pred)
        if not math.isfinite(pred_f):
            continue
        lat_f = (
            float(pred_lat)
            if (pred_lat is not None and not isinstance(pred_lat, bool)
                and isinstance(pred_lat, (int, float, np.integer, np.floating)) and math.isfinite(float(pred_lat)))
            else pred_f
        )
        raw_log2 = row["log2"]
        if isinstance(raw_log2, bool) or not isinstance(raw_log2, (int, np.integer)):
            raise ValueError(f"TestedMic row 'log2' must be an integer dilution step, got {type(raw_log2).__name__}")
        y_step = int(raw_log2)
        raw_censor = row.get("censor")
        if not isinstance(raw_censor, str):
            raise ValueError(f"TestedMic row 'censor' must be a valid censor string, got {type(raw_censor).__name__}")
        censor = raw_censor.strip().lower()
        if censor not in ("exact", "left", "atmost", "at_most", "right", "above"):
            raise ValueError("TestedMic row contains an unrecognized MIC censor code")
        if type(row["resistant"]) is not bool:
            raise ValueError(f"TestedMic row 'resistant' must be strict bool, got {type(row['resistant']).__name__}")
        res = row["resistant"]
        n_all += 1

        if censor == "exact":
            n_exact += 1
            err = abs(pred_f - float(y_step))
            if err <= 1.0 + 1e-9:
                ea_exact_ok += 1
                ea_all_ok += 1
            hinge_sum += err
            row_nll = aft_interval_nll(lat_f, float(y_step), "exact", eff_sigma)
            nll_sum += row_nll
            nll_cnt += 1
            nll_exact_sum += row_nll
            nll_exact_cnt += 1
        elif censor in ("left", "atmost", "at_most"):
            if pred_f <= float(y_step) + 1.0 + 1e-9:
                ea_all_ok += 1
            hinge_sum += max(0.0, pred_f - float(y_step))
            row_nll = aft_interval_nll(lat_f, float(y_step), "atmost", eff_sigma)
            nll_sum += row_nll
            nll_cnt += 1
            nll_cens_sum += row_nll
            nll_cens_cnt += 1
        else:
            if pred_f >= float(y_step) - 1e-9:
                ea_all_ok += 1
            hinge_sum += max(0.0, float(y_step) + 1.0 - pred_f)
            row_nll = aft_interval_nll(lat_f, float(y_step), "above", eff_sigma)
            nll_sum += row_nll
            nll_cnt += 1
            nll_cens_sum += row_nll
            nll_cens_cnt += 1

        if breakpoint_step is not None:
            pred_r = clinical_resistant_from_log2_mic(lat_f, breakpoint_step)
            ca_tot += 1
            ca_ok += int(pred_r == res)
            if res and pred_r:
                tp += 1
            elif res:
                fn += 1
            elif pred_r:
                fp += 1
            else:
                tn += 1

    return {
        "n_mic": n_all, "n_exact": n_exact, "n_ca": ca_tot, "n_nll": nll_cnt,
        "ea_exact": (ea_exact_ok / float(n_exact)) if n_exact > 0 else float("nan"),
        "ea_all": (ea_all_ok / float(n_all)) if n_all > 0 else float("nan"),
        "hinge_mae": (hinge_sum / float(n_all)) if n_all > 0 else float("nan"),
        "interval_nll": (nll_sum / float(nll_cnt)) if nll_cnt > 0 else float("nan"),
        "nll_exact": (nll_exact_sum / float(nll_exact_cnt)) if nll_exact_cnt > 0 else float("nan"),
        "nll_censored": (nll_cens_sum / float(nll_cens_cnt)) if nll_cens_cnt > 0 else float("nan"),
        "ca": (ca_ok / float(ca_tot)) if ca_tot > 0 else float("nan"),
        "vme": (fn / float(tp + fn)) if (tp + fn) > 0 else float("nan"),
        "me": (fp / float(tn + fp)) if (tn + fp) > 0 else float("nan"),
    }


def species_clustered_bootstrap_ci(
    deltas: Sequence[float],
    species: Sequence[str],
    *,
    direction: str = "greater",
    n_boot: int = 10000,
    seed: int = 42,
    min_species: int = MIN_CLUSTER_BOOTSTRAP_SPECIES,
) -> Dict[str, Any]:
    """Compute paired delta summary, species-clustered 95% bootstrap CI, and exact cluster sign-flip p-value.

    Suppresses CIs and p-values to `None` (`sufficient_replication=False`) when independent species clusters < `min_species`.
    """
    if direction not in ("greater", "less"):
        raise ValueError(f"direction must be 'greater' or 'less', got {direction!r}")
    if isinstance(min_species, bool) or not isinstance(min_species, int) or min_species < MIN_CLUSTER_BOOTSTRAP_SPECIES:
        raise ValueError(f"min_species must be an integer >= {MIN_CLUSTER_BOOTSTRAP_SPECIES}, got {min_species!r}")
    if len(deltas) != len(species):
        raise ValueError(f"deltas length ({len(deltas)}) must match species length ({len(species)})")

    clean: List[Tuple[float, str]] = []
    for d, s in zip(deltas, species):
        sp_clean = _require_clean_species_slug(s, label="species")
        if d is None:
            continue
        if isinstance(d, bool) or not isinstance(d, (int, float, np.integer, np.floating)):
            raise ValueError(f"deltas entries must be finite numeric values (not bool), got {type(d).__name__}")
        df = float(d)
        if not math.isfinite(df):
            raise ValueError(f"deltas entries must be finite numeric values, got {df!r}")
        clean.append((df, sp_clean))

    def _suppressed(n_ds: int, n_sp_v: int, med: Optional[float], mn: Optional[float], c_mn: Optional[float]) -> Dict[str, Any]:
        return {
            "n_datasets": n_ds, "n_species": n_sp_v, "min_species_required": int(min_species),
            "sufficient_replication": False,
            "insufficient_replication_reason": f"independent species clusters ({n_sp_v}) below prespecified minimum ({min_species})",
            "ci_estimand": "pooled_dataset_median",
            "signflip_estimand": "equal_weight_species_cluster_mean_of_medians",
            "signflip_method": None, "median": med, "mean": mn, "cluster_mean_of_medians": c_mn,
            "ci95_lo": None, "ci95_hi": None, "p_cluster_boot": None, "p_species_signflip": None,
        }

    if not clean:
        return _suppressed(0, 0, None, None, None)

    vals = np.array([d for d, _ in clean], dtype=np.float64)
    obs_med, obs_mean = float(np.median(vals)), float(np.mean(vals))
    by_sp: Dict[str, List[float]] = {}
    for d, s in clean:
        by_sp.setdefault(s, []).append(d)
    sp_arrays = [np.array(by_sp[k], dtype=np.float64) for k in sorted(by_sp.keys())]
    n_sp = len(sp_arrays)
    sp_cluster_meds = np.array([float(np.median(arr)) for arr in sp_arrays], dtype=np.float64)
    obs_cluster_mean = float(np.mean(sp_cluster_meds))
    if n_sp < min_species:
        return _suppressed(len(clean), n_sp, obs_med, obs_mean, obs_cluster_mean)

    rng = np.random.default_rng(seed)
    boot_meds = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        draw_idx = rng.integers(0, n_sp, size=n_sp)
        boot_meds[b] = float(np.median(np.concatenate([sp_arrays[i] for i in draw_idx])))

    ci_lo, ci_hi = float(np.percentile(boot_meds, 2.5)), float(np.percentile(boot_meds, 97.5))
    p_boot = float((1 + int(np.sum(boot_meds <= 0.0 if direction == "greater" else boot_meds >= 0.0))) / float(n_boot + 1))

    if n_sp <= 30:
        signflip_method = "exact"
        n_perm = 1 << n_sp
        half = n_sp // 2
        a, b = sp_cluster_meds[:half], sp_cluster_meds[half:]
        bits_a = (np.arange(1 << half, dtype=np.uint32)[:, None] >> np.arange(half, dtype=np.uint32)) & 1
        bits_b = (np.arange(1 << (n_sp - half), dtype=np.uint32)[:, None] >> np.arange(n_sp - half, dtype=np.uint32)) & 1
        sums_a = np.where(bits_a == 0, 1.0, -1.0) @ a
        sums_b = np.sort(np.where(bits_b == 0, 1.0, -1.0) @ b)
        obs_sum = float(np.sum(sp_cluster_meds))
        tol = 1e-12 * float(n_sp)
        if direction == "greater":
            ge = int(np.sum(sums_b.size - np.searchsorted(sums_b, obs_sum - tol - sums_a, side="left")))
        else:
            ge = int(np.sum(np.searchsorted(sums_b, obs_sum + tol - sums_a, side="right")))
        p_signflip = float(ge / float(n_perm))
    else:
        signflip_method = "monte_carlo"
        n_mc = max(int(n_boot), 100000)
        t_vals = (rng.choice((-1.0, 1.0), size=(n_mc, n_sp)) @ sp_cluster_meds) / float(n_sp)
        ge = int(np.sum(t_vals >= obs_cluster_mean - 1e-12 if direction == "greater" else t_vals <= obs_cluster_mean + 1e-12))
        p_signflip = float((1 + ge) / float(n_mc + 1))

    return {
        "n_datasets": len(clean), "n_species": n_sp, "min_species_required": int(min_species),
        "sufficient_replication": True, "insufficient_replication_reason": None,
        "ci_estimand": "pooled_dataset_median", "signflip_estimand": "equal_weight_species_cluster_mean_of_medians",
        "signflip_method": signflip_method, "median": obs_med, "mean": obs_mean,
        "cluster_mean_of_medians": obs_cluster_mean, "ci95_lo": ci_lo, "ci95_hi": ci_hi,
        "p_cluster_boot": p_boot, "p_species_signflip": p_signflip,
    }


def holm_bonferroni(p_values: Dict[str, Optional[float]], alpha: float = 0.05) -> Dict[str, Dict[str, Any]]:
    """Step-down Holm-Bonferroni adjustment preserving full family size `m` when endpoints are suppressed."""
    if not (math.isfinite(alpha) and 0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be finite and in (0, 1), got {alpha!r}")
    m = len(p_values)
    entries: List[Tuple[bool, float, str, Optional[float]]] = []
    for key, raw_p in p_values.items():
        if raw_p is None or not math.isfinite(float(raw_p)):
            entries.append((True, 1.0, key, None))
            continue
        p = float(raw_p)
        if not (0.0 <= p <= 1.0):
            raise ValueError(f"p-value for {key!r} must lie in [0, 1], got {raw_p!r}")
        entries.append((False, p, key, p))

    out: Dict[str, Dict[str, Any]] = {}
    running_max = 0.0
    rejected_prefix = True
    for rank, (is_sup, _sp, key, p_val) in enumerate(sorted(entries, key=lambda x: (x[0], x[1], x[2]))):
        thresh = alpha / float(m - rank)
        if is_sup or p_val is None:
            rejected_prefix = False
            out[key] = {"raw_p": None, "holm_p": None, "holm_threshold": thresh, "holm_reject": False, "suppressed_insufficient_replication": True, "rank": rank + 1}
            continue
        adj = min(1.0, max(running_max, p_val * float(m - rank)))
        running_max = adj
        rej = bool(rejected_prefix and p_val <= thresh)
        if not rej:
            rejected_prefix = False
        out[key] = {"raw_p": p_val, "holm_p": adj, "holm_threshold": thresh, "holm_reject": rej, "suppressed_insufficient_replication": False, "rank": rank + 1}
    return out


def load_vivli_unpooled_priors(vivli_7e_tsv: Optional[Path]) -> Dict[str, Dict[str, float]]:
    """Load strictly unpooled per-program Vivli resistance priors (`program -> {dataset: pi_surv}`).

    Reads ONLY Wave 7E-v2's pre-sanitized aggregate TSV (`prevalence_shift_and_clinical_ppv.tsv`).
    NEVER pools across sponsors or programs.
    """
    if vivli_7e_tsv is None or not vivli_7e_tsv.exists():
        return {}
    by_prog: Dict[str, Dict[str, float]] = {}
    with open(vivli_7e_tsv, "rt", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            prog = (row.get("program") or "").strip()
            sp = (row.get("species") or "").strip()
            drug = (row.get("drug") or "").strip()
            r_pct_s = (row.get("surv_r_pct_clsi") or "").strip()
            if not prog or not sp or not drug or r_pct_s in ("", "NA", "nan"):
                continue
            try:
                pi = float(r_pct_s) / 100.0
            except ValueError:
                continue
            if not (0.001 <= pi <= 0.999):
                continue
            sp_sl = "_".join("".join(c if c.isalnum() else "_" for c in sp.lower()).split("_"))
            dr_sl = "_".join("".join(c if c.isalnum() else "_" for c in drug.lower()).split("_"))
            sp_sl = "_".join(p for p in sp_sl.split("_") if p)
            dr_sl = "_".join(p for p in dr_sl.split("_") if p)
            by_prog.setdefault(prog, {})[f"{sp_sl}__{dr_sl}"] = pi
    return by_prog


def sanitize_files_strict(paths: Sequence[Path]) -> None:
    """Enforce `triage_cli.py sanitize --strict` (`exit 0`) on every exported Block T1 artifact."""
    if not SANITIZER_CLI.exists():
        raise FileNotFoundError(f"Missing sanitizer CLI: {SANITIZER_CLI}")
    for path in paths:
        proc = subprocess.run(
            [sys.executable, str(SANITIZER_CLI), "sanitize", "--strict", "--input", str(path)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"STRICT SANITIZER FAILED (exit {proc.returncode}) on {path}:\n"
                f"{proc.stdout}\n{proc.stderr}"
            )


def _fmt(val: Any, digits: int = 4) -> str:
    if val is None:
        return "NA"
    try:
        f = float(val)
    except (TypeError, ValueError):
        return str(val)
    return f"{f:.{digits}f}" if math.isfinite(f) else "NA"


def _strict_unit_float(val: Any) -> Optional[float]:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.integer, np.floating)):
        return None
    f = float(val)
    return f if (math.isfinite(f) and 0.0 <= f <= 1.0) else None


def _require_unit_float(val: Any, label: str) -> float:
    res = _strict_unit_float(val)
    if res is None:
        raise ValueError(f"{label} must be finite numeric in [0, 1] (non-bool), got {val!r}")
    return res


def _require_nonneg_float(val: Any, label: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.integer, np.floating)):
        raise ValueError(f"{label} must be finite non-negative numeric, got {val!r}")
    f = float(val)
    if not math.isfinite(f) or f < 0.0:
        raise ValueError(f"{label} must be finite and >= 0, got {val!r}")
    return f


def _opt_unit_float(val: Any, label: str) -> Optional[float]:
    return None if val is None else _require_unit_float(val, label)


def _opt_nonneg_float(val: Any, label: str) -> Optional[float]:
    return None if val is None else _require_nonneg_float(val, label)


def _require_nonneg_int(val: Any, label: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{label} must be a non-negative integer, got {val!r}")
    return val


def _require_int(val: Any, label: str) -> int:
    if type(val) is not int:
        raise ValueError(f"{label} must be a strict integer, got {val!r}")
    return val


def _check_binary_rates(
    *, label: str, ba: Optional[float] = None, sens: Optional[float] = None, spec: Optional[float] = None,
    vme: Optional[float] = None, me: Optional[float] = None, ppv: Optional[float] = None, npv: Optional[float] = None,
    n_r: Optional[int] = None, n_s: Optional[int] = None,
) -> None:
    if sens is not None and vme is not None and abs((sens + vme) - 1.0) > 1e-6:
        raise ValueError(f"{label} sensitivity + vme != 1.0")
    if spec is not None and me is not None and abs((spec + me) - 1.0) > 1e-6:
        raise ValueError(f"{label} specificity + me != 1.0")
    eff_sens = sens if sens is not None else (1.0 - vme if vme is not None else None)
    eff_spec = spec if spec is not None else (1.0 - me if me is not None else None)
    if ba is not None:
        if eff_sens is not None and eff_spec is not None and abs(ba - 0.5 * (eff_sens + eff_spec)) > 1e-6:
            raise ValueError(f"{label}.balanced_accuracy ({ba}) disagrees with 0.5*(sens+spec)")
        elif eff_sens is not None and eff_spec is None:
            implied = 2.0 * ba - eff_sens
            if not (-1e-6 <= implied <= 1.0 + 1e-6):
                raise ValueError(f"{label}.balanced_accuracy implies out-of-range specificity ({implied:.4f})")
            eff_spec = min(max(implied, 0.0), 1.0)
        elif eff_spec is not None and eff_sens is None:
            implied = 2.0 * ba - eff_spec
            if not (-1e-6 <= implied <= 1.0 + 1e-6):
                raise ValueError(f"{label}.balanced_accuracy implies out-of-range sensitivity ({implied:.4f})")
            eff_sens = min(max(implied, 0.0), 1.0)
    if eff_sens is not None and eff_spec is not None and n_r and n_s:
        tp_f, fn_f = float(n_r) * eff_sens, float(n_r) * (1.0 - eff_sens)
        tn_f, fp_f = float(n_s) * eff_spec, float(n_s) * (1.0 - eff_spec)
        if ppv is not None and (tp_f + fp_f <= 1e-9 or abs(ppv - tp_f / (tp_f + fp_f)) > 1e-5):
            raise ValueError(f"{label}.ppv ({ppv}) disagrees with implied PPV")
        if npv is not None and (tn_f + fn_f <= 1e-9 or abs(npv - tn_f / (tn_f + fn_f)) > 1e-5):
            raise ValueError(f"{label}.npv ({npv}) disagrees with implied NPV")


def _conformal_rates_ok(
    *, n: int, n_r: int, n_s: int, cov: float, cov_r: float, cov_s: float, gap: float, sing: float, abst: float, emp: float,
    vme_c_present: bool, vme_c: Optional[float], me_c_present: bool, me_c: Optional[float],
    vme_all: Optional[float], me_all: Optional[float],
) -> bool:
    if n <= 0 or n_r <= 0 or n_s <= 0 or (n_r + n_s != n):
        return False
    if emp != 0.0 or abs(sing + abst + emp - 1.0) > 1e-6 or cov < abst - 1e-6:
        return False
    if abs(abs(cov_r - cov_s) - gap) > 1e-6 or abs(cov - (n_r * cov_r + n_s * cov_s) / float(n)) > 1e-6:
        return False
    if (vme_all is not None and abs(vme_all - (1.0 - cov_r)) > 1e-6) or (me_all is not None and abs(me_all - (1.0 - cov_s)) > 1e-6):
        return False
    if (vme_c_present and vme_c is None and cov_r < 1.0 - 1e-6) or (me_c_present and me_c is None and cov_s < 1.0 - 1e-6):
        return False
    if vme_c is not None and (vme_c + 1e-6 < 1.0 - cov_r or (sing >= 1.0 - 1e-9 and abs(vme_c - (1.0 - cov_r)) > 1e-6)):
        return False
    if me_c is not None and (me_c + 1e-6 < 1.0 - cov_s or (sing >= 1.0 - 1e-9 and abs(me_c - (1.0 - cov_s)) > 1e-6)):
        return False
    return True


def evaluate_holm_family(
    dataset_rows: Sequence[Dict[str, Any]],
    mic_rows: Sequence[Dict[str, Any]],
    cal_rows: Sequence[Dict[str, Any]],
    *,
    n_boot: int = 10000,
    seed: int = 42,
    min_species: int = MIN_CLUSTER_BOOTSTRAP_SPECIES,
    confirmatory: bool = True,
) -> Dict[str, Any]:
    """Evaluate all 4 pre-registered Block T1 primary hypotheses (`P1`–`P4`) under Holm (`m = 4`)."""
    p1_deltas, p1_sp = [], []
    p2_deltas, p2_sp = [], []
    for r in dataset_rows:
        if confirmatory and r.get("excluded_reason") is not None:
            raise ValueError("Excluded binary dataset row cannot enter confirmatory P1/P2 evaluation")
        if r.get("area4b_ba") is not None and r.get("rev14_gbt_ba") is not None:
            if "n_test_r" not in r or "n_test_s" not in r:
                raise ValueError("P1 requires explicit integer n_test_r and n_test_s denominators")
            nr, ns = _require_nonneg_int(r["n_test_r"], "P1 n_test_r"), _require_nonneg_int(r["n_test_s"], "P1 n_test_s")
            if nr <= 0 or ns <= 0 or ("n_test" in r and r["n_test"] is not None and nr + ns != _require_nonneg_int(r["n_test"], "P1 n_test")):
                raise ValueError("P1 requires positive consistent class denominators")
            v_a4, v_gbt = _require_unit_float(r["area4b_ba"], "P1 area4b_ba"), _require_unit_float(r["rev14_gbt_ba"], "P1 rev14_gbt_ba")
            _check_binary_rates(label="P1 area4b", ba=v_a4, vme=_opt_unit_float(r.get("area4b_vme_050"), "P1 a4 vme"), me=_opt_unit_float(r.get("area4b_me_050"), "P1 a4 me"))
            _check_binary_rates(label="P1 rev14_gbt", ba=v_gbt, vme=_opt_unit_float(r.get("rev14_gbt_vme_050"), "P1 gbt vme"), me=_opt_unit_float(r.get("rev14_gbt_me_050"), "P1 gbt me"))
            p1_deltas.append(v_a4 - v_gbt)
            p1_sp.append(_require_clean_species_slug(r.get("species"), label="P1 species"))
        if r.get("area4b_vme_050") is not None and r.get("rev14_gbt_vme_050") is not None:
            if "n_test_r" not in r:
                raise ValueError("P2 VME requires explicit integer n_test_r denominator")
            nr = _require_nonneg_int(r["n_test_r"], "P2 n_test_r")
            if nr <= 0:
                raise ValueError("P2 VME requires positive n_test_r")
            if confirmatory:
                if "n_test_s" not in r:
                    raise ValueError("Confirmatory P2 VME requires explicit integer n_test_s denominator")
                ns = _require_nonneg_int(r["n_test_s"], "P2 n_test_s")
                if ns <= 0 or ("n_test" in r and r["n_test"] is not None and nr + ns != _require_nonneg_int(r["n_test"], "P2 n_test")):
                    raise ValueError("Confirmatory P2 requires positive consistent both-class denominators")
            v_a4, v_gbt = _require_unit_float(r["area4b_vme_050"], "P2 area4b_vme"), _require_unit_float(r["rev14_gbt_vme_050"], "P2 gbt_vme")
            _check_binary_rates(label="P2 area4b", ba=_opt_unit_float(r.get("area4b_ba"), "P2 a4 ba"), vme=v_a4, me=_opt_unit_float(r.get("area4b_me_050"), "P2 a4 me"))
            _check_binary_rates(label="P2 rev14_gbt", ba=_opt_unit_float(r.get("rev14_gbt_ba"), "P2 gbt ba"), vme=v_gbt, me=_opt_unit_float(r.get("rev14_gbt_me_050"), "P2 gbt me"))
            p2_deltas.append(v_a4 - v_gbt)
            p2_sp.append(_require_clean_species_slug(r.get("species"), label="P2 species"))

    p1_stats = species_clustered_bootstrap_ci(p1_deltas, p1_sp, direction="greater", n_boot=n_boot, seed=seed, min_species=min_species)
    p2_stats = species_clustered_bootstrap_ci(p2_deltas, p2_sp, direction="less", n_boot=n_boot, seed=seed, min_species=min_species)

    p3_nll_deltas, p3_sp_nll, p3_ca_deltas, p3_sp_ca, p3_ea_deltas, p3_sp_ea = [], [], [], [], [], []
    for r in mic_rows:
        if confirmatory:
            if r.get("excluded_reason") is not None or "primary_p3_eligible" not in r:
                raise ValueError("Confirmatory P3 requires non-excluded row with explicit primary_p3_eligible")
            raw_el = r["primary_p3_eligible"]
            if not ((raw_el is True) or (type(raw_el) is int and raw_el == 1)):
                raise ValueError("Ineligible or non-boolean MIC row cannot enter confirmatory P3 evaluation")
            if "n_test_mic" not in r or "n_test_exact" not in r:
                raise ValueError("Confirmatory P3 requires explicit n_test_mic and n_test_exact")
            nm, ne = _require_nonneg_int(r["n_test_mic"], "P3 n_test_mic"), _require_nonneg_int(r["n_test_exact"], "P3 n_test_exact")
            if nm < 100 or ne < 50 or ne > nm:
                raise ValueError(f"Confirmatory P3 row below floor ({nm}/{ne})")
            if any(r.get(k) is None for k in ("area4b_mic_nll", "released_mic_nll", "area4b_mic_ca", "released_mic_ca", "area4b_mic_ea_exact", "released_mic_ea_exact")):
                raise ValueError("Confirmatory P3 row is missing required paired metrics")
        sp_r = _require_clean_species_slug(r.get("species"), label="P3 species")
        if r.get("area4b_mic_nll") is not None and r.get("released_mic_nll") is not None:
            p3_nll_deltas.append(_require_nonneg_float(r["area4b_mic_nll"], "P3 a4 nll") - _require_nonneg_float(r["released_mic_nll"], "P3 rel nll"))
            p3_sp_nll.append(sp_r)
        if r.get("area4b_mic_ca") is not None and r.get("released_mic_ca") is not None:
            v_a4, v_rel = _require_unit_float(r["area4b_mic_ca"], "P3 a4 ca"), _require_unit_float(r["released_mic_ca"], "P3 rel ca")
            for ca_v, vme_k in ((v_a4, "area4b_mic_vme"), (v_rel, "released_mic_vme")):
                vme_v = _opt_unit_float(r.get(vme_k), f"P3.{vme_k}")
                if vme_v is not None and ((ca_v >= 1.0 - 1e-9 and vme_v > 1e-6) or (ca_v <= 1e-9 and vme_v < 1.0 - 1e-6)):
                    raise ValueError(f"P3 incompatible ca={ca_v} and {vme_k}={vme_v}")
            p3_ca_deltas.append(v_a4 - v_rel)
            p3_sp_ca.append(sp_r)
        if r.get("area4b_mic_ea_exact") is not None and r.get("released_mic_ea_exact") is not None:
            p3_ea_deltas.append(_require_unit_float(r["area4b_mic_ea_exact"], "P3 a4 ea") - _require_unit_float(r["released_mic_ea_exact"], "P3 rel ea"))
            p3_sp_ea.append(sp_r)
    p3_nll_stats = species_clustered_bootstrap_ci(p3_nll_deltas, p3_sp_nll, direction="less", n_boot=n_boot, seed=seed, min_species=min_species)
    p3_ca_stats = species_clustered_bootstrap_ci(p3_ca_deltas, p3_sp_ca, direction="greater", n_boot=n_boot, seed=seed, min_species=min_species)
    p3_ea_stats = species_clustered_bootstrap_ci(p3_ea_deltas, p3_sp_ea, direction="greater", n_boot=n_boot, seed=seed, min_species=min_species)

    p4_ece_rel, p4_sp, lswc_covs, mond_gaps = [], [], [], []
    diag_oracle_ece_rel, diag_oracle_sp = [], []
    n_cal_legacy_unverified = n_cal_invalid_ece = 0
    for r in cal_rows:
        if confirmatory and r.get("excluded_reason") is not None:
            raise ValueError("Excluded calibration row cannot enter confirmatory P4 evaluation")
        e_raw, e_blind, e_oracle = r.get("ece_raw"), r.get("ece_platt_blind"), r.get("ece_platt_bayes_oracle_diagnostic")
        raw_f, oracle_f = _strict_unit_float(e_raw), _strict_unit_float(e_oracle)
        if raw_f is not None and raw_f > 1e-9 and oracle_f is not None:
            diag_oracle_ece_rel.append((raw_f - oracle_f) / raw_f)
            diag_oracle_sp.append(str(r["species"]))
        if r.get("conformal_blind_verified") is not True or r.get("calibration_blind_verified") is not True:
            n_cal_legacy_unverified += 1
            continue
        if isinstance(e_raw, bool) or isinstance(e_blind, bool):
            raise ValueError("P4 calibration ECE values must be numeric in [0, 1], not bool")
        blind_f = _strict_unit_float(e_blind)
        if raw_f is None or raw_f <= 1e-9 or blind_f is None:
            n_cal_invalid_ece += 1
            continue
        vme_all_raw = r["conformal_vme_all_a10"] if "conformal_vme_all_a10" in r else r.get("vme_all")
        me_all_raw = r["conformal_me_all_a10"] if "conformal_me_all_a10" in r else r.get("me_all")
        ckeys = ("lswc_cov_a10", "mondrian_abs_gap_a10", "mondrian_cov_r_a10", "mondrian_cov_s_a10", "lswc_singleton_a10", "lswc_abstain_a10", "conformal_empty_rate_a10")
        raw_req = [r.get(k) for k in ckeys]
        vc_raw, mc_raw = r.get("conformal_vme_called_a10"), r.get("conformal_me_called_a10")
        if any(isinstance(v, bool) for v in (*raw_req, vc_raw, mc_raw, vme_all_raw, me_all_raw)):
            raise ValueError("P4 conformal metrics must be numeric in [0, 1], not bool")
        req_f = [_strict_unit_float(v) for v in raw_req]
        opt_f = [(_strict_unit_float(v) if v is not None else None) for v in (vc_raw, mc_raw, vme_all_raw, me_all_raw)]
        opt_ok = all((rv is None or fv is not None) for rv, fv in zip((vc_raw, mc_raw, vme_all_raw, me_all_raw), opt_f))
        n_t, n_r, n_s = r.get("n_test"), r.get("n_test_r"), r.get("n_test_s")
        if (
            not opt_ok or any(v is None for v in req_f)
            or type(n_t) is not int or type(n_r) is not int or type(n_s) is not int
            or not _conformal_rates_ok(
                n=n_t, n_r=n_r, n_s=n_s, cov=req_f[0], gap=req_f[1], cov_r=req_f[2], cov_s=req_f[3],
                sing=req_f[4], abst=req_f[5], emp=req_f[6],
                vme_c_present=bool(r.get("conformal_vme_called_present_a10", "conformal_vme_called_a10" in r)), vme_c=opt_f[0],
                me_c_present=bool(r.get("conformal_me_called_present_a10", "conformal_me_called_a10" in r)), me_c=opt_f[1],
                vme_all=opt_f[2], me_all=opt_f[3],
            )
        ):
            n_cal_legacy_unverified += 1
            continue
        p4_ece_rel.append((raw_f - blind_f) / raw_f)
        p4_sp.append(_require_clean_species_slug(r.get("species"), label="P4 species"))
        lswc_covs.append(req_f[0])
        mond_gaps.append(req_f[1])

    p4_stats = species_clustered_bootstrap_ci(p4_ece_rel, p4_sp, direction="greater", n_boot=n_boot, seed=seed, min_species=min_species)
    p4_conf_sp = len(set(p4_sp))
    p4_conf_suff = bool(p4_conf_sp >= min_species and len(lswc_covs) > 0)
    med_cov = float(np.median(lswc_covs)) if lswc_covs else None
    med_gap = float(np.median(mond_gaps)) if mond_gaps else None

    holm = holm_bonferroni({
        "P1_binary_delta_ba": p1_stats["p_species_signflip"],
        "P2_binary_delta_vme": p2_stats["p_species_signflip"],
        "P3_mic_interval_nll": p3_nll_stats["p_species_signflip"],
        "P4_clinical_ece_reduction": p4_stats["p_species_signflip"],
    }, alpha=0.05)

    p1_pass = bool(confirmatory and p1_stats["sufficient_replication"] and holm["P1_binary_delta_ba"]["holm_reject"] and p1_stats["median"] is not None and p1_stats["median"] >= 0.020 and p1_stats["ci95_lo"] is not None and p1_stats["ci95_lo"] > 0.0)
    p2_noninf = bool(confirmatory and p2_stats["sufficient_replication"] and p2_stats["ci95_hi"] is not None and math.isfinite(p2_stats["ci95_hi"]) and p2_stats["ci95_hi"] <= 0.0 and p2_stats["p_species_signflip"] is not None and p2_stats["p_species_signflip"] <= 0.025)
    p2_sup = bool(confirmatory and p2_stats["sufficient_replication"] and holm["P2_binary_delta_vme"]["holm_reject"] and p2_noninf)
    p3_suff = bool(p3_nll_stats["sufficient_replication"] and p3_ca_stats["sufficient_replication"] and p3_ea_stats["sufficient_replication"])
    p3_pass = bool(confirmatory and p3_suff and holm["P3_mic_interval_nll"]["holm_reject"] and p3_ca_stats["median"] is not None and p3_ca_stats["median"] >= 0.010 and p3_ea_stats["median"] is not None and p3_ea_stats["median"] >= -0.010)
    p4_suff = bool(p4_stats["sufficient_replication"] and p4_conf_suff and len(p4_ece_rel) == len(lswc_covs) == len(mond_gaps) and len(p4_ece_rel) > 0)
    p4_pass = bool(confirmatory and p4_suff and holm["P4_clinical_ece_reduction"]["holm_reject"] and p4_stats["median"] is not None and p4_stats["median"] >= 0.25 and med_cov is not None and (0.87 <= med_cov <= 0.93) and med_gap is not None and (0.0 <= med_gap <= 0.05))

    return {
        "confirmatory": bool(confirmatory),
        "descriptive_sensitivity_only": not bool(confirmatory),
        "holm_p_source": "p_species_signflip",
        "p2_noninf_rule": "unadjusted_safety_gate: ci95_hi <= 0.0 and p_species_signflip <= 0.025 (separate from Holm FWER)",
        "min_bootstrap_species": int(min_species),
        "holm_family": holm,
        "P1": {**p1_stats, "preregistered_pass": p1_pass},
        "P2": {**p2_stats, "non_inferiority_pass": p2_noninf, "non_inferiority_holm_adjusted": False, "superiority_pass": p2_sup, "preregistered_holm_pass": p2_sup},
        "P3": {"interval_nll": p3_nll_stats, "ca": p3_ca_stats, "ea_exact": p3_ea_stats, "sufficient_replication": p3_suff, "preregistered_pass": p3_pass},
        "P4": {
            "ece_source": "platt_050", "oracle_prevalence_used": False, "relative_ece_reduction": p4_stats,
            "conformal_n_datasets": len(lswc_covs), "conformal_n_species": p4_conf_sp,
            "conformal_sufficient_replication": p4_conf_suff,
            "n_legacy_unverified_conformal_excluded": n_cal_legacy_unverified, "n_invalid_ece_excluded": n_cal_invalid_ece,
            "median_lswc_cov_alpha10": med_cov, "median_mondrian_abs_gap_alpha10": med_gap,
            "sufficient_replication": p4_suff, "preregistered_pass": p4_pass,
        },
        "diagnostics_nonconfirmatory": {
            "prevalence_shift_ece_reduction": {
                "in_holm_family": False, "oracle_prevalence_used": True, "ece_source": "platt_bayes_native_3to1",
                "n_datasets": len(diag_oracle_ece_rel), "n_species": len(set(diag_oracle_sp)),
                "median": float(np.median(diag_oracle_ece_rel)) if diag_oracle_ece_rel else None,
                "mean": float(np.mean(diag_oracle_ece_rel)) if diag_oracle_ece_rel else None,
            },
        },
        "vivli_acknowledgment": VIVLI_ACKNOWLEDGMENT,
    }


def _validate_binary_metrics_block(
    block: Dict[str, Any], *, label: str, expected_n: int, expected_n_r: int, expected_n_s: int,
    has_class_counts: bool, require_denominators: bool = False,
) -> Tuple[bool, int, int]:
    if require_denominators and any(k not in block or block[k] is None for k in ("n", "n_r", "n_s")):
        raise ValueError(f"{label} is missing required denominator(s) n/n_r/n_s")
    if "n" in block and _require_nonneg_int(block["n"], f"{label}.n") != expected_n:
        raise ValueError(f"{label}.n disagrees with slice n ({expected_n})")
    if ("n_r" in block) != ("n_s" in block):
        raise ValueError(f"{label} must report both 'n_r' and 'n_s' together")

    eff_cls, eff_nr, eff_ns = has_class_counts, expected_n_r, expected_n_s
    if "n_r" in block and "n_s" in block:
        av_nr, av_ns = _require_nonneg_int(block["n_r"], f"{label}.n_r"), _require_nonneg_int(block["n_s"], f"{label}.n_s")
        if av_nr + av_ns != expected_n or (has_class_counts and (av_nr != expected_n_r or av_ns != expected_n_s)):
            raise ValueError(f"{label} class denominators ({av_nr}, {av_ns}) inconsistent with slice")
        eff_cls, eff_nr, eff_ns = True, av_nr, av_ns

    rates = {k: _opt_unit_float(block.get(k), f"{label}.{k}") for k in ("balanced_accuracy", "sensitivity", "specificity", "vme", "me", "ppv", "npv", "brier", "ece")}
    logloss = _opt_nonneg_float(block.get("log_loss"), f"{label}.log_loss")
    if expected_n == 0 and any(v is not None for v in (*rates.values(), logloss)):
        raise ValueError(f"{label} reports non-null metrics despite n=0")
    if eff_cls and eff_nr == 0 and any(rates[k] is not None for k in ("balanced_accuracy", "sensitivity", "vme")):
        raise ValueError(f"{label} reports BA/sensitivity/VME with n_r=0")
    if eff_cls and eff_ns == 0 and any(rates[k] is not None for k in ("balanced_accuracy", "specificity", "me")):
        raise ValueError(f"{label} reports BA/specificity/ME with n_s=0")

    if any(k in block for k in ("tp", "fn", "fp", "tn")):
        if any(k not in block for k in ("tp", "fn", "fp", "tn")):
            raise ValueError(f"{label} has partial confusion counts")
        tp, fn = _require_nonneg_int(block["tp"], f"{label}.tp"), _require_nonneg_int(block["fn"], f"{label}.fn")
        fp, tn = _require_nonneg_int(block["fp"], f"{label}.fp"), _require_nonneg_int(block["tn"], f"{label}.tn")
        c_nr, c_ns = tp + fn, tn + fp
        if c_nr + c_ns != expected_n or (eff_cls and (c_nr != eff_nr or c_ns != eff_ns)):
            raise ValueError(f"{label} confusion counts disagree with denominators")
        eff_cls, eff_nr, eff_ns = True, c_nr, c_ns
        if c_nr == 0 and any(rates[k] is not None for k in ("balanced_accuracy", "sensitivity", "vme")):
            raise ValueError(f"{label} reports BA/sensitivity/VME with tp+fn=0")
        if c_ns == 0 and any(rates[k] is not None for k in ("balanced_accuracy", "specificity", "me")):
            raise ValueError(f"{label} reports BA/specificity/ME with tn+fp=0")
        if c_nr > 0 and ((rates["sensitivity"] is not None and abs(rates["sensitivity"] - tp / float(c_nr)) > 1e-6) or (rates["vme"] is not None and abs(rates["vme"] - fn / float(c_nr)) > 1e-6)):
            raise ValueError(f"{label} sensitivity/vme disagrees with confusion counts")
        if c_ns > 0 and ((rates["specificity"] is not None and abs(rates["specificity"] - tn / float(c_ns)) > 1e-6) or (rates["me"] is not None and abs(rates["me"] - fp / float(c_ns)) > 1e-6)):
            raise ValueError(f"{label} specificity/me disagrees with confusion counts")
        if c_nr > 0 and c_ns > 0 and rates["balanced_accuracy"] is not None and abs(rates["balanced_accuracy"] - 0.5 * (tp / float(c_nr) + tn / float(c_ns))) > 1e-6:
            raise ValueError(f"{label}.balanced_accuracy disagrees with confusion counts")
        if rates["ppv"] is not None and (tp + fp == 0 or abs(rates["ppv"] - tp / float(tp + fp)) > 1e-6):
            raise ValueError(f"{label}.ppv disagrees with confusion counts")
        if rates["npv"] is not None and (tn + fn == 0 or abs(rates["npv"] - tn / float(tn + fn)) > 1e-6):
            raise ValueError(f"{label}.npv disagrees with confusion counts")

    _check_binary_rates(
        label=label, ba=rates["balanced_accuracy"], sens=rates["sensitivity"], spec=rates["specificity"],
        vme=rates["vme"], me=rates["me"], ppv=rates["ppv"], npv=rates["npv"],
        n_r=eff_nr if eff_cls else None, n_s=eff_ns if eff_cls else None,
    )
    return eff_cls, eff_nr, eff_ns


def _reconcile_duplicate_binary_blocks(lhs: Dict[str, Any], rhs: Dict[str, Any], *, label: str, n: int, n_r: int, n_s: int) -> None:
    int_keys = ("n", "n_r", "n_s", "tp", "fn", "fp", "tn")
    float_keys = ("ece", "balanced_accuracy", "sensitivity", "specificity", "vme", "me", "ppv", "npv", "brier", "log_loss")
    for k in int_keys + float_keys:
        if k in lhs and k in rhs:
            if (lhs[k] is None) != (rhs[k] is None):
                raise ValueError(f"{label}: contradictory null/non-null duplicate field {k!r}")
            if lhs[k] is not None:
                if (k in int_keys and lhs[k] != rhs[k]) or (k in float_keys and abs(float(lhs[k]) - float(rhs[k])) > 1e-6):
                    raise ValueError(f"{label}: contradictory duplicate field {k!r} ({lhs[k]} vs {rhs[k]})")
    merged = {k: (lhs[k] if k in lhs and lhs[k] is not None else rhs[k]) for k in int_keys + float_keys if (k in lhs and lhs[k] is not None) or (k in rhs and rhs[k] is not None)}
    if merged:
        _validate_binary_metrics_block(merged, label=label, expected_n=n, expected_n_r=n_r, expected_n_s=n_s, has_class_counts=True)


def _validate_mic_arm_block(
    arm_obj: Dict[str, Any], *, label: str, max_n: int, max_exact: Optional[int], bp_present: bool, bp_raw: Optional[int],
    bin_dc_n: int, bin_dc_nr: int, bin_dc_ns: int, is_paired: bool, paired_n_mic: int, paired_n_exact: int,
    raw_n_mic_raw: Optional[int] = None,
) -> Optional[Tuple[int, float, float]]:
    if not isinstance(arm_obj, dict):
        raise ValueError(f"{label} must be a JSON object")
    if not arm_obj:
        return None
    opt_i = lambda k: (_require_nonneg_int(arm_obj[k], f"{label}.{k}") if (k in arm_obj and arm_obj[k] is not None) else None)
    n_mic, n_exact, n_ca, n_nll = opt_i("n_mic"), opt_i("n_exact"), opt_i("n_ca"), opt_i("n_nll")
    interval_nll = _opt_nonneg_float(arm_obj.get("interval_nll"), f"{label}.interval_nll")
    nll_exact = _opt_nonneg_float(arm_obj.get("nll_exact"), f"{label}.nll_exact")
    nll_censored = _opt_nonneg_float(arm_obj.get("nll_censored"), f"{label}.nll_censored")
    hinge_mae = _opt_nonneg_float(arm_obj.get("hinge_mae"), f"{label}.hinge_mae")
    ca = _opt_unit_float(arm_obj.get("ca"), f"{label}.ca")
    ea_exact = _opt_unit_float(arm_obj.get("ea_exact"), f"{label}.ea_exact")
    ea_all = _opt_unit_float(arm_obj.get("ea_all"), f"{label}.ea_all")
    vme = _opt_unit_float(arm_obj.get("vme"), f"{label}.vme")
    me = _opt_unit_float(arm_obj.get("me"), f"{label}.me")

    for cv in (n_mic, n_ca, n_nll):
        if cv is not None and cv > max_n:
            raise ValueError(f"{label} count ({cv}) exceeds upper bound ({max_n})")
    if n_exact is not None and (n_exact > (max_exact if max_exact is not None else max_n) or (n_mic is not None and n_exact > n_mic)):
        raise ValueError(f"{label}.n_exact ({n_exact}) exceeds upper bound")
    if is_paired:
        if (n_mic is not None and n_mic != paired_n_mic) or (n_exact is not None and n_exact != paired_n_exact) or (n_nll is not None and n_nll != paired_n_mic):
            raise ValueError(f"{label} counts disagree with paired cohort totals ({paired_n_mic}/{paired_n_exact})")
        if n_ca is not None and ((bp_present and bp_raw is not None) or (not bp_present and n_ca > 0)) and n_ca != paired_n_mic:
            raise ValueError(f"{label}.n_ca disagrees with paired cohort total")
    if n_mic is not None and ((n_ca is not None and n_ca > n_mic) or (n_nll is not None and n_nll != n_mic) or (bp_present and bp_raw is not None and n_ca is not None and n_ca != n_mic)):
        raise ValueError(f"{label} inconsistent n_mic/n_ca/n_nll")

    aux_implied_exact: Optional[int] = None
    if (not is_paired) and raw_n_mic_raw is not None and n_mic is not None:
        lo_ex, hi_ex = max(0, paired_n_exact - (raw_n_mic_raw - n_mic)), min(n_mic, paired_n_exact + (raw_n_mic_raw - paired_n_mic))
        if n_exact is not None and not (lo_ex <= n_exact <= hi_ex):
            raise ValueError(f"{label}.n_exact ({n_exact}) outside shared cohort exact bounds [{lo_ex}, {hi_ex}]")
        if lo_ex == hi_ex:
            aux_implied_exact = lo_ex

    if bp_present and bp_raw is None and ((n_ca not in (None, 0)) or any(v is not None for v in (ca, vme, me))):
        raise ValueError(f"{label} reports clinical breakpoint metrics with breakpoint_r_above=null")

    all_m = (interval_nll, nll_exact, nll_censored, hinge_mae, ca, ea_exact, ea_all, vme, me)
    if (n_mic == 0 or max_n == 0 or (is_paired and paired_n_mic == 0)) and any(v is not None for v in all_m):
        raise ValueError(f"{label} reports non-null metrics with zero MIC observations")
    if (n_nll == 0 and any(v is not None for v in (interval_nll, nll_exact, nll_censored))) or (n_ca == 0 and any(v is not None for v in (ca, vme, me))):
        raise ValueError(f"{label} reports non-null metrics with zero n_nll/n_ca")
    if (n_exact == 0 or max_exact == 0 or (is_paired and paired_n_exact == 0)) and any(v is not None for v in (ea_exact, nll_exact)):
        raise ValueError(f"{label} reports exact-MIC metrics with n_exact=0")
    if any(v is not None for v in all_m) and (n_mic is None or n_mic <= 0):
        raise ValueError(f"{label} exports metrics without positive n_mic")
    if any(v is not None for v in (interval_nll, nll_exact, nll_censored)) and (n_nll is None or n_nll <= 0):
        raise ValueError(f"{label} exports NLL metrics without positive n_nll")
    if any(v is not None for v in (ea_exact, nll_exact)) and (n_exact is None or n_exact <= 0):
        raise ValueError(f"{label} exports exact metrics without positive n_exact")
    if nll_censored is not None and (n_mic is None or n_exact is None or n_mic - n_exact <= 0):
        raise ValueError(f"{label} exports nll_censored without positive censored support")
    if any(v is not None for v in (ca, vme, me)) and (n_ca is None or n_ca <= 0):
        raise ValueError(f"{label} exports CA/VME/ME without positive n_ca")

    eff_nm = n_mic if n_mic is not None else (paired_n_mic if is_paired else None)
    eff_ne = n_exact if n_exact is not None else (aux_implied_exact if aux_implied_exact is not None else (paired_n_exact if is_paired else None))
    if eff_nm is not None and eff_ne is not None and eff_nm > 0:
        eff_nc = eff_nm - eff_ne
        if eff_nc == 0 and nll_censored is not None:
            raise ValueError(f"{label} reports nll_censored despite zero censored observations")
        if interval_nll is not None and nll_exact is not None and nll_censored is not None:
            if abs(interval_nll - (eff_ne * nll_exact + eff_nc * nll_censored) / float(eff_nm)) > 1e-5:
                raise ValueError(f"{label}.interval_nll disagrees with weighted component NLL")
        elif interval_nll is not None and nll_exact is not None and ((eff_nc == 0 and abs(interval_nll - nll_exact) > 1e-5) or (eff_ne > 0 and eff_nm * interval_nll < eff_ne * nll_exact - 1e-5)):
            raise ValueError(f"{label}.interval_nll infeasible given nll_exact")
        elif interval_nll is not None and nll_censored is not None and ((eff_ne == 0 and abs(interval_nll - nll_censored) > 1e-5) or (eff_nc > 0 and eff_nm * interval_nll < eff_nc * nll_censored - 1e-5)):
            raise ValueError(f"{label}.interval_nll infeasible given nll_censored")
        if ea_all is not None and ea_exact is not None and not (eff_ne * ea_exact - 1e-5 <= eff_nm * ea_all <= eff_ne * ea_exact + eff_nc + 1e-5):
            raise ValueError(f"{label}.ea_all infeasible given ea_exact")

    eff_n_ca = n_ca if n_ca is not None else eff_nm
    if eff_n_ca is not None and eff_n_ca > 0:
        lo_nr, hi_nr = float(max(0, eff_n_ca - bin_dc_ns)), float(min(eff_n_ca, bin_dc_nr))
        if vme is not None:
            if bin_dc_nr == 0:
                raise ValueError(f"{label} reports vme with n_r=0")
            lo_nr = max(lo_nr, 1.0)
        if me is not None:
            if bin_dc_ns == 0:
                raise ValueError(f"{label} reports me with n_s=0")
            hi_nr = min(hi_nr, float(eff_n_ca - 1))
        if ca is not None:
            err = 1.0 - ca
            if vme is not None and me is not None:
                if not (min(vme, me) - 1e-6 <= err <= max(vme, me) + 1e-6):
                    raise ValueError(f"{label} 1-ca outside [min(vme,me), max(vme,me)]")
                if abs(vme - me) > 1e-9:
                    imp = eff_n_ca * (err - me) / (vme - me)
                    lo_nr, hi_nr = max(lo_nr, imp - 1e-3), min(hi_nr, imp + 1e-3)
            for rv in (vme, me):
                if rv is not None and ((ca >= 1.0 - 1e-9 and rv > 1e-6) or (ca <= 1e-9 and rv < 1.0 - 1e-6)):
                    raise ValueError(f"{label} contradictory ca={ca} vs vme/me={rv}")
            if eff_n_ca == bin_dc_n and vme is not None and me is not None and abs(err - (bin_dc_nr * vme + bin_dc_ns * me) / float(eff_n_ca)) > 1e-5:
                raise ValueError(f"{label} 1-ca disagrees with class-weighted VME/ME")
        if lo_nr > hi_nr + 1e-4:
            raise ValueError(f"{label} CA/VME/ME admit no feasible resistant count")
        return (eff_n_ca, lo_nr, hi_nr)
    return None


def _extract_verified_blind_conformal_a10(
    conformal_native: Any, *, expected_n: Optional[int] = None, expected_n_r: Optional[int] = None, expected_n_s: Optional[int] = None,
) -> Tuple[bool, Dict[str, Any]]:
    """Verify blind Area 4B-v2 `nonempty_mondrian` conformal metadata at `alpha = 0.10`."""
    if not isinstance(conformal_native, dict):
        return False, {}
    if conformal_native.get("policy") == "nonempty_mondrian" and conformal_native.get("oracle_prevalence_used") is False and conformal_native.get("online_aci_enabled") is False and isinstance(conformal_native.get("by_alpha"), dict):
        a10_wrap = conformal_native["by_alpha"].get("a10")
        a10_v2 = a10_wrap.get("nonempty_mondrian") if isinstance(a10_wrap, dict) else None
        if isinstance(a10_v2, dict):
            ar, as_ = _strict_unit_float(a10_v2.get("alpha_r")), _strict_unit_float(a10_v2.get("alpha_s"))
            req = [_strict_unit_float(a10_v2.get(k)) for k in ("coverage", "cov_r", "cov_s", "class_gap", "empty_rate", "singleton_rate", "abstain_rate")]
            opt_raw = [a10_v2.get(k) for k in ("vme_called", "me_called", "vme_all", "me_all")]
            opt_f = [(_strict_unit_float(v) if v is not None else None) for v in opt_raw]
            if (
                a10_v2.get("mode") == "nonempty_mondrian"
                and ar is not None and as_ is not None and abs(ar - PRIMARY_ALPHA) <= 1e-9 and abs(as_ - PRIMARY_ALPHA) <= 1e-9
                and all(v is not None for v in req) and all((rv is None or fv is not None) for rv, fv in zip(opt_raw, opt_f))
                and type(a10_v2.get("n")) is int and type(expected_n) is int and type(expected_n_r) is int and type(expected_n_s) is int
                and a10_v2["n"] == expected_n
                and _conformal_rates_ok(
                    n=expected_n, n_r=expected_n_r, n_s=expected_n_s, cov=req[0], cov_r=req[1], cov_s=req[2], gap=req[3],
                    emp=req[4], sing=req[5], abst=req[6],
                    vme_c_present=("vme_called" in a10_v2), vme_c=opt_f[0], me_c_present=("me_called" in a10_v2), me_c=opt_f[1],
                    vme_all=opt_f[2], me_all=opt_f[3],
                )
            ):
                return True, {
                    "lswc_cov_a10": req[0], "mondrian_cov_r_a10": req[1], "mondrian_cov_s_a10": req[2],
                    "mondrian_abs_gap_a10": req[3], "conformal_empty_rate_a10": req[4], "lswc_singleton_a10": req[5], "lswc_abstain_a10": req[6],
                    "conformal_vme_called_a10": opt_raw[0], "conformal_me_called_a10": opt_raw[1],
                    "conformal_vme_called_present_a10": ("vme_called" in a10_v2), "conformal_me_called_present_a10": ("me_called" in a10_v2),
                    "conformal_vme_all_a10": opt_f[2], "conformal_me_all_a10": opt_f[3],
                }
    c10 = conformal_native.get("a10", {}) if isinstance(conformal_native.get("a10"), dict) else {}
    lswc = c10.get("lswc", {}) if isinstance(c10.get("lswc"), dict) else {}
    mond = c10.get("mondrian", {}) if isinstance(c10.get("mondrian"), dict) else {}
    return False, {
        "lswc_cov_a10": lswc.get("marginal_cov"), "mondrian_cov_r_a10": mond.get("cov_r"), "mondrian_cov_s_a10": mond.get("cov_s"),
        "mondrian_abs_gap_a10": mond.get("mondrian_abs_gap"), "lswc_singleton_a10": lswc.get("singleton_rate"),
        "lswc_abstain_a10": lswc.get("abstention_rate"), "conformal_empty_rate_a10": mond.get("empty_rate"),
        "conformal_vme_called_a10": None, "conformal_me_called_a10": None,
        "conformal_vme_called_present_a10": False, "conformal_me_called_present_a10": False,
        "conformal_vme_all_a10": None, "conformal_me_all_a10": None,
    }


def aggregate_species_reports(
    species_jsons: Sequence[Path],
    out_dir: Path,
    *,
    frozen_commit_sha: str,
    expected_species: Sequence[str],
    expected_binary_datasets: Sequence[str],
    expected_mic_datasets: Sequence[str],
    n_boot: int = 10000,
    seed: int = 42,
    min_bootstrap_species: int = MIN_CLUSTER_BOOTSTRAP_SPECIES,
) -> Dict[str, Any]:
    """Aggregate zero-ID per-species Block T1 JSON outputs into pre-registered tables and Holm verdicts."""
    validated_sha = validate_commit_sha(frozen_commit_sha)
    if isinstance(min_bootstrap_species, bool) or not isinstance(min_bootstrap_species, int) or min_bootstrap_species < MIN_CLUSTER_BOOTSTRAP_SPECIES:
        raise ValueError(f"min_bootstrap_species must be an integer >= {MIN_CLUSTER_BOOTSTRAP_SPECIES}")

    exp_sp = tuple(_require_clean_species_slug(s, label="expected_species") for s in _validate_unique_nonempty_strings(expected_species, label="expected_species"))
    exp_bin_ds = _validate_unique_nonempty_strings(expected_binary_datasets, label="expected_binary_datasets")
    exp_mic_ds = _validate_unique_nonempty_strings(expected_mic_datasets, label="expected_mic_datasets", allow_empty_collection=True)
    exp_sp_set = set(exp_sp)
    for manifest_label, ds_list in (("expected_binary_datasets", exp_bin_ds), ("expected_mic_datasets", exp_mic_ds)):
        for ds_id in ds_list:
            if "__" not in ds_id or ds_id.split("__", 1)[0] not in exp_sp_set or not ds_id.split("__", 1)[1]:
                raise ValueError(f"{manifest_label} entry {ds_id!r} invalid or species prefix not in expected_species")
    if set(exp_mic_ds) - set(exp_bin_ds):
        raise ValueError(f"expected_mic_datasets must be a subset of expected_binary_datasets: {sorted(set(exp_mic_ds) - set(exp_bin_ds))}")
    if not species_jsons:
        raise ValueError("species_jsons must be non-empty")

    docs: List[Dict[str, Any]] = []
    seen_species, seen_binary_ds, seen_mic_ds, eval_modes = set(), set(), set(), set()
    for p in sorted(species_jsons):
        doc = _json_loads_strict(Path(p).read_text(encoding="utf-8"))
        if not isinstance(doc, dict):
            raise ValueError(f"Species report {Path(p).name!r} must be a JSON object")
        sp = _require_clean_species_slug(doc.get("species"), label=f"{Path(p).name}.species")
        if sp in seen_species:
            raise ValueError(f"Duplicate species report entry: {sp!r}")
        seen_species.add(sp)
        if validate_commit_sha(doc.get("producer_commit_sha")) != validated_sha:
            raise ValueError(f"Species report {sp!r} producer_commit_sha does not match frozen_commit_sha")
        ev_mode = doc.get("evaluation_mode")
        if ev_mode not in VALID_EVALUATION_MODES:
            raise ValueError(f"Species report {sp!r} has invalid evaluation_mode={ev_mode!r}")
        eval_modes.add(str(ev_mode))
        for list_key, seen_set, kind_lbl in (("datasets", seen_binary_ds, "Binary"), ("mic_datasets", seen_mic_ds, "MIC")):
            raw_list = doc.get(list_key, [])
            if not isinstance(raw_list, list):
                raise ValueError(f"Species report {sp!r} {list_key!r} must be a list")
            for item in raw_list:
                if not isinstance(item, dict) or not isinstance(item.get("dataset"), str) or not item["dataset"].strip():
                    raise ValueError(f"Species report {sp!r} malformed {kind_lbl} dataset entry")
                ds_id = item["dataset"]
                if ds_id != ds_id.strip() or "__" not in ds_id:
                    raise ValueError(f"{kind_lbl} dataset {ds_id!r} must follow '<species_slug>__<drug_slug>'")
                prefix, drug = ds_id.split("__", 1)
                if not drug or prefix != sp:
                    raise ValueError(f"{kind_lbl} dataset {ds_id!r} species prefix disagrees with {sp!r}")
                if ("species" in item and item["species"] != sp) or ("drug" in item and item["drug"] != drug):
                    raise ValueError(f"{kind_lbl} dataset {ds_id!r} species/drug field disagrees with ID")
                if ds_id in seen_set:
                    raise ValueError(f"Duplicate {kind_lbl} dataset entry across reports: {ds_id!r}")
                seen_set.add(ds_id)
        docs.append(doc)

    if len(eval_modes) != 1:
        raise ValueError(f"Mixed evaluation_mode across species reports is forbidden: {sorted(eval_modes)}")
    evaluation_mode = next(iter(eval_modes))
    for name, exp_s, obs_s in (("Species", set(exp_sp), seen_species), ("Binary dataset", set(exp_bin_ds), seen_binary_ds), ("MIC dataset", set(exp_mic_ds), seen_mic_ds)):
        if exp_s != obs_s:
            raise ValueError(f"{name} manifest mismatch: missing={sorted(exp_s - obs_s)}, unexpected={sorted(obs_s - exp_s)}")

    out_dir.mkdir(parents=True, exist_ok=True)
    ds_flat, ds_unfiltered, ds_without_i, ds_first_second = [], [], [], []
    mic_primary, mic_all, cal_native, vivli_rows, dedup_rows, catv2_rows = [], [], [], [], [], []
    excluded_binary_datasets, excluded_mic_datasets = [], []
    arm_keys = ("area4b_full_050", "area4b_platt_050", "area4b_block0_kg_plus_b1_050", "rev14_gbt", "rev14_rf", "rev14_lasso", "rev14_scm", "rev14_cart", "area4b_block1_050", "area4b_block12_050", "known_gene_v1", "known_gene_v2")

    for doc in docs:
        sp = _require_clean_species_slug(doc["species"])
        binary_dc_counts: Dict[str, Tuple[int, int, int]] = {}
        sp_u = _require_nonneg_int(doc.get("n_t1_unique_genomes", 0), f"{sp}.n_t1_unique_genomes")
        sp_f = _require_nonneg_int(doc.get("n_t1_fetched", 0), f"{sp}.n_t1_fetched")
        sp_c = _require_nonneg_int(doc.get("n_t1_dedup_clean_genomes", 0), f"{sp}.n_t1_dedup_clean_genomes")
        if sp_f > sp_u or sp_c > sp_f:
            raise ValueError(f"Species report {sp!r} inconsistent quarantine counts ({sp_c}/{sp_f}/{sp_u})")
        dsum = doc.get("dedup_summary", {})
        if not isinstance(dsum, dict):
            raise ValueError(f"Species report {sp!r} dedup_summary must be a JSON object")
        if ("n_screened" in dsum and _require_nonneg_int(dsum["n_screened"], f"{sp}.n_screened") != sp_f) or ("n_clean" in dsum and _require_nonneg_int(dsum["n_clean"], f"{sp}.n_clean") != sp_c):
            raise ValueError(f"Species report {sp!r} dedup_summary disagrees with species totals")
        cbc = dsum.get("counts_by_class", {})
        if not isinstance(cbc, dict):
            raise ValueError(f"Species report {sp!r} counts_by_class must be a JSON object")
        if cbc and (sum(_require_nonneg_int(v, f"{sp}.cbc.{k}") for k, v in cbc.items()) != sp_f or _require_nonneg_int(cbc.get("certified_clean", 0), f"{sp}.cbc.clean") != sp_c):
            raise ValueError(f"Species report {sp!r} counts_by_class disagrees with species totals")
        dedup_rows.append({"species": sp, "n_t1_unique_genomes": sp_u, "n_t1_fetched": sp_f, "n_t1_dedup_clean": sp_c, "counts_by_class": json.dumps(cbc, sort_keys=True)})

        for d in doc.get("datasets", []):
            ds_id = str(d["dataset"]).strip()
            raw_cav = d.get("single_study_caveat", False)
            if type(raw_cav) is not bool:
                raise ValueError(f"Dataset {ds_id!r} single_study_caveat must be strict bool")
            n_train_ds = _require_nonneg_int(d.get("n_train", 0), f"{ds_id}.n_train")
            if "n_train_r" in d and _require_nonneg_int(d["n_train_r"], f"{ds_id}.n_train_r") > n_train_ds:
                raise ValueError(f"Dataset {ds_id!r} n_train_r exceeds n_train")
            dc = d.get("dedup_clean")
            if not isinstance(dc, dict) or any(k not in dc for k in ("n", "n_r", "n_s")):
                raise ValueError(f"Binary dataset {ds_id!r} missing complete dedup_clean (n, n_r, n_s)")
            fu, wi, fl, sl, cal = (d.get(k, {}) for k in ("full_unfiltered", "dedup_clean_without_i", "dedup_clean_first_look", "dedup_clean_second_look_20261112", "clinical_calibration"))
            if any(not isinstance(x, dict) for x in (fu, wi, fl, sl, cal)):
                raise ValueError(f"Dataset {ds_id!r} slice/calibration payload must be a JSON object")

            def _extract_row(sub: Dict[str, Any], slice_lbl: str, req_cls: bool = False) -> Tuple[Dict[str, Any], bool]:
                if sub and "n" not in sub:
                    raise ValueError(f"Dataset {ds_id!r} {slice_lbl} non-empty but missing denominator 'n'")
                n_sub = _require_nonneg_int(sub.get("n", 0), f"{ds_id}.{slice_lbl}.n")
                if ("n_r" in sub) != ("n_s" in sub):
                    raise ValueError(f"Dataset {ds_id!r} {slice_lbl} must report both n_r and n_s")
                has_cls = ("n_r" in sub) and ("n_s" in sub)
                if req_cls and n_sub > 0 and not has_cls:
                    raise ValueError(f"Dataset {ds_id!r} {slice_lbl} with n={n_sub} must report n_r and n_s")
                nr_sub, ns_sub = _require_nonneg_int(sub.get("n_r", 0), f"{ds_id}.{slice_lbl}.n_r"), _require_nonneg_int(sub.get("n_s", 0), f"{ds_id}.{slice_lbl}.n_s")
                if has_cls and nr_sub + ns_sub != n_sub:
                    raise ValueError(f"Dataset {ds_id!r} {slice_lbl} n_r+n_s != n")
                inf_cls, inf_nr, inf_ns = has_cls, nr_sub, ns_sub
                for ak in arm_keys:
                    aobj = sub.get(ak, {})
                    if not isinstance(aobj, dict):
                        raise ValueError(f"Dataset {ds_id!r} {slice_lbl}.{ak} must be a JSON object")
                    if aobj:
                        ac, anr, ans = _validate_binary_metrics_block(
                            aobj, label=f"{ds_id}.{slice_lbl}.{ak}", expected_n=n_sub, expected_n_r=inf_nr, expected_n_s=inf_ns,
                            has_class_counts=inf_cls, require_denominators=(slice_lbl == "dedup_clean" and inf_nr > 0 and inf_ns > 0 and ak in ("area4b_full_050", "rev14_gbt")),
                        )
                        if ac and not inf_cls:
                            inf_cls, inf_nr, inf_ns = True, anr, ans
                a4, gbt = sub.get("area4b_full_050", {}), sub.get("rev14_gbt", {})
                return {
                    "dataset": ds_id, "species": sp, "drug": ds_id.split("__", 1)[1], "single_study_caveat": int(raw_cav),
                    "n_train": n_train_ds, "n_test": n_sub, "n_test_r": inf_nr, "n_test_s": inf_ns,
                    "area4b_ba": _opt_unit_float(a4.get("balanced_accuracy"), "a4_ba"), "area4b_vme_050": _opt_unit_float(a4.get("vme"), "a4_vme"),
                    "area4b_me_050": _opt_unit_float(a4.get("me"), "a4_me"), "area4b_logloss": _opt_nonneg_float(a4.get("log_loss"), "a4_ll"),
                    "area4b_block1_ba": _opt_unit_float(sub.get("area4b_block1_050", {}).get("balanced_accuracy"), "b1_ba"),
                    "area4b_block12_ba": _opt_unit_float(sub.get("area4b_block12_050", {}).get("balanced_accuracy"), "b12_ba"),
                    "rev14_gbt_ba": _opt_unit_float(gbt.get("balanced_accuracy"), "gbt_ba"), "rev14_gbt_vme_050": _opt_unit_float(gbt.get("vme"), "gbt_vme"),
                    "rev14_gbt_me_050": _opt_unit_float(gbt.get("me"), "gbt_me"),
                    "rev14_rf_ba": _opt_unit_float(sub.get("rev14_rf", {}).get("balanced_accuracy"), "rf_ba"),
                    "rev14_lasso_ba": _opt_unit_float(sub.get("rev14_lasso", {}).get("balanced_accuracy"), "las_ba"),
                    "rev14_scm_ba": _opt_unit_float(sub.get("rev14_scm", {}).get("balanced_accuracy"), "scm_ba"),
                    "rev14_cart_ba": _opt_unit_float(sub.get("rev14_cart", {}).get("balanced_accuracy"), "crt_ba"),
                    "known_gene_v1_ba": _opt_unit_float(sub.get("known_gene_v1", {}).get("balanced_accuracy"), "kg1_ba"),
                    "known_gene_v2_ba": _opt_unit_float(sub.get("known_gene_v2", {}).get("balanced_accuracy"), "kg2_ba"),
                }, inf_cls

            dc_n, dc_nr, dc_ns = _require_nonneg_int(dc["n"], f"{ds_id}.dc.n"), _require_nonneg_int(dc["n_r"], f"{ds_id}.dc.n_r"), _require_nonneg_int(dc["n_s"], f"{ds_id}.dc.n_s")
            if dc_nr + dc_ns != dc_n or dc_n > sp_c:
                raise ValueError(f"Dataset {ds_id!r} dedup_clean counts inconsistent with species clean ({sp_c})")
            binary_dc_counts[ds_id] = (dc_n, dc_nr, dc_ns)
            if "n_t1_dedup_clean" in d and _require_nonneg_int(d["n_t1_dedup_clean"], f"{ds_id}.n_t1_dedup_clean") != dc_n:
                raise ValueError(f"Dataset {ds_id!r} n_t1_dedup_clean disagrees with dedup_clean.n")
            n_ds_f = _require_nonneg_int(d["n_t1_fetched"], f"{ds_id}.n_t1_fetched") if "n_t1_fetched" in d else None
            if n_ds_f is not None and (n_ds_f > sp_f or dc_n > n_ds_f or (n_ds_f - dc_n) > (sp_f - sp_c)):
                raise ValueError(f"Dataset {ds_id!r} n_t1_fetched inconsistent with species/dedup counts")
            n_wi_clean = _require_nonneg_int(d.get("n_t1_with_i_record_clean", 0), f"{ds_id}.n_t1_with_i_record_clean")
            if n_wi_clean > dc_n:
                raise ValueError(f"Dataset {ds_id!r} n_t1_with_i_record_clean exceeds dedup_clean.n")

            raw_excl = d.get("excluded_reason")
            excl = raw_excl.strip() if isinstance(raw_excl, str) and raw_excl.strip() else None
            if raw_excl is not None and excl is None:
                raise ValueError(f"Dataset {ds_id!r} invalid excluded_reason={raw_excl!r}")

            dc_row, _ = _extract_row(dc, "dedup_clean", req_cls=True)
            recl_n = _require_nonneg_int(dc.get("catalog_v2_reclassified_n", 0), f"{ds_id}.recl_n")
            net_tp = _require_int(dc.get("catalog_v2_net_tp_gain", 0), f"{ds_id}.net_tp")
            net_fp = _require_int(dc.get("catalog_v2_net_fp_change", 0), f"{ds_id}.net_fp")
            if recl_n > dc_n or abs(net_tp) > dc_nr or abs(net_fp) > dc_ns or abs(net_tp) + abs(net_fp) > recl_n:
                raise ValueError(f"Dataset {ds_id!r} inconsistent catalog_v2 counts")

            if dc_n == 0:
                if excl != "zero_dedup_clean" or cal:
                    raise ValueError(f"Dataset {ds_id!r} dc_n=0 requires excluded_reason='zero_dedup_clean' and empty calibration")
                excluded_binary_datasets.append({"dataset": ds_id, "species": sp, "excluded_reason": excl})
            elif dc_nr == 0 or dc_ns == 0:
                if excl != "single_class_cohort" or cal:
                    raise ValueError(f"Dataset {ds_id!r} single-class cohort requires excluded_reason='single_class_cohort' and empty calibration")
                excluded_binary_datasets.append({"dataset": ds_id, "species": sp, "excluded_reason": excl})
            else:
                if excl is not None or any(dc_row[k] is None for k in ("area4b_ba", "rev14_gbt_ba", "area4b_vme_050", "rev14_gbt_vme_050")) or not cal:
                    raise ValueError(f"Dataset {ds_id!r} missing primary binary metrics/calibration or contradictory excluded_reason")
                ds_flat.append(dc_row)
                catv2_rows.append({"dataset": ds_id, "species": sp, "drug": ds_id.split("__", 1)[1], "n_clean": dc_n, "reclassified_n": recl_n, "net_tp_gain": net_tp, "net_fp_change": net_fp, "kg_v1_ba": dc_row["known_gene_v1_ba"], "kg_v2_ba": dc_row["known_gene_v2_ba"]})

            fu_row, fu_cls = _extract_row(fu, "full_unfiltered", req_cls=True)
            fu_n = fu_row["n_test"]
            if fu_n > sp_f or (n_ds_f is not None and fu_n > n_ds_f):
                raise ValueError(f"Dataset {ds_id!r} full_unfiltered.n exceeds fetched totals")
            if "n" in fu and (dc_n > fu_n or (fu_n - dc_n) > (sp_f - sp_c) or (dc_n > 0 and n_ds_f is not None and fu_n != n_ds_f) or (fu_cls and (dc_nr > fu_row["n_test_r"] or dc_ns > fu_row["n_test_s"]))):
                raise ValueError(f"Dataset {ds_id!r} full_unfiltered counts inconsistent with dedup_clean")
            if (dc_n > 0 or fu_n > 0) and (n_train_ds <= 0 or ("n_train_r" in d and not (0 < _require_nonneg_int(d["n_train_r"], "n_train_r") < n_train_ds))):
                raise ValueError(f"Scored dataset {ds_id!r} requires positive two-class training support")
            if fu_n > 0:
                ds_unfiltered.append(fu_row)

            wi_row, wi_cls = _extract_row(wi, "dedup_clean_without_i")
            if wi_row["n_test"] > dc_n or ("n" in wi and wi_row["n_test"] + n_wi_clean != dc_n) or (wi_cls and (wi_row["n_test_r"] > dc_nr or wi_row["n_test_s"] > dc_ns)):
                raise ValueError(f"Dataset {ds_id!r} dedup_clean_without_i inconsistent with dedup_clean")
            if wi_row["n_test"] > 0 and n_wi_clean > 0:
                ds_without_i.append(wi_row)

            fl_row, fl_cls = _extract_row(fl, "dedup_clean_first_look")
            sl_row, sl_cls = _extract_row(sl, "dedup_clean_second_look_20261112")
            fl_n, sl_n = fl_row["n_test"], sl_row["n_test"]
            n_fl_top = _require_nonneg_int(d["n_t1_first_look_clean"], f"{ds_id}.n_t1_first_look_clean") if "n_t1_first_look_clean" in d else None
            n_sl_top = _require_nonneg_int(d["n_t1_second_look_20261112_clean"], f"{ds_id}.n_t1_second_look_20261112_clean") if "n_t1_second_look_20261112_clean" in d else None
            if (n_fl_top is not None and n_fl_top > dc_n) or (n_sl_top is not None and n_sl_top > dc_n):
                raise ValueError(f"Dataset {ds_id!r} top-level first/second_look clean count exceeds dedup_clean.n")
            if n_fl_top is not None and n_sl_top is not None and (n_fl_top + n_sl_top != dc_n):
                raise ValueError(f"Dataset {ds_id!r} n_t1_first_look_clean + n_t1_second_look_20261112_clean != dedup_clean.n")
            if (n_fl_top is not None and n_fl_top != fl_n) or (n_sl_top is not None and n_sl_top != sl_n):
                raise ValueError(f"Dataset {ds_id!r} top-level first/second_look clean counts disagree with nested slice counts ({n_fl_top}/{n_sl_top} vs {fl_n}/{sl_n})")
            if fl_n + sl_n > dc_n or ("n" in fl and "n" in sl and fl_n + sl_n != dc_n):
                raise ValueError(f"Dataset {ds_id!r} first_look + second_look inconsistent with dedup_clean.n")
            if (fl_cls and (fl_row["n_test_r"] > dc_nr or fl_row["n_test_s"] > dc_ns)) or (sl_cls and (sl_row["n_test_r"] > dc_nr or sl_row["n_test_s"] > dc_ns)):
                raise ValueError(f"Dataset {ds_id!r} first/second_look class counts exceed dedup_clean")
            if fl_cls and sl_cls and (fl_row["n_test_r"] + sl_row["n_test_r"] != dc_nr or fl_row["n_test_s"] + sl_row["n_test_s"] != dc_ns):
                raise ValueError(f"Dataset {ds_id!r} first_look+second_look class totals != dedup_clean")
            if "n" in fl and "n" in sl:
                for ak in arm_keys:
                    dc_a, fl_a, sl_a = dc.get(ak), fl.get(ak), sl.get(ak)
                    if all(isinstance(x, dict) and all(k in x for k in ("tp", "fn", "fp", "tn")) for x in (dc_a, fl_a, sl_a)):
                        if any(fl_a[k] + sl_a[k] != dc_a[k] for k in ("tp", "fn", "fp", "tn")):
                            raise ValueError(f"Dataset {ds_id!r} {ak} explicit confusion counts partition mismatch")
            ds_first_second.append({
                "dataset": ds_id, "species": sp, "n_first_look": fl_n, "n_second_look_20261112": sl_n,
                "area4b_ba_first_look": fl_row["area4b_ba"], "area4b_ba_second_look": sl_row["area4b_ba"],
                "rev14_gbt_ba_first_look": fl_row["rev14_gbt_ba"], "rev14_gbt_ba_second_look": sl_row["rev14_gbt_ba"],
                "rev14_scm_ba_first_look": fl_row["rev14_scm_ba"], "rev14_scm_ba_second_look": sl_row["rev14_scm_ba"],
                "rev14_lasso_ba_first_look": fl_row["rev14_lasso_ba"], "rev14_lasso_ba_second_look": sl_row["rev14_lasso_ba"],
            })

            if cal and excl is None:
                if ("primary_p4_oracle_prevalence_used" in cal and cal["primary_p4_oracle_prevalence_used"] is not False) or ("primary_p4_ece_source" in cal and cal["primary_p4_ece_source"] != "platt_050"):
                    raise ValueError(f"Dataset {ds_id!r} clinical_calibration declares non-blind P4 provenance")
                cal_blind_ok = bool(cal.get("primary_p4_ece_source") == "platt_050" and cal.get("primary_p4_oracle_prevalence_used") is False)
                raw_obj, platt_obj = cal.get("raw_050"), cal.get("platt_050")
                raw_ece = _strict_unit_float(raw_obj.get("ece")) if isinstance(raw_obj, dict) else None
                blind_ece = _strict_unit_float(platt_obj.get("ece")) if isinstance(platt_obj, dict) else None
                if raw_ece is None or blind_ece is None:
                    raise ValueError(f"Dataset {ds_id!r} clinical_calibration missing valid raw_050/platt_050 ECE (no oracle fallback)")
                _opt_unit_float(cal.get("pi_train"), f"{ds_id}.pi_train")
                pi_t1 = _opt_unit_float(cal.get("pi_t1"), f"{ds_id}.pi_t1")
                if pi_t1 is not None and abs(pi_t1 - min(max(dc_nr / float(dc_n), 1e-4), 1.0 - 1e-4)) > 1e-6:
                    raise ValueError(f"Dataset {ds_id!r} clinical_calibration.pi_t1 disagrees with dedup_clean prevalence")
                for cname, cblk, dname in (("raw_050", raw_obj, "area4b_full_050"), ("platt_050", platt_obj, "area4b_platt_050")):
                    assert isinstance(cblk, dict)
                    _validate_binary_metrics_block(cblk, label=f"{ds_id}.cal.{cname}", expected_n=dc_n, expected_n_r=dc_nr, expected_n_s=dc_ns, has_class_counts=True, require_denominators=True)
                    if isinstance(dc.get(dname), dict) and dc[dname]:
                        _reconcile_duplicate_binary_blocks(dc[dname], cblk, label=f"{ds_id}.{dname}<->{cname}", n=dc_n, n_r=dc_nr, n_s=dc_ns)
                diag_blk = cal.get("nonconfirmatory_prevalence_shift_diagnostics")
                d3 = (diag_blk.get("platt_bayes_native_3to1") if isinstance(diag_blk, dict) else cal.get("platt_bayes_native_3to1")) or {}
                d5 = (diag_blk.get("platt_bayes_native_5to1") if isinstance(diag_blk, dict) else cal.get("platt_bayes_native_5to1")) or {}
                conf_ok, conf_m = _extract_verified_blind_conformal_a10(cal.get("conformal_native"), expected_n=dc_n, expected_n_r=dc_nr, expected_n_s=dc_ns)
                cal_native.append({
                    "dataset": ds_id, "species": sp, "n_test": dc_n, "n_test_r": dc_nr, "n_test_s": dc_ns,
                    "pi_train": cal.get("pi_train"), "pi_t1": cal.get("pi_t1"), "ece_raw": raw_ece, "ece_platt_blind": blind_ece,
                    "calibration_blind_verified": cal_blind_ok, "conformal_blind_verified": conf_ok,
                    "ece_platt_bayes_oracle_diagnostic": d3.get("ece"), "vme_3to1_oracle_diagnostic": d3.get("vme"),
                    "me_3to1_oracle_diagnostic": d3.get("me"), "ppv_3to1_oracle_diagnostic": d3.get("ppv"),
                    "npv_3to1_oracle_diagnostic": d3.get("npv"), "vme_5to1_oracle_diagnostic": d5.get("vme"), **conf_m,
                })
                vivli_map = cal.get("vivli_unpooled_by_program", {})
                if not isinstance(vivli_map, dict):
                    raise ValueError(f"Dataset {ds_id!r} vivli_unpooled_by_program must be a JSON object")
                for prog, pobj in sorted(vivli_map.items()):
                    if not isinstance(pobj, dict):
                        raise ValueError(f"Dataset {ds_id!r} vivli entry {prog!r} must be a JSON object")
                    vivli_rows.append({
                        "program": prog, "dataset": ds_id, "species": sp, "pi_program_clsi": pobj.get("pi_program_clsi"),
                        "ece_raw": pobj.get("raw_t050", {}).get("ece"), "ece_platt_bayes": pobj.get("platt_bayes_3to1", {}).get("ece"),
                        "ppv_raw": pobj.get("raw_t050", {}).get("ppv"), "ppv_3to1": pobj.get("platt_bayes_3to1", {}).get("ppv"),
                        "vme_3to1": pobj.get("platt_bayes_3to1", {}).get("vme"), "lswc_weighted_cov_a10": pobj.get("lswc_a10", {}).get("weighted_cov"),
                    })

        for m in doc.get("mic_datasets", []):
            m_id = str(m["dataset"]).strip()
            if any(k not in m for k in ("primary_p3_eligible", "n_test_mic", "n_test_exact", "arms")):
                raise ValueError(f"MIC dataset {m_id!r} missing required fields")
            raw_p3 = m["primary_p3_eligible"]
            if type(raw_p3) is not bool:
                raise ValueError(f"MIC dataset {m_id!r} primary_p3_eligible must be strict bool")
            nm, ne = _require_nonneg_int(m["n_test_mic"], f"{m_id}.n_test_mic"), _require_nonneg_int(m["n_test_exact"], f"{m_id}.n_test_exact")
            if m_id not in binary_dc_counts:
                raise ValueError(f"MIC dataset {m_id!r} has no matching binary dataset")
            b_n, b_nr, b_ns = binary_dc_counts[m_id]
            if nm > sp_c or nm > b_n or ne > nm:
                raise ValueError(f"MIC dataset {m_id!r} counts ({ne}/{nm}) exceed binary clean ({b_n})")
            nm_raw = _require_nonneg_int(m["n_test_mic_raw"], f"{m_id}.n_test_mic_raw") if "n_test_mic_raw" in m else None
            if (raw_p3 and nm_raw is None) or (nm_raw is not None and (nm > nm_raw or nm_raw > b_n)):
                raise ValueError(f"MIC dataset {m_id!r} missing or inconsistent n_test_mic_raw")
            raw_me = m.get("excluded_reason")
            m_excl = raw_me.strip() if isinstance(raw_me, str) and raw_me.strip() else None
            if (raw_me is not None and m_excl is None) or (m_excl is not None and raw_p3):
                raise ValueError(f"MIC dataset {m_id!r} invalid/contradictory excluded_reason")
            bp_present, bp_raw = ("breakpoint_r_above" in m), m.get("breakpoint_r_above")
            if (raw_p3 and (not bp_present or type(bp_raw) is not int)) or (bp_present and bp_raw is not None and type(bp_raw) is not int):
                raise ValueError(f"MIC dataset {m_id!r} missing or invalid breakpoint_r_above")
            meets_p3 = (nm >= 100 and ne >= 50)
            if raw_p3 and not meets_p3:
                raise ValueError(f"MIC dataset {m_id!r} primary_p3_eligible=True below floor ({nm}/{ne})")
            if not raw_p3:
                if m_excl is None:
                    raise ValueError(f"MIC dataset {m_id!r} has primary_p3_eligible=False without explicit excluded_reason")
                if m_excl == "below_p3_sample_floor" and meets_p3:
                    raise ValueError(f"MIC dataset {m_id!r} claims below_p3_sample_floor despite meeting P3 floor ({nm}/{ne})")
                if m_excl == "missing_breakpoint" and not (bp_present and bp_raw is None):
                    raise ValueError(f"MIC dataset {m_id!r} claims missing_breakpoint despite non-null breakpoint")
            arms = m.get("arms", {})
            if not isinstance(arms, dict):
                raise ValueError(f"MIC dataset {m_id!r} arms must be a JSON object")
            if nm > 0 and not arms:
                raise ValueError(f"MIC dataset {m_id!r} reports n_test_mic={nm} with empty arms")
            rel, dual, auglag, oof_b1, aft_amr, resid = (arms.get(k, {}) for k in ("released", "plate_clamped_sigma15_clip", "censoradmet_auglag", "oof_auglag_b1", "aft_amr", "amr_plus_k31_resid"))

            if "primary_arm" in m:
                raw_pa = m["primary_arm"]
                if raw_pa is None:
                    if raw_p3:
                        raise ValueError(f"MIC dataset {m_id!r} primary_p3_eligible=True cannot have primary_arm=null")
                    pa_name, pa_obj = None, {}
                elif raw_pa in ("oof_auglag_b1", "plate_clamped_sigma15_clip") and isinstance(arms.get(raw_pa), dict):
                    pa_name, pa_obj = raw_pa, arms[raw_pa]
                else:
                    raise ValueError(f"MIC dataset {m_id!r} invalid/missing primary_arm={raw_pa!r}")
            elif isinstance(oof_b1, dict) and oof_b1:
                pa_name, pa_obj = "oof_auglag_b1", oof_b1
            elif isinstance(dual, dict) and dual:
                pa_name, pa_obj = "plate_clamped_sigma15_clip", dual
            elif raw_p3:
                raise ValueError(f"MIC dataset {m_id!r} primary_p3_eligible=True missing primary MIC arm")
            else:
                pa_name, pa_obj = None, {}

            req_paired = raw_p3 or any(k in m for k in ("n_test_mic_raw", "n_paired_mic", "n_paired_exact"))
            if req_paired:
                if "n_paired_mic" not in m or "n_paired_exact" not in m or _require_nonneg_int(m["n_paired_mic"], f"{m_id}.n_pm") != nm or _require_nonneg_int(m["n_paired_exact"], f"{m_id}.n_pe") != ne:
                    raise ValueError(f"MIC dataset {m_id!r} missing or inconsistent n_paired_mic/n_paired_exact")

            paired_keys = {k for k in (pa_name, "released" if "released" in arms else None) if k is not None}
            aux_max = nm_raw if nm_raw is not None else min(sp_c, b_n)
            arm_b = {
                ak: _validate_mic_arm_block(
                    aobj, label=f"{m_id}.{ak}", max_n=nm if ak in paired_keys else aux_max, max_exact=ne if ak in paired_keys else None,
                    bp_present=bp_present, bp_raw=bp_raw if bp_present else None, bin_dc_n=b_n, bin_dc_nr=b_nr, bin_dc_ns=b_ns,
                    is_paired=(ak in paired_keys), paired_n_mic=nm, paired_n_exact=ne, raw_n_mic_raw=nm_raw,
                )
                for ak, aobj in arms.items()
            }
            if pa_name is not None:
                if req_paired and nm > 0 and "released" in arms and (not rel or not pa_obj):
                    raise ValueError(f"MIC dataset {m_id!r} positive paired totals with empty paired arm")
                for ck in ("n_mic", "n_exact", "n_ca", "n_nll"):
                    if rel.get(ck) is not None and pa_obj.get(ck) is not None and rel[ck] != pa_obj[ck]:
                        raise ValueError(f"MIC dataset {m_id!r} unpaired arm counts for {ck}")
                rb, pb = arm_b.get("released"), arm_b.get(pa_name)
                if rb is not None and pb is not None and (rb[0] != pb[0] or max(rb[1], pb[1]) > min(rb[2], pb[2]) + 1e-4):
                    raise ValueError(f"MIC dataset {m_id!r} paired arms imply incompatible resistant denominators")
                for rk in ("vme", "me"):
                    if rk in rel and rk in pa_obj and ((rel[rk] is None) != (pa_obj[rk] is None)) and (rel.get("n_ca") or 0) > 0 and (pa_obj.get("n_ca") or 0) > 0:
                        raise ValueError(f"MIC dataset {m_id!r} paired arms disagree on null/non-null {rk!r}")
            if raw_p3:
                assert pa_name is not None
                for ak, aobj in (("released", rel), (pa_name, pa_obj)):
                    if any(k not in aobj for k in ("n_mic", "n_exact", "n_ca", "n_nll")) or _require_nonneg_int(aobj["n_mic"], "n_mic") != nm or _require_nonneg_int(aobj["n_exact"], "n_exact") != ne or _require_nonneg_int(aobj["n_ca"], "n_ca") != nm or _require_nonneg_int(aobj["n_nll"], "n_nll") != nm or any(aobj.get(k) is None for k in ("interval_nll", "ca", "ea_exact")):
                        raise ValueError(f"MIC dataset {m_id!r} primary_p3_eligible=True missing/mismatched counts or metrics on {ak!r}")
            if m_excl is not None:
                excluded_mic_datasets.append({"dataset": m_id, "species": sp, "excluded_reason": m_excl})
            mrow = {
                "dataset": m_id, "species": sp, "drug": m_id.split("__", 1)[1], "excluded_reason": m_excl,
                "primary_p3_eligible": int(raw_p3 and meets_p3 and m_excl is None), "n_test_mic": nm, "n_test_exact": ne,
                "released_mic_nll": rel.get("interval_nll"), "released_mic_ca": rel.get("ca"), "released_mic_ea_exact": rel.get("ea_exact"), "released_mic_ea_all": rel.get("ea_all"), "released_mic_vme": rel.get("vme"),
                "area4b_mic_nll": pa_obj.get("interval_nll"), "area4b_mic_ca": pa_obj.get("ca"), "area4b_mic_ea_exact": pa_obj.get("ea_exact"), "area4b_mic_ea_all": pa_obj.get("ea_all"), "area4b_mic_vme": pa_obj.get("vme"),
                "oof_auglag_b1_mic_nll": oof_b1.get("interval_nll"), "oof_auglag_b1_mic_ca": oof_b1.get("ca"), "oof_auglag_b1_mic_ea_exact": oof_b1.get("ea_exact"), "oof_auglag_b1_mic_ea_all": oof_b1.get("ea_all"), "oof_auglag_b1_mic_vme": oof_b1.get("vme"),
                "plate_clamped_mic_nll": dual.get("interval_nll"), "auglag_mic_nll": auglag.get("interval_nll"), "auglag_mic_ca": auglag.get("ca"), "auglag_mic_ea_exact": auglag.get("ea_exact"), "auglag_mic_vme": auglag.get("vme"),
                "aft_amr_mic_ca": aft_amr.get("ca"), "resid_mic_ca": resid.get("ca"),
            }
            mic_all.append(mrow)
            if mrow["primary_p3_eligible"]:
                mic_primary.append(mrow)

    holm_primary = evaluate_holm_family(ds_flat, mic_primary, cal_native, n_boot=n_boot, seed=seed, min_species=min_bootstrap_species, confirmatory=True)
    holm_unfiltered = evaluate_holm_family(ds_unfiltered, mic_all, cal_native, n_boot=n_boot, seed=seed, min_species=min_bootstrap_species, confirmatory=False)

    def _write_tsv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
        if not rows:
            path.write_text("", encoding="utf-8")
            return
        cols = list(rows[0].keys())
        with open(path, "wt", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            for r in rows:
                w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})

    cal_export = [{k: v for k, v in r.items() if k not in ("conformal_vme_called_present_a10", "conformal_me_called_present_a10")} for r in cal_native]
    written: List[Path] = []
    for fname, rows in (
        ("block_t1_binary_dedup_clean.tsv", ds_flat), ("block_t1_binary_full_unfiltered.tsv", ds_unfiltered),
        ("block_t1_mset_without_i_dual_read.tsv", ds_without_i), ("block_t1_first_vs_second_look.tsv", ds_first_second),
        ("block_t1_mic_results.tsv", mic_all), ("block_t1_clinical_calibration_native.tsv", cal_export),
        ("block_t1_vivli_unpooled_by_program.tsv", vivli_rows), ("block_t1_dedup_quarantine_summary.tsv", dedup_rows),
        ("block_t1_catalog_v2_verification.tsv", catv2_rows),
    ):
        p = out_dir / fname
        _write_tsv(p, rows)
        written.append(p)

    results_doc = _json_safe({
        "schema": "grm-area4b-block-t1-aggregate-v1", "frozen_commit_sha": validated_sha, "evaluation_mode": evaluation_mode,
        "manifest_verified": True, "expected_species_manifest": sorted(exp_sp), "expected_binary_datasets_manifest": sorted(exp_bin_ds),
        "expected_mic_datasets_manifest": sorted(exp_mic_ds), "min_bootstrap_species": int(min_bootstrap_species),
        "n_species": len(docs), "n_datasets_dedup_clean": len(ds_flat),
        "n_excluded_binary_datasets": len(excluded_binary_datasets), "excluded_binary_datasets": excluded_binary_datasets,
        "n_excluded_mic_datasets": len(excluded_mic_datasets), "excluded_mic_datasets": excluded_mic_datasets,
        "n_datasets_mic_primary_p3": len(mic_primary), "n_datasets_mic_all": len(mic_all),
        "holm_primary_dedup_clean": holm_primary, "holm_sensitivity_full_unfiltered": holm_unfiltered,
        "vivli_acknowledgment": VIVLI_ACKNOWLEDGMENT,
    })
    res_json = out_dir / "results.json"
    res_json.write_text(json.dumps(results_doc, indent=2, sort_keys=True, allow_nan=False), encoding="utf-8")
    written.append(res_json)

    p1, p2, p3, p4, hf = holm_primary["P1"], holm_primary["P2"], holm_primary["P3"], holm_primary["P4"], holm_primary["holm_family"]
    _v = lambda ok, suf: ("INSUFFICIENT_REPLICATION" if not suf else ("PASS" if ok else "FAIL"))
    p2_v = "INSUFFICIENT_REPLICATION" if not p2["sufficient_replication"] else ("PASS (SUPERIOR)" if p2["superiority_pass"] else ("FAIL (HOLM); UNADJUSTED_NONINF_MET" if p2["non_inferiority_pass"] else "FAIL"))
    sf_m = {m for m in (p1.get("signflip_method"), p2.get("signflip_method"), p3["interval_nll"].get("signflip_method"), p4["relative_ece_reduction"].get("signflip_method")) if m is not None}
    sf_d = "exact" if sf_m == {"exact"} else ("Monte-Carlo" if sf_m == {"monte_carlo"} else ("exact/Monte-Carlo" if len(sf_m) > 1 else "suppressed"))
    md = "\n".join([
        "# Area 4B One-Shot Sealed Holdout Evaluation (`Block T1`)", "",
        f"**Frozen Commit SHA:** `{validated_sha}` | **Evaluation Mode:** `{evaluation_mode}` | **Manifest Verified:** `True`  ",
        f"**Species Evaluated:** `{len(docs)}` | **Scorable Datasets (`dedup_clean`):** `{len(ds_flat)}` | **Primary `P3` MIC Datasets (`>=100` MIC / `>=50` exact):** `{len(mic_primary)}`  ",
        f"**Vivli DUA Acknowledgment:** {VIVLI_ACKNOWLEDGMENT}", "",
        f"## Pre-Registered Holm-Bonferroni (`m = 4`, `FWER <= 0.05`, {sf_d} `p_species_signflip`) Primary Verdicts (`dedup_clean`)", "",
        "| ID | Endpoint | N Datasets (Species) | Median Paired Delta | 95% Species-Clustered CI | Raw p | Holm p | Pre-Registered Verdict |",
        "|---|---|---:|---:|---|---:|---:|---|",
        f"| **P1** | Binary Delta BA (`area4b` - `rev14_gbt`) | {p1['n_datasets']} ({p1['n_species']}) | {_fmt(p1['median'])} | [{_fmt(p1['ci95_lo'])}, {_fmt(p1['ci95_hi'])}] | {_fmt(hf['P1_binary_delta_ba']['raw_p'])} | {_fmt(hf['P1_binary_delta_ba']['holm_p'])} | **{_v(p1['preregistered_pass'], p1['sufficient_replication'])}** |",
        f"| **P2** | Binary Delta VME (`area4b` - `rev14_gbt`, 0.50) | {p2['n_datasets']} ({p2['n_species']}) | {_fmt(p2['median'])} | [{_fmt(p2['ci95_lo'])}, {_fmt(p2['ci95_hi'])}] | {_fmt(hf['P2_binary_delta_vme']['raw_p'])} | {_fmt(hf['P2_binary_delta_vme']['holm_p'])} | **{p2_v}** |",
        f"| **P3** | MIC Delta NLL / Delta CA / Delta EA-exact (`dual-head` vs `released`) | {p3['interval_nll']['n_datasets']} ({p3['interval_nll']['n_species']}) | NLL {_fmt(p3['interval_nll']['median'])} / CA {_fmt(p3['ca']['median'])} / EA-ex {_fmt(p3['ea_exact']['median'])} | NLL [{_fmt(p3['interval_nll']['ci95_lo'])}, {_fmt(p3['interval_nll']['ci95_hi'])}] | {_fmt(hf['P3_mic_interval_nll']['raw_p'])} | {_fmt(hf['P3_mic_interval_nll']['holm_p'])} | **{_v(p3['preregistered_pass'], p3['sufficient_replication'])}** |",
        f"| **P4** | Blind Platt Rel. ECE (`platt_050`) & Blind Conformal (`alpha=0.10`) | {p4['relative_ece_reduction']['n_datasets']} ({p4['relative_ece_reduction']['n_species']}) | Rel. ECE {_fmt(p4['relative_ece_reduction']['median'])} / Cov {_fmt(p4['median_lswc_cov_alpha10'])} / Gap {_fmt(p4['median_mondrian_abs_gap_alpha10'])} | ECE [{_fmt(p4['relative_ece_reduction']['ci95_lo'])}, {_fmt(p4['relative_ece_reduction']['ci95_hi'])}] | {_fmt(hf['P4_clinical_ece_reduction']['raw_p'])} | {_fmt(hf['P4_clinical_ece_reduction']['holm_p'])} | **{_v(p4['preregistered_pass'], p4['sufficient_replication'])}** |", "",
    ])
    summary_md = out_dir / "summary.md"
    summary_md.write_text(md, encoding="utf-8")
    written.append(summary_md)
    sanitize_files_strict(written)
    return results_doc


def _parse_csv_arg(raw: Optional[str]) -> Tuple[str, ...]:
    return () if (raw is None or not str(raw).strip()) else tuple(t.strip() for t in str(raw).split(",") if t.strip())


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="Aggregate per-species Area 4B Block T1 JSON outputs")
    ap.add_argument("--species-results-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--frozen-commit-sha", required=True)
    ap.add_argument("--expected-manifest", default=None)
    ap.add_argument("--expected-species", default=None)
    ap.add_argument("--expected-binary-datasets", default=None)
    ap.add_argument("--expected-mic-datasets", default=None)
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--min-bootstrap-species", type=int, default=MIN_CLUSTER_BOOTSTRAP_SPECIES)
    args = ap.parse_args(argv)

    if args.expected_manifest:
        if any(x is not None for x in (args.expected_species, args.expected_binary_datasets, args.expected_mic_datasets)):
            raise SystemExit("Cannot combine --expected-manifest with --expected-species/--expected-binary-datasets/--expected-mic-datasets")
        exp_sp, exp_bin, exp_mic = load_expected_manifest(Path(args.expected_manifest))
    else:
        if args.expected_species is None or args.expected_binary_datasets is None or args.expected_mic_datasets is None:
            raise SystemExit("Must supply --expected-manifest or all three of --expected-species, --expected-binary-datasets, --expected-mic-datasets")
        exp_sp, exp_bin, exp_mic = _parse_csv_arg(args.expected_species), _parse_csv_arg(args.expected_binary_datasets), _parse_csv_arg(args.expected_mic_datasets)

    jsons = sorted(Path(args.species_results_dir).glob("*.json"))
    if not jsons:
        raise SystemExit(f"No species JSON files found in {args.species_results_dir}")
    aggregate_species_reports(
        jsons, Path(args.out_dir), frozen_commit_sha=args.frozen_commit_sha,
        expected_species=exp_sp, expected_binary_datasets=exp_bin, expected_mic_datasets=exp_mic,
        n_boot=args.n_boot, seed=args.seed, min_bootstrap_species=args.min_bootstrap_species,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
