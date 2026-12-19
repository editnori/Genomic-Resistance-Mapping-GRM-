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
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
SANITIZER_CLI = REPO_ROOT / "scripts" / "rawread-triage" / "triage_cli.py"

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
    n_all = 0
    n_exact = 0
    ea_exact_ok = 0
    ea_all_ok = 0
    hinge_sum = 0.0
    nll_sum = 0.0
    nll_cnt = 0
    nll_exact_sum = 0.0
    nll_exact_cnt = 0
    nll_cens_sum = 0.0
    nll_cens_cnt = 0

    ca_ok = 0
    ca_tot = 0
    tp = fn = fp = tn = 0

    eff_sigma = float(sigma) if (sigma is not None and math.isfinite(sigma) and sigma > 0.0) else 1.0
    lat_key = latent_field or arm_field

    for row in tested_rows:
        pred = row.get(arm_field)
        pred_lat = row.get(lat_key)
        if pred is None or not math.isfinite(float(pred)):
            continue
        pred_f = float(pred)
        lat_f = float(pred_lat) if (pred_lat is not None and math.isfinite(float(pred_lat))) else pred_f
        y_step = int(row["log2"])
        censor = str(row["censor"]).lower()
        res = bool(row["resistant"])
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
            # True MIC <= y_step: consistent within +-1 dilution if pred <= y_step + 1.0
            if pred_f <= float(y_step) + 1.0 + 1e-9:
                ea_all_ok += 1
            hinge_sum += max(0.0, pred_f - float(y_step))
            row_nll = aft_interval_nll(lat_f, float(y_step), "atmost", eff_sigma)
            nll_sum += row_nll
            nll_cnt += 1
            nll_cens_sum += row_nll
            nll_cens_cnt += 1
        elif censor in ("right", "above"):
            # True MIC > y_step (integer dilution step >= y_step + 1; tail (y_step + 0.5, +inf)):
            # consistent within +-1 dilution if pred >= (y_step + 1) - 1.0 == y_step,
            # hinge violation = max(0.0, (y_step + 1.0) - pred).
            # Exact parity with `src/learn/gbt.rs` lines 287 & 418.
            if pred_f >= float(y_step) - 1e-9:
                ea_all_ok += 1
            hinge_sum += max(0.0, float(y_step) + 1.0 - pred_f)
            row_nll = aft_interval_nll(lat_f, float(y_step), "above", eff_sigma)
            nll_sum += row_nll
            nll_cnt += 1
            nll_cens_sum += row_nll
            nll_cens_cnt += 1

        if breakpoint_step is not None:
            # Exact parity with `src/learn/gbt.rs::DualHeadMicPrediction::clinical_resistant(r_above)`
            # and `src/curate.rs::call_from_mic`: integer step <= r_above is S, >= r_above + 1 is R.
            pred_r = clinical_resistant_from_log2_mic(lat_f, breakpoint_step)
            ca_tot += 1
            if pred_r == res:
                ca_ok += 1
            if res and pred_r:
                tp += 1
            elif res and not pred_r:
                fn += 1
            elif not res and pred_r:
                fp += 1
            else:
                tn += 1

    return {
        "n_mic": n_all,
        "n_exact": n_exact,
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
    direction: str = "greater",  # "greater" -> positive is good; "less" -> negative is good
    n_boot: int = 10000,
    seed: int = 42,
) -> Dict[str, Any]:
    """Compute median paired delta, species-clustered 95% bootstrap CI, and one-sided p-values."""
    clean = [(float(d), str(s)) for d, s in zip(deltas, species) if math.isfinite(float(d))]
    if not clean:
        return {
            "n_datasets": 0,
            "n_species": 0,
            "median": float("nan"),
            "mean": float("nan"),
            "ci95_lo": float("nan"),
            "ci95_hi": float("nan"),
            "p_cluster_boot": 1.0,
            "p_species_signflip": 1.0,
        }

    vals = np.array([d for d, _ in clean], dtype=np.float64)
    obs_med = float(np.median(vals))
    obs_mean = float(np.mean(vals))

    by_sp: Dict[str, np.ndarray] = {}
    for d, s in clean:
        by_sp.setdefault(s, []).append(d)  # type: ignore[arg-type]
    sp_keys = sorted(by_sp.keys())
    sp_arrays = [np.array(by_sp[k], dtype=np.float64) for k in sp_keys]
    n_sp = len(sp_arrays)

    rng = np.random.default_rng(seed)
    boot_meds = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        draw_idx = rng.integers(0, n_sp, size=n_sp)
        sampled = np.concatenate([sp_arrays[i] for i in draw_idx])
        boot_meds[b] = float(np.median(sampled))

    ci_lo = float(np.percentile(boot_meds, 2.5))
    ci_hi = float(np.percentile(boot_meds, 97.5))

    if direction == "greater":
        p_boot = float((1 + int(np.sum(boot_meds <= 0.0))) / float(n_boot + 1))
    elif direction == "less":
        p_boot = float((1 + int(np.sum(boot_meds >= 0.0))) / float(n_boot + 1))
    else:
        raise ValueError(f"direction must be 'greater' or 'less', got {direction}")

    # Exact (if n_sp <= 14) or Monte-Carlo species-cluster sign-flip permutation p-value.
    if n_sp <= 14:
        n_perm = 1 << n_sp
        ge = 0
        for mask in range(n_perm):
            flipped = np.concatenate([
                sp_arrays[i] if ((mask >> i) & 1) == 0 else -sp_arrays[i]
                for i in range(n_sp)
            ])
            m_val = float(np.median(flipped))
            if (direction == "greater" and m_val >= obs_med - 1e-12) or (
                direction == "less" and m_val <= obs_med + 1e-12
            ):
                ge += 1
        p_signflip = float(ge / float(n_perm))
    else:
        ge = 0
        for _ in range(n_boot):
            signs = rng.choice((-1.0, 1.0), size=n_sp)
            flipped = np.concatenate([sp_arrays[i] * signs[i] for i in range(n_sp)])
            m_val = float(np.median(flipped))
            if (direction == "greater" and m_val >= obs_med - 1e-12) or (
                direction == "less" and m_val <= obs_med + 1e-12
            ):
                ge += 1
        p_signflip = float((1 + ge) / float(n_boot + 1))

    return {
        "n_datasets": len(clean),
        "n_species": n_sp,
        "median": obs_med,
        "mean": obs_mean,
        "ci95_lo": ci_lo,
        "ci95_hi": ci_hi,
        "p_cluster_boot": p_boot,
        "p_species_signflip": p_signflip,
    }


def holm_bonferroni(p_values: Dict[str, float], alpha: float = 0.05) -> Dict[str, Dict[str, Any]]:
    """Step-down Holm-Bonferroni multiplicity adjustment preserving exact family-wise error <= alpha."""
    m = len(p_values)
    ordered = sorted(p_values.items(), key=lambda kv: (float(kv[1]), kv[0]))
    out: Dict[str, Dict[str, Any]] = {}
    running_max = 0.0
    rejected_prefix = True
    for rank, (key, raw_p) in enumerate(ordered):
        p = float(raw_p)
        adj = min(1.0, max(running_max, p * float(m - rank)))
        running_max = adj
        thresh = alpha / float(m - rank)
        rej = bool(rejected_prefix and p <= thresh)
        if not rej:
            rejected_prefix = False
        out[key] = {
            "raw_p": p,
            "holm_p": adj,
            "holm_threshold": thresh,
            "holm_reject": rej,
            "rank": rank + 1,
        }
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


def evaluate_holm_family(
    dataset_rows: Sequence[Dict[str, Any]],
    mic_rows: Sequence[Dict[str, Any]],
    cal_rows: Sequence[Dict[str, Any]],
    *,
    n_boot: int = 10000,
    seed: int = 42,
) -> Dict[str, Any]:
    """Evaluate all 4 pre-registered Block T1 primary hypotheses (`P1`–`P4`) under Holm (`m = 4`)."""
    # P1: Binary Balanced Accuracy (`area4b_binary` minus `rev14_gbt_refit`), direction = greater.
    p1_deltas = [
        float(r["area4b_ba"]) - float(r["rev14_gbt_ba"])
        for r in dataset_rows
        if r.get("area4b_ba") is not None and r.get("rev14_gbt_ba") is not None
    ]
    p1_sp = [
        str(r["species"])
        for r in dataset_rows
        if r.get("area4b_ba") is not None and r.get("rev14_gbt_ba") is not None
    ]
    p1_stats = species_clustered_bootstrap_ci(p1_deltas, p1_sp, direction="greater", n_boot=n_boot, seed=seed)

    # P2: VME safety (`area4b_binary` minus `rev14_gbt_refit`), direction = less (negative is reduction).
    p2_deltas = [
        float(r["area4b_vme_050"]) - float(r["rev14_gbt_vme_050"])
        for r in dataset_rows
        if r.get("area4b_vme_050") is not None and r.get("rev14_gbt_vme_050") is not None
    ]
    p2_sp = [
        str(r["species"])
        for r in dataset_rows
        if r.get("area4b_vme_050") is not None and r.get("rev14_gbt_vme_050") is not None
    ]
    p2_stats = species_clustered_bootstrap_ci(p2_deltas, p2_sp, direction="less", n_boot=n_boot, seed=seed)

    # P3: Quantitative MIC (`plate_clamped_sigma15_clip` vs `released`), primary test = NLL reduction (less).
    p3_nll_deltas = [
        float(r["area4b_mic_nll"]) - float(r["released_mic_nll"])
        for r in mic_rows
        if r.get("area4b_mic_nll") is not None and r.get("released_mic_nll") is not None
    ]
    p3_ca_deltas = [
        float(r["area4b_mic_ca"]) - float(r["released_mic_ca"])
        for r in mic_rows
        if r.get("area4b_mic_ca") is not None and r.get("released_mic_ca") is not None
    ]
    p3_ea_deltas = [
        float(r["area4b_mic_ea_exact"]) - float(r["released_mic_ea_exact"])
        for r in mic_rows
        if r.get("area4b_mic_ea_exact") is not None and r.get("released_mic_ea_exact") is not None
    ]
    p3_sp_nll = [str(r["species"]) for r in mic_rows if r.get("area4b_mic_nll") is not None and r.get("released_mic_nll") is not None]
    p3_sp_ca = [str(r["species"]) for r in mic_rows if r.get("area4b_mic_ca") is not None and r.get("released_mic_ca") is not None]
    p3_sp_ea = [str(r["species"]) for r in mic_rows if r.get("area4b_mic_ea_exact") is not None and r.get("released_mic_ea_exact") is not None]
    p3_nll_stats = species_clustered_bootstrap_ci(p3_nll_deltas, p3_sp_nll, direction="less", n_boot=n_boot, seed=seed)
    p3_ca_stats = species_clustered_bootstrap_ci(p3_ca_deltas, p3_sp_ca, direction="greater", n_boot=n_boot, seed=seed)
    p3_ea_stats = species_clustered_bootstrap_ci(p3_ea_deltas, p3_sp_ea, direction="greater", n_boot=n_boot, seed=seed)

    # P4: Clinical Calibration & Conformal Validity (relative ECE reduction >= 25%, LSWC cov in [0.87, 0.93], Mondrian gap <= 0.05).
    p4_ece_rel = []
    p4_sp = []
    lswc_covs = []
    mond_gaps = []
    for r in cal_rows:
        e_raw = r.get("ece_raw")
        e_cal = r.get("ece_platt_bayes")
        if e_raw is not None and e_cal is not None and float(e_raw) > 1e-9:
            p4_ece_rel.append((float(e_raw) - float(e_cal)) / float(e_raw))
            p4_sp.append(str(r["species"]))
        if r.get("lswc_cov_a10") is not None and math.isfinite(float(r["lswc_cov_a10"])):
            lswc_covs.append(float(r["lswc_cov_a10"]))
        if r.get("mondrian_abs_gap_a10") is not None and math.isfinite(float(r["mondrian_abs_gap_a10"])):
            mond_gaps.append(float(r["mondrian_abs_gap_a10"]))

    p4_stats = species_clustered_bootstrap_ci(p4_ece_rel, p4_sp, direction="greater", n_boot=n_boot, seed=seed)
    med_lswc_cov = float(np.median(lswc_covs)) if lswc_covs else float("nan")
    med_mond_gap = float(np.median(mond_gaps)) if mond_gaps else float("nan")

    holm = holm_bonferroni(
        {
            "P1_binary_delta_ba": p1_stats["p_cluster_boot"],
            "P2_binary_delta_vme": p2_stats["p_cluster_boot"],
            "P3_mic_interval_nll": p3_nll_stats["p_cluster_boot"],
            "P4_clinical_ece_reduction": p4_stats["p_cluster_boot"],
        },
        alpha=0.05,
    )

    p1_pass = bool(
        holm["P1_binary_delta_ba"]["holm_reject"]
        and p1_stats["median"] >= 0.020
        and p1_stats["ci95_lo"] > 0.0
    )
    p2_noninf_pass = bool(math.isfinite(p2_stats["ci95_hi"]) and p2_stats["ci95_hi"] <= 0.0)
    p2_sup_pass = bool(holm["P2_binary_delta_vme"]["holm_reject"] and p2_noninf_pass)
    p3_pass = bool(
        holm["P3_mic_interval_nll"]["holm_reject"]
        and p3_ca_stats["median"] >= 0.010
        and p3_ea_stats["median"] >= -0.010
    )
    p4_pass = bool(
        holm["P4_clinical_ece_reduction"]["holm_reject"]
        and p4_stats["median"] >= 0.25
        and (0.87 <= med_lswc_cov <= 0.93)
        and (med_mond_gap <= 0.05)
    )

    return {
        "holm_family": holm,
        "P1": {**p1_stats, "preregistered_pass": p1_pass},
        "P2": {**p2_stats, "non_inferiority_pass": p2_noninf_pass, "superiority_pass": p2_sup_pass},
        "P3": {
            "interval_nll": p3_nll_stats,
            "ca": p3_ca_stats,
            "ea_exact": p3_ea_stats,
            "preregistered_pass": p3_pass,
        },
        "P4": {
            "relative_ece_reduction": p4_stats,
            "median_lswc_cov_alpha10": med_lswc_cov,
            "median_mondrian_abs_gap_alpha10": med_mond_gap,
            "preregistered_pass": p4_pass,
        },
        "vivli_acknowledgment": VIVLI_ACKNOWLEDGMENT,
    }


def _fmt(val: Any, digits: int = 4) -> str:
    if val is None:
        return "NA"
    try:
        f = float(val)
    except (TypeError, ValueError):
        return str(val)
    if not math.isfinite(f):
        return "NA"
    return f"{f:.{digits}f}"


def aggregate_species_reports(
    species_jsons: Sequence[Path],
    out_dir: Path,
    *,
    frozen_commit_sha: str = "unrecorded",
    n_boot: int = 10000,
    seed: int = 42,
) -> Dict[str, Any]:
    """Aggregate zero-ID per-species Block T1 JSON outputs into pre-registered tables and Holm verdicts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    docs = [json.loads(Path(p).read_text(encoding="utf-8")) for p in sorted(species_jsons)]

    ds_flat: List[Dict[str, Any]] = []
    ds_unfiltered: List[Dict[str, Any]] = []
    ds_without_i: List[Dict[str, Any]] = []
    ds_first_second: List[Dict[str, Any]] = []
    mic_primary: List[Dict[str, Any]] = []
    mic_all: List[Dict[str, Any]] = []
    cal_native: List[Dict[str, Any]] = []
    vivli_rows: List[Dict[str, Any]] = []
    dedup_rows: List[Dict[str, Any]] = []
    catv2_rows: List[Dict[str, Any]] = []

    for doc in docs:
        sp = str(doc["species"])
        dedup_rows.append({
            "species": sp,
            "n_t1_unique_genomes": doc.get("n_t1_unique_genomes", 0),
            "n_t1_fetched": doc.get("n_t1_fetched", 0),
            "n_t1_dedup_clean": doc.get("n_t1_dedup_clean_genomes", 0),
            "counts_by_class": json.dumps(doc.get("dedup_summary", {}).get("counts_by_class", {}), sort_keys=True),
        })
        for d in doc.get("datasets", []):
            ds_id = str(d["dataset"])
            dc = d.get("dedup_clean", {})
            fu = d.get("full_unfiltered", {})
            wi = d.get("dedup_clean_without_i", {})
            fl = d.get("dedup_clean_first_look", {})
            sl = d.get("dedup_clean_second_look_20261112", {})
            cal = d.get("clinical_calibration", {})

            def _extract_row(sub: Dict[str, Any]) -> Dict[str, Any]:
                a4 = sub.get("area4b_full_050", {})
                gbt = sub.get("rev14_gbt", {})
                rf = sub.get("rev14_rf", {})
                las = sub.get("rev14_lasso", {})
                scm = sub.get("rev14_scm", {})
                crt = sub.get("rev14_cart", {})
                b1 = sub.get("area4b_block1_050", {})
                b12 = sub.get("area4b_block12_050", {})
                kg1 = sub.get("known_gene_v1", {})
                kg2 = sub.get("known_gene_v2", {})
                return {
                    "dataset": ds_id,
                    "species": sp,
                    "drug": str(d.get("drug", "")),
                    "single_study_caveat": int(bool(d.get("single_study_caveat", False))),
                    "n_train": int(d.get("n_train", 0)),
                    "n_test": int(sub.get("n", 0)),
                    "n_test_r": int(sub.get("n_r", 0)),
                    "n_test_s": int(sub.get("n_s", 0)),
                    "area4b_ba": a4.get("balanced_accuracy"),
                    "area4b_vme_050": a4.get("vme"),
                    "area4b_me_050": a4.get("me"),
                    "area4b_logloss": a4.get("log_loss"),
                    "area4b_block1_ba": b1.get("balanced_accuracy"),
                    "area4b_block12_ba": b12.get("balanced_accuracy"),
                    "rev14_gbt_ba": gbt.get("balanced_accuracy"),
                    "rev14_gbt_vme_050": gbt.get("vme"),
                    "rev14_gbt_me_050": gbt.get("me"),
                    "rev14_rf_ba": rf.get("balanced_accuracy"),
                    "rev14_lasso_ba": las.get("balanced_accuracy"),
                    "rev14_scm_ba": scm.get("balanced_accuracy"),
                    "rev14_cart_ba": crt.get("balanced_accuracy"),
                    "known_gene_v1_ba": kg1.get("balanced_accuracy"),
                    "known_gene_v2_ba": kg2.get("balanced_accuracy"),
                }

            if dc.get("n", 0) > 0:
                ds_flat.append(_extract_row(dc))
                catv2_rows.append({
                    "dataset": ds_id,
                    "species": sp,
                    "drug": str(d.get("drug", "")),
                    "n_clean": int(dc.get("n", 0)),
                    "reclassified_n": int(dc.get("catalog_v2_reclassified_n", 0)),
                    "net_tp_gain": int(dc.get("catalog_v2_net_tp_gain", 0)),
                    "net_fp_change": int(dc.get("catalog_v2_net_fp_change", 0)),
                    "kg_v1_ba": dc.get("known_gene_v1", {}).get("balanced_accuracy"),
                    "kg_v2_ba": dc.get("known_gene_v2", {}).get("balanced_accuracy"),
                })
            if fu.get("n", 0) > 0:
                ds_unfiltered.append(_extract_row(fu))
            if wi.get("n", 0) > 0 and d.get("n_t1_with_i_record_clean", 0) > 0:
                ds_without_i.append(_extract_row(wi))

            ds_first_second.append({
                "dataset": ds_id,
                "species": sp,
                "n_first_look": int(fl.get("n", 0)),
                "n_second_look_20261112": int(sl.get("n", 0)),
                "area4b_ba_first_look": fl.get("area4b_full_050", {}).get("balanced_accuracy"),
                "area4b_ba_second_look": sl.get("area4b_full_050", {}).get("balanced_accuracy"),
                "rev14_gbt_ba_first_look": fl.get("rev14_gbt", {}).get("balanced_accuracy"),
                "rev14_gbt_ba_second_look": sl.get("rev14_gbt", {}).get("balanced_accuracy"),
                "rev14_scm_ba_first_look": fl.get("rev14_scm", {}).get("balanced_accuracy"),
                "rev14_scm_ba_second_look": sl.get("rev14_scm", {}).get("balanced_accuracy"),
                "rev14_lasso_ba_first_look": fl.get("rev14_lasso", {}).get("balanced_accuracy"),
                "rev14_lasso_ba_second_look": sl.get("rev14_lasso", {}).get("balanced_accuracy"),
            })

            if cal:
                cn = cal.get("conformal_native", {})
                if isinstance(cn, dict) and ("by_alpha" in cn or "policy" in cn):
                    a10_v2 = cn.get("by_alpha", {}).get("a10", {}).get("nonempty_mondrian") or cn
                    cal_native.append({
                        "dataset": ds_id,
                        "species": sp,
                        "pi_train": cal.get("pi_train"),
                        "pi_t1": cal.get("pi_t1"),
                        "ece_raw": cal.get("raw_050", {}).get("ece"),
                        "ece_platt_bayes": cal.get("platt_bayes_native_3to1", {}).get("ece"),
                        "vme_3to1": cal.get("platt_bayes_native_3to1", {}).get("vme"),
                        "me_3to1": cal.get("platt_bayes_native_3to1", {}).get("me"),
                        "ppv_3to1": cal.get("platt_bayes_native_3to1", {}).get("ppv"),
                        "npv_3to1": cal.get("platt_bayes_native_3to1", {}).get("npv"),
                        "vme_5to1": cal.get("platt_bayes_native_5to1", {}).get("vme"),
                        "lswc_cov_a10": a10_v2.get("coverage"),
                        "mondrian_cov_r_a10": a10_v2.get("cov_r"),
                        "mondrian_cov_s_a10": a10_v2.get("cov_s"),
                        "mondrian_abs_gap_a10": a10_v2.get("class_gap"),
                        "lswc_singleton_a10": a10_v2.get("singleton_rate"),
                        "lswc_abstain_a10": a10_v2.get("abstain_rate"),
                        "conformal_empty_rate_a10": a10_v2.get("empty_rate"),
                        "conformal_vme_called_a10": a10_v2.get("vme_called"),
                        "conformal_me_called_a10": a10_v2.get("me_called"),
                    })
                else:
                    c10 = cn.get("a10", {})
                    cal_native.append({
                        "dataset": ds_id,
                        "species": sp,
                        "pi_train": cal.get("pi_train"),
                        "pi_t1": cal.get("pi_t1"),
                        "ece_raw": cal.get("raw_050", {}).get("ece"),
                        "ece_platt_bayes": cal.get("platt_bayes_native_3to1", {}).get("ece"),
                        "vme_3to1": cal.get("platt_bayes_native_3to1", {}).get("vme"),
                        "me_3to1": cal.get("platt_bayes_native_3to1", {}).get("me"),
                        "ppv_3to1": cal.get("platt_bayes_native_3to1", {}).get("ppv"),
                        "npv_3to1": cal.get("platt_bayes_native_3to1", {}).get("npv"),
                        "vme_5to1": cal.get("platt_bayes_native_5to1", {}).get("vme"),
                        "lswc_cov_a10": c10.get("lswc", {}).get("marginal_cov"),
                        "mondrian_cov_r_a10": c10.get("mondrian", {}).get("cov_r"),
                        "mondrian_cov_s_a10": c10.get("mondrian", {}).get("cov_s"),
                        "mondrian_abs_gap_a10": c10.get("mondrian", {}).get("mondrian_abs_gap"),
                        "lswc_singleton_a10": c10.get("lswc", {}).get("singleton_rate"),
                        "lswc_abstain_a10": c10.get("lswc", {}).get("abstention_rate"),
                        "conformal_empty_rate_a10": c10.get("mondrian", {}).get("empty_rate"),
                        "conformal_vme_called_a10": None,
                        "conformal_me_called_a10": None,
                    })
                for prog, pobj in sorted(cal.get("vivli_unpooled_by_program", {}).items()):
                    vivli_rows.append({
                        "program": prog,
                        "dataset": ds_id,
                        "species": sp,
                        "pi_program_clsi": pobj.get("pi_program_clsi"),
                        "ece_raw": pobj.get("raw_t050", {}).get("ece"),
                        "ece_platt_bayes": pobj.get("platt_bayes_3to1", {}).get("ece"),
                        "ppv_raw": pobj.get("raw_t050", {}).get("ppv"),
                        "ppv_3to1": pobj.get("platt_bayes_3to1", {}).get("ppv"),
                        "vme_3to1": pobj.get("platt_bayes_3to1", {}).get("vme"),
                        "lswc_weighted_cov_a10": pobj.get("lswc_a10", {}).get("weighted_cov"),
                    })

        for m in doc.get("mic_datasets", []):
            arms = m.get("arms", {})
            rel = arms.get("released", {})
            dual = arms.get("plate_clamped_sigma15_clip", {})
            auglag = arms.get("censoradmet_auglag", {})
            oof_b1 = arms.get("oof_auglag_b1", {})
            aft_amr = arms.get("aft_amr", {})
            resid = arms.get("amr_plus_k31_resid", {})
            primary_arm = (
                oof_b1
                if (oof_b1.get("interval_nll") is not None and math.isfinite(float(oof_b1["interval_nll"])))
                else dual
            )
            mrow = {
                "dataset": str(m["dataset"]),
                "species": sp,
                "drug": str(m.get("drug", "")),
                "primary_p3_eligible": int(bool(m.get("primary_p3_eligible", False))),
                "n_test_mic": int(m.get("n_test_mic", 0)),
                "n_test_exact": int(m.get("n_test_exact", 0)),
                "released_mic_nll": rel.get("interval_nll"),
                "released_mic_ca": rel.get("ca"),
                "released_mic_ea_exact": rel.get("ea_exact"),
                "released_mic_ea_all": rel.get("ea_all"),
                "released_mic_vme": rel.get("vme"),
                "area4b_mic_nll": primary_arm.get("interval_nll"),
                "area4b_mic_ca": primary_arm.get("ca"),
                "area4b_mic_ea_exact": primary_arm.get("ea_exact"),
                "area4b_mic_ea_all": primary_arm.get("ea_all"),
                "area4b_mic_vme": primary_arm.get("vme"),
                "oof_auglag_b1_mic_nll": oof_b1.get("interval_nll"),
                "oof_auglag_b1_mic_ca": oof_b1.get("ca"),
                "oof_auglag_b1_mic_ea_exact": oof_b1.get("ea_exact"),
                "oof_auglag_b1_mic_ea_all": oof_b1.get("ea_all"),
                "oof_auglag_b1_mic_vme": oof_b1.get("vme"),
                "plate_clamped_mic_nll": dual.get("interval_nll"),
                "auglag_mic_nll": auglag.get("interval_nll"),
                "auglag_mic_ca": auglag.get("ca"),
                "auglag_mic_ea_exact": auglag.get("ea_exact"),
                "auglag_mic_vme": auglag.get("vme"),
                "aft_amr_mic_ca": aft_amr.get("ca"),
                "resid_mic_ca": resid.get("ca"),
            }
            mic_all.append(mrow)
            if mrow["primary_p3_eligible"]:
                mic_primary.append(mrow)

    holm_primary = evaluate_holm_family(ds_flat, mic_primary, cal_native, n_boot=n_boot, seed=seed)
    holm_unfiltered = evaluate_holm_family(ds_unfiltered, mic_all, cal_native, n_boot=n_boot, seed=seed)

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

    written: List[Path] = []
    for fname, rows in (
        ("block_t1_binary_dedup_clean.tsv", ds_flat),
        ("block_t1_binary_full_unfiltered.tsv", ds_unfiltered),
        ("block_t1_mset_without_i_dual_read.tsv", ds_without_i),
        ("block_t1_first_vs_second_look.tsv", ds_first_second),
        ("block_t1_mic_results.tsv", mic_all),
        ("block_t1_clinical_calibration_native.tsv", cal_native),
        ("block_t1_vivli_unpooled_by_program.tsv", vivli_rows),
        ("block_t1_dedup_quarantine_summary.tsv", dedup_rows),
        ("block_t1_catalog_v2_verification.tsv", catv2_rows),
    ):
        p = out_dir / fname
        _write_tsv(p, rows)
        written.append(p)

    results_doc = {
        "schema": "grm-area4b-block-t1-aggregate-v1",
        "frozen_commit_sha": frozen_commit_sha,
        "n_species": len(docs),
        "n_datasets_dedup_clean": len(ds_flat),
        "n_datasets_mic_primary_p3": len(mic_primary),
        "n_datasets_mic_all": len(mic_all),
        "holm_primary_dedup_clean": holm_primary,
        "holm_sensitivity_full_unfiltered": holm_unfiltered,
        "vivli_acknowledgment": VIVLI_ACKNOWLEDGMENT,
    }
    res_json = out_dir / "results.json"
    res_json.write_text(json.dumps(results_doc, indent=2, sort_keys=True), encoding="utf-8")
    written.append(res_json)

    # Write concise zero-ID summary markdown
    p1 = holm_primary["P1"]
    p2 = holm_primary["P2"]
    p3 = holm_primary["P3"]
    p4 = holm_primary["P4"]
    hf = holm_primary["holm_family"]
    md = "\n".join([
        "# Area 4B One-Shot Sealed Holdout Evaluation (`Block T1`)",
        "",
        f"**Frozen Commit SHA:** `{frozen_commit_sha}`  ",
        f"**Species Evaluated:** `{len(docs)}` | **Scorable Datasets (`dedup_clean`):** `{len(ds_flat)}` | **Primary `P3` MIC Datasets (`>=100` MIC / `>=50` exact):** `{len(mic_primary)}`  ",
        f"**Vivli DUA Acknowledgment:** {VIVLI_ACKNOWLEDGMENT}",
        "",
        "## Pre-Registered Holm-Bonferroni (`m = 4`, `FWER <= 0.05`) Primary Verdicts (`dedup_clean`)",
        "",
        "| ID | Endpoint | N Datasets (Species) | Median Paired Delta | 95% Species-Clustered CI | Raw p | Holm p | Pre-Registered Verdict |",
        "|---|---|---:|---:|---|---:|---:|---|",
        f"| **P1** | Binary ΔBA (`area4b` − `rev14_gbt`) | {p1['n_datasets']} ({p1['n_species']}) | {_fmt(p1['median'])} | [{_fmt(p1['ci95_lo'])}, {_fmt(p1['ci95_hi'])}] | {_fmt(hf['P1_binary_delta_ba']['raw_p'])} | {_fmt(hf['P1_binary_delta_ba']['holm_p'])} | **{'PASS' if p1['preregistered_pass'] else 'FAIL'}** |",
        f"| **P2** | Binary ΔVME (`area4b` − `rev14_gbt`, 0.50) | {p2['n_datasets']} ({p2['n_species']}) | {_fmt(p2['median'])} | [{_fmt(p2['ci95_lo'])}, {_fmt(p2['ci95_hi'])}] | {_fmt(hf['P2_binary_delta_vme']['raw_p'])} | {_fmt(hf['P2_binary_delta_vme']['holm_p'])} | **{'PASS (SUPERIOR)' if p2['superiority_pass'] else ('PASS (NON-INFERIOR)' if p2['non_inferiority_pass'] else 'FAIL')}** |",
        f"| **P3** | MIC ΔNLL / ΔCA / ΔEA-exact (`dual-head` vs `released`) | {p3['interval_nll']['n_datasets']} ({p3['interval_nll']['n_species']}) | NLL {_fmt(p3['interval_nll']['median'])} / CA {_fmt(p3['ca']['median'])} / EA-ex {_fmt(p3['ea_exact']['median'])} | NLL [{_fmt(p3['interval_nll']['ci95_lo'])}, {_fmt(p3['interval_nll']['ci95_hi'])}] | {_fmt(hf['P3_mic_interval_nll']['raw_p'])} | {_fmt(hf['P3_mic_interval_nll']['holm_p'])} | **{'PASS' if p3['preregistered_pass'] else 'FAIL'}** |",
        f"| **P4** | Clinical Rel. ECE Reduction & LSWC (`α=0.10`) | {p4['relative_ece_reduction']['n_datasets']} ({p4['relative_ece_reduction']['n_species']}) | Rel. ECE {_fmt(p4['relative_ece_reduction']['median'])} / LSWC {_fmt(p4['median_lswc_cov_alpha10'])} / Gap {_fmt(p4['median_mondrian_abs_gap_alpha10'])} | ECE [{_fmt(p4['relative_ece_reduction']['ci95_lo'])}, {_fmt(p4['relative_ece_reduction']['ci95_hi'])}] | {_fmt(hf['P4_clinical_ece_reduction']['raw_p'])} | {_fmt(hf['P4_clinical_ece_reduction']['holm_p'])} | **{'PASS' if p4['preregistered_pass'] else 'FAIL'}** |",
        "",
    ])
    summary_md = out_dir / "summary.md"
    summary_md.write_text(md, encoding="utf-8")
    written.append(summary_md)

    sanitize_files_strict(written)
    return results_doc


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="Aggregate per-species Area 4B Block T1 JSON outputs")
    ap.add_argument("--species-results-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--frozen-commit-sha", default="unrecorded")
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args(argv)
    jsons = sorted(Path(args.species_results_dir).glob("*.json"))
    if not jsons:
        raise SystemExit(f"No species JSON files found in {args.species_results_dir}")
    aggregate_species_reports(
        jsons,
        Path(args.out_dir),
        frozen_commit_sha=args.frozen_commit_sha,
        n_boot=args.n_boot,
        seed=args.seed,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

