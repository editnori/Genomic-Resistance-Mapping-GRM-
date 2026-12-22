#!/usr/bin/env python3
"""S03 7-Assertion <15s Pre-Ingestion & Boundary-Spike Data Hygiene Gate.

Fast, deterministic, pure Python + NumPy/SciPy validation gate run prior to
quantitative or binary AMR model ingestion. Enforces all 7 pre-ingestion checks:

1. ``finite_values``: no NaN/Inf in targets, weights, bounds, or feature matrices.
2. ``censor_bound_ordering``: valid censoring encodings (``Exact``, ``AtMost``,
   ``Above``) with no inverted plate bounds or non-positive concentrations.
3. ``plate_edge_spike_check`` (S05 catch): flags any quantitative cohort where
   the exact-row median equals ``min_exact`` or ``max_exact`` AND at least
   ``edge_fraction_threshold`` (default ``0.25``) of exact rows pile up on that
   endpoint, reporting exact pile-up fraction and severity (``WARN`` / ``FAIL``).
4. ``breakpoint_concordance``: when binary labels and quantitative thresholds
   are both supplied, verifies exact-row label/threshold concordance >= ``0.99``.
5. ``study_shift_aumcd``: when study/batch group labels are supplied, checks
   per-study target correlation (``|rho| <= 0.15``) and per-study median-shift
   anomalies so hidden site effects are surfaced.
6. ``fold_class_support``: verifies every CV fold retains both classes and
   minimum exact support (no single-class collapse).
7. ``label_conflict_integrity``: verifies zero conflicting duplicate labels for
   identical observation keys (strictly aggregate totals; zero ID emission).

Zero-ID hygiene: sample, record, project, study, and accession identifiers are
NEVER emitted in any report field, error message, or log line.
"""

from __future__ import annotations

import argparse
import collections
import json
import math
import re
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np

try:
    from scipy import sparse as _sp_sparse
    from scipy.stats import spearmanr as _sp_spearmanr
except ImportError:  # pragma: no cover
    _sp_sparse = None
    _sp_spearmanr = None


def _is_sparse_matrix(obj: Any) -> bool:
    if _sp_sparse is not None and _sp_sparse.issparse(obj):
        return True
    return (
        hasattr(obj, "data")
        and hasattr(obj, "indices")
        and hasattr(obj, "indptr")
        and hasattr(obj, "shape")
        and hasattr(obj, "ndim")
        and not isinstance(obj, np.ndarray)
    )


def _average_ranks_1d(values: np.ndarray) -> np.ndarray:
    """Compute average tie ranks in pure NumPy (exact match to `scipy.stats.rankdata`)."""
    arr = np.asarray(values, dtype=np.float64).ravel()
    n = arr.shape[0]
    order = np.argsort(arr, kind="mergesort")
    sorted_vals = arr[order]
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def _spearman_rho(x: np.ndarray, y: np.ndarray) -> float:
    """Compute Spearman rank correlation statistic using SciPy when installed, else exact pure NumPy."""
    if _sp_spearmanr is not None:
        rho_res = _sp_spearmanr(x, y)
        return float(rho_res.statistic) if hasattr(rho_res, "statistic") else float(rho_res[0])
    rx = _average_ranks_1d(x)
    ry = _average_ranks_1d(y)
    dx = rx - float(np.mean(rx))
    dy = ry - float(np.mean(ry))
    denom = float(np.sqrt(np.sum(dx * dx) * np.sum(dy * dy)))
    if not math.isfinite(denom) or denom <= 0.0:
        return float("nan")
    return float(np.clip(np.sum(dx * dy) / denom, -1.0, 1.0))

GATE_SCHEMA = "grm-data-hygiene-gate-v1"
VALID_CENSOR_ENCODINGS: frozenset[str] = frozenset({"Exact", "AtMost", "Above"})

# Patterns that match common biological sample/project/assembly accessions.
# Checked against all report string fields to enforce zero-ID hygiene.
_FORBIDDEN_ACCESSION_RE = re.compile(
    r"\b(?:PRJ[A-Z]{2}\d+|SAM[A-Z]\d+|SRS\d+|SRR\d+|ERR\d+|DRR\d+|GCA_\d+(?:\.\d+)?|GCF_\d+(?:\.\d+)?)\b"
)


@dataclass(frozen=True)
class AssertionResult:
    """Structured outcome for a single data hygiene assertion."""

    name: str
    passed: bool
    severity: str  # "PASS", "WARN", or "FAIL"
    message: str
    metrics: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "name": self.name,
            "passed": bool(self.passed),
            "severity": self.severity,
            "message": self.message,
            "metrics": dict(self.metrics),
        }


@dataclass(frozen=True)
class HygieneReport:
    """Aggregate report returned by :func:`run_data_hygiene_gate`."""

    passed: bool
    assertions: List[AssertionResult]
    flagged_cohorts: List[Dict[str, Any]]
    n_rows: int
    n_cohorts: int
    elapsed_seconds: float
    schema: str = GATE_SCHEMA

    def to_dict(self) -> Dict[str, Any]:
        """Serialize stable results. Runtime telemetry stays on the report object."""
        return {
            "schema": self.schema,
            "passed": bool(self.passed),
            "n_rows": int(self.n_rows),
            "n_cohorts": int(self.n_cohorts),
            "assertions": [a.to_dict() for a in self.assertions],
            "flagged_cohorts": [dict(fc) for fc in self.flagged_cohorts],
        }

    def assertion_by_name(self, name: str) -> AssertionResult:
        for item in self.assertions:
            if item.name == name:
                return item
        raise KeyError(f"Unknown assertion: {name!r}")


def _iter_strings(obj: Any) -> Iterable[str]:
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, Mapping):
        for k, v in obj.items():
            if isinstance(k, str):
                yield k
            yield from _iter_strings(v)
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            yield from _iter_strings(item)


def assert_zero_id_hygiene(
    report: Union[HygieneReport, Mapping[str, Any]],
    *,
    forbidden_ids: Optional[Sequence[Any]] = None,
) -> None:
    """Verify no sample/project/accession IDs appear anywhere in a report."""
    payload = report.to_dict() if isinstance(report, HygieneReport) else dict(report)
    id_tokens = tuple(
        str(tok)
        for tok in (forbidden_ids or ())
        if tok is not None and str(tok).strip()
    )
    accession_hits = 0
    explicit_hits = 0
    for text in _iter_strings(payload):
        if _FORBIDDEN_ACCESSION_RE.search(text):
            accession_hits += 1
        for tok in id_tokens:
            if tok in text:
                explicit_hits += 1
    if accession_hits > 0 or explicit_hits > 0:
        raise ValueError(
            f"Zero-ID hygiene violation detected "
            f"(accession_hits={accession_hits}, explicit_id_hits={explicit_hits})"
        )


def _as_float_1d(arr: Optional[Sequence[Any] | np.ndarray], name: str) -> Optional[np.ndarray]:
    if arr is None:
        return None
    out = np.asarray(arr, dtype=np.float64)
    if out.ndim != 1:
        raise ValueError(f"{name} must be 1D, got shape {out.shape}")
    return out


def _as_binary_1d(arr: Optional[Sequence[Any] | np.ndarray]) -> Optional[np.ndarray]:
    """Normalize binary labels (bool, 0/1, or 'R'/'S') to a 1D bool array."""
    if arr is None:
        return None
    raw = np.asarray(arr)
    if raw.ndim != 1:
        raise ValueError(f"y_binary must be 1D, got shape {raw.shape}")
    if raw.dtype == np.bool_:
        return raw.astype(bool, copy=False)
    if np.issubdtype(raw.dtype, np.number):
        if not np.all(np.isfinite(raw)):
            raise ValueError("y_binary contains non-finite numeric values")
        uniq = np.unique(raw)
        if not np.all(np.isin(uniq, [0, 1])):
            raise ValueError("Numeric y_binary must contain only 0 and 1")
        return raw.astype(np.int64) == 1
    out = np.empty(raw.shape[0], dtype=bool)
    for idx, val in enumerate(raw.tolist()):
        if isinstance(val, bool):
            out[idx] = val
        elif isinstance(val, (int, np.integer)) and int(val) in (0, 1):
            out[idx] = bool(int(val))
        elif isinstance(val, str):
            low = val.strip().lower()
            if low in ("r", "resistant", "1", "true"):
                out[idx] = True
            elif low in ("s", "susceptible", "0", "false"):
                out[idx] = False
            else:
                raise ValueError("y_binary contains an unrecognized categorical label")
        else:
            raise ValueError("y_binary contains an unsupported label type")
    return out


def _count_non_finite_features(X: Any) -> Tuple[int, Optional[int]]:
    """Count non-finite entries in dense/sparse X (or list/dict of blocks) without densifying."""
    if X is None:
        return 0, None
    if isinstance(X, Mapping):
        blocks = list(X.values())
    elif isinstance(X, (list, tuple)) and len(X) > 0 and (
        isinstance(X[0], np.ndarray) or _is_sparse_matrix(X[0])
    ):
        blocks = list(X)
    else:
        blocks = [X]

    total_bad = 0
    n_rows: Optional[int] = None
    for blk in blocks:
        if _is_sparse_matrix(blk):
            if blk.ndim != 2:
                raise ValueError(f"Feature matrix block must be 2D, got ndim={blk.ndim}")
            rows = int(blk.shape[0])
            data = np.asarray(blk.data, dtype=np.float64)
            total_bad += int(np.sum(~np.isfinite(data)))
        else:
            arr = np.asarray(blk, dtype=np.float64)
            if arr.ndim != 2:
                raise ValueError(f"Feature matrix block must be 2D, got shape {arr.shape}")
            rows = int(arr.shape[0])
            total_bad += int(np.sum(~np.isfinite(arr)))
        if n_rows is None:
            n_rows = rows
        elif rows != n_rows:
            raise ValueError(f"Feature block row count mismatch: {rows} != {n_rows}")
    return total_bad, n_rows


def _infer_n_rows(
    arrays: Sequence[Tuple[str, Optional[Any]]],
    x_rows: Optional[int],
) -> int:
    n_rows: Optional[int] = x_rows
    for name, arr in arrays:
        if arr is None:
            continue
        length = int(len(arr))
        if n_rows is None:
            n_rows = length
        elif length != n_rows:
            raise ValueError(f"Input length mismatch for {name}: {length} != {n_rows}")
    return 0 if n_rows is None else int(n_rows)


def _check_finite_values(
    y_quant: Optional[np.ndarray],
    weights: Optional[np.ndarray],
    concentrations: Optional[np.ndarray],
    lower_bounds: Optional[np.ndarray],
    upper_bounds: Optional[np.ndarray],
    X: Any,
) -> AssertionResult:
    bad_targets = int(np.sum(~np.isfinite(y_quant))) if y_quant is not None else 0
    bad_conc = int(np.sum(~np.isfinite(concentrations))) if concentrations is not None else 0
    bad_weights = int(np.sum(~np.isfinite(weights))) if weights is not None else 0
    neg_weights = int(np.sum(weights[np.isfinite(weights)] < 0.0)) if weights is not None else 0
    bad_lo = int(np.sum(~np.isfinite(lower_bounds))) if lower_bounds is not None else 0
    bad_hi = int(np.sum(~np.isfinite(upper_bounds))) if upper_bounds is not None else 0
    bad_bounds = bad_lo + bad_hi
    bad_features, _ = _count_non_finite_features(X)

    total_bad = bad_targets + bad_conc + bad_weights + bad_bounds + bad_features
    passed = (total_bad == 0) and (neg_weights == 0)
    severity = "PASS" if passed else "FAIL"
    msg = (
        "All targets, weights, bounds, and features are finite."
        if passed
        else (
            f"Detected non-finite or negative-weight entries "
            f"(targets={bad_targets}, concentrations={bad_conc}, weights={bad_weights}, "
            f"neg_weights={neg_weights}, bounds={bad_bounds}, features={bad_features})."
        )
    )
    return AssertionResult(
        name="finite_values",
        passed=passed,
        severity=severity,
        message=msg,
        metrics={
            "non_finite_targets": bad_targets,
            "non_finite_concentrations": bad_conc,
            "non_finite_weights": bad_weights,
            "negative_weights": neg_weights,
            "non_finite_bounds": bad_bounds,
            "non_finite_features": bad_features,
            "total_non_finite": total_bad,
        },
    )


def _check_censor_bound_ordering(
    y_quant: Optional[np.ndarray],
    censor: Optional[Sequence[Any]],
    concentrations: Optional[np.ndarray],
    lower_bounds: Optional[np.ndarray],
    upper_bounds: Optional[np.ndarray],
    plate_bounds: Optional[Union[Tuple[float, float], Mapping[str, Tuple[float, float]]]],
    cohort_labels: Sequence[str],
    values_are_log2: bool,
) -> AssertionResult:
    invalid_censor_count = 0
    censor_list: Optional[List[str]] = None
    if censor is not None:
        censor_list = []
        for c in censor:
            if isinstance(c, str) and c in VALID_CENSOR_ENCODINGS:
                censor_list.append(c)
            else:
                censor_list.append("__INVALID__")
                invalid_censor_count += 1

    non_positive_conc = 0
    if concentrations is not None:
        fin = np.isfinite(concentrations)
        non_positive_conc += int(np.sum(concentrations[fin] <= 0.0))
    elif y_quant is not None and not values_are_log2:
        fin = np.isfinite(y_quant)
        non_positive_conc += int(np.sum(y_quant[fin] <= 0.0))

    inverted_bounds = 0
    out_of_bound_rows = 0

    if plate_bounds is not None:
        if isinstance(plate_bounds, Mapping):
            for _cohort_key, bnd in plate_bounds.items():
                lo, hi = float(bnd[0]), float(bnd[1])
                if not (math.isfinite(lo) and math.isfinite(hi)) or lo > hi:
                    inverted_bounds += 1
                elif not values_are_log2 and (lo <= 0.0 or hi <= 0.0):
                    non_positive_conc += 1
        else:
            lo, hi = float(plate_bounds[0]), float(plate_bounds[1])
            if not (math.isfinite(lo) and math.isfinite(hi)) or lo > hi:
                inverted_bounds += 1
            elif not values_are_log2 and (lo <= 0.0 or hi <= 0.0):
                non_positive_conc += 1

    if lower_bounds is not None and upper_bounds is not None:
        both_fin = np.isfinite(lower_bounds) & np.isfinite(upper_bounds)
        inverted_bounds += int(np.sum(lower_bounds[both_fin] > upper_bounds[both_fin]))
        if not values_are_log2:
            lo_fin = np.isfinite(lower_bounds)
            hi_fin = np.isfinite(upper_bounds)
            non_positive_conc += int(np.sum(lower_bounds[lo_fin] <= 0.0))
            non_positive_conc += int(np.sum(upper_bounds[hi_fin] <= 0.0))

    if y_quant is not None and (lower_bounds is not None or upper_bounds is not None):
        n = y_quant.shape[0]
        for i in range(n):
            val = y_quant[i]
            if not math.isfinite(val):
                continue
            c_code = censor_list[i] if censor_list is not None else "Exact"
            lo_i = lower_bounds[i] if lower_bounds is not None else -math.inf
            hi_i = upper_bounds[i] if upper_bounds is not None else math.inf
            if not (math.isfinite(lo_i) or lo_i == -math.inf) or not (math.isfinite(hi_i) or hi_i == math.inf):
                continue
            if lo_i > hi_i:
                continue
            if c_code == "Exact":
                if val < lo_i - 1e-12 or val > hi_i + 1e-12:
                    out_of_bound_rows += 1
            elif c_code == "AtMost":
                if val < lo_i - 1e-12:
                    out_of_bound_rows += 1
            elif c_code == "Above":
                if val > hi_i + 1e-12:
                    out_of_bound_rows += 1

    passed = (
        invalid_censor_count == 0
        and non_positive_conc == 0
        and inverted_bounds == 0
        and out_of_bound_rows == 0
    )
    severity = "PASS" if passed else "FAIL"
    msg = (
        "All censoring encodings, concentrations, and plate bounds are valid and ordered."
        if passed
        else (
            f"Censor/bound violation detected "
            f"(invalid_censor={invalid_censor_count}, non_positive_conc={non_positive_conc}, "
            f"inverted_bounds={inverted_bounds}, out_of_bound_rows={out_of_bound_rows})."
        )
    )
    return AssertionResult(
        name="censor_bound_ordering",
        passed=passed,
        severity=severity,
        message=msg,
        metrics={
            "invalid_censor_count": invalid_censor_count,
            "non_positive_concentration_count": non_positive_conc,
            "inverted_bound_count": inverted_bounds,
            "out_of_bound_row_count": out_of_bound_rows,
            "n_cohorts_checked": len(set(cohort_labels)) if cohort_labels else 0,
        },
    )


def _check_plate_edge_spike(
    y_quant: Optional[np.ndarray],
    censor: Optional[Sequence[Any]],
    cohort_labels: Sequence[str],
    *,
    edge_fraction_threshold: float,
    edge_fail_threshold: float,
    warn_only_edge_spike: bool,
    min_exact_rows: int = 2,
) -> Tuple[AssertionResult, List[Dict[str, Any]]]:
    if y_quant is None or y_quant.shape[0] == 0:
        return (
            AssertionResult(
                name="plate_edge_spike_check",
                passed=True,
                severity="PASS",
                message="Skipped plate_edge_spike_check (no quantitative targets supplied).",
                metrics={"evaluated": False, "n_cohorts_checked": 0, "n_flagged_cohorts": 0},
            ),
            [],
        )

    is_exact = np.isfinite(y_quant)
    if censor is not None:
        is_exact &= np.array([c == "Exact" for c in censor], dtype=bool)

    cohort_to_indices: Dict[str, List[int]] = collections.defaultdict(list)
    for idx, coh in enumerate(cohort_labels):
        cohort_to_indices[coh].append(idx)

    flagged: List[Dict[str, Any]] = []
    max_edge_fraction = 0.0
    n_cohorts_checked = 0
    has_fail = False
    has_warn = False

    for cohort_idx, coh in enumerate(sorted(cohort_to_indices)):
        idx_arr = np.asarray(cohort_to_indices[coh], dtype=np.int64)
        exact_vals = y_quant[idx_arr[is_exact[idx_arr]]]
        n_exact = int(exact_vals.shape[0])
        if n_exact < min_exact_rows:
            continue
        n_cohorts_checked += 1

        min_exact = float(np.min(exact_vals))
        max_exact = float(np.max(exact_vals))
        med_exact = float(np.median(exact_vals))

        frac_min = float(np.mean(np.isclose(exact_vals, min_exact, atol=1e-12, rtol=0.0)))
        frac_max = float(np.mean(np.isclose(exact_vals, max_exact, atol=1e-12, rtol=0.0)))
        med_eq_min = abs(med_exact - min_exact) <= 1e-12
        med_eq_max = abs(med_exact - max_exact) <= 1e-12

        lower_spike = med_eq_min and (frac_min >= edge_fraction_threshold)
        upper_spike = med_eq_max and (frac_max >= edge_fraction_threshold)

        if lower_spike or upper_spike:
            if lower_spike and upper_spike:
                edge_side = "both"
                pileup_frac = max(frac_min, frac_max)
            elif lower_spike:
                edge_side = "min_exact"
                pileup_frac = frac_min
            else:
                edge_side = "max_exact"
                pileup_frac = frac_max

            max_edge_fraction = max(max_edge_fraction, pileup_frac)
            if warn_only_edge_spike or pileup_frac < edge_fail_threshold:
                sev = "WARN"
                has_warn = True
            else:
                sev = "FAIL"
                has_fail = True

            flagged.append({
                "cohort_index": cohort_idx,
                "cohort": coh,
                "assertion": "plate_edge_spike_check",
                "severity": sev,
                "edge_side": edge_side,
                "edge_fraction": round(pileup_frac, 6),
                "n_exact": n_exact,
                "min_exact": round(min_exact, 6),
                "median_exact": round(med_exact, 6),
                "max_exact": round(max_exact, 6),
            })

    if has_fail:
        severity = "FAIL"
        passed = False
    elif has_warn:
        severity = "WARN"
        passed = True
    else:
        severity = "PASS"
        passed = True

    msg = (
        f"No plate-edge boundary spikes detected across {n_cohorts_checked} quantitative cohort(s)."
        if not flagged
        else (
            f"Flagged {len(flagged)}/{n_cohorts_checked} quantitative cohort(s) with exact-row "
            f"plate-edge pile-up (max_edge_fraction={max_edge_fraction:.4f}, severity={severity})."
        )
    )
    return (
        AssertionResult(
            name="plate_edge_spike_check",
            passed=passed,
            severity=severity,
            message=msg,
            metrics={
                "evaluated": True,
                "n_cohorts_checked": n_cohorts_checked,
                "n_flagged_cohorts": len(flagged),
                "flagged_fraction": round(
                    len(flagged) / float(n_cohorts_checked), 6
                ) if n_cohorts_checked > 0 else 0.0,
                "max_edge_fraction": round(max_edge_fraction, 6),
                "edge_fraction_threshold": float(edge_fraction_threshold),
                "edge_fail_threshold": float(edge_fail_threshold),
            },
        ),
        flagged,
    )


def _resolve_breakpoints(
    breakpoint: Union[float, np.ndarray, Sequence[float], Mapping[str, float]],
    cohort_labels: Sequence[str],
    n_rows: int,
) -> np.ndarray:
    if isinstance(breakpoint, Mapping):
        out = np.full(n_rows, np.nan, dtype=np.float64)
        for i, coh in enumerate(cohort_labels):
            if coh in breakpoint and breakpoint[coh] is not None:
                out[i] = float(breakpoint[coh])
        return out
    if np.ndim(breakpoint) == 0:
        return np.full(n_rows, float(breakpoint), dtype=np.float64)
    arr = np.asarray(breakpoint, dtype=np.float64)
    if arr.shape != (n_rows,):
        raise ValueError(f"breakpoint array length {arr.shape} != n_rows ({n_rows})")
    return arr


def _check_breakpoint_concordance(
    y_quant: Optional[np.ndarray],
    y_binary: Optional[np.ndarray],
    censor: Optional[Sequence[Any]],
    breakpoint: Optional[Union[float, np.ndarray, Sequence[float], Mapping[str, float]]],
    cohort_labels: Sequence[str],
    *,
    min_concordance: float,
    breakpoint_inclusive: bool,
) -> Tuple[AssertionResult, List[Dict[str, Any]]]:
    if y_quant is None or y_binary is None or breakpoint is None or y_quant.shape[0] == 0:
        return (
            AssertionResult(
                name="breakpoint_concordance",
                passed=True,
                severity="PASS",
                message="Skipped breakpoint_concordance (binary labels, quantitative values, or breakpoint not all supplied).",
                metrics={"evaluated": False, "n_exact_checked": 0},
            ),
            [],
        )

    bp_arr = _resolve_breakpoints(breakpoint, cohort_labels, y_quant.shape[0])
    mask = np.isfinite(y_quant) & np.isfinite(bp_arr)
    if censor is not None:
        mask &= np.array([c == "Exact" for c in censor], dtype=bool)

    n_checked = int(np.sum(mask))
    if n_checked == 0:
        return (
            AssertionResult(
                name="breakpoint_concordance",
                passed=True,
                severity="PASS",
                message="No exact rows with finite quantitative values and breakpoints to evaluate.",
                metrics={"evaluated": False, "n_exact_checked": 0},
            ),
            [],
        )

    quant_r = (y_quant[mask] >= bp_arr[mask] - 1e-12) if breakpoint_inclusive else (y_quant[mask] > bp_arr[mask] + 1e-12)
    matches = quant_r == y_binary[mask]
    n_concordant = int(np.sum(matches))
    concordance = float(n_concordant) / float(n_checked)

    cohort_to_indices: Dict[str, List[int]] = collections.defaultdict(list)
    for idx, coh in enumerate(cohort_labels):
        if mask[idx]:
            cohort_to_indices[coh].append(idx)

    flagged: List[Dict[str, Any]] = []
    min_cohort_conc = 1.0
    for cohort_idx, coh in enumerate(sorted(cohort_to_indices)):
        idxs = np.asarray(cohort_to_indices[coh], dtype=np.int64)
        q_r = (y_quant[idxs] >= bp_arr[idxs] - 1e-12) if breakpoint_inclusive else (y_quant[idxs] > bp_arr[idxs] + 1e-12)
        c_conc = float(np.mean(q_r == y_binary[idxs]))
        min_cohort_conc = min(min_cohort_conc, c_conc)
        if c_conc < min_concordance:
            flagged.append({
                "cohort_index": cohort_idx,
                "cohort": coh,
                "assertion": "breakpoint_concordance",
                "severity": "FAIL",
                "concordance": round(c_conc, 6),
                "n_exact_checked": int(idxs.shape[0]),
            })

    passed = (concordance >= min_concordance) and (len(flagged) == 0)
    severity = "PASS" if passed else "FAIL"
    msg = (
        f"Exact-row breakpoint concordance {concordance:.4f} >= {min_concordance:.4f} "
        f"across {n_checked} exact rows."
        if passed
        else (
            f"Breakpoint concordance failure: overall={concordance:.4f}, "
            f"min_cohort={min_cohort_conc:.4f} < {min_concordance:.4f} "
            f"({n_checked - n_concordant}/{n_checked} discordant exact rows)."
        )
    )
    return (
        AssertionResult(
            name="breakpoint_concordance",
            passed=passed,
            severity=severity,
            message=msg,
            metrics={
                "evaluated": True,
                "n_exact_checked": n_checked,
                "n_concordant": n_concordant,
                "n_discordant": n_checked - n_concordant,
                "concordance": round(concordance, 6),
                "min_cohort_concordance": round(min_cohort_conc, 6),
                "min_concordance_threshold": float(min_concordance),
            },
        ),
        flagged,
    )


def _check_study_shift_aumcd(
    y_quant: Optional[np.ndarray],
    y_binary: Optional[np.ndarray],
    study_labels: Optional[Sequence[Any]],
    *,
    max_study_shift_rho: float,
    study_median_shift_iqr_mult: float,
    min_study_size: int = 3,
) -> AssertionResult:
    if study_labels is None or (y_quant is None and y_binary is None):
        return AssertionResult(
            name="study_shift_aumcd",
            passed=True,
            severity="PASS",
            message="Skipped study_shift_aumcd (study labels or targets not supplied).",
            metrics={"evaluated": False, "n_studies": 0},
        )

    y_target = y_quant if y_quant is not None else y_binary.astype(np.float64)  # type: ignore[union-attr]
    is_quant = y_quant is not None
    fin_mask = np.isfinite(y_target)
    y_fin = y_target[fin_mask]
    # Map study labels to opaque integer indices immediately so raw study/project IDs are never retained.
    raw_studies = [study_labels[i] for i in np.flatnonzero(fin_mask)]
    study_to_int: Dict[Any, int] = {}
    study_codes = np.empty(len(raw_studies), dtype=np.int64)
    for i, s in enumerate(raw_studies):
        code = study_to_int.get(s)
        if code is None:
            code = len(study_to_int)
            study_to_int[s] = code
        study_codes[i] = code

    n_studies = len(study_to_int)
    if n_studies < 2 or y_fin.shape[0] < 4:
        return AssertionResult(
            name="study_shift_aumcd",
            passed=True,
            severity="PASS",
            message="Skipped study_shift_aumcd (fewer than 2 distinct studies with finite targets).",
            metrics={"evaluated": False, "n_studies": n_studies},
        )

    target_is_constant = float(np.ptp(y_fin)) <= 1e-12
    global_med = float(np.median(y_fin))
    q25, q75 = np.percentile(y_fin, [25.0, 75.0])
    global_iqr = float(q75 - q25)

    max_abs_rho = 0.0
    max_median_shift = 0.0
    max_norm_median_shift = 0.0
    n_rho_flagged = 0
    n_median_flagged = 0
    n_evaluated_studies = 0

    for code in range(n_studies):
        in_study = study_codes == code
        n_s = int(np.sum(in_study))
        if n_s < min_study_size or n_s == y_fin.shape[0]:
            continue
        n_evaluated_studies += 1

        if not target_is_constant:
            rho_val = _spearman_rho(in_study.astype(np.float64), y_fin)
            if math.isfinite(rho_val):
                abs_rho = abs(rho_val)
                max_abs_rho = max(max_abs_rho, abs_rho)
                if abs_rho > max_study_shift_rho:
                    n_rho_flagged += 1

        study_med = float(np.median(y_fin[in_study]))
        med_shift = abs(study_med - global_med)
        max_median_shift = max(max_median_shift, med_shift)
        if is_quant and global_iqr > 1e-12:
            norm_shift = med_shift / global_iqr
            max_norm_median_shift = max(max_norm_median_shift, norm_shift)
            if norm_shift > study_median_shift_iqr_mult:
                n_median_flagged += 1

    passed = (n_rho_flagged == 0) and (n_median_flagged == 0)
    severity = "PASS" if passed else "FAIL"
    msg = (
        f"Study/batch shift within bounds across {n_evaluated_studies} evaluated study group(s) "
        f"(max_abs_rho={max_abs_rho:.4f} <= {max_study_shift_rho:.4f})."
        if passed
        else (
            f"Study/batch shift anomaly detected across {n_evaluated_studies} study group(s) "
            f"(max_abs_rho={max_abs_rho:.4f}, rho_flagged_studies={n_rho_flagged}, "
            f"median_shift_flagged_studies={n_median_flagged}, "
            f"max_norm_median_shift={max_norm_median_shift:.4f})."
        )
    )
    return AssertionResult(
        name="study_shift_aumcd",
        passed=passed,
        severity=severity,
        message=msg,
        metrics={
            "evaluated": True,
            "n_studies": n_studies,
            "n_evaluated_studies": n_evaluated_studies,
            "max_abs_rho": round(max_abs_rho, 6),
            "max_study_shift_rho_threshold": float(max_study_shift_rho),
            "n_rho_flagged_studies": n_rho_flagged,
            "max_median_shift": round(max_median_shift, 6),
            "max_norm_median_shift": round(max_norm_median_shift, 6),
            "study_median_shift_iqr_mult": float(study_median_shift_iqr_mult),
            "n_median_flagged_studies": n_median_flagged,
        },
    )


def _check_fold_class_support(
    fold_labels: Optional[Sequence[Any]],
    y_binary: Optional[np.ndarray],
    y_quant: Optional[np.ndarray],
    censor: Optional[Sequence[Any]],
    *,
    min_fold_class_support: int,
    min_fold_exact_support: int,
) -> AssertionResult:
    if fold_labels is None:
        return AssertionResult(
            name="fold_class_support",
            passed=True,
            severity="PASS",
            message="Skipped fold_class_support (no fold assignments supplied).",
            metrics={"evaluated": False, "n_folds": 0},
        )

    folds_arr = np.asarray(fold_labels)
    if folds_arr.ndim != 1:
        raise ValueError(f"fold_labels must be 1D, got shape {folds_arr.shape}")

    # Ignore negative sentinel fold labels (e.g. -1 for unassigned rows) if integer-typed.
    if np.issubdtype(folds_arr.dtype, np.integer):
        valid_fold_ids = [int(f) for f in np.unique(folds_arr) if int(f) >= 0]
    else:
        valid_fold_ids = list(dict.fromkeys(folds_arr.tolist()))

    if len(valid_fold_ids) == 0:
        return AssertionResult(
            name="fold_class_support",
            passed=False,
            severity="FAIL",
            message="No valid cross-validation folds found in fold_labels.",
            metrics={"evaluated": True, "n_folds": 0, "n_collapsed_folds": 0, "n_low_exact_folds": 0},
        )

    is_exact: Optional[np.ndarray] = None
    if y_quant is not None:
        is_exact = np.isfinite(y_quant)
        if censor is not None:
            is_exact &= np.array([c == "Exact" for c in censor], dtype=bool)

    n_collapsed = 0
    n_low_exact = 0
    min_pos: Optional[int] = None
    min_neg: Optional[int] = None
    min_exact: Optional[int] = None

    for fid in valid_fold_ids:
        mask = folds_arr == fid
        if y_binary is not None:
            n_pos = int(np.sum(y_binary[mask]))
            n_neg = int(np.sum(~y_binary[mask]))
            min_pos = n_pos if min_pos is None else min(min_pos, n_pos)
            min_neg = n_neg if min_neg is None else min(min_neg, n_neg)
            if n_pos < min_fold_class_support or n_neg < min_fold_class_support:
                n_collapsed += 1
        if is_exact is not None:
            n_ex = int(np.sum(is_exact[mask]))
            min_exact = n_ex if min_exact is None else min(min_exact, n_ex)
            if n_ex < min_fold_exact_support:
                n_low_exact += 1

    passed = (n_collapsed == 0) and (n_low_exact == 0)
    severity = "PASS" if passed else "FAIL"
    msg = (
        f"All {len(valid_fold_ids)} CV fold(s) satisfy class and exact support minimums."
        if passed
        else (
            f"CV fold support failure across {len(valid_fold_ids)} fold(s) "
            f"(collapsed_class_folds={n_collapsed}, low_exact_folds={n_low_exact})."
        )
    )
    return AssertionResult(
        name="fold_class_support",
        passed=passed,
        severity=severity,
        message=msg,
        metrics={
            "evaluated": True,
            "n_folds": len(valid_fold_ids),
            "n_collapsed_folds": n_collapsed,
            "n_low_exact_folds": n_low_exact,
            "min_fold_pos": min_pos,
            "min_fold_neg": min_neg,
            "min_fold_exact": min_exact,
            "min_fold_class_support": int(min_fold_class_support),
            "min_fold_exact_support": int(min_fold_exact_support),
        },
    )


def _check_label_conflict_integrity(
    observation_keys: Optional[Sequence[Any]],
    y_binary: Optional[np.ndarray],
    y_quant: Optional[np.ndarray],
    censor: Optional[Sequence[Any]],
) -> AssertionResult:
    if observation_keys is None or (y_binary is None and y_quant is None):
        return AssertionResult(
            name="label_conflict_integrity",
            passed=True,
            severity="PASS",
            message="Skipped label_conflict_integrity (observation keys or labels not supplied).",
            metrics={"evaluated": False, "n_unique_keys": 0, "n_conflict_keys": 0},
        )

    # Group row indices strictly in memory; NEVER copy or emit key values into output.
    key_to_rows: Dict[Any, List[int]] = collections.defaultdict(list)
    for idx, key in enumerate(observation_keys):
        norm_key = tuple(key) if isinstance(key, list) else key
        key_to_rows[norm_key].append(idx)

    n_unique_keys = len(key_to_rows)
    n_duplicate_keys = 0
    n_binary_conflict_keys = 0
    n_quant_conflict_keys = 0
    n_conflict_keys = 0
    n_conflict_rows = 0

    for idxs in key_to_rows.values():
        if len(idxs) < 2:
            continue
        n_duplicate_keys += 1
        bin_conflict = False
        quant_conflict = False

        if y_binary is not None:
            vals = y_binary[idxs]
            if bool(np.any(vals)) and bool(np.any(~vals)):
                bin_conflict = True

        if y_quant is not None:
            q_vals = y_quant[idxs]
            c_vals = [censor[i] for i in idxs] if censor is not None else ["Exact"] * len(idxs)
            # Any differing finite Exact values or differing censor/value pairs for identical keys count as conflict.
            exact_vals = [float(v) for v, c in zip(q_vals, c_vals) if c == "Exact" and math.isfinite(v)]
            if len(exact_vals) >= 2 and (max(exact_vals) - min(exact_vals) > 1e-12):
                quant_conflict = True
            else:
                sigs = {
                    (str(c), round(float(v), 12) if math.isfinite(v) else "NONFINITE")
                    for v, c in zip(q_vals, c_vals)
                }
                if len(sigs) > 1:
                    quant_conflict = True

        if bin_conflict:
            n_binary_conflict_keys += 1
        if quant_conflict:
            n_quant_conflict_keys += 1
        if bin_conflict or quant_conflict:
            n_conflict_keys += 1
            n_conflict_rows += len(idxs)

    passed = n_conflict_keys == 0
    severity = "PASS" if passed else "FAIL"
    msg = (
        f"Zero label conflicts across {n_unique_keys} unique observation key(s) "
        f"({n_duplicate_keys} duplicate key(s) checked)."
        if passed
        else (
            f"Detected {n_conflict_keys} conflicting duplicate observation key(s) "
            f"affecting {n_conflict_rows} row(s) "
            f"(binary_conflicts={n_binary_conflict_keys}, quant_conflicts={n_quant_conflict_keys})."
        )
    )
    return AssertionResult(
        name="label_conflict_integrity",
        passed=passed,
        severity=severity,
        message=msg,
        metrics={
            "evaluated": True,
            "n_unique_keys": n_unique_keys,
            "n_duplicate_keys": n_duplicate_keys,
            "n_conflict_keys": n_conflict_keys,
            "n_binary_conflict_keys": n_binary_conflict_keys,
            "n_quant_conflict_keys": n_quant_conflict_keys,
            "n_conflict_rows": n_conflict_rows,
        },
    )


def run_data_hygiene_gate(
    *,
    y_quant: Optional[Union[np.ndarray, Sequence[float]]] = None,
    y_binary: Optional[Union[np.ndarray, Sequence[Any]]] = None,
    censor: Optional[Sequence[Any]] = None,
    concentrations: Optional[Union[np.ndarray, Sequence[float]]] = None,
    lower_bounds: Optional[Union[np.ndarray, Sequence[float]]] = None,
    upper_bounds: Optional[Union[np.ndarray, Sequence[float]]] = None,
    plate_bounds: Optional[Union[Tuple[float, float], Mapping[str, Tuple[float, float]]]] = None,
    weights: Optional[Union[np.ndarray, Sequence[float]]] = None,
    X: Any = None,
    cohort_labels: Optional[Sequence[str]] = None,
    breakpoint: Optional[Union[float, np.ndarray, Sequence[float], Mapping[str, float]]] = None,
    study_labels: Optional[Sequence[Any]] = None,
    fold_labels: Optional[Sequence[Any]] = None,
    observation_keys: Optional[Sequence[Any]] = None,
    values_are_log2: bool = True,
    edge_fraction_threshold: float = 0.25,
    edge_fail_threshold: float = 0.50,
    warn_only_edge_spike: bool = False,
    min_breakpoint_concordance: float = 0.99,
    breakpoint_inclusive: bool = True,
    max_study_shift_rho: float = 0.15,
    study_median_shift_iqr_mult: float = 1.5,
    min_study_size: int = 3,
    min_fold_class_support: int = 1,
    min_fold_exact_support: int = 1,
    require_non_empty: bool = False,
) -> HygieneReport:
    """Run the 7-assertion S03 pre-ingestion and boundary-spike data hygiene gate.

    Returns a deterministic :class:`HygieneReport` with zero sample/project/accession IDs.
    When `require_non_empty=True`, fails closed with `ValueError` if zero rows are provided.
    """
    t0 = time.perf_counter()

    if not (0.0 < edge_fraction_threshold <= 1.0):
        raise ValueError("edge_fraction_threshold must be in (0, 1]")
    if not (0.0 < edge_fail_threshold <= 1.0):
        raise ValueError("edge_fail_threshold must be in (0, 1]")
    if not (0.0 <= min_breakpoint_concordance <= 1.0):
        raise ValueError("min_breakpoint_concordance must be in [0, 1]")
    if not (0.0 <= max_study_shift_rho <= 1.0):
        raise ValueError("max_study_shift_rho must be in [0, 1]")

    yq = _as_float_1d(y_quant, "y_quant")
    yb = _as_binary_1d(y_binary)
    conc = _as_float_1d(concentrations, "concentrations")
    lo = _as_float_1d(lower_bounds, "lower_bounds")
    hi = _as_float_1d(upper_bounds, "upper_bounds")
    w = _as_float_1d(weights, "weights")
    _, x_rows = _count_non_finite_features(X)

    n_rows = _infer_n_rows(
        [
            ("y_quant", yq),
            ("y_binary", yb),
            ("censor", censor),
            ("concentrations", conc),
            ("lower_bounds", lo),
            ("upper_bounds", hi),
            ("weights", w),
            ("cohort_labels", cohort_labels),
            ("study_labels", study_labels),
            ("fold_labels", fold_labels),
            ("observation_keys", observation_keys),
        ],
        x_rows=x_rows,
    )

    if require_non_empty and n_rows == 0:
        raise ValueError("Data hygiene gate requires at least 1 observation row (got 0)")

    if cohort_labels is not None:
        cohorts = [str(c) for c in cohort_labels]
    else:
        cohorts = ["cohort_0"] * n_rows

    a1 = _check_finite_values(yq, w, conc, lo, hi, X)
    a2 = _check_censor_bound_ordering(
        yq, censor, conc, lo, hi, plate_bounds, cohorts, values_are_log2=values_are_log2
    )
    a3, flagged_edge = _check_plate_edge_spike(
        yq,
        censor,
        cohorts,
        edge_fraction_threshold=edge_fraction_threshold,
        edge_fail_threshold=edge_fail_threshold,
        warn_only_edge_spike=warn_only_edge_spike,
    )
    a4, flagged_bp = _check_breakpoint_concordance(
        yq,
        yb,
        censor,
        breakpoint,
        cohorts,
        min_concordance=min_breakpoint_concordance,
        breakpoint_inclusive=breakpoint_inclusive,
    )
    a5 = _check_study_shift_aumcd(
        yq,
        yb,
        study_labels,
        max_study_shift_rho=max_study_shift_rho,
        study_median_shift_iqr_mult=study_median_shift_iqr_mult,
        min_study_size=min_study_size,
    )
    a6 = _check_fold_class_support(
        fold_labels,
        yb,
        yq,
        censor,
        min_fold_class_support=min_fold_class_support,
        min_fold_exact_support=min_fold_exact_support,
    )
    a7 = _check_label_conflict_integrity(observation_keys, yb, yq, censor)

    assertions = [a1, a2, a3, a4, a5, a6, a7]
    flagged_cohorts = flagged_edge + flagged_bp
    overall_passed = all(a.passed for a in assertions)
    elapsed = time.perf_counter() - t0

    report = HygieneReport(
        passed=overall_passed,
        assertions=assertions,
        flagged_cohorts=flagged_cohorts,
        n_rows=n_rows,
        n_cohorts=len(set(cohorts)) if cohorts else 0,
        elapsed_seconds=elapsed,
    )
    assert_zero_id_hygiene(report)
    return report


def _load_cli_payload(path: Path) -> Dict[str, Any]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(raw, dict):
        raise ValueError("Input JSON payload must be a JSON object")
    allowed = {
        "y_quant",
        "y_binary",
        "censor",
        "concentrations",
        "lower_bounds",
        "upper_bounds",
        "plate_bounds",
        "weights",
        "X",
        "cohort_labels",
        "breakpoint",
        "study_labels",
        "fold_labels",
        "observation_keys",
        "values_are_log2",
        "edge_fraction_threshold",
        "edge_fail_threshold",
        "warn_only_edge_spike",
        "min_breakpoint_concordance",
        "breakpoint_inclusive",
        "max_study_shift_rho",
        "study_median_shift_iqr_mult",
        "min_study_size",
        "min_fold_class_support",
        "min_fold_exact_support",
    }
    kwargs: Dict[str, Any] = {}
    for k, v in raw.items():
        if k in allowed:
            kwargs[k] = v
    if "X" in kwargs and kwargs["X"] is not None:
        kwargs["X"] = np.asarray(kwargs["X"], dtype=np.float64)
    return kwargs


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="data_hygiene_gate.py",
        description="Run the S03 7-assertion pre-ingestion and boundary-spike data hygiene gate.",
    )
    parser.add_argument("--input", required=True, help="Path to JSON payload of cohort arrays.")
    parser.add_argument("--out-json", required=False, help="Optional output path for HygieneReport JSON.")
    args = parser.parse_args(argv)

    kwargs = _load_cli_payload(Path(args.input))
    report = run_data_hygiene_gate(**kwargs)
    serialized = json.dumps(report.to_dict(), sort_keys=True, indent=2, ensure_ascii=True) + "\n"

    if args.out_json:
        out_path = Path(args.out_json)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(serialized, encoding="utf-8")
    else:
        sys.stdout.write(serialized)

    return 0 if report.passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
