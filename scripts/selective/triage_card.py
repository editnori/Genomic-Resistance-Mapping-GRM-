#!/usr/bin/env python3
"""Unified Tabular Triage Engine & Self-Contained Interactive Diagnostic Card Renderer.

Pure Python stdlib + NumPy ONLY (zero SciPy dependency, zero network access, strictly zero-ID).
Integrates:
- ``prob_combiner.py``: Zero-Clone L1 deduplication, per-archetype diversity quota,
  Fisher-Rao L2 / Pseudo-Huber Logit / Linear probability pooling, and locked asymmetric
  payoff / OOF decision thresholding.
- ``calibration.py``: Standard class-conditional ``v2_nonempty_mondrian`` conformal set
  prediction (``0.00%`` empty sets via ``{} -> {R, S}``, zero test prevalence, explicit
  rejection of ``(y, S)``-stratified Mondrian and ``online_aci*``), Platt scaling, and
  optional frozen-prior Bayes prior-odds shift.
- ``gp_applicability_uq.py``: Multi-kernel GP applicability-domain ``sigma_GP(x)`` triage
  (``in_domain`` / ``borderline`` / ``out_of_domain``) with ``allow_conformal_rescaling=False``
  enforced fail-closed.
- ``eval_guardrails.py``: Optional fail-closed Rust MIC censor vocabulary parity
  (``Exact`` / ``AtMost`` / ``Above``) and disjoint discovery/confirmation split checks.
- Pure-NumPy ``Student-t4`` quantitative concentration readout (exact cancellation-free
  closed-form CDF matching ``scripts/block-t1/mic_clinical_prob.py``, ``+/-1`` two-fold
  dilution interval, and ``+/-1.5``-dilution breakpoint gray-zone flag).
- ``rawread_triage.sanitize``: Strict zero-ID hygiene verification on allowlisted metadata,
  serialized RFC-8259 JSON, and rendered HTML output.

Does NOT read any sealed holdout data and does NOT modify ``EVALUATION_REVISION`` or
``REPORT_SCHEMA``.
"""

from __future__ import annotations

from dataclasses import dataclass
import html
import json
import math
import pathlib
import re
import sys
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np

# Explicit cross-directory bootstrap supporting direct import, CLI execution, and `-I`.
_SELECTIVE_DIR = pathlib.Path(__file__).resolve().parent
_RAWREAD_TRIAGE_DIR = _SELECTIVE_DIR.parent / "rawread-triage"
for _bootstrap_dir in (str(_SELECTIVE_DIR), str(_RAWREAD_TRIAGE_DIR)):
    if _bootstrap_dir not in sys.path:
        sys.path.insert(0, _bootstrap_dir)

import calibration as cal  # noqa: E402
import eval_guardrails as eg  # noqa: E402
import gp_applicability_uq as gp_uq  # noqa: E402
import prob_combiner as pcomb  # noqa: E402
from rawread_triage.sanitize import (  # noqa: E402
    ZeroIdViolationError,
    assert_zero_id_payload,
    find_forbidden_ids,
    sanitize_text,
)

TRIAGE_CARD_SCHEMA = "grm-triage-card-v1"
TRIAGE_BUNDLE_SCHEMA = "grm-triage-bundle-v1"
CONFORMAL_POLICY_CANONICAL = "v2_nonempty_mondrian"
CONFORMAL_POLICY_ALIASES: Tuple[str, ...] = ("v2_nonempty_mondrian", "nonempty_mondrian")

TRIAGE_CONFORMAL_PRESETS: Dict[str, Tuple[float, float]] = {
    "symmetric": cal.SYMMETRIC_CONFORMAL_ALPHAS,
    "asymmetric_clinical": cal.ASYMMETRIC_CLINICAL_CONFORMAL_ALPHAS,
    "high_sensitivity_vme": (0.02, 0.10),
}
DEFAULT_CONFORMAL_PRESET = "asymmetric_clinical"

FORBIDDEN_CONFORMAL_POLICIES = frozenset(
    {
        "ys_stratified_mondrian",
        "y_s_stratified",
        "y_s_stratified_mondrian",
        "cat_strat_mondrian",
        "stratified_mondrian",
        "stratum_mondrian",
        "catalog_stratified_mondrian",
        "online_aci",
        "online_aci_mondrian",
        "legacy_mondrian",
        "mondrian",
        "lswc",
        "nonempty_lswc",
    }
)

GLOBAL_FORBIDDEN_KEYS = frozenset(
    {
        "pi_target",
        "test_prevalence",
        "oracle_prevalence",
        "allow_oracle_diagnostic",
        "stratify_by_catalog",
        "stratum_quantiles",
        "catalog_stratified",
        "ys_stratified",
        "sigma_gp_rescale",
        "conformal_rescaling",
    }
)

VALID_PRIOR_CALIBRATION_STATUSES: Tuple[str, ...] = (
    "prior_recalibrated_native",
    "balanced_50_50_raw",
    "uncalibrated_unknown",
)

STUDENT_T4_UNIT_STD: float = math.sqrt(2.0)
_STUDENT_T4_ASYMP_TAIL_CUTOFF: float = 1e150
DEFAULT_MIC_SIGMA_MIN: float = 0.25
DEFAULT_MIC_SIGMA_MAX: float = 4.0
ESSENTIAL_AGREEMENT_HALF_WIDTH: float = 1.0
BREAKPOINT_GRAY_ZONE_DILUTIONS: float = 1.5
IMMEDIATE_FLANKING_DILUTIONS: float = 0.5
MIN_MU_LATENT: float = -30.0
MAX_MU_LATENT: float = 30.0

_TOP_LEVEL_KEYS = frozenset(
    {"schema", "bundle_label", "panel_context", "guardrails", "targets", "records", "samples"}
)
_PANEL_CONTEXT_KEYS = frozenset({"organism", "assay_panel", "model_version", "notes"})
_GUARDRAILS_KEYS = frozenset(
    {
        "verify_streaming_invariance",
        "defer_on_ood",
        "defer_on_policy_disagreement",
        "censor_labels",
        "discovery_indices",
        "confirmation_indices",
    }
)
_TARGET_KEYS = frozenset(
    {
        "target_id",
        "target_name",
        "species",
        "prior_calibration_status",
        "native_prevalence",
        "apply_prior_odds_shift",
        "conformal",
        "combiner",
        "reference_calibration",
        "frozen_calibration",
    }
)
_CONFORMAL_KEYS = frozenset({"policy", "preset", "alpha", "alpha_r", "alpha_s"})
_COMBINER_KEYS = frozenset(
    {
        "method",
        "weighting",
        "model_weights",
        "log_loss_temperature",
        "min_l1_dedup",
        "max_per_family",
        "top_k",
        "payoff_mode",
        "threshold_mode",
        "vme_cost",
        "me_cost",
        "min_threshold",
        "max_threshold",
        "huber_delta",
        "huber_n_iter",
        "eps",
    }
)
_REF_CAL_KEYS = frozenset(
    {"oof_probs", "oof_labels", "view_families", "X_uq_train", "gp_uq_config", "mic_oof"}
)
_GP_CONFIG_KEYS = frozenset(
    {
        "kernel_weights",
        "noise_var",
        "max_exact_n",
        "random_state",
        "borderline_quantile",
        "ood_quantile",
        "allow_conformal_rescaling",
    }
)
_MIC_OOF_KEYS = frozenset(
    {
        "y_exact_oof",
        "mu_oof",
        "sigma_min",
        "sigma_max",
        "r_above_threshold",
        "scale_match_variance",
        "unit",
        "censor_labels",
    }
)
_FROZEN_CAL_KEYS = frozenset(
    {
        "combiner_method",
        "combiner_weighting",
        "log_loss_temperature",
        "eps",
        "huber_delta",
        "huber_n_iter",
        "n_input_views",
        "selected_indices",
        "combiner_weights",
        "zero_clone_status",
        "prior_calibration_status",
        "prior_odds_shift_applied",
        "source_prior",
        "native_prevalence",
        "pi_train",
        "decision_rule_type",
        "payoff_mode",
        "threshold_mode",
        "vme_cost",
        "me_cost",
        "threshold",
        "payoff_matrix",
        "conformal_policy",
        "conformal_preset",
        "conformal_alpha_r",
        "conformal_alpha_s",
        "platt_applied",
        "platt_slope",
        "platt_intercept",
        "conformal_q_r",
        "conformal_q_s",
        "n_cal_r",
        "n_cal_s",
        "conformal_fingerprint",
        "gp_uq",
        "mic",
    }
)
_FROZEN_ZC_KEYS = frozenset(
    {
        "status",
        "n_dropped_clone",
        "n_dropped_quota",
        "min_l1_dedup",
        "max_per_family",
        "combiner_fingerprint",
    }
)
_FROZEN_GP_KEYS = frozenset(
    {
        "borderline_threshold",
        "ood_threshold",
        "borderline_quantile",
        "ood_quantile",
        "allow_conformal_rescaling",
        "uq_fingerprint",
        "n_train",
    }
)
_FROZEN_MIC_KEYS = frozenset(
    {"sigma_oof", "sigma_semantics", "r_above_threshold", "scale_match_variance", "unit"}
)
_MULTIVIEW_ONLY_COMBINER_KEYS = frozenset(
    {
        "method",
        "weighting",
        "model_weights",
        "log_loss_temperature",
        "min_l1_dedup",
        "max_per_family",
        "top_k",
        "huber_delta",
        "huber_n_iter",
    }
)
_VALID_FROZEN_ZC_STATUSES = frozenset(
    {"PRE_FROZEN_ATTESTED", "PRE_FROZEN_UNATTESTED", "DISABLED_BY_CONFIG"}
)
_VALID_MIC_SIGMA_SEMANTICS = frozenset(
    {"native_kernel_scale", "residual_std_variance_matched"}
)
_VALID_TRIAGE_DECISIONS = frozenset({"AUTO_CALL_R", "AUTO_CALL_S", "DEFER_TO_LAB"})
_VALID_LOCKED_RISK_TIERS = frozenset(
    {
        "AUTO_CALL_R_HIGH_CONFIDENCE",
        "AUTO_CALL_R_CAUTION",
        "AUTO_CALL_S_HIGH_CONFIDENCE",
        "AUTO_CALL_S_CAUTION",
        "AUTO_CALL_S_ELEVATED_CAUTION",
        "DEFER_TO_LAB",
    }
)
_VALID_DEFERRAL_REASONS = frozenset(
    {"conformal_abstain", "gp_out_of_domain", "conformal_payoff_disagreement"}
)
_VALID_WARNING_FLAGS = frozenset(
    {
        "gp_out_of_domain_advisory",
        "conformal_payoff_disagreement_advisory",
        "catalog_blind_s0",
        "gp_borderline",
        "gp_uq_missing_for_record",
        "mic_breakpoint_gray_zone_pm1p5",
        "mic_immediate_flanking_pm0p5",
        "prior_not_native_recalibrated",
    }
)
_VALID_PRIOR_BADGE_STATUSES = frozenset(
    {"CALIBRATED_NATIVE_PRIOR", "WARNING_UNRECALIBRATED_PRIOR", "WARNING_UNVERIFIED_PRIOR"}
)
_VALID_CONFORMAL_SET_DISPLAYS = frozenset({"{R}", "{S}", "{R, S}"})
_VALID_GP_TIERS = frozenset({"in_domain", "borderline", "out_of_domain", "unavailable"})
_VALID_GP_STATUSES = frozenset(
    {"computed_from_gp_model", "evaluated_against_frozen_thresholds", "unavailable", "not_configured"}
)
_VALID_TARGET_ZC_STATUSES = frozenset(
    {"ACTIVE_VERIFIED", "PRE_FROZEN_ATTESTED", "PRE_FROZEN_UNATTESTED", "DISABLED_BY_CONFIG", "SINGLE_VIEW_NA"}
)
_VALID_PANEL_ZC_STATUSES = frozenset(
    {
        "ACTIVE_VERIFIED",
        "PRE_FROZEN_ATTESTED",
        "PRE_FROZEN_UNATTESTED",
        "DISABLED_BY_CONFIG",
        "SINGLE_VIEW_NA",
        "MIXED_ACTIVE_AND_PRE_FROZEN",
        "MIXED_INCLUDES_DISABLED",
        "MIXED_INCLUDES_UNATTESTED",
    }
)
_VALID_STREAMING_STATUSES = frozenset({"VERIFIED_ZERO_DIFF", "ENFORCED_UNVERIFIED_BY_CONFIG"})
_VALID_STREAMING_SCOPES = frozenset({"exhaustive", "sampled", "synthetic_batch2_probe", "disabled"})
_SAFE_CONC_DISPLAY_RE = re.compile(
    r"^(?:\d{1,3}(?:,\d{3})+|\d{1,4}(?:\.\d{1,2})?|0\.\d{1,7}|\d(?:\.\d{1,3})?e[+-]\d+)$"
)
_SAFE_COST_RATIO_RE = re.compile(
    r"^(?:\d+(?:\.\d+)?(?:e[+-]\d+)?):(?:\d+(?:\.\d+)?(?:e[+-]\d+)?)$"
)
_NUMERIC_DISPLAY_REPORT_KEYS = frozenset(
    {
        "predicted_concentration_display",
        "concentration_interval_pm1_display",
        "breakpoint_concentration_display",
        "locked_cost_ratio",
    }
)
_RECORD_KEYS = frozenset({"record_label", "predictions"})
_PREDICTION_KEYS = frozenset(
    {
        "target_id",
        "prob",
        "view_probs",
        "catalog_marker_present",
        "catalog_marker_count",
        "catalog_markers",
        "x_uq",
        "sigma_gp",
        "quantitative_mic",
    }
)
_QUANT_MIC_KEYS = frozenset(
    {
        "mu_latent",
        "r_above_threshold",
        "sigma_oof",
        "sigma_semantics",
        "scale_match_variance",
        "unit",
        "censor_labels",
    }
)


# ---------------------------------------------------------------------------
# Strict JSON Loading & Validation Helpers
# ---------------------------------------------------------------------------


class DuplicateJsonKeyError(ValueError):
    """Raised when an input JSON object contains duplicate keys."""


def _reject_duplicate_json_pairs(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise DuplicateJsonKeyError(
                "duplicate JSON object key detected; deduplicate keys before scoring"
            )
        out[key] = val
    return out


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"Non-standard JSON constant {token!r} is forbidden")


def loads_triage_bundle_json(text: str) -> Dict[str, Any]:
    """Parse strict RFC-8259 JSON bundle rejecting duplicate keys, NaN/Infinity, and excess nesting."""
    try:
        parsed = json.loads(
            text,
            object_pairs_hook=_reject_duplicate_json_pairs,
            parse_constant=_reject_json_constant,
        )
    except RecursionError as exc:
        raise ValueError("JSON nesting depth exceeds safe recursion limit") from exc
    if not isinstance(parsed, dict):
        raise ValueError("Top-level triage bundle JSON must be an object")
    return parsed


def load_triage_bundle(path: Union[str, pathlib.Path]) -> Dict[str, Any]:
    """Load a triage bundle JSON file (stripping UTF-8 BOM if present)."""
    raw = pathlib.Path(path).read_text(encoding="utf-8-sig").lstrip("\ufeff")
    return loads_triage_bundle_json(raw)


def dumps_triage_report_json(report: Mapping[str, Any]) -> str:
    """Serialize a strict RFC-8259 zero-ID JSON report (``allow_nan=False``)."""
    assert_zero_id_payload(report)
    text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    assert_zero_id_payload(text)
    return text


def _check_mapping_keys(
    obj: Any,
    allowed: frozenset[str],
    *,
    context: str,
) -> Mapping[str, Any]:
    if not isinstance(obj, Mapping):
        raise ValueError(f"{context} must be a JSON object/mapping")
    keys = set(obj.keys())
    forbidden_hit = sorted(keys.intersection(GLOBAL_FORBIDDEN_KEYS))
    if forbidden_hit:
        raise ValueError(
            f"{context} contains forbidden parameter(s) {forbidden_hit}; "
            "oracle test prevalence, (y, S)-stratified Mondrian, and GP conformal "
            "score rescaling are strictly disallowed."
        )
    unknown = sorted(keys - allowed)
    if unknown:
        raise ValueError(f"{context} contains unknown key(s): {unknown}")
    return obj


def _as_strict_bool(val: Any, name: str) -> bool:
    if not isinstance(val, bool):
        raise ValueError(f"{name} must be a strict boolean, got {type(val).__name__}")
    return val


def _as_binary_flag(val: Any, name: str) -> bool:
    if isinstance(val, bool):
        return val
    if isinstance(val, (int, np.integer)) and int(val) in (0, 1):
        return bool(int(val))
    raise ValueError(f"{name} must be boolean or integer 0/1, got {val!r}")


def _as_strict_int(
    val: Any,
    name: str,
    *,
    lo: Optional[int] = None,
    hi: Optional[int] = None,
) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise ValueError(f"{name} must be a strict integer, got {val!r}")
    iv = int(val)
    if lo is not None and iv < lo:
        raise ValueError(f"{name} must be >= {lo}, got {iv}")
    if hi is not None and iv > hi:
        raise ValueError(f"{name} must be <= {hi}, got {iv}")
    return iv


def _as_finite_float(
    val: Any,
    name: str,
    *,
    lo: Optional[float] = None,
    hi: Optional[float] = None,
    lo_inclusive: bool = True,
    hi_inclusive: bool = True,
) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.integer, np.floating)):
        raise ValueError(f"{name} must be a finite real number, got {val!r}")
    try:
        fv = float(val)
    except OverflowError as exc:
        raise ValueError(f"{name} exceeds finite float64 range") from exc
    if not math.isfinite(fv):
        raise ValueError(f"{name} must be finite, got {val!r}")
    if lo is not None:
        if (fv < lo) if lo_inclusive else (fv <= lo):
            op = ">=" if lo_inclusive else ">"
            raise ValueError(f"{name} must be {op} {lo}, got {fv}")
    if hi is not None:
        if (fv > hi) if hi_inclusive else (fv >= hi):
            op = "<=" if hi_inclusive else "<"
            raise ValueError(f"{name} must be {op} {hi}, got {fv}")
    return fv


def _as_nonempty_str(val: Any, name: str) -> str:
    if not isinstance(val, str) or not val.strip():
        raise ValueError(f"{name} must be a non-empty string")
    return val.strip()


def _contains_bool_recursive(obj: Any) -> bool:
    if isinstance(obj, bool):
        return True
    if isinstance(obj, np.ndarray):
        return obj.dtype == np.bool_
    if isinstance(obj, (list, tuple)):
        return any(_contains_bool_recursive(x) for x in obj)
    return False


def _validate_float_array(
    raw: Any,
    name: str,
    *,
    ndim_allowed: Tuple[int, ...] = (1,),
    lo: Optional[float] = None,
    hi: Optional[float] = None,
) -> np.ndarray:
    if isinstance(raw, (str, bytes, Mapping)) or raw is None:
        raise ValueError(f"{name} must be a numeric array/sequence")
    if _contains_bool_recursive(raw):
        raise ValueError(f"{name} must contain real numbers, not booleans")
    try:
        arr = np.asarray(raw, dtype=np.float64)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a valid numeric array: {exc}") from exc
    if arr.ndim not in ndim_allowed:
        raise ValueError(f"{name} must have ndim in {ndim_allowed}, got shape {arr.shape}")
    if arr.size == 0 or any(dim == 0 for dim in arr.shape):
        raise ValueError(f"{name} must be non-empty, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must contain only finite values")
    if lo is not None and np.any(arr < lo):
        raise ValueError(f"{name} contains values < {lo}")
    if hi is not None and np.any(arr > hi):
        raise ValueError(f"{name} contains values > {hi}")
    return arr


def _validate_binary_label_array(raw: Any, name: str) -> np.ndarray:
    if isinstance(raw, (str, bytes, Mapping)) or not isinstance(raw, (Sequence, np.ndarray)):
        raise ValueError(f"{name} must be a 1D sequence of binary 0/1 integers")
    if isinstance(raw, np.ndarray):
        if raw.ndim != 1 or raw.dtype == np.bool_:
            raise ValueError(f"{name} must be a 1D integer array of 0/1 values (not booleans)")
        seq = raw.tolist()
    else:
        seq = list(raw)
    if not seq:
        raise ValueError(f"{name} must be non-empty")
    out: List[int] = []
    for item in seq:
        if isinstance(item, bool) or not isinstance(item, (int, np.integer)):
            raise ValueError(f"{name} must contain strict integer 0/1 labels, got {item!r}")
        iv = int(item)
        if iv not in (0, 1):
            raise ValueError(f"{name} labels must be 0 or 1, got {iv}")
        out.append(iv)
    return np.asarray(out, dtype=np.int8)


def _validate_nonneg_int_sequence(raw: Any, name: str, *, require_unique: bool = False) -> List[int]:
    if isinstance(raw, (str, bytes, Mapping, bool)) or not isinstance(raw, (Sequence, np.ndarray)):
        raise ValueError(f"{name} must be a sequence of non-negative integers")
    if isinstance(raw, np.ndarray):
        if raw.ndim != 1 or raw.dtype == np.bool_:
            raise ValueError(f"{name} must be a 1D integer array (not booleans)")
        seq = raw.tolist()
    else:
        seq = list(raw)
    if not seq:
        raise ValueError(f"{name} must be non-empty")
    out: List[int] = []
    for item in seq:
        out.append(_as_strict_int(item, f"{name}[]", lo=0))
    if require_unique and len(set(out)) != len(out):
        raise ValueError(f"{name} contains duplicate integer indices")
    return out


def _validate_censor_label_sequence(raw: Any, name: str) -> List[str]:
    """Require a non-empty list/tuple of strings before calling eval_guardrails."""
    if isinstance(raw, (str, bytes, Mapping, bool)) or not isinstance(raw, (list, tuple)):
        raise ValueError(f"{name} must be a non-empty list of censor label strings")
    if not raw:
        raise ValueError(f"{name} must be non-empty")
    out: List[str] = []
    for item in raw:
        if not isinstance(item, str):
            raise ValueError(f"{name} entries must be strings, got {type(item).__name__}")
        out.append(item)
    return out


def _validate_gp_kernel_weights(raw: Any, name: str) -> Any:
    """Reject booleans and invalid shapes/keys in gp_uq_config.kernel_weights."""
    if isinstance(raw, Mapping):
        allowed = frozenset(gp_uq.KERNEL_NAMES)
        _check_mapping_keys(raw, allowed, context=name)
        cleaned: Dict[str, float] = {}
        for k, v in raw.items():
            cleaned[str(k)] = _as_finite_float(v, f"{name}.{k}", lo=0.0)
        if sum(cleaned.values()) <= 0.0:
            raise ValueError(f"{name} must have a strictly positive sum")
        return cleaned
    arr = _validate_float_array(raw, name, ndim_allowed=(1,), lo=0.0)
    if arr.size != len(gp_uq.KERNEL_NAMES):
        raise ValueError(f"{name} sequence must have length {len(gp_uq.KERNEL_NAMES)}, got {arr.size}")
    if float(np.sum(arr)) <= 0.0:
        raise ValueError(f"{name} must have a strictly positive sum")
    return arr.tolist()


def _validate_mondrian_count_quantile_consistency(
    n_cal: int,
    alpha: float,
    q_val: Optional[float],
    *,
    class_label: str,
    context: str,
) -> None:
    """Enforce exact finite-sample Mondrian quantile existence matching calibration.py:237-242."""
    total_mass = float(n_cal) + 1.0
    target_mass = (1.0 - float(alpha)) * total_mass
    finite_feasible = (n_cal > 0) and (float(n_cal) + 1e-15 >= target_mass)
    if not finite_feasible and q_val is not None:
        raise ValueError(
            f"{context}: n_cal_{class_label}={n_cal} at alpha_{class_label}={alpha} cannot support "
            f"a finite Mondrian quantile (requires n >= ceil((1-alpha)/alpha)); conformal_q_{class_label} must be null"
        )
    if finite_feasible and q_val is None:
        raise ValueError(
            f"{context}: n_cal_{class_label}={n_cal} at alpha_{class_label}={alpha} supports a finite "
            f"Mondrian quantile, contradicting conformal_q_{class_label}=null"
        )


def _safe_report_number(val: float, *, decimals: int = 6) -> Union[int, float]:
    """Format a finite real number for strict-sanitized RFC-8259 JSON reports.

    Checks magnitude AFTER rounding so boundary values (e.g. 99.99999 -> 100.00,
    9999.999 -> 10000) never serialize as ``\\d{3,7}\\.\\d{3,6}`` or ``\\d{5,7}\\.\\d{1,6}``.
    """
    fv = _as_finite_float(val, "report_number")
    if fv == 0.0:
        return 0.0
    r = round(fv, decimals)
    if r == 0.0:
        return 0.0
    if abs(r) >= 10000.0:
        return int(round(fv))
    if abs(r) >= 100.0:
        r2 = round(fv, 2)
        if abs(r2) >= 10000.0:
            return int(round(r2))
        return r2
    return r


def _safe_positive_measurement(val: float) -> Union[int, float]:
    """Serialize a positive measurement preserving significant digits for very small values."""
    fv = _as_finite_float(val, "positive_measurement", lo=0.0, lo_inclusive=False)
    if fv < 1e-3:
        # 6 significant digits in scientific notation (e.g. 9.31323e-10) avoids underflow to 0.0
        # and cannot match bvbrc_genome_id patterns.
        return float(f"{fv:.6g}")
    return _safe_report_number(fv, decimals=6)


def _safe_open_unit_prob(val: float) -> float:
    """Serialize a strictly open ``(0, 1)`` value without collapsing to ``0.0`` or ``1.0``."""
    fv = _as_finite_float(val, "open_unit_prob", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
    if fv < 1e-3:
        out = float(f"{fv:.6g}")
        return out if 0.0 < out < 1.0 else fv
    r = round(fv, 6)
    if 0.0 < r < 1.0:
        return r
    if r >= 1.0:
        comp = float(f"{1.0 - fv:.6g}")
        cand = 1.0 - comp
        return cand if 0.0 < cand < 1.0 else fv
    return fv


def _sanitize_fingerprint_text(raw: str) -> str:
    """Sanitize a fingerprint string so neither the full string nor its 12-char display prefix leaks IDs."""
    clean = _sanitize_display_text(raw, id_context=True)
    if find_forbidden_ids(clean[:12], field_name="sample_id"):
        clean = _sanitize_display_text(clean[:12], id_context=True) + clean[12:]
    return clean


def _fmt_safe_html_num(val: float, decimals: int = 3) -> str:
    """Format an arbitrary finite float for HTML display without triggering portal-ID regexes."""
    fv = _as_finite_float(val, "html_number")
    r = round(fv, decimals)
    if r == 0.0:
        r = 0.0
    if abs(r) >= 10000.0:
        return f"{int(round(fv))}"
    if abs(r) >= 100.0:
        r2 = round(fv, 2)
        if abs(r2) >= 10000.0:
            return f"{int(round(r2))}"
        return f"{r2:.2f}"
    return f"{r:.{decimals}f}"


def _format_concentration_html(val: float) -> str:
    """Format concentration for HTML display without triggering portal-ID regexes."""
    fv = _as_finite_float(val, "concentration")
    if fv < 0.01:
        return f"{fv:.4g}"
    if fv < 1.0:
        r3 = round(fv, 3)
        if r3 >= 1.0:
            return "1"
        s = f"{r3:.3f}".rstrip("0").rstrip(".")
        return s or "0"
    r2 = round(fv, 2)
    if r2 >= 10000.0:
        return f"{int(round(fv)):,d}"
    s = f"{r2:.2f}".rstrip("0").rstrip(".")
    return s or "0"


def _sanitize_display_text(raw: str, *, id_context: bool = True) -> str:
    """Sanitize exported display text; defaults to strict portal-ID context."""
    return sanitize_text(str(raw), field_name="sample_id" if id_context else None)


def _check_input_ids_strict(bundle: Mapping[str, Any]) -> None:
    """Fail closed with ZeroIdViolationError if raw input contains any forbidden ID."""
    findings: List[Tuple[str, str]] = []
    try:
        assert_zero_id_payload(bundle)
    except ZeroIdViolationError as exc:
        for kind, cnt in exc.match_counts.items():
            findings.extend((kind, "") for _ in range(cnt))

    def _scan_str_field(val: Any, *, check_fp_prefix: bool = False) -> None:
        if isinstance(val, str):
            findings.extend(find_forbidden_ids(val, field_name="sample_id"))
            if check_fp_prefix and len(val) > 12:
                findings.extend(find_forbidden_ids(val[:12], field_name="sample_id"))

    # Context-aware short-suffix portal ID scan on EVERY exported display-string field
    _scan_str_field(bundle.get("bundle_label"))
    pctx = bundle.get("panel_context")
    if isinstance(pctx, Mapping):
        for v in pctx.values():
            _scan_str_field(v)

    tgt_list = bundle.get("targets")
    if isinstance(tgt_list, list):
        for t in tgt_list:
            if isinstance(t, Mapping):
                for tk in ("target_id", "target_name", "species"):
                    _scan_str_field(t.get(tk))
                ref = t.get("reference_calibration")
                if isinstance(ref, Mapping):
                    vf = ref.get("view_families")
                    if isinstance(vf, list):
                        for fam in vf:
                            _scan_str_field(fam)
                    moof = ref.get("mic_oof")
                    if isinstance(moof, Mapping):
                        _scan_str_field(moof.get("unit"))
                frz = t.get("frozen_calibration")
                if isinstance(frz, Mapping):
                    _scan_str_field(frz.get("conformal_fingerprint"), check_fp_prefix=True)
                    zc = frz.get("zero_clone_status")
                    if isinstance(zc, Mapping):
                        _scan_str_field(zc.get("status"))
                        _scan_str_field(zc.get("combiner_fingerprint"), check_fp_prefix=True)
                    fgp = frz.get("gp_uq")
                    if isinstance(fgp, Mapping):
                        _scan_str_field(fgp.get("uq_fingerprint"), check_fp_prefix=True)
                    fmic = frz.get("mic")
                    if isinstance(fmic, Mapping):
                        _scan_str_field(fmic.get("unit"))

    rec_list = bundle.get("records") if "records" in bundle else bundle.get("samples")
    if isinstance(rec_list, list):
        for rec in rec_list:
            if isinstance(rec, Mapping):
                _scan_str_field(rec.get("record_label"))
                preds = rec.get("predictions")
                if isinstance(preds, list):
                    for pred in preds:
                        if isinstance(pred, Mapping):
                            _scan_str_field(pred.get("target_id"))
                            markers = pred.get("catalog_markers")
                            if isinstance(markers, list):
                                for mk in markers:
                                    _scan_str_field(mk)
                            qmic = pred.get("quantitative_mic")
                            if isinstance(qmic, Mapping):
                                _scan_str_field(qmic.get("unit"))
    if findings:
        raise ZeroIdViolationError(findings)


def _check_report_display_ids_strict(report: Mapping[str, Any]) -> None:
    """Recursively reject forbidden IDs (including short portal IDs) across all display strings."""
    findings: List[Tuple[str, str]] = []
    fp_keys = frozenset({"conformal_fingerprint", "combiner_fingerprint", "uq_fingerprint"})

    def _walk(obj: Any, key_name: Optional[str] = None) -> None:
        if isinstance(obj, str):
            if key_name in _NUMERIC_DISPLAY_REPORT_KEYS:
                if key_name == "locked_cost_ratio":
                    if not _SAFE_COST_RATIO_RE.match(obj):
                        findings.extend(find_forbidden_ids(obj, field_name="sample_id"))
                else:
                    if not _SAFE_CONC_DISPLAY_RE.match(obj):
                        findings.extend(find_forbidden_ids(obj, field_name="sample_id"))
                return
            findings.extend(find_forbidden_ids(obj, field_name="sample_id"))
            if key_name in fp_keys and len(obj) > 12:
                findings.extend(find_forbidden_ids(obj[:12], field_name="sample_id"))
        elif isinstance(obj, Mapping):
            for k, v in obj.items():
                ks = str(k)
                findings.extend(find_forbidden_ids(ks, field_name="sample_id"))
                _walk(v, key_name=ks)
        elif isinstance(obj, (list, tuple)):
            for item in obj:
                _walk(item, key_name=key_name)

    _walk(report)
    if findings:
        raise ZeroIdViolationError(findings)


def _safe_zc_summary_for_report(zc: Mapping[str, Any]) -> Dict[str, Any]:
    out = dict(zc)
    if out.get("min_l1_dedup") is not None:
        out["min_l1_dedup"] = _safe_report_number(float(out["min_l1_dedup"]))
    return out


# ---------------------------------------------------------------------------
# Pure-NumPy Student-t4 Quantitative Concentration Utilities (Zero SciPy)
# ---------------------------------------------------------------------------


def student_t4_cdf(z: Union[float, int, np.floating, np.ndarray, Sequence[float]]) -> Union[float, np.ndarray]:
    """Exact closed-form CDF of Student-t with ``nu = 4`` degrees of freedom (pure NumPy).

    Cancellation- and overflow-free factored form matching
    ``scripts/block-t1/mic_clinical_prob.py::student_t4_cdf`` bit-for-bit:
        ``F(-|z|) = 0.25 * (1 - |u|)^2 * (2 + |u|)``,
        ``1 - |u| = 4 / (hypot(2, |z|) * (hypot(2, |z|) + |z|))``,
        ``F(+|z|) = 1 - F(-|z|)``.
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


def student_t4_prob_resistant(
    mu_latent: Union[float, int, np.floating, np.ndarray, Sequence[float]],
    sigma_oof: Union[float, int, np.floating, np.ndarray, Sequence[float]],
    r_above_threshold: Union[float, int, np.floating, np.ndarray, Sequence[float]],
    *,
    scale_match_variance: bool = False,
) -> Union[float, np.ndarray]:
    """Forward-noise Student-t4 probability of resistance ``P(R | x)``.

    Exact parity with
    ``scripts/block-t1/mic_clinical_prob.py::forward_noise_prob_resistant(..., kernel="student_t4")``
    strictly respecting GRM's centered ``r_above_threshold + 0.5`` log2 dilution boundary.
    """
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
    if np.any(~np.isfinite(mu_arr)):
        raise ValueError("mu_latent must contain only finite values")
    if np.any(~np.isfinite(bp_arr)):
        raise ValueError("r_above_threshold must contain only finite values")

    eff_sigma = sig_arr / STUDENT_T4_UNIT_STD if scale_match_variance else sig_arr
    z_bp = (mu_arr - (bp_arr + 0.5)) / eff_sigma
    probs = student_t4_cdf(z_bp)
    if all_scalar:
        return float(probs)
    return np.asarray(probs, dtype=np.float64)


def _student_t4_deep_left_tail_interval_nll(a: float, b: float) -> float:
    """Cancellation-free ``-log(F_t4(b) - F_t4(a))`` for ``a < b <= -1e4``."""
    abs_b = abs(b)
    width = b - a
    n_panels = 32
    h = width / n_panels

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


def student_t4_exact_interval_nll(
    y_exact: Sequence[float],
    mu: Sequence[float],
    sigma: float,
) -> np.ndarray:
    """Exact-row Student-t4 interval NLL matching ``mic_clinical_prob.exact_interval_nll``."""
    s = _as_finite_float(sigma, "sigma", lo=0.0, lo_inclusive=False)
    y_arr = _validate_float_array(y_exact, "y_exact", ndim_allowed=(1,))
    mu_arr = _validate_float_array(mu, "mu", ndim_allowed=(1,))
    if y_arr.size != mu_arr.size:
        raise ValueError(f"y_exact ({y_arr.size}) and mu ({mu_arr.size}) must have equal length")

    inv = 1.0 / s
    a = (y_arr - 0.5 - mu_arr) * inv
    b = (y_arr + 0.5 - mu_arr) * inv
    flip = (a + b) > 0.0
    a_sym = np.where(flip, -b, a)
    b_sym = np.where(flip, -a, b)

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


def calibrate_student_t4_scale_oof(
    y_exact_oof: Sequence[float],
    mu_oof: Sequence[float],
    *,
    sigma_min: float = DEFAULT_MIC_SIGMA_MIN,
    sigma_max: float = DEFAULT_MIC_SIGMA_MAX,
) -> Dict[str, Any]:
    """Fold-isolated 1D minimizer of Student-t4 exact-row interval NLL over ``[sigma_min, sigma_max]``.

    Fails closed on empty, misaligned, non-finite, or single-row exact OOF inputs
    (never emitting silent fallback sigma with NaN diagnostics). Matches
    ``scripts/block-t1/mic_clinical_prob.py::calibrate_kernel_scale_oof(..., kernel="student_t4")``.
    """
    s_lo = _as_finite_float(sigma_min, "sigma_min", lo=0.0, lo_inclusive=False)
    s_hi = _as_finite_float(sigma_max, "sigma_max", lo=s_lo, lo_inclusive=True)
    y_v = _validate_float_array(y_exact_oof, "y_exact_oof", ndim_allowed=(1,))
    mu_v = _validate_float_array(mu_oof, "mu_oof", ndim_allowed=(1,))
    if y_v.size != mu_v.size:
        raise ValueError(
            f"y_exact_oof ({y_v.size}) and mu_oof ({mu_v.size}) must have equal length"
        )
    n_exact = int(y_v.size)
    if n_exact < 2:
        raise ValueError(
            f"mic_oof requires at least 2 aligned finite exact rows to calibrate sigma_oof, got {n_exact}"
        )

    if s_lo == s_hi:
        mean_nll = float(np.mean(student_t4_exact_interval_nll(y_v, mu_v, s_lo)))
        return {
            "sigma": s_lo,
            "mean_nll": mean_nll,
            "total_nll": mean_nll * n_exact,
            "n_exact": n_exact,
            "kernel": "student_t4",
            "sigma_min": s_lo,
            "sigma_max": s_hi,
        }

    def obj(ln_s: float) -> float:
        return float(np.mean(student_t4_exact_interval_nll(y_v, mu_v, math.exp(ln_s))))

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
        "kernel": "student_t4",
        "sigma_min": s_lo,
        "sigma_max": s_hi,
    }


# ---------------------------------------------------------------------------
# Conformal Policy & Alpha Resolution (Explicit Local Translators)
# ---------------------------------------------------------------------------


def _normalize_conformal_policy(raw_policy: Optional[str]) -> Tuple[str, str]:
    """Translate external conformal policy name to ``(canonical_policy, calibration_mode)``."""
    if raw_policy is None:
        return CONFORMAL_POLICY_CANONICAL, cal.DEFAULT_CONFORMAL_MODE
    pol = _as_nonempty_str(raw_policy, "conformal.policy").lower()
    if pol in FORBIDDEN_CONFORMAL_POLICIES or "strat" in pol or "aci" in pol or "lswc" in pol:
        raise ValueError(
            f"Conformal policy {raw_policy!r} is forbidden. Use standard class-conditional "
            f"'{CONFORMAL_POLICY_CANONICAL}' (0.00% empty sets, zero test prevalence; "
            "(y, S)-stratified Mondrian and online ACI are structurally disabled)."
        )
    if pol in CONFORMAL_POLICY_ALIASES:
        return CONFORMAL_POLICY_CANONICAL, cal.DEFAULT_CONFORMAL_MODE
    raise ValueError(
        f"Unsupported conformal policy {raw_policy!r}; expected {CONFORMAL_POLICY_ALIASES}"
    )


def _resolve_triage_conformal_alphas(
    conformal_cfg: Mapping[str, Any],
) -> Tuple[float, float, str]:
    """Resolve ``(alpha_r, alpha_s, preset_name)`` with local ``high_sensitivity_vme`` support."""
    preset = conformal_cfg.get("preset")
    alpha = conformal_cfg.get("alpha")
    alpha_r = conformal_cfg.get("alpha_r")
    alpha_s = conformal_cfg.get("alpha_s")

    if preset is not None:
        if alpha is not None or alpha_r is not None or alpha_s is not None:
            raise ValueError(
                "conformal.preset cannot be combined with explicit alpha, alpha_r, or alpha_s"
            )
        p_key = _as_nonempty_str(preset, "conformal.preset").lower()
        if p_key in FORBIDDEN_CONFORMAL_POLICIES or "strat" in p_key or "aci" in p_key:
            raise ValueError(f"Conformal preset {preset!r} is disabled")
        if p_key not in TRIAGE_CONFORMAL_PRESETS:
            raise ValueError(
                f"Unknown conformal preset {preset!r}; expected one of "
                f"{sorted(TRIAGE_CONFORMAL_PRESETS)}"
            )
        ar, as_ = TRIAGE_CONFORMAL_PRESETS[p_key]
        return float(ar), float(as_), p_key

    if alpha is None and alpha_r is None and alpha_s is None:
        ar, as_ = TRIAGE_CONFORMAL_PRESETS[DEFAULT_CONFORMAL_PRESET]
        return float(ar), float(as_), DEFAULT_CONFORMAL_PRESET

    if alpha_r is not None or alpha_s is not None:
        fb = (
            _as_finite_float(alpha, "conformal.alpha", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
            if alpha is not None
            else cal.DEFAULT_CONFORMAL_ALPHA
        )
        ar = (
            fb
            if alpha_r is None
            else _as_finite_float(alpha_r, "conformal.alpha_r", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
        )
        as_ = (
            fb
            if alpha_s is None
            else _as_finite_float(alpha_s, "conformal.alpha_s", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
        )
        return ar, as_, "custom"

    a_val = _as_finite_float(alpha, "conformal.alpha", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
    for pname, (par, pas) in TRIAGE_CONFORMAL_PRESETS.items():
        if abs(a_val - par) <= 1e-15 and abs(a_val - pas) <= 1e-15:
            return a_val, a_val, pname
    return a_val, a_val, "custom"


def _validate_monotone_binary_payoff(
    payoff_matrix: Any,
    *,
    expected_threshold: Optional[float] = None,
    context: str = "payoff_matrix",
) -> Tuple[np.ndarray, float]:
    """Validate finite 2x2 binary payoff matrix enforcing monotone clinical rationality."""
    M = _validate_float_array(payoff_matrix, context, ndim_allowed=(2,))
    if M.shape != (2, 2):
        raise ValueError(f"{context} must have shape (2, 2), got {M.shape}")
    d0 = float(M[0, 1] - M[0, 0])
    d1 = float(M[1, 1] - M[1, 0])
    slope = d1 - d0
    if not math.isfinite(slope) or slope <= 1e-12:
        raise ValueError(
            f"{context} is non-monotone or degenerate (d1 - d0 = {slope}); "
            "higher P(R|x) must strictly favor calling R"
        )
    eff_thr = float(-d0 / slope)
    if not (math.isfinite(eff_thr) and 0.0 <= eff_thr <= 1.0):
        raise ValueError(
            f"{context} induces out-of-range effective threshold {eff_thr}; must lie in [0, 1]"
        )
    if expected_threshold is not None and abs(expected_threshold - eff_thr) > 1e-12:
        raise ValueError(
            f"{context} effective threshold ({eff_thr}) disagrees with supplied threshold ({expected_threshold})"
        )
    return M, eff_thr


# ---------------------------------------------------------------------------
# Frozen Target Calibration State (Mode A Fit & Mode B Deserialization)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FittedTargetCalibration:
    """Frozen per-target calibration artifact shared across single-sample scoring."""

    target_id: str
    target_name: str
    species: str
    calibration_source: str  # "reference_oof" | "frozen_artifact"
    input_prior_calibration: str
    apply_prior_odds_shift: bool
    source_prior: Optional[float]
    pi_native: Optional[float]
    oof_prevalence: Optional[float]
    point_score_prior_recalibrated: bool
    combiner_method: str  # "identity" | "fisher_rao_l2" | "pseudo_huber_logit" | "linear_mean"
    combiner_weighting: Optional[str]
    log_loss_temperature: Optional[float]
    eps: float
    huber_delta: float
    huber_n_iter: int
    n_input_views: int
    selected_indices: Tuple[int, ...]
    combiner_weights: Tuple[float, ...]
    zero_clone_summary: Dict[str, Any]
    decision_rule_type: str  # "payoff_matrix" | "threshold"
    payoff_mode: Optional[str]
    threshold_mode: Optional[str]
    vme_cost: float
    me_cost: float
    threshold: float
    payoff_matrix: Optional[Tuple[Tuple[float, float], Tuple[float, float]]]
    conformal_policy: str
    conformal_calibration_mode: str
    conformal_preset: str
    alpha_r: float
    alpha_s: float
    platt_applied: bool
    platt_slope: Optional[float]
    platt_intercept: Optional[float]
    conformal_q_r: Optional[float]
    conformal_q_s: Optional[float]
    n_cal_r: Optional[int]
    n_cal_s: Optional[int]
    conformal_fingerprint: Optional[str]
    conformal_predictor: Optional[cal.FixedTempConformalPredictor]
    gp_mode: str  # "fitted_model" | "frozen_thresholds" | "none"
    gp_model: Optional[gp_uq.MultiKernelGPApplicabilityUQ]
    gp_borderline_threshold: Optional[float]
    gp_ood_threshold: Optional[float]
    gp_borderline_quantile: Optional[float]
    gp_ood_quantile: Optional[float]
    gp_n_train: Optional[int]
    gp_n_features: Optional[int]
    gp_fingerprint: Optional[str]
    mic_configured: bool
    mic_sigma_oof: Optional[float]
    mic_sigma_semantics: str
    mic_r_above_threshold: Optional[float]
    mic_scale_match_variance: bool
    mic_unit: str
    mic_n_exact_oof: Optional[int]


def _pool_rows_with_params(
    probs_2d: np.ndarray,
    selected_indices: Tuple[int, ...],
    weights: Tuple[float, ...],
    *,
    method: str,
    eps: float,
    huber_delta: float,
    huber_n_iter: int,
) -> np.ndarray:
    """Pool 2D probability rows using frozen selection, weights, and pooling method."""
    if method == "identity":
        return np.clip(probs_2d[:, 0], 0.0, 1.0)
    sel_mat = probs_2d[:, list(selected_indices)]
    w_arr = np.asarray(weights, dtype=np.float64)
    if method == "fisher_rao_l2":
        out = pcomb.pool_fisher_rao_l2(sel_mat, weights=w_arr, eps=eps)
    elif method == "pseudo_huber_logit":
        out = pcomb.pool_pseudo_huber_logit(
            sel_mat,
            weights=w_arr,
            delta=huber_delta,
            n_iter=huber_n_iter,
            eps=eps,
        )
    elif method == "linear_mean":
        out = pcomb.pool_linear_mean(sel_mat, weights=w_arr, eps=eps)
    else:
        raise ValueError(f"Unsupported combiner_method {method!r}")
    return np.asarray(out, dtype=np.float64).ravel()


def _parse_combiner_config(raw: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    if raw is None:
        return {
            "method": "fisher_rao_l2",
            "weighting": "oof_log_loss",
            "model_weights": None,
            "log_loss_temperature": 0.25,
            "min_l1_dedup": pcomb.DEFAULT_MIN_L1_DEDUP,
            "max_per_family": None,
            "top_k": None,
            "payoff_mode": "analytic_balanced",
            "threshold_mode": "balanced_accuracy",
            "vme_cost": 1.5,
            "me_cost": 1.0,
            "min_threshold": 0.05,
            "max_threshold": 0.95,
            "huber_delta": pcomb.DEFAULT_HUBER_DELTA,
            "huber_n_iter": pcomb.DEFAULT_HUBER_N_ITER,
            "eps": pcomb.DEFAULT_EPS,
            "_explicit_keys": frozenset(),
        }
    cfg = _check_mapping_keys(raw, _COMBINER_KEYS, context="target.combiner")
    explicit_keys = frozenset(cfg.keys())
    method = _as_nonempty_str(cfg.get("method", "fisher_rao_l2"), "combiner.method")
    if method not in pcomb.VALID_POOLING_METHODS:
        raise ValueError(
            f"combiner.method {method!r} unsupported; expected {pcomb.VALID_POOLING_METHODS}"
        )
    model_weights_raw = cfg.get("model_weights")
    model_weights: Optional[Tuple[float, ...]] = None
    if model_weights_raw is not None:
        w_arr = _validate_float_array(model_weights_raw, "combiner.model_weights", ndim_allowed=(1,), lo=0.0)
        if float(np.sum(w_arr)) <= 0.0:
            raise ValueError("combiner.model_weights must have a strictly positive sum")
        model_weights = tuple(float(x) for x in w_arr.tolist())
    if "weighting" in explicit_keys:
        weighting = _as_nonempty_str(cfg["weighting"], "combiner.weighting")
        if weighting not in pcomb.VALID_WEIGHTING_MODES:
            raise ValueError(
                f"combiner.weighting {weighting!r} unsupported; expected {pcomb.VALID_WEIGHTING_MODES}"
            )
    else:
        weighting = "fixed" if model_weights is not None else "oof_log_loss"
    if model_weights is not None and weighting != "fixed":
        raise ValueError(
            f"combiner.model_weights cannot be combined with weighting={weighting!r}; use weighting='fixed'"
        )
    if weighting == "fixed" and model_weights is None:
        raise ValueError("combiner.weighting=='fixed' requires explicit combiner.model_weights")
    if "log_loss_temperature" in explicit_keys and weighting != "oof_log_loss":
        raise ValueError(
            f"combiner.log_loss_temperature is valid only when weighting=='oof_log_loss', got {weighting!r}"
        )
    temp = _as_finite_float(cfg.get("log_loss_temperature", 0.25), "combiner.log_loss_temperature", lo=0.0, lo_inclusive=False)
    min_l1_raw = cfg.get("min_l1_dedup", pcomb.DEFAULT_MIN_L1_DEDUP)
    min_l1 = None if min_l1_raw is None else _as_finite_float(min_l1_raw, "combiner.min_l1_dedup", lo=0.0)
    max_pf_raw = cfg.get("max_per_family")
    max_pf = None if max_pf_raw is None else _as_strict_int(max_pf_raw, "combiner.max_per_family", lo=1)
    top_k_raw = cfg.get("top_k")
    top_k = None if top_k_raw is None else _as_strict_int(top_k_raw, "combiner.top_k", lo=1)
    payoff_mode_raw = cfg.get("payoff_mode", "analytic_balanced")
    payoff_mode = None if payoff_mode_raw is None else _as_nonempty_str(payoff_mode_raw, "combiner.payoff_mode")
    if payoff_mode is not None and payoff_mode not in pcomb.VALID_PAYOFF_MODES:
        raise ValueError(
            f"combiner.payoff_mode {payoff_mode!r} unsupported; expected {pcomb.VALID_PAYOFF_MODES}"
        )
    if "threshold_mode" in explicit_keys and payoff_mode is not None:
        raise ValueError(
            f"combiner.threshold_mode cannot be specified alongside active payoff_mode={payoff_mode!r}"
        )
    threshold_mode = _as_nonempty_str(cfg.get("threshold_mode", "balanced_accuracy"), "combiner.threshold_mode")
    if threshold_mode not in pcomb.VALID_THRESHOLD_MODES:
        raise ValueError(
            f"combiner.threshold_mode {threshold_mode!r} unsupported; expected {pcomb.VALID_THRESHOLD_MODES}"
        )
    vme_cost = _as_finite_float(cfg.get("vme_cost", 1.5), "combiner.vme_cost", lo=0.0, lo_inclusive=False)
    me_cost = _as_finite_float(cfg.get("me_cost", 1.0), "combiner.me_cost", lo=0.0, lo_inclusive=False)
    min_t = _as_finite_float(cfg.get("min_threshold", 0.05), "combiner.min_threshold", lo=0.0, hi=1.0)
    max_t = _as_finite_float(cfg.get("max_threshold", 0.95), "combiner.max_threshold", lo=min_t, hi=1.0)
    huber_delta = _as_finite_float(cfg.get("huber_delta", pcomb.DEFAULT_HUBER_DELTA), "combiner.huber_delta", lo=0.0, lo_inclusive=False)
    huber_n_iter = _as_strict_int(cfg.get("huber_n_iter", pcomb.DEFAULT_HUBER_N_ITER), "combiner.huber_n_iter", lo=1)
    eps = _as_finite_float(cfg.get("eps", pcomb.DEFAULT_EPS), "combiner.eps", lo=0.0, hi=0.5, lo_inclusive=False, hi_inclusive=False)
    return {
        "method": method,
        "weighting": weighting,
        "model_weights": model_weights,
        "log_loss_temperature": temp,
        "min_l1_dedup": min_l1,
        "max_per_family": max_pf,
        "top_k": top_k,
        "payoff_mode": payoff_mode,
        "threshold_mode": threshold_mode,
        "vme_cost": vme_cost,
        "me_cost": me_cost,
        "min_threshold": min_t,
        "max_threshold": max_t,
        "huber_delta": huber_delta,
        "huber_n_iter": huber_n_iter,
        "eps": eps,
        "_explicit_keys": frozenset(cfg.keys()),
    }


def _fit_target_mode_a(
    *,
    target_id: str,
    target_name: str,
    species: str,
    prior_status: str,
    native_prev_opt: Optional[float],
    apply_prior_shift: bool,
    conformal_policy: str,
    conformal_mode: str,
    conformal_preset: str,
    alpha_r: float,
    alpha_s: float,
    combiner_cfg: Dict[str, Any],
    ref_raw: Mapping[str, Any],
    censor_audits: List[Dict[str, Any]],
) -> FittedTargetCalibration:
    ref = _check_mapping_keys(ref_raw, _REF_CAL_KEYS, context=f"target[{target_id}].reference_calibration")
    if "oof_probs" not in ref or "oof_labels" not in ref:
        raise ValueError(f"target[{target_id}].reference_calibration requires oof_probs and oof_labels")

    oof_arr = _validate_float_array(
        ref["oof_probs"], f"target[{target_id}].oof_probs", ndim_allowed=(1, 2), lo=0.0, hi=1.0
    )
    y_cal = _validate_binary_label_array(ref["oof_labels"], f"target[{target_id}].oof_labels")
    if oof_arr.shape[0] != y_cal.size:
        raise ValueError(
            f"target[{target_id}]: oof_probs rows ({oof_arr.shape[0]}) != oof_labels length ({y_cal.size})"
        )
    n_pos = int(np.sum(y_cal == 1))
    n_neg = int(np.sum(y_cal == 0))
    if n_pos < 2 or n_neg < 2:
        raise ValueError(
            f"target[{target_id}]: reference_calibration requires at least 2 resistant and 2 "
            f"susceptible OOF labels (got n_pos={n_pos}, n_neg={n_neg}); degenerate single-class "
            "or under-populated calibration folds fail closed."
        )
    pi_train = float(n_pos) / float(y_cal.size)

    # Prior calibration provenance & frozen native prevalence
    if apply_prior_shift:
        if prior_status != "balanced_50_50_raw":
            raise ValueError(
                f"target[{target_id}]: apply_prior_odds_shift=True is permitted only when "
                f"prior_calibration_status=='balanced_50_50_raw', got {prior_status!r}"
            )
        pi_native = pi_train if native_prev_opt is None else native_prev_opt
        source_prior: Optional[float] = 0.5
        point_recal = True
    else:
        pi_native = pi_train if native_prev_opt is None else native_prev_opt
        source_prior = None
        point_recal = prior_status == "prior_recalibrated_native"

    eps = float(combiner_cfg["eps"])
    huber_delta = float(combiner_cfg["huber_delta"])
    huber_n_iter = int(combiner_cfg["huber_n_iter"])

    # Stage 1: View selection & probability pooling (strictly on training OOF)
    if oof_arr.ndim == 1:
        if ref.get("view_families") is not None:
            raise ValueError(f"target[{target_id}]: view_families is invalid for 1D scalar oof_probs")
        bad_mv_keys = sorted(combiner_cfg["_explicit_keys"].intersection(_MULTIVIEW_ONLY_COMBINER_KEYS))
        if bad_mv_keys:
            raise ValueError(
                f"target[{target_id}]: single-view scalar oof_probs cannot specify multi-view "
                f"combiner parameter(s) {bad_mv_keys}"
            )
        n_input_views = 1
        comb_method = "identity"
        comb_weighting: Optional[str] = None
        comb_ll_temp: Optional[float] = None
        selected_indices = (0,)
        combiner_weights = (1.0,)
        oof_pooled = np.clip(oof_arr, 0.0, 1.0)
        zc_summary: Dict[str, Any] = {
            "status": "SINGLE_VIEW_NA",
            "n_input_views": 1,
            "n_selected_views": 1,
            "selected_indices": [0],
            "n_dropped_clone": 0,
            "n_dropped_quota": 0,
            "min_l1_dedup": None,
            "max_per_family": None,
            "combiner_fingerprint": None,
        }
    else:
        n_input_views = int(oof_arr.shape[1])
        if n_input_views < 2:
            raise ValueError(
                f"target[{target_id}]: 2D oof_probs must have >= 2 views; use 1D oof_probs for single-view targets"
            )
        if combiner_cfg["method"] != "pseudo_huber_logit" and (
            "huber_delta" in combiner_cfg["_explicit_keys"]
            or "huber_n_iter" in combiner_cfg["_explicit_keys"]
        ):
            raise ValueError(
                f"target[{target_id}]: huber_delta/huber_n_iter are valid only for method=='pseudo_huber_logit'"
            )
        view_fams_raw = ref.get("view_families")
        view_fams: Optional[List[str]] = None
        if view_fams_raw is not None:
            if not isinstance(view_fams_raw, list) or len(view_fams_raw) != n_input_views:
                raise ValueError(
                    f"target[{target_id}]: view_families must be a list of length {n_input_views}"
                )
            view_fams = [_as_nonempty_str(f, f"target[{target_id}].view_families[]") for f in view_fams_raw]
        max_pf = combiner_cfg["max_per_family"]
        if max_pf is None and view_fams is not None and "max_per_family" not in combiner_cfg["_explicit_keys"]:
            max_pf = 2
        if max_pf is not None and view_fams is None:
            raise ValueError(
                f"target[{target_id}]: view_families must be provided when combiner.max_per_family is set"
            )

        comb = pcomb.CalibratedProbCombiner(
            method=combiner_cfg["method"],
            weighting=combiner_cfg["weighting"],
            model_weights=combiner_cfg["model_weights"],
            log_loss_temperature=combiner_cfg["log_loss_temperature"],
            threshold_mode=combiner_cfg["threshold_mode"],
            vme_cost=combiner_cfg["vme_cost"],
            me_cost=combiner_cfg["me_cost"],
            min_threshold=combiner_cfg["min_threshold"],
            max_threshold=combiner_cfg["max_threshold"],
            huber_delta=huber_delta,
            huber_n_iter=huber_n_iter,
            eps=eps,
            min_l1_dedup=combiner_cfg["min_l1_dedup"],
            max_per_family=max_pf,
            top_k=combiner_cfg["top_k"],
            payoff_mode=combiner_cfg["payoff_mode"],
        ).fit(oof_arr, y_cal, families=view_fams)

        assert comb.selected_indices_ is not None and comb.weights_ is not None
        comb_method = comb.method
        comb_weighting = combiner_cfg["weighting"]
        comb_ll_temp = float(combiner_cfg["log_loss_temperature"]) if comb_weighting == "oof_log_loss" else None
        selected_indices = tuple(int(i) for i in comb.selected_indices_.tolist())
        combiner_weights = tuple(float(w) for w in comb.weights_.tolist())
        oof_pooled = _pool_rows_with_params(
            oof_arr,
            selected_indices,
            combiner_weights,
            method=comb_method,
            eps=eps,
            huber_delta=huber_delta,
            huber_n_iter=huber_n_iter,
        )
        comb_dict = comb.to_dict()
        sel_diag = comb_dict.get("selection_diagnostics", comb.selection_diagnostics_)
        zc_active = (combiner_cfg["min_l1_dedup"] is not None and combiner_cfg["min_l1_dedup"] > 0.0) or (
            max_pf is not None
        )
        zc_summary = {
            "status": "ACTIVE_VERIFIED" if zc_active else "DISABLED_BY_CONFIG",
            "n_input_views": n_input_views,
            "n_selected_views": len(selected_indices),
            "selected_indices": list(selected_indices),
            "n_dropped_clone": int(sel_diag.get("n_dropped_clone", 0)),
            "n_dropped_quota": int(sel_diag.get("n_dropped_quota", 0)),
            "min_l1_dedup": combiner_cfg["min_l1_dedup"],
            "max_per_family": max_pf,
            "combiner_fingerprint": comb.state_fingerprint(),
        }

    # Stage 2: Optional frozen-prior Bayes odds shift (applied identically to OOF and inference)
    if apply_prior_shift:
        assert pi_native is not None
        oof_point = cal.bayes_prior_odds_shift(oof_pooled, 0.5, pi_native, eps=eps)
    else:
        oof_point = oof_pooled

    # Degenerate zero-variance OOF logit check (fail closed before Platt / decision fit)
    z_oof = cal.logit(oof_point)
    if float(np.ptp(z_oof)) <= 1e-12:
        raise ValueError(
            f"target[{target_id}]: degenerate OOF probabilities have zero variance after clipping; "
            "cannot fit reliable calibration or decision thresholds."
        )

    # Stage 3: Decision-rule fitting strictly on oof_point (aligned with inference scale!)
    payoff_mode = combiner_cfg["payoff_mode"]
    threshold_mode = combiner_cfg["threshold_mode"]
    vme_cost = float(combiner_cfg["vme_cost"])
    me_cost = float(combiner_cfg["me_cost"])
    min_t = float(combiner_cfg["min_threshold"])
    max_t = float(combiner_cfg["max_threshold"])

    payoff_mat_tuple: Optional[Tuple[Tuple[float, float], Tuple[float, float]]] = None
    if payoff_mode is not None:
        M_fit, p_diag = pcomb.fit_locked_asymmetric_payoff(
            oof_point,
            y_cal,
            cost_fn=vme_cost,
            cost_fp=me_cost,
            mode=payoff_mode,
            min_threshold=min_t,
            max_threshold=max_t,
            eps=eps,
            return_diagnostics=True,
        )
        M_val, eff_thr = _validate_monotone_binary_payoff(
            M_fit, context=f"target[{target_id}].fitted_payoff_matrix"
        )
        decision_rule_type = "payoff_matrix"
        threshold = eff_thr
        payoff_mat_tuple = (
            (float(M_val[0, 0]), float(M_val[0, 1])),
            (float(M_val[1, 0]), float(M_val[1, 1])),
        )
    else:
        thr_fit = float(
            pcomb.calibrate_oof_threshold(
                oof_point,
                y_cal,
                mode=threshold_mode,
                vme_cost=vme_cost,
                me_cost=me_cost,
                min_threshold=min_t,
                max_threshold=max_t,
            )
        )
        decision_rule_type = "threshold"
        threshold = thr_fit

    # Stage 4: Standard class-conditional v2_nonempty_mondrian conformal predictor on oof_point
    conf_pred = cal.FixedTempConformalPredictor().fit(oof_point, y_cal)
    q_r, q_s = conf_pred.mondrian_thresholds(alpha_r, alpha_s)

    # Stage 5: Optional GP applicability-domain UQ (strictly allow_conformal_rescaling=False)
    gp_mode = "none"
    gp_model: Optional[gp_uq.MultiKernelGPApplicabilityUQ] = None
    gp_b_thr: Optional[float] = None
    gp_o_thr: Optional[float] = None
    gp_b_q: Optional[float] = None
    gp_o_q: Optional[float] = None
    gp_n_train: Optional[int] = None
    gp_n_features: Optional[int] = None
    gp_fp: Optional[str] = None

    gp_cfg_raw = ref.get("gp_uq_config")
    x_uq_train_raw = ref.get("X_uq_train")
    if gp_cfg_raw is not None and x_uq_train_raw is None:
        raise ValueError(f"target[{target_id}]: gp_uq_config provided without X_uq_train")
    if x_uq_train_raw is not None:
        X_uq_tr = _validate_float_array(
            x_uq_train_raw, f"target[{target_id}].X_uq_train", ndim_allowed=(2,)
        )
        if X_uq_tr.shape[0] < 4:
            raise ValueError(
                f"target[{target_id}].X_uq_train requires at least 4 rows, got {X_uq_tr.shape[0]}"
            )
        gp_kwargs: Dict[str, Any] = {"allow_conformal_rescaling": False, "random_state": 42}
        if gp_cfg_raw is not None:
            gcfg = _check_mapping_keys(gp_cfg_raw, _GP_CONFIG_KEYS, context=f"target[{target_id}].gp_uq_config")
            allow_resc = _as_strict_bool(
                gcfg.get("allow_conformal_rescaling", False),
                f"target[{target_id}].gp_uq_config.allow_conformal_rescaling",
            )
            gp_uq.assert_no_conformal_score_rescaling(allow_conformal_rescaling=allow_resc)
            if "kernel_weights" in gcfg and gcfg["kernel_weights"] is not None:
                gp_kwargs["kernel_weights"] = _validate_gp_kernel_weights(
                    gcfg["kernel_weights"], f"target[{target_id}].gp_uq_config.kernel_weights"
                )
            if "noise_var" in gcfg and gcfg["noise_var"] is not None:
                gp_kwargs["noise_var"] = _as_finite_float(gcfg["noise_var"], "gp_uq_config.noise_var", lo=0.0, lo_inclusive=False)
            if "max_exact_n" in gcfg and gcfg["max_exact_n"] is not None:
                gp_kwargs["max_exact_n"] = _as_strict_int(gcfg["max_exact_n"], "gp_uq_config.max_exact_n", lo=2)
            if "random_state" in gcfg and gcfg["random_state"] is not None:
                gp_kwargs["random_state"] = _as_strict_int(gcfg["random_state"], "gp_uq_config.random_state")
            if "borderline_quantile" in gcfg and gcfg["borderline_quantile"] is not None:
                gp_kwargs["borderline_quantile"] = _as_finite_float(
                    gcfg["borderline_quantile"], "gp_uq_config.borderline_quantile", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False
                )
            if "ood_quantile" in gcfg and gcfg["ood_quantile"] is not None:
                gp_kwargs["ood_quantile"] = _as_finite_float(
                    gcfg["ood_quantile"], "gp_uq_config.ood_quantile", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False
                )
        gp_model = gp_uq.MultiKernelGPApplicabilityUQ(**gp_kwargs).fit(X_uq_tr)
        gp_mode = "fitted_model"
        gp_b_thr = float(gp_model.borderline_threshold_)
        gp_o_thr = float(gp_model.ood_threshold_)
        gp_b_q = float(gp_model.borderline_quantile)
        gp_o_q = float(gp_model.ood_quantile)
        gp_n_train = int(gp_model.n_train_)
        gp_n_features = int(gp_model.n_features_)
        gp_fp = gp_model.state_fingerprint()

    # Stage 6: Optional Student-t4 MIC OOF scale calibration
    mic_configured = False
    mic_sigma_oof: Optional[float] = None
    mic_sigma_semantics = "native_kernel_scale"
    mic_r_above: Optional[float] = None
    mic_scale_match = False
    mic_unit = "mg/L"
    mic_n_exact: Optional[int] = None

    mic_oof_raw = ref.get("mic_oof")
    if mic_oof_raw is not None:
        mcfg = _check_mapping_keys(mic_oof_raw, _MIC_OOF_KEYS, context=f"target[{target_id}].mic_oof")
        if "y_exact_oof" not in mcfg or "mu_oof" not in mcfg:
            raise ValueError(f"target[{target_id}].mic_oof requires y_exact_oof and mu_oof")
        if mcfg.get("censor_labels") is not None:
            cen_seq = _validate_censor_label_sequence(mcfg["censor_labels"], f"target[{target_id}].mic_oof.censor_labels")
            censor_audits.append(
                eg.assert_rust_censor_parity(cen_seq, context=f"target[{target_id}].mic_oof")
            )
        s_min = _as_finite_float(mcfg.get("sigma_min", DEFAULT_MIC_SIGMA_MIN), "mic_oof.sigma_min", lo=0.0, lo_inclusive=False)
        s_max = _as_finite_float(mcfg.get("sigma_max", DEFAULT_MIC_SIGMA_MAX), "mic_oof.sigma_max", lo=s_min)
        cal_mic = calibrate_student_t4_scale_oof(
            mcfg["y_exact_oof"],
            mcfg["mu_oof"],
            sigma_min=s_min,
            sigma_max=s_max,
        )
        if mcfg.get("scale_match_variance") is not None:
            mic_scale_match = _as_strict_bool(mcfg["scale_match_variance"], "mic_oof.scale_match_variance")
        s_kernel = float(cal_mic["sigma"])
        mic_configured = True
        # calibrate_student_t4_scale_oof fits native kernel scale s_kernel; when
        # scale_match_variance=True, express sigma_oof as target residual SD = s_kernel * sqrt(2)
        # so inference eff_sigma = sigma_oof / sqrt(2) recovers exact s_kernel without double scaling.
        if mic_scale_match:
            mic_sigma_oof = s_kernel * STUDENT_T4_UNIT_STD
            mic_sigma_semantics = "residual_std_variance_matched"
        else:
            mic_sigma_oof = s_kernel
            mic_sigma_semantics = "native_kernel_scale"
        mic_n_exact = int(cal_mic["n_exact"])
        if mcfg.get("r_above_threshold") is not None:
            mic_r_above = _as_finite_float(
                mcfg["r_above_threshold"],
                f"target[{target_id}].mic_oof.r_above_threshold",
                lo=MIN_MU_LATENT,
                hi=MAX_MU_LATENT,
            )
        if mcfg.get("unit") is not None:
            mic_unit = _sanitize_display_text(_as_nonempty_str(mcfg["unit"], "mic_oof.unit"), id_context=True)

    return FittedTargetCalibration(
        target_id=target_id,
        target_name=target_name,
        species=species,
        calibration_source="reference_oof",
        input_prior_calibration=prior_status,
        apply_prior_odds_shift=apply_prior_shift,
        source_prior=source_prior,
        pi_native=pi_native,
        oof_prevalence=pi_train,
        point_score_prior_recalibrated=point_recal,
        combiner_method=comb_method,
        combiner_weighting=comb_weighting,
        log_loss_temperature=comb_ll_temp,
        eps=eps,
        huber_delta=huber_delta,
        huber_n_iter=huber_n_iter,
        n_input_views=n_input_views,
        selected_indices=selected_indices,
        combiner_weights=combiner_weights,
        zero_clone_summary=zc_summary,
        decision_rule_type=decision_rule_type,
        payoff_mode=payoff_mode,
        threshold_mode=None if payoff_mode is not None else threshold_mode,
        vme_cost=vme_cost,
        me_cost=me_cost,
        threshold=threshold,
        payoff_matrix=payoff_mat_tuple,
        conformal_policy=conformal_policy,
        conformal_calibration_mode=conformal_mode,
        conformal_preset=conformal_preset,
        alpha_r=alpha_r,
        alpha_s=alpha_s,
        platt_applied=True,
        platt_slope=float(conf_pred.scaler.slope_),
        platt_intercept=float(conf_pred.scaler.intercept_),
        conformal_q_r=None if q_r is None else float(q_r),
        conformal_q_s=None if q_s is None else float(q_s),
        n_cal_r=n_pos,
        n_cal_s=n_neg,
        conformal_fingerprint=conf_pred.state_fingerprint(),
        conformal_predictor=conf_pred,
        gp_mode=gp_mode,
        gp_model=gp_model,
        gp_borderline_threshold=gp_b_thr,
        gp_ood_threshold=gp_o_thr,
        gp_borderline_quantile=gp_b_q,
        gp_ood_quantile=gp_o_q,
        gp_n_train=gp_n_train,
        gp_n_features=gp_n_features,
        gp_fingerprint=gp_fp,
        mic_configured=mic_configured,
        mic_sigma_oof=mic_sigma_oof,
        mic_sigma_semantics=mic_sigma_semantics,
        mic_r_above_threshold=mic_r_above,
        mic_scale_match_variance=mic_scale_match,
        mic_unit=mic_unit,
        mic_n_exact_oof=mic_n_exact,
    )


def _load_target_mode_b(
    *,
    target_id: str,
    target_name: str,
    species: str,
    prior_status: str,
    native_prev_opt: Optional[float],
    apply_prior_shift: bool,
    conformal_policy: str,
    conformal_mode: str,
    conformal_preset: str,
    alpha_r: float,
    alpha_s: float,
    combiner_cfg: Dict[str, Any],
    frozen_raw: Mapping[str, Any],
) -> FittedTargetCalibration:
    fr = _check_mapping_keys(frozen_raw, _FROZEN_CAL_KEYS, context=f"target[{target_id}].frozen_calibration")

    # Conformal policy & alpha consistency check
    if "conformal_policy" in fr and fr["conformal_policy"] is not None:
        fr_pol, _ = _normalize_conformal_policy(fr["conformal_policy"])
        if fr_pol != conformal_policy:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.conformal_policy ({fr_pol!r}) disagrees with target conformal.policy"
            )
    if "conformal_alpha_r" in fr and fr["conformal_alpha_r"] is not None:
        fr_ar = _as_finite_float(fr["conformal_alpha_r"], "frozen_calibration.conformal_alpha_r", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
        if abs(fr_ar - alpha_r) > 1e-15:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.conformal_alpha_r ({fr_ar}) disagrees with resolved alpha_r ({alpha_r})"
            )
    if "conformal_alpha_s" in fr and fr["conformal_alpha_s"] is not None:
        fr_as = _as_finite_float(fr["conformal_alpha_s"], "frozen_calibration.conformal_alpha_s", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
        if abs(fr_as - alpha_s) > 1e-15:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.conformal_alpha_s ({fr_as}) disagrees with resolved alpha_s ({alpha_s})"
            )
    if "conformal_preset" in fr and fr["conformal_preset"] is not None:
        fr_pre = _as_nonempty_str(fr["conformal_preset"], "frozen_calibration.conformal_preset").lower()
        if fr_pre != conformal_preset:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.conformal_preset ({fr_pre!r}) disagrees with resolved preset ({conformal_preset!r})"
            )

    # Prior calibration provenance & shift consistency (persisted & cross-checked)
    if "prior_calibration_status" not in fr or fr["prior_calibration_status"] is None:
        raise ValueError(
            f"target[{target_id}].frozen_calibration requires explicit 'prior_calibration_status' "
            f"(one of {VALID_PRIOR_CALIBRATION_STATUSES}) matching target.prior_calibration_status"
        )
    fr_prior_status = _as_nonempty_str(
        fr["prior_calibration_status"], "frozen_calibration.prior_calibration_status"
    )
    if fr_prior_status not in VALID_PRIOR_CALIBRATION_STATUSES:
        raise ValueError(
            f"target[{target_id}]: invalid frozen_calibration.prior_calibration_status {fr_prior_status!r}"
        )
    if fr_prior_status != prior_status:
        raise ValueError(
            f"target[{target_id}]: frozen_calibration.prior_calibration_status ({fr_prior_status!r}) "
            f"disagrees with target.prior_calibration_status ({prior_status!r})"
        )

    if prior_status == "balanced_50_50_raw" and (
        "prior_odds_shift_applied" not in fr or fr["prior_odds_shift_applied"] is None
    ):
        raise ValueError(
            f"target[{target_id}].frozen_calibration requires explicit boolean 'prior_odds_shift_applied' "
            "for balanced_50_50_raw targets"
        )
    if "prior_odds_shift_applied" in fr and fr["prior_odds_shift_applied"] is not None:
        fr_shift = _as_strict_bool(fr["prior_odds_shift_applied"], "frozen_calibration.prior_odds_shift_applied")
        if fr_shift != apply_prior_shift:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.prior_odds_shift_applied ({fr_shift}) disagrees with target.apply_prior_odds_shift ({apply_prior_shift})"
            )
    fr_native_opt = (
        None
        if fr.get("native_prevalence") is None
        else _as_finite_float(fr["native_prevalence"], "frozen_calibration.native_prevalence", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
    )
    pi_train_opt = (
        None
        if fr.get("pi_train") is None
        else _as_finite_float(fr["pi_train"], "frozen_calibration.pi_train", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
    )
    fr_canonical_prev = fr_native_opt if fr_native_opt is not None else pi_train_opt
    if fr_canonical_prev is None and native_prev_opt is not None:
        raise ValueError(
            f"target[{target_id}]: target.native_prevalence cannot be supplied without a matching "
            "frozen_calibration.native_prevalence or frozen_calibration.pi_train"
        )
    if native_prev_opt is not None and fr_canonical_prev is not None and native_prev_opt != fr_canonical_prev:
        raise ValueError(
            f"target[{target_id}]: target.native_prevalence ({native_prev_opt!r}) disagrees with "
            f"frozen canonical prevalence ({fr_canonical_prev!r}); exact match required"
        )
    # Retain canonical frozen prevalence strictly from frozen_calibration (never unfrozen wrapper overrides).
    pi_native = fr_canonical_prev
    if apply_prior_shift:
        if prior_status != "balanced_50_50_raw":
            raise ValueError(
                f"target[{target_id}]: apply_prior_odds_shift=True requires prior_calibration_status=='balanced_50_50_raw'"
            )
        if fr_canonical_prev is None:
            raise ValueError(
                f"target[{target_id}]: apply_prior_odds_shift=True in Mode B requires "
                "frozen_calibration.native_prevalence or frozen_calibration.pi_train in (0, 1)"
            )
        source_prior_raw = fr["source_prior"] if "source_prior" in fr else 0.5
        source_prior_val = _as_finite_float(
            source_prior_raw, "frozen_calibration.source_prior", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False
        )
        if source_prior_val != 0.5:
            raise ValueError(
                f"target[{target_id}]: balanced_50_50_raw prior shift requires exact source_prior == 0.5, got {source_prior_val!r}"
            )
        source_prior: Optional[float] = 0.5
        point_recal = True
    else:
        if fr.get("source_prior") is not None:
            raise ValueError(f"target[{target_id}]: source_prior must be omitted when apply_prior_odds_shift=False")
        source_prior = None
        point_recal = prior_status == "prior_recalibrated_native"

    # Pooling method & multi-view consistency
    comb_method = _as_nonempty_str(fr.get("combiner_method", "identity"), "frozen_calibration.combiner_method")
    if comb_method not in ("identity",) + pcomb.VALID_POOLING_METHODS:
        raise ValueError(
            f"target[{target_id}]: unsupported frozen_calibration.combiner_method {comb_method!r}"
        )
    explicit_comb_keys = combiner_cfg["_explicit_keys"]
    if comb_method == "identity":
        bad_mv_keys = sorted(explicit_comb_keys.intersection(_MULTIVIEW_ONLY_COMBINER_KEYS))
        if bad_mv_keys:
            raise ValueError(
                f"target[{target_id}]: single-view identity frozen_calibration cannot specify multi-view "
                f"combiner parameter(s) {bad_mv_keys}"
            )
    elif "method" in explicit_comb_keys and combiner_cfg["method"] != comb_method:
        raise ValueError(
            f"target[{target_id}]: combiner.method ({combiner_cfg['method']!r}) conflicts with frozen_calibration.combiner_method ({comb_method!r})"
        )
    eps = _as_finite_float(fr.get("eps", pcomb.DEFAULT_EPS), "frozen_calibration.eps", lo=0.0, hi=0.5, lo_inclusive=False, hi_inclusive=False)
    if "eps" in explicit_comb_keys and abs(combiner_cfg["eps"] - eps) > 1e-15:
        raise ValueError(f"target[{target_id}]: combiner.eps conflicts with frozen_calibration.eps")

    if comb_method == "pseudo_huber_logit":
        if "huber_delta" not in fr or "huber_n_iter" not in fr:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration with pseudo_huber_logit requires explicit huber_delta and huber_n_iter"
            )
        huber_delta = _as_finite_float(fr["huber_delta"], "frozen_calibration.huber_delta", lo=0.0, lo_inclusive=False)
        huber_n_iter = _as_strict_int(fr["huber_n_iter"], "frozen_calibration.huber_n_iter", lo=1)
        if "huber_delta" in explicit_comb_keys and abs(combiner_cfg["huber_delta"] - huber_delta) > 1e-15:
            raise ValueError(f"target[{target_id}]: combiner.huber_delta conflicts with frozen_calibration.huber_delta")
        if "huber_n_iter" in explicit_comb_keys and combiner_cfg["huber_n_iter"] != huber_n_iter:
            raise ValueError(f"target[{target_id}]: combiner.huber_n_iter conflicts with frozen_calibration.huber_n_iter")
    else:
        if fr.get("huber_delta") is not None or fr.get("huber_n_iter") is not None:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration huber_delta/huber_n_iter are valid only for pseudo_huber_logit"
            )
        if "huber_delta" in explicit_comb_keys or "huber_n_iter" in explicit_comb_keys:
            raise ValueError(
                f"target[{target_id}]: combiner huber_delta/huber_n_iter are valid only for pseudo_huber_logit"
            )
        huber_delta = pcomb.DEFAULT_HUBER_DELTA
        huber_n_iter = pcomb.DEFAULT_HUBER_N_ITER

    n_input_views = _as_strict_int(fr.get("n_input_views", 1), "frozen_calibration.n_input_views", lo=1)
    comb_weighting: Optional[str] = None
    comb_ll_temp: Optional[float] = None
    if comb_method == "identity":
        if n_input_views != 1:
            raise ValueError(f"target[{target_id}]: combiner_method=='identity' requires n_input_views == 1")
        if fr.get("combiner_weighting") is not None or fr.get("log_loss_temperature") is not None:
            raise ValueError(
                f"target[{target_id}]: identity combiner must omit combiner_weighting and log_loss_temperature"
            )
        if fr.get("selected_indices") is not None:
            id_sel = _validate_nonneg_int_sequence(
                fr["selected_indices"], "frozen_calibration.selected_indices", require_unique=True
            )
            if id_sel != [0]:
                raise ValueError(f"target[{target_id}]: identity combiner requires selected_indices == [0] or omitted")
        if fr.get("combiner_weights") is not None:
            w_id = _validate_float_array(fr["combiner_weights"], "frozen_calibration.combiner_weights", ndim_allowed=(1,), lo=0.0)
            if w_id.size != 1 or abs(float(w_id[0]) - 1.0) > 1e-9:
                raise ValueError(f"target[{target_id}]: identity combiner requires combiner_weights == [1.0]")
        if fr.get("zero_clone_status") is not None:
            # Validate nested keys first so forbidden/unknown keys are reported explicitly,
            # then fail closed because identity single-view artifacts cannot carry multi-view zero_clone_status.
            _check_mapping_keys(
                fr["zero_clone_status"],
                _FROZEN_ZC_KEYS,
                context=f"target[{target_id}].frozen_calibration.zero_clone_status",
            )
            raise ValueError(
                f"target[{target_id}]: identity single-view combiner must omit zero_clone_status"
            )
        selected_indices = (0,)
        combiner_weights = (1.0,)
        zc_summary = {
            "status": "SINGLE_VIEW_NA",
            "n_input_views": 1,
            "n_selected_views": 1,
            "selected_indices": [0],
            "n_dropped_clone": 0,
            "n_dropped_quota": 0,
            "min_l1_dedup": None,
            "max_per_family": None,
            "combiner_fingerprint": None,
        }
    else:
        if n_input_views < 2:
            raise ValueError(f"target[{target_id}]: multi-view combiner_method {comb_method!r} requires n_input_views >= 2")
        if "selected_indices" not in fr or "combiner_weights" not in fr:
            raise ValueError(
                f"target[{target_id}]: multi-view frozen_calibration requires selected_indices and combiner_weights"
            )
        sel_list = _validate_nonneg_int_sequence(
            fr["selected_indices"], "frozen_calibration.selected_indices", require_unique=True
        )
        if any(idx >= n_input_views for idx in sel_list):
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.selected_indices out of bounds for n_input_views={n_input_views}"
            )
        w_arr = _validate_float_array(fr["combiner_weights"], "frozen_calibration.combiner_weights", ndim_allowed=(1,), lo=0.0)
        if w_arr.size != len(sel_list):
            raise ValueError(
                f"target[{target_id}]: combiner_weights length ({w_arr.size}) != selected_indices length ({len(sel_list)})"
            )
        w_sum = float(np.sum(w_arr))
        if abs(w_sum - 1.0) > 1e-9:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.combiner_weights must sum to 1.0 (got {w_sum})"
            )
        selected_indices = tuple(sel_list)
        combiner_weights = tuple(float(w) for w in w_arr.tolist())
        zc_raw = fr.get("zero_clone_status")
        if zc_raw is not None:
            zcc = _check_mapping_keys(zc_raw, _FROZEN_ZC_KEYS, context=f"target[{target_id}].frozen_calibration.zero_clone_status")
            if "status" not in zcc or zcc["status"] is None:
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status requires explicit 'status' "
                    f"(one of {sorted(_VALID_FROZEN_ZC_STATUSES)}); empty objects are not promoted to attested"
                )
            zc_status = _as_nonempty_str(zcc["status"], "zero_clone_status.status")
            if zc_status not in _VALID_FROZEN_ZC_STATUSES:
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status.status {zc_status!r} is invalid; "
                    f"frozen artifacts must use one of {sorted(_VALID_FROZEN_ZC_STATUSES)} "
                    "(ACTIVE_VERIFIED is reserved for live Mode A execution)"
                )
            if zc_status == "PRE_FROZEN_ATTESTED":
                if "n_dropped_clone" not in zcc or "n_dropped_quota" not in zcc:
                    raise ValueError(
                        f"target[{target_id}].frozen_calibration.zero_clone_status with status=='PRE_FROZEN_ATTESTED' "
                        "requires explicit n_dropped_clone and n_dropped_quota"
                    )
                if zcc.get("combiner_fingerprint") is None:
                    raise ValueError(
                        f"target[{target_id}].frozen_calibration.zero_clone_status with status=='PRE_FROZEN_ATTESTED' "
                        "requires non-empty combiner_fingerprint"
                    )
            n_drop_clone = _as_strict_int(zcc.get("n_dropped_clone", 0), "zero_clone_status.n_dropped_clone", lo=0)
            n_drop_quota = _as_strict_int(zcc.get("n_dropped_quota", 0), "zero_clone_status.n_dropped_quota", lo=0)
            max_dropped = n_input_views - len(selected_indices)
            if n_drop_clone + n_drop_quota > max_dropped:
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status: "
                    f"n_dropped_clone ({n_drop_clone}) + n_dropped_quota ({n_drop_quota}) "
                    f"exceeds dropped view count ({max_dropped})"
                )
            if zc_status == "DISABLED_BY_CONFIG" and (n_drop_clone > 0 or n_drop_quota > 0):
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status: "
                    "status=='DISABLED_BY_CONFIG' contradicts non-zero dropped view counts"
                )
            zc_min_l1 = None if zcc.get("min_l1_dedup") is None else _as_finite_float(zcc["min_l1_dedup"], "zero_clone_status.min_l1_dedup", lo=0.0)
            zc_max_pf = None if zcc.get("max_per_family") is None else _as_strict_int(zcc["max_per_family"], "zero_clone_status.max_per_family", lo=1)
            if n_drop_clone > 0 and not (zc_min_l1 is not None and zc_min_l1 > 0.0):
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status: "
                    f"n_dropped_clone={n_drop_clone} requires active min_l1_dedup > 0"
                )
            if n_drop_quota > 0 and zc_max_pf is None:
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status: "
                    f"n_dropped_quota={n_drop_quota} requires explicit max_per_family >= 1"
                )
            if zc_status == "DISABLED_BY_CONFIG" and ((zc_min_l1 is not None and zc_min_l1 > 0.0) or zc_max_pf is not None):
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status: "
                    "status=='DISABLED_BY_CONFIG' contradicts active min_l1_dedup > 0 or max_per_family"
                )
            if zc_status == "PRE_FROZEN_ATTESTED" and not ((zc_min_l1 is not None and zc_min_l1 > 0.0) or zc_max_pf is not None):
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.zero_clone_status with status=='PRE_FROZEN_ATTESTED' "
                    "requires active min_l1_dedup > 0 or max_per_family >= 1"
                )
            zc_fp = zcc.get("combiner_fingerprint")
            if zc_fp is not None:
                zc_fp = _sanitize_fingerprint_text(_as_nonempty_str(zc_fp, "zero_clone_status.combiner_fingerprint"))
            zc_summary = {
                "status": zc_status,
                "n_input_views": n_input_views,
                "n_selected_views": len(selected_indices),
                "selected_indices": list(selected_indices),
                "n_dropped_clone": n_drop_clone,
                "n_dropped_quota": n_drop_quota,
                "min_l1_dedup": zc_min_l1,
                "max_per_family": zc_max_pf,
                "combiner_fingerprint": zc_fp,
            }
        else:
            zc_summary = {
                "status": "PRE_FROZEN_UNATTESTED",
                "n_input_views": n_input_views,
                "n_selected_views": len(selected_indices),
                "selected_indices": list(selected_indices),
                "n_dropped_clone": 0,
                "n_dropped_quota": 0,
                "min_l1_dedup": None,
                "max_per_family": None,
                "combiner_fingerprint": None,
            }

        # Cross-check frozen weighting & log_loss_temperature provenance (internal & external)
        if fr.get("combiner_weighting") is not None:
            comb_weighting = _as_nonempty_str(fr["combiner_weighting"], "frozen_calibration.combiner_weighting")
            if comb_weighting not in pcomb.VALID_WEIGHTING_MODES:
                raise ValueError(
                    f"target[{target_id}]: invalid frozen_calibration.combiner_weighting {comb_weighting!r}"
                )
        if fr.get("log_loss_temperature") is not None:
            comb_ll_temp = _as_finite_float(
                fr["log_loss_temperature"], "frozen_calibration.log_loss_temperature", lo=0.0, lo_inclusive=False
            )
            if comb_weighting != "oof_log_loss":
                raise ValueError(
                    f"target[{target_id}]: frozen_calibration.log_loss_temperature requires combiner_weighting=='oof_log_loss' (got {comb_weighting!r})"
                )
        if comb_weighting == "equal":
            eq_w_frz = 1.0 / float(len(selected_indices))
            if any(abs(w - eq_w_frz) > 1e-9 for w in combiner_weights):
                raise ValueError(
                    f"target[{target_id}]: frozen_calibration.combiner_weighting=='equal' contradicts non-uniform combiner_weights"
                )
        if comb_weighting == "oof_log_loss" and comb_ll_temp is None:
            raise ValueError(
                f"target[{target_id}]: frozen_calibration.combiner_weighting=='oof_log_loss' requires explicit log_loss_temperature"
            )
        if "weighting" in explicit_comb_keys:
            if comb_weighting is None:
                raise ValueError(
                    f"target[{target_id}]: explicit combiner.weighting requires frozen_calibration.combiner_weighting"
                )
            if combiner_cfg["weighting"] != comb_weighting:
                raise ValueError(
                    f"target[{target_id}]: combiner.weighting ({combiner_cfg['weighting']!r}) conflicts with "
                    f"frozen_calibration.combiner_weighting ({comb_weighting!r})"
                )
        if "log_loss_temperature" in explicit_comb_keys:
            if comb_weighting != "oof_log_loss":
                raise ValueError(
                    f"target[{target_id}]: combiner.log_loss_temperature requires frozen_calibration.combiner_weighting=='oof_log_loss' (got {comb_weighting!r})"
                )
            if comb_ll_temp is None:
                raise ValueError(
                    f"target[{target_id}]: explicit combiner.log_loss_temperature requires frozen_calibration.log_loss_temperature"
                )
            if abs(combiner_cfg["log_loss_temperature"] - comb_ll_temp) > 1e-15:
                raise ValueError(
                    f"target[{target_id}]: combiner.log_loss_temperature ({combiner_cfg['log_loss_temperature']}) "
                    f"conflicts with frozen_calibration.log_loss_temperature ({comb_ll_temp})"
                )

        # Cross-check explicit multi-view combiner config against frozen selection & weights
        if "top_k" in explicit_comb_keys and combiner_cfg["top_k"] is not None:
            if len(selected_indices) > combiner_cfg["top_k"]:
                raise ValueError(
                    f"target[{target_id}]: frozen selected view count ({len(selected_indices)}) "
                    f"exceeds explicit combiner.top_k ({combiner_cfg['top_k']})"
                )
        if combiner_cfg["model_weights"] is not None:
            if comb_weighting != "fixed":
                raise ValueError(
                    f"target[{target_id}]: explicit combiner.model_weights requires frozen_calibration.combiner_weighting=='fixed' (got {comb_weighting!r})"
                )
            mw = combiner_cfg["model_weights"]
            if len(mw) != n_input_views:
                raise ValueError(
                    f"target[{target_id}]: combiner.model_weights length ({len(mw)}) != n_input_views ({n_input_views})"
                )
            sel_mw = np.asarray([mw[i] for i in selected_indices], dtype=np.float64)
            sel_sum = float(np.sum(sel_mw))
            if sel_sum <= 0.0:
                raise ValueError(
                    f"target[{target_id}]: combiner.model_weights assigns zero total mass to frozen selected_indices"
                )
            sel_norm = sel_mw / sel_sum
            if float(np.max(np.abs(sel_norm - np.asarray(combiner_weights, dtype=np.float64)))) > 1e-9:
                raise ValueError(
                    f"target[{target_id}]: explicit combiner.model_weights contradicts frozen_calibration.combiner_weights"
                )
        if "weighting" in explicit_comb_keys and combiner_cfg["weighting"] == "equal" and combiner_cfg["model_weights"] is None:
            eq_w = 1.0 / float(len(selected_indices))
            if any(abs(w - eq_w) > 1e-9 for w in combiner_weights):
                raise ValueError(
                    f"target[{target_id}]: combiner.weighting=='equal' contradicts non-uniform frozen combiner_weights"
                )
        if "log_loss_temperature" in explicit_comb_keys and combiner_cfg["weighting"] != "oof_log_loss":
            raise ValueError(
                f"target[{target_id}]: combiner.log_loss_temperature is invalid with weighting={combiner_cfg['weighting']!r}"
            )
        if "min_l1_dedup" in explicit_comb_keys:
            if zc_summary["min_l1_dedup"] is not None:
                if combiner_cfg["min_l1_dedup"] is None or abs(combiner_cfg["min_l1_dedup"] - zc_summary["min_l1_dedup"]) > 1e-15:
                    raise ValueError(
                        f"target[{target_id}]: combiner.min_l1_dedup conflicts with frozen zero_clone_status.min_l1_dedup"
                    )
            elif zc_summary["status"] == "DISABLED_BY_CONFIG" and combiner_cfg["min_l1_dedup"] is not None and combiner_cfg["min_l1_dedup"] > 0.0:
                raise ValueError(
                    f"target[{target_id}]: combiner.min_l1_dedup > 0 conflicts with zero_clone_status=='DISABLED_BY_CONFIG'"
                )
        if "max_per_family" in explicit_comb_keys:
            if zc_summary["max_per_family"] is not None:
                if combiner_cfg["max_per_family"] != zc_summary["max_per_family"]:
                    raise ValueError(
                        f"target[{target_id}]: combiner.max_per_family conflicts with frozen zero_clone_status.max_per_family"
                    )
            elif zc_summary["status"] == "DISABLED_BY_CONFIG" and combiner_cfg["max_per_family"] is not None:
                raise ValueError(
                    f"target[{target_id}]: combiner.max_per_family conflicts with zero_clone_status=='DISABLED_BY_CONFIG'"
                )

    # Decision rule (payoff_matrix or threshold)
    has_payoff = fr.get("payoff_matrix") is not None
    has_thr = fr.get("threshold") is not None
    if not has_payoff and not has_thr:
        raise ValueError(
            f"target[{target_id}].frozen_calibration requires either payoff_matrix or threshold"
        )
    explicit_rule = fr.get("decision_rule_type")
    if explicit_rule is not None and explicit_rule not in ("payoff_matrix", "threshold"):
        raise ValueError(f"target[{target_id}]: invalid decision_rule_type {explicit_rule!r}")

    payoff_mat_tuple: Optional[Tuple[Tuple[float, float], Tuple[float, float]]] = None
    if has_payoff:
        if explicit_rule == "threshold":
            raise ValueError(f"target[{target_id}]: decision_rule_type=='threshold' conflicts with supplied payoff_matrix")
        expected_t = (
            _as_finite_float(fr["threshold"], "frozen_calibration.threshold", lo=0.0, hi=1.0)
            if has_thr
            else None
        )
        M_val, eff_thr = _validate_monotone_binary_payoff(
            fr["payoff_matrix"], expected_threshold=expected_t, context=f"target[{target_id}].frozen_calibration.payoff_matrix"
        )
        decision_rule_type = "payoff_matrix"
        threshold = eff_thr
        payoff_mat_tuple = (
            (float(M_val[0, 0]), float(M_val[0, 1])),
            (float(M_val[1, 0]), float(M_val[1, 1])),
        )
    else:
        if explicit_rule == "payoff_matrix":
            raise ValueError(f"target[{target_id}]: decision_rule_type=='payoff_matrix' requires payoff_matrix")
        decision_rule_type = "threshold"
        threshold = _as_finite_float(fr["threshold"], "frozen_calibration.threshold", lo=0.0, hi=1.0)

    payoff_mode = (
        None
        if fr.get("payoff_mode") is None
        else _as_nonempty_str(fr["payoff_mode"], "frozen_calibration.payoff_mode")
    )
    if payoff_mode is not None and payoff_mode not in pcomb.VALID_PAYOFF_MODES:
        raise ValueError(f"target[{target_id}]: invalid frozen payoff_mode {payoff_mode!r}")
    threshold_mode = (
        None
        if fr.get("threshold_mode") is None
        else _as_nonempty_str(fr["threshold_mode"], "frozen_calibration.threshold_mode")
    )
    if threshold_mode is not None and threshold_mode not in pcomb.VALID_THRESHOLD_MODES:
        raise ValueError(f"target[{target_id}]: invalid frozen threshold_mode {threshold_mode!r}")
    if decision_rule_type == "threshold" and payoff_mode is not None:
        raise ValueError(f"target[{target_id}]: decision_rule_type=='threshold' must not specify frozen payoff_mode")
    if decision_rule_type == "payoff_matrix" and threshold_mode is not None:
        raise ValueError(f"target[{target_id}]: decision_rule_type=='payoff_matrix' must not specify frozen threshold_mode")
    if "payoff_mode" in explicit_comb_keys:
        if decision_rule_type == "payoff_matrix":
            if combiner_cfg["payoff_mode"] is None:
                raise ValueError(
                    f"target[{target_id}]: combiner.payoff_mode==None conflicts with frozen decision_rule_type=='payoff_matrix'"
                )
            if payoff_mode is not None and combiner_cfg["payoff_mode"] != payoff_mode:
                raise ValueError(
                    f"target[{target_id}]: combiner.payoff_mode ({combiner_cfg['payoff_mode']!r}) conflicts with frozen_calibration.payoff_mode ({payoff_mode!r})"
                )
        elif combiner_cfg["payoff_mode"] is not None:
            raise ValueError(
                f"target[{target_id}]: combiner.payoff_mode ({combiner_cfg['payoff_mode']!r}) conflicts with frozen decision_rule_type=='threshold'"
            )
    if "threshold_mode" in explicit_comb_keys:
        if decision_rule_type == "payoff_matrix":
            raise ValueError(
                f"target[{target_id}]: combiner.threshold_mode conflicts with frozen decision_rule_type=='payoff_matrix'"
            )
        if threshold_mode is not None and combiner_cfg["threshold_mode"] != threshold_mode:
            raise ValueError(
                f"target[{target_id}]: combiner.threshold_mode ({combiner_cfg['threshold_mode']!r}) conflicts with frozen_calibration.threshold_mode ({threshold_mode!r})"
            )
    if payoff_mode != "emcc":
        if "min_threshold" in explicit_comb_keys and threshold < combiner_cfg["min_threshold"] - 1e-12:
            raise ValueError(
                f"target[{target_id}]: frozen threshold ({threshold}) violates explicit combiner.min_threshold ({combiner_cfg['min_threshold']})"
            )
        if "max_threshold" in explicit_comb_keys and threshold > combiner_cfg["max_threshold"] + 1e-12:
            raise ValueError(
                f"target[{target_id}]: frozen threshold ({threshold}) violates explicit combiner.max_threshold ({combiner_cfg['max_threshold']})"
            )

    vme_cost = _as_finite_float(fr.get("vme_cost", combiner_cfg["vme_cost"]), "frozen_calibration.vme_cost", lo=0.0, lo_inclusive=False)
    me_cost = _as_finite_float(fr.get("me_cost", combiner_cfg["me_cost"]), "frozen_calibration.me_cost", lo=0.0, lo_inclusive=False)
    if fr.get("vme_cost") is not None and "vme_cost" in explicit_comb_keys and abs(combiner_cfg["vme_cost"] - vme_cost) > 1e-12:
        raise ValueError(f"target[{target_id}]: combiner.vme_cost conflicts with frozen_calibration.vme_cost")
    if fr.get("me_cost") is not None and "me_cost" in explicit_comb_keys and abs(combiner_cfg["me_cost"] - me_cost) > 1e-12:
        raise ValueError(f"target[{target_id}]: combiner.me_cost conflicts with frozen_calibration.me_cost")

    # Conformal frozen thresholds + Platt parameters + finite-sample count consistency
    if "conformal_q_r" not in fr or "conformal_q_s" not in fr:
        raise ValueError(
            f"target[{target_id}].frozen_calibration requires explicit conformal_q_r and conformal_q_s (float in [0, 1] or null)"
        )
    q_r = None if fr["conformal_q_r"] is None else _as_finite_float(fr["conformal_q_r"], "frozen_calibration.conformal_q_r", lo=0.0, hi=1.0)
    q_s = None if fr["conformal_q_s"] is None else _as_finite_float(fr["conformal_q_s"], "frozen_calibration.conformal_q_s", lo=0.0, hi=1.0)
    platt_applied = _as_strict_bool(fr.get("platt_applied", True), "frozen_calibration.platt_applied")
    if platt_applied:
        if "platt_slope" not in fr or "platt_intercept" not in fr:
            raise ValueError(
                f"target[{target_id}].frozen_calibration with platt_applied=True requires platt_slope and platt_intercept"
            )
        platt_slope: Optional[float] = _as_finite_float(fr["platt_slope"], "frozen_calibration.platt_slope", lo=0.0)
        platt_intercept: Optional[float] = _as_finite_float(fr["platt_intercept"], "frozen_calibration.platt_intercept")
    else:
        if fr.get("platt_slope") is not None or fr.get("platt_intercept") is not None:
            raise ValueError(
                f"target[{target_id}].frozen_calibration with platt_applied=False must omit platt_slope and platt_intercept"
            )
        platt_slope = None
        platt_intercept = None

    n_cal_r = None if fr.get("n_cal_r") is None else _as_strict_int(fr["n_cal_r"], "frozen_calibration.n_cal_r", lo=0)
    n_cal_s = None if fr.get("n_cal_s") is None else _as_strict_int(fr["n_cal_s"], "frozen_calibration.n_cal_s", lo=0)
    if (n_cal_r is None) != (n_cal_s is None):
        raise ValueError(
            f"target[{target_id}].frozen_calibration must provide both n_cal_r and n_cal_s together, or omit both"
        )
    if n_cal_r is not None and n_cal_s is not None:
        _validate_mondrian_count_quantile_consistency(
            n_cal_r,
            alpha_r,
            q_r,
            class_label="r",
            context=f"target[{target_id}].frozen_calibration",
        )
        _validate_mondrian_count_quantile_consistency(
            n_cal_s,
            alpha_s,
            q_s,
            class_label="s",
            context=f"target[{target_id}].frozen_calibration",
        )

    conf_fp = (
        None
        if fr.get("conformal_fingerprint") is None
        else _sanitize_fingerprint_text(_as_nonempty_str(fr["conformal_fingerprint"], "frozen_calibration.conformal_fingerprint"))
    )

    # Optional frozen GP applicability thresholds
    gp_mode = "none"
    gp_b_thr: Optional[float] = None
    gp_o_thr: Optional[float] = None
    gp_b_q: Optional[float] = None
    gp_o_q: Optional[float] = None
    gp_n_train: Optional[int] = None
    gp_fp: Optional[str] = None
    if fr.get("gp_uq") is not None:
        fgp = _check_mapping_keys(fr["gp_uq"], _FROZEN_GP_KEYS, context=f"target[{target_id}].frozen_calibration.gp_uq")
        allow_resc = _as_strict_bool(
            fgp.get("allow_conformal_rescaling", False),
            f"target[{target_id}].frozen_calibration.gp_uq.allow_conformal_rescaling",
        )
        gp_uq.assert_no_conformal_score_rescaling(allow_conformal_rescaling=allow_resc)
        if "borderline_threshold" not in fgp or "ood_threshold" not in fgp:
            raise ValueError(
                f"target[{target_id}].frozen_calibration.gp_uq requires borderline_threshold and ood_threshold"
            )
        gp_b_thr = _as_finite_float(fgp["borderline_threshold"], "frozen_calibration.gp_uq.borderline_threshold", lo=0.0)
        gp_o_thr = _as_finite_float(fgp["ood_threshold"], "frozen_calibration.gp_uq.ood_threshold", lo=gp_b_thr)
        has_bq = fgp.get("borderline_quantile") is not None
        has_oq = fgp.get("ood_quantile") is not None
        if has_bq != has_oq:
            raise ValueError(
                f"target[{target_id}].frozen_calibration.gp_uq must provide borderline_quantile and ood_quantile together"
            )
        if has_bq and has_oq:
            gp_b_q = _as_finite_float(
                fgp["borderline_quantile"], "frozen_calibration.gp_uq.borderline_quantile", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False
            )
            gp_o_q = _as_finite_float(
                fgp["ood_quantile"], "frozen_calibration.gp_uq.ood_quantile", lo=gp_b_q, hi=1.0, lo_inclusive=False, hi_inclusive=False
            )
        gp_n_train = None if fgp.get("n_train") is None else _as_strict_int(fgp["n_train"], "frozen_calibration.gp_uq.n_train", lo=1)
        gp_fp = (
            None
            if fgp.get("uq_fingerprint") is None
            else _sanitize_fingerprint_text(_as_nonempty_str(fgp["uq_fingerprint"], "frozen_calibration.gp_uq.uq_fingerprint"))
        )
        gp_mode = "frozen_thresholds"

    # Optional frozen MIC parameters
    mic_configured = False
    mic_sigma_oof: Optional[float] = None
    mic_sigma_semantics = "native_kernel_scale"
    mic_r_above: Optional[float] = None
    mic_scale_match = False
    mic_unit = "mg/L"
    if fr.get("mic") is not None:
        fmic = _check_mapping_keys(fr["mic"], _FROZEN_MIC_KEYS, context=f"target[{target_id}].frozen_calibration.mic")
        if "sigma_oof" not in fmic:
            raise ValueError(f"target[{target_id}].frozen_calibration.mic requires sigma_oof")
        mic_configured = True
        mic_sigma_oof = _as_finite_float(fmic["sigma_oof"], "frozen_calibration.mic.sigma_oof", lo=0.0, lo_inclusive=False)
        if fmic.get("r_above_threshold") is not None:
            mic_r_above = _as_finite_float(
                fmic["r_above_threshold"], "frozen_calibration.mic.r_above_threshold", lo=MIN_MU_LATENT, hi=MAX_MU_LATENT
            )
        if fmic.get("scale_match_variance") is not None:
            mic_scale_match = _as_strict_bool(fmic["scale_match_variance"], "frozen_calibration.mic.scale_match_variance")
        expected_sem = "residual_std_variance_matched" if mic_scale_match else "native_kernel_scale"
        if fmic.get("sigma_semantics") is not None:
            sem = _as_nonempty_str(fmic["sigma_semantics"], "frozen_calibration.mic.sigma_semantics")
            if sem not in _VALID_MIC_SIGMA_SEMANTICS:
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.mic.sigma_semantics {sem!r} invalid; "
                    f"expected one of {sorted(_VALID_MIC_SIGMA_SEMANTICS)}"
                )
            if sem != expected_sem:
                raise ValueError(
                    f"target[{target_id}].frozen_calibration.mic.sigma_semantics ({sem!r}) contradicts "
                    f"scale_match_variance={mic_scale_match} (expected {expected_sem!r})"
                )
            mic_sigma_semantics = sem
        else:
            mic_sigma_semantics = expected_sem
        if fmic.get("unit") is not None:
            mic_unit = _sanitize_display_text(_as_nonempty_str(fmic["unit"], "frozen_calibration.mic.unit"), id_context=True)

    return FittedTargetCalibration(
        target_id=target_id,
        target_name=target_name,
        species=species,
        calibration_source="frozen_artifact",
        input_prior_calibration=prior_status,
        apply_prior_odds_shift=apply_prior_shift,
        source_prior=source_prior,
        pi_native=pi_native,
        oof_prevalence=pi_train_opt,
        point_score_prior_recalibrated=point_recal,
        combiner_method=comb_method,
        combiner_weighting=comb_weighting,
        log_loss_temperature=comb_ll_temp,
        eps=eps,
        huber_delta=huber_delta,
        huber_n_iter=huber_n_iter,
        n_input_views=n_input_views,
        selected_indices=selected_indices,
        combiner_weights=combiner_weights,
        zero_clone_summary=zc_summary,
        decision_rule_type=decision_rule_type,
        payoff_mode=payoff_mode,
        threshold_mode=threshold_mode,
        vme_cost=vme_cost,
        me_cost=me_cost,
        threshold=threshold,
        payoff_matrix=payoff_mat_tuple,
        conformal_policy=conformal_policy,
        conformal_calibration_mode=conformal_mode,
        conformal_preset=conformal_preset,
        alpha_r=alpha_r,
        alpha_s=alpha_s,
        platt_applied=platt_applied,
        platt_slope=platt_slope,
        platt_intercept=platt_intercept,
        conformal_q_r=q_r,
        conformal_q_s=q_s,
        n_cal_r=n_cal_r,
        n_cal_s=n_cal_s,
        conformal_fingerprint=conf_fp,
        conformal_predictor=None,
        gp_mode=gp_mode,
        gp_model=None,
        gp_borderline_threshold=gp_b_thr,
        gp_ood_threshold=gp_o_thr,
        gp_borderline_quantile=gp_b_q,
        gp_ood_quantile=gp_o_q,
        gp_n_train=gp_n_train,
        gp_n_features=None,
        gp_fingerprint=gp_fp,
        mic_configured=mic_configured,
        mic_sigma_oof=mic_sigma_oof,
        mic_sigma_semantics=mic_sigma_semantics,
        mic_r_above_threshold=mic_r_above,
        mic_scale_match_variance=mic_scale_match,
        mic_unit=mic_unit,
        mic_n_exact_oof=None,
    )


def export_frozen_target_calibration(fitted: FittedTargetCalibration) -> Dict[str, Any]:
    """Export full-precision Mode B ``frozen_calibration`` dict for exact Mode A <-> B parity."""
    out: Dict[str, Any] = {
        "combiner_method": fitted.combiner_method,
        "eps": float(fitted.eps),
        "n_input_views": int(fitted.n_input_views),
        "prior_calibration_status": fitted.input_prior_calibration,
        "prior_odds_shift_applied": bool(fitted.apply_prior_odds_shift),
        "native_prevalence": None if fitted.pi_native is None else float(fitted.pi_native),
        "pi_train": None if fitted.oof_prevalence is None else float(fitted.oof_prevalence),
        "decision_rule_type": fitted.decision_rule_type,
        "payoff_mode": fitted.payoff_mode,
        "threshold_mode": fitted.threshold_mode,
        "vme_cost": float(fitted.vme_cost),
        "me_cost": float(fitted.me_cost),
        "threshold": float(fitted.threshold),
        "conformal_policy": fitted.conformal_policy,
        "conformal_preset": fitted.conformal_preset,
        "conformal_alpha_r": float(fitted.alpha_r),
        "conformal_alpha_s": float(fitted.alpha_s),
        "platt_applied": bool(fitted.platt_applied),
        "conformal_q_r": None if fitted.conformal_q_r is None else float(fitted.conformal_q_r),
        "conformal_q_s": None if fitted.conformal_q_s is None else float(fitted.conformal_q_s),
        "n_cal_r": fitted.n_cal_r,
        "n_cal_s": fitted.n_cal_s,
        "conformal_fingerprint": fitted.conformal_fingerprint,
    }
    if fitted.apply_prior_odds_shift and fitted.source_prior is not None:
        out["source_prior"] = float(fitted.source_prior)
    if fitted.combiner_method == "pseudo_huber_logit":
        out["huber_delta"] = float(fitted.huber_delta)
        out["huber_n_iter"] = int(fitted.huber_n_iter)
    if fitted.combiner_method != "identity":
        if fitted.combiner_weighting is not None:
            out["combiner_weighting"] = fitted.combiner_weighting
        if fitted.combiner_weighting == "oof_log_loss" and fitted.log_loss_temperature is not None:
            out["log_loss_temperature"] = float(fitted.log_loss_temperature)
        raw_zc_st = str(fitted.zero_clone_summary.get("status", "PRE_FROZEN_ATTESTED"))
        export_zc_st = "PRE_FROZEN_ATTESTED" if raw_zc_st == "ACTIVE_VERIFIED" else raw_zc_st
        out["selected_indices"] = list(fitted.selected_indices)
        out["combiner_weights"] = [float(w) for w in fitted.combiner_weights]
        out["zero_clone_status"] = {
            "status": export_zc_st,
            "n_dropped_clone": int(fitted.zero_clone_summary.get("n_dropped_clone", 0)),
            "n_dropped_quota": int(fitted.zero_clone_summary.get("n_dropped_quota", 0)),
            "min_l1_dedup": fitted.zero_clone_summary.get("min_l1_dedup"),
            "max_per_family": fitted.zero_clone_summary.get("max_per_family"),
            "combiner_fingerprint": fitted.zero_clone_summary.get("combiner_fingerprint"),
        }
    if fitted.payoff_matrix is not None:
        out["payoff_matrix"] = [
            [float(fitted.payoff_matrix[0][0]), float(fitted.payoff_matrix[0][1])],
            [float(fitted.payoff_matrix[1][0]), float(fitted.payoff_matrix[1][1])],
        ]
    if fitted.platt_applied:
        assert fitted.platt_slope is not None and fitted.platt_intercept is not None
        out["platt_slope"] = float(fitted.platt_slope)
        out["platt_intercept"] = float(fitted.platt_intercept)
    if fitted.gp_mode != "none":
        assert fitted.gp_borderline_threshold is not None and fitted.gp_ood_threshold is not None
        gp_exp: Dict[str, Any] = {
            "borderline_threshold": float(fitted.gp_borderline_threshold),
            "ood_threshold": float(fitted.gp_ood_threshold),
            "allow_conformal_rescaling": False,
            "uq_fingerprint": fitted.gp_fingerprint,
            "n_train": fitted.gp_n_train,
        }
        if fitted.gp_borderline_quantile is not None and fitted.gp_ood_quantile is not None:
            gp_exp["borderline_quantile"] = float(fitted.gp_borderline_quantile)
            gp_exp["ood_quantile"] = float(fitted.gp_ood_quantile)
        out["gp_uq"] = gp_exp
    if fitted.mic_configured and fitted.mic_sigma_oof is not None:
        out["mic"] = {
            "sigma_oof": float(fitted.mic_sigma_oof),
            "sigma_semantics": fitted.mic_sigma_semantics,
            "r_above_threshold": fitted.mic_r_above_threshold,
            "scale_match_variance": bool(fitted.mic_scale_match_variance),
            "unit": fitted.mic_unit,
        }
    return out


def prepare_target_calibrations(
    bundle: Mapping[str, Any],
) -> Tuple[Dict[str, FittedTargetCalibration], List[Dict[str, Any]]]:
    """Validate and fit/load all frozen per-target calibration states in a bundle."""
    targets_raw = bundle.get("targets")
    if not isinstance(targets_raw, list) or not targets_raw:
        raise ValueError("Bundle requires a non-empty 'targets' list")

    fitted_map: Dict[str, FittedTargetCalibration] = {}
    seen_clean_target_ids: set[str] = set()
    seen_display_keys: set[Tuple[str, str]] = set()
    censor_audits: List[Dict[str, Any]] = []

    for idx, t_raw in enumerate(targets_raw):
        tcfg = _check_mapping_keys(t_raw, _TARGET_KEYS, context=f"targets[{idx}]")
        raw_target_id = _as_nonempty_str(tcfg.get("target_id"), f"targets[{idx}].target_id")
        if raw_target_id in fitted_map:
            raise ValueError("Duplicate target_id in targets")
        clean_target_id = _sanitize_display_text(raw_target_id, id_context=True)
        if clean_target_id in seen_clean_target_ids:
            raise ValueError(
                "distinct target_id values collided after zero-ID redaction; supply distinct anonymous target IDs"
            )
        seen_clean_target_ids.add(clean_target_id)
        target_name = _sanitize_display_text(
            _as_nonempty_str(tcfg.get("target_name", clean_target_id), f"target[{clean_target_id}].target_name"),
            id_context=True,
        )
        species = _sanitize_display_text(
            _as_nonempty_str(tcfg.get("species"), f"target[{clean_target_id}].species"),
            id_context=True,
        )
        display_key = (species, target_name)
        if display_key in seen_display_keys:
            raise ValueError(
                "distinct targets collided to identical sanitized target_name and species; "
                "supply distinct anonymous target display names"
            )
        seen_display_keys.add(display_key)

        if "prior_calibration_status" not in tcfg:
            raise ValueError(
                f"target[{clean_target_id}]: required field 'prior_calibration_status' is missing; "
                f"must be one of {VALID_PRIOR_CALIBRATION_STATUSES}"
            )
        prior_status = _as_nonempty_str(
            tcfg["prior_calibration_status"], f"target[{clean_target_id}].prior_calibration_status"
        )
        if prior_status not in VALID_PRIOR_CALIBRATION_STATUSES:
            raise ValueError(
                f"target[{clean_target_id}]: invalid prior_calibration_status {prior_status!r}; "
                f"expected one of {VALID_PRIOR_CALIBRATION_STATUSES}"
            )
        native_prev_opt = (
            None
            if tcfg.get("native_prevalence") is None
            else _as_finite_float(
                tcfg["native_prevalence"],
                f"target[{clean_target_id}].native_prevalence",
                lo=0.0,
                hi=1.0,
                lo_inclusive=False,
                hi_inclusive=False,
            )
        )
        apply_prior_shift = _as_strict_bool(
            tcfg.get("apply_prior_odds_shift", False),
            f"target[{clean_target_id}].apply_prior_odds_shift",
        )

        if "conformal" not in tcfg:
            raise ValueError(f"target[{clean_target_id}]: required 'conformal' configuration is missing")
        conf_cfg = _check_mapping_keys(
            tcfg["conformal"], _CONFORMAL_KEYS, context=f"target[{clean_target_id}].conformal"
        )
        conformal_policy, conformal_mode = _normalize_conformal_policy(conf_cfg.get("policy"))
        alpha_r, alpha_s, conformal_preset = _resolve_triage_conformal_alphas(conf_cfg)

        combiner_cfg = _parse_combiner_config(tcfg.get("combiner"))

        has_ref = tcfg.get("reference_calibration") is not None
        has_frz = tcfg.get("frozen_calibration") is not None
        if has_ref == has_frz:
            raise ValueError(
                f"target[{clean_target_id}]: must provide EXACTLY ONE of 'reference_calibration' or 'frozen_calibration'"
            )

        if has_ref:
            fitted = _fit_target_mode_a(
                target_id=clean_target_id,
                target_name=target_name,
                species=species,
                prior_status=prior_status,
                native_prev_opt=native_prev_opt,
                apply_prior_shift=apply_prior_shift,
                conformal_policy=conformal_policy,
                conformal_mode=conformal_mode,
                conformal_preset=conformal_preset,
                alpha_r=alpha_r,
                alpha_s=alpha_s,
                combiner_cfg=combiner_cfg,
                ref_raw=tcfg["reference_calibration"],
                censor_audits=censor_audits,
            )
        else:
            fitted = _load_target_mode_b(
                target_id=clean_target_id,
                target_name=target_name,
                species=species,
                prior_status=prior_status,
                native_prev_opt=native_prev_opt,
                apply_prior_shift=apply_prior_shift,
                conformal_policy=conformal_policy,
                conformal_mode=conformal_mode,
                conformal_preset=conformal_preset,
                alpha_r=alpha_r,
                alpha_s=alpha_s,
                combiner_cfg=combiner_cfg,
                frozen_raw=tcfg["frozen_calibration"],
            )
        fitted_map[raw_target_id] = fitted

    return fitted_map, censor_audits


# ---------------------------------------------------------------------------
# Strict Single-Sample (batch_size = 1) Scoring Kernel
# ---------------------------------------------------------------------------


def _score_single_prediction(
    target: FittedTargetCalibration,
    pred_raw: Mapping[str, Any],
    *,
    defer_on_ood: bool,
    defer_on_policy_disagreement: bool,
    censor_audits: List[Dict[str, Any]],
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Score ONE (record, target) prediction strictly independently (``batch_size = 1``).

    Returns ``(report_dict, raw_float_check_dict)`` where ``raw_float_check_dict``
    holds unrounded float64 values for exact ``0.000e+00`` streaming invariance checks.
    """
    pred = _check_mapping_keys(pred_raw, _PREDICTION_KEYS, context=f"prediction[{target.target_id}]")

    # 1. Input probability / multi-view pooling (strict 1-row execution)
    has_prob = pred.get("prob") is not None
    has_views = pred.get("view_probs") is not None
    if has_prob == has_views:
        raise ValueError(
            f"prediction[{target.target_id}]: provide EXACTLY ONE of 'prob' or 'view_probs'"
        )
    if target.n_input_views == 1:
        if not has_prob:
            raise ValueError(
                f"prediction[{target.target_id}]: single-view target requires scalar 'prob', not 'view_probs'"
            )
        p_pooled = _as_finite_float(pred["prob"], f"prediction[{target.target_id}].prob", lo=0.0, hi=1.0)
    else:
        if not has_views:
            raise ValueError(
                f"prediction[{target.target_id}]: multi-view target (n_input_views={target.n_input_views}) requires 'view_probs'"
            )
        v_arr = _validate_float_array(
            pred["view_probs"],
            f"prediction[{target.target_id}].view_probs",
            ndim_allowed=(1,),
            lo=0.0,
            hi=1.0,
        )
        if v_arr.size != target.n_input_views:
            raise ValueError(
                f"prediction[{target.target_id}]: view_probs length ({v_arr.size}) != expected {target.n_input_views}"
            )
        p_pooled = float(
            _pool_rows_with_params(
                v_arr.reshape(1, -1),
                target.selected_indices,
                target.combiner_weights,
                method=target.combiner_method,
                eps=target.eps,
                huber_delta=target.huber_delta,
                huber_n_iter=target.huber_n_iter,
            )[0]
        )

    # 2. Prior calibration tracking & optional frozen-prior Bayes odds shift
    if target.apply_prior_odds_shift:
        assert target.pi_native is not None and target.source_prior is not None
        p_point = float(
            cal.bayes_prior_odds_shift(
                np.array([p_pooled], dtype=np.float64),
                target.source_prior,
                target.pi_native,
                eps=target.eps,
            )[0]
        )
    else:
        p_point = p_pooled

    if target.point_score_prior_recalibrated:
        badge_prior_status = "CALIBRATED_NATIVE_PRIOR"
        prior_warning: Optional[str] = None
    elif target.input_prior_calibration == "balanced_50_50_raw":
        badge_prior_status = "WARNING_UNRECALIBRATED_PRIOR"
        prior_warning = (
            "Input scores are 50/50 class-balanced raw probabilities without native-prevalence "
            "recalibration; thresholded risk badges do not represent native posterior risk."
        )
    else:
        badge_prior_status = "WARNING_UNVERIFIED_PRIOR"
        prior_warning = (
            "Input probability prior calibration status is unverified; interpret thresholded "
            "point-call risk badges cautiously."
        )

    # 3. Locked payoff / OOF threshold decision (strictly single-row)
    p_row = np.array([p_point], dtype=np.float64)
    if target.payoff_matrix is not None:
        M_arr = np.asarray(target.payoff_matrix, dtype=np.float64)
        locked_call_int = int(pcomb.apply_locked_payoff(p_row, M_arr)[0])
    else:
        locked_call_int = int(p_point >= target.threshold)
    locked_payoff_call = "R" if locked_call_int == 1 else "S"

    # 4. Class-conditional v2_nonempty_mondrian conformal prediction set (0.00% empty sets)
    if target.conformal_predictor is not None:
        p_conformal = float(target.conformal_predictor.scaler.transform(p_row)[0])
        in_r_arr, in_s_arr = target.conformal_predictor.predict_sets(
            p_row,
            mode=target.conformal_calibration_mode,
            alpha_r=target.alpha_r,
            alpha_s=target.alpha_s,
        )
    else:
        if target.platt_applied:
            assert target.platt_slope is not None and target.platt_intercept is not None
            p_conformal = float(
                cal.sigmoid(target.platt_slope * cal.logit(p_row) + target.platt_intercept)[0]
            )
        else:
            p_conformal = float(np.clip(p_point, cal.PROB_CLIP_EPS, 1.0 - cal.PROB_CLIP_EPS))
        nc_r = np.array([1.0 - p_conformal], dtype=np.float64)
        nc_s = np.array([p_conformal], dtype=np.float64)
        raw_in_r = (
            np.ones(1, dtype=bool)
            if target.conformal_q_r is None
            else (nc_r <= target.conformal_q_r + 1e-15)
        )
        raw_in_s = (
            np.ones(1, dtype=bool)
            if target.conformal_q_s is None
            else (nc_s <= target.conformal_q_s + 1e-15)
        )
        in_r_arr, in_s_arr = cal.apply_nonempty_conformal_guard(raw_in_r, raw_in_s)

    in_r = bool(in_r_arr[0])
    in_s = bool(in_s_arr[0])
    if not (in_r or in_s):
        raise RuntimeError("Invariant breach: v2_nonempty_mondrian produced an empty set")

    if in_r and not in_s:
        conformal_set = ["R"]
        conformal_set_display = "{R}"
        conformal_singleton = True
    elif in_s and not in_r:
        conformal_set = ["S"]
        conformal_set_display = "{S}"
        conformal_singleton = True
    else:
        conformal_set = ["R", "S"]
        conformal_set_display = "{R, S}"
        conformal_singleton = False

    # 5. Catalog-Marker Stratum (S = 1 vs S = 0, NEVER alters conformal quantiles)
    if "catalog_marker_present" not in pred:
        raise ValueError(
            f"prediction[{target.target_id}]: required field 'catalog_marker_present' is missing"
        )
    cat_present = _as_binary_flag(
        pred["catalog_marker_present"], f"prediction[{target.target_id}].catalog_marker_present"
    )
    cat_count_raw = pred.get("catalog_marker_count")
    cat_markers_raw = pred.get("catalog_markers")

    cat_count: Optional[int] = None
    if cat_count_raw is not None:
        cat_count = _as_strict_int(
            cat_count_raw, f"prediction[{target.target_id}].catalog_marker_count", lo=0
        )
    cat_markers: List[str] = []
    if cat_markers_raw is not None:
        if not isinstance(cat_markers_raw, list):
            raise ValueError(f"prediction[{target.target_id}].catalog_markers must be a list of strings")
        cat_markers = [
            _sanitize_display_text(
                _as_nonempty_str(m, f"prediction[{target.target_id}].catalog_markers[]"),
                id_context=True,
            )
            for m in cat_markers_raw
        ]

    if not cat_present:
        if cat_count is not None and cat_count != 0:
            raise ValueError(
                f"prediction[{target.target_id}]: catalog_marker_count={cat_count} contradicts catalog_marker_present=False"
            )
        if cat_markers:
            raise ValueError(
                f"prediction[{target.target_id}]: non-empty catalog_markers contradicts catalog_marker_present=False"
            )
    else:
        if cat_count is not None and cat_count < 1:
            raise ValueError(
                f"prediction[{target.target_id}]: catalog_marker_count={cat_count} contradicts catalog_marker_present=True"
            )
        if cat_count is not None and len(cat_markers) > cat_count:
            raise ValueError(
                f"prediction[{target.target_id}]: len(catalog_markers)={len(cat_markers)} exceeds catalog_marker_count={cat_count}"
            )

    catalog_stratum = 1 if cat_present else 0
    catalog_warning = (
        "Catalog-blind stratum (S=0): absence of a known resistance marker does not rule out "
        "novel or non-catalog resistance mechanisms; treat susceptible calls with elevated caution."
        if catalog_stratum == 0
        else None
    )

    # 6. Applicability Domain (sigma_GP, strictly unrescaled)
    gp_uq.assert_no_conformal_score_rescaling(allow_conformal_rescaling=False)
    has_x_uq = pred.get("x_uq") is not None
    has_sigma_gp = pred.get("sigma_gp") is not None
    if has_x_uq and has_sigma_gp:
        raise ValueError(
            f"prediction[{target.target_id}]: provide at most one of 'x_uq' or 'sigma_gp', not both"
        )

    sigma_gp_val: Optional[float] = None
    gp_tier: str = "unavailable"
    gp_status: str = "unavailable"
    gp_missing_for_configured_target = False

    if target.gp_mode == "fitted_model":
        if has_sigma_gp:
            raise ValueError(
                f"prediction[{target.target_id}]: target has fitted X_uq_train model; pass 'x_uq', not raw 'sigma_gp'"
            )
        if has_x_uq:
            assert target.gp_model is not None and target.gp_n_features is not None
            x_vec = _validate_float_array(pred["x_uq"], f"prediction[{target.target_id}].x_uq", ndim_allowed=(1,))
            if x_vec.size != target.gp_n_features:
                raise ValueError(
                    f"prediction[{target.target_id}].x_uq has {x_vec.size} features, expected {target.gp_n_features}"
                )
            sigma_gp_val = float(target.gp_model.predict_sigma(x_vec.reshape(1, -1))[0])
            gp_tier = str(target.gp_model.classify_tier(np.array([sigma_gp_val], dtype=np.float64))[0])
            gp_status = "computed_from_gp_model"
        else:
            gp_missing_for_configured_target = True
    elif target.gp_mode == "frozen_thresholds":
        if has_x_uq:
            raise ValueError(
                f"prediction[{target.target_id}]: target has frozen GP thresholds only; pass 'sigma_gp', not 'x_uq'"
            )
        if has_sigma_gp:
            assert target.gp_borderline_threshold is not None and target.gp_ood_threshold is not None
            sigma_gp_val = _as_finite_float(pred["sigma_gp"], f"prediction[{target.target_id}].sigma_gp", lo=0.0)
            if sigma_gp_val > target.gp_ood_threshold:
                gp_tier = "out_of_domain"
            elif sigma_gp_val > target.gp_borderline_threshold:
                gp_tier = "borderline"
            else:
                gp_tier = "in_domain"
            gp_status = "evaluated_against_frozen_thresholds"
        else:
            gp_missing_for_configured_target = True
    else:
        if has_x_uq or has_sigma_gp:
            raise ValueError(
                f"prediction[{target.target_id}]: GP input supplied ('x_uq'/'sigma_gp') but target has no GP calibration"
            )
        gp_status = "not_configured"

    # 7. Optional Quantitative Concentration Readout (Student-t4, pure NumPy)
    mic_out: Optional[Dict[str, Any]] = None
    p_mic_raw: Optional[float] = None
    in_gray_zone = False
    in_flanking = False
    qmic_raw = pred.get("quantitative_mic")
    if qmic_raw is not None:
        qmic = _check_mapping_keys(qmic_raw, _QUANT_MIC_KEYS, context=f"prediction[{target.target_id}].quantitative_mic")
        if "mu_latent" not in qmic:
            raise ValueError(f"prediction[{target.target_id}].quantitative_mic requires 'mu_latent'")
        if qmic.get("censor_labels") is not None:
            cen_seq = _validate_censor_label_sequence(
                qmic["censor_labels"], f"prediction[{target.target_id}].quantitative_mic.censor_labels"
            )
            censor_audits.append(
                eg.assert_rust_censor_parity(
                    cen_seq, context=f"prediction[{target.target_id}].quantitative_mic"
                )
            )
        mu_latent = _as_finite_float(
            qmic["mu_latent"],
            f"prediction[{target.target_id}].quantitative_mic.mu_latent",
            lo=MIN_MU_LATENT,
            hi=MAX_MU_LATENT,
        )

        # Enforce consistent target-level MIC calibration provenance (no silent contradictory overrides)
        if qmic.get("sigma_oof") is not None:
            rec_sig = _as_finite_float(qmic["sigma_oof"], "quantitative_mic.sigma_oof", lo=0.0, lo_inclusive=False)
            if target.mic_configured and target.mic_sigma_oof is not None and abs(rec_sig - target.mic_sigma_oof) > 1e-12:
                raise ValueError(
                    f"prediction[{target.target_id}]: quantitative_mic.sigma_oof ({rec_sig}) contradicts "
                    f"locked target mic sigma_oof ({target.mic_sigma_oof})"
                )
            sigma_oof = rec_sig
        elif target.mic_configured and target.mic_sigma_oof is not None:
            sigma_oof = target.mic_sigma_oof
        else:
            raise ValueError(
                f"prediction[{target.target_id}]: quantitative_mic requires sigma_oof (either on record or in target calibration)"
            )

        if qmic.get("r_above_threshold") is not None:
            rec_bp = _as_finite_float(
                qmic["r_above_threshold"],
                "quantitative_mic.r_above_threshold",
                lo=MIN_MU_LATENT,
                hi=MAX_MU_LATENT,
            )
            if target.mic_r_above_threshold is not None and abs(rec_bp - target.mic_r_above_threshold) > 1e-12:
                raise ValueError(
                    f"prediction[{target.target_id}]: quantitative_mic.r_above_threshold ({rec_bp}) "
                    f"contradicts locked target r_above_threshold ({target.mic_r_above_threshold})"
                )
            r_above = rec_bp
        elif target.mic_r_above_threshold is not None:
            r_above = target.mic_r_above_threshold
        else:
            raise ValueError(
                f"prediction[{target.target_id}]: quantitative_mic requires r_above_threshold"
            )

        if qmic.get("scale_match_variance") is not None:
            rec_smv = _as_strict_bool(qmic["scale_match_variance"], "quantitative_mic.scale_match_variance")
            if target.mic_configured and rec_smv != target.mic_scale_match_variance:
                raise ValueError(
                    f"prediction[{target.target_id}]: quantitative_mic.scale_match_variance ({rec_smv}) "
                    f"contradicts locked target scale_match_variance ({target.mic_scale_match_variance})"
                )
            scale_match = rec_smv
        else:
            scale_match = target.mic_scale_match_variance

        sigma_semantics = "residual_std_variance_matched" if scale_match else "native_kernel_scale"
        if qmic.get("sigma_semantics") is not None:
            rec_sem = _as_nonempty_str(qmic["sigma_semantics"], "quantitative_mic.sigma_semantics")
            if rec_sem not in _VALID_MIC_SIGMA_SEMANTICS:
                raise ValueError(
                    f"prediction[{target.target_id}]: invalid quantitative_mic.sigma_semantics {rec_sem!r}"
                )
            if rec_sem != sigma_semantics:
                raise ValueError(
                    f"prediction[{target.target_id}]: quantitative_mic.sigma_semantics ({rec_sem!r}) "
                    f"contradicts scale_match_variance={scale_match} (expected {sigma_semantics!r})"
                )

        if qmic.get("unit") is not None:
            rec_unit = _sanitize_display_text(_as_nonempty_str(qmic["unit"], "quantitative_mic.unit"), id_context=True)
            if target.mic_configured and rec_unit != target.mic_unit:
                raise ValueError(
                    f"prediction[{target.target_id}]: quantitative_mic.unit ({rec_unit!r}) contradicts "
                    f"locked target mic unit ({target.mic_unit!r})"
                )
            unit = rec_unit
        else:
            unit = target.mic_unit

        boundary_log2 = float(r_above) + 0.5
        eff_sigma = sigma_oof / STUDENT_T4_UNIT_STD if scale_match else sigma_oof
        z_bp = (mu_latent - boundary_log2) / eff_sigma
        p_mic_raw = float(
            student_t4_prob_resistant(
                mu_latent, sigma_oof, r_above, scale_match_variance=scale_match
            )
        )
        signed_dist = mu_latent - boundary_log2
        abs_dist = abs(signed_dist)
        in_gray_zone = bool(abs_dist <= BREAKPOINT_GRAY_ZONE_DILUTIONS)
        in_flanking = bool(abs_dist <= IMMEDIATE_FLANKING_DILUTIONS)

        pred_conc = math.pow(2.0, mu_latent)
        lo_conc = math.pow(2.0, mu_latent - ESSENTIAL_AGREEMENT_HALF_WIDTH)
        hi_conc = math.pow(2.0, mu_latent + ESSENTIAL_AGREEMENT_HALF_WIDTH)

        mic_out = {
            "kernel": "student_t4",
            "distance_basis": "predicted_mu_breakpoint_distance",
            "mu_latent_log2": _safe_report_number(mu_latent),
            "nearest_dilution_step": int(round(mu_latent)),
            "predicted_concentration": _safe_positive_measurement(pred_conc),
            "predicted_concentration_display": _format_concentration_html(pred_conc),
            "log2_interval_pm1": [
                _safe_report_number(mu_latent - ESSENTIAL_AGREEMENT_HALF_WIDTH),
                _safe_report_number(mu_latent + ESSENTIAL_AGREEMENT_HALF_WIDTH),
            ],
            "concentration_interval_pm1": [
                _safe_positive_measurement(lo_conc),
                _safe_positive_measurement(hi_conc),
            ],
            "concentration_interval_pm1_display": [
                _format_concentration_html(lo_conc),
                _format_concentration_html(hi_conc),
            ],
            "unit": unit,
            "r_above_threshold": _safe_report_number(r_above),
            "breakpoint_boundary_log2": _safe_report_number(boundary_log2),
            "breakpoint_concentration_display": _format_concentration_html(math.pow(2.0, boundary_log2)),
            "sigma_oof": _safe_positive_measurement(sigma_oof),
            "sigma_semantics": sigma_semantics,
            "effective_sigma": _safe_positive_measurement(eff_sigma),
            "scale_match_variance": bool(scale_match),
            "z_breakpoint": _safe_report_number(z_bp),
            "p_resistant_student_t4": _safe_report_number(p_mic_raw),
            "signed_distance_dilutions": _safe_report_number(signed_dist),
            "abs_distance_dilutions": _safe_report_number(abs_dist),
            "in_breakpoint_gray_zone_pm1p5": in_gray_zone,
            "in_immediate_flanking_pm0p5": in_flanking,
            "n_exact_oof": target.mic_n_exact_oof,
        }

    # 8. Unified Triage Action & Exhaustive Locked Risk-Tier Precedence
    deferral_reasons: List[str] = []
    warning_flags: List[str] = []

    if not conformal_singleton:
        deferral_reasons.append("conformal_abstain")
    if gp_tier == "out_of_domain":
        if defer_on_ood:
            deferral_reasons.append("gp_out_of_domain")
        else:
            warning_flags.append("gp_out_of_domain_advisory")
    if conformal_singleton and conformal_set[0] != locked_payoff_call:
        if defer_on_policy_disagreement:
            deferral_reasons.append("conformal_payoff_disagreement")
        else:
            warning_flags.append("conformal_payoff_disagreement_advisory")

    if catalog_stratum == 0:
        warning_flags.append("catalog_blind_s0")
    if gp_tier == "borderline":
        warning_flags.append("gp_borderline")
    if gp_missing_for_configured_target:
        warning_flags.append("gp_uq_missing_for_record")
    if in_gray_zone:
        warning_flags.append("mic_breakpoint_gray_zone_pm1p5")
    if in_flanking:
        warning_flags.append("mic_immediate_flanking_pm0p5")
    if not target.point_score_prior_recalibrated:
        warning_flags.append("prior_not_native_recalibrated")

    deferral_reasons = sorted(set(deferral_reasons))
    warning_flags = sorted(set(warning_flags))

    if deferral_reasons:
        triage_decision = "DEFER_TO_LAB"
        locked_risk_tier = "DEFER_TO_LAB"
    elif conformal_set == ["R"]:
        triage_decision = "AUTO_CALL_R"
        locked_risk_tier = "AUTO_CALL_R_CAUTION" if warning_flags else "AUTO_CALL_R_HIGH_CONFIDENCE"
    else:
        triage_decision = "AUTO_CALL_S"
        if "catalog_blind_s0" in warning_flags:
            locked_risk_tier = "AUTO_CALL_S_ELEVATED_CAUTION"
        elif warning_flags:
            locked_risk_tier = "AUTO_CALL_S_CAUTION"
        else:
            locked_risk_tier = "AUTO_CALL_S_HIGH_CONFIDENCE"

    report_entry: Dict[str, Any] = {
        "target_id": target.target_id,
        "target_name": target.target_name,
        "species": target.species,
        "triage_decision": triage_decision,
        "locked_risk_tier": locked_risk_tier,
        "deferral_reasons": deferral_reasons,
        "warning_flags": warning_flags,
        "probabilities": {
            "p_pooled": _safe_report_number(p_pooled),
            "p_point": _safe_report_number(p_point),
            "p_conformal_platt": _safe_report_number(p_conformal),
            "locked_payoff_call": locked_payoff_call,
            "decision_rule_type": target.decision_rule_type,
            "payoff_mode": target.payoff_mode,
            "threshold_mode": target.threshold_mode,
            "effective_threshold": _safe_report_number(target.threshold),
            "vme_cost": _safe_positive_measurement(target.vme_cost),
            "me_cost": _safe_positive_measurement(target.me_cost),
            "locked_cost_ratio": f"{_safe_positive_measurement(target.vme_cost):g}:{_safe_positive_measurement(target.me_cost):g}",
        },
        "prior_calibration": {
            "input_status": target.input_prior_calibration,
            "prior_odds_shift_applied": bool(target.apply_prior_odds_shift),
            "frozen_native_prevalence": None if target.pi_native is None else _safe_open_unit_prob(target.pi_native),
            "point_score_prior_recalibrated": bool(target.point_score_prior_recalibrated),
            "conformal_platt_applied": bool(target.platt_applied),
            "threshold_risk_badge_status": badge_prior_status,
            "warning": prior_warning,
        },
        "conformal": {
            "policy": target.conformal_policy,
            "calibration_mode": target.conformal_calibration_mode,
            "preset": target.conformal_preset,
            "alpha_r": _safe_open_unit_prob(target.alpha_r),
            "alpha_s": _safe_open_unit_prob(target.alpha_s),
            "nominal_target_coverage_r": _safe_open_unit_prob(1.0 - target.alpha_r),
            "nominal_target_coverage_s": _safe_open_unit_prob(1.0 - target.alpha_s),
            "conformal_set": conformal_set,
            "conformal_set_display": conformal_set_display,
            "conformal_singleton": conformal_singleton,
            "empty_set_guaranteed_zero": True,
            "ys_stratified_mondrian_blocked": True,
            "oracle_prevalence_used": False,
            "q_r": None if target.conformal_q_r is None else _safe_report_number(target.conformal_q_r),
            "q_s": None if target.conformal_q_s is None else _safe_report_number(target.conformal_q_s),
            "platt_slope": None if target.platt_slope is None else _safe_report_number(target.platt_slope),
            "platt_intercept": None if target.platt_intercept is None else _safe_report_number(target.platt_intercept),
            "n_cal_r": target.n_cal_r,
            "n_cal_s": target.n_cal_s,
            "conformal_fingerprint": target.conformal_fingerprint,
        },
        "catalog_stratum": {
            "stratum": catalog_stratum,
            "marker_present": cat_present,
            "label": "S=1 (Marker-Supported)" if catalog_stratum == 1 else "S=0 (Catalog-Blind)",
            "elevated_uncertainty_warning": catalog_stratum == 0,
            "warning": catalog_warning,
            "marker_count": cat_count if cat_count is not None else (len(cat_markers) if cat_markers else (None if cat_present else 0)),
            "markers": cat_markers,
        },
        "gp_applicability": {
            "status": gp_status,
            "tier": gp_tier,
            "sigma_gp": None if sigma_gp_val is None else _safe_report_number(sigma_gp_val),
            "borderline_threshold": None if target.gp_borderline_threshold is None else _safe_report_number(target.gp_borderline_threshold),
            "ood_threshold": None if target.gp_ood_threshold is None else _safe_report_number(target.gp_ood_threshold),
            "borderline_quantile": None if target.gp_borderline_quantile is None else _safe_open_unit_prob(target.gp_borderline_quantile),
            "ood_quantile": None if target.gp_ood_quantile is None else _safe_open_unit_prob(target.gp_ood_quantile),
            "conformal_rescaling_allowed": gp_uq.ALLOW_CONFORMAL_NONCONFORMITY_RESCALING,
            "uq_role": gp_uq.GP_UQ_ROLE,
            "n_train": target.gp_n_train,
            "uq_fingerprint": target.gp_fingerprint,
        },
        "quantitative_mic": mic_out,
        "combiner_provenance": {
            "calibration_source": target.calibration_source,
            "method": target.combiner_method,
            "n_input_views": target.n_input_views,
            "n_selected_views": len(target.selected_indices),
            "selected_indices": list(target.selected_indices),
            "weights": [_safe_report_number(w) for w in target.combiner_weights],
            "zero_clone_status": _safe_zc_summary_for_report(target.zero_clone_summary),
        },
    }

    raw_floats: Dict[str, Any] = {
        "p_pooled": p_pooled,
        "p_point": p_point,
        "p_conformal_platt": p_conformal,
        "sigma_gp": sigma_gp_val,
        "p_resistant_student_t4": p_mic_raw,
        "conformal_set": tuple(conformal_set),
        "locked_payoff_call": locked_payoff_call,
        "gp_tier": gp_tier,
        "triage_decision": triage_decision,
        "locked_risk_tier": locked_risk_tier,
        "deferral_reasons": tuple(deferral_reasons),
        "warning_flags": tuple(warning_flags),
    }
    return report_entry, raw_floats


def _score_single_record(
    record_raw: Mapping[str, Any],
    fitted_targets: Mapping[str, FittedTargetCalibration],
    *,
    record_index: int,
    defer_on_ood: bool,
    defer_on_policy_disagreement: bool,
    censor_audits: List[Dict[str, Any]],
) -> Tuple[Dict[str, Any], Dict[str, Dict[str, Any]], str]:
    rec = _check_mapping_keys(record_raw, _RECORD_KEYS, context=f"records[{record_index}]")
    raw_label = _as_nonempty_str(rec.get("record_label"), f"records[{record_index}].record_label")
    clean_label = _sanitize_display_text(raw_label, id_context=True)

    preds_raw = rec.get("predictions")
    if not isinstance(preds_raw, list) or not preds_raw:
        raise ValueError(f"records[{record_index}] requires a non-empty 'predictions' list")

    seen_targets: set[str] = set()
    scored_preds: List[Dict[str, Any]] = []
    raw_by_target: Dict[str, Dict[str, Any]] = {}

    for p_idx, p_raw in enumerate(preds_raw):
        if not isinstance(p_raw, Mapping):
            raise ValueError(f"records[{record_index}].predictions[{p_idx}] must be an object")
        tid = _as_nonempty_str(p_raw.get("target_id"), f"records[{record_index}].predictions[{p_idx}].target_id")
        if tid not in fitted_targets:
            raise ValueError(f"records[{record_index}]: unknown target_id {tid!r}")
        if tid in seen_targets:
            raise ValueError(f"records[{record_index}]: duplicate prediction for target_id {tid!r}")
        seen_targets.add(tid)
        entry, raw_f = _score_single_prediction(
            fitted_targets[tid],
            p_raw,
            defer_on_ood=defer_on_ood,
            defer_on_policy_disagreement=defer_on_policy_disagreement,
            censor_audits=censor_audits,
        )
        scored_preds.append(entry)
        raw_by_target[tid] = raw_f

    rec_summary = {
        "n_targets": len(scored_preds),
        "n_auto_call_r": sum(1 for p in scored_preds if p["triage_decision"] == "AUTO_CALL_R"),
        "n_auto_call_s": sum(1 for p in scored_preds if p["triage_decision"] == "AUTO_CALL_S"),
        "n_defer_to_lab": sum(1 for p in scored_preds if p["triage_decision"] == "DEFER_TO_LAB"),
        "n_catalog_blind_s0": sum(1 for p in scored_preds if p["catalog_stratum"]["stratum"] == 0),
        "n_gp_ood": sum(1 for p in scored_preds if p["gp_applicability"]["tier"] == "out_of_domain"),
        "n_gp_borderline": sum(1 for p in scored_preds if p["gp_applicability"]["tier"] == "borderline"),
        "n_mic_gray_zone": sum(
            1
            for p in scored_preds
            if p["quantitative_mic"] is not None and p["quantitative_mic"]["in_breakpoint_gray_zone_pm1p5"]
        ),
        "n_prior_unrecalibrated": sum(
            1 for p in scored_preds if not p["prior_calibration"]["point_score_prior_recalibrated"]
        ),
    }

    return (
        {
            "record_label": clean_label,
            "summary": rec_summary,
            "predictions": scored_preds,
        },
        raw_by_target,
        raw_label,
    )


def _compare_raw_prediction_maps(
    batch_map: Mapping[str, Mapping[str, Any]],
    single_map: Mapping[str, Mapping[str, Any]],
) -> Tuple[float, float, float, int]:
    max_prob_diff = 0.0
    max_sigma_diff = 0.0
    max_mic_diff = 0.0
    n_discrete = 0

    if set(batch_map.keys()) != set(single_map.keys()):
        return float("inf"), float("inf"), float("inf"), 1

    for tid, b in batch_map.items():
        s = single_map[tid]
        for pkey in ("p_pooled", "p_point", "p_conformal_platt"):
            max_prob_diff = max(max_prob_diff, abs(float(b[pkey]) - float(s[pkey])))
        if (b["sigma_gp"] is None) != (s["sigma_gp"] is None):
            n_discrete += 1
        elif b["sigma_gp"] is not None and s["sigma_gp"] is not None:
            max_sigma_diff = max(max_sigma_diff, abs(float(b["sigma_gp"]) - float(s["sigma_gp"])))
        if (b["p_resistant_student_t4"] is None) != (s["p_resistant_student_t4"] is None):
            n_discrete += 1
        elif b["p_resistant_student_t4"] is not None and s["p_resistant_student_t4"] is not None:
            max_mic_diff = max(
                max_mic_diff,
                abs(float(b["p_resistant_student_t4"]) - float(s["p_resistant_student_t4"])),
            )
        for dkey in (
            "conformal_set",
            "locked_payoff_call",
            "gp_tier",
            "triage_decision",
            "locked_risk_tier",
            "deferral_reasons",
            "warning_flags",
        ):
            if b[dkey] != s[dkey]:
                n_discrete += 1

    return max_prob_diff, max_sigma_diff, max_mic_diff, n_discrete


def evaluate_triage_bundle(
    bundle: Mapping[str, Any],
    *,
    reject_input_ids: bool = False,
) -> Dict[str, Any]:
    """Validate, score, verify guardrails, and build a strict-sanitized triage report."""
    b = _check_mapping_keys(bundle, _TOP_LEVEL_KEYS, context="bundle")
    if "schema" in b and b["schema"] is not None:
        sc = _as_nonempty_str(b["schema"], "bundle.schema")
        if sc != TRIAGE_BUNDLE_SCHEMA:
            raise ValueError(f"Unsupported bundle.schema {sc!r}; expected {TRIAGE_BUNDLE_SCHEMA!r}")

    if reject_input_ids:
        _check_input_ids_strict(b)

    bundle_label = _sanitize_display_text(
        _as_nonempty_str(b.get("bundle_label", "Tabular Triage Diagnostic Panel"), "bundle.bundle_label"),
        id_context=True,
    )

    panel_context: Dict[str, str] = {}
    if b.get("panel_context") is not None:
        pc = _check_mapping_keys(b["panel_context"], _PANEL_CONTEXT_KEYS, context="bundle.panel_context")
        for key in sorted(pc.keys()):
            if pc[key] is not None:
                panel_context[key] = _sanitize_display_text(
                    _as_nonempty_str(pc[key], f"bundle.panel_context.{key}"),
                    id_context=True,
                )

    # Guardrails configuration & optional eval_guardrails checks
    verify_streaming = True
    defer_on_ood = True
    defer_on_disagreement = True
    censor_audits: List[Dict[str, Any]] = []
    disjoint_audit: Optional[Dict[str, Any]] = None

    if b.get("guardrails") is not None:
        g = _check_mapping_keys(b["guardrails"], _GUARDRAILS_KEYS, context="bundle.guardrails")
        if "verify_streaming_invariance" in g:
            verify_streaming = _as_strict_bool(g["verify_streaming_invariance"], "guardrails.verify_streaming_invariance")
        if "defer_on_ood" in g:
            defer_on_ood = _as_strict_bool(g["defer_on_ood"], "guardrails.defer_on_ood")
        if "defer_on_policy_disagreement" in g:
            defer_on_disagreement = _as_strict_bool(
                g["defer_on_policy_disagreement"], "guardrails.defer_on_policy_disagreement"
            )
        if g.get("censor_labels") is not None:
            cen_seq = _validate_censor_label_sequence(g["censor_labels"], "bundle.guardrails.censor_labels")
            censor_audits.append(
                eg.assert_rust_censor_parity(cen_seq, context="bundle.guardrails")
            )
        has_disc = g.get("discovery_indices") is not None
        has_conf = g.get("confirmation_indices") is not None
        if has_disc != has_conf:
            raise ValueError(
                "bundle.guardrails: discovery_indices and confirmation_indices must be provided together"
            )
        if has_disc and has_conf:
            disc_ints = _validate_nonneg_int_sequence(
                g["discovery_indices"], "guardrails.discovery_indices", require_unique=True
            )
            conf_ints = _validate_nonneg_int_sequence(
                g["confirmation_indices"], "guardrails.confirmation_indices", require_unique=True
            )
            disjoint_audit = eg.assert_disjoint_discovery_confirmation(
                disc_ints, conf_ints, context="bundle.guardrails"
            )

    if "records" in b and "samples" in b:
        raise ValueError("Bundle must specify 'records' OR 'samples', not both")
    records_raw = b.get("records") if "records" in b else b.get("samples")
    if not isinstance(records_raw, list) or not records_raw:
        raise ValueError("Bundle requires a non-empty 'records' (or 'samples') list")

    # Fit / load frozen per-target calibrations strictly from reference/frozen data (NEVER records)
    fitted_targets, target_censor_audits = prepare_target_calibrations(b)
    censor_audits.extend(target_censor_audits)

    # Score every record strictly via single-sample streaming kernel
    scored_records: List[Dict[str, Any]] = []
    raw_maps_per_record: List[Dict[str, Dict[str, Any]]] = []
    seen_raw_labels: set[str] = set()
    seen_clean_labels: set[str] = set()

    for r_idx, r_raw in enumerate(records_raw):
        rec_out, raw_map, raw_label = _score_single_record(
            r_raw,
            fitted_targets,
            record_index=r_idx,
            defer_on_ood=defer_on_ood,
            defer_on_policy_disagreement=defer_on_disagreement,
            censor_audits=censor_audits,
        )
        clean_label = rec_out["record_label"]
        if raw_label in seen_raw_labels:
            raise ValueError(
                "duplicate record_label detected in bundle; supply distinct anonymous record labels"
            )
        if clean_label in seen_clean_labels:
            raise ValueError(
                "distinct record labels collided after zero-ID redaction; supply distinct anonymous record labels"
            )
        seen_raw_labels.add(raw_label)
        seen_clean_labels.add(clean_label)
        scored_records.append(rec_out)
        raw_maps_per_record.append(raw_map)

    # Streaming batch_size = 1 invariance runtime verification
    n_records = len(records_raw)
    if verify_streaming:
        max_prob_d = 0.0
        max_sigma_d = 0.0
        max_mic_d = 0.0
        total_disc_d = 0
        dummy_audits: List[Dict[str, Any]] = []

        if n_records == 1:
            scope = "synthetic_batch2_probe"
            # Compare 1-record execution against duplicated 2-record batch
            _, dup_map_0, _ = _score_single_record(
                records_raw[0],
                fitted_targets,
                record_index=0,
                defer_on_ood=defer_on_ood,
                defer_on_policy_disagreement=defer_on_disagreement,
                censor_audits=dummy_audits,
            )
            _, dup_map_1, _ = _score_single_record(
                records_raw[0],
                fitted_targets,
                record_index=1,
                defer_on_ood=defer_on_ood,
                defer_on_policy_disagreement=defer_on_disagreement,
                censor_audits=dummy_audits,
            )
            for cmp_map in (dup_map_0, dup_map_1):
                dp, ds, dm, dd = _compare_raw_prediction_maps(raw_maps_per_record[0], cmp_map)
                max_prob_d = max(max_prob_d, dp)
                max_sigma_d = max(max_sigma_d, ds)
                max_mic_d = max(max_mic_d, dm)
                total_disc_d += dd
            n_checked = 1
        else:
            if n_records <= 32:
                check_indices = list(range(n_records))
                scope = "exhaustive"
            else:
                # Deterministic evenly spaced subset including first and last
                step = (n_records - 1) / 31.0
                check_indices = sorted({int(round(i * step)) for i in range(32)})
                scope = "sampled"
            for idx in check_indices:
                _, iso_map, _ = _score_single_record(
                    records_raw[idx],
                    fitted_targets,
                    record_index=0,
                    defer_on_ood=defer_on_ood,
                    defer_on_policy_disagreement=defer_on_disagreement,
                    censor_audits=dummy_audits,
                )
                dp, ds, dm, dd = _compare_raw_prediction_maps(raw_maps_per_record[idx], iso_map)
                max_prob_d = max(max_prob_d, dp)
                max_sigma_d = max(max_sigma_d, ds)
                max_mic_d = max(max_mic_d, dm)
                total_disc_d += dd
            n_checked = len(check_indices)

        if max_prob_d != 0.0 or max_sigma_d != 0.0 or max_mic_d != 0.0 or total_disc_d != 0:
            raise RuntimeError(
                f"batch_size=1 streaming invariance violation: max_prob_diff={max_prob_d:.3e}, "
                f"max_sigma_diff={max_sigma_d:.3e}, max_mic_diff={max_mic_d:.3e}, discrete_diffs={total_disc_d}"
            )
        streaming_attestation: Dict[str, Any] = {
            "status": "VERIFIED_ZERO_DIFF",
            "execution_mode": "strict_streaming_batch_size_1",
            "verification_method": "isolated_single_record_replay",
            "verification_scope": scope,
            "n_records_total": n_records,
            "n_records_checked": n_checked,
            "max_abs_prob_diff": 0.0,
            "max_abs_sigma_gp_diff": 0.0,
            "max_abs_mic_prob_diff": 0.0,
            "n_discrete_diffs": 0,
            "note": (
                "Replays isolated batch_size=1 scoring per record to verify zero cross-record "
                "state leakage and deterministic evaluation (no separate batched scoring path exists)."
            ),
        }
    else:
        streaming_attestation = {
            "status": "ENFORCED_UNVERIFIED_BY_CONFIG",
            "execution_mode": "strict_streaming_batch_size_1",
            "verification_method": "disabled",
            "verification_scope": "disabled",
            "n_records_total": n_records,
            "n_records_checked": 0,
            "max_abs_prob_diff": None,
            "max_abs_sigma_gp_diff": None,
            "max_abs_mic_prob_diff": None,
            "n_discrete_diffs": None,
            "note": "Runtime replay check disabled by configuration; scoring still executes strictly row-by-row.",
        }

    # Aggregate panel summary & Guardrails Audit Strip
    all_preds = [p for r in scored_records for p in r["predictions"]]
    n_total_eval = len(all_preds)
    n_empty_sets = sum(1 for p in all_preds if len(p["conformal"]["conformal_set"]) == 0)
    if n_empty_sets != 0:
        raise RuntimeError(f"Invariant breach: observed {n_empty_sets} empty conformal sets")

    unrecal_targets = sorted(
        ft.target_id for ft in fitted_targets.values() if not ft.point_score_prior_recalibrated
    )
    zc_targets_active = sum(
        1 for ft in fitted_targets.values() if ft.zero_clone_summary.get("status") == "ACTIVE_VERIFIED"
    )
    zc_targets_frozen_attested = sum(
        1 for ft in fitted_targets.values() if ft.zero_clone_summary.get("status") == "PRE_FROZEN_ATTESTED"
    )
    zc_targets_frozen_unattested = sum(
        1 for ft in fitted_targets.values() if ft.zero_clone_summary.get("status") == "PRE_FROZEN_UNATTESTED"
    )
    zc_targets_disabled = sum(
        1 for ft in fitted_targets.values() if ft.zero_clone_summary.get("status") == "DISABLED_BY_CONFIG"
    )
    zc_targets_single_view = sum(
        1 for ft in fitted_targets.values() if ft.zero_clone_summary.get("status") == "SINGLE_VIEW_NA"
    )
    zc_total_clones_dropped = sum(
        int(ft.zero_clone_summary.get("n_dropped_clone", 0)) for ft in fitted_targets.values()
    )
    zc_total_quota_dropped = sum(
        int(ft.zero_clone_summary.get("n_dropped_quota", 0)) for ft in fitted_targets.values()
    )
    if zc_targets_frozen_unattested > 0:
        if zc_targets_active > 0 or zc_targets_frozen_attested > 0:
            zc_panel_status = "MIXED_INCLUDES_UNATTESTED"
        else:
            zc_panel_status = "PRE_FROZEN_UNATTESTED"
    elif zc_targets_disabled > 0:
        if zc_targets_active > 0 or zc_targets_frozen_attested > 0:
            zc_panel_status = "MIXED_INCLUDES_DISABLED"
        else:
            zc_panel_status = "DISABLED_BY_CONFIG"
    elif zc_targets_active > 0 and zc_targets_frozen_attested > 0:
        zc_panel_status = "MIXED_ACTIVE_AND_PRE_FROZEN"
    elif zc_targets_active > 0:
        zc_panel_status = "ACTIVE_VERIFIED"
    elif zc_targets_frozen_attested > 0:
        zc_panel_status = "PRE_FROZEN_ATTESTED"
    else:
        zc_panel_status = "SINGLE_VIEW_NA"

    targets_summary: Dict[str, Any] = {}
    for ft in sorted(fitted_targets.values(), key=lambda x: x.target_id):
        targets_summary[ft.target_id] = {
            "target_id": ft.target_id,
            "target_name": ft.target_name,
            "species": ft.species,
            "calibration_source": ft.calibration_source,
            "prior_calibration_status": ft.input_prior_calibration,
            "prior_odds_shift_applied": bool(ft.apply_prior_odds_shift),
            "point_score_prior_recalibrated": bool(ft.point_score_prior_recalibrated),
            "frozen_native_prevalence": None if ft.pi_native is None else _safe_open_unit_prob(ft.pi_native),
            "conformal_policy": ft.conformal_policy,
            "conformal_preset": ft.conformal_preset,
            "alpha_r": _safe_open_unit_prob(ft.alpha_r),
            "alpha_s": _safe_open_unit_prob(ft.alpha_s),
            "combiner_method": ft.combiner_method,
            "decision_rule_type": ft.decision_rule_type,
            "effective_threshold": _safe_report_number(ft.threshold),
            "zero_clone_status": _safe_zc_summary_for_report(ft.zero_clone_summary),
            "gp_mode": ft.gp_mode,
            "mic_configured": bool(ft.mic_configured),
        }

    report: Dict[str, Any] = {
        "schema": TRIAGE_CARD_SCHEMA,
        "bundle_label": bundle_label,
        "panel_context": panel_context,
        "summary": {
            "n_records": n_records,
            "n_targets_configured": len(fitted_targets),
            "n_target_evaluations": n_total_eval,
            "n_auto_call_r": sum(1 for p in all_preds if p["triage_decision"] == "AUTO_CALL_R"),
            "n_auto_call_s": sum(1 for p in all_preds if p["triage_decision"] == "AUTO_CALL_S"),
            "n_defer_to_lab": sum(1 for p in all_preds if p["triage_decision"] == "DEFER_TO_LAB"),
            "n_conformal_singleton": sum(1 for p in all_preds if p["conformal"]["conformal_singleton"]),
            "n_conformal_abstain": sum(1 for p in all_preds if not p["conformal"]["conformal_singleton"]),
            "n_conformal_empty": n_empty_sets,
            "conformal_empty_rate": 0.0,
            "n_catalog_blind_s0": sum(1 for p in all_preds if p["catalog_stratum"]["stratum"] == 0),
            "n_catalog_supported_s1": sum(1 for p in all_preds if p["catalog_stratum"]["stratum"] == 1),
            "n_gp_in_domain": sum(1 for p in all_preds if p["gp_applicability"]["tier"] == "in_domain"),
            "n_gp_borderline": sum(1 for p in all_preds if p["gp_applicability"]["tier"] == "borderline"),
            "n_gp_out_of_domain": sum(1 for p in all_preds if p["gp_applicability"]["tier"] == "out_of_domain"),
            "n_gp_unavailable": sum(1 for p in all_preds if p["gp_applicability"]["tier"] == "unavailable"),
            "n_mic_evaluated": sum(1 for p in all_preds if p["quantitative_mic"] is not None),
            "n_mic_gray_zone_pm1p5": sum(
                1
                for p in all_preds
                if p["quantitative_mic"] is not None and p["quantitative_mic"]["in_breakpoint_gray_zone_pm1p5"]
            ),
            "all_targets_prior_recalibrated": len(unrecal_targets) == 0,
            "unrecalibrated_target_ids": unrecal_targets,
        },
        "targets": targets_summary,
        "records": scored_records,
        "guardrails_audit": {
            "zero_clone_deduplication": {
                "status": zc_panel_status,
                "n_targets_active_verified": zc_targets_active,
                "n_targets_pre_frozen_attested": zc_targets_frozen_attested,
                "n_targets_pre_frozen_unattested": zc_targets_frozen_unattested,
                "n_targets_disabled": zc_targets_disabled,
                "n_targets_single_view": zc_targets_single_view,
                "total_clones_dropped": zc_total_clones_dropped,
                "total_quota_dropped": zc_total_quota_dropped,
            },
            "streaming_invariance": streaming_attestation,
            "conformal_guard": {
                "policy": CONFORMAL_POLICY_CANONICAL,
                "empty_sets_observed": 0,
                "empty_rate": 0.0,
                "ys_stratified_mondrian_blocked": True,
                "online_aci_blocked": True,
                "oracle_prevalence_blocked": True,
            },
            "gp_applicability_guard": {
                "conformal_rescaling_allowed": False,
                "uq_role": gp_uq.GP_UQ_ROLE,
                "defer_on_ood": bool(defer_on_ood),
            },
            "policy_disagreement_guard": {
                "defer_on_policy_disagreement": bool(defer_on_disagreement),
            },
            "eval_guardrails_checks": {
                "rust_censor_parity": {
                    "n_checks": len(censor_audits),
                    "status": "RUST_CENSOR_PARITY_PASS" if censor_audits else "NOT_APPLICABLE",
                },
                "disjoint_discovery_confirmation": (
                    disjoint_audit if disjoint_audit is not None else {"status": "NOT_APPLICABLE"}
                ),
            },
            "zero_id_hygiene": {
                "status": "STRICT_PASS",
                "reject_input_ids_mode": bool(reject_input_ids),
            },
            "runtime_isolation": {
                "scipy_dependency_required": False,
                "triage_card_scipy_free": True,
            },
        },
    }

    # Final fail-closed zero-ID verification on BOTH decoded structure and serialized JSON text
    dumps_triage_report_json(report)
    return report


# ---------------------------------------------------------------------------
# Self-Contained Interactive HTML Diagnostic Card Renderer (XSS & Zero-ID Safe)
# ---------------------------------------------------------------------------


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def _render_gp_gauge_svg(sig_f: float, b_f: float, o_f: float, tier: str) -> str:
    """Compact pure-SVG applicability-domain bar relative to frozen thresholds."""
    scale_max = max(o_f * 1.35, sig_f * 1.12, 1e-6)
    x_b = max(2.0, min(158.0, 160.0 * (b_f / scale_max)))
    x_o = max(x_b + 1.0, min(159.0, 160.0 * (o_f / scale_max)))
    x_s = max(3.0, min(157.0, 160.0 * (sig_f / scale_max)))
    dot_color = (
        "#dc2626" if tier == "out_of_domain" else ("#d97706" if tier == "borderline" else "#16a34a")
    )
    return (
        '<svg viewBox="0 0 160 22" width="100%" height="22" class="tc-mini-svg" aria-hidden="true">'
        f'<rect x="0" y="7" width="{x_b:.1f}" height="8" rx="3" fill="rgba(22,163,74,0.22)"/>'
        f'<rect x="{x_b:.1f}" y="7" width="{max(x_o - x_b, 1.0):.1f}" height="8" fill="rgba(217,119,6,0.28)"/>'
        f'<rect x="{x_o:.1f}" y="7" width="{max(160.0 - x_o, 1.0):.1f}" height="8" rx="3" fill="rgba(220,38,38,0.26)"/>'
        f'<line x1="{x_b:.1f}" y1="4" x2="{x_b:.1f}" y2="18" stroke="#d97706" stroke-width="1.1" stroke-dasharray="2,2"/>'
        f'<line x1="{x_o:.1f}" y1="4" x2="{x_o:.1f}" y2="18" stroke="#dc2626" stroke-width="1.2"/>'
        f'<circle cx="{x_s:.1f}" cy="11" r="4.2" fill="{dot_color}" stroke="var(--tc-dot-ring)" stroke-width="1.4"/>'
        "</svg>"
    )


def _render_mic_ruler_svg(mu: float, bp: float, in_gz: bool) -> str:
    """Compact pure-SVG log2 dilution ruler showing +/-1 interval and +/-1.5 gray zone."""
    span = max(4.5, abs(mu - bp) + 2.0)
    lo_x = bp - span
    hi_x = bp + span

    def _px(v: float) -> float:
        return max(2.0, min(158.0, 160.0 * ((v - lo_x) / (hi_x - lo_x))))

    gz_lo = _px(bp - BREAKPOINT_GRAY_ZONE_DILUTIONS)
    gz_hi = _px(bp + BREAKPOINT_GRAY_ZONE_DILUTIONS)
    bp_x = _px(bp)
    iv_lo = _px(mu - ESSENTIAL_AGREEMENT_HALF_WIDTH)
    iv_hi = _px(mu + ESSENTIAL_AGREEMENT_HALF_WIDTH)
    mu_x = _px(mu)
    bar_col = "#d97706" if in_gz else "#2563eb"

    return (
        '<svg viewBox="0 0 160 24" width="100%" height="24" class="tc-mini-svg" aria-hidden="true">'
        '<line x1="2" y1="12" x2="158" y2="12" stroke="var(--tc-border)" stroke-width="2" stroke-linecap="round"/>'
        f'<rect x="{gz_lo:.1f}" y="5" width="{max(gz_hi - gz_lo, 2.0):.1f}" height="14" rx="2" fill="rgba(217,119,6,0.20)"/>'
        f'<line x1="{bp_x:.1f}" y1="3" x2="{bp_x:.1f}" y2="21" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="2,2"/>'
        f'<line x1="{iv_lo:.1f}" y1="12" x2="{iv_hi:.1f}" y2="12" stroke="{bar_col}" stroke-width="4.2" stroke-linecap="round"/>'
        f'<circle cx="{mu_x:.1f}" cy="12" r="4.0" fill="{bar_col}" stroke="var(--tc-dot-ring)" stroke-width="1.3"/>'
        "</svg>"
    )


def _decision_badge_meta(decision: str) -> Tuple[str, str]:
    if decision == "AUTO_CALL_R":
        return "AUTO-CALL {R}", "tc-badge-r"
    if decision == "AUTO_CALL_S":
        return "AUTO-CALL {S}", "tc-badge-s"
    return "DEFER TO LAB", "tc-badge-defer"


def _gp_badge_meta(tier: str) -> Tuple[str, str]:
    if tier == "in_domain":
        return "In-Domain", "tc-pill-ok"
    if tier == "borderline":
        return "Borderline", "tc-pill-warn"
    if tier == "out_of_domain":
        return "Out-of-Domain", "tc-pill-danger"
    return "Not Supplied", "tc-pill-muted"


# Static client-side script: operates ONLY on allowlisted enum data-* attributes,
# never uses innerHTML or eval, never embeds user data.
_STATIC_CARD_JS = """(function(){
  var root = document.getElementById("tc-root");
  if (!root) return;
  var buttons = root.querySelectorAll("[data-filter]");
  var cards = root.querySelectorAll(".tc-target-card");
  var emptyMsg = document.getElementById("tc-empty-filter");

  function applyFilter(key) {
    var visible = 0;
    for (var i = 0; i < cards.length; i++) {
      var c = cards[i];
      var show = true;
      if (key === "auto") show = c.getAttribute("data-decision") !== "DEFER_TO_LAB";
      else if (key === "defer") show = c.getAttribute("data-decision") === "DEFER_TO_LAB";
      else if (key === "warn") show = c.getAttribute("data-has-warning") === "1";
      else if (key === "s0") show = c.getAttribute("data-stratum") === "0";
      else if (key === "ood") show = c.getAttribute("data-gp") === "out_of_domain" || c.getAttribute("data-gp") === "borderline";
      else if (key === "gray") show = c.getAttribute("data-grayzone") === "1";
      c.hidden = !show;
      if (show) visible += 1;
    }
    for (var j = 0; j < buttons.length; j++) {
      var b = buttons[j];
      var active = b.getAttribute("data-filter") === key;
      b.setAttribute("aria-pressed", active ? "true" : "false");
      if (active) b.classList.add("tc-chip-active");
      else b.classList.remove("tc-chip-active");
    }
    if (emptyMsg) emptyMsg.hidden = visible > 0;
  }

  for (var j = 0; j < buttons.length; j++) {
    buttons[j].addEventListener("click", function(ev) {
      var key = ev.currentTarget.getAttribute("data-filter") || "all";
      applyFilter(key);
    });
  }

  var themeBtn = document.getElementById("tc-theme-toggle");
  if (themeBtn) {
    var order = ["auto", "light", "dark"];
    var labels = { auto: "Theme: Auto", light: "Theme: Light", dark: "Theme: Dark" };
    themeBtn.addEventListener("click", function() {
      var cur = root.getAttribute("data-theme") || "auto";
      var next = order[(order.indexOf(cur) + 1) % order.length];
      root.setAttribute("data-theme", next);
      themeBtn.textContent = labels[next];
    });
  }
})();"""


def _require_mapping(obj: Any, name: str) -> Mapping[str, Any]:
    if not isinstance(obj, Mapping):
        raise ValueError(f"{name} must be a mapping/object")
    return obj


def _require_str_list(obj: Any, name: str) -> List[str]:
    if not isinstance(obj, list):
        raise ValueError(f"{name} must be a list of strings")
    out: List[str] = []
    for item in obj:
        if not isinstance(item, str):
            raise ValueError(f"{name} entries must be strings, got {type(item).__name__}")
        out.append(item)
    return out


def _fmt_gp_quantile_label(q: float) -> str:
    if q >= 0.9999:
        return "q99.99+"
    pct = q * 100.0
    if abs(pct - round(pct)) <= 1e-6:
        return f"q{int(round(pct))}"
    return f"q{pct:.1f}"


def _fmt_alpha_html(val: float, decimals: int) -> str:
    """Format conformal alpha in HTML without collapsing tiny positive values to 0.00/0.000."""
    if round(val, decimals) == 0.0:
        return f"{val:.2g}"
    return f"{val:.{decimals}f}"


def _require_enum_str(val: Any, allowed: frozenset[str], name: str) -> str:
    s = _as_nonempty_str(val, name)
    if s not in allowed:
        raise ValueError(f"{name} invalid: {s!r}; expected one of {sorted(allowed)}")
    return s


def render_triage_card_html(
    report: Mapping[str, Any],
    *,
    title: Optional[str] = None,
) -> str:
    """Render a self-contained, XSS-safe, light/dark-readable HTML diagnostic card.

    Validates report schema and scalar types strictly at the renderer boundary,
    uses zero external CDN links, embeds zero dynamic data inside ``<script>``,
    escapes every dynamic interpolation with ``html.escape(..., quote=True)``,
    and enforces fail-closed ``assert_zero_id_payload`` verification on input and output.
    """
    rep = _require_mapping(report, "report")
    assert_zero_id_payload(rep)
    _check_report_display_ids_strict(rep)
    if rep.get("schema") != TRIAGE_CARD_SCHEMA:
        raise ValueError(
            f"Unsupported report schema {rep.get('schema')!r}; expected {TRIAGE_CARD_SCHEMA!r}"
        )

    raw_title = (
        _sanitize_display_text(_as_nonempty_str(title, "title"), id_context=True)
        if title is not None
        else _sanitize_display_text(
            _as_nonempty_str(rep.get("bundle_label", "Tabular Triage Diagnostic Card"), "report.bundle_label"),
            id_context=True,
        )
    )
    summary = _require_mapping(rep.get("summary"), "report.summary")
    targets_raw = _require_mapping(rep.get("targets"), "report.targets")
    if not targets_raw:
        raise ValueError("report.targets must be a non-empty mapping")
    audit = _require_mapping(rep.get("guardrails_audit"), "report.guardrails_audit")
    panel_ctx = _require_mapping(rep.get("panel_context", {}), "report.panel_context")
    records_raw = rep.get("records")
    if not isinstance(records_raw, list) or not records_raw:
        raise ValueError("report.records must be a non-empty list")

    # Validate target-level prior provenance and cross-check against summary banner fields
    target_prior_meta: Dict[str, Tuple[str, bool, bool]] = {}
    for t_key, t_raw in targets_raw.items():
        t_key_str = _as_nonempty_str(t_key, "report.targets key")
        t_obj = _require_mapping(t_raw, f"report.targets[{t_key_str!r}]")
        t_id = _as_nonempty_str(t_obj.get("target_id"), f"report.targets[{t_key_str!r}].target_id")
        if t_id != t_key_str:
            raise ValueError(f"report.targets[{t_key_str!r}].target_id ({t_id!r}) disagrees with key")
        t_in_st = _require_enum_str(
            t_obj.get("prior_calibration_status"),
            frozenset(VALID_PRIOR_CALIBRATION_STATUSES),
            f"report.targets[{t_key_str!r}].prior_calibration_status",
        )
        t_shift = _as_strict_bool(
            t_obj.get("prior_odds_shift_applied"),
            f"report.targets[{t_key_str!r}].prior_odds_shift_applied",
        )
        t_recal = _as_strict_bool(
            t_obj.get("point_score_prior_recalibrated"),
            f"report.targets[{t_key_str!r}].point_score_prior_recalibrated",
        )
        if t_shift and t_in_st != "balanced_50_50_raw":
            raise ValueError(
                f"report.targets[{t_key_str!r}]: prior_odds_shift_applied=True requires prior_calibration_status=='balanced_50_50_raw'"
            )
        expected_t_recal = True if t_shift else (t_in_st == "prior_recalibrated_native")
        if t_recal != expected_t_recal:
            raise ValueError(
                f"report.targets[{t_key_str!r}]: point_score_prior_recalibrated={t_recal} contradicts "
                f"prior_calibration_status={t_in_st!r} and prior_odds_shift_applied={t_shift}"
            )
        target_prior_meta[t_key_str] = (t_in_st, t_shift, t_recal)

    # Header metadata chips
    ctx_chips: List[str] = []
    for k, label in (
        ("organism", "Organism"),
        ("assay_panel", "Panel"),
        ("model_version", "Model"),
    ):
        if k in panel_ctx and panel_ctx[k] is not None:
            ctx_val = _as_nonempty_str(panel_ctx[k], f"report.panel_context.{k}")
            ctx_chips.append(
                f'<span class="tc-meta-chip"><strong>{_esc(label)}:</strong> {_esc(ctx_val)}</span>'
            )

    # Prior calibration banner (explicit fields + strict cross-check against report.targets)
    all_prior_ok = _as_strict_bool(
        summary.get("all_targets_prior_recalibrated"),
        "report.summary.all_targets_prior_recalibrated",
    )
    unrecal_ids = _require_str_list(
        summary.get("unrecalibrated_target_ids"),
        "report.summary.unrecalibrated_target_ids",
    )
    expected_unrecal_ids = sorted(tid for tid, (_, _, recal) in target_prior_meta.items() if not recal)
    if sorted(unrecal_ids) != expected_unrecal_ids or len(unrecal_ids) != len(expected_unrecal_ids):
        raise ValueError(
            f"report.summary.unrecalibrated_target_ids ({unrecal_ids!r}) disagrees with report.targets ({expected_unrecal_ids!r})"
        )
    if all_prior_ok != (len(expected_unrecal_ids) == 0):
        raise ValueError(
            "report.summary: all_targets_prior_recalibrated disagrees with unrecalibrated_target_ids"
        )
    if all_prior_ok:
        prior_banner = (
            '<div class="tc-banner tc-banner-ok" role="status">'
            '<strong>Prior Calibration Verified:</strong> All evaluated targets use native-prevalence '
            'recalibrated probabilities (unweighted or frozen prior-odds shifted). Thresholded risk '
            'badges reflect frozen native-prior calibration.'
            "</div>"
        )
    else:
        ids_str = ", ".join(_esc(x) for x in unrecal_ids)
        prior_banner = (
            '<div class="tc-banner tc-banner-warn" role="alert">'
            '<strong>Prior-Calibration Warning:</strong> One or more targets '
            f"(<code>{ids_str}</code>) supply uncalibrated or 50/50 class-balanced raw scores "
            "without native-prevalence prior recalibration. Thresholded point-call badges on those "
            "targets are flagged and must not be interpreted as native-prevalence posterior risk."
            "</div>"
        )

    # Strictly validated summary KPI counts & conformal zero-empty invariant
    n_auto_r = _as_strict_int(summary.get("n_auto_call_r"), "report.summary.n_auto_call_r", lo=0)
    n_auto_s = _as_strict_int(summary.get("n_auto_call_s"), "report.summary.n_auto_call_s", lo=0)
    cnt_auto = n_auto_r + n_auto_s
    cnt_defer = _as_strict_int(summary.get("n_defer_to_lab"), "report.summary.n_defer_to_lab", lo=0)
    cnt_s0 = _as_strict_int(summary.get("n_catalog_blind_s0"), "report.summary.n_catalog_blind_s0", lo=0)
    cnt_ood = (
        _as_strict_int(summary.get("n_gp_out_of_domain"), "report.summary.n_gp_out_of_domain", lo=0)
        + _as_strict_int(summary.get("n_gp_borderline"), "report.summary.n_gp_borderline", lo=0)
    )
    cnt_gray = _as_strict_int(summary.get("n_mic_gray_zone_pm1p5"), "report.summary.n_mic_gray_zone_pm1p5", lo=0)
    n_empty_sum = _as_strict_int(summary.get("n_conformal_empty"), "report.summary.n_conformal_empty", lo=0)
    if n_empty_sum != 0:
        raise ValueError(f"report.summary.n_conformal_empty must be 0, got {n_empty_sum}")
    empty_rate_sum = _as_finite_float(summary.get("conformal_empty_rate"), "report.summary.conformal_empty_rate", lo=0.0, hi=1.0)
    if empty_rate_sum != 0.0:
        raise ValueError(f"report.summary.conformal_empty_rate must be 0.0, got {empty_rate_sum}")

    # Per-record target cards (validating every record & prediction field)
    record_sections: List[str] = []
    cnt_all = 0
    cnt_warn = 0

    for r_idx, rec_raw in enumerate(records_raw):
        rec = _require_mapping(rec_raw, f"report.records[{r_idx}]")
        rec_label_str = _as_nonempty_str(rec.get("record_label"), f"report.records[{r_idx}].record_label")
        rec_label = _esc(rec_label_str)
        rsum = _require_mapping(rec.get("summary"), f"report.records[{r_idx}].summary")
        r_n_targets = _as_strict_int(rsum.get("n_targets"), f"report.records[{r_idx}].summary.n_targets", lo=0)
        r_n_auto_r = _as_strict_int(rsum.get("n_auto_call_r"), f"report.records[{r_idx}].summary.n_auto_call_r", lo=0)
        r_n_auto_s = _as_strict_int(rsum.get("n_auto_call_s"), f"report.records[{r_idx}].summary.n_auto_call_s", lo=0)
        r_n_defer = _as_strict_int(rsum.get("n_defer_to_lab"), f"report.records[{r_idx}].summary.n_defer_to_lab", lo=0)

        preds_list = rec.get("predictions")
        if not isinstance(preds_list, list) or not preds_list:
            raise ValueError(f"report.records[{r_idx}].predictions must be a non-empty list")

        cards_html: List[str] = []
        for p_idx, pred_raw in enumerate(preds_list):
            pctx = f"report.records[{r_idx}].predictions[{p_idx}]"
            pred = _require_mapping(pred_raw, pctx)
            cnt_all += 1

            target_id_str = _as_nonempty_str(pred.get("target_id"), f"{pctx}.target_id")
            target_name_str = _as_nonempty_str(pred.get("target_name"), f"{pctx}.target_name")
            species_str = _as_nonempty_str(pred.get("species"), f"{pctx}.species")
            decision = _require_enum_str(pred.get("triage_decision"), _VALID_TRIAGE_DECISIONS, f"{pctx}.triage_decision")
            dec_label, dec_cls = _decision_badge_meta(decision)
            risk_tier = _require_enum_str(pred.get("locked_risk_tier"), _VALID_LOCKED_RISK_TIERS, f"{pctx}.locked_risk_tier")
            defer_reasons = [
                _require_enum_str(x, _VALID_DEFERRAL_REASONS, f"{pctx}.deferral_reasons[]")
                for x in _require_str_list(pred.get("deferral_reasons"), f"{pctx}.deferral_reasons")
            ]
            warn_flags = [
                _require_enum_str(x, _VALID_WARNING_FLAGS, f"{pctx}.warning_flags[]")
                for x in _require_str_list(pred.get("warning_flags"), f"{pctx}.warning_flags")
            ]
            if warn_flags:
                cnt_warn += 1

            probs = _require_mapping(pred.get("probabilities"), f"{pctx}.probabilities")
            prior = _require_mapping(pred.get("prior_calibration"), f"{pctx}.prior_calibration")
            conf = _require_mapping(pred.get("conformal"), f"{pctx}.conformal")
            cat = _require_mapping(pred.get("catalog_stratum"), f"{pctx}.catalog_stratum")
            gp = _require_mapping(pred.get("gp_applicability"), f"{pctx}.gp_applicability")
            mic_raw = pred.get("quantitative_mic")
            mic = None if mic_raw is None else _require_mapping(mic_raw, f"{pctx}.quantitative_mic")
            comb = _require_mapping(pred.get("combiner_provenance"), f"{pctx}.combiner_provenance")

            p_point_f = _as_finite_float(probs.get("p_point"), f"{pctx}.probabilities.p_point", lo=0.0, hi=1.0)
            p_conf_f = _as_finite_float(probs.get("p_conformal_platt"), f"{pctx}.probabilities.p_conformal_platt", lo=0.0, hi=1.0)
            eff_thr_f = _as_finite_float(probs.get("effective_threshold"), f"{pctx}.probabilities.effective_threshold", lo=0.0, hi=1.0)
            locked_call_str = _require_enum_str(probs.get("locked_payoff_call"), frozenset({"R", "S"}), f"{pctx}.probabilities.locked_payoff_call")
            rule_type_str = _require_enum_str(probs.get("decision_rule_type"), frozenset({"payoff_matrix", "threshold"}), f"{pctx}.probabilities.decision_rule_type")
            cost_ratio_str = _as_nonempty_str(probs.get("locked_cost_ratio"), f"{pctx}.probabilities.locked_cost_ratio")
            if not _SAFE_COST_RATIO_RE.match(cost_ratio_str):
                raise ValueError(f"{pctx}.probabilities.locked_cost_ratio has invalid format: {cost_ratio_str!r}")

            prior_recal_b = _as_strict_bool(prior.get("point_score_prior_recalibrated"), f"{pctx}.prior_calibration.point_score_prior_recalibrated")
            prior_shift_b = _as_strict_bool(prior.get("prior_odds_shift_applied"), f"{pctx}.prior_calibration.prior_odds_shift_applied")
            prior_in_st = _require_enum_str(prior.get("input_status"), frozenset(VALID_PRIOR_CALIBRATION_STATUSES), f"{pctx}.prior_calibration.input_status")
            prior_badge_st = _require_enum_str(prior.get("threshold_risk_badge_status"), _VALID_PRIOR_BADGE_STATUSES, f"{pctx}.prior_calibration.threshold_risk_badge_status")
            if target_id_str not in target_prior_meta:
                raise ValueError(f"{pctx}.target_id {target_id_str!r} is missing from report.targets")
            exp_in_st, exp_shift_b, exp_recal_b = target_prior_meta[target_id_str]
            if prior_in_st != exp_in_st or prior_shift_b != exp_shift_b or prior_recal_b != exp_recal_b:
                raise ValueError(
                    f"{pctx}.prior_calibration disagrees with report.targets[{target_id_str!r}]"
                )
            exp_badge_st = (
                "CALIBRATED_NATIVE_PRIOR"
                if prior_recal_b
                else ("WARNING_UNRECALIBRATED_PRIOR" if prior_in_st == "balanced_50_50_raw" else "WARNING_UNVERIFIED_PRIOR")
            )
            if prior_badge_st != exp_badge_st:
                raise ValueError(
                    f"{pctx}.prior_calibration.threshold_risk_badge_status ({prior_badge_st!r}) "
                    f"disagrees with expected {exp_badge_st!r}"
                )
            if ("prior_not_native_recalibrated" in warn_flags) != (not prior_recal_b):
                raise ValueError(
                    f"{pctx}.warning_flags prior_not_native_recalibrated disagrees with point_score_prior_recalibrated={prior_recal_b}"
                )

            conf_pol_str = _require_enum_str(conf.get("policy"), frozenset({CONFORMAL_POLICY_CANONICAL}), f"{pctx}.conformal.policy")
            conf_pre_str = _require_enum_str(
                conf.get("preset"),
                frozenset(TRIAGE_CONFORMAL_PRESETS.keys()) | frozenset({"custom"}),
                f"{pctx}.conformal.preset",
            )
            conf_set_disp = _require_enum_str(conf.get("conformal_set_display"), _VALID_CONFORMAL_SET_DISPLAYS, f"{pctx}.conformal.conformal_set_display")
            expected_set = {"{R}": ["R"], "{S}": ["S"], "{R, S}": ["R", "S"]}[conf_set_disp]
            conf_set_raw = _require_str_list(conf.get("conformal_set"), f"{pctx}.conformal.conformal_set")
            if conf_set_raw != expected_set:
                raise ValueError(
                    f"{pctx}.conformal.conformal_set ({conf_set_raw!r}) disagrees with conformal_set_display ({conf_set_disp!r})"
                )
            if not _as_strict_bool(conf.get("empty_set_guaranteed_zero"), f"{pctx}.conformal.empty_set_guaranteed_zero"):
                raise ValueError(f"{pctx}.conformal.empty_set_guaranteed_zero must be True")
            if not _as_strict_bool(conf.get("ys_stratified_mondrian_blocked"), f"{pctx}.conformal.ys_stratified_mondrian_blocked"):
                raise ValueError(f"{pctx}.conformal.ys_stratified_mondrian_blocked must be True")
            if _as_strict_bool(conf.get("oracle_prevalence_used"), f"{pctx}.conformal.oracle_prevalence_used"):
                raise ValueError(f"{pctx}.conformal.oracle_prevalence_used must be False")
            alpha_r_f = _as_finite_float(conf.get("alpha_r"), f"{pctx}.conformal.alpha_r", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
            alpha_s_f = _as_finite_float(conf.get("alpha_s"), f"{pctx}.conformal.alpha_s", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
            q_r_val = None if conf.get("q_r") is None else _as_finite_float(conf["q_r"], f"{pctx}.conformal.q_r", lo=0.0, hi=1.0)
            q_s_val = None if conf.get("q_s") is None else _as_finite_float(conf["q_s"], f"{pctx}.conformal.q_s", lo=0.0, hi=1.0)
            platt_a = None if conf.get("platt_slope") is None else _as_finite_float(conf["platt_slope"], f"{pctx}.conformal.platt_slope", lo=0.0)
            platt_b = None if conf.get("platt_intercept") is None else _as_finite_float(conf["platt_intercept"], f"{pctx}.conformal.platt_intercept")
            if (platt_a is None) != (platt_b is None):
                raise ValueError(f"{pctx}.conformal: platt_slope and platt_intercept must both be present or both null")
            conf_fp_str = "none" if conf.get("conformal_fingerprint") is None else _as_nonempty_str(conf["conformal_fingerprint"], f"{pctx}.conformal.conformal_fingerprint")

            cat_stratum_i = _as_strict_int(cat.get("stratum"), f"{pctx}.catalog_stratum.stratum", lo=0, hi=1)
            cat_markers_list = _require_str_list(cat.get("markers", []), f"{pctx}.catalog_stratum.markers")

            gp_tier = _require_enum_str(gp.get("tier"), _VALID_GP_TIERS, f"{pctx}.gp_applicability.tier")
            gp_status_str = _require_enum_str(gp.get("status"), _VALID_GP_STATUSES, f"{pctx}.gp_applicability.status")
            if _as_strict_bool(gp.get("conformal_rescaling_allowed"), f"{pctx}.gp_applicability.conformal_rescaling_allowed"):
                raise ValueError(f"{pctx}.gp_applicability.conformal_rescaling_allowed must be False")
            gp_sig_f = None if gp.get("sigma_gp") is None else _as_finite_float(gp["sigma_gp"], f"{pctx}.gp_applicability.sigma_gp", lo=0.0)
            gp_b_f = None if gp.get("borderline_threshold") is None else _as_finite_float(gp["borderline_threshold"], f"{pctx}.gp_applicability.borderline_threshold", lo=0.0)
            gp_o_f = None if gp.get("ood_threshold") is None else _as_finite_float(gp["ood_threshold"], f"{pctx}.gp_applicability.ood_threshold", lo=0.0)
            if gp_b_f is not None and gp_o_f is not None and gp_o_f < gp_b_f:
                raise ValueError(f"{pctx}.gp_applicability: ood_threshold ({gp_o_f}) < borderline_threshold ({gp_b_f})")
            gp_bq_f = None if gp.get("borderline_quantile") is None else _as_finite_float(gp["borderline_quantile"], f"{pctx}.gp_applicability.borderline_quantile", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
            gp_oq_f = None if gp.get("ood_quantile") is None else _as_finite_float(gp["ood_quantile"], f"{pctx}.gp_applicability.ood_quantile", lo=0.0, hi=1.0, lo_inclusive=False, hi_inclusive=False)
            gp_fp_str = "none" if gp.get("uq_fingerprint") is None else _as_nonempty_str(gp["uq_fingerprint"], f"{pctx}.gp_applicability.uq_fingerprint")

            comb_method_str = _require_enum_str(
                comb.get("method"),
                frozenset(("identity",) + pcomb.VALID_POOLING_METHODS),
                f"{pctx}.combiner_provenance.method",
            )
            comb_n_sel = _as_strict_int(comb.get("n_selected_views"), f"{pctx}.combiner_provenance.n_selected_views", lo=1)
            comb_n_in = _as_strict_int(comb.get("n_input_views"), f"{pctx}.combiner_provenance.n_input_views", lo=1)
            zc = _require_mapping(comb.get("zero_clone_status"), f"{pctx}.combiner_provenance.zero_clone_status")
            zc_drop_clone = _as_strict_int(zc.get("n_dropped_clone", 0), f"{pctx}.zero_clone_status.n_dropped_clone", lo=0)
            zc_drop_quota = _as_strict_int(zc.get("n_dropped_quota", 0), f"{pctx}.zero_clone_status.n_dropped_quota", lo=0)
            zc_status_str = _require_enum_str(zc.get("status"), _VALID_TARGET_ZC_STATUSES, f"{pctx}.zero_clone_status.status")
            zc_fp_str = "none" if zc.get("combiner_fingerprint") is None else _as_nonempty_str(zc["combiner_fingerprint"], f"{pctx}.zero_clone_status.combiner_fingerprint")

            # Verify final displayed fingerprint substrings never leak a portal ID after truncation
            conf_fp_disp = conf_fp_str[:12]
            zc_fp_disp = zc_fp_str[:12]
            gp_fp_disp = gp_fp_str[:12]
            for fp_disp in (conf_fp_disp, zc_fp_disp, gp_fp_disp):
                fp_hits = find_forbidden_ids(fp_disp, field_name="sample_id")
                if fp_hits:
                    raise ZeroIdViolationError(fp_hits)

            # Quantitative MIC Student-t4 block
            in_gz_b = False
            if mic is not None:
                mic_mu_f = _as_finite_float(mic.get("mu_latent_log2"), f"{pctx}.quantitative_mic.mu_latent_log2", lo=MIN_MU_LATENT, hi=MAX_MU_LATENT)
                mic_bp_f = _as_finite_float(mic.get("breakpoint_boundary_log2"), f"{pctx}.quantitative_mic.breakpoint_boundary_log2")
                mic_p_r_f = _as_finite_float(mic.get("p_resistant_student_t4"), f"{pctx}.quantitative_mic.p_resistant_student_t4", lo=0.0, hi=1.0)
                mic_dist_f = _as_finite_float(mic.get("signed_distance_dilutions"), f"{pctx}.quantitative_mic.signed_distance_dilutions")
                in_fl_b = _as_strict_bool(mic.get("in_immediate_flanking_pm0p5"), f"{pctx}.quantitative_mic.in_immediate_flanking_pm0p5")
                in_gz_b = _as_strict_bool(mic.get("in_breakpoint_gray_zone_pm1p5"), f"{pctx}.quantitative_mic.in_breakpoint_gray_zone_pm1p5")
                mic_conc_disp = _as_nonempty_str(mic.get("predicted_concentration_display"), f"{pctx}.quantitative_mic.predicted_concentration_display")
                if not _SAFE_CONC_DISPLAY_RE.match(mic_conc_disp):
                    raise ValueError(f"{pctx}.quantitative_mic.predicted_concentration_display invalid format: {mic_conc_disp!r}")
                mic_unit_str = _as_nonempty_str(mic.get("unit"), f"{pctx}.quantitative_mic.unit")
                mic_iv_disp = _require_str_list(mic.get("concentration_interval_pm1_display"), f"{pctx}.quantitative_mic.concentration_interval_pm1_display")
                if len(mic_iv_disp) != 2 or any(not _SAFE_CONC_DISPLAY_RE.match(x) for x in mic_iv_disp):
                    raise ValueError(f"{pctx}.quantitative_mic.concentration_interval_pm1_display must contain 2 valid concentration strings")

                gz_badges = []
                if in_fl_b:
                    gz_badges.append('<span class="tc-pill tc-pill-danger">Flanking &plusmn;0.5</span>')
                elif in_gz_b:
                    gz_badges.append('<span class="tc-pill tc-pill-warn">Gray Zone &plusmn;1.5</span>')
                else:
                    gz_badges.append('<span class="tc-pill tc-pill-ok">Outside Gray Zone</span>')
                mic_html = (
                    f'<div class="tc-mono-line"><strong>{_esc(mic_conc_disp)}</strong> '
                    f'{_esc(mic_unit_str)} '
                    f'<span class="tc-muted">[{_esc(mic_iv_disp[0])}&ndash;'
                    f'{_esc(mic_iv_disp[1])}]</span></div>'
                    f'<div class="tc-mono-line">t<sub>4</sub> P(R|x) = <strong>{_esc(f"{mic_p_r_f * 100.0:.1f}%") }</strong> '
                    f'&middot; &Delta;={_esc(f"{mic_dist_f:+.2f}")} dil</div>'
                    f'{_render_mic_ruler_svg(mic_mu_f, mic_bp_f, in_gz_b)}'
                    f'<div class="tc-pill-row">{"".join(gz_badges)}</div>'
                )
            else:
                mic_html = (
                    '<span class="tc-pill tc-pill-muted">Not Supplied</span>'
                    '<div class="tc-sub-note">Optional quantitative MIC readout omitted</div>'
                )

            # Safe enum data-* attributes for static interactive filters
            data_dec = _esc(decision)
            data_stratum = "1" if cat_stratum_i == 1 else "0"
            data_gp = _esc(gp_tier)
            data_gray = "1" if in_gz_b else "0"
            data_warn = "1" if warn_flags else "0"

            # Prior badge per target
            if prior_recal_b:
                p_pill = '<span class="tc-pill tc-pill-ok">Native Prior</span>'
            elif prior_in_st == "balanced_50_50_raw":
                p_pill = '<span class="tc-pill tc-pill-warn">Raw 50/50 Prior</span>'
            else:
                p_pill = '<span class="tc-pill tc-pill-warn">Unverified Prior</span>'

            # Catalog stratum block
            if cat_stratum_i == 1:
                cat_pill = '<span class="tc-pill tc-pill-ok">S=1 Marker-Supported</span>'
                markers_html = (
                    '<div class="tc-marker-list">'
                    + "".join(f'<span class="tc-code-chip">{_esc(m)}</span>' for m in cat_markers_list)
                    + "</div>"
                    if cat_markers_list
                    else '<div class="tc-sub-note">Known resistance determinant detected</div>'
                )
            else:
                cat_pill = '<span class="tc-pill tc-pill-danger">S=0 Catalog-Blind</span>'
                markers_html = (
                    '<div class="tc-warn-note">Elevated uncertainty: no catalog marker detected; '
                    "novel mechanisms are not excluded.</div>"
                )

            # GP applicability block
            gp_label, gp_cls = _gp_badge_meta(gp_tier)
            if gp_sig_f is not None and gp_b_f is not None and gp_o_f is not None:
                if gp_bq_f is not None and gp_oq_f is not None:
                    b_lbl = _fmt_gp_quantile_label(gp_bq_f)
                    o_lbl = _fmt_gp_quantile_label(gp_oq_f)
                else:
                    b_lbl, o_lbl = "bdl", "ood"
                gp_detail = (
                    f'<div class="tc-mono-line">&sigma;<sub>GP</sub> = <strong>{_esc(_fmt_safe_html_num(gp_sig_f, 3))}</strong></div>'
                    f'{_render_gp_gauge_svg(gp_sig_f, gp_b_f, gp_o_f, gp_tier)}'
                    f'<div class="tc-sub-note">{_esc(b_lbl)}={_esc(_fmt_safe_html_num(gp_b_f, 3))} &middot; {_esc(o_lbl)}={_esc(_fmt_safe_html_num(gp_o_f, 3))}</div>'
                )
            else:
                gp_detail = f'<div class="tc-sub-note">{_esc(gp_status_str.replace("_", " "))}</div>'

            # Active deferral / warning chips
            flag_chips: List[str] = []
            for dr in defer_reasons:
                flag_chips.append(f'<span class="tc-flag tc-flag-defer">Defer: {_esc(dr)}</span>')
            for wf in warn_flags:
                flag_chips.append(f'<span class="tc-flag tc-flag-warn">Flag: {_esc(wf)}</span>')
            flags_row = f'<div class="tc-flags-row">{"".join(flag_chips)}</div>' if flag_chips else ""

            # Probability fill bar
            p_pct = max(0.0, min(100.0, p_point_f * 100.0))
            thr_pct = max(0.0, min(100.0, eff_thr_f * 100.0))

            # Technical details inspector
            q_r_str = "inf" if q_r_val is None else f"{q_r_val:.4f}"
            q_s_str = "inf" if q_s_val is None else f"{q_s_val:.4f}"
            platt_str = (
                f"a={_fmt_safe_html_num(platt_a, 4)}, b={_fmt_safe_html_num(platt_b, 4)}"
                if platt_a is not None and platt_b is not None
                else "disabled"
            )
            details_html = (
                '<details class="tc-details">'
                "<summary>Technical Calibration &amp; Provenance</summary>"
                '<div class="tc-details-grid">'
                f'<div><span class="tc-k">Conformal Policy</span><span class="tc-v">{_esc(conf_pol_str)} ({_esc(conf_pre_str)}: &alpha;<sub>R</sub>={_esc(_fmt_alpha_html(alpha_r_f, 3))}, &alpha;<sub>S</sub>={_esc(_fmt_alpha_html(alpha_s_f, 3))})</span></div>'
                f'<div><span class="tc-k">Mondrian Quantiles</span><span class="tc-v">q<sub>R</sub>={_esc(q_r_str)}, q<sub>S</sub>={_esc(q_s_str)} (Platt: {_esc(platt_str)})</span></div>'
                f'<div><span class="tc-k">Combiner &amp; Zero-Clone</span><span class="tc-v">{_esc(comb_method_str)} &middot; {_esc(comb_n_sel)}/{_esc(comb_n_in)} views &middot; dropped clones={_esc(zc_drop_clone)}, quota={_esc(zc_drop_quota)} ({_esc(zc_status_str)})</span></div>'
                f'<div><span class="tc-k">Decision Cutoff</span><span class="tc-v">{_esc(rule_type_str)} (call={_esc(locked_call_str)}, t*={_esc(f"{eff_thr_f:.4f}")}, cost={_esc(cost_ratio_str)})</span></div>'
                f'<div><span class="tc-k">Prior Status</span><span class="tc-v">{_esc(prior_in_st)} &middot; shift_applied={_esc(str(prior_shift_b).lower())} &middot; badge={_esc(prior_badge_st)}</span></div>'
                f'<div><span class="tc-k">Fingerprints</span><span class="tc-v tc-mono">conf={_esc(conf_fp_disp)} &middot; comb={_esc(zc_fp_disp)} &middot; gp={_esc(gp_fp_disp)}</span></div>'
                "</div>"
                "</details>"
            )

            cards_html.append(
                f'<article class="tc-target-card" data-decision="{data_dec}" data-stratum="{data_stratum}" '
                f'data-gp="{data_gp}" data-grayzone="{data_gray}" data-has-warning="{data_warn}">'
                '<div class="tc-card-top">'
                '<div class="tc-target-ident">'
                f'<span class="tc-target-name">{_esc(target_name_str)}</span>'
                f'<code class="tc-tid-chip">{_esc(target_id_str)}</code>'
                f'<span class="tc-species-tag">{_esc(species_str)}</span>'
                f"{p_pill}"
                "</div>"
                '<div class="tc-decision-wrap">'
                f'<span class="tc-badge {dec_cls}">{_esc(dec_label)}</span>'
                f'<span class="tc-tier-tag">{_esc(risk_tier)}</span>'
                "</div>"
                "</div>"
                '<div class="tc-cols">'
                # Col 1: Conformal & Probability
                '<div class="tc-col">'
                '<div class="tc-col-hdr">Conformal &amp; Risk Score</div>'
                f'<div class="tc-mono-line">Set: <strong>{_esc(conf_set_disp)}</strong> &middot; Payoff: <strong>{_esc(locked_call_str)}</strong></div>'
                f'<div class="tc-mono-line">p<sub>point</sub> = <strong>{_esc(f"{p_point_f * 100.0:.1f}%")}</strong> &middot; p<sub>Platt</sub> = {_esc(f"{p_conf_f * 100.0:.1f}%")}</div>'
                '<div class="tc-prob-bar" aria-hidden="true">'
                f'<div class="tc-prob-fill" style="width:{p_pct:.1f}%"></div>'
                f'<div class="tc-prob-thr" style="left:{thr_pct:.1f}%"></div>'
                "</div>"
                f'<div class="tc-sub-note">t*={_esc(f"{eff_thr_f:.3f}")} &middot; &alpha;=({_esc(_fmt_alpha_html(alpha_r_f, 2))}, {_esc(_fmt_alpha_html(alpha_s_f, 2))})</div>'
                "</div>"
                # Col 2: Catalog-Marker Stratum
                '<div class="tc-col">'
                '<div class="tc-col-hdr">Catalog-Marker Stratum</div>'
                f"{cat_pill}"
                f"{markers_html}"
                "</div>"
                # Col 3: GP Applicability Domain
                '<div class="tc-col">'
                '<div class="tc-col-hdr">Applicability Domain (<span class="tc-sym">&sigma;<sub>GP</sub></span>)</div>'
                f'<span class="tc-pill {gp_cls}">{_esc(gp_label)}</span>'
                f"{gp_detail}"
                "</div>"
                # Col 4: Quantitative Concentration
                '<div class="tc-col">'
                '<div class="tc-col-hdr">Quantitative MIC (<span class="tc-sym">Student-t<sub>4</sub></span>)</div>'
                f"{mic_html}"
                "</div>"
                "</div>"
                f"{flags_row}"
                f"{details_html}"
                "</article>"
            )

        record_sections.append(
            '<section class="tc-record-section">'
            '<div class="tc-record-hdr">'
            f'<h2 class="tc-record-title">Record: <code>{rec_label}</code></h2>'
            '<div class="tc-record-counts">'
            f'<span>{_esc(r_n_targets)} targets</span> &middot; '
            f'<span>{_esc(r_n_auto_r)} Auto-R</span> &middot; '
            f'<span>{_esc(r_n_auto_s)} Auto-S</span> &middot; '
            f'<span>{_esc(r_n_defer)} Defer</span>'
            "</div>"
            "</div>"
            f'<div class="tc-cards-stack">{"".join(cards_html)}</div>'
            "</section>"
        )

    # Guardrails Audit Strip (strictly validated)
    zc_a = _require_mapping(audit.get("zero_clone_deduplication"), "report.guardrails_audit.zero_clone_deduplication")
    st_a = _require_mapping(audit.get("streaming_invariance"), "report.guardrails_audit.streaming_invariance")
    cg_a = _require_mapping(audit.get("conformal_guard"), "report.guardrails_audit.conformal_guard")
    gp_a = _require_mapping(audit.get("gp_applicability_guard"), "report.guardrails_audit.gp_applicability_guard")
    zh_a = _require_mapping(audit.get("zero_id_hygiene"), "report.guardrails_audit.zero_id_hygiene")

    zc_a_status = _require_enum_str(zc_a.get("status"), _VALID_PANEL_ZC_STATUSES, "guardrails_audit.zero_clone_deduplication.status")
    zc_a_clones = _as_strict_int(zc_a.get("total_clones_dropped"), "guardrails_audit.zero_clone_deduplication.total_clones_dropped", lo=0)
    zc_a_quota = _as_strict_int(zc_a.get("total_quota_dropped"), "guardrails_audit.zero_clone_deduplication.total_quota_dropped", lo=0)

    st_a_status = _require_enum_str(st_a.get("status"), _VALID_STREAMING_STATUSES, "guardrails_audit.streaming_invariance.status")
    st_a_exec = _require_enum_str(st_a.get("execution_mode"), frozenset({"strict_streaming_batch_size_1"}), "guardrails_audit.streaming_invariance.execution_mode")
    _ = st_a_exec
    st_a_method = _require_enum_str(
        st_a.get("verification_method"),
        frozenset({"isolated_single_record_replay", "disabled"}),
        "guardrails_audit.streaming_invariance.verification_method",
    )
    st_a_scope = _require_enum_str(st_a.get("verification_scope"), _VALID_STREAMING_SCOPES, "guardrails_audit.streaming_invariance.verification_scope")
    st_a_ntot = _as_strict_int(st_a.get("n_records_total"), "streaming_invariance.n_records_total", lo=1)
    st_a_nchk = _as_strict_int(st_a.get("n_records_checked"), "streaming_invariance.n_records_checked", lo=0)
    if st_a_ntot != len(records_raw):
        raise ValueError(
            f"guardrails_audit.streaming_invariance.n_records_total ({st_a_ntot}) != len(records) ({len(records_raw)})"
        )
    for dk in ("max_abs_prob_diff", "max_abs_sigma_gp_diff", "max_abs_mic_prob_diff", "n_discrete_diffs"):
        if dk not in st_a:
            raise ValueError(f"guardrails_audit.streaming_invariance missing required key {dk!r}")
    st_a_pdiff = None if st_a["max_abs_prob_diff"] is None else _as_finite_float(st_a["max_abs_prob_diff"], "streaming_invariance.max_abs_prob_diff", lo=0.0)
    st_a_sdiff = None if st_a["max_abs_sigma_gp_diff"] is None else _as_finite_float(st_a["max_abs_sigma_gp_diff"], "streaming_invariance.max_abs_sigma_gp_diff", lo=0.0)
    st_a_mdiff = None if st_a["max_abs_mic_prob_diff"] is None else _as_finite_float(st_a["max_abs_mic_prob_diff"], "streaming_invariance.max_abs_mic_prob_diff", lo=0.0)
    st_a_ddiffs = None if st_a["n_discrete_diffs"] is None else _as_strict_int(st_a["n_discrete_diffs"], "streaming_invariance.n_discrete_diffs", lo=0)
    if st_a_status == "VERIFIED_ZERO_DIFF":
        if st_a_method != "isolated_single_record_replay":
            raise ValueError(
                f"guardrails_audit.streaming_invariance: VERIFIED_ZERO_DIFF requires verification_method=='isolated_single_record_replay', got {st_a_method!r}"
            )
        if st_a_ntot == 1:
            exp_scope, exp_nchk = "synthetic_batch2_probe", 1
        elif st_a_ntot <= 32:
            exp_scope, exp_nchk = "exhaustive", st_a_ntot
        else:
            exp_scope = "sampled"
            step = (st_a_ntot - 1) / 31.0
            exp_nchk = len({int(round(i * step)) for i in range(32)})
        if st_a_scope != exp_scope or st_a_nchk != exp_nchk:
            raise ValueError(
                f"guardrails_audit.streaming_invariance: for n_records_total={st_a_ntot}, VERIFIED_ZERO_DIFF requires "
                f"verification_scope=={exp_scope!r} and n_records_checked=={exp_nchk} "
                f"(got scope={st_a_scope!r}, n_records_checked={st_a_nchk})"
            )
        if (
            st_a_pdiff != 0.0
            or st_a_sdiff != 0.0
            or st_a_mdiff != 0.0
            or st_a_ddiffs != 0
        ):
            raise ValueError(
                "guardrails_audit.streaming_invariance: VERIFIED_ZERO_DIFF requires exact zero numeric and discrete diffs"
            )
    else:
        if (
            st_a_method != "disabled"
            or st_a_scope != "disabled"
            or st_a_nchk != 0
            or any(x is not None for x in (st_a_pdiff, st_a_sdiff, st_a_mdiff, st_a_ddiffs))
        ):
            raise ValueError(
                "guardrails_audit.streaming_invariance: ENFORCED_UNVERIFIED_BY_CONFIG requires disabled method/scope, n_records_checked==0, and explicit null diffs"
            )

    eg_a = _require_mapping(audit.get("eval_guardrails_checks"), "guardrails_audit.eval_guardrails_checks")
    rcp = _require_mapping(eg_a.get("rust_censor_parity"), "eval_guardrails_checks.rust_censor_parity")
    rcp_st = _require_enum_str(rcp.get("status"), frozenset({"RUST_CENSOR_PARITY_PASS", "NOT_APPLICABLE"}), "rust_censor_parity.status")
    rcp_n = _as_strict_int(rcp.get("n_checks"), "rust_censor_parity.n_checks", lo=0)
    if (rcp_n > 0) != (rcp_st == "RUST_CENSOR_PARITY_PASS"):
        raise ValueError(f"rust_censor_parity inconsistent: status={rcp_st!r}, n_checks={rcp_n}")
    ddc = _require_mapping(eg_a.get("disjoint_discovery_confirmation"), "eval_guardrails_checks.disjoint_discovery_confirmation")
    ddc_st = _require_enum_str(ddc.get("status"), frozenset({"DISJOINT_PASS", "NOT_APPLICABLE"}), "disjoint_discovery_confirmation.status")
    if ddc_st == "DISJOINT_PASS":
        for k_disj in ("n_overlap", "n_discovery", "n_confirmation"):
            if k_disj not in ddc:
                raise ValueError(f"disjoint_discovery_confirmation missing required key {k_disj!r} for DISJOINT_PASS")
        if _as_strict_int(ddc["n_overlap"], "disjoint_discovery_confirmation.n_overlap", lo=0) != 0:
            raise ValueError("disjoint_discovery_confirmation.n_overlap must be 0 when DISJOINT_PASS")
        _as_strict_int(ddc["n_discovery"], "disjoint_discovery_confirmation.n_discovery", lo=1)
        _as_strict_int(ddc["n_confirmation"], "disjoint_discovery_confirmation.n_confirmation", lo=1)
    else:
        extra_na = sorted(k for k in ddc.keys() if k != "status")
        if extra_na:
            raise ValueError(
                f"disjoint_discovery_confirmation with status=='NOT_APPLICABLE' must not contain keys {extra_na}"
            )

    ri = _require_mapping(audit.get("runtime_isolation"), "guardrails_audit.runtime_isolation")
    if _as_strict_bool(ri.get("scipy_dependency_required"), "runtime_isolation.scipy_dependency_required"):
        raise ValueError("runtime_isolation.scipy_dependency_required must be False")
    if not _as_strict_bool(ri.get("triage_card_scipy_free"), "runtime_isolation.triage_card_scipy_free"):
        raise ValueError("runtime_isolation.triage_card_scipy_free must be True")

    cg_a_pol = _require_enum_str(cg_a.get("policy"), frozenset({CONFORMAL_POLICY_CANONICAL}), "guardrails_audit.conformal_guard.policy")
    cg_a_empty = _as_strict_int(cg_a.get("empty_sets_observed"), "guardrails_audit.conformal_guard.empty_sets_observed", lo=0)
    cg_a_rate = _as_finite_float(cg_a.get("empty_rate"), "guardrails_audit.conformal_guard.empty_rate", lo=0.0, hi=1.0)
    cg_a_ys = _as_strict_bool(cg_a.get("ys_stratified_mondrian_blocked"), "guardrails_audit.conformal_guard.ys_stratified_mondrian_blocked")
    cg_a_aci = _as_strict_bool(cg_a.get("online_aci_blocked"), "guardrails_audit.conformal_guard.online_aci_blocked")
    cg_a_ora = _as_strict_bool(cg_a.get("oracle_prevalence_blocked"), "guardrails_audit.conformal_guard.oracle_prevalence_blocked")
    if cg_a_empty != 0 or cg_a_rate != 0.0:
        raise ValueError(
            f"guardrails_audit.conformal_guard invariant breach: empty_sets_observed={cg_a_empty}, empty_rate={cg_a_rate}"
        )
    if not (cg_a_ys and cg_a_aci and cg_a_ora):
        raise ValueError(
            "guardrails_audit.conformal_guard requires ys_stratified_mondrian_blocked, "
            "online_aci_blocked, and oracle_prevalence_blocked all True"
        )

    gp_a_resc = _as_strict_bool(gp_a.get("conformal_rescaling_allowed"), "guardrails_audit.gp_applicability_guard.conformal_rescaling_allowed")
    if gp_a_resc:
        raise ValueError("guardrails_audit.gp_applicability_guard.conformal_rescaling_allowed must be False")
    gp_a_role = _require_enum_str(gp_a.get("uq_role"), frozenset({gp_uq.GP_UQ_ROLE}), "guardrails_audit.gp_applicability_guard.uq_role")
    _ = gp_a_role
    gp_a_ood = _as_strict_bool(gp_a.get("defer_on_ood"), "guardrails_audit.gp_applicability_guard.defer_on_ood")
    zh_a_status = _require_enum_str(zh_a.get("status"), frozenset({"STRICT_PASS"}), "guardrails_audit.zero_id_hygiene.status")

    if st_a_pdiff is not None:
        max_diff_val = max(st_a_pdiff, st_a_sdiff or 0.0, st_a_mdiff or 0.0)
        flips_val = 0 if st_a_ddiffs is None else st_a_ddiffs
        stream_detail = (
            f'{_esc(st_a_status)} ({_esc(st_a_scope)} single-record replay, '
            f'max&Delta;={_esc(f"{max_diff_val:.3e}")}, {_esc(flips_val)} flips)'
        )
    else:
        stream_detail = f'{_esc(st_a_status)} (strict batch_size=1 kernel)'

    notes_raw = panel_ctx.get("notes")
    notes_html = (
        f'<p class="tc-notes"><strong>Panel Notes:</strong> {_esc(_as_nonempty_str(notes_raw, "report.panel_context.notes"))}</p>'
        if notes_raw is not None
        else ""
    )

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>{_esc(raw_title)}</title>
<style>
  :root {{
    color-scheme: light dark;
    --tc-bg: var(--background, #ffffff);
    --tc-fg: var(--foreground, #0f172a);
    --tc-muted: var(--muted-foreground, #475569);
    --tc-card: var(--card, rgba(148, 163, 184, 0.09));
    --tc-card-strong: var(--secondary, rgba(148, 163, 184, 0.16));
    --tc-border: var(--border, rgba(148, 163, 184, 0.34));
    --tc-radius: var(--radius, 8px);
    --tc-dot-ring: var(--background, #ffffff);
    --tc-accent: #2563eb;
    --tc-ok-bg: rgba(22, 163, 74, 0.14);
    --tc-ok-fg: #15803d;
    --tc-warn-bg: rgba(217, 119, 6, 0.16);
    --tc-warn-fg: #b45309;
    --tc-danger-bg: rgba(220, 38, 38, 0.15);
    --tc-danger-fg: #b91c1c;
    --tc-defer-bg: rgba(124, 58, 237, 0.16);
    --tc-defer-fg: #6d28d9;
  }}
  @media (prefers-color-scheme: dark) {{
    :root {{
      --tc-bg: var(--background, #0f172a);
    }}
    .tc-root[data-theme="auto"] {{
      --tc-fg: var(--foreground, #f1f5f9);
      --tc-muted: var(--muted-foreground, #94a3b8);
      --tc-card: var(--card, rgba(30, 41, 59, 0.55));
      --tc-card-strong: var(--secondary, rgba(51, 65, 85, 0.55));
      --tc-border: var(--border, rgba(148, 163, 184, 0.28));
      --tc-dot-ring: var(--background, #0f172a);
      --tc-ok-fg: #4ade80;
      --tc-warn-fg: #fbbf24;
      --tc-danger-fg: #f87171;
      --tc-defer-fg: #c4b5fd;
    }}
  }}
  .tc-root[data-theme="light"] {{
    --tc-fg: #0f172a;
    --tc-muted: #475569;
    --tc-card: #f8fafc;
    --tc-card-strong: #f1f5f9;
    --tc-border: #cbd5e1;
    --tc-dot-ring: #ffffff;
    --tc-ok-fg: #15803d;
    --tc-warn-fg: #b45309;
    --tc-danger-fg: #b91c1c;
    --tc-defer-fg: #6d28d9;
    background: #ffffff;
    padding: 16px;
    border-radius: var(--tc-radius);
  }}
  .tc-root[data-theme="dark"] {{
    --tc-fg: #f1f5f9;
    --tc-muted: #94a3b8;
    --tc-card: #1e293b;
    --tc-card-strong: #334155;
    --tc-border: #475569;
    --tc-dot-ring: #0f172a;
    --tc-ok-fg: #4ade80;
    --tc-warn-fg: #fbbf24;
    --tc-danger-fg: #f87171;
    --tc-defer-fg: #c4b5fd;
    background: #0f172a;
    padding: 16px;
    border-radius: var(--tc-radius);
  }}
  * {{ box-sizing: border-box; }}
  html, body {{
    margin: 0;
    padding: 0;
    font-family: var(--font-sans, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif);
    background: var(--tc-bg);
    color: var(--tc-fg);
    line-height: 1.4;
  }}
  .tc-root {{
    color: var(--tc-fg);
    max-width: 1080px;
    margin: 0 auto;
    font-size: 13px;
  }}
  .tc-header {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: flex-start;
    gap: 10px;
    margin-bottom: 12px;
  }}
  .tc-title {{
    margin: 0 0 4px 0;
    font-size: 17px;
    font-weight: 700;
    letter-spacing: -0.01em;
  }}
  .tc-meta-row {{
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    font-size: 11.5px;
    color: var(--tc-muted);
  }}
  .tc-meta-chip {{
    background: var(--tc-card);
    border: 1px solid var(--tc-border);
    border-radius: 999px;
    padding: 2px 8px;
  }}
  .tc-theme-btn {{
    background: var(--tc-card);
    color: var(--tc-fg);
    border: 1px solid var(--tc-border);
    border-radius: 6px;
    padding: 5px 10px;
    font-size: 11.5px;
    font-weight: 600;
    cursor: pointer;
  }}
  .tc-kpis {{
    display: grid;
    grid-template-columns: repeat(6, minmax(0, 1fr));
    gap: 8px;
    margin-bottom: 10px;
  }}
  @media (max-width: 680px) {{ .tc-kpis {{ grid-template-columns: repeat(3, minmax(0, 1fr)); }} }}
  .tc-kpi {{
    background: var(--tc-card);
    border: 1px solid var(--tc-border);
    border-radius: var(--tc-radius);
    padding: 8px 10px;
  }}
  .tc-kpi-val {{ font-size: 18px; font-weight: 700; font-family: var(--font-mono, ui-monospace, SFMono-Regular, monospace); }}
  .tc-kpi-lbl {{ font-size: 10.5px; color: var(--tc-muted); text-transform: uppercase; letter-spacing: 0.03em; }}
  .tc-banner {{
    border-radius: var(--tc-radius);
    padding: 9px 12px;
    margin-bottom: 10px;
    font-size: 12px;
    border: 1px solid var(--tc-border);
  }}
  .tc-banner-ok {{ background: var(--tc-ok-bg); color: var(--tc-ok-fg); border-color: rgba(22,163,74,0.35); }}
  .tc-banner-warn {{ background: var(--tc-warn-bg); color: var(--tc-warn-fg); border-color: rgba(217,119,6,0.45); }}
  .tc-filters {{
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    margin-bottom: 12px;
  }}
  .tc-chip {{
    background: var(--tc-card);
    color: var(--tc-fg);
    border: 1px solid var(--tc-border);
    border-radius: 999px;
    padding: 4px 10px;
    font-size: 11.5px;
    font-weight: 500;
    cursor: pointer;
  }}
  .tc-chip-active {{
    background: var(--tc-accent);
    color: #ffffff;
    border-color: var(--tc-accent);
  }}
  .tc-record-section {{ margin-bottom: 14px; }}
  .tc-record-hdr {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: baseline;
    gap: 8px;
    margin-bottom: 8px;
    padding-bottom: 4px;
    border-bottom: 1px solid var(--tc-border);
  }}
  .tc-record-title {{ margin: 0; font-size: 14px; font-weight: 700; }}
  .tc-record-counts {{ font-size: 11.5px; color: var(--tc-muted); }}
  .tc-cards-stack {{ display: flex; flex-direction: column; gap: 10px; }}
  .tc-target-card {{
    background: var(--tc-card);
    border: 1px solid var(--tc-border);
    border-radius: var(--tc-radius);
    padding: 11px 12px;
  }}
  .tc-card-top {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
    margin-bottom: 9px;
  }}
  .tc-target-ident {{ display: flex; flex-wrap: wrap; align-items: center; gap: 6px; }}
  .tc-target-name {{ font-size: 14.5px; font-weight: 700; }}
  .tc-tid-chip {{
    font-family: var(--font-mono, ui-monospace, SFMono-Regular, monospace);
    font-size: 10.5px;
    color: var(--tc-muted);
    background: var(--tc-card-strong);
    border: 1px solid var(--tc-border);
    border-radius: 4px;
    padding: 1px 5px;
  }}
  .tc-species-tag {{ font-size: 11.5px; font-style: italic; color: var(--tc-muted); }}
  .tc-decision-wrap {{ display: flex; flex-wrap: wrap; align-items: center; gap: 6px; }}
  .tc-badge {{
    display: inline-block;
    padding: 3px 9px;
    border-radius: 6px;
    font-size: 11.5px;
    font-weight: 700;
    letter-spacing: 0.02em;
  }}
  .tc-badge-r {{ background: var(--tc-danger-bg); color: var(--tc-danger-fg); border: 1px solid rgba(220,38,38,0.35); }}
  .tc-badge-s {{ background: var(--tc-ok-bg); color: var(--tc-ok-fg); border: 1px solid rgba(22,163,74,0.35); }}
  .tc-badge-defer {{ background: var(--tc-defer-bg); color: var(--tc-defer-fg); border: 1px solid rgba(124,58,237,0.40); }}
  .tc-tier-tag {{
    font-size: 10.5px;
    font-family: var(--font-mono, ui-monospace, SFMono-Regular, monospace);
    color: var(--tc-muted);
    background: var(--tc-card-strong);
    padding: 2px 6px;
    border-radius: 4px;
  }}
  .tc-cols {{
    display: grid;
    grid-template-columns: repeat(4, minmax(0, 1fr));
    gap: 10px;
  }}
  @media (max-width: 700px) {{ .tc-cols {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }} }}
  @media (max-width: 440px) {{ .tc-cols {{ grid-template-columns: 1fr; }} }}
  .tc-col {{
    background: var(--tc-card-strong);
    border: 1px solid var(--tc-border);
    border-radius: 6px;
    padding: 8px 9px;
    display: flex;
    flex-direction: column;
    gap: 4px;
  }}
  .tc-col-hdr {{
    font-size: 10px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: var(--tc-muted);
  }}
  .tc-sym {{ text-transform: none; }}
  .tc-mono-line {{ font-size: 12px; font-family: var(--font-mono, ui-monospace, SFMono-Regular, monospace); }}
  .tc-sub-note {{ font-size: 10.5px; color: var(--tc-muted); }}
  .tc-warn-note {{ font-size: 10.5px; color: var(--tc-warn-fg); font-weight: 500; }}
  .tc-muted {{ color: var(--tc-muted); }}
  .tc-pill {{
    display: inline-block;
    width: fit-content;
    padding: 2px 7px;
    border-radius: 999px;
    font-size: 10.5px;
    font-weight: 600;
  }}
  .tc-pill-ok {{ background: var(--tc-ok-bg); color: var(--tc-ok-fg); }}
  .tc-pill-warn {{ background: var(--tc-warn-bg); color: var(--tc-warn-fg); }}
  .tc-pill-danger {{ background: var(--tc-danger-bg); color: var(--tc-danger-fg); }}
  .tc-pill-muted {{ background: var(--tc-card); color: var(--tc-muted); border: 1px solid var(--tc-border); }}
  .tc-pill-row {{ display: flex; flex-wrap: wrap; gap: 4px; margin-top: 2px; }}
  .tc-marker-list {{ display: flex; flex-wrap: wrap; gap: 4px; margin-top: 2px; }}
  .tc-code-chip {{
    font-family: var(--font-mono, ui-monospace, SFMono-Regular, monospace);
    font-size: 10.5px;
    background: var(--tc-card);
    border: 1px solid var(--tc-border);
    border-radius: 4px;
    padding: 1px 5px;
  }}
  .tc-prob-bar {{
    position: relative;
    height: 8px;
    border-radius: 4px;
    background: rgba(148, 163, 184, 0.25);
    overflow: hidden;
    margin: 2px 0;
  }}
  .tc-prob-fill {{ height: 100%; background: var(--tc-accent); border-radius: 4px; }}
  .tc-prob-thr {{ position: absolute; top: 0; bottom: 0; width: 2px; background: #dc2626; }}
  .tc-mini-svg {{ display: block; width: 100%; }}
  .tc-flags-row {{ display: flex; flex-wrap: wrap; gap: 5px; margin-top: 8px; }}
  .tc-flag {{
    font-size: 10.5px;
    font-family: var(--font-mono, ui-monospace, SFMono-Regular, monospace);
    padding: 2px 6px;
    border-radius: 4px;
  }}
  .tc-flag-defer {{ background: var(--tc-defer-bg); color: var(--tc-defer-fg); }}
  .tc-flag-warn {{ background: var(--tc-warn-bg); color: var(--tc-warn-fg); }}
  .tc-details {{ margin-top: 8px; font-size: 11.5px; }}
  .tc-details summary {{ cursor: pointer; color: var(--tc-muted); font-weight: 600; }}
  .tc-details-grid {{
    display: grid;
    grid-template-columns: repeat(2, minmax(0, 1fr));
    gap: 5px 12px;
    margin-top: 6px;
    padding-top: 6px;
    border-top: 1px dashed var(--tc-border);
  }}
  @media (max-width: 600px) {{ .tc-details-grid {{ grid-template-columns: 1fr; }} }}
  .tc-k {{ display: block; font-size: 10px; text-transform: uppercase; color: var(--tc-muted); }}
  .tc-v {{ font-size: 11.5px; }}
  .tc-mono {{ font-family: var(--font-mono, ui-monospace, SFMono-Regular, monospace); }}
  .tc-audit-strip {{
    background: var(--tc-card);
    border: 1px solid var(--tc-border);
    border-radius: var(--tc-radius);
    padding: 10px 12px;
    margin-top: 12px;
  }}
  .tc-audit-title {{
    font-size: 11px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: var(--tc-muted);
    margin: 0 0 7px 0;
  }}
  .tc-audit-grid {{
    display: grid;
    grid-template-columns: repeat(3, minmax(0, 1fr));
    gap: 6px 10px;
    font-size: 11.5px;
  }}
  @media (max-width: 640px) {{ .tc-audit-grid {{ grid-template-columns: 1fr; }} }}
  .tc-audit-item {{
    background: var(--tc-card-strong);
    border: 1px solid var(--tc-border);
    border-radius: 6px;
    padding: 6px 8px;
  }}
  .tc-notes {{ font-size: 11.5px; color: var(--tc-muted); margin: 8px 0 0 0; }}
  .tc-empty {{ padding: 14px; text-align: center; color: var(--tc-muted); border: 1px dashed var(--tc-border); border-radius: var(--tc-radius); }}
</style>
</head>
<body>
<div id="tc-root" class="tc-root" data-theme="auto">
  <header class="tc-header">
    <div>
      <h1 class="tc-title">{_esc(raw_title)}</h1>
      <div class="tc-meta-row">
        <span class="tc-meta-chip"><strong>Schema:</strong> {_esc(TRIAGE_CARD_SCHEMA)}</span>
        <span class="tc-meta-chip"><strong>Conformal:</strong> {_esc(cg_a_pol)}</span>
        {"".join(ctx_chips)}
      </div>
    </div>
    <button id="tc-theme-toggle" type="button" class="tc-theme-btn">Theme: Auto</button>
  </header>

  <section class="tc-kpis" aria-label="Panel Summary">
    <div class="tc-kpi"><div class="tc-kpi-val">{_esc(cnt_all)}</div><div class="tc-kpi-lbl">Targets</div></div>
    <div class="tc-kpi"><div class="tc-kpi-val">{_esc(n_auto_r)}</div><div class="tc-kpi-lbl">Auto-Call {{R}}</div></div>
    <div class="tc-kpi"><div class="tc-kpi-val">{_esc(n_auto_s)}</div><div class="tc-kpi-lbl">Auto-Call {{S}}</div></div>
    <div class="tc-kpi"><div class="tc-kpi-val">{_esc(cnt_defer)}</div><div class="tc-kpi-lbl">Defer-to-Lab</div></div>
    <div class="tc-kpi"><div class="tc-kpi-val">{_esc(cnt_s0)}</div><div class="tc-kpi-lbl">Catalog-Blind S=0</div></div>
    <div class="tc-kpi"><div class="tc-kpi-val">{_esc(cnt_ood)}</div><div class="tc-kpi-lbl">GP OOD / Bdl</div></div>
  </section>

  {prior_banner}

  <nav class="tc-filters" aria-label="Filter Targets">
    <button type="button" class="tc-chip tc-chip-active" data-filter="all" aria-pressed="true">All ({_esc(cnt_all)})</button>
    <button type="button" class="tc-chip" data-filter="auto" aria-pressed="false">Auto-Call ({_esc(cnt_auto)})</button>
    <button type="button" class="tc-chip" data-filter="defer" aria-pressed="false">Defer-to-Lab ({_esc(cnt_defer)})</button>
    <button type="button" class="tc-chip" data-filter="warn" aria-pressed="false">Warnings ({_esc(cnt_warn)})</button>
    <button type="button" class="tc-chip" data-filter="s0" aria-pressed="false">Catalog-Blind S=0 ({_esc(cnt_s0)})</button>
    <button type="button" class="tc-chip" data-filter="ood" aria-pressed="false">GP OOD/Borderline ({_esc(cnt_ood)})</button>
    <button type="button" class="tc-chip" data-filter="gray" aria-pressed="false">MIC Gray-Zone ({_esc(cnt_gray)})</button>
  </nav>

  <main>
    {"".join(record_sections)}
    <div id="tc-empty-filter" class="tc-empty" hidden>No targets match the active filter.</div>
  </main>

  <footer class="tc-audit-strip" aria-label="Guardrails Audit Strip">
    <div class="tc-audit-title">Guardrails Audit Strip</div>
    <div class="tc-audit-grid">
      <div class="tc-audit-item">
        <span class="tc-k">Zero-Clone Deduplication</span>
        <span class="tc-v">{_esc(zc_a_status)} &middot; clones dropped={_esc(zc_a_clones)}, quota dropped={_esc(zc_a_quota)}</span>
      </div>
      <div class="tc-audit-item">
        <span class="tc-k">Streaming Invariance (batch_size=1)</span>
        <span class="tc-v">{stream_detail}</span>
      </div>
      <div class="tc-audit-item">
        <span class="tc-k">Conformal Guard</span>
        <span class="tc-v">{_esc(cg_a_pol)} &middot; empty_sets={_esc(cg_a_empty)} ({_esc(f"{cg_a_rate * 100.0:.2f}%")}) &middot; (y,S)-strat blocked</span>
      </div>
      <div class="tc-audit-item">
        <span class="tc-k">GP Applicability Guard</span>
        <span class="tc-v">conformal_rescaling={_esc(str(gp_a_resc).lower())} &middot; defer_on_ood={_esc(str(gp_a_ood).lower())}</span>
      </div>
      <div class="tc-audit-item">
        <span class="tc-k">Zero-ID Export Hygiene</span>
        <span class="tc-v">{_esc(zh_a_status)} &middot; zero accession/portal IDs</span>
      </div>
      <div class="tc-audit-item">
        <span class="tc-k">Runtime Dependencies</span>
        <span class="tc-v">Pure Python + NumPy (zero SciPy, zero CDN)</span>
      </div>
    </div>
    {notes_html}
  </footer>
</div>
<script>{_STATIC_CARD_JS}</script>
</body>
</html>
"""
    assert_zero_id_payload(doc)
    return doc


def run_triage_card_pipeline(
    bundle: Mapping[str, Any],
    *,
    reject_input_ids: bool = False,
    title: Optional[str] = None,
) -> Tuple[Dict[str, Any], str, str]:
    """Run full pipeline returning ``(report_dict, strict_json_text, self_contained_html)``."""
    if reject_input_ids and title is not None:
        title_str = _as_nonempty_str(title, "title")
        title_hits = find_forbidden_ids(title_str, field_name="sample_id")
        if title_hits:
            raise ZeroIdViolationError(title_hits)
    report = evaluate_triage_bundle(bundle, reject_input_ids=reject_input_ids)
    json_text = dumps_triage_report_json(report)
    html_text = render_triage_card_html(report, title=title)
    return report, json_text, html_text
