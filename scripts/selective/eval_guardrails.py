#!/usr/bin/env python3
"""Reusable Anti-Self-Deception Benchmark Guardrails & Honest Clinical Trade-Off Reporting.

Pure NumPy + stdlib (zero scipy dependency, strictly zero-ID). Codifies five hard
invariants derived from independent adversarial audits so future evaluation harnesses
fail closed instead of producing confounded or anti-conservative claims:

1. ``assert_disjoint_discovery_confirmation`` — hard assertion that discovery (K1)
   and confirmation (K2) row indices have zero intersection.
2. ``assert_valid_negative_control`` — hard assertion that a matched negative control
   has identical shape, identical non-control block list, and genuinely alters the
   controlled feature columns (preventing partial-permutation or missing-block confounds).
3. ``assert_rust_censor_parity`` — hard assertion that MIC censoring labels match
   Rust ``src/curate.rs`` exactly (``{"Exact", "AtMost", "Above"}``).
4. ``compute_within_cohort_metrics`` & ``genome_clustered_paired_bootstrap`` —
   computes strictly within-cohort metrics (preventing cross-drug base-rate pooling
   inflation) and resamples global genome/strain cluster IDs across cohorts (preventing
   anti-conservative ``dataset::cluster_id`` double-counting).
5. ``build_clinical_tradeoff_card`` — enforces apples-to-apples comparison against an
   OOF-thresholded baseline, always reporting VME and ME side-by-side plus sparse-species
   sensitivity checks.
"""

from __future__ import annotations

import math
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np

import gp_applicability_uq as gp_uq
import prob_combiner as pcomb

EVAL_GUARDRAILS_SCHEMA = "grm-eval-guardrails-v1"
VALID_RUST_CENSOR_VALUES: Tuple[str, ...] = ("Exact", "AtMost", "Above")
_VALID_CENSOR_SET = frozenset(VALID_RUST_CENSOR_VALUES)


def assert_disjoint_discovery_confirmation(
    discovery_indices: Sequence[int],
    confirmation_indices: Sequence[int],
    *,
    context: str = "",
) -> Dict[str, Any]:
    """Fail closed if discovery (K1) and confirmation (K2) indices overlap or are empty."""
    disc = {int(i) for i in discovery_indices}
    conf = {int(i) for i in confirmation_indices}
    prefix = f"[{context}] " if context else ""
    if not disc:
        raise ValueError(f"{prefix}discovery_indices must be non-empty")
    if not conf:
        raise ValueError(f"{prefix}confirmation_indices must be non-empty")
    overlap = disc.intersection(conf)
    if overlap:
        raise ValueError(
            f"{prefix}Discovery (K1) and confirmation (K2) indices overlap on "
            f"{len(overlap)} rows ({100.0 * len(overlap) / len(conf):.1f}% of confirmation)"
        )
    return {
        "schema": EVAL_GUARDRAILS_SCHEMA,
        "n_discovery": len(disc),
        "n_confirmation": len(conf),
        "n_overlap": 0,
        "status": "DISJOINT_PASS",
    }


def assert_valid_negative_control(
    X_real: Any,
    X_ctrl: Any,
    *,
    real_blocks: Optional[Sequence[str]] = None,
    ctrl_blocks: Optional[Sequence[str]] = None,
    control_block_name: Optional[str] = None,
    min_changed_col_frac: float = 1.0,
    atol: float = 1e-12,
    context: str = "",
) -> Dict[str, Any]:
    """Fail closed if a negative control leaves columns unchanged or alters non-control blocks.

    - Requires ``X_real.shape == X_ctrl.shape`` (2D non-empty finite matrices).
    - Requires at least ``min_changed_col_frac`` (default ``1.0``, i.e. every non-constant
      column) to differ from ``X_real`` by more than ``atol`` in max-abs difference.
    - When ``real_blocks`` and ``ctrl_blocks`` are given, verifies that every non-control
      block matches in exact order (preventing asymmetric arm comparisons such as
      omitting ``block2_kmer`` on only one arm).
    """
    prefix = f"[{context}] " if context else ""
    if not math.isfinite(min_changed_col_frac) or not (0.0 < float(min_changed_col_frac) <= 1.0):
        raise ValueError(
            f"{prefix}min_changed_col_frac must lie in (0, 1], got {min_changed_col_frac}"
        )
    if not math.isfinite(atol) or float(atol) < 0.0:
        raise ValueError(f"{prefix}atol must be finite and >= 0, got {atol}")

    A = np.asarray(X_real, dtype=np.float64)
    B = np.asarray(X_ctrl, dtype=np.float64)
    if A.ndim != 2 or B.ndim != 2 or A.shape[0] == 0 or A.shape[1] == 0:
        raise ValueError(f"{prefix}X_real and X_ctrl must be non-empty 2D arrays, got {A.shape} and {B.shape}")
    if A.shape != B.shape:
        raise ValueError(
            f"{prefix}Negative control shape mismatch: X_real={A.shape} vs X_ctrl={B.shape}"
        )
    if not (np.all(np.isfinite(A)) and np.all(np.isfinite(B))):
        raise ValueError(f"{prefix}X_real and X_ctrl must contain only finite values")

    n_cols = int(A.shape[1])
    non_const = np.ptp(A, axis=0) > float(atol)
    n_non_const = int(np.sum(non_const))
    if n_non_const == 0:
        raise ValueError(f"{prefix}X_real has zero non-constant columns; cannot validate control")

    col_diffs = np.max(np.abs(A - B), axis=0)
    changed_mask = (col_diffs > float(atol)) & non_const
    n_changed = int(np.sum(changed_mask))
    changed_frac = float(n_changed) / float(n_non_const)
    if changed_frac + 1e-12 < float(min_changed_col_frac):
        unchanged_idx = [int(i) for i in np.flatnonzero(non_const & (~changed_mask))]
        raise ValueError(
            f"{prefix}Negative control left {len(unchanged_idx)}/{n_non_const} non-constant "
            f"columns unchanged (changed_frac={changed_frac:.3f} < {min_changed_col_frac:.3f}; "
            f"unchanged indices={unchanged_idx})"
        )

    blocks_matched: Optional[bool] = None
    if real_blocks is not None or ctrl_blocks is not None:
        if real_blocks is None or ctrl_blocks is None:
            raise ValueError(f"{prefix}Both real_blocks and ctrl_blocks must be provided together")
        rb = [str(b) for b in real_blocks]
        cb = [str(b) for b in ctrl_blocks]
        if len(rb) != len(cb):
            raise ValueError(
                f"{prefix}Asymmetric block list lengths between real ({rb}) and control ({cb})"
            )
        if control_block_name is not None:
            rb_other = [b for b in rb if b != str(control_block_name)]
            cb_other = [b for b in cb if b != str(control_block_name)]
            if rb_other != cb_other:
                raise ValueError(
                    f"{prefix}Non-control block lists differ: real={rb_other} vs ctrl={cb_other}"
                )
        else:
            # Allow exactly one substituted block name at the same index; all other blocks must match.
            diffs = [i for i, (x, y) in enumerate(zip(rb, cb)) if x != y]
            if len(diffs) > 1:
                raise ValueError(
                    f"{prefix}Control arm alters {len(diffs)} block positions ({rb} vs {cb}); "
                    f"only the single substituted control block may differ"
                )
        blocks_matched = True

    return {
        "schema": EVAL_GUARDRAILS_SCHEMA,
        "n_rows": int(A.shape[0]),
        "n_cols": n_cols,
        "n_non_constant_cols": n_non_const,
        "n_cols_changed": n_changed,
        "changed_col_frac": round(changed_frac, 6),
        "blocks_matched": blocks_matched,
        "status": "VALID_CONTROL_PASS",
    }


def assert_rust_censor_parity(
    censor_labels: Iterable[Any],
    *,
    context: str = "",
) -> Dict[str, Any]:
    """Fail closed if MIC censoring labels diverge from Rust ``src/curate.rs`` vocabulary."""
    prefix = f"[{context}] " if context else ""
    counts: Dict[str, int] = {k: 0 for k in VALID_RUST_CENSOR_VALUES}
    bad: List[str] = []
    total = 0
    for raw in censor_labels:
        s = str(raw)
        total += 1
        if s not in _VALID_CENSOR_SET:
            if s not in bad:
                bad.append(s)
        else:
            counts[s] += 1
    if total == 0:
        raise ValueError(f"{prefix}censor_labels must be non-empty")
    if bad:
        raise ValueError(
            f"{prefix}Unsupported MIC censor label(s) {bad}; expected Rust curate.rs "
            f"vocabulary {VALID_RUST_CENSOR_VALUES}"
        )
    return {
        "schema": EVAL_GUARDRAILS_SCHEMA,
        "n_records": total,
        "counts": counts,
        "status": "RUST_CENSOR_PARITY_PASS",
    }


def _safe_auroc(y: np.ndarray, scores: np.ndarray) -> float:
    yb = np.asarray(y, dtype=bool)
    s = np.asarray(scores, dtype=np.float64)
    n_pos = int(np.sum(yb))
    n_neg = int(np.sum(~yb))
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(s, kind="mergesort")
    s_sorted = s[order]
    ranks = np.empty(len(s), dtype=np.float64)
    i = 0
    while i < len(s):
        j = i + 1
        while j < len(s) and s_sorted[j] == s_sorted[i]:
            j += 1
        ranks[order[i:j]] = 0.5 * (i + 1 + j)
        i = j
    pos_rank_sum = float(np.sum(ranks[yb]))
    return float((pos_rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def _binary_vector_metrics(
    y: np.ndarray,
    probs: np.ndarray,
    calls: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    yb = np.asarray(y, dtype=bool)
    p = np.clip(np.asarray(probs, dtype=np.float64), 1e-6, 1.0 - 1e-6)
    pred = (p >= 0.5) if calls is None else (np.asarray(calls) > 0.5)
    n = int(yb.size)
    n_pos = int(np.sum(yb))
    n_neg = int(np.sum(~yb))
    if n == 0:
        return {
            "n": 0,
            "n_pos": 0,
            "n_neg": 0,
            "ba": float("nan"),
            "auc": float("nan"),
            "vme": float("nan"),
            "me": float("nan"),
            "ll": float("nan"),
        }
    tpr = float(np.mean(pred[yb])) if n_pos > 0 else float("nan")
    tnr = float(np.mean(~pred[~yb])) if n_neg > 0 else float("nan")
    ba = 0.5 * (tpr + tnr) if (math.isfinite(tpr) and math.isfinite(tnr)) else float("nan")
    vme = (1.0 - tpr) if math.isfinite(tpr) else float("nan")
    me = (1.0 - tnr) if math.isfinite(tnr) else float("nan")
    ll = float(-np.mean(np.where(yb, np.log(p), np.log(1.0 - p))))
    auc = _safe_auroc(yb, p)
    return {
        "n": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "ba": ba,
        "auc": auc,
        "vme": vme,
        "me": me,
        "ll": ll,
    }


def _aggregate_by_species(
    per_cohort: Sequence[Tuple[str, float]],
    *,
    species_balanced: bool = True,
) -> float:
    by_sp: Dict[str, List[float]] = {}
    all_vals: List[float] = []
    for sp, val in per_cohort:
        if math.isfinite(val):
            by_sp.setdefault(sp, []).append(val)
            all_vals.append(val)
    if not all_vals:
        return float("nan")
    if species_balanced and len(by_sp) > 1:
        return float(np.mean([float(np.mean(vs)) for vs in by_sp.values()]))
    return float(np.mean(all_vals))


def compute_within_cohort_metrics(
    cohort_records: Sequence[Mapping[str, Any]],
) -> Dict[str, Any]:
    """Compute strictly within-cohort metrics (no cross-drug pooled AUROC).

    Each item in ``cohort_records`` must contain:
      - ``cohort_id`` (str)
      - ``species`` (str)
      - ``y`` (1D bool/0-1 array)
      - ``probs`` (1D float array in [0, 1])
      - optional ``calls`` (1D 0/1 array; defaults to ``probs >= 0.5``)
    """
    if not cohort_records:
        raise ValueError("cohort_records must be non-empty")
    per_cohort_out: List[Dict[str, Any]] = []
    metric_keys = ("ba", "auc", "vme", "me", "ll")
    for rec in cohort_records:
        cid = str(rec["cohort_id"])
        sp = str(rec["species"])
        y = np.asarray(rec["y"], dtype=bool).ravel()
        p = np.asarray(rec["probs"], dtype=np.float64).ravel()
        c = None if rec.get("calls") is None else np.asarray(rec["calls"]).ravel()
        if y.size != p.size or (c is not None and c.size != y.size):
            raise ValueError(f"Length mismatch in cohort {cid!r}")
        m = _binary_vector_metrics(y, p, c)
        per_cohort_out.append({"cohort_id": cid, "species": sp, **m})

    sp_macro: Dict[str, Optional[float]] = {}
    unw_macro: Dict[str, Optional[float]] = {}
    for mk in metric_keys:
        pairs = [(r["species"], float(r[mk])) for r in per_cohort_out]
        sm = _aggregate_by_species(pairs, species_balanced=True)
        um = _aggregate_by_species(pairs, species_balanced=False)
        sp_macro[mk] = round(sm, 6) if math.isfinite(sm) else None
        unw_macro[mk] = round(um, 6) if math.isfinite(um) else None

    return {
        "schema": EVAL_GUARDRAILS_SCHEMA,
        "aggregation_policy": "within_cohort_only_no_cross_drug_pooling",
        "n_cohorts": len(per_cohort_out),
        "n_species": len({r["species"] for r in per_cohort_out}),
        "species_balanced_macro": sp_macro,
        "unweighted_macro": unw_macro,
        "per_cohort": per_cohort_out,
    }


def genome_clustered_paired_bootstrap(
    cohort_records: Sequence[Mapping[str, Any]],
    *,
    metric: str = "ba",
    species_balanced: bool = True,
    n_boot: int = 2000,
    seed: int = 42,
) -> Dict[str, Any]:
    """Paired within-cohort delta with global genome/strain-clustered bootstrap 95% CI.

    Resamples global ``cluster_ids`` across all cohorts simultaneously so any strain
    or mutation shared across multiple drug cohorts is treated as ONE bootstrap unit,
    never double-counted via ``dataset::cluster_id`` namespacing.

    Each item in ``cohort_records`` must contain:
      - ``cohort_id`` (str), ``species`` (str)
      - ``y`` (1D bool/0-1)
      - ``cluster_ids`` (1D global cluster/strain/genome-group IDs)
      - ``probs_base``, ``probs_cand`` (1D float arrays)
      - optional ``calls_base``, ``calls_cand`` (1D 0/1 arrays)
    """
    if metric not in ("ba", "auc", "vme", "me", "ll"):
        raise ValueError(f"Unsupported metric {metric!r}")
    if not cohort_records:
        raise ValueError("cohort_records must be non-empty")
    if isinstance(n_boot, bool) or not isinstance(n_boot, (int, np.integer)) or int(n_boot) < 50:
        raise ValueError(f"n_boot must be an integer >= 50, got {n_boot!r}")

    parsed: List[Dict[str, Any]] = []
    global_clusters: Dict[str, int] = {}
    sum_per_cohort_clusters = 0

    for rec in cohort_records:
        cid = str(rec["cohort_id"])
        sp = str(rec["species"])
        y = np.asarray(rec["y"], dtype=bool).ravel()
        cl_raw = [str(x) for x in rec["cluster_ids"]]
        pb = np.asarray(rec["probs_base"], dtype=np.float64).ravel()
        pc = np.asarray(rec["probs_cand"], dtype=np.float64).ravel()
        cb = None if rec.get("calls_base") is None else (np.asarray(rec["calls_base"]).ravel() > 0.5)
        cc = None if rec.get("calls_cand") is None else (np.asarray(rec["calls_cand"]).ravel() > 0.5)
        if not (y.size == len(cl_raw) == pb.size == pc.size):
            raise ValueError(f"Length mismatch in cohort {cid!r}")
        if (cb is not None and cb.size != y.size) or (cc is not None and cc.size != y.size):
            raise ValueError(f"Call length mismatch in cohort {cid!r}")

        cl_to_rows: Dict[int, List[int]] = {}
        for row_i, raw_c in enumerate(cl_raw):
            if raw_c not in global_clusters:
                global_clusters[raw_c] = len(global_clusters)
            g_id = global_clusters[raw_c]
            cl_to_rows.setdefault(g_id, []).append(row_i)
        sum_per_cohort_clusters += len(cl_to_rows)

        parsed.append({
            "cohort_id": cid,
            "species": sp,
            "y": y,
            "pb": pb,
            "pc": pc,
            "cb": cb,
            "cc": cc,
            "cl_to_rows": {k: np.asarray(v, dtype=np.int64) for k, v in cl_to_rows.items()},
        })

    n_global = len(global_clusters)
    if n_global < 2:
        raise ValueError(f"Need at least 2 global clusters for bootstrap, got {n_global}")

    # Point estimate strictly within-cohort
    pt_pairs: List[Tuple[str, float]] = []
    for c in parsed:
        mb = _binary_vector_metrics(c["y"], c["pb"], c["cb"])[metric]
        mc = _binary_vector_metrics(c["y"], c["pc"], c["cc"])[metric]
        if math.isfinite(mb) and math.isfinite(mc):
            pt_pairs.append((c["species"], mc - mb))
    point = _aggregate_by_species(pt_pairs, species_balanced=species_balanced)

    rng = np.random.default_rng(int(seed))
    boots: List[float] = []
    for _ in range(int(n_boot)):
        sampled_counts = np.bincount(rng.integers(0, n_global, size=n_global), minlength=n_global)
        b_pairs: List[Tuple[str, float]] = []
        for c in parsed:
            idx_parts: List[np.ndarray] = []
            for g_id, rows in c["cl_to_rows"].items():
                cnt = int(sampled_counts[g_id])
                if cnt > 0:
                    if cnt == 1:
                        idx_parts.append(rows)
                    else:
                        idx_parts.append(np.tile(rows, cnt))
            if not idx_parts:
                continue
            bi = np.concatenate(idx_parts)
            mb = _binary_vector_metrics(
                c["y"][bi], c["pb"][bi], None if c["cb"] is None else c["cb"][bi]
            )[metric]
            mc = _binary_vector_metrics(
                c["y"][bi], c["pc"][bi], None if c["cc"] is None else c["cc"][bi]
            )[metric]
            if math.isfinite(mb) and math.isfinite(mc):
                b_pairs.append((c["species"], mc - mb))
        bv = _aggregate_by_species(b_pairs, species_balanced=species_balanced)
        if math.isfinite(bv):
            boots.append(bv)

    shared_excess = max(0, sum_per_cohort_clusters - n_global)
    return {
        "schema": EVAL_GUARDRAILS_SCHEMA,
        "metric": metric,
        "species_balanced": bool(species_balanced),
        "delta": round(point, 6) if math.isfinite(point) else None,
        "ci_lo": round(float(np.percentile(boots, 2.5)), 6) if len(boots) >= 20 else None,
        "ci_hi": round(float(np.percentile(boots, 97.5)), 6) if len(boots) >= 20 else None,
        "n_valid_boots": len(boots),
        "n_cohorts": len(parsed),
        "cross_cohort_cluster_audit": {
            "n_unique_global_clusters": n_global,
            "sum_per_cohort_clusters": sum_per_cohort_clusters,
            "shared_cluster_reuse_count": shared_excess,
            "global_cluster_resampling_enforced": True,
        },
    }


def build_clinical_tradeoff_card(
    cohort_evals: Sequence[Mapping[str, Any]],
    *,
    baseline_label: str = "oof_matched_reference",
    candidate_label: str = "candidate",
    vme_spike_pp: float = 5.0,
    min_cohorts_per_species: int = 3,
) -> Dict[str, Any]:
    """Build an honest apples-to-apples clinical trade-off card (VME + ME + BA + sparse sensitivity).

    Each item in ``cohort_evals`` must contain:
      - ``cohort_id`` (str), ``species`` (str), ``y`` (1D bool/0-1)
      - ``probs_base`` & ``calls_base_oof`` (matched OOF-calibrated baseline!)
      - ``probs_cand`` & ``calls_cand``
    """
    if not cohort_evals:
        raise ValueError("cohort_evals must be non-empty")
    spike_tol = float(vme_spike_pp) / 100.0

    per_cohort: List[Dict[str, Any]] = []
    sp_counts: Dict[str, int] = {}
    vme_spikes = 0

    for item in cohort_evals:
        cid = str(item["cohort_id"])
        sp = str(item["species"])
        y = np.asarray(item["y"], dtype=bool).ravel()
        pb = np.asarray(item["probs_base"], dtype=np.float64).ravel()
        cb = np.asarray(item["calls_base_oof"]).ravel()
        pc = np.asarray(item["probs_cand"], dtype=np.float64).ravel()
        cc = np.asarray(item["calls_cand"]).ravel()
        if not (y.size == pb.size == cb.size == pc.size == cc.size):
            raise ValueError(f"Array length mismatch in clinical trade-off cohort {cid!r}")

        mb = _binary_vector_metrics(y, pb, cb)
        mc = _binary_vector_metrics(y, pc, cc)
        dvme = mc["vme"] - mb["vme"] if (math.isfinite(mc["vme"]) and math.isfinite(mb["vme"])) else float("nan")
        dme = mc["me"] - mb["me"] if (math.isfinite(mc["me"]) and math.isfinite(mb["me"])) else float("nan")
        dba = mc["ba"] - mb["ba"] if (math.isfinite(mc["ba"]) and math.isfinite(mb["ba"])) else float("nan")
        dll = mc["ll"] - mb["ll"] if (math.isfinite(mc["ll"]) and math.isfinite(mb["ll"])) else float("nan")
        is_spike = bool(math.isfinite(dvme) and dvme > spike_tol)
        if is_spike:
            vme_spikes += 1
        sp_counts[sp] = sp_counts.get(sp, 0) + 1
        per_cohort.append({
            "cohort_id": cid,
            "species": sp,
            "n": mb["n"],
            "n_r": mb["n_pos"],
            "n_s": mb["n_neg"],
            "base_ba": round(mb["ba"], 6) if math.isfinite(mb["ba"]) else None,
            "cand_ba": round(mc["ba"], 6) if math.isfinite(mc["ba"]) else None,
            "delta_ba": round(dba, 6) if math.isfinite(dba) else None,
            "base_vme": round(mb["vme"], 6) if math.isfinite(mb["vme"]) else None,
            "cand_vme": round(mc["vme"], 6) if math.isfinite(mc["vme"]) else None,
            "delta_vme": round(dvme, 6) if math.isfinite(dvme) else None,
            "base_me": round(mb["me"], 6) if math.isfinite(mb["me"]) else None,
            "cand_me": round(mc["me"], 6) if math.isfinite(mc["me"]) else None,
            "delta_me": round(dme, 6) if math.isfinite(dme) else None,
            "base_ll": round(mb["ll"], 6) if math.isfinite(mb["ll"]) else None,
            "cand_ll": round(mc["ll"], 6) if math.isfinite(mc["ll"]) else None,
            "delta_ll": round(dll, 6) if math.isfinite(dll) else None,
            "vme_regress_spike": is_spike,
        })

    def _agg(rows: Sequence[Dict[str, Any]], key: str, sp_bal: bool) -> Optional[float]:
        pairs = [(r["species"], float(r[key])) for r in rows if r[key] is not None]
        val = _aggregate_by_species(pairs, species_balanced=sp_bal)
        return round(val, 6) if math.isfinite(val) else None

    sparse_species = sorted(sp for sp, cnt in sp_counts.items() if cnt < int(min_cohorts_per_species))
    dense_rows = [r for r in per_cohort if r["species"] not in sparse_species]

    summary: Dict[str, Any] = {
        "schema": EVAL_GUARDRAILS_SCHEMA,
        "baseline_label": str(baseline_label),
        "candidate_label": str(candidate_label),
        "n_cohorts": len(per_cohort),
        "cohorts_per_species": dict(sorted(sp_counts.items())),
        "n_vme_regress_spikes": vme_spikes,
        "vme_spike_threshold_pp": float(vme_spike_pp),
        "species_balanced_macro": {
            "base_ba": _agg(per_cohort, "base_ba", True),
            "cand_ba": _agg(per_cohort, "cand_ba", True),
            "delta_ba": _agg(per_cohort, "delta_ba", True),
            "base_vme": _agg(per_cohort, "base_vme", True),
            "cand_vme": _agg(per_cohort, "cand_vme", True),
            "delta_vme": _agg(per_cohort, "delta_vme", True),
            "base_me": _agg(per_cohort, "base_me", True),
            "cand_me": _agg(per_cohort, "cand_me", True),
            "delta_me": _agg(per_cohort, "delta_me", True),
            "delta_ll": _agg(per_cohort, "delta_ll", True),
        },
        "unweighted_macro": {
            "delta_ba": _agg(per_cohort, "delta_ba", False),
            "delta_vme": _agg(per_cohort, "delta_vme", False),
            "delta_me": _agg(per_cohort, "delta_me", False),
            "delta_ll": _agg(per_cohort, "delta_ll", False),
        },
        "sparse_species_sensitivity": {
            "min_cohorts_per_species": int(min_cohorts_per_species),
            "sparse_species": sparse_species,
            "sparse_species_warning": bool(sparse_species),
            "leave_sparse_out_n_cohorts": len(dense_rows),
            "leave_sparse_out_delta_ba": _agg(dense_rows, "delta_ba", True) if dense_rows else None,
            "leave_sparse_out_delta_vme": _agg(dense_rows, "delta_vme", True) if dense_rows else None,
            "leave_sparse_out_delta_me": _agg(dense_rows, "delta_me", True) if dense_rows else None,
        },
        "per_cohort": per_cohort,
    }
    return summary


def evaluate_selective_triage_suite(
    oof_views_matrix: Any,
    y_train: Any,
    test_views_matrix: Any,
    y_test: Any,
    *,
    view_families: Sequence[str],
    dataset: str,
    species: str,
    X_uq_train: Optional[Any] = None,
    X_uq_test: Optional[Any] = None,
    min_l1_dedup: float = pcomb.DEFAULT_MIN_L1_DEDUP,
    max_per_family: int = 2,
    combiner_method: str = "fisher_rao_l2",
) -> Dict[str, Any]:
    """Fit & score Zero-Clone Quota + LOCKED_M + sigma_GP triage strictly on training data.

    Pure NumPy + stdlib (zero scipy dependency). Always evaluates locked asymmetric
    clinical payoff presets (``1.5:1`` and ``2.0:1``) apples-to-apples against a matched
    OOF-calibrated balanced-accuracy reference (``oof_ba_reference``), reporting BOTH
    VME and ME side-by-side plus zero-ID combiner fingerprints and optional ``sigma_GP``
    applicability-domain abstention summaries.
    """
    P_tr = np.asarray(oof_views_matrix, dtype=np.float64)
    y_tr = (np.asarray(y_train, dtype=np.float64).ravel() > 0.5).astype(np.int8)
    P_te = np.asarray(test_views_matrix, dtype=np.float64)
    yb = np.asarray(y_test, dtype=np.float64).ravel() > 0.5
    fams = [str(f) for f in view_families]

    if P_te.shape[0] == 0 or yb.size == 0:
        return {"n_test": 0, "skipped": True}

    presets: Tuple[Tuple[str, Dict[str, Any]], ...] = (
        (
            "oof_ba_reference",
            {
                "method": combiner_method,
                "weighting": "oof_log_loss",
                "log_loss_temperature": 0.25,
                "threshold_mode": "balanced_accuracy",
                "min_l1_dedup": float(min_l1_dedup),
                "max_per_family": int(max_per_family),
                "payoff_mode": None,
            },
        ),
        (
            "locked_analytic_bal_1p5",
            {
                "method": combiner_method,
                "weighting": "oof_log_loss",
                "log_loss_temperature": 0.25,
                "min_l1_dedup": float(min_l1_dedup),
                "max_per_family": int(max_per_family),
                "payoff_mode": "analytic_balanced",
                "vme_cost": 1.5,
                "me_cost": 1.0,
            },
        ),
        (
            "locked_analytic_bal_2p0",
            {
                "method": combiner_method,
                "weighting": "oof_log_loss",
                "log_loss_temperature": 0.25,
                "min_l1_dedup": float(min_l1_dedup),
                "max_per_family": int(max_per_family),
                "payoff_mode": "analytic_balanced",
                "vme_cost": 2.0,
                "me_cost": 1.0,
            },
        ),
    )

    probs_by_preset: Dict[str, np.ndarray] = {}
    calls_by_preset: Dict[str, np.ndarray] = {}
    preset_reports: Dict[str, Any] = {}

    for pname, cfg in presets:
        comb = pcomb.CalibratedProbCombiner(**cfg).fit(P_tr, y_tr, families=fams)
        te_p = comb.predict_proba(P_te)
        te_c = comb.predict(P_te)
        probs_by_preset[pname] = te_p
        calls_by_preset[pname] = te_c
        m = _binary_vector_metrics(yb, te_p, te_c)
        preset_reports[pname] = {
            "metrics": {
                "n": int(m["n"]),
                "n_r": int(m["n_pos"]),
                "n_s": int(m["n_neg"]),
                "ba": round(float(m["ba"]), 6) if math.isfinite(m["ba"]) else None,
                "auc": round(float(m["auc"]), 6) if math.isfinite(m["auc"]) else None,
                "vme": round(float(m["vme"]), 6) if math.isfinite(m["vme"]) else None,
                "me": round(float(m["me"]), 6) if math.isfinite(m["me"]) else None,
                "ll": round(float(m["ll"]), 6) if math.isfinite(m["ll"]) else None,
            },
            "combiner_state": comb.to_dict(),
        }

    ref_p = probs_by_preset["oof_ba_reference"]
    ref_c = calls_by_preset["oof_ba_reference"]
    tradeoff_cards: Dict[str, Any] = {}
    for cand_name in ("locked_analytic_bal_1p5", "locked_analytic_bal_2p0"):
        tradeoff_cards[f"{cand_name}_vs_oof_ba_reference"] = build_clinical_tradeoff_card(
            [
                {
                    "cohort_id": dataset,
                    "species": species,
                    "y": yb,
                    "probs_base": ref_p,
                    "calls_base_oof": ref_c,
                    "probs_cand": probs_by_preset[cand_name],
                    "calls_cand": calls_by_preset[cand_name],
                }
            ],
            baseline_label="oof_ba_reference",
            candidate_label=cand_name,
            min_cohorts_per_species=1,
        )

    uq_report: Optional[Dict[str, Any]] = None
    if X_uq_train is not None and X_uq_test is not None:
        Xtr_u = np.asarray(X_uq_train, dtype=np.float64)
        Xte_u = np.asarray(X_uq_test, dtype=np.float64)
        if (
            Xtr_u.ndim == 2
            and Xte_u.ndim == 2
            and Xtr_u.shape[0] >= 4
            and Xtr_u.shape[1] > 0
            and Xte_u.shape[0] == yb.size
        ):
            uq = gp_uq.MultiKernelGPApplicabilityUQ(
                allow_conformal_rescaling=False,
                random_state=42,
            ).fit(Xtr_u)
            triage = uq.predict_triage(Xte_u)
            tiers = np.asarray(triage["tier"], dtype=object)
            sigmas = np.asarray(triage["sigma_gp"], dtype=np.float64)
            ref_err = (ref_c > 0.5) != yb
            strat = gp_uq.summarize_uq_stratification(sigmas, ref_err.astype(np.float64))

            abstention_by_preset: Dict[str, Any] = {}
            for pname in ("oof_ba_reference", "locked_analytic_bal_1p5", "locked_analytic_bal_2p0"):
                p_vec = probs_by_preset[pname]
                c_vec = calls_by_preset[pname]
                slice_out: Dict[str, Any] = {}
                for sname, smask in (
                    ("all_called", np.ones(yb.size, dtype=bool)),
                    ("defer_ood", tiers != "out_of_domain"),
                    ("in_domain_only", tiers == "in_domain"),
                ):
                    cov = float(np.mean(smask))
                    if int(np.sum(smask)) == 0:
                        slice_out[sname] = {
                            "coverage": 0.0,
                            "n_covered": 0,
                            "ba": None,
                            "vme": None,
                            "me": None,
                        }
                    else:
                        ms = _binary_vector_metrics(yb[smask], p_vec[smask], c_vec[smask])
                        slice_out[sname] = {
                            "coverage": round(cov, 6),
                            "n_covered": int(ms["n"]),
                            "ba": round(float(ms["ba"]), 6) if math.isfinite(ms["ba"]) else None,
                            "vme": round(float(ms["vme"]), 6) if math.isfinite(ms["vme"]) else None,
                            "me": round(float(ms["me"]), 6) if math.isfinite(ms["me"]) else None,
                        }
                abstention_by_preset[pname] = slice_out

            uq_report = {
                "schema": triage["schema"],
                "role": gp_uq.GP_UQ_ROLE,
                "conformal_rescaling_allowed": bool(triage["conformal_rescaling_allowed"]),
                "uq_fingerprint": uq.state_fingerprint(),
                "tier_counts": dict(triage["tier_counts"]),
                "oof_reference_error_stratification": strat,
                "abstention_slices": abstention_by_preset,
            }

    return {
        "schema": "grm-selective-triage-suite-v1",
        "n_train": int(P_tr.shape[0]),
        "n_test": int(yb.size),
        "n_input_views": int(P_tr.shape[1]),
        "presets": preset_reports,
        "tradeoff_cards": tradeoff_cards,
        "gp_applicability_uq": uq_report,
    }
