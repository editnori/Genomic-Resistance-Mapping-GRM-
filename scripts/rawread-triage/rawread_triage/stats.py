"""Exact stdlib-only statistics, BH FDR control, and reverse-control null checks."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Sequence


def fisher_exact_greater(cases_pos: int, n_cases: int, ctrls_pos: int, n_ctrls: int) -> float:
    """Exact one-sided Fisher's test P(X >= cases_pos) for case enrichment.

    Uses ``math.comb`` directly so the test requires zero third-party packages.
    """
    if n_cases < 0 or n_ctrls < 0:
        raise ValueError("group totals must be non-negative")
    if not (0 <= cases_pos <= n_cases) or not (0 <= ctrls_pos <= n_ctrls):
        raise ValueError("positive counts must lie within [0, group_total]")
    if n_cases == 0 or n_ctrls == 0:
        return 1.0

    total = n_cases + n_ctrls
    k_pos = cases_pos + ctrls_pos
    denom = math.comb(total, k_pos)
    if denom == 0:
        return 1.0

    upper = min(n_cases, k_pos)
    num = 0
    for x in range(cases_pos, upper + 1):
        rem = k_pos - x
        if 0 <= rem <= n_ctrls:
            num += math.comb(n_cases, x) * math.comb(n_ctrls, rem)
    return min(1.0, max(0.0, num / denom))


def benjamini_hochberg_fdr(pvals: Sequence[float]) -> list[float]:
    """Compute Benjamini-Hochberg step-up adjusted q-values in ``[0.0, 1.0]``."""
    m = len(pvals)
    if m == 0:
        return []
    for p in pvals:
        if not math.isfinite(p) or p < 0.0 or p > 1.0:
            raise ValueError(f"p-value must be finite in [0, 1], got {p!r}")

    order = sorted(range(m), key=lambda idx: (pvals[idx], idx))
    qvals = [1.0] * m
    running_min = 1.0
    for rank_idx in range(m - 1, -1, -1):
        orig_idx = order[rank_idx]
        adjusted = min(running_min, pvals[orig_idx] * m / (rank_idx + 1))
        adjusted = min(1.0, max(0.0, adjusted))
        qvals[orig_idx] = adjusted
        running_min = adjusted
    return qvals


@dataclass(frozen=True)
class AssociationFeature:
    """Observed case/control counts for one tested feature in a concordance scan."""

    feature_id: str
    cases_pos: int
    ctrls_pos: int


@dataclass(frozen=True)
class AssociationHit:
    """Scored feature row with forward/reverse p-values, BH FDR, and explanation gate."""

    feature_id: str
    cases_pos: int
    ctrls_pos: int
    p_forward: float
    fdr_forward: float
    p_reverse: float
    fdr_reverse: float
    explained_hit: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "feature_id": self.feature_id,
            "cases_pos": self.cases_pos,
            "ctrls_pos": self.ctrls_pos,
            "p_forward": round(self.p_forward, 6),
            "fdr_forward": round(self.fdr_forward, 6),
            "p_reverse": round(self.p_reverse, 6),
            "fdr_reverse": round(self.fdr_reverse, 6),
            "explained_hit": self.explained_hit,
        }


@dataclass(frozen=True)
class AssociationScanResult:
    """BH-controlled forward scan paired with a reverse-control null rate check."""

    n_cases: int
    n_controls: int
    fdr_threshold: float
    n_tested: int
    n_forward_fdr_significant: int
    n_reverse_ctrl_fdr_significant: int
    reverse_null_inflation_warning: bool
    explained_feature_ids: tuple[str, ...]
    hits: tuple[AssociationHit, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "n_cases": self.n_cases,
            "n_controls": self.n_controls,
            "fdr_threshold": self.fdr_threshold,
            "n_tested": self.n_tested,
            "n_forward_fdr_significant": self.n_forward_fdr_significant,
            "n_reverse_ctrl_fdr_significant": self.n_reverse_ctrl_fdr_significant,
            "reverse_null_inflation_warning": self.reverse_null_inflation_warning,
            "explained_feature_ids": list(self.explained_feature_ids),
            "hits": [h.to_dict() for h in self.hits],
        }


def evaluate_association_scan(
    features: Sequence[AssociationFeature],
    n_cases: int,
    n_controls: int,
    *,
    fdr_threshold: float = 0.05,
    max_reverse_to_forward_ratio: float = 0.5,
) -> AssociationScanResult:
    """Run forward Fisher + BH FDR alongside a symmetric reverse-control null check.

    Invariants enforced:
    1. No feature with ``fdr_forward >= fdr_threshold`` is ever marked ``explained_hit``.
    2. If ``n_reverse_ctrl_fdr_significant > 0`` and reverse-control significant hits
       reach or exceed ``max_reverse_to_forward_ratio * n_forward_fdr_significant``
       (indicating clade/study/serovar background inflation),
       ``reverse_null_inflation_warning`` is set to ``True`` and hits are blocked
       from being marked ``explained_hit``.
    """
    if not (0.0 < fdr_threshold <= 1.0):
        raise ValueError(f"fdr_threshold must be in (0, 1], got {fdr_threshold!r}")
    if not features:
        return AssociationScanResult(
            n_cases=n_cases,
            n_controls=n_controls,
            fdr_threshold=fdr_threshold,
            n_tested=0,
            n_forward_fdr_significant=0,
            n_reverse_ctrl_fdr_significant=0,
            reverse_null_inflation_warning=False,
            explained_feature_ids=(),
            hits=(),
        )

    p_fwd = [
        fisher_exact_greater(f.cases_pos, n_cases, f.ctrls_pos, n_controls)
        for f in features
    ]
    p_rev = [
        fisher_exact_greater(f.ctrls_pos, n_controls, f.cases_pos, n_cases)
        for f in features
    ]
    q_fwd = benjamini_hochberg_fdr(p_fwd)
    q_rev = benjamini_hochberg_fdr(p_rev)

    n_fwd_sig = sum(1 for q in q_fwd if q < fdr_threshold)
    n_rev_sig = sum(1 for q in q_rev if q < fdr_threshold)
    null_inflated = n_rev_sig > 0 and (
        n_fwd_sig == 0 or (n_rev_sig / n_fwd_sig) >= max_reverse_to_forward_ratio
    )

    rows: list[AssociationHit] = []
    for feat, pf, qf, pr, qr in zip(features, p_fwd, q_fwd, p_rev, q_rev):
        is_explained = (qf < fdr_threshold) and (not null_inflated)
        rows.append(
            AssociationHit(
                feature_id=feat.feature_id,
                cases_pos=feat.cases_pos,
                ctrls_pos=feat.ctrls_pos,
                p_forward=pf,
                fdr_forward=qf,
                p_reverse=pr,
                fdr_reverse=qr,
                explained_hit=is_explained,
            )
        )

    rows.sort(key=lambda r: (r.fdr_forward, r.p_forward, -r.cases_pos, r.feature_id))
    explained = tuple(r.feature_id for r in rows if r.explained_hit)
    return AssociationScanResult(
        n_cases=n_cases,
        n_controls=n_controls,
        fdr_threshold=fdr_threshold,
        n_tested=len(features),
        n_forward_fdr_significant=n_fwd_sig,
        n_reverse_ctrl_fdr_significant=n_rev_sig,
        reverse_null_inflation_warning=null_inflated,
        explained_feature_ids=explained,
        hits=tuple(rows),
    )
