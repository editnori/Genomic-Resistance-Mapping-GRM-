"""Deterministic pure-Python classification and data-hygiene guards.

Separated from network, FASTQ streaming, and subprocess I/O so every triage
rule is deterministically unit-testable offline using the standard library.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any, Mapping, Sequence

DEFAULT_CONFIRMED_MIN_BREADTH = 0.85
DEFAULT_CONFIRMED_MIN_REL_DEPTH = 0.25
DEFAULT_TRACE_MIN_BREADTH = 0.10
DEFAULT_TRACE_MIN_REL_DEPTH = 0.02

DEFAULT_MIN_RRNA_AF = 0.15
DEFAULT_MIN_RRNA_ALT_READS = 6
DEFAULT_MIN_RRNA_DEPTH = 20

DEFAULT_TMP_SMX_LOW_MAX_MG_L = 4.0
DEFAULT_TMP_SMX_HIGH_MIN_MG_L = 64.0

DEFAULT_MAX_TOP1_STUDY_SHARE = 0.75
DEFAULT_MIN_SHARED_STUDY_FRACTION = 0.20
DEFAULT_MAX_HOST_TVD = 0.50

_MISSING_LABELS = frozenset({"", "unknown", "na", "n/a", "none", "null", "missing", "-", "."})


class PlasmidTriageState(str, Enum):
    """Two-tier raw-read plasmid triage state."""

    ABSENT = "absent"
    CONFIRMED_DROPPED_PLASMID = "confirmed_dropped_plasmid"
    TRACE_PLASMID_REVIEW_FLAG = "trace_plasmid_review_flag"


@dataclass(frozen=True)
class PlasmidEvidence:
    """Per-locus raw-read plasmid coverage metrics for one isolate."""

    locus: str
    coverage_breadth: float
    relative_depth: float
    assembly_present: bool = False
    mapped_reads: int = 0
    integron_scar_loci: tuple[str, ...] = ()


@dataclass(frozen=True)
class PlasmidTriageDecision:
    """Two-tier classification output for one plasmid locus."""

    locus: str
    state: PlasmidTriageState
    hard_label_flip_eligible: bool
    index_hopping_review_required: bool
    integron_scar_cooccurrence: tuple[str, ...]
    note: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "locus": self.locus,
            "state": self.state.value,
            "hard_label_flip_eligible": self.hard_label_flip_eligible,
            "index_hopping_review_required": self.index_hopping_review_required,
            "integron_scar_cooccurrence": list(self.integron_scar_cooccurrence),
            "note": self.note,
        }


def classify_plasmid_hit(
    evidence: PlasmidEvidence,
    *,
    confirmed_min_breadth: float = DEFAULT_CONFIRMED_MIN_BREADTH,
    confirmed_min_rel_depth: float = DEFAULT_CONFIRMED_MIN_REL_DEPTH,
    trace_min_breadth: float = DEFAULT_TRACE_MIN_BREADTH,
    trace_min_rel_depth: float = DEFAULT_TRACE_MIN_REL_DEPTH,
) -> PlasmidTriageDecision:
    """Classify a raw-read plasmid locus hit into confirmed, trace-review, or absent.

    - ``ConfirmedDroppedPlasmid``: absent in assembly, breadth >= 0.85 AND
      relative depth >= 0.25 of chromosomal median.
    - ``TracePlasmidReviewFlag``: absent in assembly, not confirmed, AND
      (breadth in [0.10, 0.85) OR relative depth in [0.02, 0.25)).
      Never authorizes a hard binary label flip; flags index-hopping /
      plasmid-loss review and preserves integron-scar co-occurrence annotations.
    - ``Absent``: otherwise.
    """
    scars = tuple(sorted({s.strip() for s in evidence.integron_scar_loci if s and s.strip()}))
    breadth = evidence.coverage_breadth
    rel_depth = evidence.relative_depth

    if (
        evidence.assembly_present
        or not math.isfinite(breadth)
        or not math.isfinite(rel_depth)
        or breadth < 0.0
        or rel_depth < 0.0
    ):
        return PlasmidTriageDecision(
            locus=evidence.locus,
            state=PlasmidTriageState.ABSENT,
            hard_label_flip_eligible=False,
            index_hopping_review_required=False,
            integron_scar_cooccurrence=scars,
            note="no dropped-plasmid triage event (already assembled or invalid metrics)",
        )

    if breadth >= confirmed_min_breadth - 1e-12 and rel_depth >= confirmed_min_rel_depth - 1e-12:
        scar_note = f"; integron scars: {', '.join(scars)}" if scars else ""
        return PlasmidTriageDecision(
            locus=evidence.locus,
            state=PlasmidTriageState.CONFIRMED_DROPPED_PLASMID,
            hard_label_flip_eligible=True,
            index_hopping_review_required=False,
            integron_scar_cooccurrence=scars,
            note=(
                f"confirmed dropped plasmid locus {evidence.locus} "
                f"(breadth={breadth:.2f}, rel_depth={rel_depth:.3f}{scar_note})"
            ),
        )

    in_trace_breadth = trace_min_breadth - 1e-12 <= breadth < confirmed_min_breadth - 1e-12
    in_trace_depth = trace_min_rel_depth - 1e-12 <= rel_depth < confirmed_min_rel_depth - 1e-12
    if in_trace_breadth or in_trace_depth:
        scar_note = f"; integron-scar co-occurrence: {', '.join(scars)}" if scars else ""
        return PlasmidTriageDecision(
            locus=evidence.locus,
            state=PlasmidTriageState.TRACE_PLASMID_REVIEW_FLAG,
            hard_label_flip_eligible=False,
            index_hopping_review_required=True,
            integron_scar_cooccurrence=scars,
            note=(
                f"trace plasmid review flag on {evidence.locus} "
                f"(breadth={breadth:.2f}, rel_depth={rel_depth:.3f}{scar_note}); "
                "requires index-hopping / plasmid-loss check rather than binary label flip"
            ),
        )

    return PlasmidTriageDecision(
        locus=evidence.locus,
        state=PlasmidTriageState.ABSENT,
        hard_label_flip_eligible=False,
        index_hopping_review_required=False,
        integron_scar_cooccurrence=scars,
        note=f"below trace thresholds on {evidence.locus} (breadth={breadth:.2f}, rel_depth={rel_depth:.3f})",
    )


def classify_plasmid_hits(
    evidences: Sequence[PlasmidEvidence],
    **kwargs: float,
) -> list[PlasmidTriageDecision]:
    """Classify a sequence of plasmid locus hits deterministically."""
    return [classify_plasmid_hit(ev, **kwargs) for ev in evidences]


@dataclass(frozen=True)
class RrnaTargetRange:
    """Inclusive 1-based coordinate interval on an rRNA locus."""

    rrna_locus: str
    start_pos: int
    end_pos: int


@dataclass(frozen=True)
class RrnaVariantCall:
    """Candidate multi-copy rRNA variant call from raw reads."""

    rrna_locus: str
    position: int
    ref_base: str
    alt_base: str
    allele_fraction: float
    total_depth: int
    alt_reads: int

    @property
    def label(self) -> str:
        return f"{self.ref_base.upper()}{self.position}{self.alt_base.upper()}"

    def to_dict(self) -> dict[str, Any]:
        return {
            "rrna_locus": self.rrna_locus,
            "position": self.position,
            "ref_base": self.ref_base,
            "alt_base": self.alt_base,
            "label": self.label,
            "allele_fraction": round(self.allele_fraction, 4),
            "total_depth": self.total_depth,
            "alt_reads": self.alt_reads,
        }


@dataclass(frozen=True)
class RrnaGateDecision:
    """Outcome of drug-gated ribosomal rRNA target filtering."""

    drug: str
    drug_is_ribosomal: bool
    eligible_calls: tuple[RrnaVariantCall, ...]
    rejected_non_ribosomal_drug: int
    rejected_out_of_target_range: int
    rejected_below_af_or_depth: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "drug": self.drug,
            "drug_is_ribosomal": self.drug_is_ribosomal,
            "eligible_calls": [c.to_dict() for c in self.eligible_calls],
            "rejected_non_ribosomal_drug": self.rejected_non_ribosomal_drug,
            "rejected_out_of_target_range": self.rejected_out_of_target_range,
            "rejected_below_af_or_depth": self.rejected_below_af_or_depth,
        }


def _normalize_drug_key(drug: str) -> str:
    return "".join(ch for ch in drug.strip().lower() if ch.isalnum())


def _normalize_rrna_locus(raw: str) -> str:
    compact = "".join(ch for ch in raw.strip().upper() if ch.isalnum())
    if compact.startswith("23S"):
        return "23S_RRNA"
    if compact.startswith("16S"):
        return "16S_RRNA"
    return compact


def default_rrna_targets(drug: str) -> tuple[RrnaTargetRange, ...]:
    """Return curated ribosomal rRNA target ranges for ribosomal-targeting drugs.

    Non-ribosomal drugs (TMP-SMX, fluoroquinolones, beta-lactams, etc.) always
    return an empty tuple so low-AF rRNA variants never trigger attribution.
    """
    key = _normalize_drug_key(drug)
    if key in {
        "azithromycin",
        "erythromycin",
        "clarithromycin",
        "telithromycin",
        "tilmicosin",
        "tulathromycin",
        "tylosin",
        "clindamycin",
        "lincomycin",
    }:
        return (
            RrnaTargetRange("23S_rRNA", 2040, 2110),
            RrnaTargetRange("23S_rRNA", 2600, 2625),
        )
    if key in {"linezolid", "tedizolid"}:
        return (RrnaTargetRange("23S_rRNA", 2440, 2585),)
    if key in {"amikacin", "kanamycin", "gentamicin", "tobramycin", "neomycin", "apramycin"}:
        return (RrnaTargetRange("16S_rRNA", 1400, 1500),)
    if key == "streptomycin":
        return (
            RrnaTargetRange("16S_rRNA", 500, 540),
            RrnaTargetRange("16S_rRNA", 880, 920),
        )
    if key == "spectinomycin":
        return (RrnaTargetRange("16S_rRNA", 1185, 1205),)
    if key in {"tetracycline", "doxycycline", "minocycline", "tigecycline"}:
        return (RrnaTargetRange("16S_rRNA", 960, 1065),)
    return ()


def filter_rrna_calls(
    drug: str,
    calls: Sequence[RrnaVariantCall],
    *,
    targets: Sequence[RrnaTargetRange] | None = None,
    min_af: float = DEFAULT_MIN_RRNA_AF,
    min_alt_reads: int = DEFAULT_MIN_RRNA_ALT_READS,
    min_total_depth: int = DEFAULT_MIN_RRNA_DEPTH,
) -> RrnaGateDecision:
    """Enforce drug-gated ribosomal target range and AF/depth filtering."""
    active_targets = tuple(default_rrna_targets(drug) if targets is None else targets)
    if not active_targets:
        return RrnaGateDecision(
            drug=drug,
            drug_is_ribosomal=False,
            eligible_calls=(),
            rejected_non_ribosomal_drug=len(calls),
            rejected_out_of_target_range=0,
            rejected_below_af_or_depth=0,
        )

    norm_targets = [
        (_normalize_rrna_locus(t.rrna_locus), t.start_pos, t.end_pos)
        for t in active_targets
    ]

    eligible: list[RrnaVariantCall] = []
    rejected_range = 0
    rejected_qc = 0
    for call in calls:
        loc = _normalize_rrna_locus(call.rrna_locus)
        in_range = any(
            t_loc == loc and lo <= call.position <= hi
            for t_loc, lo, hi in norm_targets
        )
        if not in_range:
            rejected_range += 1
            continue
        if (
            not math.isfinite(call.allele_fraction)
            or call.allele_fraction < min_af - 1e-12
            or call.allele_fraction > 1.0 + 1e-12
            or call.alt_reads < min_alt_reads
            or call.total_depth < min_total_depth
        ):
            rejected_qc += 1
            continue
        eligible.append(call)

    return RrnaGateDecision(
        drug=drug,
        drug_is_ribosomal=True,
        eligible_calls=tuple(eligible),
        rejected_non_ribosomal_drug=0,
        rejected_out_of_target_range=rejected_range,
        rejected_below_af_or_depth=rejected_qc,
    )


@dataclass(frozen=True)
class CodingIndelCall:
    """One coding-sequence insertion or deletion classified by frame & window."""

    gene: str
    genomic_pos: int
    codon_pos: int
    delta_bp: int
    is_in_frame: bool
    is_insertion: bool
    in_target_window: bool
    label: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def detect_coding_indels(
    gene: str,
    cds_start: int,
    cds_end: int,
    strand: str,
    variants: Sequence[tuple[int, str, str]],
    *,
    codon_window: tuple[int, int] | None = None,
    min_abs_bp: int = 3,
    max_abs_bp: int = 30,
    in_frame_only: bool = True,
    insertions_only: bool = False,
) -> list[CodingIndelCall]:
    """Detect coding-sequence indels inside ``[cds_start, cds_end]``.

    Designed to catch clinically important in-frame insertions (such as 3-6 bp
    insertions in *S. pneumoniae* ``folP`` codons 67-75) as well as frameshifts
    when ``in_frame_only=False``.

    Parameters
    ----------
    gene:
        Gene symbol or locus tag.
    cds_start, cds_end:
        Inclusive 1-based genomic coordinates of the coding sequence.
    strand:
        ``"+"`` or ``"-"``.
    variants:
        Sequence of ``(pos, ref, alt)`` haploid variant tuples (1-based).
    codon_window:
        Optional inclusive 1-based amino-acid codon window ``(start_aa, end_aa)``.
        When provided, only indels inside that codon window are returned.
    min_abs_bp, max_abs_bp:
        Inclusive absolute length bounds ``|len(alt) - len(ref)|``.
    in_frame_only:
        If ``True`` (default), return only multiples of 3 bp.
    insertions_only:
        If ``True``, return only net insertions (``delta_bp > 0``).
    """
    if strand not in ("+", "-"):
        raise ValueError(f"strand must be '+' or '-', got {strand!r}")
    if cds_end < cds_start:
        raise ValueError(f"cds_end ({cds_end}) < cds_start ({cds_start})")
    if codon_window is not None and codon_window[1] < codon_window[0]:
        raise ValueError(f"invalid codon_window {codon_window!r}")

    hits: list[CodingIndelCall] = []
    for pos, ref, alt in sorted(variants, key=lambda v: (v[0], v[1], v[2])):
        delta = len(alt) - len(ref)
        if delta == 0:
            continue
        abs_delta = abs(delta)
        if abs_delta < min_abs_bp or abs_delta > max_abs_bp:
            continue
        is_in_frame = (abs_delta % 3) == 0
        is_ins = delta > 0
        if in_frame_only and not is_in_frame:
            continue
        if insertions_only and not is_ins:
            continue

        # Trim shared VCF allele prefix and suffix so anchored deletions/complex
        # indels assign codons from the actually changed reference bases rather
        # than the retained left anchor base.
        r_str = ref.upper()
        a_str = alt.upper()
        prefix = 0
        max_pref = min(len(r_str), len(a_str))
        while prefix < max_pref and r_str[prefix] == a_str[prefix]:
            prefix += 1
        r_rem = r_str[prefix:]
        a_rem = a_str[prefix:]
        suffix = 0
        max_suf = min(len(r_rem), len(a_rem))
        while (
            suffix < max_suf
            and r_rem[len(r_rem) - 1 - suffix] == a_rem[len(a_rem) - 1 - suffix]
        ):
            suffix += 1
        r_core = r_rem[: len(r_rem) - suffix] if suffix else r_rem

        if r_core:
            changed_start = pos + prefix
            changed_end = changed_start + len(r_core) - 1
            if changed_end < cds_start or changed_start > cds_end:
                continue
            ov_start = max(changed_start, cds_start)
            ov_end = min(changed_end, cds_end)
            if strand == "+":
                codon_lo = (ov_start - cds_start) // 3 + 1
                codon_hi = (ov_end - cds_start) // 3 + 1
            else:
                codon_lo = (cds_end - ov_end) // 3 + 1
                codon_hi = (cds_end - ov_start) // 3 + 1
            aa_pos = codon_lo
        else:
            anchor_pos = pos + prefix - 1 if prefix > 0 else pos
            if anchor_pos < cds_start or anchor_pos > cds_end:
                continue
            if strand == "+":
                aa_pos = (anchor_pos - cds_start) // 3 + 1
            else:
                aa_pos = (cds_end - anchor_pos) // 3 + 1
            codon_lo = aa_pos
            codon_hi = aa_pos

        in_window = True
        if codon_window is not None:
            in_window = codon_lo <= codon_window[1] and codon_hi >= codon_window[0]
            if not in_window:
                continue

        prefix_tag = "inframe" if is_in_frame else "fs"
        label = f"{prefix_tag}_aa{aa_pos}:{delta:+d}bp"
        hits.append(
            CodingIndelCall(
                gene=gene,
                genomic_pos=pos,
                codon_pos=aa_pos,
                delta_bp=delta,
                is_in_frame=is_in_frame,
                is_insertion=is_ins,
                in_target_window=in_window,
                label=label,
            )
        )
    return hits


def is_tmp_smx_drug(drug: str) -> bool:
    """Return True when ``drug`` names trimethoprim-sulfamethoxazole."""
    low = drug.strip().lower()
    if "trimethoprim" in low and "sulfamethoxazole" in low:
        return True
    return _normalize_drug_key(drug) in {
        "tmpsmx",
        "smxtmp",
        "sxt",
        "cotrimoxazole",
        "cotrim",
        "bactrim",
    }


@dataclass(frozen=True)
class TmpSmxRatioMixResult:
    """Diagnostic result for the TMP-SMX 1:19 ratio/unit mix guard."""

    drug: str
    is_tmp_smx: bool
    n_numeric: int
    n_low_component: int
    n_high_combined: int
    n_high_mic_susceptible: int
    mixed_scale_detected: bool
    high_mic_susceptible_conflict: bool
    detected: bool
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["warnings"] = list(self.warnings)
        return d


def detect_tmp_smx_ratio_mix(
    drug: str,
    records: Sequence[Mapping[str, Any]],
    *,
    low_max_mg_l: float = DEFAULT_TMP_SMX_LOW_MAX_MG_L,
    high_min_mg_l: float = DEFAULT_TMP_SMX_HIGH_MIN_MG_L,
    min_records: int = 5,
) -> TmpSmxRatioMixResult:
    """Detect TMP-SMX 1:19 scale mixing (<=4 mg/L vs >=64 mg/L) or high-MIC S calls."""
    if not is_tmp_smx_drug(drug):
        return TmpSmxRatioMixResult(
            drug=drug,
            is_tmp_smx=False,
            n_numeric=0,
            n_low_component=0,
            n_high_combined=0,
            n_high_mic_susceptible=0,
            mixed_scale_detected=False,
            high_mic_susceptible_conflict=False,
            detected=False,
            warnings=(),
        )

    _CENSOR_ALIASES = {
        "exact": "exact",
        "=": "exact",
        "==": "exact",
        "at_most": "at_most",
        "atmost": "at_most",
        "left": "at_most",
        "<=": "at_most",
        "=<": "at_most",
        "≤": "at_most",
        "<": "at_most",
        "above": "above",
        "right": "above",
        ">=": "above",
        "=>": "above",
        "≥": "above",
        ">": "above",
    }

    def _normalize_censor_token(raw_censor: Any) -> str | None:
        if raw_censor is None:
            return None
        token = str(raw_censor).strip().lower()
        if not token:
            return None
        normalized = _CENSOR_ALIASES.get(token)
        if normalized is None:
            raise ValueError(f"unrecognized MIC censor bound: {raw_censor!r}")
        return normalized

    def _parse_mic_and_censor(rec: Mapping[str, Any]) -> tuple[float | None, str]:
        explicit_censor = _normalize_censor_token(rec.get("censor"))
        raw_mic = rec.get("mic")
        if raw_mic is None or isinstance(raw_mic, bool):
            return None, explicit_censor or "exact"
        if isinstance(raw_mic, (int, float)):
            val = float(raw_mic)
            return (
                (val if val > 0.0 and math.isfinite(val) else None),
                explicit_censor or "exact",
            )
        text = str(raw_mic).strip()
        inline_censor: str | None = None
        for sign, c_tag in (
            ("<=", "at_most"),
            ("=<", "at_most"),
            ("≤", "at_most"),
            (">=", "above"),
            ("=>", "above"),
            ("≥", "above"),
            ("==", "exact"),
            ("<", "at_most"),
            (">", "above"),
            ("=", "exact"),
        ):
            if text.startswith(sign):
                inline_censor = c_tag
                text = text[len(sign) :].strip()
                break
        if explicit_censor is not None and inline_censor is not None and explicit_censor != inline_censor:
            raise ValueError(
                f"conflicting MIC censor bounds: explicit {explicit_censor!r} vs inline {inline_censor!r}"
            )
        censor = explicit_censor or inline_censor or "exact"
        first = text.split("/", 1)[0].strip()
        try:
            val = float(first)
        except (TypeError, ValueError):
            return None, censor
        return (val if val > 0.0 and math.isfinite(val) else None), censor

    n_num = 0
    n_low = 0
    n_high = 0
    n_high_s = 0
    for rec in records:
        val, censor = _parse_mic_and_censor(rec)
        if val is None:
            continue
        n_num += 1
        if censor in {"exact", "at_most"} and val <= low_max_mg_l + 1e-12:
            n_low += 1
        if censor in {"exact", "above"} and val >= high_min_mg_l - 1e-12:
            n_high += 1
            sir = str(rec.get("reported_sir") or rec.get("clsi") or "").strip().lower()
            if sir in {"s", "susceptible"}:
                n_high_s += 1

    mixed = n_num >= max(min_records, 2) and n_low > 0 and n_high > 0
    conflict = n_high_s > 0
    warnings: list[str] = []
    if mixed:
        warnings.append(
            f"suspected TMP-SMX 1:19 scale mix: {n_low}/{n_num} records <= {low_max_mg_l:g} mg/L "
            f"coexist with {n_high}/{n_num} records >= {high_min_mg_l:g} mg/L"
        )
    if conflict:
        warnings.append(
            f"high-MIC susceptible contradiction: {n_high_s}/{n_high} records >= {high_min_mg_l:g} mg/L "
            "are labeled susceptible (S)"
        )
    return TmpSmxRatioMixResult(
        drug=drug,
        is_tmp_smx=True,
        n_numeric=n_num,
        n_low_component=n_low,
        n_high_combined=n_high,
        n_high_mic_susceptible=n_high_s,
        mixed_scale_detected=mixed,
        high_mic_susceptible_conflict=conflict,
        detected=mixed or conflict,
        warnings=tuple(warnings),
    )


@dataclass(frozen=True)
class StudyConcentrationResult:
    """Zero-ID study/BioProject concentration and host-imbalance summary."""

    n_cases: int
    n_controls: int
    n_cases_with_study: int
    n_controls_with_study: int
    top1_study_case_fraction: float
    n_shared_studies: int
    case_control_study_overlap_fraction: float
    host_distribution_tvd: float | None
    single_study_concentration_warning: bool
    low_study_overlap_warning: bool
    host_imbalance_warning: bool
    detected: bool
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["warnings"] = list(self.warnings)
        return d


def _clean_opt_label(val: Any, *, lower: bool) -> str | None:
    if val is None:
        return None
    text = str(val).strip()
    if text.lower() in _MISSING_LABELS:
        return None
    return text.lower() if lower else text


def audit_study_concentration(
    records: Sequence[Mapping[str, Any]],
    *,
    max_top1_study_share: float = DEFAULT_MAX_TOP1_STUDY_SHARE,
    min_shared_study_fraction: float = DEFAULT_MIN_SHARED_STUDY_FRACTION,
    max_host_tvd: float = DEFAULT_MAX_HOST_TVD,
    min_cases: int = 5,
) -> StudyConcentrationResult:
    """Compute top-1 study concentration, case-control study overlap, and host TVD."""
    n_cases = 0
    n_ctrls = 0
    case_studies: Counter[str] = Counter()
    ctrl_studies: Counter[str] = Counter()
    case_hosts: Counter[str] = Counter()
    ctrl_hosts: Counter[str] = Counter()

    for rec in records:
        is_case = bool(rec.get("is_case"))
        st = _clean_opt_label(rec.get("study_id") or rec.get("study"), lower=False)
        host = _clean_opt_label(rec.get("host"), lower=True)
        if is_case:
            n_cases += 1
            if st is not None:
                case_studies[st] += 1
            if host is not None:
                case_hosts[host] += 1
        else:
            n_ctrls += 1
            if st is not None:
                ctrl_studies[st] += 1
            if host is not None:
                ctrl_hosts[host] += 1

    n_cs = sum(case_studies.values())
    n_ss = sum(ctrl_studies.values())
    top1_cnt = max(case_studies.values()) if case_studies else 0
    top1_frac = top1_cnt / n_cs if n_cs > 0 else 0.0

    shared = set(case_studies) & set(ctrl_studies)
    n_cases_shared = sum(case_studies[s] for s in shared)
    overlap_frac = n_cases_shared / n_cs if n_cs > 0 else 0.0

    n_ch = sum(case_hosts.values())
    n_sh = sum(ctrl_hosts.values())
    tvd: float | None = None
    if n_ch > 0 and n_sh > 0:
        all_hosts = sorted(set(case_hosts) | set(ctrl_hosts))
        tvd = round(
            0.5 * sum(abs(case_hosts[h] / n_ch - ctrl_hosts[h] / n_sh) for h in all_hosts),
            6,
        )

    eff_min = max(min_cases, 1)
    warn_single = n_cs >= eff_min and top1_frac >= max_top1_study_share - 1e-12
    warn_overlap = n_cs >= eff_min and n_ss > 0 and overlap_frac < min_shared_study_fraction - 1e-12
    warn_host = (
        n_ch >= eff_min
        and n_sh >= eff_min
        and tvd is not None
        and tvd >= max_host_tvd - 1e-12
    )

    warnings: list[str] = []
    if warn_single:
        warnings.append(
            f"single-study concentration: top-1 study supplies {top1_frac * 100.0:.1f}% "
            f"({top1_cnt}/{n_cs}) of cases (>= {max_top1_study_share * 100.0:.1f}%)"
        )
    if warn_overlap:
        warnings.append(
            f"low case-control study overlap: {overlap_frac * 100.0:.1f}% "
            f"({n_cases_shared}/{n_cs}) of cases share a study with controls "
            f"(< {min_shared_study_fraction * 100.0:.1f}%)"
        )
    if warn_host and tvd is not None:
        warnings.append(
            f"host distribution skew: case-vs-control host TVD = {tvd:.3f} (>= {max_host_tvd:.3f})"
        )

    return StudyConcentrationResult(
        n_cases=n_cases,
        n_controls=n_ctrls,
        n_cases_with_study=n_cs,
        n_controls_with_study=n_ss,
        top1_study_case_fraction=round(top1_frac, 6),
        n_shared_studies=len(shared),
        case_control_study_overlap_fraction=round(overlap_frac, 6),
        host_distribution_tvd=tvd,
        single_study_concentration_warning=warn_single,
        low_study_overlap_warning=warn_overlap,
        host_imbalance_warning=warn_host,
        detected=warn_single or warn_overlap or warn_host,
        warnings=tuple(warnings),
    )
