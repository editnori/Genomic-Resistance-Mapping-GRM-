"""Zero-ID export sanitization and strict verification for public JSON/Markdown reports."""

from __future__ import annotations

from collections import Counter
import math
import re
from typing import Any

# Patterns matching sample, run, study, assembly, and portal isolate identifiers
# that must never appear in shareable zero-ID public reports.
# Uses alphanumeric boundaries (?<![A-Za-z0-9])/(?![A-Za-z0-9]) rather than \b
# so identifiers glued to underscores (e.g. "cohort_SAMN...") are also caught.
_FORBIDDEN_ID_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("biosample", re.compile(r"(?<![A-Za-z0-9])SAM[NED]A?\d{5,}(?![A-Za-z0-9])", re.IGNORECASE)),
    ("sra_ena_run_or_sample", re.compile(r"(?<![A-Za-z0-9])[SED]R[RSXP]\d{5,}(?![A-Za-z0-9])", re.IGNORECASE)),
    ("bioproject", re.compile(r"(?<![A-Za-z0-9])PRJ[NED][A-Z]\d{3,}(?![A-Za-z0-9])", re.IGNORECASE)),
    ("assembly_accession", re.compile(r"(?<![A-Za-z0-9])GC[AF]_\d{6,}(?:\.\d+)?(?![A-Za-z0-9])", re.IGNORECASE)),
    # BV-BRC / PATRIC portal genome IDs:
    # - 3..7 digit taxon ID with 3..6 digit suffix (e.g. 562.12345), OR
    # - 5..7 digit taxon ID with 1..6 digit suffix (e.g. 990001.11) to avoid
    #   colliding with ordinary decimal measurements like 340.5 or 99.12.
    (
        "bvbrc_genome_id",
        re.compile(
            r"(?<![A-Za-z0-9])(?<!\d\.)(?<!GC[AF]_)(?:\d{3,7}\.\d{3,6}|\d{5,7}\.\d{1,6})(?![A-Za-z0-9]|\.\d)",
            re.IGNORECASE,
        ),
    ),
)

# Short-suffix portal genome IDs (e.g. 562.11 or 1280.4) recognized when paired
# with portal/genome/isolate text context (including Markdown wrappers and
# multi-ID lists) or identifier field names.
_PORTAL_ID_CORE = r"(?<![A-Za-z0-9])(?<!\d\.)(?<!GC[AF]_)\d{3,7}\.\d{1,6}(?![A-Za-z0-9]|\.\d)"
_MD_WRAP = r"['\"`*_~]*"
_OPEN_WRAP = r"[ \t'\"`*_~\(\[\{<]*"
_CLOSE_WRAP = r"[ \t'\"`*_~\)\]\}>]*"
_LINE_BULLET = r"(?:\r?\n[ \t]*(?:[-*+][ \t]+)?)?"
_CONTEXTUAL_PORTAL_LABEL = (
    r"(?<![A-Za-z0-9])(?:"
    r"portal(?:[\s_-]+genomes?)?(?:[\s_-]*ids?)?|"
    r"genomes?(?:[\s_-]*ids?)?|"
    r"bv[\s_-]*brc(?:[\s_-]*(?:genomes?[\s_-]*)?ids?)?|"
    r"patric(?:[\s_-]*(?:genomes?[\s_-]*)?ids?)?|"
    r"isolates?(?:[\s_-]*ids?)?|"
    r"samples?(?:[\s_-]*ids?)?|"
    r"strains?(?:[\s_-]*ids?)?|"
    r"accessions?"
    r")"
    rf"{_MD_WRAP}[ \t]*(?:[:=#|]{_OPEN_WRAP}{_LINE_BULLET}{_OPEN_WRAP}|[ \t]+{_OPEN_WRAP})"
)
_CONTEXTUAL_LIST_ITEM = (
    r"(?:"
    r"SAM[NED]A?\d{5,}(?![A-Za-z0-9])|"
    r"[SED]R[RSXP]\d{5,}(?![A-Za-z0-9])|"
    r"PRJ[NED][A-Z]\d{3,}(?![A-Za-z0-9])|"
    r"GC[AF]_\d{6,}(?:\.\d+)?(?![A-Za-z0-9])|"
    + _PORTAL_ID_CORE
    + r")"
)
_PORTAL_LIST_SEP = (
    rf"{_CLOSE_WRAP}"
    rf"(?:"
    rf"[,;/](?:[ \t]*(?:(?:and|or)\b|&))?(?:\r?\n[ \t]*(?:[-*+][ \t]+)?)?"
    rf"|(?:\b(?:and|or)\b|&)"
    rf"|\r?\n[ \t]*[-*+][ \t]+"
    rf")"
    rf"{_OPEN_WRAP}"
)
_CONTEXTUAL_PORTAL_LIST_RE = re.compile(
    rf"(?P<prefix>{_CONTEXTUAL_PORTAL_LABEL})"
    rf"(?P<ids>{_CONTEXTUAL_LIST_ITEM}(?:{_PORTAL_LIST_SEP}{_CONTEXTUAL_LIST_ITEM})*)",
    re.IGNORECASE,
)
_STRICT_PORTAL_FIELD_ID_RE = re.compile(_PORTAL_ID_CORE, re.IGNORECASE)
_ID_SUFFIX_ATTACHED_RE = re.compile(r"(?<=[A-Za-z0-9])ID(s?)(?=$|[^A-Za-z0-9])")
_ID_SUFFIX_SEPARATE_RE = re.compile(r"(?<![A-Za-z0-9])ID(s?)(?=$|[^A-Za-z0-9])")
_CAMEL_ACRONYM_RE = re.compile(r"([A-Z]+)([A-Z][a-z])")
_CAMEL_BOUNDARY_RE = re.compile(r"([a-z0-9])([A-Z])")
_BV_BRC_NORMALIZE_RE = re.compile(r"(?:^|_)bv_brc(?=$|_)")
_PORTAL_ID_FIELD_NAMES = frozenset(
    {
        "portal",
        "portals",
        "portal_id",
        "portal_ids",
        "portal_genome",
        "portal_genomes",
        "portal_genome_id",
        "portal_genome_ids",
        "genome",
        "genomes",
        "genome_id",
        "genome_ids",
        "bvbrc",
        "bvbrc_id",
        "bvbrc_ids",
        "bvbrc_genome",
        "bvbrc_genome_id",
        "bvbrc_genome_ids",
        "patric",
        "patric_id",
        "patric_ids",
        "patric_genome",
        "patric_genome_id",
        "patric_genome_ids",
        "isolate",
        "isolates",
        "isolate_id",
        "isolate_ids",
        "sample",
        "samples",
        "sample_id",
        "sample_ids",
        "strain",
        "strains",
        "strain_id",
        "strain_ids",
        "accession",
        "accessions",
    }
)

REDACTED_TOKEN = "[REDACTED_ID]"


class ZeroIdViolationError(ValueError):
    """Raised when a strict zero-ID check detects forbidden accession/sample strings.

    Never embeds raw matched identifier values in its exception message so
    rejected accessions cannot leak into stderr or logs.
    """

    def __init__(self, findings: list[tuple[str, str]]) -> None:
        counts = Counter(kind for kind, _ in findings)
        self.total_matches: int = len(findings)
        self.match_counts: dict[str, int] = dict(sorted(counts.items()))
        self.kinds: tuple[str, ...] = tuple(sorted(counts))
        summary = ", ".join(f"{kind}={cnt}" for kind, cnt in self.match_counts.items())
        super().__init__(
            f"zero-ID export violation ({self.total_matches} matches): {summary}"
        )


def _normalize_field_name(field_name: str) -> str:
    s = field_name.strip()
    s = _ID_SUFFIX_ATTACHED_RE.sub(r"_id\1", s)
    s = _ID_SUFFIX_SEPARATE_RE.sub(r"id\1", s)
    s = _CAMEL_ACRONYM_RE.sub(r"\1_\2", s)
    s = _CAMEL_BOUNDARY_RE.sub(r"\1_\2", s)
    low = re.sub(r"[\s\-]+", "_", s).lower().strip("_")
    low = re.sub(r"_+", "_", low)
    low = _BV_BRC_NORMALIZE_RE.sub(
        lambda m: "_bvbrc" if m.group(0).startswith("_") else "bvbrc", low
    )
    return low


def _is_portal_id_field(field_name: str | None) -> bool:
    if not field_name:
        return False
    low = _normalize_field_name(field_name)
    return (
        low in _PORTAL_ID_FIELD_NAMES
        or low.endswith(
            (
                "_genome_id",
                "_genome_ids",
                "_portal_id",
                "_portal_ids",
                "_bvbrc_id",
                "_bvbrc_ids",
                "_patric_id",
                "_patric_ids",
                "_isolate_id",
                "_isolate_ids",
                "_sample_id",
                "_sample_ids",
                "_strain_id",
                "_strain_ids",
            )
        )
    )


def _numeric_portal_id_text(obj: Any, field_name: str | None) -> str | None:
    """Return string form if ``obj`` is a finite numeric value inside an ID field."""
    if not _is_portal_id_field(field_name):
        return None
    if isinstance(obj, bool) or not isinstance(obj, (int, float)):
        return None
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return str(obj)


def find_forbidden_ids(text: str, *, field_name: str | None = None) -> list[tuple[str, str]]:
    """Return all ``(kind, matched_token)`` forbidden identifier occurrences in ``text``."""
    found: list[tuple[str, str]] = []
    seen_spans: set[tuple[int, int]] = set()
    for kind, pattern in _FORBIDDEN_ID_PATTERNS:
        for match in pattern.finditer(text):
            span = match.span()
            seen_spans.add(span)
            found.append((kind, match.group(0)))
    for match in _CONTEXTUAL_PORTAL_LIST_RE.finditer(text):
        ids_start, ids_end = match.span("ids")
        for id_match in _STRICT_PORTAL_FIELD_ID_RE.finditer(text, ids_start, ids_end):
            span = id_match.span()
            if span not in seen_spans:
                seen_spans.add(span)
                found.append(("bvbrc_genome_id", id_match.group(0)))
    if _is_portal_id_field(field_name):
        for match in _STRICT_PORTAL_FIELD_ID_RE.finditer(text):
            span = match.span()
            if span not in seen_spans:
                seen_spans.add(span)
                found.append(("bvbrc_genome_id", match.group(0)))
    return found


def sanitize_text(
    text: str,
    *,
    replacement: str = REDACTED_TOKEN,
    field_name: str | None = None,
) -> str:
    """Replace every forbidden BioSample/SRA/BioProject/assembly/genome ID in ``text``."""
    cleaned = _CONTEXTUAL_PORTAL_LIST_RE.sub(
        lambda m: (
            f"{m.group('prefix')}"
            f"{_STRICT_PORTAL_FIELD_ID_RE.sub(replacement, m.group('ids'))}"
        ),
        text,
    )
    for _, pattern in _FORBIDDEN_ID_PATTERNS:
        cleaned = pattern.sub(replacement, cleaned)
    if _is_portal_id_field(field_name):
        cleaned = _STRICT_PORTAL_FIELD_ID_RE.sub(replacement, cleaned)
    return cleaned


def sanitize_payload(
    obj: Any,
    *,
    replacement: str = REDACTED_TOKEN,
    _field_name: str | None = None,
) -> Any:
    """Recursively sanitize every string key and value inside a JSON-compatible object.

    Raises :class:`ValueError` if two distinct dictionary keys sanitize to the
    same key (preventing silent record loss).
    """
    if isinstance(obj, str):
        return sanitize_text(obj, replacement=replacement, field_name=_field_name)
    num_text = _numeric_portal_id_text(obj, _field_name)
    if num_text is not None and find_forbidden_ids(num_text, field_name=_field_name):
        return replacement
    if isinstance(obj, list):
        return [
            sanitize_payload(item, replacement=replacement, _field_name=_field_name)
            for item in obj
        ]
    if isinstance(obj, tuple):
        return [
            sanitize_payload(item, replacement=replacement, _field_name=_field_name)
            for item in obj
        ]
    if isinstance(obj, dict):
        out: dict[str, Any] = {}
        for k, v in obj.items():
            raw_key = str(k)
            clean_key = sanitize_text(raw_key, replacement=replacement)
            if clean_key in out:
                raise ValueError(
                    "zero-ID sanitization key collision: distinct dictionary keys "
                    "redacted to the same output key; anonymize keys before exporting"
                )
            out[clean_key] = sanitize_payload(
                v, replacement=replacement, _field_name=raw_key
            )
        return out
    return obj


def _collect_payload_findings(
    obj: Any,
    out: list[tuple[str, str]],
    *,
    field_name: str | None = None,
) -> None:
    if isinstance(obj, str):
        out.extend(find_forbidden_ids(obj, field_name=field_name))
    elif (num_text := _numeric_portal_id_text(obj, field_name)) is not None:
        out.extend(find_forbidden_ids(num_text, field_name=field_name))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            key_str = str(k)
            out.extend(find_forbidden_ids(key_str))
            _collect_payload_findings(v, out, field_name=key_str)
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            _collect_payload_findings(item, out, field_name=field_name)


def assert_zero_id_payload(obj: Any) -> None:
    """Fail closed with :class:`ZeroIdViolationError` if ``obj`` contains forbidden IDs.

    Walks decoded keys and values directly rather than scanning JSON-escaped
    text so Unicode escapes cannot obscure identifier boundaries.
    """
    findings: list[tuple[str, str]] = []
    _collect_payload_findings(obj, findings)
    if findings:
        raise ZeroIdViolationError(findings)


def render_zero_id_markdown(report: dict[str, Any]) -> str:
    """Render a sanitized zero-ID Markdown summary from an audit report dictionary."""
    safe = sanitize_payload(report)
    cohort = safe.get("cohort", "unnamed_cohort")
    lines = [
        f"# Raw-Read Triage Audit: {cohort}",
        "",
    ]

    if "tmp_smx_ratio_mix" in safe and safe["tmp_smx_ratio_mix"] is not None:
        tm = safe["tmp_smx_ratio_mix"]
        lines.append("## TMP-SMX 1:19 Ratio/Unit Guard")
        lines.append(f"- Detected: `{tm.get('detected', False)}`")
        for w in tm.get("warnings", []):
            lines.append(f"- Warning: {w}")
        lines.append("")

    if "study_concentration" in safe and safe["study_concentration"] is not None:
        sc = safe["study_concentration"]
        lines.append("## Study Concentration & Host Balance Guard")
        lines.append(
            f"- Top-1 study case share: `{sc.get('top1_study_case_fraction', 0.0) * 100.0:.1f}%`; "
            f"shared-study case overlap: `{sc.get('case_control_study_overlap_fraction', 0.0) * 100.0:.1f}%`"
        )
        for w in sc.get("warnings", []):
            lines.append(f"- Warning: {w}")
        lines.append("")

    if "plasmid_triage" in safe:
        pt = safe["plasmid_triage"]
        n_conf = sum(1 for r in pt if r.get("state") == "confirmed_dropped_plasmid")
        n_trace = sum(1 for r in pt if r.get("state") == "trace_plasmid_review_flag")
        n_abs = sum(1 for r in pt if r.get("state") == "absent")
        lines.append("## Two-Tier Plasmid Triage")
        lines.append(
            f"- Confirmed dropped plasmid: `{n_conf}`; Trace review flag: `{n_trace}`; Absent: `{n_abs}`"
        )
        lines.append("")

    if "rrna_gate" in safe and safe["rrna_gate"] is not None:
        rg = safe["rrna_gate"]
        lines.append("## Drug-Gated rRNA Filter")
        lines.append(
            f"- Drug: `{rg.get('drug')}` (ribosomal=`{rg.get('drug_is_ribosomal')}`); "
            f"eligible calls: `{len(rg.get('eligible_calls', []))}`"
        )
        lines.append("")

    if "association_scan" in safe and safe["association_scan"] is not None:
        sc_a = safe["association_scan"]
        lines.append("## Association Scan (BH FDR < 0.05 + Reverse Null Check)")
        lines.append(
            f"- Forward FDR < `{sc_a.get('fdr_threshold')}`: `{sc_a.get('n_forward_fdr_significant')}`; "
            f"Reverse-control FDR < `{sc_a.get('fdr_threshold')}`: `{sc_a.get('n_reverse_ctrl_fdr_significant')}`; "
            f"Null-inflation warning: `{sc_a.get('reverse_null_inflation_warning')}`"
        )
        lines.append("")

    rendered = "\n".join(lines).rstrip() + "\n"
    assert_zero_id_payload(rendered)
    return rendered
