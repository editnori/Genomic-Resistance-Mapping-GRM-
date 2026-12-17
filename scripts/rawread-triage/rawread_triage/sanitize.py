"""Zero-ID export sanitization and strict verification for public JSON/Markdown reports."""

from __future__ import annotations

import json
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
    ("bvbrc_genome_id", re.compile(r"(?<![A-Za-z0-9.])\d{3,7}\.\d{3,6}(?![A-Za-z0-9.])")),
)

REDACTED_TOKEN = "[REDACTED_ID]"


class ZeroIdViolationError(ValueError):
    """Raised when a strict zero-ID check detects forbidden accession/sample strings."""

    def __init__(self, findings: list[tuple[str, str]]) -> None:
        self.findings = findings
        summary = ", ".join(f"{kind}:{val}" for kind, val in findings[:8])
        super().__init__(f"zero-ID export violation ({len(findings)} matches): {summary}")


def find_forbidden_ids(text: str) -> list[tuple[str, str]]:
    """Return all ``(kind, matched_token)`` forbidden identifier occurrences in ``text``."""
    found: list[tuple[str, str]] = []
    for kind, pattern in _FORBIDDEN_ID_PATTERNS:
        for match in pattern.finditer(text):
            found.append((kind, match.group(0)))
    return found


def sanitize_text(text: str, *, replacement: str = REDACTED_TOKEN) -> str:
    """Replace every forbidden BioSample/SRA/BioProject/assembly/genome ID in ``text``."""
    cleaned = text
    for _, pattern in _FORBIDDEN_ID_PATTERNS:
        cleaned = pattern.sub(replacement, cleaned)
    return cleaned


def sanitize_payload(obj: Any, *, replacement: str = REDACTED_TOKEN) -> Any:
    """Recursively sanitize every string key and value inside a JSON-compatible object."""
    if isinstance(obj, str):
        return sanitize_text(obj, replacement=replacement)
    if isinstance(obj, list):
        return [sanitize_payload(item, replacement=replacement) for item in obj]
    if isinstance(obj, tuple):
        return [sanitize_payload(item, replacement=replacement) for item in obj]
    if isinstance(obj, dict):
        return {
            sanitize_text(str(k), replacement=replacement): sanitize_payload(
                v, replacement=replacement
            )
            for k, v in obj.items()
        }
    return obj


def assert_zero_id_payload(obj: Any) -> None:
    """Fail closed with :class:`ZeroIdViolationError` if ``obj`` contains forbidden IDs."""
    serialized = obj if isinstance(obj, str) else json.dumps(obj, sort_keys=True)
    findings = find_forbidden_ids(serialized)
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
