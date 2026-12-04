"""Pretraining and evaluation exposure audit schema (`grm-rep-exposure-v1`).

Every pretrained foundation-model representation arm evaluated in Track B must
carry a validated `grm-rep-exposure-v1` audit record. Validation checks:

1. Model family eligibility (name-based screen; a run plan pins each allowed
   checkpoint by digest): bacterial/prokaryotic sequence or protein models
   (`esm2`, `evo2`, `prokbert`, `bacformer`) are admitted; mammalian eukaryotic
   regulatory models (`alphagenome2`) are explicitly refused across
   `model_family`, `checkpoint_id`, `training_corpus.name`, and
   `training_corpus.sources`, and disallowed taxonomic scopes are normalized
   before comparison.
2. Checkpoint identity and training corpus provenance (SHA-256 pinned), with
   strict JSON parsing refusing duplicate keys.
3. Three independent exposure axes:
   - `sequence_overlap_status`: whether evaluation genomes/proteins appeared in
     unsupervised pretraining corpora;
   - `phenotype_annotation_status`: whether AMR phenotypes or curated mutation
     catalogues influenced model weights;
   - `eval_tuning_status`: whether checkpoint, layer, prompt, or pooling choices
     were touched after inspecting evaluation outcomes.
4. Calendar-valid UTC timestamps (`YYYY-MM-DDTHH:MM:SSZ`) not after the run's
   own clock, required for `verified_disjoint`.
5. Deterministic claim-ceiling derivation: unknown or overlapping sequence
   exposure caps claims at `retrospective_only` (not
   `certified_unseen_sequence`); phenotype/catalogue exposure caps at
   `non_independent_retrospective`; evaluation-time tuning caps at
   `contaminated_exploratory`.

CLI usage:
  python3 -I scripts/point-mutations/exposure_audit.py validate AUDIT.json
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import re
import sys
from pathlib import Path
from typing import Any

FORMAT = "grm-rep-exposure-v1"

ALLOWED_MODEL_FAMILIES = frozenset({"esm2", "evo2", "prokbert", "bacformer"})

EXCLUDED_MODEL_FAMILIES = {
    "alphagenome2": (
        "AlphaGenome 2 is excluded for bacterial genomes: its mammalian eukaryotic "
        "chromatin, splicing, and regulatory track domain is incompatible with "
        "prokaryotic coding point-mutation resistance mechanisms."
    ),
    "alphagenome": (
        "AlphaGenome is excluded for bacterial genomes: mammalian eukaryotic "
        "regulatory modeling is incompatible with prokaryotic AMR."
    ),
}

DISALLOWED_TAXONOMIC_SCOPES = frozenset({"eukaryotic_only", "mammalian_only", "human_only"})

SEQUENCE_OVERLAP_STATUSES = frozenset({
    "verified_disjoint",
    "partial_overlap",
    "confirmed_overlap",
    "unknown",
})

PHENOTYPE_ANNOTATION_STATUSES = frozenset({
    "none_verified",
    "indirect_catalogue",
    "supervised_phenotype",
    "unknown",
})

EVAL_TUNING_STATUSES = frozenset({
    "frozen_preregistered",
    "outer_train_only",
    "eval_touched",
    "unknown",
})

CLAIM_CEILING_ORDER = (
    "contaminated_exploratory",
    "non_independent_retrospective",
    "retrospective_only",
    "certified_unseen_sequence",
)

CLAIM_CEILING_RANK = {name: idx + 1 for idx, name in enumerate(CLAIM_CEILING_ORDER)}

REQUIRED_TOP_KEYS = frozenset({
    "format",
    "model_family",
    "checkpoint_id",
    "checkpoint_sha256",
    "training_corpus",
    "sequence_overlap_status",
    "phenotype_annotation_status",
    "eval_tuning_status",
    "audit_evidence",
})

OPTIONAL_TOP_KEYS = frozenset({"claimed_ceiling"})
ALLOWED_TOP_KEYS = REQUIRED_TOP_KEYS | OPTIONAL_TOP_KEYS

REQUIRED_CORPUS_KEYS = frozenset({
    "name",
    "version_or_cutoff",
    "sources",
    "taxonomic_scope",
})

REQUIRED_EVIDENCE_KEYS = frozenset({
    "method",
    "checked_at_utc",
    "notes",
})

SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
GENOME_ID_SHAPE_RE = re.compile(r"\d+\.\d+")


class AuditError(ValueError):
    """Raised when an exposure audit record is missing, malformed, or ineligible."""


def _need(cond: bool, message: str) -> None:
    if not cond:
        raise AuditError(message)


def _normalize_family_key(raw: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", raw.strip().lower())


DISALLOWED_TAXONOMIC_SCOPE_KEYS = frozenset(_normalize_family_key(s) for s in DISALLOWED_TAXONOMIC_SCOPES)


def _check_excluded_family_mention(raw: str, field: str) -> None:
    norm = _normalize_family_key(raw)
    for excluded_key, reason in EXCLUDED_MODEL_FAMILIES.items():
        if excluded_key in norm:
            raise AuditError(f"{field} references excluded model family: {reason}")


def _check_no_genome_id_shape(raw: str, field: str) -> None:
    if GENOME_ID_SHAPE_RE.search(raw) is not None:
        raise AuditError(
            f"{field} contains a genome-id shape token (digits, dot, digits); dotted versions are refused"
        )


def _parse_utc_timestamp(raw: str) -> datetime:
    try:
        parsed = datetime.strptime(raw, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
    except ValueError as exc:
        raise AuditError(
            "audit_evidence.checked_at_utc must be a valid ISO-8601 UTC timestamp "
            "(YYYY-MM-DDTHH:MM:SSZ) or 'unverified'"
        ) from exc
    canonical = (
        f"{parsed.year:04d}-{parsed.month:02d}-{parsed.day:02d}"
        f"T{parsed.hour:02d}:{parsed.minute:02d}:{parsed.second:02d}Z"
    )
    _need(
        raw == canonical,
        "audit_evidence.checked_at_utc must use zero-padded ISO-8601 UTC (YYYY-MM-DDTHH:MM:SSZ)",
    )
    return parsed


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise AuditError("JSON object contains a duplicate key")
        out[key] = val
    return out


def loads_json_strict(text: str) -> Any:
    """Parse JSON while refusing repeated keys in any object."""
    return json.loads(text, object_pairs_hook=_reject_duplicate_keys)


def _require_nonempty_str(value: Any, field: str, max_len: int = 256) -> str:
    _need(isinstance(value, str), f"{field} must be a string")
    stripped = value.strip()
    _need(bool(stripped) and len(stripped) <= max_len, f"{field} must be a non-empty string (<= {max_len} chars)")
    return stripped


def derive_claim_ceiling(
    sequence_overlap_status: str,
    phenotype_annotation_status: str,
    eval_tuning_status: str,
) -> tuple[str, list[str]]:
    """Derive the maximum permissible interpretive claim and capping reasons."""
    _need(
        isinstance(sequence_overlap_status, str) and sequence_overlap_status in SEQUENCE_OVERLAP_STATUSES,
        f"invalid sequence_overlap_status; allowed: {sorted(SEQUENCE_OVERLAP_STATUSES)}",
    )
    _need(
        isinstance(phenotype_annotation_status, str) and phenotype_annotation_status in PHENOTYPE_ANNOTATION_STATUSES,
        f"invalid phenotype_annotation_status; allowed: {sorted(PHENOTYPE_ANNOTATION_STATUSES)}",
    )
    _need(
        isinstance(eval_tuning_status, str) and eval_tuning_status in EVAL_TUNING_STATUSES,
        f"invalid eval_tuning_status; allowed: {sorted(EVAL_TUNING_STATUSES)}",
    )

    reasons: list[str] = []
    if eval_tuning_status == "eval_touched":
        reasons.append("eval_tuning_status is eval_touched: evaluation outcomes touched model selection")
    elif eval_tuning_status == "unknown":
        reasons.append("eval_tuning_status is unknown: evaluation-time selection provenance unverified")

    if phenotype_annotation_status == "supervised_phenotype":
        reasons.append("phenotype_annotation_status is supervised_phenotype: weights trained on AMR labels")
    elif phenotype_annotation_status == "indirect_catalogue":
        reasons.append("phenotype_annotation_status is indirect_catalogue: resistance catalogue exposure")
    elif phenotype_annotation_status == "unknown":
        reasons.append("phenotype_annotation_status is unknown: phenotype supervision exposure unverified")

    if sequence_overlap_status == "confirmed_overlap":
        reasons.append("sequence_overlap_status is confirmed_overlap: evaluation sequences overlap pretraining")
    elif sequence_overlap_status == "partial_overlap":
        reasons.append("sequence_overlap_status is partial_overlap: partial pretraining sequence overlap")
    elif sequence_overlap_status == "unknown":
        reasons.append("sequence_overlap_status is unknown: pretraining overlap unaudited")

    if eval_tuning_status in ("eval_touched", "unknown"):
        return "contaminated_exploratory", reasons
    if phenotype_annotation_status in ("indirect_catalogue", "supervised_phenotype", "unknown"):
        return "non_independent_retrospective", reasons
    if sequence_overlap_status in ("unknown", "partial_overlap", "confirmed_overlap"):
        return "retrospective_only", reasons
    return "certified_unseen_sequence", reasons


def validate_exposure_audit(
    record: Any,
    *,
    now_utc: datetime | None = None,
) -> dict[str, Any]:
    """Strictly validate a `grm-rep-exposure-v1` audit dict and return a normalized copy."""
    _need(isinstance(record, dict), "exposure audit record must be a JSON object")

    if now_utc is None:
        ref_now = datetime.now(timezone.utc)
    else:
        _need(
            isinstance(now_utc, datetime) and now_utc.tzinfo is not None,
            "now_utc must be a timezone-aware datetime",
        )
        ref_now = now_utc.astimezone(timezone.utc)

    keys = set(record.keys())
    missing = sorted(REQUIRED_TOP_KEYS - keys)
    extra = sorted(keys - ALLOWED_TOP_KEYS)
    _need(not missing, f"exposure audit missing required keys: {missing}")
    _need(not extra, f"exposure audit contains unlisted keys ({len(extra)})")

    _need(record["format"] == FORMAT, f"exposure audit format must be {FORMAT!r}")

    raw_family = _require_nonempty_str(record["model_family"], "model_family", max_len=64)
    _check_excluded_family_mention(raw_family, "model_family")
    _need(
        raw_family in ALLOWED_MODEL_FAMILIES,
        f"unsupported model_family; allowed: {sorted(ALLOWED_MODEL_FAMILIES)}",
    )

    checkpoint_id = _require_nonempty_str(record["checkpoint_id"], "checkpoint_id", max_len=256)
    _check_excluded_family_mention(checkpoint_id, "checkpoint_id")
    _check_no_genome_id_shape(checkpoint_id, "checkpoint_id")
    checkpoint_sha256 = record["checkpoint_sha256"]
    _need(
        isinstance(checkpoint_sha256, str) and bool(SHA256_RE.fullmatch(checkpoint_sha256)),
        "checkpoint_sha256 must be a 64-character lowercase hexadecimal SHA-256 digest",
    )

    corpus = record["training_corpus"]
    _need(isinstance(corpus, dict), "training_corpus must be a JSON object")
    c_keys = set(corpus.keys())
    _need(
        c_keys == REQUIRED_CORPUS_KEYS,
        f"training_corpus keys must be {sorted(REQUIRED_CORPUS_KEYS)} "
        f"(missing {len(REQUIRED_CORPUS_KEYS - c_keys)}, extra {len(c_keys - REQUIRED_CORPUS_KEYS)})",
    )
    corpus_name = _require_nonempty_str(corpus["name"], "training_corpus.name")
    _check_excluded_family_mention(corpus_name, "training_corpus.name")
    _check_no_genome_id_shape(corpus_name, "training_corpus.name")
    corpus_ver = _require_nonempty_str(corpus["version_or_cutoff"], "training_corpus.version_or_cutoff", max_len=128)
    _check_no_genome_id_shape(corpus_ver, "training_corpus.version_or_cutoff")
    sources = corpus["sources"]
    _need(isinstance(sources, list) and len(sources) > 0, "training_corpus.sources must be a non-empty list")
    norm_sources = [_require_nonempty_str(s, f"training_corpus.sources[{i}]", max_len=128) for i, s in enumerate(sources)]
    for i, src in enumerate(norm_sources):
        _check_excluded_family_mention(src, f"training_corpus.sources[{i}]")
        _check_no_genome_id_shape(src, f"training_corpus.sources[{i}]")
    tax_scope = _require_nonempty_str(corpus["taxonomic_scope"], "training_corpus.taxonomic_scope", max_len=64)
    _check_no_genome_id_shape(tax_scope, "training_corpus.taxonomic_scope")
    norm_scope = _normalize_family_key(tax_scope)
    _need(
        norm_scope not in DISALLOWED_TAXONOMIC_SCOPE_KEYS,
        "training_corpus.taxonomic_scope is incompatible with bacterial genomes",
    )

    seq_status = record["sequence_overlap_status"]
    pheno_status = record["phenotype_annotation_status"]
    tune_status = record["eval_tuning_status"]
    _need(
        isinstance(seq_status, str) and seq_status in SEQUENCE_OVERLAP_STATUSES,
        f"invalid sequence_overlap_status; allowed: {sorted(SEQUENCE_OVERLAP_STATUSES)}",
    )
    _need(
        isinstance(pheno_status, str) and pheno_status in PHENOTYPE_ANNOTATION_STATUSES,
        f"invalid phenotype_annotation_status; allowed: {sorted(PHENOTYPE_ANNOTATION_STATUSES)}",
    )
    _need(
        isinstance(tune_status, str) and tune_status in EVAL_TUNING_STATUSES,
        f"invalid eval_tuning_status; allowed: {sorted(EVAL_TUNING_STATUSES)}",
    )

    evidence = record["audit_evidence"]
    _need(isinstance(evidence, dict), "audit_evidence must be a JSON object")
    e_keys = set(evidence.keys())
    _need(
        e_keys == REQUIRED_EVIDENCE_KEYS,
        f"audit_evidence keys must be {sorted(REQUIRED_EVIDENCE_KEYS)} "
        f"(missing {len(REQUIRED_EVIDENCE_KEYS - e_keys)}, extra {len(e_keys - REQUIRED_EVIDENCE_KEYS)})",
    )
    ev_method = _require_nonempty_str(evidence["method"], "audit_evidence.method", max_len=256)
    _check_no_genome_id_shape(ev_method, "audit_evidence.method")
    ev_checked = evidence["checked_at_utc"]
    _need(
        isinstance(ev_checked, str),
        "audit_evidence.checked_at_utc must be ISO-8601 UTC (YYYY-MM-DDTHH:MM:SSZ) or 'unverified'",
    )
    if ev_checked == "unverified":
        _need(
            seq_status != "verified_disjoint",
            "verified_disjoint sequence_overlap_status requires a checked_at_utc timestamp",
        )
    else:
        parsed_ts = _parse_utc_timestamp(ev_checked)
        _need(
            parsed_ts <= ref_now,
            "audit_evidence.checked_at_utc is after the run clock",
        )
    ev_notes = evidence["notes"]
    _need(isinstance(ev_notes, str) and len(ev_notes) <= 1024, "audit_evidence.notes must be a string (<= 1024 chars)")
    _check_no_genome_id_shape(ev_notes, "audit_evidence.notes")

    derived, reasons = derive_claim_ceiling(seq_status, pheno_status, tune_status)

    if "claimed_ceiling" in record:
        claimed = record["claimed_ceiling"]
        _need(
            isinstance(claimed, str) and claimed in CLAIM_CEILING_RANK,
            f"invalid claimed_ceiling; allowed: {list(CLAIM_CEILING_ORDER)}",
        )
        _need(
            CLAIM_CEILING_RANK[claimed] <= CLAIM_CEILING_RANK[derived],
            f"claimed_ceiling {claimed!r} exceeds derived claim ceiling {derived!r} ({'; '.join(reasons)})",
        )
        effective_ceiling = claimed
    else:
        effective_ceiling = derived

    return {
        "format": FORMAT,
        "model_family": raw_family,
        "checkpoint_id": checkpoint_id,
        "checkpoint_sha256": checkpoint_sha256,
        "training_corpus": {
            "name": corpus_name,
            "version_or_cutoff": corpus_ver,
            "sources": norm_sources,
            "taxonomic_scope": tax_scope,
        },
        "sequence_overlap_status": seq_status,
        "phenotype_annotation_status": pheno_status,
        "eval_tuning_status": tune_status,
        "audit_evidence": {
            "method": ev_method,
            "checked_at_utc": ev_checked,
            "notes": ev_notes,
        },
        "derived_claim_ceiling": derived,
        "effective_claim_ceiling": effective_ceiling,
        "claim_ceiling_rank": CLAIM_CEILING_RANK[effective_ceiling],
        "claim_ceiling_reasons": reasons,
    }


def summarize_audit_for_report(validated: dict[str, Any]) -> dict[str, Any]:
    """Compact zero-ID audit block embedded inside `grm-rep-compare-v1` reports."""
    return {
        "format": validated["format"],
        "model_family": validated["model_family"],
        "checkpoint_id": validated["checkpoint_id"],
        "checkpoint_sha256": validated["checkpoint_sha256"],
        "training_corpus_name": validated["training_corpus"]["name"],
        "training_corpus_version": validated["training_corpus"]["version_or_cutoff"],
        "sequence_overlap_status": validated["sequence_overlap_status"],
        "phenotype_annotation_status": validated["phenotype_annotation_status"],
        "eval_tuning_status": validated["eval_tuning_status"],
        "derived_claim_ceiling": validated["derived_claim_ceiling"],
        "effective_claim_ceiling": validated["effective_claim_ceiling"],
    }


def min_claim_ceiling(ceilings: list[str]) -> str:
    """Return the strictest (lowest-rank) claim ceiling across combined arms."""
    _need(bool(ceilings), "ceilings must be non-empty")
    for c in ceilings:
        _need(isinstance(c, str) and c in CLAIM_CEILING_RANK, "unknown claim ceiling")
    return min(ceilings, key=lambda c: CLAIM_CEILING_RANK[c])


def load_and_validate(
    path: str | Path,
    *,
    now_utc: datetime | None = None,
) -> dict[str, Any]:
    """Load an exposure audit JSON file (refusing duplicate keys) and validate it."""
    p = Path(path)
    try:
        text = p.read_text(encoding="utf-8")
        raw = loads_json_strict(text)
    except AuditError:
        raise
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise AuditError(f"cannot read exposure audit {p}: {type(exc).__name__}") from exc
    return validate_exposure_audit(raw, now_utc=now_utc)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="exposure_audit.py", description="Validate grm-rep-exposure-v1 records.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("validate", help="Validate a JSON audit record and print normalized summary.")
    v.add_argument("path", help="Path to exposure audit JSON file.")
    args = ap.parse_args(argv)
    try:
        validated = load_and_validate(args.path)
    except AuditError as exc:
        msg = " ".join(str(exc).splitlines())
        print(f"exposure_audit.py: refused: {msg}", file=sys.stderr)
        return 1
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError, RecursionError) as exc:
        print(f"exposure_audit.py: refused: input/output error ({type(exc).__name__})", file=sys.stderr)
        return 1
    print(json.dumps(validated, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
