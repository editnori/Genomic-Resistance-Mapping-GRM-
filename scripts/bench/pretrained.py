"""Pretrained AMR tool parsing, genome_calls.jsonl, and split projection.

This module scores calls produced by a caller-supplied runner; no published AMR
tool CLI is executed here (executors wait for a run plan ruled on by the lead).
Pretrained execution deduplicates by (species_slug, FASTA SHA-256) content
digest so identical FASTA assemblies under distinct genome IDs run once and
project calls to all matching IDs, while a single genome_id pointing to two
conflicting file paths stops on conflict.

Every tool output parser requires an explicit caller-supplied finished-run mark
carrying `run_completed=True`, integer exit code `0`, and the output's byte
count and SHA-256 (`FinishedRunMark` / `make_finished_run_mark`). This draft
takes no mark itself because it runs no tool; parsers only check the mark the
caller hands in. Without that mark, with a missing, `None`, non-integer, or
nonzero exit code, with a mark lacking a byte count or SHA-256 digest, on output
bytes differing from the caller-supplied mark (including row-boundary cuts or
byte edits relative to that mark), or on empty, missing-trailing-newline,
mid-row/JSON cut, malformed, or disallowed-status output, every call is
`failure` and not `S`. Unsupported endpoints, `no_call`, `I` (intermediate),
and runtime failures are not mapped to Susceptible (`S`).
"""

from __future__ import annotations

import csv
import functools
import io
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from scripts.bench.protocol import (
    ADAPTERS_DIR,
    AdapterSpec,
    BenchError,
    MODE_PRETRAINED,
    SELECTION_ROLE_INTERNAL_CV,
    SHA256_HEX_RE,
    TIER_UNSUPPORTED,
    VALID_CALLS,
    VALID_SELECTION_ROLES,
    load_adapter,
    load_fold_file,
    read_i_record_ids,
    refuse_repo_path,
    require,
    resolve_dataset_in_m,
    sha256_bytes,
    sha256_file,
    shown_value,
    validate_external_cohort,
    validate_genome_call_record,
)
from scripts.bench.vocab import DRUGS_RS, load_vocabulary

# Multi-drug proxy call combination precedence:
# 1. Any explicit R -> R (resistant determinant takes precedence over incomplete coverage/I).
# 2. Else any failure -> failure.
# 3. Else any no_call -> no_call.
# 4. Else any unsupported -> unsupported.
# 5. Else any I -> I (never mapped to S).
# 6. Else all S -> S.
_CALL_PRECEDENCE = {"R": 5, "failure": 4, "no_call": 3, "unsupported": 2, "I": 1, "S": 0}


def combine_proxy_calls(calls: list[tuple[str, str | None]]) -> tuple[str, str | None]:
    """Deterministically combine calls across multiple mapped tool_drugs (e.g., proxy rules).

    Each item is (call, reason). Returns (combined_call, combined_reason).
    Never maps failure, no_call, unsupported, or I to S.
    """
    require(len(calls) >= 1, "combine_proxy_calls requires at least one call")
    for c, _ in calls:
        require(c in _CALL_PRECEDENCE, f"combine_proxy_calls: invalid call {c!r}")
    best_call, best_reason = max(calls, key=lambda item: _CALL_PRECEDENCE[item[0]])
    if best_call in ("failure", "no_call", "unsupported", "I") and not best_reason:
        best_reason = f"proxy_{best_call}"
    return best_call, best_reason


# ------------------------------------------------------------------ genome_calls.jsonl I/O


def _os_failure(exc: OSError) -> str:
    """An OS error as a file stop prints it: the error's type and its plain reason. The error's own text names the
    path, so it never prints."""
    reason = exc.strerror if isinstance(exc.strerror, str) and exc.strerror.strip() else "os error"
    return f"{type(exc).__name__}: {reason}"


def write_genome_calls_jsonl(path: Path | str, records: list[dict[str, Any]]) -> int:
    """Validate and write canonical genome_calls.jsonl records outside the repository root.

    An OS error on the folder or the file stops with the error's type and plain reason, and no part of the path."""
    p = refuse_repo_path(path, "genome_calls.jsonl")
    failure = ""
    try:
        p.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        failure = _os_failure(exc)
    # Raised after its block, so the stop keeps no link to the error, whose text names the path.
    require(not failure, f"genome_calls.jsonl cannot be written ({failure})")
    validated = [validate_genome_call_record(dict(r)) for r in records]
    # Refuse a repeated (species_slug, genome_id, reading, tool_drug) key. The key holds the genome ID, so the stop
    # names both records by their places in `records`.
    first_place: dict[tuple[str, str, str, str], int] = {}
    for place, r in enumerate(validated, 1):
        key = (r["species_slug"], r["genome_id"], r["reading"], r["tool_drug"])
        if key in first_place:
            raise BenchError(
                f"duplicate genome_calls.jsonl key: record {place} repeats the key of record {first_place[key]}"
            )
        first_place[key] = place
    validated.sort(key=lambda r: (r["species_slug"], r["genome_id"], r["reading"], r["tool_drug"]))
    lines = [
        json.dumps(r, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False) for r in validated
    ]
    tmp = p.with_name(p.name + ".tmp")
    try:
        tmp.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
        os.replace(tmp, p)
    except OSError as exc:
        failure = _os_failure(exc)
    require(not failure, f"genome_calls.jsonl cannot be written ({failure})")
    return len(validated)


def read_genome_calls_jsonl(path: Path | str) -> list[dict[str, Any]]:
    """Read and strictly validate every record in a genome_calls.jsonl file.

    A file that is not UTF-8 text stops with no byte of it, and an OS error on the file stops with the error's type
    and plain reason, and no part of the path."""
    p = Path(path)
    records: list[dict[str, Any]] = []
    first_line: dict[tuple[str, str, str, str], int] = {}
    failure = ""
    try:
        with p.open("r", encoding="utf-8") as fh:
            for lineno, raw in enumerate(fh, 1):
                line = raw.strip()
                if not line:
                    continue
                bad_json = False
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    bad_json = True
                # The parser's error holds the line, so the stop gives the line number alone, and is raised after
                # its block so it keeps no link to that error.
                require(not bad_json, f"genome_calls.jsonl line {lineno}: invalid JSON")
                validate_genome_call_record(rec)
                key = (rec["species_slug"], rec["genome_id"], rec["reading"], rec["tool_drug"])
                # The key holds the genome ID, so the stop names both lines by number.
                if key in first_line:
                    raise BenchError(
                        f"genome_calls.jsonl line {lineno}: duplicate call record, same key as line {first_line[key]}"
                    )
                first_line[key] = lineno
                records.append(rec)
    except UnicodeDecodeError:
        failure = "is not UTF-8 text"
    except OSError as exc:
        failure = f"cannot be read ({_os_failure(exc)})"
    # The codec's error holds the bytes it read, and an OS error's text names the path, so the stop is raised after
    # its block and keeps no link to either. The codec decodes the file in blocks, not lines, so the stop gives no
    # line number.
    require(not failure, f"genome_calls.jsonl {failure}")
    return records


# ------------------------------------------------------------------ unique-FASTA execution


@dataclass(frozen=True)
class GenomeTask:
    genome_id: str
    species_slug: str
    fasta_path: Path


def deduplicate_genomes(tasks: list[GenomeTask]) -> list[GenomeTask]:
    """Deduplicate genome-drug pairs down to one task per unique genome_id.

    Verifies that a repeated genome_id never points to conflicting species or
    conflicting resolved FASTA paths (even when two distinct files hold equal bytes).
    The stop gives the count of conflicting genome IDs, never an ID or a path.
    """
    by_id: dict[str, GenomeTask] = {}
    conflicting: set[str] = set()
    for t in tasks:
        if t.genome_id in by_id:
            prev = by_id[t.genome_id]
            if prev.species_slug != t.species_slug or prev.fasta_path.resolve() != t.fasta_path.resolve():
                conflicting.add(t.genome_id)
            continue
        by_id[t.genome_id] = t
    require(not conflicting, f"conflicting FASTA/species for {len(conflicting)} genome ID(s)")
    return sorted(by_id.values(), key=lambda t: (t.species_slug, t.genome_id))


def run_pretrained_unique_genomes(
    adapter: AdapterSpec,
    tasks: list[GenomeTask],
    runner: Callable[[AdapterSpec, GenomeTask], list[dict[str, Any]]],
    out_jsonl: Path | str,
    *,
    reading: str | None = None,
) -> dict[str, Any]:
    """Run a caller-supplied pretrained runner ONCE per unique (species_slug, FASTA SHA-256).

    Identical FASTA bytes under multiple distinct genome_ids execute the runner
    once and map the validated call records to every matching genome_id. A single
    genome_id pointing to two distinct file paths stops on conflict.
    If `runner` raises an exception, explicit `failure` records are written for
    every affected genome_id and all relevant tool drugs (never silent S).
    """
    require(adapter.mode == MODE_PRETRAINED, f"{adapter.tool}: expected pretrained adapter, got {adapter.mode!r}")
    use_reading = reading or adapter.primary_reading
    require(use_reading in adapter.manifest["readings"], f"{adapter.tool}: unknown reading {use_reading!r}")
    refuse_repo_path(out_jsonl, "genome_calls.jsonl")

    unique_tasks = deduplicate_genomes(tasks)
    all_records: list[dict[str, Any]] = []
    fasta_hashes: dict[str, str] = {}
    groups_by_content: dict[tuple[str, str], list[GenomeTask]] = {}
    missing = sum(1 for task in unique_tasks if not task.fasta_path.is_file())
    require(not missing, f"missing FASTA for {missing} genome ID(s)")
    for task in unique_tasks:
        digest = sha256_file(task.fasta_path)
        fasta_hashes[task.genome_id] = digest
        groups_by_content.setdefault((task.species_slug, digest), []).append(task)

    # Tool drugs relevant for each species (for explicit failure accounting).
    species_tool_drugs: dict[str, list[str]] = {}
    for (sp, _cd), entry in adapter.species_support.items():
        if entry.support_tier != TIER_UNSUPPORTED:
            species_tool_drugs.setdefault(sp, []).extend(entry.tool_drugs)
    species_tool_drugs = {sp: sorted(set(tds)) for sp, tds in species_tool_drugs.items()}

    failed_genomes = 0
    unique_fasta_runs = 0

    for (species_slug, _digest), group in sorted(
        groups_by_content.items(),
        key=lambda item: (item[0][0], item[1][0].genome_id, item[0][1]),
    ):
        rep_task = group[0]
        unique_fasta_runs += 1
        try:
            recs = runner(adapter, rep_task)
        except Exception as exc:  # noqa: BLE001
            reason = f"runtime_failure:{type(exc).__name__}"
            tds = species_tool_drugs.get(species_slug) or ["__genome__"]
            for member in group:
                failed_genomes += 1
                for td in tds:
                    all_records.append({
                        "genome_id": member.genome_id,
                        "species_slug": member.species_slug,
                        "reading": use_reading,
                        "tool_drug": td,
                        "call": "failure",
                        "reason": reason,
                    })
            continue

        require(isinstance(recs, list), "runner must return a list of genome call records")
        validated_rep: list[dict[str, Any]] = []
        for rec in recs:
            validate_genome_call_record(rec)
            require(rec["genome_id"] == rep_task.genome_id, "runner emitted mismatched genome_id")
            require(rec["species_slug"] == rep_task.species_slug, "runner emitted mismatched species_slug")
            require(
                rec["reading"] == use_reading,
                f"runner emitted mismatched reading {rec['reading']!r}; expected {use_reading!r}",
            )
            validated_rep.append(rec)
        for member in group:
            for rec in validated_rep:
                mapped = dict(rec)
                mapped["genome_id"] = member.genome_id
                all_records.append(mapped)

    n_written = write_genome_calls_jsonl(out_jsonl, all_records)
    return {
        "tool": adapter.tool,
        "reading": use_reading,
        "input_tasks": len(tasks),
        "unique_genome_ids": len(unique_tasks),
        "unique_genomes_run": unique_fasta_runs,
        "unique_fasta_runs": unique_fasta_runs,
        "failed_genomes": failed_genomes,
        "records_written": n_written,
        "unique_fasta_sha256_count": len(set(fasta_hashes.values())),
    }


# ------------------------------------------------------------------ parser guard helpers


@functools.lru_cache(maxsize=16)
def _cached_adapter(tool: str) -> AdapterSpec:
    return load_adapter(tool, adapters_dir=ADAPTERS_DIR)


def _unsupported_reason_for_tool_drug(tool: str, species_slug: str, tool_drug: str) -> str | None:
    """Return an explicit unsupported reason if (species_slug, tool_drug) is unsupported by `tool`."""
    spec = _cached_adapter(tool)
    supported_species = {
        sp for (sp, _), entry in spec.species_support.items() if entry.support_tier != TIER_UNSUPPORTED
    }
    if species_slug not in supported_species:
        return f"{tool}_unsupported_species:{species_slug}"
    td_low = tool_drug.strip().lower()
    known_tds = {e.tool_drug.lower() for e in spec.drug_map}
    if td_low not in known_tds:
        return f"{tool}_unsupported_drug:{tool_drug}"
    supported_tds_for_sp = {
        td.lower()
        for (sp, _), entry in spec.species_support.items()
        if sp == species_slug and entry.support_tier != TIER_UNSUPPORTED
        for td in entry.tool_drugs
    }
    if td_low not in supported_tds_for_sp:
        return f"{tool}_unsupported_pair:{species_slug}:{tool_drug}"
    return None


def _failure_records(
    genome_id: str,
    species_slug: str,
    reading: str,
    expected_tool_drugs: list[str],
    reason: str,
) -> list[dict[str, Any]]:
    return [
        {
            "genome_id": genome_id,
            "species_slug": species_slug,
            "reading": reading,
            "tool_drug": td,
            "call": "failure",
            "reason": reason,
        }
        for td in sorted(set(expected_tool_drugs))
    ]


# Short named allow-lists of success words (matched after `.strip().lower()`)
# for the 5 JSON status fields. Any other word maps to `failure`.
_COMMON_SUCCESS_STATUS_WORDS = frozenset({
    "ok",
    "pass",
    "passed",
    "success",
    "succeeded",
    "complete",
    "completed",
})
RESFINDER_TOP_STATUS_ALLOWLIST = _COMMON_SUCCESS_STATUS_WORDS
TBPROFILER_TOP_STATUS_ALLOWLIST = _COMMON_SUCCESS_STATUS_WORDS
MYKROBE_TOP_STATUS_ALLOWLIST = _COMMON_SUCCESS_STATUS_WORDS
RESFINDER_ENTRY_STATUS_ALLOWLIST = _COMMON_SUCCESS_STATUS_WORDS
TBPROFILER_QC_STATUS_ALLOWLIST = _COMMON_SUCCESS_STATUS_WORDS

_RESFINDER_ENTRY_UNSUPPORTED_WORDS = frozenset({"unsupported", "not_supported", "n/a"})
_RESFINDER_ENTRY_INTERMEDIATE_WORDS = frozenset({"i", "intermediate", "reduced_susceptibility"})
_RESFINDER_ENTRY_NO_CALL_WORDS = frozenset({"no_call", "uncalled", "partial"})
_RESFINDER_ENTRY_CALL_WORDS = frozenset({"r", "s", "resistant", "susceptible", "sensitive"})


@dataclass(frozen=True)
class FinishedRunMark:
    """Caller-supplied finished-run completion mark handed to a parser.

    Carries exit status together with the output's byte count and SHA-256 so
    parsers refuse missing marks, marks lacking an exit code or digest, and
    output bytes that differ from the mark the caller hands in. This draft
    takes no mark itself because it runs no tool.
    """

    run_completed: bool
    exit_code: int
    output_byte_count: int | None
    output_sha256: str | None


def make_finished_run_mark(
    output: str | bytes | Path,
    *,
    exit_code: int = 0,
    run_completed: bool = True,
) -> FinishedRunMark:
    """Build a FinishedRunMark carrying exact output byte count and SHA-256."""
    if isinstance(output, Path):
        raw = output.read_bytes()
    elif isinstance(output, bytes):
        raw = output
    elif isinstance(output, str):
        raw = output.encode("utf-8")
    else:
        raise BenchError(f"unsupported tool output type for finished mark: {type(output).__name__}")
    return FinishedRunMark(
        run_completed=run_completed,
        exit_code=exit_code,
        output_byte_count=len(raw),
        output_sha256=sha256_bytes(raw),
    )


def _check_finished_run_mark(
    output_text: Any,
    run_completed: bool,
    exit_code: int | None,
    *,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
) -> str | None:
    if finished_mark is not None:
        if isinstance(finished_mark, FinishedRunMark):
            m_completed: Any = finished_mark.run_completed
            m_exit: Any = finished_mark.exit_code
            m_bytes: Any = finished_mark.output_byte_count
            m_sha: Any = finished_mark.output_sha256
        elif isinstance(finished_mark, dict):
            m_completed = finished_mark.get("run_completed")
            m_exit = finished_mark.get("exit_code")
            m_bytes = finished_mark.get("output_byte_count", finished_mark.get("byte_count"))
            m_sha = finished_mark.get("output_sha256", finished_mark.get("sha256"))
        else:
            return "invalid_finished_run_mark"
        if m_exit is not None and (isinstance(m_exit, bool) or not isinstance(m_exit, int)):
            return f"tool_non_integer_exit_code:{type(m_exit).__name__}"
        if exit_code is not None and (isinstance(exit_code, bool) or not isinstance(exit_code, int)):
            return f"tool_non_integer_exit_code:{type(exit_code).__name__}"
        if m_bytes is not None and (isinstance(m_bytes, bool) or not isinstance(m_bytes, int)):
            return "finished_mark_missing_byte_count"
        if output_byte_count is not None and (
            isinstance(output_byte_count, bool) or not isinstance(output_byte_count, int)
        ):
            return "finished_mark_missing_byte_count"
        if exit_code is not None and m_exit is not None and exit_code != m_exit:
            return "conflicting_finished_run_mark"
        if output_byte_count is not None and m_bytes is not None and output_byte_count != m_bytes:
            return "conflicting_finished_run_mark"
        if output_sha256 is not None and m_sha is not None and output_sha256 != m_sha:
            return "conflicting_finished_run_mark"
        eff_completed = m_completed
        eff_exit = m_exit if exit_code is None else exit_code
        eff_bytes = m_bytes if output_byte_count is None else output_byte_count
        eff_sha = m_sha if output_sha256 is None else output_sha256
    else:
        eff_completed = run_completed
        eff_exit = exit_code
        eff_bytes = output_byte_count
        eff_sha = output_sha256

    if eff_exit is not None:
        if isinstance(eff_exit, bool) or not isinstance(eff_exit, int):
            return f"tool_non_integer_exit_code:{type(eff_exit).__name__}"
        if eff_exit != 0:
            return f"tool_nonzero_exit:{eff_exit}"
    if eff_completed is not True:
        return "tool_run_not_completed"
    if eff_exit is None:
        return "finished_mark_missing_exit_code"
    if eff_bytes is None or isinstance(eff_bytes, bool) or not isinstance(eff_bytes, int) or eff_bytes < 0:
        return "finished_mark_missing_byte_count"
    if not isinstance(eff_sha, str) or not SHA256_HEX_RE.fullmatch(eff_sha):
        return "finished_mark_missing_or_invalid_sha256"
    if isinstance(output_text, bytes):
        raw_bytes = output_text
    elif isinstance(output_text, str):
        raw_bytes = output_text.encode("utf-8")
    else:
        return "invalid_tool_output_type"
    if len(raw_bytes) != eff_bytes:
        return "output_byte_count_mismatch"
    if sha256_bytes(raw_bytes) != eff_sha:
        return "output_sha256_mismatch"
    return None


def _parse_tsv_strict(
    tsv_text: str,
    required_cols: tuple[str, ...],
    alt_required_cols: tuple[tuple[str, ...], ...] = (),
) -> tuple[list[str], list[dict[str, str]]] | str:
    """Strictly parse a TSV tool output; return an error reason string on empty, cut-short, or malformed input."""
    if not isinstance(tsv_text, str) or not tsv_text.strip():
        return "empty_tool_output"
    if not tsv_text.endswith("\n"):
        return "truncated_tsv_no_trailing_newline"
    try:
        rows_raw = list(csv.reader(io.StringIO(tsv_text), delimiter="\t"))
    except csv.Error:
        return "malformed_tsv_syntax"
    if not rows_raw or not rows_raw[0]:
        return "empty_tsv_header"
    header = rows_raw[0]
    if len(set(header)) != len(header):
        return "duplicate_tsv_header_column"
    header_set = set(header)
    for col in required_cols:
        if col not in header_set:
            return f"missing_required_tsv_column:{col}"
    for group in alt_required_cols:
        if not any(col in header_set for col in group):
            return f"missing_required_tsv_column:{'/'.join(group)}"
    rows: list[dict[str, str]] = []
    for cells in rows_raw[1:]:
        if len(cells) != len(header):
            return "truncated_or_malformed_tsv_row"
        rows.append(dict(zip(header, cells)))
    return header, rows


def _reject_nonfinite_json(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant: {token}")


def _parse_json_strict(
    json_text: str,
    *,
    allowed_top_statuses: frozenset[str],
) -> dict[str, Any] | str:
    """Strictly parse a JSON tool output; return an error reason string on empty, cut-short, or error JSON.

    When a top-level `status` key is present, its `.strip().lower()` value MUST
    appear in `allowed_top_statuses`; any other word (or blank/non-string value)
    maps to `failure`. An absent top-level `status` key keeps today's reading.
    """
    if not isinstance(json_text, str) or not json_text.strip():
        return "empty_tool_output"
    try:
        doc = json.loads(json_text, parse_constant=_reject_nonfinite_json)
    except (json.JSONDecodeError, ValueError, TypeError):
        return "malformed_or_truncated_json"
    if not isinstance(doc, dict):
        return "json_root_not_object"
    if doc.get("error") or doc.get("errors") or doc.get("traceback"):
        return "tool_reported_error"
    if "status" in doc:
        raw_status = doc["status"]
        if not isinstance(raw_status, str) or not raw_status.strip():
            return "tool_reported_blank_or_invalid_status"
        status = raw_status.strip().lower()
        if status not in allowed_top_statuses:
            return f"tool_reported_status:{status}"
    return doc


# ------------------------------------------------------------------ 7 pretrained output parsers


def parse_amrfinderplus_tsv(
    tsv_text: str,
    genome_id: str,
    species_slug: str,
    expected_tool_drugs: list[str],
    reading: str = "tool_default",
    *,
    run_completed: bool = False,
    exit_code: int | None = None,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
    catalog_v2: bool = False,
    species_symbol_overrides: dict[tuple[str, str], tuple[str, ...]] | None = None,
) -> list[dict[str, Any]]:
    """Parse AMRFinderPlus TSV output into canonical genome_calls records.

    Requires a caller-supplied finished-run mark with clean exit code `0` and
    matching output byte count and SHA-256. Missing marks, marks lacking an exit
    code or digest, output bytes differing from the caller-supplied mark, empty
    output, missing trailing newline, mid-row cuts, or error output yield
    `failure`; partial hits yield `no_call`; unsupported species/drug pairs
    yield `unsupported`; intermediate markers yield `I`.
    """
    require(
        reading in ("tool_default", "tool_default_intact", "genes_core", "genes_all_scopes"),
        f"unknown amrfinderplus reading: {reading!r}",
    )
    mark_err = _check_finished_run_mark(
        tsv_text,
        run_completed,
        exit_code,
        output_byte_count=output_byte_count,
        output_sha256=output_sha256,
        finished_mark=finished_mark,
    )
    if mark_err is not None:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, mark_err)

    parsed = _parse_tsv_strict(
        tsv_text,
        required_cols=("Scope", "Method", "Class", "Subclass"),
        alt_required_cols=(("Element type", "Type"), ("Element subtype", "Subtype")),
    )
    if isinstance(parsed, str):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"amrfinderplus_{parsed}")
    _, rows = parsed

    r_tokens: set[str] = set()
    fail_tokens: set[str] = set()
    no_call_tokens: set[str] = set()
    unsup_tokens: set[str] = set()
    i_tokens: set[str] = set()

    for row in rows:
        etype = (row.get("Element type") or row.get("Type") or "").strip().upper()
        scope = (row.get("Scope") or "").strip().lower()
        method = (row.get("Method") or "").strip().upper()
        subtype = (row.get("Element subtype") or row.get("Subtype") or "").strip().upper()

        row_tokens: set[str] = set()
        for col in ("Subclass", "Class"):
            val = (row.get(col) or "").strip()
            if val:
                for tok in val.split("/"):
                    t = tok.strip().upper()
                    if t:
                        row_tokens.add(t)
                        if catalog_v2:
                            row_tokens.add(t.replace("_", " "))
                row_tokens.add(val.upper())
                if catalog_v2:
                    row_tokens.add(val.upper().replace("_", " "))
        if catalog_v2 and species_symbol_overrides:
            sym = (row.get("Element symbol") or row.get("Gene symbol") or "").strip()
            if sym:
                for extra_td in species_symbol_overrides.get((species_slug, sym), ()):
                    et = extra_td.strip().upper()
                    if et:
                        row_tokens.add(et)
                        row_tokens.add(et.replace("_", " "))

        if etype in ("ERROR", "FAILURE", "FAILED") or method in ("ERROR", "FAILURE", "FAILED"):
            if row_tokens:
                fail_tokens |= row_tokens
                continue
            return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "amrfinderplus_error_row")

        if etype in ("UNSUPPORTED", "NOT_SUPPORTED") or method in ("UNSUPPORTED", "NOT_SUPPORTED") or subtype in ("UNSUPPORTED", "NOT_SUPPORTED"):
            unsup_tokens |= row_tokens
            continue

        if etype != "AMR":
            continue

        if scope and scope not in ("core", "plus"):
            if row_tokens:
                fail_tokens |= row_tokens
            continue

        if reading in ("tool_default", "tool_default_intact", "genes_core") and scope != "core":
            continue
        if reading == "genes_all_scopes" and scope not in ("core", "plus"):
            continue
        if reading in ("genes_core", "genes_all_scopes") and (subtype == "POINT" or method == "POINTX"):
            continue

        if subtype in ("INTERMEDIATE", "I", "REDUCED_SUSCEPTIBILITY") or method in ("INTERMEDIATE", "I", "REDUCED_SUSCEPTIBILITY"):
            i_tokens |= row_tokens
            continue

        if method in ("NO_CALL", "UNCALLED", "INCOMPLETE") or subtype == "NO_CALL":
            no_call_tokens |= row_tokens
            continue

        if "PARTIAL_CONTIG_END" in method:
            no_call_tokens |= row_tokens
            continue

        if reading == "tool_default_intact" and ("PARTIAL" in method or "INTERNAL_STOP" in method):
            no_call_tokens |= row_tokens
            continue

        r_tokens |= row_tokens

    out: list[dict[str, Any]] = []
    for td in sorted(set(expected_tool_drugs)):
        unsup = _unsupported_reason_for_tool_drug("amrfinderplus", species_slug, td)
        tdu = td.upper().replace("_", " ") if catalog_v2 else td.upper()
        if unsup is not None:
            rec: dict[str, Any] = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": unsup,
            }
        elif tdu in r_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "R",
            }
        elif tdu in fail_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "amrfinderplus_row_failure",
            }
        elif tdu in no_call_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "amrfinderplus_partial_or_no_call",
            }
        elif tdu in unsup_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": "amrfinderplus_row_unsupported",
            }
        elif tdu in i_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "I",
                "reason": "amrfinderplus_intermediate",
            }
        else:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "S",
            }
        out.append(rec)
    return out


def parse_resfinder_json(
    json_text: str,
    genome_id: str,
    species_slug: str,
    expected_tool_drugs: list[str],
    reading: str = "pheno_default",
    *,
    run_completed: bool = False,
    exit_code: int | None = None,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Parse ResFinder/PointFinder v4 JSON output into canonical genome_calls records."""
    require(reading in ("pheno_default", "acquired_only"), f"unknown resfinder reading: {reading!r}")
    mark_err = _check_finished_run_mark(
        json_text,
        run_completed,
        exit_code,
        output_byte_count=output_byte_count,
        output_sha256=output_sha256,
        finished_mark=finished_mark,
    )
    if mark_err is not None:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, mark_err)

    doc = _parse_json_strict(json_text, allowed_top_statuses=RESFINDER_TOP_STATUS_ALLOWLIST)
    if isinstance(doc, str):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"resfinder_{doc}")

    phenos = doc.get("phenotypes")
    if not isinstance(phenos, dict) or len(phenos) == 0:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, "resfinder_missing_or_empty_phenotypes"
        )

    out: list[dict[str, Any]] = []
    for td in sorted(set(expected_tool_drugs)):
        unsup = _unsupported_reason_for_tool_drug("resfinder_pointfinder", species_slug, td)
        if unsup is not None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": unsup,
            })
            continue

        if td in phenos:
            entry = phenos[td]
        elif td.lower() in phenos:
            entry = phenos[td.lower()]
        else:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "drug_absent_in_resfinder_output",
            })
            continue

        if not isinstance(entry, dict):
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "malformed_resfinder_phenotype_entry",
            })
            continue

        amr_res = entry.get("amr_resistant")
        if entry.get("error") or entry.get("errors"):
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "resfinder_entry_failure",
            })
            continue

        entry_outcome: tuple[str, str] | None = None
        if "status" in entry:
            raw_st = entry["status"]
            if not isinstance(raw_st, str) or not raw_st.strip():
                entry_outcome = ("failure", "resfinder_entry_blank_or_invalid_status")
            else:
                st = raw_st.strip().lower()
                if st in _RESFINDER_ENTRY_UNSUPPORTED_WORDS:
                    entry_outcome = ("unsupported", "resfinder_species_or_drug_unsupported")
                elif st in _RESFINDER_ENTRY_INTERMEDIATE_WORDS:
                    entry_outcome = ("I", "resfinder_intermediate")
                elif st in _RESFINDER_ENTRY_NO_CALL_WORDS:
                    entry_outcome = ("no_call", "resfinder_partial_or_no_call")
                elif st not in RESFINDER_ENTRY_STATUS_ALLOWLIST:
                    entry_outcome = ("failure", f"resfinder_entry_status:{st}")
        if entry_outcome is None:
            for extra_key in ("call", "phenotype"):
                if extra_key in entry and entry[extra_key] is not None:
                    raw_ev = entry[extra_key]
                    if not isinstance(raw_ev, str) or not raw_ev.strip():
                        entry_outcome = ("failure", f"resfinder_entry_blank_or_invalid_{extra_key}")
                        break
                    ev = raw_ev.strip().lower()
                    if ev in _RESFINDER_ENTRY_UNSUPPORTED_WORDS:
                        entry_outcome = ("unsupported", "resfinder_species_or_drug_unsupported")
                        break
                    if ev in _RESFINDER_ENTRY_INTERMEDIATE_WORDS:
                        entry_outcome = ("I", "resfinder_intermediate")
                        break
                    if ev in _RESFINDER_ENTRY_NO_CALL_WORDS:
                        entry_outcome = ("no_call", "resfinder_partial_or_no_call")
                        break
                    if ev not in RESFINDER_ENTRY_STATUS_ALLOWLIST and ev not in _RESFINDER_ENTRY_CALL_WORDS:
                        entry_outcome = ("failure", f"resfinder_entry_{extra_key}:{ev}")
                        break
        if entry_outcome is not None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": entry_outcome[0],
                "reason": entry_outcome[1],
            })
            continue
        if entry.get("amr_species_relevant") is False:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": "resfinder_species_or_drug_unsupported",
            })
            continue
        if isinstance(amr_res, str) and amr_res.strip().lower() in _RESFINDER_ENTRY_INTERMEDIATE_WORDS:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "I",
                "reason": "resfinder_intermediate",
            })
            continue
        if entry.get("partial") is True or amr_res is None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "resfinder_partial_or_no_call",
            })
            continue
        if not isinstance(amr_res, bool):
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": f"invalid_resfinder_amr_resistant:{amr_res!r}",
            })
            continue

        if reading == "acquired_only":
            has_acq = bool(entry.get("seq_regions") or entry.get("acquired_resistant"))
            is_r = has_acq
        else:
            is_r = amr_res
        out.append({
            "genome_id": genome_id,
            "species_slug": species_slug,
            "reading": reading,
            "tool_drug": td,
            "call": "R" if is_r else "S",
        })
    return out


def parse_card_rgi_tsv(
    tsv_text: str,
    genome_id: str,
    species_slug: str,
    expected_tool_drugs: list[str],
    reading: str = "strict_perfect",
    *,
    run_completed: bool = False,
    exit_code: int | None = None,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Parse CARD RGI main TSV output into canonical genome_calls records."""
    require(
        reading in ("strict_perfect", "strict_perfect_no_efflux", "perfect_only"),
        f"unknown card_rgi reading: {reading!r}",
    )
    mark_err = _check_finished_run_mark(
        tsv_text,
        run_completed,
        exit_code,
        output_byte_count=output_byte_count,
        output_sha256=output_sha256,
        finished_mark=finished_mark,
    )
    if mark_err is not None:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, mark_err)

    parsed = _parse_tsv_strict(
        tsv_text,
        required_cols=("ORF_ID", "Cut_Off", "Drug Class", "Resistance Mechanism", "Antibiotic"),
    )
    if isinstance(parsed, str):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"card_rgi_{parsed}")
    _, rows = parsed

    allowed_cutoffs = {"Perfect"} if reading == "perfect_only" else {"Perfect", "Strict"}
    r_tokens: set[str] = set()
    fail_tokens: set[str] = set()
    no_call_tokens: set[str] = set()
    unsup_tokens: set[str] = set()
    i_tokens: set[str] = set()

    for row in rows:
        cutoff = (row.get("Cut_Off") or "").strip()
        cutoff_low = cutoff.lower()
        mech = (row.get("Resistance Mechanism") or "").strip().lower()
        row_tokens: set[str] = set()
        for col in ("Antibiotic", "Drug Class"):
            val = (row.get(col) or "").strip()
            if val:
                for tok in val.split(";"):
                    t = tok.strip().lower()
                    if t:
                        row_tokens.add(t)

        if cutoff_low in ("error", "failed", "failure"):
            if row_tokens:
                fail_tokens |= row_tokens
                continue
            return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "card_rgi_error_row")

        if cutoff_low in ("unsupported", "not_supported"):
            unsup_tokens |= row_tokens
            continue

        if cutoff_low in ("i", "intermediate", "reduced_susceptibility") or mech in ("intermediate", "reduced susceptibility"):
            i_tokens |= row_tokens
            continue

        if cutoff_low in ("nudged", "partial", "incomplete", "no_call", "uncalled"):
            no_call_tokens |= row_tokens
            continue

        if cutoff not in allowed_cutoffs:
            continue

        if reading == "strict_perfect_no_efflux" and mech == "antibiotic efflux":
            continue

        pct_len_raw = (row.get("Percentage Length of Reference Sequence") or "").strip()
        if pct_len_raw:
            try:
                pct_len = float(pct_len_raw)
            except ValueError:
                fail_tokens |= row_tokens
                continue
            if not math.isfinite(pct_len) or pct_len < 0.0:
                fail_tokens |= row_tokens
                continue
            if pct_len < 80.0:
                no_call_tokens |= row_tokens
                continue

        r_tokens |= row_tokens

    out: list[dict[str, Any]] = []
    for td in sorted(set(expected_tool_drugs)):
        unsup = _unsupported_reason_for_tool_drug("card_rgi", species_slug, td)
        tdl = td.lower()
        if unsup is not None:
            rec: dict[str, Any] = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": unsup,
            }
        elif tdl in r_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "R",
            }
        elif tdl in fail_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "card_rgi_row_failure",
            }
        elif tdl in no_call_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "card_rgi_partial_or_no_call",
            }
        elif tdl in unsup_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": "card_rgi_row_unsupported",
            }
        elif tdl in i_tokens:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "I",
                "reason": "card_rgi_intermediate",
            }
        else:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "S",
            }
        out.append(rec)
    return out


def parse_staramr_summary_tsv(
    tsv_text: str,
    genome_id: str,
    species_slug: str,
    expected_tool_drugs: list[str],
    reading: str = "tool_default",
    *,
    run_completed: bool = False,
    exit_code: int | None = None,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Parse StarAMR summary.tsv output into canonical genome_calls records.

    Requires the single summary row's `Isolate ID` to equal `genome_id` exactly
    (blank or mismatched `Isolate ID` maps every expected drug to `failure`).
    """
    require(reading == "tool_default", f"unknown staramr reading: {reading!r}")
    mark_err = _check_finished_run_mark(
        tsv_text,
        run_completed,
        exit_code,
        output_byte_count=output_byte_count,
        output_sha256=output_sha256,
        finished_mark=finished_mark,
    )
    if mark_err is not None:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, mark_err)

    parsed = _parse_tsv_strict(
        tsv_text,
        required_cols=("Isolate ID", "Quality Module", "Predicted Phenotype"),
    )
    if isinstance(parsed, str):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"staramr_{parsed}")
    _, rows = parsed
    if len(rows) != 1:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, f"staramr_expected_1_row_got_{len(rows)}"
        )

    row = rows[0]
    raw_isolate = row.get("Isolate ID")
    if not isinstance(raw_isolate, str) or not raw_isolate.strip():
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "staramr_empty_isolate_id")
    if raw_isolate != genome_id:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "staramr_isolate_id_mismatch")

    qc_raw = (row.get("Quality Module") or "").strip()
    if not qc_raw:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "staramr_missing_quality_module")
    qc = qc_raw.lower()
    if qc not in ("passed", "failed"):
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, f"staramr_invalid_quality_module:{qc}"
        )

    pheno_raw = (row.get("Predicted Phenotype") or "").strip()
    if not pheno_raw:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, "staramr_empty_predicted_phenotype"
        )

    predicted_r: set[str] = set()
    fail_drugs: set[str] = set()
    no_call_drugs: set[str] = set()
    unsup_drugs: set[str] = set()
    i_drugs: set[str] = set()
    genome_fail = False
    genome_no_call = False
    genome_i = False
    genome_unsup = False

    for raw_tok in pheno_raw.split(","):
        t = raw_tok.strip().lower()
        if not t or t == "sensitive":
            continue
        if t in ("error", "failed", "failure"):
            genome_fail = True
        elif t in ("no_call", "no call", "uncalled", "partial", "incomplete", "unknown"):
            genome_no_call = True
        elif t in ("intermediate", "reduced susceptibility", "i"):
            genome_i = True
        elif t in ("unsupported", "not supported", "not_supported"):
            genome_unsup = True
        elif t.endswith(" (intermediate)") or t.endswith(":i"):
            drug_tok = t.rsplit(" (", 1)[0].rsplit(":", 1)[0].strip()
            if drug_tok:
                i_drugs.add(drug_tok)
        elif t.endswith(" (partial)") or t.endswith(" (no_call)") or t.endswith(":no_call"):
            drug_tok = t.rsplit(" (", 1)[0].rsplit(":", 1)[0].strip()
            if drug_tok:
                no_call_drugs.add(drug_tok)
        elif t.endswith(" (unsupported)") or t.endswith(":unsupported"):
            drug_tok = t.rsplit(" (", 1)[0].rsplit(":", 1)[0].strip()
            if drug_tok:
                unsup_drugs.add(drug_tok)
        elif t.endswith(" (error)") or t.endswith(" (failure)") or t.endswith(":failure"):
            drug_tok = t.rsplit(" (", 1)[0].rsplit(":", 1)[0].strip()
            if drug_tok:
                fail_drugs.add(drug_tok)
        else:
            predicted_r.add(t)

    out: list[dict[str, Any]] = []
    for td in sorted(set(expected_tool_drugs)):
        unsup = _unsupported_reason_for_tool_drug("staramr", species_slug, td)
        tdl = td.lower()
        if unsup is not None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": unsup,
            })
        elif tdl in predicted_r:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "R",
            })
        elif genome_fail or tdl in fail_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "staramr_phenotype_failure",
            })
        elif qc == "failed" or genome_no_call or tdl in no_call_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "staramr_quality_module_failed" if qc == "failed" else "staramr_partial_or_no_call",
            })
        elif genome_unsup or tdl in unsup_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": "staramr_phenotype_unsupported",
            })
        elif genome_i or tdl in i_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "I",
                "reason": "staramr_intermediate",
            })
        else:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "S",
            })
    return out


def parse_kleborate_tsv(
    tsv_text: str,
    genome_id: str,
    species_slug: str,
    expected_tool_drugs: list[str],
    reading: str = "tool_default",
    *,
    run_completed: bool = False,
    exit_code: int | None = None,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Parse Kleborate TSV output into canonical genome_calls records.

    Requires the single output row's `strain` to equal `genome_id` exactly
    (blank or mismatched `strain` maps every expected drug to `failure`).
    tool_drug names correspond to Kleborate drug-class resistance columns (e.g.
    Bla_Carb_acquired, Bla_ESBL_acquired, Flq_mutations, Col_mutations).
    Under `acquired_only`, mutation columns emit `no_call` rather than forcing `S`.
    """
    require(reading in ("tool_default", "acquired_only"), f"unknown kleborate reading: {reading!r}")
    mark_err = _check_finished_run_mark(
        tsv_text,
        run_completed,
        exit_code,
        output_byte_count=output_byte_count,
        output_sha256=output_sha256,
        finished_mark=finished_mark,
    )
    if mark_err is not None:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, mark_err)

    parsed = _parse_tsv_strict(tsv_text, required_cols=("strain", "species"))
    if isinstance(parsed, str):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"kleborate_{parsed}")
    _, rows = parsed
    if len(rows) != 1:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, f"kleborate_expected_1_row_got_{len(rows)}"
        )
    row = rows[0]
    raw_strain = row.get("strain")
    if not isinstance(raw_strain, str) or not raw_strain.strip():
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "kleborate_empty_strain_id")
    if raw_strain != genome_id:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "kleborate_strain_id_mismatch")
    sp_cell = (row.get("species") or "").strip()
    if not sp_cell or sp_cell.lower() in ("error", "failed", "failure"):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "kleborate_invalid_species_cell")

    out: list[dict[str, Any]] = []
    for td in sorted(set(expected_tool_drugs)):
        unsup = _unsupported_reason_for_tool_drug("kleborate", species_slug, td)
        if unsup is not None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": unsup,
            })
            continue
        if td not in row:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "kleborate_column_absent",
            })
            continue
        val = (row[td] or "").strip()
        vl = val.lower()
        if not val:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "kleborate_empty_cell",
            })
            continue
        if vl in ("error", "failed", "failure"):
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": f"kleborate_cell_failure:{vl}",
            })
            continue
        if vl in ("unsupported", "not_supported", "n/a", "na"):
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": f"kleborate_cell_unsupported:{vl}",
            })
            continue
        if vl in ("no_call", "uncalled", "unknown", "?", "incomplete", "partial") or val.endswith("?") or "partial" in vl:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "kleborate_partial_or_no_call",
            })
            continue
        if vl in ("i", "intermediate", "reduced_susceptibility"):
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "I",
                "reason": "kleborate_intermediate",
            })
            continue
        if reading == "acquired_only" and "mutations" in td.lower():
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "kleborate_mutations_excluded_in_acquired_only",
            })
            continue
        is_r = bool(val != "-" and vl != "none")
        out.append({
            "genome_id": genome_id,
            "species_slug": species_slug,
            "reading": reading,
            "tool_drug": td,
            "call": "R" if is_r else "S",
        })
    return out


def parse_tbprofiler_json(
    json_text: str,
    genome_id: str,
    species_slug: str,
    expected_tool_drugs: list[str],
    reading: str = "who_assoc",
    *,
    run_completed: bool = False,
    exit_code: int | None = None,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Parse TBProfiler JSON output into canonical genome_calls records.

    Matches the four TBProfiler reading rules documented in
    docs/tbprofiler-comparison.md (Method; names listed in
    scripts/tbprofiler-comparison/record.py::WAYS):
    - who_assoc: Assoc w R or Assoc w R - Interim
    - who_assoc_only: Assoc w R alone
    - tool_default: any reported dr_variant for the drug
    - who_assoc_small: who_assoc excluding large deletions / >=50 bp indels
    - Blank/missing or failure qc.status and missing/empty target_qc yield
      `failure`; uncovered target loci (<100% depth pass) or drugs lacking a
      target_qc coverage row produce `no_call` unless a resistant call stands.
    """
    require(
        reading in ("who_assoc", "who_assoc_only", "tool_default", "who_assoc_small"),
        f"unknown tbprofiler reading: {reading!r}",
    )
    mark_err = _check_finished_run_mark(
        json_text,
        run_completed,
        exit_code,
        output_byte_count=output_byte_count,
        output_sha256=output_sha256,
        finished_mark=finished_mark,
    )
    if mark_err is not None:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, mark_err)

    doc = _parse_json_strict(json_text, allowed_top_statuses=TBPROFILER_TOP_STATUS_ALLOWLIST)
    if isinstance(doc, str):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"tbprofiler_{doc}")

    dr_variants = doc.get("dr_variants")
    qc = doc.get("qc")
    if not isinstance(dr_variants, list) or not isinstance(qc, dict):
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_missing_dr_variants_or_qc"
        )
    qc_status_raw = qc.get("status")
    if not isinstance(qc_status_raw, str) or not qc_status_raw.strip():
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_missing_or_blank_qc_status"
        )
    qc_status = qc_status_raw.strip().lower()
    if qc_status not in TBPROFILER_QC_STATUS_ALLOWLIST:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, f"tbprofiler_qc_status:{qc_status}"
        )
    target_qc = qc.get("target_qc")
    if not isinstance(target_qc, list) or len(target_qc) == 0:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_missing_or_empty_target_qc"
        )

    r_drugs: set[str] = set()
    fail_drugs: set[str] = set()
    uncovered_drugs: set[str] = set()
    covered_drugs: set[str] = set()
    unsup_drugs: set[str] = set()
    i_drugs: set[str] = set()

    for var in dr_variants:
        if not isinstance(var, dict):
            return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_malformed_variant")
        var_type = (var.get("type") or "").lower()
        try:
            indel_len = int(var.get("indel_len") or 0)
        except (TypeError, ValueError):
            return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_invalid_indel_len")
        is_large = "large_deletion" in var_type or indel_len >= 50
        drugs_list = var.get("drugs")
        if drugs_list is None:
            continue
        if not isinstance(drugs_list, list):
            return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_malformed_drugs")
        for d_entry in drugs_list:
            if not isinstance(d_entry, dict):
                return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_malformed_drug_entry")
            drug = (d_entry.get("drug") or "").strip().lower()
            conf = (d_entry.get("confidence") or "").strip()
            conf_low = conf.lower()
            if not drug:
                continue
            if conf_low in ("error", "failed", "failure"):
                fail_drugs.add(drug)
                continue
            if conf_low in ("unsupported", "not_supported"):
                unsup_drugs.add(drug)
                continue
            if conf_low in ("no_call", "uncalled", "partial", "incomplete"):
                uncovered_drugs.add(drug)
                continue
            if conf_low in ("i", "intermediate", "reduced_susceptibility"):
                i_drugs.add(drug)
                continue
            if reading == "tool_default":
                r_drugs.add(drug)
            elif reading == "who_assoc":
                if conf in ("Assoc w R", "Assoc w R - Interim"):
                    r_drugs.add(drug)
            elif reading == "who_assoc_only":
                if conf == "Assoc w R":
                    r_drugs.add(drug)
            elif reading == "who_assoc_small":
                if conf in ("Assoc w R", "Assoc w R - Interim") and not is_large:
                    r_drugs.add(drug)

    for tqc in target_qc:
        if not isinstance(tqc, dict):
            return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_malformed_target_qc_row")
        tqc_drugs = [str(d).strip().lower() for d in (tqc.get("drugs") or []) if str(d).strip()]
        if "status" in tqc:
            tqc_st_raw = tqc["status"]
            if not isinstance(tqc_st_raw, str) or not tqc_st_raw.strip():
                if tqc_drugs:
                    fail_drugs.update(tqc_drugs)
                    continue
                return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, "tbprofiler_blank_target_qc_status")
            tqc_st = tqc_st_raw.strip().lower()
            if tqc_st not in TBPROFILER_QC_STATUS_ALLOWLIST:
                if tqc_drugs:
                    fail_drugs.update(tqc_drugs)
                    continue
                return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"tbprofiler_target_qc_status:{tqc_st}")
        cov_raw = tqc.get("percent_depth_pass")
        if cov_raw is None:
            uncovered_drugs.update(tqc_drugs)
            continue
        if isinstance(cov_raw, bool):
            fail_drugs.update(tqc_drugs)
            continue
        try:
            cov = float(cov_raw)
        except (TypeError, ValueError):
            fail_drugs.update(tqc_drugs)
            continue
        if not math.isfinite(cov) or cov < 0.0 or cov > 100.0:
            fail_drugs.update(tqc_drugs)
            continue
        if cov < 100.0:
            uncovered_drugs.update(tqc_drugs)
        else:
            covered_drugs.update(tqc_drugs)

    out: list[dict[str, Any]] = []
    for td in sorted(set(expected_tool_drugs)):
        unsup = _unsupported_reason_for_tool_drug("tbprofiler", species_slug, td)
        tdl = td.lower()
        if unsup is not None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": unsup,
            })
        elif tdl in r_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "R",
            })
        elif tdl in fail_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "tbprofiler_drug_failure",
            })
        elif tdl in uncovered_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "incomplete_target_coverage",
            })
        elif tdl in unsup_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": "tbprofiler_drug_unsupported",
            })
        elif tdl in i_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "I",
                "reason": "tbprofiler_intermediate",
            })
        elif tdl not in covered_drugs:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "missing_target_coverage_row",
            })
        else:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "S",
            })
    return out


def parse_mykrobe_json(
    json_text: str,
    genome_id: str,
    species_slug: str,
    expected_tool_drugs: list[str],
    reading: str = "tool_default",
    *,
    run_completed: bool = False,
    exit_code: int | None = None,
    output_byte_count: int | None = None,
    output_sha256: str | None = None,
    finished_mark: FinishedRunMark | dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Parse Mykrobe JSON output into canonical genome_calls records.

    Requires the top-level JSON object to contain a dict keyed by the exact
    `genome_id` (no lone-entry fallback; missing or non-dict `doc[genome_id]`
    maps every expected drug to `failure`). Mykrobe emits 'R', 'S', 'r'
    (minor/intermediate -> canonical 'I', NEVER S), and 'N'/'U'/'F'
    (-> canonical 'no_call').
    """
    require(reading in ("tool_default", "strict_r_only"), f"unknown mykrobe reading: {reading!r}")
    mark_err = _check_finished_run_mark(
        json_text,
        run_completed,
        exit_code,
        output_byte_count=output_byte_count,
        output_sha256=output_sha256,
        finished_mark=finished_mark,
    )
    if mark_err is not None:
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, mark_err)

    doc = _parse_json_strict(json_text, allowed_top_statuses=MYKROBE_TOP_STATUS_ALLOWLIST)
    if isinstance(doc, str):
        return _failure_records(genome_id, species_slug, reading, expected_tool_drugs, f"mykrobe_{doc}")

    if genome_id in doc and isinstance(doc[genome_id], dict):
        sample_doc = doc[genome_id]
    else:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, "mykrobe_missing_sample_entry"
        )
    susc = sample_doc.get("susceptibility")
    if not isinstance(susc, dict) or len(susc) == 0:
        return _failure_records(
            genome_id, species_slug, reading, expected_tool_drugs, "mykrobe_missing_or_empty_susceptibility"
        )

    out: list[dict[str, Any]] = []
    for td in sorted(set(expected_tool_drugs)):
        unsup = _unsupported_reason_for_tool_drug("mykrobe", species_slug, td)
        if unsup is not None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": unsup,
            })
            continue
        entry = susc.get(td)
        if entry is None:
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": "drug_absent_in_mykrobe_output",
            })
            continue
        if not isinstance(entry, dict):
            out.append({
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": "mykrobe_malformed_drug_entry",
            })
            continue
        pred = str(entry.get("predict") or "").strip()
        pred_low = pred.lower()
        if pred == "R":
            rec: dict[str, Any] = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "R",
            }
        elif pred == "S":
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "S",
            }
        elif pred == "r" or pred_low in ("i", "intermediate", "reduced_susceptibility"):
            # Minor-allele / intermediate call: NEVER mapped to S!
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "I",
                "reason": "mykrobe_minor_allele_r",
            }
        elif pred in ("N", "U", "F", "") or pred_low in ("no_call", "uncalled", "partial", "incomplete"):
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "no_call",
                "reason": f"mykrobe_uncalled_{pred or 'empty'}",
            }
        elif pred_low in ("unsupported", "not_supported"):
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "unsupported",
                "reason": "mykrobe_drug_unsupported",
            }
        else:
            rec = {
                "genome_id": genome_id,
                "species_slug": species_slug,
                "reading": reading,
                "tool_drug": td,
                "call": "failure",
                "reason": f"mykrobe_unknown_token_{pred}",
            }
        out.append(rec)
    return out


PARSERS = {
    "amrfinderplus": parse_amrfinderplus_tsv,
    "resfinder_pointfinder": parse_resfinder_json,
    "card_rgi": parse_card_rgi_tsv,
    "staramr": parse_staramr_summary_tsv,
    "kleborate": parse_kleborate_tsv,
    "tbprofiler": parse_tbprofiler_json,
    "mykrobe": parse_mykrobe_json,
}


# ------------------------------------------------------------------ split projection


@dataclass(frozen=True)
class ProjectedEndpoint:
    """In-memory projected per-genome calls for one (dataset, split) before aggregation.

    Never serialized directly into grm-bench-result-v1 (contains genome_ids/lineages).
    """

    dataset: str
    species_slug: str
    canonical_drug: str
    split_scheme: str
    selection_role: str
    support_tier: str
    unsupported_reason: str
    reading: str
    genome_ids: tuple[str, ...]
    truth: tuple[bool, ...]
    lineages: tuple[int | str | None, ...]
    calls: tuple[str, ...]  # 'R' | 'S' | 'I' | 'no_call' | 'failure' | 'unsupported'
    fold_of: tuple[int, ...]  # outer test fold index (0 for single-split external cohorts)
    fold_file_sha256: str | None = None
    comparator_calls: dict[str, tuple[str, ...]] | None = None
    in_m: bool | None = None
    i_record_genome_ids: tuple[str, ...] = ()
    tool: str | None = None

    def __post_init__(self) -> None:
        # The scorer's final scan reads text IDs alone, so an ID field that holds anything else stops here. The
        # message names the field and never its value.
        for field_name in ("genome_ids", "i_record_genome_ids"):
            value = getattr(self, field_name)
            require(
                isinstance(value, (list, tuple)) and all(isinstance(gid, str) for gid in value),
                f"ProjectedEndpoint {field_name} must be a list or tuple of strings",
            )


def _score_to_binary_call(score: Any, cutoff: float = 0.5) -> str:
    """Convert a finite probability score in [0, 1] to 'R' (>= cutoff) or 'S'.

    Refuses None, bool, NaN, inf, -inf, < 0.0, or > 1.0 with ValueError (NEVER S).
    """
    if score is None or isinstance(score, bool) or not isinstance(score, (int, float)):
        raise ValueError(f"learner score must be a finite number in [0, 1], got {score!r}")
    val = float(score)
    if not math.isfinite(val) or val < 0.0 or val > 1.0:
        raise ValueError(f"learner score out of [0, 1]: {score!r}")
    return "R" if val >= cutoff else "S"


def _index_genome_calls(
    records: list[dict[str, Any]],
    reading: str,
) -> dict[tuple[str, str, str], dict[str, Any]]:
    index: dict[tuple[str, str, str], dict[str, Any]] = {}
    dup_count = 0
    for r in records:
        if r["reading"] != reading:
            continue
        key = (r["species_slug"], r["genome_id"], r["tool_drug"])
        if key in index:
            dup_count += 1
        else:
            index[key] = r
    require(
        dup_count == 0,
        f"duplicate genome call records: {dup_count} record(s) repeat a species, genome and tool drug key",
    )
    return index


def _project_calls_for_genomes(
    adapter: AdapterSpec,
    species_slug: str,
    canonical_drug: str,
    genome_ids: list[str],
    call_index: dict[tuple[str, str, str], dict[str, Any]],
    reading: str,
) -> tuple[str, str, tuple[str, ...]]:
    """Resolve calls for each genome_id using adapter's pre-committed support tier."""
    support = adapter.support_for(species_slug, canonical_drug)
    if support.support_tier == TIER_UNSUPPORTED:
        return (
            TIER_UNSUPPORTED,
            support.unsupported_reason,
            tuple("unsupported" for _ in genome_ids),
        )

    projected: list[str] = []
    for gid in genome_ids:
        sub_calls: list[tuple[str, str | None]] = []
        for td in support.tool_drugs:
            rec = call_index.get((species_slug, gid, td))
            if rec is None:
                # Check genome-level failure sentinel if present
                gfail = call_index.get((species_slug, gid, "__genome__"))
                if gfail is not None and gfail["call"] == "failure":
                    sub_calls.append(("failure", gfail.get("reason") or "genome_runtime_failure"))
                else:
                    # Missing call record for a supported drug -> failure, NEVER S!
                    sub_calls.append(("failure", f"missing_genome_call:{td}"))
            else:
                sub_calls.append((rec["call"], rec.get("reason")))
        combined, _ = combine_proxy_calls(sub_calls)
        projected.append(combined)

    return support.support_tier, "-", tuple(projected)


def _listed_sample_ids(sample_ids: Any, i_listed: list[str]) -> list[str]:
    """The text form of each sample ID a document lists, then the caller's I-record IDs as text, which a projection
    stop reads to print `redacted` in place of a dataset name or value that holds one. A document that lists no
    sample ID lists nothing, so its stops print no caller value."""
    if not isinstance(sample_ids, (list, tuple)) or not sample_ids:
        return []
    return [*(str(gid) for gid in sample_ids), *i_listed]


def _shown(value: Any, listed: list[str], *, quoted: bool = True, field: str | None = None) -> str:
    """A caller's value as a projection stop prints it: `shown_value` against the document's sample IDs, and where
    the document lists none, `field` or else the value's type name, so no caller value prints."""
    if listed:
        return shown_value(value, listed, quoted=quoted)
    return field if field is not None else type(value).__name__


def _require_revision_14(dataset_doc: dict[str, Any], ds_shown: str) -> None:
    rev = dataset_doc.get("evaluation_revision")
    require(type(rev) is int and rev == 14, f"{ds_shown}: evaluation_revision is not 14")


def _read_dataset_selection_role(
    dataset_doc: dict[str, Any], ds_shown: str, listed: list[str], *, required: bool
) -> str:
    role = dataset_doc.get("selection_role")
    if role is None:
        require(not required, f"{ds_shown}: dataset export missing required selection_role")
        return SELECTION_ROLE_INTERNAL_CV
    require(role in VALID_SELECTION_ROLES, f"{ds_shown}: invalid selection_role {_shown(role, listed)}")
    return role


def _require_text_sample_ids(ds_id: str, sample_ids: list[Any], i_listed: list[str]) -> None:
    """Stop when a sample ID is not text, giving the dataset, `redacted` if its name holds a sample ID or an I-record
    ID, or its type name if it is not text, and the count alone."""
    not_text = sum(1 for gid in sample_ids if not isinstance(gid, str))
    if not_text:
        shown = shown_value(ds_id, [*(str(gid) for gid in sample_ids), *i_listed], quoted=False)
        raise BenchError(f"{shown}: {not_text} sample ID(s) are not text")


def _resolve_m_and_i_ids(
    dataset: str,
    in_m: bool | None,
    i_record_genome_ids: list[str] | tuple[str, ...] | set[str] | None,
    cohort_genome_ids: list[str],
    i_listed: list[str],
) -> tuple[bool, tuple[str, ...]]:
    """Resolve M-dataset mark and validate mandatory I-record genome list for held M datasets.

    Matches `scripts/bench/trainable.py`: refuses any explicit `in_m` differing
    from the committed 274-dataset table with `ValueError`, stops when a held M
    dataset comes with no list (`None`/absent) or with any I-record ID outside
    the cohort; an empty list (`[]`/`set()`) passes. Each stop prints `redacted`
    in place of a dataset name that holds a cohort genome ID or an I-record ID,
    read as text by `read_i_record_ids` into `i_listed`.
    """
    ids = [*cohort_genome_ids, *i_listed]
    resolved_in_m = resolve_dataset_in_m(dataset, in_m, listed_ids=ids)
    if not resolved_in_m:
        return False, ()
    shown = _shown(dataset, _listed_sample_ids(cohort_genome_ids, i_listed), quoted=False, field="dataset")
    require(
        i_record_genome_ids is not None,
        f"{shown}: marked M dataset requires i_record_genome_ids for second reading (docs/assumption-plan-corrections.md)",
    )
    require(
        not isinstance(i_record_genome_ids, (str, bytes)),
        f"{shown}: i_record_genome_ids must be a list, tuple, or set of genome IDs",
    )
    i_set = set(i_record_genome_ids)
    cohort_set = set(cohort_genome_ids)
    if not i_set <= cohort_set:
        shown_outside = _shown(dataset, ids, quoted=False, field="dataset")
        raise BenchError(f"{shown_outside}: i_record_genome_ids contains genome(s) outside cohort")
    return True, tuple(sorted(i_set))


def project_onto_rev14_dataset(
    adapter: AdapterSpec,
    records: list[dict[str, Any]],
    dataset_doc: dict[str, Any],
    split_scheme: str,
    *,
    reading: str | None = None,
    comparator_scores: dict[str, list[Any]] | None = None,
    score_cutoff: float = 0.5,
    in_m: bool | None = None,
    i_record_genome_ids: list[str] | tuple[str, ...] | set[str] | None = None,
) -> ProjectedEndpoint:
    """Project pretrained genome_calls onto a GRM rev14 dataset (random or lineage split).

    Accepts either a `grm export` dataset.json or a rev14 compact report dict.
    Stops on an export, or a compact report that states an `evaluation_revision`,
    whose revision is not the integer 14.
    Refuses any comparator score outside [0, 1] or non-finite with ValueError.
    Stops when a held M dataset lacks `i_record_genome_ids` or names any ID outside the cohort.
    A stop that names the dataset prints `redacted` in place of a name or value that holds a sample ID or an I-record
    ID.
    """
    require(adapter.mode == MODE_PRETRAINED, f"{adapter.tool}: expected pretrained adapter")
    require(split_scheme in ("random", "lineage"), f"rev14 drawn split must be random or lineage, got {split_scheme!r}")
    use_reading = reading or adapter.primary_reading
    require(use_reading in adapter.manifest["readings"], f"{adapter.tool}: unknown reading {use_reading!r}")
    if isinstance(score_cutoff, bool) or not isinstance(score_cutoff, (int, float)) or not math.isfinite(float(score_cutoff)) or not (0.0 <= float(score_cutoff) <= 1.0):
        raise ValueError(f"score_cutoff must be finite in [0, 1], got {score_cutoff!r}")

    vocab = load_vocabulary(DRUGS_RS)
    ds_id = dataset_doc["id"]
    sp = dataset_doc["species_slug"]
    ab = dataset_doc["antibiotic"]
    i_record_genome_ids, i_listed = read_i_record_ids(i_record_genome_ids)
    listed = _listed_sample_ids(
        dataset_doc["samples"] if "samples" in dataset_doc else dataset_doc.get("sid"), i_listed
    )
    ds = _shown(ds_id, listed, quoted=False, field="dataset")
    require(vocab.is_canonical(ab), f"{ds}: antibiotic {_shown(ab, listed)} is not canonical in src/drugs.rs")

    if "samples" in dataset_doc:
        # grm export dataset.json
        _require_revision_14(dataset_doc, ds)
        selection_role = _read_dataset_selection_role(dataset_doc, ds, listed, required=True)
        gids = list(dataset_doc["samples"])
        _require_text_sample_ids(ds_id, gids, i_listed)
        truth = [bool(v) for v in dataset_doc["resistant"]]
        lineages: list[int | str | None] = list(dataset_doc["lineage"])
        split_entry = next(
            (s for s in dataset_doc.get("splits", []) if s["plan"]["scheme"] == split_scheme),
            None,
        )
        require(split_entry is not None, f"{ds}: split {split_scheme!r} not present in dataset.json")
        unavailable = split_entry["plan"].get("unavailable_reason")
        require(
            not unavailable,
            f"{ds}: split {split_scheme!r} is unavailable: {_shown(unavailable, listed, quoted=False)}",
        )
        fold_of = [int(f) for f in split_entry["plan"]["outer"]]
    elif "sid" in dataset_doc:
        # rev14 compact report: one that states a revision must state 14, as an export does
        if "evaluation_revision" in dataset_doc:
            _require_revision_14(dataset_doc, ds)
        selection_role = _read_dataset_selection_role(dataset_doc, ds, listed, required=False)
        gids = list(dataset_doc["sid"])
        _require_text_sample_ids(ds_id, gids, i_listed)
        truth = [bool(v) for v in dataset_doc["y"]]
        lineages = list(dataset_doc["lineage"])
        split_obj = (dataset_doc.get("splits") or {}).get(split_scheme)
        require(split_obj is not None, f"{ds}: split {split_scheme!r} not present in compact report")
        fold_of = list(split_obj.get("test_fold", [0] * len(gids)))
    else:
        raise BenchError(f"{ds}: unrecognized rev14 dataset format")

    resolved_in_m, i_ids = _resolve_m_and_i_ids(ds_id, in_m, i_record_genome_ids, gids, i_listed)

    call_index = _index_genome_calls(records, use_reading)
    tier, unsup_reason, projected = _project_calls_for_genomes(adapter, sp, ab, gids, call_index, use_reading)

    comp_calls: dict[str, tuple[str, ...]] | None = None
    if comparator_scores is not None:
        comp_calls = {}
        for comp_name, scs in sorted(comparator_scores.items()):
            require(
                len(scs) == len(gids),
                f"{ds}: comparator {_shown(comp_name, listed, quoted=False)} length mismatch",
            )
            comp_calls[comp_name] = tuple(_score_to_binary_call(s, float(score_cutoff)) for s in scs)

    return ProjectedEndpoint(
        dataset=ds_id,
        species_slug=sp,
        canonical_drug=ab,
        split_scheme=split_scheme,
        selection_role=selection_role,
        support_tier=tier,
        unsupported_reason=unsup_reason,
        reading=use_reading,
        genome_ids=tuple(gids),
        truth=tuple(truth),
        lineages=tuple(lineages),
        calls=projected,
        fold_of=tuple(fold_of),
        comparator_calls=comp_calls,
        in_m=resolved_in_m,
        i_record_genome_ids=i_ids,
        tool=adapter.tool,
    )


def project_onto_fold_file(
    adapter: AdapterSpec,
    records: list[dict[str, Any]],
    dataset_doc: dict[str, Any],
    fold_file_path: Path | str,
    *,
    reading: str | None = None,
    comparator_calls_by_genome: dict[str, dict[str, str]] | None = None,
    in_m: bool | None = None,
    i_record_genome_ids: list[str] | tuple[str, ...] | set[str] | None = None,
) -> ProjectedEndpoint:
    """Project pretrained genome_calls onto a grm-fold-file-v1 split (study-whole, time, etc.).

    Only genomes assigned to `test` folds are scored; `train` and `unused` genomes
    are excluded from test evaluation. Stops when a held M dataset lacks
    `i_record_genome_ids` or names any ID outside the dataset cohort, and on an
    export, or a compact report that states an `evaluation_revision`, whose
    revision is not the integer 14. A stop that names the dataset prints
    `redacted` in place of a name or value that holds a sample ID or an
    I-record ID.
    """
    require(adapter.mode == MODE_PRETRAINED, f"{adapter.tool}: expected pretrained adapter")
    use_reading = reading or adapter.primary_reading
    require(use_reading in adapter.manifest["readings"], f"{adapter.tool}: unknown reading {use_reading!r}")

    vocab = load_vocabulary(DRUGS_RS)
    ds_id = dataset_doc["id"]
    sp = dataset_doc["species_slug"]
    ab = dataset_doc["antibiotic"]
    is_export = "samples" in dataset_doc
    i_record_genome_ids, i_listed = read_i_record_ids(i_record_genome_ids)
    listed = _listed_sample_ids(dataset_doc["samples"] if is_export else dataset_doc.get("sid"), i_listed)
    ds = _shown(ds_id, listed, quoted=False, field="dataset")
    require(vocab.is_canonical(ab), f"{ds}: antibiotic {_shown(ab, listed)} is not canonical in src/drugs.rs")

    if is_export or "evaluation_revision" in dataset_doc:
        _require_revision_14(dataset_doc, ds)
    selection_role = _read_dataset_selection_role(dataset_doc, ds, listed, required=is_export)
    all_gids = list(dataset_doc["samples"] if is_export else dataset_doc["sid"])
    _require_text_sample_ids(ds_id, all_gids, i_listed)
    all_truth = [bool(v) for v in (dataset_doc["resistant"] if is_export else dataset_doc["y"])]
    all_lineages = list(dataset_doc["lineage"])
    idx_of = {g: i for i, g in enumerate(all_gids)}

    resolved_in_m, i_ids = _resolve_m_and_i_ids(ds_id, in_m, i_record_genome_ids, all_gids, i_listed)

    ff = load_fold_file(fold_file_path, expected_dataset=ds_id, sample_ids=all_gids, listed_ids=i_listed)

    test_gids: list[str] = []
    test_truth: list[bool] = []
    test_lineages: list[int | str | None] = []
    test_folds: list[int] = []
    for f_idx, fold_ids in enumerate(ff.test):
        for g in fold_ids:
            pos = idx_of[g]
            test_gids.append(g)
            test_truth.append(all_truth[pos])
            test_lineages.append(all_lineages[pos])
            test_folds.append(f_idx)

    call_index = _index_genome_calls(records, use_reading)
    tier, unsup_reason, projected = _project_calls_for_genomes(adapter, sp, ab, test_gids, call_index, use_reading)

    comp_calls: dict[str, tuple[str, ...]] | None = None
    if comparator_calls_by_genome is not None:
        comp_calls = {}
        for comp_name, mapping in sorted(comparator_calls_by_genome.items()):
            vals: list[str] = []
            for g in test_gids:
                if g not in mapping:
                    # Built only on a stop, since the name check reads every sample ID.
                    raise BenchError(f"{ds}: comparator {_shown(comp_name, listed, quoted=False)} missing test genome")
                c = mapping[g]
                require(c in VALID_CALLS, f"invalid comparator call {c!r}")
                vals.append(c)
            comp_calls[comp_name] = tuple(vals)

    return ProjectedEndpoint(
        dataset=ds_id,
        species_slug=sp,
        canonical_drug=ab,
        split_scheme=ff.scheme,
        selection_role=selection_role,
        support_tier=tier,
        unsupported_reason=unsup_reason,
        reading=use_reading,
        genome_ids=tuple(test_gids),
        truth=tuple(test_truth),
        lineages=tuple(test_lineages),
        calls=projected,
        fold_of=tuple(test_folds),
        fold_file_sha256=ff.sha256,
        comparator_calls=comp_calls,
        in_m=resolved_in_m,
        i_record_genome_ids=i_ids,
        tool=adapter.tool,
    )


def project_onto_external_cohort(
    adapter: AdapterSpec,
    records: list[dict[str, Any]],
    cohort_doc: dict[str, Any],
    *,
    reading: str | None = None,
    comparator_calls_by_genome: dict[str, dict[str, str]] | None = None,
    in_m: bool | None = None,
    i_record_genome_ids: list[str] | tuple[str, ...] | set[str] | None = None,
) -> ProjectedEndpoint:
    """Project pretrained genome_calls onto an external deduplicated validation cohort.

    Strictly enforces selection_role == 'evaluation_only'. Stops when a held M
    dataset lacks `i_record_genome_ids` or names any ID outside the cohort. A
    stop that names the dataset prints `redacted` in place of a name or value
    that holds a sample ID or an I-record ID.
    """
    require(adapter.mode == MODE_PRETRAINED, f"{adapter.tool}: expected pretrained adapter")
    use_reading = reading or adapter.primary_reading
    require(use_reading in adapter.manifest["readings"], f"{adapter.tool}: unknown reading {use_reading!r}")

    validate_external_cohort(cohort_doc, allow_selection=False)
    ds_id = cohort_doc["dataset"]
    sp = cohort_doc["species_slug"]
    ab = cohort_doc["antibiotic"]
    gids = list(cohort_doc["samples"])
    truth = [bool(v) for v in cohort_doc["resistant"]]
    lineages: list[int | str | None] = (
        list(cohort_doc["lineage"]) if cohort_doc.get("lineage") is not None else [None] * len(gids)
    )

    i_record_genome_ids, i_listed = read_i_record_ids(i_record_genome_ids)
    resolved_in_m, i_ids = _resolve_m_and_i_ids(ds_id, in_m, i_record_genome_ids, gids, i_listed)
    listed = _listed_sample_ids(gids, i_listed)
    ds = _shown(ds_id, listed, quoted=False, field="dataset")

    call_index = _index_genome_calls(records, use_reading)
    tier, unsup_reason, projected = _project_calls_for_genomes(adapter, sp, ab, gids, call_index, use_reading)

    comp_calls: dict[str, tuple[str, ...]] | None = None
    if comparator_calls_by_genome is not None:
        comp_calls = {}
        for comp_name, mapping in sorted(comparator_calls_by_genome.items()):
            vals: list[str] = []
            for g in gids:
                if g not in mapping:
                    # Built only on a stop, since the name check reads every sample ID.
                    raise BenchError(
                        f"{ds}: comparator {_shown(comp_name, listed, quoted=False)} missing external genome"
                    )
                c = mapping[g]
                require(c in VALID_CALLS, f"invalid comparator call {c!r}")
                vals.append(c)
            comp_calls[comp_name] = tuple(vals)

    return ProjectedEndpoint(
        dataset=ds_id,
        species_slug=sp,
        canonical_drug=ab,
        split_scheme=f"external:{cohort_doc['cohort_name']}",
        selection_role="evaluation_only",
        support_tier=tier,
        unsupported_reason=unsup_reason,
        reading=use_reading,
        genome_ids=tuple(gids),
        truth=tuple(truth),
        lineages=tuple(lineages),
        calls=projected,
        fold_of=tuple(0 for _ in gids),
        comparator_calls=comp_calls,
        in_m=resolved_in_m,
        i_record_genome_ids=i_ids,
        tool=adapter.tool,
    )
