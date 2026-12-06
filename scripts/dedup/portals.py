#!/usr/bin/env python3
"""Standard-library metadata normalizers for public AMR portals.

Converts public antimicrobial-resistance portal metadata tables into:
1. Canonical `grm dedup` query JSONL (one deduplicated isolate per line, sorted
   deterministically by genome id).
2. Optional INSDC/ENA/NCBI synonym TSV (`kind`, `accession_a`, `accession_b`)
   for `grm dedup screen --synonym-map`, linking `SAMEA`<->`ERS`,
   `SAMN`<->`SRS`, `SAMD`<->`DRS`, run-to-sample links (`ERR`/`SRR`/`DRR`),
   `PRJEB`<->`ERP`, `PRJNA`<->`SRP`, `PRJDB`<->`DRP`, and paired GenBank/RefSeq
   assemblies (`GCA_`<->`GCF_`).

Supported portals:
- `ebi_amr` (aliases: `cabbage`, `ebi-amr`): EMBL-EBI AMR Portal / CABBAGE
- `cryptic`: CRyPTIC Mycobacterium tuberculosis compendium
- `ncbi_pd` (aliases: `narms`, `ncbi-pd`): NARMS / NCBI Pathogen Detection
- `enterobase`: EnteroBase strain and assembly exports
- `pubmlst`: PubMLST isolate metadata exports
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import pathlib
import re
import string
import sys
from collections.abc import Iterable, Iterator, Mapping

PLACEHOLDERS = frozenset({
    "",
    "-",
    "--",
    "---",
    ".",
    "..",
    "...",
    "?",
    "??",
    "???",
    "NA",
    "N/A",
    "N.A.",
    "N.A",
    "ND",
    "N/D",
    "N.D.",
    "N.D",
    "NAN",
    "NONE",
    "NULL",
    "NIL",
    "MISSING",
    "MISSING DATA",
    "UNKNOWN",
    "UNK",
    "UNAVAILABLE",
    "NOT APPLICABLE",
    "NOT AVAILABLE",
    "NOT COLLECTED",
    "NOT DETERMINED",
    "NOT PROVIDED",
    "NOT REPORTED",
    "NOT SPECIFIED",
    "NOT KNOWN",
    "NOT GIVEN",
    "NOT FOUND",
    "NOT RECORDED",
    "NOT STATED",
    "NO DATA",
    "NO INFO",
    "NO INFORMATION",
    "NO VALUE",
    "NO ID",
    "TBD",
    "PENDING",
    "UNASSIGNED",
    "UNSPECIFIED",
    "EMPTY",
    "BLANK",
    "OTHER",
    "VARIOUS",
    "MIXED",
    "UNCLASSIFIED",
    "UNDETECTED",
    "UNVERIFIED",
    "UNREPORTED",
    "REDACTED",
    "WITHHELD",
    "OMITTED",
    "ABSENT",
    "NOT_APPLICABLE",
    "NOT_AVAILABLE",
    "NOT_COLLECTED",
    "NOT_DETERMINED",
    "NOT_PROVIDED",
    "NOT_REPORTED",
    "NOT_SPECIFIED",
    "NO_DATA",
})

_PUNCT_OR_SPACE = frozenset(string.punctuation + " ")

PORTAL_ALIASES = {
    "ebi_amr": "ebi_amr",
    "ebi-amr": "ebi_amr",
    "cabbage": "ebi_amr",
    "cryptic": "cryptic",
    "ncbi_pd": "ncbi_pd",
    "ncbi-pd": "ncbi_pd",
    "narms": "ncbi_pd",
    "enterobase": "enterobase",
    "pubmlst": "pubmlst",
}

PORTAL_ID_COLUMNS: dict[str, frozenset[str]] = {
    "ebi_amr": frozenset({
        "genome_id",
        "isolate_id",
        "sample_id",
        "biosample_id",
        "biosample_accession",
        "biosample",
        "secondary_sample_accession",
        "sample_accession",
        "ena_sample",
        "run_accession",
        "sra_accession",
        "ena_run",
        "run",
        "assembly_id",
        "assembly_accession",
        "gca_accession",
        "genbank_assembly",
        "refseq_assembly",
    }),
    "cryptic": frozenset({
        "uniqueid",
        "genome_id",
        "sample_id",
        "biosample",
        "biosample_accession",
        "biosample_id",
        "ena_sample",
        "ers_accession",
        "secondary_sample_accession",
        "sample_accession",
        "ena_run",
        "run_accession",
        "sra_accession",
        "err_accession",
    }),
    "ncbi_pd": frozenset({
        "genome_id",
        "target_acc",
        "pdt_acc",
        "isolate_acc",
        "biosample_acc",
        "biosample",
        "biosample_accession",
        "sra_sample",
        "secondary_sample_accession",
        "srs_accession",
        "asm_acc",
        "assembly",
        "assembly_accession",
        "genbank_assembly_accession",
        "run",
        "sra_acc",
        "sra_run",
        "sra_accession",
        "run_accession",
    }),
    "enterobase": frozenset({
        "uberstrain",
        "assembly barcode",
        "barcode",
        "genome_id",
        "sample id",
        "biosample",
        "biosample_accession",
        "biosample id",
        "secondary sample accession",
        "secondary_sample_accession",
        "ena_sample",
        "accession",
        "sra accession",
        "sra_accession",
        "run",
        "run_accession",
        "assembly accession",
        "assembly_accession",
        "genbank assembly",
        "gca",
    }),
    "pubmlst": frozenset({
        "id",
        "pubmlst_id",
    }),
}

SYNONYM_HEADER = ("kind", "accession_a", "accession_b")

_SPLIT_SEG_RE = re.compile(r"[,;|]+")
_SPLIT_RE = re.compile(r"[,;|\s]+")
_PMID_NUM_RE = re.compile(r"^(?:PMID:)?(\d+)$", re.IGNORECASE)
_SLUG_RE = re.compile(r"[^a-z0-9]+")
_CRLF_RE = re.compile(r"\r\n|\r|\n")


class PortalInputError(ValueError):
    """Structured input error reported as a single stderr line with exit code 2."""


def canonical_portal(name: str) -> str:
    key = name.strip().lower().replace(" ", "_")
    if key not in PORTAL_ALIASES:
        supported = ", ".join(sorted(set(PORTAL_ALIASES.values())))
        raise PortalInputError(f"unsupported portal {name!r}; expected one of: {supported}")
    return PORTAL_ALIASES[key]


def genome_id_sort_key(genome_id: str) -> tuple[int, int, int, str]:
    """Matches Rust `grm::dedup::compare_genome_ids` total order."""
    if "." in genome_id:
        left, right = genome_id.split(".", 1)
        if left.isdigit() and right.isdigit():
            return (0, int(left), int(right), genome_id)
    return (1, 0, 0, genome_id)


def _is_placeholder_text(text: str) -> bool:
    collapsed = " ".join(text.split()).upper()
    if not collapsed:
        return True
    if all(ch in _PUNCT_OR_SPACE for ch in collapsed):
        return True
    if collapsed in PLACEHOLDERS:
        return True
    if "_" in collapsed or "-" in collapsed:
        spaced = " ".join(collapsed.replace("_", " ").replace("-", " ").split())
        if spaced in PLACEHOLDERS:
            return True
    return False


def _clean_text(value: object) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    if _is_placeholder_text(text):
        return None
    return text


def _split_tokens(value: object, strip_prefix: str = "") -> list[str]:
    text = _clean_text(value)
    if text is None:
        return []
    out: list[str] = []
    prefix_up = strip_prefix.upper()
    for seg in _SPLIT_SEG_RE.split(text):
        seg_clean = " ".join(seg.split()).upper()
        if _is_placeholder_text(seg_clean):
            continue
        if prefix_up and seg_clean.startswith(prefix_up):
            rest = seg_clean[len(prefix_up):].strip()
            if _is_placeholder_text(rest):
                continue
        for raw in _SPLIT_RE.split(seg):
            tok = raw.strip().upper()
            if prefix_up and tok.startswith(prefix_up):
                tok = tok[len(prefix_up):]
            if tok and not _is_placeholder_text(tok):
                out.append(tok)
    return out


def _clean_pmids(value: object) -> list[str]:
    out: list[str] = []
    for tok in _split_tokens(value, strip_prefix="PMID:"):
        m = _PMID_NUM_RE.match(tok)
        if m:
            out.append(m.group(1))
        elif tok.isdigit():
            out.append(tok)
    return out


def _collapse_ws(value: object) -> str | None:
    text = _clean_text(value)
    if text is None:
        return None
    collapsed = " ".join(text.split())
    if _is_placeholder_text(collapsed):
        return None
    return collapsed


def _normalize_species(value: object, default: str | None = None) -> str | None:
    text = _collapse_ws(value)
    if text is None:
        return default
    words = text.split()
    if len(words) >= 2 and words[0][0].isupper():
        return f"{words[0]} {words[1]}"
    return text


def _slugify_db(raw: str) -> str:
    slug = _SLUG_RE.sub("_", raw.strip().lower()).strip("_")
    return slug or "default"


def _default_pubmlst_db_for_path(path: pathlib.Path) -> str:
    name = path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    for ext in (".tsv", ".tab", ".csv", ".jsonl", ".ndjson", ".txt"):
        if name.lower().endswith(ext):
            name = name[: -len(ext)]
            break
    return _slugify_db(name)


class _WrongFieldCountRow(dict):  # type: ignore[type-arg]
    """Internal sentinel for a delimited row whose field count differs from the header."""

    def __init__(self, row_no: int, got_fields: int, expected_fields: int) -> None:
        super().__init__()
        self.row_no = row_no
        self.got_fields = got_fields
        self.expected_fields = expected_fields


def _ci_lookup(row: Mapping[str, object]) -> dict[str, object]:
    return {k.strip().lower(): v for k, v in row.items()}


def _first_col(ci_row: Mapping[str, object], names: Iterable[str]) -> str | None:
    for name in names:
        val = _clean_text(ci_row.get(name.lower()))
        if val is not None:
            return val
    return None


def _all_col_tokens(
    ci_row: Mapping[str, object],
    names: Iterable[str],
    strip_prefix: str = "",
) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for name in names:
        for tok in _split_tokens(ci_row.get(name.lower()), strip_prefix=strip_prefix):
            if tok not in seen:
                seen.add(tok)
                out.append(tok)
    return out


def _read_utf8_text(path: pathlib.Path) -> str:
    try:
        with path.open("rb") as fh:
            raw = fh.read()
    except OSError as exc:
        raise PortalInputError(f"{path}: cannot read file: {exc}") from None

    if raw[:2] == b"\x1f\x8b":
        try:
            raw = gzip.decompress(raw)
        except (OSError, EOFError, gzip.BadGzipFile) as exc:
            raise PortalInputError(f"{path}: invalid gzip stream: {exc}") from None

    bom_offset = 3 if raw.startswith(b"\xef\xbb\xbf") else 0
    try:
        return raw[bom_offset:].decode("utf-8")
    except UnicodeDecodeError as exc:
        offset = bom_offset + exc.start
        raise PortalInputError(
            f"{path}: invalid UTF-8 byte at offset {offset}"
        ) from None


def validate_header(
    portal: str,
    fieldnames: Iterable[str | None],
    source: str | pathlib.Path = "<input>",
    row_no: int = 1,
) -> None:
    portal_name = canonical_portal(portal)
    cols = {c.strip().lower() for c in fieldnames if c is not None and c.strip()}
    if not cols:
        raise PortalInputError(f"{source}: row {row_no}: missing header")
    allowed = PORTAL_ID_COLUMNS[portal_name]
    if cols.isdisjoint(allowed):
        raise PortalInputError(
            f"{source}: row {row_no}: header has no recognized identifier column for {portal_name}"
        )


def _split_cr_lf_lines(text: str) -> list[str]:
    """Splits text only on CR, LF, and CRLF, matching `io.StringIO(..., newline="")`."""
    if not text:
        return []
    lines = _CRLF_RE.split(text)
    if text.endswith(("\r", "\n")):
        lines.pop()
    return lines


def read_table_rows_with_count(
    path: pathlib.Path,
    delimiter: str | None = None,
    portal: str | None = None,
) -> tuple[list[dict[str, object]], int]:
    """Reads TSV, CSV, or JSONL (plain or `.gz`) rows and returns `(rows, raw_rows_in)`.

    Disables CSV quoting on tab-separated tables (`csv.QUOTE_NONE`) with exact
    physical line-count verification. TSV line counting and JSONL reading split
    lines only on CR, LF, and CRLF, so raw U+0085, U+2028, and U+2029 inside
    JSONL values (and all eight non-CR/LF Unicode line separators inside TSV
    fields) read cleanly with exit code 0, and literal `"` characters inside
    TSV fields never swallow rows. Uses strict RFC-4180 CSV parsing
    (`strict=True`) on non-tab delimited tables: an unclosed quote at EOF,
    invalid quote syntax, a multiline row whose field count differs from
    `len(header)`, or a CSV field spanning lines with `len(header) - 1` or more
    delimiters fails closed with `PortalInputError` (exit code 2). A CSV field
    spanning lines with fewer than `len(header) - 1` delimiters (including a
    stray quote pair over a short row that joins two records into one row with
    `len(header) - 2` delimiters and a line break) reads as 1 row with exit
    code 0 and is counted in `rows_multiline` by `normalize_row_batches`.
    Validates UTF-8 with byte offsets and checks headers when `portal` is given.
    """
    text = _read_utf8_text(path)
    name_low = path.name.lower()
    stem_low = name_low[:-3] if name_low.endswith(".gz") else name_low

    if stem_low.endswith(".jsonl") or stem_low.endswith(".ndjson"):
        rows: list[dict[str, object]] = []
        checked_header = False
        for line_no, raw in enumerate(_split_cr_lf_lines(text), 1):
            line = raw.strip(" \t")
            if not line:
                continue
            try:
                obj = json.loads(line)
            except json.JSONDecodeError as exc:
                raise PortalInputError(f"{path}: row {line_no}: invalid JSON: {exc.msg}") from None
            if not isinstance(obj, dict):
                raise PortalInputError(f"{path}: row {line_no}: expected JSON object")
            if portal is not None and not checked_header:
                validate_header(portal, [str(k) for k in obj.keys()], path, row_no=line_no)
                checked_header = True
            rows.append(obj)
        if portal is not None and not rows:
            raise PortalInputError(f"{path}: row 1: empty JSONL input")
        return rows, len(rows)

    lines = _split_cr_lf_lines(text)
    if not lines or not lines[0].strip():
        if portal is not None:
            raise PortalInputError(f"{path}: row 1: missing header")
        return [], 0

    first_line = lines[0]
    if delimiter is None:
        if stem_low.endswith(".csv"):
            delim = ","
        elif stem_low.endswith(".tsv") or stem_low.endswith(".tab"):
            delim = "\t"
        else:
            delim = "\t" if "\t" in first_line else ","
    else:
        delim = delimiter

    handle = io.StringIO(text, newline="")
    if delim == "\t":
        reader = csv.reader(handle, delimiter=delim, quoting=csv.QUOTE_NONE)
    else:
        reader = csv.reader(handle, delimiter=delim, strict=True)
    try:
        header = next(reader, None)
        if header is None or not any(c.strip() for c in header):
            if portal is not None:
                raise PortalInputError(f"{path}: row 1: missing header")
            return [], 0
        if portal is not None:
            validate_header(portal, header, path, row_no=1)
        expected_cols = len(header)
        rows = []
        prev_line_num = reader.line_num
        for fields in reader:
            end_line = reader.line_num
            line_span = end_line - prev_line_num
            start_line = prev_line_num + 1
            prev_line_num = end_line
            if not fields:
                continue
            if len(fields) != expected_cols:
                if delim != "\t" and line_span > 1:
                    raise PortalInputError(
                        f"{path}: row {start_line}: multiline CSV row has {len(fields)} fields, "
                        f"expected {expected_cols}"
                    )
                rows.append(_WrongFieldCountRow(start_line, len(fields), expected_cols))
            else:
                if delim != "\t" and any(
                    ("\n" in field or "\r" in field) and field.count(delim) >= expected_cols - 1
                    for field in fields
                ):
                    raise PortalInputError(
                        f"{path}: row {start_line}: multiline CSV field contains at least "
                        f"{expected_cols - 1} delimiters"
                    )
                rows.append(dict(zip(header, fields)))
    except csv.Error as exc:
        raise PortalInputError(f"{path}: row {reader.line_num}: CSV parse error: {exc}") from None

    if delim == "\t":
        raw_rows_in = sum(1 for ln in lines[1:] if ln != "")
        if len(rows) != raw_rows_in:
            raise PortalInputError(
                f"{path}: row count mismatch: parsed {len(rows)} rows from {raw_rows_in} non-empty data lines"
            )
    else:
        raw_rows_in = len(rows)
    return rows, raw_rows_in


def read_table_rows(path: pathlib.Path, delimiter: str | None = None) -> Iterator[dict[str, object]]:
    """Reads TSV, CSV, or JSONL (plain or `.gz`) rows as dictionaries."""
    rows, _ = read_table_rows_with_count(path, delimiter=delimiter)
    yield from rows


def _extract_ebi_amr(
    ci_row: Mapping[str, object],
    default_db: str | None = None,
) -> tuple[dict[str, object] | None, list[tuple[str, str, str]], str | None]:
    del default_db
    biosamples = _all_col_tokens(
        ci_row,
        ("biosample_id", "biosample_accession", "biosample"),
        strip_prefix="BIOSAMPLE:",
    )
    secondary_samples = _all_col_tokens(
        ci_row,
        ("secondary_sample_accession", "sample_accession", "ena_sample"),
    )
    runs = _all_col_tokens(
        ci_row,
        ("run_accession", "sra_accession", "ena_run", "run"),
    )
    assemblies = _all_col_tokens(
        ci_row,
        ("assembly_id", "assembly_accession", "gca_accession", "genbank_assembly", "refseq_assembly"),
    )
    bioprojects = _all_col_tokens(
        ci_row,
        ("bioproject_accession", "bioproject", "project_accession"),
        strip_prefix="BIOPROJECT:",
    )
    secondary_studies = _all_col_tokens(
        ci_row,
        ("secondary_study_accession", "study_accession", "ena_study"),
    )
    genome_id = (
        _first_col(ci_row, ("genome_id", "isolate_id", "sample_id"))
        or (biosamples[0] if biosamples else None)
        or (secondary_samples[0] if secondary_samples else None)
        or (runs[0] if runs else None)
        or (assemblies[0] if assemblies else None)
    )
    if genome_id is None:
        return None, [], "missing_identifier"

    species = _normalize_species(
        _first_col(ci_row, ("species", "scientific_name", "organism")),
    )
    strain = _collapse_ws(_first_col(ci_row, ("strain", "isolate", "sample_alias")))
    subject_id = _collapse_ws(_first_col(ci_row, ("subject_id", "patient_id", "host_subject_id")))
    fasta_path = _first_col(ci_row, ("fasta_path", "assembly_path"))
    pmids: list[str] = []
    for col in ("pmid", "pubmed_id", "publication", "amr_associated_publications"):
        pmids.extend(_clean_pmids(ci_row.get(col)))

    synonyms: list[tuple[str, str, str]] = []
    for b in biosamples:
        for s in secondary_samples:
            if b != s:
                synonyms.append(("sample", b, s))
    sample_anchors = biosamples or secondary_samples
    for r in runs:
        for anchor in sample_anchors:
            if r != anchor:
                synonyms.append(("run_to_sample", r, anchor))
    for bp in bioprojects:
        for st in secondary_studies:
            if bp != st:
                synonyms.append(("study", bp, st))

    rec = {
        "genome_id": genome_id,
        "portal": "ebi_amr",
        "species": species,
        "biosample_accessions": biosamples + [s for s in secondary_samples if s not in biosamples],
        "_primary_biosamples": biosamples,
        "_secondary_samples": secondary_samples,
        "assembly_accessions": assemblies,
        "sra_accessions": runs,
        "bioproject_accessions": bioprojects + [s for s in secondary_studies if s not in bioprojects],
        "pmids": pmids,
        "strain": strain,
        "subject_id": subject_id,
        "fasta_path": fasta_path,
    }
    return rec, synonyms, None


def _extract_cryptic(
    ci_row: Mapping[str, object],
    default_db: str | None = None,
) -> tuple[dict[str, object] | None, list[tuple[str, str, str]], str | None]:
    del default_db
    biosamples = _all_col_tokens(
        ci_row,
        ("biosample", "biosample_accession", "biosample_id"),
        strip_prefix="BIOSAMPLE:",
    )
    ena_samples = _all_col_tokens(
        ci_row,
        ("ena_sample", "ers_accession", "secondary_sample_accession", "sample_accession"),
    )
    runs = _all_col_tokens(
        ci_row,
        ("ena_run", "run_accession", "sra_accession", "err_accession"),
    )
    assemblies = _all_col_tokens(
        ci_row,
        ("assembly_accession", "gca_accession", "genbank_assembly"),
    )
    bioprojects = _all_col_tokens(
        ci_row,
        ("bioproject", "bioproject_accession"),
        strip_prefix="BIOPROJECT:",
    )
    ena_studies = _all_col_tokens(
        ci_row,
        ("ena_study", "study_accession", "secondary_study_accession"),
    )
    genome_id = (
        _first_col(ci_row, ("uniqueid", "genome_id", "sample_id"))
        or (biosamples[0] if biosamples else None)
        or (ena_samples[0] if ena_samples else None)
        or (runs[0] if runs else None)
    )
    if genome_id is None:
        return None, [], "missing_identifier"

    species = _normalize_species(
        _first_col(ci_row, ("species", "organism", "scientific_name")),
        default="Mycobacterium tuberculosis",
    )
    site_id = _collapse_ws(_first_col(ci_row, ("siteid", "site_id")))
    subj_raw = _collapse_ws(_first_col(ci_row, ("subjid", "subject_id", "patient_id")))
    if site_id and subj_raw and ":" not in subj_raw:
        subject_id = f"{site_id}:{subj_raw}"
    else:
        subject_id = subj_raw
    strain = _collapse_ws(_first_col(ci_row, ("strain", "isolate")))
    fasta_path = _first_col(ci_row, ("fasta_path", "assembly_path"))
    pmids: list[str] = []
    for col in ("pmid", "pubmed_id", "publication"):
        pmids.extend(_clean_pmids(ci_row.get(col)))

    synonyms: list[tuple[str, str, str]] = []
    for b in biosamples:
        for e in ena_samples:
            if b != e:
                synonyms.append(("sample", b, e))
    anchors = biosamples or ena_samples
    for r in runs:
        for a in anchors:
            if r != a:
                synonyms.append(("run_to_sample", r, a))
    for bp in bioprojects:
        for st in ena_studies:
            if bp != st:
                synonyms.append(("study", bp, st))

    rec = {
        "genome_id": genome_id,
        "portal": "cryptic",
        "species": species,
        "biosample_accessions": biosamples + [e for e in ena_samples if e not in biosamples],
        "_primary_biosamples": biosamples,
        "_secondary_samples": ena_samples,
        "assembly_accessions": assemblies,
        "sra_accessions": runs,
        "bioproject_accessions": bioprojects + [s for s in ena_studies if s not in bioprojects],
        "pmids": pmids,
        "strain": strain,
        "subject_id": subject_id,
        "fasta_path": fasta_path,
    }
    return rec, synonyms, None


def _extract_ncbi_pd(
    ci_row: Mapping[str, object],
    default_db: str | None = None,
) -> tuple[dict[str, object] | None, list[tuple[str, str, str]], str | None]:
    del default_db
    biosamples = _all_col_tokens(
        ci_row,
        ("biosample_acc", "biosample", "biosample_accession"),
        strip_prefix="BIOSAMPLE:",
    )
    secondary_samples = _all_col_tokens(
        ci_row,
        ("sra_sample", "secondary_sample_accession", "srs_accession"),
    )
    genbank_asm = _all_col_tokens(
        ci_row,
        ("asm_acc", "assembly", "assembly_accession", "genbank_assembly_accession"),
    )
    refseq_asm = _all_col_tokens(
        ci_row,
        ("refseq_asm_acc", "refseq_assembly", "refseq_assembly_accession"),
    )
    runs = _all_col_tokens(
        ci_row,
        ("run", "sra_acc", "sra_run", "sra_accession", "run_accession"),
    )
    bioprojects = _all_col_tokens(
        ci_row,
        ("bioproject_acc", "bioproject", "bioproject_accession"),
        strip_prefix="BIOPROJECT:",
    )
    secondary_studies = _all_col_tokens(
        ci_row,
        ("sra_study", "secondary_study_accession", "study_accession"),
    )
    genome_id = (
        _first_col(ci_row, ("genome_id", "target_acc", "pdt_acc", "isolate_acc"))
        or (biosamples[0] if biosamples else None)
        or (secondary_samples[0] if secondary_samples else None)
        or (genbank_asm[0] if genbank_asm else None)
        or (runs[0] if runs else None)
    )
    if genome_id is None:
        return None, [], "missing_identifier"

    species = _normalize_species(
        _first_col(ci_row, ("scientific_name", "species", "organism_group", "organism")),
    )
    strain = _collapse_ws(_first_col(ci_row, ("strain", "isolate", "isolate_identifiers")))
    subject_id = _collapse_ws(_first_col(ci_row, ("host_subject_id", "subject_id", "patient_id")))
    fasta_path = _first_col(ci_row, ("fasta_path", "assembly_path"))
    pmids: list[str] = []
    for col in ("pmid", "pubmed_id", "publication"):
        pmids.extend(_clean_pmids(ci_row.get(col)))

    synonyms: list[tuple[str, str, str]] = []
    for b in biosamples:
        for s in secondary_samples:
            if b != s:
                synonyms.append(("sample", b, s))
    anchors = biosamples or secondary_samples
    for r in runs:
        for a in anchors:
            if r != a:
                synonyms.append(("run_to_sample", r, a))
    for g in genbank_asm:
        for rf in refseq_asm:
            if g != rf:
                synonyms.append(("assembly", g, rf))
    for bp in bioprojects:
        for st in secondary_studies:
            if bp != st:
                synonyms.append(("study", bp, st))

    assemblies = genbank_asm + [a for a in refseq_asm if a not in genbank_asm]
    rec = {
        "genome_id": genome_id,
        "portal": "ncbi_pd",
        "species": species,
        "biosample_accessions": biosamples + [s for s in secondary_samples if s not in biosamples],
        "_primary_biosamples": biosamples,
        "_secondary_samples": secondary_samples,
        "assembly_accessions": assemblies,
        "sra_accessions": runs,
        "bioproject_accessions": bioprojects + [s for s in secondary_studies if s not in bioprojects],
        "pmids": pmids,
        "strain": strain,
        "subject_id": subject_id,
        "fasta_path": fasta_path,
    }
    return rec, synonyms, None


def _extract_enterobase(
    ci_row: Mapping[str, object],
    default_db: str | None = None,
) -> tuple[dict[str, object] | None, list[tuple[str, str, str]], str | None]:
    del default_db
    biosamples = _all_col_tokens(
        ci_row,
        ("sample id", "biosample", "biosample_accession", "biosample id"),
        strip_prefix="BIOSAMPLE:",
    )
    secondary_samples = _all_col_tokens(
        ci_row,
        ("secondary sample accession", "secondary_sample_accession", "ena_sample"),
    )
    runs = _all_col_tokens(
        ci_row,
        ("accession", "sra accession", "sra_accession", "run", "run_accession"),
    )
    assemblies = _all_col_tokens(
        ci_row,
        ("assembly accession", "assembly_accession", "genbank assembly", "gca"),
    )
    bioprojects = _all_col_tokens(
        ci_row,
        ("project id", "bioproject", "bioproject_accession"),
        strip_prefix="BIOPROJECT:",
    )
    secondary_studies = _all_col_tokens(
        ci_row,
        ("study accession", "study_accession", "secondary_study_accession"),
    )
    genome_id = (
        _first_col(ci_row, ("uberstrain", "assembly barcode", "barcode", "genome_id"))
        or (biosamples[0] if biosamples else None)
        or (secondary_samples[0] if secondary_samples else None)
        or (runs[0] if runs else None)
        or (assemblies[0] if assemblies else None)
        or _first_col(ci_row, ("name",))
    )
    if genome_id is None:
        return None, [], "missing_identifier"

    species = _normalize_species(_first_col(ci_row, ("species", "organism", "scientific_name")))
    strain = _collapse_ws(_first_col(ci_row, ("name", "strain", "isolate")))
    subject_id = _collapse_ws(_first_col(ci_row, ("subject id", "subject_id", "patient id", "patient_id")))
    fasta_path = _first_col(ci_row, ("fasta_path", "assembly_path"))
    pmids: list[str] = []
    for col in ("pmid", "pubmed_id", "publication", "reference"):
        pmids.extend(_clean_pmids(ci_row.get(col)))

    synonyms: list[tuple[str, str, str]] = []
    for b in biosamples:
        for s in secondary_samples:
            if b != s:
                synonyms.append(("sample", b, s))
    anchors = biosamples or secondary_samples
    for r in runs:
        for a in anchors:
            if r != a:
                synonyms.append(("run_to_sample", r, a))
    for bp in bioprojects:
        for st in secondary_studies:
            if bp != st:
                synonyms.append(("study", bp, st))

    rec = {
        "genome_id": genome_id,
        "portal": "enterobase",
        "species": species,
        "biosample_accessions": biosamples + [s for s in secondary_samples if s not in biosamples],
        "_primary_biosamples": biosamples,
        "_secondary_samples": secondary_samples,
        "assembly_accessions": assemblies,
        "sra_accessions": runs,
        "bioproject_accessions": bioprojects + [s for s in secondary_studies if s not in bioprojects],
        "pmids": pmids,
        "strain": strain,
        "subject_id": subject_id,
        "fasta_path": fasta_path,
    }
    return rec, synonyms, None


def _extract_pubmlst(
    ci_row: Mapping[str, object],
    default_db: str | None = None,
) -> tuple[dict[str, object] | None, list[tuple[str, str, str]], str | None]:
    biosamples = _all_col_tokens(
        ci_row,
        ("biosample_accession", "biosample", "biosample_id"),
        strip_prefix="BIOSAMPLE:",
    )
    ena_samples = _all_col_tokens(
        ci_row,
        ("ena_sample", "secondary_sample_accession", "sample_accession"),
    )
    runs = _all_col_tokens(
        ci_row,
        ("ena_run_accession", "ena_run", "sra_accession", "run_accession"),
    )
    genbank_asm = _all_col_tokens(
        ci_row,
        ("assembly_accession", "genbank_accession", "genbank_assembly"),
    )
    refseq_asm = _all_col_tokens(
        ci_row,
        ("refseq_accession", "refseq_assembly"),
    )
    bioprojects = _all_col_tokens(
        ci_row,
        ("bioproject_accession", "bioproject"),
        strip_prefix="BIOPROJECT:",
    )
    ena_studies = _all_col_tokens(
        ci_row,
        ("ena_study", "study_accession", "secondary_study_accession"),
    )
    species = _normalize_species(_first_col(ci_row, ("species", "organism", "scientific_name")))

    pub_id = _first_col(ci_row, ("pubmlst_id", "id"))
    if pub_id is None:
        return None, [], "missing_numeric_pubmlst_id"

    db_col = _first_col(ci_row, ("database", "pubmlst_database", "pubmlst_db", "db", "scheme"))
    if pub_id.isascii() and pub_id.isdigit():
        if db_col is not None:
            db_name = _slugify_db(db_col)
        elif default_db is not None:
            db_name = _slugify_db(default_db)
        elif species is not None:
            db_name = _slugify_db(species)
        else:
            db_name = "default"
        genome_id = f"pubmlst:{db_name}:{pub_id}"
    else:
        parts = pub_id.split(":")
        if (
            len(parts) == 3
            and parts[0].lower() == "pubmlst"
            and parts[1].strip()
            and parts[2].isascii()
            and parts[2].isdigit()
        ):
            genome_id = f"pubmlst:{_slugify_db(parts[1])}:{parts[2]}"
        else:
            return None, [], "non_numeric_pubmlst_id"

    strain = _collapse_ws(_first_col(ci_row, ("strain", "isolate", "aliases")))
    subject_id = _collapse_ws(_first_col(ci_row, ("patient_id", "subject_id", "host_id")))
    fasta_path = _first_col(ci_row, ("fasta_path", "assembly_path"))
    pmids: list[str] = []
    for col in ("pubmed_id", "pmid", "references", "publication"):
        pmids.extend(_clean_pmids(ci_row.get(col)))

    synonyms: list[tuple[str, str, str]] = []
    for b in biosamples:
        for e in ena_samples:
            if b != e:
                synonyms.append(("sample", b, e))
    anchors = biosamples or ena_samples
    for r in runs:
        for a in anchors:
            if r != a:
                synonyms.append(("run_to_sample", r, a))
    for g in genbank_asm:
        for rf in refseq_asm:
            if g != rf:
                synonyms.append(("assembly", g, rf))
    for bp in bioprojects:
        for st in ena_studies:
            if bp != st:
                synonyms.append(("study", bp, st))

    assemblies = genbank_asm + [a for a in refseq_asm if a not in genbank_asm]
    rec = {
        "genome_id": genome_id,
        "portal": "pubmlst",
        "species": species,
        "biosample_accessions": biosamples + [e for e in ena_samples if e not in biosamples],
        "_primary_biosamples": biosamples,
        "_secondary_samples": ena_samples,
        "assembly_accessions": assemblies,
        "sra_accessions": runs,
        "bioproject_accessions": bioprojects + [s for s in ena_studies if s not in bioprojects],
        "pmids": pmids,
        "strain": strain,
        "subject_id": subject_id,
        "fasta_path": fasta_path,
    }
    return rec, synonyms, None


EXTRACTORS = {
    "ebi_amr": _extract_ebi_amr,
    "cryptic": _extract_cryptic,
    "ncbi_pd": _extract_ncbi_pd,
    "enterobase": _extract_enterobase,
    "pubmlst": _extract_pubmlst,
}


def _scalars_conflict(field: str, a: object, b: object) -> bool:
    if a is None or b is None:
        return False
    sa = str(a)
    sb = str(b)
    if field in ("species", "strain", "subject_id"):
        return sa.upper() != sb.upper()
    return sa != sb


def _biosamples_conflict(
    existing_primary: set[str],
    rec_primary: set[str],
    existing_secondary: set[str],
    rec_secondary: set[str],
    existing_all: set[str],
    rec_all: set[str],
) -> bool:
    if existing_primary and rec_primary and existing_primary != rec_primary:
        return True
    if existing_secondary and rec_secondary and existing_secondary != rec_secondary:
        return True
    if existing_all and rec_all and existing_all.isdisjoint(rec_all):
        return True
    return False


def normalize_row_batches(
    portal: str,
    batches: Iterable[tuple[str, str | None, Iterable[Mapping[str, object]], int | None]],
) -> tuple[list[dict[str, object]], list[tuple[str, str, str]], dict[str, object]]:
    """Normalizes one or more portal file batches with exact per-file row accounting.

    Each batch tuple is `(source_label, default_db, rows, expected_rows_in)`.
    Compatible repeated rows for the same `genome_id` (including rows that
    differ only in sequencing runs or assemblies) are merged and counted in
    `rows_merged`. Rows for the same `genome_id` with conflicting non-empty
    BioSamples or scalar metadata (`species`, `strain`, `subject_id`,
    `fasta_path`) are all refused and counted in `rows_refused` so conflicting
    metadata is never silently dropped. Any parsed data row containing a field
    with a CR or LF line break is counted in `rows_multiline` per file and
    totaled in the summary alongside `rows_in`, `rows_out`, `rows_merged`, and
    `rows_refused` (orthogonal to `rows_in == rows_out + rows_merged + rows_refused`).
    """
    portal_name = canonical_portal(portal)
    extract = EXTRACTORS[portal_name]
    merged: dict[str, dict[str, object]] = {}
    conflicted_keys: set[str] = set()
    per_file: list[dict[str, object]] = []
    refused_reasons: dict[str, int] = {}
    refused_row_messages: list[str] = []

    for file_idx, (source_label, default_db, rows, expected_in) in enumerate(batches):
        fstat: dict[str, object] = {
            "source": source_label,
            "rows_in": 0,
            "rows_out": 0,
            "rows_merged": 0,
            "rows_refused": 0,
            "rows_multiline": 0,
        }
        per_file.append(fstat)
        checked_cols = False
        for row_idx, raw_row in enumerate(rows, 1):
            fstat["rows_in"] = int(fstat["rows_in"]) + 1
            if isinstance(raw_row, _WrongFieldCountRow):
                fstat["rows_refused"] = int(fstat["rows_refused"]) + 1
                refused_reasons["wrong_field_count"] = (
                    refused_reasons.get("wrong_field_count", 0) + 1
                )
                refused_row_messages.append(
                    f"row {raw_row.row_no}: field count {raw_row.got_fields} "
                    f"does not match header field count {raw_row.expected_fields}"
                )
                continue
            if any(isinstance(v, str) and ("\n" in v or "\r" in v) for v in raw_row.values()):
                fstat["rows_multiline"] = int(fstat["rows_multiline"]) + 1
            if None in raw_row:
                fstat["rows_refused"] = int(fstat["rows_refused"]) + 1
                refused_reasons["wrong_field_count"] = (
                    refused_reasons.get("wrong_field_count", 0) + 1
                )
                refused_row_messages.append(
                    f"row {row_idx + 1}: unexpected extra fields beyond header"
                )
                continue
            ci_row = _ci_lookup(raw_row)
            if not checked_cols:
                validate_header(portal_name, ci_row.keys(), source_label, row_no=row_idx)
                checked_cols = True
            rec, syns, refuse_reason = extract(ci_row, default_db=default_db)
            if rec is None:
                fstat["rows_refused"] = int(fstat["rows_refused"]) + 1
                reason_key = refuse_reason or "refused_row"
                refused_reasons[reason_key] = refused_reasons.get(reason_key, 0) + 1
                continue

            gid = str(rec["genome_id"])
            if gid in conflicted_keys:
                fstat["rows_refused"] = int(fstat["rows_refused"]) + 1
                refused_reasons["conflicting_duplicate_key"] = (
                    refused_reasons.get("conflicting_duplicate_key", 0) + 1
                )
                continue

            rec_primary_bio = set(rec.get("_primary_biosamples", []))  # type: ignore[arg-type]
            rec_secondary_bio = set(rec.get("_secondary_samples", []))  # type: ignore[arg-type]
            rec_all_bio = set(rec["biosample_accessions"])  # type: ignore[arg-type]

            existing = merged.get(gid)
            if existing is None:
                merged[gid] = {
                    "genome_id": gid,
                    "portal": portal_name,
                    "species": rec["species"],
                    "biosample_accessions": rec_all_bio,
                    "_primary_biosamples": rec_primary_bio,
                    "_secondary_samples": rec_secondary_bio,
                    "assembly_accessions": set(rec["assembly_accessions"]),
                    "sra_accessions": set(rec["sra_accessions"]),
                    "bioproject_accessions": set(rec["bioproject_accessions"]),
                    "pmids": set(rec["pmids"]),
                    "strain": rec["strain"],
                    "subject_id": rec["subject_id"],
                    "fasta_path": rec["fasta_path"],
                    "_owner_file": file_idx,
                    "_merged_files": [],
                    "_synonyms": list(syns),
                }
                fstat["rows_out"] = int(fstat["rows_out"]) + 1
            else:
                has_conflict = any(
                    _scalars_conflict(scalar, existing[scalar], rec[scalar])
                    for scalar in ("species", "strain", "subject_id", "fasta_path")
                ) or _biosamples_conflict(
                    existing["_primary_biosamples"],  # type: ignore[arg-type]
                    rec_primary_bio,
                    existing["_secondary_samples"],  # type: ignore[arg-type]
                    rec_secondary_bio,
                    existing["biosample_accessions"],  # type: ignore[arg-type]
                    rec_all_bio,
                )
                if has_conflict:
                    conflicted_keys.add(gid)
                    owner_idx = int(existing["_owner_file"])
                    per_file[owner_idx]["rows_out"] = int(per_file[owner_idx]["rows_out"]) - 1
                    per_file[owner_idx]["rows_refused"] = int(per_file[owner_idx]["rows_refused"]) + 1
                    refused_reasons["conflicting_duplicate_key"] = (
                        refused_reasons.get("conflicting_duplicate_key", 0) + 1
                    )
                    for m_idx in existing["_merged_files"]:  # type: ignore[union-attr]
                        per_file[m_idx]["rows_merged"] = int(per_file[m_idx]["rows_merged"]) - 1
                        per_file[m_idx]["rows_refused"] = int(per_file[m_idx]["rows_refused"]) + 1
                        refused_reasons["conflicting_duplicate_key"] = (
                            refused_reasons.get("conflicting_duplicate_key", 0) + 1
                        )
                    fstat["rows_refused"] = int(fstat["rows_refused"]) + 1
                    refused_reasons["conflicting_duplicate_key"] = (
                        refused_reasons.get("conflicting_duplicate_key", 0) + 1
                    )
                    del merged[gid]
                else:
                    existing["_primary_biosamples"].update(rec_primary_bio)  # type: ignore[union-attr]
                    existing["_secondary_samples"].update(rec_secondary_bio)  # type: ignore[union-attr]
                    for field in (
                        "biosample_accessions",
                        "assembly_accessions",
                        "sra_accessions",
                        "bioproject_accessions",
                        "pmids",
                    ):
                        existing[field].update(rec[field])  # type: ignore[union-attr]
                    for scalar in ("species", "strain", "subject_id", "fasta_path"):
                        if existing[scalar] is None and rec[scalar] is not None:
                            existing[scalar] = rec[scalar]
                    existing["_synonyms"].extend(syns)  # type: ignore[union-attr]
                    existing["_merged_files"].append(file_idx)  # type: ignore[union-attr]
                    fstat["rows_merged"] = int(fstat["rows_merged"]) + 1

        if expected_in is not None and int(fstat["rows_in"]) != expected_in:
            raise PortalInputError(
                f"{source_label}: row accounting mismatch: expected {expected_in} rows in, read {fstat['rows_in']}"
            )

    synonyms_set: set[tuple[str, str, str]] = set()
    records_out: list[dict[str, object]] = []
    for gid in sorted(merged, key=genome_id_sort_key):
        m = merged[gid]
        for kind, a, b in m["_synonyms"]:  # type: ignore[union-attr]
            if kind in ("sample", "study", "assembly") and b < a:
                a, b = b, a
            synonyms_set.add((kind, a, b))

        out: dict[str, object] = {
            "genome_id": gid,
            "portal": m["portal"],
        }
        if m["species"] is not None:
            out["species"] = m["species"]
        bios = sorted(m["biosample_accessions"])  # type: ignore[arg-type]
        if bios:
            out["biosample_accession"] = bios[0]
            if len(bios) > 1:
                out["biosample_aliases"] = bios[1:]
        asms = sorted(m["assembly_accessions"])  # type: ignore[arg-type]
        if asms:
            out["assembly_accession"] = ";".join(asms)
        sras = sorted(m["sra_accessions"])  # type: ignore[arg-type]
        if sras:
            out["sra_accession"] = ";".join(sras)
        bps = sorted(m["bioproject_accessions"])  # type: ignore[arg-type]
        if bps:
            out["bioproject_accession"] = bps[0]
            if len(bps) > 1:
                out["bioproject_aliases"] = bps[1:]
        pmids = sorted(m["pmids"])  # type: ignore[arg-type]
        if pmids:
            out["pmid"] = ";".join(pmids)
        if m["strain"] is not None:
            out["strain"] = m["strain"]
        if m["subject_id"] is not None:
            out["subject_id"] = m["subject_id"]
        if m["fasta_path"] is not None:
            out["fasta_path"] = m["fasta_path"]
        records_out.append(out)

    total_in = 0
    total_out = 0
    total_merged = 0
    total_refused = 0
    total_multiline = 0
    for fstat in per_file:
        fi_in = int(fstat["rows_in"])
        fi_out = int(fstat["rows_out"])
        fi_merged = int(fstat["rows_merged"])
        fi_refused = int(fstat["rows_refused"])
        fi_multiline = int(fstat["rows_multiline"])
        if fi_in != fi_out + fi_merged + fi_refused:
            raise PortalInputError(
                f"{fstat['source']}: row accounting mismatch: "
                f"rows_in={fi_in} != rows_out({fi_out}) + rows_merged({fi_merged}) + rows_refused({fi_refused})"
            )
        total_in += fi_in
        total_out += fi_out
        total_merged += fi_merged
        total_refused += fi_refused
        total_multiline += fi_multiline

    if total_out != len(records_out) or total_in != total_out + total_merged + total_refused:
        raise PortalInputError(
            f"{portal_name}: total row accounting mismatch: "
            f"rows_in={total_in}, rows_out={total_out}, emitted={len(records_out)}, "
            f"rows_merged={total_merged}, rows_refused={total_refused}"
        )

    stats: dict[str, object] = {
        "portal": portal_name,
        "rows_in": total_in,
        "rows_out": total_out,
        "rows_merged": total_merged,
        "rows_refused": total_refused,
        "rows_multiline": total_multiline,
        "conflicting_keys_refused": len(conflicted_keys),
        "refused_reasons": dict(sorted(refused_reasons.items())),
        "refused_row_messages": refused_row_messages,
        "per_file": per_file,
    }
    return records_out, sorted(synonyms_set), stats


def normalize_rows_with_stats(
    portal: str,
    rows: Iterable[Mapping[str, object]],
    *,
    database: str | None = None,
) -> tuple[list[dict[str, object]], list[tuple[str, str, str]], dict[str, object]]:
    """Normalizes raw portal rows and returns `(records, synonyms, stats)`."""
    return normalize_row_batches(portal, [("<rows>", database, rows, None)])


def normalize_rows(
    portal: str,
    rows: Iterable[Mapping[str, object]],
    *,
    database: str | None = None,
) -> tuple[list[dict[str, object]], list[tuple[str, str, str]]]:
    """Normalizes raw portal rows into deduplicated `grm dedup` records and
    sorted synonym triples `(kind, accession_a, accession_b)`.
    """
    records, synonyms, _ = normalize_rows_with_stats(portal, rows, database=database)
    return records, synonyms


def write_query_jsonl(path: pathlib.Path, records: Iterable[Mapping[str, object]]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        for rec in records:
            fh.write(json.dumps(rec, sort_keys=True, ensure_ascii=True) + "\n")
            count += 1
    return count


def write_synonym_tsv(path: pathlib.Path, pairs: Iterable[tuple[str, str, str]]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    deduped = sorted(set(pairs))
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(SYNONYM_HEADER) + "\n")
        for kind, a, b in deduped:
            fh.write(f"{kind}\t{a}\t{b}\n")
    return len(deduped)


def merge_synonym_tsvs(paths: Iterable[pathlib.Path], out_path: pathlib.Path) -> int:
    """Merges synonym TSV files into one deduplicated TSV, splitting lines only on CR, LF, and CRLF."""
    pairs: set[tuple[str, str, str]] = set()
    for p in paths:
        text = _read_utf8_text(p)
        for line_no, raw in enumerate(_split_cr_lf_lines(text), 1):
            if not raw.strip(" \t") or raw.lstrip(" \t").startswith("#"):
                continue
            cols = [c.strip(" \t") for c in raw.split("\t")]
            if line_no == 1 and cols and cols[0].lower() in ("kind", "domain", "type"):
                continue
            if len(cols) < 3:
                raise PortalInputError(f"{p}: row {line_no}: expected 3 tab-separated columns")
            kind, a, b = cols[0].lower(), cols[1].upper(), cols[2].upper()
            if kind in ("sample", "study", "assembly") and b < a:
                a, b = b, a
            pairs.add((kind, a, b))
    return write_synonym_tsv(out_path, pairs)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Normalize public AMR portal metadata into grm dedup query JSONL and INSDC synonym TSV.",
    )
    parser.add_argument(
        "--portal",
        choices=sorted(PORTAL_ALIASES),
        help="Source AMR portal format (ebi_amr/cabbage, cryptic, ncbi_pd/narms, enterobase, pubmlst).",
    )
    parser.add_argument(
        "--input",
        type=pathlib.Path,
        action="append",
        default=[],
        help="Input metadata table (.tsv, .csv, .jsonl, plain or .gz). Repeatable.",
    )
    parser.add_argument(
        "--delimiter",
        default=None,
        help="Optional explicit delimiter override (default: inferred from extension or header).",
    )
    parser.add_argument(
        "--pubmlst-db",
        default=None,
        help="Optional PubMLST database name included in genome_id when no database column is present.",
    )
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        help="Output canonical query JSONL path for `grm dedup screen --query`.",
    )
    parser.add_argument(
        "--synonym-out",
        type=pathlib.Path,
        default=None,
        help="Optional output INSDC/ENA/NCBI synonym TSV path for `grm dedup screen --synonym-map`.",
    )
    parser.add_argument(
        "--merge-synonyms",
        type=pathlib.Path,
        nargs="+",
        default=None,
        help="Merge multiple synonym TSV files into `--synonym-out` without portal conversion.",
    )
    return parser


def _assign_pubmlst_dbs(paths: list[pathlib.Path], explicit_db: str | None) -> list[str | None]:
    if explicit_db is not None:
        return [_slugify_db(explicit_db)] * len(paths)
    raw_names = [_default_pubmlst_db_for_path(p) for p in paths]
    if len(set(raw_names)) == len(raw_names):
        return raw_names
    out: list[str | None] = []
    seen: dict[str, int] = {}
    for p, base in zip(paths, raw_names):
        parent = _slugify_db(p.parent.name) if p.parent.name else ""
        cand = f"{parent}_{base}" if parent and raw_names.count(base) > 1 else base
        count = seen.get(cand, 0) + 1
        seen[cand] = count
        out.append(cand if count == 1 else f"{cand}_{count}")
    return out


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.merge_synonyms is not None:
            if args.synonym_out is None:
                parser.error("--merge-synonyms requires --synonym-out")
            n = merge_synonym_tsvs(args.merge_synonyms, args.synonym_out)
            print(f"merged {n} synonym pairs -> {args.synonym_out}", file=sys.stderr)
            return 0
        if not args.portal or not args.input or args.out is None:
            parser.error("--portal, --input, and --out are required unless using --merge-synonyms")

        portal_name = canonical_portal(args.portal)
        db_names: list[str | None] = (
            _assign_pubmlst_dbs(args.input, args.pubmlst_db)
            if portal_name == "pubmlst"
            else [None] * len(args.input)
        )
        batches: list[tuple[str, str | None, list[dict[str, object]], int]] = []
        for path, db_name in zip(args.input, db_names):
            rows, raw_in = read_table_rows_with_count(
                path,
                delimiter=args.delimiter,
                portal=portal_name,
            )
            batches.append((str(path), db_name, rows, raw_in))

        records, synonyms, stats = normalize_row_batches(portal_name, batches)
        n_rec = write_query_jsonl(args.out, records)
        if n_rec != int(stats["rows_out"]):
            raise PortalInputError(
                f"{args.out}: wrote {n_rec} JSONL records, expected {stats['rows_out']}"
            )
        for note in stats["refused_row_messages"]:  # type: ignore[union-attr]
            print(f"refused: {note}", file=sys.stderr)
        for fstat in stats["per_file"]:  # type: ignore[union-attr]
            print(
                f"{portal_name} file {fstat['source']}: "
                f"rows_in={fstat['rows_in']} rows_out={fstat['rows_out']} "
                f"rows_merged={fstat['rows_merged']} rows_refused={fstat['rows_refused']} "
                f"rows_multiline={fstat['rows_multiline']}",
                file=sys.stderr,
            )
        msg = (
            f"{portal_name}: rows_in={stats['rows_in']} rows_out={n_rec} "
            f"rows_merged={stats['rows_merged']} rows_refused={stats['rows_refused']} "
            f"rows_multiline={stats['rows_multiline']} -> {args.out}"
        )
        if args.synonym_out is not None:
            n_syn = write_synonym_tsv(args.synonym_out, synonyms)
            msg += f"; {n_syn} synonym pairs -> {args.synonym_out}"
        print(msg, file=sys.stderr)
        return 0
    except (PortalInputError, ValueError, OSError, csv.Error) as exc:
        line = " ".join(str(exc).splitlines()).strip()
        print(f"error: {line}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
