"""Benchmark runners, command builders, resource parsers, and grm-kmer-bench-v1 writer.

Supports workloads T1..T5 across grm, fastk, kmc3, jellyfish, ntcard, kmtricks,
ggcat, cuttlefish2, and bcalm2 using Python's standard library only.
"""

from dataclasses import asdict, dataclass
import gzip
import hashlib
import importlib.util
import io
import json
import math
import os
import pathlib
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple
import zlib


def _load_sibling(name: str):
    mod_name = f"_grm_kmer_bench_{name}"
    if mod_name in sys.modules:
        return sys.modules[mod_name]
    path = pathlib.Path(__file__).resolve().parent / f"{name}.py"
    spec = importlib.util.spec_from_file_location(mod_name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    return mod


parity = _load_sibling("parity")
loads_strict_json = parity.loads_strict_json

BENCH_FORMAT = "grm-kmer-bench-v1"

# Workloads T1 through T5.
WORKLOADS: Dict[str, str] = {
    "T1": "Assembly per-genome canonical k-mer counting (FASTA, min_abundance=1)",
    "T2": "Raw paired-end FASTQ counting and abundance recovery (min_abundance>=2)",
    "T3": "Multi-genome presence matrix construction (min_support=2)",
    "T4": "Compacted de Bruijn graph unitig construction over species union",
    "T5": "Direct-from-FASTQ multi-genome matrix construction (min_abundance>=2)",
}

# Supported tool registry: binary name, version args, workloads, parity modes.
TOOL_REGISTRY: Dict[str, Dict[str, Any]] = {
    "grm": {
        "binary": "grm",
        "version_args": None,
        "workloads": ("T1", "T2", "T3", "T4", "T5"),
        "exact_set_parity": True,
        "exact_abundance_parity": False,
        "abundance_cap": None,
        "supports_unitigs": True,
        "supports_matrix": True,
    },
    "fastk": {
        "binary": "FastK",
        "version_args": ["-h"],
        "workloads": ("T1", "T2"),
        "exact_set_parity": True,
        "exact_abundance_parity": True,
        "abundance_cap": 255,
        "supports_unitigs": False,
        "supports_matrix": False,
    },
    "kmc3": {
        "binary": "kmc",
        "version_args": [],
        "workloads": ("T1", "T2"),
        "exact_set_parity": True,
        "exact_abundance_parity": True,
        "abundance_cap": 65535,
        "supports_unitigs": False,
        "supports_matrix": False,
    },
    "jellyfish": {
        "binary": "jellyfish",
        "version_args": ["--version"],
        "workloads": ("T1", "T2"),
        "exact_set_parity": True,
        "exact_abundance_parity": True,
        "abundance_cap": None,
        "supports_unitigs": False,
        "supports_matrix": False,
    },
    "ntcard": {
        "binary": "ntcard",
        "version_args": ["--version"],
        "workloads": ("T1", "T2"),
        "exact_set_parity": False,
        "exact_abundance_parity": False,
        "abundance_cap": None,
        "supports_unitigs": False,
        "supports_matrix": False,
    },
    "kmtricks": {
        "binary": "kmtricks",
        "version_args": ["--version"],
        "workloads": ("T3", "T5"),
        "exact_set_parity": True,
        "exact_abundance_parity": False,
        "abundance_cap": None,
        "supports_unitigs": False,
        "supports_matrix": True,
    },
    "ggcat": {
        "binary": "ggcat",
        "version_args": ["--version"],
        "workloads": ("T3", "T4", "T5"),
        "exact_set_parity": True,
        "exact_abundance_parity": False,
        "abundance_cap": None,
        "supports_unitigs": True,
        "supports_matrix": True,
    },
    "cuttlefish2": {
        "binary": "cuttlefish",
        "version_args": ["--version"],
        "workloads": ("T4",),
        "exact_set_parity": True,
        "exact_abundance_parity": False,
        "abundance_cap": None,
        "supports_unitigs": True,
        "supports_matrix": False,
    },
    "bcalm2": {
        "binary": "bcalm",
        "version_args": ["-version"],
        "workloads": ("T4",),
        "exact_set_parity": True,
        "exact_abundance_parity": False,
        "abundance_cap": None,
        "supports_unitigs": True,
        "supports_matrix": False,
    },
}

# Genome-id, accession, dash, and private-detail hygiene regexes (aligned with
# scripts/c7-outside/scan.py and tests/public_words/rules.py).
GENOME_ID_TOKEN = re.compile(r"(?<![A-Za-z0-9_.])[A-Za-z0-9_]+(?:\.[A-Za-z0-9_]+)?(?![A-Za-z0-9_.])")
BVBRC_ID_SHAPE = re.compile(
    r"(?<![A-Za-z0-9.:+\-])[1-9]\d{0,6}\.[1-9]\d{2,6}(?!(?:[A-Za-z0-9:%\-]|\.\d))"
)
BVBRC_CONTEXT_SHORT = re.compile(
    r"(?i)\b(?:genome(?:_id)?|isolate|sample|strain|taxon|bvbrc|id)[ \t]*[:=#]?[ \t]*([1-9]\d{0,6}\.[1-9]\d{0,6})(?!(?:[A-Za-z0-9:%\-]|\.\d))"
)
BVBRC_PATH_SHORT = re.compile(
    r"(?:^|[\s\"'(=/\\])([1-9]\d{0,6}\.[1-9]\d{0,6})(?=(?:\.(?:fna|fa|fasta|fastq|fq|kset|gz|tsv|json)\b|_[A-Za-z0-9]))"
)
# Synthetic Z-series prefixes (GCZ_, ZRR) let tests cover all four accession tags off real registries.
ASSEMBLY_ACC_RE = re.compile(r"(?<![A-Za-z0-9_])GC[AFZ]_\d+(?:\.\d+)?(?![A-Za-z0-9_])")
RUN_ACC_RE = re.compile(r"(?<![A-Za-z0-9_])[SEDZ]RR\d{5,}(?![A-Za-z0-9_])")
BIOSAMPLE_RE = re.compile(r"(?<![A-Za-z0-9_])SAM[NED][A-Z]?\d{5,}(?![A-Za-z0-9_])")
BIOPROJECT_RE = re.compile(r"(?<![A-Za-z0-9_])PRJ[NED][A-Z]\d{4,}(?![A-Za-z0-9_])")

_NON_ID_LABEL_BEFORE_RE = re.compile(
    r"(?i)(?:^|[^A-Za-z0-9_])(?:"
    r"version|ver\.?|release|rel\.?|rev(?:ision)?|build|"
    r"python|rust|rustc|ubuntu|node|gcc|linux|kernel|glibc|"
    r"bcalm2?|fastk|kmc3?|jellyfish|ggcat|cuttlefish2?|kmtricks|ntcard|grm|"
    r"date|time|elapsed|wall(?:_seconds)?|user(?:_seconds)?|sys(?:_seconds)?|seconds|"
    r"rss|max_rss(?:_kb)?|cpu(?:_percent)?|bytes_per_kmer|bpk|b/k-?mer|"
    r"ratio|depth|chrom_median_depth|coverage|read_coverage|error_rate|snp_rate|rate|"
    r"score|accuracy|bal_acc|recall|precision|f1|auc|auroc|loss|log_loss|"
    r"p|pval|p_value|holm|median|mean|std|sd|iqr|min|max|avg|"
    r"cutoff|threshold|delta|diff|margin|speedup|throughput|memory|ram|disk|size|gc|n50|"
    r"plasmid_\d+|row|part|section|table|fig(?:ure)?|chapter|line|step|page|clause|"
    r"metric|val(?:ue)?|num(?:ber)?|total|count|bound|ceiling|floor"
    r")[ \t]*[\"']?[ \t]*[:=]?[ \t]*$"
)
_UNIT_AFTER_RE = re.compile(
    r"^[ \t]*(?:"
    r"ns|us|ms|secs?|seconds?|mins?|minutes?|hrs?|hours?|"
    r"bytes?|B/k-?mer|k-?mers(?:/s)?|"
    r"KiB|MiB|GiB|TiB|KB|MB|GB|TB|"
    r"kbp|Mbp(?:/s)?|Gbp|MB/s|GB/s|KB/s|bp|"
    r"fold|pct|s(?![A-Za-z])|B(?![A-Za-z])|x(?![A-Za-z])"
    r")(?![A-Za-z0-9_])"
)

EM_DASH_ESCAPED_RE = re.compile(r"\\u" + "2014", re.IGNORECASE)
EN_DASH_ESCAPED_RE = re.compile(r"\\u" + "2013", re.IGNORECASE)

_S = "/"
HOME_PATH_RE = re.compile(_S + "home" + _S + r"([A-Za-z0-9_.-]+)|" + _S + "Users" + _S + r"([A-Za-z0-9_.-]+)")
NEUTRAL_HOMES = frozenset({"user", "runner", "proj"})
WINDOWS_USER_RE = re.compile(r"[A-Za-z]:\\+Users\\+|" + _S + "mnt" + _S + r"[a-z]" + _S + "Users" + _S)
THREAD_LINK_RE = re.compile("t3" + "-" + r"[a-z]+:" + _S + _S)
BOX_ID_RE = re.compile(r"\bbx" + "_" + r"[a-z0-9]{8}\b")

_NUMERIC_TSV_COLUMNS = frozenset({
    "k",
    "min_abundance",
    "threads",
    "cohort_genomes",
    "wall_seconds",
    "user_seconds",
    "sys_seconds",
    "max_rss_kb",
    "peak_temp_bytes",
    "final_artifact_bytes",
    "bytes_per_kmer",
})
_NUMERIC_MD_COLUMNS = frozenset({
    "Wall (s)",
    "Max RSS (KB)",
    "Artifact (B)",
    "B/k-mer",
}) | _NUMERIC_TSV_COLUMNS
_NUMERIC_JSON_KEYS = frozenset({
    "wall_seconds",
    "user_seconds",
    "sys_seconds",
    "cpu_percent",
    "bytes_per_kmer",
    "read_coverage",
    "error_rate",
})
_PLAIN_NUMBER_RE = re.compile(r"^-?\d+(?:\.\d+)?$")
_MD_SEP_CELL_RE = re.compile(r"^:?-{3,}:?$")


def _has_forbidden_id(text: str, id_set: Iterable[str]) -> bool:
    hits = [fid for fid in id_set if fid and fid in text]
    for fid in hits:
        pat = re.compile(r"(?<![A-Za-z0-9])(?<!\d\.)" + re.escape(fid) + r"(?!(?:[A-Za-z0-9]|\.\d))")
        if pat.search(text):
            return True
    return False


def _has_bvbrc_id_shape(text: str) -> bool:
    for m in BVBRC_ID_SHAPE.finditer(text):
        line_start = text.rfind("\n", 0, m.start()) + 1
        line_end = text.find("\n", m.end())
        if line_end < 0:
            line_end = len(text)
        before = text[line_start : m.start()]
        after = text[m.end() : line_end]
        if _NON_ID_LABEL_BEFORE_RE.search(before):
            continue
        if _UNIT_AFTER_RE.search(after):
            continue
        return True
    if BVBRC_CONTEXT_SHORT.search(text):
        return True
    if BVBRC_PATH_SHORT.search(text):
        return True
    return False


def scan_for_leaks(
    text: str,
    forbidden_ids: Optional[Iterable[str]] = None,
    check_bvbrc_shape: bool = True,
) -> List[str]:
    """Returns a list of leak violation tags found in `text` (never prints offending tokens)."""
    violations: List[str] = []
    if "\u2014" in text or EM_DASH_ESCAPED_RE.search(text):
        violations.append("em_dash")
    if "\u2013" in text or EN_DASH_ESCAPED_RE.search(text):
        violations.append("en_dash")
    if WINDOWS_USER_RE.search(text):
        violations.append("windows_user_path")
    if THREAD_LINK_RE.search(text):
        violations.append("thread_link")
    if BOX_ID_RE.search(text):
        violations.append("box_id")
    for m in HOME_PATH_RE.finditer(text):
        name = m.group(1) or m.group(2)
        if name and re.search(r"[A-Za-z]", name) and name not in NEUTRAL_HOMES:
            violations.append("private_home_path")
            break
    if ASSEMBLY_ACC_RE.search(text):
        violations.append("assembly_accession")
    if RUN_ACC_RE.search(text):
        violations.append("run_accession")
    if BIOSAMPLE_RE.search(text):
        violations.append("biosample_accession")
    if BIOPROJECT_RE.search(text):
        violations.append("bioproject_accession")
    if forbidden_ids is not None:
        id_set = {str(x) for x in forbidden_ids if str(x)}
        if id_set and _has_forbidden_id(text, id_set):
            violations.append("known_genome_id")
    if check_bvbrc_shape and _has_bvbrc_id_shape(text):
        violations.append("bvbrc_id_shape")
    return violations


def scan_json_for_leaks(
    obj: Any,
    *,
    forbidden_ids: Optional[Iterable[str]] = None,
    check_bvbrc_shape: bool = True,
) -> List[str]:
    """Scans all decoded string keys/values and unexpected numeric values in a JSON object."""
    id_set = {str(x) for x in forbidden_ids if str(x)} if forbidden_ids is not None else None
    found: List[str] = []
    seen = set()

    def _add(tag: str) -> None:
        if tag not in seen:
            seen.add(tag)
            found.append(tag)

    def _visit(val: Any, parent_key: Optional[str] = None) -> None:
        if isinstance(val, str):
            for tag in scan_for_leaks(val, forbidden_ids=id_set, check_bvbrc_shape=check_bvbrc_shape):
                _add(tag)
        elif isinstance(val, (int, float)) and not isinstance(val, bool):
            s = str(val)
            if id_set and _has_forbidden_id(s, id_set):
                _add("known_genome_id")
            if check_bvbrc_shape and isinstance(val, float) and parent_key not in _NUMERIC_JSON_KEYS:
                probe = f"{parent_key}: {s}" if parent_key else s
                if _has_bvbrc_id_shape(probe):
                    _add("bvbrc_id_shape")
        elif isinstance(val, Mapping):
            for k, v in val.items():
                k_str = str(k)
                _visit(k_str, parent_key=None)
                _visit(v, parent_key=k_str)
        elif isinstance(val, (list, tuple)):
            for item in val:
                _visit(item, parent_key=None)

    _visit(obj)
    return found


def scan_tsv_for_leaks(
    tsv_text: str,
    *,
    forbidden_ids: Optional[Iterable[str]] = None,
    check_bvbrc_shape: bool = True,
) -> List[str]:
    """Scans TSV text without false alarms on plain numeric metric columns."""
    id_set = {str(x) for x in forbidden_ids if str(x)} if forbidden_ids is not None else None
    found: List[str] = []
    seen = set()

    def _add(tags: Iterable[str]) -> None:
        for tag in tags:
            if tag not in seen:
                seen.add(tag)
                found.append(tag)

    # Always scan whole text for dashes, paths, accessions, and explicit forbidden IDs.
    _add(scan_for_leaks(tsv_text, forbidden_ids=id_set, check_bvbrc_shape=False))
    if not check_bvbrc_shape:
        return found

    lines = tsv_text.splitlines()
    if not lines:
        return found
    headers = lines[0].split("\t")
    _add(scan_for_leaks(lines[0], forbidden_ids=id_set, check_bvbrc_shape=True))
    for line in lines[1:]:
        cells = line.split("\t")
        for idx, cell in enumerate(cells):
            col = headers[idx] if idx < len(headers) else ""
            if col in _NUMERIC_TSV_COLUMNS and (not cell or _PLAIN_NUMBER_RE.fullmatch(cell)):
                continue
            _add(scan_for_leaks(cell, forbidden_ids=id_set, check_bvbrc_shape=True))
    return found


def scan_markdown_for_leaks(
    md_text: str,
    *,
    forbidden_ids: Optional[Iterable[str]] = None,
    check_bvbrc_shape: bool = True,
) -> List[str]:
    """Scans Markdown summary text without false alarms on plain numeric metric table cells."""
    id_set = {str(x) for x in forbidden_ids if str(x)} if forbidden_ids is not None else None
    found: List[str] = []
    seen = set()

    def _add(tags: Iterable[str]) -> None:
        for tag in tags:
            if tag not in seen:
                seen.add(tag)
                found.append(tag)

    _add(scan_for_leaks(md_text, forbidden_ids=id_set, check_bvbrc_shape=False))
    if not check_bvbrc_shape:
        return found

    lines = md_text.splitlines()
    active_headers: Optional[List[str]] = None
    i = 0
    while i < len(lines):
        stripped = lines[i].strip()
        if stripped.startswith("|") and stripped.endswith("|") and stripped.count("|") >= 2:
            cells = [c.strip() for c in stripped[1:-1].split("|")]
            if active_headers is None:
                if i + 1 < len(lines):
                    nxt = lines[i + 1].strip()
                    if nxt.startswith("|") and nxt.endswith("|") and nxt.count("|") >= 2:
                        sep_cells = [c.strip() for c in nxt[1:-1].split("|")]
                        if sep_cells and all(_MD_SEP_CELL_RE.fullmatch(c) for c in sep_cells):
                            active_headers = cells
                            _add(scan_for_leaks(lines[i], forbidden_ids=id_set, check_bvbrc_shape=True))
                            i += 2
                            continue
                _add(scan_for_leaks(lines[i], forbidden_ids=id_set, check_bvbrc_shape=True))
                i += 1
                continue
            for idx, cell in enumerate(cells):
                col = active_headers[idx] if idx < len(active_headers) else ""
                if col in _NUMERIC_MD_COLUMNS and (not cell or cell == "-" or _PLAIN_NUMBER_RE.fullmatch(cell)):
                    continue
                _add(scan_for_leaks(cell, forbidden_ids=id_set, check_bvbrc_shape=True))
            i += 1
            continue
        active_headers = None
        _add(scan_for_leaks(lines[i], forbidden_ids=id_set, check_bvbrc_shape=True))
        i += 1
    return found


@dataclass(frozen=True)
class TimeMetrics:
    wall_seconds: float
    user_seconds: float
    sys_seconds: float
    max_rss_kb: int
    exit_status: int
    cpu_percent: Optional[float] = None
    minor_page_faults: Optional[int] = None
    major_page_faults: Optional[int] = None
    fs_inputs: Optional[int] = None
    fs_outputs: Optional[int] = None


# Upper bounds enforced by parse_gnu_time_v so damaged step.time files fail closed.
MAX_TIME_SECONDS = 1_000_000.0
MAX_RSS_KB = 10**12
MAX_EXIT_STATUS = 255
MAX_CPU_PERCENT = 1_000_000.0
MAX_PAGE_FAULTS = 10**15
MAX_IO_OPS = 10**15


def _parse_float_metric(name: str, raw: str, ceiling: float) -> float:
    val = float(raw.strip())
    if not math.isfinite(val):
        raise ValueError(f"{name} must be finite: {val!r}")
    if math.copysign(1.0, val) < 0.0:
        raise ValueError(f"{name} must be non-negative: {val!r}")
    if val > ceiling:
        raise ValueError(f"{name} exceeds bound {ceiling}: {val!r}")
    return val


def _parse_int_metric(name: str, raw: str, ceiling: int) -> int:
    token = raw.strip()
    if token.startswith("-"):
        raise ValueError(f"{name} must be non-negative: {token!r}")
    val = int(token)
    if val > ceiling:
        raise ValueError(f"{name} exceeds bound {ceiling}: {val!r}")
    return val


def _parse_elapsed_seconds(raw: str) -> float:
    parts = raw.strip().split(":")
    if len(parts) == 2:
        minutes = _parse_int_metric("elapsed_minutes", parts[0], int(MAX_TIME_SECONDS))
        seconds = _parse_float_metric("elapsed_seconds", parts[1], MAX_TIME_SECONDS)
        total = minutes * 60.0 + seconds
    elif len(parts) == 3:
        hours = _parse_int_metric("elapsed_hours", parts[0], int(MAX_TIME_SECONDS))
        minutes = _parse_int_metric("elapsed_minutes", parts[1], int(MAX_TIME_SECONDS))
        seconds = _parse_float_metric("elapsed_seconds", parts[2], MAX_TIME_SECONDS)
        total = hours * 3600.0 + minutes * 60.0 + seconds
    else:
        raise ValueError(f"unrecognized elapsed time format: {raw!r}")
    if total > MAX_TIME_SECONDS:
        raise ValueError(f"wall_seconds exceeds bound {MAX_TIME_SECONDS}: {total!r}")
    return total


def parse_gnu_time_v(text: str) -> TimeMetrics:
    """Parses GNU `/usr/bin/time -v` verbose output into structured metrics."""
    user_s: Optional[float] = None
    sys_s: Optional[float] = None
    wall_s: Optional[float] = None
    max_rss_kb: Optional[int] = None
    exit_status: Optional[int] = None
    cpu_pct: Optional[float] = None
    minor_pf: Optional[int] = None
    major_pf: Optional[int] = None
    fs_in: Optional[int] = None
    fs_out: Optional[int] = None

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if line.startswith("User time (seconds):"):
            user_s = _parse_float_metric("user_seconds", line.split(":", 1)[1], MAX_TIME_SECONDS)
        elif line.startswith("System time (seconds):"):
            sys_s = _parse_float_metric("sys_seconds", line.split(":", 1)[1], MAX_TIME_SECONDS)
        elif line.startswith("Elapsed (wall clock) time"):
            idx = line.rfind("):")
            if idx < 0:
                raise ValueError(f"malformed elapsed line: {line!r}")
            wall_s = _parse_elapsed_seconds(line[idx + 2 :].strip())
        elif line.startswith("Maximum resident set size (kbytes):"):
            max_rss_kb = _parse_int_metric("max_rss_kb", line.split(":", 1)[1], MAX_RSS_KB)
        elif line.startswith("Exit status:"):
            exit_status = _parse_int_metric("exit_status", line.split(":", 1)[1], MAX_EXIT_STATUS)
        elif line.startswith("Percent of CPU this job got:"):
            val = line.split(":", 1)[1].strip().rstrip("%")
            if val and val != "?":
                cpu_pct = _parse_float_metric("cpu_percent", val, MAX_CPU_PERCENT)
        elif line.startswith("Minor (reclaiming a frame) page faults:"):
            minor_pf = _parse_int_metric("minor_page_faults", line.split(":", 1)[1], MAX_PAGE_FAULTS)
        elif line.startswith("Major (requiring I/O) page faults:"):
            major_pf = _parse_int_metric("major_page_faults", line.split(":", 1)[1], MAX_PAGE_FAULTS)
        elif line.startswith("File system inputs:"):
            fs_in = _parse_int_metric("fs_inputs", line.split(":", 1)[1], MAX_IO_OPS)
        elif line.startswith("File system outputs:"):
            fs_out = _parse_int_metric("fs_outputs", line.split(":", 1)[1], MAX_IO_OPS)

    missing = [
        name
        for name, val in (
            ("user_seconds", user_s),
            ("sys_seconds", sys_s),
            ("wall_seconds", wall_s),
            ("max_rss_kb", max_rss_kb),
        )
        if val is None
    ]
    if missing:
        raise ValueError(f"GNU time -v output missing required fields: {', '.join(missing)}")
    if wall_s is None or user_s is None or sys_s is None or max_rss_kb is None:
        raise AssertionError("unreachable")
    return TimeMetrics(
        wall_seconds=round(wall_s, 6),
        user_seconds=round(user_s, 6),
        sys_seconds=round(sys_s, 6),
        max_rss_kb=max_rss_kb,
        exit_status=0 if exit_status is None else exit_status,
        cpu_percent=cpu_pct,
        minor_page_faults=minor_pf,
        major_page_faults=major_pf,
        fs_inputs=fs_in,
        fs_outputs=fs_out,
    )


def directory_bytes(paths: Sequence[pathlib.Path]) -> int:
    """Computes total regular-file bytes across files and directory trees."""
    total = 0
    seen_inodes = set()
    for root in paths:
        if not root.exists():
            continue
        if root.is_file() and not root.is_symlink():
            try:
                st = root.stat()
                key = (st.st_dev, st.st_ino)
                if key not in seen_inodes:
                    seen_inodes.add(key)
                    total += st.st_size
            except OSError:
                pass
            continue
        for dirpath, _dirnames, filenames in os.walk(root):
            for name in filenames:
                fp = pathlib.Path(dirpath) / name
                if fp.is_symlink():
                    continue
                try:
                    st = fp.stat()
                    key = (st.st_dev, st.st_ino)
                    if key not in seen_inodes:
                        seen_inodes.add(key)
                        total += st.st_size
                except OSError:
                    pass
    return total


@dataclass(frozen=True)
class DiskMetrics:
    peak_temp_bytes: int
    final_artifact_bytes: int
    peak_total_bytes: int
    kmers_counted: int
    bytes_per_kmer: Optional[float]


def compute_disk_metrics(
    peak_temp_bytes: int,
    final_artifact_bytes: int,
    kmers_counted: int,
    peak_total_bytes: Optional[int] = None,
) -> DiskMetrics:
    if peak_temp_bytes < 0 or final_artifact_bytes < 0 or kmers_counted < 0:
        raise ValueError("disk metrics and k-mer counts must be non-negative")
    peak_total = max(peak_temp_bytes + final_artifact_bytes, peak_total_bytes or 0)
    bpk = round(final_artifact_bytes / kmers_counted, 6) if kmers_counted > 0 else None
    return DiskMetrics(
        peak_temp_bytes=peak_temp_bytes,
        final_artifact_bytes=final_artifact_bytes,
        peak_total_bytes=peak_total,
        kmers_counted=kmers_counted,
        bytes_per_kmer=bpk,
    )


class DiskSampler:
    """Background disk-usage sampler for temporary and output directories."""

    def __init__(
        self,
        temp_paths: Sequence[pathlib.Path],
        artifact_paths: Sequence[pathlib.Path],
        poll_seconds: float = 0.05,
    ) -> None:
        self._temp = tuple(temp_paths)
        self._artifacts = tuple(artifact_paths)
        self._poll = poll_seconds
        self._stop = threading.Event()
        self._thread: Optional[threading.Thread] = None
        self.peak_temp_bytes = 0
        self.peak_total_bytes = 0

    def sample_once(self) -> None:
        t_bytes = directory_bytes(self._temp)
        a_bytes = directory_bytes(self._artifacts)
        if t_bytes > self.peak_temp_bytes:
            self.peak_temp_bytes = t_bytes
        if (t_bytes + a_bytes) > self.peak_total_bytes:
            self.peak_total_bytes = t_bytes + a_bytes

    def _run(self) -> None:
        while not self._stop.is_set():
            self.sample_once()
            self._stop.wait(self._poll)
        self.sample_once()

    def start(self) -> None:
        self.sample_once()
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._thread.start()

    def stop(self) -> None:
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=5.0)
        self.sample_once()


@dataclass(frozen=True)
class ToolProvenance:
    tool: str
    binary_name: str
    installed: bool
    binary_sha256: Optional[str]
    version_line: Optional[str]
    git_revision: Optional[str] = None


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _probe_git_revision(search_dirs: Sequence[pathlib.Path]) -> Optional[str]:
    for d in search_dirs:
        if not d.exists():
            continue
        try:
            proc = subprocess.run(
                ["git", "-C", str(d), "rev-parse", "--short=12", "HEAD"],
                capture_output=True,
                text=True,
                timeout=2,
                check=False,
            )
            if proc.returncode == 0:
                rev = proc.stdout.strip()
                if re.fullmatch(r"[0-9a-f]{7,40}", rev):
                    return rev
        except (OSError, subprocess.SubprocessError):
            continue
    return None


def capture_tool_provenance(
    tool: str,
    binary_override: Optional[str] = None,
) -> ToolProvenance:
    """Captures binary availability, SHA-256, and version fingerprint without leaking user paths."""
    if tool not in TOOL_REGISTRY:
        raise ValueError(f"unknown tool: {tool!r}")
    spec = TOOL_REGISTRY[tool]
    bin_name = binary_override or spec["binary"]
    resolved = shutil.which(bin_name)
    if resolved is None and binary_override:
        cand = pathlib.Path(binary_override)
        if cand.is_file() and os.access(cand, os.X_OK):
            resolved = str(cand)
    if resolved is None:
        return ToolProvenance(
            tool=tool,
            binary_name=pathlib.Path(bin_name).name,
            installed=False,
            binary_sha256=None,
            version_line=None,
            git_revision=None,
        )
    bin_path = pathlib.Path(resolved).resolve()
    sha = _sha256_file(bin_path) if bin_path.is_file() else None
    git_rev: Optional[str] = None
    version_line: Optional[str] = None

    if tool == "grm":
        # grm does not take --version; fingerprint with binary SHA-256 and git revision.
        repo_root = pathlib.Path(__file__).resolve().parents[2]
        git_rev = _probe_git_revision([bin_path.parent, repo_root])
        parts = [bin_path.name]
        if sha:
            parts.append(f"sha256:{sha[:16]}")
        if git_rev:
            parts.append(f"git:{git_rev}")
        version_line = " ".join(parts)
    else:
        vargs = list(spec["version_args"] or [])
        try:
            proc = subprocess.run(
                [str(bin_path), *vargs],
                capture_output=True,
                text=True,
                timeout=5,
                check=False,
            )
            combined = (proc.stdout + "\n" + proc.stderr).splitlines()
            for ln in combined:
                cleaned = ln.strip()
                if cleaned:
                    if not scan_for_leaks(cleaned, check_bvbrc_shape=False):
                        version_line = cleaned[:160]
                    else:
                        version_line = f"{bin_path.name} (version output redacted)"
                    break
        except (OSError, subprocess.SubprocessError):
            version_line = None

    return ToolProvenance(
        tool=tool,
        binary_name=bin_path.name,
        installed=True,
        binary_sha256=sha,
        version_line=version_line,
        git_revision=git_rev,
    )


@dataclass(frozen=True)
class CommandPlan:
    tool: str
    workload: str
    variant: str
    k: int
    min_abundance: int
    min_support: int
    threads: int
    mem_gb: Optional[int]
    binary: str
    steps: Tuple[Tuple[str, ...], ...]
    work_dir: str
    grm_data_dir: Optional[str]
    species_slug: str
    artifact_paths: Tuple[str, ...]
    temp_dirs: Tuple[str, ...]
    output_scope: str
    comparable: bool
    not_comparable_reason: Optional[str]
    supports_set_parity: bool
    supports_abundance_parity: bool
    abundance_cap: Optional[int]
    supports_unitig_parity: bool
    supports_matrix_parity: bool
    notes: str
    executable: bool = True
    step_env: Tuple[Tuple[str, str], ...] = ()


def resolve_binary_override(raw: Optional[str]) -> Optional[str]:
    """Resolves relative or existing binary paths immediately so cwd changes never break execution."""
    if not raw:
        return None
    p = pathlib.Path(raw)
    if os.sep in raw or (os.altsep and os.altsep in raw) or p.is_file():
        return str(p.resolve())
    found = shutil.which(raw)
    return str(pathlib.Path(found).resolve()) if found else raw


def _resolve_sample_paths(
    cohort_dir: pathlib.Path,
    cohort_manifest: Optional[Mapping[str, Any]],
) -> Tuple[pathlib.Path, pathlib.Path, pathlib.Path]:
    """Resolves genome 0 FASTA and paired FASTQ filenames from manifest or cohort_dir."""
    manifest = cohort_manifest
    if manifest is None:
        mp = cohort_dir / "manifest.json"
        if mp.is_file():
            try:
                manifest = loads_strict_json(mp.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                manifest = None

    if manifest and manifest.get("genomes"):
        g0 = manifest["genomes"][0]
        sample_fasta = (cohort_dir / g0["fasta"]).resolve()
        if "reads_r1" in g0 and "reads_r2" in g0:
            sample_r1 = (cohort_dir / g0["reads_r1"]).resolve()
            sample_r2 = (cohort_dir / g0["reads_r2"]).resolve()
            return sample_fasta, sample_r1, sample_r2
        reads_dir = cohort_dir / "reads"
        gz1 = reads_dir / f"{g0['genome']}_R1.fastq.gz"
        gz2 = reads_dir / f"{g0['genome']}_R2.fastq.gz"
        if gz1.exists() and gz2.exists():
            return sample_fasta, gz1.resolve(), gz2.resolve()
        return (
            sample_fasta,
            (reads_dir / f"{g0['genome']}_R1.fastq").resolve(),
            (reads_dir / f"{g0['genome']}_R2.fastq").resolve(),
        )

    sample_fasta = (cohort_dir / "assemblies" / "syn_g0000.fna").resolve()
    gz1 = cohort_dir / "reads" / "syn_g0000_R1.fastq.gz"
    gz2 = cohort_dir / "reads" / "syn_g0000_R2.fastq.gz"
    if gz1.exists() and gz2.exists():
        return sample_fasta, gz1.resolve(), gz2.resolve()
    return (
        sample_fasta,
        (cohort_dir / "reads" / "syn_g0000_R1.fastq").resolve(),
        (cohort_dir / "reads" / "syn_g0000_R2.fastq").resolve(),
    )


def build_command_plan(
    tool: str,
    workload: str,
    cohort_dir: pathlib.Path,
    run_dir: pathlib.Path,
    *,
    k: int = 31,
    min_abundance: Optional[int] = None,
    min_support: int = 2,
    threads: int = 8,
    mem_gb: int = 16,
    variant: str = "default",
    species_slug: str = "synthetic_sp",
    binary_override: Optional[str] = None,
    cohort_manifest: Optional[Mapping[str, Any]] = None,
) -> CommandPlan:
    """Builds exact argv command steps for one (tool, workload, variant) benchmark case."""
    if tool not in TOOL_REGISTRY:
        raise ValueError(f"unknown tool: {tool!r}")
    if workload not in WORKLOADS:
        raise ValueError(f"unknown workload: {workload!r}")
    meta = TOOL_REGISTRY[tool]
    if workload not in meta["workloads"]:
        raise ValueError(f"tool {tool!r} does not support workload {workload!r}")
    if isinstance(k, bool) or not isinstance(k, int) or not (parity.MIN_K <= k <= parity.MAX_K):
        raise ValueError(f"k must be within {parity.MIN_K}..={parity.MAX_K}, got {k!r}")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError(f"threads must be >= 1, got {threads!r}")

    # Resolve cohort_dir and the output directory parent of run_dir so dash-leading
    # directory names never read as CLI flags (C10), commands work from any caller
    # working directory (C4), and a symlinked top-level output directory still works,
    # while keeping run_dir (work/) and every directory beneath it unresolved so
    # execute_case can refuse symlinked work/, work/<case>/, out/, tmp/, or grm_data.
    cohort_abs = pathlib.Path(cohort_dir).resolve()
    raw_run = pathlib.Path(os.path.abspath(os.fspath(run_dir)))
    run_abs = raw_run.parent.resolve() / raw_run.name if raw_run.parent != raw_run else raw_run

    eff_min = (1 if workload in ("T1", "T3", "T4") else 2) if min_abundance is None else min_abundance
    recorded_mem_gb: Optional[int] = None
    bin_cmd = resolve_binary_override(binary_override) if binary_override else meta["binary"]
    work = run_abs / f"{workload}_{tool}_{variant}"
    tmp = work / "tmp"
    out = work / "out"
    asm_fof = work / "assemblies.fof"
    asm_kmtricks_fof = work / "assemblies.kmtricks.fof"
    reads_kmtricks_fof = work / "reads.kmtricks.fof"
    reads_plain_fof = work / "reads.fof"
    kmc_fof = work / "kmc_fof.txt"

    sample_fasta, sample_r1, sample_r2 = _resolve_sample_paths(cohort_abs, cohort_manifest)

    steps: List[Tuple[str, ...]] = []
    artifacts: List[str] = []
    temp_dirs: List[str] = [str(tmp)]
    notes = ""
    grm_data_dir: Optional[str] = None
    output_scope = "cohort"
    comparable = True
    executable = True
    not_comparable_reason: Optional[str] = None
    step_env: Tuple[Tuple[str, str], ...] = ()

    if tool == "grm":
        # Give each GRM case an isolated staged grm_data directory and time every required
        # stage from staged FASTA so no untimed prerequisite hides runtime or reuses stale ksets.
        grm_data = work / "grm_data"
        grm_data_dir = str(grm_data)
        step_env = (("RAYON_NUM_THREADS", str(threads)),)
        ksets_path = grm_data / "species" / species_slug / "ksets"
        matrix_path = grm_data / "species" / species_slug / "matrix"
        if workload == "T1":
            steps.append((bin_cmd, "--data", str(grm_data), "count", "--species", species_slug, "--k", str(k), "--allow-missing-catalog"))
            artifacts.append(str(ksets_path))
            notes = f"Counts all cohort assemblies into .kset v1 files with rayon parallelism (RAYON_NUM_THREADS={threads})."
        elif workload == "T2":
            eff_min = 1
            comparable = False
            executable = False
            not_comparable_reason = (
                "stock grm count runs at min_abundance=1 on single files rather than paired reads at min_abundance=2"
            )
            steps.append((bin_cmd, "--data", str(grm_data), "count", "--species", species_slug, "--k", str(k), "--allow-missing-catalog"))
            artifacts.append(str(ksets_path))
            notes = not_comparable_reason
        elif workload == "T3":
            if variant == "disk-sparse-256":
                steps.append((
                    bin_cmd, "--data", str(grm_data), "matrix", "--species", species_slug,
                    "--min-support", str(min_support), "--disk-sparse", "--block-width", "256",
                    "--allow-missing-catalog",
                ))
                if k != 31:
                    comparable = False
                    executable = False
                    not_comparable_reason = (
                        f"grm matrix --disk-sparse counts at k = 31 (requested k = {k}) when no count step runs"
                    )
                    notes = not_comparable_reason
                else:
                    notes = (
                        f"End-to-end GRM multi-genome pattern matrix build (disk-sparse-256, RAYON_NUM_THREADS={threads}): "
                        "counts from staged FASTA and builds matrix in one timed step."
                    )
            else:
                steps.append((bin_cmd, "--data", str(grm_data), "count", "--species", species_slug, "--k", str(k), "--allow-missing-catalog"))
                cmd = [bin_cmd, "--data", str(grm_data), "matrix", "--species", species_slug, "--min-support", str(min_support)]
                if variant == "column-blocks-64":
                    cmd.extend(["--column-blocks", "64"])
                steps.append(tuple(cmd))
                notes = (
                    f"End-to-end GRM multi-genome pattern matrix build ({variant}, RAYON_NUM_THREADS={threads}): "
                    "times grm count + grm matrix from staged FASTA."
                )
            temp_dirs.append(str(ksets_path))
            artifacts.append(str(matrix_path))
        elif workload == "T4":
            comparable = False
            steps.append((bin_cmd, "--data", str(grm_data), "count", "--species", species_slug, "--k", str(k), "--allow-missing-catalog"))
            steps.append((bin_cmd, "--data", str(grm_data), "matrix", "--species", species_slug, "--min-support", str(min_support)))
            steps.append((
                bin_cmd, "--data", str(grm_data), "exp-input-build", "unitigs",
                "--species", species_slug, "--graph", "grm", "--out", str(out / "unitigs"),
            ))
            temp_dirs.extend([str(ksets_path), str(matrix_path)])
            artifacts.append(str(out / "unitigs"))
            if k != 31:
                executable = False
                not_comparable_reason = (
                    f"grm exp-input-build unitigs requires k = 31 (requested k = {k}) and writes "
                    "a unitig presence matrix rather than unitig FASTA sequences"
                )
            else:
                not_comparable_reason = (
                    "grm exp-input-build unitigs writes a unitig presence matrix (build.json, genomes.tsv, matrix/) "
                    f"with no unitig FASTA sequences; times full count + matrix + exp-input-build pipeline (RAYON_NUM_THREADS={threads})"
                )
            notes = not_comparable_reason
        elif workload == "T5":
            eff_min = 1
            comparable = False
            executable = False
            not_comparable_reason = (
                "stock grm count runs at min_abundance=1 on single files rather than paired reads at min_abundance=2"
            )
            steps.append((bin_cmd, "--data", str(grm_data), "count", "--species", species_slug, "--k", str(k), "--allow-missing-catalog"))
            steps.append((bin_cmd, "--data", str(grm_data), "matrix", "--species", species_slug, "--min-support", str(min_support)))
            artifacts.append(str(matrix_path))
            notes = not_comparable_reason

    elif tool == "fastk":
        output_scope = "single_genome"
        recorded_mem_gb = int(mem_gb)
        prefix = out / "fastk_out"
        inp = [str(sample_fasta)] if workload == "T1" else [str(sample_r1), str(sample_r2)]
        steps.append((bin_cmd, f"-k{k}", f"-t{eff_min}", f"-T{threads}", f"-M{recorded_mem_gb}", f"-P{tmp}", f"-N{prefix}", *inp))
        artifacts.append(f"{prefix}.ktab")
        notes = "FastK super-k-mer table; default .ktab saturates counts at 255."

    elif tool == "kmc3":
        output_scope = "single_genome"
        recorded_mem_gb = int(mem_gb)
        prefix = out / "kmc_db"
        fmt_flag = "-fm" if workload == "T1" else "-fq"
        inp = str(sample_fasta) if workload == "T1" else f"@{kmc_fof}"
        steps.append((bin_cmd, f"-k{k}", f"-ci{eff_min}", "-cs65535", f"-t{threads}", f"-m{recorded_mem_gb}", fmt_flag, inp, str(prefix), str(tmp)))
        artifacts.extend([f"{prefix}.kmc_pre", f"{prefix}.kmc_suf"])
        notes = "KMC3 two-stage disk-binned k-mer counter with u16 saturation cap."

    elif tool == "jellyfish":
        output_scope = "single_genome"
        eff_min = 1
        jf_out = out / "mer_counts.jf"
        inp = [str(sample_fasta)] if workload == "T1" else [str(sample_r1), str(sample_r2)]
        steps.append((bin_cmd, "count", "-m", str(k), "-s", "100M", "-t", str(threads), "-C", "-o", str(jf_out), *inp))
        artifacts.append(str(jf_out))
        notes = "Jellyfish 2 lock-free in-memory hash counter (-C canonical; counts from min_abundance=1)."

    elif tool == "ntcard":
        output_scope = "single_genome"
        eff_min = 1
        prefix = out / "ntcard_hist"
        inp = [str(sample_fasta)] if workload == "T1" else [str(sample_r1), str(sample_r2)]
        steps.append((bin_cmd, f"-k{k}", f"-t{threads}", "-p", str(prefix), *inp))
        artifacts.append(f"{prefix}_k{k}.hist")
        notes = "ntCard streaming cardinality/histogram estimator (F0 and f1..f64 from min_abundance=1, no exact set dump)."

    elif tool == "kmtricks":
        fof = asm_kmtricks_fof if workload == "T3" else reads_kmtricks_fof
        steps.append((
            bin_cmd, "pipeline", "--file", str(fof), "--run-dir", str(out / "kmtricks_run"),
            "--kmer-size", str(k), "--hard-min", str(eff_min), "--threads", str(threads),
            "--mode", "kmer:bin:hard",
        ))
        artifacts.append(str(out / "kmtricks_run"))
        notes = "kmtricks multi-sample k-mer presence matrix pipeline."

    elif tool == "ggcat":
        fof = asm_fof if workload in ("T3", "T4") else reads_plain_fof
        out_fa = out / ("ggcat.colored.fa" if workload in ("T3", "T5") else "ggcat.unitigs.fa")
        cmd = [bin_cmd, "build", "-k", str(k), "-j", str(threads), "-s", str(eff_min), "-t", str(tmp), "-l", str(fof), "-o", str(out_fa)]
        if workload in ("T3", "T5"):
            cmd.append("-c")
        steps.append(tuple(cmd))
        artifacts.append(str(out_fa))
        notes = "GGCAT parallel compacted/colored de Bruijn graph builder."

    elif tool == "cuttlefish2":
        prefix = out / "cf2"
        steps.append((
            bin_cmd, "build", "-l", str(asm_fof), "-k", str(k), "-t", str(threads),
            "--ref", "-o", str(prefix), "-w", str(tmp),
        ))
        artifacts.append(f"{prefix}.fa")
        notes = "Cuttlefish 2 reference-mode compacted de Bruijn graph builder."

    elif tool == "bcalm2":
        prefix = out / "bcalm_out"
        steps.append((
            bin_cmd, "-in", str(asm_fof), "-kmer-size", str(k),
            "-abundance-min", str(eff_min), "-nb-cores", str(threads), "-out", str(prefix),
        ))
        artifacts.append(f"{prefix}.unitigs.fa")
        notes = "bcalm2 minimizer-partitioned compacted de Bruijn graph builder."

    return CommandPlan(
        tool=tool,
        workload=workload,
        variant=variant,
        k=k,
        min_abundance=eff_min,
        min_support=min_support,
        threads=threads,
        mem_gb=recorded_mem_gb,
        binary=bin_cmd,
        steps=tuple(steps),
        work_dir=str(work),
        grm_data_dir=grm_data_dir,
        species_slug=species_slug,
        artifact_paths=tuple(artifacts),
        temp_dirs=tuple(temp_dirs),
        output_scope=output_scope,
        comparable=comparable,
        not_comparable_reason=not_comparable_reason,
        supports_set_parity=bool(meta["exact_set_parity"]),
        supports_abundance_parity=bool(meta["exact_abundance_parity"]) and workload in ("T1", "T2"),
        abundance_cap=meta["abundance_cap"],
        supports_unitig_parity=bool(meta["supports_unitigs"]) and workload == "T4",
        supports_matrix_parity=bool(meta["supports_matrix"]) and workload in ("T3", "T5"),
        notes=notes,
        executable=executable,
        step_env=step_env,
    )


class CaseRefusedError(ValueError):
    """Raised when a benchmark case or staging directory is a symlink or non-directory."""


class CaseCleanupError(OSError):
    """Raised when pre-run cleanup of a case's output or temp paths fails with an OSError."""


def _check_real_dir_or_missing(label: str, candidate: pathlib.Path) -> None:
    """Refuses a live symlink, dangling symlink, or non-directory file at `candidate`."""
    if candidate.is_symlink():
        raise CaseRefusedError(f"refusing symlinked {label} directory: {candidate}")
    if candidate.exists() and not candidate.is_dir():
        raise CaseRefusedError(f"refusing non-directory {label} path: {candidate}")


def _reject_symlinked_grm_dirs(grm_data_dir: pathlib.Path, species_slug: str) -> pathlib.Path:
    """Refuses live/dangling symlinked or non-directory grm_data, fasta/, species/, or species/<slug>/ paths.

    Checks `grm_data`, `fasta/`, `species/`, and `species/<slug>/` without calling `.resolve()`
    first before any directory creation, file write, or stale-output removal can touch an outside
    directory. In `execute_case`, `_reject_symlinked_case_dirs` verifies the full path chain
    from the top-level output directory (which itself may be a symlink) down through `work/`,
    `work/<case>/`, `out/`, `tmp/`, and for `grm`: `grm_data`, `fasta/`, `species/`, and
    `species/<slug>/`.
    """
    raw_data = pathlib.Path(os.path.abspath(os.fspath(grm_data_dir)))
    checks = (
        ("grm grm_data", raw_data),
        ("grm fasta", raw_data / "fasta"),
        ("grm species", raw_data / "species"),
        (f"grm species/{species_slug}", raw_data / "species" / species_slug),
    )
    for label, candidate in checks:
        _check_real_dir_or_missing(label, candidate)
    return raw_data


def _reject_symlinked_case_dirs(plan: CommandPlan) -> pathlib.Path:
    """Refuses live/dangling symlinks or non-directory files from work/ down to out/, tmp/, and grm_data.

    Checks every directory strictly below the top-level output directory without calling
    `.resolve()` first: `work/` (`work_dir.parent`), `work/<case>/` (`work_dir`), `out/`, `tmp/`,
    and for `grm`: `grm_data`, `fasta/`, `species/`, and `species/<slug>/` (plus any remaining
    paths in `plan.temp_dirs` such as `ksets` and `matrix`), while allowing the top-level output
    directory itself to be a symlink.
    """
    raw_work = pathlib.Path(os.path.abspath(os.fspath(plan.work_dir)))
    raw_run = raw_work.parent
    if raw_run != raw_work:
        _check_real_dir_or_missing("work", raw_run)
    _check_real_dir_or_missing("case", raw_work)
    _check_real_dir_or_missing("out", raw_work / "out")

    raw_tmp = raw_work / "tmp"
    _check_real_dir_or_missing("tmp", raw_tmp)
    checked = {raw_run, raw_work, raw_work / "out", raw_tmp}

    if plan.grm_data_dir is not None:
        raw_grm_data = _reject_symlinked_grm_dirs(
            pathlib.Path(plan.grm_data_dir),
            plan.species_slug,
        )
        checked.update(
            (
                raw_grm_data,
                raw_grm_data / "fasta",
                raw_grm_data / "species",
                raw_grm_data / "species" / plan.species_slug,
            )
        )

    for t in plan.temp_dirs:
        raw_t = pathlib.Path(os.path.abspath(os.fspath(t)))
        if raw_t in checked:
            continue
        label = f"temp ({raw_t.name})" if raw_t.name else "temp"
        _check_real_dir_or_missing(label, raw_t)
        checked.add(raw_t)

    return raw_work


_UMASK_LOCK = threading.Lock()


def _atomic_write_bytes(path: pathlib.Path, data: bytes) -> None:
    """Atomically replaces `path` with `data` via a sibling temp file without following a leaf symlink.

    Honors the current process umask (`0o666 & ~umask`) rather than keeping `mkstemp`'s `0o600`.
    Relies on callers verifying real (non-symlinked) parent directories before writing:
    `_reject_symlinked_case_dirs` checks `work/`, `work/<case>/`, `out/`, `tmp/`, and for `grm`
    `_reject_symlinked_grm_dirs` checks `grm_data`, `fasta/`, `species/`, and `species/<slug>/`,
    while allowing the top-level output directory itself to be a symlink.
    """
    fd, tmp_name = tempfile.mkstemp(dir=str(path.parent), prefix=f".{path.name}.", suffix=".tmp")
    tmp_path = pathlib.Path(tmp_name)
    try:
        mode: Optional[int] = None
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            if os.name == "posix":
                with _UMASK_LOCK:
                    umask = os.umask(0o077)
                    os.umask(umask)
                mode = 0o666 & ~umask
                if hasattr(os, "fchmod"):
                    os.fchmod(fh.fileno(), mode)
        if mode is not None and not hasattr(os, "fchmod"):
            os.chmod(tmp_path, mode)
        os.replace(tmp_path, path)
    except BaseException:
        try:
            tmp_path.unlink()
        except OSError:
            pass
        raise


def stage_grm_data_dir(
    cohort_dir: pathlib.Path,
    cohort_manifest: Mapping[str, Any],
    grm_data_dir: pathlib.Path,
    species_slug: str,
) -> pathlib.Path:
    """Stages a synthetic cohort into GRM's exact data layout (<grm_data>/fasta + species/<slug>/genomes.txt).

    Refuses live/dangling symlinked or non-directory `grm_data`, `fasta/`, `species/`, and
    `species/<slug>/` paths via `_reject_symlinked_grm_dirs` before creating directories, writing
    files, or unlinking stale FASTA entries (with `execute_case` also checking `work/`,
    `work/<case>/`, `out/`, and `tmp/` via `_reject_symlinked_case_dirs`, while allowing the
    top-level output directory itself to be a symlink). Leaf symlinks at `genomes.txt` or
    `fasta/*.fna(.gz)` are replaced or unlinked without following their targets.
    """
    cohort_abs = pathlib.Path(cohort_dir).resolve()
    raw_data = _reject_symlinked_grm_dirs(pathlib.Path(grm_data_dir), species_slug)
    data_abs = raw_data.resolve()
    fasta_dir = data_abs / "fasta"
    sp_dir = data_abs / "species" / species_slug
    fasta_dir.mkdir(parents=True, exist_ok=True)
    sp_dir.mkdir(parents=True, exist_ok=True)

    genomes = cohort_manifest["genomes"]
    genome_ids = [str(g["genome"]) for g in genomes]
    genomes_txt = sp_dir / "genomes.txt"
    want_txt = "\n".join(genome_ids) + "\n"
    if (
        genomes_txt.is_symlink()
        or not genomes_txt.is_file()
        or genomes_txt.read_text(encoding="utf-8") != want_txt
    ):
        _atomic_write_bytes(genomes_txt, want_txt.encode("utf-8"))

    want_fasta_names = {f"{gid}.fna.gz" for gid in genome_ids}
    for existing in sorted(fasta_dir.iterdir()):
        if (existing.is_symlink() or existing.is_file()) and (
            existing.name.endswith(".fna.gz") or existing.name.endswith(".fna")
        ):
            if existing.name not in want_fasta_names:
                existing.unlink()

    for g in genomes:
        gid = str(g["genome"])
        src = (cohort_abs / g["fasta"]).resolve()
        dst = fasta_dir / f"{gid}.fna.gz"
        raw = src.read_bytes()
        if raw[:2] == b"\x1f\x8b":
            want_bytes = raw
        else:
            with io.BytesIO() as buf:
                with gzip.GzipFile(filename="", mode="wb", fileobj=buf, compresslevel=6, mtime=0) as gz:
                    gz.write(raw)
                want_bytes = buf.getvalue()
        if dst.is_symlink() or not dst.is_file() or dst.read_bytes() != want_bytes:
            _atomic_write_bytes(dst, want_bytes)
    return data_abs


def materialize_run_lists(
    plan: CommandPlan,
    cohort_manifest: Mapping[str, Any],
    cohort_dir: pathlib.Path,
) -> Dict[str, pathlib.Path]:
    """Writes resolved absolute paths into run-local FOF list files under plan.work_dir (C4)."""
    cohort_abs = pathlib.Path(cohort_dir).resolve()
    work_dir = pathlib.Path(plan.work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    genomes = cohort_manifest["genomes"]
    written: Dict[str, pathlib.Path] = {}

    asm_paths = [str((cohort_abs / g["fasta"]).resolve()) for g in genomes]
    asm_fof = work_dir / "assemblies.fof"
    _atomic_write_bytes(asm_fof, ("\n".join(asm_paths) + "\n").encode("utf-8"))
    written["assemblies.fof"] = asm_fof

    asm_kmtricks_lines = [
        f"{g['genome']} : {(cohort_abs / g['fasta']).resolve()}"
        for g in genomes
    ]
    asm_kmtricks_fof = work_dir / "assemblies.kmtricks.fof"
    _atomic_write_bytes(asm_kmtricks_fof, ("\n".join(asm_kmtricks_lines) + "\n").encode("utf-8"))
    written["assemblies.kmtricks.fof"] = asm_kmtricks_fof

    if genomes and "reads_r1" in genomes[0] and "reads_r2" in genomes[0]:
        kmtricks_lines = [
            f"{g['genome']} : {(cohort_abs / g['reads_r1']).resolve()} ; {(cohort_abs / g['reads_r2']).resolve()}"
            for g in genomes
        ]
        kmtricks_fof = work_dir / "reads.kmtricks.fof"
        _atomic_write_bytes(kmtricks_fof, ("\n".join(kmtricks_lines) + "\n").encode("utf-8"))
        written["reads.kmtricks.fof"] = kmtricks_fof

        read_lines: List[str] = []
        for g in genomes:
            read_lines.append(str((cohort_abs / g["reads_r1"]).resolve()))
            read_lines.append(str((cohort_abs / g["reads_r2"]).resolve()))
        reads_fof = work_dir / "reads.fof"
        _atomic_write_bytes(reads_fof, ("\n".join(read_lines) + "\n").encode("utf-8"))
        written["reads.fof"] = reads_fof

        kmc_fof = work_dir / "kmc_fof.txt"
        _atomic_write_bytes(
            kmc_fof,
            (
                f"{(cohort_abs / genomes[0]['reads_r1']).resolve()}\n"
                f"{(cohort_abs / genomes[0]['reads_r2']).resolve()}\n"
            ).encode("utf-8"),
        )
        written["kmc_fof.txt"] = kmc_fof

    return written


def _mock_timing(tool: str, workload: str, n_kmers: int, threads: int) -> TimeMetrics:
    """Deterministic synthetic /usr/bin/time -v telemetry for CI --mock self-check runs."""
    seed_hash = int(hashlib.sha256(f"{tool}:{workload}:{n_kmers}:{threads}".encode()).hexdigest()[:8], 16)
    base_wall = round(0.05 + (n_kmers / 1_000_000.0) * (1.0 + (seed_hash % 7) * 0.15), 6)
    user_s = round(base_wall * min(threads, 4) * 0.85, 6)
    sys_s = round(base_wall * 0.12, 6)
    rss_kb = 16384 + (seed_hash % 8192) + (n_kmers // 8)
    fake_gnu = (
        f"\tUser time (seconds): {user_s:.2f}\n"
        f"\tSystem time (seconds): {sys_s:.2f}\n"
        f"\tPercent of CPU this job got: {int(round(100 * (user_s + sys_s) / max(base_wall, 1e-6)))}%\n"
        f"\tElapsed (wall clock) time (h:mm:ss or m:ss): 0:{base_wall:05.2f}\n"
        f"\tMaximum resident set size (kbytes): {rss_kb}\n"
        f"\tMinor (reclaiming a frame) page faults: 4096\n"
        f"\tMajor (requiring I/O) page faults: 0\n"
        f"\tFile system inputs: 0\n"
        f"\tFile system outputs: 128\n"
        f"\tExit status: 0\n"
    )
    return parse_gnu_time_v(fake_gnu)


def _display_commands(
    steps: Sequence[Sequence[str]],
    cohort_dir: pathlib.Path,
    run_dir: pathlib.Path,
    genome_ids: Optional[Sequence[str]] = None,
) -> List[List[str]]:
    """Normalizes absolute host paths and sample genome IDs to neutral placeholders for leak-free reports."""
    c_str = str(cohort_dir)
    r_str = str(run_dir)
    c_res = str(cohort_dir.resolve())
    r_res = str(run_dir.resolve())
    replacements = sorted(
        [(c_str, "<cohort>"), (c_res, "<cohort>"), (r_str, "<work>"), (r_res, "<work>")],
        key=lambda kv: len(kv[0]),
        reverse=True,
    )
    id_map = (
        sorted(
            [(str(gid), f"<genome_{idx}>") for idx, gid in enumerate(genome_ids) if str(gid)],
            key=lambda kv: len(kv[0]),
            reverse=True,
        )
        if genome_ids
        else []
    )
    out: List[List[str]] = []
    for step in steps:
        norm_step: List[str] = []
        for idx, token in enumerate(step):
            val = token
            for src, dst in replacements:
                if src and src in val:
                    val = val.replace(src, dst)
            val = val.replace("\\", "/")
            if idx == 0 and ("/" in val) and not val.startswith("<"):
                val = pathlib.Path(val).name
            if idx > 0 and id_map and ("<cohort>" in val or "<work>" in val):
                for gid, placeholder in id_map:
                    if gid in val:
                        val = val.replace(gid, placeholder)
            norm_step.append(val)
        out.append(norm_step)
    return out


def _cohort_has_reads(cohort_manifest: Mapping[str, Any], cohort_dir: pathlib.Path) -> bool:
    """Returns True when the cohort declares and contains paired FASTQ files for every genome."""
    if cohort_manifest.get("spec", {}).get("generate_reads") is False:
        return False
    genomes = cohort_manifest.get("genomes") or []
    if not genomes:
        return False
    for g in genomes:
        r1 = g.get("reads_r1")
        r2 = g.get("reads_r2")
        if not r1 or not r2:
            return False
        if not (cohort_dir / r1).is_file() or not (cohort_dir / r2).is_file():
            return False
    return True


def _reference_kmer_count(
    plan: CommandPlan,
    cohort_manifest: Mapping[str, Any],
    cohort_dir: pathlib.Path,
) -> int:
    """Computes total stored reference k-mers across all genomes included in the tool's output (C5)."""
    genomes = cohort_manifest["genomes"]
    manifest_k = int(cohort_manifest["spec"]["k"])
    manifest_support = int(cohort_manifest["spec"].get("min_support", 2))

    if plan.workload == "T1":
        if plan.output_scope == "cohort":
            if plan.k == manifest_k:
                return sum(int(g["assembly_truth"]["distinct_kmers_min1"]) for g in genomes)
            return sum(
                parity.count_file((cohort_dir / g["fasta"]).resolve(), k=plan.k, min_abundance=1).distinct_kept
                for g in genomes
            )
        if plan.k == manifest_k:
            return int(genomes[0]["assembly_truth"]["distinct_kmers_min1"])
        return parity.count_file((cohort_dir / genomes[0]["fasta"]).resolve(), k=plan.k, min_abundance=1).distinct_kept

    if plan.workload == "T2":
        if not _cohort_has_reads(cohort_manifest, cohort_dir):
            return 0
        if "reads_truth" in genomes[0] and plan.k == manifest_k:
            if plan.min_abundance == 2 and "distinct_kmers_min2" in genomes[0]["reads_truth"]:
                return int(genomes[0]["reads_truth"]["distinct_kmers_min2"])
            if plan.min_abundance == 1 and "distinct_kmers_min1" in genomes[0]["reads_truth"]:
                return int(genomes[0]["reads_truth"]["distinct_kmers_min1"])
        return parity.count_files(
            [(cohort_dir / genomes[0]["reads_r1"]).resolve(), (cohort_dir / genomes[0]["reads_r2"]).resolve()],
            k=plan.k,
            min_abundance=plan.min_abundance,
        ).distinct_kept

    if plan.workload == "T3":
        if plan.k == manifest_k and plan.min_support == manifest_support:
            return int(cohort_manifest["cohort_truth"]["assembly_matrix"]["kmers_kept"])
        sets = [set(parity.count_file((cohort_dir / g["fasta"]).resolve(), k=plan.k, min_abundance=1).counts) for g in genomes]
        return parity.build_reference_matrix(sets, k=plan.k, min_support=plan.min_support).kmers_kept

    if plan.workload == "T4":
        if plan.k == manifest_k and "unitigs" in cohort_manifest["cohort_truth"]:
            return int(cohort_manifest["cohort_truth"]["unitigs"]["graph_kmers"])
        union_kmers: set = set()
        for g in genomes:
            union_kmers.update(parity.count_file((cohort_dir / g["fasta"]).resolve(), k=plan.k, min_abundance=1).counts)
        return len(union_kmers)

    if not _cohort_has_reads(cohort_manifest, cohort_dir):
        return 0
    if plan.k == manifest_k and plan.min_abundance == 2 and plan.min_support == manifest_support:
        return int(cohort_manifest["cohort_truth"].get("reads_matrix_min2", {}).get("kmers_kept", 0))
    sets = [
        set(
            parity.count_files(
                [(cohort_dir / g["reads_r1"]).resolve(), (cohort_dir / g["reads_r2"]).resolve()],
                k=plan.k,
                min_abundance=plan.min_abundance,
            ).counts
        )
        for g in genomes
    ]
    return parity.build_reference_matrix(sets, k=plan.k, min_support=plan.min_support).kmers_kept


_READ_ERRORS = (OSError, ValueError, OverflowError, KeyError, json.JSONDecodeError, EOFError, zlib.error, struct.error)


def _relativize_text(
    text: str,
    cohort_dir: pathlib.Path,
    run_dir: pathlib.Path,
    *,
    extra_work_dirs: Sequence[pathlib.Path] = (),
    genome_ids: Optional[Sequence[str]] = None,
) -> str:
    """Normalizes absolute host paths to <cohort>/<work> and scrubs genome IDs from failure text."""
    pairs: List[Tuple[str, str]] = [
        (str(cohort_dir.resolve()), "<cohort>"),
        (str(cohort_dir), "<cohort>"),
        (str(run_dir.resolve()), "<work>"),
        (str(run_dir), "<work>"),
    ]
    for d in extra_work_dirs:
        pairs.append((str(d.resolve()), "<work>"))
        pairs.append((str(d), "<work>"))
    seen = set()
    ordered: List[Tuple[str, str]] = []
    for src, dst in sorted(pairs, key=lambda kv: len(kv[0]), reverse=True):
        norm = src.replace("\\", "/")
        if norm and norm not in seen:
            seen.add(norm)
            ordered.append((norm, dst))
    out = text.replace("\\", "/")
    for src_norm, dst in ordered:
        if src_norm in out:
            out = out.replace(src_norm, dst)
    if genome_ids:
        id_map = sorted(
            [(str(gid), f"<genome_{idx}>") for idx, gid in enumerate(genome_ids) if str(gid)],
            key=lambda kv: len(kv[0]),
            reverse=True,
        )
        for gid, token in id_map:
            if gid in out:
                out = out.replace(gid, token)
    out = HOME_PATH_RE.sub("<path>", out)
    out = WINDOWS_USER_RE.sub("<path>/", out)
    out = out.replace("\u2014", "-").replace("\u2013", "-")
    return out


def _sanitize_stderr_tail(
    raw_stderr: str,
    cohort_dir: pathlib.Path,
    run_dir: pathlib.Path,
    *,
    extra_work_dirs: Sequence[pathlib.Path] = (),
    genome_ids: Optional[Sequence[str]] = None,
    max_lines: int = 12,
    max_chars: int = 800,
) -> Optional[str]:
    """Returns a bounded, path-relativized, hygiene-checked stderr tail."""
    cleaned = raw_stderr.strip()
    if not cleaned:
        return None
    lines = [ln.rstrip() for ln in cleaned.splitlines() if ln.strip()]
    tail = "\n".join(lines[-max_lines:])
    if len(tail) > max_chars:
        tail = tail[-max_chars:]
    tail = _relativize_text(
        tail,
        cohort_dir,
        run_dir,
        extra_work_dirs=extra_work_dirs,
        genome_ids=genome_ids,
    )
    if scan_for_leaks(tail, forbidden_ids=genome_ids, check_bvbrc_shape=True):
        return "[stderr tail redacted by hygiene scan]"
    return tail


def _record_step_start_ns(work_dir: pathlib.Path) -> int:
    """Records the filesystem timestamp immediately before launching tool steps."""
    marker = work_dir / ".step_start_marker"
    _atomic_write_bytes(marker, b"")
    try:
        return marker.stat().st_mtime_ns
    finally:
        try:
            if marker.is_symlink() or marker.exists():
                marker.unlink()
        except OSError:
            pass


def _find_stale_files(paths: Sequence[pathlib.Path], min_mtime_ns: int) -> List[pathlib.Path]:
    """Returns regular files under `paths` whose mtime is older than `min_mtime_ns`."""
    stale: List[pathlib.Path] = []
    for root in paths:
        if not root.exists():
            continue
        if root.is_file() and not root.is_symlink():
            try:
                if root.stat().st_mtime_ns < min_mtime_ns:
                    stale.append(root)
            except OSError:
                pass
            continue
        for dirpath, _dirnames, filenames in os.walk(root):
            for name in filenames:
                fp = pathlib.Path(dirpath) / name
                if fp.is_symlink():
                    continue
                try:
                    if fp.stat().st_mtime_ns < min_mtime_ns:
                        stale.append(fp)
                except OSError:
                    pass
    return sorted(stale)


def _is_gzip_file(path: pathlib.Path) -> bool:
    try:
        with path.open("rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def _looks_like_text_kmer_dump(path: pathlib.Path) -> bool:
    try:
        if not path.is_file() or path.stat().st_size == 0:
            return False
        head = path.read_bytes()[:4096]
    except OSError:
        return False
    if b"\x00" in head:
        return False
    try:
        text = head.decode("utf-8")
    except UnicodeDecodeError:
        return False
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            return line[1:].split()[0].isdigit()
        parts = line.split()
        return len(parts) >= 2 and all(ch in "ACGTacgt" for ch in parts[0]) and parts[1].isdigit()
    return False


def _find_or_dump_external_counts(
    plan: CommandPlan,
    work_dir: pathlib.Path,
) -> Tuple[Optional[pathlib.Path], Optional[str]]:
    """Finds a text/FASTA k-mer dump for external T1/T2 tools, or runs a companion dumper if available."""
    out_dir = work_dir / "out"
    candidates = [
        out_dir / "dump.tsv",
        out_dir / "dump.fa",
        out_dir / "dump.tsv.gz",
        out_dir / "dump.fa.gz",
        out_dir / "mer_counts.dump",
        out_dir / "mer_counts.tsv",
        out_dir / "kmc_db.dump.tsv",
        out_dir / "fastk_out.dump.tsv",
    ]
    for cand in candidates:
        if not cand.is_file() or cand.stat().st_size == 0:
            continue
        if cand.suffix == ".gz" or _is_gzip_file(cand) or _looks_like_text_kmer_dump(cand):
            return cand, None

    if plan.tool == "jellyfish":
        jf_path = pathlib.Path(plan.artifact_paths[0])
        if _looks_like_text_kmer_dump(jf_path):
            return jf_path, None
        dump_out = work_dir / "verify_jellyfish_dump.tsv"
        try:
            proc = subprocess.run(
                [plan.binary, "dump", "-c", str(jf_path)],
                capture_output=True,
                text=True,
                timeout=60,
                check=False,
            )
            if proc.returncode == 0 and proc.stdout.strip():
                _atomic_write_bytes(dump_out, proc.stdout.encode("utf-8"))
                if _looks_like_text_kmer_dump(dump_out):
                    return dump_out, None
        except (OSError, subprocess.SubprocessError):
            pass
        return None, "binary Jellyfish database has no available text dump"

    if plan.tool == "kmc3":
        pre_path = pathlib.Path(plan.artifact_paths[0])
        if _looks_like_text_kmer_dump(pre_path):
            return pre_path, None
        kmc_tools = shutil.which("kmc_tools")
        if kmc_tools:
            prefix = str(out_dir / "kmc_db")
            dump_out = work_dir / "verify_kmc_dump.tsv"
            try:
                if dump_out.is_symlink() or dump_out.exists():
                    _remove_path_safely(dump_out)
                proc = subprocess.run(
                    [kmc_tools, "transform", prefix, "dump", str(dump_out)],
                    capture_output=True,
                    text=True,
                    timeout=60,
                    check=False,
                )
                if proc.returncode == 0 and dump_out.is_file() and _looks_like_text_kmer_dump(dump_out):
                    return dump_out, None
            except (OSError, subprocess.SubprocessError):
                pass
        return None, "binary KMC3 database has no available kmc_tools text dump"

    if plan.tool == "fastk":
        ktab_path = pathlib.Path(plan.artifact_paths[0])
        if _looks_like_text_kmer_dump(ktab_path):
            return ktab_path, None
        tabex = shutil.which("Tabex")
        if tabex:
            dump_out = work_dir / "verify_fastk_dump.tsv"
            try:
                proc = subprocess.run(
                    [tabex, str(ktab_path), "LIST"],
                    capture_output=True,
                    text=True,
                    timeout=60,
                    check=False,
                )
                if proc.returncode == 0 and proc.stdout.strip():
                    lines = []
                    for ln in proc.stdout.splitlines():
                        parts = ln.strip().split()
                        if len(parts) >= 3 and parts[1].startswith("="):
                            lines.append(f"{parts[0].rstrip(':')}\t{parts[2]}")
                    if lines:
                        _atomic_write_bytes(dump_out, ("\n".join(lines) + "\n").encode("utf-8"))
                        if _looks_like_text_kmer_dump(dump_out):
                            return dump_out, None
            except (OSError, subprocess.SubprocessError):
                pass
        return None, "binary FastK .ktab has no available text dump"

    return None, "no parser for tool output format"


def _verify_real_output(
    plan: CommandPlan,
    cohort_manifest: Mapping[str, Any],
    cohort_dir: pathlib.Path,
    final_bytes: int,
    *,
    min_mtime_ns: Optional[int] = None,
) -> Tuple[str, Dict[str, Any], Optional[int]]:
    """Parses real tool outputs and runs parity.py checks (C1).

    Returns (status, parity_dict, observed_kmers_for_bpk).
    Never returns 'ok' without actually parsing and verifying non-empty, fresh outputs.
    """
    genomes = cohort_manifest["genomes"]
    genome_ids = [str(g["genome"]) for g in genomes]
    work_dir = pathlib.Path(plan.work_dir).resolve()
    run_parent = work_dir.parent
    cohort_abs = pathlib.Path(cohort_dir).resolve()
    extra_work: List[pathlib.Path] = [work_dir]
    if plan.grm_data_dir is not None:
        extra_work.append(pathlib.Path(plan.grm_data_dir).resolve())

    def _rel(text: str) -> str:
        return _relativize_text(
            text,
            cohort_abs,
            run_parent,
            extra_work_dirs=extra_work,
            genome_ids=genome_ids,
        )

    if final_bytes <= 0:
        return (
            "failed_empty_output",
            {
                "kind": "missing_or_empty_output",
                "check_type": "real_tool_output",
                "self_check": False,
                "ok": False,
                "checked": True,
                "reason": "required output files missing or empty (0 bytes)",
            },
            None,
        )

    if min_mtime_ns is not None:
        stale = _find_stale_files([pathlib.Path(a) for a in plan.artifact_paths], min_mtime_ns)
        if stale:
            return (
                "failed_stale_output",
                {
                    "kind": "stale_output",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": False,
                    "checked": True,
                    "stale_count": len(stale),
                    "reason": f"stale output older than step start: {_rel(str(stale[0]))}",
                },
                None,
            )

    if plan.tool == "grm":
        if plan.grm_data_dir is None:
            raise ValueError("grm plan missing grm_data_dir")
        grm_data = pathlib.Path(plan.grm_data_dir).resolve()
        sp_dir = grm_data / "species" / plan.species_slug

        if plan.workload == "T1":
            kset_dir = sp_dir / "ksets"
            space = parity.KmerSpace(plan.k)
            n_passed = 0
            total_exp = 0
            total_obs = 0
            first_failure: Optional[Dict[str, Any]] = None
            for g_idx, g in enumerate(genomes):
                gid = str(g["genome"])
                kset_path = kset_dir / f"{gid}.kset"
                if not kset_path.is_file() or kset_path.stat().st_size == 0:
                    return (
                        "failed_empty_output",
                        {
                            "kind": "set",
                            "check_type": "real_tool_output",
                            "self_check": False,
                            "ok": False,
                            "checked": True,
                            "reason": f"missing or empty .kset for genome_index={g_idx}",
                        },
                        None,
                    )
                try:
                    kset = parity.read_kset(kset_path, require_sidecar=True)
                except _READ_ERRORS as exc:
                    return (
                        "parity_failed",
                        {
                            "kind": "set",
                            "check_type": "real_tool_output",
                            "self_check": False,
                            "ok": False,
                            "checked": True,
                            "reason": f"corrupt .kset for genome_index={g_idx}: {_rel(str(exc))}",
                        },
                        None,
                    )
                if kset.k != plan.k:
                    first_failure = {
                        "genome_index": g_idx,
                        "reason": f"kset k={kset.k} != expected k={plan.k}",
                    }
                    break
                ref = parity.count_file((cohort_abs / g["fasta"]).resolve(), k=plan.k, min_abundance=1)
                obs_canonical = [space.unmix(v) for v in kset.values]
                rep = parity.verify_set_parity(ref.counts.keys(), obs_canonical, k=plan.k)
                total_exp += rep.expected_distinct
                total_obs += rep.observed_distinct
                if rep.ok:
                    n_passed += 1
                elif first_failure is None:
                    first_failure = {"genome_index": g_idx, "report": asdict(rep)}
            all_ok = (first_failure is None) and (n_passed == len(genomes))
            return (
                "ok" if all_ok else "parity_failed",
                {
                    "kind": "set",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": all_ok,
                    "checked": True,
                    "genomes_checked": len(genomes),
                    "genomes_passed": n_passed,
                    "total_expected_kmers": total_exp,
                    "total_observed_kmers": total_obs,
                    "first_failure": first_failure,
                },
                total_obs if total_obs > 0 else None,
            )

        if plan.workload == "T3":
            matrix_dir = sp_dir / "matrix"
            required_files = ("matrix.json", "patterns.bin", "support.bin", "kmer_offsets.bin", "kmers.bin")
            if not (matrix_dir / "matrix.json").is_file() or (matrix_dir / "matrix.json").stat().st_size == 0:
                return (
                    "failed_empty_output",
                    {
                        "kind": "matrix",
                        "check_type": "real_tool_output",
                        "self_check": False,
                        "ok": False,
                        "checked": True,
                        "reason": "missing or empty matrix.json",
                    },
                    None,
                )
            for fname in required_files:
                if not (matrix_dir / fname).is_file():
                    return (
                        "failed_empty_output",
                        {
                            "kind": "matrix",
                            "check_type": "real_tool_output",
                            "self_check": False,
                            "ok": False,
                            "checked": True,
                            "reason": f"missing matrix file {fname}",
                        },
                        None,
                    )
            try:
                obs_mat = parity.read_grm_matrix(matrix_dir)
            except _READ_ERRORS as exc:
                return (
                    "parity_failed",
                    {
                        "kind": "matrix",
                        "check_type": "real_tool_output",
                        "self_check": False,
                        "ok": False,
                        "checked": True,
                        "reason": f"invalid GRM matrix output: {_rel(str(exc))}",
                    },
                    None,
                )
            sets = [
                set(parity.count_file((cohort_abs / g["fasta"]).resolve(), k=plan.k, min_abundance=1).counts)
                for g in genomes
            ]
            ref_mat = parity.build_reference_matrix(sets, k=plan.k, min_support=plan.min_support)
            m_rep = parity.verify_matrix_parity(ref_mat, obs_mat.kmer_to_mask)
            want_names = tuple(str(g["genome"]) for g in genomes)
            meta_ok = (
                obs_mat.k == plan.k
                and obs_mat.genomes == want_names
                and obs_mat.min_support == plan.min_support
                and obs_mat.kmers_distinct == ref_mat.kmers_distinct
                and obs_mat.kmers_kept == ref_mat.kmers_kept
                and obs_mat.kmers_rare == ref_mat.kmers_rare
                and obs_mat.kmers_core == ref_mat.kmers_core
                and obs_mat.n_patterns == ref_mat.n_patterns
            )
            all_ok = m_rep.ok and meta_ok
            return (
                "ok" if all_ok else "parity_failed",
                {
                    "kind": "matrix",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": all_ok,
                    "checked": True,
                    "meta_ok": meta_ok,
                    "matrix": asdict(m_rep),
                },
                obs_mat.kmers_kept if obs_mat.kmers_kept > 0 else None,
            )

        if plan.workload == "T4":
            unitigs_dir = pathlib.Path(plan.artifact_paths[0])
            # Support direct unitigs FASTA if present (e.g. stub or future exporter).
            fasta_candidates = [unitigs_dir / "unitigs.fa", unitigs_dir / "grm.unitigs.fa"]
            found_fa = next((p for p in fasta_candidates if p.is_file() and p.stat().st_size > 0), None)
            sets = [
                set(parity.count_file((cohort_abs / g["fasta"]).resolve(), k=plan.k, min_abundance=1).counts)
                for g in genomes
            ]
            if found_fa is not None:
                union_kmers: set = set().union(*sets) if sets else set()
                ref_u = parity.compact_unitigs(union_kmers, k=plan.k)
                try:
                    obs_u = parity.parse_unitigs_fasta(found_fa, k=plan.k)
                except _READ_ERRORS as exc:
                    return (
                        "parity_failed",
                        {
                            "kind": "unitigs",
                            "check_type": "real_tool_output",
                            "self_check": False,
                            "ok": False,
                            "checked": True,
                            "reason": f"invalid unitig FASTA: {_rel(str(exc))}",
                        },
                        None,
                    )
                u_rep = parity.verify_unitig_parity(ref_u, obs_u)
                return (
                    "ok" if u_rep.ok else "parity_failed",
                    {
                        "kind": "unitigs",
                        "check_type": "real_tool_output",
                        "self_check": False,
                        "ok": u_rep.ok,
                        "checked": True,
                        "unitigs": asdict(u_rep),
                    },
                    u_rep.kmers_observed if u_rep.kmers_observed > 0 else None,
                )

            if not (unitigs_dir / "build.json").is_file() or not (unitigs_dir / "genomes.tsv").is_file():
                return (
                    "failed_empty_output",
                    {
                        "kind": "unitigs",
                        "check_type": "real_tool_output",
                        "self_check": False,
                        "ok": False,
                        "checked": True,
                        "reason": "missing build.json or genomes.tsv in grm unitigs output",
                    },
                    None,
                )
            try:
                g_rep = parity.verify_grm_unitig_build(
                    unitigs_dir,
                    sets,
                    [str(g["genome"]) for g in genomes],
                    k=plan.k,
                )
            except _READ_ERRORS as exc:
                return (
                    "parity_failed",
                    {
                        "kind": "unitigs",
                        "check_type": "real_tool_output",
                        "self_check": False,
                        "ok": False,
                        "checked": True,
                        "reason": f"invalid grm unitigs build: {_rel(str(exc))}",
                    },
                    None,
                )
            return (
                "ok" if g_rep.ok else "parity_failed",
                {
                    "kind": "unitigs",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": g_rep.ok,
                    "checked": True,
                    "unitigs_build": asdict(g_rep),
                },
                g_rep.graph_kmers_observed if g_rep.graph_kmers_observed > 0 else None,
            )

    # Unitig FASTA tools: bcalm2, cuttlefish2, ggcat (T4).
    if plan.workload == "T4" and plan.tool in ("bcalm2", "cuttlefish2", "ggcat"):
        out_fa = pathlib.Path(plan.artifact_paths[0])
        if not out_fa.is_file() or out_fa.stat().st_size == 0:
            return (
                "failed_empty_output",
                {
                    "kind": "unitigs",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": False,
                    "checked": True,
                    "reason": f"missing or empty unitig FASTA {out_fa.name}",
                },
                None,
            )
        union_kmers = set()
        for g in genomes:
            union_kmers.update(parity.count_file((cohort_abs / g["fasta"]).resolve(), k=plan.k, min_abundance=1).counts)
        ref_u = parity.compact_unitigs(union_kmers, k=plan.k)
        try:
            obs_u = parity.parse_unitigs_fasta(out_fa, k=plan.k)
        except _READ_ERRORS as exc:
            return (
                "parity_failed",
                {
                    "kind": "unitigs",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": False,
                    "checked": True,
                    "reason": f"invalid unitig FASTA: {_rel(str(exc))}",
                },
                None,
            )
        u_rep = parity.verify_unitig_parity(ref_u, obs_u)
        return (
            "ok" if u_rep.ok else "parity_failed",
            {
                "kind": "unitigs",
                "check_type": "real_tool_output",
                "self_check": False,
                "ok": u_rep.ok,
                "checked": True,
                "unitigs": asdict(u_rep),
            },
            u_rep.kmers_observed if u_rep.kmers_observed > 0 else None,
        )

    # External single-genome k-mer counters: fastk, kmc3, jellyfish (T1, T2).
    if plan.tool in ("fastk", "kmc3", "jellyfish") and plan.workload in ("T1", "T2"):
        missing_files = [
            pathlib.Path(a).name for a in plan.artifact_paths if not pathlib.Path(a).is_file() or pathlib.Path(a).stat().st_size == 0
        ]
        if missing_files:
            return (
                "failed_empty_output",
                {
                    "kind": "set_and_abundance",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": False,
                    "checked": True,
                    "reason": f"missing or empty output file(s): {', '.join(missing_files)}",
                },
                None,
            )
        dump_path, unparsed_reason = _find_or_dump_external_counts(plan, work_dir)
        if dump_path is None:
            return (
                "unchecked",
                {
                    "kind": "binary_unparsed",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": None,
                    "checked": False,
                    "reason": unparsed_reason or "binary output has no parser",
                },
                None,
            )
        if min_mtime_ns is not None:
            try:
                if dump_path.stat().st_mtime_ns < min_mtime_ns:
                    return (
                        "failed_stale_output",
                        {
                            "kind": "stale_output",
                            "check_type": "real_tool_output",
                            "self_check": False,
                            "ok": False,
                            "checked": True,
                            "stale_count": 1,
                            "reason": f"stale dump older than step start: {_rel(str(dump_path))}",
                        },
                        None,
                    )
            except OSError:
                pass
        try:
            obs_counts = parity.parse_kmer_text_dump(dump_path, k=plan.k, min_abundance=plan.min_abundance)
        except _READ_ERRORS as exc:
            return (
                "parity_failed",
                {
                    "kind": "set_and_abundance",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": False,
                    "checked": True,
                    "reason": f"invalid k-mer dump: {_rel(str(exc))}",
                },
                None,
            )
        if plan.workload == "T1":
            ref = parity.count_file((cohort_abs / genomes[0]["fasta"]).resolve(), k=plan.k, min_abundance=plan.min_abundance)
        else:
            ref = parity.count_files(
                [(cohort_abs / genomes[0]["reads_r1"]).resolve(), (cohort_abs / genomes[0]["reads_r2"]).resolve()],
                k=plan.k,
                min_abundance=plan.min_abundance,
            )
        set_rep = parity.verify_set_parity(ref.counts.keys(), obs_counts.keys(), k=plan.k)
        ab_rep = parity.verify_abundance_parity(
            ref.counts, obs_counts, k=plan.k, min_abundance=plan.min_abundance, max_cap=plan.abundance_cap
        )
        ok = set_rep.ok and ab_rep.ok
        return (
            "ok" if ok else "parity_failed",
            {
                "kind": "set_and_abundance",
                "check_type": "real_tool_output",
                "self_check": False,
                "ok": ok,
                "checked": True,
                "set": asdict(set_rep),
                "abundance": asdict(ab_rep),
            },
            len(obs_counts) if obs_counts else None,
        )

    # Cardinality estimator (ntcard).
    if plan.tool == "ntcard":
        hist_path = pathlib.Path(plan.artifact_paths[0])
        if not hist_path.is_file() or hist_path.stat().st_size == 0:
            return (
                "failed_empty_output",
                {
                    "kind": "cardinality_estimator",
                    "check_type": "real_tool_output",
                    "self_check": False,
                    "ok": False,
                    "checked": True,
                    "reason": f"missing or empty histogram {hist_path.name}",
                },
                None,
            )
        return (
            "unchecked",
            {
                "kind": "cardinality_estimator",
                "check_type": "real_tool_output",
                "self_check": False,
                "ok": None,
                "checked": False,
                "reason": "ntCard estimates cardinality/histogram only; exact k-mer parity is not defined",
            },
            None,
        )

    # Remaining non-empty binary/colored formats (kmtricks T3/T5, ggcat T3/T5).
    return (
        "unchecked",
        {
            "kind": "binary_unparsed",
            "check_type": "real_tool_output",
            "self_check": False,
            "ok": None,
            "checked": False,
            "reason": f"no output parity parser implemented for {plan.tool} {plan.workload}",
        },
        None,
    )


def _remove_path_safely(path: pathlib.Path) -> None:
    """Removes a regular file, leaf symlink, or directory tree without following a leaf symlink.

    Relies on callers verifying real (non-symlinked) parent directories before cleanup:
    `_reject_symlinked_case_dirs` checks `work/`, `work/<case>/`, `out/`, `tmp/`, and for `grm`
    `_reject_symlinked_grm_dirs` checks `grm_data`, `fasta/`, `species/`, and `species/<slug>/`,
    while allowing the top-level output directory itself to be a symlink.
    """
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.is_dir():
        shutil.rmtree(path)


def _prepare_grm_prerequisites(
    plan: CommandPlan,
    cohort_manifest: Mapping[str, Any],
    cohort_dir: pathlib.Path,
) -> Optional[int]:
    """Stages grm_data and clears stale grm outputs once before running a grm case's timed plan.steps.

    Refuses live/dangling symlinked or non-directory `work/`, `work/<case>/`, `out/`, `tmp/`,
    `grm_data`, `fasta/`, `species/`, and `species/<slug>/` paths via `_reject_symlinked_case_dirs`
    and `_reject_symlinked_grm_dirs` (while allowing the top-level output directory itself to be a
    symlink) before staging or removing stale `ksets`, `matrix`, `matrix-partials`, and
    `counted.json` entries. All grm compute stages (`count`, `matrix`, `exp-input-build`) run
    inside `plan.steps` so every stage is timed transparently under `/usr/bin/time -v`.
    """
    if plan.grm_data_dir is None:
        return None
    _reject_symlinked_case_dirs(plan)
    raw_grm_data = _reject_symlinked_grm_dirs(pathlib.Path(plan.grm_data_dir), plan.species_slug)
    try:
        grm_data = stage_grm_data_dir(cohort_dir, cohort_manifest, raw_grm_data, plan.species_slug)
        sp_dir = grm_data / "species" / plan.species_slug
        for stale_path in (sp_dir / "ksets", sp_dir / "matrix", sp_dir / "matrix-partials", sp_dir / "counted.json"):
            _remove_path_safely(stale_path)
        if plan.workload == "T4":
            _remove_path_safely(pathlib.Path(plan.artifact_paths[0]))
    except OSError as exc:
        raise CaseCleanupError(
            f"cleanup failed for {plan.workload}/{plan.tool}/{plan.variant}: {exc}"
        ) from exc
    return None


def _sanitize_one_line_reason(
    reason: str,
    cohort_dir: pathlib.Path,
    run_dir: pathlib.Path,
    *,
    genome_ids: Optional[Sequence[str]] = None,
) -> str:
    """Relativizes paths, collapses to one line, and enforces leak hygiene on a refusal message."""
    rel = _relativize_text(
        reason,
        cohort_dir,
        run_dir,
        genome_ids=genome_ids,
    )
    one_line = " ".join(part.strip() for part in rel.splitlines() if part.strip()).strip()
    if not one_line:
        one_line = "case refused"
    if scan_for_leaks(one_line, forbidden_ids=genome_ids, check_bvbrc_shape=True):
        return "[refusal reason redacted by hygiene scan]"
    return one_line


def build_refused_record(
    plan: CommandPlan,
    cohort_manifest: Mapping[str, Any],
    cohort_dir: pathlib.Path,
    *,
    mode: str = "real",
    reason: str,
) -> Dict[str, Any]:
    """Builds a leak-free grm-kmer-bench-v1 record for a refused case or cleanup OSError."""
    if mode == "mock_self_check":
        mode = "mock"
    if mode not in ("dry-run", "mock", "real"):
        raise ValueError(f"unsupported mode: {mode!r}")

    cohort_abs = pathlib.Path(cohort_dir).resolve()
    prov = capture_tool_provenance(plan.tool, binary_override=plan.binary)
    genomes = cohort_manifest["genomes"]
    genome_ids = [str(g["genome"]) for g in genomes]
    n_genomes = len(genomes)

    raw_work_dir = pathlib.Path(os.path.abspath(os.fspath(plan.work_dir)))
    run_parent = raw_work_dir.parent
    record_mode = "dry_run" if mode == "dry-run" else ("mock_self_check" if mode == "mock" else "real")
    sanitized = _sanitize_one_line_reason(
        reason,
        cohort_abs,
        run_parent,
        genome_ids=genome_ids,
    )

    return {
        "workload": plan.workload,
        "tool": plan.tool,
        "variant": plan.variant,
        "k": plan.k,
        "min_abundance": plan.min_abundance,
        "threads": plan.threads,
        "mem_gb": plan.mem_gb,
        "cohort_genomes": n_genomes,
        "mode": record_mode,
        "comparable": plan.comparable,
        "synthetic_placeholder": mode == "mock",
        "provenance": asdict(prov),
        "commands": _display_commands(plan.steps, cohort_abs, run_parent, genome_ids=genome_ids),
        "env": dict(plan.step_env),
        "status": "refused",
        "timing": None,
        "disk": None,
        "parity": {
            "kind": "refused",
            "check_type": record_mode,
            "self_check": False,
            "ok": False,
            "checked": False,
            "reason": sanitized,
        },
        "self_check_ok": None,
        "stderr_tail": sanitized,
        "notes": sanitized,
    }


def execute_case(
    plan: CommandPlan,
    cohort_manifest: Mapping[str, Any],
    cohort_dir: pathlib.Path,
    *,
    mode: str = "real",
    skip_missing: bool = True,
    inject_fault: Optional[str] = None,
) -> Dict[str, Any]:
    """Runs one CommandPlan in 'dry-run', 'mock' (self-check), or 'real' mode and returns a result record."""
    if mode == "mock_self_check":
        mode = "mock"
    if mode not in ("dry-run", "mock", "real"):
        raise ValueError(f"unsupported mode: {mode!r}")

    cohort_abs = pathlib.Path(cohort_dir).resolve()
    prov = capture_tool_provenance(plan.tool, binary_override=plan.binary)
    genomes = cohort_manifest["genomes"]
    genome_ids = [str(g["genome"]) for g in genomes]
    n_genomes = len(genomes)

    ref_kmers = _reference_kmer_count(plan, cohort_manifest, cohort_abs)
    run_parent = pathlib.Path(os.path.abspath(os.fspath(plan.work_dir))).parent
    record_mode = "dry_run" if mode == "dry-run" else ("mock_self_check" if mode == "mock" else "real")

    base_record: Dict[str, Any] = {
        "workload": plan.workload,
        "tool": plan.tool,
        "variant": plan.variant,
        "k": plan.k,
        "min_abundance": plan.min_abundance,
        "threads": plan.threads,
        "mem_gb": plan.mem_gb,
        "cohort_genomes": n_genomes,
        "mode": record_mode,
        "comparable": plan.comparable,
        "synthetic_placeholder": mode == "mock",
        "provenance": asdict(prov),
        "commands": _display_commands(plan.steps, cohort_abs, run_parent, genome_ids=genome_ids),
        "env": dict(plan.step_env),
        "status": "planned",
        "timing": None,
        "disk": None,
        "parity": None,
        "self_check_ok": None,
        "stderr_tail": None,
        "notes": plan.notes,
    }

    if mode == "dry-run":
        base_record["status"] = "dry_run" if plan.comparable else "not_comparable"
        return base_record

    if mode == "mock" and not plan.comparable:
        base_record["status"] = "not_comparable"
        base_record["notes"] = plan.not_comparable_reason or plan.notes
        base_record["parity"] = {
            "kind": "not_comparable",
            "check_type": record_mode,
            "self_check": True,
            "ok": None,
            "checked": False,
            "reason": plan.not_comparable_reason,
        }
        return base_record

    # Real execution mode: skip non-executable not_comparable plans (e.g. grm T2/T5, grm T3 disk-sparse-256 off k=31, or grm T4 off k=31).
    if mode == "real" and not plan.executable:
        base_record["status"] = "not_comparable"
        base_record["notes"] = plan.not_comparable_reason or plan.notes
        base_record["parity"] = {
            "kind": "not_comparable",
            "check_type": record_mode,
            "self_check": False,
            "ok": None,
            "checked": False,
            "reason": plan.not_comparable_reason,
        }
        return base_record

    if plan.workload in ("T2", "T5") and not _cohort_has_reads(cohort_manifest, cohort_abs):
        reason = f"cohort manifest has no paired reads for {plan.workload}"
        base_record["status"] = "skipped_no_reads"
        base_record["notes"] = reason
        base_record["parity"] = {
            "kind": "no_reads",
            "check_type": record_mode,
            "self_check": mode == "mock",
            "ok": None,
            "checked": False,
            "reason": reason,
        }
        return base_record

    if mode == "mock":
        timing = _mock_timing(plan.tool, plan.workload, ref_kmers, plan.threads)
        # Self-check only: both sides come from parity.py, not an external tool binary (C3).
        parity_result = _run_mock_self_check(plan, cohort_manifest, cohort_abs, inject_fault=inject_fault)
        artifact_bytes = max(1, ref_kmers * (6 if plan.tool == "grm" else 5))
        temp_bytes = max(1, ref_kmers * 16)
        disk = compute_disk_metrics(temp_bytes, artifact_bytes, ref_kmers)
        base_record["self_check_ok"] = bool(parity_result["ok"])
        base_record["status"] = "ok" if parity_result["ok"] else "self_check_failed"
        base_record["timing"] = asdict(timing)
        base_record["disk"] = asdict(disk)
        base_record["parity"] = parity_result
        base_record["notes"] = (
            f"[mock_self_check: synthetic placeholder timings/sizes; self-check only] {plan.notes}"
        )
        return base_record

    if not prov.installed:
        if skip_missing:
            base_record["status"] = "skipped_missing_binary"
            return base_record
        raise FileNotFoundError(f"required binary for tool {plan.tool!r} not found on PATH")

    time_bin = shutil.which("/usr/bin/time") or shutil.which("time")
    if time_bin is None or not pathlib.Path("/usr/bin/time").exists():
        raise RuntimeError("/usr/bin/time is required for real benchmark execution")

    raw_work_dir = _reject_symlinked_case_dirs(plan)
    work_dir = raw_work_dir.resolve()
    out_dir = work_dir / "out"
    # Finding 1 + Ruling 131 + Ruling 138: clear and remake out/ and case tmp/ empty and remove
    # stale verification dumps before running so leftover files cannot inflate peak_temp_bytes,
    # while temp paths under grm_data (ksets, matrix) are removed and left for grm to make
    # rather than remade here.
    try:
        _remove_path_safely(out_dir)
        for stale_dump in (
            work_dir / "verify_jellyfish_dump.tsv",
            work_dir / "verify_kmc_dump.tsv",
            work_dir / "verify_fastk_dump.tsv",
        ):
            _remove_path_safely(stale_dump)
        for t in plan.temp_dirs:
            _remove_path_safely(pathlib.Path(t))

        work_dir.mkdir(parents=True, exist_ok=True)
        out_dir.mkdir(parents=True, exist_ok=True)
        grm_data_prefix = (
            pathlib.Path(os.path.abspath(os.fspath(plan.grm_data_dir)))
            if (plan.tool == "grm" and plan.grm_data_dir is not None)
            else None
        )
        for t in plan.temp_dirs:
            tp = pathlib.Path(t)
            if grm_data_prefix is not None:
                tp_abs = pathlib.Path(os.path.abspath(os.fspath(tp)))
                if tp_abs == grm_data_prefix or grm_data_prefix in tp_abs.parents:
                    continue
            tp.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise CaseCleanupError(
            f"cleanup failed for {plan.workload}/{plan.tool}/{plan.variant}: {exc}"
        ) from exc

    try:
        materialize_run_lists(plan, cohort_manifest, cohort_abs)
    except OSError as exc:
        raise CaseCleanupError(
            f"cleanup failed for {plan.workload}/{plan.tool}/{plan.variant}: {exc}"
        ) from exc
    if plan.tool == "grm":
        _prepare_grm_prerequisites(plan, cohort_manifest, cohort_abs)

    try:
        step_start_ns = _record_step_start_ns(work_dir)
    except OSError as exc:
        raise CaseCleanupError(
            f"cleanup failed for {plan.workload}/{plan.tool}/{plan.variant}: {exc}"
        ) from exc
    sampler = DiskSampler(
        temp_paths=[pathlib.Path(t) for t in plan.temp_dirs],
        artifact_paths=[pathlib.Path(a) for a in plan.artifact_paths],
    )
    sampler.start()
    total_wall = 0.0
    total_user = 0.0
    total_sys = 0.0
    peak_rss = 0
    last_exit = 0
    last_stderr = ""
    time_parse_error: Optional[str] = None
    child_env: Optional[Dict[str, str]] = None
    if plan.step_env:
        child_env = dict(os.environ)
        child_env.update(plan.step_env)
    try:
        for step in plan.steps:
            time_file = work_dir / "step.time"
            if time_file.is_symlink() or time_file.exists():
                try:
                    _remove_path_safely(time_file)
                except OSError as exc:
                    raise CaseCleanupError(
                        f"cleanup failed for {plan.workload}/{plan.tool}/{plan.variant}: {exc}"
                    ) from exc
            proc = subprocess.run(
                ["/usr/bin/time", "-v", "-o", str(time_file), *step],
                cwd=str(work_dir),
                env=child_env,
                capture_output=True,
                text=True,
                check=False,
            )
            last_exit = proc.returncode
            last_stderr = proc.stderr or ""
            if time_file.exists():
                try:
                    tm = parse_gnu_time_v(time_file.read_text(encoding="utf-8", errors="replace"))
                except _READ_ERRORS as exc:
                    time_parse_error = str(exc)
                    break
                total_wall += tm.wall_seconds
                total_user += tm.user_seconds
                total_sys += tm.sys_seconds
                peak_rss = max(peak_rss, tm.max_rss_kb)
            if proc.returncode != 0:
                break
    finally:
        sampler.stop()

    final_bytes = directory_bytes([pathlib.Path(a) for a in plan.artifact_paths])
    extra_work: List[pathlib.Path] = [work_dir]
    if plan.grm_data_dir is not None:
        extra_work.append(pathlib.Path(plan.grm_data_dir).resolve())

    if time_parse_error is not None:
        disk = compute_disk_metrics(
            peak_temp_bytes=sampler.peak_temp_bytes,
            final_artifact_bytes=final_bytes,
            kmers_counted=ref_kmers,
            peak_total_bytes=sampler.peak_total_bytes,
        )
        rel_exc = _relativize_text(
            time_parse_error,
            cohort_abs,
            run_parent,
            extra_work_dirs=extra_work,
            genome_ids=genome_ids,
        )
        if scan_for_leaks(rel_exc, forbidden_ids=genome_ids, check_bvbrc_shape=True):
            rel_exc = "[time parse error redacted by hygiene scan]"
        base_record["disk"] = asdict(disk)
        base_record["stderr_tail"] = _sanitize_stderr_tail(
            last_stderr,
            cohort_abs,
            run_parent,
            extra_work_dirs=extra_work,
            genome_ids=genome_ids,
        )
        base_record["parity"] = {
            "kind": "time_parse_error",
            "check_type": "real_tool_output",
            "self_check": False,
            "ok": False,
            "checked": True,
            "reason": f"corrupt step.time: {rel_exc}",
        }
        base_record["status"] = "failed_time_parse"
        return base_record

    base_record["timing"] = asdict(
        TimeMetrics(
            wall_seconds=round(total_wall, 6),
            user_seconds=round(total_user, 6),
            sys_seconds=round(total_sys, 6),
            max_rss_kb=peak_rss,
            exit_status=last_exit,
        )
    )

    if last_exit != 0:
        disk = compute_disk_metrics(
            peak_temp_bytes=sampler.peak_temp_bytes,
            final_artifact_bytes=final_bytes,
            kmers_counted=ref_kmers,
            peak_total_bytes=sampler.peak_total_bytes,
        )
        base_record["disk"] = asdict(disk)
        base_record["stderr_tail"] = _sanitize_stderr_tail(
            last_stderr,
            cohort_abs,
            run_parent,
            extra_work_dirs=extra_work,
            genome_ids=genome_ids,
        )
        base_record["status"] = f"failed_exit_{last_exit}"
        return base_record

    try:
        status, parity_report, observed_kmers = _verify_real_output(
            plan,
            cohort_manifest,
            cohort_abs,
            final_bytes,
            min_mtime_ns=step_start_ns,
        )
    except _READ_ERRORS as exc:
        rel_exc = _relativize_text(
            str(exc),
            cohort_abs,
            run_parent,
            extra_work_dirs=extra_work,
            genome_ids=genome_ids,
        )
        status = "parity_failed"
        parity_report = {
            "kind": "read_error",
            "check_type": "real_tool_output",
            "self_check": False,
            "ok": False,
            "checked": True,
            "reason": f"unreadable tool output: {rel_exc}",
        }
        observed_kmers = None

    disk = compute_disk_metrics(
        peak_temp_bytes=sampler.peak_temp_bytes,
        final_artifact_bytes=final_bytes,
        kmers_counted=observed_kmers if observed_kmers is not None else ref_kmers,
        peak_total_bytes=sampler.peak_total_bytes,
    )
    base_record["disk"] = asdict(disk)
    base_record["parity"] = parity_report
    if not plan.comparable and status == "ok":
        base_record["status"] = "not_comparable"
        base_record["notes"] = plan.not_comparable_reason or plan.notes
    else:
        base_record["status"] = status
    return base_record


def _run_mock_self_check(
    plan: CommandPlan,
    cohort_manifest: Mapping[str, Any],
    cohort_dir: pathlib.Path,
    inject_fault: Optional[str] = None,
) -> Dict[str, Any]:
    """Runs a synthetic parity.py self-check for mock mode (NOT external tool verification)."""
    genomes = cohort_manifest["genomes"]
    meta_fields = {
        "check_type": "mock_self_check",
        "self_check": True,
        "note": "synthetic self-check only (both sides computed by parity.py; not tool output)",
    }
    if not plan.supports_set_parity:
        return {"kind": "self_check:cardinality_estimator", "ok": True, "checked": False, **meta_fields}

    if plan.workload == "T1":
        fna = cohort_dir / genomes[0]["fasta"]
        res = parity.count_file(fna, k=plan.k, min_abundance=plan.min_abundance)
        obs = dict(res.counts)
        if inject_fault == "drop_kmer" and obs:
            obs.pop(min(obs))
        elif inject_fault == "alter_count" and obs:
            first = min(obs)
            obs[first] += 1
        set_rep = parity.verify_set_parity(res.counts.keys(), obs.keys(), k=plan.k)
        out: Dict[str, Any] = {"kind": "self_check:set", "ok": set_rep.ok, "set": asdict(set_rep), **meta_fields}
        if plan.supports_abundance_parity:
            ab_rep = parity.verify_abundance_parity(
                res.counts, obs, k=plan.k, min_abundance=plan.min_abundance, max_cap=plan.abundance_cap
            )
            out["kind"] = "self_check:set_and_abundance"
            out["abundance"] = asdict(ab_rep)
            out["ok"] = set_rep.ok and ab_rep.ok
        return out

    if plan.workload == "T2":
        r1 = cohort_dir / genomes[0]["reads_r1"]
        r2 = cohort_dir / genomes[0]["reads_r2"]
        res = parity.count_files([r1, r2], k=plan.k, min_abundance=plan.min_abundance)
        obs = dict(res.counts)
        if inject_fault == "drop_kmer" and obs:
            obs.pop(min(obs))
        elif inject_fault == "alter_count" and obs:
            first = min(obs)
            obs[first] += 1
        set_rep = parity.verify_set_parity(res.counts.keys(), obs.keys(), k=plan.k)
        out = {"kind": "self_check:set", "ok": set_rep.ok, "set": asdict(set_rep), **meta_fields}
        if plan.supports_abundance_parity:
            ab_rep = parity.verify_abundance_parity(
                res.counts, obs, k=plan.k, min_abundance=plan.min_abundance, max_cap=plan.abundance_cap
            )
            out["kind"] = "self_check:set_and_abundance"
            out["abundance"] = asdict(ab_rep)
            out["ok"] = set_rep.ok and ab_rep.ok
        return out

    if plan.workload in ("T3", "T5"):
        if plan.workload == "T3":
            sets = [set(parity.count_file(cohort_dir / g["fasta"], k=plan.k, min_abundance=1).counts) for g in genomes]
        else:
            sets = [
                set(
                    parity.count_files(
                        [cohort_dir / g["reads_r1"], cohort_dir / g["reads_r2"]],
                        k=plan.k,
                        min_abundance=plan.min_abundance,
                    ).counts
                )
                for g in genomes
            ]
        ref_mat = parity.build_reference_matrix(sets, k=plan.k, min_support=plan.min_support)
        obs_map = dict(ref_mat.kmer_to_mask)
        if inject_fault == "flip_bit" and obs_map:
            first = min(obs_map)
            obs_map[first] ^= 1
        m_rep = parity.verify_matrix_parity(ref_mat, obs_map)
        return {"kind": "self_check:matrix", "ok": m_rep.ok, "matrix": asdict(m_rep), **meta_fields}

    # T4 unitigs.
    union_kmers: set = set()
    for g in genomes:
        union_kmers.update(parity.count_file(cohort_dir / g["fasta"], k=plan.k, min_abundance=1).counts)
    ref_u = parity.compact_unitigs(union_kmers, k=plan.k)
    obs_u = list(ref_u)
    if inject_fault == "merge_unitig" and len(obs_u) >= 2:
        obs_u = [obs_u[0] | obs_u[1], *obs_u[2:]]
    u_rep = parity.verify_unitig_parity(ref_u, obs_u)
    return {"kind": "self_check:unitigs", "ok": u_rep.ok, "unitigs": asdict(u_rep), **meta_fields}


def build_bench_report(
    results: Sequence[Mapping[str, Any]],
    cohort_manifest: Mapping[str, Any],
    *,
    strict_hygiene: bool = True,
    forbidden_ids: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    """Assembles a deterministic, zero-genome-ID grm-kmer-bench-v1 report."""
    ordered = sorted(results, key=lambda r: (r["workload"], r["tool"], r["variant"], r.get("mode", "")))
    spec = cohort_manifest["spec"]
    report: Dict[str, Any] = {
        "format": BENCH_FORMAT,
        "cohort_summary": {
            "cohort_format": cohort_manifest["format"],
            "seed": spec["seed"],
            "n_genomes": spec["n_genomes"],
            "k": spec["k"],
            "min_support": spec["min_support"],
            "core_len": spec["core_len"],
            "n_plasmids": spec["n_plasmids"],
            "read_coverage": spec["read_coverage"] if spec["generate_reads"] else None,
            "error_rate": spec["error_rate"] if spec["generate_reads"] else None,
        },
        "results": ordered,
    }
    if strict_hygiene:
        cohort_ids = {str(g["genome"]) for g in cohort_manifest.get("genomes", []) if g.get("genome")}
        merged_ids = cohort_ids | ({str(x) for x in forbidden_ids if str(x)} if forbidden_ids is not None else set())
        leaks = scan_json_for_leaks(report, forbidden_ids=merged_ids)
        if leaks:
            raise ValueError(f"benchmark report failed hygiene scan: {', '.join(leaks)}")
    return report


TSV_COLUMNS = (
    "workload",
    "tool",
    "variant",
    "mode",
    "status",
    "comparable",
    "k",
    "min_abundance",
    "threads",
    "cohort_genomes",
    "wall_seconds",
    "user_seconds",
    "sys_seconds",
    "max_rss_kb",
    "peak_temp_bytes",
    "final_artifact_bytes",
    "bytes_per_kmer",
    "parity_ok",
    "self_check_ok",
    "binary_sha256",
)


def filter_real_comparable_results(results: Sequence[Mapping[str, Any]]) -> List[Mapping[str, Any]]:
    """Returns only real-mode, comparable, verified-ok benchmark rows."""
    return [
        r
        for r in results
        if r.get("mode") == "real"
        and r.get("comparable", True) is True
        and r.get("status") == "ok"
    ]


def render_summary_tsv(
    results: Sequence[Mapping[str, Any]],
    *,
    include_mock: bool = True,
    include_not_comparable: bool = True,
    include_non_ok: bool = True,
) -> str:
    """Renders deterministic TSV rows ordered by (workload, tool, variant, mode)."""
    rows_in = list(results)
    if not include_mock:
        rows_in = [r for r in rows_in if r.get("mode") == "real"]
    if not include_not_comparable:
        rows_in = [r for r in rows_in if r.get("comparable", True) is True and r.get("status") != "not_comparable"]
    if not include_non_ok:
        rows_in = [
            r
            for r in rows_in
            if r.get("status") == "ok"
            or (include_not_comparable and r.get("status") == "not_comparable")
        ]
    ordered = sorted(rows_in, key=lambda r: (r["workload"], r["tool"], r["variant"], r.get("mode", "")))
    lines = ["\t".join(TSV_COLUMNS)]
    for r in ordered:
        t = r.get("timing") or {}
        d = r.get("disk") or {}
        p = r.get("parity") or {}
        prov = r.get("provenance") or {}
        is_mock = r.get("mode") == "mock_self_check" or bool(p.get("self_check"))
        if is_mock:
            parity_ok_val = None
            self_check_val = r.get("self_check_ok") if r.get("self_check_ok") is not None else p.get("ok")
        else:
            parity_ok_val = p.get("ok")
            self_check_val = None

        def _fmt(v: Any) -> str:
            if v is None:
                return ""
            if isinstance(v, bool):
                return "true" if v else "false"
            if isinstance(v, float):
                if not math.isfinite(v):
                    raise ValueError(f"non-finite float in summary output: {v!r}")
                return f"{v:.6f}"
            return str(v)

        row = [
            _fmt(r.get("workload")),
            _fmt(r.get("tool")),
            _fmt(r.get("variant")),
            _fmt(r.get("mode")),
            _fmt(r.get("status")),
            _fmt(r.get("comparable", True)),
            _fmt(r.get("k")),
            _fmt(r.get("min_abundance")),
            _fmt(r.get("threads")),
            _fmt(r.get("cohort_genomes")),
            _fmt(t.get("wall_seconds")),
            _fmt(t.get("user_seconds")),
            _fmt(t.get("sys_seconds")),
            _fmt(t.get("max_rss_kb")),
            _fmt(d.get("peak_temp_bytes")),
            _fmt(d.get("final_artifact_bytes")),
            _fmt(d.get("bytes_per_kmer")),
            _fmt(parity_ok_val),
            _fmt(self_check_val),
            _fmt(prov.get("binary_sha256")),
        ]
        lines.append("\t".join(row))
    return "\n".join(lines) + "\n"


def render_summary_markdown(
    results: Sequence[Mapping[str, Any]],
    *,
    include_mock: bool = False,
    include_not_comparable: bool = False,
    include_non_ok: bool = False,
) -> str:
    """Renders a neutral Markdown benchmark summary table.

    By default keeps real, comparable, verified-ok rows alone so synthetic placeholder,
    not_comparable, unchecked, and failed rows never enter default comparisons (C3, C12, F15).
    """
    filtered = list(results)
    excluded_mock = 0
    if not include_mock:
        excluded_mock = sum(1 for r in filtered if r.get("mode") != "real")
        filtered = [r for r in filtered if r.get("mode") == "real"]

    excluded_nc = 0
    if not include_not_comparable:
        excluded_nc = sum(
            1 for r in filtered if r.get("comparable", True) is False or r.get("status") == "not_comparable"
        )
        filtered = [r for r in filtered if r.get("comparable", True) is True and r.get("status") != "not_comparable"]

    excluded_unchecked = 0
    excluded_failed = 0
    excluded_other = 0
    if not include_non_ok:
        kept: List[Mapping[str, Any]] = []
        for r in filtered:
            st = str(r.get("status", ""))
            if st == "ok" or (include_not_comparable and st == "not_comparable"):
                kept.append(r)
            elif st == "unchecked":
                excluded_unchecked += 1
            elif st.startswith("failed") or st in ("parity_failed", "self_check_failed", "refused"):
                excluded_failed += 1
            else:
                excluded_other += 1
        filtered = kept

    ordered = sorted(filtered, key=lambda r: (r["workload"], r["tool"], r["variant"], r.get("mode", "")))
    header = "| Workload | Tool | Variant | Mode | Status | Wall (s) | Max RSS (KB) | Artifact (B) | B/k-mer | Parity |"
    sep = "| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |"
    rows = [header, sep]
    for r in ordered:
        t = r.get("timing") or {}
        d = r.get("disk") or {}
        p = r.get("parity") or {}
        wall_val = t.get("wall_seconds")
        if isinstance(wall_val, float) and not math.isfinite(wall_val):
            raise ValueError(f"non-finite float in summary output: {wall_val!r}")
        wall = f"{wall_val:.3f}" if wall_val is not None else "-"
        rss = str(t["max_rss_kb"]) if "max_rss_kb" in t and t["max_rss_kb"] is not None else "-"
        art = str(d["final_artifact_bytes"]) if "final_artifact_bytes" in d and d["final_artifact_bytes"] is not None else "-"
        bpk_val = d.get("bytes_per_kmer")
        if isinstance(bpk_val, float) and not math.isfinite(bpk_val):
            raise ValueError(f"non-finite float in summary output: {bpk_val!r}")
        bpk = f"{bpk_val:.2f}" if bpk_val is not None else "-"
        if r.get("mode") == "mock_self_check":
            sc_ok = r.get("self_check_ok") if r.get("self_check_ok") is not None else p.get("ok")
            par = "self_check_pass" if sc_ok is True else ("self_check_fail" if sc_ok is False else "-")
        else:
            par = "pass" if p.get("ok") is True else ("fail" if p.get("ok") is False else "unchecked")
        rows.append(
            f"| {r['workload']} | `{r['tool']}` | `{r['variant']}` | `{r.get('mode', '')}` | {r['status']} | {wall} | {rss} | {art} | {bpk} | {par} |"
        )
    notes: List[str] = []
    if not include_mock and excluded_mock > 0:
        notes.append(f"Excluded {excluded_mock} non-real (mock_self_check/dry_run) row(s) from comparison.")
    if not include_not_comparable and excluded_nc > 0:
        notes.append(f"Excluded {excluded_nc} not_comparable row(s) from comparison.")
    excluded_non_ok = excluded_unchecked + excluded_failed + excluded_other
    if not include_non_ok and excluded_non_ok > 0:
        parts = []
        if excluded_unchecked:
            parts.append(f"{excluded_unchecked} unchecked")
        if excluded_failed:
            parts.append(f"{excluded_failed} failed")
        if excluded_other:
            parts.append(f"{excluded_other} other")
        notes.append(f"Excluded {excluded_non_ok} non-ok row(s) ({', '.join(parts)}) from comparison.")
    body = "\n".join(rows) + "\n"
    if notes:
        body += "\n" + " ".join(notes) + "\n"
    return body


def write_bench_outputs(
    out_dir: pathlib.Path,
    report: Mapping[str, Any],
    *,
    strict_hygiene: bool = True,
    forbidden_ids: Optional[Iterable[str]] = None,
) -> Tuple[pathlib.Path, pathlib.Path]:
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    json_text = json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    tsv_text = render_summary_tsv(
        report["results"],
        include_mock=True,
        include_not_comparable=True,
        include_non_ok=True,
    )
    if strict_hygiene:
        json_leaks = scan_json_for_leaks(report, forbidden_ids=forbidden_ids)
        if json_leaks:
            raise ValueError(f"bench.json failed hygiene scan: {', '.join(json_leaks)}")
        tsv_leaks = scan_tsv_for_leaks(tsv_text, forbidden_ids=forbidden_ids)
        if tsv_leaks:
            raise ValueError(f"summary.tsv failed hygiene scan: {', '.join(tsv_leaks)}")
    json_path = out_dir / "bench.json"
    tsv_path = out_dir / "summary.tsv"
    _atomic_write_bytes(json_path, json_text.encode("utf-8"))
    _atomic_write_bytes(tsv_path, tsv_text.encode("utf-8"))
    return json_path, tsv_path
