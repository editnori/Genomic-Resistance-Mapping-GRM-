"""Lambda execution runner skeleton for Track A AMR tool benchmarks.

No published AMR tool has been run by this harness yet; this runner executes
caller-supplied WorkUnit callbacks while enforcing:
- Pinned `run-manifest.json` (software/DB/adapter/env-lock/unit-payload
  SHA-256s, split scheme, time_provenance with dates strictly from manifest
  pins, validated selection_role, offline flag).
- Mandatory pinned DB SHA-256 verification on EVERY pretrained route (preflight
  and execution; manifests leave `database_pin.sha256` null until a lead-ruled
  run plan fixes the real databases).
- `--offline` execution guards (strips proxy env vars, sets offline env flags).
- Output path guard refusing any path inside the repository root for all
  ID-holding outputs (checkpoints, logs/timing.tsv, run directory).
- Atomic per-unit and run-level `DONE` / `FAILED` sentinel checkpointing:
  removes `DONE` immediately on start or refused resume, hashes each unit's
  payload into both `run-manifest.json` and `checkpoints/<unit_id>.DONE`,
  refuses unit result paths that are missing, non-regular, symlinks, or outside
  `out_dir`, records result-file SHA-256 digests in `checkpoints/<unit_id>.DONE`,
  re-verifies containment, existence, and SHA-256 equality on resume and before
  writing `DONE`, scrubs known genome IDs across all tested token shapes and
  contexts from `FAILED` sentinels, and scans every file written under
  `results/` (both content and relative path) with the zero-ID hygiene gate
  before writing final `DONE`.
- Mandatory `--known-ids` list at the CLI.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, NoReturn

# Allow direct invocation (`python3 -I scripts/bench/run_lambda.py`) as well as
# module invocation (`python3 -s -B -m scripts.bench.run_lambda`) from repo root.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import numpy as np

from scripts.bench.protocol import (
    ADAPTERS_DIR,
    ALL_TOOLS,
    AdapterSpec,
    BenchError,
    MODE_PRETRAINED,
    MODE_TRAINABLE,
    NO_EXECUTOR_TOOLS,
    RESULT_FORMAT,
    SELECTION_ROLE_INTERNAL_CV,
    SHA256_HEX_RE,
    VALID_SELECTION_ROLES,
    assert_selection_allowed,
    canonical_json_bytes,
    load_adapter,
    refuse_repo_path,
    reject_caller_pin_date_overrides,
    require,
    sha256_bytes,
    sha256_file,
    validate_time_provenance,
)
from scripts.bench.score import (
    _json_strings,
    check_zero_id_hygiene,
    find_known_id_spans,
    scan_text_zero_id,
)

try:
    import resource
except ImportError:  # pragma: no cover - non-POSIX fallback
    resource = None  # type: ignore[assignment]

RUN_MANIFEST_FORMAT = "grm-bench-run-manifest-v1"
TIMING_COLUMNS = ["unit_id", "tool", "mode", "status", "wall_s", "cpu_s", "peak_rss_kb"]


def _peak_rss_kb() -> int:
    if resource is None:
        return 0
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def _cpu_seconds() -> float:
    t = os.times()
    return float(t.user + t.system)


# A backslash, a quote of either kind, or a character outside printable ASCII: the characters `repr`, `ascii`, a bytes
# `repr` or JSON escapes.
_ESCAPED_ID_CHARACTER = re.compile(r"\\|[\"']|[^ -~]")


def _respellings(text: str) -> set[str]:
    """How `repr`, `ascii`, a bytes `repr` and JSON write `text` inside a longer value, where that differs from `text`.

    `repr`, `ascii` and a bytes `repr` write a `'` as `\\'` only inside a value that also holds `"`, so each gives 2
    spellings. JSON gives 1 with ASCII escapes and 1 without. Each spelling that differs holds a backslash.
    """
    raw = text.encode("utf-8", "surrogatepass")
    spellings = {
        repr(text)[1:-1],
        repr('"' + text)[2:-1],
        ascii(text)[1:-1],
        ascii('"' + text)[2:-1],
        repr(raw)[2:-1],
        repr(b'"' + raw)[3:-1],
        json.dumps(text)[1:-1],
        json.dumps(text, ensure_ascii=False)[1:-1],
    }
    spellings.discard(text)
    return spellings


# The last set of plain `str` known IDs that `_known_id_spellings` spelled, and its spellings.
_last_spellings: tuple[frozenset[str], frozenset[str]] | None = None


def _known_id_spellings(known_genome_ids: Iterable[str]) -> frozenset[str]:
    """Each known genome ID, and for an ID that holds a character `_respellings` escapes, its spellings 2 levels deep.

    Level 1 is the ID's `_respellings`. Level 2 is the `_respellings` of each level 1 spelling: a `repr` of a `repr`,
    JSON inside JSON, and their mixes. Every other ID is spelled the same at both levels, so it gets none. A run reads
    every text against 1 set, so the spellings of the last set of plain `str` IDs are kept, and given again only for
    IDs that compare equal to that set, such as an equal set or a dict's keys view. IDs given as an iterator, which
    reads once, such as a generator or a `map`, are read into a tuple first, so they reach the build whole. Any other
    iterable is read as given, so a list may still hold a value that cannot be hashed.
    """
    global _last_spellings
    if iter(known_genome_ids) is known_genome_ids:
        known_genome_ids = tuple(known_genome_ids)
    plain = all(type(gid) is str for gid in known_genome_ids)
    last = _last_spellings
    if plain and last is not None and known_genome_ids == last[0]:
        return last[1]
    spellings: set[str] = set()
    for gid in known_genome_ids:
        if isinstance(gid, str) and gid:
            spellings.add(gid)
            if _ESCAPED_ID_CHARACTER.search(gid):
                first = _respellings(gid)
                spellings |= first
                for spelled in first:
                    spellings |= _respellings(spelled)
    built = frozenset(spellings)
    if plain:
        _last_spellings = (frozenset(known_genome_ids), built)
    return built


def scrub_genome_ids(text: str, known_genome_ids: Iterable[str] | None = None) -> str:
    """Scrub known genome IDs across all tested token shapes and delimited contexts from failure logs/sentinels.

    An error that prints an ID through `repr`, `ascii`, a bytes `repr` or JSON, once or twice over, respells a
    backslash, a quote, a control character or a non-ASCII character, so each such spelling is scrubbed as well as
    the ID itself. Every respelling holds a backslash, so a text with none is read for the IDs alone.
    """
    if not known_genome_ids:
        return text
    spellings = _known_id_spellings(known_genome_ids) if "\\" in text else known_genome_ids
    spans = find_known_id_spans(text, spellings)
    if not spans:
        return text
    parts: list[str] = []
    pos = 0
    for start, end in spans:
        parts.append(text[pos:start])
        parts.append("[genome_id]")
        pos = end
    parts.append(text[pos:])
    return "".join(parts)


def _decoded_json_parts(text: str) -> tuple[list[str], int] | None:
    """The parts of `text` and its count of repeated keys, or None when it does not parse as JSON or nests too deep.

    The parts are each decoded key and string value, then each number as the text writes it. A number is kept as its
    text and never converted, so a number of any length parses. JSON escaping respells an ID that holds a quote, a
    backslash, a control character or a non-ASCII character, and a number holds an ID of digits with no quotes around
    it, so the hygiene scan reads known IDs in the parts alone, and reads the raw text only for banned patterns.
    `json.loads` keeps only a repeated key's last value, so the count covers every object at any depth and the hygiene
    scan stops on it. The scorer's `_read_json_parts` converts each number, so a number too long to convert stops it,
    and this reader stays its own.
    """
    numbers: list[str] = []
    repeated_keys = 0

    def keep_number(token: str) -> None:
        numbers.append(token)

    def count_repeats(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        nonlocal repeated_keys
        obj = dict(pairs)
        repeated_keys += len(pairs) - len(obj)
        return obj

    try:
        doc = json.loads(
            text,
            parse_int=keep_number,
            parse_float=keep_number,
            parse_constant=keep_number,
            object_pairs_hook=count_repeats,
        )
        return _json_strings(doc) + numbers, repeated_keys
    except (ValueError, RecursionError):
        return None


def _scan_text_and_json_parts(text: str, known_genome_ids: Iterable[str] | None, label: str) -> None:
    """Scan `text` for known genome IDs, and when it parses as JSON, scan its parts and stop on a repeated key.

    A text that does not parse, or nests too deep to walk, is read whole. An escaped ID can sit in such a text, as in
    one with a byte-order mark, JSON inside a log line or JSON Lines, and in a part, as in a JSON string that holds
    JSON. So when the text read, or any of its parts, holds a backslash, it is read for every spelling of each known
    ID too.
    """
    parts = _decoded_json_parts(text)
    pieces = [text] if parts is None else parts[0]
    scanned_ids = known_genome_ids
    if known_genome_ids and any("\\" in piece for piece in pieces):
        scanned_ids = [*known_genome_ids, *_known_id_spellings(known_genome_ids)]
    scan_text_zero_id(
        text,
        known_genome_ids=scanned_ids,
        label=label,
        decoded_strings=None if parts is None else parts[0],
    )
    if parts is not None:
        require(parts[1] == 0, f"{label} hygiene violation: {parts[1]} repeated JSON key(s)")


def load_known_ids_file(path: Path | str) -> set[str]:
    """Load a non-empty set of known genome IDs from a plain-text list or species JSON."""
    p = Path(path)
    read_os_exc: OSError | None = None
    read_utf_exc: UnicodeDecodeError | None = None
    is_regular = False
    raw = ""
    try:
        is_regular = p.is_file()
        if is_regular:
            raw = p.read_text(encoding="utf-8")
    except OSError as exc:
        read_os_exc = exc
    except UnicodeDecodeError as exc:
        read_utf_exc = exc
    if read_os_exc is not None:
        safe_type = _safe_type_name(read_os_exc, None)
        plain_err = _safe_os_strerror(read_os_exc)
        detail = plain_err if plain_err is not None else "os error"
        raise BenchError(f"known-IDs file cannot be read ({safe_type}: {detail})")
    if read_utf_exc is not None:
        safe_type = _safe_type_name(read_utf_exc, None)
        ok_reason, raw_reason = _safe_getattr(read_utf_exc, "reason")
        plain_reason = (
            _safe_str_value(raw_reason)
            if ok_reason and issubclass(type(raw_reason), str)
            else None
        )
        reason_detail = (
            plain_reason
            if plain_reason is not None and plain_reason.strip()
            else "decode error"
        )
        raise BenchError(f"known-IDs file is not valid UTF-8 ({safe_type}: {reason_detail})")
    require(is_regular, "known-IDs file not found")
    stripped = raw.strip()
    require(bool(stripped), "known-IDs file is empty")
    ids: set[str] = set()
    if stripped.startswith("{") or stripped.startswith("["):
        json_exc: json.JSONDecodeError | None = None
        try:
            doc = json.loads(stripped)
        except json.JSONDecodeError as exc:
            json_exc = exc
        if json_exc is not None:
            detail = _safe_str_value(json_exc) or _safe_type_name(json_exc, None)
            raise BenchError(f"known-IDs file contains invalid JSON: {detail}")
        if isinstance(doc, dict) and isinstance(doc.get("genomes"), list):
            for entry in doc["genomes"]:
                if isinstance(entry, dict) and isinstance(entry.get("id"), str) and entry["id"].strip():
                    ids.add(entry["id"].strip())
        elif isinstance(doc, list):
            for item in doc:
                if isinstance(item, str) and item.strip():
                    ids.add(item.strip())
        else:
            raise BenchError("known-IDs JSON must hold 'genomes' list or list of ID strings")
    else:
        for line in raw.splitlines():
            tok = line.strip()
            if tok and not tok.startswith("#"):
                ids.add(tok)
    require(len(ids) > 0, "known-IDs file lists zero genome IDs")
    return ids


# The most links the walk follows to resolve 1 link entry. Linux follows at most 40 links in 1 path, so the walk
# resolves a longer chain itself, and past this many links it stops, at any call depth and on any Python version.
LINK_CHAIN_CAP = 100


def _real_link_path(link: str) -> str | None:
    """The real path of `link`, resolved as Python 3.12's `os.path.realpath` does, or None past `LINK_CHAIN_CAP` links.

    It follows links in a loop, where Python 3.12 nests 1 call per link, and a link it has already resolved counts
    once. A link loop gives back the looping link itself, which leads to no file or directory, so the walk skips it
    as it skips a broken link.
    """
    seen: dict[str, str | None] = {}
    callers: list[tuple[str, str]] = []
    followed = 0
    path, rest = ("/", link[1:]) if link.startswith("/") else ("", link)
    while True:
        while rest:
            name, _, rest = rest.partition("/")
            if not name or name == ".":
                continue
            if name == "..":
                if path:
                    path, name = os.path.split(path)
                    if name == "..":
                        path = os.path.join(path, "..", "..")
                else:
                    path = ".."
                continue
            newpath = os.path.join(path, name)
            if not os.path.islink(newpath):
                path = newpath
                continue
            if newpath in seen:
                cached = seen[newpath]
                if cached is None:
                    return os.path.abspath(newpath)
                path = cached
                continue
            followed += 1
            if followed > LINK_CHAIN_CAP:
                return None
            seen[newpath] = None
            callers.append((newpath, rest))
            link_text = os.readlink(newpath)
            if link_text.startswith("/"):
                path, rest = "/", link_text[1:]
            else:
                rest = link_text
        if not callers:
            return os.path.abspath(path)
        newpath, rest = callers.pop()
        seen[newpath] = path


def hash_path_deterministic(path: Path | str, role: str = "path to hash") -> str:
    """Compute a deterministic SHA-256 over a file or directory tree (sorted relative paths).

    The walk follows links to files and to directories and skips broken links and
    entries that are neither. It resolves a link entry with `_real_link_path`, so a
    link whose chain passes `LINK_CHAIN_CAP` (100) links stops with a refusal. It
    stops when a directory link leads back to a directory on its own branch, and when
    a directory it cannot list or a file it cannot read gives an OS error. Each stop
    names `role` and gives no part of the path; an OS error gives only its type and
    plain reason. Relative names are encoded with `os.fsencode`.
    """
    p = Path(path)
    digest: str | None = None
    os_exc: OSError | None = None
    try:
        digest = _hash_path_walk(p, role)
    except OSError as exc:
        os_exc = exc
    if os_exc is not None:
        raise BenchError(_unreadable_stop(role, os_exc))
    return digest


def _unreadable_stop(role: str, exc: OSError) -> str:
    """The stop for an OS error on reading `role`: its nearest builtin class and the system's text for its errno.

    Neither is text the error's raiser wrote, so the stop holds no part of a path and no class name a caller chose.
    """
    return f"refused: {role} cannot be read ({_builtin_os_error_name(exc)}: {_os_error_reason(exc)})"


# The builtin OS error classes, which `_builtin_os_error_name` matches by identity.
_BUILTIN_OS_ERRORS = (
    OSError,
    BlockingIOError,
    ChildProcessError,
    ConnectionError,
    BrokenPipeError,
    ConnectionAbortedError,
    ConnectionRefusedError,
    ConnectionResetError,
    FileExistsError,
    FileNotFoundError,
    InterruptedError,
    IsADirectoryError,
    NotADirectoryError,
    PermissionError,
    ProcessLookupError,
    TimeoutError,
)


def _builtin_os_error_name(exc: OSError) -> str:
    """The name of the first builtin OS error class in the MRO of the error's type, matched by identity.

    The MRO is read from the class's own slot, so a metaclass cannot replace it, and a subclass whose name holds an ID
    is named by its builtin parent.
    """
    for cls in type.__dict__["__mro__"].__get__(type(exc)):
        if any(cls is builtin_cls for builtin_cls in _BUILTIN_OS_ERRORS):
            return cls.__name__
    return "OSError"


def _os_error_reason(exc: OSError) -> str:
    """`os.strerror` of the error's `errno` when it is a plain int, else `os error`: never the error's own text."""
    ok, number = _safe_getattr(exc, "errno")
    if ok and type(number) is int:
        try:
            return os.strerror(number)
        except (OverflowError, ValueError):
            pass
    return "os error"


def _hash_path_walk(p: Path, role: str) -> str:
    """`hash_path_deterministic` up to its OS errors, which it leaves to its caller."""
    require(p.exists(), f"{role} does not exist")
    if p.is_file():
        return sha256_file(p)
    require(p.is_dir(), f"{role} is not a file or directory")
    files: dict[tuple[str, ...], Path] = {}
    pending: list[tuple[Path, tuple[str, ...], tuple[str, ...]]] = [(p, (), (os.path.realpath(p),))]
    while pending:
        directory, parts, branch = pending.pop()
        with os.scandir(directory) as entries:
            for entry in entries:
                child = Path(entry.path)
                target = child
                if entry.is_symlink() and not child.is_file():
                    real_text = _real_link_path(str(child))
                    require(real_text is not None, f"refused: {role} holds a link chain that is too long")
                    target = Path(real_text)
                if target.is_dir():
                    real = str(target) if entry.is_symlink() else os.path.realpath(child)
                    require(
                        real not in branch, f"refused: {role} holds a directory link that loops back into its own tree"
                    )
                    pending.append((target, parts + (entry.name,), branch + (real,)))
                elif target.is_file():
                    files[parts + (entry.name,)] = target
    require(len(files) > 0, f"{role} holds no file")
    h = hashlib.sha256()
    for parts in sorted(files):
        rel = os.fsencode("/".join(parts))
        digest = sha256_file(files[parts]).encode("ascii")
        h.update(rel + b"\0" + digest + b"\n")
    return h.hexdigest()


def _canonical_payload_repr(obj: Any) -> Any:
    if obj is None or isinstance(obj, (bool, int, str)):
        return obj
    if isinstance(obj, float):
        require(math.isfinite(obj), "unit payload contains non-finite float")
        return obj
    if isinstance(obj, bytes):
        return {"__bytes_sha256__": sha256_bytes(obj)}
    if isinstance(obj, os.PathLike):
        # Any path-like value, such as a PurePosixPath or an object with __fspath__, is read as the Path of its text,
        # so it gives the digest a Path to the same file gives. A str or bytes value stays a value.
        payload_path: Path | None = None
        digest: str | None = None
        read_exc: Exception | None = None
        try:
            payload_path = Path(os.fsdecode(os.fspath(obj)))
            if payload_path.is_file():
                digest = sha256_file(payload_path)
            elif payload_path.is_dir():
                digest = hash_path_deterministic(payload_path, "unit payload path")
        except (OSError, BenchError, ValueError, TypeError) as exc:
            read_exc = exc
        if read_exc is not None or payload_path is None or digest is None:
            raise BenchError("refused: a unit payload path is missing, empty, or unreadable")
        return {"__path__": str(payload_path), "__sha256__": digest}
    if isinstance(obj, dict):
        return {str(k): _canonical_payload_repr(v) for k, v in sorted(obj.items(), key=lambda kv: str(kv[0]))}
    if isinstance(obj, (list, tuple)):
        return [_canonical_payload_repr(x) for x in obj]
    if isinstance(obj, (set, frozenset)):
        items = [_canonical_payload_repr(x) for x in obj]
        return sorted(items, key=lambda x: json.dumps(x, sort_keys=True, ensure_ascii=True))
    if hasattr(obj, "__dataclass_fields__"):
        return _canonical_payload_repr({k: getattr(obj, k) for k in obj.__dataclass_fields__})
    return {"__repr__": repr(obj)}


def hash_unit_payload(payload: Any) -> str:
    """Compute a deterministic SHA-256 digest of a WorkUnit payload.

    Reading the payload runs its own code: a `repr`, a dict key's `str`, a key's ordering in a sort or in the JSON
    writer, a dataclass field's read, and the iteration of a list, tuple, set or dict subclass. An OS error raised
    there stops as the env lock does: the role, the nearest builtin OS error class and the system's text for the
    error's number. The stop holds no text the payload's code wrote, so no part of a path and no name of the
    payload's own error class. Any other error passes through.
    """
    canonical = b""
    value_exc: OSError | None = None
    try:
        canonical = canonical_json_bytes(_canonical_payload_repr(payload))
    except OSError as exc:
        value_exc = exc
    if value_exc is not None:
        raise BenchError(_unreadable_stop("unit payload value", value_exc))
    return sha256_bytes(canonical)


def build_offline_env(base_env: dict[str, str] | None = None, *, offline: bool = True) -> dict[str, str]:
    """Build subprocess environment with strict offline guards when `offline=True`."""
    env = dict(os.environ if base_env is None else base_env)
    if offline:
        for proxy_var in (
            "HTTP_PROXY",
            "HTTPS_PROXY",
            "ALL_PROXY",
            "http_proxy",
            "https_proxy",
            "all_proxy",
            "FTP_PROXY",
            "ftp_proxy",
        ):
            env.pop(proxy_var, None)
        env["GRM_BENCH_OFFLINE"] = "1"
        env["HF_HUB_OFFLINE"] = "1"
        env["CONDA_OFFLINE"] = "1"
        env["PIP_NO_INDEX"] = "1"
        env["NO_NETWORK"] = "1"
    return env


def verify_offline_db(
    adapter: AdapterSpec,
    db_path: Path | str | None,
    *,
    offline: bool,
    expected_db_sha256: str | None = None,
) -> str | None:
    """Verify mandatory pinned DB SHA-256 on every pretrained route, and require a pinned SHA-256 whenever a trainable route passes an asset path."""
    if adapter.mode == MODE_PRETRAINED:
        manifest_pin = (adapter.manifest.get("database_pin") or {}).get("sha256")
        if manifest_pin is not None and expected_db_sha256 is not None:
            require(
                manifest_pin == expected_db_sha256,
                f"{adapter.tool}: conflicting database SHA-256 pin between manifest and --expected-db-sha256",
            )
        pinned_sha = manifest_pin or expected_db_sha256
        require(
            isinstance(pinned_sha, str) and bool(SHA256_HEX_RE.fullmatch(pinned_sha)),
            f"{adapter.tool}: pretrained run refused without a valid pinned database SHA-256 "
            f"(manifest database_pin.sha256 is unset and --expected-db-sha256 was not provided)",
        )
        require(
            db_path is not None,
            f"pretrained run for {adapter.tool} requires --db-path pointing to local database",
        )
        actual = hash_path_deterministic(db_path, "database path")
        require(
            actual == pinned_sha,
            f"{adapter.tool}: database SHA-256 mismatch (got {actual[:12]}, expected {pinned_sha[:12]})",
        )
        return actual
    if db_path is not None:
        manifest_pin = (adapter.manifest.get("database_pin") or {}).get("sha256")
        if manifest_pin is not None and expected_db_sha256 is not None:
            require(
                manifest_pin == expected_db_sha256,
                f"{adapter.tool}: conflicting asset SHA-256 pin between manifest and --expected-db-sha256",
            )
        pinned_sha = manifest_pin or expected_db_sha256
        require(
            isinstance(pinned_sha, str) and bool(SHA256_HEX_RE.fullmatch(pinned_sha)),
            f"{adapter.tool}: trainable run given --db-path refused without a valid pinned asset SHA-256",
        )
        actual = hash_path_deterministic(db_path, "asset path")
        require(
            actual == pinned_sha,
            f"{adapter.tool}: asset SHA-256 mismatch (got {actual[:12]}, expected {pinned_sha[:12]})",
        )
        return actual
    require(
        expected_db_sha256 is None,
        f"{adapter.tool}: --expected-db-sha256 provided without --db-path",
    )
    return None


def build_run_manifest(
    adapter: AdapterSpec,
    *,
    split_scheme: str,
    selection_role: str,
    time_provenance: dict[str, Any],
    offline: bool,
    db_sha256: str | None = None,
    env_lock_path: Path | str | None = None,
    unit_ids: list[str] | None = None,
    unit_payload_hashes: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Create a deterministic, zero-path, zero-ID pinned `run-manifest.json`."""
    require(selection_role in VALID_SELECTION_ROLES, f"unknown selection_role {selection_role!r}")
    if adapter.mode == MODE_TRAINABLE:
        require(
            adapter.tool not in NO_EXECUTOR_TOOLS and adapter.manifest.get("executor_available", True) is True,
            f"{adapter.tool}: has no built-in executor in this harness (executors wait for a lead-ruled run plan)",
        )
        assert_selection_allowed(selection_role, f"trainable run/preflight for {adapter.tool}")

    reject_caller_pin_date_overrides(time_provenance)
    prov = validate_time_provenance(
        split_scheme=split_scheme,
        declared_label=time_provenance["label"],
        fold_cutoff_date=time_provenance.get("fold_cutoff_date"),
        software_release_date=adapter.manifest["software_pin"].get("release_date"),
        database_release_date=(adapter.manifest["database_pin"] or {}).get("release_date"),
        weights_release_date=(adapter.manifest.get("weights_pin") or {}).get("release_date"),
        training_labels_max_date=time_provenance.get("training_labels_max_date"),
        mode=adapter.mode,
        is_bvbrc_insertion_time_split=bool(time_provenance.get("is_bvbrc_insertion_time_split", False)),
    )
    env_lock_sha: str | None = None
    lock_exc: OSError | None = None
    try:
        env_lock_sha = sha256_file(Path(env_lock_path)) if env_lock_path is not None else None
    except OSError as exc:
        lock_exc = exc
    if lock_exc is not None:
        raise BenchError(_unreadable_stop("env lock", lock_exc))
    # The scorers' own rule, so a run never writes a split scheme its scorer refuses.
    require(
        isinstance(split_scheme, str) and bool(split_scheme.strip()) and split_scheme == split_scheme.strip(),
        "refused: split_scheme must be a non-empty string with no whitespace at either end",
    )

    # Hash every (unit_id, payload_sha256) pair into zero-ID digests so any unit ID or payload change stops resume
    sorted_uids = sorted(unit_ids or ())
    payload_map = unit_payload_hashes or {}
    entry_hashes = [
        sha256_bytes(f"{uid}\0{payload_map.get(uid, '')}".encode("utf-8"))
        for uid in sorted_uids
    ]
    units_sha256 = sha256_bytes("\n".join(entry_hashes).encode("utf-8"))

    return {
        "format": RUN_MANIFEST_FORMAT,
        "tool": adapter.tool,
        "mode": adapter.mode,
        "comparison_kind": adapter.comparison_kind,
        "primary_reading": adapter.primary_reading,
        "split_scheme": split_scheme,
        "selection_role": selection_role,
        "time_provenance": prov,
        "offline": bool(offline),
        "runtime_pins": {
            "python_version": ".".join(str(x) for x in sys.version_info[:3]),
            "numpy_version": str(np.__version__),
            "env_lock_sha256": env_lock_sha,
        },
        "software_pin": adapter.manifest["software_pin"],
        "database_pin": adapter.manifest["database_pin"],
        "database_sha256": db_sha256,
        "adapter_hashes": {
            "manifest_sha256": adapter.manifest_sha256,
            "drug_map_sha256": adapter.drug_map_sha256,
            "species_support_sha256": adapter.species_support_sha256,
        },
        "unit_count": len(sorted_uids),
        "units_sha256": units_sha256,
        "unit_entry_sha256s": entry_hashes,
    }


def _write_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def _append_timing_row(timing_path: Path, row: dict[str, Any]) -> None:
    tp = refuse_repo_path(timing_path, "logs/timing.tsv")
    tp.parent.mkdir(parents=True, exist_ok=True)
    write_header = not tp.exists()
    with tp.open("a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TIMING_COLUMNS, delimiter="\t", lineterminator="\n")
        if write_header:
            writer.writeheader()
        writer.writerow({k: row[k] for k in TIMING_COLUMNS})


def _has_symlink_component(base: Path, rel: Path) -> bool:
    cur = base
    for part in rel.parts:
        cur = cur / part
        if cur.is_symlink():
            return True
    return False


def _lexical_base_and_rel(
    candidate: Path,
    out_root: Path,
    raw_out_root: Path | None,
) -> tuple[Path, Path] | None:
    if "\x00" in str(candidate) or ".." in candidate.parts:
        return None
    abs_candidate = Path(os.path.abspath(str(candidate)))
    for base in (out_root, raw_out_root):
        if base is None:
            continue
        try:
            rel = abs_candidate.relative_to(base)
        except ValueError:
            continue
        if len(rel.parts) > 0:
            return base, rel
    return None


def _is_path_inside_dir(
    candidate: Path,
    resolved: Path,
    out_root: Path,
    raw_out_root: Path | None = None,
) -> bool:
    """Return True iff `candidate` sits strictly inside `out_root` both lexically and after resolve()."""
    if _lexical_base_and_rel(candidate, out_root, raw_out_root) is None:
        return False
    return resolved != out_root and out_root in resolved.parents


def _has_symlink_to_target(
    candidate: Path,
    out_root: Path,
    raw_out_root: Path | None = None,
) -> bool:
    """Return True if `candidate` itself or any path component beneath `out_root` is a symlink."""
    if candidate.is_symlink():
        return True
    lex = _lexical_base_and_rel(candidate, out_root, raw_out_root)
    if lex is None:
        return False
    base, rel = lex
    return _has_symlink_component(base, rel)


def _is_safe_resume_relpath(
    rel_str: str,
    candidate: Path,
    resolved: Path,
    out_root: Path,
) -> bool:
    """Return True iff a checkpoint-recorded relative path stays strictly inside `out_root` without symlinks."""
    if not rel_str or "\x00" in rel_str or "\\" in rel_str or rel_str.startswith("/"):
        return False
    segs = rel_str.split("/")
    if any(seg in ("", ".", "..") for seg in segs):
        return False
    rel_path = Path(rel_str)
    if rel_path.is_absolute() or bool(rel_path.drive) or ".." in rel_path.parts:
        return False
    if candidate.is_symlink() or _has_symlink_component(out_root, rel_path):
        return False
    if resolved == out_root or out_root not in resolved.parents:
        return False
    return resolved.relative_to(out_root).as_posix() == rel_str


def _normalize_unit_result_paths(res_path: Any, *, safe_unit: str) -> list[Path]:
    if res_path is None:
        return []
    if isinstance(res_path, (Path, str)):
        return [Path(res_path)]
    if isinstance(res_path, (list, tuple)):
        out: list[Path] = []
        for item in res_path:
            require(
                isinstance(item, (Path, str)),
                f"unit {safe_unit} returned non-path result entry",
            )
            out.append(Path(item))
        return out
    raise BenchError(f"unit {safe_unit} returned unsupported result path type")


def _parse_checkpoint_done(path: Path) -> dict[str, str] | None:
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return None
    fields: dict[str, str] = {}
    for line in text.splitlines():
        if "=" not in line:
            return None
        key, val = line.split("=", 1)
        if not key or key in fields:
            return None
        fields[key] = val
    return fields


def _verify_resume_mark(
    u_done: Path,
    *,
    unit_id: str,
    manifest_sha: str,
    payload_sha: str,
    out_root: Path,
    known_genome_ids: set[str] | None = None,
) -> dict[Path, str] | None:
    """Validate a unit's checkpoint mark and every recorded result file on disk.

    Returns `{resolved_path: sha256_hex}` only when manifest hash, payload hash,
    recorded result-file SHA-256 digests, containment inside `out_root`,
    regular-file existence, and live SHA-256 equality all hold; otherwise None.
    Raises a scrubbed `BenchError` (with empty `__cause__` and `__context__`)
    when an existing recorded result file cannot be read on resume.
    """
    if u_done.is_symlink() or not u_done.is_file():
        return None
    fields = _parse_checkpoint_done(u_done)
    if fields is None:
        return None
    if fields.get("unit") != unit_id:
        return None
    if fields.get("manifest_sha256") != manifest_sha:
        return None
    if fields.get("payload_sha256") != payload_sha:
        return None
    raw_hashes = fields.get("result_file_hashes")
    if raw_hashes is None:
        return None
    if set(fields.keys()) != {"unit", "manifest_sha256", "payload_sha256", "result_file_hashes"}:
        return None
    try:
        parsed_hashes = json.loads(raw_hashes)
    except json.JSONDecodeError:
        return None
    if not isinstance(parsed_hashes, dict) or len(parsed_hashes) == 0:
        return None

    verified: dict[Path, str] = {}
    for rel_str, expected_sha in parsed_hashes.items():
        if not isinstance(rel_str, str) or not isinstance(expected_sha, str):
            return None
        if not SHA256_HEX_RE.fullmatch(expected_sha):
            return None
        candidate = out_root / rel_str
        try:
            resolved = candidate.resolve()
        except (OSError, RuntimeError):
            return None
        read_exc: OSError | None = None
        is_safe = False
        is_regular = False
        actual_sha: str | None = None
        try:
            is_safe = _is_safe_resume_relpath(rel_str, candidate, resolved, out_root)
            if is_safe:
                is_regular = candidate.is_file()
                if is_regular:
                    actual_sha = sha256_file(candidate)
        except OSError as exc:
            read_exc = exc
        if read_exc is not None:
            safe_unit = _safe_scrub(unit_id, known_genome_ids, fallback="unit")
            safe_type = _safe_type_name(read_exc, known_genome_ids)
            plain_err = _safe_os_strerror(read_exc)
            detail = f"{safe_type}: {plain_err}" if plain_err is not None else safe_type
            read_failed = _safe_scrub(
                f"refused: resume cannot read recorded result file for unit {safe_unit} ({detail})",
                known_genome_ids,
                fallback=f"refused: resume cannot read recorded result file for unit {safe_unit} ({safe_type})",
            )
            raise BenchError(read_failed)
        if not is_safe:
            return None
        if not is_regular:
            return None
        if actual_sha != expected_sha:
            return None
        verified[resolved] = expected_sha
    return verified


@dataclass(frozen=True)
class WorkUnit:
    unit_id: str
    payload: Any


def _to_plain_str(val: str) -> str:
    """Return an exact builtin `str`, stripping any `str` subclass overrides."""
    if type(val) is str:
        return val
    return str.encode(val, "utf-8", "surrogatepass").decode("utf-8", "surrogatepass")


def _safe_getattr(obj: Any, attr: str) -> tuple[bool, Any]:
    """Read `getattr(obj, attr)`, propagating KeyboardInterrupt and returning `(False, None)` on other errors."""
    kbint: KeyboardInterrupt | None = None
    ok = False
    val: Any = None
    try:
        val = getattr(obj, attr)
        ok = True
    except KeyboardInterrupt as exc:
        kbint = exc
    except BaseException:  # noqa: BLE001
        ok = False
    if kbint is not None:
        raise kbint
    return ok, val


def _safe_str_value(obj: Any) -> str | None:
    """Convert `obj` to a plain builtin str, propagating KeyboardInterrupt and returning None on other errors."""
    kbint: KeyboardInterrupt | None = None
    raw: Any = None
    ok = False
    try:
        raw = str(obj)
        if issubclass(type(raw), str):
            raw = _to_plain_str(raw)
            ok = type(raw) is str
    except KeyboardInterrupt as exc:
        kbint = exc
    except BaseException:  # noqa: BLE001
        ok = False
    if kbint is not None:
        raise kbint
    return raw if ok else None


def _safe_int_value(val: Any) -> int | None:
    """Convert an int (non-bool) value to a plain builtin int, propagating KeyboardInterrupt and returning None on errors."""
    if not issubclass(type(val), int) or issubclass(type(val), bool):
        return None
    if type(val) is int:
        return val
    kbint: KeyboardInterrupt | None = None
    ok = False
    int_val = 0
    try:
        int_val = int(val)
        ok = type(int_val) is int
    except KeyboardInterrupt as kb:
        kbint = kb
    except BaseException:  # noqa: BLE001
        ok = False
    if kbint is not None:
        raise kbint
    return int_val if ok else None


def _safe_os_strerror(exc: OSError) -> str | None:
    """Safely read `exc.strerror` as a non-empty plain builtin `str`, or None if unavailable."""
    ok_err, raw_strerror = _safe_getattr(exc, "strerror")
    if not ok_err or not issubclass(type(raw_strerror), str):
        return None
    plain = _safe_str_value(raw_strerror)
    if plain is None or not plain.strip():
        return None
    return plain


def _safe_scrub(
    text: str,
    known_genome_ids: set[str] | None,
    *,
    fallback: str,
) -> str:
    """Scrub `text`, propagating KeyboardInterrupt and returning `fallback` on other errors."""
    kbint: KeyboardInterrupt | None = None
    try:
        plain = _to_plain_str(text)
        return _to_plain_str(scrub_genome_ids(plain, known_genome_ids))
    except KeyboardInterrupt as exc:
        kbint = exc
    except BaseException:  # noqa: BLE001
        return fallback
    if kbint is not None:
        raise kbint
    return fallback


def _safe_type_name(exc: BaseException, known_genome_ids: set[str] | None) -> str:
    """Return a safe plain-str exception type name, replacing any name holding a listed ID with `error` or `stop`."""
    fallback = "error" if issubclass(type(exc), Exception) else "stop"
    kbint: KeyboardInterrupt | None = None
    name: Any = None
    ok = False
    try:
        raw_name = type(exc).__name__
        if issubclass(type(raw_name), str):
            name = _to_plain_str(raw_name)
            ok = type(name) is str
    except KeyboardInterrupt as kb:
        kbint = kb
    except BaseException:  # noqa: BLE001
        ok = False
    if kbint is not None:
        raise kbint
    if not ok or not name.strip() or "\n" in name or "\r" in name:
        return fallback
    if known_genome_ids:
        low_name = name.lower()
        for kid in known_genome_ids:
            if kid and (kid in name or kid.lower() in low_name):
                return fallback
    if _safe_scrub(name, known_genome_ids, fallback="") != name:
        return fallback
    return name


def _is_zero_system_exit(exc: BaseException) -> bool:
    """Return True iff `exc` is SystemExit(0) or SystemExit(None)."""
    if not issubclass(type(exc), SystemExit):
        return False
    ok_code, exc_code = _safe_getattr(exc, "code")
    if not ok_code:
        return False
    if exc_code is None:
        return True
    if issubclass(type(exc_code), int) and not issubclass(type(exc_code), bool):
        return _safe_int_value(exc_code) == 0
    return False


def _finalize_cli_line(msg: str, safe_type: str) -> str:
    """Flatten `msg` to one CLI stderr line, stripping repeated leading `refused:` prefixes."""
    one_line = re.sub(r"[\r\n]+", " ", msg).strip()
    while one_line.lower().startswith("refused:"):
        one_line = one_line[len("refused:"):].lstrip()
    if not one_line:
        one_line = safe_type
    return f"run_lambda.py: refused: {one_line}"


def _safe_exception_detail(exc: BaseException, known_genome_ids: set[str] | None) -> str:
    """Safely stringify and scrub an exception's detail, falling back to its safe type name."""
    safe_type = _safe_type_name(exc, known_genome_ids)
    raw_detail = _safe_str_value(exc)
    if raw_detail is None or not raw_detail.strip():
        return safe_type
    scrubbed = _safe_scrub(raw_detail, known_genome_ids, fallback=safe_type)
    return scrubbed if scrubbed.strip() else safe_type


def _format_caught_exception_once(
    exc: BaseException,
    known_genome_ids: set[str] | None,
    *,
    for_cli: bool,
) -> tuple[str, int | None, str]:
    safe_type = _safe_type_name(exc, known_genome_ids)

    if issubclass(type(exc), BenchError):
        raw_detail = _safe_str_value(exc)
        if raw_detail is None:
            msg = safe_type
        else:
            scrubbed = _safe_scrub(raw_detail, known_genome_ids, fallback=safe_type)
            msg = scrubbed if scrubbed.strip() else safe_type
        if for_cli:
            msg = _finalize_cli_line(msg, safe_type)
        return "BenchError", 1, msg

    if issubclass(type(exc), KeyboardInterrupt):
        raw_detail = _safe_str_value(exc)
        if for_cli:
            if raw_detail is not None and raw_detail.strip():
                msg = _safe_scrub(f"{safe_type}: {raw_detail}", known_genome_ids, fallback=safe_type)
            else:
                msg = safe_type
            return "KeyboardInterrupt", 130, _finalize_cli_line(msg, safe_type)
        base = f"runner stopped ({safe_type})"
        if raw_detail is not None and raw_detail.strip():
            msg = _safe_scrub(f"{base}: {raw_detail}", known_genome_ids, fallback=base)
        else:
            msg = base
        return "KeyboardInterrupt", None, msg

    if issubclass(type(exc), SystemExit):
        ok_code, exc_code = _safe_getattr(exc, "code")
        if not ok_code:
            if for_cli:
                return "SystemExit", 1, _finalize_cli_line(safe_type, safe_type)
            return "SystemExit", None, f"runner exited ({safe_type})"
        if issubclass(type(exc_code), int) and not issubclass(type(exc_code), bool):
            raw_code = _safe_int_value(exc_code)
            if raw_code is None:
                if for_cli:
                    return "SystemExit", 1, _finalize_cli_line(safe_type, safe_type)
                return "SystemExit", None, f"runner exited ({safe_type})"
            cli_code = raw_code if 0 <= raw_code <= 255 else 1
            if for_cli:
                msg = _finalize_cli_line(f"{safe_type}: code {raw_code}", safe_type)
                return "SystemExit", cli_code, msg
            return "SystemExit", raw_code, f"runner exited ({safe_type}): code {raw_code}"
        if exc_code is None:
            if for_cli:
                msg = _finalize_cli_line(f"{safe_type}: code 0", safe_type)
                return "SystemExit", 0, msg
            return "SystemExit", 0, f"runner exited ({safe_type}): code 0"
        raw_detail = _safe_str_value(exc_code)
        if for_cli:
            if raw_detail is not None and raw_detail.strip():
                msg = _safe_scrub(f"{safe_type}: {raw_detail}", known_genome_ids, fallback=safe_type)
            else:
                msg = safe_type
            return "SystemExit", 1, _finalize_cli_line(msg, safe_type)
        base = f"runner exited ({safe_type})"
        if raw_detail is not None and raw_detail.strip():
            msg = _safe_scrub(f"{base}: {raw_detail}", known_genome_ids, fallback=base)
        else:
            msg = base
        return "SystemExit", None, msg

    if issubclass(type(exc), GeneratorExit):
        raw_detail = _safe_str_value(exc)
        if for_cli:
            if raw_detail is not None and raw_detail.strip():
                msg = _safe_scrub(f"{safe_type}: {raw_detail}", known_genome_ids, fallback=safe_type)
            else:
                msg = safe_type
            return "GeneratorExit", 1, _finalize_cli_line(msg, safe_type)
        base = f"runner stopped ({safe_type})"
        if raw_detail is not None and raw_detail.strip():
            msg = _safe_scrub(f"{base}: {raw_detail}", known_genome_ids, fallback=base)
        else:
            msg = base
        return "GeneratorExit", None, msg

    if issubclass(type(exc), OSError):
        ok_err, raw_strerror = _safe_getattr(exc, "strerror")
        if not ok_err:
            if for_cli:
                return "Exception", 1, _finalize_cli_line(safe_type, safe_type)
            return "Exception", 1, f"runner I/O failed ({safe_type})"
        plain_err = _safe_str_value(raw_strerror) if issubclass(type(raw_strerror), str) else None
        detail = plain_err if plain_err is not None and plain_err.strip() else "os error"
        if for_cli:
            msg = _safe_scrub(f"{safe_type}: {detail}", known_genome_ids, fallback=safe_type)
            return "Exception", 1, _finalize_cli_line(msg, safe_type)
        base = f"runner I/O failed ({safe_type})"
        msg = _safe_scrub(f"{base}: {detail}", known_genome_ids, fallback=base)
        return "Exception", 1, msg

    if issubclass(type(exc), Exception):
        raw_detail = _safe_str_value(exc)
        if for_cli:
            if raw_detail is not None and raw_detail.strip():
                msg = _safe_scrub(f"{safe_type}: {raw_detail}", known_genome_ids, fallback=safe_type)
            else:
                msg = safe_type
            return "Exception", 1, _finalize_cli_line(msg, safe_type)
        base = f"runner failed ({safe_type})"
        if raw_detail is not None and raw_detail.strip():
            msg = _safe_scrub(f"{base}: {raw_detail}", known_genome_ids, fallback=base)
        else:
            msg = base
        return "Exception", 1, msg

    raw_detail = _safe_str_value(exc)
    if for_cli:
        if raw_detail is not None and raw_detail.strip():
            msg = _safe_scrub(f"{safe_type}: {raw_detail}", known_genome_ids, fallback=safe_type)
        else:
            msg = safe_type
        return "OtherStop", 1, _finalize_cli_line(msg, safe_type)
    base = f"runner stopped ({safe_type})"
    if raw_detail is not None and raw_detail.strip():
        msg = _safe_scrub(f"{base}: {raw_detail}", known_genome_ids, fallback=base)
    else:
        msg = base
    return "OtherStop", 1, msg


def _format_fallback_outcome(
    exc: BaseException,
    known_genome_ids: set[str] | None,
    *,
    for_cli: bool,
) -> tuple[str, int | None, str]:
    """Return a safe fallback `(kind, exit_code, message)` using only the guarded type name and SystemExit code."""
    default_type = "error" if issubclass(type(exc), Exception) else "stop"
    safe_type = default_type
    kbint: KeyboardInterrupt | None = None
    try:
        candidate = _safe_type_name(exc, known_genome_ids)
        if type(candidate) is str and candidate.strip():
            safe_type = candidate
    except KeyboardInterrupt as kb:
        kbint = kb
    except BaseException:  # noqa: BLE001
        safe_type = default_type

    if kbint is not None:
        return (
            "KeyboardInterrupt",
            (130 if for_cli else None),
            "run_lambda.py: refused: KeyboardInterrupt"
            if for_cli
            else "runner stopped (KeyboardInterrupt)",
        )

    if issubclass(type(exc), BenchError):
        msg = f"run_lambda.py: refused: {safe_type}" if for_cli else safe_type
        return "BenchError", 1, msg
    if issubclass(type(exc), KeyboardInterrupt):
        msg = (
            f"run_lambda.py: refused: {safe_type}"
            if for_cli
            else f"runner stopped ({safe_type})"
        )
        return "KeyboardInterrupt", (130 if for_cli else None), msg
    if issubclass(type(exc), SystemExit):
        ok_code = False
        raw_code: Any = None
        code_kb: KeyboardInterrupt | None = None
        try:
            ok_code, raw_code = _safe_getattr(exc, "code")
        except KeyboardInterrupt as kb:
            code_kb = kb
        except BaseException:  # noqa: BLE001
            ok_code = False
        if code_kb is not None:
            return (
                "KeyboardInterrupt",
                (130 if for_cli else None),
                "run_lambda.py: refused: KeyboardInterrupt"
                if for_cli
                else "runner stopped (KeyboardInterrupt)",
            )
        if ok_code and raw_code is None:
            if for_cli:
                return "SystemExit", 0, _finalize_cli_line(f"{safe_type}: code 0", safe_type)
            return "SystemExit", 0, f"runner exited ({safe_type}): code 0"
        if ok_code and issubclass(type(raw_code), int) and not issubclass(type(raw_code), bool):
            code_int: int | None = None
            int_kb: KeyboardInterrupt | None = None
            try:
                code_int = _safe_int_value(raw_code)
            except KeyboardInterrupt as kb:
                int_kb = kb
            except BaseException:  # noqa: BLE001
                code_int = None
            if int_kb is not None:
                return (
                    "KeyboardInterrupt",
                    (130 if for_cli else None),
                    "run_lambda.py: refused: KeyboardInterrupt"
                    if for_cli
                    else "runner stopped (KeyboardInterrupt)",
                )
            if code_int is not None:
                if for_cli:
                    cli_code = code_int if 0 <= code_int <= 255 else 1
                    return (
                        "SystemExit",
                        cli_code,
                        _finalize_cli_line(f"{safe_type}: code {code_int}", safe_type),
                    )
                return "SystemExit", code_int, f"runner exited ({safe_type}): code {code_int}"
        msg = (
            f"run_lambda.py: refused: {safe_type}"
            if for_cli
            else f"runner exited ({safe_type})"
        )
        return "SystemExit", (1 if for_cli else None), msg
    if issubclass(type(exc), GeneratorExit):
        msg = (
            f"run_lambda.py: refused: {safe_type}"
            if for_cli
            else f"runner stopped ({safe_type})"
        )
        return "GeneratorExit", (1 if for_cli else None), msg
    if issubclass(type(exc), Exception):
        msg = (
            f"run_lambda.py: refused: {safe_type}"
            if for_cli
            else f"runner failed ({safe_type})"
        )
        return "Exception", 1, msg
    msg = (
        f"run_lambda.py: refused: {safe_type}"
        if for_cli
        else f"runner stopped ({safe_type})"
    )
    return "OtherStop", 1, msg


def _format_caught_exception(
    exc: BaseException,
    known_genome_ids: set[str] | None,
    *,
    for_cli: bool,
) -> tuple[str, int | None, str]:
    """Format and scrub a caught exception strictly after the caller's try/except closes."""
    kbint: KeyboardInterrupt | None = None
    try:
        return _format_caught_exception_once(
            exc,
            known_genome_ids,
            for_cli=for_cli,
        )
    except KeyboardInterrupt as kb:
        kbint = kb
    except BaseException:  # noqa: BLE001
        pass

    if kbint is not None:
        fallback_msg = (
            "run_lambda.py: refused: KeyboardInterrupt"
            if for_cli
            else "runner stopped (KeyboardInterrupt)"
        )
        try:
            return _format_caught_exception_once(
                kbint,
                known_genome_ids,
                for_cli=for_cli,
            )
        except BaseException:  # noqa: BLE001
            return "KeyboardInterrupt", (130 if for_cli else None), fallback_msg

    return _format_fallback_outcome(exc, known_genome_ids, for_cli=for_cli)


class LambdaRunner:
    """Checkpoint-safe, offline-capable benchmark runner for Lambda boxes."""

    def __init__(
        self,
        adapter: AdapterSpec,
        out_dir: Path | str,
        *,
        split_scheme: str,
        time_provenance: dict[str, Any],
        selection_role: str = SELECTION_ROLE_INTERNAL_CV,
        offline: bool = True,
        db_path: Path | str | None = None,
        expected_db_sha256: str | None = None,
        env_lock_path: Path | str | None = None,
        known_genome_ids: set[str] | None = None,
    ) -> None:
        self.adapter = adapter
        self._raw_out_dir = Path(os.path.abspath(str(out_dir)))
        self.out_dir = refuse_repo_path(out_dir, "LambdaRunner output directory (checkpoints, logs/timing.tsv, results)")
        self.checkpoints_dir = self.out_dir / "checkpoints"
        self.results_dir = self.out_dir / "results"
        self.logs_dir = self.out_dir / "logs"
        self.timing_path = self.logs_dir / "timing.tsv"
        self.manifest_path = self.out_dir / "run-manifest.json"
        self.done_path = self.out_dir / "DONE"
        self.failed_path = self.out_dir / "FAILED"

        self.split_scheme = split_scheme
        self.time_provenance = time_provenance
        self.selection_role = selection_role
        self.offline = offline
        self.db_path = Path(db_path) if db_path is not None else None
        self.expected_db_sha256 = expected_db_sha256
        self.env_lock_path = Path(env_lock_path) if env_lock_path is not None else None
        self.known_genome_ids = set(known_genome_ids) if known_genome_ids is not None else None
        self.env = build_offline_env(offline=offline)

    def _unit_done(self, unit_id: str) -> Path:
        return self.checkpoints_dir / f"{unit_id}.DONE"

    def _unit_failed(self, unit_id: str) -> Path:
        return self.checkpoints_dir / f"{unit_id}.FAILED"

    def _remove_done_if_present(self) -> None:
        if self.done_path.exists():
            self.done_path.unlink()

    def _write_failed(self, step: str, detail: str) -> str:
        self._remove_done_if_present()
        safe_step = scrub_genome_ids(step, self.known_genome_ids)
        safe = scrub_genome_ids(detail, self.known_genome_ids)
        body = f"step={safe_step}\nerror={safe}\n"
        _write_atomic(self.failed_path, body.encode("utf-8"))
        return safe

    def _write_failed_after_handler(
        self,
        step: str,
        safe_msg: str,
        *,
        keep_zero_exit_as_first: bool = True,
        ignore_write_errors: bool = True,
    ) -> str:
        write_err: Exception | None = None
        write_stop: BaseException | None = None
        try:
            if self.out_dir.is_dir():
                safe_msg = self._write_failed(step, safe_msg)
        except Exception as exc:  # noqa: BLE001
            write_err = exc
        except BaseException as exc:  # noqa: BLE001
            write_stop = exc

        if write_err is not None and not ignore_write_errors:
            write_stop = write_err
        if write_stop is None:
            return safe_msg
        if keep_zero_exit_as_first and _is_zero_system_exit(write_stop):
            return safe_msg

        kind, code, msg = _format_caught_exception(
            write_stop,
            self.known_genome_ids,
            for_cli=False,
        )
        if kind == "KeyboardInterrupt":
            raise KeyboardInterrupt(msg)
        if kind == "SystemExit":
            if code is not None:
                raise SystemExit(code)
            raise SystemExit(msg)
        if kind == "GeneratorExit":
            raise GeneratorExit(msg)
        raise BenchError(msg)

    def _write_failed_in_run_impl(
        self,
        step: str,
        safe_msg: str,
        *,
        ignore_write_errors: bool = False,
    ) -> str:
        """Write FAILED from `_run_impl()`: keep first failure on SystemExit(0)/None; re-raise other stops to `run()`."""
        write_err: Exception | None = None
        write_stop: BaseException | None = None
        try:
            if self.out_dir.is_dir():
                safe_msg = self._write_failed(step, safe_msg)
        except Exception as exc:  # noqa: BLE001
            write_err = exc
        except BaseException as exc:  # noqa: BLE001
            write_stop = exc

        if write_err is not None and not ignore_write_errors:
            write_stop = write_err
        if write_stop is None:
            return safe_msg
        if _is_zero_system_exit(write_stop):
            return safe_msg
        raise write_stop

    def run(
        self,
        units: list[WorkUnit],
        executor: Callable[[WorkUnit, dict[str, str], Path], Path | list[Path] | tuple[Path, ...] | None],
        *,
        result_paths_to_verify: list[Path] | None = None,
    ) -> dict[str, Any]:
        """Execute all work units with checkpointing, resume, timing, and zero-ID gate.

        `executor(unit, env, results_dir)` runs one unit and optionally returns one
        or more result paths inside `out_dir`. Every returned path is checked for
        containment inside `out_dir`, regular-file existence (no symlinks), and
        SHA-256 digest before checkpointing; resume re-verifies every recorded
        result file on disk, and every file written under `results_dir` (and any
        returned path) is scanned by the universal zero-ID hygiene gate before
        writing `DONE`.
        """
        caught: BaseException | None = None
        try:
            return self._run_impl(
                units,
                executor,
                result_paths_to_verify=result_paths_to_verify,
            )
        except BaseException as exc:  # noqa: BLE001
            caught = exc

        if caught is None:
            raise BenchError("runner exited without result")

        kind, code, msg = _format_caught_exception(
            caught,
            self.known_genome_ids,
            for_cli=False,
        )
        if kind == "BenchError":
            raise BenchError(msg)
        if kind == "KeyboardInterrupt":
            msg = self._write_failed_after_handler(
                "run_interrupted",
                msg,
                keep_zero_exit_as_first=True,
            )
            raise KeyboardInterrupt(msg)
        if kind == "SystemExit":
            msg = self._write_failed_after_handler(
                "run_interrupted",
                msg,
                keep_zero_exit_as_first=not _is_zero_system_exit(caught),
            )
            if code is not None:
                raise SystemExit(code)
            raise SystemExit(msg)
        if kind == "GeneratorExit":
            msg = self._write_failed_after_handler(
                "run_interrupted",
                msg,
                keep_zero_exit_as_first=True,
            )
            raise GeneratorExit(msg)
        if kind == "Exception":
            msg = self._write_failed_after_handler(
                "run_error",
                msg,
                keep_zero_exit_as_first=True,
            )
            raise BenchError(msg)
        msg = self._write_failed_after_handler(
            "run_stopped",
            msg,
            keep_zero_exit_as_first=True,
        )
        raise BenchError(msg)

    def _run_impl(
        self,
        units: list[WorkUnit],
        executor: Callable[[WorkUnit, dict[str, str], Path], Path | list[Path] | tuple[Path, ...] | None],
        *,
        result_paths_to_verify: list[Path] | None = None,
    ) -> dict[str, Any]:
        out_root = refuse_repo_path(
            self.out_dir,
            "LambdaRunner output directory (checkpoints, logs/timing.tsv, results)",
        )
        # Remove any pre-existing DONE sentinel immediately on start/rerun/refused resume.
        done_rm_exc: OSError | None = None
        try:
            self._remove_done_if_present()
        except OSError as exc:
            done_rm_exc = exc
        if done_rm_exc is not None:
            safe_type = _safe_type_name(done_rm_exc, self.known_genome_ids)
            plain_err = _safe_os_strerror(done_rm_exc)
            detail = f"{safe_type}: {plain_err}" if plain_err is not None else safe_type
            done_rm_failed = _safe_scrub(
                f"refused: cannot clear existing DONE sentinel ({detail})",
                self.known_genome_ids,
                fallback=f"refused: cannot clear existing DONE sentinel ({safe_type})",
            )
            raise BenchError(done_rm_failed)

        for idx, u in enumerate(units):
            if (
                not issubclass(type(u.unit_id), str)
                or not re.fullmatch(r"[A-Za-z0-9._-]+", u.unit_id)
                or ".." in u.unit_id
            ):
                msg = scrub_genome_ids(
                    f"invalid unit_id for checkpoint filename: unit at index {idx}",
                    self.known_genome_ids,
                )
                msg = self._write_failed_in_run_impl(
                    "unit_validate",
                    msg,
                    ignore_write_errors=True,
                )
                raise BenchError(msg)

        sorted_units = sorted(units, key=lambda u: u.unit_id)
        if len({u.unit_id for u in sorted_units}) != len(sorted_units):
            msg = "duplicate unit_id"
            msg = self._write_failed_in_run_impl(
                "unit_validate",
                msg,
                ignore_write_errors=True,
            )
            raise BenchError(msg)

        mkdir_exc: OSError | None = None
        try:
            self.out_dir.mkdir(parents=True, exist_ok=True)
            self.checkpoints_dir.mkdir(parents=True, exist_ok=True)
            self.results_dir.mkdir(parents=True, exist_ok=True)
            self.logs_dir.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            mkdir_exc = exc
        if mkdir_exc is not None:
            safe_type = _safe_type_name(mkdir_exc, self.known_genome_ids)
            plain_err = _safe_os_strerror(mkdir_exc)
            detail = f"{safe_type}: {plain_err}" if plain_err is not None else safe_type
            mkdir_failed = _safe_scrub(
                f"refused: cannot create output directory ({detail})",
                self.known_genome_ids,
                fallback=f"refused: cannot create output directory ({safe_type})",
            )
            mkdir_failed = self._write_failed_in_run_impl(
                "output_dir_mkdir",
                mkdir_failed,
                ignore_write_errors=True,
            )
            raise BenchError(mkdir_failed)

        # Preflight: require known genome IDs, DB SHA-256 pin, valid role, provenance, and payload hashes
        preflight_exc: Exception | None = None
        try:
            require(
                self.known_genome_ids is not None and len(self.known_genome_ids) > 0,
                "refused: LambdaRunner requires a non-empty known_genome_ids set for zero-ID hygiene",
            )
            db_sha = verify_offline_db(
                self.adapter,
                self.db_path,
                offline=self.offline,
                expected_db_sha256=self.expected_db_sha256,
            )
            payload_hashes = {u.unit_id: hash_unit_payload(u.payload) for u in sorted_units}
            manifest = build_run_manifest(
                self.adapter,
                split_scheme=self.split_scheme,
                selection_role=self.selection_role,
                time_provenance=self.time_provenance,
                offline=self.offline,
                db_sha256=db_sha,
                env_lock_path=self.env_lock_path,
                unit_ids=[u.unit_id for u in sorted_units],
                unit_payload_hashes=payload_hashes,
            )
        except Exception as exc:  # noqa: BLE001
            preflight_exc = exc
        if preflight_exc is not None:
            preflight_failed = self._write_failed_in_run_impl(
                "preflight",
                _safe_exception_detail(preflight_exc, self.known_genome_ids),
                ignore_write_errors=False,
            )
            raise BenchError(preflight_failed)

        manifest_bytes = canonical_json_bytes(manifest)
        manifest_sha = sha256_bytes(manifest_bytes)
        manifest_resume_failed: str | None = None
        manifest_read_exc: OSError | None = None
        if self.manifest_path.exists():
            prev_bytes: bytes | None = None
            try:
                prev_bytes = self.manifest_path.read_bytes()
            except OSError as exc:
                manifest_read_exc = exc
            if manifest_read_exc is not None:
                manifest_resume_failed = self._write_failed_in_run_impl(
                    "manifest_resume_check",
                    _safe_exception_detail(manifest_read_exc, self.known_genome_ids),
                    ignore_write_errors=False,
                )
            elif prev_bytes != manifest_bytes:
                msg = "refused: existing run-manifest.json differs; cannot resume with changed config, pins, or unit payloads"
                manifest_resume_failed = self._write_failed_in_run_impl(
                    "manifest_resume_check",
                    msg,
                    ignore_write_errors=False,
                )
        else:
            _write_atomic(self.manifest_path, manifest_bytes)
        if manifest_resume_failed is not None:
            raise BenchError(manifest_resume_failed)

        # Clear stale run-level FAILED sentinel before executing
        if self.failed_path.exists():
            self.failed_path.unlink()

        executed = 0
        skipped = 0
        expected_result_hashes: dict[Path, str] = {}

        for unit in sorted_units:
            u_done = self._unit_done(unit.unit_id)
            u_fail = self._unit_failed(unit.unit_id)
            p_sha = payload_hashes[unit.unit_id]
            resume_exc: BenchError | None = None
            resumed_hashes: dict[Path, str] | None = None
            try:
                resumed_hashes = _verify_resume_mark(
                    u_done,
                    unit_id=unit.unit_id,
                    manifest_sha=manifest_sha,
                    payload_sha=p_sha,
                    out_root=out_root,
                    known_genome_ids=self.known_genome_ids,
                )
            except BenchError as exc:
                resume_exc = exc
            if resume_exc is not None:
                safe_unit = _safe_scrub(unit.unit_id, self.known_genome_ids, fallback="unit")
                resume_failed = self._write_failed_in_run_impl(
                    f"resume_verify:{safe_unit}",
                    _safe_exception_detail(resume_exc, self.known_genome_ids),
                    ignore_write_errors=False,
                )
                raise BenchError(resume_failed)
            if resumed_hashes is not None:
                conflict = any(
                    rp in expected_result_hashes and expected_result_hashes[rp] != digest
                    for rp, digest in resumed_hashes.items()
                )
                if not conflict:
                    expected_result_hashes.update(resumed_hashes)
                    skipped += 1
                    continue

            if u_done.is_symlink() or u_done.exists():
                u_done.unlink()
            if u_fail.is_symlink() or u_fail.exists():
                u_fail.unlink()

            t0 = time.monotonic()
            c0 = _cpu_seconds()
            unit_exc: Exception | None = None
            try:
                res_path = executor(unit, dict(self.env), self.results_dir)
                safe_unit_check = scrub_genome_ids(unit.unit_id, self.known_genome_ids)
                unit_paths = _normalize_unit_result_paths(res_path, safe_unit=safe_unit_check)
                unit_result_hashes: dict[str, str] = {}
                unit_resolved_hashes: dict[Path, str] = {}
                for candidate in unit_paths:
                    resolved: Path | None = None
                    try:
                        resolved = candidate.resolve()
                    except (OSError, RuntimeError):
                        resolved = None
                    if resolved is None:
                        raise BenchError(f"unit {safe_unit_check} returned unresolvable result path")
                    if not _is_path_inside_dir(candidate, resolved, out_root, self._raw_out_dir):
                        raise BenchError(f"unit {safe_unit_check} returned result path outside output directory")
                    if _has_symlink_to_target(candidate, out_root, self._raw_out_dir):
                        raise BenchError(f"unit {safe_unit_check} returned symlink result path")
                    if not candidate.is_file():
                        raise BenchError(f"unit {safe_unit_check} returned missing or non-regular result path")
                    rel = Path(os.path.relpath(resolved, out_root)).as_posix()
                    digest = sha256_file(resolved)
                    if resolved in expected_result_hashes and expected_result_hashes[resolved] != digest:
                        raise BenchError(
                            f"unit {safe_unit_check} produced conflicting SHA-256 for existing result path"
                        )
                    unit_result_hashes[rel] = digest
                    unit_resolved_hashes[resolved] = digest
            except Exception as exc:  # noqa: BLE001
                unit_exc = exc
            if unit_exc is not None:
                wall = round(time.monotonic() - t0, 6)
                cpu = round(_cpu_seconds() - c0, 6)
                timing_stop: BaseException | None = None
                try:
                    _append_timing_row(
                        self.timing_path,
                        {
                            "unit_id": unit.unit_id,
                            "tool": self.adapter.tool,
                            "mode": self.adapter.mode,
                            "status": "FAILED",
                            "wall_s": wall,
                            "cpu_s": cpu,
                            "peak_rss_kb": _peak_rss_kb(),
                        },
                    )
                except BaseException as exc:  # noqa: BLE001
                    timing_stop = exc
                if timing_stop is not None and not _is_zero_system_exit(timing_stop):
                    raise timing_stop
                safe_unit = _safe_scrub(unit.unit_id, self.known_genome_ids, fallback="unit")
                safe_type = _safe_type_name(unit_exc, self.known_genome_ids)
                raw_detail = _safe_str_value(unit_exc)
                if raw_detail is not None and raw_detail.strip():
                    safe_err = _safe_scrub(
                        f"{safe_type}: {raw_detail}",
                        self.known_genome_ids,
                        fallback=safe_type,
                    )
                else:
                    safe_err = safe_type
                unit_mark_stop: BaseException | None = None
                try:
                    _write_atomic(u_fail, f"unit={safe_unit}\nerror={safe_err}\n".encode("utf-8"))
                except BaseException as exc:  # noqa: BLE001
                    unit_mark_stop = exc
                if unit_mark_stop is not None and not _is_zero_system_exit(unit_mark_stop):
                    raise unit_mark_stop
                self._write_failed_in_run_impl(
                    f"unit:{safe_unit}",
                    safe_err,
                    ignore_write_errors=False,
                )
                unit_failed = _safe_scrub(
                    f"unit {safe_unit} failed: {safe_err}",
                    self.known_genome_ids,
                    fallback=f"unit {safe_unit} failed: {safe_type}",
                )
                raise BenchError(unit_failed)

            wall = round(time.monotonic() - t0, 6)
            cpu = round(_cpu_seconds() - c0, 6)
            _append_timing_row(
                self.timing_path,
                {
                    "unit_id": unit.unit_id,
                    "tool": self.adapter.tool,
                    "mode": self.adapter.mode,
                    "status": "DONE",
                    "wall_s": wall,
                    "cpu_s": cpu,
                    "peak_rss_kb": _peak_rss_kb(),
                },
            )
            expected_result_hashes.update(unit_resolved_hashes)
            hashes_json = json.dumps(unit_result_hashes, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
            _write_atomic(
                u_done,
                (
                    f"unit={unit.unit_id}\n"
                    f"manifest_sha256={manifest_sha}\n"
                    f"payload_sha256={p_sha}\n"
                    f"result_file_hashes={hashes_json}\n"
                ).encode("utf-8"),
            )
            executed += 1

        # Verify every expected unit/caller result path exists inside out_dir and matches its recorded hash,
        # and verify every file under results/ is a regular non-symlink file inside out_dir.
        verified_hashes: dict[Path, str] = {}
        results_dir_files: set[Path] = set()
        verify_exc: Exception | None = None
        try:
            for extra_path in result_paths_to_verify or []:
                candidate = Path(extra_path)
                resolved: Path | None = None
                try:
                    resolved = candidate.resolve()
                except (OSError, RuntimeError):
                    resolved = None
                if resolved is None:
                    raise BenchError("refused: result_paths_to_verify contains unresolvable path")
                require(
                    _is_path_inside_dir(candidate, resolved, out_root, self._raw_out_dir),
                    "refused: result_paths_to_verify path lies outside output directory",
                )
                require(
                    not _has_symlink_to_target(candidate, out_root, self._raw_out_dir),
                    "refused: result_paths_to_verify path is a symlink",
                )
                require(
                    candidate.is_file(),
                    "refused: result_paths_to_verify path is missing or not a regular file",
                )
                digest = sha256_file(resolved)
                if resolved in expected_result_hashes:
                    require(
                        expected_result_hashes[resolved] == digest,
                        "refused: result_paths_to_verify file SHA-256 differs from unit checkpoint hash",
                    )
                else:
                    expected_result_hashes[resolved] = digest

            for rp, expected_sha in sorted(expected_result_hashes.items()):
                require(
                    _is_path_inside_dir(rp, rp.resolve(), out_root, self._raw_out_dir),
                    "refused: expected result path lies outside output directory",
                )
                require(
                    not _has_symlink_to_target(rp, out_root, self._raw_out_dir),
                    "refused: expected result path is a symlink",
                )
                require(
                    rp.is_file(),
                    "refused: expected result file is missing or not a regular file",
                )
                actual_sha = sha256_file(rp)
                require(
                    actual_sha == expected_sha,
                    "refused: expected result file SHA-256 differs from recorded checkpoint hash",
                )
                verified_hashes[rp] = actual_sha

            if self.results_dir.is_symlink():
                raise BenchError("refused: results directory is a symlink")
            for p in sorted(self.results_dir.rglob("*")):
                if p.is_symlink():
                    raise BenchError("refused: symlink found inside results directory")
                if p.is_dir():
                    continue
                require(
                    p.is_file(),
                    "refused: non-regular file found inside results directory",
                )
                rp = p.resolve()
                require(
                    _is_path_inside_dir(p, rp, out_root, self._raw_out_dir),
                    "refused: results directory entry resolves outside output directory",
                )
                results_dir_files.add(rp)
        except Exception as exc:  # noqa: BLE001
            verify_exc = exc
        if verify_exc is not None:
            verify_failed = self._write_failed_in_run_impl(
                "result_verify",
                _safe_exception_detail(verify_exc, self.known_genome_ids),
                ignore_write_errors=False,
            )
            raise BenchError(verify_failed)

        # Mandatory universal zero-ID hygiene scan over run-manifest.json AND EVERY verified/results file
        all_unit_files = sorted(set(verified_hashes.keys()) | results_dir_files)
        explicit_result_set = set(verified_hashes.keys())
        manifest_hygiene_exc: Exception | None = None
        try:
            _scan_text_and_json_parts(
                self.manifest_path.read_text(encoding="utf-8"),
                self.known_genome_ids,
                "run-manifest.json",
            )
        except Exception as exc:  # noqa: BLE001
            manifest_hygiene_exc = exc
        if manifest_hygiene_exc is not None:
            manifest_hygiene_failed = self._write_failed_in_run_impl(
                "hygiene:run-manifest.json",
                _safe_exception_detail(manifest_hygiene_exc, self.known_genome_ids),
                ignore_write_errors=False,
            )
            raise BenchError(manifest_hygiene_failed)

        for rp in all_unit_files:
            safe_name = scrub_genome_ids(rp.name, self.known_genome_ids)
            unit_hygiene_exc: Exception | None = None
            try:
                rel_for_scan = rp.relative_to(out_root).as_posix()
                safe_rel = scrub_genome_ids(rel_for_scan, self.known_genome_ids)
                scan_text_zero_id(
                    rel_for_scan,
                    known_genome_ids=self.known_genome_ids,
                    label=f"result_path:{safe_rel}",
                )
                is_result_json = rp in explicit_result_set
                if not is_result_json and rp.suffix.lower() == ".json":
                    too_deep = False
                    too_long = False
                    try:
                        parsed = json.loads(rp.read_text(encoding="utf-8"))
                        if isinstance(parsed, dict) and parsed.get("format") == RESULT_FORMAT:
                            is_result_json = True
                    except (json.JSONDecodeError, UnicodeDecodeError):
                        is_result_json = False
                    except RecursionError:
                        too_deep = True
                    except ValueError:
                        too_long = True
                    require(not too_deep, f"{safe_name} hygiene violation: its JSON nests too deep to read")
                    require(not too_long, f"{safe_name} hygiene violation: its JSON holds a number too long to read")
                if is_result_json:
                    check_zero_id_hygiene(rp, known_genome_ids=self.known_genome_ids)
                else:
                    _scan_text_and_json_parts(
                        rp.read_text(encoding="utf-8", errors="replace"),
                        self.known_genome_ids,
                        safe_name,
                    )
            except Exception as exc:  # noqa: BLE001
                unit_hygiene_exc = exc
            if unit_hygiene_exc is not None:
                unit_hygiene_failed = self._write_failed_in_run_impl(
                    f"hygiene:{safe_name}",
                    _safe_exception_detail(unit_hygiene_exc, self.known_genome_ids),
                    ignore_write_errors=False,
                )
                raise BenchError(unit_hygiene_failed)

        # Write run-level DONE sentinel with SHA-256 sums of manifest + all verified result files
        sum_lines = [f"{manifest_sha}  run-manifest.json"]
        done_exc: Exception | None = None
        try:
            for rp in all_unit_files:
                require(
                    not rp.is_symlink() and rp.is_file(),
                    "refused: verified result file missing before writing DONE",
                )
                digest = sha256_file(rp)
                if rp in verified_hashes:
                    require(
                        digest == verified_hashes[rp],
                        "refused: verified result file changed before writing DONE",
                    )
                rel = rp.relative_to(out_root).as_posix()
                sum_lines.append(f"{digest}  {rel}")
        except Exception as exc:  # noqa: BLE001
            done_exc = exc
        if done_exc is not None:
            done_failed = self._write_failed_in_run_impl(
                "done_verify",
                _safe_exception_detail(done_exc, self.known_genome_ids),
                ignore_write_errors=False,
            )
            raise BenchError(done_failed)
        _write_atomic(self.done_path, ("\n".join(sum_lines) + "\n").encode("utf-8"))

        return {
            "status": "DONE",
            "tool": self.adapter.tool,
            "manifest_sha256": manifest_sha,
            "units_total": len(sorted_units),
            "units_executed": executed,
            "units_skipped": skipped,
            "results_verified": len(all_unit_files),
            "done_path": self.done_path.relative_to(out_root).as_posix(),
            "timing_path": self.timing_path.relative_to(out_root).as_posix(),
        }


class _RedactedArgumentParser(argparse.ArgumentParser):
    """ArgumentParser that prints one fixed error line repeating no argument value."""

    def error(self, message: str) -> NoReturn:
        self.exit(2, f"{self.prog}: refused: invalid command-line arguments\n")


def build_arg_parser() -> argparse.ArgumentParser:
    ap = _RedactedArgumentParser(
        prog="run_lambda.py",
        description="Track A Lambda benchmark runner (preflight/manifest CLI; release dates come strictly from manifest pins).",
    )
    ap.add_argument("--tool", required=True, choices=ALL_TOOLS)
    ap.add_argument("--out", required=True, help="Output directory outside the repository root for run-manifest.json, checkpoints, results, logs.")
    ap.add_argument("--split-scheme", required=True, help="Split scheme (lineage, random, study-whole, time, external:<name>).")
    ap.add_argument("--time-provenance", required=True, help="Provenance label (retrospective_modern_db, retrospective_same_db, external_retrospective, pins_before_cutoff).")
    ap.add_argument("--fold-cutoff-date", default=None)
    ap.add_argument("--training-labels-max-date", default=None)
    ap.add_argument("--bvbrc-time-split", action="store_true")
    ap.add_argument("--selection-role", default=SELECTION_ROLE_INTERNAL_CV, help="Dataset selection role (internal_cv or evaluation_only).")
    ap.add_argument("--known-ids", default=None, help="Mandatory path to known genome IDs list (plain text one-per-line or species JSON).")
    ap.add_argument("--offline", action="store_true", help="Enforce offline execution and local DB verification.")
    ap.add_argument("--db-path", default=None)
    ap.add_argument("--expected-db-sha256", default=None)
    ap.add_argument("--env-lock", default=None)
    ap.add_argument("--dry-run", action="store_true", help="Validate adapter, known-IDs, offline DB pin, and write run-manifest.json without running units.")
    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_arg_parser()
    args = ap.parse_args(argv)

    known_ids: set[str] | None = None
    caught: BaseException | None = None
    try:
        require(
            args.known_ids is not None,
            "--known-ids is required for zero-ID hygiene verification",
        )
        known_ids = load_known_ids_file(args.known_ids)
        require(
            args.selection_role in VALID_SELECTION_ROLES,
            f"unknown selection_role {args.selection_role!r}; expected one of {sorted(VALID_SELECTION_ROLES)}",
        )
        adapter = load_adapter(args.tool, adapters_dir=ADAPTERS_DIR)
        prov = {
            "label": args.time_provenance,
            "fold_cutoff_date": args.fold_cutoff_date,
            "training_labels_max_date": args.training_labels_max_date,
            "is_bvbrc_insertion_time_split": args.bvbrc_time_split,
        }
        runner = LambdaRunner(
            adapter,
            args.out,
            split_scheme=args.split_scheme,
            time_provenance=prov,
            selection_role=args.selection_role,
            offline=args.offline,
            db_path=args.db_path,
            expected_db_sha256=args.expected_db_sha256,
            env_lock_path=args.env_lock,
            known_genome_ids=known_ids,
        )
        if args.dry_run:
            summary = runner.run([], executor=lambda u, env, rdir: None)
            print(json.dumps(summary, sort_keys=True))
            return 0
        print("run_lambda.py: pass --dry-run for preflight or invoke LambdaRunner from a task driver", file=sys.stderr)
        return 2
    except BaseException as exc:  # noqa: BLE001
        caught = exc

    if caught is None:
        return 1
    _, raw_exit_code, line = _format_caught_exception(caught, known_ids, for_cli=True)
    exit_code = 1 if raw_exit_code is None else raw_exit_code
    print_stop: BaseException | None = None
    try:
        print(line, file=sys.stderr)
    except BaseException as exc:  # noqa: BLE001
        print_stop = exc
    if print_stop is not None:
        if issubclass(type(print_stop), KeyboardInterrupt):
            return 130
        return exit_code
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
