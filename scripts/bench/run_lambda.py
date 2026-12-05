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
from typing import Any, Callable, NoReturn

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


def scrub_genome_ids(text: str, known_genome_ids: set[str] | None = None) -> str:
    """Scrub known genome IDs across all tested token shapes and delimited contexts from failure logs/sentinels."""
    if not known_genome_ids:
        return text
    spans = find_known_id_spans(text, known_genome_ids)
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


def load_known_ids_file(path: Path | str) -> set[str]:
    """Load a non-empty set of known genome IDs from a plain-text list or species JSON."""
    p = Path(path)
    read_err: str | None = None
    is_regular = False
    raw = ""
    try:
        is_regular = p.is_file()
        if is_regular:
            raw = p.read_text(encoding="utf-8")
    except OSError as exc:
        detail = exc.strerror or "os error"
        read_err = f"known-IDs file cannot be read ({type(exc).__name__}: {detail})"
    except UnicodeDecodeError as exc:
        read_err = f"known-IDs file is not valid UTF-8 ({type(exc).__name__}: {exc.reason})"
    if read_err is not None:
        raise BenchError(read_err)
    require(is_regular, "known-IDs file not found")
    stripped = raw.strip()
    require(bool(stripped), "known-IDs file is empty")
    ids: set[str] = set()
    if stripped.startswith("{") or stripped.startswith("["):
        json_err: str | None = None
        try:
            doc = json.loads(stripped)
        except json.JSONDecodeError as exc:
            json_err = f"known-IDs file contains invalid JSON: {exc}"
        if json_err is not None:
            raise BenchError(json_err)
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


def hash_path_deterministic(path: Path | str) -> str:
    """Compute a deterministic SHA-256 over a file or directory tree (sorted relative paths)."""
    p = Path(path)
    require(p.exists(), f"path to hash does not exist: {p}")
    if p.is_file():
        return sha256_file(p)
    require(p.is_dir(), f"expected file or directory: {p}")
    h = hashlib.sha256()
    files = sorted(f for f in p.rglob("*") if f.is_file())
    require(len(files) > 0, f"database/asset directory is empty: {p}")
    for f in files:
        rel = f.relative_to(p).as_posix().encode("utf-8")
        digest = sha256_file(f).encode("ascii")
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
    if isinstance(obj, Path):
        return {"__path__": str(obj)}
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
    """Compute a deterministic SHA-256 digest of a WorkUnit payload."""
    return sha256_bytes(canonical_json_bytes(_canonical_payload_repr(payload)))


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
        actual = hash_path_deterministic(db_path)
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
        actual = hash_path_deterministic(db_path)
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
    env_lock_sha = sha256_file(Path(env_lock_path)) if env_lock_path is not None else None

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
        read_failed: str | None = None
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
            safe_unit = scrub_genome_ids(unit_id, known_genome_ids)
            detail = f"{type(exc).__name__}: {exc.strerror}" if exc.strerror else type(exc).__name__
            read_failed = scrub_genome_ids(
                f"refused: resume cannot read recorded result file for unit {safe_unit} ({detail})",
                known_genome_ids,
            )
        if read_failed is not None:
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


def _format_scrubbed_base_exit(
    exc: BaseException,
    known_genome_ids: set[str] | None,
) -> tuple[str, int | None, str]:
    if isinstance(exc, SystemExit):
        if isinstance(exc.code, int) and not isinstance(exc.code, bool):
            code = int(exc.code)
            raw = f"runner exited (SystemExit): code {code}"
            return "SystemExit", code, scrub_genome_ids(raw, known_genome_ids)
        if exc.code is None:
            return "SystemExit", 0, scrub_genome_ids("runner exited (SystemExit): code 0", known_genome_ids)
        raw = f"runner exited (SystemExit): {exc.code}"
        return "SystemExit", None, scrub_genome_ids(raw, known_genome_ids)
    kind = "KeyboardInterrupt" if isinstance(exc, KeyboardInterrupt) else "GeneratorExit"
    detail = str(exc)
    raw = f"runner stopped ({kind}): {detail}" if detail else f"runner stopped ({kind})"
    return kind, None, scrub_genome_ids(raw, known_genome_ids)


def _format_scrubbed_error(
    exc: Exception,
    known_genome_ids: set[str] | None,
) -> str:
    if isinstance(exc, OSError):
        detail = exc.strerror or "os error"
        raw = f"runner I/O failed ({type(exc).__name__}): {detail}"
    else:
        raw = f"runner failed ({type(exc).__name__}): {exc}"
    return scrub_genome_ids(raw, known_genome_ids)


def _format_scrubbed_stop(
    exc: BaseException,
    known_genome_ids: set[str] | None,
) -> str:
    stop_name = type(exc).__name__
    detail = str(exc)
    raw = f"runner stopped ({stop_name}): {detail}" if detail else f"runner stopped ({stop_name})"
    return scrub_genome_ids(raw, known_genome_ids)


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

    def _write_failed_after_handler(self, step: str, safe_msg: str) -> str:
        base_exit_kind: str | None = None
        base_exit_code: int | None = None
        base_exit_msg: str | None = None
        other_stop_msg: str | None = None
        try:
            if self.out_dir.is_dir():
                safe_msg = self._write_failed(step, safe_msg)
        except (KeyboardInterrupt, SystemExit, GeneratorExit) as exc:
            base_exit_kind, base_exit_code, base_exit_msg = _format_scrubbed_base_exit(
                exc,
                self.known_genome_ids,
            )
        except Exception:  # noqa: BLE001
            pass
        except BaseException as exc:  # noqa: BLE001
            other_stop_msg = _format_scrubbed_stop(exc, self.known_genome_ids)
        if base_exit_kind == "KeyboardInterrupt":
            raise KeyboardInterrupt(base_exit_msg)
        if base_exit_kind == "SystemExit":
            if base_exit_code is not None:
                raise SystemExit(base_exit_code)
            raise SystemExit(base_exit_msg)
        if base_exit_kind == "GeneratorExit":
            raise GeneratorExit(base_exit_msg)
        if other_stop_msg is not None:
            raise BenchError(other_stop_msg)
        return safe_msg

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
        bench_msg: str | None = None
        unexpected_msg: str | None = None
        base_exit_kind: str | None = None
        base_exit_code: int | None = None
        base_exit_msg: str | None = None
        other_stop_msg: str | None = None
        try:
            return self._run_impl(
                units,
                executor,
                result_paths_to_verify=result_paths_to_verify,
            )
        except BenchError as exc:
            bench_msg = scrub_genome_ids(str(exc), self.known_genome_ids)
        except (KeyboardInterrupt, SystemExit, GeneratorExit) as exc:
            base_exit_kind, base_exit_code, base_exit_msg = _format_scrubbed_base_exit(
                exc,
                self.known_genome_ids,
            )
        except Exception as exc:  # noqa: BLE001
            unexpected_msg = _format_scrubbed_error(exc, self.known_genome_ids)
        except BaseException as exc:  # noqa: BLE001
            other_stop_msg = _format_scrubbed_stop(exc, self.known_genome_ids)

        if bench_msg is not None:
            raise BenchError(bench_msg)
        if base_exit_kind is not None:
            base_exit_msg = self._write_failed_after_handler(
                "run_interrupted",
                base_exit_msg or f"runner stopped ({base_exit_kind})",
            )
            if base_exit_kind == "KeyboardInterrupt":
                raise KeyboardInterrupt(base_exit_msg)
            if base_exit_kind == "SystemExit":
                if base_exit_code is not None:
                    raise SystemExit(base_exit_code)
                raise SystemExit(base_exit_msg)
            if base_exit_kind == "GeneratorExit":
                raise GeneratorExit(base_exit_msg)
        if unexpected_msg is not None:
            unexpected_msg = self._write_failed_after_handler("run_error", unexpected_msg)
            raise BenchError(unexpected_msg)
        if other_stop_msg is not None:
            other_stop_msg = self._write_failed_after_handler("run_stopped", other_stop_msg)
            raise BenchError(other_stop_msg)
        raise BenchError("runner exited without result")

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
        done_rm_failed: str | None = None
        try:
            self._remove_done_if_present()
        except OSError as exc:
            detail = f"{type(exc).__name__}: {exc.strerror}" if exc.strerror else type(exc).__name__
            done_rm_failed = scrub_genome_ids(
                f"refused: cannot clear existing DONE sentinel ({detail})",
                self.known_genome_ids,
            )
        if done_rm_failed is not None:
            raise BenchError(done_rm_failed)

        for idx, u in enumerate(units):
            if (
                not isinstance(u.unit_id, str)
                or not re.fullmatch(r"[A-Za-z0-9._-]+", u.unit_id)
                or ".." in u.unit_id
            ):
                msg = scrub_genome_ids(
                    f"invalid unit_id for checkpoint filename: unit at index {idx}",
                    self.known_genome_ids,
                )
                if self.out_dir.is_dir():
                    try:
                        msg = self._write_failed("unit_validate", msg)
                    except OSError:
                        pass
                raise BenchError(msg)

        sorted_units = sorted(units, key=lambda u: u.unit_id)
        if len({u.unit_id for u in sorted_units}) != len(sorted_units):
            msg = "duplicate unit_id"
            if self.out_dir.is_dir():
                try:
                    msg = self._write_failed("unit_validate", msg)
                except OSError:
                    pass
            raise BenchError(msg)

        mkdir_failed: str | None = None
        try:
            self.out_dir.mkdir(parents=True, exist_ok=True)
            self.checkpoints_dir.mkdir(parents=True, exist_ok=True)
            self.results_dir.mkdir(parents=True, exist_ok=True)
            self.logs_dir.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            detail = f"{type(exc).__name__}: {exc.strerror}" if exc.strerror else type(exc).__name__
            mkdir_failed = scrub_genome_ids(
                f"refused: cannot create output directory ({detail})",
                self.known_genome_ids,
            )
            if self.out_dir.is_dir():
                try:
                    mkdir_failed = self._write_failed("output_dir_mkdir", mkdir_failed)
                except OSError:
                    pass
        if mkdir_failed is not None:
            raise BenchError(mkdir_failed)

        # Preflight: require known genome IDs, DB SHA-256 pin, valid role, provenance, and payload hashes
        preflight_failed: str | None = None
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
            preflight_failed = self._write_failed("preflight", str(exc))
        if preflight_failed is not None:
            raise BenchError(preflight_failed)

        manifest_bytes = canonical_json_bytes(manifest)
        manifest_sha = sha256_bytes(manifest_bytes)
        manifest_resume_failed: str | None = None
        if self.manifest_path.exists():
            try:
                prev_bytes = self.manifest_path.read_bytes()
            except OSError as exc:
                manifest_resume_failed = self._write_failed("manifest_resume_check", str(exc))
            else:
                if prev_bytes != manifest_bytes:
                    msg = "refused: existing run-manifest.json differs; cannot resume with changed config, pins, or unit payloads"
                    manifest_resume_failed = self._write_failed("manifest_resume_check", msg)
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
            resume_failed: str | None = None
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
                safe_unit = scrub_genome_ids(unit.unit_id, self.known_genome_ids)
                resume_failed = self._write_failed(f"resume_verify:{safe_unit}", str(exc))
            if resume_failed is not None:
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
            unit_failed: str | None = None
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
                wall = round(time.monotonic() - t0, 6)
                cpu = round(_cpu_seconds() - c0, 6)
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
                safe_unit = scrub_genome_ids(unit.unit_id, self.known_genome_ids)
                safe_err = scrub_genome_ids(f"{type(exc).__name__}: {exc}", self.known_genome_ids)
                _write_atomic(u_fail, f"unit={safe_unit}\nerror={safe_err}\n".encode("utf-8"))
                self._write_failed(f"unit:{safe_unit}", safe_err)
                unit_failed = scrub_genome_ids(f"unit {safe_unit} failed: {safe_err}", self.known_genome_ids)
            if unit_failed is not None:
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
        verify_failed: str | None = None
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
            verify_failed = self._write_failed("result_verify", str(exc))
        if verify_failed is not None:
            raise BenchError(verify_failed)

        # Mandatory universal zero-ID hygiene scan over run-manifest.json AND EVERY verified/results file
        all_unit_files = sorted(set(verified_hashes.keys()) | results_dir_files)
        explicit_result_set = set(verified_hashes.keys())
        manifest_hygiene_failed: str | None = None
        try:
            scan_text_zero_id(
                self.manifest_path.read_text(encoding="utf-8"),
                known_genome_ids=self.known_genome_ids,
                label="run-manifest.json",
            )
        except Exception as exc:  # noqa: BLE001
            manifest_hygiene_failed = self._write_failed("hygiene:run-manifest.json", str(exc))
        if manifest_hygiene_failed is not None:
            raise BenchError(manifest_hygiene_failed)

        for rp in all_unit_files:
            safe_name = scrub_genome_ids(rp.name, self.known_genome_ids)
            unit_hygiene_failed: str | None = None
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
                    try:
                        parsed = json.loads(rp.read_text(encoding="utf-8"))
                        if isinstance(parsed, dict) and parsed.get("format") == RESULT_FORMAT:
                            is_result_json = True
                    except (json.JSONDecodeError, UnicodeDecodeError):
                        is_result_json = False
                if is_result_json:
                    check_zero_id_hygiene(rp, known_genome_ids=self.known_genome_ids)
                else:
                    scan_text_zero_id(
                        rp.read_text(encoding="utf-8", errors="replace"),
                        known_genome_ids=self.known_genome_ids,
                        label=safe_name,
                    )
            except Exception as exc:  # noqa: BLE001
                unit_hygiene_failed = self._write_failed(f"hygiene:{safe_name}", str(exc))
            if unit_hygiene_failed is not None:
                raise BenchError(unit_hygiene_failed)

        # Write run-level DONE sentinel with SHA-256 sums of manifest + all verified result files
        sum_lines = [f"{manifest_sha}  run-manifest.json"]
        done_failed: str | None = None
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
            done_failed = self._write_failed("done_verify", str(exc))
        if done_failed is not None:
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
        exit_code = 1
        if isinstance(exc, BenchError):
            raw_msg = str(exc)
        elif isinstance(exc, KeyboardInterrupt):
            detail = str(exc)
            raw_msg = f"KeyboardInterrupt: {detail}" if detail else "KeyboardInterrupt"
            exit_code = 130
        elif isinstance(exc, SystemExit):
            if isinstance(exc.code, int) and not isinstance(exc.code, bool):
                raw_code = int(exc.code)
                exit_code = raw_code if 0 <= raw_code <= 255 else 1
                raw_msg = f"SystemExit: code {raw_code}"
            elif exc.code is None:
                exit_code = 0
                raw_msg = "SystemExit: code 0"
            else:
                exit_code = 1
                raw_msg = f"SystemExit: {exc.code}"
        elif isinstance(exc, GeneratorExit):
            detail = str(exc)
            raw_msg = f"GeneratorExit: {detail}" if detail else "GeneratorExit"
            exit_code = 1
        elif isinstance(exc, OSError):
            detail = exc.strerror or "os error"
            raw_msg = f"{type(exc).__name__}: {detail}"
        else:
            detail = str(exc)
            raw_msg = f"{type(exc).__name__}: {detail}" if detail else type(exc).__name__
        safe_msg = scrub_genome_ids(raw_msg, known_ids)
        one_line = re.sub(r"[\r\n]+", " ", safe_msg).strip() or type(exc).__name__
        while one_line.lower().startswith("refused:"):
            one_line = one_line[len("refused:"):].lstrip()
        if one_line:
            print(f"run_lambda.py: refused: {one_line}", file=sys.stderr)
        else:
            print("run_lambda.py: refused", file=sys.stderr)
        return exit_code


if __name__ == "__main__":
    sys.exit(main())
