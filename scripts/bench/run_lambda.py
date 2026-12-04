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
  scrubs known genome IDs across all tested token shapes and contexts from
  `FAILED` sentinels, and scans every file written under `results/` (both
  content and relative path) with the zero-ID hygiene gate before writing
  final `DONE`.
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
from typing import Any, Callable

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
    require(p.is_file(), f"known-IDs file not found: {p}")
    raw = p.read_text(encoding="utf-8")
    stripped = raw.strip()
    require(bool(stripped), f"known-IDs file is empty: {p}")
    ids: set[str] = set()
    if stripped.startswith("{") or stripped.startswith("["):
        try:
            doc = json.loads(stripped)
        except json.JSONDecodeError as exc:
            raise BenchError(f"known-IDs file {p}: invalid JSON: {exc}") from exc
        if isinstance(doc, dict) and isinstance(doc.get("genomes"), list):
            for entry in doc["genomes"]:
                if isinstance(entry, dict) and isinstance(entry.get("id"), str) and entry["id"].strip():
                    ids.add(entry["id"].strip())
        elif isinstance(doc, list):
            for item in doc:
                if isinstance(item, str) and item.strip():
                    ids.add(item.strip())
        else:
            raise BenchError(f"known-IDs JSON {p} must hold 'genomes' list or list of ID strings")
    else:
        for line in raw.splitlines():
            tok = line.strip()
            if tok and not tok.startswith("#"):
                ids.add(tok)
    require(len(ids) > 0, f"known-IDs file {p} lists zero genome IDs")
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


@dataclass(frozen=True)
class WorkUnit:
    unit_id: str
    payload: Any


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

    def _write_failed(self, step: str, detail: str) -> None:
        self._remove_done_if_present()
        safe_step = scrub_genome_ids(step, self.known_genome_ids)
        safe = scrub_genome_ids(detail, self.known_genome_ids)
        body = f"step={safe_step}\nerror={safe}\n"
        _write_atomic(self.failed_path, body.encode("utf-8"))

    def run(
        self,
        units: list[WorkUnit],
        executor: Callable[[WorkUnit, dict[str, str], Path], Path | None],
        *,
        result_paths_to_verify: list[Path] | None = None,
    ) -> dict[str, Any]:
        """Execute all work units with checkpointing, resume, timing, and zero-ID gate.

        `executor(unit, env, results_dir)` runs one unit and optionally returns a
        result JSON path. Every file written under `results_dir` (and any returned
        path) is scanned by the universal zero-ID hygiene gate before writing `DONE`.
        """
        refuse_repo_path(self.out_dir, "LambdaRunner output directory (checkpoints, logs/timing.tsv, results)")
        # Remove any pre-existing DONE sentinel immediately on start/rerun/refused resume.
        self._remove_done_if_present()

        sorted_units = sorted(units, key=lambda u: u.unit_id)
        require(len({u.unit_id for u in sorted_units}) == len(sorted_units), "duplicate unit_id")
        for u in sorted_units:
            require(
                bool(re.fullmatch(r"[A-Za-z0-9._-]+", u.unit_id)) and ".." not in u.unit_id,
                f"invalid unit_id for checkpoint filename: {u.unit_id!r}",
            )

        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.checkpoints_dir.mkdir(parents=True, exist_ok=True)
        self.results_dir.mkdir(parents=True, exist_ok=True)
        self.logs_dir.mkdir(parents=True, exist_ok=True)

        # Preflight: require known genome IDs, DB SHA-256 pin, valid role, provenance, and payload hashes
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
            self._write_failed("preflight", str(exc))
            raise

        manifest_bytes = canonical_json_bytes(manifest)
        manifest_sha = sha256_bytes(manifest_bytes)
        if self.manifest_path.exists():
            prev_bytes = self.manifest_path.read_bytes()
            if prev_bytes != manifest_bytes:
                msg = "refused: existing run-manifest.json differs; cannot resume with changed config, pins, or unit payloads"
                self._write_failed("manifest_resume_check", msg)
                raise BenchError(msg)
        else:
            _write_atomic(self.manifest_path, manifest_bytes)

        # Clear stale run-level FAILED sentinel before executing
        if self.failed_path.exists():
            self.failed_path.unlink()

        executed = 0
        skipped = 0
        produced_results: list[Path] = list(result_paths_to_verify or [])

        for unit in sorted_units:
            u_done = self._unit_done(unit.unit_id)
            u_fail = self._unit_failed(unit.unit_id)
            p_sha = payload_hashes[unit.unit_id]
            if u_done.is_file():
                sentinel_lines = set(u_done.read_text(encoding="utf-8").splitlines())
                if f"manifest_sha256={manifest_sha}" in sentinel_lines and f"payload_sha256={p_sha}" in sentinel_lines:
                    skipped += 1
                    for line in sentinel_lines:
                        if line.startswith("result_rel="):
                            rel = line.split("=", 1)[1].strip()
                            if rel:
                                produced_results.append(self.out_dir / rel)
                    continue

            if u_fail.exists():
                u_fail.unlink()

            t0 = time.monotonic()
            c0 = _cpu_seconds()
            try:
                res_path = executor(unit, dict(self.env), self.results_dir)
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
                raise BenchError(f"unit {safe_unit} failed: {safe_err}") from exc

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
            rel_line = ""
            if res_path is not None:
                rp = Path(res_path).resolve()
                produced_results.append(rp)
                try:
                    rel_line = f"result_rel={rp.relative_to(self.out_dir.resolve()).as_posix()}\n"
                except ValueError:
                    rel_line = ""
            _write_atomic(
                u_done,
                f"unit={unit.unit_id}\nmanifest_sha256={manifest_sha}\npayload_sha256={p_sha}\n{rel_line}".encode("utf-8"),
            )
            executed += 1

        # Mandatory universal zero-ID hygiene scan over run-manifest.json AND EVERY file written under results/
        all_unit_files = sorted(
            {Path(p).resolve() for p in produced_results if Path(p).is_file()}
            | {p.resolve() for p in self.results_dir.rglob("*") if p.is_file()}
        )
        explicit_result_set = {Path(p).resolve() for p in produced_results if Path(p).is_file()}
        try:
            scan_text_zero_id(
                self.manifest_path.read_text(encoding="utf-8"),
                known_genome_ids=self.known_genome_ids,
                label="run-manifest.json",
            )
        except Exception as exc:  # noqa: BLE001
            self._write_failed("hygiene:run-manifest.json", str(exc))
            raise

        for rp in all_unit_files:
            safe_name = scrub_genome_ids(rp.name, self.known_genome_ids)
            try:
                try:
                    rel_for_scan = rp.relative_to(self.out_dir.resolve()).as_posix()
                except ValueError:
                    rel_for_scan = rp.name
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
                self._write_failed(f"hygiene:{safe_name}", str(exc))
                raise

        # Write run-level DONE sentinel with SHA-256 sums of manifest + all verified result files
        sum_lines = [f"{manifest_sha}  run-manifest.json"]
        for rp in all_unit_files:
            try:
                rel = rp.relative_to(self.out_dir.resolve()).as_posix()
            except ValueError:
                rel = rp.name
            sum_lines.append(f"{sha256_file(rp)}  {rel}")
        _write_atomic(self.done_path, ("\n".join(sum_lines) + "\n").encode("utf-8"))

        return {
            "status": "DONE",
            "tool": self.adapter.tool,
            "manifest_sha256": manifest_sha,
            "units_total": len(sorted_units),
            "units_executed": executed,
            "units_skipped": skipped,
            "results_verified": len(all_unit_files),
            "done_path": str(self.done_path),
            "timing_path": str(self.timing_path),
        }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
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
    args = ap.parse_args(argv)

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
    except BenchError as exc:
        print(f"run_lambda.py: refused: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
