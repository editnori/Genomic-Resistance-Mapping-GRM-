"""SYNTHETIC unit tests for Lambda execution runner (`scripts/bench/run_lambda.py`).

All synthetic databases, genome IDs, payloads, and outputs built here are
purely synthetic (seeded non-database token shapes; runtime dot-ID probe).
Covers:
- Pinned run-manifest.json (DB/env/adapter/unit-payload SHA-256s)
- Mandatory DB SHA-256 verification on EVERY pretrained route & trainable asset pin
- --offline mode guard & repo-root output path refusal
- Atomic DONE/FAILED sentinel checkpointing, immediate DONE removal on rerun/refusal,
  idempotent resume, config/pin/payload-drift refusal, stale FAILED cleanup
- Separate logs/timing.tsv
- Mandatory --known-ids at CLI, universal ID scrubbing in FAILED, and universal
  zero-ID hygiene scan over run-manifest.json and every file under results/
- Verbatim execution of the docs/benchmark-harness.md preflight command from repo root
"""

from __future__ import annotations

import ast
import asyncio
import contextlib
import csv
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import traceback
import unittest
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from unittest import mock

from scripts.bench.pretrained import GenomeTask, ProjectedEndpoint
from scripts.bench.protocol import (
    BenchError,
    SELECTION_ROLE_EVAL_ONLY,
    SELECTION_ROLE_INTERNAL_CV,
    TIER_SUPPORTED_PRIMARY,
    TIME_PROVENANCE_EXTERNAL_RETRO,
    TIME_PROVENANCE_RETRO_MODERN_DB,
    TIME_PROVENANCE_RETRO_SAME_DB,
    canonical_json_bytes,
    load_adapter,
    sha256_bytes,
    sha256_file,
)
from scripts.bench.run_lambda import (
    LINK_CHAIN_CAP,
    LambdaRunner,
    WorkUnit,
    _append_timing_row,
    _canonical_payload_repr,
    _decoded_json_parts,
    _format_caught_exception_once,
    _format_fallback_outcome,
    _is_zero_system_exit,
    _respellings,
    _safe_str_value,
    _safe_type_name,
    _verify_resume_mark,
    _write_atomic,
    build_offline_env,
    hash_path_deterministic,
    hash_unit_payload,
    load_known_ids_file,
    main as _runner_main,
    scrub_genome_ids,
)
from scripts.bench.score import check_zero_id_hygiene, score_pretrained_cohort, write_result_atomic
from scripts.bench.vocab import REPO_ROOT
from tests.bench.common import (
    runtime_dot_id,
    synthetic_determinants,
    synthetic_genome_ids,
)


def lambda_main(argv: list[str] | None = None) -> int:
    """The runner's main(), where a KeyboardInterrupt that escapes it fails the calling test.

    unittest lets a KeyboardInterrupt end the whole suite with exit 130, which would hide every later result. A
    test that expects main() to raise one calls `_runner_main` itself.
    """
    try:
        return _runner_main(argv)
    except KeyboardInterrupt:
        pass
    raise AssertionError("main() let a KeyboardInterrupt escape")


def _clean_result_doc(adapter, known_ids: set[str], *, flip_first_call: bool = False):
    gids = sorted(known_ids)
    n = len(gids)
    truth = tuple(i < n // 2 for i in range(n))
    calls_list = ["R" if y else "S" for y in truth]
    if flip_first_call and calls_list:
        calls_list[0] = "S" if calls_list[0] == "R" else "R"
    calls = tuple(calls_list)
    ep = ProjectedEndpoint(
        dataset="mycobacterium_tuberculosis__rifampin",
        species_slug="mycobacterium_tuberculosis",
        canonical_drug="rifampin",
        split_scheme="lineage",
        selection_role="internal_cv",
        support_tier=TIER_SUPPORTED_PRIMARY,
        unsupported_reason="-",
        reading=adapter.primary_reading,
        genome_ids=tuple(gids),
        truth=truth,
        lineages=tuple(i % 10 for i in range(n)),
        calls=calls,
        fold_of=tuple(0 for _ in range(n)),
        tool=adapter.tool,
    )
    return score_pretrained_cohort(
        adapter,
        [ep],
        split_scheme="lineage",
        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
        known_genome_ids=known_ids,
    )


def _extract_docs_preflight_block() -> str:
    text = (REPO_ROOT / "docs" / "benchmark-harness.md").read_text(encoding="utf-8")
    blocks = re.findall(r"```sh\n(.*?)```", text, flags=re.DOTALL)
    preflight = [b for b in blocks if "scripts.bench.run_lambda" in b or "run_lambda.py" in b]
    assert len(preflight) == 1, f"expected 1 run_lambda preflight sh block, found {len(preflight)}"
    return preflight[0]


def _parse_done_sums(done_path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    for line in done_path.read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ", 1)
        entries[rel] = digest
    return entries


_REAL_SCANDIR = os.scandir


class _ScandirByName:
    """Lists a directory in name order, or its reverse, as `os.scandir` would."""

    def __init__(self, path, reverse: bool):
        with _REAL_SCANDIR(path) as listing:
            self.entries = sorted(listing, key=lambda entry: entry.name, reverse=reverse)

    def __iter__(self):
        return iter(self.entries)

    def __enter__(self):
        return iter(self.entries)

    def __exit__(self, *exc_info):
        return False


class LambdaRunnerTests(unittest.TestCase):
    def test_offline_env_strips_proxies_and_sets_offline_flags(self):
        env = build_offline_env(
            {"PATH": "/usr/bin", "HTTP_PROXY": "http://127.0.0.1:8080", "https_proxy": "http://127.0.0.1:8080"},
            offline=True,
        )
        self.assertNotIn("HTTP_PROXY", env)
        self.assertNotIn("https_proxy", env)
        self.assertEqual(env["GRM_BENCH_OFFLINE"], "1")
        self.assertEqual(env["PIP_NO_INDEX"], "1")
        self.assertEqual(env["NO_NETWORK"], "1")

    def test_db_hash_sorted_and_filename_sensitive_kills_l02_and_l03(self):
        """Kills planted faults L02 (the DB hash stays the same when `os.scandir` lists
        the directory in reverse name order, so a walk that does not sort its files
        fails here) and L03 (DB hash includes relative filenames, not just bytes)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_a = tdir / "db_a"
            db_a.mkdir()
            (db_a / "a_file.tsv").write_text("col1\tcol2\n1\t2\n", encoding="utf-8")
            (db_a / "b_file.tsv").write_text("col1\tcol2\n3\t4\n", encoding="utf-8")

            # L02: entries listed in name order and in reverse MUST yield identical SHA-256
            with mock.patch("scripts.bench.run_lambda.os.scandir", lambda path: _ScandirByName(path, False)):
                h_fwd = hash_path_deterministic(db_a)
            with mock.patch("scripts.bench.run_lambda.os.scandir", lambda path: _ScandirByName(path, True)):
                h_rev = hash_path_deterministic(db_a)
            self.assertEqual(h_fwd, h_rev)

            # L03: identical bytes under different filenames MUST yield DIFFERENT SHA-256
            db_b = tdir / "db_b"
            db_b.mkdir()
            (db_b / "alpha.tsv").write_text("same-payload\n", encoding="utf-8")
            db_c = tdir / "db_c"
            db_c.mkdir()
            (db_c / "beta.tsv").write_text("same-payload\n", encoding="utf-8")
            self.assertNotEqual(hash_path_deterministic(db_b), hash_path_deterministic(db_c))

    def test_atomic_sentinel_writer_uses_tmp_and_os_replace_kills_l08(self):
        """Kills planted fault L08: sentinels written atomically via .tmp + os.replace."""
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "DONE"
            calls: list[tuple[Path, Path]] = []
            real_replace = os.replace

            def spy_replace(src, dst):
                calls.append((Path(src), Path(dst)))
                return real_replace(src, dst)

            with mock.patch("scripts.bench.run_lambda.os.replace", side_effect=spy_replace):
                _write_atomic(target, b"ok\n")
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0][0], target.with_name("DONE.tmp"))
            self.assertEqual(calls[0][1], target)
            self.assertEqual(target.read_bytes(), b"ok\n")

    def test_checkpoint_resume_payload_hash_done_removal_and_kills_l09_l10_l11_l13_l14(self):
        """Findings 12 & 15 + kills planted faults L09, L10, L11, L13, L14."""
        adapter = load_adapter("tbprofiler")
        known_ids = set(synthetic_genome_ids(60, seed=901, prefix="syn_rl"))
        tok = synthetic_determinants(1, seed=902)[0]
        result_doc = _clean_result_doc(adapter, known_ids)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_dir = tdir / "tbdb"
            db_dir.mkdir()
            (db_dir / "catalogue.tsv").write_text(f"marker\tdrug\n{tok}\trifampicin\n", encoding="utf-8")
            (db_dir / "version.txt").write_text("pin_v1\n", encoding="utf-8")
            db_sha = hash_path_deterministic(db_dir)

            env_lock = tdir / "requirements.lock"
            env_lock.write_text("numpy==1.26.4\n", encoding="utf-8")

            out_dir = tdir / "run_out"
            units = [
                WorkUnit("u1", {"chunk": 1, "items": ["a", "b"]}),
                WorkUnit("u2", {"chunk": 2, "items": ["c", "d"]}),
                WorkUnit("u3", {"chunk": 3, "items": ["e", "f"]}),
            ]
            ran: list[str] = []

            def exec_unit(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                self.assertEqual(env["GRM_BENCH_OFFLINE"], "1")
                ran.append(unit.unit_id)
                out_res = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                return out_res

            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_dir,
                expected_db_sha256=db_sha,
                env_lock_path=env_lock,
                known_genome_ids=known_ids,
            )

            # Kills L13 (duplicate unit_id) and L14 (path-traversal unit_id)
            with self.assertRaisesRegex(BenchError, "duplicate unit_id"):
                runner.run([WorkUnit("u1", 1), WorkUnit("u1", 2)], exec_unit)
            for bad_uid in ("../escape", "dir/u1", "a\\b", "unit..bad"):
                with self.assertRaisesRegex(BenchError, "invalid unit_id"):
                    runner.run([WorkUnit(bad_uid, 1)], exec_unit)

            s1 = runner.run(units, exec_unit)
            self.assertEqual(s1["status"], "DONE")
            self.assertEqual(s1["units_executed"], 3)
            self.assertEqual(s1["units_skipped"], 0)
            self.assertEqual(ran, ["u1", "u2", "u3"])
            self.assertTrue((out_dir / "DONE").is_file())
            self.assertFalse((out_dir / "FAILED").exists())

            # Inspect run-manifest.json pins including unit payload hashes (Finding 12)
            manifest = json.loads((out_dir / "run-manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["database_sha256"], db_sha)
            self.assertIsNotNone(manifest["runtime_pins"]["env_lock_sha256"])
            self.assertTrue(manifest["offline"])
            self.assertEqual(manifest["unit_count"], 3)
            self.assertEqual(len(manifest["unit_entry_sha256s"]), 3)
            for u in units:
                sentinel_text = (out_dir / "checkpoints" / f"{u.unit_id}.DONE").read_text(encoding="utf-8")
                self.assertIn(f"payload_sha256={hash_unit_payload(u.payload)}", sentinel_text)

            # Separate logs/timing.tsv
            with (out_dir / "logs" / "timing.tsv").open(encoding="utf-8", newline="") as fh:
                trows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual([r["unit_id"] for r in trows], ["u1", "u2", "u3"])
            self.assertTrue(all(r["status"] == "DONE" for r in trows))

            # Clean idempotent resume skips all 3 units
            ran.clear()
            s2 = runner.run(units, exec_unit)
            self.assertEqual(s2["units_executed"], 0)
            self.assertEqual(s2["units_skipped"], 3)
            self.assertEqual(ran, [])
            self.assertTrue((out_dir / "DONE").is_file())

            # Finding 12 & 15: Mutate EACH of the 3 unit payloads under the same unit_ids ->
            # EVERY single one MUST refuse resume, write FAILED, and REMOVE DONE!
            for idx in range(3):
                # Re-establish DONE before testing next payload mutation
                runner.run(units, exec_unit)
                self.assertTrue((out_dir / "DONE").is_file())
                mutated = list(units)
                mutated[idx] = WorkUnit(units[idx].unit_id, {"chunk": idx + 1, "items": ["MUTATED"]})
                with self.assertRaisesRegex(BenchError, "unit payloads"):
                    runner.run(mutated, exec_unit)
                self.assertFalse((out_dir / "DONE").exists())
                self.assertTrue((out_dir / "FAILED").is_file())

            # Kills L11: successful retry after FAILED removes stale FAILED sentinel!
            self.assertTrue((out_dir / "FAILED").is_file())
            s_retry = runner.run(units, exec_unit)
            self.assertEqual(s_retry["status"], "DONE")
            self.assertFalse((out_dir / "FAILED").exists())
            self.assertTrue((out_dir / "DONE").is_file())

            # Kills L09: changed setting (offline=False or changed env_lock) MUST refuse resume & drop DONE
            runner_changed_opt = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=False,
                db_path=db_dir,
                expected_db_sha256=db_sha,
                env_lock_path=env_lock,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "run-manifest.json differs"):
                runner_changed_opt.run(units, exec_unit)
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())

            # Re-establish DONE, then simulate kill/crash (KeyboardInterrupt) during rerun (Finding 15):
            # Force u2 to re-run by deleting u2.DONE, then interrupt during u2 -> old DONE MUST BE GONE!
            runner.run(units, exec_unit)
            self.assertTrue((out_dir / "DONE").is_file())
            (out_dir / "checkpoints" / "u2.DONE").unlink()

            def interrupt_on_u2(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                raise KeyboardInterrupt("simulated kill mid-rerun")

            with self.assertRaises(KeyboardInterrupt):
                runner.run(units, interrupt_on_u2)
            self.assertFalse((out_dir / "DONE").exists())

            # Kills L10: checkpoint sentinel written under a foreign manifest_sha256 MUST NOT be skipped!
            out_foreign = tdir / "foreign_run"
            (out_foreign / "checkpoints").mkdir(parents=True)
            foreign_res = out_foreign / "results" / "u1.result.json"
            write_result_atomic(foreign_res, result_doc, known_genome_ids=known_ids)
            foreign_hashes = json.dumps(
                {"results/u1.result.json": sha256_file(foreign_res)},
                sort_keys=True,
                separators=(",", ":"),
            )
            (out_foreign / "checkpoints" / "u1.DONE").write_text(
                f"unit=u1\nmanifest_sha256={'f' * 64}\npayload_sha256={hash_unit_payload('p1')}\nresult_file_hashes={foreign_hashes}\n",
                encoding="utf-8",
            )
            ran_foreign: list[str] = []
            runner_f = LambdaRunner(
                adapter,
                out_foreign,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_dir,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )

            def exec_foreign(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran_foreign.append(unit.unit_id)
                out_res = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                return out_res

            sf = runner_f.run([WorkUnit("u1", "p1")], exec_foreign)
            self.assertEqual(sf["units_executed"], 1)
            self.assertEqual(sf["units_skipped"], 0)
            self.assertEqual(ran_foreign, ["u1"])

    def test_mandatory_db_sha256_on_every_pretrained_route_and_trainable_asset_pin_kills_l17(self):
        """Finding 13 + kills planted fault L17."""
        tb = load_adapter("tbprofiler")
        known_ids = set(synthetic_genome_ids(10, seed=910, prefix="syn_db"))
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_file = tdir / "db.bin"
            db_file.write_bytes(b"synthetic-db")
            good_sha = hash_path_deterministic(db_file)

            # 1. Pretrained run WITHOUT expected_db_sha256 MUST stop on BOTH offline=True and offline=False!
            for off_flag in (True, False):
                out_nopin = tdir / f"nopin_{off_flag}"
                r = LambdaRunner(
                    tb,
                    out_nopin,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=off_flag,
                    db_path=db_file,
                    expected_db_sha256=None,
                    known_genome_ids=known_ids,
                )
                with self.assertRaisesRegex(BenchError, "pinned database SHA-256"):
                    r.run([], lambda u, e, rd: None)
                self.assertTrue((out_nopin / "FAILED").is_file())
                self.assertFalse((out_nopin / "DONE").exists())

            # 2. Pretrained run with wrong expected_db_sha256 refused
            out_wrong = tdir / "wrong_sha"
            r_wrong = LambdaRunner(
                tb,
                out_wrong,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256="0" * 64,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "SHA-256 mismatch"):
                r_wrong.run([], lambda u, e, rd: None)
            self.assertTrue((out_wrong / "FAILED").is_file())
            self.assertFalse((out_wrong / "DONE").exists())

            # 3. Pretrained run with missing db_path refused even when pin given
            out_nodb = tdir / "nodb"
            r_nodb = LambdaRunner(
                tb,
                out_nodb,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=None,
                expected_db_sha256=good_sha,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "--db-path"):
                r_nodb.run([], lambda u, e, rd: None)

            # 4. Kills L17 + Ruling 163 Finding 12: Trainable adapter given db_path MUST have a valid pinned SHA-256!
            xgb = load_adapter("xgboost")
            out_tr_nopin = tdir / "tr_no_pin_asset"
            r_tr_nopin = LambdaRunner(
                xgb,
                out_tr_nopin,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=None,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "pinned asset SHA-256"):
                r_tr_nopin.run([], lambda u, e, rd: None)
            self.assertTrue((out_tr_nopin / "FAILED").is_file())
            self.assertFalse((out_tr_nopin / "DONE").exists())

            out_tr = tdir / "tr_bad_asset"
            r_tr = LambdaRunner(
                xgb,
                out_tr,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256="f" * 64,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "asset SHA-256 mismatch"):
                r_tr.run([], lambda u, e, rd: None)
            self.assertTrue((out_tr / "FAILED").is_file())
            self.assertFalse((out_tr / "DONE").exists())

            # Trainable adapter with db_path AND matching expected_db_sha256 passes
            out_tr_ok = tdir / "tr_ok_asset"
            r_tr_ok = LambdaRunner(
                xgb,
                out_tr_ok,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=good_sha,
                known_genome_ids=known_ids,
            )
            s_ok = r_tr_ok.run([], lambda u, e, rd: None)
            self.assertEqual(s_ok["status"], "DONE")
            self.assertTrue((out_tr_ok / "DONE").is_file())

    def test_repo_root_refusal_for_runner_and_timing_tsv(self):
        """Finding 11: LambdaRunner and _append_timing_row refuse any path inside repository root."""
        xgb = load_adapter("xgboost")
        known_ids = set(synthetic_genome_ids(4, seed=920, prefix="syn_rp"))
        with self.assertRaisesRegex(BenchError, "repository root"):
            LambdaRunner(
                xgb,
                REPO_ROOT / "bad_runner_out",
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                known_genome_ids=known_ids,
            )
        with self.assertRaisesRegex(BenchError, "repository root"):
            _append_timing_row(
                REPO_ROOT / "bad_timing.tsv",
                {
                    "unit_id": "u1",
                    "tool": "xgboost",
                    "mode": "trainable",
                    "status": "DONE",
                    "wall_s": 0.1,
                    "cpu_s": 0.1,
                    "peak_rss_kb": 1,
                },
            )

    def test_universal_id_scrubbing_and_sidecar_hygiene_scan(self):
        """Finding 10 (Ruling 161) + Ruling 163 Findings 3 & 9: scrubs all 6 ID shapes
        across all 7 contexts (42/42 cases), stops all 42/42 runner sidecar cases
        before DONE, refuses result filenames holding a known ID, and requires non-empty
        known_genome_ids. An ID that JSON escaping respells stops the run in run-manifest.json
        and in a unit file that is not a result, and FAILED holds no repr or JSON spelling of it."""
        adapter = load_adapter("tbprofiler")
        dot_id = runtime_dot_id(seed=930)
        hyphen_id = "syn-iso-dash-01"
        under_id = "syn_iso_under_02"
        num_id = "88442211"
        alnum_id = "SynIsoGamma99"
        special_id = "syn:iso/delta#07"
        shape_ids = [hyphen_id, under_id, num_id, dot_id, alnum_id, special_id]
        base_ids = set(synthetic_genome_ids(54, seed=930, prefix="syn_hyg"))
        known_ids = base_ids | set(shape_ids)

        # Ruling 163 Finding 3: 6 shapes x 7 contexts = 42/42 scrubber cases
        contexts = (
            ("standalone", lambda s: f"crash on {s} now"),
            ("trailing_dot", lambda s: f"crash on {s}."),
            ("file_ext", lambda s: f"file {s}.json"),
            ("numeric_ending", lambda s: f"file {s}.1"),
            ("between_dots", lambda s: f"file run.{s}.json"),
            ("hyphenated", lambda s: f"tag pre-{s}-post"),
            ("underscored", lambda s: f"tag pre_{s}_post"),
        )
        for sid in shape_ids:
            for ctx_name, fmt in contexts:
                with self.subTest(scrub_shape=sid, context=ctx_name):
                    scrubbed = scrub_genome_ids(fmt(sid), known_ids)
                    self.assertNotIn(sid, scrubbed)
                    self.assertIn("[genome_id]", scrubbed)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_file = tdir / "db.bin"
            db_file.write_bytes(b"synthetic-db")
            db_sha = hash_path_deterministic(db_file)

            # 0. Missing known_genome_ids refused
            out0 = tdir / "no_ids"
            r0 = LambdaRunner(
                adapter,
                out0,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=None,
            )
            with self.assertRaisesRegex(BenchError, "known_genome_ids"):
                r0.run([], lambda u, e, rd: None)
            self.assertFalse((out0 / "DONE").exists())

            # 1. Failing unit scrubs hyphen ID, numeric ID, and dot ID from FAILED even when unit_id is an ID!
            out1 = tdir / "fail_run"
            r1 = LambdaRunner(
                adapter,
                out1,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )

            def boom(unit, env, rdir):
                raise RuntimeError(f"crash on {hyphen_id}, {num_id}, and {dot_id}")

            with self.assertRaises(BenchError):
                r1.run([WorkUnit(hyphen_id, None)], boom)
            self.assertFalse((out1 / "DONE").exists())
            failed_text = (out1 / "FAILED").read_text(encoding="utf-8")
            for leaked in (hyphen_id, num_id, dot_id):
                self.assertNotIn(leaked, failed_text)
            self.assertIn("[genome_id]", failed_text)

            # 2. All 42/42 runner cases (6 ID shapes x 7 contexts including run.<ID>.json and <ID>.1)
            # written in a sidecar under results/ MUST be stopped before DONE!
            clean_doc = _clean_result_doc(adapter, known_ids)
            case_idx = 0
            for sid in shape_ids:
                for ctx_name, fmt in contexts:
                    case_idx += 1
                    out_case = tdir / f"runner_case_{case_idx:02d}"
                    r_case = LambdaRunner(
                        adapter,
                        out_case,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        db_path=db_file,
                        expected_db_sha256=db_sha,
                        known_genome_ids=known_ids,
                    )
                    leak_line = fmt(sid)

                    def write_clean_plus_leaky_sidecar(unit, env, rdir, msg=leak_line):
                        res_p = rdir / "clean.result.json"
                        write_result_atomic(res_p, clean_doc, known_genome_ids=known_ids)
                        (rdir / "sidecar_notes.txt").write_text(msg + "\n", encoding="utf-8")
                        return res_p

                    with self.subTest(runner_shape=sid, context=ctx_name):
                        with self.assertRaisesRegex(BenchError, "genome id hit"):
                            r_case.run([WorkUnit("u1", "ok")], write_clean_plus_leaky_sidecar)
                        self.assertFalse((out_case / "DONE").exists())
                        self.assertTrue((out_case / "FAILED").is_file())
                        self.assertNotIn(sid, (out_case / "FAILED").read_text(encoding="utf-8"))
            self.assertEqual(case_idx, 42)

            # 3. Finding 9: a result filename containing a known genome ID is refused before DONE!
            out_fname = tdir / "leaky_filename"
            r_fname = LambdaRunner(
                adapter,
                out_fname,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )

            def write_leaky_filename(unit, env, rdir):
                res_p = rdir / f"run.{hyphen_id}.json"
                write_result_atomic(res_p, clean_doc, known_genome_ids=known_ids)
                return res_p

            with self.assertRaisesRegex(BenchError, "genome id hit") as cm_fname:
                r_fname.run([WorkUnit("u1", "ok")], write_leaky_filename)
            self.assertFalse((out_fname / "DONE").exists())
            self.assertTrue((out_fname / "FAILED").is_file())
            # Ruling 165 Finding 8: raised exception text holds NO known genome ID!
            self.assertNotIn(hyphen_id, str(cm_fname.exception))
            self.assertIn("[genome_id]", str(cm_fname.exception))
            self.assertNotIn(hyphen_id, (out_fname / "FAILED").read_text(encoding="utf-8"))

            # 4. repr and JSON escaping respell an ID that holds a backslash, a non-ASCII letter (a \u escape in
            # ASCII JSON), a quote or a tab. The 5th ID holds a non-ASCII letter beside a control character, so its
            # repr, JSON and ASCII JSON spellings all differ. The 6th holds the delete character, which repr writes as
            # \x7f and JSON keeps. Each ID stops the run in run-manifest.json and in a unit JSON file that is not a
            # result, and no FAILED file or stop holds it in any spelling.
            respelled = {
                kind: synthetic_genome_ids(1, seed=936, prefix=f"syn{ch}esc")[0]
                for kind, ch in (
                    ("backslash", "\\"),
                    ("non_ascii", "\u00e5"),
                    ("quote", '"'),
                    ("tab", "\t"),
                    ("non_ascii_and_control", "\u00e5\x1f"),
                    ("delete", "\x7f"),
                )
            }
            esc_known = known_ids | set(respelled.values())

            def assert_no_spelling(sid, *texts):
                for spelled in {
                    sid,
                    repr(sid)[1:-1],
                    ascii(sid)[1:-1],
                    repr(sid.encode("utf-8"))[2:-1],
                    json.dumps(sid)[1:-1],
                    json.dumps(sid, ensure_ascii=False)[1:-1],
                }:
                    for text in texts:
                        self.assertNotIn(spelled, text)

            def run_respelled(out_case, exec_unit, split_scheme="lineage", prov_label=TIME_PROVENANCE_RETRO_SAME_DB,
                              selection_role=SELECTION_ROLE_INTERNAL_CV, known=esc_known):
                runner = LambdaRunner(
                    adapter,
                    out_case,
                    split_scheme=split_scheme,
                    time_provenance={"label": prov_label},
                    selection_role=selection_role,
                    offline=True,
                    db_path=db_file,
                    expected_db_sha256=db_sha,
                    known_genome_ids=known,
                )
                with self.assertRaises(BenchError) as cm_esc:
                    runner.run([WorkUnit("u1", "ok")], exec_unit)
                self.assertFalse((out_case / "DONE").exists())
                return str(cm_esc.exception), (out_case / "FAILED").read_text(encoding="utf-8")

            def write_clean(unit, env, rdir):
                res_p = rdir / "clean.result.json"
                write_result_atomic(res_p, clean_doc, known_genome_ids=esc_known)
                return res_p

            for kind, sid in respelled.items():
                with self.subTest(respelled_in="run-manifest.json", kind=kind):
                    stop, failed_text = run_respelled(
                        tdir / f"respelled_manifest_{kind}",
                        write_clean,
                        split_scheme=f"external:synth-{sid}",
                        prov_label=TIME_PROVENANCE_EXTERNAL_RETRO,
                        selection_role=SELECTION_ROLE_EVAL_ONLY,
                    )
                    self.assertIn("genome id hit", stop)
                    self.assertTrue(failed_text.startswith("step=hygiene:run-manifest.json\n"))
                    assert_no_spelling(sid, stop, failed_text)

                for note_name in ("u1.notes.json", "u1.notes.txt"):
                    with self.subTest(respelled_in=note_name, kind=kind):
                        note = json.dumps({"note": f"synth {sid}"})

                        def write_clean_plus_note(unit, env, rdir, name=note_name, note=note):
                            res_p = write_clean(unit, env, rdir)
                            (rdir / name).write_text(note + "\n", encoding="utf-8")
                            return res_p

                        stop, failed_text = run_respelled(tdir / f"respelled_{note_name}_{kind}", write_clean_plus_note)
                        self.assertIn("genome id hit", stop)
                        self.assertTrue(failed_text.startswith(f"step=hygiene:{note_name}\n"))
                        assert_no_spelling(sid, stop, failed_text)

                with self.subTest(respelled_in="FAILED", kind=kind):
                    error = f"synth {sid} as {sid!r}, {json.dumps(sid)} or {json.dumps(sid, ensure_ascii=False)}"

                    def raise_respelled(unit, env, rdir, error=error):
                        raise RuntimeError(error)

                    out_case = tdir / f"respelled_failed_{kind}"
                    stop, failed_text = run_respelled(out_case, raise_respelled)
                    mark_text = (out_case / "checkpoints" / "u1.FAILED").read_text(encoding="utf-8")
                    scrubbed = "RuntimeError: synth [genome_id] as '[genome_id]', \"[genome_id]\" or \"[genome_id]\""
                    self.assertEqual(failed_text, f"step=unit:u1\nerror={scrubbed}\n")
                    self.assertEqual(mark_text, f"unit=u1\nerror={scrubbed}\n")
                    self.assertEqual(stop, f"unit u1 failed: {scrubbed}")

                # ascii(), a bytes repr, and 2 levels of repr and JSON: each form becomes 1 placeholder, and no
                # text keeps the part of the ID after its escaped character.
                with self.subTest(respelled_in="FAILED, nested", kind=kind):
                    sid_bytes = sid.encode("utf-8")
                    forms = (
                        ascii(sid),
                        repr(sid_bytes),
                        repr(repr(sid)),
                        json.dumps(json.dumps(sid)),
                        json.dumps(repr(sid)),
                        repr(json.dumps(sid)),
                        ascii(json.dumps(sid, ensure_ascii=False)),
                        repr(repr(sid_bytes)),
                    )

                    def raise_nested(unit, env, rdir, error="synth " + " | ".join(forms)):
                        raise RuntimeError(error)

                    out_case = tdir / f"respelled_failed_nested_{kind}"
                    stop, failed_text = run_respelled(out_case, raise_nested)
                    mark_text = (out_case / "checkpoints" / "u1.FAILED").read_text(encoding="utf-8")
                    id_tail = sid[sid.index("esc"):]
                    for text in (stop, failed_text, mark_text):
                        self.assertEqual(text.count("[genome_id]"), len(forms))
                        self.assertNotIn(id_tail, text)
                    assert_no_spelling(sid, stop, failed_text, mark_text)

            # An ID that holds a ' and a non-ASCII letter has 2 spellings in each of repr, ascii() and a bytes repr:
            # alone, and inside a value that also holds ", where each writes the ' as \'. Each becomes 1 placeholder.
            mixed_id = synthetic_genome_ids(1, seed=936, prefix="syn'\u00e5esc")[0]
            with self.subTest(respelled_in="FAILED, beside a double quote"):
                forms = [
                    spell(value)
                    for value in (mixed_id, '"' + mixed_id)
                    for spell in (repr, ascii, lambda v: repr(v.encode("utf-8")))
                ]

                def raise_mixed(unit, env, rdir, error="synth " + " | ".join(forms)):
                    raise RuntimeError(error)

                out_case = tdir / "respelled_failed_mixed"
                stop, failed_text = run_respelled(out_case, raise_mixed, known=esc_known | {mixed_id})
                mark_text = (out_case / "checkpoints" / "u1.FAILED").read_text(encoding="utf-8")
                for text in (stop, failed_text, mark_text):
                    self.assertEqual(text.count("[genome_id]"), len(forms))
                    self.assertNotIn(mixed_id[mixed_id.index("esc"):], text)

            # A unit file nested too deep to decode keeps the raw scan alone, so the run still closes. 5,000 levels
            # parse but are too deep to walk, and 100,000 levels do not parse.
            for depth in (5_000, 100_000):
                with self.subTest(deep_unit_file=depth):
                    deep_runner = LambdaRunner(
                        adapter,
                        tdir / f"deep_unit_file_{depth}",
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        db_path=db_file,
                        expected_db_sha256=db_sha,
                        known_genome_ids=esc_known,
                    )

                    def write_clean_plus_deep(unit, env, rdir, depth=depth):
                        res_p = write_clean(unit, env, rdir)
                        (rdir / "u1.deep.txt").write_text("[" * depth + "]" * depth + "\n", encoding="utf-8")
                        return res_p

                    self.assertEqual(deep_runner.run([WorkUnit("u1", "ok")], write_clean_plus_deep)["status"], "DONE")

            def write_clean_plus(name, data):
                def exec_unit(unit, env, rdir):
                    res_p = write_clean(unit, env, rdir)
                    (rdir / name).write_bytes(data)
                    return res_p

                return exec_unit

            def write_clean_and_manifest(text):
                def exec_unit(unit, env, rdir):
                    res_p = write_clean(unit, env, rdir)
                    (rdir.parent / "run-manifest.json").write_text(text, encoding="utf-8")
                    return res_p

                return exec_unit

            # 5. The runner's own !r prints an unknown selection role. Inside a value that also holds a double quote,
            # repr writes a single quote as \'. Inside a value with none, it keeps the single quote bare, and the 2nd
            # ID's non-ASCII letter beside a control character gives that bare spelling no ASCII or JSON twin. The stop
            # and FAILED hold no spelling of either ID.
            for kind, ch, role, scrubbed in (
                ("single_quote", "'", 'synth "{}"', "unknown selection_role 'synth \"[genome_id]\"'"),
                (
                    "single_quote_non_ascii_and_control",
                    "'å\x1f",
                    "synth {}",
                    'unknown selection_role "synth [genome_id]"',
                ),
            ):
                squote_id = synthetic_genome_ids(1, seed=936, prefix=f"syn{ch}esc")[0]
                with self.subTest(respelled_in="selection role", kind=kind):
                    stop, failed_text = run_respelled(
                        tdir / f"respelled_selection_role_{kind}",
                        write_clean,
                        selection_role=role.format(squote_id),
                        known=esc_known | {squote_id},
                    )
                    self.assertEqual(stop, scrubbed)
                    self.assertEqual(failed_text, f"step=preflight\nerror={scrubbed}\n")

            # 6. A unit file with no known ID still lets the run close when it holds a byte that is not UTF-8, which the
            # scan reads as a replacement character, or a 5,000-digit number, which the scan keeps as its text.
            for name, data in (("u1.byte.txt", b"synth \xff note\n"), ("u1.long.txt", b"9" * 5_000 + b"\n")):
                with self.subTest(clean_unit_file=name):
                    clean_runner = LambdaRunner(
                        adapter,
                        tdir / f"clean_unit_file_{name}",
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        db_path=db_file,
                        expected_db_sha256=db_sha,
                        known_genome_ids=esc_known,
                    )
                    summary = clean_runner.run([WorkUnit("u1", "ok")], write_clean_plus(name, data))
                    self.assertEqual(summary["status"], "DONE")

            # 7. A unit file whose whole text is 1 JSON string holding a respelled ID stops the run.
            with self.subTest(respelled_in="top-level JSON string", kind="quote"):
                note = json.dumps(f"synth {respelled['quote']}").encode("ascii")
                stop, failed_text = run_respelled(
                    tdir / "respelled_top_level_string", write_clean_plus("u1.notes.txt", note)
                )
                self.assertIn("genome id hit", stop)
                self.assertTrue(failed_text.startswith("step=hygiene:u1.notes.txt\n"))
                assert_no_spelling(respelled["quote"], stop, failed_text)

            # 8. Known IDs that also hold a bytes value still scrub the text ID with no error.
            with self.subTest(scrub="text ID beside a bytes value"):
                sid = respelled["backslash"]
                self.assertEqual(scrub_genome_ids(f"synth {sid!r}", {sid, sid.encode("ascii")}), "synth '[genome_id]'")

            # 9. The reader returns each decoded key and string value, then each number as the text writes it, and
            # counts repeated keys at any depth: 1 inside the first "deep" object and 1 at the top.
            with self.subTest(json_parts="made-up document"):
                text = (
                    '{"note": "synth", "n": [12, -0.50, 1E3, NaN, -Infinity],'
                    ' "deep": {"k": 1, "k": "two"}, "deep": {"k": 3}}'
                )
                self.assertEqual(
                    _decoded_json_parts(text),
                    (["note", "synth", "n", "deep", "k", "12", "-0.50", "1E3", "NaN", "-Infinity", "1", "3"], 2),
                )
                self.assertIsNone(_decoded_json_parts("synth note"))

            # 10. A known ID of digits written as a JSON number stops the run in run-manifest.json and in a unit file.
            digits_id = runtime_dot_id(seed=937).split(".")[0]
            number_doc = json.dumps({"synth_count": int(digits_id)})
            for where, exec_unit in (
                ("run-manifest.json", write_clean_and_manifest(number_doc)),
                ("u1.notes.json", write_clean_plus("u1.notes.json", number_doc.encode("ascii"))),
            ):
                with self.subTest(digits_as_json_number=where):
                    stop, failed_text = run_respelled(
                        tdir / f"digits_number_{where}", exec_unit, known=esc_known | {digits_id}
                    )
                    self.assertIn("genome id hit", stop)
                    self.assertTrue(failed_text.startswith(f"step=hygiene:{where}\n"))
                    self.assertNotIn(digits_id, stop + failed_text)

            # 11. A repeated key at the top or 1 level down stops the run in run-manifest.json and in a unit file that
            # parses, with no known ID in the file, and the stop gives only the count.
            for level, doc in (("top", '{"note": 1, "note": 2}'), ("nested", '{"note": {"k": 1, "k": 2}}')):
                for where, exec_unit in (
                    ("run-manifest.json", write_clean_and_manifest(doc)),
                    ("u1.notes.json", write_clean_plus("u1.notes.json", doc.encode("ascii"))),
                ):
                    with self.subTest(repeated_key=level, where=where):
                        stop, failed_text = run_respelled(tdir / f"repeated_key_{level}_{where}", exec_unit)
                        self.assertEqual(stop, f"{where} hygiene violation: 1 repeated JSON key(s)")
                        self.assertEqual(failed_text, f"step=hygiene:{where}\nerror={stop}\n")

            # 12. A unit file the decoded scan cannot read is read whole, and a JSON string can hold JSON. Each is read
            # for every spelling of a known ID, 2 levels deep, when it holds a backslash: a byte-order mark, JSON in
            # a log line, JSON encoded twice in a log line, JSON Lines, JSON 5,000 levels deep and JSON inside a JSON
            # string each stop the run on an escaped ID.
            for kind in ("backslash", "tab"):
                note = json.dumps({"note": f"synth {respelled[kind]}"})
                for shape, where, text in (
                    ("byte-order mark", "u1.notes.json", "\ufeff" + note),
                    ("log line", "u1.log.txt", f"INFO synth unit u1 wrote {note}"),
                    ("JSON Lines", "u1.notes.jsonl", json.dumps({"note": "synth"}) + "\n" + note),
                    ("5,000 levels", "u1.deep.json", '{"a": ' * 5_000 + note + "}" * 5_000),
                    ("JSON encoded twice", "u1.log2.txt", f"INFO synth unit u1 wrote {json.dumps(note)}"),
                    ("JSON inside a JSON string", "u1.wrapped.json", json.dumps({"line": note})),
                ):
                    with self.subTest(unread_unit_file=shape, kind=kind):
                        stop, failed_text = run_respelled(
                            tdir / f"unread_{where}_{kind}", write_clean_plus(where, (text + "\n").encode("utf-8"))
                        )
                        self.assertEqual(stop, f"zero-ID scan violation: 1 genome id hit(s) in {where}")
                        self.assertEqual(failed_text, f"step=hygiene:{where}\nerror={stop}\n")

            # 13. A .json unit file too deep for the parser, or holding a number too long to convert, stops the run
            # with a plain reason, never the parser's own error text.
            for where, data, reason in (
                ("u1.deep.json", b"[" * 100_000 + b"]" * 100_000, "its JSON nests too deep to read"),
                ("u1.long.json", b'{"n": ' + b"9" * 5_000 + b"}", "its JSON holds a number too long to read"),
            ):
                with self.subTest(unreadable_json_unit_file=where):
                    stop, failed_text = run_respelled(tdir / f"unreadable_{where}", write_clean_plus(where, data))
                    self.assertEqual(stop, f"{where} hygiene violation: {reason}")
                    self.assertEqual(failed_text, f"step=hygiene:{where}\nerror={stop}\n")

            # A unit file of another name that holds such a number is still read in parts, so a known ID written
            # with a \u escape, which the raw scan cannot read, stops the run.
            plain_id = sorted(base_ids)[0]
            hidden_id = f"\\u{ord(plain_id[0]):04x}{plain_id[1:]}"
            long_doc = '{"n": ' + "9" * 5_000 + ', "note": "synth ' + hidden_id + '"}'
            with self.subTest(long_number_beside_escaped_id="u1.long.txt"):
                stop, failed_text = run_respelled(
                    tdir / "long_number_escaped_id", write_clean_plus("u1.long.txt", long_doc.encode("ascii"))
                )
                self.assertEqual(stop, "zero-ID scan violation: 1 genome id hit(s) in u1.long.txt")
                self.assertEqual(failed_text, f"step=hygiene:u1.long.txt\nerror={stop}\n")
                self.assertNotIn(plain_id[1:], stop + failed_text)

            # 14. The spellings belong to 1 set of known IDs: a run given other IDs, and a set that gains an ID, each
            # scrub the repr of an escaped ID that only the newer set holds. Spellings built from a str subclass's own
            # repr never reach a set of plain str IDs.
            later_id = synthetic_genome_ids(1, seed=939, prefix="syn\\esc")[0]
            self.assertNotIn(later_id, esc_known)
            with self.subTest(spellings="a run given other IDs"):
                for case, known, sid in (
                    ("first", esc_known, respelled["backslash"]),
                    ("other", known_ids | {later_id}, later_id),
                ):

                    def raise_spelled(unit, env, rdir, error=f"synth {sid!r}"):
                        raise RuntimeError(error)

                    stop, failed_text = run_respelled(tdir / f"spellings_{case}", raise_spelled, known=known)
                    self.assertEqual(stop, "unit u1 failed: RuntimeError: synth '[genome_id]'")
                    assert_no_spelling(sid, stop, failed_text)
            with self.subTest(spellings="a set that gains an ID"):
                grown = known_ids | {respelled["tab"]}
                self.assertEqual(scrub_genome_ids(f"synth {respelled['tab']!r}", grown), "synth '[genome_id]'")
                grown.add(later_id)
                self.assertEqual(scrub_genome_ids(f"synth {later_id!r}", grown), "synth '[genome_id]'")
            with self.subTest(spellings="a set of str subclasses"):

                class _ReprStr(str):
                    def __repr__(self) -> str:
                        return "'zz\\qq'"

                odd_text = "synth zz\\qq"
                self.assertEqual(scrub_genome_ids(odd_text, {_ReprStr(later_id)}), "synth [genome_id]")
                self.assertEqual(scrub_genome_ids(odd_text, {later_id}), odd_text)
            # The kept spellings go again only to a set of plain str IDs equal to the kept one. A smaller set leaves
            # the repr of an ID that only the kept set holds, and an equal set of str subclasses gets the spellings of
            # its own repr. IDs given as a generator, a map, a list iterator, or a list or generator that also holds a
            # value that cannot be hashed, are read whole: each ID, as given and as its repr, scrubs as for a set.
            later_text = f"synth {later_id!r}"
            every_id = sorted(esc_known | {later_id})
            every_text = " ".join(f"{gid} {gid!r}" for gid in every_id)
            every_scrubbed = scrub_genome_ids(every_text, set(every_id))
            for gid in every_id:
                assert_no_spelling(gid, every_scrubbed)
            with self.subTest(spellings="a subset of the kept set"):
                kept = esc_known | {later_id}
                self.assertEqual(scrub_genome_ids(later_text, kept), "synth '[genome_id]'")
                self.assertEqual(scrub_genome_ids(later_text, kept - {later_id}), later_text)
            with self.subTest(spellings="an equal set of str subclasses after the plain set"):
                self.assertEqual(scrub_genome_ids(later_text, {later_id}), "synth '[genome_id]'")
                self.assertEqual({_ReprStr(later_id)}, {later_id})
                self.assertEqual(scrub_genome_ids(odd_text, {_ReprStr(later_id)}), "synth [genome_id]")
            for form, make_ids in (
                ("a generator", lambda: (gid for gid in every_id)),
                ("a map", lambda: map(str, every_id)),
                ("a list iterator", lambda: iter(every_id)),
                ("a list that holds a value that cannot be hashed", lambda: [["synth"], *every_id]),
                ("a generator that holds a value that cannot be hashed", lambda: (g for g in [["synth"], *every_id])),
            ):
                with self.subTest(spellings=form):
                    self.assertEqual(scrub_genome_ids(every_text, make_ids()), every_scrubbed)
            # A 2nd call with IDs equal to the kept set, as a set or as a dict's keys view, builds no spellings.
            with self.subTest(spellings="an equal set and a keys view after the kept set"):
                kept = esc_known | {later_id}
                scrub_genome_ids(later_text, {later_id})
                with mock.patch("scripts.bench.run_lambda._respellings", wraps=_respellings) as built:
                    self.assertEqual(scrub_genome_ids(later_text, kept), "synth '[genome_id]'")
                self.assertGreater(built.call_count, 0)
                for same_ids in (set(kept), dict.fromkeys(kept).keys()):
                    with mock.patch("scripts.bench.run_lambda._respellings", wraps=_respellings) as built:
                        self.assertEqual(scrub_genome_ids(later_text, same_ids), "synth '[genome_id]'")
                    self.assertEqual(built.call_count, 0, type(same_ids).__name__)

    def test_ruling165_finding8_and_p5_folder_component_id_refused_and_exception_scrubbed(self):
        """Ruling 165 Finding 8 + kills P5 (F44):
        - a known genome ID in a directory/folder component of a result path (with a
          clean filename) is refused before DONE (kills P5 / F44), and
        - the raised exception message AND FAILED file text hold NO known genome ID
          for both folder-component leaks and filename leaks (Finding 8)."""
        adapter = load_adapter("tbprofiler")
        dot_id = runtime_dot_id(seed=935)
        hyphen_id = "syn-iso-folder-01"
        base_ids = set(synthetic_genome_ids(58, seed=935, prefix="syn_fld"))
        known_ids = base_ids | {hyphen_id, dot_id}
        clean_doc = _clean_result_doc(adapter, known_ids)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_file = tdir / "db.bin"
            db_file.write_bytes(b"synthetic-db")
            db_sha = hash_path_deterministic(db_file)

            cases = (
                ("folder_hyphen", hyphen_id, lambda rdir: rdir / hyphen_id / "clean.result.json"),
                ("folder_dot", dot_id, lambda rdir: rdir / f"sub_{dot_id}" / "clean.result.json"),
                ("filename_dot", dot_id, lambda rdir: rdir / f"run.{dot_id}.json"),
            )
            for label, leaked_id, make_path in cases:
                with self.subTest(case=label):
                    out_case = tdir / f"out_{label}"
                    runner = LambdaRunner(
                        adapter,
                        out_case,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        db_path=db_file,
                        expected_db_sha256=db_sha,
                        known_genome_ids=known_ids,
                    )

                    def write_in_leaky_path(unit, env, rdir, path_fn=make_path):
                        res_p = path_fn(rdir)
                        write_result_atomic(res_p, clean_doc, known_genome_ids=known_ids)
                        return res_p

                    with self.assertRaisesRegex(BenchError, "genome id hit") as cm:
                        runner.run([WorkUnit("u1", "ok")], write_in_leaky_path)
                    self.assertFalse((out_case / "DONE").exists())
                    self.assertTrue((out_case / "FAILED").is_file())
                    exc_text = str(cm.exception)
                    failed_text = (out_case / "FAILED").read_text(encoding="utf-8")
                    self.assertNotIn(leaked_id, exc_text)
                    self.assertIn("[genome_id]", exc_text)
                    self.assertNotIn(leaked_id, failed_text)
                    self.assertIn("[genome_id]", failed_text)

    def test_new_planted_faults_n44_n45_n46_n48_n49(self):
        """Ruling 163 Finding 16: kills planted faults N44, N45, N46, N48, N49."""
        # Kills N44: equal-length distinct bytes payloads MUST get different hashes
        self.assertNotEqual(hash_unit_payload(b"aaaa"), hash_unit_payload(b"bbbb"))
        self.assertEqual(hash_unit_payload(b"aaaa"), hash_unit_payload(b"aaaa"))

        # Kills N45: sets hashed in sorted deterministic order (independent of hash seed)
        sample_set = {"zeta", "alpha", "mu", "beta", "omega", "delta", "kappa", "sigma"}
        self.assertEqual(_canonical_payload_repr(sample_set), sorted(sample_set))
        cmd = (
            "import sys; sys.path.insert(0, '.'); "
            "from scripts.bench.run_lambda import hash_unit_payload; "
            "print(hash_unit_payload({'zeta','alpha','mu','beta','omega','delta','kappa','sigma'}))"
        )
        hashes = set()
        for seed in ("0", "42"):
            env = dict(os.environ, PYTHONHASHSEED=seed)
            proc = subprocess.run(
                [sys.executable, "-I", "-B", "-c", cmd],
                cwd=str(REPO_ROOT),
                env=env,
                capture_output=True,
                text=True,
                check=True,
            )
            hashes.add(proc.stdout.strip())
        self.assertEqual(len(hashes), 1)

        # Kills N46: distinct custom objects get distinct payload hashes via repr()
        class _CustomTag:
            def __init__(self, label: str) -> None:
                self.label = label

            def __repr__(self) -> str:
                return f"_CustomTag({self.label!r})"

        self.assertNotEqual(hash_unit_payload(_CustomTag("one")), hash_unit_payload(_CustomTag("two")))

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # Kills N48: load_known_ids_file preserves exact uppercase/mixed-case IDs
            mixed_file = tdir / "mixed_ids.txt"
            mixed_file.write_text("# header comment\nSynIsoGamma99\nSYN-UPPER-01\n", encoding="utf-8")
            loaded = load_known_ids_file(mixed_file)
            self.assertEqual(loaded, {"SynIsoGamma99", "SYN-UPPER-01"})
            self.assertNotIn("synisogamma99", loaded)

            # Kills N49: comment-only text file and empty JSON lists MUST be refused!
            for fname, content in (
                ("comments_only.txt", "# only comments\n   \n# nothing here\n"),
                ("empty_list.json", "[]\n"),
                ("empty_genomes.json", '{"genomes": []}\n'),
            ):
                p = tdir / fname
                p.write_text(content, encoding="utf-8")
                with self.subTest(empty_file=fname):
                    with self.assertRaisesRegex(BenchError, "zero genome IDs"):
                        load_known_ids_file(p)

    def test_cli_guards_and_kills_l15(self):
        """Tests Findings 4, 6, 10, 13, 16 at CLI and kills planted fault L15."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_file = tdir / "db.bin"
            db_file.write_bytes(b"synthetic-db")
            db_sha = hash_path_deterministic(db_file)
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(synthetic_genome_ids(5, seed=940, prefix="syn_cli")) + "\n", encoding="utf-8")

            # 1. Valid pretrained --dry-run with pinned DB SHA-256 and --known-ids -> rc 0
            out_ok = tdir / "cli_ok"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = lambda_main([
                    "--tool", "amrfinderplus",
                    "--out", str(out_ok),
                    "--split-scheme", "time",
                    "--time-provenance", TIME_PROVENANCE_RETRO_MODERN_DB,
                    "--fold-cutoff-date", "2023-01-01",
                    "--bvbrc-time-split",
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--db-path", str(db_file),
                    "--expected-db-sha256", db_sha,
                    "--dry-run",
                ])
            self.assertEqual(rc, 0)
            payload = json.loads(buf.getvalue())
            self.assertEqual(payload["status"], "DONE")
            self.assertTrue((out_ok / "run-manifest.json").is_file())
            self.assertTrue((out_ok / "DONE").is_file())

            # 2. Kills L15: omitting --dry-run MUST return exit code 2 (NEVER 0!)
            err_buf = io.StringIO()
            with contextlib.redirect_stderr(err_buf):
                rc_nodry = lambda_main([
                    "--tool", "xgboost",
                    "--out", str(tdir / "cli_nodry"),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                ])
            self.assertEqual(rc_nodry, 2)

            # 3. Missing --known-ids -> rc 1 (Finding 10)
            with contextlib.redirect_stderr(io.StringIO()):
                rc_noids = lambda_main([
                    "--tool", "xgboost",
                    "--out", str(tdir / "cli_noids"),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--dry-run",
                ])
            self.assertEqual(rc_noids, 1)

            # 4. Pretrained without --expected-db-sha256 -> rc 1 (Finding 13)
            with contextlib.redirect_stderr(io.StringIO()):
                rc_nopin = lambda_main([
                    "--tool", "amrfinderplus",
                    "--out", str(tdir / "cli_nopin"),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--db-path", str(db_file),
                    "--dry-run",
                ])
            self.assertEqual(rc_nopin, 1)

            # 5. Any 'prospective' label on time split (with or without --bvbrc-time-split) -> rc 1 (Finding 6)
            banned_hist_label = "historical_" + "prospective"
            for extra in ([], ["--bvbrc-time-split"]):
                with contextlib.redirect_stderr(io.StringIO()):
                    rc_prosp = lambda_main([
                        "--tool", "amrfinderplus",
                        "--out", str(tdir / f"cli_prosp_{len(extra)}"),
                        "--split-scheme", "time",
                        "--time-provenance", banned_hist_label,
                        "--fold-cutoff-date", "2023-01-01",
                        "--training-labels-max-date", "2022-12-31",
                        "--known-ids", str(ids_file),
                        "--db-path", str(db_file),
                        "--expected-db-sha256", db_sha,
                        "--dry-run",
                        *extra,
                    ])
                self.assertEqual(rc_prosp, 1)

            # 6. Unknown selection_role -> rc 1; evaluation_only on trainable preflight -> rc 1 (Finding 16)
            for role in ("mystery_role", SELECTION_ROLE_EVAL_ONLY):
                with contextlib.redirect_stderr(io.StringIO()):
                    rc_role = lambda_main([
                        "--tool", "xgboost",
                        "--out", str(tdir / f"cli_role_{role}"),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--selection-role", role,
                        "--known-ids", str(ids_file),
                        "--dry-run",
                    ])
                self.assertEqual(rc_role, 1)

            # 7. --tool kover rejected by CLI choices (Finding 4) and --software-release-date removed (Finding 6)
            for bad_args in (
                ["--tool", "kover", "--out", str(tdir / "k"), "--split-scheme", "lineage", "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB],
                ["--tool", "xgboost", "--out", str(tdir / "s"), "--split-scheme", "lineage", "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB, "--software-release-date", "2022-01-01"],
            ):
                with contextlib.redirect_stderr(io.StringIO()):
                    with self.assertRaises(SystemExit) as cm:
                        lambda_main(bad_args)
                self.assertNotEqual(cm.exception.code, 0)

    def test_docs_preflight_command_and_isolated_script_run_from_repo_root(self):
        """Finding 5: exact preflight command in docs/benchmark-harness.md runs cleanly
        from the repository root with exit code 0, and `python3 -I scripts/bench/run_lambda.py --help` works."""
        snippet = _extract_docs_preflight_block()
        proc = subprocess.run(
            ["bash", "-euo", "pipefail", "-c", snippet],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode,
            0,
            f"docs/benchmark-harness.md preflight failed (rc={proc.returncode}):\nstdout={proc.stdout}\nstderr={proc.stderr}",
        )
        parsed = json.loads(proc.stdout.strip().splitlines()[-1])
        self.assertEqual(parsed["status"], "DONE")

        # Direct isolated invocation (`python3 -I -B scripts/bench/run_lambda.py --help`) also works without __pycache__ (Finding 10)
        proc_i = subprocess.run(
            [sys.executable, "-I", "-B", "scripts/bench/run_lambda.py", "--help"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(
            proc_i.returncode,
            0,
            f"python3 -I -B scripts/bench/run_lambda.py --help failed: {proc_i.stderr}",
        )

    def _make_ruling182_fixture(self, tdir: Path, seed: int):
        adapter = load_adapter("tbprofiler")
        known_ids = set(synthetic_genome_ids(60, seed=seed, prefix="syn_r182"))
        result_doc = _clean_result_doc(adapter, known_ids)
        db_file = tdir / "tbdb.bin"
        db_file.write_bytes(b"synthetic-r182-db")
        db_sha = hash_path_deterministic(db_file)
        return adapter, known_ids, result_doc, db_file, db_sha

    def test_ruling182_resume_reruns_on_deleted_result_file(self):
        """Ruling 182: deleted result file on resume forces rerun; counts and DONE match disk.
        Kills planted fault R182-MISSING-RESULT."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=961)
            out_dir = tdir / "run_deleted"
            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran: list[str] = []

            def exec_unit(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran.append(unit.unit_id)
                out_res = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                return out_res

            units_one = [WorkUnit("u1", {"part": 1})]
            s1 = runner.run(units_one, exec_unit)
            self.assertEqual(s1["units_executed"], 1)
            self.assertEqual(s1["units_skipped"], 0)
            self.assertEqual(s1["results_verified"], 1)
            res_u1 = out_dir / "results" / "u1.result.json"
            self.assertTrue(res_u1.is_file())

            # Delete result file and resume -> unit MUST rerun and regenerate result + DONE
            res_u1.unlink()
            self.assertFalse(res_u1.exists())
            ran.clear()
            s2 = runner.run(units_one, exec_unit)
            self.assertEqual(s2["status"], "DONE")
            self.assertEqual(s2["units_executed"], 1)
            self.assertEqual(s2["units_skipped"], 0)
            self.assertEqual(s2["results_verified"], 1)
            self.assertEqual(ran, ["u1"])
            self.assertTrue(res_u1.is_file())
            done_sums = _parse_done_sums(out_dir / "DONE")
            self.assertEqual(set(done_sums.keys()), {"run-manifest.json", "results/u1.result.json"})
            self.assertEqual(done_sums["run-manifest.json"], s2["manifest_sha256"])
            self.assertEqual(done_sums["results/u1.result.json"], sha256_file(res_u1))

            # Two-unit run: deleting only u2's result skips u1 and reruns only u2
            out_two = tdir / "run_deleted_two"
            runner_two = LambdaRunner(
                adapter,
                out_two,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            units_two = [WorkUnit("u1", {"part": 1}), WorkUnit("u2", {"part": 2})]
            ran.clear()
            runner_two.run(units_two, exec_unit)
            (out_two / "results" / "u2.result.json").unlink()
            ran.clear()
            s_two = runner_two.run(units_two, exec_unit)
            self.assertEqual(s_two["units_skipped"], 1)
            self.assertEqual(s_two["units_executed"], 1)
            self.assertEqual(s_two["results_verified"], 2)
            self.assertEqual(ran, ["u2"])
            done_two = _parse_done_sums(out_two / "DONE")
            self.assertEqual(
                set(done_two.keys()),
                {"run-manifest.json", "results/u1.result.json", "results/u2.result.json"},
            )
            self.assertEqual(done_two["results/u1.result.json"], sha256_file(out_two / "results" / "u1.result.json"))
            self.assertEqual(done_two["results/u2.result.json"], sha256_file(out_two / "results" / "u2.result.json"))

            # T4 hardening: when a completed unit's result is missing and the rerun fails,
            # no stale checkpoints/<unit_id>.DONE mark may survive beside FAILED.
            u1_done = out_dir / "checkpoints" / "u1.DONE"
            u1_fail = out_dir / "checkpoints" / "u1.FAILED"
            self.assertTrue(u1_done.is_file())
            res_u1.unlink()
            with self.assertRaises(BenchError):
                runner.run(
                    units_one,
                    lambda u, e, rd: (_ for _ in ()).throw(RuntimeError("rerun failed after missing result")),
                )
            self.assertFalse(u1_done.exists())
            self.assertFalse(u1_done.is_symlink())
            self.assertTrue(u1_fail.is_file())
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())

    def test_ruling182_resume_reruns_on_changed_result_file(self):
        """Ruling 182: 1-byte-changed result file on resume forces rerun and restores clean output.
        Kills planted fault R182-CHANGED-RESULT."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=962)
            out_dir = tdir / "run_changed"
            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran: list[str] = []

            def exec_unit(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran.append(unit.unit_id)
                out_res = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                return out_res

            units = [WorkUnit("u1", {"part": 1})]
            s1 = runner.run(units, exec_unit)
            self.assertEqual(s1["units_executed"], 1)
            res_u1 = out_dir / "results" / "u1.result.json"
            orig_bytes = res_u1.read_bytes()
            orig_sha = sha256_file(res_u1)
            self.assertTrue(orig_bytes.endswith(b"\n"))

            # Flip exactly 1 byte (same byte length, still valid JSON!)
            tampered_bytes = orig_bytes[:-1] + b" "
            self.assertEqual(len(tampered_bytes), len(orig_bytes))
            self.assertNotEqual(tampered_bytes, orig_bytes)
            res_u1.write_bytes(tampered_bytes)
            self.assertNotEqual(sha256_file(res_u1), orig_sha)

            ran.clear()
            s2 = runner.run(units, exec_unit)
            self.assertEqual(s2["status"], "DONE")
            self.assertEqual(s2["units_executed"], 1)
            self.assertEqual(s2["units_skipped"], 0)
            self.assertEqual(s2["results_verified"], 1)
            self.assertEqual(ran, ["u1"])
            self.assertEqual(res_u1.read_bytes(), orig_bytes)
            done_sums = _parse_done_sums(out_dir / "DONE")
            self.assertEqual(set(done_sums.keys()), {"run-manifest.json", "results/u1.result.json"})
            self.assertEqual(done_sums["results/u1.result.json"], orig_sha)

            # T4 hardening: when a completed unit's result is changed and the rerun fails,
            # no stale checkpoints/<unit_id>.DONE mark may survive beside FAILED.
            u1_done = out_dir / "checkpoints" / "u1.DONE"
            u1_fail = out_dir / "checkpoints" / "u1.FAILED"
            self.assertTrue(u1_done.is_file())
            res_u1.write_bytes(tampered_bytes)
            with self.assertRaises(BenchError):
                runner.run(
                    units,
                    lambda u, e, rd: (_ for _ in ()).throw(RuntimeError("rerun failed after changed result")),
                )
            self.assertFalse(u1_done.exists())
            self.assertFalse(u1_done.is_symlink())
            self.assertTrue(u1_fail.is_file())
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())

    def test_ruling182_resume_reruns_on_mark_without_result_hash(self):
        """Ruling 182: checkpoint mark lacking valid result hashes forces rerun and rewrites mark.
        Kills planted fault R182-NO-HASH-MARK."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=963)
            out_dir = tdir / "run_nohash"
            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran: list[str] = []

            def exec_unit(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran.append(unit.unit_id)
                out_res = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                return out_res

            units = [WorkUnit("u1", {"part": 1})]
            s1 = runner.run(units, exec_unit)
            self.assertEqual(s1["units_executed"], 1)
            mark_path = out_dir / "checkpoints" / "u1.DONE"
            res_u1 = out_dir / "results" / "u1.result.json"
            expected_sha = sha256_file(res_u1)
            expected_json = json.dumps(
                {"results/u1.result.json": expected_sha},
                sort_keys=True,
                separators=(",", ":"),
            )
            self.assertIn(f"result_file_hashes={expected_json}", mark_path.read_text(encoding="utf-8"))

            base_header = (
                f"unit=u1\n"
                f"manifest_sha256={s1['manifest_sha256']}\n"
                f"payload_sha256={hash_unit_payload(units[0].payload)}\n"
            )
            bad_marks = (
                ("stripped_hash_field", base_header),
                ("legacy_result_rel_only", base_header + "result_rel=results/u1.result.json\n"),
                ("empty_hash_map", base_header + "result_file_hashes={}\n"),
                ("null_hash_map", base_header + "result_file_hashes=null\n"),
                ("list_hash_map", base_header + 'result_file_hashes=["results/u1.result.json"]\n'),
                ("bad_hex_digest", base_header + 'result_file_hashes={"results/u1.result.json":"not-a-sha256"}\n'),
                ("malformed_json", base_header + "result_file_hashes={broken\n"),
            )
            for label, bad_text in bad_marks:
                with self.subTest(mark_case=label):
                    mark_path.write_text(bad_text, encoding="utf-8")
                    ran.clear()
                    s_res = runner.run(units, exec_unit)
                    self.assertEqual(s_res["status"], "DONE")
                    self.assertEqual(s_res["units_executed"], 1)
                    self.assertEqual(s_res["units_skipped"], 0)
                    self.assertEqual(s_res["results_verified"], 1)
                    self.assertEqual(ran, ["u1"])
                    refreshed = mark_path.read_text(encoding="utf-8")
                    self.assertIn(f"result_file_hashes={expected_json}", refreshed)
                    done_sums = _parse_done_sums(out_dir / "DONE")
                    self.assertEqual(set(done_sums.keys()), {"run-manifest.json", "results/u1.result.json"})
                    self.assertEqual(done_sums["results/u1.result.json"], expected_sha)

    def test_ruling182_refuses_outside_outdir_and_invalid_result_paths_on_finish(self):
        """Ruling 182: unit finish refuses result paths outside out_dir, symlinks, missing files, and directories.
        Kills planted fault R182-OUTSIDE-OUTDIR-FINISH."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=964)
            outside_dir = tdir / "outside_area"
            outside_file = outside_dir / "escape.result.json"
            write_result_atomic(outside_file, result_doc, known_genome_ids=known_ids)

            # 1. Direct outside-out_dir result path MUST stop immediately on u1 finish (no u1.DONE, no DONE, u2 not run)
            out_direct = tdir / "run_outside_direct"
            runner_direct = LambdaRunner(
                adapter,
                out_direct,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran: list[str] = []

            def exec_outside(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran.append(unit.unit_id)
                if unit.unit_id == "u1":
                    return outside_file
                res_p = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            with self.assertRaisesRegex(BenchError, "returned result path outside output directory") as cm:
                runner_direct.run([WorkUnit("u1", "p1"), WorkUnit("u2", "p2")], exec_outside)
            self.assertEqual(ran, ["u1"])
            self.assertFalse((out_direct / "checkpoints" / "u1.DONE").exists())
            self.assertTrue((out_direct / "checkpoints" / "u1.FAILED").is_file())
            self.assertFalse((out_direct / "DONE").exists())
            self.assertTrue((out_direct / "FAILED").is_file())
            self.assertNotIn(str(outside_file), str(cm.exception))
            self.assertNotIn(str(outside_file), (out_direct / "FAILED").read_text(encoding="utf-8"))

            # 2. Traversal, escaping symlink, internal symlink, symlink dir, missing file, and directory
            def _make_escape_symlink(rdir: Path) -> Path:
                link = rdir / "escape_link.json"
                os.symlink(outside_file, link)
                return link

            def _make_internal_symlink(rdir: Path) -> Path:
                real = rdir / "real.result.json"
                write_result_atomic(real, result_doc, known_genome_ids=known_ids)
                link = rdir / "inner_link.json"
                os.symlink(real, link)
                return link

            def _make_dir_symlink(rdir: Path) -> Path:
                real_sub = rdir / "real_sub"
                real_file = real_sub / "u1.result.json"
                write_result_atomic(real_file, result_doc, known_genome_ids=known_ids)
                link_dir = rdir / "sub_link"
                os.symlink(real_sub, link_dir)
                return link_dir / "u1.result.json"

            def _make_dotdot_inside(rdir: Path) -> Path:
                real = rdir / "u1.result.json"
                write_result_atomic(real, result_doc, known_genome_ids=known_ids)
                return rdir / ".." / "results" / "u1.result.json"

            def _make_directory_path(rdir: Path) -> Path:
                sub = rdir / "not_a_file"
                sub.mkdir(parents=True, exist_ok=True)
                return sub

            cases = (
                ("dotdot_escape", lambda rdir: rdir / ".." / ".." / "outside_area" / "escape.result.json", "outside output directory"),
                ("dotdot_lexical", _make_dotdot_inside, "outside output directory"),
                ("escape_symlink", _make_escape_symlink, "outside output directory"),
                ("internal_symlink", _make_internal_symlink, "symlink result path"),
                ("symlink_parent_dir", _make_dir_symlink, "symlink result path"),
                ("missing_file", lambda rdir: rdir / "never_written.result.json", "missing or non-regular result path"),
                ("directory_path", _make_directory_path, "missing or non-regular result path"),
            )
            for label, path_builder, err_re in cases:
                with self.subTest(finish_case=label):
                    out_case = tdir / f"run_finish_{label}"
                    runner_case = LambdaRunner(
                        adapter,
                        out_case,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        db_path=db_file,
                        expected_db_sha256=db_sha,
                        known_genome_ids=known_ids,
                    )
                    with self.assertRaisesRegex(BenchError, err_re):
                        runner_case.run([WorkUnit("u1", "p1")], lambda u, e, rd, fn=path_builder: fn(rd))
                    self.assertFalse((out_case / "checkpoints" / "u1.DONE").exists())
                    self.assertTrue((out_case / "checkpoints" / "u1.FAILED").is_file())
                    self.assertFalse((out_case / "DONE").exists())
                    self.assertTrue((out_case / "FAILED").is_file())

            # 3. Known genome ID used as unit_id returning outside path is scrubbed from error and FAILED
            leaked_uid = sorted(known_ids)[0]
            out_scrub = tdir / "run_outside_scrub"
            runner_scrub = LambdaRunner(
                adapter,
                out_scrub,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "outside output directory") as cm_scrub:
                runner_scrub.run([WorkUnit(leaked_uid, "p1")], lambda u, e, rd: outside_file)
            self.assertNotIn(leaked_uid, str(cm_scrub.exception))
            self.assertIn("[genome_id]", str(cm_scrub.exception))
            self.assertNotIn(leaked_uid, (out_scrub / "FAILED").read_text(encoding="utf-8"))

    def test_rejects_tampered_outside_outdir_resume_mark(self):
        """Tampered checkpoint marks pointing outside out_dir or through a symlink are rejected on resume."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=965)
            outside_file = tdir / "outside.result.json"
            write_result_atomic(outside_file, result_doc, known_genome_ids=known_ids)
            outside_sha = sha256_file(outside_file)

            out_dir = tdir / "run_tampered_resume"
            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran: list[str] = []

            def exec_unit(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran.append(unit.unit_id)
                out_res = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                return out_res

            units = [WorkUnit("u1", {"part": 1})]
            s1 = runner.run(units, exec_unit)
            res_u1 = out_dir / "results" / "u1.result.json"
            orig_sha = sha256_file(res_u1)
            mark_path = out_dir / "checkpoints" / "u1.DONE"

            # Create symlink artifacts inside out_dir (outside results/ so clean rerun can finish after rejecting mark)
            escape_link = out_dir / "escape_link.json"
            os.symlink(outside_file, escape_link)
            escape_dir_link = out_dir / "escape_dir"
            os.symlink(tdir, escape_dir_link)
            inner_link = out_dir / "inner_link.json"
            os.symlink(res_u1, inner_link)

            base_header = (
                f"unit=u1\n"
                f"manifest_sha256={s1['manifest_sha256']}\n"
                f"payload_sha256={hash_unit_payload(units[0].payload)}\n"
            )
            tamper_cases = (
                ("relative_dotdot_outside", {"../outside.result.json": outside_sha}, True),
                ("absolute_outside", {outside_file.resolve().as_posix(): outside_sha}, True),
                ("symlink_escaping_outdir", {"escape_link.json": outside_sha}, True),
                ("symlink_dir_escaping_outdir", {"escape_dir/outside.result.json": outside_sha}, True),
                ("symlink_inside_outdir", {"inner_link.json": orig_sha}, False),
            )
            for label, forged_map, remove_real in tamper_cases:
                with self.subTest(tamper_case=label):
                    if remove_real and res_u1.exists():
                        res_u1.unlink()
                    forged_json = json.dumps(forged_map, sort_keys=True, separators=(",", ":"))
                    mark_path.write_text(
                        base_header + f"result_file_hashes={forged_json}\n",
                        encoding="utf-8",
                    )
                    ran.clear()
                    s_res = runner.run(units, exec_unit)
                    self.assertEqual(s_res["status"], "DONE")
                    self.assertEqual(s_res["units_executed"], 1)
                    self.assertEqual(s_res["units_skipped"], 0)
                    self.assertEqual(s_res["results_verified"], 1)
                    self.assertEqual(ran, ["u1"])
                    self.assertTrue(res_u1.is_file())
                    done_sums = _parse_done_sums(out_dir / "DONE")
                    self.assertEqual(set(done_sums.keys()), {"run-manifest.json", "results/u1.result.json"})
                    self.assertEqual(done_sums["results/u1.result.json"], orig_sha)

            # A symlink planted directly under results/ is also refused before DONE
            stray_link = out_dir / "results" / "stray_escape.json"
            os.symlink(outside_file, stray_link)
            with self.assertRaisesRegex(BenchError, "symlink found inside results directory"):
                runner.run(units, exec_unit)
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())

    def test_valid_resume_skips_and_done_matches_disk_files(self):
        """Untouched valid single-file and multi-file results skip cleanly on resume,
        and pre-DONE verification refuses missing, changed, or outside paths instead of silently dropping them."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=966)
            out_dir = tdir / "run_valid_skip"
            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran: list[str] = []

            def exec_multi(unit: WorkUnit, env: dict[str, str], rdir: Path):
                ran.append(unit.unit_id)
                if unit.unit_id == "u1":
                    p1 = rdir / "u1.result.json"
                    write_result_atomic(p1, result_doc, known_genome_ids=known_ids)
                    return p1
                p2a = rdir / "u2_a.result.json"
                p2b = rdir / "u2_b.result.json"
                write_result_atomic(p2a, result_doc, known_genome_ids=known_ids)
                write_result_atomic(p2b, result_doc, known_genome_ids=known_ids)
                return [p2a, p2b]

            units = [WorkUnit("u1", "p1"), WorkUnit("u2", "p2")]
            s1 = runner.run(units, exec_multi)
            self.assertEqual(s1["units_executed"], 2)
            self.assertEqual(s1["units_skipped"], 0)
            self.assertEqual(s1["results_verified"], 3)
            self.assertEqual(ran, ["u1", "u2"])

            # Untouched valid resume skips BOTH units cleanly and matches DONE to real disk files
            ran.clear()
            s2 = runner.run(units, exec_multi)
            self.assertEqual(s2["status"], "DONE")
            self.assertEqual(s2["units_executed"], 0)
            self.assertEqual(s2["units_skipped"], 2)
            self.assertEqual(s2["results_verified"], 3)
            self.assertEqual(ran, [])
            done_sums = _parse_done_sums(out_dir / "DONE")
            expected_rels = {
                "run-manifest.json",
                "results/u1.result.json",
                "results/u2_a.result.json",
                "results/u2_b.result.json",
            }
            self.assertEqual(set(done_sums.keys()), expected_rels)
            for rel in expected_rels - {"run-manifest.json"}:
                self.assertEqual(done_sums[rel], sha256_file(out_dir / rel))

            # Deleting one file of u2's multi-file result skips u1 and reruns u2
            (out_dir / "results" / "u2_b.result.json").unlink()
            ran.clear()
            s3 = runner.run(units, exec_multi)
            self.assertEqual(s3["units_skipped"], 1)
            self.assertEqual(s3["units_executed"], 1)
            self.assertEqual(s3["results_verified"], 3)
            self.assertEqual(ran, ["u2"])

            # Pre-DONE check never silently drops a missing, directory, or outside path in result_paths_to_verify
            with self.assertRaisesRegex(BenchError, "result_paths_to_verify path is missing or not a regular file"):
                runner.run(
                    units,
                    exec_multi,
                    result_paths_to_verify=[out_dir / "results" / "nonexistent.result.json"],
                )
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())

            verify_subdir = out_dir / "results" / "dir_not_a_file"
            verify_subdir.mkdir(exist_ok=True)
            with self.assertRaisesRegex(BenchError, "result_paths_to_verify path is missing or not a regular file"):
                runner.run(units, exec_multi, result_paths_to_verify=[verify_subdir])
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())
            verify_subdir.rmdir()

            outside_file = tdir / "outside_extra.result.json"
            write_result_atomic(outside_file, result_doc, known_genome_ids=known_ids)
            with self.assertRaisesRegex(BenchError, "result_paths_to_verify path lies outside output directory"):
                runner.run(units, exec_multi, result_paths_to_verify=[outside_file])
            self.assertFalse((out_dir / "DONE").exists())

            # Pre-DONE check refuses if a finished unit's result is deleted or changed before DONE is written
            for sabotage_kind, err_re in (
                ("delete", "expected result file is missing or not a regular file"),
                ("mutate", "expected result file SHA-256 differs from recorded checkpoint hash"),
            ):
                with self.subTest(pre_done_sabotage=sabotage_kind):
                    out_sab = tdir / f"run_sab_{sabotage_kind}"
                    runner_sab = LambdaRunner(
                        adapter,
                        out_sab,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        db_path=db_file,
                        expected_db_sha256=db_sha,
                        known_genome_ids=known_ids,
                    )

                    def exec_sabotage(unit: WorkUnit, env: dict[str, str], rdir: Path, kind=sabotage_kind) -> Path:
                        out_res = rdir / f"{unit.unit_id}.result.json"
                        write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                        if unit.unit_id == "u2":
                            p1 = rdir / "u1.result.json"
                            if kind == "delete":
                                p1.unlink()
                            else:
                                raw = p1.read_bytes()
                                p1.write_bytes(raw[:-1] + b" ")
                        return out_res

                    with self.assertRaisesRegex(BenchError, err_re):
                        runner_sab.run(units, exec_sabotage)
                    self.assertFalse((out_sab / "DONE").exists())
                    self.assertTrue((out_sab / "FAILED").is_file())

    def test_failure_paths_scrub_known_ids_and_leave_cause_and_context_empty(self):
        """All 10 failure places in LambdaRunner.run() raise a scrubbed BenchError
        outside every except block so str(exc), repr(exc), FAILED (where written),
        __cause__, and __context__ hold zero known genome IDs (Ruling 184 Finding 7;
        kills R188-CONTEXT-LEAK)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter = load_adapter("tbprofiler")
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=984)
            base_ids = set(synthetic_genome_ids(59, seed=984, prefix="syn_f7"))
            known_ids = base_ids | {dot_id}
            result_doc = _clean_result_doc(adapter, known_ids)
            db_file = tdir / "tbdb.bin"
            db_file.write_bytes(b"synthetic-r184-db")
            db_sha = hash_path_deterministic(db_file)

            def _assert_clean_bench_error(
                exc: BenchError,
                out_dir: Path,
                *,
                expected_step: str | None,
                leaked: str,
                expect_placeholder: bool = True,
            ) -> None:
                self.assertIsNone(exc.__cause__)
                self.assertIsNone(exc.__context__)
                self.assertNotIn(leaked, str(exc))
                self.assertNotIn(leaked, repr(exc))
                if expect_placeholder:
                    self.assertIn("[genome_id]", str(exc))
                if expected_step is not None:
                    self.assertFalse((out_dir / "DONE").exists())
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    self.assertIn(f"step={expected_step}\n", failed_text)
                    self.assertNotIn(leaked, failed_text)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", failed_text)

            # Place 1: unit_validate (bad unit_id containing dot_id, both before mkdir and in existing out_dir)
            out_bad_uid_new = tdir / "run_bad_uid_new"
            runner_bad_uid_new = LambdaRunner(
                xgb,
                out_bad_uid_new,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, r"unit at index 0") as cm_uid_new:
                runner_bad_uid_new.run([WorkUnit(f"dir/{dot_id}", "p1")], lambda u, e, rd: None)
            _assert_clean_bench_error(
                cm_uid_new.exception,
                out_bad_uid_new,
                expected_step=None,
                leaked=dot_id,
                expect_placeholder=False,
            )

            out_bad_uid_existing = tdir / "run_bad_uid_existing"
            out_bad_uid_existing.mkdir()
            runner_bad_uid_existing = LambdaRunner(
                xgb,
                out_bad_uid_existing,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, r"unit at index 0") as cm_uid_existing:
                runner_bad_uid_existing.run([WorkUnit(f"dir/{dot_id}", "p1")], lambda u, e, rd: None)
            _assert_clean_bench_error(
                cm_uid_existing.exception,
                out_bad_uid_existing,
                expected_step="unit_validate",
                leaked=dot_id,
                expect_placeholder=False,
            )

            # Place 2: output_dir_mkdir (out_dir is an existing regular file whose path holds dot_id)
            out_file = tdir / f"file_outdir_{dot_id}"
            out_file.write_text("existing regular file\n", encoding="utf-8")
            runner_mkdir = LambdaRunner(
                xgb,
                out_file,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "cannot create output directory") as cm_mkdir:
                runner_mkdir.run([], lambda u, e, rd: None)
            _assert_clean_bench_error(
                cm_mkdir.exception,
                out_file,
                expected_step=None,
                leaked=dot_id,
                expect_placeholder=False,
            )
            self.assertNotIn(str(out_file), str(cm_mkdir.exception))

            # Place 3: preflight (missing env_lock_path holding dot_id). The stop prints no part of the path, so it
            # holds no placeholder.
            out_pre = tdir / "run_preflight_scrub"
            runner_pre = LambdaRunner(
                xgb,
                out_pre,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                env_lock_path=tdir / f"missing_{dot_id}.lock",
                known_genome_ids=known_ids,
            )
            with self.assertRaises(BenchError) as cm_pre:
                runner_pre.run([], lambda u, e, rd: None)
            _assert_clean_bench_error(
                cm_pre.exception,
                out_pre,
                expected_step="preflight",
                leaked=dot_id,
                expect_placeholder=False,
            )

            # An env lock that is missing, is a directory, or has a last name part of 300 bytes stops with a text
            # that names the env lock and gives the error's type and plain reason alone, through a run and through
            # the CLI's --env-lock.
            ids_file = tdir / "known_ids_f7.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            lock_dir = tdir / f"lock_dir_{dot_id}"
            lock_dir.mkdir()
            long_lock = f"long_{dot_id}_"
            for lock_case, lock_path, reason in (
                ("missing", tdir / f"missing_{dot_id}.lock", "FileNotFoundError: No such file or directory"),
                ("directory", lock_dir, "IsADirectoryError: Is a directory"),
                ("long_name", tdir / (long_lock + "x" * (300 - len(long_lock))), "OSError: File name too long"),
            ):
                lock_stop = f"refused: env lock cannot be read ({reason})"
                for route in ("run", "cli"):
                    with self.subTest(env_lock=lock_case, route=route):
                        lock_out = tdir / f"env_lock_{lock_case}_{route}"
                        if route == "run":
                            lock_runner = LambdaRunner(
                                xgb,
                                lock_out,
                                split_scheme="lineage",
                                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                                offline=True,
                                env_lock_path=lock_path,
                                known_genome_ids=known_ids,
                            )
                            with self.assertRaises(BenchError) as cm_lock:
                                lock_runner.run([], lambda u, e, rd: None)
                            self.assertEqual(str(cm_lock.exception), lock_stop)
                        else:
                            err_buf, out_buf = io.StringIO(), io.StringIO()
                            with contextlib.redirect_stderr(err_buf), contextlib.redirect_stdout(out_buf):
                                rc = lambda_main([
                                    "--tool", "xgboost",
                                    "--out", str(lock_out),
                                    "--split-scheme", "lineage",
                                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                    "--known-ids", str(ids_file),
                                    "--offline",
                                    "--env-lock", str(lock_path),
                                    "--dry-run",
                                ])
                            self.assertEqual(rc, 1)
                            self.assertEqual(err_buf.getvalue(), f"run_lambda.py: {lock_stop}\n")
                            self.assertEqual(out_buf.getvalue(), "")
                        failed_text = (lock_out / "FAILED").read_text(encoding="utf-8")
                        self.assertEqual(failed_text, f"step=preflight\nerror={lock_stop}\n")
                        self.assertFalse((lock_out / "DONE").exists())

            # Place 4: manifest_resume_check (both manifest mismatch and unreadable manifest in dot_id dir)
            out_mcheck = tdir / f"run_mcheck_{dot_id}"
            runner_mcheck = LambdaRunner(
                xgb,
                out_mcheck,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )
            runner_mcheck.run([WorkUnit("u1", "p1")], lambda u, e, rd: None)
            with self.assertRaisesRegex(BenchError, "run-manifest.json differs") as cm_mdiff:
                runner_mcheck.run([WorkUnit("u1", "p_changed")], lambda u, e, rd: None)
            _assert_clean_bench_error(
                cm_mdiff.exception,
                out_mcheck,
                expected_step="manifest_resume_check",
                leaked=dot_id,
                expect_placeholder=False,
            )
            with mock.patch.object(
                Path,
                "read_bytes",
                side_effect=PermissionError(13, "Permission denied", str(out_mcheck / "run-manifest.json")),
            ):
                with self.assertRaises(BenchError) as cm_mread:
                    runner_mcheck.run([WorkUnit("u1", "p1")], lambda u, e, rd: None)
            _assert_clean_bench_error(
                cm_mread.exception,
                out_mcheck,
                expected_step="manifest_resume_check",
                leaked=dot_id,
            )

            # Place 5: resume_verify (unreadable recorded result file on resume inside dot_id dir)
            out_rver = tdir / f"run_rver_{dot_id}"
            runner_rver = LambdaRunner(
                adapter,
                out_rver,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )

            def exec_clean_res(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                res_p = rdir / "u1.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            runner_rver.run([WorkUnit("u1", "p1")], exec_clean_res)
            rver_res_path = (out_rver / "results" / "u1.result.json").resolve()
            real_sha_rver = sha256_file

            def fail_only_rver_result(path: Path) -> str:
                if Path(path).resolve() == rver_res_path:
                    raise PermissionError(13, "Permission denied", str(path))
                return real_sha_rver(path)

            with mock.patch(
                "scripts.bench.run_lambda.sha256_file",
                side_effect=fail_only_rver_result,
            ):
                with self.assertRaisesRegex(BenchError, "resume cannot read recorded result file") as cm_rver:
                    runner_rver.run([WorkUnit("u1", "p1")], exec_clean_res)
            _assert_clean_bench_error(
                cm_rver.exception,
                out_rver,
                expected_step="resume_verify:u1",
                leaked=dot_id,
                expect_placeholder=False,
            )

            # Place 6: unit execution failure (executor raises raw RuntimeError holding dot_id)
            out_unit = tdir / "run_unit_scrub"
            runner_unit = LambdaRunner(
                xgb,
                out_unit,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )
            with self.assertRaises(BenchError) as cm_unit:
                runner_unit.run(
                    [WorkUnit("u1", "p1")],
                    lambda u, e, rd: (_ for _ in ()).throw(RuntimeError(f"boom on {dot_id}")),
                )
            _assert_clean_bench_error(
                cm_unit.exception,
                out_unit,
                expected_step="unit:u1",
                leaked=dot_id,
            )
            self.assertNotIn(dot_id, (out_unit / "checkpoints" / "u1.FAILED").read_text(encoding="utf-8"))

            # Place 7 & Place 10: result_verify and done_verify paths
            for fail_call, step_name in ((2, "result_verify"), (3, "done_verify")):
                with self.subTest(scrub_step=step_name):
                    out_step = tdir / f"run_step_{step_name}"
                    runner_step = LambdaRunner(
                        xgb,
                        out_step,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        known_genome_ids=known_ids,
                    )
                    call_counter = {"n": 0}
                    real_sha = sha256_file

                    def spy_sha(path: Path, target_call=fail_call) -> str:
                        call_counter["n"] += 1
                        if call_counter["n"] == target_call:
                            raise OSError(f"read failed for {dot_id}")
                        return real_sha(path)

                    with mock.patch("scripts.bench.run_lambda.sha256_file", side_effect=spy_sha):
                        with self.assertRaises(BenchError) as cm_step:
                            runner_step.run([WorkUnit("u1", "p1")], exec_clean_res)
                    _assert_clean_bench_error(
                        cm_step.exception,
                        out_step,
                        expected_step=step_name,
                        leaked=dot_id,
                    )

            # Place 8: hygiene:run-manifest.json (manifest removed inside out_dir named with dot_id)
            out_man = tdir / f"run_man_{dot_id}"
            runner_man = LambdaRunner(
                xgb,
                out_man,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )

            def exec_drop_manifest(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                res_p = rdir / "u1.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                (out_man / "run-manifest.json").unlink()
                return res_p

            with self.assertRaises(BenchError) as cm_man:
                runner_man.run([WorkUnit("u1", "p1")], exec_drop_manifest)
            _assert_clean_bench_error(
                cm_man.exception,
                out_man,
                expected_step="hygiene:run-manifest.json",
                leaked=dot_id,
            )

            # Place 9: hygiene:<file> (unlisted top-level key count + bad format echoing dot_id scrubbed)
            out_unlisted = tdir / "run_unlisted_key"
            runner_unlisted = LambdaRunner(
                adapter,
                out_unlisted,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )

            def exec_unlisted_key(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                bad_doc = dict(result_doc)
                bad_doc[dot_id] = "unexpected_extra"
                p = rdir / "u1.result.json"
                p.write_text(json.dumps(bad_doc, sort_keys=True) + "\n", encoding="utf-8")
                return p

            with self.assertRaisesRegex(BenchError, r"1 unlisted top-level key\(s\)") as cm_unlisted:
                runner_unlisted.run([WorkUnit("u1", "p1")], exec_unlisted_key)
            _assert_clean_bench_error(
                cm_unlisted.exception,
                out_unlisted,
                expected_step="hygiene:u1.result.json",
                leaked=dot_id,
                expect_placeholder=False,
            )

            out_bad_fmt = tdir / "run_bad_fmt"
            runner_bad_fmt = LambdaRunner(
                adapter,
                out_bad_fmt,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )

            def exec_bad_format(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                bad_doc = dict(result_doc)
                bad_doc["format"] = dot_id
                p = rdir / "u1.result.json"
                p.write_text(json.dumps(bad_doc, sort_keys=True) + "\n", encoding="utf-8")
                return p

            with self.assertRaisesRegex(BenchError, "result format") as cm_bad_fmt:
                runner_bad_fmt.run([WorkUnit("u1", "p1")], exec_bad_format)
            _assert_clean_bench_error(
                cm_bad_fmt.exception,
                out_bad_fmt,
                expected_step="hygiene:u1.result.json",
                leaked=dot_id,
                expect_placeholder=False,
            )

        # Static guard: zero raise statements inside any except block in scripts/bench/run_lambda.py
        rl_tree = ast.parse((REPO_ROOT / "scripts" / "bench" / "run_lambda.py").read_text(encoding="utf-8"))
        raises_inside_except = [
            sub.lineno
            for node in ast.walk(rl_tree)
            if isinstance(node, ast.ExceptHandler)
            for sub in ast.walk(node)
            if isinstance(sub, ast.Raise)
        ]
        self.assertEqual(raises_inside_except, [])

    def test_resume_and_finish_verify_multi_results_unit_conflicts_copied_marks_and_outside_results(self):
        """Verifies multi-result resume, cross-unit path conflict refusal, copied mark rejection,
        and outside-results-dir validation (kills Ruling 184 Group 1: K18, K36, K24, K57, K50, K51)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=985)
            result_doc_alt = _clean_result_doc(adapter, known_ids, flip_first_call=True)

            def _make_runner(name: str) -> tuple[Path, LambdaRunner]:
                out_d = tdir / name
                return out_d, LambdaRunner(
                    adapter,
                    out_d,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    db_path=db_file,
                    expected_db_sha256=db_sha,
                    known_genome_ids=known_ids,
                )

            # 1. K18: 2 results with the first gone -> resume MUST rerun, restore p1, list both in DONE and hashes
            out_k18, runner_k18 = _make_runner("run_k18")
            ran_k18: list[str] = []

            def exec_two_results(unit: WorkUnit, env: dict[str, str], rdir: Path) -> list[Path]:
                ran_k18.append(unit.unit_id)
                p1 = rdir / "u1_first.result.json"
                p2 = rdir / "u1_second.result.json"
                write_result_atomic(p1, result_doc, known_genome_ids=known_ids)
                write_result_atomic(p2, result_doc_alt, known_genome_ids=known_ids)
                return [p1, p2]

            s1 = runner_k18.run([WorkUnit("u1", "p1")], exec_two_results)
            self.assertEqual(s1["units_executed"], 1)
            self.assertEqual(s1["units_skipped"], 0)
            self.assertEqual(s1["results_verified"], 2)
            p1_path = out_k18 / "results" / "u1_first.result.json"
            p2_path = out_k18 / "results" / "u1_second.result.json"
            mark_k18 = (out_k18 / "checkpoints" / "u1.DONE").read_text(encoding="utf-8")
            self.assertIn("results/u1_first.result.json", mark_k18)
            self.assertIn("results/u1_second.result.json", mark_k18)

            p1_path.unlink()
            self.assertFalse(p1_path.exists())
            self.assertTrue(p2_path.is_file())
            ran_k18.clear()
            s2 = runner_k18.run([WorkUnit("u1", "p1")], exec_two_results)
            self.assertEqual(s2["status"], "DONE")
            self.assertEqual(s2["units_skipped"], 0)
            self.assertEqual(s2["units_executed"], 1)
            self.assertEqual(s2["results_verified"], 2)
            self.assertEqual(ran_k18, ["u1"])
            self.assertTrue(p1_path.is_file())
            self.assertTrue(p2_path.is_file())
            done_k18 = _parse_done_sums(out_k18 / "DONE")
            self.assertEqual(
                set(done_k18.keys()),
                {"run-manifest.json", "results/u1_first.result.json", "results/u1_second.result.json"},
            )
            self.assertEqual(done_k18["results/u1_first.result.json"], sha256_file(p1_path))
            self.assertEqual(done_k18["results/u1_second.result.json"], sha256_file(p2_path))
            mark_k18_after = (out_k18 / "checkpoints" / "u1.DONE").read_text(encoding="utf-8")
            self.assertIn("results/u1_first.result.json", mark_k18_after)
            self.assertIn("results/u1_second.result.json", mark_k18_after)

            # 2. K36: 2 units overwrite the exact same path with different valid JSON bytes -> refused
            out_k36, runner_k36 = _make_runner("run_k36")

            def exec_same_path_conflict(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                shared = rdir / "shared.result.json"
                doc = result_doc if unit.unit_id == "u1" else result_doc_alt
                write_result_atomic(shared, doc, known_genome_ids=known_ids)
                return shared

            with self.assertRaisesRegex(BenchError, "conflicting SHA-256"):
                runner_k36.run([WorkUnit("u1", "p1"), WorkUnit("u2", "p2")], exec_same_path_conflict)
            self.assertFalse((out_k36 / "DONE").exists())
            self.assertTrue((out_k36 / "FAILED").is_file())
            self.assertFalse((out_k36 / "checkpoints" / "u2.DONE").exists())
            self.assertTrue((out_k36 / "checkpoints" / "u2.FAILED").is_file())

            # 3. K24 & K57: Mark copied from another unit (unit_a -> unit_b) MUST be rejected and rerun
            out_copy2, runner_copy2 = _make_runner("run_k24_k57_two")
            ran_copy2: list[str] = []

            def exec_named(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran_copy2.append(unit.unit_id)
                res_p = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            units_ab = [WorkUnit("unit_a", "same_payload"), WorkUnit("unit_b", "same_payload")]
            runner_copy2.run(units_ab, exec_named)
            mark_a_text = (out_copy2 / "checkpoints" / "unit_a.DONE").read_text(encoding="utf-8")
            self.assertIn("unit=unit_a\n", mark_a_text)
            (out_copy2 / "checkpoints" / "unit_b.DONE").write_text(mark_a_text, encoding="utf-8")
            ran_copy2.clear()
            s_ab = runner_copy2.run(units_ab, exec_named)
            self.assertEqual(s_ab["status"], "DONE")
            self.assertEqual(s_ab["units_skipped"], 1)
            self.assertEqual(s_ab["units_executed"], 1)
            self.assertEqual(ran_copy2, ["unit_b"])
            self.assertIn("unit=unit_b\n", (out_copy2 / "checkpoints" / "unit_b.DONE").read_text(encoding="utf-8"))

            out_copy1, runner_copy1 = _make_runner("run_k24_k57_one")
            ran_copy1: list[str] = []

            def exec_single_b(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran_copy1.append(unit.unit_id)
                res_p = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            unit_b_only = [WorkUnit("unit_b", "same_payload")]
            runner_copy1.run(unit_b_only, exec_single_b)
            orig_b_mark = (out_copy1 / "checkpoints" / "unit_b.DONE").read_text(encoding="utf-8")
            copied_foreign_unit_mark = orig_b_mark.replace("unit=unit_b\n", "unit=unit_a\n", 1)
            (out_copy1 / "checkpoints" / "unit_b.DONE").write_text(copied_foreign_unit_mark, encoding="utf-8")
            ran_copy1.clear()
            s_b1 = runner_copy1.run(unit_b_only, exec_single_b)
            self.assertEqual(s_b1["status"], "DONE")
            self.assertEqual(s_b1["units_skipped"], 0)
            self.assertEqual(s_b1["units_executed"], 1)
            self.assertEqual(ran_copy1, ["unit_b"])

            # 4. K50: Returned valid result JSON inside out_dir outside results/ passes validation,
            # counts in results_verified, and appears in DONE
            out_k50, runner_k50 = _make_runner("run_k50")
            ran_k50: list[str] = []

            def exec_custom_dir(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran_k50.append(unit.unit_id)
                custom_p = out_k50 / "custom_out" / "u1.json"
                write_result_atomic(custom_p, result_doc, known_genome_ids=known_ids)
                return custom_p

            s_k50 = runner_k50.run([WorkUnit("u1", "p1")], exec_custom_dir)
            self.assertEqual(s_k50["status"], "DONE")
            self.assertEqual(s_k50["units_executed"], 1)
            self.assertEqual(s_k50["results_verified"], 1)
            custom_file = out_k50 / "custom_out" / "u1.json"
            done_k50 = _parse_done_sums(out_k50 / "DONE")
            self.assertEqual(set(done_k50.keys()), {"run-manifest.json", "custom_out/u1.json"})
            self.assertEqual(done_k50["custom_out/u1.json"], sha256_file(custom_file))

            ran_k50.clear()
            s_k50_res = runner_k50.run([WorkUnit("u1", "p1")], exec_custom_dir)
            self.assertEqual(s_k50_res["units_skipped"], 1)
            self.assertEqual(s_k50_res["units_executed"], 0)
            self.assertEqual(s_k50_res["results_verified"], 1)
            self.assertEqual(ran_k50, [])

            # 5. K51: Returned file that is NOT a valid result schema MUST be refused before DONE
            for label, make_bad_path in (
                ("custom_out_bad_json", lambda out_d, rdir: out_d / "custom_out" / "bad.json"),
                ("results_dir_bad_json", lambda out_d, rdir: rdir / "bad.json"),
            ):
                with self.subTest(k51_case=label):
                    out_k51, runner_k51 = _make_runner(f"run_k51_{label}")

                    def exec_non_result(unit: WorkUnit, env: dict[str, str], rdir: Path, fn=make_bad_path, od=out_k51) -> Path:
                        bad_p = fn(od, rdir)
                        bad_p.parent.mkdir(parents=True, exist_ok=True)
                        bad_p.write_text('{"not_a_result": true}\n', encoding="utf-8")
                        return bad_p

                    with self.assertRaisesRegex(BenchError, "result format"):
                        runner_k51.run([WorkUnit("u1", "p1")], exec_non_result)
                    self.assertFalse((out_k51 / "DONE").exists())
                    self.assertTrue((out_k51 / "FAILED").is_file())

    def test_resume_reruns_unit_when_checkpoint_mark_is_broken_or_linked(self):
        """Verifies malformed, duplicate-key, extra-key, bad-hash, payload-drifted, and symlinked
        checkpoint marks force rerun (kills Ruling 184 Group 2: K21, K22, K23, K25, K26, K28)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=986)
            out_dir = tdir / "run_group2"
            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran: list[str] = []

            def exec_unit(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran.append(unit.unit_id)
                out_res = rdir / f"{unit.unit_id}.result.json"
                write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                return out_res

            units = [WorkUnit("u1", {"part": 1})]
            s_init = runner.run(units, exec_unit)
            self.assertEqual(s_init["status"], "DONE")
            mark_path = out_dir / "checkpoints" / "u1.DONE"
            valid_text = mark_path.read_text(encoding="utf-8")
            real_payload_sha = hash_unit_payload(units[0].payload)
            fake_payload_sha = ("0" if real_payload_sha[0] != "0" else "1") * 64

            base_header = (
                f"unit=u1\n"
                f"manifest_sha256={s_init['manifest_sha256']}\n"
                f"payload_sha256={real_payload_sha}\n"
            )
            text_cases = (
                ("k21_junk_line", valid_text + "junk_line\n"),
                ("k22_repeated_key", valid_text + "unit=u1\n"),
                (
                    "k25_changed_payload",
                    valid_text.replace(f"payload_sha256={real_payload_sha}\n", f"payload_sha256={fake_payload_sha}\n", 1),
                ),
                ("k26_extra_key", valid_text + "extra_field=1\n"),
                ("k28_int_hash", base_header + 'result_file_hashes={"results/u1.result.json":12345}\n'),
                ("k28_null_hash", base_header + 'result_file_hashes={"results/u1.result.json":null}\n'),
            )
            for label, bad_text in text_cases:
                with self.subTest(group2_case=label):
                    mark_path.write_text(bad_text, encoding="utf-8")
                    ran.clear()
                    s_res = runner.run(units, exec_unit)
                    self.assertEqual(s_res["status"], "DONE")
                    self.assertEqual(s_res["units_skipped"], 0)
                    self.assertEqual(s_res["units_executed"], 1)
                    self.assertEqual(ran, ["u1"])
                    self.assertEqual(mark_path.read_text(encoding="utf-8"), valid_text)

            # K23: Linked checkpoint mark -> rejected, symlink unlinked, rerun writes regular file, target intact
            target_mark = tdir / "real_mark_target.DONE"
            target_mark.write_text(valid_text, encoding="utf-8")
            mark_path.unlink()
            os.symlink(target_mark, mark_path)
            self.assertTrue(mark_path.is_symlink())
            ran.clear()
            s_link = runner.run(units, exec_unit)
            self.assertEqual(s_link["status"], "DONE")
            self.assertEqual(s_link["units_skipped"], 0)
            self.assertEqual(s_link["units_executed"], 1)
            self.assertEqual(ran, ["u1"])
            self.assertFalse(mark_path.is_symlink())
            self.assertTrue(mark_path.is_file())
            self.assertTrue(target_mark.is_file())
            self.assertEqual(target_mark.read_text(encoding="utf-8"), valid_text)

    def test_runner_keeps_linked_outdir_name_refuses_caller_links_and_clears_stale_marks(self):
        """Verifies symlinked output dirs, tuple result paths, caller symlink refusal, and
        checkpoint mark cleanup across failed/good reruns (kills Ruling 184 Group 3:
        K04, K54, K35, K17, K40, K31, K32)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter, known_ids, result_doc, db_file, db_sha = self._make_ruling182_fixture(tdir, seed=987)
            result_doc_alt = _clean_result_doc(adapter, known_ids, flip_first_call=True)

            # 1. K04, K54, K35: Output directory named through a symlink (clean run + resumed run)
            real_out = tdir / "real_out"
            real_out.mkdir()
            link_out = tdir / "link_out"
            os.symlink(real_out, link_out)
            runner_sym = LambdaRunner(
                adapter,
                link_out,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran_sym: list[str] = []

            def exec_via_link(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran_sym.append(unit.unit_id)
                via_link = link_out / "results" / "u1.json"
                write_result_atomic(via_link, result_doc, known_genome_ids=known_ids)
                return via_link

            s_sym1 = runner_sym.run([WorkUnit("u1", "p1")], exec_via_link)
            self.assertEqual(s_sym1["status"], "DONE")
            self.assertEqual(s_sym1["units_executed"], 1)
            self.assertEqual(s_sym1["units_skipped"], 0)
            self.assertEqual(s_sym1["results_verified"], 1)
            mark_sym_text = (real_out / "checkpoints" / "u1.DONE").read_text(encoding="utf-8")
            self.assertNotIn("link_out", mark_sym_text)
            self.assertNotIn("..", mark_sym_text)
            hashes_line = [ln for ln in mark_sym_text.splitlines() if ln.startswith("result_file_hashes=")][0]
            recorded_hashes = json.loads(hashes_line.split("=", 1)[1])
            self.assertEqual(list(recorded_hashes.keys()), ["results/u1.json"])
            self.assertEqual(recorded_hashes["results/u1.json"], sha256_file(real_out / "results" / "u1.json"))

            ran_sym.clear()
            s_sym2 = runner_sym.run([WorkUnit("u1", "p1")], exec_via_link)
            self.assertEqual(s_sym2["status"], "DONE")
            self.assertEqual(s_sym2["units_skipped"], 1)
            self.assertEqual(s_sym2["units_executed"], 0)
            self.assertEqual(s_sym2["results_verified"], 1)
            self.assertEqual(ran_sym, [])

            # 2. K17: Unit returns a tuple of 2 valid result paths (clean run + resumed run)
            out_tup = tdir / "run_k17_tuple"
            runner_tup = LambdaRunner(
                adapter,
                out_tup,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            ran_tup: list[str] = []

            def exec_tuple(unit: WorkUnit, env: dict[str, str], rdir: Path) -> tuple[Path, Path]:
                ran_tup.append(unit.unit_id)
                p1 = rdir / "u1_a.result.json"
                p2 = rdir / "u1_b.result.json"
                write_result_atomic(p1, result_doc, known_genome_ids=known_ids)
                write_result_atomic(p2, result_doc_alt, known_genome_ids=known_ids)
                return (p1, p2)

            s_tup1 = runner_tup.run([WorkUnit("u1", "p1")], exec_tuple)
            self.assertEqual(s_tup1["status"], "DONE")
            self.assertEqual(s_tup1["units_executed"], 1)
            self.assertEqual(s_tup1["results_verified"], 2)
            done_tup = _parse_done_sums(out_tup / "DONE")
            self.assertEqual(
                set(done_tup.keys()),
                {"run-manifest.json", "results/u1_a.result.json", "results/u1_b.result.json"},
            )
            tup_mark = (out_tup / "checkpoints" / "u1.DONE").read_text(encoding="utf-8")
            self.assertIn("results/u1_a.result.json", tup_mark)
            self.assertIn("results/u1_b.result.json", tup_mark)

            ran_tup.clear()
            s_tup2 = runner_tup.run([WorkUnit("u1", "p1")], exec_tuple)
            self.assertEqual(s_tup2["status"], "DONE")
            self.assertEqual(s_tup2["units_skipped"], 1)
            self.assertEqual(s_tup2["units_executed"], 0)
            self.assertEqual(s_tup2["results_verified"], 2)
            self.assertEqual(ran_tup, [])

            # 3. K40: Caller path in result_paths_to_verify that is a symlink inside out_dir -> refused
            out_k40 = tdir / "run_k40_caller_link"
            runner_k40 = LambdaRunner(
                adapter,
                out_k40,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )

            def exec_u1_clean(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                res_p = rdir / "u1.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            runner_k40.run([WorkUnit("u1", "p1")], exec_u1_clean)
            caller_link = out_k40 / "caller_link.json"
            os.symlink(out_k40 / "results" / "u1.result.json", caller_link)
            with self.assertRaisesRegex(BenchError, "result_paths_to_verify path is a symlink"):
                runner_k40.run([WorkUnit("u1", "p1")], exec_u1_clean, result_paths_to_verify=[caller_link])
            self.assertFalse((out_k40 / "DONE").exists())
            self.assertTrue((out_k40 / "FAILED").is_file())

            # 4. K31: Marks after a failed rerun -> checkpoints/u1.DONE MUST be absent while u1.FAILED exists
            out_k31 = tdir / "run_k31_failed_rerun"
            runner_k31 = LambdaRunner(
                adapter,
                out_k31,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            runner_k31.run([WorkUnit("u1", "p1")], exec_u1_clean)
            u_done_k31 = out_k31 / "checkpoints" / "u1.DONE"
            u_fail_k31 = out_k31 / "checkpoints" / "u1.FAILED"
            self.assertTrue(u_done_k31.is_file())
            (out_k31 / "results" / "u1.result.json").unlink()
            with self.assertRaises(BenchError):
                runner_k31.run(
                    [WorkUnit("u1", "p1")],
                    lambda u, e, rd: (_ for _ in ()).throw(RuntimeError("rerun failure")),
                )
            self.assertFalse(u_done_k31.exists())
            self.assertFalse(u_done_k31.is_symlink())
            self.assertTrue(u_fail_k31.is_file())
            self.assertFalse((out_k31 / "DONE").exists())
            self.assertTrue((out_k31 / "FAILED").is_file())

            # 5. K32: Marks after a good rerun -> checkpoints/u1.FAILED MUST be absent while u1.DONE exists
            out_k32 = tdir / "run_k32_good_rerun"
            runner_k32 = LambdaRunner(
                adapter,
                out_k32,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            u_done_k32 = out_k32 / "checkpoints" / "u1.DONE"
            u_fail_k32 = out_k32 / "checkpoints" / "u1.FAILED"
            with self.assertRaises(BenchError):
                runner_k32.run(
                    [WorkUnit("u1", "p1")],
                    lambda u, e, rd: (_ for _ in ()).throw(RuntimeError("initial failure")),
                )
            self.assertTrue(u_fail_k32.is_file())
            self.assertFalse(u_done_k32.exists())
            s_k32 = runner_k32.run([WorkUnit("u1", "p1")], exec_u1_clean)
            self.assertEqual(s_k32["status"], "DONE")
            self.assertEqual(s_k32["units_executed"], 1)
            self.assertFalse(u_fail_k32.exists())
            self.assertFalse(u_fail_k32.is_symlink())
            self.assertTrue(u_done_k32.is_file())
            self.assertTrue((out_k32 / "DONE").is_file())
            self.assertFalse((out_k32 / "FAILED").exists())

    def test_invalid_unit_id_names_position_not_raw_id_and_scrubs_cli_stderr(self):
        """Invalid unit_id errors name the unit strictly by position (index) with zero
        raw unit_id, zero listed genome IDs, empty __cause__/__context__, and 1-line CLI
        stderr without traceback (kills R188-UNIT-ID-RAW)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=1881)
            hyphen_id = "syn-bad-uid-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=1881, prefix="syn_uval"))
            known_ids = base_ids | {dot_id, hyphen_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            cases = (
                ("listed_dot_at_0", [WorkUnit(f"dir/{dot_id}", "p0")], 0, dot_id, f"dir/{dot_id}"),
                (
                    "listed_hyphen_at_1",
                    [WorkUnit("ok_unit", "p0"), WorkUnit(f"../{hyphen_id}", "p1")],
                    1,
                    hyphen_id,
                    f"../{hyphen_id}",
                ),
                (
                    "unlisted_token_at_1",
                    [WorkUnit("ok_unit", "p0"), WorkUnit("dir/unlisted_unit_secret", "p1")],
                    1,
                    "unlisted_unit_secret",
                    "dir/unlisted_unit_secret",
                ),
            )
            for label, bad_units, expected_idx, secret_tok, raw_uid in cases:
                with self.subTest(case=label):
                    # Before out_dir exists
                    out_fresh = tdir / f"fresh_{label}"
                    runner_fresh = LambdaRunner(
                        xgb,
                        out_fresh,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        known_genome_ids=known_ids,
                    )
                    with self.assertRaisesRegex(
                        BenchError,
                        rf"invalid unit_id.*unit at index {expected_idx}",
                    ) as cm_fresh:
                        runner_fresh.run(bad_units, lambda u, e, rd: None)
                    exc = cm_fresh.exception
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    for forbidden in (secret_tok, raw_uid):
                        self.assertNotIn(forbidden, str(exc))
                        self.assertNotIn(forbidden, repr(exc))
                    self.assertFalse(out_fresh.exists())

                    # When out_dir already exists with stale DONE -> DONE removed and scrubbed FAILED written
                    out_existing = tdir / f"existing_{label}"
                    out_existing.mkdir()
                    (out_existing / "DONE").write_text("stale\n", encoding="utf-8")
                    runner_existing = LambdaRunner(
                        xgb,
                        out_existing,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        known_genome_ids=known_ids,
                    )
                    with self.assertRaisesRegex(
                        BenchError,
                        rf"invalid unit_id.*unit at index {expected_idx}",
                    ) as cm_ex:
                        runner_existing.run(bad_units, lambda u, e, rd: None)
                    exc_ex = cm_ex.exception
                    self.assertIsNone(exc_ex.__cause__)
                    self.assertIsNone(exc_ex.__context__)
                    self.assertFalse((out_existing / "DONE").exists())
                    self.assertTrue((out_existing / "FAILED").is_file())
                    failed_text = (out_existing / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=unit_validate\n", failed_text)
                    self.assertIn(f"unit at index {expected_idx}", failed_text)
                    for forbidden in (secret_tok, raw_uid):
                        self.assertNotIn(forbidden, str(exc_ex))
                        self.assertNotIn(forbidden, repr(exc_ex))
                        self.assertNotIn(forbidden, failed_text)

            # CLI main() stderr check: 1 scrubbed line, zero listed IDs, zero traceback
            real_run = LambdaRunner.run
            cli_out = tdir / "cli_bad_uid"
            err_buf = io.StringIO()

            def run_with_bad_unit(self_runner, _units, executor, **kwargs):
                return real_run(
                    self_runner,
                    [WorkUnit("ok_unit", "p0"), WorkUnit(f"dir/{dot_id}", "p1")],
                    executor,
                    **kwargs,
                )

            with mock.patch.object(LambdaRunner, "run", new=run_with_bad_unit):
                with contextlib.redirect_stderr(err_buf):
                    rc = lambda_main([
                        "--tool", "xgboost",
                        "--out", str(cli_out),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--known-ids", str(ids_file),
                        "--offline",
                        "--dry-run",
                    ])
            stderr_text = err_buf.getvalue()
            self.assertEqual(rc, 1)
            self.assertNotIn("Traceback", stderr_text)
            self.assertEqual(len(stderr_text.strip().splitlines()), 1)
            self.assertIn("unit at index 1", stderr_text)
            self.assertNotIn(dot_id, stderr_text)

    def test_output_dir_file_collision_raises_scrubbed_bench_error_and_single_line_cli_stderr(self):
        """Passing an existing regular file whose path contains a listed genome ID as out_dir
        raises a scrubbed BenchError with zero raw path, empty __cause__/__context__, and 1
        scrubbed CLI stderr line without traceback."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=1882)
            base_ids = set(synthetic_genome_ids(8, seed=1882, prefix="syn_mk"))
            known_ids = base_ids | {dot_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            # 1. out_dir is an existing regular file whose path holds unlisted_tok and dot_id
            unlisted_tok = "UNLISTED_MKDIR_PATH_TOKEN_769"
            out_file = tdir / f"outdir_file_{unlisted_tok}_{dot_id}"
            out_file.write_text("not a directory\n", encoding="utf-8")
            out_sub_clash = tdir / f"outdir_sub_{unlisted_tok}_{dot_id}"
            forbidden_tokens = (
                dot_id,
                unlisted_tok,
                str(tdir),
                tdir.name,
                "outdir_file_",
                "outdir_sub_",
                str(out_file),
                str(out_sub_clash),
                "checkpoints",
                os.sep,
                "/",
            )

            runner = LambdaRunner(
                xgb,
                out_file,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "cannot create output directory") as cm:
                runner.run([], lambda u, e, rd: None)
            exc = cm.exception
            self.assertIsNone(exc.__cause__)
            self.assertIsNone(exc.__context__)
            for leaked in forbidden_tokens:
                self.assertNotIn(leaked, str(exc))
                self.assertNotIn(leaked, repr(exc))

            # 2. Existing out_dir whose checkpoints child is a regular file writes scrubbed FAILED
            out_sub_clash.mkdir()
            (out_sub_clash / "checkpoints").write_text("blocking file\n", encoding="utf-8")
            runner_sub = LambdaRunner(
                xgb,
                out_sub_clash,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                known_genome_ids=known_ids,
            )
            with self.assertRaisesRegex(BenchError, "cannot create output directory") as cm_sub:
                runner_sub.run([], lambda u, e, rd: None)
            self.assertIsNone(cm_sub.exception.__cause__)
            self.assertIsNone(cm_sub.exception.__context__)
            self.assertTrue((out_sub_clash / "FAILED").is_file())
            failed_sub = (out_sub_clash / "FAILED").read_text(encoding="utf-8")
            self.assertIn("step=output_dir_mkdir\n", failed_sub)
            self.assertIn("cannot create output directory", failed_sub)
            for leaked in forbidden_tokens:
                self.assertNotIn(leaked, str(cm_sub.exception))
                self.assertNotIn(leaked, repr(cm_sub.exception))
                self.assertNotIn(leaked, failed_sub)

            # 3. CLI main() in-process and subprocess -> rc 1, 1 scrubbed stderr line, zero traceback
            cli_argv = [
                "--tool", "xgboost",
                "--out", str(out_file),
                "--split-scheme", "lineage",
                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                "--known-ids", str(ids_file),
                "--offline",
                "--dry-run",
            ]
            err_buf = io.StringIO()
            with contextlib.redirect_stderr(err_buf):
                rc = lambda_main(cli_argv)
            stderr_inproc = err_buf.getvalue()
            self.assertEqual(rc, 1)
            self.assertNotIn("Traceback", stderr_inproc)
            self.assertEqual(len(stderr_inproc.strip().splitlines()), 1)
            self.assertIn("cannot create output directory", stderr_inproc)
            for leaked in forbidden_tokens:
                self.assertNotIn(leaked, stderr_inproc)

            proc = subprocess.run(
                [sys.executable, "-I", "-B", "scripts/bench/run_lambda.py", *cli_argv],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr)
            self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
            self.assertIn("cannot create output directory", proc.stderr)
            for leaked in forbidden_tokens:
                self.assertNotIn(leaked, proc.stderr)

    def test_unreadable_recorded_result_on_resume_raises_scrubbed_bench_error_and_single_line_cli_stderr(self):
        """An unreadable recorded result file on resume raises a scrubbed BenchError (never
        raw PermissionError/OSError) with empty __cause__/__context__, scrubbed FAILED, and
        1-line CLI stderr without traceback (kills R188-SHA256-UNREADABLE)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter = load_adapter("tbprofiler")
            dot_id = runtime_dot_id(seed=1883)
            base_ids = set(synthetic_genome_ids(59, seed=1883, prefix="syn_rsha"))
            known_ids = base_ids | {dot_id}
            result_doc = _clean_result_doc(adapter, known_ids)
            db_file = tdir / "tbdb.bin"
            db_file.write_bytes(b"synthetic-r188-db")
            db_sha = hash_path_deterministic(db_file)
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            out_dir = tdir / f"resume_unreadable_{dot_id}"
            runner = LambdaRunner(
                adapter,
                out_dir,
                split_scheme="lineage",
                time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                offline=True,
                db_path=db_file,
                expected_db_sha256=db_sha,
                known_genome_ids=known_ids,
            )
            units = [WorkUnit("u1", {"part": 1})]
            ran: list[str] = []

            def exec_u1(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                ran.append(unit.unit_id)
                res_p = rdir / "u1.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            s1 = runner.run(units, exec_u1)
            self.assertEqual(s1["status"], "DONE")
            res_u1 = out_dir / "results" / "u1.result.json"
            u_done = out_dir / "checkpoints" / "u1.DONE"
            p_sha = hash_unit_payload(units[0].payload)
            manifest_sha = s1["manifest_sha256"]

            def _check_unreadable_resume(sub_label: str) -> None:
                with self.subTest(unreadable_case=sub_label):
                    # Direct _verify_resume_mark call
                    with self.assertRaisesRegex(BenchError, "resume cannot read recorded result file") as cm_dir:
                        _verify_resume_mark(
                            u_done,
                            unit_id="u1",
                            manifest_sha=manifest_sha,
                            payload_sha=p_sha,
                            out_root=out_dir.resolve(),
                            known_genome_ids=known_ids,
                        )
                    self.assertIsNone(cm_dir.exception.__cause__)
                    self.assertIsNone(cm_dir.exception.__context__)
                    for leaked in (dot_id, str(res_u1)):
                        self.assertNotIn(leaked, str(cm_dir.exception))
                        self.assertNotIn(leaked, repr(cm_dir.exception))

                    # LambdaRunner.run() resume path
                    with self.assertRaisesRegex(BenchError, "resume cannot read recorded result file") as cm_run:
                        runner.run(units, exec_u1)
                    self.assertIsNone(cm_run.exception.__cause__)
                    self.assertIsNone(cm_run.exception.__context__)
                    self.assertFalse((out_dir / "DONE").exists())
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=resume_verify:u1\n", failed_text)
                    for leaked in (dot_id, str(res_u1)):
                        self.assertNotIn(leaked, str(cm_run.exception))
                        self.assertNotIn(leaked, repr(cm_run.exception))
                        self.assertNotIn(leaked, failed_text)

                    # CLI main() prints 1 scrubbed stderr line with zero traceback
                    real_run = LambdaRunner.run
                    err_buf = io.StringIO()

                    def resume_via_cli(self_runner, _units, _exec, **kwargs):
                        return real_run(self_runner, units, exec_u1, **kwargs)

                    with mock.patch.object(LambdaRunner, "run", new=resume_via_cli):
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main([
                                "--tool", "tbprofiler",
                                "--out", str(out_dir),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--db-path", str(db_file),
                                "--expected-db-sha256", db_sha,
                                "--dry-run",
                            ])
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, 1)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    for leaked in (dot_id, str(res_u1)):
                        self.assertNotIn(leaked, stderr_text)

            # 1. Unconditional simulated PermissionError (works identically even if CI runs as root)
            real_sha_unreadable = sha256_file
            res_u1_resolved = res_u1.resolve()

            def fail_only_recorded_result(path: Path) -> str:
                if Path(path).resolve() == res_u1_resolved:
                    raise PermissionError(13, "Permission denied", str(path))
                return real_sha_unreadable(path)

            with mock.patch(
                "scripts.bench.run_lambda.sha256_file",
                side_effect=fail_only_recorded_result,
            ):
                _check_unreadable_resume("mocked_permission_error")

            # 2. Real filesystem chmod 0o000 on recorded file and on results/ dir when non-root
            if hasattr(os, "geteuid") and os.geteuid() != 0:
                os.chmod(res_u1, 0o000)
                try:
                    _check_unreadable_resume("real_chmod_000_file")
                finally:
                    os.chmod(res_u1, 0o600)

                results_dir = out_dir / "results"
                os.chmod(results_dir, 0o000)
                try:
                    with self.assertRaisesRegex(BenchError, "resume cannot read recorded result file") as cm_dir_perm:
                        runner.run(units, exec_u1)
                    self.assertIsNone(cm_dir_perm.exception.__cause__)
                    self.assertIsNone(cm_dir_perm.exception.__context__)
                    for leaked in (dot_id, str(results_dir)):
                        self.assertNotIn(leaked, str(cm_dir_perm.exception))
                        self.assertNotIn(leaked, (out_dir / "FAILED").read_text(encoding="utf-8"))
                finally:
                    os.chmod(results_dir, 0o700)

            # 3. After permissions are restored, clean resume skips cleanly and deleted file still reruns
            ran.clear()
            s_ok = runner.run(units, exec_u1)
            self.assertEqual(s_ok["status"], "DONE")
            self.assertEqual(s_ok["units_skipped"], 1)
            self.assertEqual(s_ok["units_executed"], 0)
            self.assertEqual(ran, [])

            res_u1.unlink()
            ran.clear()
            s_del = runner.run(units, exec_u1)
            self.assertEqual(s_del["status"], "DONE")
            self.assertEqual(s_del["units_skipped"], 0)
            self.assertEqual(s_del["units_executed"], 1)
            self.assertEqual(ran, ["u1"])

    def test_cli_main_scrubs_unexpected_exception_to_single_stderr_line_without_traceback(self):
        """CLI main() catches unexpected Exception, BenchError, and KeyboardInterrupt from LambdaRunner or run(),
        scrubs known genome IDs, flattens newlines to 1 stderr line with zero traceback, falls back safely on
        empty-text errors without exposing ID-bearing class names, and returns 1 for Exception or 130 for
        KeyboardInterrupt."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            dot_id = runtime_dot_id(seed=1884)
            hyphen_id = "syn-cli-err-token-04"
            base_ids = set(synthetic_genome_ids(8, seed=1884, prefix="syn_main"))
            known_ids = base_ids | {dot_id, hyphen_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            argv = [
                "--tool", "xgboost",
                "--out", str(tdir / "cli_unexpected"),
                "--split-scheme", "lineage",
                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                "--known-ids", str(ids_file),
                "--offline",
                "--dry-run",
            ]

            def raise_multiline_runtime(self_runner, units, executor, **kwargs):
                raise RuntimeError(f"unexpected boom on {dot_id}\nsecond line with {hyphen_id}\r\nthird line")

            err_buf = io.StringIO()
            with mock.patch.object(LambdaRunner, "run", new=raise_multiline_runtime):
                with contextlib.redirect_stderr(err_buf):
                    rc = lambda_main(argv)
            stderr_text = err_buf.getvalue()
            self.assertEqual(rc, 1)
            self.assertNotIn("Traceback", stderr_text)
            self.assertEqual(len(stderr_text.strip().splitlines()), 1)
            self.assertNotIn(dot_id, stderr_text)
            self.assertNotIn(hyphen_id, stderr_text)
            self.assertIn("[genome_id]", stderr_text)

            # KeyboardInterrupt is scrubbed to 1 stderr line with exit code 130 and zero traceback
            def raise_interrupt(self_runner, units, executor, **kwargs):
                raise KeyboardInterrupt(f"user interrupt on {dot_id}")

            err_int = io.StringIO()
            with mock.patch.object(LambdaRunner, "run", new=raise_interrupt):
                with contextlib.redirect_stderr(err_int):
                    rc_int = lambda_main(argv)
            stderr_int = err_int.getvalue()
            self.assertEqual(rc_int, 130)
            self.assertNotIn("Traceback", stderr_int)
            self.assertEqual(len(stderr_int.strip().splitlines()), 1)
            self.assertTrue(stderr_int.startswith("run_lambda.py: refused: "))
            self.assertNotIn("refused: refused:", stderr_int.lower())
            self.assertNotIn(dot_id, stderr_int)
            self.assertIn("[genome_id]", stderr_int)

            # Empty-text errors straight into main() fall back to safe type names (never raw ID-bearing class names)
            glued_empty_bench_cls = type(f"Bench{dot_id}Empty", (BenchError,), {})
            glued_refused_bench_cls = type(f"Bench{dot_id}RefusedOnly", (BenchError,), {})
            empty_cases = (
                ("empty_runtime_error", RuntimeError(""), "run_lambda.py: refused: RuntimeError"),
                ("blank_value_error", ValueError(" \t "), "run_lambda.py: refused: ValueError"),
                ("empty_bench_error", BenchError(""), "run_lambda.py: refused: BenchError"),
                ("glued_id_empty_bench_error", glued_empty_bench_cls(""), "run_lambda.py: refused: error"),
                (
                    "glued_id_refused_only_bench_error",
                    glued_refused_bench_cls("refused:   "),
                    "run_lambda.py: refused: error",
                ),
            )
            for label, exc_obj, expected_line in empty_cases:
                with self.subTest(empty_main_case=label):
                    err_empty = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", side_effect=exc_obj):
                        with contextlib.redirect_stderr(err_empty):
                            rc_empty = lambda_main(argv)
                    stderr_empty = err_empty.getvalue()
                    self.assertEqual(rc_empty, 1)
                    self.assertNotIn("Traceback", stderr_empty)
                    self.assertEqual(stderr_empty.strip().splitlines(), [expected_line])
                    self.assertNotIn(dot_id, stderr_empty)
                    self.assertNotIn(hyphen_id, stderr_empty)

            # An OSError that holds a path, straight into main(), prints its type and plain reason alone.
            secret_path = str(tdir / f"secret_{dot_id}" / "locked.bin")
            with self.subTest(main_os_error="path in the error"):
                err_os = io.StringIO()
                with mock.patch.object(
                    LambdaRunner, "run", side_effect=PermissionError(13, "Permission denied", secret_path)
                ):
                    with contextlib.redirect_stderr(err_os):
                        rc_os = lambda_main(argv)
                stderr_os = err_os.getvalue()
                self.assertEqual(rc_os, 1)
                self.assertEqual(
                    stderr_os.strip().splitlines(), ["run_lambda.py: refused: PermissionError: Permission denied"]
                )
                for part in (secret_path, str(tdir), f"secret_{dot_id}", "locked.bin", dot_id):
                    self.assertNotIn(part, stderr_os)

    def test_disk_io_failures_on_all_nine_paths_raise_scrubbed_bench_error_without_path_or_context(self):
        """OSError at each disk-I/O site in run_lambda.py (including writes inside inner
        except handlers) raises a scrubbed BenchError with type + strerror alone, zero
        listed IDs or raw paths, empty __cause__ and __context__, best-effort FAILED,
        and 1-line CLI stderr with no traceback and no double refused prefix."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter = load_adapter("tbprofiler")
            dot_id = runtime_dot_id(seed=1901)
            unlisted_tok = "unlisted_path_secret"
            base_ids = set(synthetic_genome_ids(59, seed=1901, prefix="syn_dio"))
            known_ids = base_ids | {dot_id}
            result_doc = _clean_result_doc(adapter, known_ids)
            db_file = tdir / "tbdb.bin"
            db_file.write_bytes(b"synthetic-disk-io-db")
            db_sha = hash_path_deterministic(db_file)
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            units = [WorkUnit("u1", {"part": 1})]
            real_write_atomic = _write_atomic
            real_is_symlink = Path.is_symlink
            real_unlink = Path.unlink
            real_run = LambdaRunner.run

            def exec_clean(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                res_p = rdir / "u1.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            def exec_boom(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                raise RuntimeError(f"unit boom on {dot_id} and {unlisted_tok}")

            def _make_runner(out_dir: Path, *, env_lock: Path | None = None) -> LambdaRunner:
                return LambdaRunner(
                    adapter,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    db_path=db_file,
                    expected_db_sha256=db_sha,
                    env_lock_path=env_lock,
                    known_genome_ids=known_ids,
                )

            def _verify_case(
                case_name: str,
                setup_fn,
                patch_factory,
                case_executor,
                *,
                expect_failed_file: bool,
                env_lock: Path | None = None,
            ) -> None:
                with self.subTest(disk_io_case=case_name):
                    # 1. Direct LambdaRunner.run() check
                    out_direct = tdir / f"direct_{case_name}_{unlisted_tok}_{dot_id}"
                    runner_direct = _make_runner(out_direct, env_lock=env_lock)
                    setup_fn(runner_direct, out_direct)
                    hits_direct = {"n": 0}
                    with patch_factory(runner_direct, out_direct, hits_direct):
                        with self.assertRaises(BenchError) as cm:
                            runner_direct.run(units, case_executor)
                    self.assertGreaterEqual(hits_direct["n"], 1, f"{case_name} hook did not fire")
                    exc = cm.exception
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    exc_str = str(exc)
                    exc_repr = repr(exc)
                    self.assertIn("PermissionError", exc_str)
                    self.assertIn("Permission denied", exc_str)
                    for leaked in (dot_id, unlisted_tok, str(out_direct), out_direct.name):
                        self.assertNotIn(leaked, exc_str)
                        self.assertNotIn(leaked, exc_repr)
                    if expect_failed_file:
                        self.assertTrue((out_direct / "FAILED").is_file())
                        failed_text = (out_direct / "FAILED").read_text(encoding="utf-8")
                        for leaked in (dot_id, unlisted_tok, str(out_direct), out_direct.name):
                            self.assertNotIn(leaked, failed_text)
                    else:
                        self.assertFalse((out_direct / "FAILED").exists())

                    # 2. CLI main() check through real LambdaRunner.run()
                    out_cli = tdir / f"cli_{case_name}_{unlisted_tok}_{dot_id}"
                    runner_cli_seed = _make_runner(out_cli, env_lock=env_lock)
                    setup_fn(runner_cli_seed, out_cli)
                    hits_cli = {"n": 0}
                    cli_argv = [
                        "--tool", "tbprofiler",
                        "--out", str(out_cli),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--known-ids", str(ids_file),
                        "--offline",
                        "--db-path", str(db_file),
                        "--expected-db-sha256", db_sha,
                        "--dry-run",
                    ]
                    if env_lock is not None:
                        cli_argv.extend(["--env-lock", str(env_lock)])

                    def passthrough_run(self_runner, _u, executor=None, **kwargs):
                        return real_run(self_runner, units, case_executor, **kwargs)

                    err_buf = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", new=passthrough_run):
                        with patch_factory(runner_cli_seed, out_cli, hits_cli):
                            with contextlib.redirect_stderr(err_buf):
                                rc = lambda_main(cli_argv)
                    self.assertGreaterEqual(hits_cli["n"], 1, f"{case_name} CLI hook did not fire")
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, 1)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertIn("PermissionError", stderr_text)
                    self.assertIn("Permission denied", stderr_text)
                    for leaked in (dot_id, unlisted_tok, str(out_cli), out_cli.name):
                        self.assertNotIn(leaked, stderr_text)

            # Case 1: _verify_resume_mark u_done.is_symlink() raises OSError
            def setup_completed(r: LambdaRunner, od: Path) -> None:
                r.run(units, exec_clean)

            def patch_resume_mark_stat(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r._unit_done("u1")

                def fake_is_symlink(path_self: Path) -> bool:
                    if path_self == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path_self))
                    return real_is_symlink(path_self)

                return mock.patch.object(Path, "is_symlink", fake_is_symlink)

            _verify_case("resume_mark_stat", setup_completed, patch_resume_mark_stat, exec_clean, expect_failed_file=True)

            # Case 2: _write_atomic(self.failed_path, ...) inside preflight except handler raises OSError
            missing_lock = tdir / f"missing_{unlisted_tok}_{dot_id}.lock"

            def patch_run_failed_write(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r.failed_path

                def fake_write(path: Path, data: bytes) -> None:
                    if path == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path))
                    return real_write_atomic(path, data)

                return mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=fake_write)

            _verify_case(
                "run_failed_write",
                lambda r, od: None,
                patch_run_failed_write,
                exec_clean,
                expect_failed_file=False,
                env_lock=missing_lock,
            )

            # Case 3: _write_atomic(self.manifest_path, manifest_bytes) raises OSError
            def patch_manifest_write(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r.manifest_path

                def fake_write(path: Path, data: bytes) -> None:
                    if path == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path))
                    return real_write_atomic(path, data)

                return mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=fake_write)

            _verify_case("manifest_write", lambda r, od: None, patch_manifest_write, exec_clean, expect_failed_file=True)

            # Case 4: self.failed_path.unlink() raises OSError
            def setup_stale_failed(r: LambdaRunner, od: Path) -> None:
                od.mkdir(parents=True, exist_ok=True)
                (od / "FAILED").write_text("step=prior\nerror=old\n", encoding="utf-8")

            def patch_stale_failed_unlink(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r.failed_path

                def fake_unlink(path_self: Path, *args, **kwargs) -> None:
                    if path_self == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path_self))
                    return real_unlink(path_self, *args, **kwargs)

                return mock.patch.object(Path, "unlink", fake_unlink)

            _verify_case("stale_failed_unlink", setup_stale_failed, patch_stale_failed_unlink, exec_clean, expect_failed_file=True)

            # Case 5: stale u_done.unlink() raises OSError
            def setup_stale_u_done(r: LambdaRunner, od: Path) -> None:
                r.run(units, exec_clean)
                (od / "results" / "u1.result.json").unlink()

            def patch_stale_unit_done_unlink(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r._unit_done("u1")

                def fake_unlink(path_self: Path, *args, **kwargs) -> None:
                    if path_self == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path_self))
                    return real_unlink(path_self, *args, **kwargs)

                return mock.patch.object(Path, "unlink", fake_unlink)

            _verify_case("stale_unit_done_unlink", setup_stale_u_done, patch_stale_unit_done_unlink, exec_clean, expect_failed_file=True)

            # Case 6: _append_timing_row inside unit except handler raises OSError
            def patch_unit_fail_timing_append(r: LambdaRunner, od: Path, hits: dict[str, int]):
                def fake_append(tp: Path, row: dict[str, object]) -> None:
                    hits["n"] += 1
                    raise PermissionError(13, "Permission denied", str(tp))

                return mock.patch("scripts.bench.run_lambda._append_timing_row", side_effect=fake_append)

            _verify_case("unit_fail_timing_append", lambda r, od: None, patch_unit_fail_timing_append, exec_boom, expect_failed_file=True)

            # Case 7: _write_atomic(u_fail, ...) inside unit except handler raises OSError
            def patch_unit_fail_mark_write(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r._unit_failed("u1")

                def fake_write(path: Path, data: bytes) -> None:
                    if path == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path))
                    return real_write_atomic(path, data)

                return mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=fake_write)

            _verify_case("unit_fail_mark_write", lambda r, od: None, patch_unit_fail_mark_write, exec_boom, expect_failed_file=True)

            # Case 8: _write_atomic(u_done, ...) after unit success raises OSError
            def patch_unit_done_mark_write(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r._unit_done("u1")

                def fake_write(path: Path, data: bytes) -> None:
                    if path == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path))
                    return real_write_atomic(path, data)

                return mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=fake_write)

            _verify_case("unit_done_mark_write", lambda r, od: None, patch_unit_done_mark_write, exec_clean, expect_failed_file=True)

            # Case 9: _write_atomic(self.done_path, ...) raises OSError
            def patch_run_done_write(r: LambdaRunner, od: Path, hits: dict[str, int]):
                target = r.done_path

                def fake_write(path: Path, data: bytes) -> None:
                    if path == target:
                        hits["n"] += 1
                        raise PermissionError(13, "Permission denied", str(path))
                    return real_write_atomic(path, data)

                return mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=fake_write)

            _verify_case("run_done_write", lambda r, od: None, patch_run_done_write, exec_clean, expect_failed_file=True)

            # Real read-only out_dir (non-root POSIX): best-effort FAILED write skips cleanly
            if hasattr(os, "geteuid") and os.geteuid() != 0:
                ro_out = tdir / f"ro_outdir_{unlisted_tok}_{dot_id}"
                ro_out.mkdir()
                (ro_out / "checkpoints").mkdir()
                (ro_out / "results").mkdir()
                (ro_out / "logs").mkdir()
                os.chmod(ro_out, 0o500)
                try:
                    runner_ro = _make_runner(ro_out)
                    with self.assertRaises(BenchError) as cm_ro:
                        runner_ro.run(units, exec_clean)
                    self.assertIsNone(cm_ro.exception.__cause__)
                    self.assertIsNone(cm_ro.exception.__context__)
                    self.assertIn("PermissionError", str(cm_ro.exception))
                    for leaked in (dot_id, unlisted_tok, str(ro_out), ro_out.name):
                        self.assertNotIn(leaked, str(cm_ro.exception))
                        self.assertNotIn(leaked, repr(cm_ro.exception))
                finally:
                    os.chmod(ro_out, 0o700)

    def test_known_ids_loader_redacts_file_path_across_all_error_cases(self):
        """load_known_ids_file() and CLI main() never echo the --known-ids file path on
        missing file, non-regular/broken-symlink path, unreadable/invalid-UTF-8 file,
        empty file, invalid JSON, bad JSON shape, or zero-ID file."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            dot_id = runtime_dot_id(seed=1902)
            path_secret = "secret_known_ids_path_tok"
            out_dir = tdir / "cli_out_known_ids"

            missing_path = tdir / f"missing_{path_secret}_{dot_id}.txt"
            dir_path = tdir / f"dir_{path_secret}_{dot_id}"
            dir_path.mkdir()
            broken_link = tdir / f"broken_link_{path_secret}_{dot_id}.txt"
            os.symlink(tdir / f"nonexistent_target_{dot_id}.txt", broken_link)
            bad_utf8_path = tdir / f"bad_utf8_{path_secret}_{dot_id}.txt"
            bad_utf8_path.write_bytes(b"\xff\xfe\xfd\x80")
            unreadable_path = tdir / f"unreadable_{path_secret}_{dot_id}.txt"
            unreadable_path.write_text("syn_ok_0001\n", encoding="utf-8")
            empty_path = tdir / f"empty_{path_secret}_{dot_id}.txt"
            empty_path.write_text("   \n\t\n", encoding="utf-8")
            bad_json_path = tdir / f"bad_json_{path_secret}_{dot_id}.json"
            bad_json_path.write_text("{broken json\n", encoding="utf-8")
            bad_shape_json_path = tdir / f"bad_shape_{path_secret}_{dot_id}.json"
            bad_shape_json_path.write_text('{"other": 1}\n', encoding="utf-8")
            zero_ids_path = tdir / f"zero_ids_{path_secret}_{dot_id}.txt"
            zero_ids_path.write_text("# comment only\n", encoding="utf-8")

            cases = (
                ("missing_file", missing_path, "not found", None),
                ("directory_non_regular", dir_path, "not found", None),
                ("broken_symlink", broken_link, "not found", None),
                ("invalid_utf8", bad_utf8_path, "valid UTF-8", None),
                (
                    "unreadable_oserror",
                    unreadable_path,
                    "cannot be read",
                    lambda p: mock.patch.object(
                        Path,
                        "read_text",
                        side_effect=PermissionError(13, "Permission denied", str(p)),
                    ),
                ),
                ("empty_file", empty_path, "is empty", None),
                ("invalid_json", bad_json_path, "invalid JSON", None),
                ("bad_json_shape", bad_shape_json_path, "must hold 'genomes' list", None),
                ("zero_ids", zero_ids_path, "zero genome IDs", None),
            )
            for label, bad_path, expected_re, patcher in cases:
                with self.subTest(known_ids_case=label):
                    ctx = patcher(bad_path) if patcher is not None else contextlib.nullcontext()
                    with ctx:
                        with self.assertRaisesRegex(BenchError, expected_re) as cm:
                            load_known_ids_file(bad_path)
                    exc = cm.exception
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    for leaked in (dot_id, path_secret, str(bad_path), bad_path.name):
                        self.assertNotIn(leaked, str(exc))
                        self.assertNotIn(leaked, repr(exc))

                    err_buf = io.StringIO()
                    ctx_cli = patcher(bad_path) if patcher is not None else contextlib.nullcontext()
                    with ctx_cli:
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_dir),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(bad_path),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, 1)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    for leaked in (dot_id, path_secret, str(bad_path), bad_path.name):
                        self.assertNotIn(leaked, stderr_text)

            if hasattr(os, "geteuid") and os.geteuid() != 0:
                os.chmod(unreadable_path, 0o000)
                try:
                    with self.assertRaisesRegex(BenchError, "cannot be read") as cm_perm:
                        load_known_ids_file(unreadable_path)
                    self.assertIsNone(cm_perm.exception.__cause__)
                    self.assertIsNone(cm_perm.exception.__context__)
                    for leaked in (dot_id, path_secret, str(unreadable_path), unreadable_path.name):
                        self.assertNotIn(leaked, str(cm_perm.exception))
                        self.assertNotIn(leaked, repr(cm_perm.exception))
                finally:
                    os.chmod(unreadable_path, 0o600)

    def test_cli_parser_error_prints_single_fixed_line_without_repeating_arguments(self):
        """CLI argparse errors exit 2 with one fixed stderr line repeating zero argument
        values (including when a listed genome ID is passed to --tool or another flag)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            dot_id = runtime_dot_id(seed=1903)
            hyphen_id = "syn-cli-arg-token-03"
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text(f"{dot_id}\n{hyphen_id}\n", encoding="utf-8")

            bad_invocations = (
                (
                    "listed_dot_id_as_tool",
                    dot_id,
                    [
                        "--tool", dot_id,
                        "--out", str(tdir / "out_a"),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--known-ids", str(ids_file),
                        "--dry-run",
                    ],
                ),
                (
                    "listed_hyphen_id_as_tool",
                    hyphen_id,
                    [
                        "--tool", hyphen_id,
                        "--out", str(tdir / "out_b"),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--known-ids", str(ids_file),
                        "--dry-run",
                    ],
                ),
                (
                    "unknown_flag_with_listed_id",
                    dot_id,
                    [
                        "--tool", "xgboost",
                        "--out", str(tdir / "out_c"),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        f"--unexpected-{dot_id}",
                    ],
                ),
            )
            for label, secret_id, argv in bad_invocations:
                with self.subTest(parse_case=label):
                    err_buf = io.StringIO()
                    with contextlib.redirect_stderr(err_buf):
                        with self.assertRaises(SystemExit) as cm:
                            lambda_main(argv)
                    self.assertEqual(cm.exception.code, 2)
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(stderr_text, "run_lambda.py: refused: invalid command-line arguments\n")
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertNotIn(secret_id, stderr_text)
                    self.assertNotIn("usage:", stderr_text.lower())
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertNotIn("refused: refused:", stderr_text.lower())

            # Subprocess check for invalid --tool carrying a listed ID
            proc = subprocess.run(
                [
                    sys.executable, "-I", "-B", "scripts/bench/run_lambda.py",
                    "--tool", dot_id,
                    "--out", str(tdir / "out_sub"),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--dry-run",
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 2)
            self.assertEqual(proc.stderr, "run_lambda.py: refused: invalid command-line arguments\n")
            self.assertNotIn(dot_id, proc.stderr)
            self.assertNotIn("Traceback", proc.stderr)

    def test_cli_main_avoids_duplicate_refused_prefix(self):
        """CLI main() emits a single 'run_lambda.py: refused: ' prefix even when the
        caught BenchError message already begins with 'refused:' (in any case)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("syn_ref_0001\nsyn_ref_0002\n", encoding="utf-8")

            # 1. Real refusal from runner (output directory inside repository root)
            err_repo = io.StringIO()
            with contextlib.redirect_stderr(err_repo):
                rc_repo = lambda_main([
                    "--tool", "xgboost",
                    "--out", str(REPO_ROOT / "refused_probe_dir"),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ])
            stderr_repo = err_repo.getvalue()
            self.assertEqual(rc_repo, 1)
            self.assertEqual(len(stderr_repo.strip().splitlines()), 1)
            self.assertTrue(stderr_repo.startswith("run_lambda.py: refused: "))
            self.assertNotIn("refused: refused:", stderr_repo.lower())
            self.assertNotIn("Traceback", stderr_repo)

            # 2. Explicit BenchError messages starting with lowercase/mixed-case "refused:"
            argv = [
                "--tool", "xgboost",
                "--out", str(tdir / "cli_refused_case"),
                "--split-scheme", "lineage",
                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                "--known-ids", str(ids_file),
                "--offline",
                "--dry-run",
            ]
            for raw_err in ("refused: manifest mismatch", "REFUSED: pinned digest missing", "Refused: blocked"):
                with self.subTest(raw_err=raw_err):
                    err_buf = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", side_effect=BenchError(raw_err)):
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main(argv)
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, 1)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertNotIn("Traceback", stderr_text)

    def test_cli_unit_failure_flattens_two_line_error_to_single_scrubbed_stderr_line(self):
        """A unit failing with a 2-line error through CLI main() prints exactly 1 scrubbed
        stderr line with zero listed IDs, zero traceback, and no duplicate refused prefix
        (independent TA4 guard on the unit-failure path)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            dot_id = runtime_dot_id(seed=1904)
            hyphen_id = "syn-two-line-unit-04"
            base_ids = set(synthetic_genome_ids(8, seed=1904, prefix="syn_ta4"))
            known_ids = base_ids | {dot_id, hyphen_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            out_dir = tdir / "cli_two_line_unit"
            real_run = LambdaRunner.run

            def run_two_line_failing_unit(self_runner, _units, executor=None, **kwargs):
                def fail_two_lines(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                    raise RuntimeError(f"first line on {dot_id}\nsecond line on {hyphen_id}")

                return real_run(self_runner, [WorkUnit("u1", "p1")], fail_two_lines, **kwargs)

            err_buf = io.StringIO()
            with mock.patch.object(LambdaRunner, "run", new=run_two_line_failing_unit):
                with contextlib.redirect_stderr(err_buf):
                    rc = lambda_main([
                        "--tool", "xgboost",
                        "--out", str(out_dir),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--known-ids", str(ids_file),
                        "--offline",
                        "--dry-run",
                    ])
            stderr_text = err_buf.getvalue()
            self.assertEqual(rc, 1)
            self.assertNotIn("Traceback", stderr_text)
            self.assertEqual(len(stderr_text.strip().splitlines()), 1)
            self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
            self.assertNotIn("refused: refused:", stderr_text.lower())
            self.assertIn("first line", stderr_text)
            self.assertIn("second line", stderr_text)
            self.assertIn("[genome_id]", stderr_text)
            self.assertNotIn(dot_id, stderr_text)
            self.assertNotIn(hyphen_id, stderr_text)
            for sentinel in (out_dir / "FAILED", out_dir / "checkpoints" / "u1.FAILED"):
                self.assertTrue(sentinel.is_file())
                stext = sentinel.read_text(encoding="utf-8")
                self.assertNotIn(dot_id, stext)
                self.assertNotIn(hyphen_id, stext)

    def test_bench_error_inside_except_blocks_clears_context_and_traceback(self):
        """A BenchError raised inside an except handler (unit failure timing append or
        preflight FAILED write) is rebuilt fresh after LambdaRunner.run() closes its
        try/except block rather than passed through with the outer exception chained,
        so __cause__, __context__, str(exc), and the formatted traceback hold zero
        listed genome IDs."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=1931)
            hyphen_id = "syn-ctx-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=1931, prefix="syn_ctx"))
            known_ids = base_ids | {dot_id, hyphen_id}

            def _make_runner(name: str, *, env_lock: Path | None = None) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    tdir / name,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    env_lock_path=env_lock,
                    known_genome_ids=known_ids,
                )

            def _assert_fresh_clean_bench_error(exc: BenchError) -> None:
                self.assertIsNone(exc.__cause__)
                self.assertIsNone(exc.__context__)
                tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                self.assertNotIn("During handling of the above exception", tb_text)
                for leaked in (dot_id, hyphen_id):
                    self.assertNotIn(leaked, str(exc))
                    self.assertNotIn(leaked, repr(exc))
                    self.assertNotIn(leaked, tb_text)

            # 1a. Unit failure except block: executor raises RuntimeError holding listed IDs,
            # and _append_timing_row raises BenchError (real repo-root refusal AND listed-ID message).
            def exec_boom(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                raise RuntimeError(f"executor boom on {dot_id} and {hyphen_id}")

            with self.subTest(case="unit_except_timing_append_repo_root_refusal"):
                runner_repo_timing = _make_runner("ctx_unit_repo_timing")
                runner_repo_timing.timing_path = REPO_ROOT / "bad_timing_ctx.tsv"
                with self.assertRaisesRegex(BenchError, "repository root") as cm:
                    runner_repo_timing.run([WorkUnit("u1", "p1")], exec_boom)
                _assert_fresh_clean_bench_error(cm.exception)

            with self.subTest(case="unit_except_timing_append_bench_error_with_id"):
                runner_patched_timing = _make_runner("ctx_unit_patched_timing")
                with mock.patch(
                    "scripts.bench.run_lambda._append_timing_row",
                    side_effect=BenchError(f"timing append refused for {dot_id}"),
                ):
                    with self.assertRaises(BenchError) as cm:
                        runner_patched_timing.run([WorkUnit("u1", "p1")], exec_boom)
                _assert_fresh_clean_bench_error(cm.exception)
                self.assertIn("[genome_id]", str(cm.exception))

            # 1b. Preflight except block: preflight fails holding listed IDs,
            # and _write_failed inside preflight except raises BenchError.
            with self.subTest(case="preflight_except_write_failed_bench_error"):
                runner_preflight = _make_runner(
                    "ctx_preflight",
                    env_lock=tdir / f"missing_{dot_id}.lock",
                )
                with mock.patch(
                    "scripts.bench.run_lambda.verify_offline_db",
                    side_effect=RuntimeError(f"preflight db error on {dot_id} and {hyphen_id}"),
                ):
                    with mock.patch.object(
                        runner_preflight,
                        "_write_failed",
                        side_effect=BenchError(f"preflight failed write blocked for {dot_id}"),
                    ):
                        with self.assertRaises(BenchError) as cm:
                            runner_preflight.run([], lambda u, e, rd: None)
                _assert_fresh_clean_bench_error(cm.exception)
                self.assertIn("[genome_id]", str(cm.exception))

    def test_base_exit_exceptions_scrubbed_through_run_and_main(self):
        """KeyboardInterrupt, SystemExit (text, integer, 0, None, bool), and GeneratorExit
        are caught in LambdaRunner.run() (writing a scrubbed FAILED sentinel after the
        try/except block closes and raising a fresh same-type exception with empty
        __cause__ and __context__ while preserving integer SystemExit codes) and in
        main() (one scrubbed stderr line, no traceback, documented exit codes) rather
        than escaping unscrubbed or dropping integer SystemExit codes."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=1932)
            hyphen_id = "syn-exit-token-02"
            base_ids = set(synthetic_genome_ids(8, seed=1932, prefix="syn_exit"))
            known_ids = base_ids | {dot_id, hyphen_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            real_write_atomic = _write_atomic
            real_run = LambdaRunner.run

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            # 1. Direct LambdaRunner.run() checks for all 3 base exit types
            run_cases = (
                (
                    "keyboard_interrupt",
                    KeyboardInterrupt,
                    lambda: KeyboardInterrupt(f"interrupt on {dot_id} and {hyphen_id}"),
                    None,
                    True,
                ),
                (
                    "system_exit_str",
                    SystemExit,
                    lambda: SystemExit(f"exit on {dot_id} and {hyphen_id}"),
                    None,
                    True,
                ),
                (
                    "system_exit_int_7",
                    SystemExit,
                    lambda: SystemExit(7),
                    7,
                    False,
                ),
                (
                    "system_exit_int_0",
                    SystemExit,
                    lambda: SystemExit(0),
                    0,
                    False,
                ),
                (
                    "system_exit_none",
                    SystemExit,
                    lambda: SystemExit(None),
                    0,
                    False,
                ),
                (
                    "system_exit_bool_true",
                    SystemExit,
                    lambda: SystemExit(True),
                    None,
                    False,
                ),
                (
                    "generator_exit",
                    GeneratorExit,
                    lambda: GeneratorExit(f"gen exit on {dot_id} and {hyphen_id}"),
                    None,
                    True,
                ),
            )
            for label, exc_cls, make_exc, expected_int_code, expect_placeholder in run_cases:
                # 1a. Writable out_dir (with pre-existing stale DONE and incoming __context__ holding dot_id)
                with self.subTest(run_writable_case=label):
                    out_dir = tdir / f"run_writable_{label}"
                    out_dir.mkdir()
                    (out_dir / "DONE").write_text("stale\n", encoding="utf-8")
                    runner = _make_runner(out_dir)

                    def exec_raise_in_context(unit: WorkUnit, env: dict[str, str], rdir: Path, fn=make_exc):
                        try:
                            raise RuntimeError(f"outer cause holding {dot_id}")
                        except RuntimeError:
                            raise fn()

                    with self.assertRaises(exc_cls) as cm:
                        runner.run([WorkUnit("u1", "p1")], exec_raise_in_context)
                    exc = cm.exception
                    self.assertIs(type(exc), exc_cls)
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, str(exc))
                        self.assertNotIn(leaked, repr(exc))
                        self.assertNotIn(leaked, tb_text)
                    if expected_int_code is not None:
                        self.assertIs(type(exc.code), int)
                        self.assertEqual(exc.code, expected_int_code)
                    elif exc_cls is SystemExit:
                        self.assertIsInstance(exc.code, str)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", str(exc))
                    self.assertFalse((out_dir / "DONE").exists())
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_interrupted\n", failed_text)
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, failed_text)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", failed_text)
                    if expected_int_code is not None:
                        self.assertIn(f"code {expected_int_code}", failed_text)

                # 1b. FAILED write itself fails -> still raises scrubbed same-type exit cleanly
                with self.subTest(run_failed_write_case=label):
                    out_dir_fail = tdir / f"run_failwrite_{label}"
                    runner_fail = _make_runner(out_dir_fail)

                    def block_failed_write(path: Path, data: bytes, target=runner_fail.failed_path) -> None:
                        if path == target:
                            raise PermissionError(13, "Permission denied", str(path))
                        return real_write_atomic(path, data)

                    with mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=block_failed_write):
                        with self.assertRaises(exc_cls) as cm_fail:
                            runner_fail.run(
                                [WorkUnit("u1", "p1")],
                                lambda u, e, rd, fn=make_exc: (_ for _ in ()).throw(fn()),
                            )
                    exc_f = cm_fail.exception
                    self.assertIs(type(exc_f), exc_cls)
                    self.assertIsNone(exc_f.__cause__)
                    self.assertIsNone(exc_f.__context__)
                    tb_f = "".join(traceback.format_exception(type(exc_f), exc_f, exc_f.__traceback__))
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, str(exc_f))
                        self.assertNotIn(leaked, repr(exc_f))
                        self.assertNotIn(leaked, tb_f)
                    if expected_int_code is not None:
                        self.assertIs(type(exc_f.code), int)
                        self.assertEqual(exc_f.code, expected_int_code)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", str(exc_f))
                    self.assertFalse((out_dir_fail / "FAILED").exists())

            # 2. CLI main() checks: both through real LambdaRunner.run() (writes scrubbed FAILED)
            # and raised directly before/from run() (verifying main() catch directly).
            main_cases = (
                ("keyboard_interrupt", lambda: KeyboardInterrupt(f"interrupt on {dot_id}"), 130, True),
                ("system_exit_str", lambda: SystemExit(f"exit on {dot_id}"), 1, True),
                ("system_exit_int_7", lambda: SystemExit(7), 7, False),
                ("system_exit_int_0", lambda: SystemExit(0), 0, False),
                ("system_exit_none", lambda: SystemExit(None), 0, False),
                ("system_exit_bool_true", lambda: SystemExit(True), 1, False),
                ("generator_exit", lambda: GeneratorExit(f"gen exit on {dot_id}"), 1, True),
            )
            for label, make_exc, expected_rc, expect_placeholder in main_cases:
                # 2a. Triggered inside real LambdaRunner.run()
                with self.subTest(main_via_run_case=label):
                    out_cli = tdir / f"cli_via_run_{label}"

                    def run_trigger_exit(self_runner, _u, executor=None, fn=make_exc, **kwargs):
                        return real_run(
                            self_runner,
                            [WorkUnit("u1", "p1")],
                            lambda u, e, rd: (_ for _ in ()).throw(fn()),
                            **kwargs,
                        )

                    err_buf = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", new=run_trigger_exit):
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_cli),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, expected_rc)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertNotIn(dot_id, stderr_text)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", stderr_text)
                    self.assertTrue((out_cli / "FAILED").is_file())
                    failed_cli = (out_cli / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_interrupted\n", failed_cli)
                    self.assertNotIn(dot_id, failed_cli)

                # 2b. Raised directly from patched LambdaRunner.run (tests main() BaseException handler alone)
                with self.subTest(main_direct_case=label):
                    out_cli_direct = tdir / f"cli_direct_{label}"
                    err_buf_d = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", side_effect=make_exc()):
                        with contextlib.redirect_stderr(err_buf_d):
                            rc_d = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_cli_direct),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_d = err_buf_d.getvalue()
                    self.assertEqual(rc_d, expected_rc)
                    self.assertNotIn("Traceback", stderr_d)
                    self.assertEqual(len(stderr_d.strip().splitlines()), 1)
                    self.assertTrue(stderr_d.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_d.lower())
                    self.assertNotIn(dot_id, stderr_d)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", stderr_d)

    def test_unexpected_runtime_error_and_symlink_loop_outdir_scrubbed_through_run_and_main(self):
        """Unexpected RuntimeError during _run_impl (both when FAILED write succeeds and
        when it fails) and an output directory replaced on disk by a real symlink loop
        carrying a listed ID are caught, scrubbed, and raised as a fresh BenchError
        with empty __cause__ and __context__ and zero listed IDs in message, traceback,
        and FAILED rather than escaping raw, dropping scrubbing, or catching OSError alone."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=1933)
            hyphen_id = "syn-rt-token-03"
            base_ids = set(synthetic_genome_ids(8, seed=1933, prefix="syn_rt"))
            known_ids = base_ids | {dot_id, hyphen_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            # 1. unexpected_runtime_error_with_listed_id: both when FAILED write succeeds and when it fails
            for fail_write in (False, True):
                case_tag = "failed_write_fails" if fail_write else "failed_write_succeeds"
                with self.subTest(case="unexpected_runtime_error_with_listed_id", subcase=case_tag):
                    out_rt = tdir / f"rt_{case_tag}"
                    out_rt.mkdir()
                    runner_rt = _make_runner(out_rt)
                    write_ctx = (
                        mock.patch(
                            "scripts.bench.run_lambda._write_atomic",
                            side_effect=PermissionError(13, "Permission denied", str(out_rt / "FAILED")),
                        )
                        if fail_write
                        else contextlib.nullcontext()
                    )
                    with mock.patch.object(
                        runner_rt,
                        "_run_impl",
                        side_effect=RuntimeError(f"boom {dot_id} {hyphen_id}"),
                    ):
                        with write_ctx:
                            with self.assertRaises(BenchError) as cm:
                                runner_rt.run([], lambda u, e, rd: None)
                    exc = cm.exception
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    self.assertIn("RuntimeError", str(exc))
                    self.assertIn("[genome_id]", str(exc))
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, str(exc))
                        self.assertNotIn(leaked, repr(exc))
                        self.assertNotIn(leaked, tb_text)
                    if fail_write:
                        self.assertFalse((out_rt / "FAILED").exists())
                    else:
                        self.assertTrue((out_rt / "FAILED").is_file())
                        failed_text = (out_rt / "FAILED").read_text(encoding="utf-8")
                        self.assertIn("step=run_error\n", failed_text)
                        self.assertIn("[genome_id]", failed_text)
                        for leaked in (dot_id, hyphen_id):
                            self.assertNotIn(leaked, failed_text)

            # 2. output_dir_symlink_loop: clean out_dir replaced on disk by real symlink loop holding dot_id
            with self.subTest(case="output_dir_symlink_loop"):
                out_loop = tdir / f"loop_a_{dot_id}"
                loop_peer = tdir / f"loop_b_{dot_id}"
                out_loop.mkdir()
                runner_loop = _make_runner(out_loop)
                out_loop.rmdir()
                os.symlink(loop_peer, out_loop)
                os.symlink(out_loop, loop_peer)
                try:
                    with self.assertRaises(BenchError) as cm_loop:
                        runner_loop.run([], lambda u, e, rd: None)
                    exc_loop = cm_loop.exception
                    self.assertIsNone(exc_loop.__cause__)
                    self.assertIsNone(exc_loop.__context__)
                    tb_loop = "".join(traceback.format_exception(type(exc_loop), exc_loop, exc_loop.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_loop)
                    self.assertNotIn(dot_id, str(exc_loop))
                    self.assertNotIn(dot_id, repr(exc_loop))
                    self.assertNotIn(dot_id, tb_loop)
                    self.assertIn("[genome_id]", str(exc_loop))

                    # Also verify CLI main() handles symlink-loop --out cleanly with zero listed IDs
                    err_loop = io.StringIO()
                    with contextlib.redirect_stderr(err_loop):
                        rc_loop = lambda_main([
                            "--tool", "xgboost",
                            "--out", str(out_loop),
                            "--split-scheme", "lineage",
                            "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                            "--known-ids", str(ids_file),
                            "--offline",
                            "--dry-run",
                        ])
                    stderr_loop = err_loop.getvalue()
                    self.assertEqual(rc_loop, 1)
                    self.assertNotIn("Traceback", stderr_loop)
                    self.assertEqual(len(stderr_loop.strip().splitlines()), 1)
                    self.assertTrue(stderr_loop.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_loop.lower())
                    self.assertNotIn(dot_id, stderr_loop)
                finally:
                    if out_loop.is_symlink():
                        out_loop.unlink()
                    if loop_peer.is_symlink():
                        loop_peer.unlink()

    def test_dry_run_with_listed_id_outdir_prints_relative_paths_and_zero_listed_ids(self):
        """Dry run with --out named by a listed genome ID exits 0, prints done_path and
        timing_path relative to --out ('DONE' and 'logs/timing.tsv') rather than
        absolute paths, and emits zero listed IDs on stdout or stderr."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            dot_id = runtime_dot_id(seed=1934)
            hyphen_id = "syn-dry-token-04"
            base_ids = set(synthetic_genome_ids(8, seed=1934, prefix="syn_dry"))
            known_ids = base_ids | {dot_id, hyphen_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            for label, secret_id in (("listed_dot_id", dot_id), ("listed_hyphen_id", hyphen_id)):
                with self.subTest(outdir_case=label):
                    out_dir = tdir / secret_id
                    cli_argv = [
                        "--tool", "xgboost",
                        "--out", str(out_dir),
                        "--split-scheme", "lineage",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--known-ids", str(ids_file),
                        "--offline",
                        "--dry-run",
                    ]
                    out_buf = io.StringIO()
                    err_buf = io.StringIO()
                    with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(err_buf):
                        rc = lambda_main(cli_argv)
                    stdout_text = out_buf.getvalue()
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, 0)
                    self.assertEqual(stderr_text, "")
                    self.assertNotIn(secret_id, stdout_text)
                    self.assertNotIn(str(out_dir), stdout_text)
                    payload = json.loads(stdout_text)
                    self.assertEqual(payload["status"], "DONE")
                    self.assertEqual(payload["done_path"], "DONE")
                    self.assertEqual(payload["timing_path"], "logs/timing.tsv")
                    self.assertTrue((out_dir / "DONE").is_file())

            # Subprocess check with --out named by dot_id
            out_sub = tdir / "sub" / dot_id
            proc = subprocess.run(
                [
                    sys.executable, "-I", "-B", "scripts/bench/run_lambda.py",
                    "--tool", "xgboost",
                    "--out", str(out_sub),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0)
            self.assertEqual(proc.stderr, "")
            self.assertNotIn(dot_id, proc.stdout)
            self.assertNotIn(dot_id, proc.stderr)
            self.assertNotIn(str(out_sub), proc.stdout)
            sub_payload = json.loads(proc.stdout)
            self.assertEqual(sub_payload["status"], "DONE")
            self.assertEqual(sub_payload["done_path"], "DONE")
            self.assertEqual(sub_payload["timing_path"], "logs/timing.tsv")

    def test_second_keyboard_interrupt_during_failed_write_leaves_context_and_traceback_clean(self):
        """A second KeyboardInterrupt (empty or carrying a listed genome ID) raised while
        writing FAILED after run_interrupted, run_error, or run_stopped leaves __cause__
        and __context__ empty with zero listed IDs in str(exc), repr(exc), traceback,
        FAILED, and single-line CLI stderr (exit code 130)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            first_id = runtime_dot_id(seed=2001)
            second_id = "syn-kbint-second-01"
            base_ids = set(synthetic_genome_ids(8, seed=2001, prefix="syn_kb"))
            known_ids = base_ids | {first_id, second_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            outer_cases = (
                ("run_interrupted", lambda: KeyboardInterrupt(f"first kbint {first_id}")),
                ("run_error", lambda: RuntimeError(f"outer error {first_id}")),
                ("run_stopped", lambda: asyncio.CancelledError(f"outer cancel {first_id}")),
            )
            second_cases = (
                ("empty_second_kbint", lambda: KeyboardInterrupt(), False),
                ("listed_id_second_kbint", lambda: KeyboardInterrupt(f"second kbint {second_id}"), True),
            )

            for expected_step, make_outer in outer_cases:
                for second_label, make_second, expect_placeholder in second_cases:
                    # 1. Direct LambdaRunner.run() check
                    with self.subTest(layer="run", outer_step=expected_step, second=second_label):
                        out_dir = tdir / f"run_2kb_{expected_step}_{second_label}"
                        out_dir.mkdir()
                        runner = _make_runner(out_dir)
                        seen_steps: list[str] = []

                        def fake_write_failed(step: str, detail: str, fn=make_second) -> str:
                            seen_steps.append(step)
                            raise fn()

                        with mock.patch.object(runner, "_run_impl", side_effect=make_outer()):
                            with mock.patch.object(runner, "_write_failed", side_effect=fake_write_failed):
                                with self.assertRaises(KeyboardInterrupt) as cm:
                                    runner.run([], lambda u, e, rd: None)

                        exc = cm.exception
                        self.assertEqual(seen_steps, [expected_step])
                        self.assertIs(type(exc), KeyboardInterrupt)
                        self.assertIsNone(exc.__cause__)
                        self.assertIsNone(exc.__context__)
                        tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        for leaked in (first_id, second_id):
                            self.assertNotIn(leaked, str(exc))
                            self.assertNotIn(leaked, repr(exc))
                            self.assertNotIn(leaked, tb_text)
                        if expect_placeholder:
                            self.assertIn("[genome_id]", str(exc))
                        if (out_dir / "FAILED").exists():
                            failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                            for leaked in (first_id, second_id):
                                self.assertNotIn(leaked, failed_text)

                    # 2. CLI main() check through real LambdaRunner.run()
                    with self.subTest(layer="main", outer_step=expected_step, second=second_label):
                        out_cli = tdir / f"cli_2kb_{expected_step}_{second_label}"
                        out_cli.mkdir()
                        seen_cli_steps: list[str] = []

                        def fake_cli_write_failed(self_r, step: str, detail: str, fn=make_second) -> str:
                            seen_cli_steps.append(step)
                            raise fn()

                        err_buf = io.StringIO()
                        with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_outer()):
                            with mock.patch.object(LambdaRunner, "_write_failed", new=fake_cli_write_failed):
                                with contextlib.redirect_stderr(err_buf):
                                    rc = lambda_main([
                                        "--tool", "xgboost",
                                        "--out", str(out_cli),
                                        "--split-scheme", "lineage",
                                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                        "--known-ids", str(ids_file),
                                        "--offline",
                                        "--dry-run",
                                    ])
                        stderr_text = err_buf.getvalue()
                        self.assertEqual(seen_cli_steps, [expected_step])
                        self.assertEqual(rc, 130)
                        self.assertNotIn("Traceback", stderr_text)
                        self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                        self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_text.lower())
                        for leaked in (first_id, second_id):
                            self.assertNotIn(leaked, stderr_text)
                        if expect_placeholder:
                            self.assertIn("[genome_id]", stderr_text)
                        if (out_cli / "FAILED").exists():
                            failed_cli = (out_cli / "FAILED").read_text(encoding="utf-8")
                            for leaked in (first_id, second_id):
                                self.assertNotIn(leaked, failed_cli)

            # Also verify another BaseException raised during FAILED write becomes a fresh scrubbed BenchError
            with self.subTest(layer="run_second_cancelled"):
                out_c2 = tdir / "run_2cancel"
                out_c2.mkdir()
                runner_c2 = _make_runner(out_c2)
                caught_c2: BaseException | None = None
                with mock.patch.object(runner_c2, "_run_impl", side_effect=RuntimeError(f"outer error {first_id}")):
                    with mock.patch.object(
                        runner_c2,
                        "_write_failed",
                        side_effect=asyncio.CancelledError(f"second cancel {second_id}"),
                    ):
                        try:
                            runner_c2.run([], lambda u, e, rd: None)
                        except BaseException as exc:  # noqa: BLE001
                            caught_c2 = exc
                if caught_c2 is None:
                    self.fail("expected BenchError, got no exception")
                if not issubclass(type(caught_c2), BenchError):
                    self.fail(f"expected BenchError, got {type(caught_c2).__name__}")
                exc_c2 = caught_c2
                self.assertIsNone(exc_c2.__cause__)
                self.assertIsNone(exc_c2.__context__)
                self.assertIn("CancelledError", str(exc_c2))
                self.assertIn("[genome_id]", str(exc_c2))
                tb_c2 = "".join(traceback.format_exception(type(exc_c2), exc_c2, exc_c2.__traceback__))
                self.assertNotIn("During handling of the above exception", tb_c2)
                for leaked in (first_id, second_id):
                    self.assertNotIn(leaked, str(exc_c2))
                    self.assertNotIn(leaked, repr(exc_c2))
                    self.assertNotIn(leaked, tb_c2)

    def test_cancelled_error_and_custom_base_exception_scrubbed_through_run_and_main(self):
        """asyncio.CancelledError and custom BaseException stops holding listed genome IDs
        are caught by LambdaRunner.run() (writing scrubbed FAILED after the try/except
        block closes and raising a fresh scrubbed BenchError naming the stop type even
        when the FAILED write fails) and exit 1 with one scrubbed stderr line in main()."""

        class _CustomRunnerStop(BaseException):
            pass

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2002)
            hyphen_id = "syn-stop-token-02"
            base_ids = set(synthetic_genome_ids(8, seed=2002, prefix="syn_stp"))
            known_ids = base_ids | {dot_id, hyphen_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            real_write_atomic = _write_atomic
            real_run = LambdaRunner.run

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            stop_cases = (
                (
                    "cancelled_error_with_ids",
                    "CancelledError",
                    lambda: asyncio.CancelledError(f"cancel on {dot_id} and {hyphen_id}"),
                    True,
                ),
                (
                    "cancelled_error_empty",
                    "CancelledError",
                    lambda: asyncio.CancelledError(),
                    False,
                ),
                (
                    "custom_base_exception_with_ids",
                    "_CustomRunnerStop",
                    lambda: _CustomRunnerStop(f"custom stop on {dot_id} and {hyphen_id}"),
                    True,
                ),
                (
                    "custom_base_exception_empty",
                    "_CustomRunnerStop",
                    lambda: _CustomRunnerStop(),
                    False,
                ),
            )

            for label, expected_name, make_stop, expect_placeholder in stop_cases:
                # 1a. LambdaRunner.run() with writable out_dir and stale DONE
                with self.subTest(run_writable_case=label):
                    out_dir = tdir / f"stop_writable_{label}"
                    out_dir.mkdir()
                    (out_dir / "DONE").write_text("stale\n", encoding="utf-8")
                    runner = _make_runner(out_dir)

                    def exec_raise_stop_in_context(unit: WorkUnit, env: dict[str, str], rdir: Path, fn=make_stop):
                        try:
                            raise RuntimeError(f"outer cause holding {dot_id}")
                        except RuntimeError:
                            raise fn()

                    caught_s1: BaseException | None = None
                    try:
                        runner.run([WorkUnit("u1", "p1")], exec_raise_stop_in_context)
                    except BaseException as exc_s1:  # noqa: BLE001
                        caught_s1 = exc_s1
                    if caught_s1 is None:
                        self.fail("expected BenchError, got no exception")
                    if not issubclass(type(caught_s1), BenchError):
                        self.fail(f"expected BenchError, got {type(caught_s1).__name__}")
                    exc = caught_s1
                    self.assertIs(type(exc), BenchError)
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    self.assertIn(expected_name, str(exc))
                    tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, str(exc))
                        self.assertNotIn(leaked, repr(exc))
                        self.assertNotIn(leaked, tb_text)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", str(exc))
                    self.assertFalse((out_dir / "DONE").exists())
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_stopped\n", failed_text)
                    self.assertIn(expected_name, failed_text)
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, failed_text)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", failed_text)

                # 1b. LambdaRunner.run() when FAILED write raises PermissionError
                with self.subTest(run_failed_write_case=label):
                    out_fail = tdir / f"stop_failwrite_{label}"
                    runner_fail = _make_runner(out_fail)

                    def block_failed_write(path: Path, data: bytes, target=runner_fail.failed_path) -> None:
                        if path == target:
                            raise PermissionError(13, "Permission denied", str(path))
                        return real_write_atomic(path, data)

                    caught_sf: BaseException | None = None
                    with mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=block_failed_write):
                        try:
                            runner_fail.run(
                                [WorkUnit("u1", "p1")],
                                lambda u, e, rd, fn=make_stop: (_ for _ in ()).throw(fn()),
                            )
                        except BaseException as exc_sf:  # noqa: BLE001
                            caught_sf = exc_sf
                    if caught_sf is None:
                        self.fail("expected BenchError, got no exception")
                    if not issubclass(type(caught_sf), BenchError):
                        self.fail(f"expected BenchError, got {type(caught_sf).__name__}")
                    exc_f = caught_sf
                    self.assertIs(type(exc_f), BenchError)
                    self.assertIsNone(exc_f.__cause__)
                    self.assertIsNone(exc_f.__context__)
                    self.assertIn(expected_name, str(exc_f))
                    tb_f = "".join(traceback.format_exception(type(exc_f), exc_f, exc_f.__traceback__))
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, str(exc_f))
                        self.assertNotIn(leaked, repr(exc_f))
                        self.assertNotIn(leaked, tb_f)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", str(exc_f))
                    self.assertFalse((out_fail / "FAILED").exists())

                # 2a. CLI main() through real LambdaRunner.run()
                with self.subTest(main_via_run_case=label):
                    out_cli = tdir / f"stop_cli_via_run_{label}"

                    def run_trigger_stop(self_runner, _u, executor=None, fn=make_stop, **kwargs):
                        return real_run(
                            self_runner,
                            [WorkUnit("u1", "p1")],
                            lambda u, e, rd: (_ for _ in ()).throw(fn()),
                            **kwargs,
                        )

                    err_buf = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", new=run_trigger_stop):
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_cli),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, 1)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertIn(expected_name, stderr_text)
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, stderr_text)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", stderr_text)
                    self.assertTrue((out_cli / "FAILED").is_file())
                    failed_cli = (out_cli / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_stopped\n", failed_cli)
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, failed_cli)

                # 2b. CLI main() when stop escapes patched LambdaRunner.run directly
                with self.subTest(main_direct_case=label):
                    out_cli_d = tdir / f"stop_cli_direct_{label}"
                    err_buf_d = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", side_effect=make_stop()):
                        with contextlib.redirect_stderr(err_buf_d):
                            rc_d = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_cli_d),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_d = err_buf_d.getvalue()
                    self.assertEqual(rc_d, 1)
                    self.assertNotIn("Traceback", stderr_d)
                    self.assertEqual(len(stderr_d.strip().splitlines()), 1)
                    self.assertTrue(stderr_d.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_d.lower())
                    self.assertIn(expected_name, stderr_d)
                    for leaked in (dot_id, hyphen_id):
                        self.assertNotIn(leaked, stderr_d)
                    if expect_placeholder:
                        self.assertIn("[genome_id]", stderr_d)

    def test_system_exit_integer_codes_clamped_to_byte_range_in_real_subprocess(self):
        """Integer SystemExit codes inside 0..255 are preserved while out-of-range
        integers (such as 256 or -1) clamp to exit code 1 in real subprocesses so
        POSIX exit-status wrapping never turns 256 into 0 or -1 into 255."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            dot_id = runtime_dot_id(seed=2003)
            base_ids = set(synthetic_genome_ids(8, seed=2003, prefix="syn_ec"))
            known_ids = base_ids | {dot_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            # 1. Real subprocess exit-code checks across boundary and out-of-range integers
            driver = (
                "import sys; sys.path.insert(0, '.'); "
                "from unittest import mock; "
                "from scripts.bench import run_lambda; "
                "code = int(sys.argv[1]); "
                "argv = sys.argv[2:]; "
                "cm = mock.patch.object(run_lambda.LambdaRunner, 'run', side_effect=SystemExit(code)); "
                "cm.start(); "
                "rc = run_lambda.main(argv); "
                "cm.stop(); "
                "sys.exit(rc)"
            )
            for raw_code, expected_rc in ((256, 1), (-1, 1), (0, 0), (255, 255)):
                with self.subTest(subprocess_code=raw_code):
                    out_sub = tdir / f"sub_exit_{raw_code}_{dot_id}"
                    proc = subprocess.run(
                        [
                            sys.executable, "-I", "-B", "-c", driver,
                            str(raw_code),
                            "--tool", "xgboost",
                            "--out", str(out_sub),
                            "--split-scheme", "lineage",
                            "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                            "--known-ids", str(ids_file),
                            "--offline",
                            "--dry-run",
                        ],
                        cwd=str(REPO_ROOT),
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(proc.returncode, expected_rc)
                    self.assertEqual(proc.stdout, "")
                    self.assertNotIn("Traceback", proc.stderr)
                    self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
                    self.assertTrue(proc.stderr.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", proc.stderr.lower())
                    self.assertIn(f"code {raw_code}", proc.stderr)
                    self.assertNotIn(dot_id, proc.stderr)

            # 2. In-process main() through real LambdaRunner.run() also clamps out-of-range codes
            for raw_code, expected_rc in ((256, 1), (512, 1), (-1, 1), (0, 0), (255, 255)):
                with self.subTest(inproc_via_run_code=raw_code):
                    out_in = tdir / f"inproc_exit_{raw_code}_{dot_id}"
                    out_in.mkdir()
                    err_buf = io.StringIO()
                    with mock.patch.object(LambdaRunner, "_run_impl", side_effect=SystemExit(raw_code)):
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_in),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, expected_rc)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertIn(f"code {raw_code}", stderr_text)
                    self.assertNotIn(dot_id, stderr_text)
                    failed_text = (out_in / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_interrupted\n", failed_text)
                    self.assertIn(f"code {raw_code}", failed_text)
                    self.assertNotIn(dot_id, failed_text)

    def test_result_path_normalization_verification_results_scan_and_done_verify_refusals(self):
        """Pins exact BenchError refusal messages for invalid unit result types,
        unresolvable symlink loops, result_paths_to_verify hash mismatches, post-unit
        escape/symlink swaps on expected results, symlinked results directories,
        internal results symlinks, non-regular entries inside results/, and pre-DONE
        missing or modified verified files."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter = load_adapter("tbprofiler")
            known_ids = set(synthetic_genome_ids(60, seed=2004, prefix="syn_ref"))
            result_doc = _clean_result_doc(adapter, known_ids)
            db_file = tdir / "tbdb.bin"
            db_file.write_bytes(b"synthetic-verify-db")
            db_sha = hash_path_deterministic(db_file)

            def _make_runner(name: str) -> tuple[Path, LambdaRunner]:
                out_d = tdir / name
                return out_d, LambdaRunner(
                    adapter,
                    out_d,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    db_path=db_file,
                    expected_db_sha256=db_sha,
                    known_genome_ids=known_ids,
                )

            # 1. Unit result path normalization: non-path entry inside list and unsupported type
            with self.subTest(case="unit_non_path_entry"):
                out_d, runner = _make_runner("refuse_non_path_entry")
                with self.assertRaisesRegex(BenchError, "returned non-path result entry"):
                    runner.run([WorkUnit("u1", "p1")], lambda u, e, rd: [123])  # type: ignore[list-item]
                self.assertFalse((out_d / "DONE").exists())
                self.assertTrue((out_d / "FAILED").is_file())

            with self.subTest(case="unit_unsupported_result_type"):
                out_d, runner = _make_runner("refuse_unsupported_type")
                with self.assertRaisesRegex(BenchError, "returned unsupported result path type"):
                    runner.run([WorkUnit("u1", "p1")], lambda u, e, rd: 123)  # type: ignore[arg-type,return-value]
                self.assertFalse((out_d / "DONE").exists())
                self.assertTrue((out_d / "FAILED").is_file())

            # 2. Executor returns an unresolvable symlink loop
            with self.subTest(case="unit_unresolvable_result_loop"):
                out_d, runner = _make_runner("refuse_unit_loop")
                loop_a = tdir / "unit_loop_a"
                loop_b = tdir / "unit_loop_b"
                os.symlink(loop_b, loop_a)
                os.symlink(loop_a, loop_b)
                try:
                    with self.assertRaisesRegex(BenchError, "returned unresolvable result path"):
                        runner.run([WorkUnit("u1", "p1")], lambda u, e, rd: loop_a)
                    self.assertFalse((out_d / "DONE").exists())
                    self.assertTrue((out_d / "FAILED").is_file())
                finally:
                    loop_a.unlink()
                    loop_b.unlink()

            # 3. result_paths_to_verify contains an unresolvable symlink loop
            with self.subTest(case="verify_unresolvable_loop"):
                out_d, runner = _make_runner("refuse_verify_loop")
                loop_a = tdir / "verify_loop_a"
                loop_b = tdir / "verify_loop_b"
                os.symlink(loop_b, loop_a)
                os.symlink(loop_a, loop_b)
                try:
                    with self.assertRaisesRegex(BenchError, "result_paths_to_verify contains unresolvable path"):
                        runner.run(
                            [WorkUnit("u1", "p1")],
                            lambda u, e, rd: None,
                            result_paths_to_verify=[loop_a],
                        )
                    self.assertFalse((out_d / "DONE").exists())
                    self.assertTrue((out_d / "FAILED").is_file())
                finally:
                    loop_a.unlink()
                    loop_b.unlink()

            # 4. result_paths_to_verify SHA-256 differs from unit checkpoint hash
            with self.subTest(case="verify_sha256_differs_from_checkpoint"):
                out_d, runner = _make_runner("refuse_verify_sha_mismatch")

                def exec_mutate_u1(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                    out_res = rdir / f"{unit.unit_id}.result.json"
                    write_result_atomic(out_res, result_doc, known_genome_ids=known_ids)
                    if unit.unit_id == "u2":
                        p1 = rdir / "u1.result.json"
                        raw = p1.read_bytes()
                        p1.write_bytes(raw[:-1] + b" ")
                    return out_res

                with self.assertRaisesRegex(
                    BenchError,
                    "result_paths_to_verify file SHA-256 differs from unit checkpoint hash",
                ):
                    runner.run(
                        [WorkUnit("u1", "p1"), WorkUnit("u2", "p2")],
                        exec_mutate_u1,
                        result_paths_to_verify=[out_d / "results" / "u1.result.json"],
                    )
                self.assertFalse((out_d / "DONE").exists())
                self.assertTrue((out_d / "FAILED").is_file())

            # 5. Expected result path swapped via parent symlink to outside directory
            with self.subTest(case="expected_result_swapped_outside"):
                out_d, runner = _make_runner("refuse_expected_outside")
                outside_sub = tdir / "outside_swap_sub"
                outside_sub.mkdir()

                def exec_swap_dir_outside(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                    if unit.unit_id == "u1":
                        sub_file = rdir / "sub" / "u1.result.json"
                        write_result_atomic(sub_file, result_doc, known_genome_ids=known_ids)
                        return sub_file
                    sub_dir = rdir / "sub"
                    sub_file = sub_dir / "u1.result.json"
                    (outside_sub / "u1.result.json").write_bytes(sub_file.read_bytes())
                    sub_file.unlink()
                    sub_dir.rmdir()
                    os.symlink(outside_sub, sub_dir)
                    u2_file = rdir / "u2.result.json"
                    write_result_atomic(u2_file, result_doc, known_genome_ids=known_ids)
                    return u2_file

                with self.assertRaisesRegex(BenchError, "expected result path lies outside output directory"):
                    runner.run([WorkUnit("u1", "p1"), WorkUnit("u2", "p2")], exec_swap_dir_outside)
                self.assertFalse((out_d / "DONE").exists())
                self.assertTrue((out_d / "FAILED").is_file())

            # 6. Expected result path replaced by an internal symlink inside out_dir
            with self.subTest(case="expected_result_swapped_internal_symlink"):
                out_d, runner = _make_runner("refuse_expected_symlink")

                def exec_swap_internal_link(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                    if unit.unit_id == "u1":
                        p1 = rdir / "u1.result.json"
                        write_result_atomic(p1, result_doc, known_genome_ids=known_ids)
                        return p1
                    p1 = rdir / "u1.result.json"
                    other = rdir / "other.result.json"
                    other.write_bytes(p1.read_bytes())
                    p1.unlink()
                    os.symlink(other, p1)
                    p2 = rdir / "u2.result.json"
                    write_result_atomic(p2, result_doc, known_genome_ids=known_ids)
                    return p2

                with self.assertRaisesRegex(BenchError, "expected result path is a symlink"):
                    runner.run([WorkUnit("u1", "p1"), WorkUnit("u2", "p2")], exec_swap_internal_link)
                self.assertFalse((out_d / "DONE").exists())
                self.assertTrue((out_d / "FAILED").is_file())

            # 7. results directory itself replaced with a symlink
            with self.subTest(case="results_dir_is_symlink"):
                out_d, runner = _make_runner("refuse_results_dir_symlink")

                def exec_replace_results_dir(unit: WorkUnit, env: dict[str, str], rdir: Path) -> None:
                    alt_results = out_d / "alt_results"
                    alt_results.mkdir(exist_ok=True)
                    write_result_atomic(alt_results / "clean.result.json", result_doc, known_genome_ids=known_ids)
                    rdir.rmdir()
                    os.symlink(alt_results, rdir)
                    return None

                with self.assertRaisesRegex(BenchError, "results directory is a symlink"):
                    runner.run([WorkUnit("u1", "p1")], exec_replace_results_dir)
                self.assertFalse((out_d / "DONE").exists())
                self.assertTrue((out_d / "FAILED").is_file())

            # 8. Internal symlink planted directly under results/
            with self.subTest(case="internal_symlink_inside_results"):
                out_d, runner = _make_runner("refuse_internal_results_symlink")

                def exec_internal_results_symlink(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                    p1 = rdir / "u1.result.json"
                    write_result_atomic(p1, result_doc, known_genome_ids=known_ids)
                    os.symlink(p1, rdir / "internal_alias.json")
                    return p1

                with self.assertRaisesRegex(BenchError, "symlink found inside results directory"):
                    runner.run([WorkUnit("u1", "p1")], exec_internal_results_symlink)
                self.assertFalse((out_d / "DONE").exists())
                self.assertTrue((out_d / "FAILED").is_file())

            # 9. Non-regular file (FIFO) inside results/ on POSIX systems supporting mkfifo
            if hasattr(os, "mkfifo"):
                with self.subTest(case="non_regular_fifo_inside_results"):
                    out_d, runner = _make_runner("refuse_fifo_inside_results")
                    fifo_target = out_d / "results" / "named_pipe"
                    real_open = Path.open

                    def guard_fifo_open(path_self: Path, *args, **kwargs):
                        if path_self == fifo_target or path_self.name == "named_pipe":
                            raise RuntimeError("attempted to open non-regular FIFO")
                        return real_open(path_self, *args, **kwargs)

                    def exec_make_fifo(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                        p1 = rdir / "u1.result.json"
                        write_result_atomic(p1, result_doc, known_genome_ids=known_ids)
                        os.mkfifo(rdir / "named_pipe")
                        return p1

                    with mock.patch.object(Path, "open", guard_fifo_open):
                        with self.assertRaisesRegex(BenchError, "non-regular file found inside results directory"):
                            runner.run([WorkUnit("u1", "p1")], exec_make_fifo)
                    self.assertFalse((out_d / "DONE").exists())
                    self.assertTrue((out_d / "FAILED").is_file())

            # 10. Verified result deleted or mutated between hygiene check and DONE write
            for sabotage_kind, expected_msg in (
                ("delete", "verified result file missing before writing DONE"),
                ("mutate", "verified result file changed before writing DONE"),
            ):
                with self.subTest(case=f"done_verify_{sabotage_kind}"):
                    out_d, runner = _make_runner(f"refuse_done_verify_{sabotage_kind}")

                    def exec_u1_clean(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                        p1 = rdir / "u1.result.json"
                        write_result_atomic(p1, result_doc, known_genome_ids=known_ids)
                        return p1

                    def wrap_hygiene(rp: Path, **kwargs):
                        res = check_zero_id_hygiene(rp, **kwargs)
                        if sabotage_kind == "delete":
                            Path(rp).unlink()
                        else:
                            raw = Path(rp).read_bytes()
                            Path(rp).write_bytes(raw[:-1] + b" ")
                        return res

                    with mock.patch("scripts.bench.run_lambda.check_zero_id_hygiene", side_effect=wrap_hygiene):
                        with self.assertRaisesRegex(BenchError, expected_msg):
                            runner.run([WorkUnit("u1", "p1")], exec_u1_clean)
                    self.assertFalse((out_d / "DONE").exists())
                    self.assertTrue((out_d / "FAILED").is_file())
                    self.assertIn("step=done_verify\n", (out_d / "FAILED").read_text(encoding="utf-8"))

    def test_exceptions_whose_str_raises_fall_back_safely_through_run_and_main(self):
        """Exceptions and BaseException stops whose __str__ raises (including BenchError,
        KeyboardInterrupt, GeneratorExit, and SystemExit with a failing code object) fall
        back safely to their type name through LambdaRunner.run(), unit execution, and
        direct main() with empty __cause__ and __context__, scrubbed FAILED, one-line CLI
        stderr without traceback, and zero listed IDs."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            orig_id = runtime_dot_id(seed=2021)
            str_id = "syn-badstr-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2021, prefix="syn_bstr"))
            known_ids = base_ids | {orig_id, str_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            class _FailingStrRuntimeError(RuntimeError):
                def __str__(self) -> str:
                    raise RuntimeError(f"runtime str boom on {str_id}")

            class _FailingStrStop(BaseException):
                def __str__(self) -> str:
                    raise RuntimeError(f"stop str boom on {str_id}")

            class _FailingStrBenchError(BenchError):
                def __str__(self) -> str:
                    raise ValueError(f"bench str boom on {str_id}")

            class _FailingStrInterrupt(KeyboardInterrupt):
                def __str__(self) -> str:
                    raise RuntimeError(f"interrupt str boom on {str_id}")

            class _FailingStrGeneratorExit(GeneratorExit):
                def __str__(self) -> str:
                    raise RuntimeError(f"generator str boom on {str_id}")

            class _FailingStrCancelledError(asyncio.CancelledError):
                def __str__(self) -> str:
                    raise RuntimeError(f"cancelled str boom on {str_id}")

            class _FailingStrSystemExit(SystemExit):
                def __str__(self) -> str:
                    raise RuntimeError(f"sysexit str boom on {str_id}")

            class _FailingStrCode:
                def __init__(self, token: str) -> None:
                    self.token = token

                def __str__(self) -> str:
                    raise RuntimeError(f"code str boom on {str_id}")

            class _StrRaisesCancelledError(RuntimeError):
                def __str__(self) -> str:
                    raise asyncio.CancelledError(f"str-cancel {orig_id} {str_id}")

            class _StrRaisesSystemExit(RuntimeError):
                def __str__(self) -> str:
                    raise SystemExit(f"str-exit {orig_id} {str_id}")

            class _StrRaisesGeneratorExit(RuntimeError):
                def __str__(self) -> str:
                    raise GeneratorExit(f"str-gen {orig_id} {str_id}")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            cases = (
                (
                    "runtime_error",
                    lambda: _FailingStrRuntimeError(f"orig runtime {orig_id}"),
                    BenchError,
                    "_FailingStrRuntimeError",
                    1,
                    True,
                ),
                (
                    "base_stop",
                    lambda: _FailingStrStop(f"orig stop {orig_id}"),
                    BenchError,
                    "_FailingStrStop",
                    1,
                    True,
                ),
                (
                    "bench_error",
                    lambda: _FailingStrBenchError(f"orig bench {orig_id}"),
                    BenchError,
                    "_FailingStrBenchError",
                    1,
                    False,
                ),
                (
                    "keyboard_interrupt",
                    lambda: _FailingStrInterrupt(f"orig kbint {orig_id}"),
                    KeyboardInterrupt,
                    "_FailingStrInterrupt",
                    130,
                    True,
                ),
                (
                    "generator_exit",
                    lambda: _FailingStrGeneratorExit(f"orig gen {orig_id}"),
                    GeneratorExit,
                    "_FailingStrGeneratorExit",
                    1,
                    True,
                ),
                (
                    "cancelled_error",
                    lambda: _FailingStrCancelledError(f"orig cancel {orig_id}"),
                    BenchError,
                    "_FailingStrCancelledError",
                    1,
                    True,
                ),
                (
                    "system_exit_subclass_text",
                    lambda: _FailingStrSystemExit(f"orig sysexit {orig_id}"),
                    SystemExit,
                    "_FailingStrSystemExit",
                    1,
                    True,
                ),
                (
                    "system_exit_subclass_bad_code",
                    lambda: _FailingStrSystemExit(_FailingStrCode(orig_id)),
                    SystemExit,
                    "_FailingStrSystemExit",
                    1,
                    True,
                ),
                (
                    "system_exit_bad_code",
                    lambda: SystemExit(_FailingStrCode(orig_id)),
                    SystemExit,
                    "SystemExit",
                    1,
                    True,
                ),
                (
                    "str_raises_cancelled_error",
                    lambda: _StrRaisesCancelledError(f"orig str cancel {orig_id}"),
                    BenchError,
                    "_StrRaisesCancelledError",
                    1,
                    True,
                ),
                (
                    "str_raises_system_exit",
                    lambda: _StrRaisesSystemExit(f"orig str exit {orig_id}"),
                    BenchError,
                    "_StrRaisesSystemExit",
                    1,
                    True,
                ),
                (
                    "str_raises_generator_exit",
                    lambda: _StrRaisesGeneratorExit(f"orig str gen {orig_id}"),
                    BenchError,
                    "_StrRaisesGeneratorExit",
                    1,
                    True,
                ),
            )

            for direct_label, direct_exc in (
                ("str_raises_cancelled_error", _StrRaisesCancelledError(f"direct {orig_id}")),
                ("str_raises_system_exit", _StrRaisesSystemExit(f"direct {orig_id}")),
                ("str_raises_generator_exit", _StrRaisesGeneratorExit(f"direct {orig_id}")),
            ):
                with self.subTest(layer="safe_str_value", case=direct_label):
                    got_str: str | None = None
                    unexpected_type: str | None = None
                    try:
                        got_str = _safe_str_value(direct_exc)
                    except BaseException as unexpected:  # noqa: BLE001
                        unexpected_type = type(unexpected).__name__
                    if unexpected_type is not None:
                        self.fail(f"_safe_str_value leaked {unexpected_type}")
                    self.assertIsNone(got_str)

            for label, make_exc, expected_cls, expected_type_name, expected_rc, expect_failed in cases:
                # 1. Through LambdaRunner.run()
                with self.subTest(layer="run", case=label):
                    out_dir = tdir / f"run_badstr_{label}"
                    out_dir.mkdir()
                    runner = _make_runner(out_dir)
                    caught_bs: BaseException | None = None
                    with mock.patch.object(runner, "_run_impl", side_effect=make_exc()):
                        try:
                            runner.run([], lambda u, e, rd: None)
                        except BaseException as exc_bs:  # noqa: BLE001
                            caught_bs = exc_bs
                    if caught_bs is None:
                        self.fail(f"expected {expected_cls.__name__}, got no exception")
                    if not issubclass(type(caught_bs), expected_cls):
                        self.fail(f"expected {expected_cls.__name__}, got {type(caught_bs).__name__}")
                    exc = caught_bs
                    self.assertIs(type(exc), expected_cls)
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    self.assertIn(expected_type_name, str(exc))
                    for leaked in (orig_id, str_id):
                        self.assertNotIn(leaked, str(exc))
                        self.assertNotIn(leaked, repr(exc))
                        self.assertNotIn(leaked, tb_text)
                    if expect_failed:
                        self.assertTrue((out_dir / "FAILED").is_file())
                        failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                        self.assertIn(expected_type_name, failed_text)
                        for leaked in (orig_id, str_id):
                            self.assertNotIn(leaked, failed_text)

                # 2. Straight into main() (patching LambdaRunner.run directly)
                with self.subTest(layer="main_direct", case=label):
                    out_cli = tdir / f"main_direct_badstr_{label}"
                    err_buf = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", side_effect=make_exc()):
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_cli),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, expected_rc)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertIn(expected_type_name, stderr_text)
                    for leaked in (orig_id, str_id):
                        self.assertNotIn(leaked, stderr_text)

                # 3. Through main() via real LambdaRunner.run()
                with self.subTest(layer="main_via_run", case=label):
                    out_cli_run = tdir / f"main_via_run_badstr_{label}"
                    out_cli_run.mkdir()
                    err_buf_r = io.StringIO()
                    with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_exc()):
                        with contextlib.redirect_stderr(err_buf_r):
                            rc_r = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_cli_run),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_r = err_buf_r.getvalue()
                    self.assertEqual(rc_r, expected_rc)
                    self.assertNotIn("Traceback", stderr_r)
                    self.assertEqual(len(stderr_r.strip().splitlines()), 1)
                    self.assertTrue(stderr_r.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_r.lower())
                    self.assertIn(expected_type_name, stderr_r)
                    for leaked in (orig_id, str_id):
                        self.assertNotIn(leaked, stderr_r)

            # 4. Failing __str__ (including BaseException stops raised by __str__) inside a unit executor scrubs cleanly
            unit_badstr_cases = (
                ("runtime", lambda: _FailingStrRuntimeError(f"unit {orig_id}"), "_FailingStrRuntimeError"),
                ("str_cancel", lambda: _StrRaisesCancelledError(f"unit {orig_id}"), "_StrRaisesCancelledError"),
                ("str_sysexit", lambda: _StrRaisesSystemExit(f"unit {orig_id}"), "_StrRaisesSystemExit"),
                ("str_genexit", lambda: _StrRaisesGeneratorExit(f"unit {orig_id}"), "_StrRaisesGeneratorExit"),
            )
            for u_label, make_u_exc, expected_u_name in unit_badstr_cases:
                with self.subTest(layer="unit_executor", case=u_label):
                    out_unit = tdir / f"run_unit_badstr_{u_label}"
                    runner_unit = _make_runner(out_unit)
                    with self.assertRaises(BaseException) as cm_u:
                        runner_unit.run(
                            [WorkUnit("u1", "p1")],
                            lambda u, e, rd, fn=make_u_exc: (_ for _ in ()).throw(fn()),
                        )
                    exc_u = cm_u.exception
                    self.assertIs(type(exc_u), BenchError)
                    self.assertIsNone(exc_u.__cause__)
                    self.assertIsNone(exc_u.__context__)
                    tb_u = "".join(traceback.format_exception(type(exc_u), exc_u, exc_u.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_u)
                    self.assertIn("unit u1 failed", str(exc_u))
                    self.assertIn(expected_u_name, str(exc_u))
                    for leaked in (orig_id, str_id):
                        self.assertNotIn(leaked, str(exc_u))
                        self.assertNotIn(leaked, repr(exc_u))
                        self.assertNotIn(leaked, tb_u)
                    for sentinel in (out_unit / "FAILED", out_unit / "checkpoints" / "u1.FAILED"):
                        self.assertTrue(sentinel.is_file())
                        stext = sentinel.read_text(encoding="utf-8")
                        self.assertIn(expected_u_name, stext)
                        for leaked in (orig_id, str_id):
                            self.assertNotIn(leaked, stext)
                    self.assertIn("step=unit:u1\n", (out_unit / "FAILED").read_text(encoding="utf-8"))

    def test_id_glued_exception_class_names_replaced_with_safe_fallback_through_run_and_main(self):
        """Exception and BaseException subclasses whose class names glue a listed genome ID
        directly to letters (exact or case-insensitive) replace the class name with error or
        stop across normal text, empty text, and raising __str__ through LambdaRunner.run(),
        unit execution, and direct main() with zero listed IDs."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2022)
            alnum_id = "SynCaseAlpha99"
            str_id = "syn-glued-token-02"
            base_ids = set(synthetic_genome_ids(8, seed=2022, prefix="syn_glue"))
            known_ids = base_ids | {dot_id, alnum_id, str_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            def _raise_str_err(_self: BaseException) -> str:
                raise RuntimeError(f"glued str boom on {str_id}")

            glued_stop_cls = type(f"Stop{dot_id}Leak", (BaseException,), {})
            glued_err_cls = type(f"Err{dot_id}Leak", (RuntimeError,), {})
            glued_case_err_cls = type(f"Err{alnum_id.lower()}CaseLeak", (RuntimeError,), {})
            glued_stop_badstr_cls = type(f"Stop{dot_id}BadStr", (BaseException,), {"__str__": _raise_str_err})
            glued_err_badstr_cls = type(f"Err{dot_id}BadStr", (RuntimeError,), {"__str__": _raise_str_err})
            glued_kb_cls = type(f"Kb{dot_id}Stop", (KeyboardInterrupt,), {})

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            forbidden_tokens = (dot_id, alnum_id, alnum_id.lower(), str_id)
            cases = (
                ("stop_normal_text", lambda: glued_stop_cls(f"halt on {dot_id}"), BenchError, "stop", 1),
                ("stop_empty_text", lambda: glued_stop_cls(""), BenchError, "stop", 1),
                ("stop_raising_str", lambda: glued_stop_badstr_cls(f"halt {dot_id}"), BenchError, "stop", 1),
                ("err_normal_text", lambda: glued_err_cls(f"fail on {dot_id}"), BenchError, "error", 1),
                ("err_empty_text", lambda: glued_err_cls(""), BenchError, "error", 1),
                ("err_raising_str", lambda: glued_err_badstr_cls(f"fail {dot_id}"), BenchError, "error", 1),
                ("err_case_insensitive_id", lambda: glued_case_err_cls(f"fail on {alnum_id}"), BenchError, "error", 1),
                ("kbint_glued_name", lambda: glued_kb_cls(f"kb on {dot_id}"), KeyboardInterrupt, "stop", 130),
            )

            for label, make_exc, expected_cls, expected_fallback, expected_rc in cases:
                # 1. Through LambdaRunner.run()
                with self.subTest(layer="run", case=label):
                    out_dir = tdir / f"run_glued_{label}"
                    out_dir.mkdir()
                    runner = _make_runner(out_dir)
                    caught_bs: BaseException | None = None
                    with mock.patch.object(runner, "_run_impl", side_effect=make_exc()):
                        try:
                            runner.run([], lambda u, e, rd: None)
                        except BaseException as exc_bs:  # noqa: BLE001
                            caught_bs = exc_bs
                    if caught_bs is None:
                        self.fail(f"expected {expected_cls.__name__}, got no exception")
                    if not issubclass(type(caught_bs), expected_cls):
                        self.fail(f"expected {expected_cls.__name__}, got {type(caught_bs).__name__}")
                    exc = caught_bs
                    self.assertIs(type(exc), expected_cls)
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    self.assertIn(f"({expected_fallback})", str(exc))
                    for leaked in forbidden_tokens:
                        self.assertNotIn(leaked, str(exc))
                        self.assertNotIn(leaked, repr(exc))
                        self.assertNotIn(leaked, tb_text)
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    self.assertIn(f"({expected_fallback})", failed_text)
                    for leaked in forbidden_tokens:
                        self.assertNotIn(leaked, failed_text)

                # 2. Straight into main()
                with self.subTest(layer="main_direct", case=label):
                    out_cli = tdir / f"main_glued_{label}"
                    err_buf = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", side_effect=make_exc()):
                        with contextlib.redirect_stderr(err_buf):
                            rc = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_cli),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(ids_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, expected_rc)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertIn(expected_fallback, stderr_text)
                    for leaked in forbidden_tokens:
                        self.assertNotIn(leaked, stderr_text)

            # 3. Unit executor raising ID-glued Exception subclass (normal text, empty text, raising __str__)
            unit_cases = (
                ("unit_normal", lambda: glued_err_cls(f"unit fail {dot_id}")),
                ("unit_empty", lambda: glued_err_cls("")),
                ("unit_badstr", lambda: glued_err_badstr_cls(f"unit fail {dot_id}")),
            )
            for label, make_unit_exc in unit_cases:
                with self.subTest(layer="unit_executor", case=label):
                    out_u = tdir / f"run_unit_glued_{label}"
                    runner_u = _make_runner(out_u)
                    with self.assertRaises(BenchError) as cm_u:
                        runner_u.run(
                            [WorkUnit("u1", "p1")],
                            lambda u, e, rd, fn=make_unit_exc: (_ for _ in ()).throw(fn()),
                        )
                    exc_u = cm_u.exception
                    self.assertIsNone(exc_u.__cause__)
                    self.assertIsNone(exc_u.__context__)
                    tb_u = "".join(traceback.format_exception(type(exc_u), exc_u, exc_u.__traceback__))
                    self.assertIn("error", str(exc_u))
                    for leaked in forbidden_tokens:
                        self.assertNotIn(leaked, str(exc_u))
                        self.assertNotIn(leaked, repr(exc_u))
                        self.assertNotIn(leaked, tb_u)
                    for sentinel in (out_u / "FAILED", out_u / "checkpoints" / "u1.FAILED"):
                        self.assertTrue(sentinel.is_file())
                        stext = sentinel.read_text(encoding="utf-8")
                        self.assertIn("error", stext)
                        for leaked in forbidden_tokens:
                            self.assertNotIn(leaked, stext)

    def test_zero_system_exit_during_failed_write_preserves_first_exit_code(self):
        """SystemExit(0) or SystemExit(None) raised during a failed run's FAILED write
        keeps the first stop and its exact exit code across run() and main(), while
        SystemExit(0) and SystemExit(None) as the first stop still exit 0."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2023)
            base_ids = set(synthetic_genome_ids(8, seed=2023, prefix="syn_zse"))
            known_ids = base_ids | {dot_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            first_stops = (
                ("runtime_error", lambda: RuntimeError(f"fail {dot_id}"), BenchError, None, 1),
                ("keyboard_interrupt", lambda: KeyboardInterrupt(f"kb {dot_id}"), KeyboardInterrupt, None, 130),
                ("system_exit_7", lambda: SystemExit(7), SystemExit, 7, 7),
                ("generator_exit", lambda: GeneratorExit(f"gen {dot_id}"), GeneratorExit, None, 1),
                ("cancelled_error", lambda: asyncio.CancelledError(f"cancel {dot_id}"), BenchError, None, 1),
            )
            zero_exits = (
                ("zero_int", lambda: SystemExit(0)),
                ("zero_none", lambda: SystemExit(None)),
            )

            for first_label, make_first, expected_cls, expected_code, expected_rc in first_stops:
                for zero_label, make_zero in zero_exits:
                    # 1. Direct LambdaRunner.run() preserves first exception and code
                    with self.subTest(layer="run", first=first_label, write_stop=zero_label):
                        out_dir = tdir / f"run_zse_{first_label}_{zero_label}"
                        out_dir.mkdir()
                        runner = _make_runner(out_dir)
                        calls = {"n": 0}

                        def raise_zero_on_write(step: str, detail: str, fn=make_zero) -> str:
                            calls["n"] += 1
                            raise fn()

                        caught_zse: BaseException | None = None
                        with mock.patch.object(runner, "_run_impl", side_effect=make_first()):
                            with mock.patch.object(runner, "_write_failed", side_effect=raise_zero_on_write):
                                try:
                                    runner.run([], lambda u, e, rd: None)
                                except BaseException as exc_zse:  # noqa: BLE001
                                    caught_zse = exc_zse
                        self.assertEqual(calls["n"], 1)
                        if caught_zse is None:
                            self.fail(f"expected {expected_cls.__name__}, got no exception")
                        if not issubclass(type(caught_zse), expected_cls):
                            self.fail(f"expected {expected_cls.__name__}, got {type(caught_zse).__name__}")
                        exc = caught_zse
                        self.assertIs(type(exc), expected_cls)
                        self.assertIsNone(exc.__cause__)
                        self.assertIsNone(exc.__context__)
                        if expected_code is not None:
                            self.assertIs(type(exc.code), int)
                            self.assertEqual(exc.code, expected_code)
                        tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        self.assertNotIn(dot_id, str(exc))
                        self.assertNotIn(dot_id, repr(exc))
                        self.assertNotIn(dot_id, tb_text)

                    # 2. CLI main() preserves exact first exit code (never 0)
                    with self.subTest(layer="main", first=first_label, write_stop=zero_label):
                        out_cli = tdir / f"main_zse_{first_label}_{zero_label}"
                        out_cli.mkdir()
                        cli_calls = {"n": 0}

                        def raise_zero_on_cli_write(self_r, step: str, detail: str, fn=make_zero) -> str:
                            cli_calls["n"] += 1
                            raise fn()

                        err_buf = io.StringIO()
                        with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_first()):
                            with mock.patch.object(LambdaRunner, "_write_failed", new=raise_zero_on_cli_write):
                                with contextlib.redirect_stderr(err_buf):
                                    rc = lambda_main([
                                        "--tool", "xgboost",
                                        "--out", str(out_cli),
                                        "--split-scheme", "lineage",
                                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                        "--known-ids", str(ids_file),
                                        "--offline",
                                        "--dry-run",
                                    ])
                        stderr_text = err_buf.getvalue()
                        self.assertEqual(cli_calls["n"], 1)
                        self.assertEqual(rc, expected_rc)
                        self.assertNotIn("Traceback", stderr_text)
                        self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                        self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_text.lower())
                        self.assertNotIn(dot_id, stderr_text)

            # 3. SystemExit(0) and SystemExit(None) as the FIRST stop still exit 0
            for zero_label, make_first_zero in zero_exits:
                for also_raise_on_write in (False, True):
                    with self.subTest(first_zero=zero_label, write_also_zero=also_raise_on_write):
                        out_z = tdir / f"first_zero_{zero_label}_{also_raise_on_write}"
                        out_z.mkdir()
                        runner_z = _make_runner(out_z)
                        write_ctx = (
                            mock.patch.object(runner_z, "_write_failed", side_effect=make_first_zero())
                            if also_raise_on_write
                            else contextlib.nullcontext()
                        )
                        caught_z: BaseException | None = None
                        with mock.patch.object(runner_z, "_run_impl", side_effect=make_first_zero()):
                            with write_ctx:
                                try:
                                    runner_z.run([], lambda u, e, rd: None)
                                except BaseException as exc_z:  # noqa: BLE001
                                    caught_z = exc_z
                        if caught_z is None:
                            self.fail("expected SystemExit, got no exception")
                        if not issubclass(type(caught_z), SystemExit):
                            self.fail(f"expected SystemExit, got {type(caught_z).__name__}")
                        self.assertIs(type(caught_z.code), int)
                        self.assertEqual(caught_z.code, 0)
                        self.assertIsNone(caught_z.__cause__)
                        self.assertIsNone(caught_z.__context__)

                        out_z_cli = tdir / f"first_zero_cli_{zero_label}_{also_raise_on_write}"
                        out_z_cli.mkdir()
                        err_z = io.StringIO()
                        cli_write_ctx = (
                            mock.patch.object(
                                LambdaRunner,
                                "_write_failed",
                                side_effect=lambda *a, fn=make_first_zero, **kw: (_ for _ in ()).throw(fn()),
                            )
                            if also_raise_on_write
                            else contextlib.nullcontext()
                        )
                        with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_first_zero()):
                            with cli_write_ctx:
                                with contextlib.redirect_stderr(err_z):
                                    rc_z = lambda_main([
                                        "--tool", "xgboost",
                                        "--out", str(out_z_cli),
                                        "--split-scheme", "lineage",
                                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                        "--known-ids", str(ids_file),
                                        "--offline",
                                        "--dry-run",
                                    ])
                        self.assertEqual(rc_z, 0)
                        self.assertNotIn("Traceback", err_z.getvalue())
                        self.assertEqual(len(err_z.getvalue().strip().splitlines()), 1)

            # 4. Non-zero SystemExit(1) during FAILED write propagates fresh SystemExit(1) and exits 1
            nonzero_first_stops = (
                ("runtime_error", lambda: RuntimeError(f"fail {dot_id}")),
                ("keyboard_interrupt", lambda: KeyboardInterrupt(f"kb {dot_id}")),
                ("system_exit_7", lambda: SystemExit(7)),
            )
            for first_label, make_first in nonzero_first_stops:
                with self.subTest(layer="run_nonzero_write", first=first_label):
                    out_nz = tdir / f"run_nz_{first_label}"
                    out_nz.mkdir()
                    runner_nz = _make_runner(out_nz)
                    nz_calls = {"n": 0}

                    def raise_one_on_write(step: str, detail: str) -> str:
                        nz_calls["n"] += 1
                        raise SystemExit(1)

                    caught_nz: BaseException | None = None
                    with mock.patch.object(runner_nz, "_run_impl", side_effect=make_first()):
                        with mock.patch.object(runner_nz, "_write_failed", side_effect=raise_one_on_write):
                            try:
                                runner_nz.run([], lambda u, e, rd: None)
                            except BaseException as exc_nz_raw:  # noqa: BLE001
                                caught_nz = exc_nz_raw
                    self.assertEqual(nz_calls["n"], 1)
                    if caught_nz is None:
                        self.fail("expected SystemExit, got no exception")
                    if not issubclass(type(caught_nz), SystemExit):
                        self.fail(f"expected SystemExit, got {type(caught_nz).__name__}")
                    exc_nz = caught_nz
                    self.assertIs(type(exc_nz), SystemExit)
                    self.assertIs(type(exc_nz.code), int)
                    self.assertEqual(exc_nz.code, 1)
                    self.assertIsNone(exc_nz.__cause__)
                    self.assertIsNone(exc_nz.__context__)
                    tb_nz = "".join(traceback.format_exception(type(exc_nz), exc_nz, exc_nz.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_nz)
                    self.assertNotIn(dot_id, str(exc_nz))
                    self.assertNotIn(dot_id, repr(exc_nz))
                    self.assertNotIn(dot_id, tb_nz)

                with self.subTest(layer="main_nonzero_write", first=first_label):
                    out_nz_cli = tdir / f"main_nz_{first_label}"
                    out_nz_cli.mkdir()
                    nz_cli_calls = {"n": 0}

                    def raise_one_on_cli_write(self_r, step: str, detail: str) -> str:
                        nz_cli_calls["n"] += 1
                        raise SystemExit(1)

                    err_nz = io.StringIO()
                    with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_first()):
                        with mock.patch.object(LambdaRunner, "_write_failed", new=raise_one_on_cli_write):
                            with contextlib.redirect_stderr(err_nz):
                                rc_nz = lambda_main([
                                    "--tool", "xgboost",
                                    "--out", str(out_nz_cli),
                                    "--split-scheme", "lineage",
                                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                    "--known-ids", str(ids_file),
                                    "--offline",
                                    "--dry-run",
                                ])
                    stderr_nz = err_nz.getvalue()
                    self.assertEqual(nz_cli_calls["n"], 1)
                    self.assertEqual(rc_nz, 1)
                    self.assertNotIn("Traceback", stderr_nz)
                    self.assertEqual(len(stderr_nz.strip().splitlines()), 1)
                    self.assertTrue(stderr_nz.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_nz.lower())
                    self.assertNotIn(dot_id, stderr_nz)

    def test_second_keyboard_interrupt_during_formatting_leaves_context_and_stderr_clean(self):
        """A second KeyboardInterrupt (empty or carrying a listed ID) raised during str(exc),
        scrub_genome_ids, or formatting after a catch runs outside every except block
        (sys.exc_info() is empty), raises a fresh KeyboardInterrupt with empty __cause__
        and __context__ in run(), exits 130 with one scrubbed stderr line in main(), and
        leaks zero listed IDs."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id_1 = runtime_dot_id(seed=2024)
            dot_id_2 = runtime_dot_id(seed=2025)
            self.assertNotEqual(dot_id_1, dot_id_2)
            base_ids = set(synthetic_genome_ids(8, seed=2024, prefix="syn_kb2"))
            known_ids = base_ids | {dot_id_1, dot_id_2}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            kb2_variants = (
                ("plain_kb2", lambda: KeyboardInterrupt()),
                ("listed_id_kb2", lambda: KeyboardInterrupt(f"kb2 {dot_id_2}")),
            )

            # 1. Second KeyboardInterrupt raised inside str(exc) during formatting
            for kb2_label, make_kb2 in kb2_variants:
                observed_run: list[BaseException | None] = []
                observed_main_direct: list[BaseException | None] = []
                observed_main_via_run: list[BaseException | None] = []

                def _make_kb_str_runtime(sink: list[BaseException | None], fn=make_kb2):
                    class _KbStrRuntime(RuntimeError):
                        def __str__(self) -> str:
                            sink.append(sys.exc_info()[1])
                            raise fn()

                    return _KbStrRuntime(f"outer fail {dot_id_1}")

                def _make_kb_str_stop(sink: list[BaseException | None], fn=make_kb2):
                    class _KbStrStop(BaseException):
                        def __str__(self) -> str:
                            sink.append(sys.exc_info()[1])
                            raise fn()

                    return _KbStrStop(f"outer stop {dot_id_1}")

                def _make_kb_str_bench(sink: list[BaseException | None], fn=make_kb2):
                    class _KbStrBench(BenchError):
                        def __str__(self) -> str:
                            sink.append(sys.exc_info()[1])
                            raise fn()

                    return _KbStrBench(f"outer bench {dot_id_1}")

                def _make_kb_str_sysexit(sink: list[BaseException | None], fn=make_kb2):
                    class _KbStrCode:
                        def __str__(self) -> str:
                            sink.append(sys.exc_info()[1])
                            raise fn()

                    return SystemExit(_KbStrCode())

                for outer_kind, factory in (
                    ("runtime_error", _make_kb_str_runtime),
                    ("base_stop", _make_kb_str_stop),
                    ("bench_error", _make_kb_str_bench),
                    ("system_exit_code", _make_kb_str_sysexit),
                ):
                    # 1a. Through LambdaRunner.run()
                    with self.subTest(stage="str_run", outer=outer_kind, kb2=kb2_label):
                        observed_run.clear()
                        out_dir = tdir / f"str_run_{outer_kind}_{kb2_label}"
                        out_dir.mkdir()
                        runner = _make_runner(out_dir)
                        with mock.patch.object(runner, "_run_impl", side_effect=factory(observed_run)):
                            with self.assertRaises(KeyboardInterrupt) as cm:
                                runner.run([], lambda u, e, rd: None)
                        self.assertEqual(observed_run, [None])
                        exc = cm.exception
                        self.assertIs(type(exc), KeyboardInterrupt)
                        self.assertIsNone(exc.__cause__)
                        self.assertIsNone(exc.__context__)
                        tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        for leaked in (dot_id_1, dot_id_2):
                            self.assertNotIn(leaked, str(exc))
                            self.assertNotIn(leaked, repr(exc))
                            self.assertNotIn(leaked, tb_text)
                        if (out_dir / "FAILED").exists():
                            failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                            for leaked in (dot_id_1, dot_id_2):
                                self.assertNotIn(leaked, failed_text)

                    # 1b. Through main() via real LambdaRunner.run()
                    with self.subTest(stage="str_main_via_run", outer=outer_kind, kb2=kb2_label):
                        observed_main_via_run.clear()
                        out_cli_r = tdir / f"str_main_run_{outer_kind}_{kb2_label}"
                        out_cli_r.mkdir()
                        err_buf_r = io.StringIO()
                        with mock.patch.object(LambdaRunner, "_run_impl", side_effect=factory(observed_main_via_run)):
                            with contextlib.redirect_stderr(err_buf_r):
                                rc_r = lambda_main(_make_cli_argv(out_cli_r))
                        stderr_r = err_buf_r.getvalue()
                        self.assertEqual(observed_main_via_run, [None])
                        self.assertEqual(rc_r, 130)
                        self.assertNotIn("Traceback", stderr_r)
                        self.assertEqual(len(stderr_r.strip().splitlines()), 1)
                        self.assertTrue(stderr_r.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_r.lower())
                        for leaked in (dot_id_1, dot_id_2):
                            self.assertNotIn(leaked, stderr_r)

                    # 1c. Straight into main()
                    with self.subTest(stage="str_main_direct", outer=outer_kind, kb2=kb2_label):
                        observed_main_direct.clear()
                        out_cli_d = tdir / f"str_main_direct_{outer_kind}_{kb2_label}"
                        err_buf_d = io.StringIO()
                        with mock.patch.object(LambdaRunner, "run", side_effect=factory(observed_main_direct)):
                            with contextlib.redirect_stderr(err_buf_d):
                                rc_d = lambda_main(_make_cli_argv(out_cli_d))
                        stderr_d = err_buf_d.getvalue()
                        self.assertEqual(observed_main_direct, [None])
                        self.assertEqual(rc_d, 130)
                        self.assertNotIn("Traceback", stderr_d)
                        self.assertEqual(len(stderr_d.strip().splitlines()), 1)
                        self.assertTrue(stderr_d.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_d.lower())
                        for leaked in (dot_id_1, dot_id_2):
                            self.assertNotIn(leaked, stderr_d)

            # 2. Second KeyboardInterrupt raised inside scrub_genome_ids (once and on every call)
            real_scrub = scrub_genome_ids
            for kb2_label, make_kb2 in kb2_variants:
                for every_call in (False, True):
                    mode_tag = "every_call" if every_call else "first_call"

                    def _make_scrub_patch(sink: list[BaseException | None], fn=make_kb2, repeat=every_call):
                        calls = {"n": 0}

                        def flaky_scrub(text: str, known: set[str] | None = None) -> str:
                            sink.append(sys.exc_info()[1])
                            calls["n"] += 1
                            if repeat or calls["n"] == 1:
                                raise fn()
                            return real_scrub(text, known)

                        return flaky_scrub

                    # 2a. Through LambdaRunner.run()
                    with self.subTest(stage="scrub_run", kb2=kb2_label, mode=mode_tag):
                        seen_run: list[BaseException | None] = []
                        out_s_run = tdir / f"scrub_run_{kb2_label}_{mode_tag}"
                        out_s_run.mkdir()
                        runner_s = _make_runner(out_s_run)
                        with mock.patch.object(
                            runner_s,
                            "_run_impl",
                            side_effect=RuntimeError(f"outer scrub fail {dot_id_1}"),
                        ):
                            with mock.patch(
                                "scripts.bench.run_lambda.scrub_genome_ids",
                                side_effect=_make_scrub_patch(seen_run),
                            ):
                                with self.assertRaises(KeyboardInterrupt) as cm_sr:
                                    runner_s.run([], lambda u, e, rd: None)
                        self.assertGreaterEqual(len(seen_run), 1)
                        self.assertTrue(all(item is None for item in seen_run))
                        exc_sr = cm_sr.exception
                        self.assertIs(type(exc_sr), KeyboardInterrupt)
                        self.assertIsNone(exc_sr.__cause__)
                        self.assertIsNone(exc_sr.__context__)
                        tb_sr = "".join(traceback.format_exception(type(exc_sr), exc_sr, exc_sr.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_sr)
                        for leaked in (dot_id_1, dot_id_2):
                            self.assertNotIn(leaked, str(exc_sr))
                            self.assertNotIn(leaked, repr(exc_sr))
                            self.assertNotIn(leaked, tb_sr)
                        if (out_s_run / "FAILED").exists():
                            failed_sr = (out_s_run / "FAILED").read_text(encoding="utf-8")
                            for leaked in (dot_id_1, dot_id_2):
                                self.assertNotIn(leaked, failed_sr)

                    # 2b. Through main() via real LambdaRunner.run()
                    with self.subTest(stage="scrub_main_via_run", kb2=kb2_label, mode=mode_tag):
                        seen_mr: list[BaseException | None] = []
                        out_s_mr = tdir / f"scrub_main_run_{kb2_label}_{mode_tag}"
                        out_s_mr.mkdir()
                        err_mr = io.StringIO()
                        with mock.patch.object(
                            LambdaRunner,
                            "_run_impl",
                            side_effect=RuntimeError(f"outer scrub fail {dot_id_1}"),
                        ):
                            with mock.patch(
                                "scripts.bench.run_lambda.scrub_genome_ids",
                                side_effect=_make_scrub_patch(seen_mr),
                            ):
                                with contextlib.redirect_stderr(err_mr):
                                    rc_mr = lambda_main(_make_cli_argv(out_s_mr))
                        stderr_mr = err_mr.getvalue()
                        self.assertGreaterEqual(len(seen_mr), 1)
                        self.assertTrue(all(item is None for item in seen_mr))
                        self.assertEqual(rc_mr, 130)
                        self.assertNotIn("Traceback", stderr_mr)
                        self.assertEqual(len(stderr_mr.strip().splitlines()), 1)
                        self.assertTrue(stderr_mr.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_mr.lower())
                        for leaked in (dot_id_1, dot_id_2):
                            self.assertNotIn(leaked, stderr_mr)

                    # 2c. Straight into main()
                    with self.subTest(stage="scrub_main_direct", kb2=kb2_label, mode=mode_tag):
                        seen_md: list[BaseException | None] = []
                        out_s_md = tdir / f"scrub_main_direct_{kb2_label}_{mode_tag}"
                        err_md = io.StringIO()
                        with mock.patch.object(
                            LambdaRunner,
                            "run",
                            side_effect=RuntimeError(f"outer scrub fail {dot_id_1}"),
                        ):
                            with mock.patch(
                                "scripts.bench.run_lambda.scrub_genome_ids",
                                side_effect=_make_scrub_patch(seen_md),
                            ):
                                with contextlib.redirect_stderr(err_md):
                                    rc_md = lambda_main(_make_cli_argv(out_s_md))
                        stderr_md = err_md.getvalue()
                        self.assertGreaterEqual(len(seen_md), 1)
                        self.assertTrue(all(item is None for item in seen_md))
                        self.assertEqual(rc_md, 130)
                        self.assertNotIn("Traceback", stderr_md)
                        self.assertEqual(len(stderr_md.strip().splitlines()), 1)
                        self.assertTrue(stderr_md.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_md.lower())
                        for leaked in (dot_id_1, dot_id_2):
                            self.assertNotIn(leaked, stderr_md)

            # 3. Interrupt arriving right at the _format_caught_exception call boundary in run() and main()
            with self.subTest(stage="format_boundary_run"):
                out_fb_run = tdir / "format_boundary_run"
                out_fb_run.mkdir()
                runner_fb = _make_runner(out_fb_run)
                with mock.patch.object(
                    runner_fb,
                    "_run_impl",
                    side_effect=RuntimeError(f"outer boundary fail {dot_id_1}"),
                ):
                    with mock.patch(
                        "scripts.bench.run_lambda._format_caught_exception",
                        side_effect=KeyboardInterrupt(),
                    ):
                        with self.assertRaises(KeyboardInterrupt) as cm_fbr:
                            runner_fb.run([], lambda u, e, rd: None)
                self.assertIsNone(cm_fbr.exception.__cause__)
                self.assertIsNone(cm_fbr.exception.__context__)
                tb_fbr = "".join(
                    traceback.format_exception(type(cm_fbr.exception), cm_fbr.exception, cm_fbr.exception.__traceback__)
                )
                self.assertNotIn("During handling of the above exception", tb_fbr)
                self.assertNotIn(dot_id_1, tb_fbr)

            with self.subTest(stage="format_boundary_main"):
                out_fb_main = tdir / "format_boundary_main"
                with mock.patch.object(
                    LambdaRunner,
                    "run",
                    side_effect=RuntimeError(f"outer boundary fail {dot_id_1}"),
                ):
                    with mock.patch(
                        "scripts.bench.run_lambda._format_caught_exception",
                        side_effect=KeyboardInterrupt(),
                    ):
                        with self.assertRaises(KeyboardInterrupt) as cm_fbm:
                            _runner_main(_make_cli_argv(out_fb_main))
                self.assertIsNone(cm_fbm.exception.__cause__)
                self.assertIsNone(cm_fbm.exception.__context__)
                tb_fbm = "".join(
                    traceback.format_exception(type(cm_fbm.exception), cm_fbm.exception, cm_fbm.exception.__traceback__)
                )
                self.assertNotIn("During handling of the above exception", tb_fbm)
                self.assertNotIn(dot_id_1, tb_fbm)

            # 4. Any BaseException stop during main()'s stderr print returns 130 on KeyboardInterrupt
            # and the run's exit_code otherwise, with zero traceback and zero listed IDs
            print_outer_cases = (
                ("runtime_error", lambda: RuntimeError(f"outer print fail {dot_id_1}"), 1),
                ("system_exit_7", lambda: SystemExit(7), 7),
            )
            print_stop_cases = (
                ("plain_kb2", lambda: KeyboardInterrupt(), True),
                ("listed_id_kb2", lambda: KeyboardInterrupt(f"kb2 {dot_id_2}"), True),
                ("zero_int", lambda: SystemExit(0), False),
                ("zero_none", lambda: SystemExit(None), False),
                ("cancelled_error", lambda: asyncio.CancelledError(f"print-cancel {dot_id_2}"), False),
                ("generator_exit", lambda: GeneratorExit(f"print-gen {dot_id_2}"), False),
            )
            for outer_label, make_outer_exc, base_rc in print_outer_cases:
                for stop_label, make_print_stop, is_kbint in print_stop_cases:
                    expected_print_rc = 130 if is_kbint else base_rc
                    for outer_mode in ("main_direct", "main_via_run"):
                        # 4a. Raised inside sys.stderr.write
                        with self.subTest(
                            stage="print_stderr_write",
                            outer_exc=outer_label,
                            outer_mode=outer_mode,
                            print_stop=stop_label,
                        ):
                            out_pw = tdir / f"print_write_{outer_label}_{outer_mode}_{stop_label}"
                            out_pw.mkdir()
                            written_chunks: list[str] = []

                            class _StoppingStderr:
                                def write(self, text: str, fn=make_print_stop) -> int:
                                    written_chunks.append(text)
                                    raise fn()

                                def flush(self) -> None:
                                    pass

                            rc_pw: int | None = None
                            unexpected_type: str | None = None
                            patch_target = "run" if outer_mode == "main_direct" else "_run_impl"
                            with mock.patch.object(
                                LambdaRunner,
                                patch_target,
                                side_effect=make_outer_exc(),
                            ):
                                with contextlib.redirect_stderr(_StoppingStderr()):
                                    try:
                                        rc_pw = lambda_main(_make_cli_argv(out_pw))
                                    except BaseException as unexpected:  # noqa: BLE001
                                        unexpected_type = type(unexpected).__name__
                            if unexpected_type is not None:
                                self.fail(f"main() leaked {unexpected_type} during stderr write")
                            self.assertEqual(rc_pw, expected_print_rc)
                            joined_pw = "".join(written_chunks)
                            self.assertNotIn("Traceback", joined_pw)
                            for leaked in (dot_id_1, dot_id_2):
                                self.assertNotIn(leaked, joined_pw)

                        # 4b. Raised inside builtins.print when printing the CLI stderr line
                        with self.subTest(
                            stage="print_builtin",
                            outer_exc=outer_label,
                            outer_mode=outer_mode,
                            print_stop=stop_label,
                        ):
                            out_pb = tdir / f"print_builtin_{outer_label}_{outer_mode}_{stop_label}"
                            out_pb.mkdir()
                            err_pb = io.StringIO()
                            real_print = print
                            print_calls = {"n": 0}

                            def stopping_print(*p_args, fn=make_print_stop, **p_kwargs):
                                if p_kwargs.get("file") is sys.stderr:
                                    print_calls["n"] += 1
                                    raise fn()
                                return real_print(*p_args, **p_kwargs)

                            rc_pb: int | None = None
                            unexpected_type: str | None = None
                            patch_target = "run" if outer_mode == "main_direct" else "_run_impl"
                            with mock.patch.object(
                                LambdaRunner,
                                patch_target,
                                side_effect=make_outer_exc(),
                            ):
                                with contextlib.redirect_stderr(err_pb):
                                    with mock.patch("builtins.print", side_effect=stopping_print):
                                        try:
                                            rc_pb = lambda_main(_make_cli_argv(out_pb))
                                        except BaseException as unexpected:  # noqa: BLE001
                                            unexpected_type = type(unexpected).__name__
                            if unexpected_type is not None:
                                self.fail(f"main() leaked {unexpected_type} during print")
                            self.assertEqual(print_calls["n"], 1)
                            self.assertEqual(rc_pb, expected_print_rc)
                            stderr_pb = err_pb.getvalue()
                            self.assertNotIn("Traceback", stderr_pb)
                            for leaked in (dot_id_1, dot_id_2):
                                self.assertNotIn(leaked, stderr_pb)

            # 5. Module-wide AST guard: every ExceptHandler across all functions and module scope
            # in run_lambda.py contains zero calls and zero raises
            rl_tree = ast.parse((REPO_ROOT / "scripts" / "bench" / "run_lambda.py").read_text(encoding="utf-8"))
            visited_funcs: set[str] = set()
            handler_calls: list[tuple[str, int, str]] = []
            handler_raises: list[tuple[str, int, str]] = []
            for node in ast.walk(rl_tree):
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    visited_funcs.add(node.name)
                    for sub in ast.walk(node):
                        if isinstance(sub, ast.ExceptHandler):
                            for inner in ast.walk(sub):
                                if isinstance(inner, ast.Call):
                                    handler_calls.append((node.name, inner.lineno, ast.unparse(inner)))
                                if isinstance(inner, ast.Raise):
                                    handler_raises.append((node.name, inner.lineno, ast.unparse(inner)))
            module_handler_calls = [
                (sub.lineno, inner.lineno, ast.unparse(inner))
                for sub in ast.walk(rl_tree)
                if isinstance(sub, ast.ExceptHandler)
                for inner in ast.walk(sub)
                if isinstance(inner, ast.Call)
            ]
            module_handler_raises = [
                (sub.lineno, inner.lineno, ast.unparse(inner))
                for sub in ast.walk(rl_tree)
                if isinstance(sub, ast.ExceptHandler)
                for inner in ast.walk(sub)
                if isinstance(inner, ast.Raise)
            ]
            required_funcs = {
                "load_known_ids_file",
                "_verify_resume_mark",
                "_to_plain_str",
                "_safe_getattr",
                "_safe_str_value",
                "_safe_int_value",
                "_safe_os_strerror",
                "_safe_scrub",
                "_safe_type_name",
                "_is_zero_system_exit",
                "_format_caught_exception_once",
                "_format_fallback_outcome",
                "_format_caught_exception",
                "_write_failed_after_handler",
                "_write_failed_in_run_impl",
                "run",
                "_run_impl",
                "main",
            }
            self.assertTrue(required_funcs <= visited_funcs, f"missing functions: {required_funcs - visited_funcs}")
            self.assertEqual(handler_calls, [])
            self.assertEqual(module_handler_calls, [])
            self.assertEqual(handler_raises, [])
            self.assertEqual(module_handler_raises, [])

    def test_real_run_impl_zero_system_exit_during_failed_write_preserves_bench_error_and_exit_one(self):
        """Drive real LambdaRunner._run_impl() (without mocking _run_impl) across all 14
        failure-write sites (all 12 FAILED writes plus unit timing row and unit .FAILED mark)
        when SystemExit(0) or SystemExit(None) fires, verifying the first BenchError with empty
        __cause__ and __context__, exit code 1, single-line scrubbed stderr without traceback,
        and zero listed IDs across run(), main(), and a real subprocess for all 14 sites."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            adapter = load_adapter("tbprofiler")
            dot_id = runtime_dot_id(seed=2026)
            base_ids = set(synthetic_genome_ids(59, seed=2026, prefix="syn_ri"))
            known_ids = base_ids | {dot_id}
            result_doc = _clean_result_doc(adapter, known_ids)
            db_file = tdir / "tbdb_14.bin"
            db_file.write_bytes(b"synthetic-14-write-db")
            db_sha = hash_path_deterministic(db_file)
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            missing_lock = tdir / f"missing_preflight_{dot_id}.lock"
            real_run = LambdaRunner.run
            real_write_atomic = _write_atomic
            real_sha256_file = sha256_file
            real_read_bytes = Path.read_bytes

            def _make_runner(out_dir: Path, *, env_lock: Path | None = None) -> LambdaRunner:
                return LambdaRunner(
                    adapter,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    db_path=db_file,
                    expected_db_sha256=db_sha,
                    env_lock_path=env_lock,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path, *, env_lock: Path | None = None) -> list[str]:
                argv = [
                    "--tool", "tbprofiler",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--db-path", str(db_file),
                    "--expected-db-sha256", db_sha,
                    "--dry-run",
                ]
                if env_lock is not None:
                    argv.extend(["--env-lock", str(env_lock)])
                return argv

            def exec_clean_res(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                res_p = rdir / "u1.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                return res_p

            def exec_unit_boom(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                raise RuntimeError(f"real unit boom on {dot_id}")

            def exec_drop_manifest(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                res_p = rdir / "u1.result.json"
                write_result_atomic(res_p, result_doc, known_genome_ids=known_ids)
                (rdir.parent / "run-manifest.json").unlink()
                return res_p

            def exec_bad_format(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                bad_doc = dict(result_doc)
                bad_doc["format"] = dot_id
                p = rdir / "u1.result.json"
                p.write_text(json.dumps(bad_doc, sort_keys=True) + "\n", encoding="utf-8")
                return p

            zero_exits = (
                ("zero_int", "0", lambda: SystemExit(0)),
                ("zero_none", "None", lambda: SystemExit(None)),
            )

            def _patch_write_failed(make_zero, hits: dict[str, int]):
                def raise_zero(self_r, step: str, detail: str) -> str:
                    hits["n"] += 1
                    raise make_zero()

                return mock.patch.object(LambdaRunner, "_write_failed", new=raise_zero)

            def _patch_timing_row(make_zero, hits: dict[str, int]):
                def raise_zero(tp: Path, row: dict[str, object]) -> None:
                    hits["n"] += 1
                    raise make_zero()

                return mock.patch("scripts.bench.run_lambda._append_timing_row", side_effect=raise_zero)

            def _patch_unit_failed_mark(out_dir: Path, make_zero, hits: dict[str, int]):
                target = (out_dir / "checkpoints" / "u1.FAILED").resolve()

                def raise_zero(path: Path, data: bytes) -> None:
                    if Path(path).resolve() == target:
                        hits["n"] += 1
                        raise make_zero()
                    return real_write_atomic(path, data)

                return mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=raise_zero)

            def _setup_mkdir_dir(out_dir: Path) -> None:
                out_dir.mkdir(parents=True, exist_ok=True)

            def _setup_mkdir_clash(out_dir: Path) -> None:
                out_dir.mkdir(parents=True, exist_ok=True)
                (out_dir / "checkpoints").write_text("blocker\n", encoding="utf-8")

            def _setup_manifest_exists(out_dir: Path) -> None:
                _make_runner(out_dir).run([WorkUnit("u1", "p1")], lambda u, e, rd: None)

            def _setup_resumable_unit(out_dir: Path) -> None:
                _make_runner(out_dir).run([WorkUnit("u1", "p1")], exec_clean_res)

            def _extra_manifest_read_err(out_dir: Path):
                target = (out_dir / "run-manifest.json").resolve()

                def fake_read_bytes(path_self: Path) -> bytes:
                    if path_self.resolve() == target:
                        raise PermissionError(13, "Permission denied", str(path_self))
                    return real_read_bytes(path_self)

                return mock.patch.object(Path, "read_bytes", fake_read_bytes)

            def _extra_resume_verify_err(out_dir: Path):
                target = (out_dir / "results" / "u1.result.json").resolve()

                def fake_sha(path: Path) -> str:
                    if Path(path).resolve() == target:
                        raise PermissionError(13, "Permission denied", str(path))
                    return real_sha256_file(path)

                return mock.patch("scripts.bench.run_lambda.sha256_file", side_effect=fake_sha)

            def _extra_sha_fail_on_call(out_dir: Path, target_call: int):
                target = (out_dir / "results" / "u1.result.json").resolve()
                seen = {"n": 0}

                def fake_sha(path: Path) -> str:
                    if Path(path).resolve() == target:
                        seen["n"] += 1
                        if seen["n"] == target_call:
                            raise OSError(f"read failed for {dot_id}")
                    return real_sha256_file(path)

                return mock.patch("scripts.bench.run_lambda.sha256_file", side_effect=fake_sha)

            # All 14 failure-write sites inside _run_impl()
            site_specs = (
                (
                    "unit_validate_invalid",
                    _setup_mkdir_dir,
                    [WorkUnit(f"dir/{dot_id}", "p1")],
                    lambda u, e, rd: None,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "unit at index 0",
                ),
                (
                    "unit_validate_duplicate",
                    _setup_mkdir_dir,
                    [WorkUnit("u1", "p1"), WorkUnit("u1", "p2")],
                    lambda u, e, rd: None,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "duplicate unit_id",
                ),
                (
                    "output_dir_mkdir",
                    _setup_mkdir_clash,
                    [],
                    lambda u, e, rd: None,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "cannot create output directory",
                ),
                (
                    "preflight",
                    lambda od: None,
                    [],
                    lambda u, e, rd: None,
                    missing_lock,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "refused: env lock cannot be read (FileNotFoundError: No such file or directory)",
                ),
                (
                    "manifest_resume_read",
                    _setup_manifest_exists,
                    [WorkUnit("u1", "p1")],
                    lambda u, e, rd: None,
                    None,
                    _extra_manifest_read_err,
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "Permission denied",
                ),
                (
                    "manifest_resume_diff",
                    _setup_manifest_exists,
                    [WorkUnit("u1", "p_changed")],
                    lambda u, e, rd: None,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "run-manifest.json differs",
                ),
                (
                    "resume_verify",
                    _setup_resumable_unit,
                    [WorkUnit("u1", "p1")],
                    exec_clean_res,
                    None,
                    _extra_resume_verify_err,
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "resume cannot read recorded result file",
                ),
                (
                    "unit_timing_row",
                    lambda od: None,
                    [WorkUnit("u1", "p1")],
                    exec_unit_boom,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_timing_row(fn, h),
                    "unit u1 failed",
                ),
                (
                    "unit_failed_mark",
                    lambda od: None,
                    [WorkUnit("u1", "p1")],
                    exec_unit_boom,
                    None,
                    lambda od: contextlib.nullcontext(),
                    _patch_unit_failed_mark,
                    "unit u1 failed",
                ),
                (
                    "unit_failed_sentinel",
                    lambda od: None,
                    [WorkUnit("u1", "p1")],
                    exec_unit_boom,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "unit u1 failed",
                ),
                (
                    "result_verify",
                    lambda od: None,
                    [WorkUnit("u1", "p1")],
                    exec_clean_res,
                    None,
                    lambda od: _extra_sha_fail_on_call(od, 2),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "[genome_id]",
                ),
                (
                    "hygiene_manifest",
                    lambda od: None,
                    [WorkUnit("u1", "p1")],
                    exec_drop_manifest,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "run-manifest.json",
                ),
                (
                    "hygiene_result_file",
                    lambda od: None,
                    [WorkUnit("u1", "p1")],
                    exec_bad_format,
                    None,
                    lambda od: contextlib.nullcontext(),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "result format",
                ),
                (
                    "done_verify",
                    lambda od: None,
                    [WorkUnit("u1", "p1")],
                    exec_clean_res,
                    None,
                    lambda od: _extra_sha_fail_on_call(od, 3),
                    lambda od, fn, h: _patch_write_failed(fn, h),
                    "[genome_id]",
                ),
            )
            self.assertEqual(len(site_specs), 14)

            for (
                site_name,
                setup_fn,
                site_units,
                site_exec,
                site_lock,
                extra_ctx_fn,
                write_patch_fn,
                expected_sub,
            ) in site_specs:
                for zero_label, _zero_arg, make_zero in zero_exits:
                    # 1. Direct real runner.run() -> real _run_impl()
                    with self.subTest(layer="run", site=site_name, write_stop=zero_label):
                        out_dir = tdir / f"ri_run_{site_name}_{zero_label}_{dot_id}"
                        setup_fn(out_dir)
                        runner = _make_runner(out_dir, env_lock=site_lock)
                        hits = {"n": 0}
                        exc: BaseException | None = None
                        with extra_ctx_fn(out_dir):
                            with write_patch_fn(out_dir, make_zero, hits):
                                try:
                                    runner.run(site_units, site_exec)
                                except BaseException as caught_exc:  # noqa: BLE001
                                    exc = caught_exc
                        self.assertEqual(hits["n"], 1, f"{site_name} write hook did not fire once")
                        if exc is None:
                            self.fail(f"{site_name} expected BenchError, got no exception")
                        if not issubclass(type(exc), BenchError):
                            self.fail(f"{site_name} expected BenchError, got {type(exc).__name__}")
                        self.assertIs(type(exc), BenchError)
                        self.assertIsNone(exc.__cause__)
                        self.assertIsNone(exc.__context__)
                        tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        self.assertIn(expected_sub, str(exc))
                        self.assertNotIn(dot_id, str(exc))
                        self.assertNotIn(dot_id, repr(exc))
                        self.assertNotIn(dot_id, tb_text)

                    # 2. In-process main() -> real runner.run() -> real _run_impl()
                    with self.subTest(layer="main", site=site_name, write_stop=zero_label):
                        out_cli = tdir / f"ri_main_{site_name}_{zero_label}_{dot_id}"
                        setup_fn(out_cli)
                        cli_argv = _make_cli_argv(out_cli, env_lock=site_lock)
                        cli_hits = {"n": 0}

                        def forward_site_run(
                            self_r,
                            _u,
                            executor=None,
                            u_list=site_units,
                            fn=site_exec,
                            **kw,
                        ):
                            return real_run(self_r, u_list, fn, **kw)

                        run_ctx = (
                            mock.patch.object(LambdaRunner, "run", new=forward_site_run)
                            if site_units
                            else contextlib.nullcontext()
                        )
                        err_buf = io.StringIO()
                        rc: int | None = None
                        unexpected_type: str | None = None
                        with run_ctx:
                            with extra_ctx_fn(out_cli):
                                with write_patch_fn(out_cli, make_zero, cli_hits):
                                    with contextlib.redirect_stderr(err_buf):
                                        try:
                                            rc = lambda_main(cli_argv)
                                        except BaseException as unexpected:  # noqa: BLE001
                                            unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type} on {site_name}")
                        stderr_text = err_buf.getvalue()
                        self.assertEqual(cli_hits["n"], 1, f"{site_name} CLI write hook did not fire once")
                        self.assertEqual(rc, 1)
                        self.assertNotIn("Traceback", stderr_text)
                        self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                        self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_text.lower())
                        self.assertIn(expected_sub, stderr_text)
                        self.assertNotIn(dot_id, stderr_text)

            # 3. Real subprocess end-to-end across all 14 failure-write sites in _run_impl()
            clean_result_file = tdir / "sub_clean_result.json"
            write_result_atomic(clean_result_file, result_doc, known_genome_ids=known_ids)
            sub_driver = "\n".join([
                "import json",
                "import sys",
                "from pathlib import Path",
                "sys.path.insert(0, '.')",
                "from unittest import mock",
                "from scripts.bench import run_lambda",
                "site = sys.argv[1]",
                "zero_kind = sys.argv[2]",
                "token = sys.argv[3]",
                "out_path = Path(sys.argv[4]).resolve()",
                "clean_res_path = Path(sys.argv[5]).resolve()",
                "argv = sys.argv[6:]",
                "clean_bytes = clean_res_path.read_bytes()",
                "real_run = run_lambda.LambdaRunner.run",
                "real_write_atomic = run_lambda._write_atomic",
                "real_sha256_file = run_lambda.sha256_file",
                "real_read_bytes = Path.read_bytes",
                "hits = {'n': 0}",
                "def make_stop():",
                "    return SystemExit(0 if zero_kind == '0' else None)",
                "def fake_write(self_r, step, detail):",
                "    hits['n'] += 1",
                "    raise make_stop()",
                "def fake_timing(tp, row):",
                "    hits['n'] += 1",
                "    raise make_stop()",
                "def fake_atomic(path, data):",
                "    if Path(path).resolve() == (out_path / 'checkpoints' / 'u1.FAILED').resolve():",
                "        hits['n'] += 1",
                "        raise make_stop()",
                "    return real_write_atomic(path, data)",
                "def clean_exec(u, env, rdir):",
                "    res_p = rdir / 'u1.result.json'",
                "    res_p.write_bytes(clean_bytes)",
                "    return res_p",
                "def unit_exec(u, env, rdir):",
                "    raise RuntimeError(f'sub unit boom on {token}')",
                "def drop_manifest_exec(u, env, rdir):",
                "    res_p = clean_exec(u, env, rdir)",
                "    (rdir.parent / 'run-manifest.json').unlink()",
                "    return res_p",
                "def bad_format_exec(u, env, rdir):",
                "    bad_doc = json.loads(clean_bytes.decode('utf-8'))",
                "    bad_doc['format'] = token",
                "    res_p = rdir / 'u1.result.json'",
                "    res_p.write_text(json.dumps(bad_doc, sort_keys=True) + '\\n', encoding='utf-8')",
                "    return res_p",
                "site_units = None",
                "site_exec = lambda u, env, rdir: None",
                "if site == 'unit_validate_invalid':",
                "    site_units = [run_lambda.WorkUnit(f'dir/{token}', 'p1')]",
                "elif site == 'unit_validate_duplicate':",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1'), run_lambda.WorkUnit('u1', 'p2')]",
                "elif site == 'manifest_resume_read':",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1')]",
                "elif site == 'manifest_resume_diff':",
                "    site_units = [run_lambda.WorkUnit('u1', 'p_changed')]",
                "elif site == 'resume_verify':",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1')]",
                "    site_exec = clean_exec",
                "elif site in ('unit_timing_row', 'unit_failed_mark', 'unit_failed_sentinel'):",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1')]",
                "    site_exec = unit_exec",
                "elif site in ('result_verify', 'done_verify'):",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1')]",
                "    site_exec = clean_exec",
                "elif site == 'hygiene_manifest':",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1')]",
                "    site_exec = drop_manifest_exec",
                "elif site == 'hygiene_result_file':",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1')]",
                "    site_exec = bad_format_exec",
                "def forward_run(self_r, _u, executor=None, **kw):",
                "    return real_run(self_r, site_units, site_exec, **kw)",
                "patches = []",
                "if site == 'unit_timing_row':",
                "    patches.append(mock.patch('scripts.bench.run_lambda._append_timing_row', side_effect=fake_timing))",
                "elif site == 'unit_failed_mark':",
                "    patches.append(mock.patch('scripts.bench.run_lambda._write_atomic', side_effect=fake_atomic))",
                "else:",
                "    patches.append(mock.patch.object(run_lambda.LambdaRunner, '_write_failed', new=fake_write))",
                "if site == 'manifest_resume_read':",
                "    target_man = (out_path / 'run-manifest.json').resolve()",
                "    def fake_read_bytes(path_self):",
                "        if path_self.resolve() == target_man:",
                "            raise PermissionError(13, 'Permission denied', str(path_self))",
                "        return real_read_bytes(path_self)",
                "    patches.append(mock.patch.object(Path, 'read_bytes', fake_read_bytes))",
                "elif site == 'resume_verify':",
                "    target_res = (out_path / 'results' / 'u1.result.json').resolve()",
                "    def fake_resume_sha(path):",
                "        if Path(path).resolve() == target_res:",
                "            raise PermissionError(13, 'Permission denied', str(path))",
                "        return real_sha256_file(path)",
                "    patches.append(mock.patch('scripts.bench.run_lambda.sha256_file', side_effect=fake_resume_sha))",
                "elif site in ('result_verify', 'done_verify'):",
                "    target_res = (out_path / 'results' / 'u1.result.json').resolve()",
                "    target_call = 2 if site == 'result_verify' else 3",
                "    seen = {'n': 0}",
                "    def fake_call_sha(path):",
                "        if Path(path).resolve() == target_res:",
                "            seen['n'] += 1",
                "            if seen['n'] == target_call:",
                "                raise OSError(f'read failed for {token}')",
                "        return real_sha256_file(path)",
                "    patches.append(mock.patch('scripts.bench.run_lambda.sha256_file', side_effect=fake_call_sha))",
                "if site_units is not None:",
                "    patches.append(mock.patch.object(run_lambda.LambdaRunner, 'run', new=forward_run))",
                "for p in patches:",
                "    p.start()",
                "try:",
                "    rc = run_lambda.main(argv)",
                "finally:",
                "    for p in reversed(patches):",
                "        p.stop()",
                "if hits['n'] != 1:",
                "    print(f'hook-count-mismatch:{site}:{hits[\"n\"]}', file=sys.stderr)",
                "    sys.exit(99)",
                "sys.exit(rc)",
            ])

            for (
                site_name,
                setup_fn,
                _site_units,
                _site_exec,
                site_lock,
                _extra_ctx_fn,
                _write_patch_fn,
                expected_sub,
            ) in site_specs:
                for zero_label, zero_arg, _make_zero in zero_exits:
                    with self.subTest(layer="subprocess", site=site_name, write_stop=zero_label):
                        out_sub = tdir / f"ri_sub_{site_name}_{zero_label}_{dot_id}"
                        setup_fn(out_sub)
                        sub_argv = _make_cli_argv(out_sub, env_lock=site_lock)
                        proc = subprocess.run(
                            [
                                sys.executable, "-I", "-B", "-c", sub_driver,
                                site_name, zero_arg, dot_id, str(out_sub), str(clean_result_file),
                                *sub_argv,
                            ],
                            cwd=str(REPO_ROOT),
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(proc.returncode, 1)
                        self.assertEqual(proc.stdout, "")
                        self.assertNotIn("Traceback", proc.stderr)
                        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
                        self.assertTrue(proc.stderr.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", proc.stderr.lower())
                        self.assertIn(expected_sub, proc.stderr)
                        self.assertNotIn(dot_id, proc.stderr)
                        self.assertNotIn(dot_id, proc.stdout)

    def test_raising_attribute_reads_subclass_strings_and_first_pass_fallback(self):
        """Plain str conversion in _safe_str_value, guarded SystemExit.code and OSError.strerror
        reads, and the outer catch around _format_caught_exception_once keep zero listed IDs,
        fresh raises with empty __cause__ and __context__, single-line stderr without traceback,
        and exit code 1 across run() and main()."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            orig_id = runtime_dot_id(seed=2027)
            read_id = "syn-badread-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2027, prefix="syn_rd"))
            known_ids = base_ids | {orig_id, read_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            class _StripRaisingStr(str):
                def strip(self, *args, **kwargs) -> str:
                    raise RuntimeError(f"strip boom on {read_id}")

            class _EvilStrReturnError(RuntimeError):
                def __str__(self) -> str:
                    return _StripRaisingStr(f"visible detail {orig_id}")

            class _RaisingCodeSystemExit(SystemExit):
                @property
                def code(self):
                    raise RuntimeError(f"code prop boom on {read_id}")

            class _RaisingStrerrorOSError(OSError):
                @property
                def strerror(self):
                    raise RuntimeError(f"strerror prop boom on {read_id}")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            # 1. Direct helper checks (exact plain str, guarded .code, guarded .strerror)
            plain_from_sub = _safe_str_value(_EvilStrReturnError())
            self.assertIsNotNone(plain_from_sub)
            self.assertIs(type(plain_from_sub), str)
            self.assertEqual(plain_from_sub.strip(), f"visible detail {orig_id}")

            plain_direct = _safe_str_value(_StripRaisingStr(f"direct {orig_id}"))
            self.assertIsNotNone(plain_direct)
            self.assertIs(type(plain_direct), str)
            self.assertEqual(plain_direct.strip(), f"direct {orig_id}")

            self.assertFalse(_is_zero_system_exit(_RaisingCodeSystemExit()))

            kind_sc, code_sc, msg_sc = _format_caught_exception_once(
                _RaisingCodeSystemExit(), known_ids, for_cli=False,
            )
            self.assertEqual((kind_sc, code_sc), ("SystemExit", None))
            self.assertEqual(msg_sc, "runner exited (_RaisingCodeSystemExit)")
            kind_sc_cli, code_sc_cli, msg_sc_cli = _format_caught_exception_once(
                _RaisingCodeSystemExit(), known_ids, for_cli=True,
            )
            self.assertEqual((kind_sc_cli, code_sc_cli), ("SystemExit", 1))
            self.assertEqual(msg_sc_cli, "run_lambda.py: refused: _RaisingCodeSystemExit")

            kind_os, code_os, msg_os = _format_caught_exception_once(
                _RaisingStrerrorOSError(), known_ids, for_cli=False,
            )
            self.assertEqual((kind_os, code_os), ("Exception", 1))
            self.assertEqual(msg_os, "runner I/O failed (_RaisingStrerrorOSError)")
            kind_os_cli, code_os_cli, msg_os_cli = _format_caught_exception_once(
                _RaisingStrerrorOSError(), known_ids, for_cli=True,
            )
            self.assertEqual((kind_os_cli, code_os_cli), ("Exception", 1))
            self.assertEqual(msg_os_cli, "run_lambda.py: refused: _RaisingStrerrorOSError")

            # 2. All 3 raising reads + hostile str-subclass strerror through run() and main()
            cases = (
                (
                    "str_subclass_strip_raises",
                    lambda: _EvilStrReturnError(f"orig {orig_id}"),
                    BenchError,
                    "visible detail [genome_id]",
                    "visible detail [genome_id]",
                ),
                (
                    "system_exit_code_raises",
                    lambda: _RaisingCodeSystemExit(f"orig {orig_id}"),
                    SystemExit,
                    "runner exited (_RaisingCodeSystemExit)",
                    "_RaisingCodeSystemExit",
                ),
                (
                    "oserror_strerror_raises",
                    lambda: _RaisingStrerrorOSError(13, f"orig {orig_id}"),
                    BenchError,
                    "runner I/O failed (_RaisingStrerrorOSError)",
                    "_RaisingStrerrorOSError",
                ),
                (
                    "oserror_strerror_subclass_strip_raises",
                    lambda: OSError(13, _StripRaisingStr(f"denied on {orig_id}")),
                    BenchError,
                    "runner I/O failed (PermissionError): denied on [genome_id]",
                    "denied on [genome_id]",
                ),
            )

            for label, make_exc, expected_cls, expected_run_sub, expected_cli_sub in cases:
                # 2a. Through LambdaRunner.run()
                with self.subTest(layer="run", case=label):
                    out_dir = tdir / f"rd_run_{label}"
                    out_dir.mkdir()
                    runner = _make_runner(out_dir)
                    orig = make_exc()
                    caught: BaseException | None = None
                    with mock.patch.object(runner, "_run_impl", side_effect=orig):
                        try:
                            runner.run([], lambda u, e, rd: None)
                        except BaseException as exc_rd:  # noqa: BLE001
                            caught = exc_rd
                    if caught is None:
                        self.fail(f"expected {expected_cls.__name__}, got no exception")
                    if not issubclass(type(caught), expected_cls):
                        self.fail(f"expected {expected_cls.__name__}, got {type(caught).__name__}")
                    self.assertIsNot(caught, orig)
                    self.assertIs(type(caught), expected_cls)
                    self.assertIsNone(caught.__cause__)
                    self.assertIsNone(caught.__context__)
                    tb_text = "".join(traceback.format_exception(type(caught), caught, caught.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    self.assertIn(expected_run_sub, str(caught))
                    for leaked in (orig_id, read_id):
                        self.assertNotIn(leaked, str(caught))
                        self.assertNotIn(leaked, repr(caught))
                        self.assertNotIn(leaked, tb_text)
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    for leaked in (orig_id, read_id):
                        self.assertNotIn(leaked, failed_text)

                # 2b. Straight into main()
                with self.subTest(layer="main_direct", case=label):
                    out_d = tdir / f"rd_main_direct_{label}"
                    err_d = io.StringIO()
                    with mock.patch.object(LambdaRunner, "run", side_effect=make_exc()):
                        with contextlib.redirect_stderr(err_d):
                            rc_d = lambda_main(_make_cli_argv(out_d))
                    stderr_d = err_d.getvalue()
                    self.assertEqual(rc_d, 1)
                    self.assertNotIn("Traceback", stderr_d)
                    self.assertEqual(len(stderr_d.strip().splitlines()), 1)
                    self.assertTrue(stderr_d.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_d.lower())
                    self.assertIn(expected_cli_sub, stderr_d)
                    for leaked in (orig_id, read_id):
                        self.assertNotIn(leaked, stderr_d)

                # 2c. Through main() via real LambdaRunner.run()
                with self.subTest(layer="main_via_run", case=label):
                    out_r = tdir / f"rd_main_run_{label}"
                    out_r.mkdir()
                    err_r = io.StringIO()
                    with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_exc()):
                        with contextlib.redirect_stderr(err_r):
                            rc_r = lambda_main(_make_cli_argv(out_r))
                    stderr_r = err_r.getvalue()
                    self.assertEqual(rc_r, 1)
                    self.assertNotIn("Traceback", stderr_r)
                    self.assertEqual(len(stderr_r.strip().splitlines()), 1)
                    self.assertTrue(stderr_r.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_r.lower())
                    self.assertIn(expected_cli_sub, stderr_r)
                    for leaked in (orig_id, read_id):
                        self.assertNotIn(leaked, stderr_r)
                    self.assertTrue((out_r / "FAILED").is_file())
                    failed_r = (out_r / "FAILED").read_text(encoding="utf-8")
                    for leaked in (orig_id, read_id):
                        self.assertNotIn(leaked, failed_r)

            # 3. Unexpected Exception and BaseException stops inside _format_caught_exception_once
            # fall back to the safe type name with zero listed IDs and exact exit codes
            first_pass_cases = (
                ("runtime_error", lambda: RuntimeError(f"outer {orig_id}"), BenchError, "RuntimeError", 1),
                ("bench_error", lambda: BenchError(f"outer {orig_id}"), BenchError, "BenchError", 1),
                ("system_exit_str", lambda: SystemExit(f"outer {orig_id}"), SystemExit, "SystemExit", 1),
                ("generator_exit", lambda: GeneratorExit(f"outer {orig_id}"), GeneratorExit, "GeneratorExit", 1),
                ("cancelled_error", lambda: asyncio.CancelledError(f"outer {orig_id}"), BenchError, "CancelledError", 1),
                ("keyboard_interrupt", lambda: KeyboardInterrupt(f"outer {orig_id}"), KeyboardInterrupt, "KeyboardInterrupt", 130),
            )
            first_pass_injections = (
                (
                    "safe_str_runtime",
                    "scripts.bench.run_lambda._safe_str_value",
                    lambda: RuntimeError(f"first pass boom {read_id}"),
                ),
                (
                    "once_cancelled_error",
                    "scripts.bench.run_lambda._format_caught_exception_once",
                    lambda: asyncio.CancelledError(f"fp {orig_id} {read_id}"),
                ),
                (
                    "once_generator_exit",
                    "scripts.bench.run_lambda._format_caught_exception_once",
                    lambda: GeneratorExit(f"fp {orig_id} {read_id}"),
                ),
                (
                    "once_system_exit_zero",
                    "scripts.bench.run_lambda._format_caught_exception_once",
                    lambda: SystemExit(0),
                ),
                (
                    "once_system_exit_text",
                    "scripts.bench.run_lambda._format_caught_exception_once",
                    lambda: SystemExit(f"fp {orig_id} {read_id}"),
                ),
            )
            for inj_label, inj_target, make_inj in first_pass_injections:
                for label, make_outer, expected_cls, expected_name, expected_rc in first_pass_cases:
                    with self.subTest(stage="first_pass_run", injection=inj_label, case=label):
                        out_fp = tdir / f"fp_run_{inj_label}_{label}"
                        out_fp.mkdir()
                        runner_fp = _make_runner(out_fp)
                        orig_fp = make_outer()
                        with mock.patch.object(runner_fp, "_run_impl", side_effect=orig_fp):
                            with mock.patch(inj_target, side_effect=make_inj()):
                                with self.assertRaises(BaseException) as cm_fp:
                                    runner_fp.run([], lambda u, e, rd: None)
                        caught_fp = cm_fp.exception
                        self.assertIsNot(caught_fp, orig_fp)
                        self.assertIs(type(caught_fp), expected_cls)
                        self.assertIsNone(caught_fp.__cause__)
                        self.assertIsNone(caught_fp.__context__)
                        tb_fp = "".join(traceback.format_exception(type(caught_fp), caught_fp, caught_fp.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_fp)
                        self.assertIn(expected_name, str(caught_fp))
                        for leaked in (orig_id, read_id):
                            self.assertNotIn(leaked, str(caught_fp))
                            self.assertNotIn(leaked, repr(caught_fp))
                            self.assertNotIn(leaked, tb_fp)
                        if (out_fp / "FAILED").exists():
                            failed_fp = (out_fp / "FAILED").read_text(encoding="utf-8")
                            for leaked in (orig_id, read_id):
                                self.assertNotIn(leaked, failed_fp)

                    with self.subTest(stage="first_pass_main", injection=inj_label, case=label):
                        out_fpm = tdir / f"fp_main_{inj_label}_{label}"
                        err_fpm = io.StringIO()
                        rc_fpm: int | None = None
                        unexpected_type: str | None = None
                        with mock.patch.object(LambdaRunner, "run", side_effect=make_outer()):
                            with mock.patch(inj_target, side_effect=make_inj()):
                                with contextlib.redirect_stderr(err_fpm):
                                    try:
                                        rc_fpm = lambda_main(_make_cli_argv(out_fpm))
                                    except BaseException as unexpected:  # noqa: BLE001
                                        unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type} on {inj_label}/{label}")
                        stderr_fpm = err_fpm.getvalue()
                        self.assertEqual(rc_fpm, expected_rc)
                        self.assertNotIn("Traceback", stderr_fpm)
                        self.assertEqual(len(stderr_fpm.strip().splitlines()), 1)
                        self.assertEqual(stderr_fpm.strip(), f"run_lambda.py: refused: {expected_name}")
                        for leaked in (orig_id, read_id):
                            self.assertNotIn(leaked, stderr_fpm)

            # 4. Even if _safe_type_name itself fails during fallback, safe error/stop fallback holds
            with self.subTest(stage="first_pass_hostile_type_name"):
                out_ht = tdir / "fp_hostile_type"
                err_ht = io.StringIO()
                with mock.patch.object(LambdaRunner, "run", side_effect=RuntimeError(f"outer {orig_id}")):
                    with mock.patch(
                        "scripts.bench.run_lambda._safe_type_name",
                        side_effect=RuntimeError(f"type name boom {read_id}"),
                    ):
                        with contextlib.redirect_stderr(err_ht):
                            rc_ht = lambda_main(_make_cli_argv(out_ht))
                stderr_ht = err_ht.getvalue()
                self.assertEqual(rc_ht, 1)
                self.assertNotIn("Traceback", stderr_ht)
                self.assertEqual(stderr_ht.strip(), "run_lambda.py: refused: error")
                for leaked in (orig_id, read_id):
                    self.assertNotIn(leaked, stderr_ht)

    def test_raising_class_property_exceptions_scrubbed_through_run_main_and_subprocess(self):
        """Exception and BaseException subclasses with a raising __class__ property never
        leak through type checks in normal or fallback formatting across LambdaRunner.run(),
        direct and runner-backed main(), unit execution, and a real subprocess."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2028)
            cls_id = "syn-badcls-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2028, prefix="syn_cls"))
            known_ids = base_ids | {dot_id, cls_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            class _RaisingClassRuntimeError(RuntimeError):
                @property
                def __class__(self):
                    raise RuntimeError(f"cls {cls_id} {dot_id}")

            class _RaisingClassStop(BaseException):
                @property
                def __class__(self):
                    raise RuntimeError(f"cls {cls_id} {dot_id}")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            cases = (
                (
                    "exception_subclass",
                    lambda: _RaisingClassRuntimeError(f"outer exc {dot_id}"),
                    "_RaisingClassRuntimeError",
                    "Exception",
                ),
                (
                    "base_stop_subclass",
                    lambda: _RaisingClassStop(f"outer stop {dot_id}"),
                    "_RaisingClassStop",
                    "OtherStop",
                ),
            )

            # 1. Direct helper checks on _safe_type_name and _format_fallback_outcome
            for label, make_exc, expected_name, expected_kind in cases:
                with self.subTest(layer="helpers", case=label):
                    exc_obj = make_exc()
                    self.assertEqual(_safe_type_name(exc_obj, known_ids), expected_name)
                    self.assertFalse(_is_zero_system_exit(exc_obj))
                    fb_run = _format_fallback_outcome(exc_obj, known_ids, for_cli=False)
                    self.assertEqual(fb_run[0], expected_kind)
                    self.assertIn(expected_name, fb_run[2])
                    fb_cli = _format_fallback_outcome(exc_obj, known_ids, for_cli=True)
                    self.assertEqual(fb_cli[0], expected_kind)
                    self.assertEqual(fb_cli[1], 1)
                    self.assertEqual(fb_cli[2], f"run_lambda.py: refused: {expected_name}")
                    for leaked in (dot_id, cls_id):
                        self.assertNotIn(leaked, fb_run[2])
                        self.assertNotIn(leaked, fb_cli[2])

            # 2. Through run() and main() (both normal pass and forced fallback pass)
            for fallback_mode in (False, True):
                mode_tag = "fallback" if fallback_mode else "normal"
                for label, make_exc, expected_name, _expected_kind in cases:
                    fp_ctx_factory = (
                        lambda: mock.patch(
                            "scripts.bench.run_lambda._format_caught_exception_once",
                            side_effect=RuntimeError(f"fp boom {cls_id} {dot_id}"),
                        )
                        if fallback_mode
                        else contextlib.nullcontext()
                    )

                    # 2a. LambdaRunner.run()
                    with self.subTest(layer="run", mode=mode_tag, case=label):
                        out_dir = tdir / f"cls_run_{mode_tag}_{label}"
                        out_dir.mkdir()
                        runner = _make_runner(out_dir)
                        orig = make_exc()
                        caught: BaseException | None = None
                        with mock.patch.object(runner, "_run_impl", side_effect=orig):
                            with fp_ctx_factory():
                                try:
                                    runner.run([], lambda u, e, rd: None)
                                except BaseException as exc:  # noqa: BLE001
                                    caught = exc
                        if caught is None:
                            self.fail("expected BenchError, got no exception")
                        if not issubclass(type(caught), BenchError):
                            self.fail(f"expected BenchError, got {type(caught).__name__}")
                        self.assertIs(type(caught), BenchError)
                        self.assertIsNone(caught.__cause__)
                        self.assertIsNone(caught.__context__)
                        tb_text = "".join(traceback.format_exception(type(caught), caught, caught.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        self.assertIn(expected_name, str(caught))
                        for leaked in (dot_id, cls_id):
                            self.assertNotIn(leaked, str(caught))
                            self.assertNotIn(leaked, repr(caught))
                            self.assertNotIn(leaked, tb_text)
                        self.assertTrue((out_dir / "FAILED").is_file())
                        failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                        self.assertIn(expected_name, failed_text)
                        for leaked in (dot_id, cls_id):
                            self.assertNotIn(leaked, failed_text)

                    # 2b. main() direct
                    with self.subTest(layer="main_direct", mode=mode_tag, case=label):
                        out_d = tdir / f"cls_main_direct_{mode_tag}_{label}"
                        err_d = io.StringIO()
                        rc_d: int | None = None
                        unexpected_type: str | None = None
                        with mock.patch.object(LambdaRunner, "run", side_effect=make_exc()):
                            with fp_ctx_factory():
                                with contextlib.redirect_stderr(err_d):
                                    try:
                                        rc_d = lambda_main(_make_cli_argv(out_d))
                                    except BaseException as unexpected:  # noqa: BLE001
                                        unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type}")
                        stderr_d = err_d.getvalue()
                        self.assertEqual(rc_d, 1)
                        self.assertNotIn("Traceback", stderr_d)
                        self.assertEqual(len(stderr_d.strip().splitlines()), 1)
                        self.assertTrue(stderr_d.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_d.lower())
                        self.assertIn(expected_name, stderr_d)
                        for leaked in (dot_id, cls_id):
                            self.assertNotIn(leaked, stderr_d)

                    # 2c. main() via real LambdaRunner.run()
                    with self.subTest(layer="main_via_run", mode=mode_tag, case=label):
                        out_r = tdir / f"cls_main_run_{mode_tag}_{label}"
                        out_r.mkdir()
                        err_r = io.StringIO()
                        rc_r: int | None = None
                        unexpected_type: str | None = None
                        with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_exc()):
                            with fp_ctx_factory():
                                with contextlib.redirect_stderr(err_r):
                                    try:
                                        rc_r = lambda_main(_make_cli_argv(out_r))
                                    except BaseException as unexpected:  # noqa: BLE001
                                        unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type}")
                        stderr_r = err_r.getvalue()
                        self.assertEqual(rc_r, 1)
                        self.assertNotIn("Traceback", stderr_r)
                        self.assertEqual(len(stderr_r.strip().splitlines()), 1)
                        self.assertTrue(stderr_r.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_r.lower())
                        if fallback_mode:
                            self.assertEqual(stderr_r.strip(), "run_lambda.py: refused: BenchError")
                        else:
                            self.assertIn(expected_name, stderr_r)
                        for leaked in (dot_id, cls_id):
                            self.assertNotIn(leaked, stderr_r)
                        self.assertTrue((out_r / "FAILED").is_file())
                        failed_r = (out_r / "FAILED").read_text(encoding="utf-8")
                        self.assertIn(expected_name, failed_r)
                        for leaked in (dot_id, cls_id):
                            self.assertNotIn(leaked, failed_r)

            # 3. Real unit executor raising _RaisingClassRuntimeError
            with self.subTest(layer="unit_executor"):
                out_u = tdir / "cls_unit_exec"
                runner_u = _make_runner(out_u)
                exc_u: BaseException | None = None
                try:
                    runner_u.run(
                        [WorkUnit("u1", "p1")],
                        lambda u, e, rd: (_ for _ in ()).throw(_RaisingClassRuntimeError(f"unit {dot_id}")),
                    )
                except BaseException as exc:  # noqa: BLE001
                    exc_u = exc
                if exc_u is None:
                    self.fail("expected BenchError, got no exception")
                if not issubclass(type(exc_u), BenchError):
                    self.fail(f"expected BenchError, got {type(exc_u).__name__}")
                self.assertIs(type(exc_u), BenchError)
                self.assertIsNone(exc_u.__cause__)
                self.assertIsNone(exc_u.__context__)
                self.assertIn("_RaisingClassRuntimeError", str(exc_u))
                self.assertIn("[genome_id]", str(exc_u))
                tb_u = "".join(traceback.format_exception(type(exc_u), exc_u, exc_u.__traceback__))
                for leaked in (dot_id, cls_id):
                    self.assertNotIn(leaked, str(exc_u))
                    self.assertNotIn(leaked, repr(exc_u))
                    self.assertNotIn(leaked, tb_u)

            # 4. Real subprocess end-to-end (both classes, both normal and fallback modes)
            sub_driver = "\n".join([
                "import sys",
                "sys.path.insert(0, '.')",
                "from unittest import mock",
                "from scripts.bench import run_lambda",
                "exc_kind = sys.argv[1]",
                "mode = sys.argv[2]",
                "dot_tok = sys.argv[3]",
                "cls_tok = sys.argv[4]",
                "argv = sys.argv[5:]",
                "class _SubRaisingClassError(RuntimeError):",
                "    @property",
                "    def __class__(self):",
                "        raise RuntimeError(f'cls {cls_tok} {dot_tok}')",
                "class _SubRaisingClassStop(BaseException):",
                "    @property",
                "    def __class__(self):",
                "        raise RuntimeError(f'cls {cls_tok} {dot_tok}')",
                "exc_obj = _SubRaisingClassError(f'outer {dot_tok}') if exc_kind == 'exc' else _SubRaisingClassStop(f'outer {dot_tok}')",
                "patches = [mock.patch.object(run_lambda.LambdaRunner, '_run_impl', side_effect=exc_obj)]",
                "if mode == 'fallback':",
                "    patches.append(mock.patch('scripts.bench.run_lambda._format_caught_exception_once', side_effect=RuntimeError(f'fp {cls_tok} {dot_tok}')))",
                "for p in patches:",
                "    p.start()",
                "rc = run_lambda.main(argv)",
                "for p in reversed(patches):",
                "    p.stop()",
                "sys.exit(rc)",
            ])
            for exc_kind, expected_sub_name in (
                ("exc", "_SubRaisingClassError"),
                ("stop", "_SubRaisingClassStop"),
            ):
                for mode in ("normal", "fallback"):
                    with self.subTest(layer="subprocess", exc_kind=exc_kind, mode=mode):
                        out_sub = tdir / f"cls_sub_{exc_kind}_{mode}"
                        out_sub.mkdir()
                        proc = subprocess.run(
                            [
                                sys.executable, "-I", "-B", "-c", sub_driver,
                                exc_kind, mode, dot_id, cls_id, *_make_cli_argv(out_sub),
                            ],
                            cwd=str(REPO_ROOT),
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(proc.returncode, 1)
                        self.assertEqual(proc.stdout, "")
                        self.assertNotIn("Traceback", proc.stderr)
                        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
                        self.assertTrue(proc.stderr.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", proc.stderr.lower())
                        if mode == "fallback":
                            self.assertEqual(proc.stderr.strip(), "run_lambda.py: refused: BenchError")
                        else:
                            self.assertIn(expected_sub_name, proc.stderr)
                        for leaked in (dot_id, cls_id):
                            self.assertNotIn(leaked, proc.stderr)
                        self.assertTrue((out_sub / "FAILED").is_file())
                        failed_sub = (out_sub / "FAILED").read_text(encoding="utf-8")
                        self.assertIn(expected_sub_name, failed_sub)
                        for leaked in (dot_id, cls_id):
                            self.assertNotIn(leaked, failed_sub)

    def test_known_ids_loader_raising_reason_and_strerror_scrubbed_through_loader_run_and_main(self):
        """UnicodeDecodeError with a raising .reason property and OSError with a raising
        .strerror property in load_known_ids_file() raise clean scrubbed BenchErrors with
        empty __cause__ and __context__, zero listed IDs, and CLI exit code 1 across direct
        load_known_ids_file(), LambdaRunner.run(), and main()."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2029)
            loader_id = "syn-loader-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2029, prefix="syn_ldr"))
            known_ids = base_ids | {dot_id, loader_id}
            target_file = tdir / f"known_ids_{dot_id}.txt"
            target_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            real_read_text = Path.read_text

            class _RaisingReasonUnicodeDecodeError(UnicodeDecodeError):
                @property
                def reason(self):
                    raise RuntimeError(f"reason boom on {dot_id} {loader_id}")

            class _RaisingStrerrorOSError(OSError):
                @property
                def strerror(self):
                    raise RuntimeError(f"strerror boom on {dot_id} {loader_id}")

            def _make_raising_reason() -> UnicodeDecodeError:
                return _RaisingReasonUnicodeDecodeError("utf-8", b"\xff", 0, 1, f"raw {dot_id}")

            def _make_raising_strerror() -> OSError:
                return _RaisingStrerrorOSError(13, f"raw {dot_id}", str(target_file))

            cases = (
                ("unicode_reason_raises", _make_raising_reason, "valid UTF-8", "decode error"),
                ("oserror_strerror_raises", _make_raising_strerror, "cannot be read", "os error"),
            )

            for label, make_exc, expected_msg_part, expected_fallback_part in cases:
                def _patch_target_read(fn=make_exc):
                    target_res = target_file.resolve()

                    def fake_read_text(path_self: Path, *args, **kwargs) -> str:
                        if path_self.resolve() == target_res:
                            raise fn()
                        return real_read_text(path_self, *args, **kwargs)

                    return mock.patch.object(Path, "read_text", fake_read_text)

                # 1. Direct load_known_ids_file()
                with self.subTest(layer="load_known_ids_file", case=label):
                    with _patch_target_read():
                        with self.assertRaises(BenchError) as cm_l:
                            load_known_ids_file(target_file)
                    exc_l = cm_l.exception
                    self.assertIs(type(exc_l), BenchError)
                    self.assertIsNone(exc_l.__cause__)
                    self.assertIsNone(exc_l.__context__)
                    tb_l = "".join(traceback.format_exception(type(exc_l), exc_l, exc_l.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_l)
                    self.assertIn(expected_msg_part, str(exc_l))
                    self.assertIn(expected_fallback_part, str(exc_l))
                    for leaked in (dot_id, loader_id, str(target_file), target_file.name):
                        self.assertNotIn(leaked, str(exc_l))
                        self.assertNotIn(leaked, repr(exc_l))
                        self.assertNotIn(leaked, tb_l)

                # 2. Through LambdaRunner.run()
                with self.subTest(layer="run", case=label):
                    out_r = tdir / f"ldr_run_{label}"
                    runner_r = LambdaRunner(
                        xgb,
                        out_r,
                        split_scheme="lineage",
                        time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                        offline=True,
                        known_genome_ids=known_ids,
                    )

                    def exec_load_ids(unit: WorkUnit, env: dict[str, str], rdir: Path) -> None:
                        load_known_ids_file(target_file)
                        return None

                    with _patch_target_read():
                        with self.assertRaises(BenchError) as cm_r:
                            runner_r.run([WorkUnit("u1", "p1")], exec_load_ids)
                    exc_r = cm_r.exception
                    self.assertIs(type(exc_r), BenchError)
                    self.assertIsNone(exc_r.__cause__)
                    self.assertIsNone(exc_r.__context__)
                    tb_r = "".join(traceback.format_exception(type(exc_r), exc_r, exc_r.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_r)
                    self.assertIn(expected_msg_part, str(exc_r))
                    self.assertIn(expected_fallback_part, str(exc_r))
                    for leaked in (dot_id, loader_id, str(target_file), target_file.name):
                        self.assertNotIn(leaked, str(exc_r))
                        self.assertNotIn(leaked, repr(exc_r))
                        self.assertNotIn(leaked, tb_r)
                    self.assertTrue((out_r / "FAILED").is_file())
                    failed_r = (out_r / "FAILED").read_text(encoding="utf-8")
                    for leaked in (dot_id, loader_id, str(target_file), target_file.name):
                        self.assertNotIn(leaked, failed_r)

                # 3. Through CLI main()
                with self.subTest(layer="main", case=label):
                    out_m = tdir / f"ldr_main_{label}"
                    err_m = io.StringIO()
                    with _patch_target_read():
                        with contextlib.redirect_stderr(err_m):
                            rc_m = lambda_main([
                                "--tool", "xgboost",
                                "--out", str(out_m),
                                "--split-scheme", "lineage",
                                "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                                "--known-ids", str(target_file),
                                "--offline",
                                "--dry-run",
                            ])
                    stderr_m = err_m.getvalue()
                    self.assertEqual(rc_m, 1)
                    self.assertNotIn("Traceback", stderr_m)
                    self.assertEqual(len(stderr_m.strip().splitlines()), 1)
                    self.assertTrue(stderr_m.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_m.lower())
                    self.assertIn(expected_msg_part, stderr_m)
                    self.assertIn(expected_fallback_part, stderr_m)
                    for leaked in (dot_id, loader_id, str(target_file), target_file.name):
                        self.assertNotIn(leaked, stderr_m)

    def test_cancelled_error_during_inner_write_records_run_stopped_failed_sentinel(self):
        """When asyncio.CancelledError fires during an inner _run_impl() failure write
        (and the outer FAILED write succeeds), LambdaRunner.run() writes FAILED with
        step=run_stopped and zero listed IDs, raises a fresh scrubbed BenchError with
        empty __cause__ and __context__, and main() exits 1."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2030)
            cancel_id = "syn-cancelw-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2030, prefix="syn_cnw"))
            known_ids = base_ids | {dot_id, cancel_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            missing_lock = tdir / f"missing_cancel_{dot_id}.lock"
            real_write_failed = LambdaRunner._write_failed
            real_write_atomic = _write_atomic
            real_run = LambdaRunner.run

            def _make_runner(out_dir: Path, *, env_lock: Path | None = None) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    env_lock_path=env_lock,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path, *, env_lock: Path | None = None) -> list[str]:
                argv = [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]
                if env_lock is not None:
                    argv.extend(["--env-lock", str(env_lock)])
                return argv

            def exec_unit_boom(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                raise RuntimeError(f"unit fail {dot_id}")

            def _patch_first_write_failed_cancel(seen_steps: list[str]):
                def flaky_write_failed(self_r, step: str, detail: str) -> str:
                    seen_steps.append(step)
                    if len(seen_steps) == 1:
                        raise asyncio.CancelledError(f"cancel-write {dot_id} {cancel_id}")
                    return real_write_failed(self_r, step, detail)

                return mock.patch.object(LambdaRunner, "_write_failed", new=flaky_write_failed)

            def _patch_timing_cancel(hits: dict[str, int]):
                def cancel_timing(tp: Path, row: dict[str, object]) -> None:
                    hits["n"] += 1
                    raise asyncio.CancelledError(f"cancel-write {dot_id} {cancel_id}")

                return mock.patch("scripts.bench.run_lambda._append_timing_row", side_effect=cancel_timing)

            def _patch_unit_mark_cancel(out_dir: Path, hits: dict[str, int]):
                target = (out_dir / "checkpoints" / "u1.FAILED").resolve()

                def cancel_mark(path: Path, data: bytes) -> None:
                    if Path(path).resolve() == target:
                        hits["n"] += 1
                        raise asyncio.CancelledError(f"cancel-write {dot_id} {cancel_id}")
                    return real_write_atomic(path, data)

                return mock.patch("scripts.bench.run_lambda._write_atomic", side_effect=cancel_mark)

            cases = (
                ("preflight_failed_write", [], lambda u, e, rd: None, missing_lock, "write_failed"),
                ("unit_failed_write", [WorkUnit("u1", "p1")], exec_unit_boom, None, "write_failed"),
                ("unit_timing_write", [WorkUnit("u1", "p1")], exec_unit_boom, None, "timing"),
                ("unit_mark_write", [WorkUnit("u1", "p1")], exec_unit_boom, None, "unit_mark"),
            )

            for case_label, case_units, case_exec, case_lock, hook_kind in cases:
                # 1. Through LambdaRunner.run()
                with self.subTest(layer="run", case=case_label):
                    out_dir = tdir / f"cnw_run_{case_label}"
                    runner = _make_runner(out_dir, env_lock=case_lock)
                    seen_steps: list[str] = []
                    hits = {"n": 0}
                    if hook_kind == "write_failed":
                        patch_ctx = _patch_first_write_failed_cancel(seen_steps)
                    elif hook_kind == "timing":
                        patch_ctx = _patch_timing_cancel(hits)
                    else:
                        patch_ctx = _patch_unit_mark_cancel(out_dir, hits)

                    with patch_ctx:
                        with self.assertRaises(BaseException) as cm:
                            runner.run(case_units, case_exec)

                    exc = cm.exception
                    self.assertIs(type(exc), BenchError)
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    self.assertIn("CancelledError", str(exc))
                    self.assertIn("[genome_id]", str(exc))
                    tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    for leaked in (dot_id, cancel_id):
                        self.assertNotIn(leaked, str(exc))
                        self.assertNotIn(leaked, repr(exc))
                        self.assertNotIn(leaked, tb_text)
                    if hook_kind == "write_failed":
                        self.assertEqual(len(seen_steps), 2)
                        self.assertEqual(seen_steps[1], "run_stopped")
                    else:
                        self.assertEqual(hits["n"], 1)
                    self.assertFalse((out_dir / "DONE").exists())
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_stopped\n", failed_text)
                    self.assertIn("CancelledError", failed_text)
                    self.assertIn("[genome_id]", failed_text)
                    for leaked in (dot_id, cancel_id):
                        self.assertNotIn(leaked, failed_text)

                # 2. Through main() via real LambdaRunner.run()
                with self.subTest(layer="main", case=case_label):
                    out_cli = tdir / f"cnw_main_{case_label}"
                    seen_cli_steps: list[str] = []
                    cli_hits = {"n": 0}
                    if hook_kind == "write_failed":
                        patch_ctx = _patch_first_write_failed_cancel(seen_cli_steps)
                    elif hook_kind == "timing":
                        patch_ctx = _patch_timing_cancel(cli_hits)
                    else:
                        patch_ctx = _patch_unit_mark_cancel(out_cli, cli_hits)

                    def forward_case_run(self_r, _u, executor=None, u_list=case_units, fn=case_exec, **kw):
                        return real_run(self_r, u_list, fn, **kw)

                    run_ctx = (
                        mock.patch.object(LambdaRunner, "run", new=forward_case_run)
                        if case_units
                        else contextlib.nullcontext()
                    )
                    err_buf = io.StringIO()
                    with run_ctx:
                        with patch_ctx:
                            with contextlib.redirect_stderr(err_buf):
                                rc = lambda_main(_make_cli_argv(out_cli, env_lock=case_lock))
                    stderr_text = err_buf.getvalue()
                    self.assertEqual(rc, 1)
                    self.assertNotIn("Traceback", stderr_text)
                    self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                    self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_text.lower())
                    self.assertIn("CancelledError", stderr_text)
                    self.assertIn("[genome_id]", stderr_text)
                    for leaked in (dot_id, cancel_id):
                        self.assertNotIn(leaked, stderr_text)
                    self.assertTrue((out_cli / "FAILED").is_file())
                    failed_cli = (out_cli / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_stopped\n", failed_cli)
                    self.assertIn("CancelledError", failed_cli)
                    for leaked in (dot_id, cancel_id):
                        self.assertNotIn(leaked, failed_cli)

    def test_system_exit_code_preserved_when_second_stop_hits_first_pass_formatter(self):
        """When a second stop (RuntimeError or asyncio.CancelledError with a listed ID) hits
        _format_caught_exception_once while formatting SystemExit(3), fallback preserves
        exit code 3 in both run() and main(), preserves 0 for SystemExit(0)/None, clamps
        out-of-range integer codes like 256 to 1, and returns 1 for non-integer or failing
        code objects with zero listed IDs."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2031)
            se3_id = "syn-se3-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2031, prefix="syn_se3"))
            known_ids = base_ids | {dot_id, se3_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            class _BadStrCode:
                def __str__(self) -> str:
                    raise RuntimeError(f"bad str code {dot_id} {se3_id}")

            class _BadIntCode(int):
                def __int__(self) -> int:
                    raise RuntimeError(f"bad int code {dot_id} {se3_id}")

            class _RaisingCodeSystemExit(SystemExit):
                @property
                def code(self):
                    raise RuntimeError(f"bad prop code {dot_id} {se3_id}")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            second_stops = (
                ("runtime_error", lambda: RuntimeError(f"fp runtime {dot_id} {se3_id}")),
                ("cancelled_error", lambda: asyncio.CancelledError(f"fp cancel {dot_id} {se3_id}")),
            )
            exit_cases = (
                ("code_3", lambda: SystemExit(3), 3, 3),
                ("code_0", lambda: SystemExit(0), 0, 0),
                ("code_none", lambda: SystemExit(None), 0, 0),
                ("code_256_clamped", lambda: SystemExit(256), 256, 1),
                ("code_neg1_clamped", lambda: SystemExit(-1), -1, 1),
                ("code_bool_true", lambda: SystemExit(True), None, 1),
                ("code_bad_str_obj", lambda: SystemExit(_BadStrCode()), None, 1),
                ("code_bad_int_sub", lambda: SystemExit(_BadIntCode(3)), None, 1),
                ("code_prop_raises", lambda: _RaisingCodeSystemExit(), None, 1),
            )

            for second_label, make_second in second_stops:
                for case_label, make_sysexit, expected_run_code, expected_cli_rc in exit_cases:
                    # 1. Through LambdaRunner.run()
                    with self.subTest(layer="run", second=second_label, case=case_label):
                        out_dir = tdir / f"se3_run_{second_label}_{case_label}"
                        out_dir.mkdir()
                        runner = _make_runner(out_dir)
                        orig = make_sysexit()
                        with mock.patch.object(runner, "_run_impl", side_effect=orig):
                            with mock.patch(
                                "scripts.bench.run_lambda._format_caught_exception_once",
                                side_effect=make_second(),
                            ):
                                with self.assertRaises(BaseException) as cm:
                                    runner.run([], lambda u, e, rd: None)
                        caught = cm.exception
                        self.assertIsNot(caught, orig)
                        self.assertIs(type(caught), SystemExit)
                        self.assertIsNone(caught.__cause__)
                        self.assertIsNone(caught.__context__)
                        if expected_run_code is not None:
                            self.assertIs(type(caught.code), int)
                            self.assertEqual(caught.code, expected_run_code)
                        else:
                            self.assertIsInstance(caught.code, str)
                        tb_text = "".join(traceback.format_exception(type(caught), caught, caught.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        for leaked in (dot_id, se3_id):
                            self.assertNotIn(leaked, str(caught))
                            self.assertNotIn(leaked, repr(caught))
                            self.assertNotIn(leaked, tb_text)
                        self.assertTrue((out_dir / "FAILED").is_file())
                        failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                        for leaked in (dot_id, se3_id):
                            self.assertNotIn(leaked, failed_text)
                        if expected_run_code is not None:
                            self.assertIn(f"code {expected_run_code}", failed_text)

                    # 2. Through main() direct
                    with self.subTest(layer="main_direct", second=second_label, case=case_label):
                        out_d = tdir / f"se3_main_direct_{second_label}_{case_label}"
                        err_d = io.StringIO()
                        with mock.patch.object(LambdaRunner, "run", side_effect=make_sysexit()):
                            with mock.patch(
                                "scripts.bench.run_lambda._format_caught_exception_once",
                                side_effect=make_second(),
                            ):
                                with contextlib.redirect_stderr(err_d):
                                    rc_d = lambda_main(_make_cli_argv(out_d))
                        stderr_d = err_d.getvalue()
                        self.assertEqual(rc_d, expected_cli_rc)
                        self.assertNotIn("Traceback", stderr_d)
                        self.assertEqual(len(stderr_d.strip().splitlines()), 1)
                        self.assertTrue(stderr_d.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_d.lower())
                        for leaked in (dot_id, se3_id):
                            self.assertNotIn(leaked, stderr_d)

                    # 3. Through main() via real LambdaRunner.run()
                    with self.subTest(layer="main_via_run", second=second_label, case=case_label):
                        out_r = tdir / f"se3_main_run_{second_label}_{case_label}"
                        out_r.mkdir()
                        err_r = io.StringIO()
                        with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_sysexit()):
                            with mock.patch(
                                "scripts.bench.run_lambda._format_caught_exception_once",
                                side_effect=make_second(),
                            ):
                                with contextlib.redirect_stderr(err_r):
                                    rc_r = lambda_main(_make_cli_argv(out_r))
                        stderr_r = err_r.getvalue()
                        self.assertEqual(rc_r, expected_cli_rc)
                        self.assertNotIn("Traceback", stderr_r)
                        self.assertEqual(len(stderr_r.strip().splitlines()), 1)
                        self.assertTrue(stderr_r.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_r.lower())
                        for leaked in (dot_id, se3_id):
                            self.assertNotIn(leaked, stderr_r)

    def test_print_stop_raising_class_property_preserves_exit_one_across_run_main_and_subprocess(self):
        """A stderr print stop whose __class__ property raises with a listed genome ID never
        crashes main() or leaks IDs or tracebacks, preserving exit code 1 across run(),
        main(), and a real subprocess."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2032)
            print_cls_id = "syn-printcls-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2032, prefix="syn_pcls"))
            known_ids = base_ids | {dot_id, print_cls_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            class _RaisingClassPrintStop(BaseException):
                @property
                def __class__(self):
                    raise RuntimeError(f"print-cls {dot_id} {print_cls_id}")

            class _RaisingClassPrintError(RuntimeError):
                @property
                def __class__(self):
                    raise RuntimeError(f"print-cls {dot_id} {print_cls_id}")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            stop_factories = (
                ("base_stop", lambda: _RaisingClassPrintStop(f"print-stop {dot_id}"), "_RaisingClassPrintStop"),
                ("runtime_error", lambda: _RaisingClassPrintError(f"print-err {dot_id}"), "_RaisingClassPrintError"),
            )

            # 1. Exercise the same custom raising-__class__ stop classes directly through run()
            for stop_label, make_stop, expected_name in stop_factories:
                with self.subTest(layer="run", stop_kind=stop_label):
                    out_run = tdir / f"pcls_run_{stop_label}"
                    out_run.mkdir()
                    runner = _make_runner(out_run)
                    caught: BaseException | None = None
                    with mock.patch.object(runner, "_run_impl", side_effect=make_stop()):
                        try:
                            runner.run([], lambda u, e, rd: None)
                        except BaseException as exc:  # noqa: BLE001
                            caught = exc
                    if caught is None:
                        self.fail("expected BenchError, got no exception")
                    if not issubclass(type(caught), BenchError):
                        self.fail(f"expected BenchError, got {type(caught).__name__}")
                    self.assertIs(type(caught), BenchError)
                    self.assertIsNone(caught.__cause__)
                    self.assertIsNone(caught.__context__)
                    self.assertIn(expected_name, str(caught))
                    tb_text = "".join(traceback.format_exception(type(caught), caught, caught.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    for leaked in (dot_id, print_cls_id):
                        self.assertNotIn(leaked, str(caught))
                        self.assertNotIn(leaked, repr(caught))
                        self.assertNotIn(leaked, tb_text)
                    self.assertTrue((out_run / "FAILED").is_file())
                    failed_run = (out_run / "FAILED").read_text(encoding="utf-8")
                    for leaked in (dot_id, print_cls_id):
                        self.assertNotIn(leaked, failed_run)

            # 2. Through main() (both main_direct and main_via_run; both stderr.write and builtins.print)
            real_print = print
            for stop_label, make_stop, _expected_name in stop_factories:
                for outer_mode in ("main_direct", "main_via_run"):
                    patch_target = "run" if outer_mode == "main_direct" else "_run_impl"
                    outer_exc_fn = (
                        (lambda: BenchError(f"outer fail {dot_id}"))
                        if outer_mode == "main_direct"
                        else (lambda: RuntimeError(f"outer fail {dot_id}"))
                    )

                    with self.subTest(layer="main_stderr_write", stop_kind=stop_label, outer_mode=outer_mode):
                        out_pw = tdir / f"pcls_pw_{stop_label}_{outer_mode}"
                        out_pw.mkdir()
                        written_chunks: list[str] = []
                        out_buf = io.StringIO()

                        class _StoppingStderr:
                            def write(self, text: str, fn=make_stop) -> int:
                                written_chunks.append(text)
                                raise fn()

                            def flush(self) -> None:
                                pass

                        rc_pw: int | None = None
                        unexpected_type: str | None = None
                        with mock.patch.object(LambdaRunner, patch_target, side_effect=outer_exc_fn()):
                            with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(_StoppingStderr()):
                                try:
                                    rc_pw = lambda_main(_make_cli_argv(out_pw))
                                except BaseException as unexpected:  # noqa: BLE001
                                    unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type} during stderr write")
                        self.assertEqual(rc_pw, 1)
                        self.assertEqual(out_buf.getvalue(), "")
                        joined_pw = "".join(written_chunks)
                        self.assertNotIn("Traceback", joined_pw)
                        for leaked in (dot_id, print_cls_id):
                            self.assertNotIn(leaked, joined_pw)
                        if outer_mode == "main_via_run":
                            self.assertTrue((out_pw / "FAILED").is_file())
                            failed_pw = (out_pw / "FAILED").read_text(encoding="utf-8")
                            for leaked in (dot_id, print_cls_id):
                                self.assertNotIn(leaked, failed_pw)

                    with self.subTest(layer="main_print_builtin", stop_kind=stop_label, outer_mode=outer_mode):
                        out_pb = tdir / f"pcls_pb_{stop_label}_{outer_mode}"
                        out_pb.mkdir()
                        out_buf_pb = io.StringIO()
                        err_buf_pb = io.StringIO()
                        print_hits = {"n": 0}

                        def stopping_print(*p_args, fn=make_stop, **p_kwargs):
                            if p_kwargs.get("file") is sys.stderr:
                                print_hits["n"] += 1
                                raise fn()
                            return real_print(*p_args, **p_kwargs)

                        rc_pb: int | None = None
                        unexpected_type: str | None = None
                        with mock.patch.object(LambdaRunner, patch_target, side_effect=outer_exc_fn()):
                            with mock.patch("builtins.print", side_effect=stopping_print):
                                with contextlib.redirect_stdout(out_buf_pb), contextlib.redirect_stderr(err_buf_pb):
                                    try:
                                        rc_pb = lambda_main(_make_cli_argv(out_pb))
                                    except BaseException as unexpected:  # noqa: BLE001
                                        unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type} during print")
                        self.assertEqual(print_hits["n"], 1)
                        self.assertEqual(rc_pb, 1)
                        self.assertEqual(out_buf_pb.getvalue(), "")
                        self.assertNotIn("Traceback", err_buf_pb.getvalue())
                        for leaked in (dot_id, print_cls_id):
                            self.assertNotIn(leaked, err_buf_pb.getvalue())
                        if outer_mode == "main_via_run":
                            self.assertTrue((out_pb / "FAILED").is_file())
                            failed_pb = (out_pb / "FAILED").read_text(encoding="utf-8")
                            for leaked in (dot_id, print_cls_id):
                                self.assertNotIn(leaked, failed_pb)

            # 3. Real subprocess end-to-end (both stop kinds, both print_builtin and stderr_write)
            sub_driver = "\n".join([
                "import sys",
                "sys.path.insert(0, '.')",
                "from unittest import mock",
                "from scripts.bench import run_lambda",
                "stop_kind = sys.argv[1]",
                "hook_mode = sys.argv[2]",
                "dot_tok = sys.argv[3]",
                "cls_tok = sys.argv[4]",
                "argv = sys.argv[5:]",
                "class _SubPrintStop(BaseException):",
                "    @property",
                "    def __class__(self):",
                "        raise RuntimeError(f'print-cls {dot_tok} {cls_tok}')",
                "class _SubPrintError(RuntimeError):",
                "    @property",
                "    def __class__(self):",
                "        raise RuntimeError(f'print-cls {dot_tok} {cls_tok}')",
                "def make_stop():",
                "    return _SubPrintStop(f'stop {dot_tok}') if stop_kind == 'base_stop' else _SubPrintError(f'err {dot_tok}')",
                "hits = {'n': 0}",
                "real_print = print",
                "orig_stderr = sys.stderr",
                "def stopping_print(*p_args, **p_kwargs):",
                "    if p_kwargs.get('file') is sys.stderr:",
                "        hits['n'] += 1",
                "        raise make_stop()",
                "    return real_print(*p_args, **p_kwargs)",
                "class _SubStoppingStderr:",
                "    def write(self, text):",
                "        hits['n'] += 1",
                "        raise make_stop()",
                "    def flush(self):",
                "        pass",
                "patches = [mock.patch.object(run_lambda.LambdaRunner, '_run_impl', side_effect=RuntimeError(f'outer fail {dot_tok}'))]",
                "if hook_mode == 'print_builtin':",
                "    patches.append(mock.patch('builtins.print', side_effect=stopping_print))",
                "for p in patches:",
                "    p.start()",
                "if hook_mode == 'stderr_write':",
                "    sys.stderr = _SubStoppingStderr()",
                "try:",
                "    rc = run_lambda.main(argv)",
                "finally:",
                "    sys.stderr = orig_stderr",
                "    for p in reversed(patches):",
                "        p.stop()",
                "if hits['n'] != 1:",
                "    print(f'hook-count-mismatch:{hits[\"n\"]}', file=sys.stderr)",
                "    sys.exit(99)",
                "sys.exit(rc)",
            ])

            for stop_label in ("base_stop", "runtime_error"):
                for hook_mode in ("print_builtin", "stderr_write"):
                    with self.subTest(layer="subprocess", stop_kind=stop_label, hook_mode=hook_mode):
                        out_sub = tdir / f"pcls_sub_{stop_label}_{hook_mode}"
                        out_sub.mkdir()
                        proc = subprocess.run(
                            [
                                sys.executable, "-I", "-B", "-c", sub_driver,
                                stop_label, hook_mode, dot_id, print_cls_id, *_make_cli_argv(out_sub),
                            ],
                            cwd=str(REPO_ROOT),
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(proc.returncode, 1)
                        self.assertEqual(proc.stdout, "")
                        self.assertNotIn("Traceback", proc.stderr)
                        for leaked in (dot_id, print_cls_id):
                            self.assertNotIn(leaked, proc.stderr)
                            self.assertNotIn(leaked, proc.stdout)
                        self.assertTrue((out_sub / "FAILED").is_file())
                        failed_sub = (out_sub / "FAILED").read_text(encoding="utf-8")
                        for leaked in (dot_id, print_cls_id):
                            self.assertNotIn(leaked, failed_sub)

    def test_class_property_raising_keyboard_interrupt_stays_run_error_and_exit_one(self):
        """An Exception subclass whose __class__ property raises KeyboardInterrupt with a
        listed genome ID is classified via type(exc) as an Exception (not KeyboardInterrupt),
        writes FAILED with step=run_error (not run_interrupted), raises a fresh scrubbed
        BenchError with empty __cause__ and __context__, and exits 1 (not 130) across run(),
        main(), and a real subprocess."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2033)
            kb_cls_id = "syn-kbcls-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2033, prefix="syn_kbcls"))
            known_ids = base_ids | {dot_id, kb_cls_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            class _ClassRaisesKeyboardInterruptError(Exception):
                @property
                def __class__(self):
                    raise KeyboardInterrupt(f"kb-cls {dot_id} {kb_cls_id}")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            # 1. Direct helper checks guarded against KeyboardInterrupt
            with self.subTest(layer="helpers"):
                probe = _ClassRaisesKeyboardInterruptError(f"outer err {dot_id}")
                tname = ""
                once_run: tuple[str, int | None, str] = ("", None, "")
                once_cli: tuple[str, int | None, str] = ("", None, "")
                fb_run: tuple[str, int | None, str] = ("", None, "")
                fb_cli: tuple[str, int | None, str] = ("", None, "")
                unexpected_type: str | None = None
                try:
                    tname = _safe_type_name(probe, known_ids)
                    once_run = _format_caught_exception_once(probe, known_ids, for_cli=False)
                    once_cli = _format_caught_exception_once(probe, known_ids, for_cli=True)
                    fb_run = _format_fallback_outcome(probe, known_ids, for_cli=False)
                    fb_cli = _format_fallback_outcome(probe, known_ids, for_cli=True)
                except BaseException as unexpected:  # noqa: BLE001
                    unexpected_type = type(unexpected).__name__
                if unexpected_type is not None:
                    self.fail(f"formatting helper leaked {unexpected_type}")
                self.assertEqual(tname, "_ClassRaisesKeyboardInterruptError")
                self.assertEqual(once_run[0], "Exception")
                self.assertEqual(once_run[1], 1)
                self.assertEqual(once_cli[0], "Exception")
                self.assertEqual(once_cli[1], 1)
                self.assertEqual(fb_run[0], "Exception")
                self.assertEqual(fb_run[1], 1)
                self.assertEqual(fb_cli[0], "Exception")
                self.assertEqual(fb_cli[1], 1)
                for text_out in (once_run[2], once_cli[2], fb_run[2], fb_cli[2]):
                    self.assertIn("_ClassRaisesKeyboardInterruptError", text_out)
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, text_out)

            # 2. Through run() and main() in both normal and forced fallback modes
            for fallback_mode in (False, True):
                mode_tag = "fallback" if fallback_mode else "normal"
                fp_ctx_factory = (
                    lambda: mock.patch(
                        "scripts.bench.run_lambda._format_caught_exception_once",
                        side_effect=RuntimeError(f"fp boom {dot_id} {kb_cls_id}"),
                    )
                    if fallback_mode
                    else contextlib.nullcontext()
                )

                # 2a. LambdaRunner.run()
                with self.subTest(layer="run", mode=mode_tag):
                    out_dir = tdir / f"kbcls_run_{mode_tag}"
                    out_dir.mkdir()
                    runner = _make_runner(out_dir)
                    caught: BaseException | None = None
                    with mock.patch.object(
                        runner,
                        "_run_impl",
                        side_effect=_ClassRaisesKeyboardInterruptError(f"outer err {dot_id}"),
                    ):
                        with fp_ctx_factory():
                            try:
                                runner.run([], lambda u, e, rd: None)
                            except BaseException as exc:  # noqa: BLE001
                                caught = exc
                    if caught is None:
                        self.fail("expected BenchError, got no exception")
                    if not issubclass(type(caught), BenchError):
                        self.fail(f"expected BenchError, got {type(caught).__name__}")
                    self.assertIs(type(caught), BenchError)
                    self.assertIsNone(caught.__cause__)
                    self.assertIsNone(caught.__context__)
                    tb_text = "".join(traceback.format_exception(type(caught), caught, caught.__traceback__))
                    self.assertNotIn("During handling of the above exception", tb_text)
                    self.assertIn("_ClassRaisesKeyboardInterruptError", str(caught))
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, str(caught))
                        self.assertNotIn(leaked, repr(caught))
                        self.assertNotIn(leaked, tb_text)
                    self.assertTrue((out_dir / "FAILED").is_file())
                    failed_text = (out_dir / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_error\n", failed_text)
                    self.assertNotIn("step=run_interrupted", failed_text)
                    self.assertIn("_ClassRaisesKeyboardInterruptError", failed_text)
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, failed_text)

                # 2b. main() direct
                with self.subTest(layer="main_direct", mode=mode_tag):
                    out_d = tdir / f"kbcls_main_direct_{mode_tag}"
                    err_d = io.StringIO()
                    rc_d: int | None = None
                    unexpected_type: str | None = None
                    with mock.patch.object(
                        LambdaRunner,
                        "run",
                        side_effect=_ClassRaisesKeyboardInterruptError(f"outer err {dot_id}"),
                    ):
                        with fp_ctx_factory():
                            with contextlib.redirect_stderr(err_d):
                                try:
                                    rc_d = lambda_main(_make_cli_argv(out_d))
                                except BaseException as unexpected:  # noqa: BLE001
                                    unexpected_type = type(unexpected).__name__
                    if unexpected_type is not None:
                        self.fail(f"main() leaked {unexpected_type}")
                    stderr_d = err_d.getvalue()
                    self.assertEqual(rc_d, 1)
                    self.assertNotIn("Traceback", stderr_d)
                    self.assertEqual(len(stderr_d.strip().splitlines()), 1)
                    self.assertTrue(stderr_d.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_d.lower())
                    self.assertIn("_ClassRaisesKeyboardInterruptError", stderr_d)
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, stderr_d)

                # 2c. main() via real LambdaRunner.run()
                with self.subTest(layer="main_via_run", mode=mode_tag):
                    out_r = tdir / f"kbcls_main_run_{mode_tag}"
                    out_r.mkdir()
                    err_r = io.StringIO()
                    rc_r: int | None = None
                    unexpected_type: str | None = None
                    with mock.patch.object(
                        LambdaRunner,
                        "_run_impl",
                        side_effect=_ClassRaisesKeyboardInterruptError(f"outer err {dot_id}"),
                    ):
                        with fp_ctx_factory():
                            with contextlib.redirect_stderr(err_r):
                                try:
                                    rc_r = lambda_main(_make_cli_argv(out_r))
                                except BaseException as unexpected:  # noqa: BLE001
                                    unexpected_type = type(unexpected).__name__
                    if unexpected_type is not None:
                        self.fail(f"main() leaked {unexpected_type}")
                    stderr_r = err_r.getvalue()
                    self.assertEqual(rc_r, 1)
                    self.assertNotIn("Traceback", stderr_r)
                    self.assertEqual(len(stderr_r.strip().splitlines()), 1)
                    self.assertTrue(stderr_r.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", stderr_r.lower())
                    if fallback_mode:
                        self.assertEqual(stderr_r.strip(), "run_lambda.py: refused: BenchError")
                    else:
                        self.assertIn("_ClassRaisesKeyboardInterruptError", stderr_r)
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, stderr_r)
                    self.assertTrue((out_r / "FAILED").is_file())
                    failed_r = (out_r / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_error\n", failed_r)
                    self.assertNotIn("step=run_interrupted", failed_r)
                    self.assertIn("_ClassRaisesKeyboardInterruptError", failed_r)
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, failed_r)

            # 3. Real unit executor raising _ClassRaisesKeyboardInterruptError
            with self.subTest(layer="unit_executor"):
                out_u = tdir / "kbcls_unit_exec"
                runner_u = _make_runner(out_u)
                exc_u: BaseException | None = None
                try:
                    runner_u.run(
                        [WorkUnit("u1", "p1")],
                        lambda u, e, rd: (_ for _ in ()).throw(
                            _ClassRaisesKeyboardInterruptError(f"unit err {dot_id}")
                        ),
                    )
                except BaseException as exc:  # noqa: BLE001
                    exc_u = exc
                if exc_u is None:
                    self.fail("expected BenchError, got no exception")
                if not issubclass(type(exc_u), BenchError):
                    self.fail(f"expected BenchError, got {type(exc_u).__name__}")
                self.assertIs(type(exc_u), BenchError)
                self.assertIsNone(exc_u.__cause__)
                self.assertIsNone(exc_u.__context__)
                self.assertIn("_ClassRaisesKeyboardInterruptError", str(exc_u))
                self.assertTrue((out_u / "FAILED").is_file())
                failed_u = (out_u / "FAILED").read_text(encoding="utf-8")
                self.assertIn("step=unit:u1\n", failed_u)
                self.assertNotIn("step=run_interrupted", failed_u)
                for leaked in (dot_id, kb_cls_id):
                    self.assertNotIn(leaked, str(exc_u))
                    self.assertNotIn(leaked, repr(exc_u))
                    self.assertNotIn(leaked, failed_u)

            # 4. Real subprocess end-to-end (normal and fallback modes)
            sub_driver = "\n".join([
                "import sys",
                "sys.path.insert(0, '.')",
                "from unittest import mock",
                "from scripts.bench import run_lambda",
                "mode = sys.argv[1]",
                "dot_tok = sys.argv[2]",
                "cls_tok = sys.argv[3]",
                "argv = sys.argv[4:]",
                "class _SubClassRaisesKbIntError(Exception):",
                "    @property",
                "    def __class__(self):",
                "        raise KeyboardInterrupt(f'kb-cls {dot_tok} {cls_tok}')",
                "patches = [mock.patch.object(run_lambda.LambdaRunner, '_run_impl', side_effect=_SubClassRaisesKbIntError(f'outer err {dot_tok}'))]",
                "if mode == 'fallback':",
                "    patches.append(mock.patch('scripts.bench.run_lambda._format_caught_exception_once', side_effect=RuntimeError(f'fp {dot_tok} {cls_tok}')))",
                "for p in patches:",
                "    p.start()",
                "try:",
                "    rc = run_lambda.main(argv)",
                "finally:",
                "    for p in reversed(patches):",
                "        p.stop()",
                "sys.exit(rc)",
            ])

            for mode in ("normal", "fallback"):
                with self.subTest(layer="subprocess", mode=mode):
                    out_sub = tdir / f"kbcls_sub_{mode}"
                    out_sub.mkdir()
                    proc = subprocess.run(
                        [
                            sys.executable, "-I", "-B", "-c", sub_driver,
                            mode, dot_id, kb_cls_id, *_make_cli_argv(out_sub),
                        ],
                        cwd=str(REPO_ROOT),
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(proc.returncode, 1)
                    self.assertEqual(proc.stdout, "")
                    self.assertNotIn("Traceback", proc.stderr)
                    self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
                    self.assertTrue(proc.stderr.startswith("run_lambda.py: refused: "))
                    self.assertNotIn("refused: refused:", proc.stderr.lower())
                    if mode == "fallback":
                        self.assertEqual(proc.stderr.strip(), "run_lambda.py: refused: BenchError")
                    else:
                        self.assertIn("_SubClassRaisesKbIntError", proc.stderr)
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, proc.stderr)
                        self.assertNotIn(leaked, proc.stdout)
                    self.assertTrue((out_sub / "FAILED").is_file())
                    failed_sub = (out_sub / "FAILED").read_text(encoding="utf-8")
                    self.assertIn("step=run_error\n", failed_sub)
                    self.assertNotIn("step=run_interrupted", failed_sub)
                    self.assertIn("_SubClassRaisesKbIntError", failed_sub)
                    for leaked in (dot_id, kb_cls_id):
                        self.assertNotIn(leaked, failed_sub)

    def test_early_run_impl_writes_ignore_oserror_and_bench_error_preserving_first_refusal(self):
        """Each of the three early _run_impl() failure writes (invalid unit_id, duplicate
        unit_id, and output_dir_mkdir) ignores OSError and BenchError raised during the
        FAILED write, preserving the original BenchError refusal, exit code 1, empty
        __cause__ and __context__, zero listed IDs, and no FAILED file on disk across
        run(), main(), and a real subprocess."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2034)
            sec_id = "syn-earlyw-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2034, prefix="syn_ew"))
            known_ids = base_ids | {dot_id, sec_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")
            real_run = LambdaRunner.run
            real_write_failed = LambdaRunner._write_failed

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            def _setup_dir(out_dir: Path) -> None:
                out_dir.mkdir(parents=True, exist_ok=True)

            def _setup_mkdir_clash(out_dir: Path) -> None:
                out_dir.mkdir(parents=True, exist_ok=True)
                (out_dir / "checkpoints").write_text("blocker\n", encoding="utf-8")

            early_sites = (
                (
                    "unit_validate_invalid",
                    _setup_dir,
                    [WorkUnit(f"dir/{dot_id}", "p1")],
                    "invalid unit_id for checkpoint filename: unit at index 0",
                ),
                (
                    "unit_validate_duplicate",
                    _setup_dir,
                    [WorkUnit("u1", "p1"), WorkUnit("u1", "p2")],
                    "duplicate unit_id",
                ),
                (
                    "output_dir_mkdir",
                    _setup_mkdir_clash,
                    [],
                    "cannot create output directory",
                ),
            )
            write_errors = (
                ("oserror", lambda: OSError(f"write-os {dot_id} {sec_id}")),
                ("bench_error", lambda: BenchError(f"write-bench {dot_id} {sec_id}")),
            )

            for site_name, setup_fn, site_units, expected_first_sub in early_sites:
                for err_label, make_write_err in write_errors:
                    # 1. Through LambdaRunner.run()
                    with self.subTest(layer="run", site=site_name, write_err=err_label):
                        out_dir = tdir / f"ew_run_{site_name}_{err_label}_{dot_id}"
                        setup_fn(out_dir)
                        runner = _make_runner(out_dir)
                        calls = {"n": 0}

                        def fail_first_write(self_r, step: str, detail: str, fn=make_write_err) -> str:
                            calls["n"] += 1
                            if calls["n"] == 1:
                                raise fn()
                            return real_write_failed(self_r, step, detail)

                        caught: BaseException | None = None
                        with mock.patch.object(LambdaRunner, "_write_failed", new=fail_first_write):
                            try:
                                runner.run(site_units, lambda u, e, rd: None)
                            except BaseException as exc:  # noqa: BLE001
                                caught = exc
                        self.assertEqual(calls["n"], 1)
                        if caught is None:
                            self.fail(f"{site_name} expected BenchError, got no exception")
                        if not issubclass(type(caught), BenchError):
                            self.fail(f"{site_name} expected BenchError, got {type(caught).__name__}")
                        self.assertIs(type(caught), BenchError)
                        self.assertIsNone(caught.__cause__)
                        self.assertIsNone(caught.__context__)
                        tb_text = "".join(traceback.format_exception(type(caught), caught, caught.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        self.assertIn(expected_first_sub, str(caught))
                        for forbidden in ("write-os", "write-bench", "run_error", "runner I/O failed"):
                            self.assertNotIn(forbidden, str(caught))
                        for leaked in (dot_id, sec_id):
                            self.assertNotIn(leaked, str(caught))
                            self.assertNotIn(leaked, repr(caught))
                            self.assertNotIn(leaked, tb_text)
                        self.assertFalse((out_dir / "FAILED").exists())

                    # 2. Through main() via real LambdaRunner.run()
                    with self.subTest(layer="main", site=site_name, write_err=err_label):
                        out_cli = tdir / f"ew_main_{site_name}_{err_label}_{dot_id}"
                        setup_fn(out_cli)
                        cli_calls = {"n": 0}

                        def fail_first_cli_write(self_r, step: str, detail: str, fn=make_write_err) -> str:
                            cli_calls["n"] += 1
                            if cli_calls["n"] == 1:
                                raise fn()
                            return real_write_failed(self_r, step, detail)

                        def forward_early_run(self_r, _u, executor=None, u_list=site_units, **kw):
                            return real_run(self_r, u_list, lambda u, e, rd: None, **kw)

                        run_ctx = (
                            mock.patch.object(LambdaRunner, "run", new=forward_early_run)
                            if site_units
                            else contextlib.nullcontext()
                        )
                        err_buf = io.StringIO()
                        out_buf = io.StringIO()
                        rc: int | None = None
                        unexpected_type: str | None = None
                        with run_ctx:
                            with mock.patch.object(LambdaRunner, "_write_failed", new=fail_first_cli_write):
                                with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(err_buf):
                                    try:
                                        rc = lambda_main(_make_cli_argv(out_cli))
                                    except BaseException as unexpected:  # noqa: BLE001
                                        unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type} on {site_name}")
                        stderr_text = err_buf.getvalue()
                        self.assertEqual(cli_calls["n"], 1)
                        self.assertEqual(rc, 1)
                        self.assertEqual(out_buf.getvalue(), "")
                        self.assertNotIn("Traceback", stderr_text)
                        self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                        self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_text.lower())
                        self.assertIn(expected_first_sub, stderr_text)
                        for forbidden in ("write-os", "write-bench", "run_error", "runner I/O failed"):
                            self.assertNotIn(forbidden, stderr_text)
                        for leaked in (dot_id, sec_id):
                            self.assertNotIn(leaked, stderr_text)
                        self.assertFalse((out_cli / "FAILED").exists())

            # 3. Real subprocess end-to-end for all 3 early writes x both OSError and BenchError
            sub_driver = "\n".join([
                "import sys",
                "sys.path.insert(0, '.')",
                "from unittest import mock",
                "from scripts.bench import run_lambda",
                "site = sys.argv[1]",
                "err_kind = sys.argv[2]",
                "dot_tok = sys.argv[3]",
                "sec_tok = sys.argv[4]",
                "argv = sys.argv[5:]",
                "real_run = run_lambda.LambdaRunner.run",
                "real_write_failed = run_lambda.LambdaRunner._write_failed",
                "calls = {'n': 0}",
                "def flaky_write(self_r, step, detail):",
                "    calls['n'] += 1",
                "    if calls['n'] == 1:",
                "        if err_kind == 'oserror':",
                "            raise OSError(f'write-os {dot_tok} {sec_tok}')",
                "        raise run_lambda.BenchError(f'write-bench {dot_tok} {sec_tok}')",
                "    return real_write_failed(self_r, step, detail)",
                "site_units = None",
                "if site == 'unit_validate_invalid':",
                "    site_units = [run_lambda.WorkUnit(f'dir/{dot_tok}', 'p1')]",
                "elif site == 'unit_validate_duplicate':",
                "    site_units = [run_lambda.WorkUnit('u1', 'p1'), run_lambda.WorkUnit('u1', 'p2')]",
                "def forward_run(self_r, _u, executor=None, **kw):",
                "    return real_run(self_r, site_units, lambda u, e, rd: None, **kw)",
                "patches = [mock.patch.object(run_lambda.LambdaRunner, '_write_failed', new=flaky_write)]",
                "if site_units is not None:",
                "    patches.append(mock.patch.object(run_lambda.LambdaRunner, 'run', new=forward_run))",
                "for p in patches:",
                "    p.start()",
                "try:",
                "    rc = run_lambda.main(argv)",
                "finally:",
                "    for p in reversed(patches):",
                "        p.stop()",
                "if calls['n'] != 1:",
                "    print(f'write-call-count:{calls[\"n\"]}', file=sys.stderr)",
                "    sys.exit(99)",
                "sys.exit(rc)",
            ])

            for site_name, setup_fn, _site_units, expected_first_sub in early_sites:
                for err_label, _make_write_err in write_errors:
                    with self.subTest(layer="subprocess", site=site_name, write_err=err_label):
                        out_sub = tdir / f"ew_sub_{site_name}_{err_label}_{dot_id}"
                        setup_fn(out_sub)
                        proc = subprocess.run(
                            [
                                sys.executable, "-I", "-B", "-c", sub_driver,
                                site_name, err_label, dot_id, sec_id, *_make_cli_argv(out_sub),
                            ],
                            cwd=str(REPO_ROOT),
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(proc.returncode, 1)
                        self.assertEqual(proc.stdout, "")
                        self.assertNotIn("Traceback", proc.stderr)
                        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
                        self.assertTrue(proc.stderr.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", proc.stderr.lower())
                        self.assertIn(expected_first_sub, proc.stderr)
                        for forbidden in ("write-os", "write-bench", "run_error", "runner I/O failed"):
                            self.assertNotIn(forbidden, proc.stderr)
                        for leaked in (dot_id, sec_id):
                            self.assertNotIn(leaked, proc.stderr)
                            self.assertNotIn(leaked, proc.stdout)
                        self.assertFalse((out_sub / "FAILED").exists())

    def test_run_after_handler_write_ignores_oserror_and_bench_error_preserving_first_refusal(self):
        """LambdaRunner.run()'s own _write_failed_after_handler ignores OSError and
        BenchError raised during the FAILED write, preserving the original refusal,
        exit code 1, empty __cause__ and __context__, zero listed IDs, and no FAILED
        file on disk across run(), main(), and a real subprocess."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp).resolve()
            xgb = load_adapter("xgboost")
            dot_id = runtime_dot_id(seed=2035)
            after_id = "syn-afterw-token-01"
            base_ids = set(synthetic_genome_ids(8, seed=2035, prefix="syn_aw"))
            known_ids = base_ids | {dot_id, after_id}
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text("\n".join(sorted(known_ids)) + "\n", encoding="utf-8")

            def _make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    xgb,
                    out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    offline=True,
                    known_genome_ids=known_ids,
                )

            def _make_cli_argv(out_dir: Path) -> list[str]:
                return [
                    "--tool", "xgboost",
                    "--out", str(out_dir),
                    "--split-scheme", "lineage",
                    "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                    "--known-ids", str(ids_file),
                    "--offline",
                    "--dry-run",
                ]

            first_failures = (
                ("runtime_error", lambda: RuntimeError(f"after-first boom {dot_id}"), "after-first boom [genome_id]"),
                ("cancelled_error", lambda: asyncio.CancelledError(f"after-first cancel {dot_id}"), "after-first cancel [genome_id]"),
            )
            write_errors = (
                ("oserror", lambda: OSError(f"after-os {dot_id} {after_id}")),
                ("bench_error", lambda: BenchError(f"after-bench {dot_id} {after_id}")),
            )

            for first_label, make_first, expected_first_sub in first_failures:
                for err_label, make_write_err in write_errors:
                    # 1. Through LambdaRunner.run()
                    with self.subTest(layer="run", first=first_label, write_err=err_label):
                        out_dir = tdir / f"aw_run_{first_label}_{err_label}_{dot_id}"
                        out_dir.mkdir()
                        runner = _make_runner(out_dir)
                        calls = {"n": 0}

                        def fail_after_write(self_r, step: str, detail: str, fn=make_write_err) -> str:
                            calls["n"] += 1
                            raise fn()

                        caught: BaseException | None = None
                        with mock.patch.object(runner, "_run_impl", side_effect=make_first()):
                            with mock.patch.object(LambdaRunner, "_write_failed", new=fail_after_write):
                                try:
                                    runner.run([], lambda u, e, rd: None)
                                except BaseException as exc:  # noqa: BLE001
                                    caught = exc
                        self.assertEqual(calls["n"], 1)
                        if caught is None:
                            self.fail("expected BenchError, got no exception")
                        if not issubclass(type(caught), BenchError):
                            self.fail(f"expected BenchError, got {type(caught).__name__}")
                        self.assertIs(type(caught), BenchError)
                        self.assertIsNone(caught.__cause__)
                        self.assertIsNone(caught.__context__)
                        tb_text = "".join(traceback.format_exception(type(caught), caught, caught.__traceback__))
                        self.assertNotIn("During handling of the above exception", tb_text)
                        self.assertIn(expected_first_sub, str(caught))
                        for forbidden in ("after-os", "after-bench", "runner I/O failed"):
                            self.assertNotIn(forbidden, str(caught))
                        for leaked in (dot_id, after_id):
                            self.assertNotIn(leaked, str(caught))
                            self.assertNotIn(leaked, repr(caught))
                            self.assertNotIn(leaked, tb_text)
                        self.assertFalse((out_dir / "FAILED").exists())

                    # 2. Through main() via real LambdaRunner.run()
                    with self.subTest(layer="main", first=first_label, write_err=err_label):
                        out_cli = tdir / f"aw_main_{first_label}_{err_label}_{dot_id}"
                        out_cli.mkdir()
                        cli_calls = {"n": 0}

                        def fail_after_cli_write(self_r, step: str, detail: str, fn=make_write_err) -> str:
                            cli_calls["n"] += 1
                            raise fn()

                        out_buf = io.StringIO()
                        err_buf = io.StringIO()
                        rc: int | None = None
                        unexpected_type: str | None = None
                        with mock.patch.object(LambdaRunner, "_run_impl", side_effect=make_first()):
                            with mock.patch.object(LambdaRunner, "_write_failed", new=fail_after_cli_write):
                                with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(err_buf):
                                    try:
                                        rc = lambda_main(_make_cli_argv(out_cli))
                                    except BaseException as unexpected:  # noqa: BLE001
                                        unexpected_type = type(unexpected).__name__
                        if unexpected_type is not None:
                            self.fail(f"main() leaked {unexpected_type}")
                        stderr_text = err_buf.getvalue()
                        self.assertEqual(cli_calls["n"], 1)
                        self.assertEqual(rc, 1)
                        self.assertEqual(out_buf.getvalue(), "")
                        self.assertNotIn("Traceback", stderr_text)
                        self.assertEqual(len(stderr_text.strip().splitlines()), 1)
                        self.assertTrue(stderr_text.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", stderr_text.lower())
                        self.assertIn(expected_first_sub, stderr_text)
                        for forbidden in ("after-os", "after-bench", "runner I/O failed"):
                            self.assertNotIn(forbidden, stderr_text)
                        for leaked in (dot_id, after_id):
                            self.assertNotIn(leaked, stderr_text)
                        self.assertFalse((out_cli / "FAILED").exists())

            # 3. Real subprocess end-to-end for run()'s _write_failed_after_handler
            sub_driver = "\n".join([
                "import asyncio",
                "import sys",
                "sys.path.insert(0, '.')",
                "from unittest import mock",
                "from scripts.bench import run_lambda",
                "first_kind = sys.argv[1]",
                "err_kind = sys.argv[2]",
                "dot_tok = sys.argv[3]",
                "after_tok = sys.argv[4]",
                "argv = sys.argv[5:]",
                "first_exc = RuntimeError(f'after-first boom {dot_tok}') if first_kind == 'runtime_error' else asyncio.CancelledError(f'after-first cancel {dot_tok}')",
                "calls = {'n': 0}",
                "def fail_write(self_r, step, detail):",
                "    calls['n'] += 1",
                "    if err_kind == 'oserror':",
                "        raise OSError(f'after-os {dot_tok} {after_tok}')",
                "    raise run_lambda.BenchError(f'after-bench {dot_tok} {after_tok}')",
                "patches = [",
                "    mock.patch.object(run_lambda.LambdaRunner, '_run_impl', side_effect=first_exc),",
                "    mock.patch.object(run_lambda.LambdaRunner, '_write_failed', new=fail_write),",
                "]",
                "for p in patches:",
                "    p.start()",
                "try:",
                "    rc = run_lambda.main(argv)",
                "finally:",
                "    for p in reversed(patches):",
                "        p.stop()",
                "if calls['n'] != 1:",
                "    print(f'write-call-count:{calls[\"n\"]}', file=sys.stderr)",
                "    sys.exit(99)",
                "sys.exit(rc)",
            ])

            for first_label, _make_first, expected_first_sub in first_failures:
                for err_label, _make_write_err in write_errors:
                    with self.subTest(layer="subprocess", first=first_label, write_err=err_label):
                        out_sub = tdir / f"aw_sub_{first_label}_{err_label}_{dot_id}"
                        out_sub.mkdir()
                        proc = subprocess.run(
                            [
                                sys.executable, "-I", "-B", "-c", sub_driver,
                                first_label, err_label, dot_id, after_id, *_make_cli_argv(out_sub),
                            ],
                            cwd=str(REPO_ROOT),
                            capture_output=True,
                            text=True,
                            check=False,
                        )
                        self.assertEqual(proc.returncode, 1)
                        self.assertEqual(proc.stdout, "")
                        self.assertNotIn("Traceback", proc.stderr)
                        self.assertEqual(len(proc.stderr.strip().splitlines()), 1)
                        self.assertTrue(proc.stderr.startswith("run_lambda.py: refused: "))
                        self.assertNotIn("refused: refused:", proc.stderr.lower())
                        self.assertIn(expected_first_sub, proc.stderr)
                        for forbidden in ("after-os", "after-bench", "runner I/O failed"):
                            self.assertNotIn(forbidden, proc.stderr)
                        for leaked in (dot_id, after_id):
                            self.assertNotIn(leaked, proc.stderr)
                            self.assertNotIn(leaked, proc.stdout)
                        self.assertFalse((out_sub / "FAILED").exists())

    def test_cli_bvbrc_time_split_without_fold_cutoff_date_returns_1(self):
        """Passing --bvbrc-time-split without --fold-cutoff-date stops with
        exit code 1 and names fold_cutoff_date, in both pretrained and
        trainable CLI modes."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_file = tdir / "db.bin"
            db_file.write_bytes(b"syn-bvbrc-cutoff-db-v1\n")
            db_sha = hash_path_deterministic(db_file)
            ids_file = tdir / "known_ids.txt"
            ids_file.write_text(
                "\n".join(synthetic_genome_ids(5, seed=941, prefix="syn_bvbrc")) + "\n",
                encoding="utf-8",
            )

            cases = (
                (
                    "pretrained_same_db",
                    [
                        "--tool", "amrfinderplus",
                        "--split-scheme", "time",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--bvbrc-time-split",
                        "--known-ids", str(ids_file),
                        "--offline",
                        "--db-path", str(db_file),
                        "--expected-db-sha256", db_sha,
                        "--dry-run",
                    ],
                ),
                (
                    "pretrained_modern_db",
                    [
                        "--tool", "amrfinderplus",
                        "--split-scheme", "time",
                        "--time-provenance", TIME_PROVENANCE_RETRO_MODERN_DB,
                        "--bvbrc-time-split",
                        "--known-ids", str(ids_file),
                        "--offline",
                        "--db-path", str(db_file),
                        "--expected-db-sha256", db_sha,
                        "--dry-run",
                    ],
                ),
                (
                    "trainable_same_db",
                    [
                        "--tool", "xgboost",
                        "--split-scheme", "time",
                        "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                        "--bvbrc-time-split",
                        "--known-ids", str(ids_file),
                        "--offline",
                        "--dry-run",
                    ],
                ),
            )
            for name, base_args in cases:
                with self.subTest(case=name):
                    out_dir = tdir / f"out_{name}"
                    out_buf = io.StringIO()
                    err_buf = io.StringIO()
                    with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(err_buf):
                        rc = lambda_main(["--out", str(out_dir), *base_args])
                    self.assertEqual(rc, 1)
                    self.assertEqual(out_buf.getvalue(), "")
                    err_text = err_buf.getvalue()
                    self.assertNotIn("Traceback", err_text)
                    self.assertIn("fold_cutoff_date", err_text)
                    self.assertNotIn("refused: refused:", err_text.lower())
                    self.assertFalse((out_dir / "DONE").exists())
                    self.assertFalse((out_dir / "run-manifest.json").exists())

            # An empty or padded split scheme stops the same way, by the scorers' own rule, before run-manifest.json
            # is written. The stop names the field and prints no value. LambdaRunner stops a scheme that is not text too.
            split_stop = "refused: split_scheme must be a non-empty string with no whitespace at either end"
            for idx, scheme in enumerate(("", " ", " lineage", "lineage ", "lineage\t", "\nlineage")):
                with self.subTest(split_scheme=repr(scheme), layer="cli"):
                    out_dir = tdir / f"out_split_cli_{idx}"
                    err_buf = io.StringIO()
                    out_buf = io.StringIO()
                    with contextlib.redirect_stderr(err_buf), contextlib.redirect_stdout(out_buf):
                        rc = lambda_main([
                            "--out", str(out_dir),
                            "--tool", "xgboost",
                            "--split-scheme", scheme,
                            "--time-provenance", TIME_PROVENANCE_RETRO_SAME_DB,
                            "--known-ids", str(ids_file),
                            "--offline",
                            "--dry-run",
                        ])
                    self.assertEqual(rc, 1)
                    self.assertEqual(err_buf.getvalue(), f"run_lambda.py: {split_stop}\n")
                    self.assertEqual(out_buf.getvalue(), "")
                    self.assertFalse((out_dir / "run-manifest.json").exists())
                    self.assertFalse((out_dir / "DONE").exists())
            for scheme in (" lineage", None):
                with self.subTest(split_scheme=repr(scheme), layer="runner"):
                    out_dir = tdir / f"out_split_runner_{scheme is None}"
                    with self.assertRaises(BenchError) as cm_split:
                        LambdaRunner(
                            load_adapter("xgboost"),
                            out_dir,
                            split_scheme=scheme,
                            time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                            offline=True,
                            known_genome_ids=set(synthetic_genome_ids(5, seed=941, prefix="syn_bvbrc")),
                        ).run([], lambda u, e, rd: None)
                    self.assertEqual(str(cm_split.exception), split_stop)
                    self.assertEqual((out_dir / "FAILED").read_text(encoding="utf-8"), f"step=preflight\nerror={split_stop}\n")
                    self.assertFalse((out_dir / "run-manifest.json").exists())

    def test_path_payload_content_change_stops_resume(self):
        """A Path in a unit payload (including inside GenomeTask or a directory)
        joins its hash with its content SHA-256 so changed bytes or renamed files
        stop resume with the existing manifest refusal, while identical bytes skip
        and missing, empty, broken, or unreadable paths stop without leaking the
        path (kills P1-P7)."""
        adapter = load_adapter("tbprofiler")
        known_ids = set(synthetic_genome_ids(60, seed=943, prefix="syn_path"))
        target_gid = sorted(known_ids)[0]
        expected_manifest_stop = (
            "refused: existing run-manifest.json differs; cannot resume with changed "
            "config, pins, or unit payloads"
        )
        expected_path_stop = "refused: a unit payload path is missing, empty, or unreadable"

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_file = tdir / "tbdb.bin"
            db_file.write_bytes(b"syn-path-payload-db-v1\n")
            db_sha = hash_path_deterministic(db_file)
            result_doc = _clean_result_doc(adapter, known_ids)

            def make_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    adapter=adapter,
                    out_dir=out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    db_path=db_file,
                    expected_db_sha256=db_sha,
                    known_genome_ids=known_ids,
                    offline=True,
                )

            # 1. File Path payload: run once, same-length changed bytes with old mtime
            #    stops resume with no DONE and 0 units executed; same bytes again skips
            #    even with a bumped mtime (kills P1, P2, P3).
            src_file = tdir / "input_payload.bin"
            orig_bytes = b"payload-alpha-01\n"
            alt_bytes = b"payload-alpha-02\n"
            self.assertEqual(len(orig_bytes), len(alt_bytes))
            src_file.write_bytes(orig_bytes)
            orig_stat = src_file.stat()

            file_out = tdir / "out_file"
            file_calls: list[str] = []

            def exec_file(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                file_calls.append(unit.unit_id)
                out_p = rdir / f"{unit.unit_id}.json"
                write_result_atomic(out_p, result_doc, known_genome_ids=known_ids)
                return out_p

            file_units = [WorkUnit("u_file", {"input_path": src_file})]
            s1 = make_runner(file_out).run(file_units, exec_file)
            self.assertEqual(s1["units_executed"], 1)
            self.assertEqual(s1["units_skipped"], 0)
            self.assertEqual(file_calls, ["u_file"])
            self.assertTrue((file_out / "DONE").exists())

            src_file.write_bytes(alt_bytes)
            os.utime(src_file, ns=(orig_stat.st_atime_ns, orig_stat.st_mtime_ns))
            file_calls.clear()
            with self.assertRaises(BenchError) as cm_file:
                make_runner(file_out).run(file_units, exec_file)
            self.assertEqual(str(cm_file.exception), expected_manifest_stop)
            self.assertFalse((file_out / "DONE").exists())
            self.assertEqual(file_calls, [])

            # Rewrite identical original bytes (with bumped mtime): resume skips unit.
            src_file.write_bytes(orig_bytes)
            os.utime(
                src_file,
                ns=(orig_stat.st_atime_ns, orig_stat.st_mtime_ns + 5_000_000_000),
            )
            file_calls.clear()
            s2 = make_runner(file_out).run(file_units, exec_file)
            self.assertEqual(s2["units_executed"], 0)
            self.assertEqual(s2["units_skipped"], 1)
            self.assertEqual(file_calls, [])
            self.assertTrue((file_out / "DONE").exists())

            # 2. GenomeTask payload whose FASTA changes stops the same way.
            fasta_path = tdir / "sample.fna"
            fasta_a = b">c1\n" + b"ACGT" * 8 + b"\n"
            fasta_b = b">c1\n" + b"TGCA" * 8 + b"\n"
            self.assertEqual(len(fasta_a), len(fasta_b))
            fasta_path.write_bytes(fasta_a)
            fasta_stat = fasta_path.stat()

            gt_out = tdir / "out_gt"
            gt_calls: list[str] = []

            def exec_gt(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                gt_calls.append(unit.unit_id)
                out_p = rdir / f"{unit.unit_id}.json"
                write_result_atomic(out_p, result_doc, known_genome_ids=known_ids)
                return out_p

            gt_task = GenomeTask(
                genome_id=target_gid,
                species_slug="mycobacterium_tuberculosis",
                fasta_path=fasta_path,
            )
            gt_units = [WorkUnit("u_gt", gt_task)]
            s_gt1 = make_runner(gt_out).run(gt_units, exec_gt)
            self.assertEqual(s_gt1["units_executed"], 1)
            self.assertTrue((gt_out / "DONE").exists())

            fasta_path.write_bytes(fasta_b)
            os.utime(fasta_path, ns=(fasta_stat.st_atime_ns, fasta_stat.st_mtime_ns))
            gt_calls.clear()
            with self.assertRaises(BenchError) as cm_gt:
                make_runner(gt_out).run(gt_units, exec_gt)
            self.assertEqual(str(cm_gt.exception), expected_manifest_stop)
            self.assertFalse((gt_out / "DONE").exists())
            self.assertEqual(gt_calls, [])

            fasta_path.write_bytes(fasta_a)
            gt_calls.clear()
            s_gt2 = make_runner(gt_out).run(gt_units, exec_gt)
            self.assertEqual(s_gt2["units_executed"], 0)
            self.assertEqual(s_gt2["units_skipped"], 1)
            self.assertEqual(gt_calls, [])
            self.assertTrue((gt_out / "DONE").exists())

            # 3. Directory payload stops on 1-byte file edit and on file rename (kills P4).
            dir_payload = tdir / "dir_payload"
            (dir_payload / "sub").mkdir(parents=True)
            inner_a = dir_payload / "a.txt"
            inner_b = dir_payload / "sub" / "b.txt"
            inner_a.write_bytes(b"dir-content-one\n")
            inner_b.write_bytes(b"dir-content-two\n")
            inner_a_stat = inner_a.stat()

            dir_out = tdir / "out_dir"
            dir_calls: list[str] = []

            def exec_dir(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                dir_calls.append(unit.unit_id)
                out_p = rdir / f"{unit.unit_id}.json"
                write_result_atomic(out_p, result_doc, known_genome_ids=known_ids)
                return out_p

            dir_units = [WorkUnit("u_dir", {"input_dir": dir_payload})]
            s_d1 = make_runner(dir_out).run(dir_units, exec_dir)
            self.assertEqual(s_d1["units_executed"], 1)
            self.assertTrue((dir_out / "DONE").exists())

            # 1-byte change inside one file (same length, old mtime restored) stops resume.
            inner_a.write_bytes(b"dir-content-onX\n")
            os.utime(inner_a, ns=(inner_a_stat.st_atime_ns, inner_a_stat.st_mtime_ns))
            dir_calls.clear()
            with self.assertRaises(BenchError) as cm_dir_byte:
                make_runner(dir_out).run(dir_units, exec_dir)
            self.assertEqual(str(cm_dir_byte.exception), expected_manifest_stop)
            self.assertFalse((dir_out / "DONE").exists())
            self.assertEqual(dir_calls, [])

            # Restore original byte: resume skips unit.
            inner_a.write_bytes(b"dir-content-one\n")
            dir_calls.clear()
            s_d2 = make_runner(dir_out).run(dir_units, exec_dir)
            self.assertEqual(s_d2["units_executed"], 0)
            self.assertEqual(s_d2["units_skipped"], 1)
            self.assertTrue((dir_out / "DONE").exists())

            # Rename one file inside the directory (same bytes) stops resume.
            renamed_a = dir_payload / "a_renamed.txt"
            inner_a.rename(renamed_a)
            dir_calls.clear()
            with self.assertRaises(BenchError) as cm_dir_ren:
                make_runner(dir_out).run(dir_units, exec_dir)
            self.assertEqual(str(cm_dir_ren.exception), expected_manifest_stop)
            self.assertFalse((dir_out / "DONE").exists())
            self.assertEqual(dir_calls, [])
            renamed_a.rename(inner_a)

            # 4. Exact canonical repr and two files/dirs with identical bytes at
            #    two paths hash apart (kills P7).
            same_a = tdir / "same_a.bin"
            same_b = tdir / "same_b.bin"
            same_a.write_bytes(b"identical-bytes-v1\n")
            same_b.write_bytes(b"identical-bytes-v1\n")
            self.assertEqual(
                _canonical_payload_repr(same_a),
                {"__path__": str(same_a), "__sha256__": sha256_file(same_a)},
            )
            self.assertEqual(
                _canonical_payload_repr(dir_payload),
                {"__path__": str(dir_payload), "__sha256__": hash_path_deterministic(dir_payload)},
            )
            self.assertNotEqual(hash_unit_payload(same_a), hash_unit_payload(same_b))

            dir_copy = tdir / "dir_payload_copy"
            (dir_copy / "sub").mkdir(parents=True)
            (dir_copy / "a.txt").write_bytes(b"dir-content-one\n")
            (dir_copy / "sub" / "b.txt").write_bytes(b"dir-content-two\n")
            self.assertNotEqual(hash_unit_payload(dir_payload), hash_unit_payload(dir_copy))

            # A path-like value, such as a PurePosixPath or an object whose __fspath__ gives text or bytes, hashes its
            # content with the digest a Path to the same file or directory gives. A str or bytes value stays a value.
            class _FsPath:
                def __init__(self, value):
                    self.value = value

                def __fspath__(self):
                    return self.value

            for like_name, like, as_path in (
                ("pure_file", PurePosixPath(same_a), same_a),
                ("fspath_text_file", _FsPath(str(same_a)), same_a),
                ("fspath_bytes_file", _FsPath(os.fsencode(same_a)), same_a),
                ("pure_dir", PurePosixPath(dir_payload), dir_payload),
            ):
                with self.subTest(path_like=like_name):
                    self.assertEqual(_canonical_payload_repr(like), _canonical_payload_repr(as_path))
                    self.assertEqual(hash_unit_payload({"input_path": like}), hash_unit_payload({"input_path": as_path}))
            self.assertEqual(_canonical_payload_repr(str(same_a)), str(same_a))
            self.assertEqual(list(_canonical_payload_repr(os.fsencode(same_a))), ["__bytes_sha256__"])

            # 5. Missing path, empty directory, broken link, FIFO, NUL path, and read
            #    error each stop with the ruled text, empty __context__/__cause__, and
            #    zero parts of the path (kills P5, P6).
            missing_p = tdir / f"secret_missing_{target_gid}" / "absent_leaf.bin"
            empty_dir = tdir / f"secret_empty_{target_gid}"
            empty_dir.mkdir()
            empty_nested = tdir / f"secret_nested_{target_gid}"
            (empty_nested / "empty_sub").mkdir(parents=True)
            broken_link = tdir / f"secret_broken_{target_gid}.lnk"
            os.symlink(tdir / f"nowhere_target_{target_gid}.bin", broken_link)
            nul_path = Path(str(tdir / f"secret_nul_{target_gid}\x00leaf"))

            bad_cases: list[tuple[str, Path, tuple[str, ...]]] = [
                ("missing", missing_p, (str(missing_p), f"secret_missing_{target_gid}", "absent_leaf.bin", target_gid)),
                ("empty_dir", empty_dir, (str(empty_dir), f"secret_empty_{target_gid}", target_gid)),
                ("empty_nested", empty_nested, (str(empty_nested), f"secret_nested_{target_gid}", "empty_sub", target_gid)),
                ("broken_link", broken_link, (str(broken_link), f"secret_broken_{target_gid}", f"nowhere_target_{target_gid}", target_gid)),
                ("nul_path", nul_path, (f"secret_nul_{target_gid}", target_gid)),
                (
                    "missing_pure_path",
                    PurePosixPath(missing_p),
                    (str(missing_p), f"secret_missing_{target_gid}", "absent_leaf.bin", target_gid),
                ),
                ("fspath_not_text", _FsPath(7), (target_gid,)),
            ]
            if hasattr(os, "mkfifo"):
                fifo_p = tdir / f"secret_fifo_{target_gid}"
                os.mkfifo(fifo_p)
                bad_cases.append(("fifo", fifo_p, (str(fifo_p), f"secret_fifo_{target_gid}", target_gid)))

            def check_bad_path(case_name: str, bad_p: Path, secret_parts: tuple[str, ...]) -> None:
                with self.subTest(case=case_name, layer="direct"):
                    with self.assertRaises(BenchError) as cm:
                        hash_unit_payload({"input_path": bad_p})
                    exc = cm.exception
                    msg = str(exc)
                    tb_text = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
                    self.assertEqual(msg, expected_path_stop)
                    self.assertIsNone(exc.__cause__)
                    self.assertIsNone(exc.__context__)
                    for part in secret_parts:
                        self.assertNotIn(part, msg)
                        self.assertNotIn(part, repr(exc))
                        self.assertNotIn(part, tb_text)

                with self.subTest(case=case_name, layer="runner"):
                    bad_out = tdir / f"out_bad_{case_name}"
                    bad_calls: list[str] = []
                    with self.assertRaises(BenchError) as cm_run:
                        make_runner(bad_out).run(
                            [WorkUnit("u_bad", {"input_path": bad_p})],
                            lambda u, e, rd: (bad_calls.append(u.unit_id), rd / "x.json")[1],
                        )
                    exc_r = cm_run.exception
                    msg_r = str(exc_r)
                    self.assertEqual(msg_r, expected_path_stop)
                    self.assertIsNone(exc_r.__cause__)
                    self.assertIsNone(exc_r.__context__)
                    self.assertEqual(bad_calls, [])
                    self.assertFalse((bad_out / "DONE").exists())
                    failed_text = (bad_out / "FAILED").read_text(encoding="utf-8")
                    self.assertIn(expected_path_stop, failed_text)
                    for part in secret_parts:
                        self.assertNotIn(part, msg_r)
                        self.assertNotIn(part, failed_text)

            for case_name, bad_p, secret_parts in bad_cases:
                check_bad_path(case_name, bad_p, secret_parts)

            # Read error from sha256_file keeps handler clean and leaks no path in message or __context__.
            unreadable_p = tdir / f"secret_unreadable_{target_gid}.bin"
            unreadable_p.write_bytes(b"cannot-read-me\n")
            real_sha256_file = sha256_file

            def _fail_only_on(blocked: Path):
                def _wrapped(p: Path | str) -> str:
                    if Path(p) == blocked:
                        raise PermissionError(13, "Permission denied", str(blocked))
                    return real_sha256_file(p)
                return _wrapped

            with mock.patch(
                "scripts.bench.run_lambda.sha256_file",
                side_effect=_fail_only_on(unreadable_p),
            ):
                check_bad_path(
                    "unreadable_file_mock",
                    unreadable_p,
                    (str(unreadable_p), f"secret_unreadable_{target_gid}", target_gid),
                )
            if hasattr(os, "geteuid") and os.geteuid() != 0:
                os.chmod(unreadable_p, 0o000)
                try:
                    check_bad_path(
                        "unreadable_file_chmod",
                        unreadable_p,
                        (str(unreadable_p), f"secret_unreadable_{target_gid}", target_gid),
                    )
                finally:
                    os.chmod(unreadable_p, 0o600)
            unreadable_dir = tdir / f"secret_unreadable_dir_{target_gid}"
            unreadable_dir.mkdir()
            unreadable_inner = unreadable_dir / "item.bin"
            unreadable_inner.write_bytes(b"dir-secret\n")
            with mock.patch(
                "scripts.bench.run_lambda.sha256_file",
                side_effect=_fail_only_on(unreadable_inner),
            ):
                check_bad_path(
                    "unreadable_dir_file_mock",
                    unreadable_dir,
                    (str(unreadable_dir), f"secret_unreadable_dir_{target_gid}", "item.bin", target_gid),
                )

            # A payload value whose own code raises an OS error stops with the role, the nearest builtin OS error
            # class and the system's text for the error's number, empty __cause__ and __context__, and no part of the
            # path, at each place the payload's code runs: a repr, a dict key's str in the sort or after it, a key's
            # ordering in the dict sort, the set sort and the JSON writer, a dataclass field's read, the iteration of
            # a list, tuple, set or dict subclass, and 2 levels down. Each place raises its own error, then each error
            # a raiser can shape: 1 argument, a 2nd file name, a reason text it wrote, an errno that is no int, a class
            # whose name holds a made-up ID glued to letters, under a parent named like another builtin class, and a
            # class whose metaclass replaces its MRO with one that raises.
            value_path = str(tdir / f"secret_value_{target_gid}" / "value_leaf.bin")
            second_path = str(tdir / f"secret_second_{target_gid}" / "second_leaf.bin")
            value_parts = (
                value_path,
                f"secret_value_{target_gid}",
                "value_leaf.bin",
                target_gid,
                second_path,
                f"secret_second_{target_gid}",
                "second_leaf.bin",
            )
            named_like_builtin = type("PermissionError", (FileNotFoundError,), {})
            glued_error = type(f"Synth{target_gid}Gone", (named_like_builtin,), {})

            class _MroOpens(type):
                @property
                def __mro__(cls) -> tuple:
                    raise FileNotFoundError(2, "No such file or directory", value_path)

            mro_error = _MroOpens("SynthMroGone", (FileNotFoundError,), {})
            error_kind: list = [None]

            def value_error(own: OSError) -> OSError:
                return own if error_kind[0] is None else error_kind[0]()

            class _ReprOpens:
                def __repr__(self) -> str:
                    raise value_error(FileNotFoundError(2, "No such file or directory", value_path))

            class _KeyOpens:
                def __init__(self, good_calls: int) -> None:
                    self.good_calls = good_calls

                def __str__(self) -> str:
                    if self.good_calls == 0:
                        raise value_error(PermissionError(13, "Permission denied", value_path))
                    self.good_calls -= 1
                    return "synth_key"

            def keys_whose_order_opens(in_dict_sort: bool) -> dict:
                str_calls: list[int] = []

                class _OrderOpens(str):
                    armed = False

                    def __lt__(self, other: str) -> bool:
                        if self.armed or getattr(other, "armed", False):
                            raise value_error(NotADirectoryError(20, "Not a directory", value_path))
                        return str.__lt__(self, other)

                class _OrderKey:
                    def __init__(self, text: str) -> None:
                        self.text = text

                    def __str__(self) -> str:
                        # The dict sort reads each key's str once, so only the keys read after it can raise, unless
                        # the dict sort's own compares raise too.
                        str_calls.append(1)
                        key = _OrderOpens(self.text)
                        key.armed = in_dict_sort or len(str_calls) > 2
                        return key

                return {_OrderKey("a"): 1, _OrderKey("b"): 2}

            class _HashableDict(dict):
                __hash__ = object.__hash__

            @dataclass
            class _FieldOpens:
                value: int = 0

                def __getattribute__(self, name: str) -> object:
                    if name == "value":
                        raise value_error(IsADirectoryError(21, "Is a directory", value_path))
                    return object.__getattribute__(self, name)

            def iteration_opens(base: type, method: str, items: object) -> object:
                def opens(self: object) -> object:
                    raise value_error(FileNotFoundError(2, "No such file or directory", value_path))

                return type("_IterationOpens", (base,), {method: opens})(items)

            not_found = "FileNotFoundError: No such file or directory"
            not_a_dir = "NotADirectoryError: Not a directory"
            denied = "PermissionError: Permission denied"
            value_cases = (
                ("repr", lambda: {"x": _ReprOpens()}, not_found),
                ("key in the sort", lambda: {_KeyOpens(0): 1, "b": 2}, denied),
                ("key after the sort", lambda: {_KeyOpens(1): 1}, denied),
                ("key order in the dict sort", lambda: keys_whose_order_opens(True), not_a_dir),
                ("key order in the set sort", lambda: {"x": {_HashableDict(keys_whose_order_opens(False))}}, not_a_dir),
                ("key order in the JSON writer", lambda: keys_whose_order_opens(False), not_a_dir),
                ("field", lambda: {"x": _FieldOpens()}, "IsADirectoryError: Is a directory"),
                ("list iteration", lambda: {"x": iteration_opens(list, "__iter__", [1])}, not_found),
                ("tuple iteration", lambda: {"x": iteration_opens(tuple, "__iter__", (1,))}, not_found),
                ("set iteration", lambda: {"x": iteration_opens(set, "__iter__", {1})}, not_found),
                ("dict items", lambda: {"x": iteration_opens(dict, "items", {"a": 1})}, not_found),
                ("nested", lambda: {"x": [{"y": _ReprOpens()}]}, not_found),
            )
            error_kinds = (
                ("its own", None, None),
                ("1 argument", lambda: OSError(value_path), "OSError: os error"),
                (
                    "a 2nd file name",
                    lambda: OSError(2, "No such file or directory", value_path, None, second_path),
                    not_found,
                ),
                ("a reason the raiser wrote", lambda: PermissionError(13, f"synth {value_path}"), denied),
                ("an errno that is no int", lambda: OSError("synth", value_path), "OSError: os error"),
                ("an ID in the class name", lambda: glued_error(2, "No such file or directory", value_path), not_found),
                ("an MRO that raises", lambda: mro_error(2, "No such file or directory", value_path), not_found),
            )
            for kind_index, (kind, make_error, kind_reason) in enumerate(error_kinds):
                error_kind[0] = make_error
                for case_index, (value_case, make_value, own_reason) in enumerate(value_cases):
                    value_stop = f"refused: unit payload value cannot be read ({kind_reason or own_reason})"
                    with self.subTest(payload_value=value_case, error=kind, layer="direct"):
                        with self.assertRaises(BenchError) as cm_value:
                            hash_unit_payload(make_value())
                        exc_v = cm_value.exception
                        self.assertEqual(str(exc_v), value_stop)
                        self.assertIsNone(exc_v.__cause__)
                        self.assertIsNone(exc_v.__context__)
                        tb_v = "".join(traceback.format_exception(type(exc_v), exc_v, exc_v.__traceback__))
                        for part in value_parts:
                            self.assertNotIn(part, tb_v)
                    with self.subTest(payload_value=value_case, error=kind, layer="runner"):
                        value_out = tdir / f"out_value_{kind_index}_{case_index}"
                        value_calls: list[str] = []
                        with self.assertRaises(BenchError) as cm_value_run:
                            make_runner(value_out).run(
                                [WorkUnit("u_value", make_value())],
                                lambda u, e, rd: (value_calls.append(u.unit_id), rd / "x.json")[1],
                            )
                        exc_vr = cm_value_run.exception
                        self.assertEqual(str(exc_vr), value_stop)
                        self.assertIsNone(exc_vr.__cause__)
                        self.assertIsNone(exc_vr.__context__)
                        self.assertEqual(value_calls, [])
                        self.assertFalse((value_out / "DONE").exists())
                        value_failed = (value_out / "FAILED").read_text(encoding="utf-8")
                        self.assertEqual(value_failed, f"step=preflight\nerror={value_stop}\n")
                        tb_vr = "".join(traceback.format_exception(type(exc_vr), exc_vr, exc_vr.__traceback__))
                        for part in value_parts:
                            self.assertNotIn(part, tb_vr)
            error_kind[0] = None

            # An error that is not an OS error passes through: a ValueError keeps its type and its text is the run's
            # stop, and a payload that nests past the recursion limit raises RecursionError. A payload whose keys,
            # field and repr raise nothing hashes to the digest of its canonical form.
            class _ReprFails:
                def __repr__(self) -> str:
                    raise ValueError("synth value error")

            with self.subTest(payload_value="repr raises ValueError", layer="direct"):
                with self.assertRaises(ValueError):
                    hash_unit_payload({"x": _ReprFails()})
            with self.subTest(payload_value="repr raises ValueError", layer="runner"):
                value_error_out = tdir / "out_value_value_error"
                with self.assertRaises(BenchError) as cm_value_error:
                    make_runner(value_error_out).run([WorkUnit("u_value", {"x": _ReprFails()})], lambda u, e, rd: None)
                self.assertEqual(str(cm_value_error.exception), "synth value error")
                value_error_failed = (value_error_out / "FAILED").read_text(encoding="utf-8")
                self.assertEqual(value_error_failed, "step=preflight\nerror=synth value error\n")
            deep_value: list = []
            for _ in range(sys.getrecursionlimit() + 1):
                deep_value = [deep_value]
            with self.subTest(payload_value="nests too deep", layer="direct"):
                with self.assertRaises(RecursionError):
                    hash_unit_payload(deep_value)

            @dataclass
            class _CleanField:
                value: int = 1

            class _CleanTag:
                def __repr__(self) -> str:
                    return "_CleanTag()"

            with self.subTest(payload_value="clean keys, field and repr"):
                self.assertEqual(
                    hash_unit_payload({3: _CleanTag(), "b": [_CleanField()]}),
                    sha256_bytes(canonical_json_bytes({"3": {"__repr__": "_CleanTag()"}, "b": [{"value": 1}]})),
                )

            # Helpers for rows 6 to 21: `runs` expects DONE and the given executor calls;
            # `stops` expects the given text, no DONE and 0 executor calls.
            link_calls: list[str] = []

            def exec_link(unit: WorkUnit, env: dict[str, str], rdir: Path) -> Path:
                link_calls.append(unit.unit_id)
                out_p = rdir / f"{unit.unit_id}.json"
                write_result_atomic(out_p, result_doc, known_genome_ids=known_ids)
                return out_p

            def runs(out_dir: Path, units: list[WorkUnit], executed: int, factory=make_runner) -> None:
                link_calls.clear()
                summary = factory(out_dir).run(units, exec_link)
                self.assertEqual(summary["units_executed"], executed)
                self.assertEqual(summary["units_skipped"], len(units) - executed)
                self.assertEqual(len(link_calls), executed)
                self.assertTrue((out_dir / "DONE").exists())

            def stops(out_dir: Path, units: list[WorkUnit], expected: str, factory=make_runner) -> None:
                link_calls.clear()
                with self.assertRaises(BenchError) as cm_stop:
                    factory(out_dir).run(units, exec_link)
                self.assertEqual(str(cm_stop.exception), expected)
                self.assertFalse((out_dir / "DONE").exists())
                self.assertEqual(link_calls, [])

            def change_one_byte(f: Path) -> None:
                st = f.stat()
                data = bytearray(f.read_bytes())
                data[0] ^= 0x01
                f.write_bytes(bytes(data))
                os.utime(f, ns=(st.st_atime_ns, st.st_mtime_ns))
                self.assertEqual(f.stat().st_size, st.st_size)

            # 6. A payload that is a working link to a file hashes the target's bytes (kills L1, L2).
            link_target = tdir / "link_target.bin"
            link_target.write_bytes(b"link-target-v01\n")
            file_link = tdir / "file_link.lnk"
            os.symlink(link_target, file_link)
            file_link_units = [WorkUnit("u_file_link", {"input_path": file_link})]
            runs(tdir / "out_file_link", file_link_units, 1)
            change_one_byte(link_target)
            stops(tdir / "out_file_link", file_link_units, expected_manifest_stop)

            # 7. A payload that is a link to a directory hashes the files behind it (kills L3).
            linked_dir = tdir / "linked_dir"
            (linked_dir / "sub").mkdir(parents=True)
            (linked_dir / "top.txt").write_bytes(b"linked-top-v01\n")
            (linked_dir / "sub" / "deep.txt").write_bytes(b"linked-deep-v01\n")
            dir_link = tdir / "dir_link.lnk"
            os.symlink(linked_dir, dir_link, target_is_directory=True)
            dir_link_units = [WorkUnit("u_dir_link", {"input_dir": dir_link})]
            runs(tdir / "out_dir_link", dir_link_units, 1)
            change_one_byte(linked_dir / "sub" / "deep.txt")
            stops(tdir / "out_dir_link", dir_link_units, expected_manifest_stop)

            # 8. A payload directory that holds a link to another directory hashes the files
            #    behind the link: a 1-byte change stops, putting the byte back skips, and a
            #    new file behind the link stops (kills L4).
            outer_dir = tdir / "outer_dir"
            outer_dir.mkdir()
            (outer_dir / "top.txt").write_bytes(b"outer-top-v01\n")
            behind_dir = tdir / "behind_dir"
            behind_dir.mkdir()
            behind_file = behind_dir / "behind.txt"
            behind_file.write_bytes(b"behind-v01\n")
            os.symlink(behind_dir, outer_dir / "inner_link", target_is_directory=True)
            outer_units = [WorkUnit("u_outer", {"input_dir": outer_dir})]
            outer_out = tdir / "out_outer"
            runs(outer_out, outer_units, 1)
            change_one_byte(behind_file)
            stops(outer_out, outer_units, expected_manifest_stop)
            change_one_byte(behind_file)
            runs(outer_out, outer_units, 0)
            (behind_dir / "added.txt").write_bytes(b"added-v01\n")
            stops(outer_out, outer_units, expected_manifest_stop)

            # 9. A payload directory that holds a file whose name is not UTF-8 hashes the
            #    name's bytes, and a 1-byte change to that file stops (kills L6). The row
            #    runs where the file system takes the name.
            raw_dir = tdir / "raw_name_dir"
            raw_dir.mkdir()
            raw_name = os.path.join(os.fsencode(raw_dir), b"raw-\xff-name.bin")
            try:
                with open(raw_name, "wb") as fh:
                    fh.write(b"raw-name-v01\n")
                raw_made = True
            except OSError:
                raw_made = False
            if raw_made:
                raw_units = [WorkUnit("u_raw", {"input_dir": raw_dir})]
                runs(tdir / "out_raw", raw_units, 1)
                change_one_byte(Path(os.fsdecode(raw_name)))
                stops(tdir / "out_raw", raw_units, expected_manifest_stop)

            # 10. A payload directory that holds a link back to itself, one whose nested
            #     directory holds a link back to its grandparent, one whose nested directory
            #     holds a relative link back to it, and one that holds a link to a directory
            #     outside it which links back to itself, stop with the ruled text and no part
            #     of the path. The walk's own stop holds no path either. The walk enters each
            #     directory by its real path, so a missed loop would list without end: past
            #     1,000 listings the row fails (kills L7, H08, H24).
            loop_dir = tdir / f"secret_loop_{target_gid}"
            loop_dir.mkdir()
            (loop_dir / "item.bin").write_bytes(b"loop-item-v01\n")
            os.symlink(loop_dir, loop_dir / "back_link", target_is_directory=True)
            nested_loop_dir = tdir / f"secret_nested_loop_{target_gid}"
            (nested_loop_dir / "loop_mid" / "loop_low").mkdir(parents=True)
            (nested_loop_dir / "loop_mid" / "loop_low" / "item.bin").write_bytes(b"loop-item-v02\n")
            os.symlink(
                nested_loop_dir / "loop_mid",
                nested_loop_dir / "loop_mid" / "loop_low" / "loop_back",
                target_is_directory=True,
            )
            rel_loop_dir = tdir / f"secret_rel_loop_{target_gid}"
            (rel_loop_dir / "rel_mid").mkdir(parents=True)
            (rel_loop_dir / "rel_mid" / "item.bin").write_bytes(b"loop-item-v03\n")
            os.symlink(
                os.path.join("..", "..", rel_loop_dir.name),
                rel_loop_dir / "rel_mid" / "rel_back",
                target_is_directory=True,
            )
            below_loop_dir = tdir / f"secret_below_loop_{target_gid}"
            below_loop_dir.mkdir()
            (below_loop_dir / "item.bin").write_bytes(b"loop-item-v04\n")
            outside_loop_dir = tdir / f"secret_outside_loop_{target_gid}"
            outside_loop_dir.mkdir()
            (outside_loop_dir / "item.bin").write_bytes(b"loop-item-v05\n")
            os.symlink(outside_loop_dir, below_loop_dir / "out_link", target_is_directory=True)
            os.symlink(outside_loop_dir, outside_loop_dir / "self_link", target_is_directory=True)
            listings: list[object] = []

            def bounded_scandir(path):
                listings.append(path)
                if len(listings) > 1000:
                    self.fail("the walk keeps listing a tree that loops")
                return _REAL_SCANDIR(path)

            for case_name, looping_dir, secret_parts in (
                ("link_loop", loop_dir, (str(loop_dir), f"secret_loop_{target_gid}", "back_link", target_gid)),
                (
                    "nested_link_loop",
                    nested_loop_dir,
                    (str(nested_loop_dir), f"secret_nested_loop_{target_gid}", "loop_mid", "loop_low", "loop_back",
                     target_gid),
                ),
                (
                    "relative_link_loop",
                    rel_loop_dir,
                    (str(rel_loop_dir), f"secret_rel_loop_{target_gid}", "rel_mid", "rel_back", target_gid),
                ),
                (
                    "loop_below_linked_dir",
                    below_loop_dir,
                    (str(below_loop_dir), f"secret_below_loop_{target_gid}", f"secret_outside_loop_{target_gid}",
                     "out_link", "self_link", target_gid),
                ),
            ):
                listings.clear()
                with mock.patch("scripts.bench.run_lambda.os.scandir", bounded_scandir):
                    with self.assertRaises(BenchError) as cm_loop:
                        hash_path_deterministic(looping_dir)
                    self.assertEqual(
                        str(cm_loop.exception),
                        "refused: path to hash holds a directory link that loops back into its own tree",
                    )
                    check_bad_path(case_name, looping_dir, secret_parts)

            # 2 links with the same text in 2 different directories make no loop, and that
            # payload hashes and runs (kills H08).
            same_text_dir = tdir / "same_text_dir"
            (same_text_dir / "same_sub" / "same_sub").mkdir(parents=True)
            (same_text_dir / "same_sub" / "same_sub" / "deep.bin").write_bytes(b"same-text-v01\n")
            os.symlink("same_sub", same_text_dir / "same_link", target_is_directory=True)
            os.symlink("same_sub", same_text_dir / "same_sub" / "same_link", target_is_directory=True)
            runs(tdir / "out_same_text", [WorkUnit("u_same_text", {"input_dir": same_text_dir})], 1)

            # 11. A payload directory that holds a subdirectory it cannot list (mode 000), or
            #     one it can list but not enter (mode 400), stops with the ruled text and no
            #     part of the path (kills L5). User 0 lists and enters every directory.
            if hasattr(os, "geteuid") and os.geteuid() != 0:
                for case_name, mode in (("unlistable_subdir", 0o000), ("unenterable_subdir", 0o400)):
                    locked_dir = tdir / f"secret_{case_name}_{target_gid}"
                    locked_sub = locked_dir / "locked_sub"
                    locked_sub.mkdir(parents=True)
                    (locked_dir / "open.bin").write_bytes(b"locked-open-v01\n")
                    (locked_sub / "inner.bin").write_bytes(b"locked-inner-v01\n")
                    os.chmod(locked_sub, mode)
                    try:
                        check_bad_path(
                            case_name,
                            locked_dir,
                            (str(locked_dir), f"secret_{case_name}_{target_gid}", "locked_sub", target_gid),
                        )
                    finally:
                        os.chmod(locked_sub, 0o700)

            # 12. A database directory that holds a link to another directory passes its pin,
            #     and a 1-byte change behind the link stops the next run with the database
            #     mismatch (kills L4 on the pin).
            db_dir = tdir / "db_dir"
            db_dir.mkdir()
            (db_dir / "db_top.bin").write_bytes(b"db-top-v01\n")
            db_behind = tdir / "db_behind"
            db_behind.mkdir()
            db_behind_file = db_behind / "db_behind.bin"
            db_behind_file.write_bytes(b"db-behind-v01\n")
            os.symlink(db_behind, db_dir / "db_link", target_is_directory=True)
            db_dir_sha = hash_path_deterministic(db_dir)

            def make_db_runner(out_dir: Path) -> LambdaRunner:
                return LambdaRunner(
                    adapter=adapter,
                    out_dir=out_dir,
                    split_scheme="lineage",
                    time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                    db_path=db_dir,
                    expected_db_sha256=db_dir_sha,
                    known_genome_ids=known_ids,
                    offline=True,
                )

            db_units = [WorkUnit("u_db", {"input_label": "db-row"})]
            runs(tdir / "out_db", db_units, 1, factory=make_db_runner)
            change_one_byte(db_behind_file)
            changed_db_sha = hash_path_deterministic(db_dir)
            self.assertNotEqual(changed_db_sha, db_dir_sha)
            stops(
                tdir / "out_db",
                db_units,
                f"{adapter.tool}: database SHA-256 mismatch "
                f"(got {changed_db_sha[:12]}, expected {db_dir_sha[:12]})",
                factory=make_db_runner,
            )

            # A database pin and an asset pin each stop with a text that names the pin and gives no part of the
            # path: a missing path, a named pipe, a directory that holds no file, and a subdirectory whose listing
            # gives an OS error, which the stop gives as its type and plain reason alone. A subdirectory it cannot
            # list for real (mode 000) stops the same way where the user is not user 0.
            pin_dir = tdir / f"secret_pin_{target_gid}"
            (pin_dir / "listed_sub").mkdir(parents=True)
            (pin_dir / "top.bin").write_bytes(b"pin-top-v01\n")
            (pin_dir / "listed_sub" / "inner.bin").write_bytes(b"pin-inner-v01\n")
            pin_empty = tdir / f"secret_pin_empty_{target_gid}"
            (pin_empty / "empty_sub").mkdir(parents=True)
            pin_missing = tdir / f"secret_pin_missing_{target_gid}" / "absent.bin"
            with self.assertRaises(BenchError) as cm_pin_direct:
                hash_path_deterministic(pin_missing)
            self.assertEqual(str(cm_pin_direct.exception), "path to hash does not exist")

            def refusing_scandir(path):
                if os.path.basename(os.fspath(path)) == "listed_sub":
                    raise PermissionError(13, "Permission denied", os.fspath(path))
                return _REAL_SCANDIR(path)

            pin_cases = [
                ("missing", pin_missing, "{} path does not exist", None),
                ("empty", pin_empty, "{} path holds no file", None),
                ("listing_error", pin_dir, "refused: {} path cannot be read (PermissionError: Permission denied)",
                 refusing_scandir),
            ]
            # A directory link back into the pin's own tree stops with the pin named, and a last name part of 300
            # bytes, too long for the file system, stops with the OS error's type and plain reason alone.
            pin_loop = tdir / f"secret_pin_loop_{target_gid}"
            (pin_loop / "loop_sub").mkdir(parents=True)
            (pin_loop / "top.bin").write_bytes(b"pin-loop-v01\n")
            os.symlink(pin_loop, pin_loop / "loop_sub" / "back_link", target_is_directory=True)
            long_pin = f"secret_pin_long_{target_gid}_"
            pin_long = tdir / (long_pin + "x" * (300 - len(long_pin)))
            self.assertEqual(len(os.fsencode(pin_long.name)), 300)
            pin_cases += [
                ("loop", pin_loop, "refused: {} path holds a directory link that loops back into its own tree", None),
                ("long_name", pin_long, "refused: {} path cannot be read (OSError: File name too long)", None),
            ]
            if hasattr(os, "mkfifo"):
                pin_fifo = tdir / f"secret_pin_fifo_{target_gid}"
                os.mkfifo(pin_fifo)
                pin_cases.append(("fifo", pin_fifo, "{} path is not a file or directory", None))
            if hasattr(os, "geteuid") and os.geteuid() != 0:
                pin_locked = tdir / f"secret_pin_locked_{target_gid}"
                (pin_locked / "locked_sub").mkdir(parents=True)
                (pin_locked / "open.bin").write_bytes(b"pin-open-v01\n")
                pin_cases.append(
                    ("locked", pin_locked, "refused: {} path cannot be read (PermissionError: Permission denied)", None)
                )
            for tool, role in (("tbprofiler", "database"), ("xgboost", "asset")):
                for case_name, pin_path, expected_text, scandir_patch in pin_cases:
                    with self.subTest(pin=role, case=case_name):
                        expected_pin_stop = expected_text.format(role)
                        pin_out = tdir / f"out_pin_{role}_{case_name}"
                        pin_runner = LambdaRunner(
                            adapter=load_adapter(tool),
                            out_dir=pin_out,
                            split_scheme="lineage",
                            time_provenance={"label": TIME_PROVENANCE_RETRO_SAME_DB},
                            db_path=pin_path,
                            expected_db_sha256=db_dir_sha,
                            known_genome_ids=known_ids,
                            offline=True,
                        )
                        patcher = (
                            mock.patch("scripts.bench.run_lambda.os.scandir", scandir_patch)
                            if scandir_patch is not None
                            else contextlib.nullcontext()
                        )
                        if case_name == "locked":
                            os.chmod(pin_path / "locked_sub", 0o000)
                        link_calls.clear()
                        try:
                            with patcher, self.assertRaises(BenchError) as cm_pin:
                                pin_runner.run([WorkUnit("u_pin", {"input_label": "pin-row"})], exec_link)
                        finally:
                            if case_name == "locked":
                                os.chmod(pin_path / "locked_sub", 0o700)
                        pin_failed = (pin_out / "FAILED").read_text(encoding="utf-8")
                        self.assertEqual(str(cm_pin.exception), expected_pin_stop)
                        self.assertEqual(pin_failed, f"step=preflight\nerror={expected_pin_stop}\n")
                        self.assertEqual(link_calls, [])
                        self.assertFalse((pin_out / "DONE").exists())
                        for part in (
                            str(tdir), os.path.basename(pin_path), target_gid, "listed_sub", "locked_sub", "loop_sub",
                            "back_link",
                        ):
                            self.assertNotIn(part, str(cm_pin.exception))
                            self.assertNotIn(part, pin_failed)

            # 13. A small directory's digest equals its formula, whatever order the directory
            #     lists its entries in. Files go in the order of their name parts, so "a/z.txt"
            #     comes before "a b.txt", which the bytes of the joined names would put first.
            #     A second path to the same directory is hashed again, and a broken link, a
            #     link to itself and a named pipe are skipped. A hidden file, a mixed-case
            #     name and, where the file system takes it, a name that is not UTF-8 enter
            #     with their exact name bytes, and "a/c/y.txt" keeps its directory names in
            #     order (kills H05, H10, H20, N14).
            order_dir = tdir / "order_dir"
            (order_dir / "a").mkdir(parents=True)
            (order_dir / "a" / "z.txt").write_bytes(b"order-z-v01\n")
            (order_dir / "a b.txt").write_bytes(b"order-ab-v01\n")
            (order_dir / "a" / "c").mkdir()
            (order_dir / "a" / "c" / "y.txt").write_bytes(b"order-acy-v01\n")
            (order_dir / ".hidden.txt").write_bytes(b"order-hidden-v01\n")
            (order_dir / "Mixed.TXT").write_bytes(b"order-mixed-v01\n")
            os.symlink("a", order_dir / "b_link", target_is_directory=True)
            os.symlink("absent.bin", order_dir / "broken.lnk")
            os.symlink("self.lnk", order_dir / "self.lnk")
            if hasattr(os, "mkfifo"):
                os.mkfifo(order_dir / "pipe.fifo")
            try:
                with open(os.path.join(os.fsencode(order_dir), b"raw-\xfe.bin"), "wb") as fh:
                    fh.write(b"order-raw-v01\n")
                raw_order_made = True
            except OSError:
                raw_order_made = False

            def formula_line(name: bytes, data: bytes) -> bytes:
                return name + b"\0" + hashlib.sha256(data).hexdigest().encode("ascii") + b"\n"

            order_lines = [
                formula_line(b".hidden.txt", b"order-hidden-v01\n"),
                formula_line(b"Mixed.TXT", b"order-mixed-v01\n"),
                formula_line(b"a/c/y.txt", b"order-acy-v01\n"),
                formula_line(b"a/z.txt", b"order-z-v01\n"),
                formula_line(b"a b.txt", b"order-ab-v01\n"),
                formula_line(b"b_link/c/y.txt", b"order-acy-v01\n"),
                formula_line(b"b_link/z.txt", b"order-z-v01\n"),
            ]
            if raw_order_made:
                order_lines.append(formula_line(b"raw-\xfe.bin", b"order-raw-v01\n"))
            expected_order_sha = hashlib.sha256(b"".join(order_lines)).hexdigest()

            for reverse in (False, True):
                with mock.patch(
                    "scripts.bench.run_lambda.os.scandir",
                    lambda path, reverse=reverse: _ScandirByName(path, reverse),
                ):
                    self.assertEqual(hash_path_deterministic(order_dir), expected_order_sha)

            # 14. A payload directory reached through 42 nested directory links, each link
            #     pointing to a directory that holds the next link: a 1-byte change behind
            #     link 41, and then behind link 42, stops the next run. Linux follows at most
            #     40 links in one path, so the walk lists each directory by its real path
            #     (kills L8).
            chain_dir = tdir / "chain_payload"
            chain_dir.mkdir()
            (chain_dir / "top.bin").write_bytes(b"chain-top-v01\n")
            hops = [tdir / "chain_hops" / f"hop_{k:02d}" for k in range(1, 43)]
            for holder, hop in zip([chain_dir] + hops, hops):
                hop.mkdir(parents=True)
                os.symlink(hop, holder / "next_link", target_is_directory=True)
            behind_files = [hops[40] / "behind.bin", hops[41] / "behind.bin"]
            for behind in behind_files:
                behind.write_bytes(b"chain-behind-v01\n")
            chain_units = [WorkUnit("u_chain", {"input_dir": chain_dir})]
            chain_out = tdir / "out_chain"
            runs(chain_out, chain_units, 1)
            for behind in behind_files:
                change_one_byte(behind)
                stops(chain_out, chain_units, expected_manifest_stop)
                change_one_byte(behind)
                runs(chain_out, chain_units, 0)

            # 15. A payload directory that holds a link to a file outside it hashes the
            #     target's bytes: other bytes of the same length, with the old modification
            #     time put back, stop the next run (kills H09, H22).
            flink_dir = tdir / "file_link_dir"
            flink_dir.mkdir()
            (flink_dir / "own.bin").write_bytes(b"file-link-own-v01\n")
            flink_target = tdir / "file_link_outside.bin"
            flink_target.write_bytes(b"file-link-target-v01\n")
            os.symlink(flink_target, flink_dir / "outside.lnk")
            flink_units = [WorkUnit("u_flink_dir", {"input_dir": flink_dir})]
            runs(tdir / "out_flink_dir", flink_units, 1)
            change_one_byte(flink_target)
            stops(tdir / "out_flink_dir", flink_units, expected_manifest_stop)

            # 16. A payload reached through a short link to the directory that holds it,
            #     where the real path of the payload's deepest directory passes 4,095 bytes:
            #     the walk lists a plain directory by the path it came through, so the payload
            #     runs, and a 1-byte change deep in that tree stops the next run. The tree is
            #     made 1 directory at a time, so no single call passes 4,095 bytes (kills L9).
            long_names = [f"long_{i:02d}_" + "x" * 192 for i in range(11)]
            here = os.getcwd()
            os.chdir(tdir)
            try:
                for name in ["long_holder", *long_names, "long_payload", *long_names]:
                    os.mkdir(name)
                    os.chdir(name)
                with open("leaf.bin", "wb") as fh:
                    fh.write(b"long-leaf-v01\n")
            finally:
                os.chdir(here)
            long_real = os.path.join(os.path.realpath(tdir), "long_holder", *long_names, "long_payload", *long_names)
            self.assertGreater(len(os.fsencode(long_real)), 4095)
            long_link = tdir / "long_link"
            os.symlink(tdir.joinpath("long_holder", *long_names), long_link, target_is_directory=True)
            long_units = [WorkUnit("u_long", {"input_dir": long_link / "long_payload"})]
            runs(tdir / "out_long", long_units, 1)
            change_one_byte(long_link.joinpath("long_payload", *long_names, "leaf.bin"))
            stops(tdir / "out_long", long_units, expected_manifest_stop)
            # The same tree given by the relative path "long_payload" from the directory that
            # holds it: the deepest file's relative path stays under 4,096 bytes while its
            # absolute path passes 4,095, so the payload runs, and a 1-byte change stops the
            # next run (kills N16).
            os.chdir(long_link)
            try:
                rel_leaf = os.path.join("long_payload", *long_names, "leaf.bin")
                self.assertLess(len(os.fsencode(rel_leaf)), 4096)
                self.assertGreater(len(os.fsencode(os.path.join(os.getcwd(), rel_leaf))), 4095)
                rel_units = [WorkUnit("u_long_rel", {"input_dir": Path("long_payload")})]
                runs(tdir / "out_long_rel", rel_units, 1)
                change_one_byte(Path(rel_leaf))
                stops(tdir / "out_long_rel", rel_units, expected_manifest_stop)
            finally:
                os.chdir(here)

            # 17. A payload directory that holds 1 link whose own chain is 41 links to a file:
            #     a 1-byte change in the file stops the next run.
            # 18. The same for a chain of 41 links to a directory that holds a file. Linux
            #     follows at most 40 links in one path, so the system cannot open the link,
            #     and the walk resolves a link entry before it checks what the entry is
            #     (kills L10, L11).
            for kind in ("file", "dir"):
                own_dir = tdir / f"own_chain_{kind}"
                own_dir.mkdir()
                (own_dir / "own.bin").write_bytes(b"own-chain-own-v01\n")
                chain_end = tdir / f"own_chain_end_{kind}"
                behind = chain_end
                if kind == "dir":
                    chain_end.mkdir()
                    behind = chain_end / "behind.bin"
                behind.write_bytes(b"own-chain-behind-v01\n")
                chain_links = [tdir / f"own_chain_links_{kind}" / f"link_{k:02d}" for k in range(1, 41)]
                chain_links[0].parent.mkdir()
                for chain_link, pointee in zip(chain_links, [chain_end] + chain_links):
                    os.symlink(pointee, chain_link, target_is_directory=(kind == "dir"))
                os.symlink(chain_links[-1], own_dir / "chain.lnk", target_is_directory=(kind == "dir"))
                self.assertFalse(os.path.exists(own_dir / "chain.lnk"))
                own_units = [WorkUnit(f"u_own_chain_{kind}", {"input_dir": own_dir})]
                runs(tdir / f"out_own_chain_{kind}", own_units, 1)
                change_one_byte(behind)
                stops(tdir / f"out_own_chain_{kind}", own_units, expected_manifest_stop)

            # 19. A payload directory that holds a link to row 16's deepest file, whose real path
            #     passes 4,095 bytes. The link's text goes through row 16's short link and stays
            #     under 4,096 bytes, so the link opens: the walk reads the file through the link,
            #     the payload runs, and a 1-byte change in the file stops the next run (kills L12).
            far_dir = tdir / "far_file_dir"
            far_dir.mkdir()
            (far_dir / "own.bin").write_bytes(b"far-file-own-v01\n")
            far_text = str(long_link.joinpath("long_payload", *long_names, "leaf.bin"))
            self.assertLess(len(os.fsencode(far_text)), 4096)
            os.symlink(far_text, far_dir / "far.lnk")
            far_units = [WorkUnit("u_far_file", {"input_dir": far_dir})]
            runs(tdir / "out_far_file", far_units, 1)
            change_one_byte(Path(far_text))
            stops(tdir / "out_far_file", far_units, expected_manifest_stop)

            # 20. A payload directory that holds 1 link whose own chain is 1,000 links: the walk
            #     stops with its own text and empty __context__/__cause__, and the payload stops
            #     with the ruled text and no part of the path. The walk follows at most
            #     LINK_CHAIN_CAP links to resolve 1 link entry, so the chain passes the cap.
            deep_dir = tdir / f"secret_deep_chain_{target_gid}"
            deep_dir.mkdir()
            (deep_dir / "own.bin").write_bytes(b"deep-chain-own-v01\n")
            deep_links = tdir / "deep_chain_links"
            deep_links.mkdir()
            (deep_links / "end.bin").write_bytes(b"deep-chain-end-v01\n")
            pointee = "end.bin"
            for k in range(999):
                os.symlink(pointee, deep_links / f"link_{k:03d}")
                pointee = f"link_{k:03d}"
            os.symlink(deep_links / pointee, deep_dir / "deep.lnk")
            with self.assertRaises(BenchError) as cm_deep:
                hash_path_deterministic(deep_dir)
            self.assertEqual(str(cm_deep.exception), "refused: path to hash holds a link chain that is too long")
            self.assertIsNone(cm_deep.exception.__cause__)
            self.assertIsNone(cm_deep.exception.__context__)
            check_bad_path(
                "deep_link_chain",
                deep_dir,
                (str(deep_dir), f"secret_deep_chain_{target_gid}", "deep.lnk", target_gid),
            )
            # The cap itself: link_<k> above is a chain of k + 1 links, so a link to link_<cap - 2> makes a chain of
            # exactly LINK_CHAIN_CAP links, which hashes and runs, and 1 more link stops. Each holds alone and with
            # the call stack already deep, where Python 3.12's own resolver nests 1 call per link.
            self.assertGreater(LINK_CHAIN_CAP, 41)
            self.assertLess(LINK_CHAIN_CAP, 999)
            cap_dir = tdir / "cap_chain"
            cap_dir.mkdir()
            os.symlink(deep_links / f"link_{LINK_CHAIN_CAP - 2:03d}", cap_dir / "cap.lnk")
            over_dir = tdir / f"secret_over_cap_{target_gid}"
            over_dir.mkdir()
            os.symlink(deep_links / f"link_{LINK_CHAIN_CAP - 1:03d}", over_dir / "over.lnk")
            cap_sha = hashlib.sha256(formula_line(b"cap.lnk", b"deep-chain-end-v01\n")).hexdigest()

            def at_depth(frames, fn):
                return fn() if frames <= 0 else at_depth(frames - 1, fn)

            stack_depth = 0
            frame = sys._getframe()
            while frame is not None:
                stack_depth += 1
                frame = frame.f_back
            # 60 frames are left: the walk needs far fewer, and a resolver that nests 1 call per link needs more.
            deep_frames = sys.getrecursionlimit() - stack_depth - 60
            for depth in (0, deep_frames):
                with self.subTest(link_chain_cap="cap", depth=depth):
                    self.assertEqual(at_depth(depth, lambda: hash_path_deterministic(cap_dir)), cap_sha)
                with self.subTest(link_chain_cap="cap + 1", depth=depth):
                    over_stop: BenchError | None = None
                    try:
                        at_depth(depth, lambda: hash_path_deterministic(over_dir))
                    except BenchError as exc:
                        over_stop = exc
                    self.assertIsNotNone(over_stop)
                    self.assertEqual(str(over_stop), "refused: path to hash holds a link chain that is too long")
            # The cap by its number, not by LINK_CHAIN_CAP: a link to link_098 makes a chain of 100 links, which hashes,
            # and a link to link_099 makes 101, which stops with a text that names the caller's role.
            literal_100 = tdir / "literal_chain_100"
            literal_100.mkdir()
            os.symlink(deep_links / "link_098", literal_100 / "chain.lnk")
            literal_101 = tdir / "literal_chain_101"
            literal_101.mkdir()
            os.symlink(deep_links / "link_099", literal_101 / "chain.lnk")
            with self.subTest(link_chain_links=100):
                self.assertEqual(
                    hash_path_deterministic(literal_100),
                    hashlib.sha256(formula_line(b"chain.lnk", b"deep-chain-end-v01\n")).hexdigest(),
                )
            with self.subTest(link_chain_links=101):
                with self.assertRaises(BenchError) as cm_literal:
                    hash_path_deterministic(literal_101, "asset path")
                self.assertEqual(str(cm_literal.exception), "refused: asset path holds a link chain that is too long")
            runs(tdir / "out_cap_chain", [WorkUnit("u_cap_chain", {"input_dir": cap_dir})], 1)
            check_bad_path(
                "over_cap_link_chain",
                over_dir,
                (str(over_dir), f"secret_over_cap_{target_gid}", "over.lnk", target_gid),
            )
            # A link whose text passes 150 times through 1 directory link resolves, since a link the walk has
            # already resolved counts once, as Python 3.12 counts it. 2 links that point at each other lead nowhere,
            # so the walk skips them as it skips a broken link.
            hub_dir = tdir / "repeat_hub"
            hub_dir.mkdir()
            (hub_dir / "end.bin").write_bytes(b"repeat-end-v01\n")
            os.symlink(".", hub_dir / "again")
            repeat_dir = tdir / "repeat_link_dir"
            repeat_dir.mkdir()
            os.symlink(str(hub_dir) + "/again" * 150 + "/end.bin", repeat_dir / "repeat.lnk")
            os.symlink("cycle_b.lnk", repeat_dir / "cycle_a.lnk")
            os.symlink("cycle_a.lnk", repeat_dir / "cycle_b.lnk")
            with self.subTest(link_chain_cap="1 link passed 150 times, beside 2 links in a loop"):
                self.assertEqual(
                    hash_path_deterministic(repeat_dir),
                    hashlib.sha256(formula_line(b"repeat.lnk", b"repeat-end-v01\n")).hexdigest(),
                )

            # 21. A directory given by a relative path, whose plain subdirectory holds a link to
            #     itself: the walk keeps a plain directory's real path on its branch, so the loop
            #     stop comes at the link, before the subdirectory's second listing (kills N05).
            plain_loop = tdir / "plain_loop_root"
            (plain_loop / "plain_sub").mkdir(parents=True)
            os.symlink(plain_loop / "plain_sub", plain_loop / "plain_sub" / "self_link", target_is_directory=True)
            listings.clear()
            os.chdir(tdir)
            try:
                with mock.patch("scripts.bench.run_lambda.os.scandir", bounded_scandir):
                    with self.assertRaises(BenchError) as cm_plain_loop:
                        hash_path_deterministic(Path("plain_loop_root"))
            finally:
                os.chdir(here)
            self.assertEqual(
                str(cm_plain_loop.exception),
                "refused: path to hash holds a directory link that loops back into its own tree",
            )
            self.assertEqual(len(listings), 2)
            # The same walk, given the relative path "d" from climb/a/b, where d holds a directory link that climbs
            # past the working directory as ../../../top: the link reaches climb/top, as it does for the absolute
            # path, and not the other top inside the working directory.
            climb = tdir / "climb"
            (climb / "a" / "b" / "d").mkdir(parents=True)
            (climb / "top").mkdir()
            (climb / "top" / "f.bin").write_bytes(b"climb-target-v01\n")
            (climb / "a" / "b" / "top").mkdir()
            (climb / "a" / "b" / "top" / "f.bin").write_bytes(b"climb-other-v01\n")
            os.symlink("../../../top", climb / "a" / "b" / "d" / "lnk", target_is_directory=True)
            with self.subTest(walk="relative path, link climbs past the working directory"):
                absolute_sha = hash_path_deterministic(climb / "a" / "b" / "d")
                self.assertEqual(
                    absolute_sha, hashlib.sha256(formula_line(b"lnk/f.bin", b"climb-target-v01\n")).hexdigest()
                )
                os.chdir(climb / "a" / "b")
                try:
                    relative_sha = hash_path_deterministic("d")
                finally:
                    os.chdir(here)
                self.assertEqual(relative_sha, absolute_sha)

            # 22. A payload given as a PurePosixPath, or as an object whose __fspath__ gives bytes,
            #     runs, and a 1-byte change in its file stops the next run.
            for like_name, make_like in (
                ("pure", PurePosixPath),
                ("fspath_bytes", lambda p: _FsPath(os.fsencode(p))),
            ):
                like_file = tdir / f"path_like_{like_name}.bin"
                like_file.write_bytes(b"path-like-v01\n")
                like_units = [WorkUnit(f"u_like_{like_name}", {"input_path": make_like(like_file)})]
                runs(tdir / f"out_like_{like_name}", like_units, 1)
                change_one_byte(like_file)
                stops(tdir / f"out_like_{like_name}", like_units, expected_manifest_stop)


if __name__ == "__main__":
    unittest.main()
