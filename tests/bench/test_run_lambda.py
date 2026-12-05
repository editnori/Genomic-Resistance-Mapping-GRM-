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

import contextlib
import csv
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from scripts.bench.pretrained import ProjectedEndpoint
from scripts.bench.protocol import (
    BenchError,
    SELECTION_ROLE_EVAL_ONLY,
    TIER_SUPPORTED_PRIMARY,
    TIME_PROVENANCE_RETRO_MODERN_DB,
    TIME_PROVENANCE_RETRO_SAME_DB,
    load_adapter,
    sha256_file,
)
from scripts.bench.run_lambda import (
    LambdaRunner,
    WorkUnit,
    _append_timing_row,
    _canonical_payload_repr,
    _write_atomic,
    build_offline_env,
    hash_path_deterministic,
    hash_unit_payload,
    load_known_ids_file,
    main as lambda_main,
    scrub_genome_ids,
)
from scripts.bench.score import score_pretrained_cohort, write_result_atomic
from scripts.bench.vocab import REPO_ROOT
from tests.bench.common import (
    runtime_dot_id,
    synthetic_determinants,
    synthetic_genome_ids,
)


def _clean_result_doc(adapter, known_ids: set[str]):
    gids = sorted(known_ids)
    n = len(gids)
    truth = tuple(i < n // 2 for i in range(n))
    calls = tuple("R" if y else "S" for y in truth)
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
        """Kills planted faults L02 (DB hash independent of rglob walk order)
        and L03 (DB hash includes relative filenames, not just bytes)."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_a = tdir / "db_a"
            db_a.mkdir()
            (db_a / "a_file.tsv").write_text("col1\tcol2\n1\t2\n", encoding="utf-8")
            (db_a / "b_file.tsv").write_text("col1\tcol2\n3\t4\n", encoding="utf-8")

            # L02: reversed Path.rglob order MUST yield identical SHA-256
            orig_rglob = Path.rglob
            with mock.patch.object(Path, "rglob", lambda self, pat: iter(sorted(orig_rglob(self, pat)))):
                h_fwd = hash_path_deterministic(db_a)
            with mock.patch.object(Path, "rglob", lambda self, pat: iter(sorted(orig_rglob(self, pat), reverse=True))):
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
        known_genome_ids."""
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

    def test_ruling182_rejects_tampered_outside_outdir_resume_mark(self):
        """Ruling 182: tampered checkpoint mark pointing outside out_dir or via symlink is rejected on resume.
        Kills planted fault R182-OUTSIDE-OUTDIR-RESUME."""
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
            with self.assertRaisesRegex(BenchError, "symlink"):
                runner.run(units, exec_unit)
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())

    def test_ruling182_valid_resume_skips_and_done_matches_disk_files(self):
        """Ruling 182: untouched valid results (single and multi-file) skip cleanly on resume,
        and pre-DONE verification refuses missing/changed/outside paths instead of silently dropping them."""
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

            # Pre-DONE check never silently drops a missing or outside path in result_paths_to_verify
            with self.assertRaisesRegex(BenchError, "missing or not a regular file"):
                runner.run(
                    units,
                    exec_multi,
                    result_paths_to_verify=[out_dir / "results" / "nonexistent.result.json"],
                )
            self.assertFalse((out_dir / "DONE").exists())
            self.assertTrue((out_dir / "FAILED").is_file())

            outside_file = tdir / "outside_extra.result.json"
            write_result_atomic(outside_file, result_doc, known_genome_ids=known_ids)
            with self.assertRaisesRegex(BenchError, "outside output directory"):
                runner.run(units, exec_multi, result_paths_to_verify=[outside_file])
            self.assertFalse((out_dir / "DONE").exists())

            # Pre-DONE check refuses if a finished unit's result is deleted or changed before DONE is written
            for sabotage_kind, err_re in (
                ("delete", "missing or not a regular file"),
                ("mutate", "SHA-256 differs"),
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


if __name__ == "__main__":
    unittest.main()
