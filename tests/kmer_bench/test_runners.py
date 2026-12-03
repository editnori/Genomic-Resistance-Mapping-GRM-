"""Unit, planted-fault, stub real-mode, and end-to-end tests for runners.py and cli.py."""

import contextlib
import dataclasses
import errno
import gzip
import io
import json
import os
import pathlib
import struct
import sys
import tempfile
import time
import unittest
from unittest import mock
import zlib

from tests.kmer_bench import common

parity = common.load_module("parity")
synthetic = common.load_module("synthetic")
runners = common.load_module("runners")
cli = common.load_module("cli")


def _write_exec_script(path: pathlib.Path, body: str) -> pathlib.Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"#!{sys.executable}\n{body}", encoding="utf-8")
    os.chmod(path, 0o755)
    return path


def _chmod_0500_is_enforced(root: pathlib.Path) -> bool:
    """Returns True when chmod 0o500 blocks unlink inside root (False under root CAP_DAC_OVERRIDE)."""
    probe_dir = root / "_chmod_0500_probe"
    probe_dir.mkdir(parents=True, exist_ok=True)
    probe_file = probe_dir / "probe.txt"
    probe_file.write_bytes(b"probe\n")
    os.chmod(probe_dir, 0o500)
    try:
        try:
            probe_file.unlink()
        except PermissionError:
            return True
        return False
    finally:
        if probe_dir.exists():
            os.chmod(probe_dir, 0o700)
        if probe_file.exists():
            probe_file.unlink()
        if probe_dir.exists():
            probe_dir.rmdir()


def _write_grm_matrix_dir(matrix_dir: pathlib.Path, ref_mat, genome_names) -> None:
    matrix_dir.mkdir(parents=True, exist_ok=True)
    space = parity.KmerSpace(ref_mat.k)
    n_genomes = len(genome_names)
    words = (n_genomes + 63) // 64
    pat_to_id = {mask: idx for idx, mask in enumerate(ref_mat.pattern_masks)}
    by_pat = [[] for _ in ref_mat.pattern_masks]
    for km, mask in ref_mat.kmer_to_mask.items():
        by_pat[pat_to_id[mask]].append(space.mix(km))
    for lst in by_pat:
        lst.sort()
    pat_b = bytearray()
    sup_b = bytearray()
    off_b = bytearray()
    km_b = bytearray()
    off = 0
    for pid, mask in enumerate(ref_mat.pattern_masks):
        for wi in range(words):
            pat_b.extend(struct.pack("<Q", (mask >> (64 * wi)) & parity.MASK64))
        sup_b.extend(struct.pack("<I", mask.bit_count()))
        off_b.extend(struct.pack("<Q", off))
        for mv in by_pat[pid]:
            km_b.extend(struct.pack("<Q", mv))
        off += len(by_pat[pid])
    off_b.extend(struct.pack("<Q", off))
    (matrix_dir / "patterns.bin").write_bytes(pat_b)
    (matrix_dir / "support.bin").write_bytes(sup_b)
    (matrix_dir / "kmer_offsets.bin").write_bytes(off_b)
    (matrix_dir / "kmers.bin").write_bytes(km_b)
    (matrix_dir / "matrix.json").write_text(
        json.dumps({
            "k": ref_mat.k,
            "genomes": list(genome_names),
            "min_support": ref_mat.min_support,
            "n_patterns": ref_mat.n_patterns,
            "kmers_distinct": ref_mat.kmers_distinct,
            "kmers_kept": ref_mat.kmers_kept,
            "kmers_rare": ref_mat.kmers_rare,
            "kmers_core": ref_mat.kmers_core,
            "kset_digests": [],
        }),
        encoding="utf-8",
    )


def _write_grm_unitig_build_dir(build_dir: pathlib.Path, sets, genome_names, k: int = 31) -> None:
    build_dir.mkdir(parents=True, exist_ok=True)
    space = parity.KmerSpace(k)
    union_k = set().union(*sets) if sets else set()
    ordered_u = sorted(parity.compact_unitigs(union_k, k=k), key=lambda u: min(space.mix(km) for km in u))
    kmer_to_uid = {}
    u_sizes = []
    for uid, u in enumerate(ordered_u):
        u_sizes.append(len(u))
        for km in u:
            kmer_to_uid[km] = uid
    held_sets = []
    tsv_lines = ["genome\tunitigs_held\tunitigs_in_part\tkmers_without_unitig"]
    total_held = 0
    total_part = 0
    for gname, gs in zip(genome_names, sets):
        counts = {}
        for km in gs:
            uid = kmer_to_uid[km]
            counts[uid] = counts.get(uid, 0) + 1
        held = {uid for uid, c in counts.items() if c == u_sizes[uid]}
        in_part = sum(1 for uid, c in counts.items() if c != u_sizes[uid])
        held_sets.append(held)
        total_held += len(held)
        total_part += in_part
        tsv_lines.append(f"{gname}\t{len(held)}\t{in_part}\t0")
    u_mat = parity.build_reference_matrix(held_sets, k=16, min_support=2)
    _write_grm_matrix_dir(build_dir / "matrix", u_mat, genome_names)
    (build_dir / "genomes.tsv").write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")
    (build_dir / "build.json").write_text(
        json.dumps({
            "kind": "unitigs",
            "graph_kmers": len(union_k),
            "unitigs": len(ordered_u),
            "pairs_held": total_held,
            "pairs_in_part": total_part,
            "kmers_without_unitig": 0,
        }),
        encoding="utf-8",
    )


class RunnersAndCliTests(common.GuardedTestCase):
    def _make_cohort(self, root: pathlib.Path, **overrides):
        params = dict(
            seed=17,
            n_genomes=4,
            k=21,
            min_support=2,
            core_len=900,
            n_core_contigs=2,
            n_accessory_genes=3,
            accessory_len=240,
            snp_rate=0.008,
            n_plasmids=1,
            plasmid_len=320,
            plasmid_copy_numbers=(5,),
            read_coverage=12.0,
            read_length=75,
            insert_size=130,
            error_rate=0.005,
        )
        params.update(overrides)
        return synthetic.generate_cohort(root, synthetic.CohortSpec(**params))

    def test_parse_gnu_time_v_mmss_past_one_minute_and_hhmmss_and_fields(self):
        # Covers <1 min, >1 min m:ss (catches F30), and h:mm:ss (F31).
        sample_mmss = """\
\tCommand being timed: "grm count --species synthetic_sp"
\tUser time (seconds): 512.34
\tSystem time (seconds): 14.56
\tPercent of CPU this job got: 1075%
\tElapsed (wall clock) time (h:mm:ss or m:ss): 2:05.50
\tMinor (reclaiming a frame) page faults: 123456
\tMajor (requiring I/O) page faults: 7
\tMaximum resident set size (kbytes): 2930764
\tFile system inputs: 8192
\tFile system outputs: 16384
\tExit status: 0
"""
        tm = runners.parse_gnu_time_v(sample_mmss)
        self.assertAlmostEqual(tm.wall_seconds, 125.50, places=6)
        self.assertAlmostEqual(tm.user_seconds, 512.34, places=6)
        self.assertAlmostEqual(tm.sys_seconds, 14.56, places=6)
        self.assertEqual(tm.max_rss_kb, 2_930_764)
        self.assertAlmostEqual(tm.cpu_percent, 1075.0, places=6)
        self.assertEqual(tm.minor_page_faults, 123456)
        self.assertEqual(tm.major_page_faults, 7)
        self.assertEqual(tm.fs_inputs, 8192)
        self.assertEqual(tm.fs_outputs, 16384)
        self.assertEqual(tm.exit_status, 0)

        sample_hhmmss = """\
\tUser time (seconds): 9001.50
\tSystem time (seconds): 120.25
\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03
\tMaximum resident set size (kbytes): 12582912
\tExit status: 137
"""
        tm2 = runners.parse_gnu_time_v(sample_hhmmss)
        self.assertAlmostEqual(tm2.wall_seconds, 3723.0, places=6)
        self.assertEqual(tm2.max_rss_kb, 12_582_912)
        self.assertEqual(tm2.exit_status, 137)

    def test_parse_gnu_time_v_rejects_missing_required_fields(self):
        with self.assertRaisesRegex(ValueError, "missing required fields"):
            runners.parse_gnu_time_v("User time (seconds): 1.0\nExit status: 0\n")
        with self.assertRaisesRegex(ValueError, "unrecognized elapsed"):
            runners.parse_gnu_time_v(
                "User time (seconds): 1.0\nSystem time (seconds): 0.1\n"
                "Elapsed (wall clock) time (h:mm:ss or m:ss): 99\n"
                "Maximum resident set size (kbytes): 1024\n"
            )

    def test_compute_disk_metrics_and_bytes_per_kmer(self):
        dm = runners.compute_disk_metrics(
            peak_temp_bytes=16_000_000,
            final_artifact_bytes=6_000_000,
            kmers_counted=1_000_000,
        )
        self.assertAlmostEqual(dm.bytes_per_kmer, 6.0, places=6)
        self.assertEqual(dm.peak_total_bytes, 22_000_000)
        dm_zero = runners.compute_disk_metrics(0, 128, 0)
        self.assertIsNone(dm_zero.bytes_per_kmer)
        with self.assertRaises(ValueError):
            runners.compute_disk_metrics(-1, 0, 10)

    def test_disk_sampler_tracks_temp_and_artifact_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            tdir = root / "tmp"
            adir = root / "art"
            tdir.mkdir()
            adir.mkdir()
            sampler = runners.DiskSampler([tdir], [adir], poll_seconds=0.01)
            sampler.sample_once()
            self.assertEqual(sampler.peak_temp_bytes, 0)
            (tdir / "spill.bin").write_bytes(b"x" * 4096)
            (adir / "out.kset").write_bytes(b"y" * 1024)
            sampler.sample_once()
            self.assertEqual(sampler.peak_temp_bytes, 4096)
            self.assertEqual(sampler.peak_total_bytes, 5120)
            (tdir / "spill.bin").unlink()
            sampler.sample_once()
            self.assertEqual(sampler.peak_temp_bytes, 4096)
            self.assertEqual(runners.directory_bytes([adir]), 1024)

    def test_command_plans_cover_all_nine_tools_flags_and_comparability(self):
        # Covers all 9 tools, T5 floor=2 (F34), grm T1 --k (F35), FastK -t2 (F36),
        # Jellyfish -C (F37), shared grm_data (C2), and grm T2/T5 not_comparable (C12).
        expected_tools = {
            "grm", "fastk", "kmc3", "jellyfish", "ntcard",
            "kmtricks", "ggcat", "cuttlefish2", "bcalm2",
        }
        self.assertEqual(set(runners.TOOL_REGISTRY.keys()), expected_tools)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            rdir = root / "run"
            count = 0
            for tool, meta in runners.TOOL_REGISTRY.items():
                for wl in meta["workloads"]:
                    plan = runners.build_command_plan(tool, wl, cdir, rdir, k=21, threads=4, mem_gb=8)
                    self.assertEqual(plan.tool, tool)
                    self.assertEqual(plan.workload, wl)
                    self.assertGreaterEqual(len(plan.steps), 1)
                    self.assertTrue(all(isinstance(arg, str) and arg for step in plan.steps for arg in step))
                    want_min = 1 if (wl in ("T1", "T3", "T4") or tool in ("grm", "jellyfish", "ntcard")) else 2
                    self.assertEqual(plan.min_abundance, want_min, (tool, wl))
                    count += 1
            self.assertEqual(count, 20)

            # F35: grm T1 passes requested --k (21 and 31).
            grm_t1_21 = runners.build_command_plan("grm", "T1", cdir, rdir, k=21)
            grm_t1_31 = runners.build_command_plan("grm", "T1", cdir, rdir, k=31)
            self.assertEqual(grm_t1_21.steps[0][grm_t1_21.steps[0].index("--k") + 1], "21")
            self.assertEqual(grm_t1_31.steps[0][grm_t1_31.steps[0].index("--k") + 1], "31")
            self.assertEqual(grm_t1_31.output_scope, "cohort")

            # Finding 2 & 11: grm T3 times count + matrix in isolated grm_data; grm T4 is
            # not_comparable (no unitig FASTA sequence), executable only at k=31 with count+matrix+build.
            grm_t3 = runners.build_command_plan("grm", "T3", cdir, rdir, k=31)
            grm_t4_31 = runners.build_command_plan("grm", "T4", cdir, rdir, k=31)
            grm_t4_21 = runners.build_command_plan("grm", "T4", cdir, rdir, k=21)
            self.assertNotEqual(grm_t1_31.grm_data_dir, grm_t3.grm_data_dir)
            self.assertTrue(grm_t3.comparable)
            self.assertEqual(len(grm_t3.steps), 2)
            self.assertIn("count", grm_t3.steps[0])
            self.assertIn("matrix", grm_t3.steps[1])
            self.assertFalse(grm_t4_31.comparable)
            self.assertTrue(grm_t4_31.executable)
            self.assertEqual(len(grm_t4_31.steps), 3)
            self.assertIn("unitig FASTA", grm_t4_31.not_comparable_reason or "")
            self.assertFalse(grm_t4_21.comparable)
            self.assertFalse(grm_t4_21.executable)
            self.assertIn("k = 31", grm_t4_21.not_comparable_reason or "")

            # C12 + Ruling 131: grm T2 and T5 are marked not_comparable and record min_abundance == 1.
            grm_t2 = runners.build_command_plan("grm", "T2", cdir, rdir, k=31)
            grm_t5 = runners.build_command_plan("grm", "T5", cdir, rdir, k=31)
            self.assertFalse(grm_t2.comparable)
            self.assertFalse(grm_t5.comparable)
            self.assertFalse(grm_t2.executable)
            self.assertFalse(grm_t5.executable)
            self.assertEqual(grm_t2.min_abundance, 1)
            self.assertEqual(grm_t5.min_abundance, 1)
            self.assertIn("min_abundance=1", grm_t2.not_comparable_reason or "")

            # F36: FastK floor is -t1 for T1 and -t2 for T2.
            fk1 = runners.build_command_plan("fastk", "T1", cdir, rdir, k=21)
            fk2 = runners.build_command_plan("fastk", "T2", cdir, rdir, k=21)
            self.assertIn("-t1", fk1.steps[0])
            self.assertIn("-t2", fk2.steps[0])

            # F37: Jellyfish uses -C (canonical) in both T1 and T2.
            jf1 = runners.build_command_plan("jellyfish", "T1", cdir, rdir, k=21)
            jf2 = runners.build_command_plan("jellyfish", "T2", cdir, rdir, k=21)
            self.assertIn("-C", jf1.steps[0])
            self.assertIn("-C", jf2.steps[0])

            # F34 & Finding 19: T5 floor is 2 in kmtricks/ggcat, and kmtricks T3 uses assemblies.kmtricks.fof.
            kt3 = runners.build_command_plan("kmtricks", "T3", cdir, rdir, k=21)
            kt5 = runners.build_command_plan("kmtricks", "T5", cdir, rdir, k=21)
            gg5 = runners.build_command_plan("ggcat", "T5", cdir, rdir, k=21)
            self.assertTrue(kt3.steps[0][kt3.steps[0].index("--file") + 1].endswith("assemblies.kmtricks.fof"))
            self.assertTrue(kt5.steps[0][kt5.steps[0].index("--file") + 1].endswith("reads.kmtricks.fof"))
            self.assertEqual(kt5.steps[0][kt5.steps[0].index("--hard-min") + 1], "2")
            self.assertEqual(gg5.steps[0][gg5.steps[0].index("-s") + 1], "2")

            # GRM T3 variants emit distinct flags (count + matrix for stock/column-blocks; single step for disk-sparse).
            p_cb = runners.build_command_plan("grm", "T3", cdir, rdir, variant="column-blocks-64")
            p_ds = runners.build_command_plan("grm", "T3", cdir, rdir, variant="disk-sparse-256")
            self.assertEqual(len(p_cb.steps), 2)
            self.assertIn("--column-blocks", p_cb.steps[1])
            self.assertEqual(len(p_ds.steps), 1)
            self.assertIn("--disk-sparse", p_ds.steps[0])

    def test_gzip_reads_manifest_filenames_and_dash_leading_cohort_path(self):
        # Covers C9 (--gzip-reads filenames from manifest) and C10 (dash-leading cohort directory name).
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            dash_cdir = root / "-dash-cohort"
            manifest = self._make_cohort(dash_cdir, n_genomes=2, gzip_reads=True)
            rdir = root / "run"

            # Call with a relative dash-leading path to confirm build_command_plan resolves it (C10).
            old_cwd = os.getcwd()
            os.chdir(root)
            try:
                rel_cohort = pathlib.Path("-dash-cohort")
                for tool, meta in runners.TOOL_REGISTRY.items():
                    for wl in meta["workloads"]:
                        plan = runners.build_command_plan(tool, wl, rel_cohort, rdir, k=21)
                        for step in plan.steps:
                            for arg in step:
                                self.assertFalse(arg.startswith("-dash-cohort"), (tool, wl, arg))
                                self.assertFalse(arg.startswith("@-dash-cohort"), (tool, wl, arg))
                # C9: T2 plans for fastk, jellyfish, ntcard reference existing .fastq.gz files.
                for tool in ("fastk", "jellyfish", "ntcard"):
                    plan = runners.build_command_plan(tool, "T2", rel_cohort, rdir, k=21, cohort_manifest=manifest)
                    step = plan.steps[0]
                    gz_args = [a for a in step if a.endswith(".fastq.gz")]
                    self.assertEqual(len(gz_args), 2, (tool, step))
                    for p_str in gz_args:
                        self.assertTrue(pathlib.Path(p_str).is_file(), p_str)
                # C4 + C9: materialized FOF lists hold resolved absolute .fastq.gz paths.
                kmc_plan = runners.build_command_plan("kmc3", "T2", rel_cohort, rdir, k=21, cohort_manifest=manifest)
                lists = runners.materialize_run_lists(kmc_plan, manifest, rel_cohort)
                kmc_lines = lists["kmc_fof.txt"].read_text(encoding="utf-8").splitlines()
                self.assertEqual(len(kmc_lines), 2)
                for ln in kmc_lines:
                    self.assertTrue(pathlib.Path(ln).is_absolute() and ln.endswith(".fastq.gz") and pathlib.Path(ln).is_file())
            finally:
                os.chdir(old_cwd)

    def test_grm_provenance_uses_sha256_without_version_flag(self):
        # Covers C11: grm binary fingerprint records SHA-256 even when binary rejects --version.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            stub = _write_exec_script(root / "grm", "import sys\nsys.exit(2)\n")
            prov = runners.capture_tool_provenance("grm", binary_override=str(stub))
            self.assertTrue(prov.installed)
            self.assertIsNotNone(prov.binary_sha256)
            self.assertEqual(len(prov.binary_sha256), 64)
            self.assertIsNotNone(prov.version_line)
            self.assertIn(f"sha256:{prov.binary_sha256[:16]}", prov.version_line)

    def test_command_plan_rejects_unknown_tool_or_unsupported_workload(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = pathlib.Path(tmp)
            with self.assertRaisesRegex(ValueError, "unknown tool"):
                runners.build_command_plan("nonexistent", "T1", p, p)
            with self.assertRaisesRegex(ValueError, "unknown workload"):
                runners.build_command_plan("grm", "T99", p, p)
            with self.assertRaisesRegex(ValueError, "does not support"):
                runners.build_command_plan("bcalm2", "T2", p, p)

    def test_real_mode_gracefully_skips_missing_external_binary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(cdir)
            plan = runners.build_command_plan(
                "fastk", "T1", cdir, root / "work",
                k=21, binary_override="definitely_missing_kmer_binary_xyz_9999",
            )
            prov = runners.capture_tool_provenance("fastk", binary_override="definitely_missing_kmer_binary_xyz_9999")
            self.assertFalse(prov.installed)
            self.assertIsNone(prov.binary_sha256)
            rec = runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=True)
            self.assertEqual(rec["status"], "skipped_missing_binary")
            with self.assertRaises(FileNotFoundError):
                runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)

    def test_real_mode_stubs_empty_fail_stop_parity_fail_pass_and_unchecked(self):
        # Covers C1, C2, C4, C5, C12, F40, F41, F61 in real execution mode using deterministic Python stubs.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(cdir, n_genomes=4, k=21, generate_reads=False)

            # (a) Zero-byte exit-0 stub MUST NOT return "ok" (C1, F41).
            noop_stub = _write_exec_script(root / "bins" / "noop", "import sys\nsys.exit(0)\n")
            for tool, wl in (("bcalm2", "T4"), ("jellyfish", "T1"), ("kmc3", "T1"), ("grm", "T1")):
                plan = runners.build_command_plan(
                    tool, wl, cdir, root / f"run_noop_{tool}", k=21, binary_override=str(noop_stub), cohort_manifest=manifest
                )
                rec = runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
                self.assertEqual(rec["mode"], "real")
                self.assertEqual(rec["status"], "failed_empty_output", (tool, wl, rec))
                self.assertFalse(rec["parity"]["ok"])

            # (b) Multi-step failing stub stops immediately after step 1 (F40, F41).
            marker = root / "steps_called.log"
            fail_stub = _write_exec_script(
                root / "bins" / "failstep",
                (
                    f"import sys\n"
                    f"if sys.argv[1:] != ['-version']:\n"
                    f"    with open({str(marker)!r}, 'a') as f: f.write(' '.join(sys.argv[1:]) + '\\n')\n"
                    f"sys.exit(1)\n"
                ),
            )
            base_plan = runners.build_command_plan(
                "bcalm2", "T4", cdir, root / "run_fail", k=21, binary_override=str(fail_stub), cohort_manifest=manifest
            )
            two_step = runners.CommandPlan(
                **{
                    **base_plan.__dict__,
                    "steps": ((str(fail_stub), "step1"), (str(fail_stub), "step2")),
                }
            )
            rec_fail = runners.execute_case(two_step, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_fail["status"], "failed_exit_1")
            self.assertEqual(marker.read_text(encoding="utf-8").splitlines(), ["step1"])

            # (c) Parity-mismatching stub for grm T1 -> status='parity_failed', cli.py run exits 1 (C1, F41, F61).
            bad_grm = _write_exec_script(
                root / "bins" / "bad_grm",
                f"""import json, pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
k = int(args[args.index('--k') + 1])
space = parity.KmerSpace(k)
kdir = data_dir / 'species' / sp / 'ksets'
kdir.mkdir(parents=True, exist_ok=True)
gids = [ln.strip() for ln in (data_dir / 'species' / sp / 'genomes.txt').read_text().splitlines() if ln.strip()]
for idx, gid in enumerate(gids):
    res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
    vals = list(res.mixed_sorted)
    if idx == 0 and vals:
        vals = vals[1:]  # Drop 1 k-mer -> parity failure!
    parity.write_kset(kdir / f'{{gid}}.kset', gid, space, vals)
    (kdir / f'{{gid}}.json').write_text(
        json.dumps({{'genome_id': gid, 'n_kmers': len(vals), 'kset_digest': parity.kset_digest(vals)}}),
        encoding='utf-8',
    )
""",
            )
            with contextlib.redirect_stdout(io.StringIO()):
                rc_bad = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "cli_bad_grm"),
                    "--workloads", "T1", "--tools", "grm", "--k", "21",
                    "--grm-bin", str(bad_grm), "--fail-missing",
                ])
            self.assertEqual(rc_bad, 1)
            bad_doc = json.loads((root / "cli_bad_grm" / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(bad_doc["results"][0]["status"], "parity_failed")
            self.assertFalse(bad_doc["results"][0]["parity"]["ok"])
            # N57: real disk metrics use observed_kmers (total - 1), not ref_kmers (total).
            total_k_all = sum(g["assembly_truth"]["distinct_kmers_min1"] for g in manifest["genomes"])
            self.assertEqual(bad_doc["results"][0]["disk"]["kmers_counted"], total_k_all - 1)

            # (d) Passing grm T1 stub: verifies C1 (real parity), C2 (grm_data staging), C5 (all-genome bytes/k-mer).
            good_grm = _write_exec_script(
                root / "bins" / "good_grm",
                f"""import json, pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
k = int(args[args.index('--k') + 1])
space = parity.KmerSpace(k)
kdir = data_dir / 'species' / sp / 'ksets'
kdir.mkdir(parents=True, exist_ok=True)
gids = [ln.strip() for ln in (data_dir / 'species' / sp / 'genomes.txt').read_text().splitlines() if ln.strip()]
for gid in gids:
    res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
    parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
    (kdir / f'{{gid}}.json').write_text(
        json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}),
        encoding='utf-8',
    )
""",
            )
            with contextlib.redirect_stdout(io.StringIO()):
                rc_good = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "cli_good_grm"),
                    "--workloads", "T1,T2", "--tools", "grm", "--k", "21",
                    "--grm-bin", str(good_grm), "--fail-missing",
                ])
            self.assertEqual(rc_good, 0)
            good_doc = json.loads((root / "cli_good_grm" / "bench.json").read_text(encoding="utf-8"))
            by_wl = {r["workload"]: r for r in good_doc["results"]}
            t1_rec = by_wl["T1"]
            self.assertEqual(t1_rec["status"], "ok")
            self.assertTrue(t1_rec["parity"]["ok"])
            self.assertEqual(t1_rec["parity"]["genomes_passed"], 4)
            # C5: denominator is sum of distinct k-mers across ALL 4 genomes, not genome 0 alone.
            total_k = sum(g["assembly_truth"]["distinct_kmers_min1"] for g in manifest["genomes"])
            g0_k = manifest["genomes"][0]["assembly_truth"]["distinct_kmers_min1"]
            self.assertEqual(t1_rec["disk"]["kmers_counted"], total_k)
            self.assertGreater(total_k, g0_k * 3)
            # C12: T2 is not_comparable.
            self.assertEqual(by_wl["T2"]["status"], "not_comparable")
            self.assertFalse(by_wl["T2"]["comparable"])

            # (e) Non-empty binary unparsed output (FastK .ktab binary bytes) -> status='unchecked', never 'ok' (C1).
            bin_fastk = _write_exec_script(
                root / "bins" / "FastK",
                """import pathlib, sys
for arg in sys.argv[1:]:
    if arg.startswith('-N'):
        p = pathlib.Path(arg[2:] + '.ktab')
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b'\\x00FASTKBIN\\x00\\x01\\x02' * 32)
""",
            )
            fk_plan = runners.build_command_plan(
                "fastk", "T1", cdir, root / "run_fk_bin", k=21, binary_override=str(bin_fastk), cohort_manifest=manifest
            )
            rec_fk = runners.execute_case(fk_plan, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_fk["status"], "unchecked")
            self.assertIsNone(rec_fk["parity"]["ok"])
            self.assertFalse(rec_fk["parity"]["checked"])

            # (f) Passing bcalm2 T4 stub run from an unrelated cwd verifies C4 (absolute paths in assemblies.fof)
            # and real unitig FASTA parity parsing (C1).
            good_bcalm = _write_exec_script(
                root / "bins" / "bcalm",
                f"""import pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
fof = pathlib.Path(args[args.index('-in') + 1])
out_prefix = args[args.index('-out') + 1]
paths = [pathlib.Path(ln.strip()) for ln in fof.read_text().splitlines() if ln.strip()]
assert all(p.is_absolute() and p.is_file() for p in paths), paths
# Write each contig from the single-contig test cohort as a unitig.
out_fa = pathlib.Path(out_prefix + '.unitigs.fa')
out_fa.parent.mkdir(parents=True, exist_ok=True)
seqs = []
for p in paths:
    for name, seq in parity.iter_sequence_records(p):
        seqs.append((name, seq.decode('ascii')))
out_fa.write_text(''.join(f'>{{n}}\\n{{s}}\\n' for n, s in seqs), encoding='ascii')
""",
            )
            # Use a tiny 2-genome cohort with 1 non-overlapping contig per genome so contigs == unitigs.
            u_cdir = root / "u_cohort"
            (u_cdir / "assemblies").mkdir(parents=True)
            rng_u = synthetic.DeterministicRng(505)
            s_a = rng_u.random_dna(120)
            s_b = rng_u.random_dna(120)
            (u_cdir / "assemblies" / "g0.fna").write_text(f">u0\n{s_a}\n", encoding="ascii")
            (u_cdir / "assemblies" / "g1.fna").write_text(f">u1\n{s_b}\n", encoding="ascii")
            u_manifest = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 1, "n_genomes": 2, "k": 21, "min_support": 2, "core_len": 120, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {"unitigs": {"graph_kmers": 200, "n_unitigs": 2}},
                "genomes": [
                    {"genome": "g0", "fasta": "assemblies/g0.fna", "assembly_truth": {"distinct_kmers_min1": 100}},
                    {"genome": "g1", "fasta": "assemblies/g1.fna", "assembly_truth": {"distinct_kmers_min1": 100}},
                ],
            }
            unrelated = root / "unrelated_cwd"
            unrelated.mkdir()
            old_cwd = os.getcwd()
            os.chdir(unrelated)
            try:
                bc_plan = runners.build_command_plan(
                    "bcalm2", "T4", u_cdir, root / "run_bcalm", k=21, binary_override=str(good_bcalm), cohort_manifest=u_manifest
                )
                rec_bc = runners.execute_case(bc_plan, u_manifest, u_cdir, mode="real", skip_missing=False)
            finally:
                os.chdir(old_cwd)
            self.assertEqual(rec_bc["status"], "ok", rec_bc)
            self.assertTrue(rec_bc["parity"]["ok"])

    def test_mock_end_to_end_self_check_honesty_and_exclusion_from_real_summary(self):
        # Covers C3 (mode='mock_self_check', self_check labels, excluded from real comparison summary),
        # C5 (grm T1 denominator = all genomes), F39 (grm mock 6 B/k-mer vs 5 B/k-mer), and F42 (support=2).
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            odir = root / "out"
            manifest = self._make_cohort(cdir)
            results = []
            for wl in ("T1", "T2", "T3", "T4", "T5"):
                for tool, meta in runners.TOOL_REGISTRY.items():
                    if wl not in meta["workloads"]:
                        continue
                    plan = runners.build_command_plan(tool, wl, cdir, odir / "work", k=21, threads=4, cohort_manifest=manifest)
                    rec = runners.execute_case(plan, manifest, cdir, mode="mock")
                    self.assertEqual(rec["mode"], "mock_self_check")
                    self.assertTrue(rec["synthetic_placeholder"])
                    if plan.comparable:
                        self.assertEqual(rec["status"], "ok", (wl, tool, rec))
                        self.assertTrue(rec["parity"]["ok"], (wl, tool))
                        self.assertTrue(rec["parity"]["self_check"])
                        self.assertEqual(rec["parity"]["check_type"], "mock_self_check")
                    else:
                        self.assertEqual(rec["status"], "not_comparable", (wl, tool, rec))
                        self.assertIs(rec["parity"]["self_check"], True, (wl, tool, rec))
                        self.assertEqual(rec["parity"]["check_type"], "mock_self_check", (wl, tool, rec))
                        self.assertIsNone(rec["parity"]["ok"], (wl, tool, rec))
                        self.assertIs(rec["parity"]["checked"], False, (wl, tool, rec))
                    results.append(rec)

            # F39 & C5: grm T1 mock uses 6 B/k-mer over all genomes; kmc3 T1 uses 5 B/k-mer over genome 0.
            by_key = {(r["workload"], r["tool"]): r for r in results}
            total_k = sum(g["assembly_truth"]["distinct_kmers_min1"] for g in manifest["genomes"])
            g0_k = manifest["genomes"][0]["assembly_truth"]["distinct_kmers_min1"]
            self.assertEqual(by_key[("T1", "grm")]["disk"]["kmers_counted"], total_k)
            self.assertAlmostEqual(by_key[("T1", "grm")]["disk"]["bytes_per_kmer"], 6.0, places=6)
            self.assertEqual(by_key[("T1", "kmc3")]["disk"]["kmers_counted"], g0_k)
            self.assertAlmostEqual(by_key[("T1", "kmc3")]["disk"]["bytes_per_kmer"], 5.0, places=6)

            # F42 & X38: mock T2 uses min_abundance=2 (strictly below min1), T3/T5 use min_support=2.
            g0_rd = manifest["genomes"][0]["reads_truth"]
            self.assertLess(g0_rd["distinct_kmers_min2"], g0_rd["distinct_kmers_min1"])
            self.assertEqual(by_key[("T2", "kmc3")]["parity"]["set"]["expected_distinct"], g0_rd["distinct_kmers_min2"])
            asm_mat = manifest["cohort_truth"]["assembly_matrix"]
            self.assertLess(asm_mat["kmers_kept"], asm_mat["kmers_distinct"])
            self.assertEqual(by_key[("T3", "grm")]["parity"]["matrix"]["expected_kept"], asm_mat["kmers_kept"])
            rd_mat = manifest["cohort_truth"]["reads_matrix_min2"]
            self.assertEqual(by_key[("T5", "kmtricks")]["parity"]["matrix"]["expected_kept"], rd_mat["kmers_kept"])

            report = runners.build_bench_report(results, manifest, strict_hygiene=True)
            self.assertEqual(report["format"], "grm-kmer-bench-v1")
            jpath, tpath = runners.write_bench_outputs(odir, report, strict_hygiene=True)
            self.assertTrue(jpath.is_file() and tpath.is_file())
            tsv_lines = tpath.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(tsv_lines), len(results) + 1)
            self.assertEqual(tsv_lines[0], "\t".join(runners.TSV_COLUMNS))
            self.assertIn("mode", runners.TSV_COLUMNS)
            mode_idx = runners.TSV_COLUMNS.index("mode")
            for ln in tsv_lines[1:]:
                self.assertEqual(ln.split("\t")[mode_idx], "mock_self_check")

            # C3: real comparison summary MUST exclude mock_self_check rows by default.
            self.assertEqual(runners.filter_real_comparable_results(results), [])
            md_real_only = runners.render_summary_markdown(results)
            self.assertNotIn("mock_self_check`", md_real_only)
            self.assertIn("Excluded", md_real_only)
            md_with_mock = runners.render_summary_markdown(results, include_mock=True)
            self.assertIn("`mock_self_check`", md_with_mock)

    def test_mock_planted_faults_fail_parity_and_tsv_parity_column_tracks_false(self):
        # Covers Finding 6 (self_check_failed status, self_check_ok column with parity_ok blank for mock rows)
        # AND F44 (TSV parity_ok tracks true/false/empty accurately for real rows).
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(cdir)
            cases = (
                ("T1", "kmc3", "drop_kmer"),
                ("T1", "kmc3", "alter_count"),
                ("T2", "fastk", "drop_kmer"),
                ("T2", "fastk", "alter_count"),
                ("T3", "grm", "flip_bit"),
                ("T4", "bcalm2", "merge_unitig"),
                ("T5", "kmtricks", "flip_bit"),
            )
            failed_recs = []
            for wl, tool, fault in cases:
                with self.subTest(workload=wl, tool=tool, fault=fault):
                    plan = runners.build_command_plan(tool, wl, cdir, root / "work", k=21, cohort_manifest=manifest)
                    rec = runners.execute_case(plan, manifest, cdir, mode="mock", inject_fault=fault)
                    self.assertEqual(rec["status"], "self_check_failed")
                    self.assertFalse(rec["self_check_ok"])
                    self.assertFalse(rec["parity"]["ok"])
                    failed_recs.append(rec)

            # Finding 6: mock rows write self_check_ok ('false'/'true'/'') and leave parity_ok blank ('').
            ok_plan = runners.build_command_plan("kmc3", "T1", cdir, root / "work", k=21, cohort_manifest=manifest)
            ok_rec = runners.execute_case(ok_plan, manifest, cdir, mode="mock")
            nc_plan = runners.build_command_plan("grm", "T2", cdir, root / "work", k=21, cohort_manifest=manifest)
            nc_rec = runners.execute_case(nc_plan, manifest, cdir, mode="mock")
            # F44: real rows write parity_ok ('true'/'false'/'') and leave self_check_ok blank ('').
            real_ok = {**ok_rec, "mode": "real", "self_check_ok": None, "parity": {"ok": True, "self_check": False}}
            real_fail = {**ok_rec, "mode": "real", "status": "parity_failed", "self_check_ok": None, "parity": {"ok": False, "self_check": False}}
            real_unch = {**ok_rec, "mode": "real", "status": "unchecked", "self_check_ok": None, "parity": {"ok": None, "self_check": False}}

            tsv = runners.render_summary_tsv([failed_recs[0], ok_rec, nc_rec, real_ok, real_fail, real_unch])
            par_idx = runners.TSV_COLUMNS.index("parity_ok")
            sc_idx = runners.TSV_COLUMNS.index("self_check_ok")
            mode_idx = runners.TSV_COLUMNS.index("mode")
            stat_idx = runners.TSV_COLUMNS.index("status")
            by_key = {
                (ln.split("\t")[mode_idx], ln.split("\t")[stat_idx]): (ln.split("\t")[par_idx], ln.split("\t")[sc_idx])
                for ln in tsv.splitlines()[1:]
            }
            self.assertEqual(by_key[("mock_self_check", "self_check_failed")], ("", "false"))
            self.assertEqual(by_key[("mock_self_check", "ok")], ("", "true"))
            self.assertEqual(by_key[("mock_self_check", "not_comparable")], ("", ""))
            self.assertEqual(by_key[("real", "ok")], ("true", ""))
            self.assertEqual(by_key[("real", "parity_failed")], ("false", ""))
            self.assertEqual(by_key[("real", "unchecked")], ("", ""))

    def test_cli_subcommands_generate_verify_plan_run_summarize_and_flags(self):
        # Covers F55 (generate collapses plasmids by default), F56 (verify-parity rejects mismatched kset k),
        # F58 (--max-cap respected), F60 (plan & run propagate --k), and C3 (summarize excludes mock by default).
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            self.assertEqual(
                cli.main([
                    "generate", "--out", str(cdir), "--seed", "19", "--n-genomes", "4",
                    "--k", "21", "--core-len", "600", "--n-accessory-genes", "3",
                    "--accessory-len", "160", "--n-plasmids", "1", "--plasmid-len", "240",
                    "--plasmid-copies", "4", "--coverage", "10", "--read-length", "75",
                    "--insert-size", "130",
                ]),
                0,
            )
            # F55: default generate collapses plasmid copies (1 plasmid_0 contig in FASTA).
            m_default = json.loads((cdir / "manifest.json").read_text(encoding="utf-8"))
            self.assertTrue(m_default["spec"]["collapse_plasmids_in_assembly"])
            recs_def = list(parity.iter_sequence_records(cdir / "assemblies" / "syn_g0000.fna"))
            self.assertEqual(sum(1 for name, _ in recs_def if "plasmid_0" in name), 1)

            cdir_keep = root / "cohort_keep"
            self.assertEqual(
                cli.main([
                    "generate", "--out", str(cdir_keep), "--seed", "19", "--n-genomes", "2",
                    "--k", "21", "--core-len", "600", "--n-accessory-genes", "1",
                    "--accessory-len", "160", "--n-plasmids", "1", "--plasmid-len", "240",
                    "--plasmid-copies", "4", "--keep-plasmid-copies-in-fasta", "--no-reads",
                ]),
                0,
            )
            m_keep = json.loads((cdir_keep / "manifest.json").read_text(encoding="utf-8"))
            self.assertFalse(m_keep["spec"]["collapse_plasmids_in_assembly"])
            recs_keep = list(parity.iter_sequence_records(cdir_keep / "assemblies" / "syn_g0000.fna"))
            self.assertEqual(sum(1 for name, _ in recs_keep if "plasmid_0" in name), 4)

            # verify-parity set via .kset
            fna = cdir / "assemblies" / "syn_g0000.fna"
            ref = parity.count_file(fna, k=21, min_abundance=1)
            kset_path = root / "syn_g0000.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref.mixed_sorted)
            par_json = root / "par_set.json"
            self.assertEqual(
                cli.main([
                    "verify-parity", "--mode", "set", "--k", "21", "--min-abundance", "1",
                    "--reference", str(fna), "--candidate-kset", str(kset_path),
                    "--json-out", str(par_json),
                ]),
                0,
            )
            self.assertTrue(json.loads(par_json.read_text(encoding="utf-8"))["ok"])

            # F56: verify-parity rejects a .kset built at a different k.
            ref15 = parity.count_file(fna, k=15, min_abundance=1)
            kset_15 = root / "syn_g0000_k15.kset"
            parity.write_kset(kset_15, "syn_g0000", parity.KmerSpace(15), ref15.mixed_sorted)
            with self.assertRaisesRegex(ValueError, "does not match expected k"):
                cli.main([
                    "verify-parity", "--mode", "set", "--k", "21", "--min-abundance", "1",
                    "--reference", str(fna), "--candidate-kset", str(kset_15),
                ])

            # F58: verify-parity --max-cap respected.
            rep_fa = root / "repeat15.fna"
            unit_seq = synthetic.DeterministicRng(33).random_dna(30)
            rep_fa.write_text(f">c0\n{unit_seq}\n" * 10, encoding="ascii")
            ref_rep = parity.count_file(rep_fa, k=15, min_abundance=1)
            space15 = parity.KmerSpace(15)
            capped_dump = root / "capped.tsv"
            capped_dump.write_text(
                "".join(f"{space15.decode(km)}\t{min(cnt, 5)}\n" for km, cnt in sorted(ref_rep.counts.items())),
                encoding="ascii",
            )
            self.assertEqual(
                cli.main([
                    "verify-parity", "--mode", "abundance", "--k", "15", "--min-abundance", "1",
                    "--reference", str(rep_fa), "--candidate-dump", str(capped_dump),
                ]),
                1,
            )
            self.assertEqual(
                cli.main([
                    "verify-parity", "--mode", "abundance", "--k", "15", "--min-abundance", "1",
                    "--max-cap", "5", "--reference", str(rep_fa), "--candidate-dump", str(capped_dump),
                ]),
                0,
            )

            # verify-parity abundance via truth dump
            ab_json = root / "par_ab.json"
            self.assertEqual(
                cli.main([
                    "verify-parity", "--mode", "abundance", "--k", "21", "--min-abundance", "2",
                    "--reference", str(cdir / "reads" / "syn_g0000_R1.fastq"),
                    str(cdir / "reads" / "syn_g0000_R2.fastq"),
                    "--candidate-dump", str(cdir / "truth" / "syn_g0000.reads.counts.tsv"),
                    "--json-out", str(ab_json),
                ]),
                0,
            )
            self.assertTrue(json.loads(ab_json.read_text(encoding="utf-8"))["ok"])

            # F60: plan propagates --k=21 into every case.
            plan_json = root / "plan.json"
            self.assertEqual(
                cli.main([
                    "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "pout"),
                    "--workloads", "all", "--tools", "all", "--k", "21",
                    "--include-grm-variants", "--json-out", str(plan_json),
                ]),
                0,
            )
            plan_doc = json.loads(plan_json.read_text(encoding="utf-8"))
            self.assertEqual(plan_doc["format"], "grm-kmer-bench-plan-v1")
            self.assertEqual(len(plan_doc["cases"]), 22)
            self.assertTrue(all(c["k"] == 21 for c in plan_doc["cases"]))

            # run --dry-run
            self.assertEqual(
                cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "dry"),
                    "--workloads", "T1,T3", "--tools", "grm,kmc3", "--k", "21", "--dry-run",
                ]),
                0,
            )
            dry_doc = json.loads((root / "dry" / "bench.json").read_text(encoding="utf-8"))
            self.assertTrue(all(r["status"] == "dry_run" for r in dry_doc["results"]))
            self.assertTrue(all(r["k"] == 21 for r in dry_doc["results"]))

            # F60: run --mock propagates --k=21.
            self.assertEqual(
                cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "mock"),
                    "--workloads", "all", "--tools", "all", "--k", "21", "--mock",
                ]),
                0,
            )
            mock_doc = json.loads((root / "mock" / "bench.json").read_text(encoding="utf-8"))
            self.assertTrue(all(r["k"] == 21 for r in mock_doc["results"]))

            # C3: summarize excludes mock_self_check rows by default, includes with --include-mock.
            sum_real_tsv = root / "sum_real.tsv"
            sum_real_md = root / "sum_real.md"
            self.assertEqual(
                cli.main([
                    "summarize", "--inputs", str(root / "mock" / "bench.json"),
                    "--tsv-out", str(sum_real_tsv), "--md-out", str(sum_real_md),
                ]),
                0,
            )
            self.assertEqual(len(sum_real_tsv.read_text(encoding="utf-8").splitlines()), 1)
            self.assertIn("Excluded", sum_real_md.read_text(encoding="utf-8"))

            sum_all_tsv = root / "sum_all.tsv"
            sum_all_md = root / "sum_all.md"
            self.assertEqual(
                cli.main([
                    "summarize", "--inputs", str(root / "mock" / "bench.json"),
                    "--include-mock", "--include-not-comparable",
                    "--tsv-out", str(sum_all_tsv), "--md-out", str(sum_all_md),
                ]),
                0,
            )
            self.assertIn("| Workload | Tool |", sum_all_md.read_text(encoding="utf-8"))
            self.assertEqual(
                sum_all_tsv.read_text(encoding="utf-8"),
                (root / "mock" / "summary.tsv").read_text(encoding="utf-8"),
            )

    def test_cli_verify_parity_exits_nonzero_on_planted_fault(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            self._make_cohort(cdir)
            truth = cdir / "truth" / "syn_g0000.assembly.counts.tsv"
            lines = truth.read_text(encoding="utf-8").splitlines()
            bad_dump = root / "dropped.tsv"
            bad_dump.write_text("\n".join(lines[1:]) + "\n", encoding="utf-8")
            out_json = root / "fail.json"
            rc = cli.main([
                "verify-parity", "--mode", "set", "--k", "21", "--min-abundance", "1",
                "--reference", str(cdir / "assemblies" / "syn_g0000.fna"),
                "--candidate-dump", str(bad_dump), "--json-out", str(out_json),
            ])
            self.assertEqual(rc, 1)
            self.assertFalse(json.loads(out_json.read_text(encoding="utf-8"))["ok"])

    def test_mock_bench_output_deterministic_across_pythonhashseed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            self._make_cohort(cdir)
            json_blobs = {}
            tsv_blobs = {}
            for seed in ("0", "1", "4242"):
                odir = root / f"run_{seed}"
                env = {
                    "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
                    "PYTHONHASHSEED": seed,
                }
                proc = common.run_guarded_cli_subprocess(
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(odir),
                        "--workloads", "all", "--tools", "all", "--k", "21", "--mock",
                    ],
                    env=env,
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                json_blobs[seed] = (odir / "bench.json").read_text(encoding="utf-8")
                tsv_blobs[seed] = (odir / "summary.tsv").read_text(encoding="utf-8")
            self.assertEqual(json_blobs["0"], json_blobs["1"])
            self.assertEqual(json_blobs["0"], json_blobs["4242"])
            self.assertEqual(tsv_blobs["0"], tsv_blobs["1"])
            self.assertEqual(tsv_blobs["0"], tsv_blobs["4242"])

    def test_hygiene_scan_all_id_forms_near_misses_dashes_and_report_gate(self):
        # Covers C6 (all 6+ ID forms, 20+ near misses, em/en dashes in decoded JSON),
        # C8 (runtime-generated non-species synthetic IDs), F43, and F62.
        rng = synthetic.DeterministicRng(909)

        # Generate 10 synthetic IDs for each of 7 forms at runtime (no real taxon or accession literals).
        planted_cases = []
        for i in range(10):
            # 3-7 digit synthetic non-species taxon prefix (9999900..9999999)
            t_long = 9999900 + i
            g_num = 1000 + rng.randrange(89000)
            planted_cases.append(("bvbrc_id_shape", f"entry {t_long}.{g_num} found"))
            # 1-2 digit synthetic taxon prefix
            t_short = 11 + i
            g_num2 = 1000 + rng.randrange(89000)
            planted_cases.append(("bvbrc_id_shape", f"entry {t_short}.{g_num2} found"))
            # Synthetic assembly accession (unassigned non-registry prefix and 12-digit range)
            acc_z = 999_999_900_000 + rng.randrange(99_999)
            planted_cases.append(("assembly_accession", f"asm {''.join(('GC', 'Z_', str(acc_z), '.', str((i % 2) + 1)))} here"))
            # Synthetic run accession (unassigned non-registry prefix and 12-digit range)
            planted_cases.append(("run_accession", f"run {''.join(('Z', 'RR', str(999_999_900_000 + i * 37)))} here"))
            # Synthetic BioSample accession (unassigned non-registry prefix and 12-digit range)
            ssfx = ("NZ", "EZ", "DZ")[i % 3]
            planted_cases.append(("biosample_accession", f"biosample {''.join(('SAM', ssfx, str(999_999_900_000 + i * 53)))} here"))
            # Synthetic BioProject accession (unassigned non-registry prefix and 12-digit range)
            psfx = ("NZ", "EZ", "DZ")[i % 3]
            planted_cases.append(("bioproject_accession", f"project {''.join(('PRJ', psfx, str(999_999_900_000 + i * 19)))} here"))

        # Confirm real registry character classes remain intact alongside synthetic Z prefixes.
        self.assertIn("GC[AFZ]_", runners.ASSEMBLY_ACC_RE.pattern)
        self.assertIn("[SEDZ]RR", runners.RUN_ACC_RE.pattern)

        # Ruling 90 Findings 2 & 3 (Z38, Z39): stand-in assembly and run prefixes must match
        # realistic 6-, 7-, and 9-digit lengths (plus 5-digit run), not only 10+ digit lengths.
        for n_digits in (6, 7, 9):
            digits = "9" * n_digits
            asm_bare = "".join(("GC", "Z_", digits))
            asm_ver = f"{asm_bare}.1"
            run_tok = "".join(("Z", "RR", digits))
            with self.subTest(standin_digits=n_digits):
                self.assertEqual(runners.scan_for_leaks(f"asm {asm_bare} here"), ["assembly_accession"])
                self.assertEqual(runners.scan_for_leaks(f"asm {asm_ver} here"), ["assembly_accession"])
                self.assertEqual(runners.scan_for_leaks(f"run {run_tok} here"), ["run_accession"])
        self.assertEqual(runners.scan_for_leaks(f"run {''.join(('Z', 'RR', '9' * 5))} here"), ["run_accession"])

        for want_tag, sample in planted_cases:
            with self.subTest(tag=want_tag):
                self.assertIn(want_tag, runners.scan_for_leaks(sample))

        # Explicit forbidden_ids catches short numeric tokens and accessions alike.
        short_id = f"{9999900 + 1}.{34}"
        self.assertIn("known_genome_id", runners.scan_for_leaks(f"tag {short_id} here", forbidden_ids={short_id}))

        # 25 near-miss strings across decimals, dates, versions, times, and metric labels -> 0 false alarms.
        near_misses = [
            "clean syn_g0001 report 0.0245",
            "elapsed 0:49.02",
            "elapsed 1:23.45",
            "elapsed 12:34.567",
            "elapsed 1:02:03.456",
            "version 2.2.3",
            "rustc 1.98.1",
            "Python 3.12.3",
            "Ubuntu 24.04",
            "bcalm2 2.2.3",
            "ver 12.345",
            "v100.200",
            "date 2026-11-27",
            "date 2026.11.27",
            "date 15.01.2026",
            "date 2026.11",
            "throughput 208.832 Mbp/s",
            "runtime 123.456 s",
            "size 512.340 MB",
            "size 5.97 B/k-mer",
            "accuracy 99.95%",
            "delta -12.345",
            "wall_seconds: 512.340000",
            "score=123.456",
            "row 1.7 part 6.2 step-100.200 T1.100",
        ]
        for text in near_misses:
            with self.subTest(near_miss=text):
                self.assertEqual(runners.scan_for_leaks(text), [], f"false alarm on {text!r}")

        # Em dash (\u2014) and en dash (\u2013) caught in plain text AND JSON-escaped text (C6).
        self.assertIn("em_dash", runners.scan_for_leaks("text \u2014 dash"))
        self.assertNotIn("en_dash", runners.scan_for_leaks("text \u2014 dash"))
        self.assertIn("en_dash", runners.scan_for_leaks("text \u2013 dash"))
        self.assertIn("em_dash", runners.scan_for_leaks(json.dumps({"note": "a \u2014 b"}, ensure_ascii=True)))
        self.assertIn("en_dash", runners.scan_for_leaks(json.dumps({"note": "a \u2013 b"}, ensure_ascii=True)))

        # Private paths, thread links, box IDs.
        self.assertIn("private_home_path", runners.scan_for_leaks("/" + "home/alice/work"))
        self.assertEqual(runners.scan_for_leaks("/" + "home/user/work"), [])
        self.assertIn("windows_user_path", runners.scan_for_leaks("C:\\" + "Users\\alice\\work"))
        self.assertIn("thread_link", runners.scan_for_leaks("t3" + "-thread://" + "abc"))
        self.assertIn("box_id", runners.scan_for_leaks("bx" + "_a1b2c3d4"))

        # F43 & C6: build_bench_report AND write_bench_outputs reject em dash, en dash, and leaked IDs
        # inside JSON strings, while allowing 100+ second float timings in JSON and summary.tsv.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(cdir, n_genomes=2, generate_reads=False)
            plan = runners.build_command_plan("grm", "T1", cdir, root / "work", k=21, cohort_manifest=manifest)
            clean_rec = runners.execute_case(plan, manifest, cdir, mode="mock")
            clean_rec["timing"]["user_seconds"] = 512.340123
            clean_rec["timing"]["wall_seconds"] = 123.456789
            rep_ok = runners.build_bench_report([clean_rec], manifest, strict_hygiene=True)
            runners.write_bench_outputs(root / "clean_out", rep_ok, strict_hygiene=True)

            syn_id = f"{9999991}.{12345}"
            syn_acc = "".join(("GC", "Z_", str(999_999_900_001), ".1"))
            for label, bad_note in (
                ("em_dash", "note with \u2014 dash"),
                ("en_dash", "note with \u2013 dash"),
                ("bvbrc_id_shape", f"leaked {syn_id}"),
                ("assembly_accession", f"leaked {syn_acc}"),
            ):
                with self.subTest(poison=label):
                    bad_rec = dict(clean_rec)
                    bad_rec["notes"] = bad_note
                    with self.assertRaisesRegex(ValueError, label):
                        runners.build_bench_report([bad_rec], manifest, strict_hygiene=True)
                    unverified = runners.build_bench_report([bad_rec], manifest, strict_hygiene=False)
                    with self.assertRaisesRegex(ValueError, label):
                        runners.write_bench_outputs(root / f"bad_{label}", unverified, strict_hygiene=True)

    def test_verify_real_output_grm_t1_t3_t4_right_wrong_empty_and_stale(self):
        # Covers Findings 1, 5, 18 and catches N01..N03, N06..N19, N57 directly through _verify_real_output.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=4, k=31, core_len=360, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )
            genomes = manifest["genomes"]
            gids = [g["genome"] for g in genomes]
            sets = [set(parity.count_file(cdir / g["fasta"], k=31, min_abundance=1).counts) for g in genomes]
            space31 = parity.KmerSpace(31)

            # --- grm T1 ---
            p1 = runners.build_command_plan("grm", "T1", cdir, root / "work", k=31, cohort_manifest=manifest)
            kdir = pathlib.Path(p1.artifact_paths[0])
            kdir.mkdir(parents=True, exist_ok=True)
            # N01: final_bytes == 0 -> failed_empty_output.
            st, rep, _ = runners._verify_real_output(p1, manifest, cdir, 0)
            self.assertEqual(st, "failed_empty_output")
            self.assertFalse(rep["ok"])

            # Write valid ksets + matching sidecar JSONs for all 4 genomes.
            for g in genomes:
                gid = g["genome"]
                res = parity.count_file(cdir / g["fasta"], k=31, min_abundance=1)
                parity.write_kset(kdir / f"{gid}.kset", gid, space31, res.mixed_sorted)
                (kdir / f"{gid}.json").write_text(
                    json.dumps({"genome_id": gid, "n_kmers": res.distinct_kept, "kset_digest": res.fnv1a64_digest}),
                    encoding="utf-8",
                )
            fbytes = runners.directory_bytes([kdir])
            st, rep, obs = runners._verify_real_output(p1, manifest, cdir, fbytes)
            self.assertEqual(st, "ok", rep)
            self.assertEqual(rep["genomes_passed"], 4)
            self.assertEqual(obs, sum(len(s) for s in sets))

            # Finding 1: stale mtime -> failed_stale_output.
            os.utime(kdir / f"{gids[0]}.kset", (946684800, 946684800))
            st_stale, rep_stale, _ = runners._verify_real_output(
                p1, manifest, cdir, fbytes, min_mtime_ns=946684801_000_000_000
            )
            self.assertEqual(st_stale, "failed_stale_output")
            self.assertFalse(rep_stale["ok"])
            self.assertNotIn(str(root), rep_stale["reason"])

            # Finding 18: bit-flipped .kset next to sidecar -> corrupt .kset digest mismatch (not silent wrong set).
            raw_k = bytearray((kdir / f"{gids[0]}.kset").read_bytes())
            raw_k[-1] ^= 0x01
            (kdir / f"{gids[0]}.kset").write_bytes(raw_k)
            st_flip, rep_flip, _ = runners._verify_real_output(p1, manifest, cdir, fbytes)
            self.assertEqual(st_flip, "parity_failed")
            self.assertIn("sidecar kset_digest mismatch", rep_flip["reason"])

            # R3: missing sibling <id>.json sidecar in grm T1 verification MUST fail (never silently skip digest check).
            res0 = parity.count_file(cdir / genomes[0]["fasta"], k=31, min_abundance=1)
            parity.write_kset(kdir / f"{gids[0]}.kset", gids[0], space31, res0.mixed_sorted)
            (kdir / f"{gids[0]}.json").unlink()
            st_noside, rep_noside, _ = runners._verify_real_output(p1, manifest, cdir, fbytes)
            self.assertEqual(st_noside, "parity_failed")
            self.assertIn("missing sidecar json", rep_noside["reason"])

            # N02: one 0-byte .kset with others non-empty -> failed_empty_output.
            (kdir / f"{gids[0]}.kset").write_bytes(b"")
            st_emp, _, _ = runners._verify_real_output(p1, manifest, cdir, fbytes)
            self.assertEqual(st_emp, "failed_empty_output")

            # N03: .kset built with wrong k (15 instead of 31) -> parity_failed.
            res15 = parity.count_file(cdir / genomes[0]["fasta"], k=15, min_abundance=1)
            parity.write_kset(kdir / f"{gids[0]}.kset", gids[0], parity.KmerSpace(15), res15.mixed_sorted)
            (kdir / f"{gids[0]}.json").write_text(
                json.dumps({"genome_id": gids[0], "n_kmers": res15.distinct_kept, "kset_digest": res15.fnv1a64_digest}),
                encoding="utf-8",
            )
            st_wk, rep_wk, _ = runners._verify_real_output(p1, manifest, cdir, fbytes)
            self.assertEqual(st_wk, "parity_failed")
            self.assertIn("kset k=15 != expected k=31", rep_wk["first_failure"]["reason"])

            # N06 & N57: genome 0 drops 5 k-mers, genomes 1..3 pass -> genomes_passed == 3, obs == total_obs.
            dropped_vals = res0.mixed_sorted[5:]
            parity.write_kset(kdir / f"{gids[0]}.kset", gids[0], space31, dropped_vals)
            (kdir / f"{gids[0]}.json").write_text(
                json.dumps({"genome_id": gids[0], "n_kmers": len(dropped_vals), "kset_digest": parity.kset_digest(dropped_vals)}),
                encoding="utf-8",
            )
            st_p, rep_p, obs_p = runners._verify_real_output(p1, manifest, cdir, fbytes)
            self.assertEqual(st_p, "parity_failed")
            self.assertEqual(rep_p["genomes_checked"], 4)
            self.assertEqual(rep_p["genomes_passed"], 3)
            self.assertEqual(obs_p, sum(len(s) for s in sets) - 5)

            # --- grm T3 ---
            p3 = runners.build_command_plan("grm", "T3", cdir, root / "work", k=31, min_support=2, cohort_manifest=manifest)
            mdir = pathlib.Path(p3.artifact_paths[0])
            ref_mat = parity.build_reference_matrix(sets, k=31, min_support=2)
            self.assertGreater(ref_mat.kmers_kept, 0)
            self.assertLess(ref_mat.kmers_kept, ref_mat.kmers_distinct)
            _write_grm_matrix_dir(mdir, ref_mat, gids)
            mbytes = runners.directory_bytes([mdir])
            st3, rep3, obs3 = runners._verify_real_output(p3, manifest, cdir, mbytes)
            self.assertEqual(st3, "ok", rep3)
            self.assertTrue(rep3["meta_ok"])
            # N09 & N14: denominator is kmers_kept, not kmers_distinct.
            self.assertEqual(obs3, ref_mat.kmers_kept)

            # N07: missing matrix.json AND 0-byte empty matrix.json -> failed_empty_output.
            orig_mjson = (mdir / "matrix.json").read_text(encoding="utf-8")
            (mdir / "matrix.json").unlink()
            self.assertEqual(runners._verify_real_output(p3, manifest, cdir, mbytes)[0], "failed_empty_output")
            (mdir / "matrix.json").write_bytes(b"")
            st3_emp, rep3_emp, _ = runners._verify_real_output(p3, manifest, cdir, mbytes)
            self.assertEqual(st3_emp, "failed_empty_output")
            self.assertIn("missing or empty matrix.json", rep3_emp["reason"])
            (mdir / "matrix.json").write_text(orig_mjson, encoding="utf-8")

            # N08: missing kmers.bin -> failed_empty_output.
            orig_kbin = (mdir / "kmers.bin").read_bytes()
            (mdir / "kmers.bin").unlink()
            self.assertEqual(runners._verify_real_output(p3, manifest, cdir, mbytes)[0], "failed_empty_output")
            (mdir / "kmers.bin").write_bytes(orig_kbin)

            # N10, N11, N12, N13: metadata mismatches (reversed genomes, min_support=3, rare+1, core+1) -> parity_failed.
            base_meta = json.loads(orig_mjson)
            for mut_name, mut_patch in (
                ("reversed_genomes", {"genomes": list(reversed(gids))}),
                ("bad_min_support", {"min_support": 3}),
                ("bad_rare", {"kmers_rare": ref_mat.kmers_rare + 1}),
                ("bad_core", {"kmers_core": ref_mat.kmers_core + 1}),
            ):
                with self.subTest(t3_meta=mut_name):
                    (mdir / "matrix.json").write_text(json.dumps({**base_meta, **mut_patch}), encoding="utf-8")
                    st_m, rep_m, _ = runners._verify_real_output(p3, manifest, cdir, mbytes)
                    self.assertEqual(st_m, "parity_failed")
                    self.assertFalse(rep_m["meta_ok"])
            (mdir / "matrix.json").write_text(orig_mjson, encoding="utf-8")

            # --- grm T4 ---
            p4 = runners.build_command_plan("grm", "T4", cdir, root / "work", k=31, cohort_manifest=manifest)
            udir = pathlib.Path(p4.artifact_paths[0])
            _write_grm_unitig_build_dir(udir, sets, gids, k=31)
            ubytes = runners.directory_bytes([udir])
            st4, rep4, obs4 = runners._verify_real_output(p4, manifest, cdir, ubytes)
            self.assertEqual(st4, "ok", rep4)
            self.assertEqual(obs4, len(set().union(*sets)))

            # N17: missing genomes.tsv -> failed_empty_output.
            orig_gtsv = (udir / "genomes.tsv").read_text(encoding="utf-8")
            (udir / "genomes.tsv").unlink()
            self.assertEqual(runners._verify_real_output(p4, manifest, cdir, ubytes)[0], "failed_empty_output")
            (udir / "genomes.tsv").write_text(orig_gtsv, encoding="utf-8")

            # N18: corrupt build.json unitigs count -> parity_failed.
            orig_bjson = (udir / "build.json").read_text(encoding="utf-8")
            bdata = json.loads(orig_bjson)
            (udir / "build.json").write_text(json.dumps({**bdata, "unitigs": bdata["unitigs"] + 1}), encoding="utf-8")
            st4_bad, rep4_bad, _ = runners._verify_real_output(p4, manifest, cdir, ubytes)
            self.assertEqual(st4_bad, "parity_failed")
            self.assertFalse(rep4_bad["ok"])
            (udir / "build.json").write_text(orig_bjson, encoding="utf-8")

            # N19: reversed genome order -> parity_failed.
            rev_udir = root / "rev_u"
            _write_grm_unitig_build_dir(rev_udir, list(reversed(sets)), list(reversed(gids)), k=31)
            p4_rev = runners.CommandPlan(**{**p4.__dict__, "artifact_paths": (str(rev_udir),)})
            self.assertEqual(
                runners._verify_real_output(p4_rev, manifest, cdir, runners.directory_bytes([rev_udir]))[0],
                "parity_failed",
            )

            # N15 & N16: grm T4 with unitigs.fa present (right -> ok, wrong -> parity_failed, duplicate -> parity_failed).
            # Use a tiny 2-contig non-overlapping cohort so unitig FASTA is trivial to write accurately.
            u2_cdir = root / "u2_cohort"
            (u2_cdir / "assemblies").mkdir(parents=True)
            rng_u = synthetic.DeterministicRng(601)
            sa, sb = rng_u.random_dna(80), rng_u.random_dna(80)
            (u2_cdir / "assemblies" / "g0.fna").write_text(f">c0\n{sa}\n", encoding="ascii")
            (u2_cdir / "assemblies" / "g1.fna").write_text(f">c1\n{sb}\n", encoding="ascii")
            u2_manifest = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 1, "n_genomes": 2, "k": 31, "min_support": 2, "core_len": 80, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {"unitigs": {"graph_kmers": 100, "n_unitigs": 2}},
                "genomes": [
                    {"genome": "g0", "fasta": "assemblies/g0.fna", "assembly_truth": {"distinct_kmers_min1": 50}},
                    {"genome": "g1", "fasta": "assemblies/g1.fna", "assembly_truth": {"distinct_kmers_min1": 50}},
                ],
            }
            p4_fa = runners.build_command_plan("grm", "T4", u2_cdir, root / "work_u2", k=31, cohort_manifest=u2_manifest)
            fa_dir = pathlib.Path(p4_fa.artifact_paths[0])
            fa_dir.mkdir(parents=True, exist_ok=True)
            (fa_dir / "unitigs.fa").write_text(f">u0\n{sa}\n>u1\n{sb}\n", encoding="ascii")
            self.assertEqual(runners._verify_real_output(p4_fa, u2_manifest, u2_cdir, 200)[0], "ok")
            (fa_dir / "unitigs.fa").write_text(f">u0\n{sa}\n", encoding="ascii")
            self.assertEqual(runners._verify_real_output(p4_fa, u2_manifest, u2_cdir, 100)[0], "parity_failed")
            (fa_dir / "unitigs.fa").write_text(f">u0\n{sa}\n>u1\n{sa}\n", encoding="ascii")
            self.assertEqual(runners._verify_real_output(p4_fa, u2_manifest, u2_cdir, 200)[0], "parity_failed")

    def test_verify_real_output_all_outside_tools_and_dumpers(self):
        # Covers Finding 5, F38, N20..N34, N43, N46, N47, N51..N53, Finding 19 across all 8 outside tools.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=3, k=15, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=1, plasmid_len=100,
                read_coverage=8.0, read_length=50, insert_size=90, error_rate=0.01,
            )
            genomes = manifest["genomes"]
            space = parity.KmerSpace(15)

            # Direct tests of _looks_like_text_kmer_dump (N33, N34).
            not_dump_fa = root / "regular.fa"
            not_dump_fa.write_text(">contig_1\nACGTACGTACGTACG\n", encoding="ascii")
            self.assertFalse(runners._looks_like_text_kmer_dump(not_dump_fa))
            not_dump_txt = root / "words.tsv"
            not_dump_txt.write_text("hello 5\n", encoding="ascii")
            self.assertFalse(runners._looks_like_text_kmer_dump(not_dump_txt))
            not_dump_cnt = root / "badcnt.tsv"
            not_dump_cnt.write_text("ACGTACGTACGTACG notanumber\n", encoding="ascii")
            self.assertFalse(runners._looks_like_text_kmer_dump(not_dump_cnt))
            good_fa_dump = root / "good_dump.fa"
            good_fa_dump.write_text(">5\nACGTACGTACGTACG\n", encoding="ascii")
            self.assertTrue(runners._looks_like_text_kmer_dump(good_fa_dump))
            good_tsv_dump = root / "good_dump.tsv"
            good_tsv_dump.write_text("ACGTACGTACGTACG\t5\n", encoding="ascii")
            self.assertTrue(runners._looks_like_text_kmer_dump(good_tsv_dump))

            # Staging check (N43): plain FASTA becomes valid gzip; pre-gzipped FASTA is not double-gzipped.
            gdata = runners.stage_grm_data_dir(cdir, manifest, root / "staged_grm", "sp")
            staged0 = gdata / "fasta" / f"{genomes[0]['genome']}.fna.gz"
            raw0 = staged0.read_bytes()
            self.assertEqual(raw0[:2], b"\x1f\x8b")
            self.assertEqual(gzip.decompress(raw0), (cdir / genomes[0]["fasta"]).read_bytes())

            # List materialization checks (N46, N47, Finding 19) and plan flag checks (N51, N52, N53).
            p_kmc1 = runners.build_command_plan("kmc3", "T1", cdir, root / "w", k=15, cohort_manifest=manifest)
            p_kmc2 = runners.build_command_plan("kmc3", "T2", cdir, root / "w", k=15, cohort_manifest=manifest)
            self.assertIn("-fm", p_kmc1.steps[0])
            self.assertIn("-fq", p_kmc2.steps[0])
            self.assertTrue(any(a.startswith("@") and a.endswith("kmc_fof.txt") for a in p_kmc2.steps[0]))
            self.assertFalse(any(a.startswith("@") for a in p_kmc1.steps[0]))
            p_gg4 = runners.build_command_plan("ggcat", "T4", cdir, root / "w", k=15, cohort_manifest=manifest)
            p_gg5 = runners.build_command_plan("ggcat", "T5", cdir, root / "w", k=15, cohort_manifest=manifest)
            self.assertTrue(p_gg4.steps[0][p_gg4.steps[0].index("-l") + 1].endswith("assemblies.fof"))
            self.assertTrue(p_gg5.steps[0][p_gg5.steps[0].index("-l") + 1].endswith("reads.fof"))
            lists = runners.materialize_run_lists(p_kmc2, manifest, cdir)
            r_lines = lists["reads.fof"].read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(r_lines), 6)
            self.assertEqual(len(set(r_lines)), 6)
            kmc_lines = lists["kmc_fof.txt"].read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(kmc_lines), 2)
            self.assertNotEqual(kmc_lines[0], kmc_lines[1])
            asm_kt_lines = lists["assemblies.kmtricks.fof"].read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(asm_kt_lines), 3)
            for ln, g in zip(asm_kt_lines, genomes):
                self.assertEqual(ln, f"{g['genome']} : {(cdir / g['fasta']).resolve()}")

            # Unitig tools (bcalm2, cuttlefish2, ggcat T4) with right, wrong, and empty outputs (N20, N22).
            u_cdir = root / "u_only"
            (u_cdir / "assemblies").mkdir(parents=True)
            rng_u = synthetic.DeterministicRng(602)
            s0, s1 = rng_u.random_dna(80), rng_u.random_dna(80)
            (u_cdir / "assemblies" / "g0.fna").write_text(f">u0\n{s0}\n", encoding="ascii")
            (u_cdir / "assemblies" / "g1.fna").write_text(f">u1\n{s1}\n", encoding="ascii")
            u_manifest = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 1, "n_genomes": 2, "k": 15, "min_support": 2, "core_len": 80, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {"unitigs": {"graph_kmers": 132, "n_unitigs": 2}},
                "genomes": [
                    {"genome": "g0", "fasta": "assemblies/g0.fna", "assembly_truth": {"distinct_kmers_min1": 66}},
                    {"genome": "g1", "fasta": "assemblies/g1.fna", "assembly_truth": {"distinct_kmers_min1": 66}},
                ],
            }
            for tool in ("bcalm2", "cuttlefish2", "ggcat"):
                plan_u = runners.build_command_plan(tool, "T4", u_cdir, root / f"w_{tool}", k=15, cohort_manifest=u_manifest)
                out_fa = pathlib.Path(plan_u.artifact_paths[0])
                out_fa.parent.mkdir(parents=True, exist_ok=True)
                out_fa.write_text(f">u0\n{s0}\n>u1\n{s1}\n", encoding="ascii")
                self.assertEqual(runners._verify_real_output(plan_u, u_manifest, u_cdir, out_fa.stat().st_size)[0], "ok", tool)
                out_fa.write_text(f">u0\n{s0}\n", encoding="ascii")
                self.assertEqual(runners._verify_real_output(plan_u, u_manifest, u_cdir, out_fa.stat().st_size)[0], "parity_failed", tool)
                out_fa.write_bytes(b"")
                self.assertEqual(runners._verify_real_output(plan_u, u_manifest, u_cdir, 1)[0], "failed_empty_output", tool)

            # External counters (jellyfish, kmc3, fastk) across T1 and T2 using real companion dumpers
            # (catches F38, N23, N24, N25, N28, N29, N30, N31, N32).
            ref_t1 = parity.count_file(cdir / genomes[0]["fasta"], k=15, min_abundance=1)
            ref_t2_min1 = parity.count_files(
                [cdir / genomes[0]["reads_r1"], cdir / genomes[0]["reads_r2"]], k=15, min_abundance=1
            )
            ref_t2 = parity.count_files(
                [cdir / genomes[0]["reads_r1"], cdir / genomes[0]["reads_r2"]], k=15, min_abundance=2
            )
            self.assertLess(ref_t2.distinct_kept, ref_t2.distinct_all)
            self.assertLess(ref_t2.distinct_kept, ref_t2_min1.distinct_kept)
            t1_tsv = "".join(f"{space.decode(km)}\t{cnt}\n" for km, cnt in sorted(ref_t1.counts.items()))
            t2_min1_tsv = "".join(f"{space.decode(km)}\t{cnt}\n" for km, cnt in sorted(ref_t2_min1.counts.items()))
            t2_tsv = "".join(f"{space.decode(km)}\t{cnt}\n" for km, cnt in sorted(ref_t2.counts.items()))

            # Stand-in jellyfish requiring '-c' on dump (catches N29).
            jf_stub = _write_exec_script(
                root / "bins" / "jellyfish",
                """import pathlib, sys
args = sys.argv[1:]
if args and args[0] == 'dump':
    if '-c' not in args:
        sys.exit(2)
    jf = pathlib.Path(args[-1])
    print((jf.parent / 'hidden.tsv').read_text(encoding='utf-8'), end='')
    sys.exit(0)
sys.exit(0)
""",
            )
            for wl, dump_text, ref_obj in (("T1", t1_tsv, ref_t1), ("T2", t2_min1_tsv, ref_t2_min1)):
                p_jf = runners.build_command_plan("jellyfish", wl, cdir, root / f"w_jf_{wl}", k=15, binary_override=str(jf_stub), cohort_manifest=manifest)
                jf_out = pathlib.Path(p_jf.artifact_paths[0])
                jf_out.parent.mkdir(parents=True, exist_ok=True)
                jf_out.write_bytes(b"\x00JFBIN\x00" * 16)
                (jf_out.parent / "hidden.tsv").write_text(dump_text, encoding="utf-8")
                # N28: invalid binary file named dump.tsv must be ignored (not parsed).
                (jf_out.parent / "dump.tsv").write_bytes(b"\x00NOT_A_DUMP\x00")
                st_j, rep_j, obs_j = runners._verify_real_output(p_jf, manifest, cdir, jf_out.stat().st_size)
                self.assertEqual(st_j, "ok", (wl, rep_j))
                self.assertEqual(obs_j, ref_obj.distinct_kept)

                # N24: same k-mer set with 1 count +1 -> parity_failed (set ok, abundance fail).
                lines = dump_text.splitlines()
                km0, cnt0 = lines[0].split("\t")
                (jf_out.parent / "hidden.tsv").write_text(
                    "\n".join([f"{km0}\t{int(cnt0) + 1}", *lines[1:]]) + "\n", encoding="utf-8"
                )
                st_jb, rep_jb, _ = runners._verify_real_output(p_jf, manifest, cdir, jf_out.stat().st_size)
                self.assertEqual(st_jb, "parity_failed")
                self.assertTrue(rep_jb["set"]["ok"])
                self.assertFalse(rep_jb["abundance"]["ok"])

                # N25: drop 2 k-mers -> parity_failed and observed_kmers == distinct_kept - 2.
                (jf_out.parent / "hidden.tsv").write_text("\n".join(lines[2:]) + "\n", encoding="utf-8")
                st_jd, _, obs_jd = runners._verify_real_output(p_jf, manifest, cdir, jf_out.stat().st_size)
                self.assertEqual(st_jd, "parity_failed")
                self.assertEqual(obs_jd, ref_obj.distinct_kept - 2)

            # Stand-in kmc_tools (good and failing-after-writing, catches N32) + Tabex (with header & '=', catches N30, N31).
            tool_bin_dir = root / "dumper_bins"
            _write_exec_script(
                tool_bin_dir / "kmc_tools",
                """import pathlib, sys
prefix = pathlib.Path(sys.argv[2])
out_path = pathlib.Path(sys.argv[4])
out_path.write_text((prefix.parent / 'hidden_kmc.tsv').read_text(encoding='utf-8'), encoding='utf-8')
if (prefix.parent / 'fail_kmc_tools').exists():
    sys.exit(1)
""",
            )
            _write_exec_script(
                tool_bin_dir / "Tabex",
                """import pathlib, sys
ktab = pathlib.Path(sys.argv[1])
print('FastK Tabex header line without equals')
for ln in (ktab.parent / 'hidden_fastk.tsv').read_text(encoding='utf-8').splitlines():
    km, cnt = ln.split('\\t')
    print(f'{km}: = {min(int(cnt), 255)}')
""",
            )
            old_path = os.environ.get("PATH", "")
            os.environ["PATH"] = f"{tool_bin_dir}{os.pathsep}{old_path}"
            try:
                for wl, dump_text in (("T1", t1_tsv), ("T2", t2_tsv)):
                    p_kmc = runners.build_command_plan("kmc3", wl, cdir, root / f"w_kmc_{wl}", k=15, cohort_manifest=manifest)
                    for ap in p_kmc.artifact_paths:
                        p = pathlib.Path(ap)
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b"\x00KMCBIN\x00" * 8)
                    out_dir = pathlib.Path(p_kmc.work_dir) / "out"
                    (out_dir / "hidden_kmc.tsv").write_text(dump_text, encoding="utf-8")
                    self.assertEqual(runners._verify_real_output(p_kmc, manifest, cdir, 128)[0], "ok", wl)
                    # N32: failing kmc_tools must NOT trust the written dump -> unchecked.
                    (out_dir / "fail_kmc_tools").write_text("1", encoding="utf-8")
                    self.assertEqual(runners._verify_real_output(p_kmc, manifest, cdir, 128)[0], "unchecked", wl)

                    p_fk = runners.build_command_plan("fastk", wl, cdir, root / f"w_fk_{wl}", k=15, cohort_manifest=manifest)
                    ktab = pathlib.Path(p_fk.artifact_paths[0])
                    ktab.parent.mkdir(parents=True, exist_ok=True)
                    ktab.write_bytes(b"\x00FASTK\x00" * 8)
                    (ktab.parent / "hidden_fastk.tsv").write_text(dump_text, encoding="utf-8")
                    self.assertEqual(runners._verify_real_output(p_fk, manifest, cdir, 128)[0], "ok", wl)
            finally:
                os.environ["PATH"] = old_path

            # ntCard (T1, T2) and kmtricks/ggcat (T3, T5): non-empty -> unchecked, never ok (N26, N27).
            for tool, wl in (("ntcard", "T1"), ("ntcard", "T2"), ("kmtricks", "T3"), ("kmtricks", "T5"), ("ggcat", "T3"), ("ggcat", "T5")):
                p_u = runners.build_command_plan(tool, wl, cdir, root / f"w_u_{tool}_{wl}", k=15, cohort_manifest=manifest)
                art = pathlib.Path(p_u.artifact_paths[0])
                if tool == "kmtricks":
                    art.mkdir(parents=True, exist_ok=True)
                    (art / "matrix.bin").write_bytes(b"\x00KMTRICKS\x00")
                else:
                    art.parent.mkdir(parents=True, exist_ok=True)
                    art.write_bytes(b"F0\t100\n")
                st_u, rep_u, _ = runners._verify_real_output(p_u, manifest, cdir, 64)
                self.assertEqual(st_u, "unchecked", (tool, wl))
                self.assertIsNone(rep_u["ok"])
                self.assertFalse(rep_u["checked"])
                self.assertEqual(runners._verify_real_output(p_u, manifest, cdir, 0)[0], "failed_empty_output", (tool, wl))

            # Finding 19: strict kmtricks stand-in verifies T3 receives 'id : path' and T5 'id : r1 ; r2'.
            kt_stub = _write_exec_script(
                root / "bins" / "kmtricks_strict",
                """import pathlib, sys
args = sys.argv[1:]
if args == ['--version']:
    print('kmtricks 1.3.0')
    sys.exit(0)
fof = pathlib.Path(args[args.index('--file') + 1])
rdir = pathlib.Path(args[args.index('--run-dir') + 1])
for ln in fof.read_text(encoding='utf-8').splitlines():
    assert ' : ' in ln, f'missing id : path separator in {ln!r}'
    gid, rest = ln.split(' : ', 1)
    assert gid.strip(), ln
    for part in rest.split(' ; '):
        p = pathlib.Path(part.strip())
        assert p.is_absolute() and p.is_file(), p
rdir.mkdir(parents=True, exist_ok=True)
(rdir / 'matrix.bin').write_bytes(b'\\x00KMTRICKS_OK\\x00')
""",
            )
            for wl in ("T3", "T5"):
                p_kt = runners.build_command_plan("kmtricks", wl, cdir, root / f"w_kt_run_{wl}", k=15, binary_override=str(kt_stub), cohort_manifest=manifest)
                rec_kt = runners.execute_case(p_kt, manifest, cdir, mode="real", skip_missing=False)
                self.assertEqual(rec_kt["status"], "unchecked", (wl, rec_kt))

    def test_stale_output_remake_and_mtime_rejection(self):
        # Covers Finding 1: clearing <work>/<case>/out before running AND rejecting outputs older than step start.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            u_cdir = root / "u_cohort"
            (u_cdir / "assemblies").mkdir(parents=True)
            rng_u = synthetic.DeterministicRng(707)
            s0, s1 = rng_u.random_dna(80), rng_u.random_dna(80)
            (u_cdir / "assemblies" / "g0.fna").write_text(f">u0\n{s0}\n", encoding="ascii")
            (u_cdir / "assemblies" / "g1.fna").write_text(f">u1\n{s1}\n", encoding="ascii")
            manifest = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 1, "n_genomes": 2, "k": 21, "min_support": 2, "core_len": 80, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {"unitigs": {"graph_kmers": 120, "n_unitigs": 2}},
                "genomes": [
                    {"genome": "g0", "fasta": "assemblies/g0.fna", "assembly_truth": {"distinct_kmers_min1": 60}},
                    {"genome": "g1", "fasta": "assemblies/g1.fna", "assembly_truth": {"distinct_kmers_min1": 60}},
                ],
            }
            good_bcalm = _write_exec_script(
                root / "bins" / "good_bcalm",
                f"""import pathlib, sys
args = sys.argv[1:]
if '-out' in args:
    out_fa = pathlib.Path(args[args.index('-out') + 1] + '.unitigs.fa')
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    out_fa.write_text('>u0\\n{s0}\\n>u1\\n{s1}\\n', encoding='ascii')
""",
            )
            noop_bcalm = _write_exec_script(root / "bins" / "noop_bcalm", "import sys\nsys.exit(0)\n")
            backdate_bcalm = _write_exec_script(
                root / "bins" / "backdate_bcalm",
                f"""import os, pathlib, sys
args = sys.argv[1:]
if '-out' in args:
    out_fa = pathlib.Path(args[args.index('-out') + 1] + '.unitigs.fa')
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    out_fa.write_text('>u0\\n{s0}\\n>u1\\n{s1}\\n', encoding='ascii')
    os.utime(out_fa, (946684800, 946684800))
""",
            )
            run_dir = root / "run"
            p_good = runners.build_command_plan("bcalm2", "T4", u_cdir, run_dir, k=21, binary_override=str(good_bcalm), cohort_manifest=manifest)
            rec1 = runners.execute_case(p_good, manifest, u_cdir, mode="real", skip_missing=False)
            self.assertEqual(rec1["status"], "ok")
            # Backdate the existing valid output to 1 Jan 2000, then re-run with a no-op stand-in.
            art = pathlib.Path(p_good.artifact_paths[0])
            os.utime(art, (946684800, 946684800))
            p_noop = runners.build_command_plan("bcalm2", "T4", u_cdir, run_dir, k=21, binary_override=str(noop_bcalm), cohort_manifest=manifest)
            rec2 = runners.execute_case(p_noop, manifest, u_cdir, mode="real", skip_missing=False)
            self.assertEqual(rec2["status"], "failed_empty_output")
            self.assertFalse(rec2["parity"]["ok"])

            # A stand-in that writes valid bytes with a year-2000 mtime is rejected as failed_stale_output.
            p_old = runners.build_command_plan("bcalm2", "T4", u_cdir, run_dir, k=21, binary_override=str(backdate_bcalm), cohort_manifest=manifest)
            rec3 = runners.execute_case(p_old, manifest, u_cdir, mode="real", skip_missing=False)
            self.assertEqual(rec3["status"], "failed_stale_output")
            self.assertFalse(rec3["parity"]["ok"])

    def test_grm_t3_and_t4_real_mode_end_to_end_timing_and_k_guard(self):
        # Covers Findings 2, 10, 11 and catches N40, N56.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=4, k=31, core_len=360, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )
            call_log = root / "grm_calls.log"
            full_grm = _write_exec_script(
                root / "bin" / "grm",
                f"""import json, pathlib, struct, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(args) + '\\n')
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
sp_dir = data_dir / 'species' / sp
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]

def write_mat(mdir, ref_mat, names):
    mdir.mkdir(parents=True, exist_ok=True)
    sp_k = parity.KmerSpace(ref_mat.k)
    words = (len(names) + 63) // 64
    p2i = {{m: i for i, m in enumerate(ref_mat.pattern_masks)}}
    by_p = [[] for _ in ref_mat.pattern_masks]
    for km, m in ref_mat.kmer_to_mask.items():
        by_p[p2i[m]].append(sp_k.mix(km))
    for lst in by_p:
        lst.sort()
    pb, sb, ob, kb = bytearray(), bytearray(), bytearray(), bytearray()
    off = 0
    for pid, m in enumerate(ref_mat.pattern_masks):
        for wi in range(words):
            pb.extend(struct.pack('<Q', (m >> (64 * wi)) & parity.MASK64))
        sb.extend(struct.pack('<I', m.bit_count()))
        ob.extend(struct.pack('<Q', off))
        for mv in by_p[pid]:
            kb.extend(struct.pack('<Q', mv))
        off += len(by_p[pid])
    ob.extend(struct.pack('<Q', off))
    (mdir / 'patterns.bin').write_bytes(pb)
    (mdir / 'support.bin').write_bytes(sb)
    (mdir / 'kmer_offsets.bin').write_bytes(ob)
    (mdir / 'kmers.bin').write_bytes(kb)
    (mdir / 'matrix.json').write_text(json.dumps({{
        'k': ref_mat.k, 'genomes': list(names), 'min_support': ref_mat.min_support,
        'n_patterns': ref_mat.n_patterns, 'kmers_distinct': ref_mat.kmers_distinct,
        'kmers_kept': ref_mat.kmers_kept, 'kmers_rare': ref_mat.kmers_rare,
        'kmers_core': ref_mat.kmers_core, 'kset_digests': [],
    }}), encoding='utf-8')

if 'count' in args:
    k = int(args[args.index('--k') + 1])
    space = parity.KmerSpace(k)
    kdir = sp_dir / 'ksets'
    kdir.mkdir(parents=True, exist_ok=True)
    for gid in gids:
        res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
        parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
        (kdir / f'{{gid}}.json').write_text(json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}), encoding='utf-8')
    (sp_dir / 'counted.json').write_text(json.dumps({{'k': k}}), encoding='utf-8')
elif 'matrix' in args:
    ms = int(args[args.index('--min-support') + 1])
    k = 31 if '--disk-sparse' in args else json.loads((sp_dir / 'counted.json').read_text(encoding='utf-8'))['k']
    sets = [set(parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1).counts) for gid in gids]
    write_mat(sp_dir / 'matrix', parity.build_reference_matrix(sets, k=k, min_support=ms), gids)
elif 'exp-input-build' in args:
    out_dir = pathlib.Path(args[args.index('--out') + 1])
    out_dir.mkdir(parents=True, exist_ok=True)
    space = parity.KmerSpace(31)
    sets = [set(parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=31, min_abundance=1).counts) for gid in gids]
    union_k = set().union(*sets)
    ordered_u = sorted(parity.compact_unitigs(union_k, k=31), key=lambda u: min(space.mix(km) for km in u))
    k2u = {{km: uid for uid, u in enumerate(ordered_u) for km in u}}
    u_sizes = [len(u) for u in ordered_u]
    held_sets, rows, th, tp = [], ['genome\\tunitigs_held\\tunitigs_in_part\\tkmers_without_unitig'], 0, 0
    for gid, gs in zip(gids, sets):
        cnts = {{}}
        for km in gs:
            cnts[k2u[km]] = cnts.get(k2u[km], 0) + 1
        held = {{uid for uid, c in cnts.items() if c == u_sizes[uid]}}
        part = sum(1 for uid, c in cnts.items() if c != u_sizes[uid])
        held_sets.append(held)
        th += len(held)
        tp += part
        rows.append(f'{{gid}}\\t{{len(held)}}\\t{{part}}\\t0')
    write_mat(out_dir / 'matrix', parity.build_reference_matrix(held_sets, k=16, min_support=2), gids)
    (out_dir / 'genomes.tsv').write_text('\\n'.join(rows) + '\\n', encoding='utf-8')
    (out_dir / 'build.json').write_text(json.dumps({{
        'kind': 'unitigs', 'graph_kmers': len(union_k), 'unitigs': len(ordered_u),
        'pairs_held': th, 'pairs_in_part': tp, 'kmers_without_unitig': 0,
    }}), encoding='utf-8')
""",
            )

            # Finding 10: invoke cli.py run with RELATIVE --grm-bin bin/grm from root cwd.
            old_cwd = os.getcwd()
            os.chdir(root)
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    rc = cli.main([
                        "run", "--cohort-dir", "cohort", "--out-dir", "out31",
                        "--workloads", "T1,T3,T4", "--tools", "grm", "--include-grm-variants",
                        "--k", "31", "--grm-bin", "bin/grm", "--fail-missing",
                    ])
            finally:
                os.chdir(old_cwd)
            self.assertEqual(rc, 0)
            doc31 = json.loads((root / "out31" / "bench.json").read_text(encoding="utf-8"))
            by_wv = {(r["workload"], r["variant"]): r for r in doc31["results"]}
            # Finding 2: T3 default and column-blocks-64 run count + matrix in timed steps and read ok/comparable.
            self.assertEqual(by_wv[("T3", "default")]["status"], "ok")
            self.assertTrue(by_wv[("T3", "default")]["comparable"])
            self.assertEqual(len(by_wv[("T3", "default")]["commands"]), 2)
            self.assertEqual(by_wv[("T3", "column-blocks-64")]["status"], "ok")
            self.assertEqual(by_wv[("T3", "disk-sparse-256")]["status"], "ok")
            # Finding 2: T4 at k=31 times count+matrix+exp-input-build, verifies parity, and reads not_comparable.
            t4_31 = by_wv[("T4", "default")]
            self.assertEqual(t4_31["status"], "not_comparable")
            self.assertFalse(t4_31["comparable"])
            self.assertTrue(t4_31["parity"]["ok"])
            self.assertTrue(t4_31["parity"]["checked"])
            self.assertEqual(len(t4_31["commands"]), 3)
            self.assertIn("unitig FASTA", t4_31["notes"])

            # Finding 11: at k=21, grm T4 is not_comparable and grm is NOT invoked for T4.
            call_log.write_text("", encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()):
                rc21 = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "out21"),
                    "--workloads", "T1,T4", "--tools", "grm", "--k", "21",
                    "--grm-bin", str(full_grm), "--fail-missing",
                ])
            self.assertEqual(rc21, 0)
            doc21 = json.loads((root / "out21" / "bench.json").read_text(encoding="utf-8"))
            t4_21 = {r["workload"]: r for r in doc21["results"]}["T4"]
            self.assertEqual(t4_21["status"], "not_comparable")
            self.assertFalse(t4_21["comparable"])
            self.assertIn("k = 31", t4_21["notes"])
            self.assertNotIn("exp-input-build", call_log.read_text(encoding="utf-8"))

            # Finding 11 & N40/N56: failing step 1 (count exits 3) stops before matrix and retains stderr_tail.
            fail_log = root / "fail_calls.log"
            fail_grm = _write_exec_script(
                root / "bin" / "fail_grm",
                f"""import sys
with open({str(fail_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.stderr.write('grm count error: simulated failure code 3\\n')
sys.exit(3)
""",
            )
            p_fail = runners.build_command_plan("grm", "T3", cdir, root / "w_fail", k=31, binary_override=str(fail_grm), cohort_manifest=manifest)
            rec_f = runners.execute_case(p_fail, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_f["status"], "failed_exit_3")
            self.assertIn("simulated failure code 3", rec_f["stderr_tail"] or "")
            self.assertEqual(len(fail_log.read_text(encoding="utf-8").splitlines()), 1)

    def test_relative_paths_in_failure_records_under_private_home_and_damaged_gzip_dumps(self):
        # Covers Finding 7 (relative paths in bench.json even under a private home dir) and
        # Finding 9 (damaged gzip dumps fail only that case instead of crashing the run).
        with tempfile.TemporaryDirectory() as tmp:
            # Construct a non-neutral home path dynamically so public_words never sees a literal.
            priv_root = pathlib.Path(tmp) / "home" / "alice" / "bench_run"
            cdir = priv_root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=60, n_plasmids=0, generate_reads=False,
            )
            genomes = manifest["genomes"]
            space = parity.KmerSpace(15)
            ref0 = parity.count_file(cdir / genomes[0]["fasta"], k=15, min_abundance=1)
            valid_tsv = "".join(f"{space.decode(km)}\t{cnt}\n" for km, cnt in sorted(ref0.counts.items()))
            good_gz = gzip.compress(valid_tsv.encode("utf-8"))

            # (a) Corrupt .kset (wrong magic) and cut patterns.bin under priv_root -> no absolute paths or "alice".
            p1 = runners.build_command_plan("grm", "T1", cdir, priv_root / "work", k=15, cohort_manifest=manifest)
            kdir = pathlib.Path(p1.artifact_paths[0])
            kdir.mkdir(parents=True, exist_ok=True)
            (kdir / f"{genomes[0]['genome']}.kset").write_bytes(b"BADMAGIC" + b"\x00" * 64)
            st1, rep1, _ = runners._verify_real_output(p1, manifest, cdir, 72)
            self.assertEqual(st1, "parity_failed")
            self.assertNotIn("alice", rep1["reason"])
            self.assertNotIn(str(priv_root), rep1["reason"])
            self.assertIn("<work>", rep1["reason"])

            p3 = runners.build_command_plan("grm", "T3", cdir, priv_root / "work", k=15, cohort_manifest=manifest)
            mdir = pathlib.Path(p3.artifact_paths[0])
            mdir.mkdir(parents=True, exist_ok=True)
            (mdir / "matrix.json").write_text(json.dumps({
                "k": 15, "genomes": [g["genome"] for g in genomes], "min_support": 2,
                "n_patterns": 1, "kmers_distinct": 10, "kmers_kept": 1, "kmers_rare": 0, "kmers_core": 9,
            }), encoding="utf-8")
            (mdir / "patterns.bin").write_bytes(b"\x01\x02")  # truncated!
            (mdir / "support.bin").write_bytes(b"\x00" * 4)
            (mdir / "kmer_offsets.bin").write_bytes(b"\x00" * 16)
            (mdir / "kmers.bin").write_bytes(b"\x00" * 8)
            st3, rep3, _ = runners._verify_real_output(p3, manifest, cdir, 64)
            self.assertEqual(st3, "parity_failed")
            self.assertNotIn("alice", rep3["reason"])
            self.assertIn("<work>", rep3["reason"])

            # (b) Damaged gzip dumps: truncated (EOFError), bad header (BadGzipFile), flipped payload (zlib.error).
            flipped_gz = bytearray(good_gz)
            flipped_gz[len(flipped_gz) // 2] ^= 0xFF
            damaged_payloads = (
                ("cut_eof", good_gz[: max(12, len(good_gz) // 2)]),
                ("bad_header", b"\x1f\x8b\x00\x00not_gzip_at_all"),
                ("bad_zlib", bytes(flipped_gz)),
            )
            results = []
            for tag, payload in damaged_payloads:
                stub = _write_exec_script(
                    priv_root / "bins" / f"jf_{tag}",
                    f"""import pathlib, sys
args = sys.argv[1:]
if '-o' in args:
    jf = pathlib.Path(args[args.index('-o') + 1])
    jf.parent.mkdir(parents=True, exist_ok=True)
    jf.write_bytes(b'\\x00JF\\x00')
    (jf.parent / 'dump.tsv.gz').write_bytes({payload!r})
""",
                )
                p = runners.build_command_plan("jellyfish", "T1", cdir, priv_root / f"w_{tag}", k=15, binary_override=str(stub), cohort_manifest=manifest)
                rec = runners.execute_case(p, manifest, cdir, mode="real", skip_missing=False)
                self.assertEqual(rec["status"], "parity_failed", tag)
                self.assertNotIn("alice", rec["parity"]["reason"])
                results.append(rec)

            # Sibling failing stderr mentioning full private home path is sanitized cleanly.
            err_stub = _write_exec_script(
                priv_root / "bins" / "err_grm",
                f"import sys\nsys.stderr.write('failed reading {str(priv_root / 'secret.fna')}\\n')\nsys.exit(2)\n",
            )
            p_err = runners.build_command_plan("grm", "T1", cdir, priv_root / "w_err", k=15, binary_override=str(err_stub), cohort_manifest=manifest)
            rec_err = runners.execute_case(p_err, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_err["status"], "failed_exit_2")
            self.assertNotIn("alice", rec_err["stderr_tail"] or "")
            results.append(rec_err)

            # Writing bench.json under priv_root with strict_hygiene=True MUST succeed with zero leaks.
            report = runners.build_bench_report(results, manifest, strict_hygiene=True)
            jpath, _ = runners.write_bench_outputs(priv_root / "out_report", report, strict_hygiene=True)
            raw_json = jpath.read_text(encoding="utf-8")
            self.assertNotIn("alice", raw_json)
            self.assertNotIn(str(priv_root), raw_json)

    def test_summarize_markdown_wall_times_1_to_3599_default_ok_only_and_zero_checked_exit(self):
        # Covers Findings 3, 15, 16 and catches N73, N92, N94, N95.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=4, k=15, min_support=3, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=0, generate_reads=False,
            )

            # N94: plan without --include-grm-variants keeps default variant alone.
            plan_json = root / "plan_def.json"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(
                    cli.main([
                        "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "pdef"),
                        "--workloads", "T3", "--tools", "grm", "--k", "15", "--json-out", str(plan_json),
                    ]),
                    0,
                )
            pdoc = json.loads(plan_json.read_text(encoding="utf-8"))
            self.assertEqual([c["variant"] for c in pdoc["cases"]], ["default"])

            # N95: run propagates cohort manifest min_support=3 into grm T3 command.
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(
                    cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "dry_ms3"),
                        "--workloads", "T3", "--tools", "grm", "--k", "15", "--dry-run",
                    ]),
                    0,
                )
            ms3_doc = json.loads((root / "dry_ms3" / "bench.json").read_text(encoding="utf-8"))
            mat_cmd = ms3_doc["results"][0]["commands"][1]
            self.assertEqual(mat_cmd[mat_cmd.index("--min-support") + 1], "3")

            # Finding 3: summarize succeeds on wall times across 1.000 to 3599.999 s!
            wall_samples = [1.000, 1.100, 1.234, 2.567, 9.999, 10.123, 12.345, 99.999, 123.456, 562.123, 999.999, 1234.567, 3599.999]
            rows = []
            for idx, wsec in enumerate(wall_samples):
                rows.append({
                    "workload": "T1", "tool": "grm", "variant": f"v{idx}", "k": 15, "min_abundance": 1,
                    "threads": 4, "mem_gb": 8, "cohort_genomes": 4, "mode": "real", "comparable": True,
                    "synthetic_placeholder": False, "provenance": {"binary_sha256": "a" * 64},
                    "commands": [["grm"]], "status": "ok",
                    "timing": {"wall_seconds": wsec, "user_seconds": wsec, "sys_seconds": 0.1, "max_rss_kb": 4096, "exit_status": 0},
                    "disk": {"peak_temp_bytes": 100, "final_artifact_bytes": 1000, "peak_total_bytes": 1100, "kmers_counted": 100, "bytes_per_kmer": 10.123},
                    "parity": {"ok": True, "checked": True, "self_check": False}, "self_check_ok": None, "stderr_tail": None, "notes": "ok",
                })
            # Add non-ok, not_comparable, and mock rows to test Finding 15 + N73.
            rows.append({**rows[0], "tool": "ntcard", "variant": "u0", "status": "unchecked", "parity": {"ok": None, "checked": False, "self_check": False}})
            rows.append({**rows[0], "tool": "kmc3", "variant": "f0", "status": "parity_failed", "parity": {"ok": False, "checked": True, "self_check": False}})
            rows.append({**rows[0], "tool": "grm", "workload": "T2", "variant": "nc0", "comparable": False, "status": "not_comparable", "parity": {"ok": None, "checked": False, "self_check": False}})
            rows.append({**rows[0], "tool": "fastk", "variant": "m0", "mode": "mock_self_check", "synthetic_placeholder": True, "status": "ok", "self_check_ok": True, "parity": {"ok": True, "self_check": True}})
            rows.append({**rows[0], "tool": "fastk", "variant": "m1", "mode": "mock_self_check", "synthetic_placeholder": True, "status": "self_check_failed", "self_check_ok": False, "parity": {"ok": False, "self_check": True}})

            in_json = root / "combined_bench.json"
            in_json.write_text(json.dumps({"format": runners.BENCH_FORMAT, "cohort_summary": {}, "results": rows}), encoding="utf-8")
            sum_tsv = root / "sum.tsv"
            sum_md = root / "sum.md"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_sum = cli.main(["summarize", "--inputs", str(in_json), "--tsv-out", str(sum_tsv), "--md-out", str(sum_md)])
            self.assertEqual(rc_sum, 0)
            tsv_lines = sum_tsv.read_text(encoding="utf-8").splitlines()
            md_text = sum_md.read_text(encoding="utf-8")
            # Finding 15: default comparison keeps ONLY the 13 real comparable ok rows.
            self.assertEqual(len(tsv_lines), 1 + len(wall_samples))
            self.assertEqual(len(runners.filter_real_comparable_results(rows)), len(wall_samples))
            self.assertNotIn("unchecked`", md_text)
            self.assertNotIn("parity_failed", md_text)
            self.assertIn("1 unchecked", md_text)
            self.assertIn("1 failed", md_text)
            self.assertIn("1 not_comparable", md_text)
            self.assertIn("2 non-real", md_text)

            # With --include-mock --include-non-ok, mock rows render self_check_pass and self_check_fail (N73).
            md_all = runners.render_summary_markdown(rows, include_mock=True, include_not_comparable=True, include_non_ok=True)
            self.assertIn("self_check_pass", md_all)
            self.assertIn("self_check_fail", md_all)
            self.assertEqual(runners.scan_markdown_for_leaks(md_all), [])

            # Sweep 1,000 wall times across 1.000..3599.999 directly through scan_markdown_for_leaks -> 0 false alarms.
            md_sweep_lines = [
                "| Workload | Tool | Variant | Mode | Status | Wall (s) | Max RSS (KB) | Artifact (B) | B/k-mer | Parity |",
                "| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |",
            ]
            for i in range(1000):
                w = 1.000 + i * 3.599
                md_sweep_lines.append(f"| T1 | `grm` | `default` | `real` | ok | {w:.3f} | 4096 | 1000 | 9.21 | pass |")
            self.assertEqual(runners.scan_markdown_for_leaks("\n".join(md_sweep_lines) + "\n"), [])

            # N92: summarize rejects a leaked genome ID in Markdown/TSV non-numeric column.
            bad_rows = [{**rows[0], "variant": f"{9999901}.{12345}"}]
            bad_json = root / "bad_bench.json"
            bad_json.write_text(json.dumps({"format": runners.BENCH_FORMAT, "cohort_summary": {}, "results": bad_rows}), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "failed hygiene scan"):
                cli.main(["summarize", "--inputs", str(bad_json)])

            # Finding 16: cli.py run in real mode exits 1 when zero cases were parity-checked and prints counts.
            nt_stub = _write_exec_script(
                root / "bins" / "ntcard",
                """import pathlib, sys
args = sys.argv[1:]
if '-p' in args:
    p = pathlib.Path(args[args.index('-p') + 1] + '_k15.hist')
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text('F0\\t100\\n', encoding='ascii')
""",
            )
            old_path = os.environ.get("PATH", "")
            os.environ["PATH"] = f"{root / 'bins'}{os.pathsep}{old_path}"
            buf = io.StringIO()
            try:
                with contextlib.redirect_stdout(buf):
                    rc_zero = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "zero_checked"),
                        "--workloads", "T1", "--tools", "ntcard", "--k", "15", "--fail-missing",
                    ])
            finally:
                os.environ["PATH"] = old_path
            self.assertEqual(rc_zero, 1)
            self.assertIn("checked=0, unchecked=1", buf.getvalue())

    def test_hygiene_scan_cohort_ids_in_run_paths_and_json_numbers(self):
        # Covers Finding 12, R2 (runtime-built synthetic unassigned IDs/accessions) and catches N58, N62, N64..N69.
        syn_id = f"{9999905}.{54321}"
        short_syn = f"{9999902}.{34}"
        bp4 = "".join(("PRJ", "NZ", str(9990 + 1)))
        # Path forms: before .fna, before _, after /.
        self.assertIn("bvbrc_id_shape", runners.scan_for_leaks(f"assemblies/{syn_id}.fna"))
        self.assertIn("bvbrc_id_shape", runners.scan_for_leaks(f"reads/{syn_id}_R1.fastq"))
        self.assertIn("bvbrc_id_shape", runners.scan_for_leaks(f"{syn_id}_core_0"))
        self.assertIn("bvbrc_id_shape", runners.scan_for_leaks(f"assemblies/{short_syn}.fna"))
        self.assertIn("bvbrc_id_shape", runners.scan_for_leaks(f"reads/{short_syn}_R1.fastq"))
        self.assertIn("known_genome_id", runners.scan_for_leaks("assemblies/custom_id_9.fna", forbidden_ids={"custom_id_9"}))
        self.assertIn("known_genome_id", runners.scan_for_leaks("reads/custom_id_9_R1.fastq", forbidden_ids={"custom_id_9"}))

        # N58 & N68: short context-word ID (1-2 digit suffix).
        self.assertIn("bvbrc_id_shape", runners.scan_for_leaks(f"genome_id: {short_syn}"))
        # N62: 4-digit BioProject accession (built at runtime from unassigned prefix/range).
        self.assertIn("bioproject_accession", runners.scan_for_leaks(f"study {bp4}"))

        # Numeric ID in JSON float value (non-metric key or list) caught; normal metric floats allowed.
        self.assertIn("bvbrc_id_shape", runners.scan_json_for_leaks({"genome": float(syn_id)}))
        self.assertIn("bvbrc_id_shape", runners.scan_json_for_leaks({"items": [float(syn_id)]}))
        self.assertIn("bvbrc_id_shape", runners.scan_json_for_leaks({"genome_id": float(short_syn)}))
        self.assertIn("known_genome_id", runners.scan_json_for_leaks({"wall_seconds": float(syn_id)}, forbidden_ids={syn_id}))
        self.assertEqual(runners.scan_json_for_leaks({"wall_seconds": 123.456, "bytes_per_kmer": 9.21}), [])

        # N66: JSON dict key scanned.
        self.assertIn("bvbrc_id_shape", runners.scan_json_for_leaks({syn_id: "ok"}))
        # N64 & N65: TSV numeric column containing non-numeric text and TSV header scanned.
        self.assertIn("bvbrc_id_shape", runners.scan_tsv_for_leaks(f"workload\twall_seconds\nT1\t{syn_id} extra\n"))
        self.assertIn("bvbrc_id_shape", runners.scan_tsv_for_leaks(f"workload\t{syn_id}\nT1\t1.0\n"))

        # Finding 12 & N69: cohort genome IDs passed automatically to build_bench_report / write_bench_outputs / run.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_custom"
            (cdir / "assemblies").mkdir(parents=True)
            rng = synthetic.DeterministicRng(818)
            s0, s1 = rng.random_dna(100), rng.random_dna(100)
            (cdir / "assemblies" / "isolate_alpha.fna").write_text(f">c0\n{s0}\n", encoding="ascii")
            (cdir / "assemblies" / "isolate_beta.fna").write_text(f">c1\n{s1}\n", encoding="ascii")
            manifest = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 1, "n_genomes": 2, "k": 15, "min_support": 2, "core_len": 100, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {"assembly_matrix": {"kmers_kept": 0}},
                "genomes": [
                    {"genome": "isolate_alpha", "fasta": "assemblies/isolate_alpha.fna", "assembly_truth": {"distinct_kmers_min1": 86}},
                    {"genome": "isolate_beta", "fasta": "assemblies/isolate_beta.fna", "assembly_truth": {"distinct_kmers_min1": 86}},
                ],
            }
            (cdir / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
            # Clean cli.py run passes because _display_commands neutralizes sample genome IDs.
            with contextlib.redirect_stdout(io.StringIO()):
                rc = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "out_clean"),
                    "--workloads", "T1", "--tools", "kmc3", "--k", "15", "--dry-run",
                ])
            self.assertEqual(rc, 0)
            self.assertNotIn("isolate_alpha", (root / "out_clean" / "bench.json").read_text(encoding="utf-8"))

            # A record leaking a cohort ID is rejected by build_bench_report even without explicit forbidden_ids.
            plan = runners.build_command_plan("kmc3", "T1", cdir, root / "work", k=15, cohort_manifest=manifest)
            rec = runners.execute_case(plan, manifest, cdir, mode="dry-run")
            bad_rec = {**rec, "notes": "leaked assemblies/isolate_alpha.fna"}
            with self.assertRaisesRegex(ValueError, "known_genome_id"):
                runners.build_bench_report([bad_rec], manifest, strict_hygiene=True)

    def test_corrupt_step_time_fails_single_case_without_aborting_run(self):
        # Covers R4 and kills Y18..Y37: a damaged step.time fails ONLY that case cleanly while sibling
        # cases succeed, preserving disk/bytes_per_kmer, sanitized stderr_tail, checked/self_check/
        # check_type, full error detail, and scrubbed grm_data_dir paths and cohort genome IDs.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=60, n_plasmids=0, generate_reads=False,
            )
            g0_id = manifest["genomes"][0]["genome"]
            g0_kmers = int(manifest["genomes"][0]["assembly_truth"]["distinct_kmers_min1"])
            self.assertGreater(g0_kmers, 0)
            good_grm = _write_exec_script(
                root / "bins" / "good_grm",
                f"""import json, pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
k = int(args[args.index('--k') + 1])
space = parity.KmerSpace(k)
kdir = data_dir / 'species' / sp / 'ksets'
kdir.mkdir(parents=True, exist_ok=True)
gids = [ln.strip() for ln in (data_dir / 'species' / sp / 'genomes.txt').read_text().splitlines() if ln.strip()]
for gid in gids:
    res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
    parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
    (kdir / f'{{gid}}.json').write_text(
        json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}),
        encoding='utf-8',
    )
""",
            )
            # Stand-in jellyfish unlinks step.time (already opened by /usr/bin/time) and writes corrupt bytes.
            corrupt_jf = _write_exec_script(
                root / "bins" / "jellyfish",
                """import pathlib, sys
args = sys.argv[1:]
if args == ['--version']:
    print('jellyfish 2.3.0')
    sys.exit(0)
if '-o' in args:
    jf = pathlib.Path(args[args.index('-o') + 1])
    jf.parent.mkdir(parents=True, exist_ok=True)
    jf.write_bytes(b'\\x00JF\\x00')
    sys.stderr.write('jellyfish notice: timing glitch\\n')
    tf = pathlib.Path('step.time')
    if tf.exists():
        tf.unlink()
    tf.write_text('Elapsed (wall clock) time (h:mm:ss or m:ss): corrupt_not_a_time\\n', encoding='utf-8')
""",
            )
            old_path = os.environ.get("PATH", "")
            os.environ["PATH"] = f"{root / 'bins'}{os.pathsep}{old_path}"
            run_buf = io.StringIO()
            try:
                out_dir = root / "out_r4"
                with contextlib.redirect_stdout(run_buf):
                    rc = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                        "--workloads", "T1", "--tools", "grm,jellyfish", "--k", "15",
                        "--grm-bin", str(good_grm), "--fail-missing",
                    ])
            finally:
                os.environ["PATH"] = old_path

            self.assertEqual(rc, 1)
            self.assertIn("checked=2, unchecked=0, failed=1", run_buf.getvalue())
            doc = json.loads((out_dir / "bench.json").read_text(encoding="utf-8"))
            by_tool = {r["tool"]: r for r in doc["results"]}
            self.assertEqual(by_tool["grm"]["status"], "ok")
            self.assertTrue(by_tool["grm"]["parity"]["ok"])

            jf_rec = by_tool["jellyfish"]
            self.assertEqual(jf_rec["status"], "failed_time_parse")
            self.assertIsNone(jf_rec["timing"])
            self.assertEqual(jf_rec["parity"]["kind"], "time_parse_error")
            self.assertEqual(jf_rec["parity"]["check_type"], "real_tool_output")
            self.assertIs(jf_rec["parity"]["self_check"], False)
            self.assertIs(jf_rec["parity"]["ok"], False)
            self.assertIs(jf_rec["parity"]["checked"], True)
            self.assertIn("corrupt step.time:", jf_rec["parity"]["reason"])
            self.assertIn("unrecognized elapsed time format", jf_rec["parity"]["reason"])
            self.assertIn("corrupt_not_a_time", jf_rec["parity"]["reason"])
            self.assertIsInstance(jf_rec["disk"], dict)
            self.assertEqual(jf_rec["disk"]["final_artifact_bytes"], 4)
            self.assertEqual(jf_rec["disk"]["kmers_counted"], g0_kmers)
            self.assertIsNotNone(jf_rec["disk"]["bytes_per_kmer"])
            self.assertAlmostEqual(jf_rec["disk"]["bytes_per_kmer"], round(4 / g0_kmers, 6), places=6)
            self.assertGreaterEqual(jf_rec["disk"]["peak_temp_bytes"], 0)
            self.assertGreaterEqual(jf_rec["disk"]["peak_total_bytes"], 4)
            self.assertEqual(jf_rec["stderr_tail"], "jellyfish notice: timing glitch")

            # Confirm summary.tsv marks failed_time_parse as real parity_ok=false and self_check_ok="".
            tsv_rows = [ln.split("\t") for ln in (out_dir / "summary.tsv").read_text(encoding="utf-8").splitlines()[1:]]
            tool_idx = runners.TSV_COLUMNS.index("tool")
            par_idx = runners.TSV_COLUMNS.index("parity_ok")
            sc_idx = runners.TSV_COLUMNS.index("self_check_ok")
            jf_tsv = next(r for r in tsv_rows if r[tool_idx] == "jellyfish")
            self.assertEqual(jf_tsv[par_idx], "false")
            self.assertEqual(jf_tsv[sc_idx], "")

            # Y22 & Y24: separate grm_data_dir path and cohort genome ID in step.time and stderr are
            # relativized to <work> and <genome_0> (preserving the error detail rather than redacting it).
            sep_grm_data = (root / "isolated_grm_data").resolve()
            grm_time_err = _write_exec_script(
                root / "bins_grm_err" / "grm_err",
                f"""import pathlib, sys
sep = {str(sep_grm_data)!r}
gid = {g0_id!r}
sys.stderr.write(f'error staging {{sep}}/species/synthetic_sp/ksets/{{gid}}.kset\\n')
tf = pathlib.Path('step.time')
if tf.exists():
    tf.unlink()
tf.write_text(f'Elapsed (wall clock) time (h:mm:ss or m:ss): {{sep}}/species/{{gid}}\\n', encoding='utf-8')
""",
            )
            p_grm = runners.build_command_plan(
                "grm", "T1", cdir, root / "w_grm_time_err", k=15,
                binary_override=str(grm_time_err), cohort_manifest=manifest,
            )
            p_grm_sep = dataclasses.replace(p_grm, grm_data_dir=str(sep_grm_data))
            rec_grm_err = runners.execute_case(p_grm_sep, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_grm_err["status"], "failed_time_parse")
            self.assertNotIn(str(sep_grm_data), rec_grm_err["parity"]["reason"])
            self.assertNotIn(g0_id, rec_grm_err["parity"]["reason"])
            self.assertNotIn("redacted by hygiene scan", rec_grm_err["parity"]["reason"])
            self.assertIn("<work>/species/<genome_0>", rec_grm_err["parity"]["reason"])
            self.assertIsNotNone(rec_grm_err["stderr_tail"])
            self.assertNotIn(str(sep_grm_data), rec_grm_err["stderr_tail"])
            self.assertNotIn(g0_id, rec_grm_err["stderr_tail"])
            self.assertIn("<work>/species/synthetic_sp/ksets/<genome_0>.kset", rec_grm_err["stderr_tail"])
            self.assertEqual(runners.scan_json_for_leaks(rec_grm_err, forbidden_ids=[g0_id]), [])

            # Damaged step.time containing a leak token in its malformed line is redacted cleanly (Y25, Y26).
            leak_syn = f"{9999909}.{12345}"
            leak_jf = _write_exec_script(
                root / "bins_leak" / "jellyfish",
                f"""import pathlib, sys
args = sys.argv[1:]
if args == ['--version']:
    print('jellyfish 2.3.0')
    sys.exit(0)
if '-o' in args:
    jf = pathlib.Path(args[args.index('-o') + 1])
    jf.parent.mkdir(parents=True, exist_ok=True)
    jf.write_bytes(b'\\x00JF\\x00')
    tf = pathlib.Path('step.time')
    if tf.exists():
        tf.unlink()
    tf.write_text('Elapsed (wall clock) time (h:mm:ss or m:ss): {leak_syn}\\n', encoding='utf-8')
""",
            )
            p_leak = runners.build_command_plan(
                "jellyfish", "T1", cdir, root / "w_leak_time", k=15, binary_override=str(leak_jf), cohort_manifest=manifest
            )
            rec_leak = runners.execute_case(p_leak, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_leak["status"], "failed_time_parse")
            self.assertNotIn(leak_syn, rec_leak["parity"]["reason"])
            self.assertEqual(rec_leak["parity"]["reason"], "corrupt step.time: [time parse error redacted by hygiene scan]")
            self.assertEqual(runners.scan_json_for_leaks(rec_leak), [])

    def test_stale_dump_mtime_guard_and_pre_run_dump_cleanup(self):
        # Covers X14 (direct dump mtime guard at runners.py:1903) and
        # X09 (pre-run removal of verify_*_dump.tsv at runners.py:2150, independent of X14).
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=60, n_plasmids=0, generate_reads=False,
            )
            genomes = manifest["genomes"]
            space = parity.KmerSpace(15)
            ref0 = parity.count_file(cdir / genomes[0]["fasta"], k=15, min_abundance=1)
            valid_tsv = "".join(f"{space.decode(km)}\t{cnt}\n" for km, cnt in sorted(ref0.counts.items()))

            # X14: artifact mer_counts.jf is FRESH (passes line 1565), while dump.tsv is OLD -> failed_stale_output.
            p_jf = runners.build_command_plan("jellyfish", "T1", cdir, root / "w_x14", k=15, cohort_manifest=manifest)
            jf_out = pathlib.Path(p_jf.artifact_paths[0])
            jf_out.parent.mkdir(parents=True, exist_ok=True)
            jf_out.write_bytes(b"\x00JFBIN\x00" * 16)
            fresh_ns = jf_out.stat().st_mtime_ns
            old_dump = jf_out.parent / "dump.tsv"
            old_dump.write_text(valid_tsv, encoding="utf-8")
            os.utime(old_dump, (946684800, 946684800))
            st_stale, rep_stale, _ = runners._verify_real_output(
                p_jf, manifest, cdir, jf_out.stat().st_size, min_mtime_ns=fresh_ns
            )
            self.assertEqual(st_stale, "failed_stale_output")
            self.assertFalse(rep_stale["ok"])
            self.assertIn("stale dump older than step start", rep_stale["reason"])

            # X09: pre-existing future-mtime verify_*_dump.tsv files MUST be deleted before running the step,
            # so a no-op kmc_tools cannot pass using an old dump even if its mtime is newer than step_start_ns.
            bin_dir = root / "x09_bins"
            kmc_stub = _write_exec_script(
                bin_dir / "kmc",
                """import pathlib, sys
args = sys.argv[1:]
if len(args) >= 2:
    pref = pathlib.Path(args[-2])
    pref.parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(str(pref) + '.kmc_pre').write_bytes(b'\\x00KMCPRE\\x00' * 8)
    pathlib.Path(str(pref) + '.kmc_suf').write_bytes(b'\\x00KMCSUF\\x00' * 8)
""",
            )
            _write_exec_script(bin_dir / "kmc_tools", "import sys\nsys.exit(0)\n")
            p_kmc = runners.build_command_plan(
                "kmc3", "T1", cdir, root / "w_x09", k=15, binary_override=str(kmc_stub), cohort_manifest=manifest
            )
            wdir = pathlib.Path(p_kmc.work_dir)
            wdir.mkdir(parents=True, exist_ok=True)
            future_t = time.time() + 3600
            stale_dumps = [
                wdir / "verify_jellyfish_dump.tsv",
                wdir / "verify_kmc_dump.tsv",
                wdir / "verify_fastk_dump.tsv",
            ]
            for dp in stale_dumps:
                dp.write_text(valid_tsv, encoding="utf-8")
                os.utime(dp, (future_t, future_t))

            old_path = os.environ.get("PATH", "")
            os.environ["PATH"] = f"{bin_dir}{os.pathsep}{old_path}"
            try:
                rec_x09 = runners.execute_case(p_kmc, manifest, cdir, mode="real", skip_missing=False)
            finally:
                os.environ["PATH"] = old_path

            self.assertEqual(rec_x09["status"], "unchecked")
            for dp in stale_dumps:
                self.assertFalse(dp.exists(), f"{dp.name} was not deleted before running")

    def test_grm_pre_run_cleanup_removes_stale_counted_ksets_matrix_and_unitigs(self):
        # Covers N36, N37, N38, N39, N41: pre-run removal of stale grm files in staged grm_data and T4 unitigs.
        # Uses future mtimes on stale outputs so the mtime guard at line 1564 cannot mask a missing deletion.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=4, k=31, core_len=360, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )
            full_grm = _write_exec_script(
                root / "bins" / "full_grm",
                f"""import json, pathlib, struct, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
sp_dir = data_dir / 'species' / sp
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]

def write_mat(mdir, ref_mat, names):
    mdir.mkdir(parents=True, exist_ok=True)
    sp_k = parity.KmerSpace(ref_mat.k)
    words = (len(names) + 63) // 64
    p2i = {{m: i for i, m in enumerate(ref_mat.pattern_masks)}}
    by_p = [[] for _ in ref_mat.pattern_masks]
    for km, m in ref_mat.kmer_to_mask.items():
        by_p[p2i[m]].append(sp_k.mix(km))
    for lst in by_p:
        lst.sort()
    pb, sb, ob, kb = bytearray(), bytearray(), bytearray(), bytearray()
    off = 0
    for pid, m in enumerate(ref_mat.pattern_masks):
        for wi in range(words):
            pb.extend(struct.pack('<Q', (m >> (64 * wi)) & parity.MASK64))
        sb.extend(struct.pack('<I', m.bit_count()))
        ob.extend(struct.pack('<Q', off))
        for mv in by_p[pid]:
            kb.extend(struct.pack('<Q', mv))
        off += len(by_p[pid])
    ob.extend(struct.pack('<Q', off))
    (mdir / 'patterns.bin').write_bytes(pb)
    (mdir / 'support.bin').write_bytes(sb)
    (mdir / 'kmer_offsets.bin').write_bytes(ob)
    (mdir / 'kmers.bin').write_bytes(kb)
    (mdir / 'matrix.json').write_text(json.dumps({{
        'k': ref_mat.k, 'genomes': list(names), 'min_support': ref_mat.min_support,
        'n_patterns': ref_mat.n_patterns, 'kmers_distinct': ref_mat.kmers_distinct,
        'kmers_kept': ref_mat.kmers_kept, 'kmers_rare': ref_mat.kmers_rare,
        'kmers_core': ref_mat.kmers_core, 'kset_digests': [],
    }}), encoding='utf-8')

if 'count' in args:
    k = int(args[args.index('--k') + 1])
    space = parity.KmerSpace(k)
    kdir = sp_dir / 'ksets'
    kdir.mkdir(parents=True, exist_ok=True)
    for gid in gids:
        res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
        parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
        (kdir / f'{{gid}}.json').write_text(
            json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}),
            encoding='utf-8',
        )
    (sp_dir / 'counted.json').write_text(json.dumps({{'k': k}}), encoding='utf-8')
elif 'matrix' in args:
    ms = int(args[args.index('--min-support') + 1])
    k = 31
    sets = [set(parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1).counts) for gid in gids]
    write_mat(sp_dir / 'matrix', parity.build_reference_matrix(sets, k=k, min_support=ms), gids)
elif 'exp-input-build' in args:
    out_dir = pathlib.Path(args[args.index('--out') + 1])
    out_dir.mkdir(parents=True, exist_ok=True)
    space = parity.KmerSpace(31)
    sets = [set(parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=31, min_abundance=1).counts) for gid in gids]
    union_k = set().union(*sets)
    ordered_u = sorted(parity.compact_unitigs(union_k, k=31), key=lambda u: min(space.mix(km) for km in u))
    k2u = {{km: uid for uid, u in enumerate(ordered_u) for km in u}}
    u_sizes = [len(u) for u in ordered_u]
    held_sets, rows, th, tp = [], ['genome\\tunitigs_held\\tunitigs_in_part\\tkmers_without_unitig'], 0, 0
    for gid, gs in zip(gids, sets):
        cnts = {{}}
        for km in gs:
            cnts[k2u[km]] = cnts.get(k2u[km], 0) + 1
        held = {{uid for uid, c in cnts.items() if c == u_sizes[uid]}}
        part = sum(1 for uid, c in cnts.items() if c != u_sizes[uid])
        held_sets.append(held)
        th += len(held)
        tp += part
        rows.append(f'{{gid}}\\t{{len(held)}}\\t{{part}}\\t0')
    write_mat(out_dir / 'matrix', parity.build_reference_matrix(held_sets, k=16, min_support=2), gids)
    (out_dir / 'genomes.tsv').write_text('\\n'.join(rows) + '\\n', encoding='utf-8')
    (out_dir / 'build.json').write_text(json.dumps({{
        'kind': 'unitigs', 'graph_kmers': len(union_k), 'unitigs': len(ordered_u),
        'pairs_held': th, 'pairs_in_part': tp, 'kmers_without_unitig': 0,
    }}), encoding='utf-8')
""",
            )
            noop_grm = _write_exec_script(root / "bins" / "noop_grm", "import sys\nsys.exit(0)\n")
            future_t = time.time() + 3600

            def _touch_future(target: pathlib.Path) -> None:
                if target.is_file():
                    os.utime(target, (future_t, future_t))
                elif target.is_dir():
                    for p in target.rglob("*"):
                        if p.is_file():
                            os.utime(p, (future_t, future_t))

            run_dir = root / "run_stale_grm"

            # N36 + N37: T1 removes stale counted.json and stale ksets/ before running.
            p1_ok = runners.build_command_plan("grm", "T1", cdir, run_dir, k=31, binary_override=str(full_grm), cohort_manifest=manifest)
            self.assertEqual(runners.execute_case(p1_ok, manifest, cdir, mode="real", skip_missing=False)["status"], "ok")
            sp1 = pathlib.Path(p1_ok.grm_data_dir) / "species" / p1_ok.species_slug
            self.assertTrue((sp1 / "counted.json").is_file())
            self.assertTrue((sp1 / "ksets").is_dir())
            _touch_future(sp1 / "counted.json")
            _touch_future(sp1 / "ksets")
            p1_noop = runners.build_command_plan("grm", "T1", cdir, run_dir, k=31, binary_override=str(noop_grm), cohort_manifest=manifest)
            rec1_noop = runners.execute_case(p1_noop, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec1_noop["status"], "failed_empty_output")
            self.assertFalse((sp1 / "counted.json").exists())
            self.assertFalse((sp1 / "ksets").exists())

            # N36 + N38: T3 default removes stale matrix/, ksets/, and counted.json before running.
            p3_ok = runners.build_command_plan("grm", "T3", cdir, run_dir, k=31, binary_override=str(full_grm), cohort_manifest=manifest)
            self.assertEqual(runners.execute_case(p3_ok, manifest, cdir, mode="real", skip_missing=False)["status"], "ok")
            sp3 = pathlib.Path(p3_ok.grm_data_dir) / "species" / p3_ok.species_slug
            _touch_future(sp3 / "counted.json")
            _touch_future(sp3 / "ksets")
            _touch_future(sp3 / "matrix")
            p3_noop = runners.build_command_plan("grm", "T3", cdir, run_dir, k=31, binary_override=str(noop_grm), cohort_manifest=manifest)
            rec3_noop = runners.execute_case(p3_noop, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec3_noop["status"], "failed_empty_output")
            self.assertFalse((sp3 / "matrix").exists())
            self.assertFalse((sp3 / "ksets").exists())
            self.assertFalse((sp3 / "counted.json").exists())

            # N36 + N38 + N39: T3 disk-sparse-256 removes stale ksets/, matrix/, and counted.json before running.
            p3ds_ok = runners.build_command_plan(
                "grm", "T3", cdir, run_dir, k=31, variant="disk-sparse-256", binary_override=str(full_grm), cohort_manifest=manifest
            )
            self.assertEqual(runners.execute_case(p3ds_ok, manifest, cdir, mode="real", skip_missing=False)["status"], "ok")
            sp3ds = pathlib.Path(p3ds_ok.grm_data_dir) / "species" / p3ds_ok.species_slug
            (sp3ds / "ksets").mkdir(parents=True, exist_ok=True)
            (sp3ds / "ksets" / "stale.kset").write_bytes(b"STALE")
            (sp3ds / "counted.json").write_text('{"k": 31}', encoding="utf-8")
            _touch_future(sp3ds / "ksets")
            _touch_future(sp3ds / "matrix")
            _touch_future(sp3ds / "counted.json")
            p3ds_noop = runners.build_command_plan(
                "grm", "T3", cdir, run_dir, k=31, variant="disk-sparse-256", binary_override=str(noop_grm), cohort_manifest=manifest
            )
            rec3ds_noop = runners.execute_case(p3ds_noop, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec3ds_noop["status"], "failed_empty_output")
            self.assertFalse((sp3ds / "ksets").exists())
            self.assertFalse((sp3ds / "matrix").exists())
            self.assertFalse((sp3ds / "counted.json").exists())

            # N41: T4 removes stale unitig output directory (tested both end-to-end AND directly on
            # _prepare_grm_prerequisites so execute_case's out_dir rmtree cannot mask a fault at line 2030).
            p4_ok = runners.build_command_plan("grm", "T4", cdir, run_dir, k=31, binary_override=str(full_grm), cohort_manifest=manifest)
            rec4_ok = runners.execute_case(p4_ok, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec4_ok["status"], "not_comparable")
            self.assertTrue(rec4_ok["parity"]["ok"])
            out_unitigs = pathlib.Path(p4_ok.artifact_paths[0])
            self.assertTrue(out_unitigs.is_dir())
            _touch_future(out_unitigs)
            # Direct call to _prepare_grm_prerequisites MUST delete out_unitigs on its own (kills N41).
            runners._prepare_grm_prerequisites(p4_ok, manifest, cdir)
            self.assertFalse(out_unitigs.exists())
            # Second end-to-end run with noop_grm also yields failed_empty_output.
            out_unitigs.mkdir(parents=True, exist_ok=True)
            (out_unitigs / "build.json").write_text('{"kind":"unitigs"}', encoding="utf-8")
            _touch_future(out_unitigs)
            p4_noop = runners.build_command_plan("grm", "T4", cdir, run_dir, k=31, binary_override=str(noop_grm), cohort_manifest=manifest)
            rec4_noop = runners.execute_case(p4_noop, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec4_noop["status"], "failed_empty_output")
            self.assertFalse(out_unitigs.exists())

    def test_hygiene_scans_direct_relativize_stderr_tsv_markdown_and_cli_cohort_ids(self):
        # Covers N69, N92, X17, X18, X19, X43, X44 directly without outer scans masking inner faults.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_hyg"
            rdir = root / "work_hyg"

            # X18: _relativize_text scrubs cohort genome IDs directly.
            gid_custom = f"cohid_{9900001}"
            rel_id = runners._relativize_text(
                f"corrupt file {cdir}/assemblies/{gid_custom}.fna for {gid_custom}",
                cdir,
                rdir,
                genome_ids=[gid_custom],
            )
            self.assertNotIn(gid_custom, rel_id)
            self.assertIn("<genome_0>", rel_id)

            # X19: _relativize_text scrubs private /home/<user> paths unrelated to cohort_dir/run_dir.
            other_home = "/" + "home" + "/" + "zed" + "/other/input.fna"
            rel_home = runners._relativize_text(f"cannot open {other_home}", cdir, rdir)
            self.assertNotIn("zed", rel_home)
            self.assertIn("<path>/other/input.fna", rel_home)

            # X17: _sanitize_stderr_tail redacts a tail that still fails scan_for_leaks after relativization.
            raw_acc = "".join(("GC", "Z_", str(999_999_900_321), ".1"))
            raw_syn = f"{9999907}.{12345}"
            redacted = runners._sanitize_stderr_tail(
                f"worker failed on {raw_syn} and {raw_acc}",
                cdir,
                rdir,
            )
            self.assertEqual(redacted, "[stderr tail redacted by hygiene scan]")

            # N69: write_bench_outputs's summary.tsv scan catches a TSV-only leak that passes scan_json_for_leaks.
            # A half-integer float has a 1-decimal str() in JSON but formats to 6 decimals in summary.tsv.
            base_row = {
                "workload": "T1", "tool": "grm", "variant": "default", "k": 15, "min_abundance": 1,
                "threads": 4, "mem_gb": 8, "cohort_genomes": 2, "mode": "real", "comparable": True,
                "synthetic_placeholder": False, "provenance": {"binary_sha256": "a" * 64},
                "commands": [["grm"]], "status": "ok",
                "timing": {
                    "wall_seconds": float(f"{9999901}.{5}"),
                    "user_seconds": 1.0,
                    "sys_seconds": 0.1,
                    "max_rss_kb": 4096,
                    "exit_status": 0,
                },
                "disk": {"peak_temp_bytes": 100, "final_artifact_bytes": 1000, "peak_total_bytes": 1100, "kmers_counted": 100, "bytes_per_kmer": 10.0},
                "parity": {"ok": True, "checked": True, "self_check": False},
                "self_check_ok": None, "stderr_tail": None, "notes": "ok",
            }
            tsv_only_id = f"{9999901}.{'5' + '0' * 5}"
            tsv_report = {"format": runners.BENCH_FORMAT, "cohort_summary": {}, "results": [base_row]}
            self.assertEqual(runners.scan_json_for_leaks(tsv_report, forbidden_ids={tsv_only_id}), [])
            with self.assertRaisesRegex(ValueError, "summary.tsv failed hygiene scan"):
                runners.write_bench_outputs(
                    root / "out_n69",
                    tsv_report,
                    strict_hygiene=True,
                    forbidden_ids={tsv_only_id},
                )

            # N92: cli.py summarize's markdown scan catches a markdown-only leak that passes scan_tsv_for_leaks.
            # Four pipes in variant shift the numeric wall cell into the non-numeric Parity column in Markdown only.
            md_only_row = {
                **base_row,
                "variant": "v|1|2|3|4",
                "timing": {**base_row["timing"], "wall_seconds": float(f"{9999901}.{123}")},
            }
            md_tsv = runners.render_summary_tsv([md_only_row], include_mock=False, include_not_comparable=False, include_non_ok=False)
            self.assertEqual(runners.scan_tsv_for_leaks(md_tsv), [])
            md_json = root / "md_only_bench.json"
            md_json.write_text(
                json.dumps({"format": runners.BENCH_FORMAT, "cohort_summary": {}, "results": [md_only_row]}),
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "summary md failed hygiene scan"):
                cli.main(["summarize", "--inputs", str(md_json)])

            # X43: cli.py run passes the cohort's custom non-regex IDs to build_bench_report (cli.py:222)
            # AND write_bench_outputs (cli.py:228).
            (cdir / "assemblies").mkdir(parents=True)
            rng = synthetic.DeterministicRng(919)
            s0, s1 = rng.random_dna(100), rng.random_dna(100)
            cid0 = f"cohid_{9900001}"
            cid1 = f"cohid_{9900002}"
            (cdir / "assemblies" / f"{cid0}.fna").write_text(f">c0\n{s0}\n", encoding="ascii")
            (cdir / "assemblies" / f"{cid1}.fna").write_text(f">c1\n{s1}\n", encoding="ascii")
            manifest_x43 = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 1, "n_genomes": 2, "k": 15, "min_support": 2, "core_len": 100, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {"assembly_matrix": {"kmers_kept": 0}},
                "genomes": [
                    {"genome": cid0, "fasta": f"assemblies/{cid0}.fna", "assembly_truth": {"distinct_kmers_min1": 86}},
                    {"genome": cid1, "fasta": f"assemblies/{cid1}.fna", "assembly_truth": {"distinct_kmers_min1": 86}},
                ],
            }
            (cdir / "manifest.json").write_text(json.dumps(manifest_x43), encoding="utf-8")

            seen_build_fids = []
            seen_write_fids = []
            orig_build = cli.runners.build_bench_report
            orig_write = cli.runners.write_bench_outputs

            def _spy_build(*a, **kw):
                seen_build_fids.append(kw.get("forbidden_ids"))
                return orig_build(*a, **kw)

            def _spy_write(*a, **kw):
                seen_write_fids.append(kw.get("forbidden_ids"))
                return orig_write(*a, **kw)

            cli.runners.build_bench_report = _spy_build
            cli.runners.write_bench_outputs = _spy_write
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    rc_x43 = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "out_x43"),
                        "--workloads", "T1", "--tools", "kmc3", "--k", "15", "--dry-run",
                    ])
            finally:
                cli.runners.build_bench_report = orig_build
                cli.runners.write_bench_outputs = orig_write

            self.assertEqual(rc_x43, 0)
            self.assertEqual(seen_build_fids, [[cid0, cid1]])
            self.assertEqual(seen_write_fids, [[cid0, cid1]])

            # X44 (end-to-end without spies): a cohort genome ID from the suite's unassigned 9,999,900+ base
            # matching TSV's 6-decimal formatted bytes_per_kmer (not JSON's 1-decimal str() and not
            # bvbrc_id_shape) is caught ONLY because cli.py:228 passes forbidden_ids=cohort_ids to write_bench_outputs.
            cdir_x44 = root / "cohort_x44"
            (cdir_x44 / "assemblies").mkdir(parents=True)
            bpk_base = 9_999_900 + 8
            bpk_id = f"{bpk_base}.{'0' * 6}"
            seq15 = s0[:15]
            space15 = parity.KmerSpace(15)
            kmer15 = space15.decode(space15.canonical(seq15))
            (cdir_x44 / "assemblies" / "g0.fna").write_text(f">c0\n{seq15}\n", encoding="ascii")
            (cdir_x44 / "assemblies" / "g1.fna").write_text(f">c1\n{s1}\n", encoding="ascii")
            manifest_x44 = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 1, "n_genomes": 2, "k": 15, "min_support": 2, "core_len": 15, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {"assembly_matrix": {"kmers_kept": 0}},
                "genomes": [
                    {"genome": bpk_id, "fasta": "assemblies/g0.fna", "assembly_truth": {"distinct_kmers_min1": 1}},
                    {"genome": cid1, "fasta": "assemblies/g1.fna", "assembly_truth": {"distinct_kmers_min1": 86}},
                ],
            }
            (cdir_x44 / "manifest.json").write_text(json.dumps(manifest_x44), encoding="utf-8")
            _write_exec_script(
                root / "x44_bins" / "jellyfish",
                f"""import pathlib, sys
args = sys.argv[1:]
if args == ['--version']:
    print('jellyfish 2.3.0')
    sys.exit(0)
if '-o' in args:
    jf = pathlib.Path(args[args.index('-o') + 1])
    jf.parent.mkdir(parents=True, exist_ok=True)
    with jf.open('wb') as fh:
        fh.write(b'\\x00JF\\x00')
        fh.seek({bpk_base - 1})
        fh.write(b'\\x00')
    (jf.parent / 'dump.tsv').write_text({(kmer15 + chr(9) + '1' + chr(10))!r}, encoding='ascii')
""",
            )
            old_path_x44 = os.environ.get("PATH", "")
            os.environ["PATH"] = f"{root / 'x44_bins'}{os.pathsep}{old_path_x44}"
            try:
                with self.assertRaisesRegex(ValueError, "summary.tsv failed hygiene scan: known_genome_id"):
                    cli.main([
                        "run", "--cohort-dir", str(cdir_x44), "--out-dir", str(root / "out_x44"),
                        "--workloads", "T1", "--tools", "jellyfish", "--k", "15", "--fail-missing",
                    ])
            finally:
                os.environ["PATH"] = old_path_x44

    def test_execute_case_catches_non_oserror_read_errors_from_verify_real_output(self):
        # Covers X49: execute_case catches _READ_ERRORS (including zlib.error and EOFError, neither of which
        # is an OSError) escaping _verify_real_output, failing ONLY that case instead of crashing the run.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            rng = synthetic.DeterministicRng(929)
            seq = rng.random_dna(1600)
            good_gz = gzip.compress(f">c0\n{seq}\n".encode("ascii"))
            # Case 1: corrupted deflate body raises zlib.error (not OSError).
            corrupt_deflate = bytearray(good_gz)
            for idx in range(12, min(20, len(corrupt_deflate) - 8)):
                corrupt_deflate[idx] ^= 0xFF
            # Case 2: truncated gzip stream raises EOFError (not OSError).
            truncated_gz = good_gz[:-4]

            space = parity.KmerSpace(15)
            valid_dump = f"{space.decode(0)}\t1\n"
            jf_stub = _write_exec_script(
                root / "bins" / "jf_ok",
                f"""import pathlib, sys
args = sys.argv[1:]
if '-o' in args:
    jf = pathlib.Path(args[args.index('-o') + 1])
    jf.parent.mkdir(parents=True, exist_ok=True)
    jf.write_bytes(b'\\x00JF\\x00')
    (jf.parent / 'dump.tsv').write_text({valid_dump!r}, encoding='ascii')
""",
            )

            for tag, payload, want_exc in (
                ("zlib_err", bytes(corrupt_deflate), zlib.error),
                ("eof_err", truncated_gz, EOFError),
            ):
                with self.subTest(case=tag):
                    cdir = root / f"cohort_{tag}"
                    (cdir / "assemblies").mkdir(parents=True)
                    gz_path = cdir / "assemblies" / "g0.fna.gz"
                    gz_path.write_bytes(payload)
                    # Confirm the payload really raises a non-OSError read error inside parity.count_file.
                    with self.assertRaises(want_exc) as ctx:
                        parity.count_file(gz_path, k=15, min_abundance=1)
                    self.assertNotIsInstance(ctx.exception, OSError)

                    manifest = {
                        "format": synthetic.COHORT_FORMAT,
                        "spec": {"seed": 1, "n_genomes": 1, "k": 15, "min_support": 2, "core_len": 1600, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                        "cohort_truth": {},
                        "genomes": [
                            {"genome": "syn_g0000", "fasta": "assemblies/g0.fna.gz", "assembly_truth": {"distinct_kmers_min1": 100}},
                        ],
                    }
                    p = runners.build_command_plan(
                        "jellyfish", "T1", cdir, root / f"w_{tag}", k=15, binary_override=str(jf_stub), cohort_manifest=manifest
                    )
                    rec = runners.execute_case(p, manifest, cdir, mode="real", skip_missing=False)
                    self.assertEqual(rec["status"], "parity_failed")
                    self.assertEqual(rec["parity"]["kind"], "read_error")
                    self.assertFalse(rec["parity"]["ok"])
                    self.assertIn("unreadable tool output", rec["parity"]["reason"])

            # Ruling 90 Findings 4 & 5: OverflowError in _READ_ERRORS is caught cleanly in both
            # step.time parsing and _verify_real_output without aborting with an unhandled traceback.
            cdir_ovf = root / "cohort_ovf"
            m_ovf = self._make_cohort(
                cdir_ovf, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=60, n_plasmids=0, generate_reads=False,
            )
            p_ovf_time = runners.build_command_plan(
                "jellyfish", "T1", cdir_ovf, root / "w_ovf_time", k=15, binary_override=str(jf_stub), cohort_manifest=m_ovf
            )
            orig_parse_time = runners.parse_gnu_time_v

            def _raise_ovf_time(_text: str):
                raise OverflowError("int too large to convert to float")

            runners.parse_gnu_time_v = _raise_ovf_time
            try:
                rec_ovf_time = runners.execute_case(p_ovf_time, m_ovf, cdir_ovf, mode="real", skip_missing=False)
            finally:
                runners.parse_gnu_time_v = orig_parse_time
            self.assertEqual(rec_ovf_time["status"], "failed_time_parse")
            self.assertEqual(rec_ovf_time["parity"]["kind"], "time_parse_error")
            self.assertIs(rec_ovf_time["parity"]["ok"], False)
            self.assertIsNone(rec_ovf_time["timing"])
            self.assertIn("int too large", rec_ovf_time["parity"]["reason"])

            p_ovf_ver = runners.build_command_plan(
                "jellyfish", "T1", cdir_ovf, root / "w_ovf_ver", k=15, binary_override=str(jf_stub), cohort_manifest=m_ovf
            )
            orig_verify = runners._verify_real_output

            def _raise_ovf_verify(*_args, **_kwargs):
                raise OverflowError("overflow reading output")

            runners._verify_real_output = _raise_ovf_verify
            try:
                rec_ovf_ver = runners.execute_case(p_ovf_ver, m_ovf, cdir_ovf, mode="real", skip_missing=False)
            finally:
                runners._verify_real_output = orig_verify
            self.assertEqual(rec_ovf_ver["status"], "parity_failed")
            self.assertEqual(rec_ovf_ver["parity"]["kind"], "read_error")
            self.assertIs(rec_ovf_ver["parity"]["ok"], False)
            self.assertIn("unreadable tool output", rec_ovf_ver["parity"]["reason"])

    def test_parse_gnu_time_v_rejects_nonfinite_negative_overbound_and_json_disallows_nan(self):
        # Covers Ruling 85 Finding 1 + Lead addition on 1: finite, non-negative, and bounded checks on
        # every numeric field in parse_gnu_time_v (directly and end-to-end via cli.py run) plus allow_nan=False.
        def _build_time_text(**overrides: str) -> str:
            fields = {
                "user": "1.25",
                "sys": "0.50",
                "cpu": "100%",
                "wall": "0:01.75",
                "minor": "128",
                "major": "2",
                "rss": "4096",
                "fs_in": "16",
                "fs_out": "32",
                "exit": "0",
            }
            fields.update(overrides)
            return (
                f"\tUser time (seconds): {fields['user']}\n"
                f"\tSystem time (seconds): {fields['sys']}\n"
                f"\tPercent of CPU this job got: {fields['cpu']}\n"
                f"\tElapsed (wall clock) time (h:mm:ss or m:ss): {fields['wall']}\n"
                f"\tMinor (reclaiming a frame) page faults: {fields['minor']}\n"
                f"\tMajor (requiring I/O) page faults: {fields['major']}\n"
                f"\tMaximum resident set size (kbytes): {fields['rss']}\n"
                f"\tFile system inputs: {fields['fs_in']}\n"
                f"\tFile system outputs: {fields['fs_out']}\n"
                f"\tExit status: {fields['exit']}\n"
            )

        # Exact lower-bound (zero) and upper-bound (MAX_*) valid passes.
        tm_zero = runners.parse_gnu_time_v(
            _build_time_text(
                user="0.0", sys="0.0", cpu="?", wall="0:00.00",
                minor="0", major="0", rss="0", fs_in="0", fs_out="0", exit="0",
            )
        )
        self.assertEqual(tm_zero.wall_seconds, 0.0)
        self.assertEqual(tm_zero.user_seconds, 0.0)
        self.assertEqual(tm_zero.sys_seconds, 0.0)
        self.assertIsNone(tm_zero.cpu_percent)
        self.assertEqual(tm_zero.max_rss_kb, 0)
        self.assertEqual(tm_zero.exit_status, 0)
        self.assertEqual(tm_zero.minor_page_faults, 0)
        self.assertEqual(tm_zero.major_page_faults, 0)
        self.assertEqual(tm_zero.fs_inputs, 0)
        self.assertEqual(tm_zero.fs_outputs, 0)

        tm_max_mmss = runners.parse_gnu_time_v(
            _build_time_text(
                user=f"{runners.MAX_TIME_SECONDS}",
                sys=f"{runners.MAX_TIME_SECONDS}",
                cpu=f"{runners.MAX_CPU_PERCENT}%",
                wall="16666:40.00",
                minor=str(runners.MAX_PAGE_FAULTS),
                major=str(runners.MAX_PAGE_FAULTS),
                rss=str(runners.MAX_RSS_KB),
                fs_in=str(runners.MAX_IO_OPS),
                fs_out=str(runners.MAX_IO_OPS),
                exit=str(runners.MAX_EXIT_STATUS),
            )
        )
        self.assertEqual(tm_max_mmss.wall_seconds, runners.MAX_TIME_SECONDS)
        self.assertEqual(tm_max_mmss.user_seconds, runners.MAX_TIME_SECONDS)
        self.assertEqual(tm_max_mmss.sys_seconds, runners.MAX_TIME_SECONDS)
        self.assertEqual(tm_max_mmss.cpu_percent, runners.MAX_CPU_PERCENT)
        self.assertEqual(tm_max_mmss.max_rss_kb, runners.MAX_RSS_KB)
        self.assertEqual(tm_max_mmss.exit_status, runners.MAX_EXIT_STATUS)
        self.assertEqual(tm_max_mmss.minor_page_faults, runners.MAX_PAGE_FAULTS)
        self.assertEqual(tm_max_mmss.major_page_faults, runners.MAX_PAGE_FAULTS)
        self.assertEqual(tm_max_mmss.fs_inputs, runners.MAX_IO_OPS)
        self.assertEqual(tm_max_mmss.fs_outputs, runners.MAX_IO_OPS)

        tm_max_hhmmss = runners.parse_gnu_time_v(_build_time_text(wall="277:46:40"))
        self.assertEqual(tm_max_hhmmss.wall_seconds, runners.MAX_TIME_SECONDS)

        # Reject non-finite, negative (including -0.0 and -0:05), and over-bound values on every field.
        bad_cases = (
            ("user_nan", {"user": "NaN"}, "must be finite"),
            ("user_inf", {"user": "inf"}, "must be finite"),
            ("user_ninf", {"user": "-inf"}, "must be finite"),
            ("user_1e400", {"user": "1e400"}, "must be finite"),
            ("user_neg", {"user": "-0.01"}, "must be non-negative"),
            ("user_neg_zero", {"user": "-0.0"}, "must be non-negative"),
            ("user_over", {"user": str(runners.MAX_TIME_SECONDS + 0.1)}, "exceeds bound"),
            ("user_25d", {"user": "9" * 25}, "exceeds bound"),
            ("sys_nan", {"sys": "nan"}, "must be finite"),
            ("sys_inf", {"sys": "+inf"}, "must be finite"),
            ("sys_neg", {"sys": "-1.0"}, "must be non-negative"),
            ("sys_over", {"sys": str(runners.MAX_TIME_SECONDS + 0.1)}, "exceeds bound"),
            ("wall_mmss_nan", {"wall": "0:NaN"}, "must be finite"),
            ("wall_mmss_inf", {"wall": "0:inf"}, "must be finite"),
            ("wall_hhmmss_nan", {"wall": "0:00:nan"}, "must be finite"),
            ("wall_neg_min", {"wall": "-5:00"}, "must be non-negative"),
            ("wall_neg_zero_min", {"wall": "-0:05"}, "must be non-negative"),
            ("wall_neg_sec", {"wall": "1:-10"}, "must be non-negative"),
            ("wall_neg_zero_sec", {"wall": "0:-0.0"}, "must be non-negative"),
            ("wall_hhmmss_neg_hr", {"wall": "-1:00:00"}, "must be non-negative"),
            ("wall_hhmmss_neg_zero_hr", {"wall": "-0:01:00"}, "must be non-negative"),
            ("wall_hhmmss_neg_min", {"wall": "0:-1:00"}, "must be non-negative"),
            ("wall_hhmmss_neg_sec", {"wall": "0:00:-1.0"}, "must be non-negative"),
            ("wall_mmss_over_total", {"wall": "16666:40.01"}, "exceeds bound"),
            ("wall_mmss_over_min", {"wall": f"{int(runners.MAX_TIME_SECONDS) + 1}:00"}, "exceeds bound"),
            ("wall_mmss_400d_min", {"wall": f"{'9' * 400}:00"}, "exceeds bound"),
            ("wall_hhmmss_over_total", {"wall": "277:46:41"}, "exceeds bound"),
            ("wall_hhmmss_over_hr", {"wall": f"{int(runners.MAX_TIME_SECONDS) + 1}:00:00"}, "elapsed_hours exceeds bound"),
            ("wall_hhmmss_25d_hr", {"wall": f"{'9' * 25}:00:00"}, "elapsed_hours exceeds bound"),
            ("wall_hhmmss_400d_hr", {"wall": f"{'9' * 400}:00:00"}, "elapsed_hours exceeds bound"),
            ("wall_hhmmss_over_min", {"wall": f"0:{int(runners.MAX_TIME_SECONDS) + 1}:00"}, "elapsed_minutes exceeds bound"),
            ("wall_hhmmss_25d_min", {"wall": f"0:{'9' * 25}:00"}, "elapsed_minutes exceeds bound"),
            ("wall_hhmmss_400d_min", {"wall": f"0:{'9' * 400}:00"}, "elapsed_minutes exceeds bound"),
            ("rss_neg", {"rss": "-1"}, "must be non-negative"),
            ("rss_neg_zero", {"rss": "-0"}, "must be non-negative"),
            ("rss_over", {"rss": str(runners.MAX_RSS_KB + 1)}, "exceeds bound"),
            ("rss_25d", {"rss": "9" * 25}, "exceeds bound"),
            ("exit_neg", {"exit": "-1"}, "must be non-negative"),
            ("exit_over", {"exit": str(runners.MAX_EXIT_STATUS + 1)}, "exceeds bound"),
            ("cpu_nan", {"cpu": "NaN%"}, "must be finite"),
            ("cpu_inf", {"cpu": "inf%"}, "must be finite"),
            ("cpu_neg", {"cpu": "-10%"}, "must be non-negative"),
            ("cpu_over", {"cpu": f"{runners.MAX_CPU_PERCENT + 0.1}%"}, "exceeds bound"),
            ("minor_neg", {"minor": "-1"}, "must be non-negative"),
            ("minor_over", {"minor": str(runners.MAX_PAGE_FAULTS + 1)}, "exceeds bound"),
            ("major_neg", {"major": "-1"}, "must be non-negative"),
            ("major_over", {"major": str(runners.MAX_PAGE_FAULTS + 1)}, "exceeds bound"),
            ("fs_in_neg", {"fs_in": "-1"}, "must be non-negative"),
            ("fs_in_over", {"fs_in": str(runners.MAX_IO_OPS + 1)}, "exceeds bound"),
            ("fs_out_neg", {"fs_out": "-1"}, "must be non-negative"),
            ("fs_out_over", {"fs_out": str(runners.MAX_IO_OPS + 1)}, "exceeds bound"),
        )
        for label, ov, err_re in bad_cases:
            with self.subTest(case=label):
                with self.assertRaisesRegex(ValueError, err_re):
                    runners.parse_gnu_time_v(_build_time_text(**ov))

        # End-to-end through cli.py run: odd values yield exit 1, status=failed_time_parse, and strict JSON.
        def _reject_json_constant(tok: str):
            raise ValueError(f"non-standard JSON token: {tok}")

        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=60, n_plasmids=0, generate_reads=False,
            )
            e2e_cases = (
                ("nan_user", _build_time_text(user="NaN")),
                ("neg_wall", _build_time_text(wall="-5:00")),
                ("inf_sys", _build_time_text(sys="inf")),
                ("huge_rss", _build_time_text(rss="9" * 25)),
                ("wall_25d_hr", _build_time_text(wall=f"{'9' * 25}:00:00")),
                ("wall_400d_hr", _build_time_text(wall=f"{'9' * 400}:00:00")),
                ("wall_25d_min", _build_time_text(wall=f"0:{'9' * 25}:00")),
                ("wall_400d_min", _build_time_text(wall=f"0:{'9' * 400}:00")),
            )
            for tag, time_payload in e2e_cases:
                with self.subTest(e2e=tag):
                    bdir = root / f"bins_{tag}"
                    _write_exec_script(
                        bdir / "jellyfish",
                        f"""import pathlib, sys
args = sys.argv[1:]
if args == ['--version']:
    print('jellyfish 2.3.0')
    sys.exit(0)
if '-o' in args:
    jf = pathlib.Path(args[args.index('-o') + 1])
    jf.parent.mkdir(parents=True, exist_ok=True)
    jf.write_bytes(b'\\x00JF\\x00')
    tf = pathlib.Path('step.time')
    if tf.exists():
        tf.unlink()
    tf.write_text({time_payload!r}, encoding='utf-8')
""",
                    )
                    out_dir = root / f"out_{tag}"
                    old_path = os.environ.get("PATH", "")
                    os.environ["PATH"] = f"{bdir}{os.pathsep}{old_path}"
                    try:
                        with contextlib.redirect_stdout(io.StringIO()):
                            rc = cli.main([
                                "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                                "--workloads", "T1", "--tools", "jellyfish", "--k", "15", "--fail-missing",
                            ])
                    finally:
                        os.environ["PATH"] = old_path
                    self.assertEqual(rc, 1)
                    raw_json = (out_dir / "bench.json").read_text(encoding="utf-8")
                    doc = json.loads(raw_json, parse_constant=_reject_json_constant)
                    self.assertEqual(len(doc["results"]), 1)
                    rec = doc["results"][0]
                    self.assertEqual(rec["status"], "failed_time_parse")
                    self.assertIs(rec["parity"]["ok"], False)
                    self.assertIsNone(rec["timing"])

            # Lead addition on 1: write_bench_outputs refuses NaN, +inf, and -inf via allow_nan=False.
            plan = runners.build_command_plan("grm", "T1", cdir, root / "w_nan", k=15, cohort_manifest=manifest)
            clean_rec = runners.execute_case(plan, manifest, cdir, mode="mock")
            for label, bad_float in (
                ("nan", float("nan")),
                ("pos_inf", float("inf")),
                ("neg_inf", float("-inf")),
            ):
                with self.subTest(json_nonfinite=label):
                    bad_rec = {
                        **clean_rec,
                        "timing": {**clean_rec["timing"], "wall_seconds": bad_float},
                    }
                    rep = runners.build_bench_report([bad_rec], manifest, strict_hygiene=False)
                    with self.assertRaises(ValueError):
                        runners.write_bench_outputs(root / f"nan_out_{label}", rep, strict_hygiene=False)

            # synthetic.generate_cohort also uses allow_nan=False on manifest.json.
            with self.assertRaises(ValueError):
                synthetic.generate_cohort(
                    root / "nan_cohort",
                    synthetic.CohortSpec(
                        seed=1, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                        n_accessory_genes=1, accessory_len=60, n_plasmids=0,
                        generate_reads=False, read_coverage=float("nan"),
                    ),
                )

    def test_no_reads_cohort_skips_t2_and_t5_cleanly_and_writes_bench_json(self):
        # Covers Ruling 85 Finding 7: cohorts generated with --no-reads (or missing read files)
        # never crash with KeyError on T2/T5, write bench.json cleanly, and mark T2/T5 skipped_no_reads.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_noreads"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_gen = cli.main([
                    "generate", "--out", str(cdir), "--seed", "23", "--n-genomes", "3",
                    "--k", "21", "--core-len", "450", "--n-core-contigs", "2",
                    "--n-accessory-genes", "2", "--accessory-len", "120",
                    "--n-plasmids", "1", "--plasmid-len", "180", "--plasmid-copies", "4",
                    "--no-reads",
                ])
            self.assertEqual(rc_gen, 0)

            out_mock = root / "out_mock_noreads"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_mock = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_mock),
                    "--workloads", "all", "--tools", "all", "--k", "21", "--mock",
                ])
            self.assertEqual(rc_mock, 0)
            self.assertTrue((out_mock / "bench.json").is_file())
            self.assertTrue((out_mock / "summary.tsv").is_file())
            doc = json.loads((out_mock / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc), [])
            by_key = {(r["workload"], r["tool"]): r for r in doc["results"]}
            self.assertEqual(len(by_key), 20)

            # Comparable read workloads (T2 external tools and T5 external tools) are cleanly skipped.
            for key in (
                ("T2", "fastk"), ("T2", "kmc3"), ("T2", "jellyfish"), ("T2", "ntcard"),
                ("T5", "kmtricks"), ("T5", "ggcat"),
            ):
                rec = by_key[key]
                self.assertEqual(rec["status"], "skipped_no_reads", key)
                self.assertEqual(rec["parity"]["kind"], "no_reads", key)
                self.assertEqual(rec["parity"]["check_type"], "mock_self_check", key)
                self.assertIs(rec["parity"]["self_check"], True, key)
                self.assertIsNone(rec["parity"]["ok"], key)
                self.assertIs(rec["parity"]["checked"], False, key)
                self.assertIn(key[0], rec["parity"]["reason"], key)
                self.assertEqual(rec["notes"], rec["parity"]["reason"], key)
                self.assertIsNone(rec["timing"], key)
                self.assertIsNone(rec["disk"], key)

            # Assembly workloads (T1, T3, comparable T4) still pass; non-comparable grm rows stay not_comparable.
            for key in (
                ("T1", "grm"), ("T1", "fastk"), ("T1", "kmc3"), ("T1", "jellyfish"), ("T1", "ntcard"),
                ("T3", "grm"), ("T3", "kmtricks"), ("T3", "ggcat"),
                ("T4", "bcalm2"), ("T4", "cuttlefish2"), ("T4", "ggcat"),
            ):
                self.assertEqual(by_key[key]["status"], "ok", key)
                self.assertIs(by_key[key]["parity"]["ok"], True, key)
            for key in (("T2", "grm"), ("T4", "grm"), ("T5", "grm")):
                self.assertEqual(by_key[key]["status"], "not_comparable", key)
                self.assertIs(by_key[key]["parity"]["self_check"], True, key)

            # Mismatched k on a --no-reads cohort in --dry-run also never KeyErrors in _reference_kmer_count.
            out_dry = root / "out_dry_noreads"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_dry = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dry),
                    "--workloads", "all", "--tools", "all", "--k", "15", "--dry-run",
                ])
            self.assertEqual(rc_dry, 0)

            # Real mode on T2 and T5 with --no-reads skips cleanly (self_check=False) even with skip_missing=False.
            manifest = json.loads((cdir / "manifest.json").read_text(encoding="utf-8"))
            for wl, tool in (("T2", "kmc3"), ("T5", "kmtricks")):
                plan = runners.build_command_plan(tool, wl, cdir, root / "w_real_nr", k=21, cohort_manifest=manifest)
                rec = runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
                self.assertEqual(rec["status"], "skipped_no_reads", (wl, tool))
                self.assertEqual(rec["parity"]["check_type"], "real", (wl, tool))
                self.assertIs(rec["parity"]["self_check"], False, (wl, tool))

            # _cohort_has_reads edge cases: empty genomes, generate_reads=False with files on disk,
            # missing reads_r2 key, and absent read files on disk.
            self.assertFalse(runners._cohort_has_reads({"spec": {"generate_reads": True}, "genomes": []}, cdir))
            cdir_rd = root / "cohort_with_reads"
            m_rd = self._make_cohort(
                cdir_rd, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=60, n_plasmids=0,
                read_coverage=6.0, read_length=50, insert_size=90,
            )
            self.assertTrue(runners._cohort_has_reads(m_rd, cdir_rd))
            m_flag_false = {**m_rd, "spec": {**m_rd["spec"], "generate_reads": False}}
            self.assertFalse(runners._cohort_has_reads(m_flag_false, cdir_rd))
            m_missing_r1 = {
                **m_rd,
                "genomes": [{k: v for k, v in m_rd["genomes"][0].items() if k != "reads_r1"}, *m_rd["genomes"][1:]],
            }
            self.assertFalse(runners._cohort_has_reads(m_missing_r1, cdir_rd))
            m_missing_r2 = {
                **m_rd,
                "genomes": [{k: v for k, v in m_rd["genomes"][0].items() if k != "reads_r2"}, *m_rd["genomes"][1:]],
            }
            self.assertFalse(runners._cohort_has_reads(m_missing_r2, cdir_rd))
            r1_file = cdir_rd / m_rd["genomes"][0]["reads_r1"]
            r1_bytes = r1_file.read_bytes()
            r1_file.unlink()
            self.assertFalse(runners._cohort_has_reads(m_rd, cdir_rd))
            r1_file.write_bytes(r1_bytes)
            (cdir_rd / m_rd["genomes"][0]["reads_r2"]).unlink()
            self.assertFalse(runners._cohort_has_reads(m_rd, cdir_rd))
            plan_t2 = runners.build_command_plan("kmc3", "T2", cdir_rd, root / "w_del_r2", k=15, cohort_manifest=m_rd)
            rec_del = runners.execute_case(plan_t2, m_rd, cdir_rd, mode="mock")
            self.assertEqual(rec_del["status"], "skipped_no_reads")

            # Ruling 90 Finding 6 (Z23): missing R2 file on a k=31 cohort run in mock mode on T2 & T5
            # at a k off the manifest's (k=25) yields skipped_no_reads with no FileNotFoundError.
            cdir_z23 = root / "cohort_z23"
            m_z23 = self._make_cohort(
                cdir_z23, n_genomes=2, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0,
                read_coverage=6.0, read_length=60, insert_size=110,
            )
            (cdir_z23 / m_z23["genomes"][0]["reads_r2"]).unlink()
            out_z23 = root / "out_z23"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_z23 = cli.main([
                    "run", "--cohort-dir", str(cdir_z23), "--out-dir", str(out_z23),
                    "--workloads", "T2,T5", "--tools", "kmc3,kmtricks", "--k", "25", "--mock",
                ])
            self.assertEqual(rc_z23, 0)
            doc_z23 = runners.loads_strict_json((out_z23 / "bench.json").read_text(encoding="utf-8"))
            by_z23 = {(r["workload"], r["tool"]): r for r in doc_z23["results"]}
            self.assertEqual(by_z23[("T2", "kmc3")]["status"], "skipped_no_reads")
            self.assertEqual(by_z23[("T5", "kmtricks")]["status"], "skipped_no_reads")

            # Ruling 90 Finding 7 (Z24): cohort with reads kept on disk and reads_truth removed from
            # manifest.json runs mock T2 cleanly (ok, no KeyError) at the manifest's k.
            cdir_z24 = root / "cohort_z24"
            m_z24 = self._make_cohort(
                cdir_z24, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0,
                read_coverage=6.0, read_length=60, insert_size=110,
            )
            m_z24_stripped = {
                **m_z24,
                "genomes": [{k: v for k, v in g.items() if k != "reads_truth"} for g in m_z24["genomes"]],
            }
            (cdir_z24 / "manifest.json").write_text(
                json.dumps(m_z24_stripped, indent=2, sort_keys=True, allow_nan=False) + "\n",
                encoding="utf-8",
            )
            out_z24 = root / "out_z24"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_z24 = cli.main([
                    "run", "--cohort-dir", str(cdir_z24), "--out-dir", str(out_z24),
                    "--workloads", "T2", "--tools", "kmc3", "--k", "21", "--mock",
                ])
            self.assertEqual(rc_z24, 0)
            doc_z24 = runners.loads_strict_json((out_z24 / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(len(doc_z24["results"]), 1)
            rec_z24 = doc_z24["results"][0]
            self.assertEqual(rec_z24["status"], "ok")
            self.assertIs(rec_z24["parity"]["ok"], True)
            self.assertGreater(rec_z24["disk"]["kmers_counted"], 0)

    def test_strict_json_readers_and_summarize_reject_nan_and_infinity(self):
        # Ruling 90 Finding 9: summarize and every JSON read in scripts/kmer-bench/ must refuse
        # NaN, Infinity, and -Infinity constants without writing any TSV/Markdown output.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            clean_row = {
                "workload": "T1",
                "tool": "grm",
                "variant": "default",
                "k": 15,
                "min_abundance": 1,
                "threads": 4,
                "mem_gb": 8,
                "cohort_genomes": 2,
                "mode": "real",
                "comparable": True,
                "synthetic_placeholder": False,
                "provenance": {"binary_sha256": "a" * 64},
                "commands": [["grm"]],
                "status": "ok",
                "timing": {
                    "wall_seconds": 1.25,
                    "user_seconds": 1.0,
                    "sys_seconds": 0.2,
                    "max_rss_kb": 4096,
                    "exit_status": 0,
                },
                "disk": {
                    "peak_temp_bytes": 100,
                    "final_artifact_bytes": 1000,
                    "peak_total_bytes": 1100,
                    "kmers_counted": 100,
                    "bytes_per_kmer": 10.0,
                },
                "parity": {"ok": True, "checked": True, "self_check": False},
                "self_check_ok": None,
                "stderr_tail": None,
                "notes": "ok",
            }
            base_doc = {"format": runners.BENCH_FORMAT, "cohort_summary": {"n_genomes": 2}, "results": [clean_row]}
            base_json = json.dumps(base_doc, indent=2, sort_keys=True, allow_nan=False)

            # 1. summarize rejects NaN, Infinity, and -Infinity in wall_seconds and in cohort_summary,
            #    writing zero TSV or Markdown files.
            for tok in ("NaN", "Infinity", "-Infinity"):
                with self.subTest(summarize_wall=tok):
                    bad_path = root / f"bench_wall_{tok}.json"
                    bad_path.write_text(base_json.replace("1.25", tok, 1), encoding="utf-8")
                    tsv_out = root / f"out_wall_{tok}.tsv"
                    md_out = root / f"out_wall_{tok}.md"
                    with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                        cli.main([
                            "summarize", "--inputs", str(bad_path),
                            "--tsv-out", str(tsv_out), "--md-out", str(md_out),
                        ])
                    self.assertFalse(tsv_out.exists())
                    self.assertFalse(md_out.exists())

                with self.subTest(summarize_summary_meta=tok):
                    bad_meta = root / f"bench_meta_{tok}.json"
                    bad_meta.write_text(
                        base_json.replace('"n_genomes": 2', f'"n_genomes": {tok}', 1),
                        encoding="utf-8",
                    )
                    tsv_out = root / f"out_meta_{tok}.tsv"
                    md_out = root / f"out_meta_{tok}.md"
                    with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                        cli.main([
                            "summarize", "--inputs", str(bad_meta),
                            "--tsv-out", str(tsv_out), "--md-out", str(md_out),
                        ])
                    self.assertFalse(tsv_out.exists())
                    self.assertFalse(md_out.exists())

            # Subprocess CLI check: summarize exits non-zero and writes zero files on NaN bench.json.
            sub_tsv = root / "sub_nan.tsv"
            sub_md = root / "sub_nan.md"
            proc = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(root / "bench_wall_NaN.json"),
                    "--tsv-out", str(sub_tsv), "--md-out", str(sub_md),
                ],
                isolated=bool(sys.flags.isolated),
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("Non-finite JSON constant not allowed", proc.stderr)
            self.assertFalse(sub_tsv.exists())
            self.assertFalse(sub_md.exists())

            # 2. Direct render_summary_tsv and render_summary_markdown refuse non-finite floats too.
            for bad_f in (float("nan"), float("inf"), float("-inf")):
                row_bad_wall = {**clean_row, "timing": {**clean_row["timing"], "wall_seconds": bad_f}}
                row_bad_bpk = {**clean_row, "disk": {**clean_row["disk"], "bytes_per_kmer": bad_f}}
                with self.assertRaisesRegex(ValueError, "non-finite float"):
                    runners.render_summary_tsv([row_bad_wall])
                with self.assertRaisesRegex(ValueError, "non-finite float"):
                    runners.render_summary_markdown([row_bad_wall])
                with self.assertRaisesRegex(ValueError, "non-finite float"):
                    runners.render_summary_markdown([row_bad_bpk])

            # 3. cli.py run and runners._resolve_sample_paths refuse NaN in manifest.json.
            cdir = root / "cohort_nan_manifest"
            self._make_cohort(
                cdir, n_genomes=2, k=15, core_len=180, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=60, n_plasmids=0, generate_reads=False,
            )
            m_text = (cdir / "manifest.json").read_text(encoding="utf-8")
            (cdir / "manifest.json").write_text(m_text.replace('"seed": 17', '"seed": NaN', 1), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "out_nan_run"),
                    "--workloads", "T1", "--tools", "grm", "--k", "15", "--dry-run",
                ])
            with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                runners._resolve_sample_paths(cdir, None)

            # 4. parity.py readers (read_kset sidecar, read_grm_matrix, verify_grm_unitig_build) refuse NaN.
            space15 = parity.KmerSpace(15)
            kset_p = root / "nan_sidecar.kset"
            parity.write_kset(kset_p, "g0", space15, [space15.mix(0)])
            (root / "nan_sidecar.json").write_text('{"kset_digest": "0000000000000000", "n_kmers": NaN}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                parity.read_kset(kset_p, require_sidecar=True)

            mat_dir = root / "nan_mat"
            mat_dir.mkdir()
            (mat_dir / "matrix.json").write_text('{"k": NaN}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                parity.read_grm_matrix(mat_dir)

            ub_dir = root / "nan_unitigs"
            ub_dir.mkdir()
            (ub_dir / "genomes.tsv").write_text("genome\tunitigs_held\tunitigs_in_part\tkmers_without_unitig\n", encoding="utf-8")
            (ub_dir / "build.json").write_text('{"kind": "unitigs", "graph_kmers": Infinity}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                parity.verify_grm_unitig_build(ub_dir, [[0]], ["g0"], k=15)

    def test_grm_steps_set_rayon_num_threads_and_record_in_bench_json(self):
        # Ruling 123 item 2 (and Ruling 127 P03): every grm step receives RAYON_NUM_THREADS=<threads>
        # (overriding any conflicting parent env) while inheriting parent environment variables, and
        # bench.json records env + notes with RAYON_NUM_THREADS.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=3, k=21, core_len=360, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )

            # Every grm workload/variant plan carries step_env=(("RAYON_NUM_THREADS", str(threads)),);
            # non-grm plans carry an empty step_env tuple, and CommandPlan remains hashable.
            for wl, variant in (
                ("T1", "default"),
                ("T2", "default"),
                ("T3", "default"),
                ("T3", "column-blocks-64"),
                ("T3", "disk-sparse-256"),
                ("T4", "default"),
                ("T5", "default"),
            ):
                p_grm = runners.build_command_plan(
                    "grm", wl, cdir, root / "plan_work", k=31, threads=5, variant=variant, cohort_manifest=manifest
                )
                self.assertEqual(dict(p_grm.step_env), {"RAYON_NUM_THREADS": "5"}, (wl, variant))
                self.assertIsInstance(hash(p_grm), int)
            for other_tool, other_wl in (("kmc3", "T1"), ("bcalm2", "T4")):
                p_other = runners.build_command_plan(
                    other_tool, other_wl, cdir, root / "plan_work", k=21, threads=5, cohort_manifest=manifest
                )
                self.assertEqual(p_other.step_env, ())

            # Real-mode grm stub implementing count and matrix and logging (subcmd, RAYON_NUM_THREADS,
            # inherited parent env var) into work_dir/rayon_env.jsonl on each step.
            grm_stub = _write_exec_script(
                root / "bin" / "grm",
                f"""import json, os, pathlib, struct, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
subcmd = 'count' if 'count' in args else ('matrix' if 'matrix' in args else 'other')
log_entry = json.dumps({{
    'subcmd': subcmd,
    'rayon': os.environ.get('RAYON_NUM_THREADS'),
    'parent_var': os.environ.get('GRM_TEST_PARENT_VAR'),
}}, allow_nan=False)
with open(pathlib.Path.cwd() / 'rayon_env.jsonl', 'a', encoding='utf-8') as lf:
    lf.write(log_entry + '\\n')
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
sp_dir = data_dir / 'species' / sp
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]

def write_mat(mdir, ref_mat, names):
    mdir.mkdir(parents=True, exist_ok=True)
    sp_k = parity.KmerSpace(ref_mat.k)
    words = (len(names) + 63) // 64
    p2i = {{m: i for i, m in enumerate(ref_mat.pattern_masks)}}
    by_p = [[] for _ in ref_mat.pattern_masks]
    for km, m in ref_mat.kmer_to_mask.items():
        by_p[p2i[m]].append(sp_k.mix(km))
    for lst in by_p:
        lst.sort()
    pb, sb, ob, kb = bytearray(), bytearray(), bytearray(), bytearray()
    off = 0
    for pid, m in enumerate(ref_mat.pattern_masks):
        for wi in range(words):
            pb.extend(struct.pack('<Q', (m >> (64 * wi)) & parity.MASK64))
        sb.extend(struct.pack('<I', m.bit_count()))
        ob.extend(struct.pack('<Q', off))
        for mv in by_p[pid]:
            kb.extend(struct.pack('<Q', mv))
        off += len(by_p[pid])
    ob.extend(struct.pack('<Q', off))
    (mdir / 'patterns.bin').write_bytes(pb)
    (mdir / 'support.bin').write_bytes(sb)
    (mdir / 'kmer_offsets.bin').write_bytes(ob)
    (mdir / 'kmers.bin').write_bytes(kb)
    (mdir / 'matrix.json').write_text(json.dumps({{
        'k': ref_mat.k, 'genomes': list(names), 'min_support': ref_mat.min_support,
        'n_patterns': ref_mat.n_patterns, 'kmers_distinct': ref_mat.kmers_distinct,
        'kmers_kept': ref_mat.kmers_kept, 'kmers_rare': ref_mat.kmers_rare,
        'kmers_core': ref_mat.kmers_core, 'kset_digests': [],
    }}, allow_nan=False), encoding='utf-8')

if subcmd == 'count':
    k = int(args[args.index('--k') + 1])
    space = parity.KmerSpace(k)
    kdir = sp_dir / 'ksets'
    kdir.mkdir(parents=True, exist_ok=True)
    for gid in gids:
        res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
        parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
        (kdir / f'{{gid}}.json').write_text(
            json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}, allow_nan=False),
            encoding='utf-8',
        )
    (sp_dir / 'counted.json').write_text(json.dumps({{'k': k}}, allow_nan=False), encoding='utf-8')
elif subcmd == 'matrix':
    ms = int(args[args.index('--min-support') + 1])
    k = parity.loads_strict_json((sp_dir / 'counted.json').read_text(encoding='utf-8'))['k']
    sets = [set(parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1).counts) for gid in gids]
    write_mat(sp_dir / 'matrix', parity.build_reference_matrix(sets, k=k, min_support=ms), gids)
""",
            )

            prev_rayon = os.environ.get("RAYON_NUM_THREADS")
            prev_parent_var = os.environ.get("GRM_TEST_PARENT_VAR")
            os.environ["RAYON_NUM_THREADS"] = "99"
            os.environ["GRM_TEST_PARENT_VAR"] = "keep_me_123"
            try:
                for threads in (3, 5):
                    out_dir = root / f"out_t{threads}"
                    with contextlib.redirect_stdout(io.StringIO()):
                        rc = cli.main([
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                            "--workloads", "T1,T3", "--tools", "grm", "--k", "21",
                            "--threads", str(threads), "--grm-bin", str(grm_stub), "--fail-missing",
                        ])
                    self.assertEqual(rc, 0, threads)
                    doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
                    self.assertEqual(runners.scan_json_for_leaks(doc), [])
                    by_wl = {r["workload"]: r for r in doc["results"]}
                    for wl, want_steps in (("T1", ["count"]), ("T3", ["count", "matrix"])):
                        rec = by_wl[wl]
                        self.assertEqual(rec["status"], "ok", (threads, wl))
                        self.assertEqual(rec["threads"], threads, (threads, wl))
                        self.assertEqual(rec["env"], {"RAYON_NUM_THREADS": str(threads)}, (threads, wl))
                        self.assertIn(f"RAYON_NUM_THREADS={threads}", rec["notes"], (threads, wl))
                        log_path = out_dir / "work" / f"{wl}_grm_default" / "rayon_env.jsonl"
                        seen = [
                            runners.loads_strict_json(ln)
                            for ln in log_path.read_text(encoding="utf-8").splitlines()
                            if ln.strip()
                        ]
                        self.assertEqual(
                            seen,
                            [
                                {"subcmd": step, "rayon": str(threads), "parent_var": "keep_me_123"}
                                for step in want_steps
                            ],
                            (threads, wl),
                        )

                # Non-grm record in bench.json explicitly records empty env dict {}.
                out_other = root / "out_other"
                with contextlib.redirect_stdout(io.StringIO()):
                    rc_other = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_other),
                        "--workloads", "T1", "--tools", "kmc3", "--k", "21", "--threads", "3", "--dry-run",
                    ])
                self.assertEqual(rc_other, 0)
                doc_other = runners.loads_strict_json((out_other / "bench.json").read_text(encoding="utf-8"))
                self.assertEqual(doc_other["results"][0]["env"], {})
            finally:
                if prev_rayon is None:
                    os.environ.pop("RAYON_NUM_THREADS", None)
                else:
                    os.environ["RAYON_NUM_THREADS"] = prev_rayon
                if prev_parent_var is None:
                    os.environ.pop("GRM_TEST_PARENT_VAR", None)
                else:
                    os.environ["GRM_TEST_PARENT_VAR"] = prev_parent_var

    def test_stage_grm_data_dir_refreshes_assemblies_for_new_cohort_in_same_out_dir(self):
        # Ruling 123 item 3 (and Ruling 127 P18/P19): staging a new cohort into an existing
        # grm_data_dir / run_dir overwrites changed FASTA files (including exact same-size changes),
        # never writes through symlinks, removes stale assemblies, and checks new k-mers.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir_a = root / "cohort_a"
            cdir_b = root / "cohort_b"
            manifest_a = self._make_cohort(
                cdir_a, seed=101, n_genomes=3, k=21, core_len=420, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )
            manifest_b = self._make_cohort(
                cdir_b, seed=202, n_genomes=2, k=21, core_len=540, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )

            fa_a0 = (cdir_a / manifest_a["genomes"][0]["fasta"]).read_bytes()
            fa_b0 = (cdir_b / manifest_b["genomes"][0]["fasta"]).read_bytes()
            fa_b1 = (cdir_b / manifest_b["genomes"][1]["fasta"]).read_bytes()
            self.assertNotEqual(fa_a0, fa_b0)
            self.assertEqual(manifest_a["genomes"][0]["genome"], manifest_b["genomes"][0]["genome"])
            self.assertEqual(manifest_a["genomes"][1]["genome"], manifest_b["genomes"][1]["genome"])
            removed_gid = manifest_a["genomes"][2]["genome"]

            # 1. Direct stage_grm_data_dir check: Cohort A -> Cohort B in the same grm_data_dir.
            direct_data = root / "direct_grm_data"
            runners.stage_grm_data_dir(cdir_a, manifest_a, direct_data, "sp")
            fasta_dir = direct_data / "fasta"
            self.assertEqual(gzip.decompress((fasta_dir / "syn_g0000.fna.gz").read_bytes()), fa_a0)
            self.assertTrue((fasta_dir / f"{removed_gid}.fna.gz").is_file())
            stray_fna = fasta_dir / "stale_leftover.fna"
            stray_fna.write_text(">old\n" + ("ACGT" * 6) + "\n", encoding="ascii")

            runners.stage_grm_data_dir(cdir_b, manifest_b, direct_data, "sp")
            self.assertEqual(gzip.decompress((fasta_dir / "syn_g0000.fna.gz").read_bytes()), fa_b0)
            self.assertEqual(gzip.decompress((fasta_dir / "syn_g0001.fna.gz").read_bytes()), fa_b1)
            self.assertFalse((fasta_dir / f"{removed_gid}.fna.gz").exists())
            self.assertFalse(stray_fna.exists())
            self.assertEqual(
                (direct_data / "species" / "sp" / "genomes.txt").read_text(encoding="utf-8"),
                "syn_g0000\nsyn_g0001\n",
            )

            # P18: changed assembly with the EXACT same uncompressed AND gzipped byte size must refresh.
            def _det_gzip(payload: bytes) -> bytes:
                with io.BytesIO() as buf:
                    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, compresslevel=6, mtime=0) as gz:
                        gz.write(payload)
                    return buf.getvalue()

            rng_same = synthetic.DeterministicRng(777)
            seq_same_a = rng_same.random_dna(240)
            raw_same_a = f">same0\n{seq_same_a}\n".encode("ascii")
            gz_same_a = _det_gzip(raw_same_a)
            raw_same_b = b""
            gz_same_b = b""
            bases = "ACGT"
            for pos in range(len(seq_same_a)):
                alt_base = bases[(bases.index(seq_same_a[pos]) + 1) % 4]
                cand_seq = seq_same_a[:pos] + alt_base + seq_same_a[pos + 1 :]
                cand_raw = f">same0\n{cand_seq}\n".encode("ascii")
                cand_gz = _det_gzip(cand_raw)
                if cand_raw != raw_same_a and cand_gz != gz_same_a and len(cand_gz) == len(gz_same_a):
                    raw_same_b = cand_raw
                    gz_same_b = cand_gz
                    break
            self.assertTrue(raw_same_b and gz_same_b, "failed to build equal-size distinct assembly pair")
            self.assertEqual(len(raw_same_a), len(raw_same_b))
            self.assertEqual(len(gz_same_a), len(gz_same_b))
            self.assertNotEqual(raw_same_a, raw_same_b)
            self.assertNotEqual(gz_same_a, gz_same_b)

            cdir_same_a = root / "cohort_same_a"
            cdir_same_b = root / "cohort_same_b"
            (cdir_same_a / "assemblies").mkdir(parents=True)
            (cdir_same_b / "assemblies").mkdir(parents=True)
            (cdir_same_a / "assemblies" / "syn_g0000.fna").write_bytes(raw_same_a)
            (cdir_same_b / "assemblies" / "syn_g0000.fna").write_bytes(raw_same_b)
            same_spec = {
                "seed": 777, "n_genomes": 1, "k": 21, "min_support": 2, "core_len": 240,
                "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0,
            }
            manifest_same_a = {
                "format": synthetic.COHORT_FORMAT,
                "spec": same_spec,
                "cohort_truth": {},
                "genomes": [{"genome": "syn_g0000", "fasta": "assemblies/syn_g0000.fna", "assembly_truth": {"distinct_kmers_min1": 220}}],
            }
            manifest_same_b = {
                "format": synthetic.COHORT_FORMAT,
                "spec": same_spec,
                "cohort_truth": {},
                "genomes": [{"genome": "syn_g0000", "fasta": "assemblies/syn_g0000.fna", "assembly_truth": {"distinct_kmers_min1": 220}}],
            }
            same_data = root / "same_size_grm_data"
            runners.stage_grm_data_dir(cdir_same_a, manifest_same_a, same_data, "sp")
            staged_same = same_data / "fasta" / "syn_g0000.fna.gz"
            self.assertEqual(staged_same.read_bytes(), gz_same_a)
            runners.stage_grm_data_dir(cdir_same_b, manifest_same_b, same_data, "sp")
            self.assertEqual(staged_same.read_bytes(), gz_same_b)
            self.assertEqual(gzip.decompress(staged_same.read_bytes()), raw_same_b)

            # P19: pre-existing symlink at fasta/<gid>.fna.gz (and stale symlink) must NEVER touch
            # an outside target file; staged path must become a regular file with the new cohort bytes.
            outside_sentinel = root / "outside_sentinel.bin"
            sentinel_bytes = b"OUTSIDE_SENTINEL_DO_NOT_MODIFY_9173\n"
            outside_sentinel.write_bytes(sentinel_bytes)
            target_dst = fasta_dir / "syn_g0000.fna.gz"
            if target_dst.exists() or target_dst.is_symlink():
                target_dst.unlink()
            os.symlink(outside_sentinel, target_dst)
            stale_link = fasta_dir / "stale_outside_link.fna.gz"
            os.symlink(outside_sentinel, stale_link)
            self.assertTrue(target_dst.is_symlink())
            self.assertTrue(stale_link.is_symlink())

            runners.stage_grm_data_dir(cdir_b, manifest_b, direct_data, "sp")
            self.assertEqual(outside_sentinel.read_bytes(), sentinel_bytes)
            self.assertFalse(target_dst.is_symlink())
            self.assertTrue(target_dst.is_file())
            self.assertEqual(gzip.decompress(target_dst.read_bytes()), fa_b0)
            self.assertFalse(stale_link.exists() or stale_link.is_symlink())

            # Even if a symlink points to an outside file with identical bytes, replace the symlink.
            outside_same = root / "outside_same.fna.gz"
            outside_same.write_bytes(target_dst.read_bytes())
            target_dst.unlink()
            os.symlink(outside_same, target_dst)
            self.assertTrue(target_dst.is_symlink())
            runners.stage_grm_data_dir(cdir_b, manifest_b, direct_data, "sp")
            self.assertFalse(target_dst.is_symlink())
            self.assertEqual(outside_same.read_bytes(), target_dst.read_bytes())

            # Pre-gzipped source FASTA also refreshes cleanly when bytes differ.
            cdir_gz = root / "cohort_gz"
            (cdir_gz / "assemblies").mkdir(parents=True)
            rng_gz = synthetic.DeterministicRng(303)
            new_seq = f">gz0\n{rng_gz.random_dna(180)}\n".encode("ascii")
            new_gz = gzip.compress(new_seq, compresslevel=6, mtime=0)
            (cdir_gz / "assemblies" / "syn_g0000.fna.gz").write_bytes(new_gz)
            manifest_gz = {
                "format": synthetic.COHORT_FORMAT,
                "spec": {"seed": 303, "n_genomes": 1, "k": 21, "min_support": 2, "core_len": 180, "n_plasmids": 0, "generate_reads": False, "read_coverage": 0, "error_rate": 0},
                "cohort_truth": {},
                "genomes": [
                    {"genome": "syn_g0000", "fasta": "assemblies/syn_g0000.fna.gz", "assembly_truth": {"distinct_kmers_min1": 160}},
                ],
            }
            runners.stage_grm_data_dir(cdir_gz, manifest_gz, direct_data, "sp")
            self.assertEqual((fasta_dir / "syn_g0000.fna.gz").read_bytes(), new_gz)
            self.assertEqual(gzip.decompress((fasta_dir / "syn_g0000.fna.gz").read_bytes()), new_seq)
            self.assertFalse((fasta_dir / "syn_g0001.fna.gz").exists())

            # 2. End-to-end execute_case check in the SAME run_dir with a grm stub reading staged .fna.gz files.
            grm_stub = _write_exec_script(
                root / "bin" / "grm_count",
                f"""import json, pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
k = int(args[args.index('--k') + 1])
space = parity.KmerSpace(k)
sp_dir = data_dir / 'species' / sp
kdir = sp_dir / 'ksets'
kdir.mkdir(parents=True, exist_ok=True)
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]
for gid in gids:
    res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
    parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
    (kdir / f'{{gid}}.json').write_text(
        json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}, allow_nan=False),
        encoding='utf-8',
    )
""",
            )
            shared_run_dir = root / "shared_run"
            plan_a = runners.build_command_plan(
                "grm", "T1", cdir_a, shared_run_dir, k=21, binary_override=str(grm_stub), cohort_manifest=manifest_a
            )
            rec_a = runners.execute_case(plan_a, manifest_a, cdir_a, mode="real", skip_missing=False)
            self.assertEqual(rec_a["status"], "ok", rec_a)
            self.assertTrue(rec_a["parity"]["ok"])
            self.assertEqual(rec_a["parity"]["genomes_passed"], 3)

            plan_b = runners.build_command_plan(
                "grm", "T1", cdir_b, shared_run_dir, k=21, binary_override=str(grm_stub), cohort_manifest=manifest_b
            )
            self.assertEqual(plan_a.grm_data_dir, plan_b.grm_data_dir)
            rec_b = runners.execute_case(plan_b, manifest_b, cdir_b, mode="real", skip_missing=False)
            self.assertEqual(rec_b["status"], "ok", rec_b)
            self.assertTrue(rec_b["parity"]["ok"])
            self.assertEqual(rec_b["parity"]["genomes_passed"], 2)
            want_b_kmers = sum(g["assembly_truth"]["distinct_kmers_min1"] for g in manifest_b["genomes"])
            self.assertEqual(rec_b["disk"]["kmers_counted"], want_b_kmers)

            staged_dir = pathlib.Path(plan_b.grm_data_dir) / "fasta"
            self.assertEqual(gzip.decompress((staged_dir / "syn_g0000.fna.gz").read_bytes()), fa_b0)
            self.assertEqual(gzip.decompress((staged_dir / "syn_g0001.fna.gz").read_bytes()), fa_b1)
            self.assertFalse((staged_dir / f"{removed_gid}.fna.gz").exists())

    def test_grm_disk_sparse_256_not_runnable_or_comparable_off_k31(self):
        # Ruling 123 item 4 (and Ruling 127 P08): disk-sparse-256 counts at k=31 when no count step runs;
        # at any other k (below OR above 31, including k=32) it is marked comparable=False and
        # executable=False with a clear reason, and runs 0 steps.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort31"
            manifest = self._make_cohort(
                cdir, seed=404, n_genomes=3, k=31, core_len=360, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )
            call_log = root / "disk_sparse_calls.log"
            grm_stub = _write_exec_script(
                root / "bin" / "grm_ds",
                f"""import json, pathlib, struct, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(args) + '\\n')
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
ms = int(args[args.index('--min-support') + 1])
sp_dir = data_dir / 'species' / sp
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]
sets = [set(parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=31, min_abundance=1).counts) for gid in gids]
ref_mat = parity.build_reference_matrix(sets, k=31, min_support=ms)
mdir = sp_dir / 'matrix'
mdir.mkdir(parents=True, exist_ok=True)
sp_k = parity.KmerSpace(31)
words = (len(gids) + 63) // 64
p2i = {{m: i for i, m in enumerate(ref_mat.pattern_masks)}}
by_p = [[] for _ in ref_mat.pattern_masks]
for km, m in ref_mat.kmer_to_mask.items():
    by_p[p2i[m]].append(sp_k.mix(km))
for lst in by_p:
    lst.sort()
pb, sb, ob, kb = bytearray(), bytearray(), bytearray(), bytearray()
off = 0
for pid, m in enumerate(ref_mat.pattern_masks):
    for wi in range(words):
        pb.extend(struct.pack('<Q', (m >> (64 * wi)) & parity.MASK64))
    sb.extend(struct.pack('<I', m.bit_count()))
    ob.extend(struct.pack('<Q', off))
    for mv in by_p[pid]:
        kb.extend(struct.pack('<Q', mv))
    off += len(by_p[pid])
ob.extend(struct.pack('<Q', off))
(mdir / 'patterns.bin').write_bytes(pb)
(mdir / 'support.bin').write_bytes(sb)
(mdir / 'kmer_offsets.bin').write_bytes(ob)
(mdir / 'kmers.bin').write_bytes(kb)
(mdir / 'matrix.json').write_text(json.dumps({{
    'k': 31, 'genomes': list(gids), 'min_support': ms,
    'n_patterns': ref_mat.n_patterns, 'kmers_distinct': ref_mat.kmers_distinct,
    'kmers_kept': ref_mat.kmers_kept, 'kmers_rare': ref_mat.kmers_rare,
    'kmers_core': ref_mat.kmers_core, 'kset_digests': [],
}}, allow_nan=False), encoding='utf-8')
""",
            )

            for off_k in (15, 21, 32):
                with self.subTest(k=off_k):
                    plan_off = runners.build_command_plan(
                        "grm", "T3", cdir, root / f"work_k{off_k}", k=off_k, min_support=2,
                        variant="disk-sparse-256", binary_override=str(grm_stub), cohort_manifest=manifest,
                    )
                    self.assertFalse(plan_off.comparable)
                    self.assertFalse(plan_off.executable)
                    self.assertIsNotNone(plan_off.not_comparable_reason)
                    self.assertIn("k = 31", plan_off.not_comparable_reason or "")
                    self.assertIn(f"k = {off_k}", plan_off.not_comparable_reason or "")
                    self.assertEqual(plan_off.notes, plan_off.not_comparable_reason)

                    rec_dry = runners.execute_case(plan_off, manifest, cdir, mode="dry-run")
                    self.assertEqual(rec_dry["status"], "not_comparable")
                    self.assertFalse(rec_dry["comparable"])

                    rec_mock = runners.execute_case(plan_off, manifest, cdir, mode="mock")
                    self.assertEqual(rec_mock["status"], "not_comparable")
                    self.assertFalse(rec_mock["comparable"])
                    self.assertEqual(rec_mock["notes"], plan_off.not_comparable_reason)
                    self.assertEqual(rec_mock["parity"]["kind"], "not_comparable")
                    self.assertEqual(rec_mock["parity"]["reason"], plan_off.not_comparable_reason)
                    self.assertIsNone(rec_mock["timing"])

                    rec_real = runners.execute_case(plan_off, manifest, cdir, mode="real", skip_missing=False)
                    self.assertEqual(rec_real["status"], "not_comparable")
                    self.assertFalse(rec_real["comparable"])
                    self.assertEqual(rec_real["notes"], plan_off.not_comparable_reason)
                    self.assertEqual(rec_real["parity"]["kind"], "not_comparable")
                    self.assertEqual(rec_real["parity"]["reason"], plan_off.not_comparable_reason)
                    self.assertIsNone(rec_real["timing"])
                    self.assertFalse(call_log.exists())

            # At k=31, disk-sparse-256 stays comparable, executable, and passes in mock and real modes.
            plan31 = runners.build_command_plan(
                "grm", "T3", cdir, root / "work_k31", k=31, min_support=2,
                variant="disk-sparse-256", binary_override=str(grm_stub), cohort_manifest=manifest,
            )
            self.assertTrue(plan31.comparable)
            self.assertTrue(plan31.executable)
            self.assertIsNone(plan31.not_comparable_reason)

            rec_mock31 = runners.execute_case(plan31, manifest, cdir, mode="mock")
            self.assertEqual(rec_mock31["status"], "ok")
            self.assertTrue(rec_mock31["comparable"])

            rec_real31 = runners.execute_case(plan31, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_real31["status"], "ok", rec_real31)
            self.assertTrue(rec_real31["comparable"])
            self.assertTrue(rec_real31["parity"]["ok"])
            lines = call_log.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 1)
            self.assertIn("--disk-sparse", lines[0])

    def test_cli_and_plan_refuse_invalid_threads_and_k_without_traceback(self):
        # Ruling 127 item 1: refuse --threads < 1 and --k outside 5..=32 upfront in cli.py
        # (non-zero exit, clean message, zero Python traceback) and in build_command_plan.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            self._make_cohort(
                cdir, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            ref_fa = cdir / "assemblies" / "syn_g0000.fna"
            iso = bool(sys.flags.isolated)

            # 1. CLI --threads 0 and --threads -1 rejected on plan and run (dry-run & mock).
            for bad_threads in ("0", "-1"):
                for subcmd, extra in (
                    ("plan", ["--json-out", str(root / f"plan_t_{bad_threads}.json")]),
                    ("run", ["--dry-run"]),
                    ("run", ["--mock"]),
                ):
                    out_dir = root / f"out_{subcmd}_t_{bad_threads}"
                    with self.subTest(subcmd=subcmd, threads=bad_threads, extra=extra):
                        proc = common.run_guarded_cli_subprocess(
                            [
                                subcmd, "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                                "--workloads", "T1", "--tools", "grm", "--k", "21",
                                "--threads", bad_threads, *extra,
                            ],
                            isolated=iso,
                        )
                        self.assertNotEqual(proc.returncode, 0, (subcmd, bad_threads, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr)
                        self.assertNotIn("Traceback", proc.stdout)
                        self.assertIn("--threads", proc.stderr)
                        self.assertIn(">= 1", proc.stderr)
                        self.assertFalse((out_dir / "bench.json").exists())

            # 2. CLI --k 41 and --k 4 rejected on plan, run, generate, and verify-parity with 5..=32 range.
            for bad_k in ("41", "4"):
                cli_cases = (
                    ("plan", ["plan", "--cohort-dir", str(cdir), "--out-dir", str(root / f"out_plan_k_{bad_k}"), "--k", bad_k]),
                    ("run_dry", ["run", "--cohort-dir", str(cdir), "--out-dir", str(root / f"out_dry_k_{bad_k}"), "--k", bad_k, "--dry-run"]),
                    ("run_mock", ["run", "--cohort-dir", str(cdir), "--out-dir", str(root / f"out_mock_k_{bad_k}"), "--k", bad_k, "--mock"]),
                    ("generate", ["generate", "--out", str(root / f"gen_k_{bad_k}"), "--k", bad_k, "--no-reads"]),
                    (
                        "verify_parity",
                        [
                            "verify-parity", "--mode", "set", "--k", bad_k,
                            "--reference", str(ref_fa), "--candidate-dump", str(ref_fa),
                        ],
                    ),
                )
                for label, argv in cli_cases:
                    with self.subTest(case=label, k=bad_k):
                        proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                        self.assertNotEqual(proc.returncode, 0, (label, bad_k, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr)
                        self.assertNotIn("Traceback", proc.stdout)
                        self.assertIn("5..=32", proc.stderr)

            # 3. Direct build_command_plan refuses threads < 1 and k outside 5..=32, accepts bounds.
            for bad_t in (0, -1, -8, False):
                with self.assertRaisesRegex(ValueError, "threads must be >= 1"):
                    runners.build_command_plan("grm", "T1", cdir, root / "w_bad_t", k=21, threads=bad_t)
            for bad_k_int in (0, 4, 33, 41, -5, True):
                with self.assertRaisesRegex(ValueError, r"5\.\.=32"):
                    runners.build_command_plan("grm", "T1", cdir, root / "w_bad_k", k=bad_k_int, threads=1)
            for ok_k in (parity.MIN_K, parity.MAX_K):
                ok_plan = runners.build_command_plan("grm", "T1", cdir, root / f"w_ok_k{ok_k}", k=ok_k, threads=1)
                self.assertEqual(ok_plan.k, ok_k)
                self.assertEqual(ok_plan.threads, 1)

    def test_mem_gb_recorded_only_for_commands_with_memory_cap(self):
        # Ruling 127 item 2: mem_gb is recorded as int ONLY for tools whose timed command passes
        # a memory cap flag (fastk -M<mem_gb>, kmc3 -m<mem_gb>), and None (JSON null) for all others.
        capped_tools = {"fastk": "-M12", "kmc3": "-m12"}
        uncapped_tools = {"grm", "jellyfish", "ntcard", "kmtricks", "ggcat", "cuttlefish2", "bcalm2"}
        self.assertEqual(set(capped_tools) | uncapped_tools, set(runners.TOOL_REGISTRY))
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=2, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=True,
            )

            # 1. Direct build_command_plan across every (tool, workload, variant).
            seen_direct = 0
            for tool, meta in runners.TOOL_REGISTRY.items():
                for wl in meta["workloads"]:
                    variants = ("default", "column-blocks-64", "disk-sparse-256") if (tool == "grm" and wl == "T3") else ("default",)
                    for variant in variants:
                        plan = runners.build_command_plan(
                            tool, wl, cdir, root / "plan_work",
                            k=31, threads=4, mem_gb=12, variant=variant, cohort_manifest=manifest,
                        )
                        flat_argv = [tok for step in plan.steps for tok in step]
                        if tool in capped_tools:
                            self.assertIsInstance(plan.mem_gb, int, (tool, wl, variant))
                            self.assertEqual(plan.mem_gb, 12, (tool, wl, variant))
                            self.assertIn(capped_tools[tool], flat_argv, (tool, wl, variant))
                        else:
                            self.assertIsNone(plan.mem_gb, (tool, wl, variant))
                            self.assertNotIn("-M12", flat_argv, (tool, wl, variant))
                            self.assertNotIn("-m12", flat_argv, (tool, wl, variant))
                            self.assertNotIn("-max-memory", flat_argv, (tool, wl, variant))
                        seen_direct += 1
            self.assertEqual(seen_direct, 22)

            # 2. CLI plan and CLI run (--dry-run) serialize mem_gb as int vs JSON null cleanly.
            plan_json = root / "plan.json"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_plan = cli.main([
                    "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "out_plan"),
                    "--workloads", "all", "--tools", "all", "--k", "31", "--threads", "4",
                    "--mem-gb", "12", "--include-grm-variants", "--json-out", str(plan_json),
                ])
            self.assertEqual(rc_plan, 0)
            plan_doc = runners.loads_strict_json(plan_json.read_text(encoding="utf-8"))
            self.assertEqual(len(plan_doc["cases"]), 22)
            for case in plan_doc["cases"]:
                want_mem = 12 if case["tool"] in capped_tools else None
                self.assertEqual(case["mem_gb"], want_mem, (case["tool"], case["workload"], case["variant"]))

            out_run = root / "out_run"
            with contextlib.redirect_stdout(io.StringIO()):
                rc_run = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_run),
                    "--workloads", "all", "--tools", "all", "--k", "31", "--threads", "4",
                    "--mem-gb", "12", "--include-grm-variants", "--dry-run",
                ])
            self.assertEqual(rc_run, 0)
            bench_doc = runners.loads_strict_json((out_run / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(bench_doc), [])
            self.assertEqual(len(bench_doc["results"]), 22)
            for rec in bench_doc["results"]:
                want_mem = 12 if rec["tool"] in capped_tools else None
                self.assertEqual(rec["mem_gb"], want_mem, (rec["tool"], rec["workload"], rec["variant"]))

    def test_t2_min_abundance_matches_timed_command_bound(self):
        # Ruling 127 item 2: jellyfish count, ntcard, and grm T2/T5 take no min-abundance=2 filter,
        # so they record min_abundance == 1; fastk (-t2) and kmc3 (-ci2) record min_abundance == 2.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort"
            manifest = self._make_cohort(
                cdir, n_genomes=2, k=21, core_len=420, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=True,
            )
            g0_rd = manifest["genomes"][0]["reads_truth"]
            self.assertLess(g0_rd["distinct_kmers_min2"], g0_rd["distinct_kmers_min1"])

            # 1. Direct CommandPlan checks (both default min_abundance=None and explicit min_abundance=2).
            for explicit_min in (None, 2):
                p_jf = runners.build_command_plan("jellyfish", "T2", cdir, root / "w", k=21, min_abundance=explicit_min, cohort_manifest=manifest)
                p_nt = runners.build_command_plan("ntcard", "T2", cdir, root / "w", k=21, min_abundance=explicit_min, cohort_manifest=manifest)
                p_fk = runners.build_command_plan("fastk", "T2", cdir, root / "w", k=21, min_abundance=explicit_min, cohort_manifest=manifest)
                p_km = runners.build_command_plan("kmc3", "T2", cdir, root / "w", k=21, min_abundance=explicit_min, cohort_manifest=manifest)
                p_grm_t2 = runners.build_command_plan("grm", "T2", cdir, root / "w", k=21, min_abundance=explicit_min, cohort_manifest=manifest)
                p_grm_t5 = runners.build_command_plan("grm", "T5", cdir, root / "w", k=21, min_abundance=explicit_min, cohort_manifest=manifest)
                self.assertEqual(p_jf.min_abundance, 1)
                self.assertEqual(p_nt.min_abundance, 1)
                self.assertEqual(p_grm_t2.min_abundance, 1)
                self.assertEqual(p_grm_t5.min_abundance, 1)
                self.assertNotIn("-L", p_jf.steps[0])
                self.assertEqual(p_fk.min_abundance, 2)
                self.assertIn("-t2", p_fk.steps[0])
                self.assertEqual(p_km.min_abundance, 2)
                self.assertIn("-ci2", p_km.steps[0])
            for wl in ("T2", "T5"):
                grm_plan = runners.build_command_plan("grm", wl, cdir, root / "w_grm", k=21, cohort_manifest=manifest)
                grm_rec = runners.execute_case(grm_plan, manifest, cdir, mode="dry-run")
                self.assertEqual(grm_rec["min_abundance"], 1, wl)

            # 2. End-to-end bench.json + summary.tsv via cli.py run --mock on T2.
            out_dir = root / "out_t2"
            with contextlib.redirect_stdout(io.StringIO()):
                rc = cli.main([
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                    "--workloads", "T2", "--tools", "jellyfish,ntcard,fastk,kmc3", "--k", "21", "--mock",
                ])
            self.assertEqual(rc, 0)
            doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc), [])
            by_tool = {r["tool"]: r for r in doc["results"]}
            self.assertEqual(by_tool["jellyfish"]["min_abundance"], 1)
            self.assertEqual(by_tool["ntcard"]["min_abundance"], 1)
            self.assertEqual(by_tool["fastk"]["min_abundance"], 2)
            self.assertEqual(by_tool["kmc3"]["min_abundance"], 2)
            self.assertEqual(by_tool["jellyfish"]["parity"]["set"]["expected_distinct"], g0_rd["distinct_kmers_min1"])
            self.assertEqual(by_tool["ntcard"]["disk"]["kmers_counted"], g0_rd["distinct_kmers_min1"])
            self.assertEqual(by_tool["fastk"]["parity"]["set"]["expected_distinct"], g0_rd["distinct_kmers_min2"])
            self.assertEqual(by_tool["kmc3"]["parity"]["set"]["expected_distinct"], g0_rd["distinct_kmers_min2"])

            tsv_lines = (out_dir / "summary.tsv").read_text(encoding="utf-8").splitlines()
            tool_idx = runners.TSV_COLUMNS.index("tool")
            min_idx = runners.TSV_COLUMNS.index("min_abundance")
            tsv_min = {ln.split("\t")[tool_idx]: int(ln.split("\t")[min_idx]) for ln in tsv_lines[1:]}
            self.assertEqual(tsv_min, {"jellyfish": 1, "ntcard": 1, "fastk": 2, "kmc3": 2})

    def test_prepare_grm_prerequisites_cleans_matrix_partials_before_grm_step(self):
        # Ruling 127 item 6: _prepare_grm_prerequisites removes stale matrix-partials (directory,
        # file, or symlink without following target) once before each grm case.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort31"
            manifest = self._make_cohort(
                cdir, seed=505, n_genomes=3, k=31, core_len=360, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=120, n_plasmids=1, plasmid_len=160,
                generate_reads=False,
            )

            # Real-mode grm stub that fails immediately if matrix-partials still exists at step start.
            grm_stub = _write_exec_script(
                root / "bin" / "grm_partials_guard",
                f"""import json, pathlib, struct, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
ms = int(args[args.index('--min-support') + 1])
sp_dir = data_dir / 'species' / sp
partials = sp_dir / 'matrix-partials'
if partials.exists() or partials.is_symlink():
    sys.stderr.write('stale matrix-partials directory was not removed before grm step\\n')
    sys.exit(9)
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]
sets = [set(parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=31, min_abundance=1).counts) for gid in gids]
ref_mat = parity.build_reference_matrix(sets, k=31, min_support=ms)
mdir = sp_dir / 'matrix'
mdir.mkdir(parents=True, exist_ok=True)
sp_k = parity.KmerSpace(31)
words = (len(gids) + 63) // 64
p2i = {{m: i for i, m in enumerate(ref_mat.pattern_masks)}}
by_p = [[] for _ in ref_mat.pattern_masks]
for km, m in ref_mat.kmer_to_mask.items():
    by_p[p2i[m]].append(sp_k.mix(km))
for lst in by_p:
    lst.sort()
pb, sb, ob, kb = bytearray(), bytearray(), bytearray(), bytearray()
off = 0
for pid, m in enumerate(ref_mat.pattern_masks):
    for wi in range(words):
        pb.extend(struct.pack('<Q', (m >> (64 * wi)) & parity.MASK64))
    sb.extend(struct.pack('<I', m.bit_count()))
    ob.extend(struct.pack('<Q', off))
    for mv in by_p[pid]:
        kb.extend(struct.pack('<Q', mv))
    off += len(by_p[pid])
ob.extend(struct.pack('<Q', off))
(mdir / 'patterns.bin').write_bytes(pb)
(mdir / 'support.bin').write_bytes(sb)
(mdir / 'kmer_offsets.bin').write_bytes(ob)
(mdir / 'kmers.bin').write_bytes(kb)
(mdir / 'matrix.json').write_text(json.dumps({{
    'k': 31, 'genomes': list(gids), 'min_support': ms,
    'n_patterns': ref_mat.n_patterns, 'kmers_distinct': ref_mat.kmers_distinct,
    'kmers_kept': ref_mat.kmers_kept, 'kmers_rare': ref_mat.kmers_rare,
    'kmers_core': ref_mat.kmers_core, 'kset_digests': [],
}}, allow_nan=False), encoding='utf-8')
""",
            )

            plan = runners.build_command_plan(
                "grm", "T3", cdir, root / "work_ds", k=31, min_support=2,
                variant="disk-sparse-256", binary_override=str(grm_stub), cohort_manifest=manifest,
            )
            self.assertIsNotNone(plan.grm_data_dir)
            sp_dir = pathlib.Path(plan.grm_data_dir or "") / "species" / plan.species_slug

            # 1. Pre-populate matrix-partials/stale.bin before a real-mode T3 disk-sparse-256 run.
            partials_dir = sp_dir / "matrix-partials"
            partials_dir.mkdir(parents=True, exist_ok=True)
            (partials_dir / "stale.bin").write_bytes(b"STALE_PARTIAL_BYTES")
            rec = runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec["status"], "ok", rec)
            self.assertTrue(rec["parity"]["ok"])
            self.assertFalse(partials_dir.exists())

            # 2. Direct _prepare_grm_prerequisites also removes matrix-partials as file or symlink
            # without touching an outside target directory.
            partials_dir.write_bytes(b"stale_file")
            runners._prepare_grm_prerequisites(plan, manifest, cdir)
            self.assertFalse(partials_dir.exists())

            outside_dir = root / "outside_partials_dir"
            outside_dir.mkdir()
            outside_file = outside_dir / "keep.bin"
            outside_file.write_bytes(b"KEEP_OUTSIDE_DIR")
            os.symlink(outside_dir, partials_dir)
            self.assertTrue(partials_dir.is_symlink())
            runners._prepare_grm_prerequisites(plan, manifest, cdir)
            self.assertFalse(partials_dir.exists() or partials_dir.is_symlink())
            self.assertEqual(outside_file.read_bytes(), b"KEEP_OUTSIDE_DIR")

    def test_refuse_symlinked_grm_staging_dirs_without_touching_outside_files(self):
        # Ruling 131 + Ruling 138 (M03, M07, M09): refuse live symlinks, dangling symlinks, and
        # plain files at grm_data, fasta/, species/, and species/<slug>/ BEFORE staging, clearing
        # plan.temp_dirs, or touching any entry inside an outside directory, with exact full
        # 1-line refusal messages.
        def _snapshot_tree(base: pathlib.Path):
            snap = {}
            for dirpath, dirnames, filenames in os.walk(base, followlinks=False):
                cur = pathlib.Path(dirpath)
                rel_dir = cur.relative_to(base).as_posix()
                snap[rel_dir] = ("dir", None)
                for dname in sorted(dirnames):
                    dp = cur / dname
                    rel = dp.relative_to(base).as_posix()
                    if dp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(dp))
                for fname in sorted(filenames):
                    fp = cur / fname
                    rel = fp.relative_to(base).as_posix()
                    if fp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(fp))
                    else:
                        snap[rel] = ("file", fp.read_bytes())
            return snap

        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort31"
            manifest = self._make_cohort(
                cdir, seed=601, n_genomes=2, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            call_log = root / "grm_stub_calls.log"
            grm_stub = _write_exec_script(
                root / "bin" / "grm_never_called",
                f"""import sys
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.exit(99)
""",
            )

            # 1. Live symlink at all four GRM directory levels on grm T3 (plan.temp_dirs includes ksets).
            slug = "synthetic_sp"
            scenarios = (
                ("fasta", "grm fasta"),
                ("species_slug", f"grm species/{slug}"),
                ("species", "grm species"),
                ("grm_data", "grm grm_data"),
            )
            for kind, label in scenarios:
                with self.subTest(live_symlink=kind):
                    run_dir = root / f"run_{kind}"
                    plan = runners.build_command_plan(
                        "grm", "T3", cdir, run_dir, k=31, min_support=2,
                        species_slug=slug, binary_override=str(grm_stub), cohort_manifest=manifest,
                    )
                    grm_data = pathlib.Path(plan.grm_data_dir or "")
                    outside = root / f"outside_{kind}"
                    outside.mkdir(parents=True, exist_ok=True)

                    if kind == "fasta":
                        (outside / "syn_g0000.fna.gz").write_bytes(b"OUTSIDE_FASTA_EXISTING_01\n")
                        (outside / "stale_outside.fna.gz").write_bytes(b"OUTSIDE_FASTA_STALE_02\n")
                        (outside / "unrelated.txt").write_bytes(b"KEEP_OUTSIDE_FASTA\n")
                        (grm_data / "species" / slug).mkdir(parents=True, exist_ok=True)
                        link_path = grm_data / "fasta"
                    elif kind == "species_slug":
                        (outside / "genomes.txt").write_bytes(b"outside_g0\noutside_g1\n")
                        (outside / "ksets").mkdir()
                        (outside / "ksets" / "sentinel.kset").write_bytes(b"OUTSIDE_KSET_SENTINEL\n")
                        (outside / "matrix").mkdir()
                        (outside / "matrix" / "sentinel.bin").write_bytes(b"OUTSIDE_MATRIX_SENTINEL\n")
                        (outside / "matrix-partials").mkdir()
                        (outside / "matrix-partials" / "sentinel.bin").write_bytes(b"OUTSIDE_PARTIALS_SENTINEL\n")
                        (outside / "counted.json").write_bytes(b'{"sentinel": true}\n')
                        (grm_data / "fasta").mkdir(parents=True, exist_ok=True)
                        (grm_data / "species").mkdir(parents=True, exist_ok=True)
                        link_path = grm_data / "species" / slug
                    elif kind == "species":
                        sp_out = outside / slug
                        (sp_out / "ksets").mkdir(parents=True)
                        (sp_out / "matrix-partials").mkdir(parents=True)
                        (sp_out / "genomes.txt").write_bytes(b"outside_sp_g0\n")
                        (sp_out / "ksets" / "sentinel.kset").write_bytes(b"OUTSIDE_SPECIES_KSET\n")
                        (sp_out / "matrix-partials" / "sentinel.bin").write_bytes(b"OUTSIDE_SPECIES_PARTIAL\n")
                        (grm_data / "fasta").mkdir(parents=True, exist_ok=True)
                        link_path = grm_data / "species"
                    else:
                        (outside / "fasta").mkdir()
                        (outside / "fasta" / "stale_outside.fna.gz").write_bytes(b"OUTSIDE_ROOT_FASTA\n")
                        sp_out = outside / "species" / slug
                        (sp_out / "ksets").mkdir(parents=True)
                        (sp_out / "genomes.txt").write_bytes(b"outside_root_g0\n")
                        (sp_out / "ksets" / "sentinel.kset").write_bytes(b"OUTSIDE_ROOT_KSET\n")
                        grm_data.parent.mkdir(parents=True, exist_ok=True)
                        link_path = grm_data
                    os.symlink(outside, link_path)

                    want_msg = f"refusing symlinked {label} directory: {link_path}"
                    before = _snapshot_tree(outside)

                    with self.assertRaises(runners.CaseRefusedError) as cm_stage:
                        runners.stage_grm_data_dir(cdir, manifest, grm_data, slug)
                    self.assertEqual(str(cm_stage.exception), want_msg)
                    self.assertEqual(_snapshot_tree(outside), before)

                    with self.assertRaises(runners.CaseRefusedError) as cm_pre:
                        runners._prepare_grm_prerequisites(plan, manifest, cdir)
                    self.assertEqual(str(cm_pre.exception), want_msg)
                    self.assertEqual(_snapshot_tree(outside), before)

                    with self.assertRaises(runners.CaseRefusedError) as cm_exec:
                        runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
                    self.assertEqual(str(cm_exec.exception), want_msg)
                    self.assertEqual(_snapshot_tree(outside), before)
                    self.assertFalse(call_log.exists())

            # 2. Dangling symlink (target does not exist) at all four GRM directory levels (M03, M09).
            for kind, label in scenarios:
                with self.subTest(dangling_symlink=kind):
                    run_dir = root / f"run_dangling_{kind}"
                    plan = runners.build_command_plan(
                        "grm", "T3", cdir, run_dir, k=31, min_support=2,
                        species_slug=slug, binary_override=str(grm_stub), cohort_manifest=manifest,
                    )
                    grm_data = pathlib.Path(plan.grm_data_dir or "")
                    missing_target = root / f"nonexistent_target_{kind}"
                    self.assertFalse(missing_target.exists())
                    if kind == "fasta":
                        grm_data.mkdir(parents=True, exist_ok=True)
                        link_path = grm_data / "fasta"
                    elif kind == "species_slug":
                        (grm_data / "species").mkdir(parents=True, exist_ok=True)
                        link_path = grm_data / "species" / slug
                    elif kind == "species":
                        grm_data.mkdir(parents=True, exist_ok=True)
                        link_path = grm_data / "species"
                    else:
                        grm_data.parent.mkdir(parents=True, exist_ok=True)
                        link_path = grm_data
                    os.symlink(missing_target, link_path)
                    self.assertTrue(link_path.is_symlink())
                    self.assertFalse(link_path.exists())

                    want_msg = f"refusing symlinked {label} directory: {link_path}"
                    for call in (
                        lambda: runners.stage_grm_data_dir(cdir, manifest, grm_data, slug),
                        lambda: runners._prepare_grm_prerequisites(plan, manifest, cdir),
                        lambda: runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False),
                    ):
                        with self.assertRaises(runners.CaseRefusedError) as cm:
                            call()
                        self.assertEqual(str(cm.exception), want_msg)
                    self.assertTrue(link_path.is_symlink())
                    self.assertFalse(missing_target.exists())
                    self.assertFalse(call_log.exists())

            # 3. Non-directory plain file at all four GRM directory levels (M07, M09).
            for kind, label in scenarios:
                with self.subTest(regular_file=kind):
                    run_dir = root / f"run_reg_{kind}"
                    plan = runners.build_command_plan(
                        "grm", "T3", cdir, run_dir, k=31, min_support=2,
                        species_slug=slug, binary_override=str(grm_stub), cohort_manifest=manifest,
                    )
                    grm_data = pathlib.Path(plan.grm_data_dir or "")
                    if kind == "fasta":
                        grm_data.mkdir(parents=True, exist_ok=True)
                        blocker = grm_data / "fasta"
                    elif kind == "species_slug":
                        (grm_data / "species").mkdir(parents=True, exist_ok=True)
                        blocker = grm_data / "species" / slug
                    elif kind == "species":
                        grm_data.mkdir(parents=True, exist_ok=True)
                        blocker = grm_data / "species"
                    else:
                        grm_data.parent.mkdir(parents=True, exist_ok=True)
                        blocker = grm_data
                    blocker.write_bytes(b"REGULAR_FILE_SENTINEL\n")

                    want_msg = f"refusing non-directory {label} path: {blocker}"
                    for call in (
                        lambda: runners.stage_grm_data_dir(cdir, manifest, grm_data, slug),
                        lambda: runners._prepare_grm_prerequisites(plan, manifest, cdir),
                        lambda: runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False),
                    ):
                        with self.assertRaises(runners.CaseRefusedError) as cm:
                            call()
                        self.assertEqual(str(cm.exception), want_msg)
                    self.assertEqual(blocker.read_bytes(), b"REGULAR_FILE_SENTINEL\n")
                    self.assertFalse(call_log.exists())

    def test_execute_case_empties_temp_dirs_before_case_start(self):
        # Ruling 131 + Ruling 138 (M26): execute_case clears leftover files inside a real tmp/
        # before DiskSampler starts, refuses a symlinked tmp/ without touching outside files,
        # and _remove_path_safely directly unlinks a symlinked out/ or tmp/ without following it.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort21"
            manifest = self._make_cohort(
                cdir, seed=602, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            jf_stub = _write_exec_script(
                root / "bin" / "jellyfish_fast",
                f"""import pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if args == ['--version']:
    print('jellyfish 2.3.1')
    sys.exit(0)
if args and args[0] == 'count':
    k = int(args[args.index('-m') + 1])
    out_path = pathlib.Path(args[args.index('-o') + 1])
    fasta_path = pathlib.Path(args[-1])
    space = parity.KmerSpace(k)
    res = parity.count_file(fasta_path, k=k, min_abundance=1)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f'{{space.decode(km)}}\\t{{cnt}}\\n' for km, cnt in sorted(res.counts.items())]
    out_path.write_text(''.join(lines), encoding='utf-8')
    sys.exit(0)
sys.exit(2)
""",
            )
            plan = runners.build_command_plan(
                "jellyfish", "T1", cdir, root / "work", k=21,
                binary_override=str(jf_stub), cohort_manifest=manifest,
            )
            tmp_dir = pathlib.Path(plan.temp_dirs[0])
            leftover_size = 3 * 1024 * 1024  # 3,145,728 bytes (3 MiB)
            tmp_dir.mkdir(parents=True, exist_ok=True)
            leftover_file = tmp_dir / "leftover_from_killed_run.bin"
            leftover_file.write_bytes(b"X" * leftover_size)
            nested_dir = tmp_dir / "nested_leftover"
            nested_dir.mkdir()
            (nested_dir / "chunk.tmp").write_bytes(b"Y" * 65536)

            rec = runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec["status"], "ok", rec)
            self.assertTrue(rec["parity"]["ok"])
            self.assertTrue(tmp_dir.is_dir() and not tmp_dir.is_symlink())
            self.assertFalse(leftover_file.exists())
            self.assertFalse(nested_dir.exists())
            self.assertLess(rec["disk"]["peak_temp_bytes"], 65536)

            # Under Ruling 138, a symlinked tmp/ is REFUSED before cleanup (not silently unlinked)
            # and leaves both the symlink and outside files untouched.
            outside_tmp = root / "outside_tmp_dir"
            outside_tmp.mkdir()
            outside_file = outside_tmp / "outside_keep.bin"
            outside_file.write_bytes(b"Z" * leftover_size)
            tmp_dir.rmdir()
            os.symlink(outside_tmp, tmp_dir)
            self.assertTrue(tmp_dir.is_symlink())

            with self.assertRaises(runners.CaseRefusedError) as cm_tmp:
                runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(str(cm_tmp.exception), f"refusing symlinked tmp directory: {tmp_dir}")
            self.assertTrue(tmp_dir.is_symlink())
            self.assertEqual(outside_file.stat().st_size, leftover_size)

            # Direct _remove_path_safely check (kills M26 on _remove_path_safely): unlinks a
            # linked out/ directory and dangling symlink without touching any outside target.
            outside_out = root / "outside_out_dir"
            outside_out.mkdir()
            outside_out_file = outside_out / "keep_out.txt"
            outside_out_file.write_bytes(b"KEEP_OUTSIDE_OUT\n")
            linked_out = root / "direct_linked_out"
            os.symlink(outside_out, linked_out)
            self.assertTrue(linked_out.is_symlink())
            runners._remove_path_safely(linked_out)
            self.assertFalse(linked_out.is_symlink() or linked_out.exists())
            self.assertEqual(outside_out_file.read_bytes(), b"KEEP_OUTSIDE_OUT\n")

            dangling_link = root / "direct_dangling_link"
            os.symlink(root / "no_such_target_dir", dangling_link)
            self.assertTrue(dangling_link.is_symlink())
            runners._remove_path_safely(dangling_link)
            self.assertFalse(dangling_link.is_symlink() or dangling_link.exists())

            runners._remove_path_safely(tmp_dir)
            self.assertFalse(tmp_dir.is_symlink() or tmp_dir.exists())
            self.assertEqual(outside_file.stat().st_size, leftover_size)

    def test_refuse_linked_work_case_out_tmp_dirs_and_allow_symlinked_out_dir(self):
        # Ruling 138 (linked work/, work/<case>/, out/, tmp/ + M26 + symlinked --out-dir allowed):
        # Refuse live links, dangling links, and plain files at work/, work/<case>/, out/, and tmp/
        # for both non-grm and grm cases with exact 1-line messages and zero outside mutations,
        # while still allowing a symlinked top-level output directory to run cleanly.
        def _snapshot_tree(base: pathlib.Path):
            snap = {}
            for dirpath, dirnames, filenames in os.walk(base, followlinks=False):
                cur = pathlib.Path(dirpath)
                rel_dir = cur.relative_to(base).as_posix()
                snap[rel_dir] = ("dir", None)
                for dname in sorted(dirnames):
                    dp = cur / dname
                    rel = dp.relative_to(base).as_posix()
                    if dp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(dp))
                for fname in sorted(filenames):
                    fp = cur / fname
                    rel = fp.relative_to(base).as_posix()
                    if fp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(fp))
                    else:
                        snap[rel] = ("file", fp.read_bytes())
            return snap

        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort21"
            manifest = self._make_cohort(
                cdir, seed=605, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            call_log = root / "never_called.log"
            never_stub = _write_exec_script(
                root / "bin" / "never_called",
                f"""import sys
if sys.argv[1:] == ['--version']:
    print('stub 1.0')
    sys.exit(0)
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.exit(99)
""",
            )
            jf_good = _write_exec_script(
                root / "bin" / "jellyfish_good",
                f"""import pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if args == ['--version']:
    print('jellyfish 2.3.1')
    sys.exit(0)
if args and args[0] == 'count':
    k = int(args[args.index('-m') + 1])
    out_path = pathlib.Path(args[args.index('-o') + 1])
    fasta_path = pathlib.Path(args[-1])
    space = parity.KmerSpace(k)
    res = parity.count_file(fasta_path, k=k, min_abundance=1)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f'{{space.decode(km)}}\\t{{cnt}}\\n' for km, cnt in sorted(res.counts.items())]
    out_path.write_text(''.join(lines), encoding='utf-8')
    sys.exit(0)
sys.exit(2)
""",
            )
            grm_good = _write_exec_script(
                root / "bin" / "grm_good",
                f"""import json, pathlib, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
k = int(args[args.index('--k') + 1])
space = parity.KmerSpace(k)
kdir = data_dir / 'species' / sp / 'ksets'
kdir.mkdir(parents=True, exist_ok=True)
gids = [ln.strip() for ln in (data_dir / 'species' / sp / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]
for gid in gids:
    res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
    parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
    (kdir / f'{{gid}}.json').write_text(
        json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}, allow_nan=False),
        encoding='utf-8',
    )
""",
            )

            # 1. Refuse live symlink, dangling symlink, and plain file at work/, work/<case>/,
            #    out/, and tmp/ for BOTH non-grm (jellyfish T1) and grm (T1).
            for tool, wl in (("jellyfish", "T1"), ("grm", "T1")):
                for target_kind in ("work", "case", "out", "tmp"):
                    for mode_kind in ("live_symlink", "dangling_symlink", "plain_file"):
                        with self.subTest(tool=tool, wl=wl, dir=target_kind, form=mode_kind):
                            out_root = root / f"out_{tool}_{target_kind}_{mode_kind}"
                            out_root.mkdir(parents=True, exist_ok=True)
                            run_dir = out_root / "work"
                            case_dir = run_dir / f"{wl}_{tool}_default"
                            if target_kind == "work":
                                bad_path = run_dir
                            elif target_kind == "case":
                                run_dir.mkdir(parents=True, exist_ok=True)
                                bad_path = case_dir
                            elif target_kind == "out":
                                case_dir.mkdir(parents=True, exist_ok=True)
                                bad_path = case_dir / "out"
                            else:
                                case_dir.mkdir(parents=True, exist_ok=True)
                                bad_path = case_dir / "tmp"

                            outside = root / f"outside_{tool}_{target_kind}_{mode_kind}"
                            if mode_kind == "live_symlink":
                                outside.mkdir(parents=True, exist_ok=True)
                                (outside / "sentinel.txt").write_bytes(b"OUTSIDE_SENTINEL_BYTES\n")
                                sub_out = outside / f"{wl}_{tool}_default" / "out"
                                sub_out.mkdir(parents=True, exist_ok=True)
                                (sub_out / "mer_counts.jf").write_bytes(b"KEEP_EXISTING_OUT\n")
                                os.symlink(outside, bad_path)
                                before = _snapshot_tree(outside)
                                want_msg = f"refusing symlinked {target_kind} directory: {bad_path}"
                            elif mode_kind == "dangling_symlink":
                                missing_target = root / f"missing_{tool}_{target_kind}_{mode_kind}"
                                os.symlink(missing_target, bad_path)
                                before = None
                                want_msg = f"refusing symlinked {target_kind} directory: {bad_path}"
                            else:
                                bad_path.write_bytes(b"PLAIN_FILE_BLOCKER\n")
                                before = None
                                want_msg = f"refusing non-directory {target_kind} path: {bad_path}"

                            plan = runners.build_command_plan(
                                tool, wl, cdir, run_dir, k=21,
                                binary_override=str(never_stub), cohort_manifest=manifest,
                            )
                            with self.assertRaises(runners.CaseRefusedError) as cm:
                                runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
                            self.assertEqual(str(cm.exception), want_msg)
                            self.assertFalse(call_log.exists())

                            if mode_kind == "live_symlink":
                                self.assertTrue(bad_path.is_symlink())
                                self.assertEqual(_snapshot_tree(outside), before)
                            elif mode_kind == "dangling_symlink":
                                self.assertTrue(bad_path.is_symlink())
                                self.assertFalse(bad_path.exists())
                            else:
                                self.assertEqual(bad_path.read_bytes(), b"PLAIN_FILE_BLOCKER\n")

            # 2. A symlinked top-level output directory pointing to a real directory STILL SUCCEEDS
            #    both via direct build_command_plan/execute_case and via cli.py run --out-dir.
            real_out_direct = root / "real_out_direct"
            real_out_direct.mkdir()
            link_out_direct = root / "link_out_direct"
            os.symlink(real_out_direct, link_out_direct)
            self.assertTrue(link_out_direct.is_symlink())

            plan_jf = runners.build_command_plan(
                "jellyfish", "T1", cdir, link_out_direct / "work", k=21,
                binary_override=str(jf_good), cohort_manifest=manifest,
            )
            rec_jf = runners.execute_case(plan_jf, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_jf["status"], "ok", rec_jf)
            self.assertTrue(rec_jf["parity"]["ok"])

            real_out_cli = root / "real_out_cli"
            real_out_cli.mkdir()
            link_out_cli = root / "link_out_cli"
            os.symlink(real_out_cli, link_out_cli)
            self.assertTrue(link_out_cli.is_symlink())

            proc = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(link_out_cli),
                    "--workloads", "T1", "--tools", "grm", "--k", "21",
                    "--grm-bin", str(grm_good), "--fail-missing",
                ],
                isolated=iso,
            )
            self.assertEqual(proc.returncode, 0, (proc.stdout, proc.stderr))
            self.assertTrue((real_out_cli / "bench.json").is_file())
            doc = runners.loads_strict_json((real_out_cli / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(len(doc["results"]), 1)
            self.assertEqual(doc["results"][0]["status"], "ok")
            self.assertTrue(doc["results"][0]["parity"]["ok"])

    def test_refuse_linked_dirs_on_grm_t4_k31_without_touching_outside_files(self):
        # Ruling 138 (M11, M03, M07, M09, M26): refuse live links, dangling links, and plain files
        # at every directory from work/ down to out/, tmp/, grm_data, fasta/, species/, and
        # species/<slug>/ on grm T4 (k = 31) BEFORE cleanup or staging touches outside entries.
        def _snapshot_tree(base: pathlib.Path):
            snap = {}
            for dirpath, dirnames, filenames in os.walk(base, followlinks=False):
                cur = pathlib.Path(dirpath)
                rel_dir = cur.relative_to(base).as_posix()
                snap[rel_dir] = ("dir", None)
                for dname in sorted(dirnames):
                    dp = cur / dname
                    rel = dp.relative_to(base).as_posix()
                    if dp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(dp))
                for fname in sorted(filenames):
                    fp = cur / fname
                    rel = fp.relative_to(base).as_posix()
                    if fp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(fp))
                    else:
                        snap[rel] = ("file", fp.read_bytes())
            return snap

        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort31_t4"
            manifest = self._make_cohort(
                cdir, seed=606, n_genomes=2, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            call_log = root / "grm_t4_calls.log"
            grm_stub = _write_exec_script(
                root / "bin" / "grm_t4_never",
                f"""import sys
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.exit(99)
""",
            )
            slug = "synthetic_sp"
            t4_targets = (
                ("work", "work"),
                ("case", "case"),
                ("out", "out"),
                ("tmp", "tmp"),
                ("grm_data", "grm grm_data"),
                ("fasta", "grm fasta"),
                ("species", "grm species"),
                ("species_slug", f"grm species/{slug}"),
            )

            for kind, label in t4_targets:
                for form in ("live_symlink", "dangling_symlink", "plain_file"):
                    with self.subTest(t4_dir=kind, form=form):
                        out_root = root / f"t4_{kind}_{form}"
                        out_root.mkdir(parents=True, exist_ok=True)
                        run_dir = out_root / "work"
                        case_dir = run_dir / "T4_grm_default"
                        grm_data = case_dir / "grm_data"

                        if kind == "work":
                            bad_path = run_dir
                        elif kind == "case":
                            run_dir.mkdir(parents=True, exist_ok=True)
                            bad_path = case_dir
                        elif kind == "out":
                            case_dir.mkdir(parents=True, exist_ok=True)
                            bad_path = case_dir / "out"
                        elif kind == "tmp":
                            case_dir.mkdir(parents=True, exist_ok=True)
                            bad_path = case_dir / "tmp"
                        elif kind == "grm_data":
                            case_dir.mkdir(parents=True, exist_ok=True)
                            bad_path = grm_data
                        elif kind == "fasta":
                            grm_data.mkdir(parents=True, exist_ok=True)
                            bad_path = grm_data / "fasta"
                        elif kind == "species":
                            grm_data.mkdir(parents=True, exist_ok=True)
                            bad_path = grm_data / "species"
                        else:
                            (grm_data / "species").mkdir(parents=True, exist_ok=True)
                            bad_path = grm_data / "species" / slug

                        outside = root / f"t4_outside_{kind}_{form}"
                        if form == "live_symlink":
                            outside.mkdir(parents=True, exist_ok=True)
                            # Populate sentinels matching every cleanup path T4 touches (out/unitigs,
                            # tmp, ksets, matrix, matrix-partials, counted.json, genomes.txt, fasta).
                            (outside / "sentinel.txt").write_bytes(b"T4_OUTSIDE_SENTINEL\n")
                            (outside / "unitigs").mkdir()
                            (outside / "unitigs" / "build.json").write_bytes(b'{"sentinel": true}\n')
                            (outside / "ksets").mkdir()
                            (outside / "ksets" / "sentinel.kset").write_bytes(b"T4_KSET_SENTINEL\n")
                            (outside / "matrix").mkdir()
                            (outside / "matrix" / "sentinel.bin").write_bytes(b"T4_MATRIX_SENTINEL\n")
                            (outside / "matrix-partials").mkdir()
                            (outside / "matrix-partials" / "sentinel.bin").write_bytes(b"T4_PARTIALS_SENTINEL\n")
                            (outside / "counted.json").write_bytes(b'{"k": 31}\n')
                            (outside / "genomes.txt").write_bytes(b"outside_g0\n")
                            (outside / "syn_g0000.fna.gz").write_bytes(b"OUTSIDE_FASTA\n")
                            sp_nested = outside / slug
                            (sp_nested / "ksets").mkdir(parents=True)
                            (sp_nested / "matrix").mkdir(parents=True)
                            (sp_nested / "ksets" / "nested.kset").write_bytes(b"T4_NESTED_KSET\n")
                            (sp_nested / "matrix" / "nested.bin").write_bytes(b"T4_NESTED_MATRIX\n")
                            root_nested = outside / "species" / slug
                            (root_nested / "ksets").mkdir(parents=True)
                            (root_nested / "matrix").mkdir(parents=True)
                            (root_nested / "ksets" / "root.kset").write_bytes(b"T4_ROOT_KSET\n")
                            (root_nested / "matrix" / "root.bin").write_bytes(b"T4_ROOT_MATRIX\n")
                            os.symlink(outside, bad_path)
                            before = _snapshot_tree(outside)
                            want_msg = f"refusing symlinked {label} directory: {bad_path}"
                        elif form == "dangling_symlink":
                            missing = root / f"t4_missing_{kind}_{form}"
                            os.symlink(missing, bad_path)
                            before = None
                            want_msg = f"refusing symlinked {label} directory: {bad_path}"
                        else:
                            bad_path.write_bytes(b"T4_PLAIN_FILE_BLOCKER\n")
                            before = None
                            want_msg = f"refusing non-directory {label} path: {bad_path}"

                        plan = runners.build_command_plan(
                            "grm", "T4", cdir, run_dir, k=31, min_support=2,
                            species_slug=slug, binary_override=str(grm_stub), cohort_manifest=manifest,
                        )
                        self.assertTrue(plan.executable)
                        with self.assertRaises(runners.CaseRefusedError) as cm:
                            runners.execute_case(plan, manifest, cdir, mode="real", skip_missing=False)
                        self.assertEqual(str(cm.exception), want_msg)
                        self.assertFalse(call_log.exists())

                        if form == "live_symlink":
                            self.assertTrue(bad_path.is_symlink())
                            self.assertEqual(_snapshot_tree(outside), before)
                        elif form == "dangling_symlink":
                            self.assertTrue(bad_path.is_symlink())
                            self.assertFalse(bad_path.exists())
                        else:
                            self.assertEqual(bad_path.read_bytes(), b"T4_PLAIN_FILE_BLOCKER\n")

    def test_cli_run_records_refused_case_and_cleanup_oserror_in_bench_json(self):
        # Ruling 138 (cli.py:_cmd_run): catch directory refusal and cleanup OSError per case,
        # record the case as status='refused' with its sanitized 1-line message, continue running
        # sibling cases, write bench.json + summary.tsv cleanly with zero traceback, and exit 1.
        def _snapshot_tree(base: pathlib.Path):
            snap = {}
            for dirpath, dirnames, filenames in os.walk(base, followlinks=False):
                cur = pathlib.Path(dirpath)
                rel_dir = cur.relative_to(base).as_posix()
                snap[rel_dir] = ("dir", None)
                for dname in sorted(dirnames):
                    dp = cur / dname
                    rel = dp.relative_to(base).as_posix()
                    if dp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(dp))
                for fname in sorted(filenames):
                    fp = cur / fname
                    rel = fp.relative_to(base).as_posix()
                    if fp.is_symlink():
                        snap[rel] = ("symlink", os.readlink(fp))
                    else:
                        snap[rel] = ("file", fp.read_bytes())
            return snap

        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort31_cli"
            manifest = self._make_cohort(
                cdir, seed=607, n_genomes=3, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            grm_stub = _write_exec_script(
                root / "bin" / "grm_cli_t1_t3",
                f"""import json, pathlib, struct, sys
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
sp_dir = data_dir / 'species' / sp
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]
if 'count' in args:
    k = int(args[args.index('--k') + 1])
    space = parity.KmerSpace(k)
    kdir = sp_dir / 'ksets'
    kdir.mkdir(parents=True, exist_ok=True)
    for gid in gids:
        res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
        parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
        (kdir / f'{{gid}}.json').write_text(
            json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}, allow_nan=False),
            encoding='utf-8',
        )
    sys.exit(0)
if 'matrix' in args:
    ms = int(args[args.index('--min-support') + 1])
    kdir = sp_dir / 'ksets'
    space = parity.KmerSpace(31)
    sets = []
    for gid in gids:
        ks = parity.read_kset(kdir / f'{{gid}}.kset')
        sets.append({{space.unmix(v) for v in ks.values}})
    ref_mat = parity.build_reference_matrix(sets, k=31, min_support=ms)
    mdir = sp_dir / 'matrix'
    mdir.mkdir(parents=True, exist_ok=True)
    words = (len(gids) + 63) // 64
    p2i = {{m: i for i, m in enumerate(ref_mat.pattern_masks)}}
    by_p = [[] for _ in ref_mat.pattern_masks]
    for km, m in ref_mat.kmer_to_mask.items():
        by_p[p2i[m]].append(space.mix(km))
    for lst in by_p:
        lst.sort()
    pb, sb, ob, kb = bytearray(), bytearray(), bytearray(), bytearray()
    off = 0
    for pid, m in enumerate(ref_mat.pattern_masks):
        for wi in range(words):
            pb.extend(struct.pack('<Q', (m >> (64 * wi)) & parity.MASK64))
        sb.extend(struct.pack('<I', m.bit_count()))
        ob.extend(struct.pack('<Q', off))
        for mv in by_p[pid]:
            kb.extend(struct.pack('<Q', mv))
        off += len(by_p[pid])
    ob.extend(struct.pack('<Q', off))
    (mdir / 'patterns.bin').write_bytes(pb)
    (mdir / 'support.bin').write_bytes(sb)
    (mdir / 'kmer_offsets.bin').write_bytes(ob)
    (mdir / 'kmers.bin').write_bytes(kb)
    (mdir / 'matrix.json').write_text(json.dumps({{
        'k': 31, 'genomes': list(gids), 'min_support': ms,
        'n_patterns': ref_mat.n_patterns, 'kmers_distinct': ref_mat.kmers_distinct,
        'kmers_kept': ref_mat.kmers_kept, 'kmers_rare': ref_mat.kmers_rare,
        'kmers_core': ref_mat.kmers_core, 'kset_digests': [],
    }}, allow_nan=False), encoding='utf-8')
    sys.exit(0)
sys.exit(2)
""",
            )

            # Case A1: linked case directory on T3 while T1 succeeds cleanly -> exits 1, no
            # traceback, outside untouched, bench.json holds both T1 ('ok') and T3 ('refused').
            out_a1 = root / "cli_out_a1"
            (out_a1 / "work").mkdir(parents=True)
            outside_case = root / "outside_cli_case"
            outside_case.mkdir()
            (outside_case / "keep.txt").write_bytes(b"KEEP_OUTSIDE_CASE\n")
            os.symlink(outside_case, out_a1 / "work" / "T3_grm_default")
            snap_case = _snapshot_tree(outside_case)

            proc_a1 = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_a1),
                    "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                    "--grm-bin", str(grm_stub), "--fail-missing",
                ],
                isolated=iso,
            )
            self.assertEqual(proc_a1.returncode, 1, (proc_a1.stdout, proc_a1.stderr))
            self.assertNotIn("Traceback", proc_a1.stderr)
            self.assertNotIn("Traceback", proc_a1.stdout)
            self.assertEqual(_snapshot_tree(outside_case), snap_case)
            self.assertTrue((out_a1 / "bench.json").is_file())
            self.assertTrue((out_a1 / "summary.tsv").is_file())

            doc_a1 = runners.loads_strict_json((out_a1 / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc_a1, forbidden_ids=cohort_ids), [])
            by_wl_a1 = {r["workload"]: r for r in doc_a1["results"]}
            self.assertEqual(set(by_wl_a1.keys()), {"T1", "T3"})
            self.assertEqual(by_wl_a1["T1"]["status"], "ok")
            self.assertTrue(by_wl_a1["T1"]["parity"]["ok"])

            want_a1_msg = "refusing symlinked case directory: <work>/T3_grm_default"
            rec_t3 = by_wl_a1["T3"]
            self.assertEqual(rec_t3["status"], "refused")
            self.assertEqual(rec_t3["notes"], want_a1_msg)
            self.assertEqual(rec_t3["stderr_tail"], want_a1_msg)
            self.assertNotIn("\n", rec_t3["notes"])
            self.assertEqual(
                rec_t3["parity"],
                {
                    "kind": "refused",
                    "check_type": "real",
                    "self_check": False,
                    "ok": False,
                    "checked": False,
                    "reason": want_a1_msg,
                },
            )
            self.assertIn(want_a1_msg, proc_a1.stderr)
            md_a1 = runners.render_summary_markdown(doc_a1["results"])
            self.assertNotIn("refused", md_a1)
            self.assertIn("1 failed", md_a1)

            # Case A2: linked work/ directory and linked grm_data/fasta/ via cli.py run.
            out_a2 = root / "cli_out_a2_work"
            out_a2.mkdir()
            outside_work = root / "outside_cli_work"
            outside_work.mkdir()
            (outside_work / "keep_work.txt").write_bytes(b"KEEP_OUTSIDE_WORK\n")
            os.symlink(outside_work, out_a2 / "work")
            snap_work = _snapshot_tree(outside_work)

            proc_a2 = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_a2),
                    "--workloads", "T1", "--tools", "grm", "--k", "31",
                    "--grm-bin", str(grm_stub), "--fail-missing",
                ],
                isolated=iso,
            )
            self.assertEqual(proc_a2.returncode, 1, (proc_a2.stdout, proc_a2.stderr))
            self.assertNotIn("Traceback", proc_a2.stderr)
            self.assertNotIn("Traceback", proc_a2.stdout)
            self.assertEqual(_snapshot_tree(outside_work), snap_work)
            doc_a2 = runners.loads_strict_json((out_a2 / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc_a2, forbidden_ids=cohort_ids), [])
            self.assertEqual(doc_a2["results"][0]["status"], "refused")
            self.assertEqual(
                doc_a2["results"][0]["notes"],
                "refusing symlinked work directory: <work>",
            )

            out_a3 = root / "cli_out_a3_fasta"
            grm_data_a3 = out_a3 / "work" / "T1_grm_default" / "grm_data"
            grm_data_a3.mkdir(parents=True)
            outside_fasta = root / "outside_cli_fasta"
            outside_fasta.mkdir()
            (outside_fasta / "stale.fna.gz").write_bytes(b"KEEP_OUTSIDE_FASTA\n")
            os.symlink(outside_fasta, grm_data_a3 / "fasta")
            snap_fasta = _snapshot_tree(outside_fasta)

            proc_a3 = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_a3),
                    "--workloads", "T1", "--tools", "grm", "--k", "31",
                    "--grm-bin", str(grm_stub), "--fail-missing",
                ],
                isolated=iso,
            )
            self.assertEqual(proc_a3.returncode, 1, (proc_a3.stdout, proc_a3.stderr))
            self.assertNotIn("Traceback", proc_a3.stderr)
            self.assertNotIn("Traceback", proc_a3.stdout)
            self.assertEqual(_snapshot_tree(outside_fasta), snap_fasta)
            doc_a3 = runners.loads_strict_json((out_a3 / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc_a3, forbidden_ids=cohort_ids), [])
            self.assertEqual(doc_a3["results"][0]["status"], "refused")
            self.assertEqual(
                doc_a3["results"][0]["notes"],
                "refusing symlinked grm fasta directory: <work>/T1_grm_default/grm_data/fasta",
            )

            # Case B: cleanup OSError from a read-only subdirectory inside tmp/ on T1 while T3
            # still runs and succeeds -> exits 1, zero traceback, bench.json records T1 as
            # 'refused' with its sanitized 1-line cleanup error and T3 as 'ok'.
            if not _chmod_0500_is_enforced(root):
                print(
                    "skip: Case B read-only tmp/ check requires chmod 0o500 enforcement",
                    file=sys.stderr,
                    flush=True,
                )
            else:
                out_b = root / "cli_out_b_ro_tmp"
                ro_sub = out_b / "work" / "T1_grm_default" / "tmp" / "ro_sub"
                ro_sub.mkdir(parents=True)
                locked_file = ro_sub / "locked.tmp"
                locked_file.write_bytes(b"LOCKED_TMP_FILE\n")
                os.chmod(ro_sub, 0o500)
                try:
                    proc_b = common.run_guarded_cli_subprocess(
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(out_b),
                            "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                            "--grm-bin", str(grm_stub), "--fail-missing",
                        ],
                        isolated=iso,
                    )
                finally:
                    if ro_sub.exists():
                        os.chmod(ro_sub, 0o700)

                self.assertEqual(proc_b.returncode, 1, (proc_b.stdout, proc_b.stderr))
                self.assertNotIn("Traceback", proc_b.stderr)
                self.assertNotIn("Traceback", proc_b.stdout)
                self.assertTrue((out_b / "bench.json").is_file())
                self.assertTrue((out_b / "summary.tsv").is_file())

                doc_b = runners.loads_strict_json((out_b / "bench.json").read_text(encoding="utf-8"))
                self.assertEqual(runners.scan_json_for_leaks(doc_b, forbidden_ids=cohort_ids), [])
                by_wl_b = {r["workload"]: r for r in doc_b["results"]}
                self.assertEqual(set(by_wl_b.keys()), {"T1", "T3"})
                self.assertEqual(by_wl_b["T3"]["status"], "ok")
                self.assertTrue(by_wl_b["T3"]["parity"]["ok"])

                rec_b_t1 = by_wl_b["T1"]
                self.assertEqual(rec_b_t1["status"], "refused")
                self.assertNotIn("\n", rec_b_t1["notes"])
                self.assertTrue(
                    rec_b_t1["notes"].startswith("cleanup failed for T1/grm/default: "),
                    rec_b_t1["notes"],
                )
                self.assertEqual(rec_b_t1["stderr_tail"], rec_b_t1["notes"])
                self.assertEqual(
                    rec_b_t1["parity"],
                    {
                        "kind": "refused",
                        "check_type": "real",
                        "self_check": False,
                        "ok": False,
                        "checked": False,
                        "reason": rec_b_t1["notes"],
                    },
                )
                self.assertIn("cleanup failed for T1/grm/default:", proc_b.stderr)

    def test_stage_grm_data_replaces_symlinked_genomes_txt_without_touching_outside_file(self):
        # Ruling 131 N22: staging over a symlinked species/<slug>/genomes.txt pointing to an
        # outside file holding an old list replaces the link with a regular file and leaves the
        # outside file's bytes unchanged.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort21"
            manifest = self._make_cohort(
                cdir, seed=603, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            want_txt = "\n".join(str(g["genome"]) for g in manifest["genomes"]) + "\n"
            old_bytes = b"old_cohort_g0000\nold_cohort_g0001\n"
            self.assertNotEqual(old_bytes.decode("utf-8"), want_txt)

            grm_data = root / "grm_data"
            sp_dir = grm_data / "species" / "sp"
            sp_dir.mkdir(parents=True)
            outside_old = root / "outside_old_genomes.txt"
            outside_old.write_bytes(old_bytes)
            genomes_txt = sp_dir / "genomes.txt"
            os.symlink(outside_old, genomes_txt)
            self.assertTrue(genomes_txt.is_symlink())

            runners.stage_grm_data_dir(cdir, manifest, grm_data, "sp")
            self.assertFalse(genomes_txt.is_symlink())
            self.assertTrue(genomes_txt.is_file())
            self.assertEqual(genomes_txt.read_text(encoding="utf-8"), want_txt)
            self.assertEqual(outside_old.read_bytes(), old_bytes)

            # Also replace a symlinked genomes.txt even when the outside file already holds the matching list.
            outside_same = root / "outside_same_genomes.txt"
            outside_same.write_text(want_txt, encoding="utf-8")
            genomes_txt.unlink()
            os.symlink(outside_same, genomes_txt)
            self.assertTrue(genomes_txt.is_symlink())

            runners.stage_grm_data_dir(cdir, manifest, grm_data, "sp")
            self.assertFalse(genomes_txt.is_symlink())
            self.assertTrue(genomes_txt.is_file())
            self.assertEqual(genomes_txt.read_text(encoding="utf-8"), want_txt)
            self.assertEqual(outside_same.read_text(encoding="utf-8"), want_txt)

    def test_cli_threads_and_k_boundary_acceptance_and_k33_refusal(self):
        # Ruling 131 N02..N05: accept --threads 1, --k 5, and --k 32 cleanly across all four
        # subcommands (plan, run --mock, generate, verify-parity) and refuse --k 33 cleanly
        # without a Python traceback across all four subcommands.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            last_cohort_dir = None
            last_ref_fa = None
            last_kset = None

            for k_val in (5, 32):
                gen_dir = root / f"gen_k{k_val}"
                with self.subTest(subcmd="generate", k=k_val):
                    proc = common.run_guarded_cli_subprocess(
                        [
                            "generate", "--out", str(gen_dir),
                            "--seed", "604", "--n-genomes", "2", "--k", str(k_val),
                            "--core-len", "120", "--n-core-contigs", "1",
                            "--n-accessory-genes", "1", "--accessory-len", "64",
                            "--n-plasmids", "0", "--no-reads",
                            "--no-truth-tables", "--no-unitig-truth",
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(proc.returncode, 0, (k_val, proc.stdout, proc.stderr))
                    manifest = runners.loads_strict_json((gen_dir / "manifest.json").read_text(encoding="utf-8"))
                    self.assertEqual(manifest["spec"]["k"], k_val)

                ref_fa = gen_dir / "assemblies" / "syn_g0000.fna"
                space = parity.KmerSpace(k_val)
                counted = parity.count_file(ref_fa, k=k_val, min_abundance=1)
                kset_path = root / f"cand_k{k_val}.kset"
                parity.write_kset(kset_path, "syn_g0000", space, counted.mixed_sorted)
                last_cohort_dir = gen_dir
                last_ref_fa = ref_fa
                last_kset = kset_path

                with self.subTest(subcmd="verify-parity", k=k_val):
                    vp_json = root / f"vp_k{k_val}.json"
                    proc = common.run_guarded_cli_subprocess(
                        [
                            "verify-parity", "--mode", "set", "--k", str(k_val),
                            "--reference", str(ref_fa),
                            "--candidate-kset", str(kset_path),
                            "--json-out", str(vp_json),
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(proc.returncode, 0, (k_val, proc.stdout, proc.stderr))
                    vp_doc = runners.loads_strict_json(vp_json.read_text(encoding="utf-8"))
                    self.assertTrue(vp_doc["ok"])
                    self.assertEqual(vp_doc["report"]["k"], k_val)

                with self.subTest(subcmd="plan", k=k_val, threads=1):
                    plan_json = root / f"plan_k{k_val}_t1.json"
                    proc = common.run_guarded_cli_subprocess(
                        [
                            "plan", "--cohort-dir", str(gen_dir),
                            "--out-dir", str(root / f"plan_out_k{k_val}"),
                            "--workloads", "T1", "--tools", "grm",
                            "--k", str(k_val), "--threads", "1",
                            "--json-out", str(plan_json),
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(proc.returncode, 0, (k_val, proc.stdout, proc.stderr))
                    plan_doc = runners.loads_strict_json(plan_json.read_text(encoding="utf-8"))
                    self.assertEqual(len(plan_doc["cases"]), 1)
                    self.assertEqual(plan_doc["cases"][0]["k"], k_val)
                    self.assertEqual(plan_doc["cases"][0]["threads"], 1)

                with self.subTest(subcmd="run_mock", k=k_val, threads=1):
                    run_out = root / f"run_mock_k{k_val}_t1"
                    proc = common.run_guarded_cli_subprocess(
                        [
                            "run", "--cohort-dir", str(gen_dir),
                            "--out-dir", str(run_out),
                            "--workloads", "T1", "--tools", "grm",
                            "--k", str(k_val), "--threads", "1", "--mock",
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(proc.returncode, 0, (k_val, proc.stdout, proc.stderr))
                    bench_doc = runners.loads_strict_json((run_out / "bench.json").read_text(encoding="utf-8"))
                    self.assertEqual(len(bench_doc["results"]), 1)
                    self.assertEqual(bench_doc["results"][0]["k"], k_val)
                    self.assertEqual(bench_doc["results"][0]["threads"], 1)
                    self.assertEqual(bench_doc["results"][0]["status"], "ok")

            self.assertIsNotNone(last_cohort_dir)
            self.assertIsNotNone(last_ref_fa)
            self.assertIsNotNone(last_kset)
            k33_cases = (
                (
                    "plan",
                    [
                        "plan", "--cohort-dir", str(last_cohort_dir),
                        "--out-dir", str(root / "plan_k33"),
                        "--workloads", "T1", "--tools", "grm",
                        "--k", "33", "--threads", "1",
                    ],
                ),
                (
                    "run_mock",
                    [
                        "run", "--cohort-dir", str(last_cohort_dir),
                        "--out-dir", str(root / "run_mock_k33"),
                        "--workloads", "T1", "--tools", "grm",
                        "--k", "33", "--threads", "1", "--mock",
                    ],
                ),
                (
                    "generate",
                    [
                        "generate", "--out", str(root / "gen_k33"),
                        "--k", "33", "--no-reads",
                    ],
                ),
                (
                    "verify-parity",
                    [
                        "verify-parity", "--mode", "set", "--k", "33",
                        "--reference", str(last_ref_fa),
                        "--candidate-kset", str(last_kset),
                    ],
                ),
            )
            for label, argv in k33_cases:
                with self.subTest(subcmd=label, k=33):
                    proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                    self.assertNotEqual(proc.returncode, 0, (label, proc.stdout, proc.stderr))
                    self.assertNotIn("Traceback", proc.stderr)
                    self.assertNotIn("Traceback", proc.stdout)
                    self.assertIn("5..=32", proc.stderr)

    def _install_r147_grm_stub(self, path: pathlib.Path) -> pathlib.Path:
        return _write_exec_script(
            path,
            f"""import json, pathlib, struct, sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
data_dir = pathlib.Path(args[args.index('--data') + 1])
sp = args[args.index('--species') + 1]
sp_dir = data_dir / 'species' / sp
gids = [ln.strip() for ln in (sp_dir / 'genomes.txt').read_text(encoding='utf-8').splitlines() if ln.strip()]

def _write_mat(mdir, ref_mat, names):
    mdir.mkdir(parents=True, exist_ok=True)
    sp_k = parity.KmerSpace(ref_mat.k)
    words = (len(names) + 63) // 64
    p2i = {{m: i for i, m in enumerate(ref_mat.pattern_masks)}}
    by_p = [[] for _ in ref_mat.pattern_masks]
    for km, m in ref_mat.kmer_to_mask.items():
        by_p[p2i[m]].append(sp_k.mix(km))
    for lst in by_p:
        lst.sort()
    pb, sb, ob, kb = bytearray(), bytearray(), bytearray(), bytearray()
    off = 0
    for pid, m in enumerate(ref_mat.pattern_masks):
        for wi in range(words):
            pb.extend(struct.pack('<Q', (m >> (64 * wi)) & parity.MASK64))
        sb.extend(struct.pack('<I', m.bit_count()))
        ob.extend(struct.pack('<Q', off))
        for mv in by_p[pid]:
            kb.extend(struct.pack('<Q', mv))
        off += len(by_p[pid])
    ob.extend(struct.pack('<Q', off))
    (mdir / 'patterns.bin').write_bytes(pb)
    (mdir / 'support.bin').write_bytes(sb)
    (mdir / 'kmer_offsets.bin').write_bytes(ob)
    (mdir / 'kmers.bin').write_bytes(kb)
    (mdir / 'matrix.json').write_text(json.dumps({{
        'k': ref_mat.k, 'genomes': list(names), 'min_support': ref_mat.min_support,
        'n_patterns': ref_mat.n_patterns, 'kmers_distinct': ref_mat.kmers_distinct,
        'kmers_kept': ref_mat.kmers_kept, 'kmers_rare': ref_mat.kmers_rare,
        'kmers_core': ref_mat.kmers_core, 'kset_digests': [],
    }}, allow_nan=False), encoding='utf-8')

if 'count' in args:
    k = int(args[args.index('--k') + 1])
    space = parity.KmerSpace(k)
    kdir = sp_dir / 'ksets'
    kdir.mkdir(parents=True, exist_ok=True)
    for gid in gids:
        res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=k, min_abundance=1)
        parity.write_kset(kdir / f'{{gid}}.kset', gid, space, res.mixed_sorted)
        (kdir / f'{{gid}}.json').write_text(
            json.dumps({{'genome_id': gid, 'n_kmers': res.distinct_kept, 'kset_digest': res.fnv1a64_digest}}, allow_nan=False),
            encoding='utf-8',
        )
    sys.exit(0)
if 'matrix' in args:
    ms = int(args[args.index('--min-support') + 1])
    space = parity.KmerSpace(31)
    sets = []
    if '--disk-sparse' in args:
        for gid in gids:
            res = parity.count_file(data_dir / 'fasta' / f'{{gid}}.fna.gz', k=31, min_abundance=1)
            sets.append(set(res.counts))
    else:
        kdir = sp_dir / 'ksets'
        for gid in gids:
            ks = parity.read_kset(kdir / f'{{gid}}.kset')
            sets.append({{space.unmix(v) for v in ks.values}})
    ref_mat = parity.build_reference_matrix(sets, k=31, min_support=ms)
    _write_mat(sp_dir / 'matrix', ref_mat, gids)
    sys.exit(0)
if 'exp-input-build' in args and 'unitigs' in args:
    out_dir = pathlib.Path(args[args.index('--out') + 1])
    out_dir.mkdir(parents=True, exist_ok=True)
    kdir = sp_dir / 'ksets'
    space = parity.KmerSpace(31)
    sets = []
    for gid in gids:
        ks = parity.read_kset(kdir / f'{{gid}}.kset')
        sets.append({{space.unmix(v) for v in ks.values}})
    union_k = set().union(*sets) if sets else set()
    ordered_u = sorted(parity.compact_unitigs(union_k, k=31), key=lambda u: min(space.mix(km) for km in u))
    kmer_to_uid = {{}}
    u_sizes = []
    for uid, u in enumerate(ordered_u):
        u_sizes.append(len(u))
        for km in u:
            kmer_to_uid[km] = uid
    held_sets = []
    tsv_lines = ['genome\\tunitigs_held\\tunitigs_in_part\\tkmers_without_unitig']
    total_held = 0
    total_part = 0
    for gid, gs in zip(gids, sets):
        counts = {{}}
        for km in gs:
            uid = kmer_to_uid[km]
            counts[uid] = counts.get(uid, 0) + 1
        held = {{uid for uid, c in counts.items() if c == u_sizes[uid]}}
        in_part = sum(1 for uid, c in counts.items() if c != u_sizes[uid])
        held_sets.append(held)
        total_held += len(held)
        total_part += in_part
        tsv_lines.append(f'{{gid}}\\t{{len(held)}}\\t{{in_part}}\\t0')
    u_mat = parity.build_reference_matrix(held_sets, k=16, min_support=2)
    _write_mat(out_dir / 'matrix', u_mat, gids)
    (out_dir / 'genomes.tsv').write_text('\\n'.join(tsv_lines) + '\\n', encoding='utf-8')
    (out_dir / 'build.json').write_text(json.dumps({{
        'kind': 'unitigs', 'graph_kmers': len(union_k), 'unitigs': len(ordered_u),
        'pairs_held': total_held, 'pairs_in_part': total_part, 'kmers_without_unitig': 0,
    }}, allow_nan=False), encoding='utf-8')
    sys.exit(0)
sys.exit(2)
""",
        )

    def _install_r147_all_tool_stubs(self, bin_dir: pathlib.Path) -> pathlib.Path:
        grm_stub = self._install_r147_grm_stub(bin_dir / "grm")
        _write_exec_script(
            bin_dir / "FastK",
            f"""import pathlib, sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if args == ['-h']:
    print('FastK 1.1')
    sys.exit(0)
k = int([a[2:] for a in args if a.startswith('-k')][0])
min_ab = int([a[2:] for a in args if a.startswith('-t')][0])
prefix = pathlib.Path([a[2:] for a in args if a.startswith('-N')][0])
inputs = [pathlib.Path(a) for a in args if not a.startswith('-')]
space = parity.KmerSpace(k)
res = parity.count_files(inputs, k=k, min_abundance=min_ab)
prefix.parent.mkdir(parents=True, exist_ok=True)
pathlib.Path(f'{{prefix}}.ktab').write_bytes(b'\\x00FASTK\\x00' * 8)
lines = [f'{{space.decode(km)}}\\t{{min(cnt, 255)}}\\n' for km, cnt in sorted(res.counts.items())]
(prefix.parent / 'dump.tsv').write_text(''.join(lines), encoding='utf-8')
""",
        )
        _write_exec_script(
            bin_dir / "kmc",
            f"""import pathlib, sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if not args:
    print('KMC 3.2.4')
    sys.exit(0)
k = int([a[2:] for a in args if a.startswith('-k')][0])
min_ab = int([a[3:] for a in args if a.startswith('-ci')][0])
inp = args[-3]
prefix = pathlib.Path(args[-2])
if inp.startswith('@'):
    inputs = [pathlib.Path(ln.strip()) for ln in pathlib.Path(inp[1:]).read_text(encoding='utf-8').splitlines() if ln.strip()]
else:
    inputs = [pathlib.Path(inp)]
space = parity.KmerSpace(k)
res = parity.count_files(inputs, k=k, min_abundance=min_ab)
prefix.parent.mkdir(parents=True, exist_ok=True)
pathlib.Path(f'{{prefix}}.kmc_pre').write_bytes(b'\\x00KMCPRE\\x00' * 8)
pathlib.Path(f'{{prefix}}.kmc_suf').write_bytes(b'\\x00KMCSUF\\x00' * 8)
lines = [f'{{space.decode(km)}}\\t{{min(cnt, 65535)}}\\n' for km, cnt in sorted(res.counts.items())]
(prefix.parent / 'dump.tsv').write_text(''.join(lines), encoding='utf-8')
""",
        )
        _write_exec_script(
            bin_dir / "jellyfish",
            f"""import pathlib, sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if args == ['--version']:
    print('jellyfish 2.3.1')
    sys.exit(0)
if args and args[0] == 'count':
    k = int(args[args.index('-m') + 1])
    out_idx = args.index('-o')
    out_path = pathlib.Path(args[out_idx + 1])
    inputs = [pathlib.Path(a) for a in args[out_idx + 2 :]]
    space = parity.KmerSpace(k)
    res = parity.count_files(inputs, k=k, min_abundance=1)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f'{{space.decode(km)}}\\t{{cnt}}\\n' for km, cnt in sorted(res.counts.items())]
    out_path.write_text(''.join(lines), encoding='utf-8')
    sys.exit(0)
sys.exit(2)
""",
        )
        _write_exec_script(
            bin_dir / "ntcard",
            """import pathlib, sys
args = sys.argv[1:]
if args == ['--version']:
    print('ntCard 1.2.2')
    sys.exit(0)
k = int([a[2:] for a in args if a.startswith('-k')][0])
prefix = pathlib.Path(args[args.index('-p') + 1])
prefix.parent.mkdir(parents=True, exist_ok=True)
pathlib.Path(f'{prefix}_k{k}.hist').write_text('F0\\t100\\nf1\\t10\\n', encoding='utf-8')
""",
        )
        _write_exec_script(
            bin_dir / "kmtricks",
            """import pathlib, sys
args = sys.argv[1:]
if args == ['--version']:
    print('kmtricks 1.3.0')
    sys.exit(0)
rdir = pathlib.Path(args[args.index('--run-dir') + 1])
rdir.mkdir(parents=True, exist_ok=True)
(rdir / 'matrix.bin').write_bytes(b'\\x00KMTRICKS\\x00' * 4)
""",
        )
        _write_exec_script(
            bin_dir / "ggcat",
            f"""import pathlib, sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if args == ['--version']:
    print('ggcat 1.1.0')
    sys.exit(0)
fof = pathlib.Path(args[args.index('-l') + 1])
out_fa = pathlib.Path(args[args.index('-o') + 1])
out_fa.parent.mkdir(parents=True, exist_ok=True)
if '-c' in args:
    out_fa.write_text('>c0\\n' + ('ACGT' * 16) + '\\n', encoding='ascii')
    sys.exit(0)
seen = set()
rows = []
idx = 0
for ln in fof.read_text(encoding='utf-8').splitlines():
    if not ln.strip():
        continue
    for _name, seq in parity.iter_sequence_records(pathlib.Path(ln.strip())):
        s = seq.decode('ascii').upper()
        if s not in seen:
            seen.add(s)
            rows.append(f'>u{{idx}}\\n{{s}}\\n')
            idx += 1
out_fa.write_text(''.join(rows), encoding='ascii')
""",
        )
        _write_exec_script(
            bin_dir / "cuttlefish",
            f"""import pathlib, sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if args == ['--version']:
    print('cuttlefish 2.2.0')
    sys.exit(0)
fof = pathlib.Path(args[args.index('-l') + 1])
prefix = args[args.index('-o') + 1]
out_fa = pathlib.Path(prefix + '.fa')
out_fa.parent.mkdir(parents=True, exist_ok=True)
seen = set()
rows = []
idx = 0
for ln in fof.read_text(encoding='utf-8').splitlines():
    if not ln.strip():
        continue
    for _name, seq in parity.iter_sequence_records(pathlib.Path(ln.strip())):
        s = seq.decode('ascii').upper()
        if s not in seen:
            seen.add(s)
            rows.append(f'>u{{idx}}\\n{{s}}\\n')
            idx += 1
out_fa.write_text(''.join(rows), encoding='ascii')
""",
        )
        _write_exec_script(
            bin_dir / "bcalm",
            f"""import pathlib, sys
sys.dont_write_bytecode = True
sys.path.insert(0, {str(common.SCRIPT_DIR)!r})
import parity
args = sys.argv[1:]
if args == ['-version']:
    print('bcalm 2.2.3')
    sys.exit(0)
fof = pathlib.Path(args[args.index('-in') + 1])
prefix = args[args.index('-out') + 1]
out_fa = pathlib.Path(prefix + '.unitigs.fa')
out_fa.parent.mkdir(parents=True, exist_ok=True)
seen = set()
rows = []
idx = 0
for ln in fof.read_text(encoding='utf-8').splitlines():
    if not ln.strip():
        continue
    for _name, seq in parity.iter_sequence_records(pathlib.Path(ln.strip())):
        s = seq.decode('ascii').upper()
        if s not in seen:
            seen.add(s)
            rows.append(f'>u{{idx}}\\n{{s}}\\n')
            idx += 1
out_fa.write_text(''.join(rows), encoding='ascii')
""",
        )
        return grm_stub

    def test_staging_oserror_in_readonly_fasta_refuses_only_that_case_across_22_case_cli_run(self):
        # Ruling 147 Item 1: move stage_grm_data_dir inside _prepare_grm_prerequisites try/except
        # OSError so a read-only fasta/ holding a stale .fna refuses only that 1 grm case with a
        # sanitized 1-line reason while all 21 remaining cases in the 22-case CLI run complete cleanly.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            if not _chmod_0500_is_enforced(root):
                print(
                    "skip: read-only fasta/ staging check requires chmod 0o500 enforcement",
                    file=sys.stderr,
                    flush=True,
                )
                return

            cdir = root / "cohort_r147_22"
            manifest = self._make_cohort(
                cdir, seed=701, n_genomes=3, k=31, min_support=2,
                core_len=160, n_core_contigs=1, n_accessory_genes=1, accessory_len=80,
                snp_rate=0.0, n_plasmids=0, plasmid_copy_numbers=(),
                include_n_runs=False, include_lowercase=False,
                generate_reads=True, read_coverage=8.0, read_length=64,
                insert_size=120, error_rate=0.005,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            bin_dir = root / "bins_22"
            grm_stub = self._install_r147_all_tool_stubs(bin_dir)
            base_path = os.environ.get("PATH", "/usr/bin:/bin")
            stub_env = {"PATH": f"{bin_dir}{os.pathsep}{base_path}"}
            if "PYTHONHASHSEED" in os.environ:
                stub_env["PYTHONHASHSEED"] = os.environ["PYTHONHASHSEED"]

            out_dir = root / "out_22"
            ro_fasta = out_dir / "work" / "T1_grm_default" / "grm_data" / "fasta"
            ro_fasta.mkdir(parents=True)
            (ro_fasta / "stale_old.fna").write_text(">stale\n" + ("A" * 64) + "\n", encoding="ascii")
            os.chmod(ro_fasta, 0o500)
            try:
                proc = common.run_guarded_cli_subprocess(
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                        "--workloads", "all", "--tools", "all", "--include-grm-variants",
                        "--k", "31", "--grm-bin", str(grm_stub), "--fail-missing",
                    ],
                    env=stub_env,
                    isolated=iso,
                )
            finally:
                if ro_fasta.exists():
                    os.chmod(ro_fasta, 0o700)

            self.assertEqual(proc.returncode, 1, (proc.stdout, proc.stderr))
            self.assertNotIn("Traceback", proc.stderr)
            self.assertNotIn("Traceback", proc.stdout)
            self.assertTrue((out_dir / "bench.json").is_file())
            self.assertTrue((out_dir / "summary.tsv").is_file())

            doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc, forbidden_ids=cohort_ids), [])
            tsv_text = (out_dir / "summary.tsv").read_text(encoding="utf-8")
            self.assertEqual(runners.scan_tsv_for_leaks(tsv_text, forbidden_ids=cohort_ids), [])
            self.assertEqual(len(doc["results"]), 22)
            self.assertEqual(len(tsv_text.splitlines()), 23)

            by_key = {(r["workload"], r["tool"], r["variant"]): r for r in doc["results"]}
            self.assertEqual(len(by_key), 22)

            ref_rec = by_key[("T1", "grm", "default")]
            self.assertEqual(ref_rec["status"], "refused")
            self.assertNotIn("\n", ref_rec["notes"])
            self.assertTrue(
                ref_rec["notes"].startswith("cleanup failed for T1/grm/default: "),
                ref_rec["notes"],
            )
            self.assertEqual(ref_rec["stderr_tail"], ref_rec["notes"])
            self.assertEqual(
                ref_rec["parity"],
                {
                    "kind": "refused",
                    "check_type": "real",
                    "self_check": False,
                    "ok": False,
                    "checked": False,
                    "reason": ref_rec["notes"],
                },
            )
            self.assertIn("cleanup failed for T1/grm/default:", proc.stderr)

            expected_ok = {
                ("T1", "fastk", "default"),
                ("T1", "kmc3", "default"),
                ("T1", "jellyfish", "default"),
                ("T2", "fastk", "default"),
                ("T2", "kmc3", "default"),
                ("T2", "jellyfish", "default"),
                ("T3", "grm", "default"),
                ("T3", "grm", "column-blocks-64"),
                ("T3", "grm", "disk-sparse-256"),
                ("T4", "ggcat", "default"),
                ("T4", "cuttlefish2", "default"),
                ("T4", "bcalm2", "default"),
            }
            expected_unchecked = {
                ("T1", "ntcard", "default"),
                ("T2", "ntcard", "default"),
                ("T3", "kmtricks", "default"),
                ("T3", "ggcat", "default"),
                ("T5", "kmtricks", "default"),
                ("T5", "ggcat", "default"),
            }
            expected_not_comparable = {
                ("T2", "grm", "default"),
                ("T4", "grm", "default"),
                ("T5", "grm", "default"),
            }
            self.assertEqual(
                len(expected_ok) + len(expected_unchecked) + len(expected_not_comparable),
                21,
            )
            for key in expected_ok:
                rec = by_key[key]
                self.assertEqual(rec["status"], "ok", (key, rec))
                self.assertTrue(rec["parity"]["ok"], (key, rec))
            for key in expected_unchecked:
                rec = by_key[key]
                self.assertEqual(rec["status"], "unchecked", (key, rec))
                self.assertEqual(rec["timing"]["exit_status"], 0, (key, rec))
            for key in expected_not_comparable:
                rec = by_key[key]
                self.assertEqual(rec["status"], "not_comparable", (key, rec))
            self.assertTrue(by_key[("T4", "grm", "default")]["parity"]["checked"])
            self.assertTrue(by_key[("T4", "grm", "default")]["parity"]["ok"])

            # Direct unit checks: read-only fasta/ raises CaseCleanupError, symlinked fasta/ still
            # raises CaseRefusedError (never swallowed), and materialize_run_lists OSError wraps cleanly.
            plan_ro = runners.build_command_plan(
                "grm", "T1", cdir, root / "direct_ro_work", k=31,
                binary_override=str(grm_stub), cohort_manifest=manifest,
            )
            direct_fasta = pathlib.Path(plan_ro.grm_data_dir or "") / "fasta"
            direct_fasta.mkdir(parents=True)
            (direct_fasta / "stale_direct.fna").write_text(">s\n" + ("C" * 64) + "\n", encoding="ascii")
            os.chmod(direct_fasta, 0o500)
            try:
                with self.assertRaises(runners.CaseCleanupError):
                    runners._prepare_grm_prerequisites(plan_ro, manifest, cdir)
            finally:
                if direct_fasta.exists():
                    os.chmod(direct_fasta, 0o700)

            plan_sym = runners.build_command_plan(
                "grm", "T1", cdir, root / "direct_sym_work", k=31,
                binary_override=str(grm_stub), cohort_manifest=manifest,
            )
            sym_grm_data = pathlib.Path(plan_sym.grm_data_dir or "")
            sym_grm_data.mkdir(parents=True)
            outside_f = root / "outside_fasta_refuse"
            outside_f.mkdir()
            os.symlink(outside_f, sym_grm_data / "fasta")
            with self.assertRaises(runners.CaseRefusedError):
                runners._prepare_grm_prerequisites(plan_sym, manifest, cdir)

            plan_mat = runners.build_command_plan(
                "grm", "T1", cdir, root / "direct_mat_work", k=31,
                binary_override=str(grm_stub), cohort_manifest=manifest,
            )
            with mock.patch.object(
                runners,
                "materialize_run_lists",
                side_effect=PermissionError(errno.EACCES, "read-only work dir"),
            ):
                with self.assertRaises(runners.CaseCleanupError):
                    runners.execute_case(plan_mat, manifest, cdir, mode="real", skip_missing=False)

    def test_leaf_symlinks_live_dangling_and_dir_are_replaced_atomically_without_touching_outside(self):
        # Ruling 147 Item 2: pre-existing live file symlinks, dangling symlinks, and directory
        # symlinks at every leaf write path (.step_start_marker, all 5 FOF list files, step.time,
        # bench.json, summary.tsv, companion dump files, and cli.py --json-out/--tsv-out/--md-out)
        # are replaced atomically (or unlinked before tool launch) without touching outside targets.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_leaf_links"
            manifest = self._make_cohort(
                cdir, seed=702, n_genomes=2, k=21, min_support=2,
                core_len=240, n_core_contigs=1, n_accessory_genes=1, accessory_len=80,
                n_plasmids=0, plasmid_copy_numbers=(),
                generate_reads=True, read_coverage=8.0, read_length=64,
                insert_size=120, error_rate=0.005,
            )
            bin_dir = root / "leaf_bins"
            self._install_r147_all_tool_stubs(bin_dir)
            base_path = os.environ.get("PATH", "/usr/bin:/bin")
            stub_env = {"PATH": f"{bin_dir}{os.pathsep}{base_path}"}
            if "PYTHONHASHSEED" in os.environ:
                stub_env["PYTHONHASHSEED"] = os.environ["PYTHONHASHSEED"]

            # 1. All 9 benchmark run leaf paths under live_file, dangling, and live_dir symlinks.
            run_leaf_specs = (
                ("assemblies.fof", "work", True),
                ("assemblies.kmtricks.fof", "work", True),
                ("reads.kmtricks.fof", "work", True),
                ("reads.fof", "work", True),
                ("kmc_fof.txt", "work", True),
                (".step_start_marker", "work", False),
                ("step.time", "work", True),
                ("bench.json", "out", True),
                ("summary.tsv", "out", True),
            )
            last_bench_json = None
            for form in ("live_file", "dangling", "live_dir"):
                with self.subTest(run_leaf_form=form):
                    out_dir = root / f"leaf_run_{form}"
                    case_dir = out_dir / "work" / "T1_jellyfish_default"
                    case_dir.mkdir(parents=True)
                    outside = root / f"outside_run_{form}"
                    outside.mkdir()

                    sentinels = {}
                    dangling_targets = {}
                    dir_sentinels = {}
                    leaf_paths = []
                    for idx, (fname, scope, persistent) in enumerate(run_leaf_specs):
                        lpath = (case_dir / fname) if scope == "work" else (out_dir / fname)
                        if form == "live_file":
                            target = outside / f"sentinel_{idx}_{fname.lstrip('.')}.txt"
                            payload = f"SENTINEL_{form}_{idx}_{fname}\n".encode("utf-8")
                            target.write_bytes(payload)
                            os.symlink(target, lpath)
                            sentinels[fname] = (target, payload)
                        elif form == "dangling":
                            target = outside / f"absent_{idx}_{fname.lstrip('.')}.txt"
                            self.assertFalse(target.exists())
                            os.symlink(target, lpath)
                            dangling_targets[fname] = target
                        else:
                            tdir = outside / f"dir_{idx}_{fname.lstrip('.')}"
                            tdir.mkdir()
                            keep = tdir / "keep.txt"
                            payload = f"DIR_SENTINEL_{idx}_{fname}\n".encode("utf-8")
                            keep.write_bytes(payload)
                            os.symlink(tdir, lpath)
                            dir_sentinels[fname] = (tdir, keep, payload)
                        self.assertTrue(lpath.is_symlink(), (form, fname))
                        leaf_paths.append((fname, lpath, persistent))

                    proc = common.run_guarded_cli_subprocess(
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                            "--workloads", "T1", "--tools", "jellyfish", "--k", "21", "--fail-missing",
                        ],
                        env=stub_env,
                        isolated=iso,
                    )
                    self.assertEqual(proc.returncode, 0, (form, proc.stdout, proc.stderr))
                    self.assertNotIn("Traceback", proc.stderr)

                    for fname, lpath, persistent in leaf_paths:
                        self.assertFalse(lpath.is_symlink(), (form, fname))
                        if persistent:
                            self.assertTrue(lpath.is_file(), (form, fname))
                            self.assertGreater(lpath.stat().st_size, 0, (form, fname))
                        else:
                            self.assertFalse(lpath.exists(), (form, fname))

                    for fname, (target, payload) in sentinels.items():
                        self.assertEqual(target.read_bytes(), payload, (form, fname))
                    for fname, target in dangling_targets.items():
                        self.assertFalse(target.exists(), (form, fname))
                    for fname, (tdir, keep, payload) in dir_sentinels.items():
                        self.assertTrue(tdir.is_dir(), (form, fname))
                        self.assertEqual(keep.read_bytes(), payload, (form, fname))

                    doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
                    self.assertEqual(len(doc["results"]), 1)
                    self.assertEqual(doc["results"][0]["status"], "ok")
                    self.assertTrue(doc["results"][0]["parity"]["ok"])
                    last_bench_json = out_dir / "bench.json"

            # 2. Companion dump leaf writes in _find_or_dump_external_counts (jellyfish, kmc3, fastk).
            space21 = parity.KmerSpace(21)
            ref_t1 = parity.count_file(cdir / manifest["genomes"][0]["fasta"], k=21, min_abundance=1)
            dump_tsv = "".join(f"{space21.decode(km)}\t{cnt}\n" for km, cnt in sorted(ref_t1.counts.items()))

            dumper_dir = root / "dumper_leaf_bins"
            jf_dumper = _write_exec_script(
                dumper_dir / "jellyfish_dump_stub",
                """import pathlib, sys
args = sys.argv[1:]
if args and args[0] == 'dump':
    jf = pathlib.Path(args[-1])
    print((jf.parent / 'hidden_dump.tsv').read_text(encoding='utf-8'), end='')
    sys.exit(0)
sys.exit(0)
""",
            )
            _write_exec_script(
                dumper_dir / "kmc_tools",
                """import pathlib, sys
prefix = pathlib.Path(sys.argv[2])
out_path = pathlib.Path(sys.argv[4])
out_path.write_text((prefix.parent / 'hidden_dump.tsv').read_text(encoding='utf-8'), encoding='utf-8')
""",
            )
            _write_exec_script(
                dumper_dir / "Tabex",
                """import pathlib, sys
ktab = pathlib.Path(sys.argv[1])
for ln in (ktab.parent / 'hidden_dump.tsv').read_text(encoding='utf-8').splitlines():
    km, cnt = ln.split('\\t')
    print(f'{km}: = {min(int(cnt), 255)}')
""",
            )
            old_path = os.environ.get("PATH", "")
            os.environ["PATH"] = f"{dumper_dir}{os.pathsep}{old_path}"
            try:
                for tool, dump_name, bin_ov in (
                    ("jellyfish", "verify_jellyfish_dump.tsv", str(jf_dumper)),
                    ("kmc3", "verify_kmc_dump.tsv", None),
                    ("fastk", "verify_fastk_dump.tsv", None),
                ):
                    for form in ("live_file", "dangling"):
                        with self.subTest(dumper=tool, form=form):
                            plan = runners.build_command_plan(
                                tool, "T1", cdir, root / f"dump_work_{tool}_{form}", k=21,
                                binary_override=bin_ov, cohort_manifest=manifest,
                            )
                            wdir = pathlib.Path(plan.work_dir)
                            odir = wdir / "out"
                            odir.mkdir(parents=True, exist_ok=True)
                            for ap in plan.artifact_paths:
                                pathlib.Path(ap).write_bytes(b"\x00BIN\x00" * 8)
                            (odir / "hidden_dump.tsv").write_text(dump_tsv, encoding="utf-8")

                            dump_path = wdir / dump_name
                            if form == "live_file":
                                sent = root / f"outside_dump_{tool}_{form}.txt"
                                sent.write_bytes(b"OUTSIDE_DUMP_SENTINEL\n")
                                os.symlink(sent, dump_path)
                            else:
                                sent = root / f"absent_dump_{tool}_{form}.txt"
                                os.symlink(sent, dump_path)

                            got, err = runners._find_or_dump_external_counts(plan, wdir)
                            self.assertIsNone(err, (tool, form, err))
                            self.assertEqual(got, dump_path)
                            self.assertFalse(dump_path.is_symlink())
                            self.assertTrue(dump_path.is_file())
                            if form == "live_file":
                                self.assertEqual(sent.read_bytes(), b"OUTSIDE_DUMP_SENTINEL\n")
                            else:
                                self.assertFalse(sent.exists())
            finally:
                os.environ["PATH"] = old_path

            # 3. cli.py output flags: verify-parity --json-out, plan --json-out, summarize --tsv-out/--md-out.
            self.assertIsNotNone(last_bench_json)
            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            kset_path = root / "leaf_cand.kset"
            parity.write_kset(kset_path, "syn_g0000", space21, ref_t1.mixed_sorted)
            for form in ("live_file", "dangling", "live_dir"):
                with self.subTest(cli_out_form=form):
                    c_out = root / f"cli_leaf_{form}"
                    c_out.mkdir()
                    c_outside = root / f"cli_outside_{form}"
                    c_outside.mkdir()
                    targets = {
                        "vp": c_out / "vp.json",
                        "plan": c_out / "plan.json",
                        "tsv": c_out / "sum.tsv",
                        "md": c_out / "sum.md",
                    }
                    checks = {}
                    for tag, lpath in targets.items():
                        if form == "live_file":
                            t = c_outside / f"sent_{tag}.txt"
                            b = f"CLI_SENTINEL_{tag}\n".encode("utf-8")
                            t.write_bytes(b)
                            os.symlink(t, lpath)
                            checks[tag] = (t, b)
                        elif form == "dangling":
                            t = c_outside / f"absent_{tag}.txt"
                            os.symlink(t, lpath)
                            checks[tag] = (t, None)
                        else:
                            td = c_outside / f"dir_{tag}"
                            td.mkdir()
                            kf = td / "keep.txt"
                            b = f"CLI_DIR_{tag}\n".encode("utf-8")
                            kf.write_bytes(b)
                            os.symlink(td, lpath)
                            checks[tag] = (kf, b)

                    p_vp = common.run_guarded_cli_subprocess(
                        [
                            "verify-parity", "--mode", "set", "--k", "21",
                            "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                            "--json-out", str(targets["vp"]),
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(p_vp.returncode, 0, p_vp.stderr)

                    p_pl = common.run_guarded_cli_subprocess(
                        [
                            "plan", "--cohort-dir", str(cdir), "--out-dir", str(c_out / "plan_out"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--json-out", str(targets["plan"]),
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(p_pl.returncode, 0, p_pl.stderr)

                    p_sum = common.run_guarded_cli_subprocess(
                        [
                            "summarize", "--inputs", str(last_bench_json),
                            "--tsv-out", str(targets["tsv"]), "--md-out", str(targets["md"]),
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(p_sum.returncode, 0, p_sum.stderr)

                    for tag, lpath in targets.items():
                        self.assertFalse(lpath.is_symlink(), (form, tag))
                        self.assertTrue(lpath.is_file(), (form, tag))
                        t_path, expected = checks[tag]
                        if expected is None:
                            self.assertFalse(t_path.exists(), (form, tag))
                        else:
                            self.assertEqual(t_path.read_bytes(), expected, (form, tag))

    def test_readonly_subdir_in_out_dir_refuses_only_that_case(self):
        # Ruling 147 Item 3 (kills M26): a read-only subdirectory inside work/<case>/out/
        # triggers CaseCleanupError for that case alone, while sibling cases still run cleanly.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            if not _chmod_0500_is_enforced(root):
                print(
                    "skip: read-only out/ check requires chmod 0o500 enforcement",
                    file=sys.stderr,
                    flush=True,
                )
                return

            cdir = root / "cohort_m26"
            manifest = self._make_cohort(
                cdir, seed=703, n_genomes=3, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            grm_stub = self._install_r147_grm_stub(root / "bin" / "grm_m26")

            out_dir = root / "out_m26"
            ro_sub = out_dir / "work" / "T1_grm_default" / "out" / "ro_sub"
            ro_sub.mkdir(parents=True)
            (ro_sub / "stale.txt").write_bytes(b"STALE_OUT_FILE\n")
            os.chmod(ro_sub, 0o500)
            try:
                plan_t1 = runners.build_command_plan(
                    "grm", "T1", cdir, out_dir / "work", k=31,
                    binary_override=str(grm_stub), cohort_manifest=manifest,
                )
                with self.assertRaises(runners.CaseCleanupError):
                    runners.execute_case(plan_t1, manifest, cdir, mode="real", skip_missing=False)

                proc = common.run_guarded_cli_subprocess(
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                        "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                        "--grm-bin", str(grm_stub), "--fail-missing",
                    ],
                    isolated=iso,
                )
            finally:
                if ro_sub.exists():
                    os.chmod(ro_sub, 0o700)

            self.assertEqual(proc.returncode, 1, (proc.stdout, proc.stderr))
            self.assertNotIn("Traceback", proc.stderr)
            self.assertNotIn("Traceback", proc.stdout)
            self.assertTrue((out_dir / "bench.json").is_file())
            self.assertTrue((out_dir / "summary.tsv").is_file())

            doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc, forbidden_ids=cohort_ids), [])
            by_wl = {r["workload"]: r for r in doc["results"]}
            self.assertEqual(set(by_wl.keys()), {"T1", "T3"})
            self.assertEqual(by_wl["T1"]["status"], "refused")
            self.assertNotIn("\n", by_wl["T1"]["notes"])
            self.assertTrue(
                by_wl["T1"]["notes"].startswith("cleanup failed for T1/grm/default: "),
                by_wl["T1"]["notes"],
            )
            self.assertEqual(by_wl["T3"]["status"], "ok")
            self.assertTrue(by_wl["T3"]["parity"]["ok"])

    def test_readonly_subdir_in_grm_ksets_refuses_only_that_case(self):
        # Ruling 147 Item 3 / Ruling 149 Item 4 (kills N24): a read-only subdirectory inside
        # grm_data/.../ksets/ on T1 (where ksets is cleaned inside _prepare_grm_prerequisites,
        # not plan.temp_dirs) triggers CaseCleanupError for T1 alone while T3 runs cleanly and
        # bench.json + summary.tsv write.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            if not _chmod_0500_is_enforced(root):
                print(
                    "skip: read-only ksets check requires chmod 0o500 enforcement",
                    file=sys.stderr,
                    flush=True,
                )
                return

            cdir = root / "cohort_n24_ksets"
            manifest = self._make_cohort(
                cdir, seed=704, n_genomes=3, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            grm_stub = self._install_r147_grm_stub(root / "bin" / "grm_n24_ksets")

            out_dir = root / "out_n24_ksets"
            ro_sub = out_dir / "work" / "T1_grm_default" / "grm_data" / "species" / "synthetic_sp" / "ksets" / "ro_sub"
            ro_sub.mkdir(parents=True)
            (ro_sub / "stale.kset").write_bytes(b"STALE_KSET_FILE\n")
            os.chmod(ro_sub, 0o500)
            try:
                plan_t1 = runners.build_command_plan(
                    "grm", "T1", cdir, out_dir / "work", k=31,
                    binary_override=str(grm_stub), cohort_manifest=manifest,
                )
                self.assertFalse(any(t.endswith("ksets") for t in plan_t1.temp_dirs))
                with self.assertRaises(runners.CaseCleanupError):
                    runners._prepare_grm_prerequisites(plan_t1, manifest, cdir)

                proc = common.run_guarded_cli_subprocess(
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                        "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                        "--grm-bin", str(grm_stub), "--fail-missing",
                    ],
                    isolated=iso,
                )
            finally:
                if ro_sub.exists():
                    os.chmod(ro_sub, 0o700)

            self.assertEqual(proc.returncode, 1, (proc.stdout, proc.stderr))
            self.assertNotIn("Traceback", proc.stderr)
            self.assertNotIn("Traceback", proc.stdout)
            self.assertTrue((out_dir / "bench.json").is_file())
            self.assertTrue((out_dir / "summary.tsv").is_file())

            doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc, forbidden_ids=cohort_ids), [])
            by_wl = {r["workload"]: r for r in doc["results"]}
            self.assertEqual(set(by_wl.keys()), {"T1", "T3"})
            self.assertEqual(by_wl["T1"]["status"], "refused")
            self.assertNotIn("\n", by_wl["T1"]["notes"])
            self.assertTrue(
                by_wl["T1"]["notes"].startswith("cleanup failed for T1/grm/default: "),
                by_wl["T1"]["notes"],
            )
            self.assertEqual(by_wl["T3"]["status"], "ok")
            self.assertTrue(by_wl["T3"]["parity"]["ok"])

    def test_erofs_in_tmp_dir_cleanup_raises_case_cleanup_error_per_case(self):
        # Ruling 147 Item 3 / Ruling 149 Item 4 (kills N36): OSError(errno.EROFS, ...) while
        # removing work/<case>/tmp/ is never ignored and is wrapped in CaseCleanupError per case
        # so sibling cases still run.
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_n36_erofs"
            manifest = self._make_cohort(
                cdir, seed=705, n_genomes=3, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            grm_stub = self._install_r147_grm_stub(root / "bin" / "grm_n36_erofs")

            out_dir = root / "out_n36_erofs"
            t1_tmp = out_dir / "work" / "T1_grm_default" / "tmp"
            (t1_tmp / "ro_fs_sub").mkdir(parents=True)
            (t1_tmp / "ro_fs_sub" / "locked.tmp").write_bytes(b"EROFS_LOCKED\n")
            target_tmp_resolved = t1_tmp.resolve()
            real_rmtree = runners.shutil.rmtree

            def _erofs_on_t1_tmp(path, *args, **kwargs):
                if pathlib.Path(path).resolve() == target_tmp_resolved:
                    raise OSError(errno.EROFS, os.strerror(errno.EROFS), str(path))
                return real_rmtree(path, *args, **kwargs)

            plan_t1 = runners.build_command_plan(
                "grm", "T1", cdir, out_dir / "work", k=31,
                binary_override=str(grm_stub), cohort_manifest=manifest,
            )
            with mock.patch.object(runners.shutil, "rmtree", side_effect=_erofs_on_t1_tmp):
                with self.assertRaises(runners.CaseCleanupError) as cm:
                    runners.execute_case(plan_t1, manifest, cdir, mode="real", skip_missing=False)
                self.assertIsInstance(cm.exception.__cause__, OSError)
                self.assertEqual(cm.exception.__cause__.errno, errno.EROFS)

                stdout_buf = io.StringIO()
                stderr_buf = io.StringIO()
                with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
                    rc = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                        "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                        "--grm-bin", str(grm_stub), "--fail-missing",
                    ])

            self.assertEqual(rc, 1, (stdout_buf.getvalue(), stderr_buf.getvalue()))
            self.assertNotIn("Traceback", stderr_buf.getvalue())
            self.assertIn("cleanup failed for T1/grm/default:", stderr_buf.getvalue())
            self.assertTrue((out_dir / "bench.json").is_file())
            self.assertTrue((out_dir / "summary.tsv").is_file())

            doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc, forbidden_ids=cohort_ids), [])
            by_wl = {r["workload"]: r for r in doc["results"]}
            self.assertEqual(set(by_wl.keys()), {"T1", "T3"})
            self.assertEqual(by_wl["T1"]["status"], "refused")
            self.assertNotIn("\n", by_wl["T1"]["notes"])
            self.assertTrue(
                by_wl["T1"]["notes"].startswith("cleanup failed for T1/grm/default: "),
                by_wl["T1"]["notes"],
            )
            self.assertEqual(by_wl["T3"]["status"], "ok")
            self.assertTrue(by_wl["T3"]["parity"]["ok"])

    def test_cli_run_continues_after_first_case_refused_before_good_case(self):
        # Ruling 147 Item 3 / Ruling 149 Item 4 (kills N08 and N36): when the FIRST planned case
        # raises CaseRefusedError (N08) or CaseCleanupError (N36), cli.py run records it and
        # continues to run the SECOND good case cleanly.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_n08_n36"
            manifest = self._make_cohort(
                cdir, seed=706, n_genomes=3, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            grm_stub = self._install_r147_grm_stub(root / "bin" / "grm_n08_n36")

            # Verify explicitly that T1 is planned strictly BEFORE T3.
            out_ref = root / "out_n08_refused_first"
            parsed = cli.build_parser().parse_args([
                "run", "--cohort-dir", str(cdir), "--out-dir", str(out_ref),
                "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                "--grm-bin", str(grm_stub), "--fail-missing",
            ])
            plans = cli._build_plans(parsed, cohort_manifest=manifest)
            self.assertEqual(
                [(p.workload, p.tool, p.variant) for p in plans],
                [("T1", "grm", "default"), ("T3", "grm", "default")],
            )

            # Sub-case 1: CaseRefusedError on case 1 (symlinked work/T1_grm_default) before clean T3.
            (out_ref / "work").mkdir(parents=True)
            outside_t1 = root / "outside_n36_t1"
            outside_t1.mkdir()
            keep_t1 = outside_t1 / "keep_t1.txt"
            keep_t1.write_bytes(b"KEEP_OUTSIDE_N36_T1\n")
            os.symlink(outside_t1, out_ref / "work" / "T1_grm_default")

            proc_ref = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_ref),
                    "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                    "--grm-bin", str(grm_stub), "--fail-missing",
                ],
                isolated=iso,
            )
            self.assertEqual(proc_ref.returncode, 1, (proc_ref.stdout, proc_ref.stderr))
            self.assertNotIn("Traceback", proc_ref.stderr)
            self.assertEqual(keep_t1.read_bytes(), b"KEEP_OUTSIDE_N36_T1\n")
            self.assertTrue((out_ref / "bench.json").is_file())
            self.assertTrue((out_ref / "summary.tsv").is_file())

            doc_ref = runners.loads_strict_json((out_ref / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc_ref, forbidden_ids=cohort_ids), [])
            tsv_ref = (out_ref / "summary.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(tsv_ref), 3)
            by_wl_ref = {r["workload"]: r for r in doc_ref["results"]}
            self.assertEqual(set(by_wl_ref.keys()), {"T1", "T3"})
            self.assertEqual(by_wl_ref["T1"]["status"], "refused")
            self.assertEqual(
                by_wl_ref["T1"]["notes"],
                "refusing symlinked case directory: <work>/T1_grm_default",
            )
            self.assertEqual(by_wl_ref["T3"]["status"], "ok")
            self.assertTrue(by_wl_ref["T3"]["parity"]["ok"])

            # Sub-case 2: CaseCleanupError on case 1 (EROFS on T1 tmp/) before clean T3.
            out_cln = root / "out_n36_cleanup_first"
            t1_tmp = out_cln / "work" / "T1_grm_default" / "tmp"
            t1_tmp.mkdir(parents=True)
            t1_tmp_res = t1_tmp.resolve()
            real_rmtree = runners.shutil.rmtree

            def _erofs_first(path, *args, **kwargs):
                if pathlib.Path(path).resolve() == t1_tmp_res:
                    raise OSError(errno.EROFS, os.strerror(errno.EROFS), str(path))
                return real_rmtree(path, *args, **kwargs)

            stdout_buf = io.StringIO()
            stderr_buf = io.StringIO()
            with mock.patch.object(runners.shutil, "rmtree", side_effect=_erofs_first):
                with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
                    rc_cln = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_cln),
                        "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                        "--grm-bin", str(grm_stub), "--fail-missing",
                    ])
            self.assertEqual(rc_cln, 1, (stdout_buf.getvalue(), stderr_buf.getvalue()))
            self.assertNotIn("Traceback", stderr_buf.getvalue())
            doc_cln = runners.loads_strict_json((out_cln / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc_cln, forbidden_ids=cohort_ids), [])
            tsv_cln = (out_cln / "summary.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(tsv_cln), 3)
            by_wl_cln = {r["workload"]: r for r in doc_cln["results"]}
            self.assertEqual(set(by_wl_cln.keys()), {"T1", "T3"})
            self.assertEqual(by_wl_cln["T1"]["status"], "refused")
            self.assertEqual(by_wl_cln["T3"]["status"], "ok")
            self.assertTrue(by_wl_cln["T3"]["parity"]["ok"])

    def _assert_21_other_cases_clean_with_t1_grm_refused(self, doc, tsv_text, cohort_ids):
        self.assertEqual(runners.scan_json_for_leaks(doc, forbidden_ids=cohort_ids), [])
        self.assertEqual(runners.scan_tsv_for_leaks(tsv_text, forbidden_ids=cohort_ids), [])
        self.assertEqual(len(doc["results"]), 22)
        self.assertEqual(len(tsv_text.splitlines()), 23)
        by_key = {(r["workload"], r["tool"], r["variant"]): r for r in doc["results"]}
        self.assertEqual(len(by_key), 22)

        expected_ok = {
            ("T1", "fastk", "default"),
            ("T1", "kmc3", "default"),
            ("T1", "jellyfish", "default"),
            ("T2", "fastk", "default"),
            ("T2", "kmc3", "default"),
            ("T2", "jellyfish", "default"),
            ("T3", "grm", "default"),
            ("T3", "grm", "column-blocks-64"),
            ("T3", "grm", "disk-sparse-256"),
            ("T4", "ggcat", "default"),
            ("T4", "cuttlefish2", "default"),
            ("T4", "bcalm2", "default"),
        }
        expected_unchecked = {
            ("T1", "ntcard", "default"),
            ("T2", "ntcard", "default"),
            ("T3", "kmtricks", "default"),
            ("T3", "ggcat", "default"),
            ("T5", "kmtricks", "default"),
            ("T5", "ggcat", "default"),
        }
        expected_not_comparable = {
            ("T2", "grm", "default"),
            ("T4", "grm", "default"),
            ("T5", "grm", "default"),
        }
        self.assertEqual(
            len(expected_ok) + len(expected_unchecked) + len(expected_not_comparable),
            21,
        )
        for key in expected_ok:
            rec = by_key[key]
            self.assertEqual(rec["status"], "ok", (key, rec))
            self.assertTrue(rec["parity"]["ok"], (key, rec))
        for key in expected_unchecked:
            rec = by_key[key]
            self.assertEqual(rec["status"], "unchecked", (key, rec))
            self.assertEqual(rec["timing"]["exit_status"], 0, (key, rec))
        for key in expected_not_comparable:
            rec = by_key[key]
            self.assertEqual(rec["status"], "not_comparable", (key, rec))
        self.assertTrue(by_key[("T4", "grm", "default")]["parity"]["checked"])
        self.assertTrue(by_key[("T4", "grm", "default")]["parity"]["ok"])
        return by_key

    def test_real_dir_at_list_file_refuses_only_that_case_across_22_case_cli_run(self):
        # Ruling 149 Item 2 (kills F19): a real directory at a list file (assemblies.fof or
        # kmc_fof.txt) raises CaseCleanupError with 'cleanup failed for <case>:' so only that 1
        # case is refused and all 21 remaining cases in a 22-case CLI run complete cleanly.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r149_f19"
            manifest = self._make_cohort(
                cdir, seed=711, n_genomes=3, k=31, min_support=2,
                core_len=160, n_core_contigs=1, n_accessory_genes=1, accessory_len=80,
                snp_rate=0.0, n_plasmids=0, plasmid_copy_numbers=(),
                include_n_runs=False, include_lowercase=False,
                generate_reads=True, read_coverage=8.0, read_length=64,
                insert_size=120, error_rate=0.005,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            bin_dir = root / "bins_f19"
            grm_stub = self._install_r147_all_tool_stubs(bin_dir)
            base_path = os.environ.get("PATH", "/usr/bin:/bin")
            stub_env = {"PATH": f"{bin_dir}{os.pathsep}{base_path}"}
            if "PYTHONHASHSEED" in os.environ:
                stub_env["PYTHONHASHSEED"] = os.environ["PYTHONHASHSEED"]

            out_dir = root / "out_f19_22"
            bad_list_dir = out_dir / "work" / "T1_grm_default" / "assemblies.fof"
            bad_list_dir.mkdir(parents=True)
            sentinel = bad_list_dir / "keep_dir_entry.txt"
            sentinel.write_bytes(b"KEEP_LIST_DIR\n")

            proc = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                    "--workloads", "all", "--tools", "all", "--include-grm-variants",
                    "--k", "31", "--grm-bin", str(grm_stub), "--fail-missing",
                ],
                env=stub_env,
                isolated=iso,
            )
            self.assertEqual(proc.returncode, 1, (proc.stdout, proc.stderr))
            self.assertNotIn("Traceback", proc.stderr)
            self.assertNotIn("Traceback", proc.stdout)
            self.assertTrue((out_dir / "bench.json").is_file())
            self.assertTrue((out_dir / "summary.tsv").is_file())
            self.assertTrue(bad_list_dir.is_dir() and not bad_list_dir.is_symlink())
            self.assertEqual(sentinel.read_bytes(), b"KEEP_LIST_DIR\n")
            stray_tmps = list((out_dir / "work" / "T1_grm_default").glob(".assemblies.fof.*.tmp"))
            self.assertEqual(stray_tmps, [])

            doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
            tsv_text = (out_dir / "summary.tsv").read_text(encoding="utf-8")
            by_key = self._assert_21_other_cases_clean_with_t1_grm_refused(doc, tsv_text, cohort_ids)

            ref_rec = by_key[("T1", "grm", "default")]
            self.assertEqual(ref_rec["status"], "refused")
            self.assertNotIn("\n", ref_rec["notes"])
            self.assertTrue(
                ref_rec["notes"].startswith("cleanup failed for T1/grm/default: "),
                ref_rec["notes"],
            )
            self.assertEqual(ref_rec["stderr_tail"], ref_rec["notes"])
            self.assertEqual(
                ref_rec["parity"],
                {
                    "kind": "refused",
                    "check_type": "real",
                    "self_check": False,
                    "ok": False,
                    "checked": False,
                    "reason": ref_rec["notes"],
                },
            )
            self.assertIn("cleanup failed for T1/grm/default:", proc.stderr)

            # Direct check on kmc_fof.txt real directory for T2/kmc3/default.
            kmc_work = root / "direct_kmc_work"
            kmc_plan = runners.build_command_plan(
                "kmc3", "T2", cdir, kmc_work, k=31,
                binary_override=str(bin_dir / "kmc"), cohort_manifest=manifest,
            )
            kmc_dir = pathlib.Path(kmc_plan.work_dir) / "kmc_fof.txt"
            kmc_dir.mkdir(parents=True)
            with self.assertRaises(runners.CaseCleanupError) as cm_kmc:
                runners.execute_case(kmc_plan, manifest, cdir, mode="real", skip_missing=False)
            self.assertTrue(
                str(cm_kmc.exception).startswith("cleanup failed for T2/kmc3/default: "),
                str(cm_kmc.exception),
            )
            self.assertIsInstance(cm_kmc.exception.__cause__, IsADirectoryError)
            self.assertTrue(kmc_dir.is_dir())

    def test_real_dir_at_step_start_marker_refuses_only_that_case_across_22_case_cli_run(self):
        # Ruling 149 Item 2 (kills F20, F21): a real directory at .step_start_marker raises
        # CaseCleanupError with 'cleanup failed for <case>:' so only that 1 case is refused and
        # all 21 remaining cases in a 22-case CLI run complete cleanly.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r149_f20"
            manifest = self._make_cohort(
                cdir, seed=712, n_genomes=3, k=31, min_support=2,
                core_len=160, n_core_contigs=1, n_accessory_genes=1, accessory_len=80,
                snp_rate=0.0, n_plasmids=0, plasmid_copy_numbers=(),
                include_n_runs=False, include_lowercase=False,
                generate_reads=True, read_coverage=8.0, read_length=64,
                insert_size=120, error_rate=0.005,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            bin_dir = root / "bins_f20"
            grm_stub = self._install_r147_all_tool_stubs(bin_dir)
            base_path = os.environ.get("PATH", "/usr/bin:/bin")
            stub_env = {"PATH": f"{bin_dir}{os.pathsep}{base_path}"}
            if "PYTHONHASHSEED" in os.environ:
                stub_env["PYTHONHASHSEED"] = os.environ["PYTHONHASHSEED"]

            out_dir = root / "out_f20_22"
            marker_dir = out_dir / "work" / "T1_grm_default" / ".step_start_marker"
            marker_dir.mkdir(parents=True)
            sentinel = marker_dir / "keep_marker_entry.txt"
            sentinel.write_bytes(b"KEEP_MARKER_DIR\n")

            proc = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                    "--workloads", "all", "--tools", "all", "--include-grm-variants",
                    "--k", "31", "--grm-bin", str(grm_stub), "--fail-missing",
                ],
                env=stub_env,
                isolated=iso,
            )
            self.assertEqual(proc.returncode, 1, (proc.stdout, proc.stderr))
            self.assertNotIn("Traceback", proc.stderr)
            self.assertNotIn("Traceback", proc.stdout)
            self.assertTrue((out_dir / "bench.json").is_file())
            self.assertTrue((out_dir / "summary.tsv").is_file())
            self.assertTrue(marker_dir.is_dir() and not marker_dir.is_symlink())
            self.assertEqual(sentinel.read_bytes(), b"KEEP_MARKER_DIR\n")
            stray_tmps = list((out_dir / "work" / "T1_grm_default").glob("..step_start_marker.*.tmp"))
            self.assertEqual(stray_tmps, [])

            doc = runners.loads_strict_json((out_dir / "bench.json").read_text(encoding="utf-8"))
            tsv_text = (out_dir / "summary.tsv").read_text(encoding="utf-8")
            by_key = self._assert_21_other_cases_clean_with_t1_grm_refused(doc, tsv_text, cohort_ids)

            ref_rec = by_key[("T1", "grm", "default")]
            self.assertEqual(ref_rec["status"], "refused")
            self.assertNotIn("\n", ref_rec["notes"])
            self.assertTrue(
                ref_rec["notes"].startswith("cleanup failed for T1/grm/default: "),
                ref_rec["notes"],
            )
            self.assertEqual(ref_rec["stderr_tail"], ref_rec["notes"])
            self.assertEqual(
                ref_rec["parity"],
                {
                    "kind": "refused",
                    "check_type": "real",
                    "self_check": False,
                    "ok": False,
                    "checked": False,
                    "reason": ref_rec["notes"],
                },
            )
            self.assertIn("cleanup failed for T1/grm/default:", proc.stderr)

            # Direct check on a non-grm case (T1/jellyfish/default).
            jf_plan = runners.build_command_plan(
                "jellyfish", "T1", cdir, root / "direct_jf_work", k=31,
                binary_override=str(bin_dir / "jellyfish"), cohort_manifest=manifest,
            )
            jf_marker = pathlib.Path(jf_plan.work_dir) / ".step_start_marker"
            jf_marker.mkdir(parents=True)
            with self.assertRaises(runners.CaseCleanupError) as cm_jf:
                runners.execute_case(jf_plan, manifest, cdir, mode="real", skip_missing=False)
            self.assertTrue(
                str(cm_jf.exception).startswith("cleanup failed for T1/jellyfish/default: "),
                str(cm_jf.exception),
            )
            self.assertIsInstance(cm_jf.exception.__cause__, IsADirectoryError)
            self.assertTrue(jf_marker.is_dir())

    def test_real_dir_at_step_time_writable_succeeds_and_readonly_subdir_refuses_only_that_case(self):
        # Ruling 149 Item 2 (kills F23, F24): a writable real directory at step.time is
        # removed via _remove_path_safely so the case runs and returns ok (F23), while a read-only
        # subdir inside a step.time directory raises CaseCleanupError for that case alone (F24).
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r149_step_time"
            manifest = self._make_cohort(
                cdir, seed=713, n_genomes=3, k=31, core_len=240, n_core_contigs=2,
                n_accessory_genes=2, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]
            bin_dir = root / "bins_step_time"
            grm_stub = self._install_r147_all_tool_stubs(bin_dir)
            base_path = os.environ.get("PATH", "/usr/bin:/bin")
            stub_env = {"PATH": f"{bin_dir}{os.pathsep}{base_path}"}
            if "PYTHONHASHSEED" in os.environ:
                stub_env["PYTHONHASHSEED"] = os.environ["PYTHONHASHSEED"]

            # Part A (F23): writable real directory (with nested file) at step.time -> removed and case returns ok.
            out_ok = root / "out_step_time_writable"
            writable_st = out_ok / "work" / "T1_jellyfish_default" / "step.time" / "nested"
            writable_st.mkdir(parents=True)
            (writable_st / "old_nested.txt").write_bytes(b"OLD_STEP_TIME_DIR\n")

            proc_ok = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(out_ok),
                    "--workloads", "T1", "--tools", "jellyfish", "--k", "31", "--fail-missing",
                ],
                env=stub_env,
                isolated=iso,
            )
            self.assertEqual(proc_ok.returncode, 0, (proc_ok.stdout, proc_ok.stderr))
            self.assertNotIn("Traceback", proc_ok.stderr)
            doc_ok = runners.loads_strict_json((out_ok / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(len(doc_ok["results"]), 1)
            self.assertEqual(doc_ok["results"][0]["status"], "ok")
            self.assertTrue(doc_ok["results"][0]["parity"]["ok"])
            step_time_after = out_ok / "work" / "T1_jellyfish_default" / "step.time"
            self.assertTrue(step_time_after.is_file() and not step_time_after.is_symlink())

            # Direct execute_case check with writable real directory at step.time for grm T1.
            p_grm_ok = runners.build_command_plan(
                "grm", "T1", cdir, root / "direct_step_time_ok", k=31,
                binary_override=str(grm_stub), cohort_manifest=manifest,
            )
            direct_st = pathlib.Path(p_grm_ok.work_dir) / "step.time"
            direct_st.mkdir(parents=True)
            (direct_st / "stale.txt").write_bytes(b"STALE\n")
            rec_grm_ok = runners.execute_case(p_grm_ok, manifest, cdir, mode="real", skip_missing=False)
            self.assertEqual(rec_grm_ok["status"], "ok", rec_grm_ok)
            self.assertTrue(rec_grm_ok["parity"]["ok"])
            self.assertTrue(direct_st.is_file() and not direct_st.is_symlink())

            # Part B (F24): read-only subdir inside step.time directory refuses only that case.
            if not _chmod_0500_is_enforced(root):
                print(
                    "skip: read-only step.time subdir check requires chmod 0o500 enforcement",
                    file=sys.stderr,
                    flush=True,
                )
                return

            out_ro = root / "out_step_time_ro"
            ro_sub = out_ro / "work" / "T1_grm_default" / "step.time" / "ro_sub"
            ro_sub.mkdir(parents=True)
            (ro_sub / "locked").write_bytes(b"LOCKED_STEP_TIME_FILE\n")
            os.chmod(ro_sub, 0o500)
            try:
                plan_t1 = runners.build_command_plan(
                    "grm", "T1", cdir, out_ro / "work", k=31,
                    binary_override=str(grm_stub), cohort_manifest=manifest,
                )
                with self.assertRaises(runners.CaseCleanupError) as cm_ro:
                    runners.execute_case(plan_t1, manifest, cdir, mode="real", skip_missing=False)
                self.assertTrue(
                    str(cm_ro.exception).startswith("cleanup failed for T1/grm/default: "),
                    str(cm_ro.exception),
                )
                self.assertIsInstance(cm_ro.exception.__cause__, PermissionError)

                proc_ro = common.run_guarded_cli_subprocess(
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_ro),
                        "--workloads", "T1,T3", "--tools", "grm", "--k", "31",
                        "--grm-bin", str(grm_stub), "--fail-missing",
                    ],
                    isolated=iso,
                )
            finally:
                if ro_sub.exists():
                    os.chmod(ro_sub, 0o700)

            self.assertEqual(proc_ro.returncode, 1, (proc_ro.stdout, proc_ro.stderr))
            self.assertNotIn("Traceback", proc_ro.stderr)
            self.assertNotIn("Traceback", proc_ro.stdout)
            self.assertTrue((out_ro / "bench.json").is_file())
            self.assertTrue((out_ro / "summary.tsv").is_file())

            doc_ro = runners.loads_strict_json((out_ro / "bench.json").read_text(encoding="utf-8"))
            self.assertEqual(runners.scan_json_for_leaks(doc_ro, forbidden_ids=cohort_ids), [])
            by_wl = {r["workload"]: r for r in doc_ro["results"]}
            self.assertEqual(set(by_wl.keys()), {"T1", "T3"})
            self.assertEqual(by_wl["T1"]["status"], "refused")
            self.assertNotIn("\n", by_wl["T1"]["notes"])
            self.assertTrue(
                by_wl["T1"]["notes"].startswith("cleanup failed for T1/grm/default: "),
                by_wl["T1"]["notes"],
            )
            self.assertEqual(by_wl["T1"]["stderr_tail"], by_wl["T1"]["notes"])
            self.assertEqual(
                by_wl["T1"]["parity"],
                {
                    "kind": "refused",
                    "check_type": "real",
                    "self_check": False,
                    "ok": False,
                    "checked": False,
                    "reason": by_wl["T1"]["notes"],
                },
            )
            self.assertIn("cleanup failed for T1/grm/default:", proc_ro.stderr)
            self.assertEqual(by_wl["T3"]["status"], "ok")
            self.assertTrue(by_wl["T3"]["parity"]["ok"])

    def test_cli_refuses_real_directory_at_bench_json_summary_tsv_and_all_cli_outputs(self):
        # Ruling 149 Item 3 (kills Dir_bench_json, Dir_summary_tsv, Dir_cli_outputs): real
        # directories at bench.json or summary.tsv stop cli.py run BEFORE any case runs with a
        # 1-line stderr error and 0 traceback, and real directories at verify-parity/plan/summarize
        # file output flags exit 1 with a 1-line stderr error and 0 traceback.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r149_dirs"
            manifest = self._make_cohort(
                cdir, seed=714, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            call_log = root / "spy_grm_calls.log"
            spy_grm = _write_exec_script(
                root / "bin" / "spy_grm",
                f"""import sys
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.exit(0)
""",
            )

            # Parts A & B (Dir_bench_json, Dir_summary_tsv): refuse BEFORE running any case.
            for fname in ("bench.json", "summary.tsv"):
                other_name = "summary.tsv" if fname == "bench.json" else "bench.json"
                for extra_flag in ((), ("--mock",)):
                    with self.subTest(run_dir_target=fname, extra_flag=extra_flag):
                        if call_log.exists():
                            call_log.unlink()
                        out_dir = root / f"out_dir_{fname.replace('.', '_')}_{'mock' if extra_flag else 'real'}"
                        bad_dir = out_dir / fname
                        bad_dir.mkdir(parents=True)
                        sentinel = bad_dir / "keep.txt"
                        sentinel.write_bytes(f"KEEP_{fname}\n".encode("utf-8"))

                        argv = [
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(out_dir),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--grm-bin", str(spy_grm), "--fail-missing",
                            *extra_flag,
                        ]
                        proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                        self.assertEqual(proc.returncode, 1, (proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr)
                        self.assertNotIn("Traceback", proc.stdout)
                        err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                        self.assertEqual(len(err_lines), 1, proc.stderr)
                        self.assertEqual(
                            runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                            [],
                            proc.stderr,
                        )
                        self.assertFalse((out_dir / "work").exists(), f"work/ was created for {fname}")
                        self.assertFalse(call_log.exists(), f"stub binary ran despite real dir at {fname}")
                        self.assertFalse((out_dir / other_name).exists())
                        self.assertTrue(bad_dir.is_dir() and not bad_dir.is_symlink())
                        self.assertEqual(sentinel.read_bytes(), f"KEEP_{fname}\n".encode("utf-8"))

            # Part C: post-loop OSError / IsADirectoryError from write_bench_outputs in _cmd_run.
            post_out = root / "out_post_write_err"
            stdout_buf = io.StringIO()
            stderr_buf = io.StringIO()
            with mock.patch.object(
                cli.runners,
                "write_bench_outputs",
                side_effect=IsADirectoryError(errno.EISDIR, "Is a directory", str(post_out / "bench.json")),
            ):
                with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
                    rc_post = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(post_out),
                        "--workloads", "T1", "--tools", "grm", "--k", "21", "--dry-run",
                    ])
            self.assertEqual(rc_post, 1)
            self.assertNotIn("Traceback", stderr_buf.getvalue())
            self.assertEqual(len([ln for ln in stderr_buf.getvalue().splitlines() if ln.strip()]), 1)

            # Part D (Dir_cli_outputs): real directory at verify-parity, plan, summarize outputs.
            clean_out = root / "clean_mock_for_sum"
            p_clean = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(clean_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                ],
                isolated=iso,
            )
            self.assertEqual(p_clean.returncode, 0, p_clean.stderr)
            clean_bench = clean_out / "bench.json"

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r149.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            cli_dir_cases = (
                (
                    "verify-parity --json-out",
                    root / "dir_vp_json",
                    lambda d: [
                        "verify-parity", "--mode", "set", "--k", "21",
                        "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                        "--json-out", str(d),
                    ],
                ),
                (
                    "plan --json-out",
                    root / "dir_plan_json",
                    lambda d: [
                        "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_out_dir"),
                        "--workloads", "T1", "--tools", "grm", "--k", "21",
                        "--json-out", str(d),
                    ],
                ),
                (
                    "summarize --tsv-out",
                    root / "dir_sum_tsv",
                    lambda d: [
                        "summarize", "--inputs", str(clean_bench), "--include-mock",
                        "--tsv-out", str(d),
                    ],
                ),
                (
                    "summarize --md-out",
                    root / "dir_sum_md",
                    lambda d: [
                        "summarize", "--inputs", str(clean_bench), "--include-mock",
                        "--md-out", str(d),
                    ],
                ),
            )
            for label, target_dir, build_argv in cli_dir_cases:
                with self.subTest(cli_output=label):
                    target_dir.mkdir(parents=True)
                    keep = target_dir / "keep.txt"
                    keep.write_bytes(b"KEEP_CLI_DIR\n")
                    proc = common.run_guarded_cli_subprocess(build_argv(target_dir), isolated=iso)
                    self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                    self.assertNotIn("Traceback", proc.stderr)
                    self.assertNotIn("Traceback", proc.stdout)
                    err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                    self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                    self.assertTrue(target_dir.is_dir() and not target_dir.is_symlink())
                    self.assertEqual(keep.read_bytes(), b"KEEP_CLI_DIR\n")

            # summarize with valid --tsv-out and directory --md-out refuses without writing --tsv-out.
            untouched_tsv = root / "untouched_sum.tsv"
            proc_pair = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(clean_bench), "--include-mock",
                    "--tsv-out", str(untouched_tsv), "--md-out", str(root / "dir_sum_md"),
                ],
                isolated=iso,
            )
            self.assertEqual(proc_pair.returncode, 1, proc_pair.stderr)
            self.assertNotIn("Traceback", proc_pair.stderr)
            self.assertEqual(len([ln for ln in proc_pair.stderr.splitlines() if ln.strip()]), 1)
            self.assertFalse(untouched_tsv.exists())

    def test_atomic_write_bytes_and_bench_outputs_honor_umask_not_0600(self):
        # Ruling 149 Item 5 (kills Umask_0600): _atomic_write_bytes and write_bench_outputs create
        # files with mode 0o666 & ~umask (0o644 under umask 0o022 and 0o640 under umask 0o027;
        # never 0o600 under umask 0o022 or 0o027, whereas umask 0o077 yields 0o600).
        if os.name != "posix":
            print(
                "skip: umask permission check requires POSIX filesystem modes",
                file=sys.stderr,
                flush=True,
            )
            return

        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_umask"
            manifest = self._make_cohort(
                cdir, seed=715, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            plan = runners.build_command_plan(
                "grm", "T1", cdir, root / "work_umask", k=21, cohort_manifest=manifest
            )
            rec = runners.execute_case(plan, manifest, cdir, mode="mock")
            report = runners.build_bench_report([rec], manifest, strict_hygiene=True)

            orig_umask = os.umask(0o022)
            try:
                for mask_val, expected_mode in ((0o022, 0o644), (0o027, 0o640)):
                    with self.subTest(umask=oct(mask_val)):
                        os.umask(mask_val)
                        direct_path = root / f"atomic_{mask_val:03o}.txt"
                        runners._atomic_write_bytes(direct_path, b"umask check\n")
                        direct_mode = direct_path.stat().st_mode & 0o777
                        self.assertEqual(direct_mode, expected_mode, oct(direct_mode))
                        self.assertNotEqual(direct_mode, 0o600)

                        out_dir = root / f"bench_out_{mask_val:03o}"
                        jpath, tpath = runners.write_bench_outputs(out_dir, report, strict_hygiene=True)
                        j_mode = jpath.stat().st_mode & 0o777
                        t_mode = tpath.stat().st_mode & 0o777
                        self.assertEqual(j_mode, expected_mode, oct(j_mode))
                        self.assertEqual(t_mode, expected_mode, oct(t_mode))
                        self.assertNotEqual(j_mode, 0o600)
                        self.assertNotEqual(t_mode, 0o600)
            finally:
                os.umask(orig_umask)

            restored = os.umask(orig_umask)
            os.umask(restored)
            self.assertEqual(restored, orig_umask)

    def test_unsearchable_mode_000_dir_exits_1_with_one_line_and_no_traceback(self):
        # Ruling 152 item 3 (kills Unsearchable_no_try): CLI file outputs (plan --json-out,
        # verify-parity --json-out, summarize --tsv-out, summarize --md-out) and run --out-dir
        # placed under a mode 0o000 unsearchable directory exit 1 with 1 non-empty stderr line
        # and no traceback.
        if os.name != "posix" or (hasattr(os, "geteuid") and os.geteuid() == 0):
            print(
                "skip: mode 0o000 unsearchable directory check requires non-root POSIX",
                file=sys.stderr,
                flush=True,
            )
            return

        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r152_mode000"
            manifest = self._make_cohort(
                cdir, seed=716, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            clean_out = root / "clean_mock_mode000"
            p_clean = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(clean_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                ],
                isolated=iso,
            )
            self.assertEqual(p_clean.returncode, 0, p_clean.stderr)
            clean_bench = clean_out / "bench.json"

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r152_mode000.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            call_log = root / "spy_mode000_calls.log"
            spy_grm = _write_exec_script(
                root / "bin" / "spy_grm_mode000",
                f"""import sys
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.exit(0)
""",
            )

            locked_dir = root / "locked_000"
            locked_sub = locked_dir / "sub_out"
            locked_sub.mkdir(parents=True)
            os.chmod(locked_dir, 0o000)
            try:
                cases = (
                    (
                        "plan --json-out",
                        [
                            "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_work_dir"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--json-out", str(locked_dir / "plan.json"),
                        ],
                    ),
                    (
                        "verify-parity --json-out",
                        [
                            "verify-parity", "--mode", "set", "--k", "21",
                            "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                            "--json-out", str(locked_dir / "parity.json"),
                        ],
                    ),
                    (
                        "summarize --tsv-out",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--tsv-out", str(locked_dir / "summary.tsv"),
                        ],
                    ),
                    (
                        "summarize --md-out",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--md-out", str(locked_dir / "summary.md"),
                        ],
                    ),
                    (
                        "run --out-dir sub_out under mode 000",
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(locked_sub),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--grm-bin", str(spy_grm), "--fail-missing",
                        ],
                    ),
                    (
                        "run --out-dir fresh sub under mode 000",
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(locked_dir / "new_sub"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                        ],
                    ),
                    (
                        "run --out-dir mode 000 directly",
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(locked_dir),
                            "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                        ],
                    ),
                )
                for label, argv in cases:
                    with self.subTest(case=label):
                        proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                        self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr, label)
                        self.assertNotIn("Traceback", proc.stdout, label)
                        err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                        self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                        self.assertEqual(
                            runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                            [],
                            (label, proc.stderr),
                        )
                self.assertFalse(call_log.exists(), "spy_grm ran despite unsearchable mode 0o000 out_dir")
            finally:
                for restore_dir in (locked_dir, locked_sub):
                    try:
                        os.chmod(restore_dir, 0o755)
                    except FileNotFoundError:
                        pass

    def test_readonly_output_dirs_fail_with_one_line_and_no_traceback(self):
        # Ruling 152 item 4 (kills Run_catch_only_isdir, Cli_catch_only_isdir, Cli_no_except,
        # VerifyParity_exit0, Plan_exit0, SummarizeMd_exit0): real chmod 0o555 read-only run
        # out_dir and CLI output parent dirs exit 1 with 1 non-empty stderr line and no traceback.
        if os.name != "posix" or (hasattr(os, "geteuid") and os.geteuid() == 0):
            print(
                "skip: read-only directory write-error check requires non-root POSIX",
                file=sys.stderr,
                flush=True,
            )
            return

        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r152_ro"
            manifest = self._make_cohort(
                cdir, seed=717, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            clean_out = root / "clean_mock_ro"
            p_clean = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(clean_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                ],
                isolated=iso,
            )
            self.assertEqual(p_clean.returncode, 0, p_clean.stderr)
            clean_bench = clean_out / "bench.json"

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r152_ro.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            # Part A: run with a real chmod 0o555 read-only out_dir exercises write_bench_outputs
            # PermissionError in _cmd_run (kills Run_catch_only_isdir).
            ro_run_dir = root / "ro_run_out"
            ro_run_dir.mkdir(parents=True)
            os.chmod(ro_run_dir, 0o555)
            try:
                for mode_flag in ("--mock", "--dry-run"):
                    with self.subTest(run_ro_mode=mode_flag):
                        proc = common.run_guarded_cli_subprocess(
                            [
                                "run", "--cohort-dir", str(cdir), "--out-dir", str(ro_run_dir),
                                "--workloads", "T1", "--tools", "grm", "--k", "21", mode_flag,
                            ],
                            isolated=iso,
                        )
                        self.assertEqual(proc.returncode, 1, (mode_flag, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr, mode_flag)
                        self.assertNotIn("Traceback", proc.stdout, mode_flag)
                        err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                        self.assertEqual(len(err_lines), 1, (mode_flag, proc.stderr))
                        self.assertFalse((ro_run_dir / "bench.json").exists())
                        self.assertFalse((ro_run_dir / "summary.tsv").exists())
                        self.assertEqual(
                            runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                            [],
                            (mode_flag, proc.stderr),
                        )
            finally:
                try:
                    os.chmod(ro_run_dir, 0o755)
                except FileNotFoundError:
                    pass

            # Part B: each of the 4 CLI outputs under a real chmod 0o555 read-only parent dir
            # (kills Cli_catch_only_isdir, Cli_no_except, VerifyParity_exit0, Plan_exit0, SummarizeMd_exit0).
            ro_cli_parent = root / "ro_cli_parent"
            ro_cli_parent.mkdir(parents=True)
            os.chmod(ro_cli_parent, 0o555)
            try:
                cli_ro_cases = (
                    (
                        "verify-parity --json-out",
                        ro_cli_parent / "parity.json",
                        [
                            "verify-parity", "--mode", "set", "--k", "21",
                            "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                            "--json-out", str(ro_cli_parent / "parity.json"),
                        ],
                    ),
                    (
                        "plan --json-out",
                        ro_cli_parent / "plan.json",
                        [
                            "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_ro_work"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--json-out", str(ro_cli_parent / "plan.json"),
                        ],
                    ),
                    (
                        "summarize --tsv-out",
                        ro_cli_parent / "summary.tsv",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--tsv-out", str(ro_cli_parent / "summary.tsv"),
                        ],
                    ),
                    (
                        "summarize --md-out",
                        ro_cli_parent / "summary.md",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--md-out", str(ro_cli_parent / "summary.md"),
                        ],
                    ),
                )
                for label, target_file, argv in cli_ro_cases:
                    with self.subTest(cli_ro_output=label):
                        proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                        self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr, label)
                        self.assertNotIn("Traceback", proc.stdout, label)
                        err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                        self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                        self.assertFalse(target_file.exists(), label)
                        self.assertEqual(list(ro_cli_parent.iterdir()), [], label)
                        self.assertEqual(
                            runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                            [],
                            (label, proc.stderr),
                        )
            finally:
                try:
                    os.chmod(ro_cli_parent, 0o755)
                except FileNotFoundError:
                    pass

    def test_cli_outputs_create_new_nested_parent_directories(self):
        # Ruling 152 item 4 (kills Cli_no_mkdir): verify-parity, plan, summarize --tsv-out,
        # and summarize --md-out create non-existent nested parent directories, exit 0, and
        # write valid output files.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r152_newparent"
            manifest = self._make_cohort(
                cdir, seed=718, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            clean_out = root / "clean_mock_newparent"
            p_clean = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(clean_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                ],
                isolated=iso,
            )
            self.assertEqual(p_clean.returncode, 0, p_clean.stderr)
            clean_bench = clean_out / "bench.json"

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r152_newparent.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            vp_out = root / "fresh_vp" / "nested" / "parity.json"
            self.assertFalse(vp_out.parent.exists())
            p_vp = common.run_guarded_cli_subprocess(
                [
                    "verify-parity", "--mode", "set", "--k", "21",
                    "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                    "--json-out", str(vp_out),
                ],
                isolated=iso,
            )
            self.assertEqual(p_vp.returncode, 0, (p_vp.stdout, p_vp.stderr))
            self.assertNotIn("Traceback", p_vp.stderr)
            self.assertTrue(vp_out.is_file())
            vp_doc = runners.loads_strict_json(vp_out.read_text(encoding="utf-8"))
            self.assertEqual(vp_doc["mode"], "set")
            self.assertTrue(vp_doc["ok"])

            plan_out = root / "fresh_plan" / "nested" / "plan.json"
            self.assertFalse(plan_out.parent.exists())
            p_plan = common.run_guarded_cli_subprocess(
                [
                    "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_fresh_work"),
                    "--workloads", "T1", "--tools", "grm", "--k", "21",
                    "--json-out", str(plan_out),
                ],
                isolated=iso,
            )
            self.assertEqual(p_plan.returncode, 0, (p_plan.stdout, p_plan.stderr))
            self.assertNotIn("Traceback", p_plan.stderr)
            self.assertTrue(plan_out.is_file())
            plan_doc = runners.loads_strict_json(plan_out.read_text(encoding="utf-8"))
            self.assertEqual(plan_doc["format"], "grm-kmer-bench-plan-v1")
            self.assertEqual(len(plan_doc["cases"]), 1)

            tsv_out = root / "fresh_sum_tsv" / "nested" / "summary.tsv"
            self.assertFalse(tsv_out.parent.exists())
            p_tsv = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(clean_bench), "--include-mock",
                    "--tsv-out", str(tsv_out),
                ],
                isolated=iso,
            )
            self.assertEqual(p_tsv.returncode, 0, (p_tsv.stdout, p_tsv.stderr))
            self.assertNotIn("Traceback", p_tsv.stderr)
            self.assertTrue(tsv_out.is_file())
            tsv_text = tsv_out.read_text(encoding="utf-8")
            tsv_lines = tsv_text.splitlines()
            self.assertEqual(len(tsv_lines), 2)
            self.assertEqual(tsv_lines[0], "\t".join(runners.TSV_COLUMNS))
            self.assertEqual(runners.scan_tsv_for_leaks(tsv_text, forbidden_ids=cohort_ids), [])

            md_out = root / "fresh_sum_md" / "nested" / "summary.md"
            self.assertFalse(md_out.parent.exists())
            p_md = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(clean_bench), "--include-mock",
                    "--md-out", str(md_out),
                ],
                isolated=iso,
            )
            self.assertEqual(p_md.returncode, 0, (p_md.stdout, p_md.stderr))
            self.assertNotIn("Traceback", p_md.stderr)
            self.assertTrue(md_out.is_file())
            md_text = md_out.read_text(encoding="utf-8")
            self.assertIn("| Workload | Tool | Variant | Mode | Status |", md_text)
            self.assertIn("| T1 | `grm` | `default` |", md_text)
            self.assertEqual(runners.scan_markdown_for_leaks(md_text, forbidden_ids=cohort_ids), [])

    def test_output_below_plain_file_exits_1_with_one_line_and_no_traceback(self):
        # Ruling 153 item 1a (kills WriteCli_only_perm_isdir, SummarizeTsv_exit0): passing output
        # paths below an existing plain file (both blocker/out.json and blocker/sub/out.json)
        # across all 4 CLI outputs and run --out-dir blocker/sub exits 1 with 1 non-empty stderr
        # line, no traceback, and leaves the blocker file unchanged.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r153_blocker"
            manifest = self._make_cohort(
                cdir, seed=719, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            clean_out = root / "clean_mock_blocker"
            p_clean = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(clean_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                ],
                isolated=iso,
            )
            self.assertEqual(p_clean.returncode, 0, p_clean.stderr)
            clean_bench = clean_out / "bench.json"

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r153_blocker.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            blocker = root / "plain_blocker"
            sentinel = b"PLAIN_BLOCKER_KEEP\n"
            blocker.write_bytes(sentinel)

            cli_targets = (
                ("direct", blocker / "out.json"),
                ("nested", blocker / "sub" / "out.json"),
            )
            for depth_label, target_path in cli_targets:
                cli_cases = (
                    (
                        f"plan --json-out ({depth_label})",
                        [
                            "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_blocker_work"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--json-out", str(target_path),
                        ],
                    ),
                    (
                        f"verify-parity --json-out ({depth_label})",
                        [
                            "verify-parity", "--mode", "set", "--k", "21",
                            "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                            "--json-out", str(target_path),
                        ],
                    ),
                    (
                        f"summarize --tsv-out ({depth_label})",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--tsv-out", str(target_path),
                        ],
                    ),
                    (
                        f"summarize --md-out ({depth_label})",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--md-out", str(target_path),
                        ],
                    ),
                )
                for label, argv in cli_cases:
                    with self.subTest(case=label):
                        proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                        self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr, label)
                        self.assertNotIn("Traceback", proc.stdout, label)
                        err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                        self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                        self.assertIn("cannot write output file", err_lines[0], label)
                        self.assertEqual(
                            runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                            [],
                            (label, proc.stderr),
                        )
                        self.assertTrue(blocker.is_file() and not blocker.is_symlink(), label)
                        self.assertEqual(blocker.read_bytes(), sentinel, label)

            for mode_flag in ("--mock", "--dry-run"):
                label = f"run {mode_flag} --out-dir blocker/sub"
                with self.subTest(case=label):
                    proc = common.run_guarded_cli_subprocess(
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", str(blocker / "sub"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21", mode_flag,
                        ],
                        isolated=iso,
                    )
                    self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                    self.assertNotIn("Traceback", proc.stderr, label)
                    self.assertNotIn("Traceback", proc.stdout, label)
                    err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                    self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                    self.assertIn("cannot write benchmark outputs", err_lines[0], label)
                    self.assertEqual(
                        runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                        [],
                        (label, proc.stderr),
                    )
                    self.assertTrue(blocker.is_file() and not blocker.is_symlink(), label)
                    self.assertEqual(blocker.read_bytes(), sentinel, label)

    def test_overlong_output_name_exits_1_with_one_line_and_no_traceback(self):
        # Ruling 153 item 1b (kills CheckNotDir_only_perm, WriteCli_only_perm_isdir,
        # SummarizeTsv_exit0): 300-byte path components fail cleanly inside _check_not_real_dir
        # (and run --out-dir inspection), and 250-byte filenames pass is_symlink() but fail
        # ENAMETOOLONG inside _write_cli_file / _atomic_write_bytes mkstemp, exiting 1 with
        # 1 non-empty stderr line and no traceback.
        if os.name != "posix":
            print(
                "skip: ENAMETOOLONG path length check requires POSIX NAME_MAX=255",
                file=sys.stderr,
                flush=True,
            )
            return

        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r153_longname"
            manifest = self._make_cohort(
                cdir, seed=720, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            clean_out = root / "clean_mock_longname"
            p_clean = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(clean_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                ],
                isolated=iso,
            )
            self.assertEqual(p_clean.returncode, 0, p_clean.stderr)
            clean_bench = clean_out / "bench.json"

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r153_longname.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            call_log = root / "spy_longname_calls.log"
            spy_grm = _write_exec_script(
                root / "bin" / "spy_grm_longname",
                f"""import sys
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.exit(0)
""",
            )

            name_300 = "x" * 300
            name_250 = "x" * 250
            self.assertEqual(len(name_300.encode("utf-8")), 300)
            self.assertEqual(len(name_250.encode("utf-8")), 250)

            out_stage = root / "longname_stage"
            out_stage.mkdir()

            # Part A: 300-byte component (both parent dir and leaf) fails inside _check_not_real_dir.
            for path_label, target_path in (
                ("300_parent", out_stage / name_300 / "out.json"),
                ("300_leaf", out_stage / name_300),
            ):
                cli_300_cases = (
                    (
                        f"plan --json-out ({path_label})",
                        [
                            "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_300_work"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--json-out", str(target_path),
                        ],
                    ),
                    (
                        f"verify-parity --json-out ({path_label})",
                        [
                            "verify-parity", "--mode", "set", "--k", "21",
                            "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                            "--json-out", str(target_path),
                        ],
                    ),
                    (
                        f"summarize --tsv-out ({path_label})",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--tsv-out", str(target_path),
                        ],
                    ),
                    (
                        f"summarize --md-out ({path_label})",
                        [
                            "summarize", "--inputs", str(clean_bench), "--include-mock",
                            "--md-out", str(target_path),
                        ],
                    ),
                )
                for label, argv in cli_300_cases:
                    with self.subTest(case=label):
                        proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                        self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr, label)
                        self.assertNotIn("Traceback", proc.stdout, label)
                        err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                        self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                        self.assertIn("cannot inspect output path", err_lines[0], label)
                        self.assertEqual(
                            runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                            [],
                            (label, proc.stderr),
                        )

            run_300_cases = (
                (
                    "run --mock 300_leaf",
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_stage / name_300),
                        "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                    ],
                ),
                (
                    "run --dry-run 300_parent",
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_stage / name_300 / "sub"),
                        "--workloads", "T1", "--tools", "grm", "--k", "21", "--dry-run",
                    ],
                ),
                (
                    "run spy_grm 300_leaf",
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_stage / name_300),
                        "--workloads", "T1", "--tools", "grm", "--k", "21",
                        "--grm-bin", str(spy_grm), "--fail-missing",
                    ],
                ),
            )
            for label, argv in run_300_cases:
                with self.subTest(case=label):
                    proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                    self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                    self.assertNotIn("Traceback", proc.stderr, label)
                    self.assertNotIn("Traceback", proc.stdout, label)
                    err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                    self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                    self.assertIn("cannot inspect output path", err_lines[0], label)
                    self.assertEqual(
                        runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                        [],
                        (label, proc.stderr),
                    )
            self.assertFalse(call_log.exists(), "spy_grm ran despite 300-byte out_dir")

            # Part B: 250-byte filename passes is_symlink() (250 <= 255) and triggers ENAMETOOLONG
            # in _write_cli_file / _atomic_write_bytes mkstemp (prefix + random + .tmp > 255 bytes).
            target_250 = out_stage / name_250
            self.assertFalse(target_250.is_symlink())
            self.assertFalse(target_250.is_dir())
            cli_250_cases = (
                (
                    "plan --json-out (250_leaf)",
                    [
                        "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_250_work"),
                        "--workloads", "T1", "--tools", "grm", "--k", "21",
                        "--json-out", str(target_250),
                    ],
                ),
                (
                    "verify-parity --json-out (250_leaf)",
                    [
                        "verify-parity", "--mode", "set", "--k", "21",
                        "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                        "--json-out", str(target_250),
                    ],
                ),
                (
                    "summarize --tsv-out (250_leaf)",
                    [
                        "summarize", "--inputs", str(clean_bench), "--include-mock",
                        "--tsv-out", str(target_250),
                    ],
                ),
                (
                    "summarize --md-out (250_leaf)",
                    [
                        "summarize", "--inputs", str(clean_bench), "--include-mock",
                        "--md-out", str(target_250),
                    ],
                ),
            )
            for label, argv in cli_250_cases:
                with self.subTest(case=label):
                    proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                    self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                    self.assertNotIn("Traceback", proc.stderr, label)
                    self.assertNotIn("Traceback", proc.stdout, label)
                    err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                    self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                    self.assertIn("cannot write output file", err_lines[0], label)
                    self.assertEqual(
                        runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                        [],
                        (label, proc.stderr),
                    )
            self.assertEqual(list(out_stage.iterdir()), [])

    def test_run_relative_out_dir_from_deleted_cwd_exits_1_with_one_line_and_no_traceback(self):
        # Ruling 153 item 1c (kills RunResolve_no_try, RunResolve_only_perm, RunResolve_exit0):
        # running CLI `run` with a relative --out-dir from a deleted working directory catches
        # FileNotFoundError from Path("rel_out").resolve(), prints 1 stderr line, exits 1,
        # produces no traceback, and runs no benchmark commands.
        if os.name != "posix":
            print(
                "skip: deleted working directory check requires POSIX",
                file=sys.stderr,
                flush=True,
            )
            return

        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = (root / "cohort_r153_delcwd").resolve()
            manifest = self._make_cohort(
                cdir, seed=721, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            call_log = (root / "spy_delcwd_calls.log").resolve()
            spy_grm = _write_exec_script(
                (root / "bin" / "spy_grm_delcwd").resolve(),
                f"""import sys
with open({str(call_log)!r}, 'a', encoding='utf-8') as lf:
    lf.write(' '.join(sys.argv[1:]) + '\\n')
sys.exit(0)
""",
            )

            victim_dir = root / "victim_cwd"
            victim_dir.mkdir()
            old_cwd_fd = os.open(".", os.O_RDONLY)
            try:
                os.chdir(victim_dir)
                victim_dir.rmdir()
                cases = (
                    (
                        "run --mock relative out_dir",
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", "rel_out",
                            "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                        ],
                    ),
                    (
                        "run --dry-run relative out_dir",
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", "rel_out",
                            "--workloads", "T1", "--tools", "grm", "--k", "21", "--dry-run",
                        ],
                    ),
                    (
                        "run spy_grm relative out_dir",
                        [
                            "run", "--cohort-dir", str(cdir), "--out-dir", "rel_out",
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--grm-bin", str(spy_grm), "--fail-missing",
                        ],
                    ),
                )
                for label, argv in cases:
                    with self.subTest(case=label):
                        proc = common.run_guarded_cli_subprocess(argv, isolated=iso)
                        self.assertEqual(proc.returncode, 1, (label, proc.stdout, proc.stderr))
                        self.assertNotIn("Traceback", proc.stderr, label)
                        self.assertNotIn("Traceback", proc.stdout, label)
                        err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                        self.assertEqual(len(err_lines), 1, (label, proc.stderr))
                        self.assertIn("cannot inspect output path", err_lines[0], label)
                        self.assertEqual(
                            runners.scan_for_leaks(proc.stderr, forbidden_ids=cohort_ids),
                            [],
                            (label, proc.stderr),
                        )
            finally:
                os.fchdir(old_cwd_fd)
                os.close(old_cwd_fd)

            self.assertFalse(call_log.exists(), "spy_grm ran despite deleted cwd on relative out_dir")

    def test_run_and_write_bench_outputs_create_two_level_nested_out_dir(self):
        # Ruling 153 item 2 (kills WriteBench_no_mkdir, WriteBench_parents_false): CLI run (--mock
        # and --dry-run) and direct runners.write_bench_outputs create an output directory 2 new
        # levels deep and write valid bench.json and summary.tsv outputs.
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r153_nested"
            manifest = self._make_cohort(
                cdir, seed=722, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            def _assert_valid_outputs(out_dir: pathlib.Path, expected_mode: str) -> None:
                jpath = out_dir / "bench.json"
                tpath = out_dir / "summary.tsv"
                self.assertTrue(jpath.is_file(), f"missing {jpath}")
                self.assertTrue(tpath.is_file(), f"missing {tpath}")
                doc = runners.loads_strict_json(jpath.read_text(encoding="utf-8"))
                self.assertEqual(doc["format"], runners.BENCH_FORMAT)
                self.assertEqual(len(doc["results"]), 1)
                self.assertEqual(doc["results"][0]["mode"], expected_mode)
                self.assertEqual(runners.scan_json_for_leaks(doc, forbidden_ids=cohort_ids), [])
                tsv_text = tpath.read_text(encoding="utf-8")
                tsv_lines = tsv_text.splitlines()
                self.assertEqual(len(tsv_lines), 2)
                self.assertEqual(tsv_lines[0], "\t".join(runners.TSV_COLUMNS))
                self.assertEqual(runners.scan_tsv_for_leaks(tsv_text, forbidden_ids=cohort_ids), [])

            # Part A: CLI run --mock with 2 new directory levels.
            mock_out = root / "nested_a" / "nested_b"
            self.assertFalse(mock_out.parent.exists())
            p_mock = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(mock_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                ],
                isolated=iso,
            )
            self.assertEqual(p_mock.returncode, 0, (p_mock.stdout, p_mock.stderr))
            self.assertNotIn("Traceback", p_mock.stderr)
            _assert_valid_outputs(mock_out, "mock_self_check")

            # Part B: CLI run --dry-run with 2 new directory levels (execute_case does not create work/).
            dry_out = root / "dry_a" / "dry_b"
            self.assertFalse(dry_out.parent.exists())
            p_dry = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(cdir), "--out-dir", str(dry_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "21", "--dry-run",
                ],
                isolated=iso,
            )
            self.assertEqual(p_dry.returncode, 0, (p_dry.stdout, p_dry.stderr))
            self.assertNotIn("Traceback", p_dry.stderr)
            self.assertFalse((dry_out / "work").exists())
            _assert_valid_outputs(dry_out, "dry_run")

            # Part C: Direct runners.write_bench_outputs with 2 new directory levels.
            plan = runners.build_command_plan(
                "grm", "T1", cdir, root / "direct_work", k=21, cohort_manifest=manifest
            )
            rec = runners.execute_case(plan, manifest, cdir, mode="dry-run")
            report = runners.build_bench_report(
                [rec], manifest, strict_hygiene=True, forbidden_ids=cohort_ids
            )
            direct_out = root / "direct_a" / "direct_b"
            self.assertFalse(direct_out.parent.exists())
            jpath, tpath = runners.write_bench_outputs(
                direct_out, report, strict_hygiene=True, forbidden_ids=cohort_ids
            )
            self.assertEqual(jpath, direct_out / "bench.json")
            self.assertEqual(tpath, direct_out / "summary.tsv")
            _assert_valid_outputs(direct_out, "dry_run")

    def test_atomic_writes_use_target_parent_dir_and_clean_up_tmp_on_replace_failure(self):
        # Ruling 153 item 3a (kills Mkstemp_no_dir, AtomicWrite_leak_tmp): every mkstemp call
        # during _atomic_write_bytes, all 4 CLI outputs (_write_cli_file), and write_bench_outputs
        # passes an explicit dir resolving to target.parent (never None or system /tmp), and an
        # os.replace failure removes the sibling .tmp file without leaving leftovers.
        self.assertIs(cli.runners, runners)
        self.assertIs(runners.tempfile, tempfile)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r153_place"
            manifest = self._make_cohort(
                cdir, seed=723, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            plan = runners.build_command_plan(
                "grm", "T1", cdir, root / "work_place", k=21, cohort_manifest=manifest
            )
            rec = runners.execute_case(plan, manifest, cdir, mode="mock")
            report = runners.build_bench_report(
                [rec], manifest, strict_hygiene=True, forbidden_ids=cohort_ids
            )
            seed_bench_dir = root / "seed_bench"
            seed_bench_json, _ = runners.write_bench_outputs(
                seed_bench_dir, report, strict_hygiene=True, forbidden_ids=cohort_ids
            )

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r153_place.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            real_mkstemp = tempfile.mkstemp
            recorded = []

            def _spy_mkstemp(*args, **kwargs):
                dir_arg = kwargs.get("dir", args[2] if len(args) >= 3 else None)
                prefix_arg = kwargs.get("prefix", args[1] if len(args) >= 2 else None)
                fd, tmp_name = real_mkstemp(*args, **kwargs)
                recorded.append((dir_arg, prefix_arg, tmp_name))
                return fd, tmp_name

            with mock.patch.object(runners.tempfile, "mkstemp", side_effect=_spy_mkstemp):
                # 1. Direct _atomic_write_bytes.
                direct_dir = root / "place_direct"
                direct_dir.mkdir()
                direct_target = direct_dir / "direct.dat"
                recorded.clear()
                runners._atomic_write_bytes(direct_target, b"direct payload\n")
                self.assertEqual(len(recorded), 1)
                dir_arg, prefix_arg, tmp_name = recorded[0]
                self.assertIsNotNone(dir_arg)
                self.assertEqual(pathlib.Path(dir_arg).resolve(), direct_target.parent.resolve())
                self.assertEqual(pathlib.Path(tmp_name).parent.resolve(), direct_target.parent.resolve())
                self.assertEqual(prefix_arg, ".direct.dat.")
                self.assertEqual(direct_target.read_bytes(), b"direct payload\n")
                self.assertEqual(list(direct_dir.iterdir()), [direct_target])

                # 2. All 4 CLI outputs via _write_cli_file.
                cli_place_cases = (
                    (
                        "plan --json-out",
                        root / "place_plan" / "plan.json",
                        [
                            "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "plan_place_work"),
                            "--workloads", "T1", "--tools", "grm", "--k", "21",
                            "--json-out", str(root / "place_plan" / "plan.json"),
                        ],
                    ),
                    (
                        "verify-parity --json-out",
                        root / "place_vp" / "parity.json",
                        [
                            "verify-parity", "--mode", "set", "--k", "21",
                            "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                            "--json-out", str(root / "place_vp" / "parity.json"),
                        ],
                    ),
                    (
                        "summarize --tsv-out",
                        root / "place_sum_tsv" / "summary.tsv",
                        [
                            "summarize", "--inputs", str(seed_bench_json), "--include-mock",
                            "--tsv-out", str(root / "place_sum_tsv" / "summary.tsv"),
                        ],
                    ),
                    (
                        "summarize --md-out",
                        root / "place_sum_md" / "summary.md",
                        [
                            "summarize", "--inputs", str(seed_bench_json), "--include-mock",
                            "--md-out", str(root / "place_sum_md" / "summary.md"),
                        ],
                    ),
                )
                for label, target_path, argv in cli_place_cases:
                    with self.subTest(cli_place=label):
                        recorded.clear()
                        stdout_buf = io.StringIO()
                        stderr_buf = io.StringIO()
                        with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
                            rc = cli.main(argv)
                        self.assertEqual(rc, 0, (label, stdout_buf.getvalue(), stderr_buf.getvalue()))
                        self.assertEqual(len(recorded), 1, label)
                        dir_arg, prefix_arg, tmp_name = recorded[0]
                        self.assertIsNotNone(dir_arg, label)
                        self.assertEqual(pathlib.Path(dir_arg).resolve(), target_path.parent.resolve(), label)
                        self.assertEqual(pathlib.Path(tmp_name).parent.resolve(), target_path.parent.resolve(), label)
                        self.assertEqual(prefix_arg, f".{target_path.name}.", label)
                        self.assertEqual(list(target_path.parent.iterdir()), [target_path], label)

                # 3. runners.write_bench_outputs (bench.json then summary.tsv).
                bench_place_dir = root / "place_bench_out"
                recorded.clear()
                jpath, tpath = runners.write_bench_outputs(
                    bench_place_dir, report, strict_hygiene=True, forbidden_ids=cohort_ids
                )
                self.assertEqual(len(recorded), 2)
                self.assertEqual([r[1] for r in recorded], [".bench.json.", ".summary.tsv."])
                for idx, expected_target in enumerate((jpath, tpath)):
                    dir_arg, _prefix_arg, tmp_name = recorded[idx]
                    self.assertIsNotNone(dir_arg)
                    self.assertEqual(pathlib.Path(dir_arg).resolve(), bench_place_dir.resolve())
                    self.assertEqual(pathlib.Path(tmp_name).parent.resolve(), bench_place_dir.resolve())
                self.assertEqual(sorted(bench_place_dir.iterdir()), sorted([jpath, tpath]))

            # 4. os.replace failure leaves zero .tmp siblings behind (for both new and existing target).
            leak_new_dir = root / "place_replace_fail_new"
            leak_new_dir.mkdir()
            with mock.patch.object(
                runners.os,
                "replace",
                side_effect=OSError(errno.EIO, "simulated replace failure"),
            ):
                with self.assertRaises(OSError):
                    runners._atomic_write_bytes(leak_new_dir / "new_target.json", b"payload\n")
            self.assertEqual(list(leak_new_dir.iterdir()), [])

            leak_keep_dir = root / "place_replace_fail_existing"
            leak_keep_dir.mkdir()
            existing_target = leak_keep_dir / "keep_target.json"
            existing_target.write_bytes(b"KEEP_EXISTING\n")
            with mock.patch.object(
                runners.os,
                "replace",
                side_effect=OSError(errno.EIO, "simulated replace failure"),
            ):
                with self.assertRaises(OSError):
                    runners._atomic_write_bytes(existing_target, b"NEW_PAYLOAD\n")
            self.assertEqual(list(leak_keep_dir.iterdir()), [existing_target])
            self.assertEqual(existing_target.read_bytes(), b"KEEP_EXISTING\n")

    def test_bench_json_write_failure_leaves_summary_tsv_unchanged_and_cli_error_order(self):
        # Ruling 153 items 3b & 3c (kills WriteBench_swap_order, FormatOneLine_keep_newlines,
        # SummarizeTsv_exit0): failing the bench.json write leaves a pre-existing summary.tsv
        # unchanged (both directly and via cli.main run), multi-line OSError messages collapse
        # to 1 stderr line, and summarize --tsv-out <fail> --md-out <ok> exits 1 without writing
        # or modifying --md-out.
        self.assertIs(cli.runners, runners)
        iso = bool(sys.flags.isolated)
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            cdir = root / "cohort_r153_order"
            manifest = self._make_cohort(
                cdir, seed=724, n_genomes=2, k=21, core_len=240, n_core_contigs=2,
                n_accessory_genes=1, accessory_len=80, n_plasmids=0, generate_reads=False,
            )
            cohort_ids = [str(g["genome"]) for g in manifest["genomes"]]

            plan = runners.build_command_plan(
                "grm", "T1", cdir, root / "work_order", k=21, cohort_manifest=manifest
            )
            rec = runners.execute_case(plan, manifest, cdir, mode="mock")
            report = runners.build_bench_report(
                [rec], manifest, strict_hygiene=True, forbidden_ids=cohort_ids
            )
            seed_bench_dir = root / "seed_order_bench"
            seed_bench_json, _ = runners.write_bench_outputs(
                seed_bench_dir, report, strict_hygiene=True, forbidden_ids=cohort_ids
            )

            ref_fa = cdir / manifest["genomes"][0]["fasta"]
            ref_cnt = parity.count_file(ref_fa, k=21, min_abundance=1)
            kset_path = root / "cand_r153_order.kset"
            parity.write_kset(kset_path, "syn_g0000", parity.KmerSpace(21), ref_cnt.mixed_sorted)

            # Part A (3b): Failing bench.json write leaves pre-populated summary.tsv unchanged.
            tsv_sentinel = b"sentinel_col\t123\n"
            real_atomic_write = runners._atomic_write_bytes

            def _fail_only_bench_json(path: pathlib.Path, data: bytes) -> None:
                if pathlib.Path(path).name == "bench.json":
                    raise OSError(errno.EIO, "simulated bench.json write failure")
                real_atomic_write(path, data)

            out_direct = root / "order_direct"
            out_direct.mkdir()
            (out_direct / "summary.tsv").write_bytes(tsv_sentinel)
            with mock.patch.object(runners, "_atomic_write_bytes", side_effect=_fail_only_bench_json):
                with self.assertRaises(OSError):
                    runners.write_bench_outputs(
                        out_direct, report, strict_hygiene=True, forbidden_ids=cohort_ids
                    )
            self.assertEqual((out_direct / "summary.tsv").read_bytes(), tsv_sentinel)
            self.assertFalse((out_direct / "bench.json").exists())

            out_cli = root / "order_cli"
            out_cli.mkdir()
            (out_cli / "summary.tsv").write_bytes(tsv_sentinel)
            stdout_buf = io.StringIO()
            stderr_buf = io.StringIO()
            with mock.patch.object(runners, "_atomic_write_bytes", side_effect=_fail_only_bench_json):
                with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
                    rc_run = cli.main([
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(out_cli),
                        "--workloads", "T1", "--tools", "grm", "--k", "21", "--mock",
                    ])
            self.assertEqual(rc_run, 1, (stdout_buf.getvalue(), stderr_buf.getvalue()))
            self.assertNotIn("Traceback", stderr_buf.getvalue())
            err_lines = [ln for ln in stderr_buf.getvalue().splitlines() if ln.strip()]
            self.assertEqual(len(err_lines), 1, stderr_buf.getvalue())
            self.assertEqual(runners.scan_for_leaks(stderr_buf.getvalue(), forbidden_ids=cohort_ids), [])
            self.assertEqual((out_cli / "summary.tsv").read_bytes(), tsv_sentinel)
            self.assertFalse((out_cli / "bench.json").exists())

            # Part B (3c): Multi-line OSError collapses to 1 single stderr line.
            self.assertEqual(cli._format_one_line_error("line1\nline2"), "line1 line2")
            self.assertEqual(cli._format_one_line_error("  \n\t\n "), "output write failed")

            multiline_exc = OSError("line1\nline2\nline3")
            multiline_cases = (
                (
                    "plan multiline error",
                    [
                        "plan", "--cohort-dir", str(cdir), "--out-dir", str(root / "ml_plan_work"),
                        "--workloads", "T1", "--tools", "grm", "--k", "21",
                        "--json-out", str(root / "ml_out" / "plan.json"),
                    ],
                ),
                (
                    "verify-parity multiline error",
                    [
                        "verify-parity", "--mode", "set", "--k", "21",
                        "--reference", str(ref_fa), "--candidate-kset", str(kset_path),
                        "--json-out", str(root / "ml_out" / "parity.json"),
                    ],
                ),
                (
                    "summarize --tsv-out multiline error",
                    [
                        "summarize", "--inputs", str(seed_bench_json), "--include-mock",
                        "--tsv-out", str(root / "ml_out" / "summary.tsv"),
                    ],
                ),
                (
                    "summarize --md-out multiline error",
                    [
                        "summarize", "--inputs", str(seed_bench_json), "--include-mock",
                        "--md-out", str(root / "ml_out" / "summary.md"),
                    ],
                ),
                (
                    "run multiline error",
                    [
                        "run", "--cohort-dir", str(cdir), "--out-dir", str(root / "ml_run_out"),
                        "--workloads", "T1", "--tools", "grm", "--k", "21", "--dry-run",
                    ],
                ),
            )
            for label, argv in multiline_cases:
                with self.subTest(multiline=label):
                    stdout_ml = io.StringIO()
                    stderr_ml = io.StringIO()
                    with mock.patch.object(runners, "_atomic_write_bytes", side_effect=multiline_exc):
                        with contextlib.redirect_stdout(stdout_ml), contextlib.redirect_stderr(stderr_ml):
                            rc_ml = cli.main(argv)
                    self.assertEqual(rc_ml, 1, (label, stdout_ml.getvalue(), stderr_ml.getvalue()))
                    raw_err = stderr_ml.getvalue()
                    self.assertNotIn("Traceback", raw_err, label)
                    ml_lines = [ln for ln in raw_err.splitlines() if ln.strip()]
                    self.assertEqual(len(ml_lines), 1, (label, raw_err))
                    self.assertIn("line1 line2 line3", ml_lines[0], label)

            # Part C (3c): summarize --tsv-out <fail> --md-out <ok> exits 1 and leaves <ok> untouched.
            blocker = root / "tsv_blocker"
            blocker.write_bytes(b"TSV_BLOCKER\n")

            ok_md_new = root / "ok_md_new.md"
            proc_new = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(seed_bench_json), "--include-mock",
                    "--tsv-out", str(blocker / "summary.tsv"),
                    "--md-out", str(ok_md_new),
                ],
                isolated=iso,
            )
            self.assertEqual(proc_new.returncode, 1, (proc_new.stdout, proc_new.stderr))
            self.assertNotIn("Traceback", proc_new.stderr)
            self.assertEqual(len([ln for ln in proc_new.stderr.splitlines() if ln.strip()]), 1)
            self.assertFalse(ok_md_new.exists())

            ok_md_keep = root / "ok_md_keep.md"
            md_sentinel = b"# KEEP_MD_SENTINEL\n"
            ok_md_keep.write_bytes(md_sentinel)
            proc_keep = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(seed_bench_json), "--include-mock",
                    "--tsv-out", str(blocker / "summary.tsv"),
                    "--md-out", str(ok_md_keep),
                ],
                isolated=iso,
            )
            self.assertEqual(proc_keep.returncode, 1, (proc_keep.stdout, proc_keep.stderr))
            self.assertNotIn("Traceback", proc_keep.stderr)
            self.assertEqual(len([ln for ln in proc_keep.stderr.splitlines() if ln.strip()]), 1)
            self.assertEqual(ok_md_keep.read_bytes(), md_sentinel)


if __name__ == "__main__":
    unittest.main()
