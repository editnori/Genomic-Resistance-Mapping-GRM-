"""Repository wiring and Rule 5 static hygiene tests for `tests/bench/` and `scripts/bench/`.

Reads ONLY repository files (`.github/workflows/ci.yml`, `docs/ci.md`,
`docs/benchmark-harness.md`, `scripts/bench/**`, and `tests/bench/**`) and
constructs synthetic shape probes strictly at runtime; reads no real genomes,
scores, or external reports.
"""

from __future__ import annotations

import ast
import json
import re
import unittest
from pathlib import Path

from scripts.bench.protocol import ADAPTERS_DIR, ALL_ADAPTER_REGISTRIES
from scripts.bench.vocab import REPO_ROOT
from tests.bench.common import (
    runtime_accession_probes,
    runtime_dna_run,
    runtime_dot_id,
)

SUITE = "tests/bench"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "ci.yml"
CI_DOC = REPO_ROOT / "docs" / "ci.md"
BENCH_DOC = REPO_ROOT / "docs" / "benchmark-harness.md"
SCRIPTS_BENCH = REPO_ROOT / "scripts" / "bench"
TESTS_BENCH = REPO_ROOT / "tests" / "bench"

# Pure structural shape regexes (no literal gene/variant/accession/genome ID strings)
GENE_THREE_LOWER_ONE_UPPER_RE = re.compile(r"\b[a-z]{3}[A-Z](?:[A-Z0-9-]*[A-Z0-9])?\b")
GENE_PREFIX_DASH_DIGIT_RE = re.compile(r"\b(?:[a-z]{3}-\d+|[A-Z]{3}-\d+(?:-[A-Za-z0-9]+)?)\b")
VARIANT_AA_SINGLE_RE = re.compile(r"\b[ACDEFGHIKLMNPQRSTVWY]\d{2,4}[ACDEFGHIKLMNPQRSTVWY*]\b")
VARIANT_HGVS_PROT_RE = re.compile(r"\bp\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}\b")
VARIANT_HGVS_NUC_RE = re.compile(r"\b[cg]\.-?\d+[ACGT]>[ACGT]\b")
VARIANT_CAP_GENE_RES_RE = re.compile(r"\b[A-Z][a-z]{2}[A-Z]-\d+[ACDEFGHIKLMNPQRSTVWY*]\b")
DNA_RUN_20_RE = re.compile(r"(?i)\b[acgt]{20,}\b")
ACCESSION_RE = re.compile(r"\b(?:PRJ[A-Z]{1,2}\d+|SAM[NED][A-Z]?\d+|GC[AF]_\d+|[SED]R[RSXPA]\d{5,})\b")
DB_DOT_ID_RE = re.compile(r"(?<![A-Za-z0-9._])\d{4,}\.\d+(?![A-Za-z0-9.])")

# Non-biological computing / standard tokens that happen to match structural shapes
COMPUTING_TOKEN_ALLOWLIST = frozenset({
    "UTF-8",
    "utf-8",
    "rev-14",
    "ISO-8601",
    "SHA-256",
    "setUp",
    "tearDown",
    "subTest",
    "maxDiff",
    "addCleanup",
    "getLogger",
    "devNull",
})

# Stdlib + numpy + local repo package imports allowed in scripts/bench and tests/bench
ALLOWED_TOP_IMPORTS = frozenset({
    "__future__",
    "argparse",
    "ast",
    "asyncio",
    "collections",
    "contextlib",
    "copy",
    "csv",
    "dataclasses",
    "datetime",
    "decimal",
    "functools",
    "hashlib",
    "importlib",
    "io",
    "json",
    "math",
    "numpy",
    "os",
    "pathlib",
    "re",
    "resource",
    "scripts",
    "shutil",
    "subprocess",
    "sys",
    "tempfile",
    "tests",
    "time",
    "traceback",
    "typing",
    "unittest",
})


def suite_count() -> int:
    loader = unittest.TestLoader()
    return loader.discover(start_dir=str(TESTS_BENCH), top_level_dir=str(REPO_ROOT)).countTestCases()


def _iter_bench_files() -> list[Path]:
    files: list[Path] = [BENCH_DOC]
    for root in (SCRIPTS_BENCH, TESTS_BENCH):
        for p in sorted(root.rglob("*")):
            if not p.is_file():
                continue
            if "__pycache__" in p.parts:
                continue
            files.append(p)
    return files


def scan_text_for_rule5_shapes(text: str, *, allow_kleborate_cols: bool = False, check_dot_id: bool = False) -> list[str]:
    """Scan text for gene, variant, accession, 20+-bp DNA, and database dot-ID shapes."""
    hits: list[str] = []
    for lineno, line in enumerate(text.splitlines(), 1):
        if not allow_kleborate_cols:
            for tok in GENE_THREE_LOWER_ONE_UPPER_RE.findall(line):
                if tok not in COMPUTING_TOKEN_ALLOWLIST:
                    hits.append(f"L{lineno}:gene_shape:{tok}")
            for tok in GENE_PREFIX_DASH_DIGIT_RE.findall(line):
                if tok not in COMPUTING_TOKEN_ALLOWLIST:
                    hits.append(f"L{lineno}:gene_dash_shape:{tok}")
        for pat_name, pat in (
            ("variant_aa", VARIANT_AA_SINGLE_RE),
            ("variant_hgvs_prot", VARIANT_HGVS_PROT_RE),
            ("variant_hgvs_nuc", VARIANT_HGVS_NUC_RE),
            ("variant_cap_res", VARIANT_CAP_GENE_RES_RE),
            ("dna_run_20", DNA_RUN_20_RE),
            ("accession", ACCESSION_RE),
        ):
            for tok in pat.findall(line):
                if tok not in COMPUTING_TOKEN_ALLOWLIST:
                    hits.append(f"L{lineno}:{pat_name}:{tok}")
        if check_dot_id:
            for tok in DB_DOT_ID_RE.findall(line):
                hits.append(f"L{lineno}:db_dot_id:{tok}")
    return hits


class WiringAndHygieneTests(unittest.TestCase):
    def test_ci_workflow_runs_tests_bench_with_synthetic_comment_and_no_skips(self):
        """Finding 1: `.github/workflows/ci.yml` python matrix includes tests/bench
        with a `# SYNTHETIC ...` comment directly above it and no `ok:` skip override."""
        text = WORKFLOW.read_text(encoding="utf-8")
        job = text.split("\n  python:\n", 1)[1].split("\n    steps:", 1)[0]
        self.assertRegex(
            job,
            rf"\n          # SYNTHETIC [^\n]+\n(          # [^\n]+\n)*          - suite: "
            rf"{re.escape(SUITE)}\n            top: \.\n(?!            ok:)",
        )
        self.assertEqual(job.count(f"suite: {SUITE}\n"), 1)

    def test_ci_doc_python_row_matches_discovered_count_and_describes_suite(self):
        """Finding 1: `docs/ci.md` python table row gives exact discovered count
        and prose describes `The tests/bench suite` once."""
        ci_text = CI_DOC.read_text(encoding="utf-8")
        rows = [line for line in ci_text.splitlines() if line.startswith("| `python`")]
        self.assertEqual(len(rows), 1)
        m = re.search(rf"`{re.escape(SUITE)}` (\d+)(,| \|)", rows[0])
        self.assertIsNotNone(m, "docs/ci.md python row does not list tests/bench count")
        self.assertEqual(int(m.group(1)), suite_count())
        self.assertEqual(ci_text.count(f"The `{SUITE}` suite"), 1)

    def test_rule5_shape_scanner_self_check_and_repo_files_clean(self):
        """Findings 8, 22, 23: scanner catches gene, variant, accession, DNA, and dot-ID shapes
        on runtime probes, and every file in scripts/bench, tests/bench, and docs/benchmark-harness.md is clean."""
        # 1. Self-check every shape detector using purely synthetic runtime-built probes
        probes = [
            ("gene_shape", "foo" + "X-1", False),
            ("gene_dash_shape", "xyz-" + "9", False),
            ("variant_aa", "A" + "99" + "V", False),
            ("variant_hgvs_prot", "p." + "Ala" + "99" + "Val", False),
            ("variant_hgvs_nuc", "c.-12" + "A>G", False),
            ("variant_cap_res", "Foo" + "X-" + "99V", False),
            ("dna_run_20", runtime_dna_run(25), False),
            ("accession", runtime_accession_probes()[0], False),
            ("db_dot_id", runtime_dot_id(seed=175), True),
        ]
        for expected_tag, probe_text, check_dot in probes:
            found = scan_text_for_rule5_shapes(probe_text, check_dot_id=check_dot)
            self.assertTrue(
                any(expected_tag in h for h in found),
                f"Rule 5 scanner failed to catch {expected_tag} on synthetic probe",
            )

        # Finding 5: tests/bench/common.py uses ZERO chr() construction, 12-digit numbers past issued range,
        # and 10 digits before the dot for dot IDs!
        common_text = (TESTS_BENCH / "common.py").read_text(encoding="utf-8")
        self.assertNotIn("chr(", common_text)
        dot_sample = runtime_dot_id(seed=175)
        dot_left, dot_right = dot_sample.split(".")
        self.assertEqual(len(dot_left), 10)
        self.assertTrue(dot_left.isdigit() and dot_right.isdigit())
        self.assertGreaterEqual(int(dot_left), 9_000_000_000)
        for acc_probe in runtime_accession_probes():
            m_num = re.search(r"(\d+)$", acc_probe)
            self.assertIsNotNone(m_num)
            self.assertEqual(len(m_num.group(1)), 12)
            self.assertGreaterEqual(int(m_num.group(1)), 900_000_000_000)

        # 2. Scan every PR #208 file (Kleborate drug-class columns exempt per Ruling 161 Finding 24)
        for path in _iter_bench_files():
            rel = path.relative_to(REPO_ROOT).as_posix()
            text = path.read_text(encoding="utf-8")
            with self.subTest(file=rel):
                # No em or en dashes
                self.assertNotIn("\u2014", text, f"em dash found in {rel}")
                self.assertNotIn("\u2013", text, f"en dash found in {rel}")
                # No banned prospective time label literal anywhere in harness/tests/docs
                self.assertNotIn("historical_" + "prospective", text, f"banned label found in {rel}")
                # Rule 5 shape scan
                is_kleb = rel.startswith("scripts/bench/adapters/kleborate/")
                is_test_py = rel.startswith("tests/bench/") and path.suffix == ".py"
                hits = scan_text_for_rule5_shapes(
                    text,
                    allow_kleborate_cols=is_kleb,
                    check_dot_id=is_test_py,
                )
                self.assertEqual(hits, [], f"Rule 5 shape violation(s) in {rel}: {hits[:10]}")

    def test_all_test_modules_state_input_source_have_no_skips_and_stdlib_numpy_only(self):
        """Findings 8 & 22: every tests/bench/*.py module docstring states its inputs,
        no tests are skipped, and imports use stdlib + numpy only."""
        py_files = sorted(SCRIPTS_BENCH.glob("*.py")) + sorted(TESTS_BENCH.glob("*.py"))
        self.assertGreaterEqual(len(py_files), 10)
        for path in py_files:
            rel = path.relative_to(REPO_ROOT).as_posix()
            text = path.read_text(encoding="utf-8")
            tree = ast.parse(text)
            with self.subTest(file=rel):
                # Imports check
                imports = {
                    a.name.split(".")[0]
                    for n in ast.walk(tree)
                    if isinstance(n, ast.Import)
                    for a in n.names
                }
                imports |= {
                    n.module.split(".")[0]
                    for n in ast.walk(tree)
                    if isinstance(n, ast.ImportFrom) and n.module
                }
                self.assertEqual(imports - ALLOWED_TOP_IMPORTS, set(), f"disallowed imports in {rel}")

                if path.parent == TESTS_BENCH:
                    # Module docstring must state input source
                    doc = ast.get_docstring(tree) or ""
                    self.assertTrue(
                        any(w in doc.lower() for w in ("synthetic", "repository")),
                        f"{rel} module docstring must state what its inputs are",
                    )
                    # Zero skips
                    self.assertNotIn("skip" + "Test", text, f"test skip call found in {rel}")
                    self.assertNotIn("unittest." + "skip", text, f"test skip decorator found in {rel}")

    def test_manifests_docs_tbprofiler_citation_and_bootstrap_constants(self):
        """Findings 4, 6, 9, 11, 13, 25, 26: zero made-up DB digests across all 11 manifests,
        docs/benchmark-harness.md names scope, M-rule, and all ID-holding files,
        pretrained.py cites docs/tbprofiler-comparison.md, and bootstrap constants are active."""
        # Finding 13: 0 of 11 manifests carry a non-null database_pin.sha256
        self.assertEqual(len(ALL_ADAPTER_REGISTRIES), 11)
        for tool in ALL_ADAPTER_REGISTRIES:
            man = json.loads((ADAPTERS_DIR / tool / "manifest.json").read_text(encoding="utf-8"))
            db_pin = man.get("database_pin")
            if db_pin is not None:
                self.assertIsNone(db_pin.get("sha256"), f"{tool} manifest must not carry a made-up DB sha256")

        # Findings 4, 6, 7, 9, 11: docs/benchmark-harness.md required statements
        doc_text = BENCH_DOC.read_text(encoding="utf-8")
        ci_text = CI_DOC.read_text(encoding="utf-8")
        self.assertIn("Not run yet.", doc_text)
        self.assertIn("docs/assumption-plan-corrections.md", doc_text)
        # Finding 6: neither page names nonexistent reference/bench/
        self.assertNotIn("reference/bench/", doc_text)
        self.assertNotIn("reference/bench/", ci_text)
        # Finding 9 (Ruling 163 & Ruling 165): page names every file an ID can be written to,
        # including the .tmp twin a crash between write and rename can leave beside each ID-bearing file
        for id_file_kind in (
            "genome_calls.jsonl",
            "genome_calls.jsonl.tmp",
            ".oof.json",
            ".oof.json.tmp",
            "`DONE`",
            "`DONE.tmp`",
            "`FAILED.tmp`",
            "checkpoints/",
            "logs/timing.tsv",
            "side logs under `logs/`",
        ):
            self.assertIn(id_file_kind, doc_text, f"docs/benchmark-harness.md missing ID-holding file kind {id_file_kind}")

        # Ruling 165 Findings 1, 3, 5, 6 and conflicting-in_m doc checks
        self.assertIn("takes no mark itself", doc_text)
        self.assertIn("absent top-level `status`", doc_text.lower())
        self.assertIn("1,095", doc_text)
        self.assertIn("2.875e-12", doc_text)
        self.assertIn("not a bound over every `k`", doc_text)
        self.assertIn("differs from the committed table stops the run with `ValueError`", doc_text)
        self.assertIn("outside the 274 committed datasets", doc_text)
        self.assertNotIn("< 1 ms", doc_text)
        self.assertNotIn("< 1 ms", (SCRIPTS_BENCH / "score.py").read_text(encoding="utf-8"))

        # Ruling 169 & Ruling 174 doc checks: StarAMR Isolate ID & Quality Module, Kleborate strain,
        # Mykrobe exact genome_id & run plan, near-miss held M names
        self.assertIn("`Quality Module`", doc_text)
        self.assertIn("`passed`", doc_text)
        self.assertIn("staramr_isolate_id_mismatch", doc_text)
        self.assertIn("kleborate_strain_id_mismatch", doc_text)
        self.assertIn("no lone-entry fallback", doc_text)
        self.assertIn("name its sample by the exact `genome_id`", doc_text)
        self.assertIn("name its input by the exact `genome_id`", doc_text)
        self.assertIn("folding runs of underscores", doc_text)
        for id_checked_tool in ("staramr", "kleborate", "mykrobe"):
            tool_man = json.loads((ADAPTERS_DIR / id_checked_tool / "manifest.json").read_text(encoding="utf-8"))
            self.assertIn("genome_id", tool_man["genotype_to_drug_rule"], id_checked_tool)

        # Ruling 182 & Ruling 184 doc checks: checkpoint result-file SHA-256, output-dir containment,
        # and unreturned files under results/ listed in DONE as found
        self.assertIn("`result_file_hashes`", doc_text)
        self.assertIn("outside the output directory", doc_text)
        self.assertIn("matches its recorded SHA-256 on disk", doc_text)
        self.assertIn("carries no result hash", doc_text)
        self.assertIn(
            "files under `results/` that no unit returned are listed in `DONE` as found, with no record to check them against",
            doc_text,
        )

        # Finding 25: TBProfiler parser cites docs/tbprofiler-comparison.md (Method), not record.py rules
        pre_text = (SCRIPTS_BENCH / "pretrained.py").read_text(encoding="utf-8")
        self.assertIn("docs/tbprofiler-comparison.md", pre_text)
        self.assertNotIn("matching scripts/tbprofiler-comparison/record.py", pre_text)

        # Finding 26: BOOTSTRAP_LO_INDEX and BOOTSTRAP_HI_INDEX are used in score.py code (not dead)
        score_text = (SCRIPTS_BENCH / "score.py").read_text(encoding="utf-8")
        self.assertGreaterEqual(score_text.count("BOOTSTRAP_LO_INDEX"), 2)
        self.assertGreaterEqual(score_text.count("BOOTSTRAP_HI_INDEX"), 2)


if __name__ == "__main__":
    unittest.main()
