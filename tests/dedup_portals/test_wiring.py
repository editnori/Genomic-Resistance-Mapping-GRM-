"""CI wiring and synthetic-input hygiene tests for tests/dedup_portals.

All inputs checked or synthesized in this module are synthetic/made-up; no real
genome, portal export, or sealed record is read.
"""

from __future__ import annotations

import ast
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SUITE = "tests/dedup_portals"
WORKFLOW = ROOT / ".github" / "workflows" / "ci.yml"
CI_DOC = ROOT / "docs" / "ci.md"
DEDUP_DOC = ROOT / "docs" / "dedup-tool.md"
DEDUP_RS = ROOT / "src" / "dedup.rs"
MAIN_RS = ROOT / "src" / "main.rs"
KSET_RS = ROOT / "src" / "kset.rs"
PORTALS_PY = ROOT / "scripts" / "dedup" / "portals.py"

# Build database-shape patterns from pieces so this file never contains a literal hit.
_ACC_PREFIXES = (
    "SAM" + "N",
    "SAM" + "E" + "A",
    "SAM" + "E" + "G",
    "SAM" + "E" + "C",
    "SAM" + "D",
    "E" + "RS",
    "S" + "RS",
    "D" + "RS",
    "E" + "RR",
    "S" + "RR",
    "D" + "RR",
    "E" + "RX",
    "S" + "RX",
    "D" + "RX",
    "PRJ" + "EB",
    "PRJ" + "NA",
    "PRJ" + "DB",
    "E" + "RP",
    "S" + "RP",
    "D" + "RP",
    "GC" + "A_",
    "GC" + "F_",
    "P" + "DT",
)
_DB_ACC_RE = re.compile(r"(?<![A-Za-z0-9_])(?:" + "|".join(_ACC_PREFIXES) + r")\d+")
_BVBRC_ID_RE = re.compile(r"(?<![\w.])\d+\.\d+(?!\d)")
_ENTEROBASE_RE = re.compile(r"\bE" + r"SC_[A-Z0-9]+\b")
_DASH_RE = re.compile("[\u2013\u2014]")


def _suite_count() -> int:
    loader = unittest.TestLoader()
    return loader.discover(start_dir=str(ROOT / SUITE), top_level_dir=str(ROOT)).countTestCases()


def _rust_test_block(path: pathlib.Path, start_marker: str) -> str:
    text = path.read_text(encoding="utf-8")
    idx = text.index(start_marker)
    return text[idx:]


class DedupPortalsWiringAndHygieneTest(unittest.TestCase):
    def test_workflow_matrix_includes_dedup_portals_with_synthetic_comment(self):
        # All checks in this test read repository wiring files only; no real data is read.
        text = WORKFLOW.read_text(encoding="utf-8")
        job = text.split("\n  python:\n", 1)[1].split("\n    steps:", 1)[0]
        self.assertEqual(job.count(f"suite: {SUITE}\n"), 1)
        pattern = (
            r"\n          # [^\n]*(?:SYNTHETIC|synthetic|made-up|made up)[^\n]*\n"
            rf"          - suite: {re.escape(SUITE)}\n"
            r"            top: \.\n"
        )
        self.assertRegex(job, pattern)

    def test_ci_doc_lists_exact_suite_count_and_description(self):
        # All checks in this test read repository wiring files only; no real data is read.
        ci_text = CI_DOC.read_text(encoding="utf-8")
        rows = [line for line in ci_text.splitlines() if line.startswith("| `python`")]
        self.assertEqual(len(rows), 1)
        m = re.search(rf"`{re.escape(SUITE)}` (\d+)(,| \|)", rows[0])
        self.assertIsNotNone(m, "docs/ci.md python row must list tests/dedup_portals count")
        self.assertEqual(int(m.group(1)), _suite_count())
        self.assertEqual(ci_text.count(f"The `{SUITE}` suite"), 1)

    def test_suite_uses_standard_library_only(self):
        # All checks in this test inspect test source files only; no real data is read.
        allowed = {
            "__future__",
            "ast",
            "gzip",
            "importlib",
            "json",
            "pathlib",
            "random",
            "re",
            "subprocess",
            "sys",
            "tempfile",
            "unittest",
        }
        for path in sorted((ROOT / SUITE).glob("*.py")):
            tree = ast.parse(path.read_text(encoding="utf-8"))
            imports = {a.name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
            imports |= {
                n.module.split(".")[0]
                for n in ast.walk(tree)
                if isinstance(n, ast.ImportFrom) and n.module
            }
            self.assertEqual(imports - allowed, set(), path.name)

    def test_zero_database_shaped_tokens_in_dedup_tests(self):
        # All checks in this test scan synthetic dedup test source files only.
        for path in sorted((ROOT / SUITE).glob("*.py")):
            text = path.read_text(encoding="utf-8")
            self.assertEqual(_DB_ACC_RE.findall(text), [], f"db accession literal in {path.name}")
            self.assertEqual(_ENTEROBASE_RE.findall(text), [], f"enterobase literal in {path.name}")
            self.assertEqual(_BVBRC_ID_RE.findall(text), [], f"numeric-pair id literal in {path.name}")

        dedup_tests = _rust_test_block(DEDUP_RS, "#[cfg(test)]")
        self.assertEqual(_DB_ACC_RE.findall(dedup_tests), [], "db accession literal in src/dedup.rs tests")
        self.assertEqual(_ENTEROBASE_RE.findall(dedup_tests), [], "enterobase literal in src/dedup.rs tests")
        # In Rust tests, float thresholds match digits-dot-digits; check specifically for
        # quoted numeric-pair genome id strings.
        quoted_pair = re.findall(r'"\d+\.\d+"', dedup_tests)
        self.assertEqual(quoted_pair, [], f"quoted numeric-pair genome id in src/dedup.rs tests: {quoted_pair}")

        main_dedup_test = _rust_test_block(MAIN_RS, "fn dedup_cli_index_and_screen_round_trip")
        self.assertEqual(_DB_ACC_RE.findall(main_dedup_test), [], "db accession literal in src/main.rs dedup test")
        self.assertEqual(re.findall(r'"\d+\.\d+"', main_dedup_test), [], "numeric-pair id in src/main.rs dedup test")

    def test_banned_terms_and_dashes_absent_from_dedup_code_and_docs(self):
        # All checks in this test scan dedup code, docs, and tests only.
        diag = "diag" + "nostic"
        perm = "validated on permitted " + "development records"
        for path in (DEDUP_RS, PORTALS_PY, DEDUP_DOC, *sorted((ROOT / SUITE).glob("*.py"))):
            text = path.read_text(encoding="utf-8")
            if path != pathlib.Path(__file__).resolve():
                self.assertNotIn(diag, text.lower(), f"banned word in {path.name}")
                self.assertNotIn(perm, text.lower(), f"banned claim in {path.name}")
            self.assertIsNone(_DASH_RE.search(text), f"em/en dash in {path.name}")
        self.assertNotIn("streaming", DEDUP_DOC.read_text(encoding="utf-8").lower())

        # Kani pin sanity check: src/kset.rs lines 22-23 must remain untouched.
        kset_lines = KSET_RS.read_text(encoding="utf-8").splitlines()
        self.assertEqual(kset_lines[21], "pub const BUCKET_BITS: u32 = 10;")
        self.assertEqual(kset_lines[22], "pub const BUCKETS: usize = 1 << BUCKET_BITS;")


if __name__ == "__main__":
    unittest.main()
