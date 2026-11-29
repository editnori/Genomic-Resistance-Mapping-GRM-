"""Wiring and hygiene tests for tests/kmer_bench and scripts/kmer-bench."""

import ast
import json
import re
import unittest

from tests.kmer_bench import common

runners = common.load_module("runners")


def suite_count() -> int:
    loader = unittest.TestLoader()
    return loader.discover(start_dir=str(common.ROOT / common.SUITE), top_level_dir=str(common.ROOT)).countTestCases()


class Wiring(unittest.TestCase):
    def test_in_the_python_job(self):
        text = common.WORKFLOW.read_text(encoding="utf-8")
        job = text.split("\n  python:\n", 1)[1].split("\n    steps:", 1)[0]
        self.assertRegex(
            job,
            rf"\n          # SYNTHETIC [^\n]+\n(          # [^\n]+\n)*          - suite: "
            rf"{re.escape(common.SUITE)}\n            top: \.\n(?!            ok:)",
        )
        self.assertEqual(job.count(f"suite: {common.SUITE}\n"), 1)

    def test_python_row_gives_the_count(self):
        rows = [line for line in common.CI_DOC.read_text(encoding="utf-8").split("\n") if line.startswith("| `python`")]
        self.assertEqual(len(rows), 1)
        m = re.search(rf"`{re.escape(common.SUITE)}` (\d+)(,| \|)", rows[0])
        self.assertIsNotNone(m, "the python row does not give the suite's count")
        self.assertEqual(int(m.group(1)), suite_count())

    def test_ci_doc_names_the_suite_once_in_its_text(self):
        text = common.CI_DOC.read_text(encoding="utf-8")
        self.assertEqual(text.count(f"The `{common.SUITE}` suite"), 1)

    def test_golden_grm_fixture_exists_and_passes_hygiene(self):
        self.assertTrue(common.GOLDEN_GRM.is_file())
        data = json.loads(common.GOLDEN_GRM.read_text(encoding="utf-8"))
        self.assertEqual(data.get("format"), "grm-kmer-bench-golden-v1")
        self.assertEqual(runners.scan_json_for_leaks(data), [])
        # Finding 4: generator script exists, uses stdlib only, and does not import parity.
        gen_path = common.SCRIPT_DIR / "generate_golden.py"
        self.assertTrue(gen_path.is_file())
        gen_tree = ast.parse(gen_path.read_text(encoding="utf-8"))
        gen_imports = {a.name.split(".")[0] for n in ast.walk(gen_tree) if isinstance(n, ast.Import) for a in n.names}
        gen_imports |= {n.module.split(".")[0] for n in ast.walk(gen_tree) if isinstance(n, ast.ImportFrom) and n.module}
        self.assertNotIn("parity", gen_imports)
        self.assertNotIn("synthetic", gen_imports)
        for label, fx in data["matrix_fixtures"].items():
            self.assertNotIn("digest_sha256", fx, label)
            self.assertIn("kset_digests", fx, label)
        sfx = data["unitig_snp_equality"]
        self.assertNotIn("unitig_sizes_sorted", sfx)
        self.assertNotIn("unitig_min_kmers_sorted", sfx)
        self.assertIn("equality", sfx)

    def test_scripts_and_tests_use_standard_library_only(self):
        allowed = {
            "argparse", "ast", "collections", "contextlib", "dataclasses", "gzip", "hashlib",
            "importlib", "io", "json", "math", "os", "pathlib", "re", "shutil", "statistics",
            "struct", "subprocess", "sys", "tempfile", "threading", "time",
            "typing", "unittest", "zlib", "tests",
        }
        py_files = sorted(common.SCRIPT_DIR.glob("*.py")) + sorted((common.ROOT / common.SUITE).glob("*.py"))
        self.assertGreaterEqual(len(py_files), 9)
        for path in py_files:
            with self.subTest(file=path.relative_to(common.ROOT).as_posix()):
                tree = ast.parse(path.read_text(encoding="utf-8"))
                imports = {a.name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
                imports |= {n.module.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module}
                self.assertEqual(imports - allowed, set())

    def test_no_em_dashes_private_paths_or_skips(self):
        checked = [common.GOLDEN_GRM] + sorted(common.SCRIPT_DIR.glob("*.py")) + sorted((common.ROOT / common.SUITE).glob("*.py"))
        for path in checked:
            text = path.read_text(encoding="utf-8")
            rel = path.relative_to(common.ROOT).as_posix()
            self.assertNotIn("\u2014", text, f"em dash in {rel}")
            if path.suffix == ".py" and path.parent == common.ROOT / common.SUITE:
                self.assertNotIn("skip" + "Test", text, rel)
                self.assertNotIn("unittest." + "skip", text, rel)

    def test_no_registry_accession_prefixes_in_test_suite(self):
        # Ruling 85 Lead addition on 2: scan every .py under tests/kmer_bench/ (including this file)
        # for any registry prefix followed by digits or '{', any bare quoted registry prefix, or any
        # unquoted assembly registry prefix token.
        prefix_then_val = re.compile(
            r"(?:GC[AF]_|[SED]R[RSXP]|SAM(?:[N]|E[AG]?|[D])|PRJ(?:[N]A|[E]B|[D]B))(?:\d|\{)"
        )
        quoted_prefix = re.compile(
            r"""['"](?:GC[AF]_?|[SED]R[RSXP]|SAM(?:[N]|E[AG]?|[D])|PRJ(?:[N]A|[E]B|[D]B))['"]"""
        )
        bare_asm_prefix = re.compile(r"(?<![A-Za-z0-9_])GC[AF]_")
        py_files = sorted((common.ROOT / common.SUITE).glob("*.py"))
        self.assertGreaterEqual(len(py_files), 5)
        for path in py_files:
            text = path.read_text(encoding="utf-8")
            rel = path.relative_to(common.ROOT).as_posix()
            with self.subTest(file=rel):
                self.assertEqual(prefix_then_val.findall(text), [], f"registry prefix before digit/brace in {rel}")
                self.assertEqual(quoted_prefix.findall(text), [], f"quoted registry prefix in {rel}")
                self.assertEqual(bare_asm_prefix.findall(text), [], f"bare assembly registry prefix in {rel}")

    def test_all_json_writes_disallow_nan_and_ci_doc_names_time_bounds(self):
        # Ruling 85 Finding 1 + Lead addition on 1: every json.dumps/json.dump call in scripts/kmer-bench/
        # must pass allow_nan=False, and docs/ci.md must name every parse_gnu_time_v bound constant + value.
        found_calls = 0
        for path in sorted(common.SCRIPT_DIR.glob("*.py")):
            tree = ast.parse(path.read_text(encoding="utf-8"))
            rel = path.relative_to(common.ROOT).as_posix()
            for node in ast.walk(tree):
                if (
                    isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr in ("dumps", "dump")
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id == "json"
                ):
                    found_calls += 1
                    kw = {k.arg: k.value for k in node.keywords if k.arg}
                    self.assertIn("allow_nan", kw, f"{rel}:{node.lineno} json.{node.func.attr} missing allow_nan=False")
                    val = kw["allow_nan"]
                    self.assertTrue(
                        isinstance(val, ast.Constant) and val.value is False,
                        f"{rel}:{node.lineno} json.{node.func.attr} must pass allow_nan=False",
                    )
        self.assertGreaterEqual(found_calls, 5)

        ci_text = common.CI_DOC.read_text(encoding="utf-8")
        expected_bounds = (
            ("MAX_TIME_SECONDS", 1_000_000.0, "1_000_000.0"),
            ("MAX_RSS_KB", 10**12, "10**12"),
            ("MAX_EXIT_STATUS", 255, "255"),
            ("MAX_CPU_PERCENT", 1_000_000.0, "1_000_000.0"),
            ("MAX_PAGE_FAULTS", 10**15, "10**15"),
            ("MAX_IO_OPS", 10**15, "10**15"),
        )
        for const_name, expected_val, doc_repr in expected_bounds:
            self.assertEqual(getattr(runners, const_name), expected_val, const_name)
            self.assertIn(f"{const_name} = {doc_repr}", ci_text, f"docs/ci.md missing {const_name} = {doc_repr}")


if __name__ == "__main__":
    unittest.main()
