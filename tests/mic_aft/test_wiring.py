"""Wiring tests for tests/mic_aft: CI workflow, docs/ci.md count, stdlib-only imports, and zero skips."""

import pathlib
import re
import unittest

try:
    from tests.mic_aft import common
except ModuleNotFoundError:
    import common

ROOT = common.ROOT
SUITE = "tests/mic_aft"
WORKFLOW = ROOT / ".github" / "workflows" / "ci.yml"
CI_DOC = ROOT / "docs" / "ci.md"
PROTOCOL = ROOT / "docs" / "mic-aft-protocol.md"
SCRIPTS = [common.KIT / "score.py", common.KIT / "compare.py"]


def suite_count():
    loader = unittest.TestLoader()
    return loader.discover(start_dir=str(ROOT / SUITE), top_level_dir=str(ROOT)).countTestCases()


class Wiring(unittest.TestCase):
    def test_in_python_job_matrix_with_synthetic_note(self):
        text = WORKFLOW.read_text(encoding="utf-8")
        job = text.split("\n  python:\n", 1)[1].split("\n    steps:", 1)[0]
        self.assertRegex(
            job,
            rf"\n          # SYNTHETIC [^\n]+\n(          # [^\n]+\n)*          - suite: "
            rf"{re.escape(SUITE)}\n            top: \.\n(?!            ok:)",
        )
        self.assertEqual(job.count(f"suite: {SUITE}\n"), 1)

    def test_ci_doc_gives_exact_suite_count_and_paragraph(self):
        text = CI_DOC.read_text(encoding="utf-8")
        rows = [line for line in text.split("\n") if line.startswith("| `python`")]
        self.assertEqual(len(rows), 1)
        m = re.search(rf"`{re.escape(SUITE)}` (\d+)(,| \|)", rows[0])
        self.assertIsNotNone(m, "the python row of docs/ci.md does not give the suite's count")
        self.assertEqual(int(m.group(1)), suite_count())
        self.assertEqual(text.count(f"The `{SUITE}` suite"), 1)

    def test_scripts_and_tests_use_stdlib_alone_and_no_skips(self):
        allowed = {
            "argparse", "common", "contextlib", "csv", "dataclasses", "decimal",
            "fractions", "importlib", "io", "json", "math", "os", "pathlib",
            "random", "re", "statistics", "struct", "sys", "tempfile",
            "test_score", "tests", "unittest",
        }
        for path in sorted(pathlib.Path(ROOT / SUITE).glob("*.py")) + SCRIPTS:
            source = path.read_text(encoding="utf-8")
            with self.subTest(file=path.name):
                imports = set(re.findall(r"^(?:import|from) ([a-zA-Z_]+)", source, re.M))
                self.assertLessEqual(imports, allowed)
                self.assertNotIn("url" + "lib", source)
                self.assertNotIn("sock" + "et", source)
                self.assertNotIn("skip" + "Test", source)
                self.assertNotIn("unittest." + "skip", source)

    def test_protocol_states_scope_governance_and_one_holm_family(self):
        text = PROTOCOL.read_text(encoding="utf-8")
        self.assertIn("a retrospective split inside one database, for research use", text)
        self.assertIn("A run on real results is a separate plan, fixed by a lead ruling before its count.", text)
        self.assertIn("with no repeated `(dataset, split, seed)` row", text)
        self.assertIn("wrong argument count prints usage and exits 3", text)
        self.assertIn("a missing expected result file or an unreadable or invalid `<expect.tsv>` exits 2", text)
        self.assertIn("an unreadable result file, an unreadable release report, or any other failed check exits 1", text)
        self.assertIn("restricted to the exact top-level key allowlist from `src/analysis.rs`", text)
        self.assertIn(
            "valid `eval_config` restricted to the exact key allowlists and field types of "
            "`EvalConfig`, `ForestParams`, `GbtParams`, and `TieRule` in `src/learn/`",
            text,
        )
        self.assertIn("requires a 16-character lowercase hexadecimal `input_fingerprint` on every result", text)
        self.assertIn(
            "`plan` keys match the exact variant allowlist (`kind`/`seed` for lineage, "
            "`kind`/`scheme`/`fold_file_sha256` with a 64-character lowercase hexadecimal SHA-256 for study)",
            text,
        )
        self.assertIn(
            "every `screen`/`base_screen` object checks integer sample/pair counts "
            "(`fit_samples`, `comparable_samples`, `comparable_pairs`)",
            text,
        )
        self.assertIn("finite positive `sigma`/`lambda`", text)
        self.assertIn("pooled over the test rows", text)
        self.assertIn("when no AMR arm is listed, `program_inputs` must be absent or null", text)
        self.assertIn("any invalid UTF-8, non-ASCII count, or non-ASCII/non-finite NLL cell", text)
        self.assertIn("rng.randrange", text)
        self.assertIn("0.05", text)
        self.assertIn("secondary_holm_p", text)
        self.assertIn("folds_without_breakpoint", text)

    def test_protocol_states_text_refusal_and_unwritten_tables(self):
        text = PROTOCOL.read_text(encoding="utf-8")
        self.assertIn("(refusing unknown keys and arbitrary text on both result and release report)", text)
        self.assertIn("or any other failed check exits 1, leaving `scores.tsv` and `folds.tsv` unwritten.", text)

    def test_protocol_names_both_plan_checks_and_what_the_checks_show(self):
        text = PROTOCOL.read_text(encoding="utf-8")
        self.assertIn("A lineage plan's `seed` must equal the result's `eval_config.seed`", text)
        self.assertIn(
            "Inside one dataset, study results that give 2 schemes for one `fold_file_sha256` all fail", text
        )
        self.assertIn("One fold file run twice gives one scheme and passes.", text)
        self.assertIn(
            "The checks show that a result agrees with itself, with its `expect.tsv` row and with the "
            "release report, and they do not show who wrote the file.",
            text,
        )


if __name__ == "__main__":
    unittest.main()
