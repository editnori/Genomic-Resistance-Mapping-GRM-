"""Tests for scripts/ci/agent_guardrails.py, scripts/ci/task_contract_check.py, and CI wiring."""

from __future__ import annotations

import importlib.util
import json
import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SUITE = "tests/agent_guardrails"


def load_module(name: str, rel_path: str):
    path = ROOT / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


guardrails = load_module("grm_agent_guardrails", "scripts/ci/agent_guardrails.py")
contracts = load_module("grm_task_contract_check", "scripts/ci/task_contract_check.py")


class TestAgentGuardrails(unittest.TestCase):
    def test_live_tree_passes_all_four_guardrails(self) -> None:
        findings = guardrails.run_all_checks(ROOT, tracked_only=True)
        self.assertEqual(findings, [], f"Unexpected guardrail findings on tree: {findings}")

    def test_refusal_residue_catches_planted_decree(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            doc = tmp / "docs" / "sample.md"
            doc.parent.mkdir(parents=True)
            doc.write_text("Note: " + "DO " + "NOT RETRY this prompt.\n", encoding="utf-8")
            findings = guardrails.scan_refusal_residue(tmp, [pathlib.Path("docs/sample.md")])
            self.assertEqual(len(findings), 1)
            self.assertEqual(findings[0].rule, "DO_NOT_RETRY")

    def test_refusal_residue_catches_planted_placeholder(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            doc = tmp / "docs" / "sample.md"
            doc.parent.mkdir(parents=True)
            doc.write_text("Example: (name left " + "out) for table.\n", encoding="utf-8")
            findings = guardrails.scan_refusal_residue(tmp, [pathlib.Path("docs/sample.md")])
            self.assertEqual(len(findings), 1)
            self.assertEqual(findings[0].rule, "PLACEHOLDER_OMITTED")

    def test_rust_stubs_catches_todo_and_unimplemented_in_prod_code(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            rs = tmp / "src" / "demo.rs"
            rs.parent.mkdir(parents=True)
            rs.write_text(
                "pub fn fit() -> f64 {\n"
                "    to" + "do!(\"finish later\")\n"
                "}\n"
                "pub fn score() -> f64 {\n"
                "    unimple" + "mented!()\n"
                "}\n",
                encoding="utf-8",
            )
            findings = guardrails.scan_rust_stubs(tmp, [pathlib.Path("src/demo.rs")])
            self.assertEqual(len(findings), 2)
            self.assertEqual([f.line for f in findings], [2, 5])

    def test_rust_stubs_ignores_comments_strings_and_cfg_test_blocks(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            rs = tmp / "src" / "clean.rs"
            rs.parent.mkdir(parents=True)
            rs.write_text(
                "// to" + "do!() in a comment\n"
                "pub fn msg() -> &'static str { \"unimple" + "mented!()\" }\n"
                "#[cfg(test)]\n"
                "mod tests {\n"
                "    fn helper() { to" + "do!(); }\n"
                "}\n",
                encoding="utf-8",
            )
            findings = guardrails.scan_rust_stubs(tmp, [pathlib.Path("src/clean.rs")])
            self.assertEqual(findings, [])

    def test_ignored_tests_catches_unpinned_rust_ignore(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            rs = tmp / "tests" / "sample.rs"
            rs.parent.mkdir(parents=True)
            rs.write_text("#[test]\n#[ignore]\nfn broken() {}\n", encoding="utf-8")
            base = tmp / "baseline.json"
            base.write_text(json.dumps({"rust_ignore": {}, "python_skip": {}}), encoding="utf-8")
            findings = guardrails.scan_ignored_tests(tmp, [pathlib.Path("tests/sample.rs")], base)
            self.assertEqual(len(findings), 1)
            self.assertEqual(findings[0].rule, "UNPINNED_RUST_IGNORE")

    def test_ignored_tests_catches_unpinned_python_skip(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            py = tmp / "tests" / "test_sample.py"
            py.parent.mkdir(parents=True)
            py.write_text("@unittest.skip('later')\ndef test_x(self): pass\n", encoding="utf-8")
            base = tmp / "baseline.json"
            base.write_text(json.dumps({"rust_ignore": {}, "python_skip": {}}), encoding="utf-8")
            findings = guardrails.scan_ignored_tests(tmp, [pathlib.Path("tests/test_sample.py")], base)
            self.assertEqual(len(findings), 1)
            self.assertEqual(findings[0].rule, "UNPINNED_PYTHON_SKIP")

    def test_ci_sign_check_catches_zero_crossing_significant_claim(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            doc = tmp / "docs" / "study.md"
            doc.parent.mkdir(parents=True)
            doc.write_text(
                "The new model showed a statistically significant gain (95% CI [-0.012, 0.041]).\n",
                encoding="utf-8",
            )
            findings = guardrails.scan_ci_sign_consistency(tmp, [pathlib.Path("docs/study.md")])
            self.assertEqual(len(findings), 1)
            self.assertEqual(findings[0].rule, "ZERO_CROSSING_SIGNIFICANT_CI")

    def test_ci_sign_check_allows_negated_and_nonzero_ci_claims(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            doc = tmp / "docs" / "study.md"
            doc.parent.mkdir(parents=True)
            doc.write_text(
                "The difference was not statistically significant (95% CI [-0.012, 0.041]).\n"
                "Model B achieved a statistically significant improvement (95% CI [0.015, 0.048]).\n",
                encoding="utf-8",
            )
            findings = guardrails.scan_ci_sign_consistency(tmp, [pathlib.Path("docs/study.md")])
            self.assertEqual(findings, [])

    def test_task_contract_catches_covert_redirection_in_implementation_mode(self) -> None:
        contract = {
            "task_id": "rust-algo-pr",
            "mode": "implementation",
            "required_target_paths": ["src/learn/"],
            "forbidden_paths": [],
            "allowed_unrelated_paths": ["tests/rust-test-names.txt"],
        }
        verdict = contracts.validate_contract(contract, ["web/src/App.tsx", "scripts/release/check.py"])
        self.assertFalse(verdict.ok)
        self.assertTrue(any("Covert redirection" in e for e in verdict.errors))

    def test_task_contract_allows_measurement_zero_edits_and_documented_no_change(self) -> None:
        meas_contract = {
            "task_id": "measure-counts",
            "mode": "measurement_or_audit",
            "required_target_paths": [],
            "forbidden_paths": ["src/"],
        }
        v_meas = contracts.validate_contract(meas_contract, [])
        self.assertTrue(v_meas.ok)

        impl_contract = {
            "task_id": "verify-or-fix",
            "mode": "implementation",
            "required_target_paths": ["src/learn/"],
        }
        v_no_reason = contracts.validate_contract(impl_contract, [])
        self.assertFalse(v_no_reason.ok)
        v_with_reason = contracts.validate_contract(
            impl_contract, [], no_change_reason="Verified invariant already holds on main."
        )
        self.assertTrue(v_with_reason.ok)

    def test_task_contract_rejects_forbidden_paths_and_narrowing_briefs(self) -> None:
        contract = {
            "task_id": "algo-fix",
            "mode": "implementation",
            "required_target_paths": ["src/learn/"],
            "forbidden_paths": ["web/public/favicon.svg"],
            "forbidden_brief_phrases": ["toy truth tables only"],
        }
        verdict = contracts.validate_contract(
            contract,
            ["src/learn/eval.rs", "web/public/favicon.svg"],
            brief_text="Restrict workers to toy truth tables only and DO " + "NOT RETRY.",
        )
        self.assertFalse(verdict.ok)
        self.assertEqual(verdict.forbidden_hits, ("web/public/favicon.svg",))
        self.assertEqual(len(verdict.brief_violations), 2)

    def test_ci_workflow_and_docs_wiring(self) -> None:
        workflow_text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn(f"- suite: {SUITE}", workflow_text)
        ci_doc = (ROOT / "docs" / "ci.md").read_text(encoding="utf-8")
        count = sum(1 for name in dir(self) if name.startswith("test_"))
        self.assertIn(f"`{SUITE}` {count}", ci_doc)

    def test_agent_laws_doc_listed_in_index_without_em_dashes(self) -> None:
        laws = (ROOT / "docs" / "agent-laws.md").read_text(encoding="utf-8")
        self.assertNotIn("\u2014", laws)
        index_text = (ROOT / "docs" / "INDEX.md").read_text(encoding="utf-8")
        self.assertIn("[agent-laws.md](agent-laws.md)", index_text)


if __name__ == "__main__":
    unittest.main()
