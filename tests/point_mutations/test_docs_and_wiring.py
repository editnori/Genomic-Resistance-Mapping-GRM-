"""Documentation, dependency hygiene, Rule 5 shape checks, and CI wiring checks for Track B.

All test inputs and runtime-built labels in this suite are made up; no real
genome, gene, variant, or residue coordinate is permitted in Track B docs,
scripts, or tests. This guard holds zero real names and zero halves of real
names: it enforces shape-only rules across all Track B files and Track B's
owned lines in shared files (`docs/ci.md`, `docs/INDEX.md`, `.github/workflows/ci.yml`),
including `_`-glued tokens and Python AST split-string folding.
"""

from __future__ import annotations

import ast
import pathlib
import random
import re
import unittest

from tests.point_mutations.common import (
    CI_DOC,
    FOUR_TRACK_DOC,
    INDEX_DOC,
    PM_PLAN_DOC,
    ROOT,
    SCRIPTS_DIR,
    SUITE,
    WORKFLOW,
)


def suite_count() -> int:
    loader = unittest.TestLoader()
    return loader.discover(start_dir=str(ROOT / SUITE), top_level_dir=str(ROOT)).countTestCases()


# Shape-only Rule 5 regexes (NO real gene/variant/marker/region names or halves).
RULE5_SHAPE_PATTERNS: dict[str, re.Pattern[str]] = {
    "gene_3lo_cap": re.compile(r"(?<![A-Za-z0-9])[a-z]{3}[A-Z][A-Za-z0-9]*(?![A-Za-z0-9])"),
    "gene_pascal_4": re.compile(r"(?<![A-Za-z0-9])[A-Z][a-z]{2}[A-Z][0-9]*(?![A-Za-z0-9])"),
    "gene_3lo_dig": re.compile(r"(?<![A-Za-z0-9])[a-z]{3}[0-9]+[a-z]?(?![A-Za-z0-9])"),
    "caps_digits": re.compile(r"(?<![A-Za-z0-9])[A-Z]{2,}[0-9]+[A-Za-z]?(?![A-Za-z0-9])"),
    "cap_2to5_digits": re.compile(r"(?<![A-Za-z0-9])[A-Z][0-9]{2,5}(?![A-Za-z0-9])"),
    "four_caps": re.compile(r"(?<![A-Za-z0-9])[A-Z]{4}(?![A-Za-z0-9])"),
    "family_dash": re.compile(r"(?<![A-Za-z0-9])[A-Z]{2,4}-[A-Z0-9]{1,3}(?![A-Za-z0-9])"),
    "locus_tag": re.compile(
        r"(?<![A-Za-z0-9])(?:[A-Z][a-z][0-9]{4,6}[a-z]?|[A-Z]{2,8}_?[0-9]{4,6}[a-z]?|[a-z][0-9]{4,5})(?![A-Za-z0-9])"
    ),
    "var_1letter": re.compile(r"(?<![A-Za-z0-9])[A-Z][0-9]{1,5}(?:[A-Z]|del|ins|fs|dup|Ter)(?![A-Za-z0-9])"),
    "var_3letter": re.compile(
        r"(?<![A-Za-z0-9])(?:[A-Z][a-z]{2}[0-9]{1,5}(?:[A-Z][a-z]{2}|\*|del|ins|fs|dup)|[a-z]{3}[0-9]{1,5}[a-z]{3})(?![A-Za-z0-9])"
    ),
    "hgvs_p": re.compile(r"(?<![A-Za-z0-9])p\.(?:\(?[A-Z][A-Za-z]*[0-9]+[A-Za-z0-9_*>=+-]*|\(?[a-z][0-9]+[A-Za-z0-9_*>=+-]*)"),
    "hgvs_cgr": re.compile(r"(?<![A-Za-z0-9])[cgr]\.[-*+]?[0-9]+[A-Za-z0-9_>*+-]+"),
    "bare_nt_change": re.compile(r"(?<![A-Za-z0-9])[0-9]{1,6}[ACGTacgt]>[ACGTacgt](?![A-Za-z0-9])"),
    "lower_var": re.compile(r"(?<![A-Za-z0-9])[a-z][0-9]{1,5}[a-z](?![A-Za-z0-9])"),
    "stop_star": re.compile(r"(?<![A-Za-z0-9])(?:[A-Z]|[A-Z][a-z]{2}|[a-z])[0-9]{1,5}\*"),
}

# Exact non-gene technical/computing/English allowlists per shape category.
RULE5_ALLOWLIST: dict[str, frozenset[str]] = {
    "gene_3lo_cap": frozenset({"subTest"}),
    "gene_3lo_dig": frozenset({
        "esm2",
        "evo2",
        "fnv64",
        "int64",
        "log1p",
        "sha256",
        "uint8",
        "utf8",
    }),
    "caps_digits": frozenset({"RULE5", "SHA256", "UTF8"}),
    "four_caps": frozenset({
        "CALL",
        "CAPS",
        "CLIP",
        "COEF",
        "EVAL",
        "FOLD",
        "FOUR",
        "GRID",
        "HGVS",
        "IRLS",
        "ITER",
        "JSON",
        "KEYS",
        "KIND",
        "KMER",
        "LEAK",
        "LOSS",
        "NCBI",
        "ONLY",
        "PATH",
        "PLAN",
        "RANK",
        "RARE",
        "ROOT",
        "RULE",
        "SAMD",
        "SAME",
        "SAMN",
        "SCAN",
        "SELF",
        "STOP",
        "YYYY",
        "ZERO",
    }),
    "family_dash": frozenset({
        "BV-BRC",
        "ESM-2",
        "FNV-1",
        "SHA-256",
        "UTF-8",
        "YYYY-MM",
    }),
}


def scan_text_for_rule5_shapes(text: str) -> list[tuple[str, str]]:
    """Scan raw text and `_`-separated segments for all barred non-word shapes."""
    hits: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    chunks = [text] + text.split("_")
    for chunk in chunks:
        for shape_name, pattern in RULE5_SHAPE_PATTERNS.items():
            allowed = RULE5_ALLOWLIST.get(shape_name, frozenset())
            for match in pattern.finditer(chunk):
                token = match.group(0)
                if token in allowed:
                    continue
                pair = (shape_name, token)
                if pair not in seen:
                    seen.add(pair)
                    hits.append(pair)
    return hits


def _eval_string_expr(node: ast.AST, env: dict[str, str]) -> str | None:
    """Fold constant Python string expressions (literals, `+`, `.join`, f-strings, simple vars)."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.Name) and node.id in env:
        return env[node.id]
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        left = _eval_string_expr(node.left, env)
        right = _eval_string_expr(node.right, env)
        if left is not None and right is not None:
            return left + right
        return None
    if isinstance(node, ast.JoinedStr):
        parts: list[str] = []
        for value in node.values:
            if isinstance(value, ast.Constant) and isinstance(value.value, str):
                parts.append(value.value)
            elif isinstance(value, ast.FormattedValue):
                folded = _eval_string_expr(value.value, env)
                if folded is not None:
                    parts.append(folded)
        return "".join(parts) if parts else None
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == "join"
        and len(node.args) == 1
        and not node.keywords
    ):
        sep = _eval_string_expr(node.func.value, env)
        arg = node.args[0]
        if sep is not None and isinstance(arg, (ast.List, ast.Tuple)):
            items: list[str] = []
            for elt in arg.elts:
                val = _eval_string_expr(elt, env)
                if val is None:
                    return None
                items.append(val)
            return sep.join(items)
    return None


def extract_python_folded_strings(source: str) -> list[str]:
    """Extract all string constants and folded split strings from Python source via AST."""
    tree = ast.parse(source)
    out: list[str] = []

    def visit_block(stmts: list[ast.stmt], env: dict[str, str]) -> None:
        local_env = dict(env)
        for stmt in stmts:
            for sub in ast.walk(stmt):
                val = _eval_string_expr(sub, local_env)
                if val is not None and val:
                    out.append(val)
            if isinstance(stmt, ast.Assign):
                val = _eval_string_expr(stmt.value, local_env)
                if val is not None:
                    for tgt in stmt.targets:
                        if isinstance(tgt, ast.Name):
                            local_env[tgt.id] = val
            elif isinstance(stmt, ast.AnnAssign) and isinstance(stmt.target, ast.Name) and stmt.value is not None:
                val = _eval_string_expr(stmt.value, local_env)
                if val is not None:
                    local_env[stmt.target.id] = val
            for field_name in ("body", "orelse", "finalbody"):
                child = getattr(stmt, field_name, None)
                if isinstance(child, list) and child and all(isinstance(x, ast.stmt) for x in child):
                    visit_block(child, local_env)
            if isinstance(stmt, ast.Try):
                for handler in stmt.handlers:
                    visit_block(handler.body, local_env)

    visit_block(tree.body, {})
    return out


def scan_python_source_for_rule5_shapes(source: str) -> list[tuple[str, str]]:
    """Scan Python source both verbatim and across AST-folded split strings."""
    hits = list(scan_text_for_rule5_shapes(source))
    seen = set(hits)
    for folded in extract_python_folded_strings(source):
        for pair in scan_text_for_rule5_shapes(folded):
            if pair not in seen:
                seen.add(pair)
                hits.append(pair)
    return hits


def extract_shared_file_track_b_lines() -> dict[str, list[str]]:
    """Extract Track B's owned/added lines from the three shared files."""
    index_lines = [
        line
        for line in INDEX_DOC.read_text(encoding="utf-8").splitlines()
        if "four-track-plan.md" in line or "point-mutation-plan.md" in line
    ]

    ci_doc_lines: list[str] = []
    for line in CI_DOC.read_text(encoding="utf-8").splitlines():
        if line.startswith(f"The `{SUITE}` suite"):
            ci_doc_lines.append(line)
        elif line.startswith("| `python`") and f"`{SUITE}`" in line:
            m = re.search(rf"`{re.escape(SUITE)}` \d+", line)
            if m is not None:
                ci_doc_lines.append(m.group(0))

    wf_lines = WORKFLOW.read_text(encoding="utf-8").splitlines()
    wf_owned: list[str] = []
    for idx, line in enumerate(wf_lines):
        if f"suite: {SUITE}" in line:
            if idx > 0:
                wf_owned.append(wf_lines[idx - 1])
            wf_owned.append(line)
            if idx + 1 < len(wf_lines):
                wf_owned.append(wf_lines[idx + 1])

    return {
        "docs/INDEX.md": index_lines,
        "docs/ci.md": ci_doc_lines,
        ".github/workflows/ci.yml": wf_owned,
    }


_en_dash = chr(0x2013)
_em_dash = chr(0x2014)


def _prose_without_code(markdown: str) -> str:
    """Strip inline backtick spans and fenced code blocks for prose wording checks."""
    no_fenced = re.sub(r"```.*?```", "", markdown, flags=re.S)
    return re.sub(r"`[^`]*`", "", no_fenced)


class DocsAndHygieneTests(unittest.TestCase):
    def test_four_track_plan_contains_required_rules_and_draft_wording(self):
        text = FOUR_TRACK_DOC.read_text(encoding="utf-8")
        prose = _prose_without_code(text)
        self.assertNotIn(_en_dash, text)
        self.assertNotIn(_em_dash, text)
        self.assertIn("draft plan that no lead ruling has fixed yet", text)
        self.assertIn("grm learn --exp-selective", text)
        self.assertIn("src/learn/selective.rs", text)
        self.assertIn("docs/selective-calling.md", text)
        self.assertIn("src/analysis.rs:43", text)
        self.assertIn("src/analysis.rs:56", text)
        self.assertIn("error rates among called isolates", text)
        self.assertNotIn("Not under this plan", text)
        self.assertIn("validate_report", text)
        self.assertIn("runs `scripts/c7-outside/scan.py` on its own synthetic reports", text)
        self.assertNotIn("pass automated genome-ID scanning", text)
        for banned in (
            "diag" + "nostic",
            "clinical-" + "style",
            "pre-" + "registered",
            "froz" + "en",
            "lock" + "ed",
            "exact " + "KKT",
            "exact " + "Woodbury",
        ):
            self.assertIsNone(
                re.search(re.escape(banned), prose, flags=re.I),
                f"four-track-plan.md prose must not contain {banned!r}",
            )
        self.assertIsNone(re.search(r"\bnever\b", prose, flags=re.I), "four-track-plan.md prose must not use 'never'")
        for token in (
            "EVALUATION_REVISION",
            "REPORT_SCHEMA",
            "LearnerResult.conformal == []",
            "genomes.jsonl",
            "check-results.py",
            "amrfinderplus",
            "resfinder_pointfinder",
            "card_rgi",
            "staramr",
            "kleborate",
            "tbprofiler",
            "mykrobe",
            "kover",
            "xgboost",
            "lightgbm",
            "elasticnet",
            "AlphaGenome 2",
            "ESM-2",
            "Evo 2",
            "ProkBERT",
            "Bacformer",
            "fnv64_k31",
            "sha256_k31",
            "inner_pick.rs",
            "d_inner",
            "d_outer",
            "c = 0.85",
            "{1.00, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50}",
            "floor(c * n)",
            "coverage_r",
            "coverage_s",
            "FN / n_r",
        ):
            self.assertIn(token, text, f"missing required token in four-track-plan.md: {token}")

    def test_point_mutation_plan_contains_required_protocol_sections_and_draft_wording(self):
        text = PM_PLAN_DOC.read_text(encoding="utf-8")
        prose = _prose_without_code(text)
        self.assertNotIn(_en_dash, text)
        self.assertNotIn(_em_dash, text)
        self.assertIn("draft plan that no lead ruling has fixed yet", text)
        self.assertIn("Across the 2,000 assemblies", text)
        self.assertNotIn("Over 2,000", text)
        self.assertIn("no catalogue reader exists yet", text)
        self.assertIn("solved until the gradient norm falls below `1e-9`", text)
        self.assertIn("refits five leaky encoders/selectors itself", text)
        self.assertIn("reads names alone", text)
        self.assertIn("pins each allowed checkpoint by its SHA-256 digest", text)
        # Finding 1: exact mechanism-split-result.md:326 learner counts on the 14 non-quinolone datasets.
        self.assertIn("`scm`, `gbt`, and `lasso` are gene ahead on 14 of 14", text)
        self.assertIn("`cart` is gene ahead on 13 and point ahead on 1", text)
        self.assertIn("`rf` is gene ahead on 13 and the same on 1", text)
        self.assertNotIn("all five 31-mer learners trail on", text)
        # Finding 2: state only what actually runs (validate_report + test suite scan.py on synthetic reports).
        self.assertIn("`validate_report` checks each report", text)
        self.assertIn("runs `scripts/c7-outside/scan.py` on its own synthetic reports", text)
        self.assertNotIn("written reports are also checked against", text)
        compare_src = (SCRIPTS_DIR / "compare.py").read_text(encoding="utf-8")
        self.assertNotIn("passing `scripts/c7-outside/scan.py`", compare_src)
        self.assertIn("checked by `validate_report`", compare_src)
        # Finding 5: explicit refusal of dotted versions (digits, a dot, and digits) in audit strings on manifest load.
        self.assertIn("digits, a dot, and digits", text)
        for banned in (
            "diag" + "nostic",
            "clinical-" + "style",
            "pre-" + "registered",
            "froz" + "en",
            "lock" + "ed",
            "exact " + "KKT",
            "exact " + "Woodbury",
            "strictly",
        ):
            self.assertIsNone(
                re.search(re.escape(banned), prose, flags=re.I),
                f"point-mutation-plan.md prose must not contain {banned!r}",
            )
        self.assertIsNone(re.search(r"\bnever\b", prose, flags=re.I), "point-mutation-plan.md prose must not use 'never'")
        for token in (
            "Not run yet.",
            "mechanism-split.md",
            "mechanism-split-result.md",
            "lineage-curve-result.md",
            "tbprofiler-comparison.md",
            "outside-learners.md",
            "dataset-export.md",
            "fold-file.md",
            "Mycobacterium tuberculosis",
            "grm-rep-exposure-v1",
            "grm-rep-compare-v1",
            "AlphaGenome 2",
            "retrospective_only",
            "certified_unseen_sequence",
            "unseen_variant_count",
            "ProteinVariantEncoder",
            "BurdenEncoder",
            "FoundationScoreAdapter",
            "src/learn/eval.rs:111",
            "src/learn/mod.rs:317",
            "src/predict.rs:38",
            "src/cutoff.rs:32",
            "inner_failed_grid_points",
            "inner_all_grid_failed",
            "inner_all_grid_failed_folds",
        ):
            self.assertIn(token, text, f"missing protocol token in point-mutation-plan.md: {token}")

    def test_docs_index_links_both_new_docs_as_draft_plans(self):
        idx = INDEX_DOC.read_text(encoding="utf-8")
        self.assertIn("[four-track-plan.md](four-track-plan.md)", idx)
        self.assertIn("[point-mutation-plan.md](point-mutation-plan.md)", idx)
        self.assertNotIn(_em_dash, idx)
        owned = "\n".join(extract_shared_file_track_b_lines()["docs/INDEX.md"])
        self.assertIn("Draft plan", owned)
        self.assertNotIn("Froz" + "en", owned)

    def test_scripts_and_tests_use_stdlib_and_numpy_only_with_no_skips(self):
        script_allowed = {
            "__future__",
            "argparse",
            "array",
            "collections",
            "contextlib",
            "contextvars",
            "copy",
            "datetime",
            "hashlib",
            "importlib",
            "io",
            "json",
            "math",
            "numpy",
            "os",
            "pathlib",
            "re",
            "sys",
            "typing",
        }
        test_allowed = script_allowed | {
            "ast",
            "asyncio",
            "concurrent",
            "random",
            "struct",
            "subprocess",
            "tempfile",
            "tests",
            "threading",
            "unittest",
            "warnings",
        }
        self.assertNotIn("asyncio", script_allowed)
        self.assertNotIn("threading", script_allowed)
        paths = sorted(SCRIPTS_DIR.glob("*.py")) + sorted(pathlib.Path(ROOT / SUITE).glob("*.py"))
        for path in paths:
            source = path.read_text(encoding="utf-8")
            is_test = path.parent.name == "point_mutations"
            allowed = test_allowed if is_test else script_allowed
            with self.subTest(file=path.name):
                tree = ast.parse(source)
                imports: set[str] = set()
                for node in ast.walk(tree):
                    if isinstance(node, ast.Import):
                        for alias in node.names:
                            imports.add(alias.name.split(".")[0])
                    elif isinstance(node, ast.ImportFrom) and node.module:
                        imports.add(node.module.split(".")[0])
                self.assertLessEqual(imports, allowed, f"{path.name} has disallowed imports: {imports - allowed}")
                self.assertNotIn("url" + "lib", source)
                self.assertNotIn("sock" + "et", source)
                self.assertIsNone(re.search(r"[\"'](/(home|Users|mnt|tmp|root|opt|srv)/|[A-Za-z]:\\)", source))
                if is_test:
                    self.assertNotIn("skip" + "Test", source)
                    skip_lines = [line.strip() for line in source.splitlines() if ("unittest." + "skip") in line]
                    expected_skips = (
                        [
                            "@"
                            + "unittest."
                            + 'skipIf(np.finfo(np.longdouble).nmant != 63, "requires 80-bit extended longdouble")',
                        ]
                        if path.name == "test_compare.py"
                        else []
                    )
                    self.assertEqual(skip_lines, expected_skips)

    def test_rule5_shape_guard_across_track_b_and_shared_files(self):
        paths = (
            [PM_PLAN_DOC, FOUR_TRACK_DOC]
            + sorted(SCRIPTS_DIR.glob("*.py"))
            + sorted(pathlib.Path(ROOT / SUITE).glob("*.py"))
        )
        for path in paths:
            text = path.read_text(encoding="utf-8")
            with self.subTest(file=str(path.relative_to(ROOT))):
                self.assertNotIn(_en_dash, text, f"{path.name} contains en-dash")
                self.assertNotIn(_em_dash, text, f"{path.name} contains em-dash")
                if path.suffix == ".py":
                    hits = scan_python_source_for_rule5_shapes(text)
                else:
                    hits = scan_text_for_rule5_shapes(text)
                self.assertEqual(hits, [], f"{path.name} has barred Rule 5 shapes: {hits}")

        shared = extract_shared_file_track_b_lines()
        for rel_name, lines in shared.items():
            with self.subTest(shared_file=rel_name):
                self.assertTrue(lines, f"expected owned Track B lines in {rel_name}")
                joined = "\n".join(lines)
                self.assertNotIn(_en_dash, joined, f"{rel_name} owned lines contain en-dash")
                self.assertNotIn(_em_dash, joined, f"{rel_name} owned lines contain em-dash")
                hits = scan_text_for_rule5_shapes(joined)
                self.assertEqual(hits, [], f"{rel_name} owned lines have barred Rule 5 shapes: {hits}")

    def test_rule5_shape_scanner_catches_all_synthetic_shapes_including_underscore_and_split_strings(self):
        rng = random.Random(20261204)
        cons_lo = "bcdfghjklmnpqrstvwxz"
        cons_hi = "BCDFGHJKLMNPQRSTVWXZ"

        def pick_lo(n: int) -> str:
            return "".join(rng.choice(cons_lo) for _ in range(n))

        def pick_hi(n: int) -> str:
            return "".join(rng.choice(cons_hi) for _ in range(n))

        def pick_dig(n: int) -> str:
            return "".join(rng.choice("123456789") for _ in range(n))

        aa3_a = pick_hi(1) + pick_lo(2)
        aa3_b = pick_hi(1) + pick_lo(2)

        synthetic_cases = {
            "3lo_cap": pick_lo(3) + pick_hi(1),
            "3lo_cap_dig": pick_lo(3) + pick_hi(1) + pick_dig(1),
            "pascal_4": pick_hi(1) + pick_lo(2) + pick_hi(1),
            "3lo_dig": pick_lo(3) + pick_dig(1),
            "caps_digits": pick_hi(3) + pick_dig(2),
            "cap_pos_digits": pick_hi(1) + pick_dig(3),
            "four_caps": pick_hi(4),
            "family_dash_num": pick_hi(3) + "-" + pick_dig(2),
            "family_dash_let": pick_hi(3) + "-" + pick_hi(1),
            "locus_tag_mixed": pick_hi(1) + pick_lo(1) + pick_dig(4),
            "locus_tag_caps_us": pick_hi(4) + "_" + pick_dig(5),
            "var_1digit": pick_hi(1) + pick_dig(1) + pick_hi(1),
            "var_3digit": pick_hi(1) + pick_dig(3) + pick_hi(1),
            "var_5digit": pick_hi(1) + pick_dig(5) + pick_hi(1),
            "var_3letter": aa3_a + pick_dig(3) + aa3_b,
            "hgvs_p_1letter": "p." + pick_hi(1) + pick_dig(3) + pick_hi(1),
            "hgvs_p_3letter": "p." + aa3_a + pick_dig(3) + aa3_b,
            "hgvs_c_sub": "c." + pick_dig(4) + "C>T",
            "hgvs_c_del": "c." + pick_dig(3) + "_" + pick_dig(3) + "del",
            "lower_var": pick_lo(1) + pick_dig(3) + pick_lo(1),
            "stop_star_1letter": pick_hi(1) + pick_dig(3) + "*",
            "stop_star_3letter": aa3_a + pick_dig(2) + "*",
        }

        for label, token in synthetic_cases.items():
            with self.subTest(case=label, form="bare"):
                hits = scan_text_for_rule5_shapes(f"synthetic prose with {token} inside")
                self.assertTrue(hits, f"scanner missed bare synthetic shape {label}: {token}")
            with self.subTest(case=label, form="underscore_glued"):
                hits = scan_text_for_rule5_shapes(f"prefix_{token}_suffix")
                self.assertTrue(hits, f"scanner missed underscore-glued synthetic shape {label}: {token}")

        # Verify Python AST split-string detection across +, adjacent literals, join, f-strings, and vars.
        split_tok = synthetic_cases["3lo_cap"]
        a, b = split_tok[:2], split_tok[2:]
        py_samples = {
            "plus_concat": f'val = "{a}" + "{b}"\n',
            "adjacent_literals": f'val = "{a}" "{b}"\n',
            "join_list": f'val = "".join(["{a}", "{b}"])\n',
            "var_concat": f'part = "{a}"\nval = part + "{b}"\n',
            "fstring_concat": f'val = f"{a}{{{b!r}}}"\n',
        }
        for mode, src in py_samples.items():
            with self.subTest(ast_split=mode):
                hits = scan_python_source_for_rule5_shapes(src)
                self.assertTrue(hits, f"AST scanner missed split string ({mode})")

        # Verify clean English prose and allowed technical terms produce zero false positives.
        clean_prose = (
            "This draft plan compares ESM-2 and Evo 2 using SHA-256 digests, JSON reports, "
            "and subTest helpers while calling p.read_text()."
        )
        self.assertEqual(scan_text_for_rule5_shapes(clean_prose), [])

    def test_ci_and_ci_doc_wire_suite(self):
        wf = WORKFLOW.read_text(encoding="utf-8")
        job = wf.split("\n  python:\n", 1)[1].split("\n    steps:", 1)[0]
        self.assertIn(f"          - suite: {SUITE}\n            top: .\n", job)
        self.assertEqual(job.count(f"suite: {SUITE}\n"), 1)
        wf_lines = job.splitlines()
        suite_idx = wf_lines.index(f"          - suite: {SUITE}")
        self.assertTrue(
            suite_idx > 0 and wf_lines[suite_idx - 1].startswith("          # SYNTHETIC "),
            "ci.yml must place a # SYNTHETIC comment directly above tests/point_mutations",
        )

        ci_text = CI_DOC.read_text(encoding="utf-8")
        rows = [line for line in ci_text.split("\n") if line.startswith("| `python`")]
        self.assertEqual(len(rows), 1)
        m = re.search(rf"`{re.escape(SUITE)}` (\d+)(,| \|)", rows[0])
        self.assertIsNotNone(m, "docs/ci.md python row does not list tests/point_mutations")
        assert m is not None
        self.assertEqual(int(m.group(1)), suite_count())
        self.assertEqual(ci_text.count(f"The `{SUITE}` suite"), 1)


if __name__ == "__main__":
    unittest.main()
