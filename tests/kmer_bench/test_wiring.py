"""Wiring and hygiene tests for tests/kmer_bench and scripts/kmer-bench."""

import ast
import importlib
import re
from typing import Any, List, Mapping, Optional, Sequence, Tuple
import unittest

from tests.kmer_bench import common

parity = common.load_module("parity")
runners = common.load_module("runners")
generate_golden = common.load_module("generate_golden")

# Character-class patterns cover every archive-assigned registry prefix without holding literal prefixes:
# assembly (2), run/archive families (15), BioSample (4 + EG), and all 5 BioProject prefixes.
_REGISTRY_PREFIX_BODY = r"(?:GC[AF]_|[SED]R[RXSPA]|SAM(?:E[AG]?|[ND])|PRJ(?:NA|E[AB]|D[AB]))"
_P1_RE = re.compile(r"(?<![A-Za-z0-9_])" + _REGISTRY_PREFIX_BODY + r"(?:\d|\{)")
_P2_RE = re.compile(r"(?<![A-Za-z0-9_])" + _REGISTRY_PREFIX_BODY + r"%")
_P3_RAW_RE = re.compile(r"""(['"])""" + _REGISTRY_PREFIX_BODY + r"""\1""")
_EXACT_PREFIX_RE = re.compile(_REGISTRY_PREFIX_BODY)
_BOUNDARY_PREFIX_RE = re.compile(r"(?<![A-Za-z0-9_])" + _REGISTRY_PREFIX_BODY + r"(?![A-Za-z0-9_])")
_BARE_ASM_PREFIX_RE = re.compile(r"(?<![A-Za-z0-9_])GC[AF]_")
_RUNTIME_REGISTRY_RE = re.compile(r"(?<![A-Za-z0-9_])" + _REGISTRY_PREFIX_BODY + r"\d+")
_RUNTIME_STANDIN_RE = re.compile(r"(?<![A-Za-z0-9_])(?:GCZ_|ZRR|SAM[NED]Z|PRJ[NED]Z)\d+")


def _from_codes(*codes: int) -> str:
    return "".join(chr(c) for c in codes)


def _const_str(node: ast.AST) -> Optional[str]:
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.JoinedStr):
        parts: List[str] = []
        for item in node.values:
            if isinstance(item, ast.Constant) and isinstance(item.value, str):
                parts.append(item.value)
            elif (
                isinstance(item, ast.FormattedValue)
                and isinstance(item.value, ast.Constant)
                and isinstance(item.value, str)
            ):
                parts.append(item.value.value)
            elif isinstance(item, ast.FormattedValue):
                parts.append("{}")
        return "".join(parts)
    return None


def _flatten_add_operands(node: ast.AST) -> List[ast.AST]:
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        return _flatten_add_operands(node.left) + _flatten_add_operands(node.right)
    return [node]


def _check_piece_sequence(pieces: Sequence[Optional[str]], hits: List[str], tag: str) -> None:
    run: List[str] = []

    def _flush() -> None:
        n = len(run)
        if n < 2:
            run.clear()
            return
        for i in range(n):
            for j in range(i + 2, min(n, i + 4) + 1):
                window = run[i:j]
                joined = "".join(window)
                if _EXACT_PREFIX_RE.fullmatch(joined):
                    hits.append(f"{tag}:exact")
                    continue
                if _P1_RE.search(joined):
                    hits.append(f"{tag}:p1")
                    continue
                if _P2_RE.search(joined):
                    hits.append(f"{tag}:p2")
                    continue
                boundaries = [sum(len(p) for p in window[:k]) for k in range(1, len(window))]
                for m in _BOUNDARY_PREFIX_RE.finditer(joined):
                    if any(m.start() < b < m.end() for b in boundaries):
                        hits.append(f"{tag}:join")
                        break
        run.clear()

    for piece in pieces:
        if piece is None or piece == "":
            _flush()
        else:
            run.append(piece)
    _flush()


def _walk_json_strings(obj: Any) -> List[str]:
    out: List[str] = []

    def _visit(val: Any) -> None:
        if isinstance(val, str):
            out.append(val)
        elif isinstance(val, Mapping):
            for k, v in val.items():
                _visit(str(k))
                _visit(v)
        elif isinstance(val, (list, tuple)):
            for item in val:
                _visit(item)

    _visit(obj)
    return out


def _scan_source_for_registry_prefixes(text: str, *, suffix: str = ".py") -> List[str]:
    """Scans source text (P1..P4) for any archive-assigned registry prefix."""
    hits: List[str] = []
    if _P1_RE.search(text):
        hits.append("P1")
    if _BARE_ASM_PREFIX_RE.search(text):
        hits.append("P1_asm")
    if _P2_RE.search(text):
        hits.append("P2")
    if _P3_RAW_RE.search(text):
        hits.append("P3_raw")

    if suffix == ".py":
        tree = ast.parse(text)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                s = node.value
                if _EXACT_PREFIX_RE.fullmatch(s):
                    hits.append(f"P3:{node.lineno}")
                if _P1_RE.search(s):
                    hits.append(f"P1_ast:{node.lineno}")
                if _P2_RE.search(s):
                    hits.append(f"P2_ast:{node.lineno}")
            elif isinstance(node, ast.JoinedStr):
                f_pieces: List[Optional[str]] = []
                for item in node.values:
                    if isinstance(item, ast.Constant) and isinstance(item.value, str):
                        f_pieces.append(item.value)
                    elif (
                        isinstance(item, ast.FormattedValue)
                        and isinstance(item.value, ast.Constant)
                        and isinstance(item.value.value, str)
                    ):
                        f_pieces.append(item.value.value)
                    else:
                        f_pieces.append("{}")
                _check_piece_sequence(f_pieces, hits, f"P4_fstr:{node.lineno}")
            elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
                ops = _flatten_add_operands(node)
                _check_piece_sequence([_const_str(op) for op in ops], hits, f"P4_add:{node.lineno}")
            elif isinstance(node, (ast.Tuple, ast.List)):
                _check_piece_sequence([_const_str(el) for el in node.elts], hits, f"P4_seq:{node.lineno}")
            elif isinstance(node, ast.Call):
                _check_piece_sequence([_const_str(arg) for arg in node.args], hits, f"P4_args:{node.lineno}")
    elif suffix == ".json":
        data = runners.loads_strict_json(text)

        def _visit_json(val: Any) -> None:
            if isinstance(val, str):
                if _EXACT_PREFIX_RE.fullmatch(val):
                    hits.append("P3_json")
                if _P1_RE.search(val):
                    hits.append("P1_json")
                if _P2_RE.search(val):
                    hits.append("P2_json")
                if _BARE_ASM_PREFIX_RE.search(val):
                    hits.append("P1_asm_json")
            elif isinstance(val, Mapping):
                for k, v in val.items():
                    _visit_json(str(k))
                    _visit_json(v)
            elif isinstance(val, list):
                _check_piece_sequence([el if isinstance(el, str) else None for el in val], hits, "P4_json")
                for item in val:
                    _visit_json(item)

        _visit_json(data)

    return hits


def _discover_scanner_tests() -> List[Tuple[str, str, str]]:
    """Finds every test method in sibling test modules that invokes a leak scanner."""
    scanner_names = frozenset({
        "scan_for_leaks",
        "scan_json_for_leaks",
        "scan_tsv_for_leaks",
        "scan_markdown_for_leaks",
    })
    found: List[Tuple[str, str, str]] = []
    suite_dir = common.ROOT / common.SUITE
    for path in sorted(suite_dir.glob("test_*.py")):
        if path.name == "test_wiring.py":
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in tree.body:
            if not isinstance(node, ast.ClassDef):
                continue
            for item in node.body:
                if not isinstance(item, ast.FunctionDef) or not item.name.startswith("test_"):
                    continue
                uses_scanner = any(
                    (isinstance(sub, ast.Attribute) and sub.attr in scanner_names)
                    or (isinstance(sub, ast.Name) and sub.id in scanner_names)
                    for sub in ast.walk(item)
                )
                if uses_scanner:
                    found.append((f"tests.kmer_bench.{path.stem}", node.name, item.name))
    return found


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
        data = runners.loads_strict_json(common.GOLDEN_GRM.read_text(encoding="utf-8"))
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
        # Ruling 90 Finding 1: complete static scan (P1..P4 across all .py and .json files) covering
        # all 2 assembly, 15 run/archive, 4 BioSample, and 5 BioProject prefixes, paired with a
        # dynamic runtime check over every string handed to scan_for_leaks / scan_json_for_leaks.

        # 1. Self-check static P1..P4 and runtime matcher against all 26 registry prefixes built
        #    from ASCII codes (never passed to runners.scan_for_leaks / scan_json_for_leaks).
        asm_base = _from_codes(71, 67)
        sam_base = _from_codes(83, 65, 77)
        prj_base = _from_codes(80, 82, 74)
        all_registry_prefixes = (
            [asm_base + _from_codes(c, 95) for c in (65, 70)]
            + [_from_codes(a, 82, b) for a in (83, 69, 68) for b in (82, 88, 83, 80, 65)]
            + [sam_base + _from_codes(*sfx) for sfx in ((78,), (69,), (69, 65), (68,))]
            + [prj_base + _from_codes(*sfx) for sfx in ((78, 65), (69, 65), (69, 66), (68, 65), (68, 66))]
        )
        self.assertEqual(len(all_registry_prefixes), 26)
        for pfx in all_registry_prefixes:
            p1_digit = f'x = "{pfx}000123456"\n'
            p1_brace = f'x = f"{pfx}{{i}}"\n'
            p1_comment = f"# {pfx}000123456\n"
            p2_pct = f'x = "{pfx}%08d"\n'
            p2_comment = f"# {pfx}%08d\n"
            p3_lit = f'x = "{pfx}"\n'
            p3_comment = f'# "{pfx}"\n'
            p4_add = f'x = "{pfx[:2]}" + "{pfx[2:]}"\n'
            p4_seq = f'x = "".join(("{pfx[:2]}", "{pfx[2:]}"))\n'
            p4_fstr = f'x = f"{{\'{pfx[:2]}\'}}{{\'{pfx[2:]}\'}}"\n'
            p_json = f'{{"tag": "{pfx}000123456"}}\n'
            for form_name, snippet, sfx in (
                ("P1_digit", p1_digit, ".py"),
                ("P1_brace", p1_brace, ".py"),
                ("P1_comment", p1_comment, ".py"),
                ("P2_pct", p2_pct, ".py"),
                ("P2_comment", p2_comment, ".py"),
                ("P3_lit", p3_lit, ".py"),
                ("P3_comment", p3_comment, ".py"),
                ("P4_add", p4_add, ".py"),
                ("P4_seq", p4_seq, ".py"),
                ("P4_fstr", p4_fstr, ".py"),
                ("JSON", p_json, ".json"),
            ):
                self.assertTrue(
                    _scan_source_for_registry_prefixes(snippet, suffix=sfx),
                    f"static scan missed {form_name} for prefix family",
                )
            self.assertIsNotNone(_RUNTIME_REGISTRY_RE.search(f"id {pfx}123456"))

        # Confirm stand-in non-registry prefixes do not false-positive in P1..P4 or runtime matcher.
        for standin in (
            asm_base + _from_codes(90, 95),
            _from_codes(90, 82, 82),
            sam_base + _from_codes(78, 90),
            prj_base + _from_codes(78, 90),
        ):
            self.assertEqual(_scan_source_for_registry_prefixes(f'x = "{standin}000123456"\n'), [])
            self.assertEqual(_scan_source_for_registry_prefixes(f'x = "{standin}"\n'), [])
            self.assertEqual(
                _scan_source_for_registry_prefixes(f'x = "{standin[:2]}" + "{standin[2:]}"\n'),
                [],
            )
            self.assertIsNone(_RUNTIME_REGISTRY_RE.search(f"id {standin}123456"))

        # 2. Static scan of every .py and .json file under tests/kmer_bench/ (including this file).
        suite_dir = common.ROOT / common.SUITE
        checked_files = sorted(suite_dir.glob("*.py")) + sorted(suite_dir.glob("*.json"))
        self.assertGreaterEqual(len(checked_files), 6)
        for path in checked_files:
            text = path.read_text(encoding="utf-8")
            rel = path.relative_to(common.ROOT).as_posix()
            with self.subTest(static_file=rel):
                self.assertEqual(
                    _scan_source_for_registry_prefixes(text, suffix=path.suffix),
                    [],
                    f"registry prefix pattern found in {rel}",
                )

        # 3. Dynamic runtime check: wrap runners.scan_for_leaks and runners.scan_json_for_leaks
        #    while running every scanner-calling test method in sibling test modules plus golden JSON.
        discovered = _discover_scanner_tests()
        self.assertGreaterEqual(len(discovered), 5)

        runtime_hits: List[Tuple[str, str]] = []
        counters = {"strings": 0, "standins": 0}
        active_test = ["<init>"]

        orig_scan = runners.scan_for_leaks
        orig_scan_json = runners.scan_json_for_leaks

        def _inspect_str(value: str, fn_name: str) -> None:
            counters["strings"] += 1
            if _RUNTIME_REGISTRY_RE.search(value):
                runtime_hits.append((active_test[0], fn_name))
            if _RUNTIME_STANDIN_RE.search(value):
                counters["standins"] += 1

        def _wrapped_scan(text: str, *args: Any, **kwargs: Any):
            if isinstance(text, str):
                _inspect_str(text, "scan_for_leaks")
            return orig_scan(text, *args, **kwargs)

        def _wrapped_scan_json(obj: Any, *args: Any, **kwargs: Any):
            for s in _walk_json_strings(obj):
                _inspect_str(s, "scan_json_for_leaks")
            return orig_scan_json(obj, *args, **kwargs)

        runners.scan_for_leaks = _wrapped_scan
        runners.scan_json_for_leaks = _wrapped_scan_json
        res = unittest.TestResult()
        try:
            active_test[0] = "golden_grm.json"
            runners.scan_json_for_leaks(runners.loads_strict_json(common.GOLDEN_GRM.read_text(encoding="utf-8")))
            for mod_name, cls_name, method_name in discovered:
                mod = importlib.import_module(mod_name)
                cls = getattr(mod, cls_name)
                active_test[0] = f"{mod_name}.{cls_name}.{method_name}"
                cls(method_name).run(res)
        finally:
            runners.scan_for_leaks = orig_scan
            runners.scan_json_for_leaks = orig_scan_json

        self.assertEqual(
            runtime_hits,
            [],
            f"registry accession shape handed to leak scanner at runtime: {runtime_hits[:5]}",
        )
        self.assertTrue(res.wasSuccessful(), f"wrapped scanner tests failed: {res.failures + res.errors}")
        self.assertGreater(counters["strings"], 0)
        self.assertGreaterEqual(counters["standins"], 40)

    def test_all_json_reads_refuse_nonfinite_constants(self):
        # Ruling 90 Finding 9: every json.load/json.loads call in scripts/kmer-bench/ must pass a
        # non-None parse_constant handler, and every strict JSON reader helper must refuse NaN/Infinity.
        found_read_calls = 0
        for path in sorted(common.SCRIPT_DIR.glob("*.py")):
            tree = ast.parse(path.read_text(encoding="utf-8"))
            rel = path.relative_to(common.ROOT).as_posix()
            for node in ast.walk(tree):
                if isinstance(node, ast.ImportFrom) and node.module == "json":
                    imported = {a.name for a in node.names}
                    self.assertFalse(
                        imported & {"load", "loads"},
                        f"{rel}:{node.lineno} direct import of json.load/loads bypasses strict reader check",
                    )
                if (
                    isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr in ("load", "loads")
                    and isinstance(node.func.value, ast.Name)
                    and node.func.value.id == "json"
                ):
                    found_read_calls += 1
                    kw = {k.arg: k.value for k in node.keywords if k.arg}
                    self.assertIn(
                        "parse_constant",
                        kw,
                        f"{rel}:{node.lineno} json.{node.func.attr} missing parse_constant",
                    )
                    val = kw["parse_constant"]
                    self.assertFalse(
                        isinstance(val, ast.Constant) and val.value is None,
                        f"{rel}:{node.lineno} json.{node.func.attr} parse_constant must not be None",
                    )
        self.assertGreaterEqual(found_read_calls, 2)

        for label, reader in (
            ("parity.loads_strict_json", parity.loads_strict_json),
            ("runners.loads_strict_json", runners.loads_strict_json),
            ("generate_golden._loads_strict_json", generate_golden._loads_strict_json),
        ):
            self.assertEqual(reader('{"x": 1.5}'), {"x": 1.5}, label)
            for tok in ("NaN", "Infinity", "-Infinity"):
                with self.subTest(reader=label, token=tok):
                    with self.assertRaisesRegex(ValueError, "Non-finite JSON constant not allowed"):
                        reader(f'{{"x": {tok}}}')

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
