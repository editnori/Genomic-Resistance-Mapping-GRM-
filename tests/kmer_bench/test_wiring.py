"""Wiring and hygiene tests for tests/kmer_bench and scripts/kmer-bench."""

import ast
from dataclasses import dataclass
import gzip
import json
import os
import pathlib
import re
import sys
import tempfile
from typing import Any, List, Mapping, Optional, Sequence, Tuple
import unittest
import zlib

from tests.kmer_bench import common

parity = common.load_module("parity")
synthetic = common.load_module("synthetic")
runners = common.load_module("runners")
generate_golden = common.load_module("generate_golden")


@dataclass(frozen=True)
class _StaticPatterns:
    p1_re: re.Pattern
    p2_re: re.Pattern
    p3_raw_re: re.Pattern
    exact_prefix_re: re.Pattern
    boundary_prefix_re: re.Pattern
    bare_asm_prefix_re: Optional[re.Pattern]


def _build_static_patterns(
    prefix_body: str,
    bare_asm_body: Optional[str] = None,
) -> _StaticPatterns:
    return _StaticPatterns(
        p1_re=re.compile(r"(?<![A-Za-z0-9_])" + prefix_body + r"(?:\d|\{)"),
        p2_re=re.compile(r"(?<![A-Za-z0-9_])" + prefix_body + r"%"),
        p3_raw_re=re.compile(r"""(['"])""" + prefix_body + r"""\1"""),
        exact_prefix_re=re.compile(prefix_body),
        boundary_prefix_re=re.compile(r"(?<![A-Za-z0-9_])" + prefix_body + r"(?![A-Za-z0-9_])"),
        bare_asm_prefix_re=(
            re.compile(r"(?<![A-Za-z0-9_])" + bare_asm_body) if bare_asm_body is not None else None
        ),
    )


_REGISTRY_STATIC_PATTERNS = _build_static_patterns(
    common.REGISTRY_PREFIX_BODY,
    bare_asm_body=r"GC[AF]_",
)
_STANDIN_STATIC_PATTERNS = _build_static_patterns(
    common.STANDIN_PREFIX_BODY,
    bare_asm_body=r"GCZ_",
)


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
                and isinstance(item.value.value, str)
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


def _check_piece_sequence(
    pieces: Sequence[Optional[str]],
    hits: List[str],
    tag: str,
    *,
    patterns: _StaticPatterns = _REGISTRY_STATIC_PATTERNS,
) -> None:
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
                if patterns.exact_prefix_re.fullmatch(joined):
                    hits.append(f"{tag}:exact")
                    continue
                if patterns.p1_re.search(joined):
                    hits.append(f"{tag}:p1")
                    continue
                if patterns.p2_re.search(joined):
                    hits.append(f"{tag}:p2")
                    continue
                boundaries = [sum(len(p) for p in window[:k]) for k in range(1, len(window))]
                for m in patterns.boundary_prefix_re.finditer(joined):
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


def _scan_source_for_registry_prefixes(
    text: str,
    *,
    suffix: str = ".py",
    patterns: _StaticPatterns = _REGISTRY_STATIC_PATTERNS,
) -> List[str]:
    """Scans source or data text (P1..P4) for any prefix matching `patterns`."""
    hits: List[str] = []
    if patterns.p1_re.search(text):
        hits.append("P1")
    if patterns.bare_asm_prefix_re is not None and patterns.bare_asm_prefix_re.search(text):
        hits.append("P1_asm")
    if patterns.p2_re.search(text):
        hits.append("P2")
    if patterns.p3_raw_re.search(text):
        hits.append("P3_raw")

    if suffix == ".py":
        tree = ast.parse(text)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                s = node.value
                if patterns.exact_prefix_re.fullmatch(s):
                    hits.append(f"P3:{node.lineno}")
                if patterns.p1_re.search(s):
                    hits.append(f"P1_ast:{node.lineno}")
                if patterns.p2_re.search(s):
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
                _check_piece_sequence(f_pieces, hits, f"P4_fstr:{node.lineno}", patterns=patterns)
            elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
                ops = _flatten_add_operands(node)
                _check_piece_sequence(
                    [_const_str(op) for op in ops],
                    hits,
                    f"P4_add:{node.lineno}",
                    patterns=patterns,
                )
            elif isinstance(node, (ast.Tuple, ast.List)):
                _check_piece_sequence(
                    [_const_str(el) for el in node.elts],
                    hits,
                    f"P4_seq:{node.lineno}",
                    patterns=patterns,
                )
            elif isinstance(node, ast.Call):
                _check_piece_sequence(
                    [_const_str(arg) for arg in node.args],
                    hits,
                    f"P4_args:{node.lineno}",
                    patterns=patterns,
                )
    elif suffix == ".json":
        data = runners.loads_strict_json(text)

        def _visit_json(val: Any) -> None:
            if isinstance(val, str):
                if patterns.exact_prefix_re.fullmatch(val):
                    hits.append("P3_json")
                if patterns.p1_re.search(val):
                    hits.append("P1_json")
                if patterns.p2_re.search(val):
                    hits.append("P2_json")
                if patterns.bare_asm_prefix_re is not None and patterns.bare_asm_prefix_re.search(val):
                    hits.append("P1_asm_json")
            elif isinstance(val, Mapping):
                for k, v in val.items():
                    _visit_json(str(k))
                    _visit_json(v)
            elif isinstance(val, list):
                _check_piece_sequence(
                    [el if isinstance(el, str) else None for el in val],
                    hits,
                    "P4_json",
                    patterns=patterns,
                )
                for item in val:
                    _visit_json(item)

        _visit_json(data)

    return hits


class _UnreadableTextFileError(ValueError):
    """Raised when a suite file cannot be decoded cleanly as text."""


_GZIP_MAGIC = b"\x1f\x8b"
_UTF32_LE_BOM = b"\xff\xfe\x00\x00"
_UTF32_BE_BOM = b"\x00\x00\xfe\xff"
_UTF16_LE_BOM = b"\xff\xfe"
_UTF16_BE_BOM = b"\xfe\xff"
_UTF8_BOM = b"\xef\xbb\xbf"
_ALLOWED_ASCII_CONTROLS = frozenset({0x09, 0x0A, 0x0B, 0x0C, 0x0D})


def _has_disallowed_control_chars(text: str) -> bool:
    for ch in text:
        code = ord(ch)
        if code < 0x20 and code not in _ALLOWED_ASCII_CONTROLS:
            return True
        if code == 0x7F or 0x80 <= code <= 0x9F:
            return True
    return False


def _decode_text_bytes(raw: bytes) -> Tuple[str, bool]:
    """Decompresses gzip by magic bytes and decodes BOM-marked, UTF-8, or printable latin-1 text."""
    was_gzip = False
    if raw.startswith(_GZIP_MAGIC):
        was_gzip = True
        try:
            raw = gzip.decompress(raw)
        except (OSError, EOFError, zlib.error) as exc:
            raise _UnreadableTextFileError("corrupt_gzip") from exc

    text: Optional[str] = None
    for bom, encoding, label in (
        (_UTF32_LE_BOM, "utf-32-le", "utf32_le"),
        (_UTF32_BE_BOM, "utf-32-be", "utf32_be"),
        (_UTF16_LE_BOM, "utf-16-le", "utf16_le"),
        (_UTF16_BE_BOM, "utf-16-be", "utf16_be"),
        (_UTF8_BOM, "utf-8", "utf8_bom"),
    ):
        if raw.startswith(bom):
            try:
                text = raw[len(bom) :].decode(encoding)
            except UnicodeDecodeError as exc:
                raise _UnreadableTextFileError(f"invalid_{label}") from exc
            break

    if text is None:
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            text = raw.decode("latin-1")

    if _has_disallowed_control_chars(text):
        raise _UnreadableTextFileError("non_text_binary")

    return text, was_gzip


def _iter_suite_files(suite_dir: pathlib.Path) -> List[pathlib.Path]:
    """Returns every file outside __pycache__ under suite_dir at any depth, sorted deterministically."""
    files: List[pathlib.Path] = []
    for path in sorted(suite_dir.rglob("*")):
        if not path.is_file():
            continue
        rel_parts = path.relative_to(suite_dir).parts
        if "__pycache__" in rel_parts:
            continue
        files.append(path)
    return files


def _read_text_file_with_meta(path: pathlib.Path) -> Tuple[str, bool]:
    """Reads a text or gzip-compressed text file, raising _UnreadableTextFileError on binary/corrupt data."""
    return _decode_text_bytes(path.read_bytes())


def _read_text_file(path: pathlib.Path) -> str:
    """Reads a text or gzip-compressed text file using magic bytes and BOM detection."""
    text, _ = _read_text_file_with_meta(path)
    return text


def _effective_text_suffix(path: pathlib.Path, was_gzip: bool) -> str:
    if was_gzip and path.suffix.lower() == ".gz" and len(path.suffixes) >= 2:
        return path.suffixes[-2].lower()
    return path.suffix.lower()


def _scan_directory(
    root_dir: pathlib.Path,
    *,
    patterns: _StaticPatterns = _REGISTRY_STATIC_PATTERNS,
) -> Tuple[List[str], List[Tuple[str, List[str]]]]:
    """Recursively scans every file outside __pycache__ under root_dir for matching prefix forms."""
    scanned: List[str] = []
    findings: List[Tuple[str, List[str]]] = []
    for path in _iter_suite_files(root_dir):
        rel = path.relative_to(root_dir).as_posix()
        scanned.append(rel)
        try:
            text, was_gzip = _read_text_file_with_meta(path)
        except _UnreadableTextFileError as exc:
            findings.append((rel, [f"unreadable_file:{exc}"]))
            continue
        hits = _scan_source_for_registry_prefixes(
            text,
            suffix=_effective_text_suffix(path, was_gzip),
            patterns=patterns,
        )
        if hits:
            findings.append((rel, hits))
    return scanned, findings


def _flatten_suite(suite: unittest.TestSuite) -> List[unittest.TestCase]:
    cases: List[unittest.TestCase] = []
    for item in suite:
        if isinstance(item, unittest.TestSuite):
            cases.extend(_flatten_suite(item))
        else:
            cases.append(item)
    return cases


def _discover_sibling_tests() -> List[unittest.TestCase]:
    """Discovers every non-wiring TestCase under tests/kmer_bench/ in deterministic order."""
    loader = unittest.TestLoader()
    discovered = loader.discover(
        start_dir=str(common.ROOT / common.SUITE),
        top_level_dir=str(common.ROOT),
    )
    excluded_modules = {"tests.kmer_bench.test_wiring", __name__}
    siblings = [
        case
        for case in _flatten_suite(discovered)
        if case.__class__.__module__ not in excluded_modules
    ]
    siblings.sort(key=lambda c: c.id())
    return siblings


def _run_cases_under_guard(
    cases: Sequence[unittest.TestCase],
    guard: common.ScannerGuard,
) -> unittest.TestResult:
    """Runs each TestCase while recording its context on `guard`."""
    res = unittest.TestResult()
    for case in cases:
        prev_ctx = guard.set_context(case.id())
        try:
            case.run(res)
        finally:
            guard.set_context(prev_ctx)
            guard.observed_tests.add(case.id())
    return res


def suite_count() -> int:
    loader = unittest.TestLoader()
    return loader.discover(start_dir=str(common.ROOT / common.SUITE), top_level_dir=str(common.ROOT)).countTestCases()


class Wiring(common.GuardedTestCase):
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
            "argparse", "ast", "collections", "contextlib", "dataclasses", "errno", "gzip", "hashlib",
            "importlib", "io", "json", "math", "os", "pathlib", "re", "shlex", "shutil", "statistics",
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
        # Ruling 94 Findings 1 & 3 + recursive static scan:
        # 1. Self-check static P1..P4 against all 26 registry prefixes built from ASCII codes on
        #    digit-free forms ONLY (zero registry prefix + digit strings constructed anywhere).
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
            p1_brace = f'x = f"{pfx}{{x}}"\n'
            p1_brace_comment = f"# {pfx}{{x}}\n"
            p2_pct = f'x = "{pfx}%d"\n'
            p2_comment = f"# {pfx}%d\n"
            p3_lit = f'x = "{pfx}"\n'
            p3_comment = f'# "{pfx}"\n'
            p4_add = f'x = "{pfx[:2]}" + "{pfx[2:]}"\n'
            p4_seq = f'x = "".join(("{pfx[:2]}", "{pfx[2:]}"))\n'
            p4_fstr = f'x = f"{{\'{pfx[:2]}\'}}{{\'{pfx[2:]}\'}}"\n'
            p_json_lit = f'{{"tag": "{pfx}"}}\n'
            p_json_brace = f'{{"tag": "{pfx}{{x}}"}}\n'
            p_json_parts = f'{{"parts": ["{pfx[:2]}", "{pfx[2:]}"]}}\n'
            p_tsv_brace = f"col\t{pfx}{{x}}\n"
            for form_name, snippet, sfx in (
                ("P1_brace", p1_brace, ".py"),
                ("P1_brace_comment", p1_brace_comment, ".py"),
                ("P2_pct", p2_pct, ".py"),
                ("P2_comment", p2_comment, ".py"),
                ("P3_lit", p3_lit, ".py"),
                ("P3_comment", p3_comment, ".py"),
                ("P4_add", p4_add, ".py"),
                ("P4_seq", p4_seq, ".py"),
                ("P4_fstr", p4_fstr, ".py"),
                ("JSON_lit", p_json_lit, ".json"),
                ("JSON_brace", p_json_brace, ".json"),
                ("JSON_parts", p_json_parts, ".json"),
                ("TSV_brace", p_tsv_brace, ".tsv"),
            ):
                self.assertTrue(
                    _scan_source_for_registry_prefixes(snippet, suffix=sfx),
                    f"static scan missed {form_name} for prefix family",
                )
            self.assertIsNotNone(_REGISTRY_STATIC_PATTERNS.exact_prefix_re.fullmatch(pfx))

        # Confirm stand-in non-registry prefixes do not false-positive in registry static or runtime matchers.
        standin_prefixes = (
            asm_base + _from_codes(90, 95),
            _from_codes(90, 82, 82),
            sam_base + _from_codes(78, 90),
            prj_base + _from_codes(78, 90),
        )
        for standin in standin_prefixes:
            self.assertEqual(_scan_source_for_registry_prefixes(f'x = "{standin}000123456"\n'), [])
            self.assertEqual(_scan_source_for_registry_prefixes(f'x = "{standin}"\n'), [])
            self.assertEqual(
                _scan_source_for_registry_prefixes(f'x = "{standin[:2]}" + "{standin[2:]}"\n'),
                [],
            )
            self.assertIsNone(common.RUNTIME_REGISTRY_RE.search(f"id {standin}123456"))

        # 2. Recursive static scan of EVERY non-bytecode file under tests/kmer_bench/ at any depth.
        suite_dir = common.ROOT / common.SUITE
        scanned, findings = _scan_directory(suite_dir, patterns=_REGISTRY_STATIC_PATTERNS)
        self.assertGreaterEqual(len(scanned), 7)
        for rel, hits in findings:
            with self.subTest(static_file=rel):
                self.assertEqual(hits, [], f"registry prefix pattern found in {rel}")
        self.assertEqual(findings, [])

        # 3. Dynamic runtime check across ALL non-wiring sibling tests plus golden_grm.json under the
        #    suite-wide scanner guard (runs any sibling tests not already observed in this process,
        #    so running test_wiring.py alone still covers every test in parity, runners, synthetic).
        guard = common.get_suite_scanner_guard()
        sibling_cases = _discover_sibling_tests()
        self.assertGreaterEqual(len(sibling_cases), 60)

        prev_ctx = guard.set_context("golden_grm.json")
        try:
            runners.scan_json_for_leaks(
                runners.loads_strict_json(common.GOLDEN_GRM.read_text(encoding="utf-8"))
            )
        finally:
            guard.set_context(prev_ctx)

        unobserved = [case for case in sibling_cases if case.id() not in guard.observed_tests]
        res = _run_cases_under_guard(unobserved, guard)

        self.assertEqual(
            guard.hits,
            [],
            f"registry accession shape handed to leak scanner at runtime: {guard.hits[:5]}",
        )
        self.assertTrue(res.wasSuccessful(), f"wrapped sibling tests failed: {res.failures + res.errors}")
        missing_after = [case.id() for case in sibling_cases if case.id() not in guard.observed_tests]
        self.assertEqual(missing_after, [], f"sibling tests not observed under scanner guard: {missing_after[:5]}")
        self.assertGreater(guard.strings_checked, 0)
        self.assertGreater(guard.scan_calls, 0)
        self.assertGreater(guard.scan_json_calls, 0)
        self.assertGreaterEqual(guard.standin_hits, 40)

    def test_scanner_guard_records_and_raises_on_standin_shapes(self):
        # Ruling 94 Finding 2 (kills W20 and wrapper removal): verify the active suite guard wraps
        # BOTH scan_for_leaks and scan_json_for_leaks, and run the exact same ScannerGuard wrap
        # with the stand-in matcher on stand-in shapes (zero registry shapes built).
        self.assertEqual(
            common.ScannerGuard().pattern.pattern,
            common.RUNTIME_REGISTRY_RE.pattern,
        )
        self.assertEqual(
            common.RUNTIME_REGISTRY_RE.pattern,
            common.build_runtime_accession_re(common.REGISTRY_PREFIX_BODY).pattern,
        )

        suite_guard = common.get_suite_scanner_guard()
        self.assertEqual(suite_guard.pattern.pattern, common.RUNTIME_REGISTRY_RE.pattern)
        scan_before = suite_guard.scan_calls
        json_before = suite_guard.scan_json_calls
        self.assertEqual(runners.scan_for_leaks("clean synthetic probe"), [])
        self.assertEqual(runners.scan_json_for_leaks({"probe": "clean"}), [])
        self.assertGreater(suite_guard.scan_calls, scan_before)
        self.assertGreater(suite_guard.scan_json_calls, json_before)
        self.assertEqual(suite_guard.hits, [])

        asm_standin = "".join(("GC", "Z_", "000123456"))
        run_standin = "".join(("Z", "RR", "123456"))
        sam_standin = "".join(("SAM", "NZ", "00123456"))
        prj_standin = "".join(("PRJ", "NZ", "0123456"))

        # 1. Direct scan_for_leaks, indirect _sanitize_stderr_tail, and _run_cases_under_guard.
        with common.scanner_guard_scope(
            runners,
            pattern=common.RUNTIME_STANDIN_RE,
            standin_pattern=None,
        ) as guard:
            guard.set_context("standin_direct")
            self.assertEqual(runners.scan_for_leaks("clean line"), [])
            self.assertEqual(guard.hits, [])

            with self.assertRaises(AssertionError) as cm_direct:
                runners.scan_for_leaks(f"asm {asm_standin} here")
            self.assertEqual(len(guard.hits), 1)
            self.assertEqual(guard.hits[0], ("standin_direct", "scan_for_leaks"))
            self.assertNotIn(asm_standin, str(cm_direct.exception))

            with self.assertRaises(AssertionError) as cm_stderr:
                runners._sanitize_stderr_tail(
                    f"stderr line with {run_standin}",
                    common.ROOT,
                    common.ROOT,
                )
            self.assertEqual(len(guard.hits), 2)
            self.assertEqual(guard.hits[1], ("standin_direct", "scan_for_leaks"))
            self.assertNotIn(run_standin, str(cm_stderr.exception))

            class _StandinProbeCase(unittest.TestCase):
                def test_probe(self_inner):
                    runners._sanitize_stderr_tail(
                        f"nested call with {run_standin}",
                        common.ROOT,
                        common.ROOT,
                    )

            probe_case = _StandinProbeCase("test_probe")
            probe_res = _run_cases_under_guard([probe_case], guard)
            self.assertFalse(probe_res.wasSuccessful())
            self.assertEqual(len(guard.hits), 3)
            self.assertEqual(guard.hits[2], (probe_case.id(), "scan_for_leaks"))
            self.assertIn(probe_case.id(), guard.observed_tests)

        # 2. Wrapped scan_json_for_leaks catches nested JSON values AND JSON keys directly.
        with common.scanner_guard_scope(
            runners,
            pattern=common.RUNTIME_STANDIN_RE,
            standin_pattern=None,
        ) as guard:
            guard.set_context("standin_json")
            self.assertEqual(runners.scan_json_for_leaks({"nested": ["clean"]}), [])
            self.assertEqual(guard.hits, [])
            self.assertEqual(guard.scan_json_calls, 1)

            with self.assertRaises(AssertionError) as cm_json_val:
                runners.scan_json_for_leaks({"outer": [{"inner": f"sample {sam_standin}"}]})
            self.assertEqual(len(guard.hits), 1)
            self.assertEqual(guard.hits[0], ("standin_json", "scan_json_for_leaks"))
            self.assertEqual(guard.scan_json_calls, 2)
            self.assertNotIn(sam_standin, str(cm_json_val.exception))

            with self.assertRaises(AssertionError) as cm_json_key:
                runners.scan_json_for_leaks({prj_standin: "clean"})
            self.assertEqual(len(guard.hits), 2)
            self.assertEqual(guard.hits[1], ("standin_json", "scan_json_for_leaks"))
            self.assertEqual(guard.scan_json_calls, 3)
            self.assertNotIn(prj_standin, str(cm_json_key.exception))

        # 3. Digit-length, version suffix, and negative boundary checks on stand-in prefixes only.
        for standin in (
            "".join(("GC", "Z_")),
            "".join(("Z", "RR")),
            "".join(("SAM", "NZ")),
            "".join(("PRJ", "NZ")),
        ):
            for n_digits in (6, 7, 9):
                digits = "1" * n_digits
                self.assertIsNotNone(common.RUNTIME_STANDIN_RE.search(f"id {standin}{digits}"))
                self.assertIsNotNone(common.RUNTIME_STANDIN_RE.search(f"id {standin}{digits}.1"))
            for bad_prefix in ("X", "_", "9"):
                self.assertIsNone(common.RUNTIME_STANDIN_RE.search(f"{bad_prefix}{standin}123456"))
            self.assertIsNone(common.RUNTIME_STANDIN_RE.search(f"id {standin}abc"))

        self.assertEqual(suite_guard.hits, [])

    def test_guarded_cli_subprocess_catches_standin_shapes_and_passes_clean(self):
        # Ruling 97 Finding 1 + Ruling 120 Steps 1-2 (kills Plant R3, H23, H06, H07): every cli.py
        # subprocess runs through common.py's scanner-guard bootstrap, enforced both statically
        # and at runtime via common._GuardedPopen on subprocess.Popen, with env and isolated=True
        # forwarded faithfully under both -s -P -B -W error and -I -B -W error.
        self.assertEqual(
            common._GUARD_PATTERNS["registry"].pattern,
            common.RUNTIME_REGISTRY_RE.pattern,
        )
        self.assertEqual(
            common._GUARD_PATTERNS["standin"].pattern,
            common.RUNTIME_STANDIN_RE.pattern,
        )

        # Runtime subprocess.Popen hook (kills H23 + Plant R3 across direct, relative, -c, shell,
        # -m cli, and bootstrap-without---guard-mode invocations).
        with self.subTest(check="popen_guard_installed"):
            self.assertIs(common.subprocess.Popen, common._GuardedPopen)
            self.assertTrue(issubclass(common._GuardedPopen, common._RAW_POPEN))

        with self.subTest(check="popen_blocks_direct_cli_path"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                common.subprocess.run([sys.executable, str(common.SCRIPT_DIR / "cli.py"), "--help"])

        with self.subTest(check="popen_blocks_relative_cli_path"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                with common.subprocess.Popen(
                    [sys.executable, "scripts/kmer-bench/cli.py", "--help"],
                    cwd=common.ROOT,
                ):
                    pass

        with self.subTest(check="popen_blocks_cwd_script_dir_cli_path"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                with common.subprocess.Popen(
                    [sys.executable, "cli.py", "--help"],
                    cwd=common.SCRIPT_DIR,
                ):
                    pass

        with self.subTest(check="popen_blocks_inline_dash_c_bypass"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                common.subprocess.run(
                    [
                        sys.executable,
                        "-c",
                        f"import runpy; runpy.run_path({str(common.SCRIPT_DIR / 'cli.py')!r})",
                    ]
                )

        with self.subTest(check="popen_blocks_shell_true_bypass"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                common.subprocess.run(
                    f"{sys.executable} {common.SCRIPT_DIR / 'cli.py'} --help",
                    shell=True,
                )

        with self.subTest(check="popen_blocks_dash_m_cli_in_script_dir"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                common.subprocess.run(
                    [sys.executable, "-m", "cli", "--help"],
                    cwd=common.SCRIPT_DIR,
                )

        with self.subTest(check="popen_blocks_bootstrap_without_guard_mode"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                common.subprocess.run(
                    [sys.executable, str(common._COMMON_BOOTSTRAP_PATH), "--", "--help"]
                )

        with self.subTest(check="popen_blocks_bootstrap_invalid_guard_mode"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                common.subprocess.run(
                    [
                        sys.executable,
                        str(common._COMMON_BOOTSTRAP_PATH),
                        "--guard-mode",
                        "invalid",
                        "--",
                        "--help",
                    ]
                )

        with self.subTest(check="popen_blocks_bootstrap_missing_separator"):
            with self.assertRaisesRegex(AssertionError, "unguarded cli.py subprocess blocked"):
                common.subprocess.run(
                    [
                        sys.executable,
                        str(common._COMMON_BOOTSTRAP_PATH),
                        "--guard-mode",
                        "registry",
                        "--help",
                    ]
                )

        # Ensure every test_*.py file routes CLI subprocesses through common.run_guarded_cli_subprocess
        # and no test_*.py other than test_wiring.py reaches for .subprocess / raw Popen attributes.
        for path in sorted((common.ROOT / common.SUITE).glob("test_*.py")):
            tree = ast.parse(path.read_text(encoding="utf-8"))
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
            self.assertNotIn(
                "subprocess",
                imports,
                f"{path.name} must use common.run_guarded_cli_subprocess instead of direct subprocess",
            )
            if path.name != "test_wiring.py":
                forbidden_attrs = {
                    n.attr
                    for n in ast.walk(tree)
                    if isinstance(n, ast.Attribute)
                    and n.attr in ("subprocess", "_RAW_POPEN", "_GuardedPopen")
                }
                self.assertEqual(
                    forbidden_attrs,
                    set(),
                    f"{path.name} must not access {sorted(forbidden_attrs)} directly",
                )

        # ZRX is a stand-in experiment prefix not flagged by runners.py itself, mirroring Plant R3
        # without ever constructing a real registry shape.
        exp_standin = "".join(("Z", "RX", "001234"))
        self.assertEqual(runners.scan_for_leaks(exp_standin), [])
        self.assertIsNone(common.RUNTIME_REGISTRY_RE.search(exp_standin))
        self.assertIsNotNone(common.RUNTIME_STANDIN_RE.search(exp_standin))

        spec = synthetic.CohortSpec(
            seed=17,
            n_genomes=2,
            k=15,
            min_support=2,
            core_len=240,
            n_core_contigs=2,
            n_accessory_genes=1,
            accessory_len=80,
            snp_rate=0.01,
            n_plasmids=0,
            plasmid_len=120,
            plasmid_copy_numbers=(),
            generate_reads=False,
        )
        base_env = {
            "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
            "PYTHONHASHSEED": "4242",
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            clean_cohort = root / "clean_cohort"
            synthetic.generate_cohort(clean_cohort, spec)

            # 1. Clean cohort passes under registry mode, stand-in mode with hashseed, and -I mode.
            for label, mode, isolated, env in (
                ("clean_registry", "registry", False, base_env),
                ("clean_standin_hashseed", "standin", False, base_env),
                ("clean_standin_isolated", "standin", True, {"PATH": base_env["PATH"]}),
            ):
                out_dir = root / label
                proc = common.run_guarded_cli_subprocess(
                    [
                        "run", "--cohort-dir", str(clean_cohort), "--out-dir", str(out_dir),
                        "--workloads", "T1", "--tools", "grm", "--k", "15", "--mock",
                    ],
                    env=env,
                    isolated=isolated,
                    guard_mode=mode,
                )
                self.assertEqual(proc.returncode, 0, f"{label}: {proc.stderr}")
                self.assertTrue((out_dir / "bench.json").is_file(), label)

            # 2. Planted stand-in shape in manifest spec.seed (Plant R3 path -> scan_json_for_leaks):
            #    registry mode passes (not a registry shape and not flagged by runners.py),
            #    while stand-in mode fails non-zero in both hashseed and -I child processes.
            planted_cohort = root / "planted_cohort"
            synthetic.generate_cohort(planted_cohort, spec)
            manifest_path = planted_cohort / "manifest.json"
            manifest = runners.loads_strict_json(manifest_path.read_text(encoding="utf-8"))
            manifest["spec"]["seed"] = exp_standin
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n",
                encoding="utf-8",
            )

            reg_out = root / "planted_registry_ok"
            proc_reg = common.run_guarded_cli_subprocess(
                [
                    "run", "--cohort-dir", str(planted_cohort), "--out-dir", str(reg_out),
                    "--workloads", "T1", "--tools", "grm", "--k", "15", "--mock",
                ],
                env=base_env,
                guard_mode="registry",
            )
            self.assertEqual(proc_reg.returncode, 0, proc_reg.stderr)

            for label, isolated, env in (
                ("planted_standin_hashseed", False, base_env),
                ("planted_standin_isolated", True, {"PATH": base_env["PATH"]}),
            ):
                out_dir = root / label
                proc = common.run_guarded_cli_subprocess(
                    [
                        "run", "--cohort-dir", str(planted_cohort), "--out-dir", str(out_dir),
                        "--workloads", "T1", "--tools", "grm", "--k", "15", "--mock",
                    ],
                    env=env,
                    isolated=isolated,
                    guard_mode="standin",
                )
                self.assertNotEqual(proc.returncode, 0, label)
                self.assertIn("scanner guard failure (standin)", proc.stderr, label)
                self.assertIn("scan_json_for_leaks", proc.stderr, label)
                self.assertNotIn(exp_standin, proc.stderr, label)
                self.assertFalse((out_dir / "bench.json").exists(), label)

            # 3. Planted stand-in shape reaching scan_for_leaks in a summarize child process.
            bench_doc = runners.loads_strict_json(
                (root / "clean_registry" / "bench.json").read_text(encoding="utf-8")
            )
            bench_doc["results"][0]["variant"] = exp_standin
            planted_bench = root / "planted_bench.json"
            planted_bench.write_text(
                json.dumps(bench_doc, indent=2, sort_keys=True, allow_nan=False) + "\n",
                encoding="utf-8",
            )

            ok_tsv = root / "sum_reg.tsv"
            proc_sum_reg = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(planted_bench),
                    "--include-mock", "--tsv-out", str(ok_tsv),
                ],
                env=base_env,
                guard_mode="registry",
            )
            self.assertEqual(proc_sum_reg.returncode, 0, proc_sum_reg.stderr)
            self.assertTrue(ok_tsv.is_file())

            blocked_tsv = root / "sum_standin.tsv"
            proc_sum_standin = common.run_guarded_cli_subprocess(
                [
                    "summarize", "--inputs", str(planted_bench),
                    "--include-mock", "--tsv-out", str(blocked_tsv),
                ],
                env=base_env,
                guard_mode="standin",
            )
            self.assertNotEqual(proc_sum_standin.returncode, 0)
            self.assertIn("scanner guard failure (standin)", proc_sum_standin.stderr)
            self.assertIn("scan_for_leaks", proc_sum_standin.stderr)
            self.assertNotIn(exp_standin, proc_sum_standin.stderr)
            self.assertFalse(blocked_tsv.exists())

            # 4. Ruling 120 Step 2 (kills H06 env drop and H07 isolated=True ignore):
            #    prove end-to-end via sitecustomize.py on PYTHONPATH (runs under -s -P, ignored under -I)
            #    and verify exact env and Python flags passed into _GuardedPopen.
            clean_bench_path = root / "clean_registry" / "bench.json"
            probe_dir = root / "sitecustomize_probe"
            probe_dir.mkdir()
            (probe_dir / "sitecustomize.py").write_text(
                "import os\n"
                "import pathlib\n"
                "out_path = os.environ.get('GRM_ENV_PROBE_OUT')\n"
                "if out_path:\n"
                "    pathlib.Path(out_path).write_text(\n"
                "        os.environ.get('GRM_ENV_PROBE_TOKEN', ''),\n"
                "        encoding='utf-8',\n"
                "    )\n",
                encoding="utf-8",
            )

            with self.subTest(check="h06_env_forwarded_end_to_end"):
                marker_env = root / "env_probe_marker.txt"
                env_tsv = root / "env_probe.tsv"
                proc_env = common.run_guarded_cli_subprocess(
                    [
                        "summarize", "--inputs", str(clean_bench_path),
                        "--include-mock", "--tsv-out", str(env_tsv),
                    ],
                    env={
                        "PATH": base_env["PATH"],
                        "PYTHONPATH": str(probe_dir),
                        "GRM_ENV_PROBE_OUT": str(marker_env),
                        "GRM_ENV_PROBE_TOKEN": "env_forwarded_7919",
                    },
                    isolated=False,
                )
                self.assertEqual(proc_env.returncode, 0, proc_env.stderr)
                self.assertTrue(env_tsv.is_file())
                self.assertTrue(
                    marker_env.is_file(),
                    "run_guarded_cli_subprocess dropped env or PYTHONPATH under isolated=False",
                )
                self.assertEqual(marker_env.read_text(encoding="utf-8"), "env_forwarded_7919")

            with self.subTest(check="h07_isolated_ignores_pythonpath_end_to_end"):
                marker_iso = root / "iso_probe_marker.txt"
                iso_tsv = root / "iso_probe.tsv"
                proc_iso = common.run_guarded_cli_subprocess(
                    [
                        "summarize", "--inputs", str(clean_bench_path),
                        "--include-mock", "--tsv-out", str(iso_tsv),
                    ],
                    env={
                        "PATH": base_env["PATH"],
                        "PYTHONPATH": str(probe_dir),
                        "GRM_ENV_PROBE_OUT": str(marker_iso),
                        "GRM_ENV_PROBE_TOKEN": "must_not_run",
                    },
                    isolated=True,
                )
                self.assertEqual(proc_iso.returncode, 0, proc_iso.stderr)
                self.assertTrue(iso_tsv.is_file())
                self.assertFalse(
                    marker_iso.exists(),
                    "run_guarded_cli_subprocess ignored isolated=True (PYTHONPATH sitecustomize ran)",
                )

            with self.subTest(check="h06_h07_popen_spy_exact_env_and_flags"):
                spy_calls: List[Tuple[List[str], Mapping[str, Any]]] = []

                class _SpyGuardedPopen(common._GuardedPopen):
                    def __init__(self_inner, args: Any, *pargs: Any, **kwargs: Any) -> None:
                        spy_calls.append((list(args), dict(kwargs)))
                        super().__init__(args, *pargs, **kwargs)

                prev_popen = common.subprocess.Popen
                common.subprocess.Popen = _SpyGuardedPopen  # type: ignore[misc]
                try:
                    custom_env = {
                        "PATH": base_env["PATH"],
                        "PYTHONHASHSEED": "4242",
                        "GRM_SPY_MARKER": "spy_7919",
                    }
                    p_non_iso = common.run_guarded_cli_subprocess(
                        [
                            "summarize", "--inputs", str(clean_bench_path),
                            "--include-mock", "--tsv-out", str(root / "spy_non_iso.tsv"),
                        ],
                        env=custom_env,
                        isolated=False,
                    )
                    self.assertEqual(p_non_iso.returncode, 0, p_non_iso.stderr)

                    p_iso = common.run_guarded_cli_subprocess(
                        [
                            "summarize", "--inputs", str(clean_bench_path),
                            "--include-mock", "--tsv-out", str(root / "spy_iso.tsv"),
                        ],
                        env=custom_env,
                        isolated=True,
                    )
                    self.assertEqual(p_iso.returncode, 0, p_iso.stderr)
                finally:
                    common.subprocess.Popen = prev_popen

                self.assertEqual(len(spy_calls), 2)
                non_iso_argv, non_iso_kw = spy_calls[0]
                iso_argv, iso_kw = spy_calls[1]

                self.assertEqual(non_iso_kw.get("env"), custom_env)
                self.assertEqual(iso_kw.get("env"), custom_env)

                non_iso_boot_idx = non_iso_argv.index(str(common._COMMON_BOOTSTRAP_PATH))
                non_iso_flags = non_iso_argv[1:non_iso_boot_idx]
                self.assertIn("-s", non_iso_flags)
                self.assertIn("-P", non_iso_flags)
                self.assertNotIn("-I", non_iso_flags)

                iso_boot_idx = iso_argv.index(str(common._COMMON_BOOTSTRAP_PATH))
                iso_flags = iso_argv[1:iso_boot_idx]
                self.assertIn("-I", iso_flags)
                self.assertNotIn("-s", iso_flags)
                self.assertNotIn("-P", iso_flags)

    def test_static_scan_walks_all_text_files_recursively(self):
        # Ruling 94 Finding 3 + Ruling 97 Findings 2-4 (kills S5, S6, S8, G12, G13):
        # verify digit forms, version suffixes, negative boundary controls, recursive walking
        # across hidden files/dirs and non-__pycache__ .pyc files, UTF-8/BOM/UTF-16/UTF-32/latin-1/gzip
        # decoding, and fail-closed flagging of unreadable binary or corrupt files using stand-ins only.
        standins = (
            "".join(("GC", "Z_")),
            "".join(("Z", "RR")),
            "".join(("Z", "RX")),
            "".join(("SAM", "NZ")),
            "".join(("PRJ", "NZ")),
        )
        for standin in standins:
            for n_digits in (6, 7, 9):
                digits = "2" * n_digits
                for form_name, snippet, sfx in (
                    ("py_digit", f'x = "{standin}{digits}"\n', ".py"),
                    ("py_ver", f'x = "{standin}{digits}.1"\n', ".py"),
                    ("py_comment", f"# {standin}{digits}\n", ".py"),
                    ("json_digit", f'{{"tag": "{standin}{digits}"}}\n', ".json"),
                    ("tsv_digit", f"sample\t{standin}{digits}\n", ".tsv"),
                    ("txt_ver", f"entry {standin}{digits}.1\n", ".txt"),
                ):
                    with self.subTest(standin=standin, n_digits=n_digits, form=form_name):
                        self.assertTrue(
                            _scan_source_for_registry_prefixes(
                                snippet,
                                suffix=sfx,
                                patterns=_STANDIN_STATIC_PATTERNS,
                            )
                        )
            for bad_prefix in ("X", "_", "9"):
                self.assertEqual(
                    _scan_source_for_registry_prefixes(
                        f'x = "{bad_prefix}{standin}123456"\n',
                        suffix=".py",
                        patterns=_STANDIN_STATIC_PATTERNS,
                    ),
                    [],
                )

        sam_tok = "".join(("SAM", "NZ", "00123456"))
        run_tok = "".join(("Z", "RR", "00123456"))
        asm_tok = "".join(("GC", "Z_", "000123456"))
        prj_tok = "".join(("PRJ", "NZ", "0123456"))

        def _write_file(root: pathlib.Path, rel: str, raw: bytes) -> None:
            dst = root / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(raw)

        # 1. Clean tree covering every supported text encoding, gzip form, hidden path, and .pyc outside __pycache__.
        clean_cases = {
            "top.tsv": "col1\tsyn_g0001\n".encode("utf-8"),
            "utf8_bom.json": _UTF8_BOM + '{"entry": "syn_g0002"}\n'.encode("utf-8"),
            "data/nested.json": '{"run": "syn_g0003"}\n'.encode("utf-8"),
            "data/nested.json.gz": gzip.compress('{"parts": ["syn", "g0015"]}\n'.encode("utf-8")),
            "deep/sub/notes.txt": "assembly syn_g0004\n".encode("utf-8"),
            "clean.py": 'TAG = "syn_g0001"\n'.encode("utf-8"),
            "latin1.tsv": b"caf\xe9\tsyn_g0005\n",
            "utf16_le.txt": _UTF16_LE_BOM + "sample\tsyn_g0006\n".encode("utf-16-le"),
            "utf16_be.txt": _UTF16_BE_BOM + "sample\tsyn_g0007\n".encode("utf-16-be"),
            "utf32_le.txt": _UTF32_LE_BOM + "sample\tsyn_g0008\n".encode("utf-32-le"),
            "utf32_be.txt": _UTF32_BE_BOM + "sample\tsyn_g0009\n".encode("utf-32-be"),
            "compressed.tsv.gz": gzip.compress("col\tsyn_g0010\n".encode("utf-8")),
            "compressed_noext": gzip.compress("col\tsyn_g0011\n".encode("utf-8")),
            "data/stray.pyc": "plain text syn_g0012\n".encode("utf-8"),
            ".hidden.txt": "hidden syn_g0013\n".encode("utf-8"),
            ".hidden_dir/inside.txt": "inside hidden dir syn_g0014\n".encode("utf-8"),
        }
        with tempfile.TemporaryDirectory() as tmp_clean:
            clean_root = pathlib.Path(tmp_clean)
            for rel, payload in clean_cases.items():
                _write_file(clean_root, rel, payload)
            _write_file(clean_root, "__pycache__/cached.pyc", asm_tok.encode("ascii"))

            scanned_clean, clean_standin_findings = _scan_directory(
                clean_root, patterns=_STANDIN_STATIC_PATTERNS
            )
            self.assertEqual(scanned_clean, sorted(clean_cases.keys()))
            self.assertEqual(clean_standin_findings, [])
            _, clean_reg_findings = _scan_directory(clean_root, patterns=_REGISTRY_STATIC_PATTERNS)
            self.assertEqual(clean_reg_findings, [])

        # 2. Stand-in tree covering the exact same readable file kinds: every stand-in file must report P1.
        standin_cases = {
            "top.tsv": f"col1\t{sam_tok}\n".encode("utf-8"),
            "utf8_bom.json": _UTF8_BOM + f'{{"entry": "{prj_tok}"}}\n'.encode("utf-8"),
            "data/nested.json": f'{{"run": "{run_tok}"}}\n'.encode("utf-8"),
            "data/nested.json.gz": gzip.compress(
                f'{{"run": "{run_tok}", "parts": ["SA", "MNZ"]}}\n'.encode("utf-8")
            ),
            "deep/sub/notes.txt": f"assembly {asm_tok}.1\n".encode("utf-8"),
            "latin1.tsv": b"caf\xe9\t" + sam_tok.encode("ascii") + b"\n",
            "utf16_le.txt": _UTF16_LE_BOM + f"run\t{run_tok}\n".encode("utf-16-le"),
            "utf16_be.txt": _UTF16_BE_BOM + f"sample\t{sam_tok}\n".encode("utf-16-be"),
            "utf32_le.txt": _UTF32_LE_BOM + f"project\t{prj_tok}\n".encode("utf-32-le"),
            "utf32_be.txt": _UTF32_BE_BOM + f"assembly\t{asm_tok}\n".encode("utf-32-be"),
            "compressed.tsv.gz": gzip.compress(f"col\t{sam_tok}\n".encode("utf-8")),
            "compressed_noext": gzip.compress(f"col\t{run_tok}\n".encode("utf-8")),
            "data/stray.pyc": f"assembly {asm_tok}\n".encode("utf-8"),
            ".hidden.txt": f"hidden {sam_tok}\n".encode("utf-8"),
            ".hidden_dir/inside.txt": f"inside {prj_tok}\n".encode("utf-8"),
        }
        with tempfile.TemporaryDirectory() as tmp_hit:
            hit_root = pathlib.Path(tmp_hit)
            for rel, payload in standin_cases.items():
                _write_file(hit_root, rel, payload)
            _write_file(hit_root, "clean.py", 'TAG = "syn_g0001"\n'.encode("utf-8"))
            _write_file(hit_root, "__pycache__/cached.pyc", asm_tok.encode("ascii"))

            scanned_hit, standin_findings = _scan_directory(
                hit_root, patterns=_STANDIN_STATIC_PATTERNS
            )
            self.assertEqual(scanned_hit, sorted(["clean.py", *standin_cases.keys()]))
            findings_by_rel = dict(standin_findings)
            self.assertEqual(set(findings_by_rel.keys()), set(standin_cases.keys()))
            for rel in sorted(standin_cases.keys()):
                with self.subTest(readable_standin_file=rel):
                    self.assertIn("P1", findings_by_rel[rel], f"{rel}: {findings_by_rel[rel]}")
            self.assertIn("P4_json:exact", findings_by_rel["data/nested.json.gz"])
            _, reg_findings = _scan_directory(hit_root, patterns=_REGISTRY_STATIC_PATTERNS)
            self.assertEqual(reg_findings, [])

        # 3. Unreadable binary, corrupt gzip, BOM-marked invalid encodings (including printable
        #    latin-1 payloads with zero control chars to kill H16/S16), and BOM-less UTF-16 must
        #    fail closed with exact unreadable_file reasons.
        unreadable_cases = {
            "binary_nul.bin": (b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR", "non_text_binary", False),
            "binary_c0.bin": (b"\x01\x02\x03text", "non_text_binary", False),
            "binary_c1.bin": (b"\x89\x80\x81\x9f\xfe", "non_text_binary", False),
            "corrupt.gz": (b"\x1f\x8b\x08\x00not_a_valid_gzip_stream", "corrupt_gzip", False),
            "broken_utf16_le.txt": (_UTF16_LE_BOM + b"A\x00B", "invalid_utf16_le", False),
            "broken_utf32_le.txt": (_UTF32_LE_BOM + b"ABC", "invalid_utf32_le", False),
            "broken_utf32_be.txt": (_UTF32_BE_BOM + b"ABC", "invalid_utf32_be", False),
            "broken_utf8_bom_printable.txt": (_UTF8_BOM + b"\xc3(clean text\n", "invalid_utf8_bom", True),
            "broken_utf16_le_odd_printable.txt": (_UTF16_LE_BOM + b"ABC", "invalid_utf16_le", True),
            "broken_utf16_be_odd_printable.txt": (_UTF16_BE_BOM + b"ABC", "invalid_utf16_be", True),
            "broken_utf16_le_surrogate_printable.txt": (_UTF16_LE_BOM + b"\x41\xd8", "invalid_utf16_le", True),
            "broken_utf16_be_surrogate_printable.txt": (_UTF16_BE_BOM + b"\xd8\x41", "invalid_utf16_be", True),
            "s16_bom_corrupt_standin.txt": (
                _UTF8_BOM + b"\xc3(" + f"note {run_tok}\n".encode("ascii"),
                "invalid_utf8_bom",
                True,
            ),
            "s16_utf16_le_corrupt_standin.txt": (
                _UTF16_LE_BOM + b"\x41\xd8" + f"notes {run_tok}\n".encode("ascii"),
                "invalid_utf16_le",
                True,
            ),
            "utf16_no_bom.txt": (f"run\t{run_tok}\n".encode("utf-16-le"), "non_text_binary", False),
        }
        with tempfile.TemporaryDirectory() as tmp_bad:
            bad_root = pathlib.Path(tmp_bad)
            for rel, (payload, expected_err, printable_latin1) in unreadable_cases.items():
                _write_file(bad_root, rel, payload)
                if printable_latin1:
                    with self.subTest(h16_printable_latin1=rel):
                        self.assertFalse(
                            _has_disallowed_control_chars(payload.decode("latin-1")),
                            f"{rel} must contain zero disallowed control chars in latin-1",
                        )
                with self.subTest(decode_direct=rel):
                    with self.assertRaises(_UnreadableTextFileError) as cm_dec:
                        _decode_text_bytes(payload)
                    self.assertEqual(str(cm_dec.exception), expected_err, rel)

            for pat_label, pat in (
                ("standin", _STANDIN_STATIC_PATTERNS),
                ("registry", _REGISTRY_STATIC_PATTERNS),
            ):
                scanned_bad, bad_findings = _scan_directory(bad_root, patterns=pat)
                self.assertEqual(scanned_bad, sorted(unreadable_cases.keys()), pat_label)
                bad_by_rel = dict(bad_findings)
                self.assertEqual(set(bad_by_rel.keys()), set(unreadable_cases.keys()), pat_label)
                for rel, (_payload, expected_err, _printable_latin1) in sorted(unreadable_cases.items()):
                    with self.subTest(pattern=pat_label, unreadable_file=rel):
                        self.assertEqual(
                            bad_by_rel[rel],
                            [f"unreadable_file:{expected_err}"],
                            f"{rel}: {bad_by_rel[rel]}",
                        )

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
