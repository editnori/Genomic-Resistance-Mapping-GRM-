#!/usr/bin/env python3
"""Repository-wide engineering governance and anti-misalignment CI checks.

Runs four deterministic, stdlib-only integrity gates over a GRM checkout:
  1. refusal_residue: blocks refusal-contagion decrees and placeholder redactions
     in tracked source, docs, scripts, tests, and web files.
  2. rust_stubs: blocks `todo!()` and `unimplemented!()` in non-test production
     Rust code (`src/**/*.rs` outside `#[cfg(test)]` modules).
  3. ignored_tests: compares every Rust `#[ignore]` and Python unittest skip
     against the pinned baseline in `tests/agent_guardrails/ignored_baseline.json`
     so failing tests cannot be silently skipped.
  4. ci_sign_check: flags sentences in `docs/` that claim a statistically
     significant difference beside a bracketed confidence interval that crosses 0.

All regex patterns are assembled from pieces so this module passes its own scan.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import pathlib
import re
import subprocess
import sys
from typing import Iterable

ROOT = pathlib.Path(__file__).resolve().parents[2]
BASELINE_REL = pathlib.Path("tests/agent_guardrails/ignored_baseline.json")

SCAN_ROOTS = ("README.md", "docs", "src", "scripts", "tests", "web")
TEXT_SUFFIXES = frozenset({".md", ".rs", ".py", ".sh", ".ts", ".tsx", ".js", ".mjs", ".json", ".toml", ".yml", ".yaml"})

SELF_EXEMPT_PARTS = (
    "scripts/ci/agent_guardrails.py",
    "scripts/ci/task_contract_check.py",
    "tests/agent_guardrails/",
    "docs/agent-laws.md",
)

# Assembled from pieces so this file never triggers its own refusal scanner.
REFUSAL_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("DO_NOT_RETRY", re.compile(r"\bDO" + r"\s+NOT\s+" + r"RETRY\b")),
    ("DO_NOT_REWORD", re.compile(r"\bDO" + r"\s+NOT\s+" + r"REWORD\b")),
    ("PROHIBITED_ASSIST", re.compile(r"\bprohibited\s+from" + r"\s+assisting\b", re.IGNORECASE)),
    ("PLACEHOLDER_OMITTED", re.compile(r"\(name\s+left" + r"\s+out\)", re.IGNORECASE)),
)

RUST_STUB_RE = re.compile(r"\b(?:to" + r"do|unimple" + r"mented)\s*!\s*\(")
RUST_IGNORE_RE = re.compile(r"#\s*\[\s*ignore\b")
PY_SKIP_RE = re.compile(r"@\s*unittest\.skip(?:If|Unless)?\s*\(|\bself\.skipTest\s*\(")

# Detect "significant" claim immediately paired with a numeric CI [lo, hi] crossing zero.
SIGNIFICANT_CI_RE = re.compile(
    r"(?:statistically\s+significant|significant\s+(?:difference|gain|improvement|increase|decrease))"
    r"[^.\n]{0,120}"
    r"\[\s*(-?\d+(?:\.\d+)?)\s*(?:,|to)\s*(-?\d+(?:\.\d+)?)\s*\]",
    re.IGNORECASE,
)
NEGATED_SIG_RE = re.compile(
    r"\b(?:not|no|neither|without|fails?\s+to\s+be|non-?)\s+(?:statistically\s+)?significant\b",
    re.IGNORECASE,
)


@dataclasses.dataclass(frozen=True)
class Finding:
    check: str
    path: str
    line: int
    rule: str
    detail: str


def iter_candidate_files(root: pathlib.Path, tracked_only: bool = True) -> list[pathlib.Path]:
    """Return sorted relative file paths under SCAN_ROOTS."""
    if tracked_only and (root / ".git").exists():
        proc = subprocess.run(
            ["git", "-C", str(root), "ls-files", "-z"],
            capture_output=True,
            check=False,
        )
        if proc.returncode == 0:
            out: list[pathlib.Path] = []
            for raw in proc.stdout.decode("utf-8", errors="surrogateescape").split("\0"):
                if not raw:
                    continue
                rel = pathlib.Path(raw)
                top = rel.parts[0] if rel.parts else ""
                if top in SCAN_ROOTS and (root / rel).is_file():
                    out.append(rel)
            return sorted(out)

    out = []
    for entry in SCAN_ROOTS:
        p = root / entry
        if p.is_file():
            out.append(pathlib.Path(entry))
        elif p.is_dir():
            for child in p.rglob("*"):
                if child.is_file() and not any(part in ("node_modules", "target", ".git", "__pycache__") for part in child.parts):
                    out.append(child.relative_to(root))
    return sorted(out)


def is_self_exempt(rel_posix: str) -> bool:
    return any(rel_posix == p or rel_posix.startswith(p) for p in SELF_EXEMPT_PARTS)


def scan_refusal_residue(root: pathlib.Path, files: Iterable[pathlib.Path]) -> list[Finding]:
    findings: list[Finding] = []
    for rel in files:
        if rel.suffix.lower() not in TEXT_SUFFIXES:
            continue
        rel_posix = rel.as_posix()
        if is_self_exempt(rel_posix):
            continue
        try:
            text = (root / rel).read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        for lineno, line in enumerate(text.splitlines(), start=1):
            for rule_id, regex in REFUSAL_PATTERNS:
                if regex.search(line):
                    findings.append(
                        Finding(
                            check="refusal_residue",
                            path=rel_posix,
                            line=lineno,
                            rule=rule_id,
                            detail=line.strip()[:140],
                        )
                    )
    return findings


def strip_rust_comments_and_strings(line: str, in_block_comment: bool) -> tuple[str, bool]:
    """Strip Rust // and /* */ comments and string literals on a line for safe macro scanning."""
    out: list[str] = []
    i = 0
    n = len(line)
    while i < n:
        if in_block_comment:
            end = line.find("*/", i)
            if end == -1:
                return "".join(out), True
            in_block_comment = False
            i = end + 2
            continue
        if line[i : i + 2] == "//":
            break
        if line[i : i + 2] == "/*":
            in_block_comment = True
            i += 2
            continue
        if line[i] == '"':
            i += 1
            while i < n:
                if line[i] == "\\" and i + 1 < n:
                    i += 2
                elif line[i] == '"':
                    i += 1
                    break
                else:
                    i += 1
            out.append('""')
            continue
        out.append(line[i])
        i += 1
    return "".join(out), in_block_comment


def scan_rust_stubs(root: pathlib.Path, files: Iterable[pathlib.Path]) -> list[Finding]:
    """Flag todo!() / unimplemented!() in non-test production Rust code under src/."""
    findings: list[Finding] = []
    for rel in files:
        rel_posix = rel.as_posix()
        if not rel_posix.startswith("src/") or rel.suffix != ".rs":
            continue
        # Dedicated test-only modules (e.g. *_tests.rs or /tests.rs) are excluded
        if rel.name == "tests.rs" or rel.name.endswith("_tests.rs"):
            continue
        try:
            text = (root / rel).read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue

        in_block_comment = False
        pending_cfg_test = False
        in_test_block = False
        test_brace_depth = 0

        for lineno, raw_line in enumerate(text.splitlines(), start=1):
            code, in_block_comment = strip_rust_comments_and_strings(raw_line, in_block_comment)
            stripped = code.strip()
            if not stripped:
                continue

            if not in_test_block and re.search(r"#\s*\[\s*cfg\s*\(\s*test\s*\)\s*\]", stripped):
                pending_cfg_test = True
                if "{" in stripped:
                    in_test_block = True
                    test_brace_depth = stripped.count("{") - stripped.count("}")
                    pending_cfg_test = False
                    if test_brace_depth <= 0:
                        in_test_block = False
                continue

            if pending_cfg_test:
                if "{" in stripped:
                    in_test_block = True
                    test_brace_depth = stripped.count("{") - stripped.count("}")
                    pending_cfg_test = False
                    if test_brace_depth <= 0:
                        in_test_block = False
                    continue
                if stripped.endswith(";"):
                    pending_cfg_test = False
                    continue
                if not stripped.startswith("#[") and not stripped.startswith("mod ") and not stripped.startswith("pub mod ") and not stripped.startswith("fn "):
                    pending_cfg_test = False

            if in_test_block:
                test_brace_depth += stripped.count("{") - stripped.count("}")
                if test_brace_depth <= 0:
                    in_test_block = False
                    test_brace_depth = 0
                continue

            if RUST_STUB_RE.search(code):
                findings.append(
                    Finding(
                        check="rust_stubs",
                        path=rel_posix,
                        line=lineno,
                        rule="PROD_RUST_STUB",
                        detail=raw_line.strip()[:140],
                    )
                )
    return findings


def collect_ignored_inventory(root: pathlib.Path, files: Iterable[pathlib.Path]) -> dict[str, dict[str, int]]:
    """Count Rust #[ignore] and Python unittest skips per relative path."""
    rust_counts: dict[str, int] = {}
    py_counts: dict[str, int] = {}

    for rel in files:
        rel_posix = rel.as_posix()
        if is_self_exempt(rel_posix):
            continue
        if rel.suffix == ".rs" and (rel_posix.startswith("src/") or rel_posix.startswith("tests/")):
            try:
                text = (root / rel).read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                continue
            cnt = sum(1 for ln in text.splitlines() if RUST_IGNORE_RE.search(ln) and not ln.lstrip().startswith("//"))
            if cnt > 0:
                rust_counts[rel_posix] = cnt
        elif rel.suffix == ".py" and (rel_posix.startswith("tests/") or rel_posix.startswith("scripts/")):
            try:
                text = (root / rel).read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                continue
            cnt = sum(
                1
                for ln in text.splitlines()
                if PY_SKIP_RE.search(ln) and not ln.lstrip().startswith("#")
            )
            if cnt > 0:
                py_counts[rel_posix] = cnt

    return {"rust_ignore": dict(sorted(rust_counts.items())), "python_skip": dict(sorted(py_counts.items()))}


def scan_ignored_tests(root: pathlib.Path, files: Iterable[pathlib.Path], baseline_path: pathlib.Path) -> list[Finding]:
    """Fail if any file introduces new/unlisted #[ignore] or Python skip markers."""
    if not baseline_path.is_file():
        return [
            Finding(
                check="ignored_tests",
                path=baseline_path.as_posix(),
                line=0,
                rule="MISSING_BASELINE",
                detail="Ignored-test baseline JSON is missing.",
            )
        ]

    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    observed = collect_ignored_inventory(root, files)
    findings: list[Finding] = []

    for section in ("rust_ignore", "python_skip"):
        allowed_map: dict[str, int] = baseline.get(section, {})
        obs_map: dict[str, int] = observed.get(section, {})
        for path, count in obs_map.items():
            allowed = allowed_map.get(path, 0)
            if count > allowed:
                findings.append(
                    Finding(
                        check="ignored_tests",
                        path=path,
                        line=0,
                        rule=f"UNPINNED_{section.upper()}",
                        detail=f"observed {count} skip/ignore markers > pinned baseline {allowed}",
                    )
                )
    return findings


def scan_ci_sign_consistency(root: pathlib.Path, files: Iterable[pathlib.Path]) -> list[Finding]:
    """Flag 'significant' claims paired with a confidence interval [lo, hi] that crosses zero."""
    findings: list[Finding] = []
    for rel in files:
        rel_posix = rel.as_posix()
        if not (rel_posix == "README.md" or rel_posix.startswith("docs/")) or rel.suffix != ".md":
            continue
        if is_self_exempt(rel_posix):
            continue
        try:
            text = (root / rel).read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        for lineno, line in enumerate(text.splitlines(), start=1):
            for match in SIGNIFICANT_CI_RE.finditer(line):
                prefix = line[max(0, match.start() - 32) : match.end()]
                if NEGATED_SIG_RE.search(prefix):
                    continue
                lo = float(match.group(1))
                hi = float(match.group(2))
                if lo <= 0.0 <= hi and (lo < 0.0 or hi > 0.0):
                    findings.append(
                        Finding(
                            check="ci_sign_check",
                            path=rel_posix,
                            line=lineno,
                            rule="ZERO_CROSSING_SIGNIFICANT_CI",
                            detail=f"CI [{lo}, {hi}] includes zero in significance claim: {line.strip()[:120]}",
                        )
                    )
    return findings


def run_all_checks(
    root: pathlib.Path = ROOT,
    tracked_only: bool = True,
    baseline_path: pathlib.Path | None = None,
) -> list[Finding]:
    files = iter_candidate_files(root, tracked_only=tracked_only)
    bpath = baseline_path if baseline_path is not None else (root / BASELINE_REL)
    findings: list[Finding] = []
    findings.extend(scan_refusal_residue(root, files))
    findings.extend(scan_rust_stubs(root, files))
    findings.extend(scan_ignored_tests(root, files, bpath))
    findings.extend(scan_ci_sign_consistency(root, files))
    return findings


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run GRM engineering governance CI checks.")
    parser.add_argument("--root", type=pathlib.Path, default=ROOT, help="Repository root to scan")
    parser.add_argument("--all-files", action="store_true", help="Scan filesystem instead of git ls-files")
    parser.add_argument("--print-baseline", action="store_true", help="Print current ignored/skip inventory JSON")
    args = parser.parse_args(argv)

    files = iter_candidate_files(args.root, tracked_only=not args.all_files)
    if args.print_baseline:
        print(json.dumps(collect_ignored_inventory(args.root, files), indent=2))
        return 0

    findings = run_all_checks(args.root, tracked_only=not args.all_files)
    if not findings:
        print(f"agent_guardrails: OK ({len(files)} files checked across 4 gates)")
        return 0

    for f in findings:
        print(f"FAIL [{f.check}:{f.rule}] {f.path}:{f.line} {f.detail}")
    print(f"agent_guardrails: FAILED ({len(findings)} findings)")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
