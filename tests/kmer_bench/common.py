"""Shared loader, repository paths, and suite-wide leak-scanner guard for tests/kmer_bench."""

import contextlib
import importlib.util
import pathlib
import re
import subprocess
import sys
from typing import Any, Callable, Iterator, List, Mapping, Optional, Sequence, Set, Tuple, Union
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SUITE = "tests/kmer_bench"
SCRIPT_DIR = ROOT / "scripts" / "kmer-bench"
WORKFLOW = ROOT / ".github" / "workflows" / "ci.yml"
CI_DOC = ROOT / "docs" / "ci.md"
INDEX_DOC = ROOT / "docs" / "INDEX.md"
GOLDEN_GRM = ROOT / SUITE / "golden_grm.json"

# Character-class patterns cover every archive-assigned registry prefix without holding literal prefixes:
# assembly (2), run/archive families (15), BioSample (4 + EG), and all 5 BioProject prefixes.
REGISTRY_PREFIX_BODY = r"(?:GC[AF]_|[SED]R[RXSPA]|SAM(?:E[AG]?|[ND])|PRJ(?:NA|E[AB]|D[AB]))"
STANDIN_PREFIX_BODY = r"(?:GCZ_|ZR[RX]|SAM[NED]Z|PRJ[NED]Z)"


def build_runtime_accession_re(prefix_body: str = REGISTRY_PREFIX_BODY) -> re.Pattern:
    """Builds the runtime accession shape matcher for the given prefix body."""
    return re.compile(r"(?<![A-Za-z0-9_])" + prefix_body + r"\d+")


RUNTIME_REGISTRY_RE = build_runtime_accession_re(REGISTRY_PREFIX_BODY)
RUNTIME_STANDIN_RE = build_runtime_accession_re(STANDIN_PREFIX_BODY)


def walk_json_strings(obj: Any) -> List[str]:
    """Extracts every string key and value recursively from a JSON-like object."""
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


class ScannerGuard:
    """Wraps scan_for_leaks and scan_json_for_leaks to record and fail on matched shapes."""

    def __init__(
        self,
        pattern: re.Pattern = RUNTIME_REGISTRY_RE,
        *,
        standin_pattern: Optional[re.Pattern] = RUNTIME_STANDIN_RE,
    ) -> None:
        self.pattern = pattern
        self.standin_pattern = standin_pattern
        self.hits: List[Tuple[str, str]] = []
        self.observed_tests: Set[str] = set()
        self.strings_checked: int = 0
        self.standin_hits: int = 0
        self.scan_calls: int = 0
        self.scan_json_calls: int = 0
        self._context: str = "<suite>"

    def set_context(self, label: str) -> str:
        prev = self._context
        self._context = label
        return prev

    def inspect_string(self, value: str, fn_name: str) -> None:
        self.strings_checked += 1
        if self.standin_pattern is not None and self.standin_pattern.search(value):
            self.standin_hits += 1
        if self.pattern.search(value):
            self.hits.append((self._context, fn_name))
            raise AssertionError(
                f"forbidden accession shape handed to {fn_name} in {self._context}"
            )

    def wrap_scan_for_leaks(self, fn: Callable[..., Any]) -> Callable[..., Any]:
        def _wrapped_scan(text: Any, *args: Any, **kwargs: Any) -> Any:
            self.scan_calls += 1
            if isinstance(text, str):
                self.inspect_string(text, "scan_for_leaks")
            return fn(text, *args, **kwargs)

        _wrapped_scan._grm_scanner_guard = self  # type: ignore[attr-defined]
        _wrapped_scan._grm_wrapped_fn = fn  # type: ignore[attr-defined]
        return _wrapped_scan

    def wrap_scan_json_for_leaks(self, fn: Callable[..., Any]) -> Callable[..., Any]:
        def _wrapped_scan_json(obj: Any, *args: Any, **kwargs: Any) -> Any:
            self.scan_json_calls += 1
            for s in walk_json_strings(obj):
                self.inspect_string(s, "scan_json_for_leaks")
            return fn(obj, *args, **kwargs)

        _wrapped_scan_json._grm_scanner_guard = self  # type: ignore[attr-defined]
        _wrapped_scan_json._grm_wrapped_fn = fn  # type: ignore[attr-defined]
        return _wrapped_scan_json


_SUITE_GUARD = ScannerGuard(
    pattern=RUNTIME_REGISTRY_RE,
    standin_pattern=RUNTIME_STANDIN_RE,
)
_INSTALLED_RUNNERS_ID: Optional[int] = None
_RAW_SCAN_FN: Optional[Callable[..., Any]] = None
_RAW_SCAN_JSON_FN: Optional[Callable[..., Any]] = None
_WRAPPED_SCAN_FN: Optional[Callable[..., Any]] = None
_WRAPPED_SCAN_JSON_FN: Optional[Callable[..., Any]] = None


def _rebind_module_scanners(
    mod: Any,
    prev_scan: Any,
    new_scan: Any,
    prev_scan_json: Any,
    new_scan_json: Any,
) -> List[Tuple[Any, str, Any]]:
    rebound: List[Tuple[Any, str, Any]] = []
    for attr, prev_fn, new_fn in (
        ("scan_for_leaks", prev_scan, new_scan),
        ("scan_json_for_leaks", prev_scan_json, new_scan_json),
    ):
        if prev_fn is not None and getattr(mod, attr, None) is prev_fn:
            rebound.append((mod, attr, prev_fn))
            setattr(mod, attr, new_fn)
    return rebound


def _rebind_loaded_modules(
    runners_mod: Any,
    prev_scan: Any,
    new_scan: Any,
    prev_scan_json: Any,
    new_scan_json: Any,
) -> List[Tuple[Any, str, Any]]:
    rebound: List[Tuple[Any, str, Any]] = []
    for mod_name, mod in list(sys.modules.items()):
        if mod is None or mod is runners_mod:
            continue
        if not (mod_name.startswith("_grm_kmer_bench_") or mod_name.startswith("tests.kmer_bench")):
            continue
        rebound.extend(
            _rebind_module_scanners(mod, prev_scan, new_scan, prev_scan_json, new_scan_json)
        )
    return rebound


def load_module(name: str):
    """Loads one module from scripts/kmer-bench/ cleanly under -I and -s -P."""
    mod_name = f"_grm_kmer_bench_{name}"
    if mod_name in sys.modules:
        return sys.modules[mod_name]
    path = SCRIPT_DIR / f"{name}.py"
    spec = importlib.util.spec_from_file_location(mod_name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    if name in ("runners", "cli"):
        install_scanner_guard()
    return mod


def install_scanner_guard() -> ScannerGuard:
    """Idempotently installs the suite-wide scanner guard on runners and any rebound modules."""
    global _INSTALLED_RUNNERS_ID, _RAW_SCAN_FN, _RAW_SCAN_JSON_FN
    global _WRAPPED_SCAN_FN, _WRAPPED_SCAN_JSON_FN
    runners_mod = load_module("runners")
    if _INSTALLED_RUNNERS_ID != id(runners_mod):
        _RAW_SCAN_FN = runners_mod.scan_for_leaks
        _RAW_SCAN_JSON_FN = runners_mod.scan_json_for_leaks
        _WRAPPED_SCAN_FN = _SUITE_GUARD.wrap_scan_for_leaks(_RAW_SCAN_FN)
        _WRAPPED_SCAN_JSON_FN = _SUITE_GUARD.wrap_scan_json_for_leaks(_RAW_SCAN_JSON_FN)
        runners_mod.scan_for_leaks = _WRAPPED_SCAN_FN
        runners_mod.scan_json_for_leaks = _WRAPPED_SCAN_JSON_FN
        _INSTALLED_RUNNERS_ID = id(runners_mod)
    _rebind_loaded_modules(
        runners_mod,
        _RAW_SCAN_FN,
        runners_mod.scan_for_leaks,
        _RAW_SCAN_JSON_FN,
        runners_mod.scan_json_for_leaks,
    )
    return _SUITE_GUARD


def get_suite_scanner_guard() -> ScannerGuard:
    """Returns the installed suite-wide ScannerGuard."""
    return install_scanner_guard()


@contextlib.contextmanager
def scanner_guard_scope(
    runners_mod: Any,
    pattern: re.Pattern = RUNTIME_REGISTRY_RE,
    *,
    standin_pattern: Optional[re.Pattern] = RUNTIME_STANDIN_RE,
) -> Iterator[ScannerGuard]:
    """Temporarily wraps scan_for_leaks and scan_json_for_leaks with a parameterized ScannerGuard."""
    guard = ScannerGuard(pattern=pattern, standin_pattern=standin_pattern)
    prev_scan = runners_mod.scan_for_leaks
    prev_scan_json = runners_mod.scan_json_for_leaks
    wrapped_scan = guard.wrap_scan_for_leaks(prev_scan)
    wrapped_scan_json = guard.wrap_scan_json_for_leaks(prev_scan_json)
    runners_mod.scan_for_leaks = wrapped_scan
    runners_mod.scan_json_for_leaks = wrapped_scan_json
    rebound = _rebind_loaded_modules(
        runners_mod, prev_scan, wrapped_scan, prev_scan_json, wrapped_scan_json
    )
    try:
        yield guard
    finally:
        runners_mod.scan_for_leaks = prev_scan
        runners_mod.scan_json_for_leaks = prev_scan_json
        for mod, attr, prev_fn in rebound:
            setattr(mod, attr, prev_fn)


class GuardedTestCase(unittest.TestCase):
    """TestCase base that keeps the suite-wide scanner guard active and tracks test context."""

    def run(self, result: Optional[unittest.TestResult] = None) -> Optional[unittest.TestResult]:
        guard = install_scanner_guard()
        prev_ctx = guard.set_context(self.id())
        try:
            return super().run(result)
        finally:
            guard.set_context(prev_ctx)
            guard.observed_tests.add(self.id())


_COMMON_BOOTSTRAP_PATH = pathlib.Path(__file__).resolve()
_GUARD_PATTERNS: Mapping[str, re.Pattern] = {
    "registry": RUNTIME_REGISTRY_RE,
    "standin": RUNTIME_STANDIN_RE,
}


def _run_guarded_cli_in_process(
    cli_args: Sequence[str],
    *,
    guard_mode: str = "registry",
) -> int:
    """Installs the scanner guard on both leak scanners before importing and running cli.main."""
    if guard_mode not in _GUARD_PATTERNS:
        raise ValueError(f"unknown guard_mode: {guard_mode!r}")
    suite_guard = install_scanner_guard()
    runners_mod = load_module("runners")
    pattern = _GUARD_PATTERNS[guard_mode]
    standin_pat = RUNTIME_STANDIN_RE if guard_mode == "registry" else None
    with scanner_guard_scope(
        runners_mod,
        pattern=pattern,
        standin_pattern=standin_pat,
    ) as active_guard:
        active_guard.set_context(f"cli_subprocess:{guard_mode}")
        cli_mod = load_module("cli")
        try:
            rc = int(cli_mod.main(list(cli_args)))
        except AssertionError as exc:
            sys.stderr.write(f"scanner guard failure ({guard_mode}): {exc}\n")
            return 1
        if suite_guard.hits or active_guard.hits:
            total_hits = len(suite_guard.hits) + len(active_guard.hits)
            sys.stderr.write(f"scanner guard recorded {total_hits} hit(s)\n")
            return 1
        return rc


def _bootstrap_cli_main(argv: Sequence[str]) -> int:
    """Entrypoint for running scripts/kmer-bench/cli.py under the child-process scanner guard."""
    args = list(argv)
    guard_mode = "registry"
    if "--" in args:
        sep = args.index("--")
        boot_args = args[:sep]
        cli_args = args[sep + 1 :]
    else:
        boot_args = []
        cli_args = args

    idx = 0
    while idx < len(boot_args):
        flag = boot_args[idx]
        if flag == "--guard-mode" and idx + 1 < len(boot_args):
            guard_mode = boot_args[idx + 1]
            idx += 2
        else:
            sys.stderr.write(f"unknown bootstrap option: {flag}\n")
            return 2

    if guard_mode not in _GUARD_PATTERNS:
        sys.stderr.write(f"unknown guard mode: {guard_mode}\n")
        return 2

    return _run_guarded_cli_in_process(cli_args, guard_mode=guard_mode)


def run_guarded_cli_subprocess(
    cli_args: Sequence[str],
    *,
    env: Optional[Mapping[str, str]] = None,
    isolated: bool = False,
    guard_mode: str = "registry",
    cwd: Optional[Union[str, pathlib.Path]] = None,
) -> subprocess.CompletedProcess:
    """Runs scripts/kmer-bench/cli.py in a child process with the scanner guard active."""
    if guard_mode not in _GUARD_PATTERNS:
        raise ValueError(f"unknown guard_mode: {guard_mode!r}")
    py_flags = ["-I", "-B", "-W", "error"] if isolated else ["-s", "-P", "-B", "-W", "error"]
    cmd = [
        sys.executable,
        *py_flags,
        str(_COMMON_BOOTSTRAP_PATH),
        "--guard-mode",
        guard_mode,
        "--",
        *[str(a) for a in cli_args],
    ]
    return subprocess.run(
        cmd,
        env=dict(env) if env is not None else None,
        cwd=str(cwd) if cwd is not None else None,
        capture_output=True,
        text=True,
        check=False,
    )


install_scanner_guard()

if __name__ == "__main__":
    sys.exit(_bootstrap_cli_main(sys.argv[1:]))
