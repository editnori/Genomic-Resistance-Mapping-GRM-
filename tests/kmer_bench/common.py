"""Shared loader, repository paths, and suite-wide leak-scanner guard for tests/kmer_bench."""

import contextlib
import importlib.util
import os
import pathlib
import re
import shlex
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

_RAW_POPEN = subprocess.Popen
_COMMON_BOOTSTRAP_PATH = pathlib.Path(__file__).resolve()
_CLI_SCRIPT_PATH = (SCRIPT_DIR / "cli.py").resolve()
_SCRIPT_DIR_RESOLVED = SCRIPT_DIR.resolve()
_CLI_POSIX_SUFFIX = "scripts/kmer-bench/cli.py"
_BOOTSTRAP_POSIX_SUFFIX = "tests/kmer_bench/common.py"
_CLI_REF_RE = re.compile(r"(?<![A-Za-z0-9_])cli\.py(?![A-Za-z0-9_])")
_CLI_MOD_REF_RE = re.compile(r"(?<![A-Za-z0-9_])cli(?![A-Za-z0-9_])")
_GUARD_PATTERNS: Mapping[str, re.Pattern] = {
    "registry": RUNTIME_REGISTRY_RE,
    "standin": RUNTIME_STANDIN_RE,
}


def _fs_str(val: Any) -> Optional[str]:
    if val is None:
        return None
    if isinstance(val, (str, bytes, os.PathLike)):
        return os.fsdecode(val)
    return None


def _strip_outer_quotes(token: str) -> str:
    if len(token) >= 2 and token[0] == token[-1] and token[0] in ("'", '"'):
        return token[1:-1]
    return token


def _extract_command_tokens(args: Any, *, shell: bool) -> Tuple[List[str], List[str]]:
    if isinstance(args, (str, bytes, os.PathLike)):
        raw = os.fsdecode(args)
        try:
            split_toks = [_strip_outer_quotes(t) for t in shlex.split(raw, posix=(os.name != "nt"))]
        except ValueError:
            split_toks = [_strip_outer_quotes(t) for t in raw.split()]
        return [t for t in split_toks if t], [raw]
    tokens = [os.fsdecode(item) for item in args]
    raw_strings = [" ".join(tokens)] if (shell and tokens) else []
    return tokens, raw_strings


def _candidate_bases(cwd: Any) -> List[pathlib.Path]:
    bases: List[pathlib.Path] = []
    cwd_str = _fs_str(cwd)
    if cwd_str:
        try:
            bases.append(pathlib.Path(cwd_str).resolve())
        except (OSError, RuntimeError, ValueError):
            pass
    try:
        bases.append(pathlib.Path.cwd().resolve())
    except (OSError, RuntimeError, ValueError):
        pass
    bases.append(ROOT)
    return bases


def _path_matches_target(
    candidate: str,
    target: pathlib.Path,
    posix_suffix: str,
    bases: Sequence[pathlib.Path],
) -> bool:
    cleaned = _strip_outer_quotes(candidate.strip())
    if not cleaned or "\x00" in cleaned:
        return False
    norm = cleaned.replace("\\", "/")
    if norm == posix_suffix or norm.endswith("/" + posix_suffix):
        return True
    try:
        path = pathlib.Path(cleaned)
        if path.is_absolute():
            return path.resolve() == target
    except (OSError, RuntimeError, ValueError):
        return False
    for base in bases:
        try:
            if (base / path).resolve() == target:
                return True
        except (OSError, RuntimeError, ValueError):
            continue
    return False


def _code_references_cli(code: str) -> bool:
    norm = code.replace("\\", "/")
    if _CLI_POSIX_SUFFIX in norm or _CLI_REF_RE.search(norm):
        return True
    script_dir_norm = str(_SCRIPT_DIR_RESOLVED).replace("\\", "/")
    if ("scripts/kmer-bench" in norm or script_dir_norm in norm) and _CLI_MOD_REF_RE.search(norm):
        return True
    return False


def _pythonpath_targets_script_dir(env: Any, bases: Sequence[pathlib.Path]) -> bool:
    if not isinstance(env, Mapping):
        return False
    raw_pypath = env.get("PYTHONPATH")
    if not isinstance(raw_pypath, str) or not raw_pypath:
        return False
    for entry in raw_pypath.split(os.pathsep):
        cleaned = entry.strip()
        if not cleaned:
            continue
        norm = cleaned.replace("\\", "/").rstrip("/")
        if norm == "scripts/kmer-bench" or norm.endswith("/scripts/kmer-bench"):
            return True
        try:
            p = pathlib.Path(cleaned)
            if p.is_absolute():
                if p.resolve() == _SCRIPT_DIR_RESOLVED:
                    return True
            else:
                for base in bases:
                    if (base / p).resolve() == _SCRIPT_DIR_RESOLVED:
                        return True
        except (OSError, RuntimeError, ValueError):
            continue
    return False


def _validate_bootstrap_args(rest: Sequence[str]) -> Optional[str]:
    if "--" not in rest:
        return "bootstrap tests/kmer_bench/common.py invoked without '--guard-mode <mode> --'"
    boot_args = list(rest[: rest.index("--")])
    if len(boot_args) != 2 or boot_args[0] != "--guard-mode" or boot_args[1] not in _GUARD_PATTERNS:
        return (
            "bootstrap tests/kmer_bench/common.py requires exact '--guard-mode <registry|standin>' "
            f"before '--', got {boot_args!r}"
        )
    return None


def _find_unguarded_cli_reason(
    args: Any,
    *,
    cwd: Any = None,
    executable: Any = None,
    shell: bool = False,
    env: Any = None,
) -> Optional[str]:
    """Checks a subprocess.Popen invocation and returns a rejection reason if it runs cli.py unguarded.

    Specifically checks and blocks:
    1. Any command token, path, or executable resolving to scripts/kmer-bench/cli.py (absolute,
       relative to cwd / os.getcwd() / ROOT, or normalized suffix scripts/kmer-bench/cli.py).
    2. Any shell string or inline -c code referencing cli.py or importing cli from scripts/kmer-bench.
    3. Any python -m cli invocation whose cwd or PYTHONPATH resolves to scripts/kmer-bench.
    4. Any invocation of the guard bootstrap tests/kmer_bench/common.py (by path or -m) that does
       not pass exact '--guard-mode <registry|standin>' before '--'.
    """
    bases = _candidate_bases(cwd)
    tokens, raw_strings = _extract_command_tokens(args, shell=shell)
    exec_str = _fs_str(executable)

    if exec_str is not None:
        if _path_matches_target(exec_str, _CLI_SCRIPT_PATH, _CLI_POSIX_SUFFIX, bases):
            return f"executable targets scripts/kmer-bench/cli.py directly ({exec_str!r})"
        if _path_matches_target(exec_str, _COMMON_BOOTSTRAP_PATH, _BOOTSTRAP_POSIX_SUFFIX, bases):
            return _validate_bootstrap_args(tokens[1:])

    for raw in raw_strings:
        if _path_matches_target(raw, _CLI_SCRIPT_PATH, _CLI_POSIX_SUFFIX, bases):
            return "command string targets scripts/kmer-bench/cli.py directly"
        if _code_references_cli(raw):
            return "shell or string command references scripts/kmer-bench/cli.py outside bootstrap"

    for idx, tok in enumerate(tokens):
        candidates = [tok]
        if "=" in tok:
            candidates.append(tok.split("=", 1)[1])
        for cand in candidates:
            if _path_matches_target(cand, _CLI_SCRIPT_PATH, _CLI_POSIX_SUFFIX, bases):
                return f"command argument targets scripts/kmer-bench/cli.py directly ({tok!r})"

        if tok == "-c" and idx + 1 < len(tokens):
            if _code_references_cli(tokens[idx + 1]):
                return "inline -c code references scripts/kmer-bench/cli.py outside bootstrap"
        elif tok.startswith("-c") and len(tok) > 2:
            if _code_references_cli(tok[2:]):
                return "inline -c code references scripts/kmer-bench/cli.py outside bootstrap"

        if (tok == "-m" and idx + 1 < len(tokens) and tokens[idx + 1] == "cli") or tok == "-mcli":
            if _SCRIPT_DIR_RESOLVED in bases or _pythonpath_targets_script_dir(env, bases):
                return "python -m cli targets scripts/kmer-bench outside bootstrap"

        if _path_matches_target(tok, _COMMON_BOOTSTRAP_PATH, _BOOTSTRAP_POSIX_SUFFIX, bases):
            return _validate_bootstrap_args(tokens[idx + 1 :])
        if tok == "-m" and idx + 1 < len(tokens) and tokens[idx + 1] == "tests.kmer_bench.common":
            return _validate_bootstrap_args(tokens[idx + 2 :])
        if tok == "-mtests.kmer_bench.common":
            return _validate_bootstrap_args(tokens[idx + 1 :])

    return None


class _GuardedPopen(_RAW_POPEN):
    """subprocess.Popen hook installed by install_scanner_guard to block unguarded cli.py children.

    Runs _find_unguarded_cli_reason before spawning any child process and raises AssertionError if
    the command runs scripts/kmer-bench/cli.py outside tests/kmer_bench/common.py --guard-mode.
    """

    def __init__(self, args: Any, *pargs: Any, **kwargs: Any) -> None:
        checked_args = (
            args
            if isinstance(args, (str, bytes, os.PathLike, list, tuple))
            else list(args)
        )
        executable = kwargs.get("executable", pargs[1] if len(pargs) >= 2 else None)
        shell = bool(kwargs.get("shell", pargs[7] if len(pargs) >= 8 else False))
        cwd = kwargs.get("cwd", pargs[8] if len(pargs) >= 9 else None)
        env = kwargs.get("env", pargs[9] if len(pargs) >= 10 else None)
        reason = _find_unguarded_cli_reason(
            checked_args,
            cwd=cwd,
            executable=executable,
            shell=shell,
            env=env,
        )
        if reason is not None:
            raise AssertionError(f"unguarded cli.py subprocess blocked: {reason}")
        super().__init__(checked_args, *pargs, **kwargs)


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
    """Idempotently installs the suite-wide scanner guard on runners, rebound modules, and subprocess.Popen."""
    global _INSTALLED_RUNNERS_ID, _RAW_SCAN_FN, _RAW_SCAN_JSON_FN
    global _WRAPPED_SCAN_FN, _WRAPPED_SCAN_JSON_FN
    # Ruling 120 Step 1: enforce the subprocess.Popen hook so no child process can run
    # scripts/kmer-bench/cli.py outside tests/kmer_bench/common.py --guard-mode.
    if subprocess.Popen is not _GuardedPopen:
        subprocess.Popen = _GuardedPopen  # type: ignore[misc]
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
