"""Fixed-learner representation comparator for Track B (`grm-rep-compare-v1`).

Compares representation arms (31-mer baseline from `grm export`, protein-aligned
known-target variants, gene/active-site burden, pretrained foundation-model
scores/embeddings, and concatenated hybrid arms) under the EXACT SAME:

- outer folds (`lineage` or `random` from `grm-dataset-export-v1`, or
  `study-whole` from `grm-fold-file-v1`),
- inner folds (fold-safe group-preserving inner partition inside each outer
  training fold),
- cohort row support,
- downstream learner (deterministic pure-NumPy L2-regularized class-balanced
  logistic regression solved via primal/Woodbury Newton-IRLS until the gradient
  norm falls below tol),
- regularization grid and tie-breaking rule (larger lambda on ties).

All encoders, screens, scalers, and PCA projections are fit strictly inside
each training partition (inner training folds during hyperparameter selection,
and outer training fold for the final refit). Outer test rows never inform
feature extraction, scaling, projection, lambda selection, or model weights.

Output JSON (`grm-rep-compare-v1`) holds zero genome IDs, zero per-genome rows,
zero sequences/variants/positions, zero weights, and no wall-clock timestamps;
repeated runs emit byte-identical JSON checked by `validate_report` (and the
test suite runs `scripts/c7-outside/scan.py` on its own synthetic reports).
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np


def _load_sibling(name: str, filename: str):
    key = f"grm_point_mutations.{name}"
    if key in sys.modules:
        return sys.modules[key]
    path = Path(__file__).resolve().parent / filename
    spec = importlib.util.spec_from_file_location(key, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[key] = module
    spec.loader.exec_module(module)
    return module


EA = _load_sibling("exposure_audit", "exposure_audit.py")
FT = _load_sibling("features", "features.py")

FORMAT = "grm-rep-compare-v1"
REVISION = 14
DRAWN_SCHEMES = ("lineage", "random")
STUDY_SCHEME = "study-whole"
INNER_K = 3
CUTOFF = 0.5
LOSS_CLIP = 1e-4  # matches src/cutoff.rs and scripts/c7-outside/outside.py
INNER_LOSS_CLIP = 1e-9  # matches learn::lasso::log_loss
DEFAULT_LAMBDA_GRID = (1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0)
BLOCK_LAMBDA_GRID = (1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0, 1e4, 1e5)
DEFAULT_TOL = 1e-9
DEFAULT_MAX_ITER = 60
SIMPLEX_DEFAULT_TOL = 1e-10
SIMPLEX_DEFAULT_MAX_ITER = 500
ZERO_COEF_TOL = 1e-12
KMER_SCREEN_DEFAULT = 4000
_MATRIX_STREAM_BYTES = 1 << 24
_SCREEN_ROW_CHUNK = 4096
_POPCOUNT_LUT = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)
_PATTERN_MIX_CACHE = (
    np.random.default_rng(20261121).integers(1, 1 << 63, size=(2, 4096), dtype=np.uint64)
    | np.uint64(1)
)

REPORT_KEYS = frozenset({
    "format",
    "evaluation_revision",
    "dataset",
    "scheme",
    "seed",
    "input_fingerprint",
    "plan_sha256",
    "matrix_sha256",
    "fold_file_sha256",
    "samples",
    "resistant",
    "tested",
    "tested_resistant",
    "min_support",
    "baseline_arm",
    "learner_control",
    "scope_note",
    "arms",
    "pairwise_vs_baseline",
})

ARM_KEYS = frozenset({
    "arm",
    "kind",
    "claim_ceiling",
    "exposure_audits",
    "pooled_metrics",
    "constant_folds",
    "null_fit_folds",
    "unconverged_folds",
    "inner_all_grid_failed_folds",
    "folds",
})

FOLD_KEYS = frozenset({
    "fold",
    "train",
    "train_resistant",
    "test",
    "test_resistant",
    "n_features",
    "picked_lambda",
    "converged",
    "null_fit",
    "constant",
    "inner_failed_grid_points",
    "inner_all_grid_failed",
    "calls",
})

CALL_KEYS = frozenset({"n", "tp", "fp", "tn", "fn", "loss_sum"})

POOLED_KEYS = frozenset({
    "n",
    "tp",
    "fp",
    "tn",
    "fn",
    "balanced_accuracy",
    "recall",
    "specificity",
    "vme",
    "me",
    "log_loss",
})

PAIRWISE_KEYS = frozenset({
    "arm",
    "baseline_arm",
    "common_tested_n",
    "delta_balanced_accuracy",
    "delta_recall",
    "delta_specificity",
    "delta_vme",
    "delta_me",
    "delta_log_loss",
})

GENOME_ID_SHAPE_RE = re.compile(r"\d+\.\d+")


class Refuse(Exception):
    """Raised when an input fails scientific, alignment, audit, or hygiene gates."""


def _need(cond: bool, message: str) -> None:
    if not cond:
        raise Refuse(message)


def _is_strict_int(v: Any) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _is_strict_num(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _require_utf8_text(text: str, label: str) -> None:
    try:
        text.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise Refuse(f"{label} is not valid UTF-8") from exc


def _read_json_object(path: Path, label: str) -> tuple[dict[str, Any], bytes]:
    """Read a UTF-8 JSON object from `path`, refusing I/O, decode, parse, or top-type errors."""
    try:
        is_file = path.is_file()
    except (OSError, ValueError) as exc:
        raise Refuse(f"cannot read {label} {path}: {type(exc).__name__}") from exc
    _need(is_file, f"missing {label}: {path}")
    try:
        raw_bytes = path.read_bytes()
    except OSError as exc:
        raise Refuse(f"cannot read {label} {path}: {type(exc).__name__}") from exc
    try:
        text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise Refuse(f"{label} {path} is not valid UTF-8") from exc
    try:
        doc = json.loads(text)
    except (json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise Refuse(f"{label} {path} is not valid JSON ({type(exc).__name__})") from exc
    _need(isinstance(doc, dict), f"{label} {path} must be a JSON object")
    return doc, raw_bytes


def _validate_duplicates(raw_dups: Any, n_samples: int) -> list[list[int]]:
    """Validate optional export `duplicates` index groups."""
    _need(isinstance(raw_dups, list), "export 'duplicates' must be a list of index lists")
    out: list[list[int]] = []
    for g_idx, grp in enumerate(raw_dups):
        _need(
            isinstance(grp, list),
            f"export duplicates group {g_idx} of {len(raw_dups)} must be a list of sample indices",
        )
        parsed: list[int] = []
        for e_idx, idx in enumerate(grp):
            _need(
                _is_strict_int(idx) and 0 <= idx < n_samples,
                f"export duplicates group {g_idx} of {len(raw_dups)}, entry {e_idx} of {len(grp)} "
                f"must be an integer index in [0, {n_samples})",
            )
            parsed.append(idx)
        out.append(parsed)
    return out


# ---------------------------------------------------------------- export & fold loading

def canonical_plan_sha256(plan: dict[str, Any]) -> str:
    body = {k: v for k, v in plan.items() if k != "sha256"}
    raw = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _draw_rng(*parts: Any) -> np.random.Generator:
    digest = hashlib.sha256("|".join(str(p) for p in parts).encode("utf-8")).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "little"))


def _both_classes(mask: np.ndarray, y: np.ndarray) -> bool:
    n = int(np.sum(mask))
    pos = int(np.sum(mask & y))
    return 0 < pos < n


def _stratified_folds(y: np.ndarray, k: int, rng: np.random.Generator) -> np.ndarray:
    fold = np.zeros(y.shape[0], dtype=np.int64)
    for cls in (True, False):
        members = np.flatnonzero(y == cls)
        members = members[rng.permutation(members.shape[0])]
        fold[members] = np.arange(members.shape[0]) % k
    return fold


def _grouped_folds(y: np.ndarray, groups: Sequence[Any], k: int, rng: np.random.Generator) -> np.ndarray:
    members: dict[Any, list[int]] = {}
    for i, g in enumerate(groups):
        members.setdefault(g, []).append(i)
    order = [members[g] for g in sorted(members)]
    order = [order[j] for j in rng.permutation(len(order))]
    order.sort(key=lambda m: -len(m))
    total_r = float(np.sum(y))
    total_s = float(y.shape[0]) - total_r
    load = [[0.0, 0.0] for _ in range(k)]
    fold = np.zeros(y.shape[0], dtype=np.int64)
    for m in order:
        r = float(sum(1 for i in m if y[i]))
        s = len(m) - r

        def cost(f: int) -> float:
            lr, ls = load[f]
            return (
                ((lr + r) ** 2 - lr ** 2) / max(total_r, 1.0) ** 2
                + ((ls + s) ** 2 - ls ** 2) / max(total_s, 1.0) ** 2
            )

        best = min(range(k), key=cost)
        load[best][0] += r
        load[best][1] += s
        fold[m] = best
    return fold


def _training_folds(
    y: np.ndarray,
    train: np.ndarray,
    groups: Sequence[Any] | None,
    k: int,
    rng: np.random.Generator,
) -> np.ndarray:
    idx = np.flatnonzero(train)
    local = (
        _grouped_folds(y[idx], [groups[i] for i in idx], k, rng)
        if groups is not None
        else _stratified_folds(y[idx], k, rng)
    )
    out = np.full(y.shape[0], -1, dtype=np.int64)
    out[idx] = local
    return out


class ExportDataset:
    """Validated reader for a `grm export` directory (`dataset.json` + `matrix.bin`)."""

    def __init__(self, export_dir: str | Path) -> None:
        self.path = Path(export_dir)
        meta_path = self.path / "dataset.json"
        m, _ = _read_json_object(meta_path, "export dataset.json")
        self.meta = m
        _need(m.get("format") == "grm-dataset-export-v1", "not a grm-dataset-export-v1 file")
        rev = m.get("evaluation_revision")
        _need(_is_strict_int(rev) and rev == REVISION, f"evaluation_revision must be {REVISION}")
        if "dataset" in m and isinstance(m["dataset"], str):
            _require_utf8_text(m["dataset"], "export 'dataset'")
        export_id = m.get("id")
        _need(isinstance(export_id, str) and bool(export_id.strip()), "export missing non-empty string 'id'")
        _require_utf8_text(export_id, "export 'id'")
        _need(
            EA.GENOME_ID_SHAPE_RE.search(export_id) is None,
            "export_id contains disallowed genome-ID shape",
        )
        input_fp = m.get("input_fingerprint")
        _need(
            isinstance(input_fp, str) and bool(input_fp.strip()),
            "export missing non-empty string 'input_fingerprint'",
        )
        _require_utf8_text(input_fp, "export 'input_fingerprint'")
        _need(
            EA.GENOME_ID_SHAPE_RE.search(input_fp) is None,
            "input_fingerprint contains disallowed genome-ID shape",
        )
        raw_samples = m.get("samples")
        _need(isinstance(raw_samples, list) and len(raw_samples) > 0, "invalid samples list in export")
        for s_idx, s in enumerate(raw_samples):
            _need(isinstance(s, str) and bool(s.strip()), "export samples must be non-empty strings")
            _require_utf8_text(s, f"export samples[{s_idx}]")
        self.samples: tuple[str, ...] = tuple(raw_samples)
        self.n: int = len(self.samples)
        _need(len(set(self.samples)) == self.n, "export lists duplicate sample ids")

        raw_resistant = m.get("resistant")
        _need(isinstance(raw_resistant, list), "export missing 'resistant' list")
        _need(all(isinstance(v, bool) for v in raw_resistant), "export 'resistant' entries must be booleans")
        self.y: np.ndarray = np.array(raw_resistant, dtype=bool)
        cols = m.get("cols")
        _need(_is_strict_int(cols) and cols == self.n and self.y.shape[0] == self.n, "export cols/labels mismatch")
        words = (self.n + 63) // 64
        m_words = m.get("words")
        _need(_is_strict_int(m_words) and m_words == words, "export words count does not match samples")
        m_rows = m.get("rows")
        _need(_is_strict_int(m_rows) and m_rows >= 0, "export 'rows' must be an integer >= 0")
        expected_sha = m.get("matrix_sha256")
        _need(isinstance(expected_sha, str) and bool(expected_sha.strip()), "export missing 'matrix_sha256'")
        if "duplicates" in m:
            _validate_duplicates(m["duplicates"], self.n)

        self.expected_matrix_sha256: str = expected_sha
        self.n_rows: int = m_rows
        self.n_words: int = m_words

        mpath = self.path / "matrix.bin"
        expected_bytes = m_rows * m_words * 8
        open_flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_BINARY", 0)
        try:
            fd = os.open(mpath, open_flags)
        except FileNotFoundError as exc:
            raise Refuse(f"missing matrix.bin in {self.path}") from exc
        except (OSError, ValueError) as exc:
            raise Refuse(f"cannot read matrix.bin in {self.path}: {type(exc).__name__}") from exc

        try:
            try:
                st = os.fstat(fd)
            except OSError as exc:
                raise Refuse(f"cannot read matrix.bin in {self.path}: {type(exc).__name__}") from exc
            _need((st.st_mode & 0o170000) == 0o100000, f"missing matrix.bin in {self.path}")
            actual_bytes = int(st.st_size)
            _need(actual_bytes == expected_bytes, "matrix.bin size mismatch")
            try:
                fh = os.fdopen(fd, "rb")
            except OSError as exc:
                raise Refuse(f"cannot read matrix.bin in {self.path}: {type(exc).__name__}") from exc
        except BaseException:
            os.close(fd)
            raise

        step = max(1, int(_MATRIX_STREAM_BYTES))
        with fh:
            try:
                if expected_bytes > 0:
                    buf = bytearray(expected_bytes)
                    with memoryview(buf) as view:
                        pos = 0
                        while pos < expected_bytes:
                            end = min(pos + step, expected_bytes)
                            n_read = fh.readinto(view[pos:end])
                            if not n_read:
                                raise Refuse("matrix.bin size mismatch")
                            pos += n_read
                    extra = fh.read(1)
                    _need(len(extra) == 0, "matrix.bin size mismatch")
                    ro_view = memoryview(buf).toreadonly()
                    del buf
                else:
                    extra = fh.read(1)
                    _need(len(extra) == 0, "matrix.bin size mismatch")
                    ro_view = memoryview(b"").toreadonly()
            except OSError as exc:
                raise Refuse(f"cannot read matrix.bin in {self.path}: {type(exc).__name__}") from exc

        hasher = hashlib.sha256()
        total = len(ro_view)
        _need(total == expected_bytes, "matrix.bin size mismatch")
        for start in range(0, total, step):
            hasher.update(ro_view[start : start + step])
        actual_sha = hasher.hexdigest()
        _need(actual_sha == expected_sha, "matrix.bin sha256 mismatch")

        packed = np.frombuffer(ro_view, dtype="<u8").reshape((m_rows, m_words))
        del ro_view

        self._kmer_packed: np.ndarray | None = packed
        self._closed: bool = False

    @property
    def kmer_packed(self) -> np.ndarray:
        """Return the private read-only packed 31-mer matrix."""
        if self._closed or self._kmer_packed is None:
            raise ValueError("ExportDataset is closed")
        return self._kmer_packed

    @kmer_packed.setter
    def kmer_packed(self, value: np.ndarray | None) -> None:
        if value is None:
            self._kmer_packed = None
            self._closed = True
        else:
            self._kmer_packed = value
            self._closed = False

    def close(self) -> None:
        """Drop this dataset's reference to `kmer_packed` while keeping live views valid."""
        self._kmer_packed = None
        self._closed = True

    def __enter__(self) -> "ExportDataset":
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()

    @property
    def kmer_dense(self) -> np.ndarray:
        """Unpack `kmer_packed` on demand as (n_samples, n_rows) uint8 without caching."""
        packed = self.kmer_packed
        if self.n_rows == 0:
            return np.zeros((self.n, 0), dtype=np.uint8)
        raw = np.ascontiguousarray(packed, dtype="<u8")
        bits = np.unpackbits(raw.view(np.uint8), axis=1, bitorder="little")[:, : self.n]
        return np.ascontiguousarray(bits.T, dtype=np.uint8)

    def split_entry(self, scheme: str) -> dict[str, Any] | None:
        splits = self.meta.get("splits")
        if splits is None:
            return None
        _need(isinstance(splits, list), "export 'splits' must be a list")
        for idx, s in enumerate(splits):
            _need(isinstance(s, dict), f"export splits[{idx}] must be a JSON object")
            plan = s.get("plan")
            _need(isinstance(plan, dict), f"export splits[{idx}].plan must be a JSON object")
            if plan.get("scheme") == scheme:
                return s
        return None


def load_folds(
    export: ExportDataset,
    scheme: str,
    seed: int,
    fold_file: str | Path | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]], int, str | None]:
    """Load and verify outer + inner fold definitions without leaking test rows."""
    _need(isinstance(scheme, str), "unsupported scheme")
    _require_utf8_text(scheme, "scheme")
    _need(_is_strict_int(seed), "seed must be an integer")
    if scheme in DRAWN_SCHEMES:
        _need(fold_file is None, f"fold_file cannot be provided for drawn scheme {scheme!r}")
        split = export.split_entry(scheme)
        _need(split is not None, f"export lacks split {scheme!r}")
        plan = split.get("plan")
        _need(isinstance(plan, dict), "split entry missing 'plan' object")
        _need(plan.get("scheme") == scheme, "plan scheme mismatch")
        plan_seed = plan.get("seed")
        plan_repeat = plan.get("repeat", 0)
        _need(
            _is_strict_int(plan_seed) and plan_seed == seed and _is_strict_int(plan_repeat) and plan_repeat == 0,
            f"plan seed/repeat mismatch (expected seed {seed}, repeat 0)",
        )
        plan_sha = plan.get("sha256")
        _need(isinstance(plan_sha, str) and canonical_plan_sha256(plan) == plan_sha, "split plan sha256 mismatch")
        _need(not plan.get("unavailable_reason"), f"split {scheme!r} is unavailable")
        k = plan.get("k")
        _need(_is_strict_int(k) and k >= 1, "plan 'k' must be an integer >= 1")
        raw_outer = plan.get("outer")
        _need(isinstance(raw_outer, list) and len(raw_outer) == export.n, "plan outer length mismatch")
        _need(
            all(_is_strict_int(v) and 0 <= v < k for v in raw_outer),
            "plan outer entries must be integer fold indices in [0, k)",
        )
        outer = np.array(raw_outer, dtype=np.int64)
        raw_inner = plan.get("inner")
        _need(isinstance(raw_inner, list) and len(raw_inner) == k, "plan inner length mismatch")
        folds: list[dict[str, Any]] = []
        for f in range(k):
            test = outer == f
            train = ~test
            inner_row = raw_inner[f]
            _need(isinstance(inner_row, list) and len(inner_row) == export.n, f"plan inner[{f}] length mismatch")
            _need(
                all(v is None or (_is_strict_int(v) and v >= 0) for v in inner_row),
                f"plan inner[{f}] entries must be non-negative integers or null",
            )
            inner = np.array([-1 if v is None else v for v in inner_row], dtype=np.int64)
            folds.append({"fold": f, "train": train, "test": test, "inner": inner})
        raw_floor = export.meta.get("min_support")
        _need(_is_strict_int(raw_floor) and raw_floor >= 1, "export 'min_support' must be an integer >= 1")
        raw_inner_k = export.meta.get("inner_folds")
        _need(_is_strict_int(raw_inner_k) and raw_inner_k >= 1, "export 'inner_folds' must be an integer >= 1")
        floor = raw_floor
        ff_sha = None
        plan_info = {"sha256": plan_sha, "inner_k": raw_inner_k}
    elif scheme == STUDY_SCHEME:
        _need(fold_file is not None, "study-whole scheme requires a grm-fold-file-v1 file")
        fpath = Path(fold_file)
        doc, fbytes = _read_json_object(fpath, "fold file")
        ff_sha = hashlib.sha256(fbytes).hexdigest()
        _need(doc.get("format") == "grm-fold-file-v1", "not a grm-fold-file-v1 file")
        if isinstance(doc.get("dataset"), str):
            _require_utf8_text(doc["dataset"], "fold file 'dataset'")
        _need(doc.get("dataset") == export.meta["id"], "fold file dataset differs from export")
        if isinstance(doc.get("scheme"), str):
            _require_utf8_text(doc["scheme"], "fold file 'scheme'")
        _need(doc.get("scheme") == STUDY_SCHEME, f"fold file scheme must be {STUDY_SCHEME!r}")
        raw_test = doc.get("test")
        raw_train = doc.get("train")
        raw_unused = doc.get("unused")
        _need(isinstance(raw_test, list) and len(raw_test) > 0, "fold file 'test' must be a non-empty list")
        for f_idx, ids in enumerate(raw_test):
            _need(
                isinstance(ids, list) and all(isinstance(g, str) and bool(g.strip()) for g in ids),
                f"fold file test[{f_idx}] must be a list of non-empty strings",
            )
            for g in ids:
                _require_utf8_text(g, f"fold file test[{f_idx}] sample id")
        _need(
            isinstance(raw_train, list) and all(isinstance(g, str) and bool(g.strip()) for g in raw_train),
            "fold file 'train' must be a list of non-empty strings",
        )
        for g in raw_train:
            _require_utf8_text(g, "fold file 'train' sample id")
        _need(
            isinstance(raw_unused, list) and all(isinstance(g, str) and bool(g.strip()) for g in raw_unused),
            "fold file 'unused' must be a list of non-empty strings",
        )
        for g in raw_unused:
            _require_utf8_text(g, "fold file 'unused' sample id")

        col = {g: i for i, g in enumerate(export.samples)}
        roles = np.full(export.n, -3, dtype=np.int64)
        listed = (
            [(g, f) for f, ids in enumerate(raw_test) for g in ids]
            + [(g, -1) for g in raw_train]
            + [(g, -2) for g in raw_unused]
        )
        _need(len({g for g, _ in listed}) == len(listed), "fold file lists a sample twice")
        _need(all(g in col for g, _ in listed), "fold file lists a sample outside export cohort")
        for g, r in listed:
            roles[col[g]] = r
        _need(bool(np.all(roles != -3)), "fold file omits a cohort sample")

        used = roles != -2
        floor = max(3, int(np.sum(used)) // 200)
        raw_dups = export.meta["duplicates"] if "duplicates" in export.meta else []
        validated_dups = _validate_duplicates(raw_dups, export.n)
        dups = [[i for i in g if used[i]] for g in validated_dups]
        dups = [g for g in dups if len(g) > 1]

        # Group-preserve duplicate groups (and lineages when available) inside study inner folds.
        groups: list[int] | None = None
        if dups:
            groups = list(range(export.n))
            for members in dups:
                for i in members:
                    groups[i] = members[0]

        folds = []
        for f in range(len(raw_test)):
            test = roles == f
            train = (roles == -1) | ((roles >= 0) & (roles != f))
            for g in dups:
                _need(not (any(test[i] for i in g) and any(train[i] for i in g)),
                      f"study outer fold {f} splits a k-mer-identical duplicate group")
            inner = _training_folds(
                export.y,
                train,
                groups,
                INNER_K,
                _draw_rng(export.meta["id"], STUDY_SCHEME, seed, f, "inner"),
            )
            folds.append({"fold": f, "train": train, "test": test, "inner": inner})
        plan_info = {"sha256": None, "inner_k": INNER_K}
    else:
        raise Refuse("unsupported scheme")

    # Strict fold hygiene invariants.
    inner_k = plan_info["inner_k"]
    for fo in folds:
        f, train, test, inner = fo["fold"], fo["train"], fo["test"], fo["inner"]
        _need(not bool(np.any(train & test)), f"fold {f} overlaps train and test")
        _need(bool(np.all((inner >= 0) == train)), f"fold {f} inner folds do not match training rows")
        _need(bool(np.all(inner < inner_k)), f"fold {f} has inner fold index >= {inner_k}")
        _need(_both_classes(train, export.y), f"fold {f} training rows lack a class")
        _need(_both_classes(test, export.y), f"fold {f} test rows lack a class")
        for j in range(inner_k):
            _need(_both_classes(train & (inner != j), export.y), f"fold {f} inner train {j} lacks a class")
            _need(_both_classes(train & (inner == j), export.y), f"fold {f} inner val {j} lacks a class")

    return plan_info, folds, floor, ff_sha


# ---------------------------------------------------------------- 31-mer fold-safe encoder

def _chi_square_screen(
    X_bin: np.ndarray,
    y: np.ndarray,
    floor: int,
    max_features: int,
) -> np.ndarray:
    """Fold-safe 31-mer candidate filter + chi-square top-k (matching GRM rules)."""
    n_train, n_cols = X_bin.shape
    if n_cols == 0:
        return np.zeros(0, dtype=np.int64)
    lo, hi = floor, n_train - floor
    support = X_bin.sum(axis=0, dtype=np.int64)
    keep_mask = (support >= lo) & (support <= hi)
    cand = np.flatnonzero(keep_mask)
    if cand.size == 0:
        return np.zeros(0, dtype=np.int64)

    # Deduplicate identical training patterns keeping lowest feature index.
    sub = X_bin[:, cand]
    seen: dict[bytes, int] = {}
    unique_cols: list[int] = []
    for pos_i in range(cand.size):
        col_bytes = np.ascontiguousarray(sub[:, pos_i]).tobytes()
        if col_bytes not in seen:
            col_idx = int(cand[pos_i])
            seen[col_bytes] = col_idx
            unique_cols.append(col_idx)
    uniq = np.array(unique_cols, dtype=np.int64)

    pos_mask = y.astype(bool)
    np_ = float(np.sum(pos_mask))
    nn = float(n_train) - np_
    sub_u = X_bin[:, uniq]
    a = sub_u[pos_mask].sum(axis=0, dtype=np.float64)
    b = sub_u[~pos_mask].sum(axis=0, dtype=np.float64)
    c = np_ - a
    d = nn - b
    denom = (a + b) * (c + d) * np_ * nn
    diff = a * d - b * c
    scores = np.zeros(uniq.shape[0], dtype=np.float64)
    nz = denom != 0.0
    scores[nz] = float(n_train) * (diff[nz] * diff[nz]) / denom[nz]

    order = np.lexsort((uniq, -scores))
    chosen = uniq[order[:max_features]]
    chosen.sort()
    return chosen


def _pattern_mix(n_words: int) -> np.ndarray:
    """Return deterministic odd uint64 mixing constants for `n_words` 64-bit words."""
    if n_words <= _PATTERN_MIX_CACHE.shape[1]:
        return _PATTERN_MIX_CACHE[:, :n_words]
    return (
        np.random.default_rng(20261121).integers(1, 1 << 63, size=(2, n_words), dtype=np.uint64)
        | np.uint64(1)
    )


def _indices_to_words(indices: np.ndarray, n_samples: int, n_words: int) -> np.ndarray:
    """Pack sample indices in [0, n_samples) into little-endian uint64 bitmask words."""
    words = np.zeros(n_words, dtype="<u8")
    idx = np.asarray(indices, dtype=np.int64)
    if idx.size == 0:
        return words
    _need(idx.ndim == 1, "sample indices must be 1D")
    _need(bool(np.all((idx >= 0) & (idx < n_samples))), "sample index out of range")
    word_pos = idx >> 6
    bit_vals = np.uint64(1) << (idx & 63).astype(np.uint64)
    np.bitwise_or.at(words, word_pos, bit_vals)
    return words


def _popcount_u64(arr: np.ndarray) -> np.ndarray:
    """Count set bits per row of a 2D uint64 array."""
    if arr.shape[0] == 0:
        return np.zeros(0, dtype=np.int64)
    contig = np.ascontiguousarray(arr, dtype="<u8")
    return _POPCOUNT_LUT[contig.view(np.uint8)].reshape(contig.shape[0], -1).sum(axis=1, dtype=np.int64)


def _row_hash_u64(masked: np.ndarray) -> np.ndarray:
    """Compute two deterministic 64-bit hashes per masked uint64 row."""
    n_rows, n_words = masked.shape
    if n_rows == 0:
        return np.zeros((0, 2), dtype=np.uint64)
    mix = _pattern_mix(n_words)
    vals = np.asarray(masked, dtype=np.uint64)
    out = np.zeros((n_rows, 2), dtype=np.uint64)
    with np.errstate(over="ignore"):
        for lane in range(2):
            x = vals ^ mix[lane, :n_words]
            x = (x ^ (x >> np.uint64(31))) * np.uint64(0x7FB5D329728EA185)
            x = (x ^ (x >> np.uint64(27))) * np.uint64(0x81DADEF4BC2DD44D)
            x = x ^ (x >> np.uint64(33))
            acc = np.zeros(n_rows, dtype=np.uint64)
            for j in range(n_words):
                acc = (acc * np.uint64(0x9E3779B97F4A7C15)) ^ x[:, j]
            out[:, lane] = acc
    return out


def _chi_square_screen_packed(
    kmer_packed: np.ndarray,
    n_samples: int,
    train_idx: np.ndarray,
    y_train: np.ndarray,
    floor: int,
    max_features: int,
) -> np.ndarray:
    """Fold-safe packed 31-mer candidate filter + chi-square top-k matching dense screening."""
    m_rows, n_words = kmer_packed.shape
    tr = np.asarray(train_idx, dtype=np.int64)
    yb = np.asarray(y_train, dtype=bool)
    _need(tr.ndim == 1 and yb.ndim == 1 and tr.shape[0] == yb.shape[0], "train_idx and y_train length mismatch")
    n_train = int(tr.shape[0])
    if m_rows == 0 or n_train == 0 or max_features <= 0:
        return np.zeros(0, dtype=np.int64)
    _need(bool(np.all((tr >= 0) & (tr < n_samples))), "train_idx out of range")
    _need(np.unique(tr).shape[0] == n_train, "train_idx must not contain duplicate indices")

    train_words = _indices_to_words(tr, n_samples, n_words)
    pos_words = _indices_to_words(tr[yb], n_samples, n_words)
    neg_words = _indices_to_words(tr[~yb], n_samples, n_words)

    np_ = float(np.sum(yb))
    nn = float(n_train) - np_
    lo, hi = int(floor), n_train - int(floor)
    chunk_rows = int(_SCREEN_ROW_CHUNK)
    _need(chunk_rows >= 1, "screen chunk size must be >= 1")

    cand_row_parts: list[np.ndarray] = []
    cand_hash_parts: list[np.ndarray] = []
    for start in range(0, m_rows, chunk_rows):
        end = min(start + chunk_rows, m_rows)
        block = np.asarray(kmer_packed[start:end], dtype="<u8")
        masked = block & train_words
        support = _popcount_u64(masked)
        inside = np.flatnonzero((support >= lo) & (support <= hi))
        if inside.size == 0:
            continue
        cand_row_parts.append(inside + start)
        cand_hash_parts.append(_row_hash_u64(masked[inside]))

    if not cand_row_parts:
        return np.zeros(0, dtype=np.int64)

    cand_rows = np.concatenate(cand_row_parts)
    cand_hashes = np.concatenate(cand_hash_parts, axis=0)
    del cand_row_parts, cand_hash_parts

    # Deduplicate identical training patterns keeping lowest row index, verifying
    # exact packed bits on every hash match so deduplication is collision-free.
    sort_ord = np.lexsort((cand_rows, cand_hashes[:, 1], cand_hashes[:, 0]))
    rows_s = cand_rows[sort_ord]
    ha_s = cand_hashes[sort_ord, 0]
    hb_s = cand_hashes[sort_ord, 1]
    del cand_rows, cand_hashes, sort_ord

    m_cand = int(rows_s.shape[0])
    if m_cand == 1:
        uniq = rows_s.copy()
    else:
        same_prev = (ha_s[1:] == ha_s[:-1]) & (hb_s[1:] == hb_s[:-1])
        is_first = np.empty(m_cand, dtype=bool)
        is_first[0] = True
        is_first[1:] = ~same_prev
        keep = is_first.copy()

        dup_pos = np.flatnonzero(~is_first)
        if dup_pos.size > 0:
            first_indices = np.where(is_first, np.arange(m_cand, dtype=np.int64), 0)
            bucket_start = np.maximum.accumulate(first_indices)
            rep_pos = bucket_start[dup_pos]

            collision_buckets: set[int] = set()
            for s in range(0, dup_pos.size, chunk_rows):
                e = min(s + chunk_rows, dup_pos.size)
                dp = dup_pos[s:e]
                rp = rep_pos[s:e]
                dup_pats = np.asarray(kmer_packed[rows_s[dp]], dtype="<u8") & train_words
                rep_pats = np.asarray(kmer_packed[rows_s[rp]], dtype="<u8") & train_words
                exact_match = np.all(dup_pats == rep_pats, axis=1)
                if not bool(np.all(exact_match)):
                    for b_start in np.unique(rp[~exact_match]):
                        collision_buckets.add(int(b_start))

            if collision_buckets:
                for b_start in sorted(collision_buckets):
                    b_end = b_start + 1
                    while b_end < m_cand and not is_first[b_end]:
                        b_end += 1
                    b_rows = rows_s[b_start:b_end]
                    b_pats = np.asarray(kmer_packed[b_rows], dtype="<u8") & train_words
                    seen_pats: set[bytes] = {b_pats[0].tobytes()}
                    for off in range(1, b_rows.shape[0]):
                        key = b_pats[off].tobytes()
                        if key not in seen_pats:
                            seen_pats.add(key)
                            keep[b_start + off] = True

        uniq = rows_s[keep]
        uniq.sort()
    del rows_s, ha_s, hb_s

    a = np.zeros(uniq.shape[0], dtype=np.float64)
    b = np.zeros(uniq.shape[0], dtype=np.float64)
    for s in range(0, uniq.shape[0], chunk_rows):
        e = min(s + chunk_rows, uniq.shape[0])
        block_u = np.asarray(kmer_packed[uniq[s:e]], dtype="<u8")
        a[s:e] = _popcount_u64(block_u & pos_words).astype(np.float64)
        b[s:e] = _popcount_u64(block_u & neg_words).astype(np.float64)

    c = np_ - a
    d = nn - b
    denom = (a + b) * (c + d) * np_ * nn
    diff = a * d - b * c
    scores = np.zeros(uniq.shape[0], dtype=np.float64)
    nz = denom != 0.0
    scores[nz] = float(n_train) * (diff[nz] * diff[nz]) / denom[nz]

    order = np.lexsort((uniq, -scores))
    chosen = uniq[order[:max_features]]
    chosen.sort()
    return chosen


def _unpack_selected_rows(
    kmer_packed: np.ndarray,
    row_indices: np.ndarray,
    sample_idx: np.ndarray,
    n_samples: int,
) -> np.ndarray:
    """Unpack only `row_indices` for `sample_idx` into a (len(sample_idx), len(row_indices)) float64 array."""
    s_idx = np.asarray(sample_idx, dtype=np.int64)
    r_idx = np.asarray(row_indices, dtype=np.int64)
    if r_idx.size == 0:
        return np.zeros((s_idx.shape[0], 0), dtype=np.float64)
    if s_idx.size == 0:
        return np.zeros((0, r_idx.shape[0]), dtype=np.float64)
    _need(bool(np.all((s_idx >= 0) & (s_idx < n_samples))), "sample index out of range")
    sub = np.ascontiguousarray(kmer_packed[r_idx], dtype="<u8")
    bits = np.unpackbits(sub.view(np.uint8), axis=1, bitorder="little")[:, :n_samples]
    return np.asfortranarray(bits[:, s_idx].T, dtype=np.float64)


class Kmer31FoldEncoder:
    """Fold-safe 31-mer screener and standardizer built on `grm export` binary matrix."""

    def __init__(
        self,
        kmer_dense: np.ndarray | None = None,
        floor: int = 1,
        max_features: int = KMER_SCREEN_DEFAULT,
        standardize: bool = True,
        *,
        kmer_packed: np.ndarray | None = None,
        n_samples: int | None = None,
    ) -> None:
        if kmer_packed is not None:
            _need(kmer_dense is None, "provide either kmer_dense or kmer_packed, not both")
            _need(n_samples is not None and _is_strict_int(n_samples) and n_samples >= 0, "packed mode requires n_samples >= 0")
            _need(
                kmer_packed.ndim == 2 and kmer_packed.dtype.kind == "u" and kmer_packed.dtype.itemsize == 8,
                "kmer_packed must be a 2D uint64 array",
            )
            _need(kmer_packed.shape[1] == (n_samples + 63) // 64, "kmer_packed word width does not match n_samples")
            self._packed: np.ndarray | None = kmer_packed
            self._n_samples: int = n_samples
            self._dense: np.ndarray | None = None
        else:
            _need(kmer_dense is not None and kmer_dense.ndim == 2, "kmer matrix must be 2D")
            if n_samples is not None:
                _need(_is_strict_int(n_samples) and n_samples >= 0, "packed mode requires n_samples >= 0")
                _need(
                    kmer_dense.dtype.kind == "u" and kmer_dense.dtype.itemsize == 8,
                    "kmer_packed must be a 2D uint64 array",
                )
                _need(kmer_dense.shape[1] == (n_samples + 63) // 64, "kmer_packed word width does not match n_samples")
                self._packed = kmer_dense
                self._n_samples = n_samples
                self._dense = None
            else:
                self._packed = None
                self._n_samples = int(kmer_dense.shape[0])
                self._dense = kmer_dense
        self.floor = int(floor)
        self.max_features = int(max_features)
        self.standardize = bool(standardize)
        self.selected_cols_: np.ndarray = np.zeros(0, dtype=np.int64)
        self.mean_: np.ndarray = np.zeros(0, dtype=np.float64)
        self.scale_: np.ndarray = np.zeros(0, dtype=np.float64)
        self.fitted_: bool = False

    def fit(self, train_idx: np.ndarray, y_train: np.ndarray) -> "Kmer31FoldEncoder":
        if self._packed is not None:
            self.selected_cols_ = _chi_square_screen_packed(
                self._packed,
                self._n_samples,
                train_idx,
                y_train,
                self.floor,
                self.max_features,
            )
            if self.selected_cols_.size == 0:
                self.mean_ = np.zeros(0, dtype=np.float64)
                self.scale_ = np.zeros(0, dtype=np.float64)
            else:
                X_sel = _unpack_selected_rows(
                    self._packed,
                    self.selected_cols_,
                    train_idx,
                    self._n_samples,
                )
                if self.standardize:
                    self.mean_, self.scale_ = FT._fit_standardizer(X_sel)
                else:
                    self.mean_ = np.zeros(X_sel.shape[1], dtype=np.float64)
                    self.scale_ = np.ones(X_sel.shape[1], dtype=np.float64)
        else:
            assert self._dense is not None
            X_tr_bin = self._dense[train_idx]
            self.selected_cols_ = _chi_square_screen(X_tr_bin, y_train, self.floor, self.max_features)
            if self.selected_cols_.size == 0:
                self.mean_ = np.zeros(0, dtype=np.float64)
                self.scale_ = np.zeros(0, dtype=np.float64)
            else:
                X_sel = X_tr_bin[:, self.selected_cols_].astype(np.float64)
                if self.standardize:
                    self.mean_, self.scale_ = FT._fit_standardizer(X_sel)
                else:
                    self.mean_ = np.zeros(X_sel.shape[1], dtype=np.float64)
                    self.scale_ = np.ones(X_sel.shape[1], dtype=np.float64)
        self.fitted_ = True
        return self

    def transform(self, idx: np.ndarray) -> np.ndarray:
        _need(self.fitted_, "Kmer31FoldEncoder must be fitted before transform")
        if self.selected_cols_.size == 0:
            return np.zeros((idx.shape[0], 0), dtype=np.float64)
        if self._packed is not None:
            X = _unpack_selected_rows(self._packed, self.selected_cols_, idx, self._n_samples)
        else:
            assert self._dense is not None
            X = self._dense[idx][:, self.selected_cols_].astype(np.float64)
        if not self.standardize:
            return X
        return FT._apply_standardizer(X, self.mean_, self.scale_)

    def state_fingerprint(self) -> str:
        _need(self.fitted_, "Kmer31FoldEncoder must be fitted before fingerprinting")
        h = hashlib.sha256()
        h.update(np.ascontiguousarray(self.selected_cols_, dtype="<i8").tobytes())
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()


# ---------------------------------------------------------------- deterministic L2 logistic regression

def class_balanced_weights(y: np.ndarray) -> np.ndarray:
    """Balanced sample weights summing to len(y), matching GRM's class weights."""
    yb = y.astype(bool)
    n = float(yb.shape[0])
    pos = float(np.sum(yb))
    neg = n - pos
    return np.where(yb, n / (2.0 * max(pos, 1.0)), n / (2.0 * max(neg, 1.0))).astype(np.float64)


def _sigmoid(z: np.ndarray) -> np.ndarray:
    zc = np.clip(z, -500.0, 500.0)
    return np.where(zc >= 0.0, 1.0 / (1.0 + np.exp(-zc)), np.exp(zc) / (1.0 + np.exp(zc)))


def _logistic_objective(
    X: np.ndarray,
    y_f: np.ndarray,
    w_norm: np.ndarray,
    coef: np.ndarray,
    intercept: float,
    lam: float,
) -> float:
    z = X @ coef + intercept
    # Stable log(1 + exp(z)) - y * z = softplus(z) - y * z
    log1p_exp = np.logaddexp(0.0, z)
    nll = float(np.sum(w_norm * (log1p_exp - y_f * z)))
    return nll + 0.5 * lam * float(np.dot(coef, coef))


def fit_l2_logistic(
    X: np.ndarray,
    y: np.ndarray,
    lam: float,
    *,
    tol: float = DEFAULT_TOL,
    max_iter: int = DEFAULT_MAX_ITER,
    gram: np.ndarray | None = None,
) -> dict[str, Any]:
    """Deterministic class-balanced L2-regularized logistic regression (pure NumPy).

    Solves min_{w, b} (1/n) sum_i omega_i log(1 + exp(-y'_i (x_i . w + b))) + (lam/2) ||w||^2
    via Newton-IRLS with Armijo line search until the gradient norm falls below
    `tol`. Uses a direct (p+1)x(p+1) primal solve when p <= n, and a Woodbury
    n x n SPD solve when p > n.
    """
    _need(_is_strict_num(lam) and lam > 0.0 and math.isfinite(lam), "lambda must be finite and > 0")
    _need(_is_strict_int(max_iter) and max_iter >= 1, "max_iter must be an integer >= 1")
    _need(_is_strict_num(tol) and tol > 0.0 and math.isfinite(tol), "tol must be finite and > 0")
    X = np.ascontiguousarray(X, dtype=np.float64)
    n, p = X.shape
    yb = y.astype(bool)
    y_f = yb.astype(np.float64)
    w_sample = class_balanced_weights(yb)
    w_norm = w_sample / float(n)

    if p == 0:
        return {
            "coef": np.zeros(0, dtype=np.float64),
            "intercept": 0.0,
            "converged": True,
            "n_iter": 0,
            "null_fit": True,
            "grad_norm": 0.0,
        }

    # Check if every column has zero gradient at (0, 0) (e.g. all-zero / constant matrix).
    p0 = np.full(n, 0.5, dtype=np.float64)
    g0_w = X.T @ (w_norm * (p0 - y_f))
    if float(np.max(np.abs(g0_w))) <= ZERO_COEF_TOL:
        return {
            "coef": np.zeros(p, dtype=np.float64),
            "intercept": 0.0,
            "converged": True,
            "n_iter": 0,
            "null_fit": True,
            "grad_norm": 0.0,
        }

    coef = np.zeros(p, dtype=np.float64)
    intercept = 0.0
    use_woodbury = p > n
    K = gram if (use_woodbury and gram is not None) else (X @ X.T if use_woodbury else None)

    converged = False
    n_iter = 0
    grad_norm = float("inf")
    obj = _logistic_objective(X, y_f, w_norm, coef, intercept, lam)

    for it in range(1, max_iter + 1):
        n_iter = it
        z = X @ coef + intercept
        prob = _sigmoid(z)
        resid = w_norm * (prob - y_f)
        g_w = X.T @ resid + lam * coef
        g_b = float(np.sum(resid))
        grad_norm = float(max(np.max(np.abs(g_w)), abs(g_b)))
        if grad_norm <= tol:
            converged = True
            break

        s = np.maximum(w_norm * prob * (1.0 - prob), 1e-16)
        if not use_woodbury:
            Xs = X * s[:, None]
            H = np.empty((p + 1, p + 1), dtype=np.float64)
            H[:p, :p] = X.T @ Xs
            H[:p, :p].flat[:: p + 1] += lam
            col_b = X.T @ s
            H[:p, p] = col_b
            H[p, :p] = col_b
            H[p, p] = float(np.sum(s))
            rhs = np.empty(p + 1, dtype=np.float64)
            rhs[:p] = -g_w
            rhs[p] = -g_b
            step = np.linalg.solve(H, rhs)
            dw = step[:p]
            db = float(step[p])
        else:
            # Woodbury SPD solve for H_ww = X^T diag(s) X + lam I_p.
            sqrt_s = np.sqrt(s)
            assert K is not None
            M = (K * (sqrt_s[:, None] * sqrt_s[None, :])) / lam
            M.flat[:: n + 1] += 1.0
            h_wb = X.T @ s
            h_bb = float(np.sum(s))
            # Solve H_ww [u1, u2] = [-g_w, h_wb] simultaneously.
            R = np.column_stack((-g_w, h_wb))  # p x 2
            BR = sqrt_s[:, None] * (X @ R)  # n x 2
            Z_sol = np.linalg.solve(M, BR)  # n x 2
            U = (R - (X.T @ (sqrt_s[:, None] * Z_sol)) / lam) / lam  # p x 2
            u1 = U[:, 0]
            u2 = U[:, 1]
            schur = max(h_bb - float(np.dot(h_wb, u2)), 1e-16)
            db = (-g_b - float(np.dot(h_wb, u1))) / schur
            dw = u1 - db * u2

        directional = float(np.dot(g_w, dw)) + g_b * db
        if directional >= 0.0:
            # Fallback to steepest descent if numerical noise flips curvature.
            dw = -g_w
            db = -g_b
            directional = float(np.dot(g_w, dw)) + g_b * db

        alpha = 1.0
        accepted = False
        for _ in range(30):
            cand_w = coef + alpha * dw
            cand_b = intercept + alpha * db
            cand_obj = _logistic_objective(X, y_f, w_norm, cand_w, cand_b, lam)
            if cand_obj <= obj + 1e-4 * alpha * directional + 1e-15:
                coef = cand_w
                intercept = cand_b
                obj = cand_obj
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break

    # Final gradient check after last step.
    z = X @ coef + intercept
    prob = _sigmoid(z)
    resid = w_norm * (prob - y_f)
    g_w = X.T @ resid + lam * coef
    g_b = float(np.sum(resid))
    grad_norm = float(max(np.max(np.abs(g_w)), abs(g_b)))
    if grad_norm <= tol:
        converged = True

    coef = np.where(np.abs(coef) <= ZERO_COEF_TOL, 0.0, coef)
    null_fit = bool(np.all(coef == 0.0))
    return {
        "coef": coef,
        "intercept": float(intercept),
        "converged": converged,
        "n_iter": n_iter,
        "null_fit": null_fit,
        "grad_norm": grad_norm,
    }


def predict_l2_logistic(X: np.ndarray, coef: np.ndarray, intercept: float) -> np.ndarray:
    X_arr = np.ascontiguousarray(X, dtype=np.float64)
    coef_arr = np.ascontiguousarray(coef, dtype=np.float64)
    b = float(intercept)
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        scores = X_arr @ coef_arr + b
    _need(bool(np.all(np.isfinite(scores))), "linear prediction scores became non-finite")
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        probs = _sigmoid(scores)
    _need(bool(np.all(np.isfinite(probs))), "linear prediction scores became non-finite")
    return probs


def _block_logistic_objective(
    X: np.ndarray,
    y_f: np.ndarray,
    w_norm: np.ndarray,
    coef: np.ndarray,
    intercept: float,
    lam_vec: np.ndarray,
) -> float:
    z = X @ coef + intercept
    log1p_exp = np.logaddexp(0.0, z)
    nll = float(np.sum(w_norm * (log1p_exp - y_f * z)))
    return nll + 0.5 * float(np.sum(lam_vec * coef * coef))


def fit_block_l2_logistic(
    X_blocks: Sequence[np.ndarray],
    y: np.ndarray,
    block_lambdas: Sequence[float],
    *,
    tol: float = DEFAULT_TOL,
    max_iter: int = DEFAULT_MAX_ITER,
    block_grams: Sequence[np.ndarray | None] | None = None,
    X_concat: np.ndarray | None = None,
) -> dict[str, Any]:
    """Deterministic class-balanced multi-block L2-regularized logistic regression.

    Solves min_{w, b} (1/n) sum_i omega_i log(1 + exp(-y'_i (x_i . w + b)))
                      + (1/2) sum_g lam_g ||w_(g)||_2^2
    via Jacobi-preconditioned primal Newton-IRLS (p <= n) or multi-block
    Woodbury SPD Newton-IRLS (p > n) using per-block Gram matrices K_g = X_g X_g^T.
    """
    n_blocks = len(X_blocks)
    _need(n_blocks >= 1, "fit_block_l2_logistic requires at least one feature block")
    _need(len(block_lambdas) == n_blocks, "block_lambdas length must match X_blocks")
    lams: list[float] = []
    for lam in block_lambdas:
        _need(_is_strict_num(lam) and lam > 0.0 and math.isfinite(lam), "block lambda must be finite and > 0")
        lams.append(float(lam))
    _need(_is_strict_int(max_iter) and max_iter >= 1, "max_iter must be an integer >= 1")
    _need(_is_strict_num(tol) and tol > 0.0 and math.isfinite(tol), "tol must be finite and > 0")

    yb = np.asarray(y, dtype=bool)
    n = int(yb.shape[0])
    _need(yb.ndim == 1 and n > 0, "y must be a non-empty 1D array")
    y_f = yb.astype(np.float64)
    w_sample = class_balanced_weights(yb)
    w_norm = w_sample / float(n)

    widths: list[int] = []
    clean_blocks: list[np.ndarray] = []
    for b_idx, blk in enumerate(X_blocks):
        arr = np.ascontiguousarray(blk, dtype=np.float64)
        _need(arr.ndim == 2 and arr.shape[0] == n, f"block {b_idx} row count mismatch")
        widths.append(int(arr.shape[1]))
        clean_blocks.append(arr)

    p = int(sum(widths))
    if p == 0:
        return {
            "coef": np.zeros(0, dtype=np.float64),
            "intercept": 0.0,
            "converged": True,
            "n_iter": 0,
            "null_fit": True,
            "grad_norm": 0.0,
            "block_widths": tuple(widths),
            "block_lambdas": tuple(lams),
        }

    if X_concat is not None:
        X = np.ascontiguousarray(X_concat, dtype=np.float64)
        _need(X.shape == (n, p), "X_concat shape mismatch")
    else:
        nonempty = [b for b in clean_blocks if b.shape[1] > 0]
        X = np.ascontiguousarray(np.concatenate(nonempty, axis=1), dtype=np.float64)

    lam_vec = np.empty(p, dtype=np.float64)
    offset = 0
    for width, lam in zip(widths, lams):
        if width > 0:
            lam_vec[offset : offset + width] = lam
            offset += width
    inv_lam = 1.0 / lam_vec

    p0 = np.full(n, 0.5, dtype=np.float64)
    g0_w = X.T @ (w_norm * (p0 - y_f))
    if float(np.max(np.abs(g0_w))) <= ZERO_COEF_TOL:
        return {
            "coef": np.zeros(p, dtype=np.float64),
            "intercept": 0.0,
            "converged": True,
            "n_iter": 0,
            "null_fit": True,
            "grad_norm": 0.0,
            "block_widths": tuple(widths),
            "block_lambdas": tuple(lams),
        }

    coef = np.zeros(p, dtype=np.float64)
    intercept = 0.0
    use_woodbury = p > n

    K_eff: np.ndarray | None = None
    if use_woodbury:
        K_eff = np.zeros((n, n), dtype=np.float64)
        for b_idx, (blk, width, lam) in enumerate(zip(clean_blocks, widths, lams)):
            if width == 0:
                continue
            if block_grams is not None and block_grams[b_idx] is not None:
                K_g = block_grams[b_idx]
                assert K_g is not None
            else:
                K_g = blk @ blk.T
            K_eff += K_g / lam

    # Precompute symmetric Jacobi scaling d = [lam^{-1/2}, 1] for well-conditioned primal solves.
    primal_scale = np.empty(p + 1, dtype=np.float64) if not use_woodbury else None
    if primal_scale is not None:
        primal_scale[:p] = np.sqrt(inv_lam)
        primal_scale[p] = 1.0

    converged = False
    n_iter = 0
    grad_norm = float("inf")
    obj = _block_logistic_objective(X, y_f, w_norm, coef, intercept, lam_vec)

    for it in range(1, max_iter + 1):
        n_iter = it
        z = X @ coef + intercept
        prob = _sigmoid(z)
        resid = w_norm * (prob - y_f)
        g_w = X.T @ resid + lam_vec * coef
        g_b = float(np.sum(resid))
        grad_norm = float(max(np.max(np.abs(g_w)), abs(g_b)))
        if grad_norm <= tol:
            converged = True
            break

        s = np.maximum(w_norm * prob * (1.0 - prob), 1e-16)
        if not use_woodbury:
            assert primal_scale is not None
            Xs = X * s[:, None]
            H = np.empty((p + 1, p + 1), dtype=np.float64)
            H[:p, :p] = X.T @ Xs
            H[:p, :p].flat[:: p + 1] += lam_vec
            col_b = X.T @ s
            H[:p, p] = col_b
            H[p, :p] = col_b
            H[p, p] = float(np.sum(s))
            rhs = np.empty(p + 1, dtype=np.float64)
            rhs[:p] = -g_w
            rhs[p] = -g_b
            H_scaled = H * (primal_scale[:, None] * primal_scale[None, :])
            rhs_scaled = rhs * primal_scale
            step_scaled = np.linalg.solve(H_scaled, rhs_scaled)
            step = step_scaled * primal_scale
            dw = step[:p]
            db = float(step[p])
        else:
            sqrt_s = np.sqrt(s)
            assert K_eff is not None
            M = K_eff * (sqrt_s[:, None] * sqrt_s[None, :])
            M.flat[:: n + 1] += 1.0
            h_wb = X.T @ s
            h_bb = float(np.sum(s))
            R = np.column_stack((-g_w, h_wb))
            d_inv_r = inv_lam[:, None] * R
            BR = sqrt_s[:, None] * (X @ d_inv_r)
            Z_sol = np.linalg.solve(M, BR)
            U = d_inv_r - inv_lam[:, None] * (X.T @ (sqrt_s[:, None] * Z_sol))
            u1 = U[:, 0]
            u2 = U[:, 1]
            schur = max(h_bb - float(np.dot(h_wb, u2)), 1e-16)
            db = (-g_b - float(np.dot(h_wb, u1))) / schur
            dw = u1 - db * u2

        directional = float(np.dot(g_w, dw)) + g_b * db
        if directional >= 0.0:
            dw = -g_w
            db = -g_b
            directional = float(np.dot(g_w, dw)) + g_b * db

        alpha = 1.0
        accepted = False
        for _ in range(30):
            cand_w = coef + alpha * dw
            cand_b = intercept + alpha * db
            cand_obj = _block_logistic_objective(X, y_f, w_norm, cand_w, cand_b, lam_vec)
            if cand_obj <= obj + 1e-4 * alpha * directional + 1e-15:
                coef = cand_w
                intercept = cand_b
                obj = cand_obj
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break

    z = X @ coef + intercept
    prob = _sigmoid(z)
    resid = w_norm * (prob - y_f)
    g_w = X.T @ resid + lam_vec * coef
    g_b = float(np.sum(resid))
    grad_norm = float(max(np.max(np.abs(g_w)), abs(g_b)))
    if grad_norm <= tol:
        converged = True

    coef = np.where(np.abs(coef) <= ZERO_COEF_TOL, 0.0, coef)
    null_fit = bool(np.all(coef == 0.0))
    return {
        "coef": coef,
        "intercept": float(intercept),
        "converged": converged,
        "n_iter": n_iter,
        "null_fit": null_fit,
        "grad_norm": grad_norm,
        "block_widths": tuple(widths),
        "block_lambdas": tuple(lams),
    }


# ---------------------------------------------------------------- convex simplex stacking

def project_simplex(v: np.ndarray) -> np.ndarray:
    """Euclidean projection onto the unit probability simplex {w >= 0, sum(w) = 1}."""
    arr = np.asarray(v, dtype=np.float64).ravel()
    m = int(arr.shape[0])
    _need(m >= 1, "simplex projection requires a non-empty vector")
    _need(bool(np.all(np.isfinite(arr))), "simplex projection received non-finite values")
    u = np.sort(arr)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, m + 1, dtype=np.float64)
    cond = u - cssv / ind > 0.0
    rho = int(np.flatnonzero(cond)[-1])
    theta = cssv[rho] / float(rho + 1)
    w = np.maximum(arr - theta, 0.0)
    total = float(np.sum(w))
    if total > 0.0:
        w = w / total
    else:
        w = np.full(m, 1.0 / float(m), dtype=np.float64)
    return np.where(w == 0.0, 0.0, w)


def predict_simplex_stack(
    P_eval: np.ndarray,
    weights: np.ndarray,
    *,
    space: str = "logit",
    clip: float = LOSS_CLIP,
) -> np.ndarray:
    """Combine base-arm predicted probabilities with convex simplex weights."""
    _need(space in ("logit", "prob"), "simplex space must be 'logit' or 'prob'")
    _need(_is_strict_num(clip) and 0.0 < clip < 0.5, "simplex clip must be in (0, 0.5)")
    P_arr = np.ascontiguousarray(P_eval, dtype=np.float64)
    w_arr = np.asarray(weights, dtype=np.float64).ravel()
    _need(P_arr.ndim == 2 and P_arr.shape[1] == w_arr.shape[0], "simplex prediction shape mismatch")
    _need(bool(np.all(np.isfinite(P_arr))) and bool(np.all(np.isfinite(w_arr))), "non-finite simplex inputs")
    P_c = np.clip(P_arr, clip, 1.0 - clip)
    if space == "logit":
        logits = np.log(P_c / (1.0 - P_c))
        return _sigmoid(logits @ w_arr)
    out = P_c @ w_arr
    return np.clip(out, clip, 1.0 - clip)


def fit_simplex_weights(
    P_oof: np.ndarray,
    y: np.ndarray,
    *,
    space: str = "logit",
    clip: float = LOSS_CLIP,
    tol: float = SIMPLEX_DEFAULT_TOL,
    max_iter: int = SIMPLEX_DEFAULT_MAX_ITER,
) -> dict[str, Any]:
    """Fit non-negative convex simplex weights (w >= 0, sum = 1) on OOF predictions.

    Minimizes class-balanced log loss via deterministic Projected Gradient Descent
    with Barzilai-Borwein step sizing and Armijo backtracking, certified by the
    exact Frank-Wolfe duality gap on the probability simplex.
    """
    _need(space in ("logit", "prob"), "simplex space must be 'logit' or 'prob'")
    _need(_is_strict_num(clip) and 0.0 < clip < 0.5, "simplex clip must be in (0, 0.5)")
    _need(_is_strict_num(tol) and tol > 0.0 and math.isfinite(tol), "tol must be finite and > 0")
    _need(_is_strict_int(max_iter) and max_iter >= 1, "max_iter must be an integer >= 1")

    P_arr = np.ascontiguousarray(P_oof, dtype=np.float64)
    yb = np.asarray(y, dtype=bool)
    _need(P_arr.ndim == 2 and yb.ndim == 1 and P_arr.shape[0] == yb.shape[0], "P_oof and y shape mismatch")
    n, m = P_arr.shape
    _need(n > 0 and m >= 1, "P_oof must be non-empty")
    _need(bool(np.all(np.isfinite(P_arr))), "P_oof contains non-finite values")

    y_f = yb.astype(np.float64)
    w_norm = class_balanced_weights(yb) / float(n)
    P_c = np.clip(P_arr, clip, 1.0 - clip)
    L_mat = np.log(P_c / (1.0 - P_c)) if space == "logit" else None

    def _obj_and_grad(w_vec: np.ndarray) -> tuple[float, np.ndarray]:
        if space == "logit":
            assert L_mat is not None
            z = L_mat @ w_vec
            val = float(np.sum(w_norm * (np.logaddexp(0.0, z) - y_f * z)))
            prob = _sigmoid(z)
            grad = L_mat.T @ (w_norm * (prob - y_f))
            return val, grad
        p_mix = np.clip(P_c @ w_vec, 1e-15, 1.0 - 1e-15)
        val = float(np.sum(w_norm * np.where(yb, -np.log(p_mix), -np.log(1.0 - p_mix))))
        d_p = np.where(yb, -w_norm / p_mix, w_norm / (1.0 - p_mix))
        grad = P_c.T @ d_p
        return val, grad

    w = np.full(m, 1.0 / float(m), dtype=np.float64)
    obj, g = _obj_and_grad(w)
    gap = float(np.dot(g, w) - np.min(g))
    converged = gap <= tol
    n_iter = 0
    step_init = 1.0

    for it in range(1, max_iter + 1):
        if converged:
            break
        n_iter = it
        step = step_init
        accepted = False
        cand_w = w
        cand_obj = obj
        cand_g = g
        for _ in range(50):
            trial = project_simplex(w - step * g)
            diff = trial - w
            slope = float(np.dot(g, diff))
            if slope >= -1e-18:
                break
            t_obj, t_g = _obj_and_grad(trial)
            if t_obj <= obj + 1e-4 * slope + 1e-15:
                cand_w = trial
                cand_obj = t_obj
                cand_g = t_g
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
        s_vec = cand_w - w
        y_vec = cand_g - g
        sy = float(np.dot(s_vec, y_vec))
        ss = float(np.dot(s_vec, s_vec))
        if sy > 1e-16 and ss > 0.0:
            step_init = min(max(ss / sy, 1e-6), 1e6)
        else:
            step_init = 1.0
        w = cand_w
        obj = cand_obj
        g = cand_g
        gap = float(np.dot(g, w) - np.min(g))
        if gap <= tol:
            converged = True
            break

    # Clean tiny numerical dust without degrading objective.
    cleaned = np.where(w < 1e-12, 0.0, w)
    s_clean = float(np.sum(cleaned))
    if s_clean > 0.0:
        cleaned = cleaned / s_clean
        c_obj, c_g = _obj_and_grad(cleaned)
        if c_obj <= obj + 1e-11:
            w = np.where(cleaned == 0.0, 0.0, cleaned)
            obj = c_obj
            g = c_g
            gap = float(np.dot(g, w) - np.min(g))

    return {
        "weights": w,
        "objective": float(obj),
        "duality_gap": float(max(gap, 0.0)),
        "converged": bool(converged or gap <= tol),
        "n_iter": int(n_iter),
        "space": space,
    }


def inner_balanced_log_loss(scores: np.ndarray, y: np.ndarray) -> float:
    """Class-balanced mean log loss for inner-fold hyperparameter selection."""
    yb = y.astype(bool)
    n = yb.shape[0]
    pos = float(np.sum(yb))
    p = np.clip(scores, INNER_LOSS_CLIP, 1.0 - INNER_LOSS_CLIP)
    terms = np.where(
        yb,
        -np.log(p) * n / (2.0 * max(pos, 1.0)),
        -np.log(1.0 - p) * n / (2.0 * max(n - pos, 1.0)),
    )
    return float(np.sum(terms)) / max(n, 1)


def fold_calls(scores: np.ndarray, y: np.ndarray) -> dict[str, Any]:
    """Confusion counts at 0.5 cutoff and clipped log loss sum (matches src/cutoff.rs)."""
    yb = y.astype(bool)
    p = np.clip(scores, LOSS_CLIP, 1.0 - LOSS_CLIP)
    pred = scores >= CUTOFF
    loss_sum = float(np.sum(np.where(yb, -np.log(p), -np.log(1.0 - p))))
    return {
        "n": int(yb.shape[0]),
        "tp": int(np.sum(pred & yb)),
        "fp": int(np.sum(pred & ~yb)),
        "tn": int(np.sum(~pred & ~yb)),
        "fn": int(np.sum(~pred & yb)),
        "loss_sum": loss_sum,
    }


def pooled_metrics(fold_rows: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Pool outer-fold calls into dataset-level classification and calibration metrics."""
    n = sum(r["calls"]["n"] for r in fold_rows)
    tp = sum(r["calls"]["tp"] for r in fold_rows)
    fp = sum(r["calls"]["fp"] for r in fold_rows)
    tn = sum(r["calls"]["tn"] for r in fold_rows)
    fn = sum(r["calls"]["fn"] for r in fold_rows)
    loss_sum = sum(r["calls"]["loss_sum"] for r in fold_rows)
    n_pos = tp + fn
    n_neg = tn + fp
    recall = tp / n_pos if n_pos > 0 else 0.0
    specificity = tn / n_neg if n_neg > 0 else 0.0
    ba = 0.5 * (recall + specificity)
    vme = fn / n_pos if n_pos > 0 else 0.0
    me = fp / n_neg if n_neg > 0 else 0.0
    log_loss = loss_sum / n if n > 0 else 0.0
    return {
        "n": n,
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "balanced_accuracy": ba,
        "recall": recall,
        "specificity": specificity,
        "vme": vme,
        "me": me,
        "log_loss": log_loss,
    }


# ---------------------------------------------------------------- representation arm specs

class ArmSpec:
    """One representation arm in a fixed-learner comparison.

    `build_fold_pair(train_idx, eval_idx, y_train)` must fit strictly on
    `train_idx` (never reading `eval_idx` labels or values) and return
    `(X_train, X_eval, fitted_state)`.
    """

    def __init__(
        self,
        name: str,
        kind: str,
        build_fn: Callable[[np.ndarray, np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray, Any]],
        *,
        exposure_audits: list[dict[str, Any]] | None = None,
        sample_order: Sequence[str] | None = None,
        expected_n_samples: int | None = None,
        component_arms: Sequence["ArmSpec"] | None = None,
    ) -> None:
        _need(isinstance(name, str) and bool(name.strip()), "arm name must be non-empty")
        if sample_order is not None:
            _need(
                isinstance(sample_order, Sequence)
                and not isinstance(sample_order, (str, bytes, bytearray))
                and all(isinstance(s, str) and bool(s.strip()) for s in sample_order),
                "arm sample_order must be a sequence of non-empty strings",
            )
        if expected_n_samples is not None:
            _need(
                _is_strict_int(expected_n_samples) and expected_n_samples >= 0,
                "arm expected_n_samples must be an integer >= 0",
            )
        if component_arms is not None:
            _need(
                isinstance(component_arms, Sequence)
                and not isinstance(component_arms, (str, bytes, bytearray))
                and all(isinstance(a, ArmSpec) for a in component_arms),
                "arm component_arms must be a sequence of ArmSpec objects",
            )
        self.name = name.strip()
        self.kind = kind
        self._build_fn = build_fn
        self.exposure_audits: list[dict[str, Any]] = list(exposure_audits or ())
        self.sample_order: tuple[str, ...] | None = tuple(sample_order) if sample_order is not None else None
        self.expected_n_samples: int | None = expected_n_samples
        self.component_arms: tuple[ArmSpec, ...] = tuple(component_arms) if component_arms is not None else ()

    @property
    def claim_ceiling(self) -> str:
        if not self.exposure_audits:
            return "retrospective_internal_split"
        return EA.min_claim_ceiling([a["effective_claim_ceiling"] for a in self.exposure_audits])

    def fit_transform_pair(
        self,
        train_idx: np.ndarray,
        eval_idx: np.ndarray,
        y_train: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, Any]:
        X_tr, X_ev, state = self._build_fn(train_idx, eval_idx, y_train)
        _need(X_tr.ndim == 2 and X_ev.ndim == 2, f"arm {self.name}: feature matrices must be 2D")
        _need(X_tr.shape[0] == train_idx.shape[0], f"arm {self.name}: X_train row mismatch")
        _need(X_ev.shape[0] == eval_idx.shape[0], f"arm {self.name}: X_eval row mismatch")
        _need(X_tr.shape[1] == X_ev.shape[1], f"arm {self.name}: X_train/X_eval column mismatch")
        _need(bool(np.all(np.isfinite(X_tr))) and bool(np.all(np.isfinite(X_ev))),
              f"arm {self.name}: non-finite feature values")
        return X_tr, X_ev, state


def make_kmer31_arm(
    export: ExportDataset,
    floor: int,
    *,
    name: str = "kmer31",
    max_features: int = KMER_SCREEN_DEFAULT,
    standardize: bool = True,
) -> ArmSpec:
    _ = export.kmer_packed

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        packed = export.kmer_packed
        enc = Kmer31FoldEncoder(
            kmer_packed=packed,
            n_samples=export.n,
            floor=floor,
            max_features=max_features,
            standardize=standardize,
        )
        enc.fit(train_idx, y_train)
        return enc.transform(train_idx), enc.transform(eval_idx), enc

    return ArmSpec(name=name, kind="kmer31", build_fn=_build)


def make_protein_variant_arm(
    isolates_aligned: Sequence[Sequence[dict[str, Any]]],
    *,
    name: str = "protein_variants",
    target_genes: Sequence[str] | None = None,
    frozen_catalogue_variants: Sequence[tuple[str, str]] | None = None,
    vocabulary_mode: str = "train_only",
    min_support: int = 1,
    max_support_margin: int = 0,
    include_synonymous: bool = False,
    include_unseen_side_feature: bool = True,
) -> ArmSpec:
    """Build a fold-safe protein-variant arm from per-isolate variant lists.

    `isolates_aligned` must be a sequence following `export.samples` order with
    exact length `len(export.samples)`. Its length is recorded on the returned
    `ArmSpec` and verified against `export.samples` before any fit runs.
    """
    _need(
        isinstance(isolates_aligned, Sequence)
        and not isinstance(isolates_aligned, (str, bytes, bytearray)),
        "protein_variants arm isolates_aligned must be a sequence in export.samples order",
    )
    isolates_seq = tuple(isolates_aligned)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        del y_train
        enc = FT.ProteinVariantEncoder(
            target_genes=target_genes,
            frozen_catalogue_variants=frozen_catalogue_variants,
            vocabulary_mode=vocabulary_mode,
            min_support=min_support,
            max_support_margin=max_support_margin,
            include_synonymous=include_synonymous,
            include_unseen_side_feature=include_unseen_side_feature,
        )
        tr_isos = [isolates_seq[int(i)] for i in train_idx]
        ev_isos = [isolates_seq[int(i)] for i in eval_idx]
        X_tr = enc.fit_transform(tr_isos)
        X_ev = enc.transform(ev_isos)
        return X_tr, X_ev, enc

    return ArmSpec(
        name=name,
        kind="protein_variants",
        build_fn=_build,
        expected_n_samples=len(isolates_seq),
    )


def make_burden_arm(
    isolates_aligned: Sequence[Sequence[dict[str, Any]]],
    target_genes: Sequence[str],
    *,
    regions: Sequence[dict[str, Any]] | None = None,
    standardize: bool = True,
    include_synonymous: bool = False,
    name: str = "gene_burden",
) -> ArmSpec:
    """Build a fold-safe gene and predefined-region burden arm.

    `isolates_aligned` must be a sequence following `export.samples` order with
    exact length `len(export.samples)`. Its length is recorded on the returned
    `ArmSpec` and verified against `export.samples` before any fit runs.
    """
    _need(
        isinstance(isolates_aligned, Sequence)
        and not isinstance(isolates_aligned, (str, bytes, bytearray)),
        "gene_burden arm isolates_aligned must be a sequence in export.samples order",
    )
    isolates_seq = tuple(isolates_aligned)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        del y_train
        enc = FT.BurdenEncoder(
            target_genes=target_genes,
            regions=regions,
            standardize=standardize,
            include_synonymous=include_synonymous,
        )
        tr_isos = [isolates_seq[int(i)] for i in train_idx]
        ev_isos = [isolates_seq[int(i)] for i in eval_idx]
        X_tr = enc.fit_transform(tr_isos)
        X_ev = enc.transform(ev_isos)
        return X_tr, X_ev, enc

    return ArmSpec(
        name=name,
        kind="gene_burden",
        build_fn=_build,
        expected_n_samples=len(isolates_seq),
    )


def make_site_context_arm(
    isolates_aligned: Sequence[Sequence[dict[str, Any]]],
    target_genes: Sequence[str],
    *,
    window_size: int = 20,
    window_stride: int = 10,
    min_site_support: int = 2,
    min_window_support: int = 2,
    max_support_margin: int = 0,
    include_synonymous: bool = False,
    include_unseen_side_feature: bool = True,
    standardize: bool = True,
    name: str = "site_context",
) -> ArmSpec:
    """Build a fold-safe residue-site and fixed-window coordinate context arm."""
    _need(
        isinstance(isolates_aligned, Sequence)
        and not isinstance(isolates_aligned, (str, bytes, bytearray)),
        "site_context arm isolates_aligned must be a sequence in export.samples order",
    )
    isolates_seq = tuple(isolates_aligned)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        del y_train
        enc = FT.SiteContextEncoder(
            target_genes=target_genes,
            window_size=window_size,
            window_stride=window_stride,
            min_site_support=min_site_support,
            min_window_support=min_window_support,
            max_support_margin=max_support_margin,
            include_synonymous=include_synonymous,
            include_unseen_side_feature=include_unseen_side_feature,
            standardize=standardize,
        )
        tr_isos = [isolates_seq[int(i)] for i in train_idx]
        ev_isos = [isolates_seq[int(i)] for i in eval_idx]
        X_tr = enc.fit_transform(tr_isos)
        X_ev = enc.transform(ev_isos)
        return X_tr, X_ev, enc

    return ArmSpec(
        name=name,
        kind="site_context",
        build_fn=_build,
        expected_n_samples=len(isolates_seq),
    )


def make_site_position_context_arm(
    isolates_aligned: Sequence[Sequence[dict[str, Any]]],
    target_genes: Sequence[str],
    *,
    window_size: int = 20,
    window_stride: int = 10,
    min_site_support: int = 2,
    min_window_support: int = 2,
    max_support_margin: int = 0,
    gene_lengths: dict[str, int] | None = None,
    site_conservation: dict[tuple[str, int], float] | None = None,
    include_synonymous: bool = False,
    include_unseen_side_feature: bool = True,
    standardize: bool = True,
    name: str = "site_position_context",
) -> ArmSpec:
    """Build a fold-safe Block 5 site-position context arm."""
    _need(
        isinstance(isolates_aligned, Sequence)
        and not isinstance(isolates_aligned, (str, bytes, bytearray)),
        "site_position_context arm isolates_aligned must be a sequence in export.samples order",
    )
    isolates_seq = tuple(isolates_aligned)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        del y_train
        enc = FT.SitePositionContextEncoder(
            target_genes=target_genes,
            window_size=window_size,
            window_stride=window_stride,
            min_site_support=min_site_support,
            min_window_support=min_window_support,
            max_support_margin=max_support_margin,
            gene_lengths=gene_lengths,
            site_conservation=site_conservation,
            include_synonymous=include_synonymous,
            include_unseen_side_feature=include_unseen_side_feature,
            standardize=standardize,
        )
        tr_isos = [isolates_seq[int(i)] for i in train_idx]
        ev_isos = [isolates_seq[int(i)] for i in eval_idx]
        X_tr = enc.fit_transform(tr_isos)
        X_ev = enc.transform(ev_isos)
        return X_tr, X_ev, enc

    return ArmSpec(
        name=name,
        kind="site_position_context",
        build_fn=_build,
        expected_n_samples=len(isolates_seq),
    )


def make_static_3d_pocket_arm(
    isolates_aligned: Sequence[Sequence[dict[str, Any]]],
    target_genes: Sequence[str],
    structure_profiles: dict[str, dict[int, dict[str, float]]] | str | Path,
    *,
    pocket_cutoff: float = 6.0,
    buried_rsa_cutoff: float = 0.20,
    include_synonymous: bool = False,
    standardize: bool = True,
    permute_coords_seed: int | None = None,
    name: str = "static_3d_pocket",
) -> ArmSpec:
    """Build a fold-safe Wave 9B Block 6 static wild-type 3D pocket/burial arm."""
    _need(
        isinstance(isolates_aligned, Sequence)
        and not isinstance(isolates_aligned, (str, bytes, bytearray)),
        "static_3d_pocket arm isolates_aligned must be a sequence in export.samples order",
    )
    isolates_seq = tuple(isolates_aligned)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        del y_train
        enc = FT.Static3DPocketEncoder(
            target_genes=target_genes,
            structure_profiles=structure_profiles,
            pocket_cutoff=pocket_cutoff,
            buried_rsa_cutoff=buried_rsa_cutoff,
            include_synonymous=include_synonymous,
            standardize=standardize,
            permute_coords_seed=permute_coords_seed,
        )
        tr_isos = [isolates_seq[int(i)] for i in train_idx]
        ev_isos = [isolates_seq[int(i)] for i in eval_idx]
        X_tr = enc.fit_transform(tr_isos)
        X_ev = enc.transform(ev_isos)
        return X_tr, X_ev, enc

    return ArmSpec(
        name=name,
        kind="static_3d_pocket",
        build_fn=_build,
        expected_n_samples=len(isolates_seq),
    )


def make_spatial_3d_kernel_arm(
    isolates_aligned: Sequence[Sequence[dict[str, Any]]],
    target_genes: Sequence[str],
    residue_coords: dict[str, dict[int, Sequence[float]]] | str | Path,
    *,
    bandwidths: Sequence[float] = (6.0, 10.0),
    min_anchor_support: int = 2,
    max_support_margin: int = 0,
    row_center_by_gene: bool = True,
    include_synonymous: bool = False,
    standardize: bool = True,
    pca_components: int | None = None,
    permute_coords_seed: int | None = None,
    name: str = "spatial_3d_kernel",
) -> ArmSpec:
    """Build a fold-safe Wave 9B Block 6 spatial 3D Gaussian-kernel smoothing arm."""
    _need(
        isinstance(isolates_aligned, Sequence)
        and not isinstance(isolates_aligned, (str, bytes, bytearray)),
        "spatial_3d_kernel arm isolates_aligned must be a sequence in export.samples order",
    )
    isolates_seq = tuple(isolates_aligned)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        del y_train
        enc = FT.Spatial3DKernelEncoder(
            target_genes=target_genes,
            residue_coords=residue_coords,
            bandwidths=bandwidths,
            min_anchor_support=min_anchor_support,
            max_support_margin=max_support_margin,
            row_center_by_gene=row_center_by_gene,
            include_synonymous=include_synonymous,
            standardize=standardize,
            pca_components=pca_components,
            permute_coords_seed=permute_coords_seed,
        )
        tr_isos = [isolates_seq[int(i)] for i in train_idx]
        ev_isos = [isolates_seq[int(i)] for i in eval_idx]
        X_tr = enc.fit_transform(tr_isos)
        X_ev = enc.transform(ev_isos)
        return X_tr, X_ev, enc

    return ArmSpec(
        name=name,
        kind="spatial_3d_kernel",
        build_fn=_build,
        expected_n_samples=len(isolates_seq),
    )


def make_saprot_arm(
    adapter: FT.SaProtAdapter,
    *,
    name: str | None = None,
) -> ArmSpec:
    """Build a fold-safe Wave 9B Block 6 structure-aware protein LM arm."""
    _need(isinstance(adapter, FT.SaProtAdapter), "saprot arm requires a SaProtAdapter")
    return make_foundation_arm(adapter, name=name or "saprot_3d")


def make_foundation_arm(
    adapter: FT.FoundationScoreAdapter,
    *,
    name: str | None = None,
) -> ArmSpec:
    """Build a fold-safe foundation-model arm from a validated `FoundationScoreAdapter`.

    Snapshots `adapter` and records `sample_order` so `compare_representations`
    verifies exact ordered equality with `export.samples` before any fit runs.
    """
    _need(isinstance(adapter, FT.FoundationScoreAdapter), "foundation arm requires a FoundationScoreAdapter")
    adapter_snapshot = adapter.snapshot()
    arm_name = name or f"foundation_{adapter_snapshot.exposure_audit_['model_family']}"
    sample_order = tuple(adapter_snapshot.samples)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        del y_train
        enc = adapter_snapshot.clone_unfitted()
        X_tr = enc.fit_transform(train_idx)
        X_ev = enc.transform(eval_idx)
        return X_tr, X_ev, enc

    return ArmSpec(
        name=arm_name,
        kind="foundation",
        build_fn=_build,
        exposure_audits=[adapter_snapshot.exposure_audit_],
        sample_order=sample_order,
    )


def make_concat_arm(name: str, arms: Sequence[ArmSpec]) -> ArmSpec:
    """Concatenate two or more representation arms fold-safely under one learner."""
    _need(
        isinstance(arms, Sequence)
        and not isinstance(arms, (str, bytes, bytearray))
        and len(arms) >= 2
        and all(isinstance(a, ArmSpec) for a in arms),
        "concat arm requires at least two component arms",
    )
    arms_tuple = tuple(arms)
    audits: list[dict[str, Any]] = []
    for a in arms_tuple:
        audits.extend(a.exposure_audits)

    def _build(train_idx: np.ndarray, eval_idx: np.ndarray, y_train: np.ndarray):
        tr_parts: list[np.ndarray] = []
        ev_parts: list[np.ndarray] = []
        states: dict[str, Any] = {}
        for a in arms_tuple:
            X_tr, X_ev, st = a.fit_transform_pair(train_idx, eval_idx, y_train)
            tr_parts.append(X_tr)
            ev_parts.append(X_ev)
            states[a.name] = st
        X_tr_all = np.concatenate(tr_parts, axis=1) if tr_parts else np.zeros((train_idx.shape[0], 0), dtype=np.float64)
        X_ev_all = np.concatenate(ev_parts, axis=1) if ev_parts else np.zeros((eval_idx.shape[0], 0), dtype=np.float64)
        return X_tr_all, X_ev_all, states

    return ArmSpec(
        name=name,
        kind="concat",
        build_fn=_build,
        exposure_audits=audits,
        component_arms=arms_tuple,
    )


# ---------------------------------------------------------------- comparator core

def _evaluate_arm_fold(
    arm: ArmSpec,
    y: np.ndarray,
    fo: dict[str, Any],
    inner_k: int,
    lambda_grid: Sequence[float],
    tol: float,
    max_iter: int,
) -> tuple[dict[str, Any], np.ndarray, dict[str, Any]]:
    """Run inner-fold lambda selection + outer-train refit strictly inside outer fold `fo`."""
    train_mask = fo["train"]
    test_mask = fo["test"]
    inner = fo["inner"]
    tr_idx = np.flatnonzero(train_mask)
    te_idx = np.flatnonzero(test_mask)

    # Inner-fold CV strictly on outer training rows; every encoder refits inside each inner train split.
    n_lam = len(lambda_grid)
    pooled_inner_preds = np.full((n_lam, tr_idx.shape[0]), np.nan, dtype=np.float64)
    local_pos = {int(g_i): l_i for l_i, g_i in enumerate(tr_idx)}
    inner_failed = [False] * n_lam

    for j in range(inner_k):
        in_tr = np.flatnonzero(train_mask & (inner != j))
        in_va = np.flatnonzero(train_mask & (inner == j))
        X_in_tr, X_in_va, _ = arm.fit_transform_pair(in_tr, in_va, y[in_tr])
        gram = (X_in_tr @ X_in_tr.T) if X_in_tr.shape[1] > X_in_tr.shape[0] else None
        va_local = np.array([local_pos[int(g_i)] for g_i in in_va], dtype=np.int64)
        prev_rate = float(np.sum(y[in_tr])) / float(in_tr.shape[0])
        for li, lam in enumerate(lambda_grid):
            fit_j = fit_l2_logistic(X_in_tr, y[in_tr], lam, tol=tol, max_iter=max_iter, gram=gram)
            if not fit_j["converged"]:
                inner_failed[li] = True
            if fit_j["null_fit"]:
                preds = np.full(in_va.shape[0], prev_rate, dtype=np.float64)
            else:
                preds = predict_l2_logistic(X_in_va, fit_j["coef"], fit_j["intercept"])
            pooled_inner_preds[li, va_local] = preds

    # Pick lambda minimizing pooled inner class-balanced log loss; ties go to larger lambda.
    best_choice: tuple[tuple[float, float], int] | None = None
    for li, lam in enumerate(lambda_grid):
        if inner_failed[li]:
            continue
        loss = round(inner_balanced_log_loss(pooled_inner_preds[li], y[tr_idx]), 12)
        key = (loss, -round(float(lam), 12))
        if best_choice is None or key < best_choice[0]:
            best_choice = (key, li)

    inner_failed_grid_points = int(sum(1 for failed in inner_failed if failed))
    inner_all_grid_failed = int(best_choice is None)

    # Fallback if every inner grid point failed convergence: still pick lowest loss deterministically.
    if best_choice is None:
        for li, lam in enumerate(lambda_grid):
            loss = round(inner_balanced_log_loss(pooled_inner_preds[li], y[tr_idx]), 12)
            key = (loss, -round(float(lam), 12))
            if best_choice is None or key < best_choice[0]:
                best_choice = (key, li)

    assert best_choice is not None
    picked_lam = float(lambda_grid[best_choice[1]])

    # Outer-fold refit strictly on outer training rows, then predict outer test rows.
    X_tr, X_te, fitted_encoder = arm.fit_transform_pair(tr_idx, te_idx, y[tr_idx])
    refit = fit_l2_logistic(X_tr, y[tr_idx], picked_lam, tol=tol, max_iter=max_iter)
    if refit["null_fit"]:
        te_scores = np.full(te_idx.shape[0], float(np.sum(y[tr_idx])) / float(tr_idx.shape[0]), dtype=np.float64)
        constant = 1
    else:
        te_scores = predict_l2_logistic(X_te, refit["coef"], refit["intercept"])
        constant = 0

    fold_row = {
        "fold": int(fo["fold"]),
        "train": int(tr_idx.shape[0]),
        "train_resistant": int(np.sum(y[tr_idx])),
        "test": int(te_idx.shape[0]),
        "test_resistant": int(np.sum(y[te_idx])),
        "n_features": int(X_tr.shape[1]),
        "picked_lambda": picked_lam,
        "converged": int(refit["converged"]),
        "null_fit": int(refit["null_fit"]),
        "constant": constant,
        "inner_failed_grid_points": inner_failed_grid_points,
        "inner_all_grid_failed": inner_all_grid_failed,
        "calls": fold_calls(te_scores, y[te_idx]),
    }
    fit_state = {
        "fold": int(fo["fold"]),
        "picked_lambda": picked_lam,
        "encoder": fitted_encoder,
        "coef": refit["coef"].copy(),
        "intercept": float(refit["intercept"]),
        "converged": bool(refit["converged"]),
        "null_fit": bool(refit["null_fit"]),
    }
    return fold_row, te_scores, fit_state


def _nearest_grid_value(target: float, grid: Sequence[float]) -> float:
    log_t = math.log(max(target, 1e-12))
    return float(min(grid, key=lambda g: (abs(math.log(g) - log_t), -float(g))))


def _balanced_accuracy_at_cutoff(
    probs: np.ndarray,
    y_sub: np.ndarray,
    *,
    cutoff: float = CUTOFF,
) -> float | None:
    yb = np.asarray(y_sub, dtype=bool)
    pos = int(np.sum(yb))
    neg = int(yb.shape[0] - pos)
    if pos == 0 or neg == 0:
        return None
    pred = np.asarray(probs, dtype=np.float64) >= float(cutoff)
    recall = float(np.sum(pred & yb)) / float(pos)
    spec = float(np.sum((~pred) & (~yb))) / float(neg)
    return 0.5 * (recall + spec)


def inner_cv_balanced_accuracy_1se_guard(
    base_oof_probs: np.ndarray,
    aug_oof_probs: np.ndarray,
    y_train: np.ndarray,
    inner_folds_local: np.ndarray,
    *,
    cutoff: float = CUTOFF,
    se_mult: float = 1.0,
    min_oof_dll: float = 0.0,
    require_ll_mean_pos: bool = False,
) -> dict[str, Any]:
    """Lineage-clustered inner-CV `1-SE` balanced-accuracy gate for optional blocks.

    Admits the augmented block set strictly when its mean per-inner-fold BA
    improvement over the base block set clears `se_mult * SE` across >= 2
    polymorphic lineage-clustered inner folds AND pooled inner BA strictly
    improves. Operates strictly on training OOF predictions (zero outer reads).
    """
    _need(
        _is_strict_num(se_mult) and se_mult >= 0.0 and math.isfinite(se_mult),
        "se_mult must be finite and >= 0",
    )
    yb = np.asarray(y_train, dtype=bool)
    folds = np.asarray(inner_folds_local, dtype=np.int64)
    p_base = np.asarray(base_oof_probs, dtype=np.float64)
    p_aug = np.asarray(aug_oof_probs, dtype=np.float64)
    _need(
        yb.ndim == 1
        and folds.shape == yb.shape
        and p_base.shape == yb.shape
        and p_aug.shape == yb.shape,
        "1-SE guard input shape mismatch",
    )

    pooled_base = _balanced_accuracy_at_cutoff(p_base, yb, cutoff=cutoff)
    pooled_aug = _balanced_accuracy_at_cutoff(p_aug, yb, cutoff=cutoff)
    pooled_base_f = 0.5 if pooled_base is None else float(pooled_base)
    pooled_aug_f = 0.5 if pooled_aug is None else float(pooled_aug)

    fold_diffs: list[float] = []
    for f_id in sorted(int(f) for f in np.unique(folds) if int(f) >= 0):
        mask = folds == f_id
        b_ba = _balanced_accuracy_at_cutoff(p_base[mask], yb[mask], cutoff=cutoff)
        a_ba = _balanced_accuracy_at_cutoff(p_aug[mask], yb[mask], cutoff=cutoff)
        if b_ba is not None and a_ba is not None:
            fold_diffs.append(float(a_ba - b_ba))

    base_bll = float(inner_balanced_log_loss(p_base, yb))
    aug_bll = float(inner_balanced_log_loss(p_aug, yb))
    pooled_dll = float(base_bll - aug_bll)
    ll_diffs: list[float] = []
    for f_id in sorted(int(f) for f in np.unique(folds) if int(f) >= 0):
        mask = folds == f_id
        if int(np.sum(yb[mask])) > 0 and int(np.sum(~yb[mask])) > 0:
            ll_diffs.append(
                float(inner_balanced_log_loss(p_base[mask], yb[mask]))
                - float(inner_balanced_log_loss(p_aug[mask], yb[mask]))
            )
    mean_fold_dll = float(np.mean(ll_diffs)) if ll_diffs else 0.0

    k_valid = len(fold_diffs)
    if k_valid >= 2:
        diffs_arr = np.asarray(fold_diffs, dtype=np.float64)
        mean_diff = float(np.mean(diffs_arr))
        sd_diff = float(np.std(diffs_arr, ddof=1))
        se_diff: float | None = float(sd_diff / math.sqrt(float(k_valid)))
        ba_ok = bool(
            (mean_diff > float(se_mult) * se_diff + 1e-12)
            and (pooled_aug_f > pooled_base_f + 1e-12)
        )
        dll_ok = (float(min_oof_dll) <= 0.0) or (pooled_dll >= float(min_oof_dll) - 1e-12)
        ll_mean_ok = (not require_ll_mean_pos) or (mean_fold_dll > 1e-12)
        admitted = bool(ba_ok and dll_ok and ll_mean_ok)
    else:
        mean_diff = float(fold_diffs[0]) if k_valid == 1 else 0.0
        se_diff = None
        admitted = False

    return {
        "guard_applied": True,
        "admitted": admitted,
        "se_mult": float(se_mult),
        "min_oof_dll": float(min_oof_dll),
        "require_ll_mean_pos": bool(require_ll_mean_pos),
        "base_inner_ba": pooled_base_f,
        "aug_inner_ba": pooled_aug_f,
        "pooled_delta_ba": float(pooled_aug_f - pooled_base_f),
        "mean_fold_delta_ba": mean_diff,
        "se_fold_delta_ba": se_diff,
        "base_inner_bll": base_bll,
        "aug_inner_bll": aug_bll,
        "pooled_dll": pooled_dll,
        "mean_fold_dll": mean_fold_dll,
        "valid_inner_folds": int(k_valid),
    }


ANCHOR_TWO_SCALING_MODES: tuple[str, str] = ("gram_trace", "column_width")
ANCHOR_TWO_TRACE_FLOOR: float = 1e-12


def compute_anchor2_block_scales(
    sub_cache: Sequence[dict[str, Any]],
    sub_n: int,
    *,
    scaling: str = "gram_trace",
    trace_floor: float = ANCHOR_TWO_TRACE_FLOOR,
) -> tuple[float, ...]:
    """Compute fold-isolated Anchor 2 per-block penalty scales from inner training folds.

    - ``"gram_trace"`` (default): true normalized Gram trace
      ``Tr(K_g) / n = mean_i ||x_{i,g}||_2^2`` averaged across inner training
      folds in ``sub_cache``, guarded by ``trace_floor`` (``1e-12``), and
      scaled as ``trace_g / min_trace``.
    - ``"column_width"``: legacy column-count scaling ``mean_width / min_width``.
    """
    if scaling not in ANCHOR_TWO_SCALING_MODES:
        raise ValueError(
            f"anchor2_scaling must be one of {ANCHOR_TWO_SCALING_MODES}, got {scaling!r}"
        )
    if sub_n <= 0:
        return ()
    n_folds = max(len(sub_cache), 1)
    if scaling == "column_width":
        width_sums = [0] * sub_n
        for entry in sub_cache:
            tr_b = entry["tr_blocks"]
            for bi in range(sub_n):
                width_sums[bi] += int(tr_b[bi].shape[1])
        mean_widths = [max(w / float(n_folds), 1.0) for w in width_sums]
        min_w = min(mean_widths)
        return tuple(float(w / min_w) for w in mean_widths)

    trace_sums = [0.0] * sub_n
    for entry in sub_cache:
        tr_b = entry["tr_blocks"]
        b_grams = entry.get("block_grams")
        for bi in range(sub_n):
            X_g = tr_b[bi]
            n_rows = int(X_g.shape[0])
            if n_rows == 0 or X_g.shape[1] == 0:
                tr_val = 0.0
            elif b_grams is not None and b_grams[bi] is not None:
                tr_val = float(np.trace(b_grams[bi])) / float(n_rows)
            else:
                tr_val = float(np.einsum("ij,ij->", X_g, X_g)) / float(n_rows)
            trace_sums[bi] += tr_val
    floor = float(trace_floor)
    mean_traces = [max(ts / float(n_folds), floor) for ts in trace_sums]
    min_trace = min(mean_traces)
    return tuple(float(t / min_trace) for t in mean_traces)


def evaluate_block_l2_fold(
    block_arms: Sequence[ArmSpec],
    y: np.ndarray,
    fo: dict[str, Any],
    inner_k: int,
    lambda_grid: Sequence[float] = BLOCK_LAMBDA_GRID,
    tol: float = DEFAULT_TOL,
    max_iter: int = DEFAULT_MAX_ITER,
    *,
    search: str = "auto",
    max_sweeps: int = 3,
    guarded_from_index: int | None = None,
    guard_se_mult: float = 1.0,
    guard_min_oof_dll: float = 0.0,
    guard_require_ll_mean_pos: bool = False,
    block2_ratio_floor_alphas: Sequence[float] | None = None,
    anchor2_scaling: str = "gram_trace",
) -> tuple[dict[str, Any], np.ndarray, dict[str, Any]]:
    """Run strict zero-leakage inner-CV multi-block L2 tuning and outer-train refit.

    Each component block arm is fitted strictly inside each inner training fold
    (for block-lambda selection) and refitted strictly on the outer training fold.
    Outer test rows never inform feature extraction, scaling, block-lambda search,
    or model weights.

    When `guarded_from_index` is set (`1 <= k < len(block_arms)`), blocks `k..`
    (e.g., Block 2 CMH k-mers) are admitted ONLY if their lineage-clustered inner-CV
    balanced accuracy strictly clears the base block set `0..k-1` (e.g.,
    `block0_kg_plus_b1`) by `> guard_se_mult * SE`. Otherwise the model falls back
    cleanly to the base block set alone with zero contamination from rejected blocks.
    """
    if anchor2_scaling not in ANCHOR_TWO_SCALING_MODES:
        raise ValueError(
            f"anchor2_scaling must be one of {ANCHOR_TWO_SCALING_MODES}, got {anchor2_scaling!r}"
        )
    n_blocks = len(block_arms)
    _need(n_blocks >= 1, "evaluate_block_l2_fold requires at least one block arm")
    _need(search in ("auto", "grid", "coordinate"), "search must be 'auto', 'grid', or 'coordinate'")
    _need(_is_strict_int(max_sweeps) and max_sweeps >= 1, "max_sweeps must be >= 1")
    lam_grid = tuple(float(x) for x in lambda_grid)
    _need(len(lam_grid) > 0 and all(x > 0.0 and math.isfinite(x) for x in lam_grid), "invalid lambda_grid")
    if guarded_from_index is not None:
        _need(
            _is_strict_int(guarded_from_index) and 1 <= guarded_from_index <= n_blocks,
            "guarded_from_index must be in [1, len(block_arms)]",
        )
        _need(
            _is_strict_num(guard_se_mult) and guard_se_mult >= 0.0 and math.isfinite(guard_se_mult),
            "guard_se_mult must be finite and >= 0",
        )

    train_mask = fo["train"]
    test_mask = fo["test"]
    inner = fo["inner"]
    tr_idx = np.flatnonzero(train_mask)
    te_idx = np.flatnonzero(test_mask)
    local_pos = {int(g_i): l_i for l_i, g_i in enumerate(tr_idx)}

    # Fit every block encoder strictly inside each inner training fold once, caching per-block Grams.
    inner_cache: list[dict[str, Any]] = []
    for j in range(inner_k):
        in_tr = np.flatnonzero(train_mask & (inner != j))
        in_va = np.flatnonzero(train_mask & (inner == j))
        if in_tr.shape[0] == 0 or in_va.shape[0] == 0:
            continue
        y_in_tr = y[in_tr]
        n_pos_j = int(np.sum(y_in_tr))
        single_class = (n_pos_j == 0) or (n_pos_j == int(in_tr.shape[0]))
        tr_blocks: list[np.ndarray] = []
        va_blocks: list[np.ndarray] = []
        for arm in block_arms:
            X_b_tr, X_b_va, _ = arm.fit_transform_pair(in_tr, in_va, y_in_tr)
            tr_blocks.append(X_b_tr)
            va_blocks.append(X_b_va)
        total_p = sum(b.shape[1] for b in tr_blocks)
        use_grams = total_p > in_tr.shape[0]
        b_grams: list[np.ndarray | None] | None = (
            [(b @ b.T if b.shape[1] > 0 else None) for b in tr_blocks] if use_grams else None
        )
        inner_cache.append({
            "tr_blocks": tr_blocks,
            "va_blocks": va_blocks,
            "block_grams": b_grams,
            "y_in_tr": y_in_tr,
            "va_local": np.array([local_pos[int(g_i)] for g_i in in_va], dtype=np.int64),
            "prev_rate": float(n_pos_j) / float(in_tr.shape[0]),
            "single_class": single_class,
        })

    def _optimize_block_subset(
        sub_n: int,
        extra_anchors: Sequence[tuple[float, ...]] = (),
        ratio_floor_alpha: float | None = None,
    ) -> tuple[tuple[float, ...], np.ndarray, int, int, int, tuple[float, ...]]:
        sub_cache: list[dict[str, Any]] = []
        for entry in inner_cache:
            tr_b = entry["tr_blocks"][:sub_n]
            va_b = entry["va_blocks"][:sub_n]
            ne_tr = [b for b in tr_b if b.shape[1] > 0]
            ne_va = [b for b in va_b if b.shape[1] > 0]
            n_tr_j = int(entry["y_in_tr"].shape[0])
            n_va_j = int(entry["va_local"].shape[0])
            X_tr_c = (
                np.ascontiguousarray(np.concatenate(ne_tr, axis=1), dtype=np.float64)
                if ne_tr
                else np.zeros((n_tr_j, 0), dtype=np.float64)
            )
            X_va_c = (
                np.ascontiguousarray(np.concatenate(ne_va, axis=1), dtype=np.float64)
                if ne_va
                else np.zeros((n_va_j, 0), dtype=np.float64)
            )
            sub_p = int(X_tr_c.shape[1])
            if sub_p > n_tr_j:
                if entry["block_grams"] is not None:
                    b_grams = entry["block_grams"][:sub_n]
                else:
                    b_grams = [(b @ b.T if b.shape[1] > 0 else None) for b in tr_b]
            else:
                b_grams = None
            sub_cache.append({
                "tr_blocks": tr_b,
                "va_blocks": va_b,
                "X_tr_cat": X_tr_c,
                "X_va_cat": X_va_c,
                "block_grams": b_grams,
                "y_in_tr": entry["y_in_tr"],
                "va_local": entry["va_local"],
                "prev_rate": entry["prev_rate"],
                "single_class": entry["single_class"],
            })

        eval_memo: dict[tuple[float, ...], tuple[tuple[float, float, tuple[float, ...]], bool]] = {}
        ratio_mult: float | None = None
        if ratio_floor_alpha is not None and sub_n >= 3:
            n_f = max(len(sub_cache), 1)
            mean_p_amr = sum(
                float(e["tr_blocks"][0].shape[1] + e["tr_blocks"][1].shape[1]) for e in sub_cache
            ) / float(n_f)
            mean_p_kmer = sum(float(e["tr_blocks"][2].shape[1]) for e in sub_cache) / float(n_f)
            if mean_p_kmer > 0.0:
                ratio_mult = float(max(mean_p_kmer / max(mean_p_amr, 1.0), 1.0) ** float(ratio_floor_alpha))

        def _project_ratio_floor(lams: tuple[float, ...]) -> tuple[float, ...]:
            if ratio_mult is None or len(lams) < 3:
                return lams
            l0, l1, l2 = float(lams[0]), float(lams[1]), float(lams[2])
            floor_l2 = min(ratio_mult * l1, 1e7)
            if l2 + 1e-12 < floor_l2:
                above = [g for g in lam_grid if g + 1e-12 >= floor_l2]
                l2 = float(min(above)) if above else float(floor_l2)
            return (l0, l1, l2) + tuple(float(x) for x in lams[3:])

        def _predict_oof(lams: tuple[float, ...]) -> tuple[np.ndarray, bool]:
            pooled_preds = np.full(tr_idx.shape[0], float(np.mean(y[tr_idx])), dtype=np.float64)
            all_conv = True
            for entry in sub_cache:
                if entry["single_class"]:
                    pooled_preds[entry["va_local"]] = entry["prev_rate"]
                    continue
                fit_j = fit_block_l2_logistic(
                    entry["tr_blocks"],
                    entry["y_in_tr"],
                    lams,
                    tol=tol,
                    max_iter=max_iter,
                    block_grams=entry["block_grams"],
                    X_concat=entry["X_tr_cat"],
                )
                if not fit_j["converged"]:
                    all_conv = False
                if fit_j["null_fit"]:
                    preds = np.full(entry["va_local"].shape[0], entry["prev_rate"], dtype=np.float64)
                else:
                    preds = predict_l2_logistic(entry["X_va_cat"], fit_j["coef"], fit_j["intercept"])
                pooled_preds[entry["va_local"]] = preds
            return pooled_preds, all_conv

        def _score_candidate(lams: tuple[float, ...]) -> tuple[tuple[float, float, tuple[float, ...]], bool]:
            lams = _project_ratio_floor(lams)
            if lams in eval_memo:
                return eval_memo[lams]
            pooled_preds, all_conv = _predict_oof(lams)
            loss = round(inner_balanced_log_loss(pooled_preds, y[tr_idx]), 12)
            reg_sum = round(sum(math.log(x) for x in lams), 12)
            key = (loss, -reg_sum, tuple(-round(x, 12) for x in lams))
            res = (key, all_conv)
            eval_memo[lams] = res
            return res

        mode = ("grid" if sub_n <= 2 else "coordinate") if search == "auto" else search
        anchor2_scales = compute_anchor2_block_scales(sub_cache, sub_n, scaling=anchor2_scaling)

        if mode == "grid":
            # Cartesian product over lambda_grid^sub_n.
            candidates: list[tuple[float, ...]] = [()]
            for _ in range(sub_n):
                candidates = [prefix + (lam,) for prefix in candidates for lam in lam_grid]
            for cand in candidates:
                _score_candidate(cand)
        else:
            lam_hi = max(lam_grid)
            # Optional caller-seeded anchors (e.g. exact base-subset optimum + Block 2 slice).
            for anc in extra_anchors:
                _score_candidate(anc)

            # Anchor 1: isotropic diagonal (contains flat hybrid exactly).
            for lam in lam_grid:
                _score_candidate((lam,) * sub_n)

            # Anchor 2: fold-isolated per-block Gram-trace (or legacy column-width) scaled diagonal.
            for lam in lam_grid:
                scaled = tuple(_nearest_grid_value(lam * s, lam_grid) for s in anchor2_scales)
                _score_candidate(scaled)

            # Anchor 3: single-block-dominant anchors (each block active while others shrunk at lam_hi).
            best_single: list[float] = []
            for b_idx in range(sub_n):
                best_b_key = None
                best_b_lam = lam_hi
                best_b_conv = False
                for lam in lam_grid:
                    cand_list = [lam_hi] * sub_n
                    cand_list[b_idx] = lam
                    cand_t = tuple(cand_list)
                    key, conv = _score_candidate(cand_t)
                    if conv and (not best_b_conv or best_b_key is None or key < best_b_key):
                        best_b_key = key
                        best_b_lam = lam
                        best_b_conv = True
                    elif not best_b_conv and (best_b_key is None or key < best_b_key):
                        best_b_key = key
                        best_b_lam = lam
                best_single.append(best_b_lam)

            # Anchor 4: combined standalone-optimal anchor.
            _score_candidate(tuple(best_single))

            # Pick best converged anchor (or best overall if none converged) to initialize cyclic sweeps.
            conv_items = [(k, lams) for lams, (k, c) in eval_memo.items() if c]
            if conv_items:
                cur_key, cur_lams = min(conv_items, key=lambda item: item[0])
                cur_conv = True
            else:
                cur_key, cur_lams = min(((k, lams) for lams, (k, _) in eval_memo.items()), key=lambda item: item[0])
                cur_conv = False

            cur_list = list(cur_lams)
            for _ in range(max_sweeps):
                changed = False
                for b_idx in range(sub_n):
                    best_g_key = cur_key
                    best_g_lam = cur_list[b_idx]
                    best_g_conv = cur_conv
                    for lam in lam_grid:
                        trial_list = list(cur_list)
                        trial_list[b_idx] = lam
                        trial_t = _project_ratio_floor(tuple(trial_list))
                        t_key, t_conv = _score_candidate(trial_t)
                        eff_lam = trial_t[b_idx]
                        if t_conv and (not best_g_conv or t_key < best_g_key):
                            best_g_key = t_key
                            best_g_lam = eff_lam
                            best_g_conv = True
                        elif not best_g_conv and not t_conv and t_key < best_g_key:
                            best_g_key = t_key
                            best_g_lam = eff_lam
                    if best_g_lam != cur_list[b_idx] or (best_g_conv and not cur_conv):
                        cur_list[b_idx] = best_g_lam
                        cur_key = best_g_key
                        cur_conv = best_g_conv
                        changed = True
                if not changed:
                    break

        conv_all = [(k, lams) for lams, (k, c) in eval_memo.items() if c]
        n_failed_pts = int(sum(1 for _, c in eval_memo.values() if not c))
        all_failed_flag = int(len(conv_all) == 0)
        if conv_all:
            _, best_lams = min(conv_all, key=lambda item: item[0])
        else:
            _, best_lams = min(((k, lams) for lams, (k, _) in eval_memo.items()), key=lambda item: item[0])
        best_oof, _ = _predict_oof(best_lams)
        return best_lams, best_oof, int(len(eval_memo)), n_failed_pts, all_failed_flag, anchor2_scales

    use_guard = (guarded_from_index is not None) and (guarded_from_index < n_blocks)
    if use_guard:
        assert guarded_from_index is not None
        base_n = int(guarded_from_index)
        base_lams, base_oof, base_evals, base_failed_pts, base_all_failed, base_scales = _optimize_block_subset(
            base_n
        )
        lam_hi = max(lam_grid)
        tail_len = n_blocks - base_n
        seeded_anchors: list[tuple[float, ...]] = [base_lams + (lam_hi,) * tail_len]
        for lam in lam_grid:
            seeded_anchors.append(base_lams + (lam,) * tail_len)
        if tail_len > 1:
            for off in range(tail_len):
                for lam in lam_grid:
                    tail = [lam_hi] * tail_len
                    tail[off] = lam
                    seeded_anchors.append(base_lams + tuple(tail))
        picked_ratio_alpha: float | None = None
        if block2_ratio_floor_alphas is not None and len(block2_ratio_floor_alphas) > 0:
            alphas_sorted = sorted((float(a) for a in block2_ratio_floor_alphas), reverse=True)
            best_alpha_res = None
            aug_evals = 0
            aug_failed_pts = 0
            for alpha in alphas_sorted:
                res_a = _optimize_block_subset(
                    n_blocks, extra_anchors=seeded_anchors, ratio_floor_alpha=alpha
                )
                aug_evals += res_a[2]
                aug_failed_pts += res_a[3]
                loss_a = round(inner_balanced_log_loss(res_a[1], y[tr_idx]), 12)
                if best_alpha_res is None or loss_a + 1e-12 < best_alpha_res[0]:
                    best_alpha_res = (loss_a, alpha, res_a)
            assert best_alpha_res is not None
            _, picked_ratio_alpha, best_r = best_alpha_res
            aug_lams, aug_oof, _, _, aug_all_failed, aug_scales = best_r
        else:
            aug_lams, aug_oof, aug_evals, aug_failed_pts, aug_all_failed, aug_scales = _optimize_block_subset(
                n_blocks, extra_anchors=seeded_anchors
            )
        guard_info = inner_cv_balanced_accuracy_1se_guard(
            base_oof,
            aug_oof,
            y[tr_idx],
            inner[tr_idx],
            se_mult=guard_se_mult,
            min_oof_dll=guard_min_oof_dll,
            require_ll_mean_pos=guard_require_ll_mean_pos,
        )
        guard_info["ratio_floor_alpha"] = picked_ratio_alpha
        evaluated_candidates = base_evals + aug_evals
        inner_failed_points = base_failed_pts + aug_failed_pts
        if guard_info["admitted"]:
            active_indices = tuple(range(n_blocks))
            picked_lambdas = aug_lams
            inner_all_failed = aug_all_failed
            active_anchor2_scales = aug_scales
        else:
            active_indices = tuple(range(base_n))
            picked_lambdas = base_lams
            inner_all_failed = base_all_failed
            active_anchor2_scales = base_scales
    else:
        picked_lambdas, _, evaluated_candidates, inner_failed_points, inner_all_failed, active_anchor2_scales = (
            _optimize_block_subset(n_blocks)
        )
        active_indices = tuple(range(n_blocks))
        guard_info = {
            "guard_applied": False,
            "admitted": True,
            "se_mult": float(guard_se_mult),
            "base_inner_ba": None,
            "aug_inner_ba": None,
            "pooled_delta_ba": None,
            "mean_fold_delta_ba": None,
            "se_fold_delta_ba": None,
            "valid_inner_folds": int(len(inner_cache)),
        }

    # Outer-fold refit strictly on outer training rows using ONLY active (admitted) blocks.
    active_arms = [block_arms[idx] for idx in active_indices]
    outer_tr_blocks: list[np.ndarray] = []
    outer_te_blocks: list[np.ndarray] = []
    fitted_encoders: dict[str, Any] = {}
    for arm in active_arms:
        X_tr_b, X_te_b, enc_b = arm.fit_transform_pair(tr_idx, te_idx, y[tr_idx])
        outer_tr_blocks.append(X_tr_b)
        outer_te_blocks.append(X_te_b)
        fitted_encoders[arm.name] = enc_b

    nonempty_outer_te = [b for b in outer_te_blocks if b.shape[1] > 0]
    X_te_cat = (
        np.ascontiguousarray(np.concatenate(nonempty_outer_te, axis=1), dtype=np.float64)
        if nonempty_outer_te
        else np.zeros((te_idx.shape[0], 0), dtype=np.float64)
    )
    refit = fit_block_l2_logistic(outer_tr_blocks, y[tr_idx], picked_lambdas, tol=tol, max_iter=max_iter)
    if refit["null_fit"]:
        te_scores = np.full(te_idx.shape[0], float(np.sum(y[tr_idx])) / float(tr_idx.shape[0]), dtype=np.float64)
        constant = 1
    else:
        te_scores = predict_l2_logistic(X_te_cat, refit["coef"], refit["intercept"])
        constant = 0

    fold_row = {
        "fold": int(fo["fold"]),
        "train": int(tr_idx.shape[0]),
        "train_resistant": int(np.sum(y[tr_idx])),
        "test": int(te_idx.shape[0]),
        "test_resistant": int(np.sum(y[te_idx])),
        "n_features": int(sum(b.shape[1] for b in outer_tr_blocks)),
        "picked_lambdas": [float(x) for x in picked_lambdas],
        "block_widths": [int(b.shape[1]) for b in outer_tr_blocks],
        "active_block_names": [arm.name for arm in active_arms],
        "guard_applied": int(guard_info["guard_applied"]),
        "guard_admitted": int(guard_info["admitted"]),
        "evaluated_candidates": int(evaluated_candidates),
        "converged": int(refit["converged"]),
        "null_fit": int(refit["null_fit"]),
        "constant": constant,
        "inner_failed_grid_points": inner_failed_points,
        "inner_all_grid_failed": inner_all_failed,
        "calls": fold_calls(te_scores, y[te_idx]),
    }
    fit_state = {
        "fold": int(fo["fold"]),
        "picked_lambdas": tuple(picked_lambdas),
        "active_block_indices": active_indices,
        "active_block_names": tuple(arm.name for arm in active_arms),
        "block_widths": tuple(int(b.shape[1]) for b in outer_tr_blocks),
        "anchor2_scaling": anchor2_scaling,
        "anchor2_block_scales": active_anchor2_scales,
        "guard": guard_info,
        "encoders": fitted_encoders,
        "coef": refit["coef"].copy(),
        "intercept": float(refit["intercept"]),
        "converged": bool(refit["converged"]),
        "null_fit": bool(refit["null_fit"]),
    }
    return fold_row, te_scores, fit_state


def _pick_lambda_from_oof(
    pooled_preds: np.ndarray,
    y_sub: np.ndarray,
    lambda_grid: Sequence[float],
    failed_flags: Sequence[bool],
) -> tuple[float, int, int]:
    """Select lambda minimizing pooled balanced log loss (ties to larger lambda)."""
    best_choice: tuple[tuple[float, float], int] | None = None
    for li, lam in enumerate(lambda_grid):
        if failed_flags[li]:
            continue
        loss = round(inner_balanced_log_loss(pooled_preds[li], y_sub), 12)
        key = (loss, -round(float(lam), 12))
        if best_choice is None or key < best_choice[0]:
            best_choice = (key, li)
    n_failed = int(sum(1 for f in failed_flags if f))
    all_failed = int(best_choice is None)
    if best_choice is None:
        for li, lam in enumerate(lambda_grid):
            loss = round(inner_balanced_log_loss(pooled_preds[li], y_sub), 12)
            key = (loss, -round(float(lam), 12))
            if best_choice is None or key < best_choice[0]:
                best_choice = (key, li)
    assert best_choice is not None
    return float(lambda_grid[best_choice[1]]), n_failed, all_failed


def _strict_nested_arm_oof_and_outer(
    arm: ArmSpec,
    y: np.ndarray,
    fo: dict[str, Any],
    inner_k: int,
    lambda_grid: Sequence[float],
    tol: float,
    max_iter: int,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any], dict[str, Any]]:
    """Compute strict nested OOF probabilities on outer-train and outer-test scores for one arm.

    When `inner_k >= 3`, for every held-out inner fold `j`, lambda_{j} is chosen
    strictly via `(inner_k - 1)`-fold inner-inner CV on `inner != j`, eliminating
    even inner-fold lambda-selection optimism from the OOF meta-features.
    """
    train_mask = fo["train"]
    test_mask = fo["test"]
    inner = fo["inner"]
    tr_idx = np.flatnonzero(train_mask)
    te_idx = np.flatnonzero(test_mask)
    local_pos = {int(g_i): l_i for l_i, g_i in enumerate(tr_idx)}
    n_lam = len(lambda_grid)

    # First run standard inner_k-fold CV on outer-train (for outer refit lambda + fallback OOF).
    pooled_inner = np.full((n_lam, tr_idx.shape[0]), np.nan, dtype=np.float64)
    inner_failed = [False] * n_lam
    per_fold_preds: list[tuple[np.ndarray, np.ndarray]] = []
    for j in range(inner_k):
        in_tr = np.flatnonzero(train_mask & (inner != j))
        in_va = np.flatnonzero(train_mask & (inner == j))
        X_in_tr, X_in_va, _ = arm.fit_transform_pair(in_tr, in_va, y[in_tr])
        gram = (X_in_tr @ X_in_tr.T) if X_in_tr.shape[1] > X_in_tr.shape[0] else None
        va_local = np.array([local_pos[int(g_i)] for g_i in in_va], dtype=np.int64)
        prev_rate = float(np.sum(y[in_tr])) / float(in_tr.shape[0])
        fold_lam_preds = np.empty((n_lam, in_va.shape[0]), dtype=np.float64)
        for li, lam in enumerate(lambda_grid):
            fit_j = fit_l2_logistic(X_in_tr, y[in_tr], lam, tol=tol, max_iter=max_iter, gram=gram)
            if not fit_j["converged"]:
                inner_failed[li] = True
            if fit_j["null_fit"]:
                preds = np.full(in_va.shape[0], prev_rate, dtype=np.float64)
            else:
                preds = predict_l2_logistic(X_in_va, fit_j["coef"], fit_j["intercept"])
            pooled_inner[li, va_local] = preds
            fold_lam_preds[li] = preds
        per_fold_preds.append((va_local, fold_lam_preds))

    picked_outer_lam, inner_failed_pts, inner_all_failed = _pick_lambda_from_oof(
        pooled_inner, y[tr_idx], lambda_grid, inner_failed
    )

    # Strict nested inner-inner CV for honest OOF meta-features when inner_k >= 3.
    oof_preds = np.full(tr_idx.shape[0], np.nan, dtype=np.float64)
    nested_lambdas: list[float] = []
    if inner_k >= 3:
        # When inner_k == 3, inner-inner train sets are single inner folds a in {0, 1, 2};
        # cache single-fold fits once and evaluate on each other fold b != a.
        pair_preds: dict[tuple[int, int], tuple[np.ndarray, list[bool]]] = {}
        if inner_k == 3:
            for a in range(inner_k):
                a_idx = np.flatnonzero(train_mask & (inner == a))
                other_idx = np.flatnonzero(train_mask & (inner != a))
                X_a, X_other, _ = arm.fit_transform_pair(a_idx, other_idx, y[a_idx])
                gram_a = (X_a @ X_a.T) if X_a.shape[1] > X_a.shape[0] else None
                prev_a = float(np.sum(y[a_idx])) / float(a_idx.shape[0])
                other_inner = inner[other_idx]
                preds_other = np.empty((n_lam, other_idx.shape[0]), dtype=np.float64)
                failed_a = [False] * n_lam
                for li, lam in enumerate(lambda_grid):
                    fit_a = fit_l2_logistic(X_a, y[a_idx], lam, tol=tol, max_iter=max_iter, gram=gram_a)
                    if not fit_a["converged"]:
                        failed_a[li] = True
                    if fit_a["null_fit"]:
                        preds_other[li] = np.full(other_idx.shape[0], prev_a, dtype=np.float64)
                    else:
                        preds_other[li] = predict_l2_logistic(X_other, fit_a["coef"], fit_a["intercept"])
                for b in range(inner_k):
                    if b != a:
                        mask_b = other_inner == b
                        pair_preds[(a, b)] = (preds_other[:, mask_b], list(failed_a))

        for j in range(inner_k):
            other_folds = [k for k in range(inner_k) if k != j]
            sub_idx = np.flatnonzero(train_mask & (inner != j))
            sub_local = {int(g_i): l_i for l_i, g_i in enumerate(sub_idx)}
            ii_pooled = np.full((n_lam, sub_idx.shape[0]), np.nan, dtype=np.float64)
            ii_failed = [False] * n_lam
            if inner_k == 3:
                f_a, f_b = other_folds[0], other_folds[1]
                for src, dst in ((f_a, f_b), (f_b, f_a)):
                    dst_idx = np.flatnonzero(train_mask & (inner == dst))
                    dst_loc = np.array([sub_local[int(g_i)] for g_i in dst_idx], dtype=np.int64)
                    p_sd, fail_sd = pair_preds[(src, dst)]
                    ii_pooled[:, dst_loc] = p_sd
                    for li in range(n_lam):
                        if fail_sd[li]:
                            ii_failed[li] = True
            else:
                for k in other_folds:
                    ii_tr = np.flatnonzero(train_mask & (inner != j) & (inner != k))
                    ii_va = np.flatnonzero(train_mask & (inner == k))
                    X_ii_tr, X_ii_va, _ = arm.fit_transform_pair(ii_tr, ii_va, y[ii_tr])
                    gram_ii = (X_ii_tr @ X_ii_tr.T) if X_ii_tr.shape[1] > X_ii_tr.shape[0] else None
                    prev_ii = float(np.sum(y[ii_tr])) / float(ii_tr.shape[0])
                    va_loc_ii = np.array([sub_local[int(g_i)] for g_i in ii_va], dtype=np.int64)
                    for li, lam in enumerate(lambda_grid):
                        fit_ii = fit_l2_logistic(X_ii_tr, y[ii_tr], lam, tol=tol, max_iter=max_iter, gram=gram_ii)
                        if not fit_ii["converged"]:
                            ii_failed[li] = True
                        if fit_ii["null_fit"]:
                            p_ii = np.full(ii_va.shape[0], prev_ii, dtype=np.float64)
                        else:
                            p_ii = predict_l2_logistic(X_ii_va, fit_ii["coef"], fit_ii["intercept"])
                        ii_pooled[li, va_loc_ii] = p_ii

            lam_j, _, _ = _pick_lambda_from_oof(ii_pooled, y[sub_idx], lambda_grid, ii_failed)
            nested_lambdas.append(lam_j)
            li_j = list(lambda_grid).index(lam_j)
            va_local, fold_lam_preds = per_fold_preds[j]
            oof_preds[va_local] = fold_lam_preds[li_j]
    else:
        li_outer = list(lambda_grid).index(picked_outer_lam)
        oof_preds[:] = pooled_inner[li_outer]
        nested_lambdas = [picked_outer_lam] * inner_k

    # Outer-train refit and outer-test prediction (bit-for-bit identical to _evaluate_arm_fold).
    X_tr, X_te, fitted_encoder = arm.fit_transform_pair(tr_idx, te_idx, y[tr_idx])
    refit = fit_l2_logistic(X_tr, y[tr_idx], picked_outer_lam, tol=tol, max_iter=max_iter)
    if refit["null_fit"]:
        te_scores = np.full(te_idx.shape[0], float(np.sum(y[tr_idx])) / float(tr_idx.shape[0]), dtype=np.float64)
        constant = 1
    else:
        te_scores = predict_l2_logistic(X_te, refit["coef"], refit["intercept"])
        constant = 0

    base_row = {
        "fold": int(fo["fold"]),
        "n_features": int(X_tr.shape[1]),
        "picked_lambda": picked_outer_lam,
        "nested_inner_lambdas": nested_lambdas,
        "converged": int(refit["converged"]),
        "null_fit": int(refit["null_fit"]),
        "constant": constant,
        "inner_failed_grid_points": inner_failed_pts,
        "inner_all_grid_failed": inner_all_failed,
        "calls": fold_calls(te_scores, y[te_idx]),
    }
    base_state = {
        "picked_lambda": picked_outer_lam,
        "nested_inner_lambdas": tuple(nested_lambdas),
        "encoder": fitted_encoder,
        "coef": refit["coef"].copy(),
        "intercept": float(refit["intercept"]),
        "converged": bool(refit["converged"]),
        "null_fit": bool(refit["null_fit"]),
    }
    return oof_preds, te_scores, base_row, base_state


def evaluate_simplex_stack_fold(
    base_arms: Sequence[ArmSpec],
    y: np.ndarray,
    fo: dict[str, Any],
    inner_k: int,
    lambda_grid: Sequence[float] = DEFAULT_LAMBDA_GRID,
    tol: float = DEFAULT_TOL,
    max_iter: int = DEFAULT_MAX_ITER,
    *,
    space: str = "logit",
    clip: float = LOSS_CLIP,
    precomputed_base: dict[str, tuple[np.ndarray, np.ndarray, dict[str, Any], dict[str, Any]]] | None = None,
) -> tuple[dict[str, Any], np.ndarray, dict[str, Any]]:
    """Run strict nested OOF convex simplex stacking across `base_arms` inside outer fold `fo`."""
    n_arms = len(base_arms)
    _need(n_arms >= 2, "evaluate_simplex_stack_fold requires at least two base arms")
    tr_idx = np.flatnonzero(fo["train"])
    te_idx = np.flatnonzero(fo["test"])

    P_oof = np.empty((tr_idx.shape[0], n_arms), dtype=np.float64)
    P_test = np.empty((te_idx.shape[0], n_arms), dtype=np.float64)
    base_rows: dict[str, dict[str, Any]] = {}
    base_states: dict[str, dict[str, Any]] = {}

    for m_idx, arm in enumerate(base_arms):
        if precomputed_base is not None and arm.name in precomputed_base:
            oof_m, te_m, row_m, state_m = precomputed_base[arm.name]
        else:
            oof_m, te_m, row_m, state_m = _strict_nested_arm_oof_and_outer(
                arm, y, fo, inner_k, lambda_grid, tol, max_iter
            )
        P_oof[:, m_idx] = oof_m
        P_test[:, m_idx] = te_m
        base_rows[arm.name] = row_m
        base_states[arm.name] = state_m

    stack_fit = fit_simplex_weights(P_oof, y[tr_idx], space=space, clip=clip)
    te_scores = predict_simplex_stack(P_test, stack_fit["weights"], space=space, clip=clip)

    fold_row = {
        "fold": int(fo["fold"]),
        "train": int(tr_idx.shape[0]),
        "train_resistant": int(np.sum(y[tr_idx])),
        "test": int(te_idx.shape[0]),
        "test_resistant": int(np.sum(y[te_idx])),
        "n_base_arms": int(n_arms),
        "space": space,
        "simplex_weights": [round(float(w), 12) for w in stack_fit["weights"]],
        "oof_objective": float(stack_fit["objective"]),
        "duality_gap": float(stack_fit["duality_gap"]),
        "converged": int(stack_fit["converged"]),
        "calls": fold_calls(te_scores, y[te_idx]),
    }
    fit_state = {
        "fold": int(fo["fold"]),
        "space": space,
        "weights": stack_fit["weights"].copy(),
        "oof_objective": float(stack_fit["objective"]),
        "duality_gap": float(stack_fit["duality_gap"]),
        "converged": bool(stack_fit["converged"]),
        "base_states": base_states,
        "base_rows": base_rows,
        "P_oof": P_oof.copy(),
    }
    return fold_row, te_scores, fit_state


def _iter_arms_recursive(arms: Sequence[ArmSpec]):
    for arm in arms:
        yield arm
        if arm.component_arms:
            yield from _iter_arms_recursive(arm.component_arms)


def compare_representations(
    export: ExportDataset,
    scheme: str,
    seed: int,
    arms: Sequence[ArmSpec],
    *,
    fold_file: str | Path | None = None,
    baseline_arm: str | None = None,
    lambda_grid: Sequence[float] = DEFAULT_LAMBDA_GRID,
    tol: float = DEFAULT_TOL,
    max_iter: int = DEFAULT_MAX_ITER,
) -> tuple[dict[str, Any], dict[str, list[dict[str, Any]]]]:
    """Run fixed-learner comparison across `arms` on identical folds and support.

    Returns `(report, fit_states)`. `report` is the zero-ID `grm-rep-compare-v1`
    JSON-ready dict; `fit_states` holds in-memory fitted objects per arm/fold
    for unit and leakage verification and is never written to the report.
    """
    _need(len(arms) > 0, "at least one representation arm is required")
    arm_names = [a.name for a in arms]
    _need(len(set(arm_names)) == len(arm_names), "duplicate arm names")
    _need(
        all(_is_strict_num(x) and x > 0.0 and math.isfinite(x) for x in lambda_grid),
        "lambda_grid must contain finite values > 0",
    )
    lam_grid = tuple(float(x) for x in lambda_grid)
    _need(len(lam_grid) > 0, "lambda_grid must be non-empty")
    _need(_is_strict_num(tol) and tol > 0.0 and math.isfinite(tol), "tol must be finite and > 0")
    _need(_is_strict_int(max_iter) and max_iter >= 1, "max_iter must be an integer >= 1")

    # Enforce audit-string genome-ID shape check before any fit runs.
    for arm in arms:
        for audit in arm.exposure_audits:
            for text in _iter_report_strings(audit):
                _need(
                    GENOME_ID_SHAPE_RE.search(text) is None,
                    f"arm {arm.name!r} exposure audit contains a genome-id shape token; dotted versions are refused",
                )

    # Enforce sample-order and isolate-list length alignment before any fit runs.
    export_samples = tuple(export.samples)
    export_n = len(export_samples)
    for leaf in _iter_arms_recursive(arms):
        if leaf.kind == "foundation":
            _need(
                leaf.sample_order is not None,
                "foundation arm missing sample_order",
            )
            _need(
                tuple(leaf.sample_order) == export_samples,
                "foundation arm sample order does not match export.samples",
            )
        elif leaf.sample_order is not None:
            _need(
                tuple(leaf.sample_order) == export_samples,
                "arm sample order does not match export.samples",
            )
        if leaf.kind == "protein_variants":
            _need(
                leaf.expected_n_samples is not None,
                "protein_variants arm missing expected_n_samples",
            )
            _need(
                leaf.expected_n_samples == export_n,
                f"protein_variants arm isolate list length ({leaf.expected_n_samples}) "
                f"does not match export.samples ({export_n})",
            )
        elif leaf.kind == "gene_burden":
            _need(
                leaf.expected_n_samples is not None,
                "gene_burden arm missing expected_n_samples",
            )
            _need(
                leaf.expected_n_samples == export_n,
                f"gene_burden arm isolate list length ({leaf.expected_n_samples}) "
                f"does not match export.samples ({export_n})",
            )
        elif leaf.expected_n_samples is not None:
            _need(
                leaf.expected_n_samples == export_n,
                f"arm isolate list length ({leaf.expected_n_samples}) "
                f"does not match export.samples ({export_n})",
            )

    plan_info, folds, floor, ff_sha = load_folds(export, scheme, seed, fold_file=fold_file)

    if baseline_arm is None:
        base_name = "kmer31" if "kmer31" in arm_names else arm_names[0]
    else:
        _need(baseline_arm in arm_names, f"baseline_arm {baseline_arm!r} not in arms {arm_names}")
        base_name = baseline_arm

    tested_mask = np.zeros(export.n, dtype=bool)
    for fo in folds:
        tested_mask |= fo["test"]

    arm_reports: list[dict[str, Any]] = []
    arm_fit_states: dict[str, list[dict[str, Any]]] = {}
    arm_pooled: dict[str, dict[str, Any]] = {}

    with FT.active_export_sample_order(export.samples):
        for arm in arms:
            fold_rows: list[dict[str, Any]] = []
            fold_states: list[dict[str, Any]] = []
            for fo in folds:
                row, _, st = _evaluate_arm_fold(
                    arm, export.y, fo, plan_info["inner_k"], lam_grid, tol, max_iter
                )
                fold_rows.append(row)
                fold_states.append(st)
            pooled = pooled_metrics(fold_rows)
            arm_pooled[arm.name] = pooled
            arm_fit_states[arm.name] = fold_states
            arm_reports.append({
                "arm": arm.name,
                "kind": arm.kind,
                "claim_ceiling": arm.claim_ceiling,
                "exposure_audits": [EA.summarize_audit_for_report(a) for a in arm.exposure_audits],
                "pooled_metrics": pooled,
                "constant_folds": sum(r["constant"] for r in fold_rows),
                "null_fit_folds": sum(r["null_fit"] for r in fold_rows),
                "unconverged_folds": sum(1 - r["converged"] for r in fold_rows),
                "inner_all_grid_failed_folds": int(sum(r["inner_all_grid_failed"] for r in fold_rows)),
                "folds": fold_rows,
            })

    base_metrics = arm_pooled[base_name]
    pairwise: list[dict[str, Any]] = []
    for arm in arms:
        if arm.name == base_name:
            continue
        m = arm_pooled[arm.name]
        _need(m["n"] == base_metrics["n"], f"arm {arm.name} tested support differs from baseline {base_name}")
        pairwise.append({
            "arm": arm.name,
            "baseline_arm": base_name,
            "common_tested_n": m["n"],
            "delta_balanced_accuracy": round(m["balanced_accuracy"] - base_metrics["balanced_accuracy"], 12),
            "delta_recall": round(m["recall"] - base_metrics["recall"], 12),
            "delta_specificity": round(m["specificity"] - base_metrics["specificity"], 12),
            "delta_vme": round(m["vme"] - base_metrics["vme"], 12),
            "delta_me": round(m["me"] - base_metrics["me"], 12),
            "delta_log_loss": round(m["log_loss"] - base_metrics["log_loss"], 12),
        })

    report = {
        "format": FORMAT,
        "evaluation_revision": REVISION,
        "dataset": export.meta["id"],
        "scheme": scheme,
        "seed": int(seed),
        "input_fingerprint": export.meta["input_fingerprint"],
        "plan_sha256": plan_info["sha256"],
        "matrix_sha256": export.meta["matrix_sha256"],
        "fold_file_sha256": ff_sha,
        "samples": export.n,
        "resistant": int(np.sum(export.y)),
        "tested": int(np.sum(tested_mask)),
        "tested_resistant": int(np.sum(tested_mask & export.y)),
        "min_support": floor,
        "baseline_arm": base_name,
        "learner_control": {
            "learner": "l2_logistic_newton",
            "class_weight": "balanced_on_training_fold",
            "lambda_grid": list(lam_grid),
            "inner_folds": plan_info["inner_k"],
            "cutoff": CUTOFF,
            "loss_clip": LOSS_CLIP,
            "tol": tol,
            "max_iter": max_iter,
            "tie_rule": "larger_lambda",
        },
        "scope_note": "Retrospective comparison inside one database; not external or clinical validation.",
        "arms": arm_reports,
        "pairwise_vs_baseline": pairwise,
    }
    validate_report(report, forbidden_ids=export.samples)
    return report, arm_fit_states


def _iter_report_strings(obj: Any):
    """Yield every string key and string value in a JSON object; leave numbers unread."""
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(k, str):
                yield k
            yield from _iter_report_strings(v)
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            yield from _iter_report_strings(item)


def validate_report(report: dict[str, Any], forbidden_ids: Sequence[str] | None = None) -> None:
    """Enforce exact `grm-rep-compare-v1` schema keys and zero-ID string hygiene."""
    _need(isinstance(report, dict), "report must be a JSON object")
    _need(
        set(report.keys()) == REPORT_KEYS,
        f"report keys mismatch (missing {len(REPORT_KEYS - set(report))}, extra {len(set(report) - REPORT_KEYS)})",
    )
    _need(report["format"] == FORMAT, f"unexpected format (expected {FORMAT!r})")
    _need(
        _is_strict_int(report["evaluation_revision"]) and report["evaluation_revision"] == REVISION,
        f"unexpected revision (expected {REVISION})",
    )
    _need(isinstance(report["arms"], list), "report 'arms' must be a list")
    for arm in report["arms"]:
        _need(isinstance(arm, dict), "report arm entry must be a JSON object")
        _need(set(arm.keys()) == ARM_KEYS, "arm keys mismatch")
        _need(isinstance(arm["pooled_metrics"], dict), "pooled_metrics must be a JSON object")
        _need(set(arm["pooled_metrics"].keys()) == POOLED_KEYS, "pooled_metrics keys mismatch")
        _need(isinstance(arm["folds"], list), "arm 'folds' must be a list")
        for row in arm["folds"]:
            _need(isinstance(row, dict), "arm fold entry must be a JSON object")
            _need(set(row.keys()) == FOLD_KEYS, "fold keys mismatch")
            _need(isinstance(row["calls"], dict), "fold 'calls' must be a JSON object")
            _need(set(row["calls"].keys()) == CALL_KEYS, "fold calls keys mismatch")
            for k, v in row.items():
                if k != "calls":
                    _need(isinstance(v, (int, float)) and not isinstance(v, bool),
                          f"fold field {k!r} must be numeric")
    _need(isinstance(report["pairwise_vs_baseline"], list), "report 'pairwise_vs_baseline' must be a list")
    for pw in report["pairwise_vs_baseline"]:
        _need(isinstance(pw, dict), "pairwise entry must be a JSON object")
        _need(set(pw.keys()) == PAIRWISE_KEYS, "pairwise keys mismatch")

    fids = tuple(fid for fid in (forbidden_ids or ()) if isinstance(fid, str) and fid)
    export_id_hits = 0
    shape_hits = 0
    for text in _iter_report_strings(report):
        for fid in fids:
            if fid in text:
                export_id_hits += 1
        shape_hits += len(GENOME_ID_SHAPE_RE.findall(text))
    _need(export_id_hits == 0, f"report leaked {export_id_hits} export id substring(s) in string fields")
    _need(shape_hits == 0, f"report matched {shape_hits} genome-id shape token(s) in string fields")


def dump_report(report: dict[str, Any]) -> str:
    """Deterministic canonical JSON serialization (no timestamps, sorted keys)."""
    return json.dumps(report, sort_keys=True, indent=2, ensure_ascii=True) + "\n"


def write_atomic(path: str | Path, text: str) -> None:
    p = Path(path)
    if not p.name:
        raise OSError("output path has no filename")
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp")
    try:
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, p)
    except OSError:
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
        raise


# ---------------------------------------------------------------- CLI

def _load_variants_manifest(path: str | Path, export: ExportDataset) -> tuple[list[list[dict[str, Any]]], dict[str, Any]]:
    doc, _ = _read_json_object(Path(path), "variants manifest")
    _need(doc.get("dataset") == export.meta["id"], "variants manifest dataset differs from export")
    by_sample = doc.get("isolates")
    _need(isinstance(by_sample, dict), "variants manifest requires 'isolates' mapping")
    _need(set(by_sample.keys()) == set(export.samples),
          "variants manifest sample set does not match export cohort")
    aligned: list[list[dict[str, Any]]] = []
    for idx, s in enumerate(export.samples):
        entries = by_sample[s]
        _need(isinstance(entries, list), f"variants manifest isolate {idx} of {export.n} must be a list")
        for entry in entries:
            FT._parse_variant_entry(entry)
        aligned.append(list(entries))
    if "target_genes" in doc and doc["target_genes"] is not None:
        tg = doc["target_genes"]
        _need(
            isinstance(tg, list) and all(isinstance(g, str) and bool(g.strip()) for g in tg),
            "variants manifest 'target_genes' must be a list of non-empty strings",
        )
    if "regions" in doc and doc["regions"] is not None:
        _need(isinstance(doc["regions"], list), "variants manifest 'regions' must be a list")
    return aligned, doc


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="compare.py", description="Track B fixed-learner representation comparator.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="Compare representation arms on one exported dataset.")
    r.add_argument("--export", required=True, help="grm export directory (dataset.json + matrix.bin)")
    r.add_argument("--scheme", required=True, choices=DRAWN_SCHEMES + (STUDY_SCHEME,))
    r.add_argument("--seed", required=True, type=int)
    r.add_argument("--fold-file", help="grm-fold-file-v1 JSON (required for study-whole)")
    r.add_argument("--variants", help="JSON manifest of per-isolate protein-aligned target variants")
    r.add_argument("--foundation", action="append", default=[],
                   help="Path to grm-rep-foundation-v1 manifest (may be repeated)")
    r.add_argument("--pca-components", type=int, default=None,
                   help="Optional fold-safe PCA dimension for foundation arms")
    r.add_argument("--out", required=True, help="Output path for grm-rep-compare-v1 JSON")
    args = ap.parse_args(argv)

    try:
        with ExportDataset(args.export) as export:
            _, _, floor, _ = load_folds(export, args.scheme, args.seed, fold_file=args.fold_file)
            fold_doc = _read_json_object(Path(args.fold_file), "fold file")[0] if args.fold_file else None
            arms: list[ArmSpec] = [make_kmer31_arm(export, floor=floor)]
            if args.variants:
                aligned_vars, vdoc = _load_variants_manifest(args.variants, export)
                target_genes = vdoc.get("target_genes")
                regions = vdoc.get("regions")
                arms.append(make_protein_variant_arm(aligned_vars, target_genes=target_genes))
                if target_genes:
                    arms.append(make_burden_arm(aligned_vars, target_genes=target_genes, regions=regions))
            for fpath in args.foundation:
                adapter = FT.FoundationScoreAdapter(
                    fpath,
                    export_meta=export.meta,
                    fold_doc=fold_doc,
                    pca_components=args.pca_components,
                )
                arms.append(make_foundation_arm(adapter))
            report, _ = compare_representations(
                export,
                args.scheme,
                args.seed,
                arms,
                fold_file=args.fold_file,
            )
            try:
                write_atomic(args.out, dump_report(report))
            except OSError as exc:
                raise Refuse(f"cannot write output ({type(exc).__name__})") from exc
    except (Refuse, EA.AuditError, FT.FeatureError) as exc:
        msg = " ".join(str(exc).splitlines())
        print(f"compare.py: refused: {msg}", file=sys.stderr)
        return 1

    print(f"compare.py: wrote {len(report['arms'])} arms on {report['dataset']} ({report['scheme']} s{report['seed']})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
