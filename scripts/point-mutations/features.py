"""Fold-leak-free point-mutation and foundation-model feature builders (Track B).

Every encoder fits its vocabulary, summary statistics, scalers, and projections
strictly on training-fold rows and applies them unmodified to validation/test
rows. No outer test row ever enters vocabulary construction, coordinate/pocket
selection, imputation, standardization, or PCA fitting.

Builders provided:
- `ProteinVariantEncoder`: protein-aligned known-target variant presence matrix
  built strictly from training isolates and/or caller-supplied catalogue
  variant pairs, with an explicit `unseen_variant_count` side-feature.
- `BurdenEncoder`: per-gene and per-predefined-region synonymous,
  nonsynonymous, truncating, and indel burden counts from caller-supplied
  region coordinates, with optional training-fold-only standardization.
- `FoundationScoreAdapter`: precomputed per-isolate zero-shot LLRs or
  embeddings from ESM-2, Evo 2, ProkBERT, or Bacformer aligned strictly to
  `grm-dataset-export-v1` or `grm-fold-file-v1` row manifests, gated on a
  valid `grm-rep-exposure-v1` audit record, with training-fold-only
  standardization and deterministic sign-canonical PCA projection.
"""

from __future__ import annotations

import array
import collections
import collections.abc
import contextlib
import contextvars
import copy
import hashlib
import importlib.util
import io
import json
import sys
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np
from numpy.lib import format as np_format


def _load_exposure_audit():
    key = "grm_point_mutations.exposure_audit"
    if key in sys.modules:
        return sys.modules[key]
    path = Path(__file__).resolve().parent / "exposure_audit.py"
    spec = importlib.util.spec_from_file_location(key, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[key] = module
    spec.loader.exec_module(module)
    return module


EA = _load_exposure_audit()
AuditError = EA.AuditError

FOUNDATION_MANIFEST_FORMAT = "grm-rep-foundation-v1"
ALLOWED_FOUNDATION_KINDS = frozenset({"zero_shot_llr", "embedding", "combined"})
ALLOWED_VOCAB_MODES = frozenset({"train_only", "catalogue_only", "train_union_catalogue"})

BURDEN_CONSEQUENCES = ("synonymous", "nonsynonymous", "truncating", "indel")

KIND_TO_BURDEN = {
    "synonymous": "synonymous",
    "missense": "nonsynonymous",
    "nonsynonymous": "nonsynonymous",
    "substitution": "nonsynonymous",
    "nonsense": "truncating",
    "stop_gained": "truncating",
    "frameshift": "truncating",
    "start_lost": "truncating",
    "truncating": "truncating",
    "indel": "indel",
    "inframe_indel": "indel",
    "inframe_insertion": "indel",
    "inframe_deletion": "indel",
}


class FeatureError(ValueError):
    """Raised on invalid representation input, misalignment, or misuse."""


def _need(cond: bool, message: str) -> None:
    if not cond:
        raise FeatureError(message)


def _is_strict_int(v: Any) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")


def _parse_variant_entry(entry: Any) -> tuple[str, str, int | None, int | None, str | None]:
    """Normalize one variant dict into (gene, change, pos_start, pos_end, kind)."""
    _need(isinstance(entry, dict), "variant entry must be a dict")
    gene = entry.get("gene")
    change = entry.get("change")
    _need(isinstance(gene, str) and bool(gene.strip()), "variant entry requires non-empty string 'gene'")
    _need(isinstance(change, str) and bool(change.strip()), "variant entry requires non-empty string 'change'")
    gene = gene.strip()
    change = change.strip()

    pos = entry.get("pos")
    pos_start = entry.get("pos_start", pos)
    pos_end = entry.get("pos_end", pos_start)
    if pos_start is not None:
        _need(_is_strict_int(pos_start) and pos_start >= 1, "variant pos/pos_start must be an integer >= 1")
    if pos_end is not None:
        _need(_is_strict_int(pos_end) and pos_end >= 1, "variant pos_end must be an integer >= 1")
        if pos_start is not None:
            _need(pos_end >= pos_start, "variant pos_end must be >= pos_start")

    kind = entry.get("kind")
    if kind is not None:
        _need(isinstance(kind, str) and bool(kind.strip()), "variant kind must be a non-empty string or None")
        kind = kind.strip().lower()
    return gene, change, pos_start, pos_end, kind


def _fit_standardizer(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute column mean and inverse population std strictly on training rows.

    Columns with zero variance on the training fold get scale = 0.0 so
    `(X - mean) * scale` maps constant columns cleanly to 0.0.
    """
    _need(X.ndim == 2 and X.shape[0] > 0, "cannot fit standardizer on empty matrix")
    _need(bool(np.all(np.isfinite(X))), "features became non-finite during scaling")
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        mean = np.mean(X, axis=0, dtype=np.float64)
        centered = X - mean
        sq = centered * centered
        sd = np.sqrt(np.mean(sq, axis=0, dtype=np.float64))
        scale = np.divide(1.0, sd, out=np.zeros_like(sd), where=sd > 0.0)
    _need(
        bool(np.all(np.isfinite(mean)))
        and bool(np.all(np.isfinite(centered)))
        and bool(np.all(np.isfinite(sd)))
        and bool(np.all(np.isfinite(scale))),
        "features became non-finite during scaling",
    )
    return mean, scale


def _apply_standardizer(X: np.ndarray, mean: np.ndarray, scale: np.ndarray) -> np.ndarray:
    """Apply fitted training-fold standardization and refuse any non-finite overflow."""
    with np.errstate(over="ignore", invalid="ignore"):
        out = (X - mean) * scale
    _need(bool(np.all(np.isfinite(out))), "features became non-finite during scaling")
    return np.where(out == 0.0, 0.0, out)


def _deterministic_pca_components(X_scaled: np.ndarray, n_components: int) -> np.ndarray:
    """Fit deterministic sign-canonical PCA components (k x d) on centered/scaled train rows."""
    _need(_is_strict_int(n_components) and n_components >= 1, "pca_components must be an integer >= 1")
    _need(bool(np.all(np.isfinite(X_scaled))), "features became non-finite during scaling")
    n_samples, n_features = X_scaled.shape
    k = min(n_components, n_samples, n_features)
    if k == 0:
        return np.zeros((0, n_features), dtype=np.float64)
    # Center explicitly on training rows (even when unstandardized) and verify finite values before SVD.
    with np.errstate(over="ignore", invalid="ignore"):
        center = np.mean(X_scaled, axis=0, dtype=np.float64)
        Xc = X_scaled - center
        norm_sq = np.sum(Xc * Xc, dtype=np.float64)
    _need(
        bool(np.all(np.isfinite(center)))
        and bool(np.all(np.isfinite(Xc)))
        and bool(np.isfinite(norm_sq)),
        "features became non-finite during scaling",
    )
    try:
        with np.errstate(over="ignore", invalid="ignore"):
            _, _, vt = np.linalg.svd(Xc, full_matrices=False)
    except np.linalg.LinAlgError as exc:
        raise FeatureError("features became non-finite during scaling") from exc
    _need(bool(np.all(np.isfinite(vt))), "features became non-finite during scaling")
    comps = np.ascontiguousarray(vt[:k, :], dtype=np.float64)
    # Canonical sign per component: largest absolute coordinate is strictly positive,
    # ties broken deterministically by lowest column index (np.argmax behavior).
    for i in range(k):
        row = comps[i]
        idx = int(np.argmax(np.abs(row)))
        if row[idx] < 0.0:
            comps[i] = -row
        # Normalize -0.0 to +0.0 for bit-for-bit determinism.
        comps[i] = np.where(comps[i] == 0.0, 0.0, comps[i])
    return comps


class ProteinVariantEncoder:
    """Protein-aligned known-target variant encoder with explicit unseen-variant side-feature.

    Vocabulary is built strictly inside the training fold (`train_only`), from
    caller-supplied catalogue pairs (`catalogue_only`), or their union
    (`train_union_catalogue`). Test isolates are encoded strictly through the
    fitted vocabulary; any distinct eligible variant outside the fitted
    vocabulary is counted in the explicit `unseen_variant_count` column.
    When wrapped by `compare.py` (`make_protein_variant_arm`), the caller's
    per-isolate list follows `export.samples` order with length
    `len(export.samples)`.
    """

    def __init__(
        self,
        target_genes: Iterable[str] | None = None,
        frozen_catalogue_variants: Iterable[tuple[str, str]] | None = None,
        vocabulary_mode: str = "train_only",
        min_support: int = 1,
        max_support_margin: int = 0,
        include_synonymous: bool = False,
        include_unseen_side_feature: bool = True,
    ) -> None:
        _need(
            vocabulary_mode in ALLOWED_VOCAB_MODES,
            f"invalid vocabulary_mode; allowed: {sorted(ALLOWED_VOCAB_MODES)}",
        )
        _need(_is_strict_int(min_support) and min_support >= 1, "min_support must be an integer >= 1")
        _need(_is_strict_int(max_support_margin) and max_support_margin >= 0, "max_support_margin must be an integer >= 0")
        if target_genes is not None:
            _need(
                not isinstance(target_genes, (str, bytes, dict)),
                "target_genes must be a sequence of gene names",
            )
            try:
                raw_tg = list(target_genes)
            except TypeError as exc:
                raise FeatureError("target_genes must be a sequence of gene names") from exc
            _need(
                all(isinstance(g, str) and bool(g.strip()) for g in raw_tg),
                "target_genes must contain non-empty strings",
            )
            self.target_genes: frozenset[str] | None = frozenset(g.strip() for g in raw_tg)
        else:
            self.target_genes = None

        if frozen_catalogue_variants is not None:
            _need(
                not isinstance(frozen_catalogue_variants, (str, bytes, dict)),
                "frozen_catalogue_variants must be a sequence of (gene, change) pairs",
            )
            try:
                raw_catalogue = list(frozen_catalogue_variants)
            except TypeError as exc:
                raise FeatureError("frozen_catalogue_variants must be a sequence of (gene, change) pairs") from exc
        else:
            raw_catalogue = []
        cat_pairs: set[tuple[str, str]] = set()
        for idx, pair in enumerate(raw_catalogue):
            _need(
                isinstance(pair, (list, tuple)) and len(pair) == 2,
                f"frozen_catalogue_variants entry {idx} of {len(raw_catalogue)} must be a 2-item pair",
            )
            g, c = pair
            g_s = g.strip() if isinstance(g, str) else ""
            c_s = c.strip() if isinstance(c, str) else ""
            _need(
                bool(g_s) and bool(c_s),
                f"frozen_catalogue_variants entry {idx} of {len(raw_catalogue)} has blank gene or change",
            )
            if self.target_genes is not None:
                _need(
                    g_s in self.target_genes,
                    f"frozen_catalogue_variants entry {idx} of {len(raw_catalogue)} is outside target_genes "
                    f"({len(self.target_genes)} target genes configured)",
                )
            cat_pairs.add((g_s, c_s))
        self.frozen_catalogue_variants: tuple[tuple[str, str], ...] = tuple(sorted(cat_pairs))
        self.vocabulary_mode = vocabulary_mode
        self.min_support = min_support
        self.max_support_margin = max_support_margin
        self.include_synonymous = bool(include_synonymous)
        self.include_unseen_side_feature = bool(include_unseen_side_feature)

        self.fitted_: bool = False
        self.vocabulary_: tuple[tuple[str, str], ...] = ()
        self._vocab_index: dict[tuple[str, str], int] = {}
        self.feature_names_: tuple[str, ...] = ()

    def _eligible_variants(self, isolate_variants: Sequence[dict[str, Any]]) -> set[tuple[str, str]]:
        _need(isinstance(isolate_variants, (list, tuple)), "isolate variant list must be a list")
        out: set[tuple[str, str]] = set()
        for entry in isolate_variants:
            gene, change, _, _, kind = _parse_variant_entry(entry)
            if self.target_genes is not None and gene not in self.target_genes:
                continue
            if not self.include_synonymous and kind == "synonymous":
                continue
            out.add((gene, change))
        return out

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "ProteinVariantEncoder":
        n_train = len(train_isolates)
        _need(n_train > 0, "ProteinVariantEncoder.fit requires at least one training isolate")
        vocab_set: set[tuple[str, str]] = set()
        if self.vocabulary_mode in ("catalogue_only", "train_union_catalogue"):
            vocab_set.update(self.frozen_catalogue_variants)
        if self.vocabulary_mode in ("train_only", "train_union_catalogue"):
            counts: dict[tuple[str, str], int] = {}
            for iso in train_isolates:
                for key in self._eligible_variants(iso):
                    counts[key] = counts.get(key, 0) + 1
            hi = n_train - self.max_support_margin
            for key, cnt in counts.items():
                if cnt >= self.min_support and cnt <= hi:
                    vocab_set.add(key)

        self.vocabulary_ = tuple(sorted(vocab_set))
        self._vocab_index = {key: i for i, key in enumerate(self.vocabulary_)}
        names = [f"{gene}:{change}" for gene, change in self.vocabulary_]
        if self.include_unseen_side_feature:
            names.append("unseen_variant_count")
        self.feature_names_ = tuple(names)
        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(self.fitted_, "ProteinVariantEncoder must be fitted before transform")
        n = len(isolates)
        n_vocab = len(self.vocabulary_)
        n_cols = n_vocab + (1 if self.include_unseen_side_feature else 0)
        X = np.zeros((n, n_cols), dtype=np.float64)
        for row_i, iso in enumerate(isolates):
            unseen = 0
            for key in self._eligible_variants(iso):
                col = self._vocab_index.get(key)
                if col is not None:
                    X[row_i, col] = 1.0
                else:
                    unseen += 1
            if self.include_unseen_side_feature:
                X[row_i, n_vocab] = float(unseen)
        return X

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(self.fitted_, "ProteinVariantEncoder must be fitted before fingerprinting")
        payload = {
            "vocabulary": list(self.vocabulary_),
            "feature_names": list(self.feature_names_),
        }
        return hashlib.sha256(_canonical_json_bytes(payload)).hexdigest()


class BurdenEncoder:
    """Gene and predefined-region variant burden summarizer.

    Aggregates per-gene and per-predefined-region counts across canonical
    consequence classes (`synonymous`, `nonsynonymous`, `truncating`, `indel`).
    Target genes and active-site/region coordinates are supplied prior to fitting;
    standardization parameters are fit strictly on training rows.
    When wrapped by `compare.py` (`make_burden_arm`), the caller's per-isolate
    list follows `export.samples` order with length `len(export.samples)`.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
        regions: Sequence[dict[str, Any]] | None = None,
        standardize: bool = True,
    ) -> None:
        _need(
            not isinstance(target_genes, (str, bytes, dict)),
            "BurdenEncoder target_genes must be a sequence of gene names",
        )
        try:
            raw_tg = list(target_genes)
        except TypeError as exc:
            raise FeatureError("BurdenEncoder target_genes must be a sequence of gene names") from exc
        _need(
            bool(raw_tg) and all(isinstance(g, str) and bool(g.strip()) for g in raw_tg),
            "BurdenEncoder requires non-empty target_genes strings",
        )
        genes = sorted({g.strip() for g in raw_tg})
        self.target_genes: tuple[str, ...] = tuple(genes)
        self._gene_set: frozenset[str] = frozenset(genes)

        if regions is not None:
            _need(isinstance(regions, (list, tuple)), "BurdenEncoder regions must be a list or tuple")
            raw_regions = list(regions)
        else:
            raw_regions = []
        parsed_regions: list[tuple[str, str, int, int]] = []
        seen_reg: set[tuple[str, str]] = set()
        for r_idx_in, reg in enumerate(raw_regions):
            _need(isinstance(reg, dict), f"region spec {r_idx_in} of {len(raw_regions)} must be a dict")
            _need(
                set(reg.keys()) == {"gene", "region", "start", "end"},
                f"region spec {r_idx_in} of {len(raw_regions)} must have keys gene, region, start, end "
                f"(got {len(reg)} keys)",
            )
            gene = reg["gene"]
            rname = reg["region"]
            start = reg["start"]
            end = reg["end"]
            _need(
                isinstance(gene, str) and gene.strip() in self._gene_set,
                f"region spec {r_idx_in} of {len(raw_regions)} references a gene outside target_genes "
                f"({len(self._gene_set)} target genes configured)",
            )
            _need(
                isinstance(rname, str) and bool(rname.strip()),
                f"region spec {r_idx_in} of {len(raw_regions)} name must be non-empty string",
            )
            _need(
                _is_strict_int(start) and start >= 1,
                f"region spec {r_idx_in} of {len(raw_regions)} start must be integer >= 1",
            )
            _need(
                _is_strict_int(end) and end >= start,
                f"region spec {r_idx_in} of {len(raw_regions)} end must be integer >= start",
            )
            key = (gene.strip(), rname.strip())
            _need(
                key not in seen_reg,
                f"region spec {r_idx_in} of {len(raw_regions)} duplicates an earlier region specification",
            )
            seen_reg.add(key)
            parsed_regions.append((key[0], key[1], start, end))
        self.regions: tuple[tuple[str, str, int, int], ...] = tuple(sorted(parsed_regions))
        self.standardize = bool(standardize)

        names: list[str] = []
        for g in self.target_genes:
            for cons in BURDEN_CONSEQUENCES:
                names.append(f"gene:{g}:{cons}")
        for g, rname, _, _ in self.regions:
            for cons in BURDEN_CONSEQUENCES:
                names.append(f"region:{g}:{rname}:{cons}")
        self.feature_names_: tuple[str, ...] = tuple(names)
        self._gene_index = {g: i for i, g in enumerate(self.target_genes)}
        self._regions_by_gene: dict[str, list[tuple[int, int, int]]] = {}
        for r_idx, (g, _, start, end) in enumerate(self.regions):
            self._regions_by_gene.setdefault(g, []).append((r_idx, start, end))

        self.fitted_: bool = False
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None

    def _raw_counts(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        n = len(isolates)
        n_genes = len(self.target_genes)
        n_cons = len(BURDEN_CONSEQUENCES)
        cons_idx = {c: i for i, c in enumerate(BURDEN_CONSEQUENCES)}
        X = np.zeros((n, len(self.feature_names_)), dtype=np.float64)
        region_base = n_genes * n_cons
        for row_i, iso in enumerate(isolates):
            _need(isinstance(iso, (list, tuple)), f"isolate {row_i} of {n} variant list must be a list")
            seen_gene_variants: set[tuple[str, str, str]] = set()
            seen_reg_variants: set[tuple[int, str, str]] = set()
            for entry_i, entry in enumerate(iso):
                gene, change, pos_start, pos_end, kind = _parse_variant_entry(entry)
                if gene not in self._gene_set:
                    continue
                _need(
                    kind is not None and kind in KIND_TO_BURDEN,
                    f"BurdenEncoder requires known variant kind at isolate {row_i} of {n}, "
                    f"entry {entry_i} of {len(iso)}",
                )
                bucket = KIND_TO_BURDEN[kind]
                ci = cons_idx[bucket]
                g_key = (gene, change, bucket)
                if g_key not in seen_gene_variants:
                    seen_gene_variants.add(g_key)
                    gi = self._gene_index[gene]
                    X[row_i, gi * n_cons + ci] += 1.0
                if pos_start is not None and gene in self._regions_by_gene:
                    v_end = pos_end if pos_end is not None else pos_start
                    for r_idx, r_start, r_end in self._regions_by_gene[gene]:
                        if pos_start <= r_end and v_end >= r_start:
                            r_key = (r_idx, change, bucket)
                            if r_key not in seen_reg_variants:
                                seen_reg_variants.add(r_key)
                                X[row_i, region_base + r_idx * n_cons + ci] += 1.0
        return X

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "BurdenEncoder":
        _need(len(train_isolates) > 0, "BurdenEncoder.fit requires at least one training isolate")
        raw = self._raw_counts(train_isolates)
        if self.standardize:
            self.mean_, self.scale_ = _fit_standardizer(raw)
        else:
            self.mean_ = np.zeros(raw.shape[1], dtype=np.float64)
            self.scale_ = np.ones(raw.shape[1], dtype=np.float64)
        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(self.fitted_ and self.mean_ is not None and self.scale_ is not None,
              "BurdenEncoder must be fitted before transform")
        raw = self._raw_counts(isolates)
        if not self.standardize:
            return raw
        return _apply_standardizer(raw, self.mean_, self.scale_)

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(self.fitted_ and self.mean_ is not None and self.scale_ is not None,
              "BurdenEncoder must be fitted before fingerprinting")
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({"feature_names": list(self.feature_names_), "standardize": self.standardize}))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()


def _validate_npy_header(
    npy_bytes: bytes,
    expected_shape: tuple[int, int],
    *,
    expected_n_samples: int | None = None,
) -> tuple[tuple[int, int], np.dtype, int]:
    """Parse and validate a .npy header and payload byte size before array allocation."""
    _need(npy_bytes.startswith(b"\x93NUMPY"), "values_npy is not a valid .npy file")
    try:
        with io.BytesIO(npy_bytes) as hdr_buf:
            version = np_format.read_magic(hdr_buf)
            if version == (1, 0):
                shape, fortran_order, dtype = np_format.read_array_header_1_0(hdr_buf)
            elif version == (2, 0):
                shape, fortran_order, dtype = np_format.read_array_header_2_0(hdr_buf)
            elif version == (3, 0):
                shape, fortran_order, dtype = np_format._read_array_header(hdr_buf, version=(3, 0))
            else:
                raise FeatureError("values_npy uses an unsupported .npy format version")
            header_end_pos = hdr_buf.tell()
    except FeatureError:
        raise
    except (
        OSError,
        ValueError,
        TypeError,
        EOFError,
        UnicodeDecodeError,
        RecursionError,
        SyntaxError,
        OverflowError,
        IndexError,
        UserWarning,
    ) as exc:
        raise FeatureError(f"cannot parse values_npy header ({type(exc).__name__})") from exc
    except Exception as exc:
        if type(exc).__name__ == "TokenError":
            raise FeatureError("cannot parse values_npy header (TokenError)") from exc
        raise

    _need(isinstance(fortran_order, bool), "values_npy header has invalid fortran_order flag")
    _need(
        isinstance(dtype, np.dtype)
        and not dtype.hasobject
        and dtype.names is None
        and dtype.subdtype is None
        and dtype.itemsize > 0
        and dtype.kind in ("f", "i", "u"),
        "values_npy dtype must be numeric",
    )
    _need(
        isinstance(shape, tuple)
        and len(shape) == 2
        and _is_strict_int(shape[0])
        and _is_strict_int(shape[1])
        and shape[0] >= 0
        and shape[1] >= 0,
        "values_npy must contain a single 2D numeric NumPy array",
    )
    if expected_n_samples is not None:
        _need(
            shape[0] == expected_n_samples,
            f"values_npy row count does not match expected sample count ({expected_n_samples})",
        )
    _need(
        shape == expected_shape,
        f"values_npy shape does not match expected {expected_shape}",
    )
    remaining_bytes = len(npy_bytes) - header_end_pos
    expected_payload_bytes = shape[0] * shape[1] * dtype.itemsize
    _need(
        remaining_bytes == expected_payload_bytes,
        f"values_npy payload size mismatch: expected {expected_payload_bytes} bytes, got {remaining_bytes}",
    )
    return shape, dtype, header_end_pos


def load_foundation_manifest(
    manifest_or_path: dict[str, Any] | str | Path,
    base_dir: str | Path | None = None,
    *,
    expected_n_samples: int | None = None,
) -> tuple[dict[str, Any], np.ndarray, dict[str, Any]]:
    """Load and validate a `grm-rep-foundation-v1` manifest and its exposure audit.

    Returns `(manifest_meta, raw_values_float64, validated_exposure_audit)`.
    """
    if expected_n_samples is not None:
        _need(
            _is_strict_int(expected_n_samples) and expected_n_samples >= 1,
            "expected_n_samples must be an integer >= 1",
        )
    if isinstance(manifest_or_path, (str, Path)):
        mpath = Path(manifest_or_path)
        try:
            text = mpath.read_text(encoding="utf-8")
            manifest = EA.loads_json_strict(text)
        except AuditError:
            raise
        except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError, RecursionError) as exc:
            raise FeatureError(f"cannot read foundation manifest {mpath}: {type(exc).__name__}") from exc
        root = mpath.parent if base_dir is None else Path(base_dir)
    else:
        manifest = manifest_or_path
        root = Path(base_dir) if base_dir is not None else Path(".")

    _need(isinstance(manifest, dict), "foundation manifest must be a JSON object")
    _need(
        manifest.get("format") == FOUNDATION_MANIFEST_FORMAT,
        f"foundation manifest format must be {FOUNDATION_MANIFEST_FORMAT!r}",
    )
    if "exposure_audit" not in manifest or manifest["exposure_audit"] is None:
        raise AuditError("foundation manifest is missing required 'exposure_audit' record")
    validated_audit = EA.validate_exposure_audit(manifest["exposure_audit"])

    rep_kind = manifest.get("representation_kind")
    _need(
        isinstance(rep_kind, str) and rep_kind in ALLOWED_FOUNDATION_KINDS,
        f"invalid representation_kind; allowed: {sorted(ALLOWED_FOUNDATION_KINDS)}",
    )
    dataset = manifest.get("dataset")
    _need(isinstance(dataset, str) and bool(dataset.strip()), "foundation manifest requires non-empty 'dataset'")

    samples = manifest.get("samples")
    _need(isinstance(samples, list) and len(samples) > 0, "foundation manifest requires non-empty 'samples'")
    _need(all(isinstance(s, str) and bool(s.strip()) for s in samples), "all manifest sample ids must be non-empty strings")
    _need(len(set(samples)) == len(samples), "foundation manifest lists duplicate sample ids")

    feature_names = manifest.get("feature_names")
    _need(isinstance(feature_names, list) and len(feature_names) > 0,
          "foundation manifest requires non-empty 'feature_names'")
    _need(all(isinstance(f, str) and bool(f.strip()) for f in feature_names),
          "all manifest feature_names must be non-empty strings")
    _need(len(set(feature_names)) == len(feature_names), "foundation manifest lists duplicate feature_names")

    has_inline = "values" in manifest and manifest["values"] is not None
    has_npy = "values_npy" in manifest and manifest["values_npy"] is not None
    _need(has_inline != has_npy, "foundation manifest must specify exactly one of 'values' or 'values_npy'")

    if has_inline:
        raw_rows = manifest["values"]
        _need(isinstance(raw_rows, list) and len(raw_rows) == len(samples),
              "foundation manifest 'values' row count must match len(samples)")
        rows_float: list[list[float]] = []
        for i, row in enumerate(raw_rows):
            _need(isinstance(row, list) and len(row) == len(feature_names),
                  f"foundation manifest row {i} length does not match len(feature_names)")
            converted: list[float] = []
            for j, cell in enumerate(row):
                if cell is None:
                    converted.append(float("nan"))
                else:
                    _need(isinstance(cell, (int, float)) and not isinstance(cell, bool),
                          f"foundation manifest values[{i}][{j}] must be numeric or null")
                    try:
                        converted.append(float(cell))
                    except OverflowError as exc:
                        raise FeatureError(f"foundation manifest values[{i}][{j}] overflows float64") from exc
            rows_float.append(converted)
        arr = np.asarray(rows_float, dtype=np.float64)
    else:
        npy_rel = manifest["values_npy"]
        _need(isinstance(npy_rel, str) and bool(npy_rel.strip()), "values_npy must be a non-empty relative path")
        try:
            npy_path = (root / npy_rel).resolve()
            is_npy_file = npy_path.is_file()
        except (OSError, ValueError) as exc:
            raise FeatureError(f"cannot read values_npy ({type(exc).__name__})") from exc
        _need(is_npy_file, "values_npy file does not exist")
        expected_sha = manifest.get("values_sha256")
        _need(
            isinstance(expected_sha, str) and bool(EA.SHA256_RE.fullmatch(expected_sha)),
            "values_npy requires a valid 64-hex values_sha256 digest",
        )
        try:
            npy_bytes = npy_path.read_bytes()
        except OSError as exc:
            raise FeatureError(f"cannot read values_npy ({type(exc).__name__})") from exc
        actual_sha = hashlib.sha256(npy_bytes).hexdigest()
        _need(actual_sha == expected_sha, "values_npy sha256 mismatch with values_sha256")
        expected_shape = (len(samples), len(feature_names))
        _validate_npy_header(
            npy_bytes,
            expected_shape,
            expected_n_samples=expected_n_samples,
        )
        try:
            with io.BytesIO(npy_bytes) as npy_buf:
                loaded = np.load(npy_buf, allow_pickle=False)
        except (OSError, ValueError, EOFError, RecursionError) as exc:
            raise FeatureError(f"cannot load values_npy ({type(exc).__name__})") from exc
        _need(isinstance(loaded, np.ndarray), "values_npy must contain a single 2D numeric NumPy array")
        _need(
            loaded.dtype.kind in ("f", "i", "u")
            and not loaded.dtype.hasobject
            and loaded.dtype.names is None
            and loaded.dtype.subdtype is None,
            "values_npy dtype must be numeric",
        )
        _need(loaded.ndim == 2 and loaded.shape == expected_shape,
              f"values_npy shape does not match expected {expected_shape}")
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            was_finite = np.isfinite(loaded)
            arr = np.asarray(loaded, dtype=np.float64)
        _need(
            not bool(np.any(was_finite & np.isinf(arr))),
            "values_npy contains finite values outside the float64 range",
        )

    _need(not bool(np.any(np.isinf(arr))), "foundation manifest values cannot contain +/-inf")

    meta = {
        "format": FOUNDATION_MANIFEST_FORMAT,
        "dataset": dataset.strip(),
        "representation_kind": rep_kind,
        "samples": list(samples),
        "feature_names": list(feature_names),
    }
    return meta, arr, validated_audit


def align_samples_to_order(
    manifest_meta: dict[str, Any],
    values: np.ndarray,
    expected_dataset: str,
    target_samples: Sequence[str],
) -> np.ndarray:
    """Align manifest rows to `target_samples`, requiring exact 1-to-1 sample set match."""
    _need(
        manifest_meta["dataset"] == expected_dataset,
        "foundation manifest dataset differs from expected dataset",
    )
    src_samples = manifest_meta["samples"]
    _need(len(target_samples) == len(set(target_samples)), "target_samples contains duplicates")
    src_index = {s: i for i, s in enumerate(src_samples)}
    missing = [s for s in target_samples if s not in src_index]
    extra = [s for s in src_samples if s not in set(target_samples)]
    _need(not missing and not extra,
          f"foundation manifest sample mismatch: missing={len(missing)}, extra={len(extra)}")
    order = np.array([src_index[s] for s in target_samples], dtype=np.int64)
    return np.ascontiguousarray(values[order], dtype=np.float64)


def fold_file_samples(fold_doc: dict[str, Any]) -> list[str]:
    """Extract canonical ordered cohort sample IDs from a `grm-fold-file-v1` document."""
    _need(isinstance(fold_doc, dict) and fold_doc.get("format") == "grm-fold-file-v1",
          "not a grm-fold-file-v1 document")
    raw_test = fold_doc.get("test")
    raw_train = fold_doc.get("train")
    raw_unused = fold_doc.get("unused")
    _need(isinstance(raw_test, list), "grm-fold-file-v1 'test' must be a list of lists")
    _need(isinstance(raw_train, list), "grm-fold-file-v1 'train' must be a list")
    _need(isinstance(raw_unused, list), "grm-fold-file-v1 'unused' must be a list")
    listed: list[str] = []
    for f_idx, fold_ids in enumerate(raw_test):
        _need(
            isinstance(fold_ids, list) and all(isinstance(s, str) and bool(s.strip()) for s in fold_ids),
            f"grm-fold-file-v1 test[{f_idx}] must be a list of non-empty strings",
        )
        listed.extend(fold_ids)
    _need(
        all(isinstance(s, str) and bool(s.strip()) for s in raw_train),
        "grm-fold-file-v1 'train' must contain non-empty strings",
    )
    _need(
        all(isinstance(s, str) and bool(s.strip()) for s in raw_unused),
        "grm-fold-file-v1 'unused' must contain non-empty strings",
    )
    listed.extend(raw_train)
    listed.extend(raw_unused)
    _need(len(listed) == len(set(listed)), "grm-fold-file-v1 lists a sample id more than once")
    return sorted(listed)


_ACTIVE_EXPORT_SAMPLES: contextvars.ContextVar[tuple[str, ...] | None] = contextvars.ContextVar(
    "_ACTIVE_EXPORT_SAMPLES", default=None
)


@contextlib.contextmanager
def active_export_sample_order(samples: Sequence[str]):
    """Bind the active `export.samples` order for `FoundationScoreAdapter._select_rows`."""
    token = _ACTIVE_EXPORT_SAMPLES.set(tuple(samples))
    try:
        yield
    finally:
        _ACTIVE_EXPORT_SAMPLES.reset(token)


def _coerce_sample_ids(raw_samples: Any) -> tuple[str, ...]:
    """Coerce a 1-D collections.abc.Sequence or 1-D numpy array of strings, other than text, bytes, and array.array, into a tuple."""
    if isinstance(raw_samples, np.ndarray):
        if raw_samples.ndim == 1 and raw_samples.dtype.kind in ("U", "O"):
            items = tuple(raw_samples.tolist())
            if all(isinstance(item, str) for item in items):
                return items
    elif isinstance(raw_samples, collections.abc.Sequence) and not isinstance(
        raw_samples, (str, bytes, bytearray, memoryview, collections.UserString, array.array)
    ):
        items = tuple(raw_samples)
        if all(isinstance(item, str) for item in items):
            return items
    raise FeatureError("foundation adapter samples_ must be a 1-D sequence or 1-D numpy array of strings")


class FoundationScoreAdapter:
    """Fold-safe adapter for precomputed foundation-model scores/embeddings.

    Ingests a `grm-rep-foundation-v1` manifest, enforces `grm-rep-exposure-v1`
    validation, aligns rows strictly to `dataset.json` or `grm-fold-file-v1`,
    and fits optional mean imputation, standardization, and deterministic PCA
    projection strictly on outer training rows. Row order is exposed on
    `samples` (`samples_`), where `_coerce_sample_ids` accepts a 1-D
    collections.abc.Sequence or 1-D numpy array of strings, other than text,
    bytes, and array.array. An arm from `make_foundation_arm` runs on its own
    snapshot copy and stops before any fit when its sample order differs from
    `export.samples`. The context-variable check in `_select_rows` takes
    samples_ as the rows' order and covers reads in the comparison's own
    context and in a context copied during the `compare_representations` call
    (such as via `contextvars.copy_context()` or `asyncio.to_thread`), stopping
    on the first read with zero sample IDs in the error when samples_ differs
    from `export.samples` or has an invalid type; a context copied during the
    call keeps the check after `compare_representations` returns, while the
    comparison's own context is reset on return. Every other read is unchecked:
    overwriting samples_ to match `export.samples` while leaving `_raw_matrix`
    rows as loaded, another context on any thread (including a fresh context on
    the comparison's thread or a context copied before the call), another
    process, a subclass that replaces `_select_rows`, and a direct read of
    `_raw_matrix`.
    """

    def __init__(
        self,
        manifest_or_path: dict[str, Any] | str | Path,
        *,
        export_meta: dict[str, Any] | None = None,
        fold_doc: dict[str, Any] | None = None,
        sample_order: Sequence[str] | None = None,
        base_dir: str | Path | None = None,
        standardize: bool = True,
        pca_components: int | None = None,
        impute_missing: bool = False,
    ) -> None:
        expected_n_samples: int | None = None
        if isinstance(export_meta, dict) and isinstance(export_meta.get("samples"), list) and len(export_meta["samples"]) > 0:
            expected_n_samples = len(export_meta["samples"])
        elif isinstance(sample_order, (list, tuple)) and len(sample_order) > 0:
            expected_n_samples = len(sample_order)
        elif isinstance(fold_doc, dict) and fold_doc.get("format") == "grm-fold-file-v1":
            try:
                f_samples = fold_file_samples(fold_doc)
            except FeatureError:
                f_samples = []
            if f_samples:
                expected_n_samples = len(f_samples)

        meta, raw, audit = load_foundation_manifest(
            manifest_or_path,
            base_dir=base_dir,
            expected_n_samples=expected_n_samples,
        )
        self.exposure_audit_: dict[str, Any] = audit
        self.claim_ceiling_: str = audit["effective_claim_ceiling"]
        self.manifest_meta_: dict[str, Any] = meta
        self.standardize = bool(standardize)
        self.pca_components = pca_components
        if pca_components is not None:
            _need(_is_strict_int(pca_components) and pca_components >= 1, "pca_components must be integer >= 1")
        self.impute_missing = bool(impute_missing)

        if export_meta is not None:
            _need(isinstance(export_meta, dict) and export_meta.get("format") == "grm-dataset-export-v1",
                  "export_meta is not grm-dataset-export-v1")
            _need(isinstance(export_meta.get("id"), str) and bool(export_meta["id"].strip()),
                  "export_meta missing non-empty string 'id'")
            _need(
                isinstance(export_meta.get("samples"), list)
                and all(isinstance(s, str) and bool(s.strip()) for s in export_meta["samples"]),
                "export_meta missing valid 'samples' list",
            )
            target_dataset = export_meta["id"]
            target_samples = list(export_meta["samples"])
            if fold_doc is not None:
                _need(isinstance(fold_doc, dict) and fold_doc.get("format") == "grm-fold-file-v1",
                      "fold_doc is not grm-fold-file-v1")
                _need(isinstance(fold_doc.get("dataset"), str) and fold_doc["dataset"] == target_dataset,
                      "fold_doc dataset differs from export_meta")
                _need(set(fold_file_samples(fold_doc)) == set(target_samples),
                      "fold_doc samples differ from export_meta samples")
        elif fold_doc is not None:
            _need(isinstance(fold_doc, dict) and fold_doc.get("format") == "grm-fold-file-v1",
                  "fold_doc is not grm-fold-file-v1")
            _need(isinstance(fold_doc.get("dataset"), str) and bool(fold_doc["dataset"].strip()),
                  "fold_doc missing non-empty string 'dataset'")
            target_dataset = fold_doc["dataset"]
            if sample_order is not None:
                _need(
                    isinstance(sample_order, (list, tuple))
                    and all(isinstance(s, str) and bool(s.strip()) for s in sample_order),
                    "sample_order must be a list of non-empty strings",
                )
                target_samples = list(sample_order)
            else:
                target_samples = fold_file_samples(fold_doc)
            _need(set(target_samples) == set(fold_file_samples(fold_doc)),
                  "sample_order does not match grm-fold-file-v1 cohort")
        else:
            target_dataset = meta["dataset"]
            if sample_order is not None:
                _need(
                    isinstance(sample_order, (list, tuple))
                    and all(isinstance(s, str) and bool(s.strip()) for s in sample_order),
                    "sample_order must be a list of non-empty strings",
                )
                target_samples = list(sample_order)
            else:
                target_samples = list(meta["samples"])

        aligned = align_samples_to_order(meta, raw, target_dataset, target_samples)
        if not self.impute_missing:
            _need(bool(np.all(np.isfinite(aligned))),
                  "foundation manifest contains missing/NaN values with impute_missing=False")
        self.samples_: tuple[str, ...] = tuple(target_samples)
        self._raw_matrix: np.ndarray = aligned
        self.raw_feature_names_: tuple[str, ...] = tuple(meta["feature_names"])

        self.fitted_: bool = False
        self.impute_means_: np.ndarray | None = None
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None
        self.components_: np.ndarray | None = None
        self.pca_center_: np.ndarray | None = None
        self.feature_names_: tuple[str, ...] = ()

    @property
    def samples(self) -> tuple[str, ...]:
        return _coerce_sample_ids(self.samples_)

    @property
    def n_samples(self) -> int:
        return int(self._raw_matrix.shape[0])

    def _select_rows(self, indices: Sequence[int] | np.ndarray) -> np.ndarray:
        expected = _ACTIVE_EXPORT_SAMPLES.get()
        if expected is not None:
            actual_samples = _coerce_sample_ids(self.samples_)
            _need(
                actual_samples == expected,
                "foundation adapter sample order does not match active export.samples",
            )
        idx = np.asarray(indices, dtype=np.int64)
        _need(idx.ndim == 1, "indices must be a 1D index sequence")
        if idx.size > 0:
            _need(int(np.min(idx)) >= 0 and int(np.max(idx)) < self.n_samples, "sample index out of range")
        return np.ascontiguousarray(self._raw_matrix[idx], dtype=np.float64)

    def _apply_imputation(self, X: np.ndarray, means: np.ndarray) -> np.ndarray:
        if not np.any(np.isnan(X)):
            return X
        out = X.copy()
        rows, cols = np.where(np.isnan(out))
        out[rows, cols] = means[cols]
        return out

    def fit(self, train_indices: Sequence[int] | np.ndarray) -> "FoundationScoreAdapter":
        X = self._select_rows(train_indices)
        _need(X.shape[0] > 0, "FoundationScoreAdapter.fit requires at least one training sample")

        # Fit missing-value imputation strictly on training rows.
        if self.impute_missing:
            col_means = np.zeros(X.shape[1], dtype=np.float64)
            with np.errstate(over="ignore", invalid="ignore"):
                for j in range(X.shape[1]):
                    col = X[:, j]
                    valid = col[~np.isnan(col)]
                    col_means[j] = float(np.mean(valid, dtype=np.float64)) if valid.size > 0 else 0.0
            _need(bool(np.all(np.isfinite(col_means))), "features became non-finite during scaling")
            self.impute_means_ = col_means
            X = self._apply_imputation(X, col_means)
        else:
            self.impute_means_ = np.zeros(X.shape[1], dtype=np.float64)
            _need(bool(np.all(np.isfinite(X))), "non-finite values in training foundation matrix")

        if self.standardize:
            self.mean_, self.scale_ = _fit_standardizer(X)
            Xs = _apply_standardizer(X, self.mean_, self.scale_)
        else:
            self.mean_ = np.zeros(X.shape[1], dtype=np.float64)
            self.scale_ = np.ones(X.shape[1], dtype=np.float64)
            Xs = X

        if self.pca_components is not None:
            with np.errstate(over="ignore", invalid="ignore"):
                pca_center = np.mean(Xs, axis=0, dtype=np.float64)
            _need(bool(np.all(np.isfinite(pca_center))), "features became non-finite during scaling")
            self.pca_center_ = pca_center
            self.components_ = _deterministic_pca_components(Xs, self.pca_components)
            self.feature_names_ = tuple(f"pc_{i}" for i in range(self.components_.shape[0]))
        else:
            self.pca_center_ = None
            self.components_ = None
            self.feature_names_ = self.raw_feature_names_

        self.fitted_ = True
        return self

    def transform(self, indices: Sequence[int] | np.ndarray) -> np.ndarray:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None and self.impute_means_ is not None,
            "FoundationScoreAdapter must be fitted before transform",
        )
        X = self._select_rows(indices)
        if self.impute_missing:
            X = self._apply_imputation(X, self.impute_means_)
        else:
            _need(bool(np.all(np.isfinite(X))), "non-finite values in foundation matrix")
        if self.standardize:
            Xs = _apply_standardizer(X, self.mean_, self.scale_)
        else:
            Xs = X
        if self.components_ is not None and self.pca_center_ is not None:
            with np.errstate(over="ignore", invalid="ignore"):
                centered = Xs - self.pca_center_
                out = centered @ self.components_.T
            _need(
                bool(np.all(np.isfinite(centered))) and bool(np.all(np.isfinite(out))),
                "features became non-finite during scaling",
            )
        else:
            out = Xs
        return np.where(out == 0.0, 0.0, out)

    def fit_transform(self, train_indices: Sequence[int] | np.ndarray) -> np.ndarray:
        return self.fit(train_indices).transform(train_indices)

    def clone_unfitted(self) -> "FoundationScoreAdapter":
        """Create a fresh unfitted adapter sharing the validated immutable raw matrix."""
        obj = object.__new__(FoundationScoreAdapter)
        obj.exposure_audit_ = self.exposure_audit_
        obj.claim_ceiling_ = self.claim_ceiling_
        obj.manifest_meta_ = self.manifest_meta_
        obj.standardize = self.standardize
        obj.pca_components = self.pca_components
        obj.impute_missing = self.impute_missing
        obj.samples_ = self.samples_
        obj._raw_matrix = self._raw_matrix
        obj.raw_feature_names_ = self.raw_feature_names_
        obj.fitted_ = False
        obj.impute_means_ = None
        obj.mean_ = None
        obj.scale_ = None
        obj.components_ = None
        obj.pca_center_ = None
        obj.feature_names_ = ()
        return obj

    def snapshot(self) -> "FoundationScoreAdapter":
        """Create an independent unfitted snapshot isolated from later adapter mutations."""
        obj = object.__new__(FoundationScoreAdapter)
        obj.exposure_audit_ = copy.deepcopy(self.exposure_audit_)
        obj.claim_ceiling_ = self.claim_ceiling_
        obj.manifest_meta_ = copy.deepcopy(self.manifest_meta_)
        obj.standardize = bool(self.standardize)
        obj.pca_components = self.pca_components
        obj.impute_missing = bool(self.impute_missing)
        obj.samples_ = _coerce_sample_ids(self.samples_)
        obj._raw_matrix = np.array(self._raw_matrix, dtype=np.float64, copy=True, order="C")
        obj.raw_feature_names_ = tuple(self.raw_feature_names_)
        obj.fitted_ = False
        obj.impute_means_ = None
        obj.mean_ = None
        obj.scale_ = None
        obj.components_ = None
        obj.pca_center_ = None
        obj.feature_names_ = ()
        return obj

    def state_fingerprint(self) -> str:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None and self.impute_means_ is not None,
            "FoundationScoreAdapter must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({
            "feature_names": list(self.feature_names_),
            "standardize": self.standardize,
            "pca_components": self.pca_components,
            "impute_missing": self.impute_missing,
        }))
        h.update(np.ascontiguousarray(self.impute_means_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        if self.pca_center_ is not None:
            h.update(np.ascontiguousarray(self.pca_center_, dtype="<f8").tobytes())
        if self.components_ is not None:
            h.update(np.ascontiguousarray(self.components_, dtype="<f8").tobytes())
        return h.hexdigest()
