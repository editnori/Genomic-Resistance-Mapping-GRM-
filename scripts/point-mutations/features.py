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
import math
import re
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

BURDEN_CONSEQUENCES_ALL = ("synonymous", "nonsynonymous", "truncating", "indel")
BURDEN_CONSEQUENCES_NONSYN = ("nonsynonymous", "truncating", "indel")
BURDEN_CONSEQUENCES = BURDEN_CONSEQUENCES_ALL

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

    Aggregates per-gene and per-predefined-region counts across coding
    consequence classes (`nonsynonymous`, `truncating`, `indel`, plus
    `synonymous` only when `include_synonymous=True`). Synonymous counts are
    excluded by default to eliminate clonal background-divergence leverage
    in mixed-phylogroup cohorts. Target genes and active-site/region
    coordinates are supplied prior to fitting; standardization parameters are
    fit strictly on training rows. When wrapped by `compare.py`
    (`make_burden_arm`), the caller's per-isolate list follows `export.samples`
    order with length `len(export.samples)`.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
        regions: Sequence[dict[str, Any]] | None = None,
        standardize: bool = True,
        include_synonymous: bool = False,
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
        self.include_synonymous = bool(include_synonymous)
        self.consequences_: tuple[str, ...] = (
            BURDEN_CONSEQUENCES_ALL if self.include_synonymous else BURDEN_CONSEQUENCES_NONSYN
        )

        names: list[str] = []
        for g in self.target_genes:
            for cons in self.consequences_:
                names.append(f"gene:{g}:{cons}")
        for g, rname, _, _ in self.regions:
            for cons in self.consequences_:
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
        n_cons = len(self.consequences_)
        cons_idx = {c: i for i, c in enumerate(self.consequences_)}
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
                if bucket not in cons_idx:
                    continue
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
        h.update(_canonical_json_bytes({
            "feature_names": list(self.feature_names_),
            "standardize": self.standardize,
            "include_synonymous": self.include_synonymous,
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()


class SiteContextEncoder:
    """Fold-leak-free residue-site and fixed-window sequence context encoder.

    Collapses protein-aligned coding variants on caller-supplied target genes
    into two coordinate-only feature sets fit strictly on training rows:
    1. Per-site residue indicators `(gene, pos)` capturing alternate amino-acid
       substitutions at training-observed mutated sites (enabling OOV recall
       for unseen residue changes at active-site positions).
    2. Half-overlapping fixed-width coordinate windows `(gene, window_index)`
       of width `window_size` and stride `window_stride`, capturing local
       pocket clustering purely from residue coordinates without external
       catalogues or phenotype supervision.
    3. Optional `unseen_site_count` side-feature counting distinct mutated
       `(gene, pos)` sites absent from the training site vocabulary.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
        *,
        window_size: int = 20,
        window_stride: int = 10,
        min_site_support: int = 2,
        min_window_support: int = 2,
        max_support_margin: int = 0,
        include_synonymous: bool = False,
        include_unseen_side_feature: bool = True,
        standardize: bool = True,
    ) -> None:
        _need(
            not isinstance(target_genes, (str, bytes, dict)),
            "SiteContextEncoder target_genes must be a sequence of gene names",
        )
        try:
            raw_tg = list(target_genes)
        except TypeError as exc:
            raise FeatureError("SiteContextEncoder target_genes must be a sequence of gene names") from exc
        _need(
            bool(raw_tg) and all(isinstance(g, str) and bool(g.strip()) for g in raw_tg),
            "SiteContextEncoder requires non-empty target_genes strings",
        )
        _need(_is_strict_int(window_size) and window_size >= 1, "window_size must be an integer >= 1")
        _need(
            _is_strict_int(window_stride) and 1 <= window_stride <= window_size,
            "window_stride must be an integer in [1, window_size]",
        )
        _need(_is_strict_int(min_site_support) and min_site_support >= 1, "min_site_support must be >= 1")
        _need(_is_strict_int(min_window_support) and min_window_support >= 1, "min_window_support must be >= 1")
        _need(_is_strict_int(max_support_margin) and max_support_margin >= 0, "max_support_margin must be >= 0")

        genes = sorted({g.strip() for g in raw_tg})
        self.target_genes: tuple[str, ...] = tuple(genes)
        self._gene_set: frozenset[str] = frozenset(genes)
        self.window_size = int(window_size)
        self.window_stride = int(window_stride)
        self.min_site_support = int(min_site_support)
        self.min_window_support = int(min_window_support)
        self.max_support_margin = int(max_support_margin)
        self.include_synonymous = bool(include_synonymous)
        self.include_unseen_side_feature = bool(include_unseen_side_feature)
        self.standardize = bool(standardize)

        self.fitted_: bool = False
        self.site_vocab_: tuple[tuple[str, int], ...] = ()
        self.window_vocab_: tuple[tuple[str, int], ...] = ()
        self._site_index: dict[tuple[str, int], int] = {}
        self._window_index: dict[tuple[str, int], int] = {}
        self.feature_names_: tuple[str, ...] = ()
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None

    def _window_indices_for_pos(self, pos: int) -> list[int]:
        """Return all coordinate window indices k where k*stride + 1 <= pos <= k*stride + window_size."""
        p_zero = pos - 1
        k_lo = max(0, (p_zero - self.window_size + self.window_stride) // self.window_stride)
        k_hi = p_zero // self.window_stride
        out: list[int] = []
        for k in range(k_lo, k_hi + 1):
            w_start = k * self.window_stride + 1
            w_end = w_start + self.window_size - 1
            if w_start <= pos <= w_end:
                out.append(k)
        return out

    def _extract_isolate_sites_and_windows(
        self,
        isolate_variants: Sequence[dict[str, Any]],
    ) -> tuple[set[tuple[str, int]], dict[tuple[str, int], int]]:
        _need(isinstance(isolate_variants, (list, tuple)), "isolate variant list must be a list")
        sites: set[tuple[str, int]] = set()
        win_variants: dict[tuple[str, int], set[str]] = {}
        for entry in isolate_variants:
            gene, change, pos_start, pos_end, kind = _parse_variant_entry(entry)
            if gene not in self._gene_set:
                continue
            if not self.include_synonymous and kind == "synonymous":
                continue
            if pos_start is None:
                continue
            span_end = pos_end if pos_end is not None else pos_start
            # Cap span traversal for large deletions while keeping start and end positions represented.
            if span_end - pos_start <= 10:
                positions = range(pos_start, span_end + 1)
            else:
                positions = (pos_start, span_end)
            for p in positions:
                sites.add((gene, p))
                for w_idx in self._window_indices_for_pos(p):
                    win_variants.setdefault((gene, w_idx), set()).add(change)
        win_counts = {key: len(changes) for key, changes in win_variants.items()}
        return sites, win_counts

    def _raw_matrix(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        n = len(isolates)
        n_sites = len(self.site_vocab_)
        n_wins = len(self.window_vocab_)
        n_cols = n_sites + n_wins + (1 if self.include_unseen_side_feature else 0)
        X = np.zeros((n, n_cols), dtype=np.float64)
        for row_i, iso in enumerate(isolates):
            sites, win_counts = self._extract_isolate_sites_and_windows(iso)
            unseen = 0
            for skey in sites:
                col = self._site_index.get(skey)
                if col is not None:
                    X[row_i, col] = 1.0
                else:
                    unseen += 1
            for wkey, cnt in win_counts.items():
                wcol = self._window_index.get(wkey)
                if wcol is not None:
                    X[row_i, n_sites + wcol] = float(cnt)
            if self.include_unseen_side_feature:
                X[row_i, n_sites + n_wins] = float(unseen)
        return X

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "SiteContextEncoder":
        n_train = len(train_isolates)
        _need(n_train > 0, "SiteContextEncoder.fit requires at least one training isolate")
        site_counts: dict[tuple[str, int], int] = {}
        win_iso_counts: dict[tuple[str, int], int] = {}
        for iso in train_isolates:
            sites, win_counts = self._extract_isolate_sites_and_windows(iso)
            for skey in sites:
                site_counts[skey] = site_counts.get(skey, 0) + 1
            for wkey in win_counts:
                win_iso_counts[wkey] = win_iso_counts.get(wkey, 0) + 1

        hi = n_train - self.max_support_margin
        self.site_vocab_ = tuple(
            sorted(k for k, cnt in site_counts.items() if self.min_site_support <= cnt <= hi)
        )
        self.window_vocab_ = tuple(
            sorted(k for k, cnt in win_iso_counts.items() if self.min_window_support <= cnt <= hi)
        )
        self._site_index = {k: i for i, k in enumerate(self.site_vocab_)}
        self._window_index = {k: i for i, k in enumerate(self.window_vocab_)}

        names: list[str] = [f"site:{g}:{p}" for g, p in self.site_vocab_]
        for g, w_idx in self.window_vocab_:
            w_start = w_idx * self.window_stride + 1
            w_end = w_start + self.window_size - 1
            names.append(f"win:{g}:{w_start}_{w_end}")
        if self.include_unseen_side_feature:
            names.append("unseen_site_count")
        self.feature_names_ = tuple(names)

        raw = self._raw_matrix(train_isolates)
        if raw.shape[1] == 0:
            self.mean_ = np.zeros(0, dtype=np.float64)
            self.scale_ = np.zeros(0, dtype=np.float64)
        elif self.standardize:
            self.mean_, self.scale_ = _fit_standardizer(raw)
        else:
            self.mean_ = np.zeros(raw.shape[1], dtype=np.float64)
            self.scale_ = np.ones(raw.shape[1], dtype=np.float64)
        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "SiteContextEncoder must be fitted before transform",
        )
        raw = self._raw_matrix(isolates)
        if raw.shape[1] == 0 or not self.standardize:
            return raw
        return _apply_standardizer(raw, self.mean_, self.scale_)

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "SiteContextEncoder must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({
            "site_vocab": list(self.site_vocab_),
            "window_vocab": list(self.window_vocab_),
            "feature_names": list(self.feature_names_),
            "standardize": self.standardize,
            "window_size": self.window_size,
            "window_stride": self.window_stride,
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()


class SitePositionContextEncoder:
    """Fold-leak-free Block 5 residue-site, coordinate-window, and positional context encoder.

    Extends coordinate-only site and half-overlapping window indicators with
    per-gene positional context summaries and optional precomputed residue
    conservation sidecars, fitted strictly on training isolates with a
    deterministic SHA-256 `state_fingerprint`.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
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
    ) -> None:
        self._base = SiteContextEncoder(
            target_genes=target_genes,
            window_size=window_size,
            window_stride=window_stride,
            min_site_support=min_site_support,
            min_window_support=min_window_support,
            max_support_margin=max_support_margin,
            include_synonymous=include_synonymous,
            include_unseen_side_feature=include_unseen_side_feature,
            standardize=False,
        )
        self.target_genes: tuple[str, ...] = self._base.target_genes
        self._gene_set: frozenset[str] = self._base._gene_set
        self.standardize = bool(standardize)
        self.include_synonymous = bool(include_synonymous)

        clean_lengths: dict[str, int] = {}
        if gene_lengths is not None:
            _need(isinstance(gene_lengths, dict), "gene_lengths must be a dict mapping gene to positive int")
            for g, length in gene_lengths.items():
                _need(isinstance(g, str) and bool(g.strip()), "gene_lengths keys must be non-empty strings")
                _need(_is_strict_int(length) and length >= 1, "gene_lengths values must be integers >= 1")
                gs = g.strip()
                if gs in self._gene_set:
                    clean_lengths[gs] = int(length)
        self.gene_lengths: dict[str, int] = dict(sorted(clean_lengths.items()))

        clean_cons: dict[tuple[str, int], float] = {}
        if site_conservation is not None:
            _need(isinstance(site_conservation, dict), "site_conservation must be a dict mapping (gene, pos) to float")
            for key, val in site_conservation.items():
                _need(
                    isinstance(key, (tuple, list)) and len(key) == 2
                    and isinstance(key[0], str) and bool(key[0].strip())
                    and _is_strict_int(key[1]) and key[1] >= 1,
                    "site_conservation keys must be (gene, pos >= 1) pairs",
                )
                _need(
                    isinstance(val, (int, float)) and not isinstance(val, bool) and np.isfinite(val),
                    "site_conservation values must be finite numbers",
                )
                gs = key[0].strip()
                if gs in self._gene_set:
                    clean_cons[(gs, int(key[1]))] = float(val)
        self.site_conservation: dict[tuple[str, int], float] = dict(sorted(clean_cons.items()))
        self._has_conservation: bool = bool(self.site_conservation)

        self.fitted_: bool = False
        self.feature_names_: tuple[str, ...] = ()
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None

    def _positional_summary_matrix(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        n = len(isolates)
        per_gene_cols = 5 if self._has_conservation else 3
        n_genes = len(self.target_genes)
        X = np.zeros((n, n_genes * per_gene_cols), dtype=np.float64)
        gene_idx = {g: i for i, g in enumerate(self.target_genes)}
        for row_i, iso in enumerate(isolates):
            sites, _ = self._base._extract_isolate_sites_and_windows(iso)
            by_gene: dict[str, list[int]] = {}
            for g, pos in sites:
                by_gene.setdefault(g, []).append(pos)
            for g, positions in by_gene.items():
                gi = gene_idx[g]
                base_col = gi * per_gene_cols
                denom = float(self.gene_lengths.get(g, 1))
                p_min = float(min(positions))
                p_max = float(max(positions))
                X[row_i, base_col] = float(len(positions))
                X[row_i, base_col + 1] = (0.5 * (p_min + p_max)) / denom
                X[row_i, base_col + 2] = (p_max - p_min) / denom
                if self._has_conservation:
                    vals = [self.site_conservation[(g, p)] for p in positions if (g, p) in self.site_conservation]
                    if vals:
                        X[row_i, base_col + 3] = float(max(vals))
                        X[row_i, base_col + 4] = float(sum(vals))
        return X

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "SitePositionContextEncoder":
        _need(len(train_isolates) > 0, "SitePositionContextEncoder.fit requires at least one training isolate")
        self._base.fit(train_isolates)
        names = list(self._base.feature_names_)
        for g in self.target_genes:
            names.append(f"posctx:{g}:site_count")
            names.append(f"posctx:{g}:mean_rel_pos")
            names.append(f"posctx:{g}:span_rel_pos")
            if self._has_conservation:
                names.append(f"posctx:{g}:max_site_cons")
                names.append(f"posctx:{g}:sum_site_cons")
        self.feature_names_ = tuple(names)
        raw_base = self._base.transform(train_isolates)
        raw_pos = self._positional_summary_matrix(train_isolates)
        raw = np.concatenate([raw_base, raw_pos], axis=1)
        if self.standardize and raw.shape[1] > 0:
            self.mean_, self.scale_ = _fit_standardizer(raw)
        else:
            self.mean_ = np.zeros(raw.shape[1], dtype=np.float64)
            self.scale_ = np.ones(raw.shape[1], dtype=np.float64)
        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "SitePositionContextEncoder must be fitted before transform",
        )
        raw_base = self._base.transform(isolates)
        raw_pos = self._positional_summary_matrix(isolates)
        raw = np.concatenate([raw_base, raw_pos], axis=1)
        if not self.standardize or raw.shape[1] == 0:
            return raw
        return _apply_standardizer(raw, self.mean_, self.scale_)

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "SitePositionContextEncoder must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(self._base.state_fingerprint().encode("ascii"))
        h.update(_canonical_json_bytes({
            "feature_names": list(self.feature_names_),
            "standardize": self.standardize,
            "gene_lengths": self.gene_lengths,
            "has_conservation": self._has_conservation,
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()


# ---------------------------------------------------------------- Wave 9B Block 6: 3D structural encoders


STATIC_3D_METRICS = (
    "min_ligand_dist",
    "max_inv_ligand_dist",
    "pocket_hit_count",
    "min_rsa",
    "mean_rsa",
    "max_contact_density",
    "mean_plddt",
    "buried_nonsyn_count",
    "exposed_pocket_count",
)


def _permute_gene_residue_map(
    per_gene: dict[str, dict[int, Any]],
    seed: int,
) -> dict[str, dict[int, Any]]:
    """Deterministically shuffle residue keys within each protein for permuted-3D negative controls."""
    out: dict[str, dict[int, Any]] = {}
    for gene in sorted(per_gene):
        entries = per_gene[gene]
        positions = sorted(entries)
        if len(positions) <= 1:
            out[gene] = dict(entries)
            continue
        gene_hash = hashlib.sha256(f"{seed}:{gene}".encode("utf-8")).digest()
        sub_seed = int.from_bytes(gene_hash[:8], "little")
        rng = np.random.default_rng(sub_seed)
        perm_idx = rng.permutation(len(positions))
        out[gene] = {positions[i]: entries[positions[int(perm_idx[i])]] for i in range(len(positions))}
    return out


def load_structure_sidecar(path_or_doc: dict[str, Any] | str | Path) -> dict[str, Any]:
    """Load and validate a precomputed wild-type 3D structural sidecar JSON document."""
    if isinstance(path_or_doc, (str, Path)):
        p = Path(path_or_doc)
        try:
            doc = EA.loads_json_strict(p.read_text(encoding="utf-8"))
        except AuditError:
            raise
        except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError, RecursionError) as exc:
            raise FeatureError(f"cannot read 3D structure sidecar ({type(exc).__name__})") from exc
    else:
        doc = path_or_doc
    _need(isinstance(doc, dict), "3D structure sidecar must be a JSON object")
    _need(
        doc.get("format") == "grm-rep-structure-3d-v1",
        "3D structure sidecar format must be 'grm-rep-structure-3d-v1'",
    )
    genes = doc.get("genes")
    _need(isinstance(genes, dict) and len(genes) > 0, "3D structure sidecar requires non-empty 'genes' mapping")
    return doc


class Static3DPocketEncoder:
    """Fold-leak-free wild-type 3D pocket-proximity and residue-burial encoder (Wave 9B Block 6).

    Reads precomputed wild-type crystal/predicted per-residue structural profiles
    (ligand distance in Angstroms, relative solvent accessibility `rsa`, local
    contact density, and confidence `plddt`), strictly excludes synonymous
    substitutions by default, and fits training-fold standardization parameters
    with zero outer-test reads. Passing `permute_coords_seed` constructs the
    matched permuted-3D negative control by shuffling residue structural
    annotations within each target protein.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
        structure_profiles: dict[str, dict[int, dict[str, float]]] | str | Path,
        *,
        pocket_cutoff: float = 6.0,
        buried_rsa_cutoff: float = 0.20,
        default_ligand_dist: float = 30.0,
        default_rsa: float = 0.50,
        default_plddt: float = 80.0,
        include_synonymous: bool = False,
        standardize: bool = True,
        permute_coords_seed: int | None = None,
    ) -> None:
        _need(
            not isinstance(target_genes, (str, bytes, dict)),
            "Static3DPocketEncoder target_genes must be a sequence of gene names",
        )
        raw_tg = list(target_genes)
        _need(
            bool(raw_tg) and all(isinstance(g, str) and bool(g.strip()) for g in raw_tg),
            "Static3DPocketEncoder requires non-empty target_genes strings",
        )
        _need(
            isinstance(pocket_cutoff, (int, float)) and not isinstance(pocket_cutoff, bool)
            and np.isfinite(pocket_cutoff) and pocket_cutoff > 0.0,
            "pocket_cutoff must be finite and > 0",
        )
        _need(
            isinstance(buried_rsa_cutoff, (int, float)) and not isinstance(buried_rsa_cutoff, bool)
            and 0.0 <= buried_rsa_cutoff <= 1.0,
            "buried_rsa_cutoff must be in [0, 1]",
        )
        if permute_coords_seed is not None:
            _need(_is_strict_int(permute_coords_seed) and permute_coords_seed >= 0,
                  "permute_coords_seed must be an integer >= 0")

        self.target_genes: tuple[str, ...] = tuple(sorted({g.strip() for g in raw_tg}))
        self._gene_set: frozenset[str] = frozenset(self.target_genes)
        self.pocket_cutoff = float(pocket_cutoff)
        self.buried_rsa_cutoff = float(buried_rsa_cutoff)
        self.default_ligand_dist = float(default_ligand_dist)
        self.default_rsa = float(default_rsa)
        self.default_plddt = float(default_plddt)
        self.include_synonymous = bool(include_synonymous)
        self.standardize = bool(standardize)
        self.permute_coords_seed = permute_coords_seed

        if isinstance(structure_profiles, (str, Path)) or (
            isinstance(structure_profiles, dict) and structure_profiles.get("format") == "grm-rep-structure-3d-v1"
        ):
            sidecar = load_structure_sidecar(structure_profiles)
            raw_profiles: dict[str, Any] = {}
            for g, gdoc in sidecar["genes"].items():
                _need(isinstance(gdoc, dict), "structure sidecar gene entry must be a dict")
                res_map = gdoc.get("residues", {})
                _need(isinstance(res_map, dict), "structure sidecar residues must be a dict")
                raw_profiles[g] = res_map
        else:
            _need(isinstance(structure_profiles, dict), "structure_profiles must be a dict or sidecar path")
            raw_profiles = structure_profiles

        parsed: dict[str, dict[int, dict[str, float]]] = {}
        for g, res_map in raw_profiles.items():
            if not isinstance(g, str) or g.strip() not in self._gene_set:
                continue
            gs = g.strip()
            _need(isinstance(res_map, dict), "gene structural profile must map residue position to feature dict")
            gene_dict: dict[int, dict[str, float]] = {}
            for raw_pos, metrics in res_map.items():
                pos = int(raw_pos) if isinstance(raw_pos, str) and raw_pos.isdigit() else raw_pos
                _need(_is_strict_int(pos) and pos >= 1, "residue position must be integer >= 1")
                _need(isinstance(metrics, dict), "residue structural metrics must be a dict")
                clean_m: dict[str, float] = {}
                for mk in ("ligand_dist", "rsa", "contact_density", "plddt"):
                    if mk in metrics and metrics[mk] is not None:
                        val = metrics[mk]
                        _need(
                            isinstance(val, (int, float)) and not isinstance(val, bool) and np.isfinite(val),
                            f"residue structural metric '{mk}' must be finite",
                        )
                        clean_m[mk] = float(val)
                gene_dict[int(pos)] = clean_m
            parsed[gs] = gene_dict

        if self.permute_coords_seed is not None:
            parsed = _permute_gene_residue_map(parsed, self.permute_coords_seed)
        self._profiles: dict[str, dict[int, dict[str, float]]] = parsed

        names: list[str] = []
        for g in self.target_genes:
            for metric in STATIC_3D_METRICS:
                names.append(f"static_3d:{g}:{metric}")
        self.feature_names_: tuple[str, ...] = tuple(names)
        self._gene_index = {g: i for i, g in enumerate(self.target_genes)}

        self.fitted_: bool = False
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None

    def _raw_matrix(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        n = len(isolates)
        n_metrics = len(STATIC_3D_METRICS)
        X = np.zeros((n, len(self.feature_names_)), dtype=np.float64)
        for row_i, iso in enumerate(isolates):
            _need(isinstance(iso, (list, tuple)), f"isolate {row_i} of {n} variant list must be a list")
            by_gene: dict[str, set[int]] = {}
            for entry in iso:
                gene, _, pos_start, pos_end, kind = _parse_variant_entry(entry)
                if gene not in self._gene_set:
                    continue
                if not self.include_synonymous and kind == "synonymous":
                    continue
                if pos_start is None:
                    continue
                span_end = pos_end if pos_end is not None else pos_start
                positions = range(pos_start, span_end + 1) if (span_end - pos_start <= 10) else (pos_start, span_end)
                slot = by_gene.setdefault(gene, set())
                for p in positions:
                    slot.add(p)

            for g, gi in self._gene_index.items():
                base = gi * n_metrics
                positions = by_gene.get(g)
                g_prof = self._profiles.get(g, {})
                if not positions:
                    X[row_i, base + 0] = self.default_ligand_dist
                    X[row_i, base + 1] = 0.0
                    X[row_i, base + 2] = 0.0
                    X[row_i, base + 3] = self.default_rsa
                    X[row_i, base + 4] = self.default_rsa
                    X[row_i, base + 5] = 0.0
                    X[row_i, base + 6] = self.default_plddt
                    X[row_i, base + 7] = 0.0
                    X[row_i, base + 8] = 0.0
                    continue
                dists: list[float] = []
                rsas: list[float] = []
                contacts: list[float] = []
                plddts: list[float] = []
                pocket_hits = 0
                buried_cnt = 0
                exposed_pocket = 0
                for p in sorted(positions):
                    m = g_prof.get(p)
                    if m is None:
                        continue
                    d = max(0.0, m.get("ligand_dist", self.default_ligand_dist))
                    r = min(1.0, max(0.0, m.get("rsa", self.default_rsa)))
                    c = max(0.0, m.get("contact_density", 0.0))
                    q = m.get("plddt", self.default_plddt)
                    dists.append(d)
                    rsas.append(r)
                    contacts.append(c)
                    plddts.append(q)
                    if d <= self.pocket_cutoff:
                        pocket_hits += 1
                        if r > self.buried_rsa_cutoff:
                            exposed_pocket += 1
                    if r <= self.buried_rsa_cutoff:
                        buried_cnt += 1
                if not dists:
                    X[row_i, base + 0] = self.default_ligand_dist
                    X[row_i, base + 3] = self.default_rsa
                    X[row_i, base + 4] = self.default_rsa
                    X[row_i, base + 6] = self.default_plddt
                else:
                    min_d = float(min(dists))
                    X[row_i, base + 0] = min_d
                    X[row_i, base + 1] = float(max(1.0 / (1.0 + d) for d in dists))
                    X[row_i, base + 2] = float(pocket_hits)
                    X[row_i, base + 3] = float(min(rsas))
                    X[row_i, base + 4] = float(sum(rsas) / len(rsas))
                    X[row_i, base + 5] = float(max(contacts))
                    X[row_i, base + 6] = float(sum(plddts) / len(plddts))
                    X[row_i, base + 7] = float(buried_cnt)
                    X[row_i, base + 8] = float(exposed_pocket)
        return X

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "Static3DPocketEncoder":
        _need(len(train_isolates) > 0, "Static3DPocketEncoder.fit requires at least one training isolate")
        raw = self._raw_matrix(train_isolates)
        if self.standardize and raw.shape[1] > 0:
            self.mean_, self.scale_ = _fit_standardizer(raw)
        else:
            self.mean_ = np.zeros(raw.shape[1], dtype=np.float64)
            self.scale_ = np.ones(raw.shape[1], dtype=np.float64)
        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "Static3DPocketEncoder must be fitted before transform",
        )
        raw = self._raw_matrix(isolates)
        if not self.standardize or raw.shape[1] == 0:
            return raw
        return _apply_standardizer(raw, self.mean_, self.scale_)

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "Static3DPocketEncoder must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({
            "feature_names": list(self.feature_names_),
            "pocket_cutoff": self.pocket_cutoff,
            "buried_rsa_cutoff": self.buried_rsa_cutoff,
            "standardize": self.standardize,
            "include_synonymous": self.include_synonymous,
            "permute_coords_seed": self.permute_coords_seed,
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()


class Spatial3DKernelEncoder:
    """Fold-leak-free 3D spatial Gaussian-kernel residue-smoothing encoder (Wave 9B Block 6).

    Projects each isolate's nonsynonymous target-gene mutations onto training-only
    observed 3D anchor residues `(gene, pos)` using isotropic Euclidean Gaussian
    kernels `exp(-||x_i - x_a||^2 / (2 * bw^2))` over wild-type 3D atomic
    coordinates. Supports compact bandwidths (`<= 10` Angstroms by default) and
    optional per-gene row centering so spatial kernel activations stay orthogonal
    to gene-level mutation presence on compact globular proteins. Passing
    `permute_coords_seed` constructs the matched permuted-3D negative control.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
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
    ) -> None:
        _need(
            not isinstance(target_genes, (str, bytes, dict)),
            "Spatial3DKernelEncoder target_genes must be a sequence of gene names",
        )
        raw_tg = list(target_genes)
        _need(
            bool(raw_tg) and all(isinstance(g, str) and bool(g.strip()) for g in raw_tg),
            "Spatial3DKernelEncoder requires non-empty target_genes strings",
        )
        bw_list = [float(b) for b in bandwidths]
        _need(
            len(bw_list) >= 1 and all(np.isfinite(b) and b > 0.0 for b in bw_list),
            "bandwidths must be a non-empty sequence of finite positive numbers",
        )
        _need(_is_strict_int(min_anchor_support) and min_anchor_support >= 1, "min_anchor_support must be >= 1")
        _need(_is_strict_int(max_support_margin) and max_support_margin >= 0, "max_support_margin must be >= 0")
        if pca_components is not None:
            _need(_is_strict_int(pca_components) and pca_components >= 1, "pca_components must be >= 1")
        if permute_coords_seed is not None:
            _need(_is_strict_int(permute_coords_seed) and permute_coords_seed >= 0,
                  "permute_coords_seed must be an integer >= 0")

        self.target_genes: tuple[str, ...] = tuple(sorted({g.strip() for g in raw_tg}))
        self._gene_set: frozenset[str] = frozenset(self.target_genes)
        self.bandwidths: tuple[float, ...] = tuple(bw_list)
        self.min_anchor_support = int(min_anchor_support)
        self.max_support_margin = int(max_support_margin)
        self.row_center_by_gene = bool(row_center_by_gene)
        self.include_synonymous = bool(include_synonymous)
        self.standardize = bool(standardize)
        self.pca_components = pca_components
        self.permute_coords_seed = permute_coords_seed

        if isinstance(residue_coords, (str, Path)) or (
            isinstance(residue_coords, dict) and residue_coords.get("format") == "grm-rep-structure-3d-v1"
        ):
            sidecar = load_structure_sidecar(residue_coords)
            raw_coords: dict[str, Any] = {}
            for g, gdoc in sidecar["genes"].items():
                _need(isinstance(gdoc, dict), "structure sidecar gene entry must be a dict")
                cmap = gdoc.get("coords", {})
                _need(isinstance(cmap, dict), "structure sidecar coords must be a dict")
                raw_coords[g] = cmap
        else:
            _need(isinstance(residue_coords, dict), "residue_coords must be a dict or sidecar path")
            raw_coords = residue_coords

        parsed: dict[str, dict[int, tuple[float, float, float]]] = {}
        for g, cmap in raw_coords.items():
            if not isinstance(g, str) or g.strip() not in self._gene_set:
                continue
            gs = g.strip()
            _need(isinstance(cmap, dict), "gene residue_coords must map residue position to 3D coordinate")
            gene_coords: dict[int, tuple[float, float, float]] = {}
            for raw_pos, xyz in cmap.items():
                pos = int(raw_pos) if isinstance(raw_pos, str) and raw_pos.isdigit() else raw_pos
                _need(_is_strict_int(pos) and pos >= 1, "residue position must be integer >= 1")
                _need(isinstance(xyz, (list, tuple, np.ndarray)) and len(xyz) == 3,
                      "3D residue coordinate must have length 3")
                coords = tuple(float(v) for v in xyz)
                _need(all(np.isfinite(v) for v in coords), "3D residue coordinate values must be finite")
                gene_coords[int(pos)] = (coords[0], coords[1], coords[2])
            parsed[gs] = gene_coords

        if self.permute_coords_seed is not None:
            parsed = _permute_gene_residue_map(parsed, self.permute_coords_seed)
        self._coords: dict[str, dict[int, tuple[float, float, float]]] = parsed

        self.fitted_: bool = False
        self.anchors_: tuple[tuple[str, int], ...] = ()
        self._anchors_by_gene: dict[str, tuple[list[int], np.ndarray]] = {}
        self.feature_names_: tuple[str, ...] = ()
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None
        self.pca_center_: np.ndarray | None = None
        self.components_: np.ndarray | None = None

    def _extract_sites(self, iso: Sequence[dict[str, Any]]) -> dict[str, set[int]]:
        _need(isinstance(iso, (list, tuple)), "isolate variant list must be a list")
        by_gene: dict[str, set[int]] = {}
        for entry in iso:
            gene, _, pos_start, pos_end, kind = _parse_variant_entry(entry)
            if gene not in self._gene_set:
                continue
            if not self.include_synonymous and kind == "synonymous":
                continue
            if pos_start is None:
                continue
            g_coords = self._coords.get(gene)
            if not g_coords:
                continue
            span_end = pos_end if pos_end is not None else pos_start
            positions = range(pos_start, span_end + 1) if (span_end - pos_start <= 10) else (pos_start, span_end)
            for p in positions:
                if p in g_coords:
                    by_gene.setdefault(gene, set()).add(p)
        return by_gene

    def _raw_matrix(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        n = len(isolates)
        n_anchors = len(self.anchors_)
        n_bw = len(self.bandwidths)
        n_cols = n_anchors * n_bw
        X = np.zeros((n, n_cols), dtype=np.float64)
        if n_cols == 0:
            return X
        for row_i, iso in enumerate(isolates):
            by_gene = self._extract_sites(iso)
            for gene, positions in by_gene.items():
                if gene not in self._anchors_by_gene:
                    continue
                col_indices, anchor_xyz = self._anchors_by_gene[gene]
                g_coords = self._coords[gene]
                mut_xyz = np.asarray([g_coords[p] for p in sorted(positions)], dtype=np.float64)
                diff = mut_xyz[:, None, :] - anchor_xyz[None, :, :]
                sq_dist = np.sum(diff * diff, axis=2)
                for bi, bw in enumerate(self.bandwidths):
                    inv_two_bw2 = 1.0 / (2.0 * bw * bw)
                    k_mat = np.exp(-sq_dist * inv_two_bw2)
                    act = np.max(k_mat, axis=0)
                    if self.row_center_by_gene and act.shape[0] > 1:
                        act = act - float(np.mean(act))
                    for local_j, anchor_idx in enumerate(col_indices):
                        X[row_i, bi * n_anchors + anchor_idx] = float(act[local_j])
        return X

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "Spatial3DKernelEncoder":
        n_train = len(train_isolates)
        _need(n_train > 0, "Spatial3DKernelEncoder.fit requires at least one training isolate")
        site_counts: dict[tuple[str, int], int] = {}
        for iso in train_isolates:
            by_gene = self._extract_sites(iso)
            for g, positions in by_gene.items():
                for p in positions:
                    key = (g, p)
                    site_counts[key] = site_counts.get(key, 0) + 1
        hi = n_train - self.max_support_margin
        self.anchors_ = tuple(
            sorted(k for k, cnt in site_counts.items() if self.min_anchor_support <= cnt <= hi)
        )
        by_gene_idx: dict[str, list[int]] = {}
        by_gene_xyz: dict[str, list[tuple[float, float, float]]] = {}
        for idx, (g, p) in enumerate(self.anchors_):
            by_gene_idx.setdefault(g, []).append(idx)
            by_gene_xyz.setdefault(g, []).append(self._coords[g][p])
        self._anchors_by_gene = {
            g: (by_gene_idx[g], np.asarray(by_gene_xyz[g], dtype=np.float64))
            for g in sorted(by_gene_idx)
        }

        raw_names = [
            f"spatial_3d:bw_{bw:g}:{g}:{p}"
            for bw in self.bandwidths
            for g, p in self.anchors_
        ]
        raw = self._raw_matrix(train_isolates)
        if raw.shape[1] == 0:
            self.mean_ = np.zeros(0, dtype=np.float64)
            self.scale_ = np.zeros(0, dtype=np.float64)
            self.pca_center_ = None
            self.components_ = None
            self.feature_names_ = ()
            self.fitted_ = True
            return self

        if self.standardize:
            self.mean_, self.scale_ = _fit_standardizer(raw)
            Xs = _apply_standardizer(raw, self.mean_, self.scale_)
        else:
            self.mean_ = np.zeros(raw.shape[1], dtype=np.float64)
            self.scale_ = np.ones(raw.shape[1], dtype=np.float64)
            Xs = raw

        if self.pca_components is not None:
            self.pca_center_ = np.mean(Xs, axis=0, dtype=np.float64)
            self.components_ = _deterministic_pca_components(Xs, self.pca_components)
            self.feature_names_ = tuple(f"spatial_3d_pc_{i}" for i in range(self.components_.shape[0]))
        else:
            self.pca_center_ = None
            self.components_ = None
            self.feature_names_ = tuple(raw_names)

        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "Spatial3DKernelEncoder must be fitted before transform",
        )
        raw = self._raw_matrix(isolates)
        if raw.shape[1] == 0:
            return raw
        Xs = _apply_standardizer(raw, self.mean_, self.scale_) if self.standardize else raw
        if self.components_ is not None and self.pca_center_ is not None:
            out = (Xs - self.pca_center_) @ self.components_.T
        else:
            out = Xs
        return np.where(out == 0.0, 0.0, out)

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "Spatial3DKernelEncoder must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({
            "anchors": list(self.anchors_),
            "bandwidths": list(self.bandwidths),
            "feature_names": list(self.feature_names_),
            "row_center_by_gene": self.row_center_by_gene,
            "standardize": self.standardize,
            "pca_components": self.pca_components,
            "permute_coords_seed": self.permute_coords_seed,
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        if self.pca_center_ is not None:
            h.update(np.ascontiguousarray(self.pca_center_, dtype="<f8").tobytes())
        if self.components_ is not None:
            h.update(np.ascontiguousarray(self.components_, dtype="<f8").tobytes())
        return h.hexdigest()


def _parse_npy_v3_header(hdr_buf: io.BytesIO) -> tuple[tuple[int, ...], bool, np.dtype]:
    """Strictly parse a NumPy .npy format 3.0 header without private helpers.

    Supported subset (2D numeric arrays verified downstream):
    - Header length uint32 LE <= 10,000 bytes, exact body length present.
    - Terminal ASCII LF (0x0A) with ASCII space (0x20) padding only after `}`.
    - Exact Python dict literal containing keys {'descr', 'fortran_order', 'shape'},
      no duplicate keys, no escape sequences, no non-ASCII whitespace.
    - `fortran_order` strictly `True` or `False` followed by delimiter.
    - `shape` strict Python tuple of ASCII decimal non-negative integer literals
      (`0` or `[1-9][0-9]*`, rejecting leading zeros and non-ASCII digits),
      requiring a trailing comma on 1-tuples (rejecting bare `(1)`).
    """
    len_bytes = hdr_buf.read(4)
    if len(len_bytes) != 4:
        raise ValueError("truncated v3 header length")
    header_len = int.from_bytes(len_bytes, "little")
    if header_len == 0 or header_len > 10_000:
        raise ValueError("v3 header length out of bounds")
    raw_header = hdr_buf.read(header_len)
    if len(raw_header) != header_len:
        raise ValueError("truncated v3 header body")
    if not raw_header.endswith(b"\n"):
        raise ValueError("v3 header must end with terminal LF")
    # Per .npy v3 spec, only ASCII space (0x20) padding may appear before terminal LF.
    body_bytes = raw_header[:-1]
    pad_idx = len(body_bytes)
    while pad_idx > 0 and body_bytes[pad_idx - 1] == 0x20:
        pad_idx -= 1
    text = body_bytes[:pad_idx].decode("utf-8")
    n = len(text)
    if n < 2 or text[0] != "{" or text[-1] != "}":
        raise ValueError("invalid v3 header mapping")

    pos = 1

    def skip_ws() -> None:
        nonlocal pos
        while pos < n - 1 and text[pos] in " \t":
            pos += 1

    def read_str() -> str:
        nonlocal pos
        skip_ws()
        if pos >= n - 1 or text[pos] not in ("'", '"'):
            raise ValueError("expected quoted string in v3 header")
        quote = text[pos]
        pos += 1
        start = pos
        while pos < n - 1 and text[pos] != quote:
            if text[pos] == "\\":
                raise ValueError("escape sequences not permitted in v3 header strings")
            pos += 1
        if pos >= n - 1 or text[pos] != quote:
            raise ValueError("unterminated string in v3 header")
        val = text[start:pos]
        pos += 1
        return val

    def read_ascii_uint() -> int:
        nonlocal pos
        skip_ws()
        start = pos
        while pos < n - 1 and "0" <= text[pos] <= "9":
            pos += 1
        if pos == start:
            raise ValueError("expected ASCII decimal integer in v3 shape")
        tok = text[start:pos]
        if len(tok) > 1 and tok[0] == "0":
            raise ValueError("leading zeros are not valid Python integer literals in v3 shape")
        return int(tok)

    def read_shape() -> tuple[int, ...]:
        nonlocal pos
        skip_ws()
        if pos >= n - 1 or text[pos] != "(":
            raise ValueError("expected shape tuple in v3 header")
        pos += 1
        dims: list[int] = []
        skip_ws()
        if pos < n - 1 and text[pos] == ")":
            pos += 1
            return ()
        seen_comma = False
        while True:
            dims.append(read_ascii_uint())
            skip_ws()
            if pos >= n - 1:
                raise ValueError("unterminated shape tuple in v3 header")
            if text[pos] == ")":
                if len(dims) == 1 and not seen_comma:
                    raise ValueError("1-tuple in v3 shape requires a trailing comma")
                pos += 1
                break
            if text[pos] != ",":
                raise ValueError("expected comma or closing paren in v3 shape")
            seen_comma = True
            pos += 1
            skip_ws()
            if pos < n - 1 and text[pos] == ")":
                pos += 1
                break
        return tuple(dims)

    seen: dict[str, Any] = {}
    while True:
        skip_ws()
        if pos >= n - 1:
            break
        key = read_str()
        if key in seen:
            raise ValueError("duplicate key in v3 header")
        if key not in ("descr", "fortran_order", "shape"):
            raise ValueError("unexpected key in v3 header")
        skip_ws()
        if pos >= n - 1 or text[pos] != ":":
            raise ValueError("expected colon after key in v3 header")
        pos += 1
        skip_ws()
        if key == "descr":
            seen[key] = read_str()
        elif key == "fortran_order":
            if text.startswith("True", pos):
                seen[key] = True
                pos += 4
            elif text.startswith("False", pos):
                seen[key] = False
                pos += 5
            else:
                raise ValueError("invalid fortran_order value in v3 header")
        else:
            seen[key] = read_shape()
        skip_ws()
        if pos >= n - 1:
            break
        if text[pos] != ",":
            raise ValueError("expected comma between v3 header entries")
        pos += 1
        skip_ws()
        if pos >= n - 1:
            break

    if set(seen.keys()) != {"descr", "fortran_order", "shape"}:
        raise ValueError("missing required keys in v3 header")
    dtype = np_format.descr_to_dtype(seen["descr"])
    return seen["shape"], seen["fortran_order"], dtype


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
                shape, fortran_order, dtype = _parse_npy_v3_header(hdr_buf)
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


class SaProtAdapter(FoundationScoreAdapter):
    """Fold-safe adapter for precomputed structure-aware protein LM sidecars (Wave 9B Block 6).

    Enforces a validated `grm-rep-exposure-v1` audit record restricted to the
    `saprot` model family and inherits `FoundationScoreAdapter`'s strict sample
    alignment, fold-isolated mean imputation, standardization, deterministic
    sign-canonical PCA, snapshot isolation, and SHA-256 `state_fingerprint`.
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
        super().__init__(
            manifest_or_path,
            export_meta=export_meta,
            fold_doc=fold_doc,
            sample_order=sample_order,
            base_dir=base_dir,
            standardize=standardize,
            pca_components=pca_components,
            impute_missing=impute_missing,
        )
        if self.exposure_audit_["model_family"] != "saprot":
            raise AuditError("SaProtAdapter requires exposure_audit.model_family == 'saprot'")

    def clone_unfitted(self) -> "SaProtAdapter":
        obj = super().clone_unfitted()
        obj.__class__ = SaProtAdapter
        return obj

    def snapshot(self) -> "SaProtAdapter":
        obj = super().snapshot()
        obj.__class__ = SaProtAdapter
        return obj


# Canonical 20 amino-acid alphabet and standard physicochemical constants
# (substitution matrix scores, Kyte-Doolittle hydropathy, Zamyatnin side-chain
# volume, approximate net charge at physiological pH, and Grantham components).
_RESIDUE_ALPHABET: tuple[str, ...] = (
    "A", "R", "N", "D", "C", "Q", "E", "G", "H", "I",
    "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V",
)
_RESIDUE_INDEX: dict[str, int] = {aa: idx for idx, aa in enumerate(_RESIDUE_ALPHABET)}

_SUBSTITUTION_MATRIX: tuple[tuple[int, ...], ...] = (
    ( 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0),
    (-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3),
    (-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3),
    (-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3),
    ( 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1),
    (-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2),
    (-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2),
    ( 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3),
    (-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3),
    (-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3),
    (-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1),
    (-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2),
    (-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1),
    (-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1),
    (-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2),
    ( 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2),
    ( 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0),
    (-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3),
    (-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1),
    ( 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4),
)

_HYDROPATHY: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
_SIDECHAIN_VOLUME: dict[str, float] = {
    "A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1, "C": 108.5,
    "Q": 143.8, "E": 138.4, "G": 60.1, "H": 153.2, "I": 166.7,
    "L": 166.7, "K": 168.6, "M": 162.9, "F": 189.9, "P": 112.7,
    "S": 89.0, "T": 116.1, "W": 227.8, "Y": 193.6, "V": 140.0,
}
_NET_CHARGE: dict[str, float] = {
    "A": 0.0, "R": 1.0, "N": 0.0, "D": -1.0, "C": 0.0,
    "Q": 0.0, "E": -1.0, "G": 0.0, "H": 0.1, "I": 0.0,
    "L": 0.0, "K": 1.0, "M": 0.0, "F": 0.0, "P": 0.0,
    "S": 0.0, "T": 0.0, "W": 0.0, "Y": 0.0, "V": 0.0,
}
_GRANTHAM_COMPONENTS: dict[str, tuple[float, float, float]] = {
    "A": (0.00, 8.1, 31.0), "R": (0.65, 10.5, 124.0), "N": (1.33, 11.6, 56.0),
    "D": (1.38, 13.0, 54.0), "C": (2.75, 5.5, 55.0), "Q": (0.89, 10.5, 85.0),
    "E": (0.92, 12.3, 83.0), "G": (0.74, 9.0, 3.0), "H": (0.58, 10.4, 96.0),
    "I": (0.00, 5.2, 111.0), "L": (0.00, 4.9, 111.0), "K": (0.33, 11.3, 119.0),
    "M": (0.00, 5.7, 105.0), "F": (0.00, 5.2, 132.0), "P": (0.39, 8.0, 32.5),
    "S": (1.42, 9.2, 32.0), "T": (0.71, 8.6, 61.0), "W": (0.13, 5.4, 170.0),
    "Y": (0.20, 6.2, 136.0), "V": (0.00, 5.9, 84.0),
}
_HELIX_BREAKERS: frozenset[str] = frozenset({"P", "G"})
_AROMATIC_RESIDUES: frozenset[str] = frozenset({"F", "W", "Y", "H"})
_SINGLE_AA_SUB_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def substitution_biophysical_metrics(ref_residue: str, alt_residue: str) -> dict[str, float]:
    """Compute deterministic biophysical deltas for a single amino-acid substitution."""
    r = ref_residue.strip().upper()
    a = alt_residue.strip().upper()
    _need(r in _RESIDUE_INDEX and a in _RESIDUE_INDEX, "substitution residues must be canonical 20 amino acids")
    sub_score = float(_SUBSTITUTION_MATRIX[_RESIDUE_INDEX[r]][_RESIDUE_INDEX[a]])
    c1, p1, v1 = _GRANTHAM_COMPONENTS[r]
    c2, p2, v2 = _GRANTHAM_COMPONENTS[a]
    grantham = 50.723 * math.sqrt(
        1.833 * ((c1 - c2) ** 2) + 0.1018 * ((p1 - p2) ** 2) + 0.000399 * ((v1 - v2) ** 2)
    )
    hydro_delta = _HYDROPATHY[a] - _HYDROPATHY[r]
    vol_delta = _SIDECHAIN_VOLUME[a] - _SIDECHAIN_VOLUME[r]
    charge_delta = _NET_CHARGE[a] - _NET_CHARGE[r]
    helix_change = 1.0 if ((r in _HELIX_BREAKERS) != (a in _HELIX_BREAKERS)) else 0.0
    aromatic_change = 1.0 if ((r in _AROMATIC_RESIDUES) != (a in _AROMATIC_RESIDUES)) else 0.0
    return {
        "sub_score": sub_score,
        "grantham": grantham,
        "abs_hydro_delta": abs(hydro_delta),
        "abs_vol_delta": abs(vol_delta),
        "abs_charge_delta": abs(charge_delta),
        "helix_breaker_change": helix_change,
        "aromatic_change": aromatic_change,
    }


class BiophysicalVariantEncoder:
    """Fold-leak-free biophysical and predefined-region encoder for protein substitutions.

    Summarizes amino-acid substitutions per target gene and per caller-supplied
    functional region using continuous substitution scores, Grantham distance,
    hydropathy/volume/charge shifts, helix-breaker flags, region proximity, and
    an explicit `unseen_variant_count` channel (variants absent from training).
    All vocabularies and standardization statistics are fitted strictly on
    training isolates.
    """

    _LOCUS_CHANNELS: tuple[str, ...] = (
        "variant_count",
        "min_sub_score",
        "max_grantham",
        "max_abs_hydro_delta",
        "max_abs_vol_delta",
        "max_abs_charge_delta",
        "helix_breaker_count",
        "aromatic_change_count",
        "min_region_distance",
        "in_region_count",
    )
    _REGION_CHANNELS: tuple[str, ...] = (
        "variant_count",
        "min_sub_score",
        "max_grantham",
        "max_abs_charge_delta",
        "helix_breaker_count",
    )

    def __init__(
        self,
        *,
        target_genes: Iterable[str],
        regions: Iterable[dict[str, Any]] = (),
        standardize: bool = True,
        default_far_distance: float = 100.0,
    ) -> None:
        genes = sorted({g.strip() for g in target_genes if isinstance(g, str) and g.strip()})
        _need(bool(genes), "BiophysicalVariantEncoder requires non-empty target_genes")
        self.target_genes: tuple[str, ...] = tuple(genes)
        self._gene_set: frozenset[str] = frozenset(self.target_genes)
        self.standardize = bool(standardize)
        _need(
            isinstance(default_far_distance, (int, float))
            and not isinstance(default_far_distance, bool)
            and math.isfinite(default_far_distance)
            and default_far_distance > 0.0,
            "default_far_distance must be finite and positive",
        )
        self.default_far_distance = float(default_far_distance)

        parsed_regions: list[tuple[str, str, int, int]] = []
        seen_reg: set[tuple[str, str]] = set()
        for r_idx_in, reg in enumerate(regions):
            _need(isinstance(reg, dict), f"region spec {r_idx_in} must be a dict")
            gene = reg.get("gene")
            rname = reg.get("region")
            start = reg.get("start")
            end = reg.get("end")
            _need(isinstance(gene, str) and gene.strip() in self._gene_set, "region gene outside target_genes")
            _need(isinstance(rname, str) and bool(rname.strip()), "region name must be non-empty string")
            _need(_is_strict_int(start) and start >= 1, "region start must be integer >= 1")
            _need(_is_strict_int(end) and end >= start, "region end must be integer >= start")
            key = (gene.strip(), rname.strip())
            _need(key not in seen_reg, "duplicate region specification")
            seen_reg.add(key)
            parsed_regions.append((key[0], key[1], start, end))
        self.regions: tuple[tuple[str, str, int, int], ...] = tuple(sorted(parsed_regions))
        self._gene_index = {g: i for i, g in enumerate(self.target_genes)}
        self._regions_by_gene: dict[str, list[tuple[int, int, int]]] = {}
        for r_idx, (g, _, start, end) in enumerate(self.regions):
            self._regions_by_gene.setdefault(g, []).append((r_idx, start, end))

        def _enc_tok(s: str) -> str:
            return f"{len(s)}#{s}"

        names: list[str] = []
        for g in self.target_genes:
            eg = _enc_tok(g)
            for ch in self._LOCUS_CHANNELS:
                names.append(f"biophys:{eg}:{ch}")
        for g, rname, start, end in self.regions:
            eg = _enc_tok(g)
            er = _enc_tok(rname)
            for ch in self._REGION_CHANNELS:
                names.append(f"biophys_region:{eg}:{er}:{start}-{end}:{ch}")
        names.append("unseen_variant_count")
        _need(len(names) == len(set(names)), "duplicate biophysical feature names")
        self.feature_names_: tuple[str, ...] = tuple(names)

        self.fitted_: bool = False
        self.seen_variants_: frozenset[tuple[str, str]] = frozenset()
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None

    @staticmethod
    def _extract_substitution(entry: dict[str, Any]) -> tuple[str, str, int | None, str | None, str | None]:
        gene, change, pos_start, _pos_end, _kind = _parse_variant_entry(entry)
        ref_aa = entry.get("ref_aa")
        alt_aa = entry.get("alt_aa")
        if isinstance(ref_aa, str) and isinstance(alt_aa, str):
            r, a = ref_aa.strip().upper(), alt_aa.strip().upper()
            if r in _RESIDUE_INDEX and a in _RESIDUE_INDEX:
                return gene, change, pos_start, r, a
        match = _SINGLE_AA_SUB_RE.match(change)
        if match is not None:
            r, pos_str, a = match.group(1), match.group(2), match.group(3)
            if r in _RESIDUE_INDEX and a in _RESIDUE_INDEX:
                parsed_pos = pos_start if pos_start is not None else int(pos_str)
                return gene, change, parsed_pos, r, a
        return gene, change, pos_start, None, None

    def _raw_matrix(
        self,
        isolates: Sequence[Sequence[dict[str, Any]]],
        seen_vocab: frozenset[tuple[str, str]],
    ) -> np.ndarray:
        n = len(isolates)
        n_g_ch = len(self._LOCUS_CHANNELS)
        n_r_ch = len(self._REGION_CHANNELS)
        reg_base = len(self.target_genes) * n_g_ch
        unseen_col = len(self.feature_names_) - 1
        X = np.zeros((n, len(self.feature_names_)), dtype=np.float64)
        for gi in range(len(self.target_genes)):
            X[:, gi * n_g_ch + 8] = self.default_far_distance

        for row_i, iso in enumerate(isolates):
            _need(isinstance(iso, (list, tuple)), f"isolate {row_i} of {n} variant list must be a list")
            seen_in_row: set[tuple[str, str]] = set()
            gene_has_sub = [False] * len(self.target_genes)
            reg_has_sub = [False] * len(self.regions)
            for entry in iso:
                gene, change, pos, ref_aa, alt_aa = self._extract_substitution(entry)
                if gene not in self._gene_set:
                    continue
                pair = (gene, change)
                if pair in seen_in_row:
                    continue
                seen_in_row.add(pair)
                if pair not in seen_vocab:
                    X[row_i, unseen_col] += 1.0
                if ref_aa is None or alt_aa is None:
                    continue
                metrics = substitution_biophysical_metrics(ref_aa, alt_aa)
                gi = self._gene_index[gene]
                g_off = gi * n_g_ch
                X[row_i, g_off + 0] += 1.0
                if not gene_has_sub[gi]:
                    X[row_i, g_off + 1] = metrics["sub_score"]
                    gene_has_sub[gi] = True
                else:
                    X[row_i, g_off + 1] = min(X[row_i, g_off + 1], metrics["sub_score"])
                X[row_i, g_off + 2] = max(X[row_i, g_off + 2], metrics["grantham"])
                X[row_i, g_off + 3] = max(X[row_i, g_off + 3], metrics["abs_hydro_delta"])
                X[row_i, g_off + 4] = max(X[row_i, g_off + 4], metrics["abs_vol_delta"])
                X[row_i, g_off + 5] = max(X[row_i, g_off + 5], metrics["abs_charge_delta"])
                X[row_i, g_off + 6] += metrics["helix_breaker_change"]
                X[row_i, g_off + 7] += metrics["aromatic_change"]

                if pos is not None and gene in self._regions_by_gene:
                    min_dist = self.default_far_distance
                    in_any = False
                    for r_idx, r_start, r_end in self._regions_by_gene[gene]:
                        if r_start <= pos <= r_end:
                            dist = 0.0
                            in_any = True
                            r_off = reg_base + r_idx * n_r_ch
                            X[row_i, r_off + 0] += 1.0
                            if not reg_has_sub[r_idx]:
                                X[row_i, r_off + 1] = metrics["sub_score"]
                                reg_has_sub[r_idx] = True
                            else:
                                X[row_i, r_off + 1] = min(X[row_i, r_off + 1], metrics["sub_score"])
                            X[row_i, r_off + 2] = max(X[row_i, r_off + 2], metrics["grantham"])
                            X[row_i, r_off + 3] = max(X[row_i, r_off + 3], metrics["abs_charge_delta"])
                            X[row_i, r_off + 4] += metrics["helix_breaker_change"]
                        else:
                            dist = float(min(abs(pos - r_start), abs(pos - r_end)))
                        if dist < min_dist:
                            min_dist = dist
                    X[row_i, g_off + 8] = min(X[row_i, g_off + 8], min_dist)
                    if in_any:
                        X[row_i, g_off + 9] += 1.0
        return X

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "BiophysicalVariantEncoder":
        _need(len(train_isolates) > 0, "BiophysicalVariantEncoder.fit requires at least one training isolate")
        seen: set[tuple[str, str]] = set()
        for row_i, iso in enumerate(train_isolates):
            _need(isinstance(iso, (list, tuple)), f"isolate {row_i} variant list must be a list")
            for entry in iso:
                gene, change, _pos, _r, _a = self._extract_substitution(entry)
                if gene in self._gene_set:
                    seen.add((gene, change))
        self.seen_variants_ = frozenset(seen)
        raw = self._raw_matrix(train_isolates, self.seen_variants_)
        if self.standardize:
            self.mean_, self.scale_ = _fit_standardizer(raw)
        else:
            self.mean_ = np.zeros(raw.shape[1], dtype=np.float64)
            self.scale_ = np.ones(raw.shape[1], dtype=np.float64)
        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "BiophysicalVariantEncoder must be fitted before transform",
        )
        raw = self._raw_matrix(isolates, self.seen_variants_)
        if not self.standardize:
            return raw
        return _apply_standardizer(raw, self.mean_, self.scale_)

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "BiophysicalVariantEncoder must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({
            "format": "biophysical-variant-encoder-v2",
            "target_genes": list(self.target_genes),
            "regions": [
                {"gene": g, "region": rname, "start": start, "end": end}
                for g, rname, start, end in self.regions
            ],
            "feature_names": list(self.feature_names_),
            "standardize": self.standardize,
            "default_far_distance": self.default_far_distance,
            "seen_variants": sorted(list(pair) for pair in self.seen_variants_),
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()
