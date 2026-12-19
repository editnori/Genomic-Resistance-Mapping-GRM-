"""Coordinate-free biophysical lemma encoder and Fold-0 Gate K1 verification (Wave 13A Track 1).

Implements:
- Zero-dependency physicochemical amino-acid property tables (`AA_VOLUME`,
  `AA_HYDROPATHY`, `AA_CHARGE`, `AA_HBOND_CAP`, `AA_AROMATIC`) and the full
  symmetric `BLOSUM_62` substitution matrix (`blosum62_score`).
- `CleanNonSynGeneEncoder`: strictly synonymous-free per-gene non-synonymous
  and truncating loss-of-function (LoF) presence/count baseline encoder.
- `LeanBiophysicalLemmaEncoder`: 18 compact, Lipschitz-bounded (`[0, 1]` or
  `[-1, 1]` via `tanh` / clipping) coordinate-free mechanistic lemmas combining
  wild-type 3D structural context (`grm-rep-structure-3d-v1`), amino-acid
  chemistry, and optional per-residue PLM delta-LLR tables (`esm2`, `saprot`),
  with fold-isolated standardization and matched coordinate/row-permuted null
  controls.
- Pure-NumPy statistical verification utilities:
  - `compute_domain_auc`: cross-validated Ben-David Domain-AUC.
  - `select_short_basis_lemmas`: strictly fold-isolated nested inner-CV
    backward-pruning short-basis selector.
  - `evaluate_gate_k1_residual_signal`: double-sealed Fold-0 Gate K1 orthogonal
    partial correlation test with cluster-bootstrap two-sided `p`-values and
    Benjamini-Hochberg FDR `q`-values.
"""

from __future__ import annotations

import hashlib
import importlib.util
import math
import re
import sys
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np


def _load_features():
    key = "grm_point_mutations.features"
    if key in sys.modules:
        return sys.modules[key]
    path = Path(__file__).resolve().parent / "features.py"
    spec = importlib.util.spec_from_file_location(key, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[key] = module
    spec.loader.exec_module(module)
    return module


FT = _load_features()
FeatureError = FT.FeatureError
_need = FT._need
_is_strict_int = FT._is_strict_int
_canonical_json_bytes = FT._canonical_json_bytes
_fit_standardizer = FT._fit_standardizer
_apply_standardizer = FT._apply_standardizer
_deterministic_pca_components = FT._deterministic_pca_components
load_structure_sidecar = FT.load_structure_sidecar


# --------------------------------------------------------- Physicochemical tables (pure stdlib)


STANDARD_AMINO_ACIDS: tuple[str, ...] = (
    "A", "R", "N", "D", "C", "Q", "E", "G", "H", "I",
    "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V",
)
_AA_SET: frozenset[str] = frozenset(STANDARD_AMINO_ACIDS)

# Zamyatnin (1972) amino-acid residue volumes (cubic Angstroms).
AA_VOLUME: dict[str, float] = {
    "G": 60.1,
    "A": 88.6,
    "S": 89.0,
    "C": 108.5,
    "D": 111.1,
    "P": 112.7,
    "N": 114.1,
    "T": 116.1,
    "E": 138.4,
    "V": 140.0,
    "Q": 143.8,
    "H": 153.2,
    "M": 162.9,
    "I": 166.7,
    "L": 166.7,
    "K": 168.6,
    "R": 173.4,
    "F": 189.9,
    "Y": 193.6,
    "W": 227.8,
}

# Kyte-Doolittle (1982) hydropathy index (range [-4.5, +4.5]).
AA_HYDROPATHY: dict[str, float] = {
    "I": 4.5,
    "V": 4.2,
    "L": 3.8,
    "F": 2.8,
    "C": 2.5,
    "M": 1.9,
    "A": 1.8,
    "G": -0.4,
    "T": -0.7,
    "S": -0.8,
    "W": -0.9,
    "Y": -1.3,
    "P": -1.6,
    "H": -3.2,
    "E": -3.5,
    "Q": -3.5,
    "D": -3.5,
    "N": -3.5,
    "K": -3.9,
    "R": -4.5,
}

# Physiological pH 7.4 formal side-chain charge.
AA_CHARGE: dict[str, float] = {
    "R": 1.0,
    "K": 1.0,
    "H": 0.1,
    "D": -1.0,
    "E": -1.0,
    "A": 0.0,
    "N": 0.0,
    "C": 0.0,
    "Q": 0.0,
    "G": 0.0,
    "I": 0.0,
    "L": 0.0,
    "M": 0.0,
    "F": 0.0,
    "P": 0.0,
    "S": 0.0,
    "T": 0.0,
    "W": 0.0,
    "Y": 0.0,
    "V": 0.0,
}

# Side-chain hydrogen-bond donor+acceptor capacity (bounded in [0.0, 3.0]).
AA_HBOND_CAP: dict[str, float] = {
    "R": 3.0,
    "K": 3.0,
    "N": 3.0,
    "Q": 3.0,
    "D": 2.0,
    "E": 2.0,
    "H": 2.0,
    "S": 2.0,
    "T": 2.0,
    "Y": 2.0,
    "W": 1.0,
    "C": 1.0,
    "M": 0.0,
    "A": 0.0,
    "V": 0.0,
    "I": 0.0,
    "L": 0.0,
    "F": 0.0,
    "P": 0.0,
    "G": 0.0,
}

# Side-chain aromatic ring indicator ({0.0, 1.0}).
AA_AROMATIC: dict[str, float] = {
    "F": 1.0,
    "W": 1.0,
    "Y": 1.0,
    "H": 1.0,
    "A": 0.0,
    "R": 0.0,
    "N": 0.0,
    "D": 0.0,
    "C": 0.0,
    "Q": 0.0,
    "E": 0.0,
    "G": 0.0,
    "I": 0.0,
    "L": 0.0,
    "K": 0.0,
    "M": 0.0,
    "P": 0.0,
    "S": 0.0,
    "T": 0.0,
    "V": 0.0,
}

# Standard NCBI substitution matrix table in STANDARD_AMINO_ACIDS order.
_BLOSUM_TABLE: tuple[tuple[int, ...], ...] = (
    ( 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0),  # A
    (-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3),  # R
    (-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3),  # N
    (-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3),  # D
    ( 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1),  # C
    (-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2),  # Q
    (-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2),  # E
    ( 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3),  # G
    (-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3),  # H
    (-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3),  # I
    (-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1),  # L
    (-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2),  # K
    (-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1),  # M
    (-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1),  # F
    (-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2),  # P
    ( 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2),  # S
    ( 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0),  # T
    (-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3),  # W
    (-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1),  # Y
    ( 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4),  # V
)

BLOSUM_62: dict[tuple[str, str], int] = {
    (aa_a, aa_b): int(_BLOSUM_TABLE[i][j])
    for i, aa_a in enumerate(STANDARD_AMINO_ACIDS)
    for j, aa_b in enumerate(STANDARD_AMINO_ACIDS)
}

_THREE_TO_ONE: dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "TER": "*",
    "STOP": "*",
}

_LOF_KINDS: frozenset[str] = frozenset({
    "nonsense",
    "stop_gained",
    "frameshift",
    "start_lost",
    "stop_lost",
    "truncating",
    "lof",
})

_INDEL_KINDS: frozenset[str] = frozenset({
    "indel",
    "inframe_indel",
    "inframe_insertion",
    "inframe_deletion",
})

_ONE_LETTER_SUB_RE = re.compile(r"^(?:p\.)?([A-Za-z])([0-9]+)([A-Za-z*])$")
_THREE_LETTER_SUB_RE = re.compile(r"^(?:p\.)?([A-Za-z]{3})([0-9]+)([A-Za-z]{3}|\*)$")

LEMMA_NAMES: tuple[str, ...] = (
    "active_site_steric_clash",
    "active_site_vol_abs_shift",
    "active_site_charge_flip",
    "active_site_hbond_loss",
    "active_site_hydro_shift",
    "active_site_aromatic_disrupt",
    "active_site_blosum_severity",
    "active_site_saprot_escape",
    "buried_core_hydro_vol",
    "buried_charge_intro",
    "buried_pro_gly_breaker",
    "buried_blosum_severity",
    "buried_esm2_lof",
    "packing_esm2_destab",
    "rigid_pocket_saprot",
    "pocket_vs_fold_quotient",
    "unified_lof_envelope",
    "exposed_pocket_escape",
)

SIGNED_LEMMA_INDICES: frozenset[int] = frozenset({15})  # pocket_vs_fold_quotient in [-1, 1]


def _normalize_aa(code: Any) -> str | None:
    """Normalize a 1-letter or 3-letter amino-acid or stop token."""
    if not isinstance(code, str):
        return None
    tok = code.strip().upper()
    if not tok:
        return None
    if tok in _AA_SET or tok == "*":
        return tok
    if tok in _THREE_TO_ONE:
        return _THREE_TO_ONE[tok]
    return None


def blosum62_score(wt: str, mut: str) -> float:
    """Return symmetric substitution score for standard amino-acid pair `(wt, mut)`."""
    a = _normalize_aa(wt)
    b = _normalize_aa(mut)
    if a is None or b is None:
        return 0.0
    val = BLOSUM_62.get((a, b))
    return float(val) if val is not None else 0.0


def _parse_biophysical_variant(
    entry: Any,
) -> tuple[str, str, int | None, int | None, str | None, str | None, str | None, bool, bool]:
    """Parse one isolate variant dict into normalized fields.

    Accepts both Track B variant dicts (`gene`, `change`, `pos`/`pos_start`, `kind`)
    and residue-substitution dicts (`gene`, `ref`/`wt`, `alt`/`mut`, `pos`/`pos_start`, `kind`).

    Returns `(gene, key_change, pos_start, pos_end, kind, wt_aa, mut_aa, is_synonymous, is_trunc_lof)`.
    """
    _need(isinstance(entry, dict), "variant entry must be a dict")
    gene = entry.get("gene")
    _need(isinstance(gene, str) and bool(gene.strip()), "variant entry requires non-empty string 'gene'")
    gene = gene.strip()

    raw_change = entry.get("change")
    change: str | None = None
    if raw_change is not None:
        _need(isinstance(raw_change, str) and bool(raw_change.strip()), "variant 'change' must be a non-empty string")
        change = raw_change.strip()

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

    raw_wt = entry.get("ref", entry.get("wt"))
    raw_mut = entry.get("alt", entry.get("mut"))
    wt_aa = _normalize_aa(raw_wt) if raw_wt is not None else None
    mut_aa = _normalize_aa(raw_mut) if raw_mut is not None else None

    if change is not None and (wt_aa is None or mut_aa is None or pos_start is None):
        m_one = _ONE_LETTER_SUB_RE.match(change)
        if m_one is not None:
            cand_wt = _normalize_aa(m_one.group(1))
            cand_pos = int(m_one.group(2))
            cand_mut = _normalize_aa(m_one.group(3))
            if wt_aa is None and cand_wt is not None:
                wt_aa = cand_wt
            if mut_aa is None and cand_mut is not None:
                mut_aa = cand_mut
            if pos_start is None and cand_pos >= 1:
                pos_start = cand_pos
                pos_end = cand_pos
        else:
            m_three = _THREE_LETTER_SUB_RE.match(change)
            if m_three is not None:
                cand_wt = _normalize_aa(m_three.group(1))
                cand_pos = int(m_three.group(2))
                cand_mut = _normalize_aa(m_three.group(3))
                if wt_aa is None and cand_wt is not None:
                    wt_aa = cand_wt
                if mut_aa is None and cand_mut is not None:
                    mut_aa = cand_mut
                if pos_start is None and cand_pos >= 1:
                    pos_start = cand_pos
                    pos_end = cand_pos

    is_trunc_lof = (
        (kind in _LOF_KINDS)
        or (mut_aa == "*")
        or (
            change is not None
            and kind != "synonymous"
            and (change.endswith("*") or change.lower().endswith("fs") or change.lower().endswith("ter"))
        )
    )
    is_synonymous = (kind == "synonymous") or (
        wt_aa is not None
        and mut_aa is not None
        and wt_aa == mut_aa
        and not is_trunc_lof
        and kind not in _INDEL_KINDS
    )

    if change is None:
        _need(
            pos_start is not None or wt_aa is not None or mut_aa is not None or kind is not None,
            "variant entry requires 'change' or position/allele/kind metadata",
        )
        key_change = f"{wt_aa or '?'}:{pos_start or 0}:{mut_aa or '?'}:{kind or 'var'}"
    else:
        key_change = change

    return gene, key_change, pos_start, pos_end, kind, wt_aa, mut_aa, is_synonymous, is_trunc_lof


# --------------------------------------------------------- CleanNonSynGeneEncoder


class CleanNonSynGeneEncoder:
    """Strictly synonymous-free per-gene non-synonymous and LoF burden encoder.

    Emits `has_nonsyn`, `has_lof_trunc`, and optionally `nonsyn_count` and
    `lof_trunc_count` per target gene while unconditionally dropping synonymous
    substitutions. Fit statistics (when `standardize=True`) are estimated
    strictly on training isolates.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
        *,
        include_counts: bool = True,
        standardize: bool = False,
    ) -> None:
        _need(
            not isinstance(target_genes, (str, bytes, dict)),
            "CleanNonSynGeneEncoder target_genes must be a sequence of gene names",
        )
        raw_tg = list(target_genes)
        _need(
            bool(raw_tg) and all(isinstance(g, str) and bool(g.strip()) for g in raw_tg),
            "CleanNonSynGeneEncoder requires non-empty target_genes strings",
        )
        self.target_genes: tuple[str, ...] = tuple(sorted({g.strip() for g in raw_tg}))
        self._gene_set: frozenset[str] = frozenset(self.target_genes)
        self._gene_index: dict[str, int] = {g: i for i, g in enumerate(self.target_genes)}
        self.include_counts = bool(include_counts)
        self.standardize = bool(standardize)

        metrics = ("has_nonsyn", "has_lof_trunc", "nonsyn_count", "lof_trunc_count") if self.include_counts else (
            "has_nonsyn", "has_lof_trunc"
        )
        self._metrics: tuple[str, ...] = metrics
        self.feature_names_: tuple[str, ...] = tuple(
            f"clean_nonsyn:{g}:{m}" for g in self.target_genes for m in metrics
        )
        self.fitted_: bool = False
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None

    def _raw_matrix(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        n = len(isolates)
        stride = len(self._metrics)
        X = np.zeros((n, len(self.feature_names_)), dtype=np.float64)
        for row_i, iso in enumerate(isolates):
            _need(isinstance(iso, (list, tuple)), f"isolate {row_i} of {n} variant list must be a list")
            nonsyn_seen: dict[str, set[str]] = {}
            lof_seen: dict[str, set[str]] = {}
            for entry in iso:
                gene, key_change, _, _, _, _, _, is_syn, is_lof = _parse_biophysical_variant(entry)
                if gene not in self._gene_set or is_syn:
                    continue
                nonsyn_seen.setdefault(gene, set()).add(key_change)
                if is_lof:
                    lof_seen.setdefault(gene, set()).add(key_change)
            for g, gi in self._gene_index.items():
                base = gi * stride
                ns_cnt = len(nonsyn_seen.get(g, ()))
                lf_cnt = len(lof_seen.get(g, ()))
                X[row_i, base + 0] = 1.0 if ns_cnt > 0 else 0.0
                X[row_i, base + 1] = 1.0 if lf_cnt > 0 else 0.0
                if self.include_counts:
                    X[row_i, base + 2] = float(ns_cnt)
                    X[row_i, base + 3] = float(lf_cnt)
        return X

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "CleanNonSynGeneEncoder":
        _need(len(train_isolates) > 0, "CleanNonSynGeneEncoder.fit requires at least one training isolate")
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
            "CleanNonSynGeneEncoder must be fitted before transform",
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
            "CleanNonSynGeneEncoder must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({
            "feature_names": list(self.feature_names_),
            "include_counts": self.include_counts,
            "standardize": self.standardize,
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        return h.hexdigest()


# --------------------------------------------------------- LeanBiophysicalLemmaEncoder


def _clamp_finite_dllr(val: float) -> float:
    """Bound finite PLM delta-LLR values to prevent overflow in differences."""
    if not math.isfinite(val):
        return 0.0
    if val > 1e6:
        return 1e6
    if val < -1e6:
        return -1e6
    return float(val)


def compute_variant_lemmas(
    *,
    wt: str | None,
    mut: str | None,
    d_lig: float,
    rsa: float,
    contact_density: float,
    plddt: float,
    esm2_dllr: float = 0.0,
    saprot_dllr: float = 0.0,
    is_trunc_lof: bool = False,
) -> np.ndarray:
    """Compute the 18 Lipschitz-bounded biophysical lemmas for a single variant.

    Lemmas 1..15, 17, 18 are strictly bounded in `[0.0, 1.0]`.
    Lemma 16 (`pocket_vs_fold_quotient`) is strictly bounded in `[-1.0, 1.0]`.
    """
    d_lig_c = max(0.0, float(d_lig)) if math.isfinite(d_lig) else 30.0
    rsa_c = min(1.0, max(0.0, float(rsa))) if math.isfinite(rsa) else 0.5
    cd_c = max(0.0, float(contact_density)) if math.isfinite(contact_density) else 0.0
    plddt_c = min(100.0, max(0.0, float(plddt))) if math.isfinite(plddt) else 80.0
    esm2_c = _clamp_finite_dllr(float(esm2_dllr))
    saprot_c = _clamp_finite_dllr(float(saprot_dllr))

    wt_n = _normalize_aa(wt)
    mut_n = _normalize_aa(mut)
    if wt_n in _AA_SET and mut_n in _AA_SET:
        d_vol = AA_VOLUME[mut_n] - AA_VOLUME[wt_n]
        d_hydro = AA_HYDROPATHY[mut_n] - AA_HYDROPATHY[wt_n]
        q_wt = AA_CHARGE[wt_n]
        q_mut = AA_CHARGE[mut_n]
        d_charge = q_mut - q_wt
        d_hbond = AA_HBOND_CAP[mut_n] - AA_HBOND_CAP[wt_n]
        d_arom = AA_AROMATIC[mut_n] - AA_AROMATIC[wt_n]
        b_score = blosum62_score(wt_n, mut_n)
        pro_gly = 1.0 if (mut_n in {"P", "G"} or wt_n == "P") else 0.0
    else:
        d_vol = 0.0
        d_hydro = 0.0
        q_wt = 0.0
        q_mut = 0.0
        d_charge = 0.0
        d_hbond = 0.0
        d_arom = 0.0
        b_score = 0.0
        pro_gly = 0.0

    prox_6 = math.exp(-d_lig_c / 6.0)
    prox_8 = math.exp(-d_lig_c / 8.0)
    burial = 1.0 - rsa_c
    lof_flag = 1.0 if is_trunc_lof else 0.0

    l_steric_clash = prox_6 * math.tanh(max(0.0, d_vol) / 60.0)
    l_vol_abs_shift = prox_6 * math.tanh(abs(d_vol) / 60.0)
    l_charge_flip = prox_6 * math.tanh(abs(d_charge) / 1.5)
    l_hbond_loss = prox_6 * min(1.0, max(0.0, -d_hbond) / 3.0)
    l_hydro_shift = prox_6 * math.tanh(abs(d_hydro) / 4.5)
    l_aromatic_disrupt = prox_6 * min(1.0, abs(d_arom))
    l_active_blosum = prox_6 * math.tanh(max(0.0, -b_score) / 4.0)
    l_active_saprot = prox_6 * math.tanh(max(0.0, -saprot_c) / 5.0)
    l_buried_hydro_vol = burial * math.tanh((abs(d_hydro) / 4.5 + abs(d_vol) / 100.0) / 2.0)
    l_buried_charge_intro = burial * min(1.0, max(0.0, abs(q_mut) - abs(q_wt)))
    l_buried_pro_gly = burial * pro_gly
    l_buried_blosum = burial * math.tanh(max(0.0, -b_score) / 4.0)
    l_buried_esm2_lof = burial * math.tanh(max(0.0, -esm2_c) / 5.0)
    l_packing_esm2_destab = math.tanh(cd_c / 20.0) * math.tanh(max(0.0, -esm2_c) / 5.0)
    l_rigid_pocket_saprot = (plddt_c / 100.0) * prox_8 * math.tanh(max(0.0, -saprot_c) / 5.0)
    l_pocket_vs_fold = prox_8 * math.tanh((esm2_c - saprot_c) / 4.0)
    l_unified_lof = max(lof_flag, l_buried_esm2_lof, l_buried_hydro_vol)
    l_exposed_pocket_escape = rsa_c * prox_6 * math.tanh(
        (abs(d_vol) / 60.0 + abs(d_charge) / 1.5 + max(0.0, -saprot_c) / 5.0) / 3.0
    )

    out = np.array(
        [
            l_steric_clash,
            l_vol_abs_shift,
            l_charge_flip,
            l_hbond_loss,
            l_hydro_shift,
            l_aromatic_disrupt,
            l_active_blosum,
            l_active_saprot,
            l_buried_hydro_vol,
            l_buried_charge_intro,
            l_buried_pro_gly,
            l_buried_blosum,
            l_buried_esm2_lof,
            l_packing_esm2_destab,
            l_rigid_pocket_saprot,
            l_pocket_vs_fold,
            l_unified_lof,
            l_exposed_pocket_escape,
        ],
        dtype=np.float64,
    )
    return np.where(out == 0.0, 0.0, out)


def _parse_plm_table(
    raw_table: dict[str, Any] | None,
    gene_set: frozenset[str],
    label: str,
) -> dict[str, dict[int, dict[str, float]]]:
    """Normalize per-gene PLM delta-LLR table into `gene -> pos -> mut_aa -> float`.

    Accepts either:
    - `{gene: {(pos, mut_aa): dllr}}`
    - `{gene: {pos_or_str: {mut_aa: dllr}}}`
    """
    if raw_table is None:
        return {}
    _need(isinstance(raw_table, dict), f"{label} table must be a dict or None")
    out: dict[str, dict[int, dict[str, float]]] = {}
    for g, gmap in raw_table.items():
        if not isinstance(g, str) or g.strip() not in gene_set:
            continue
        gs = g.strip()
        _need(isinstance(gmap, dict), f"{label} gene table must be a dict")
        pos_dict: dict[int, dict[str, float]] = {}
        for k, v in gmap.items():
            if isinstance(k, (tuple, list)) and len(k) == 2:
                raw_pos, raw_mut = k
                pos = int(raw_pos) if isinstance(raw_pos, str) and raw_pos.isdigit() else raw_pos
                _need(_is_strict_int(pos) and pos >= 1, f"{label} residue position must be integer >= 1")
                mut_n = _normalize_aa(raw_mut)
                _need(mut_n is not None, f"{label} mutant amino acid token is invalid")
                _need(
                    isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v)),
                    f"{label} delta-LLR value must be finite",
                )
                pos_dict.setdefault(int(pos), {})[mut_n] = float(v)
            else:
                pos = int(k) if isinstance(k, str) and k.isdigit() else k
                _need(_is_strict_int(pos) and pos >= 1, f"{label} residue position must be integer >= 1")
                _need(isinstance(v, dict), f"{label} per-position map must be a dict")
                inner: dict[str, float] = pos_dict.setdefault(int(pos), {})
                for raw_mut, dllr in v.items():
                    mut_n = _normalize_aa(raw_mut)
                    _need(mut_n is not None, f"{label} mutant amino acid token is invalid")
                    _need(
                        isinstance(dllr, (int, float)) and not isinstance(dllr, bool) and math.isfinite(float(dllr)),
                        f"{label} delta-LLR value must be finite",
                    )
                    inner[mut_n] = float(dllr)
        out[gs] = pos_dict
    return out


def _permute_joint_residue_tables(
    profiles: dict[str, dict[int, dict[str, float]]],
    esm2_table: dict[str, dict[int, dict[str, float]]],
    saprot_table: dict[str, dict[int, dict[str, float]]],
    genes: Sequence[str],
    seed: int,
) -> tuple[
    dict[str, dict[int, dict[str, float]]],
    dict[str, dict[int, dict[str, float]]],
    dict[str, dict[int, dict[str, float]]],
]:
    """Deterministically permute structural and PLM residue annotations together inside each gene."""
    out_prof: dict[str, dict[int, dict[str, float]]] = {}
    out_esm2: dict[str, dict[int, dict[str, float]]] = {}
    out_saprot: dict[str, dict[int, dict[str, float]]] = {}
    for gene in sorted(genes):
        p_map = profiles.get(gene, {})
        e_map = esm2_table.get(gene, {})
        s_map = saprot_table.get(gene, {})
        positions = sorted(set(p_map.keys()) | set(e_map.keys()) | set(s_map.keys()))
        if len(positions) <= 1:
            if p_map:
                out_prof[gene] = dict(p_map)
            if e_map:
                out_esm2[gene] = dict(e_map)
            if s_map:
                out_saprot[gene] = dict(s_map)
            continue
        gene_hash = hashlib.sha256(f"{seed}:{gene}".encode("utf-8")).digest()
        sub_seed = int.from_bytes(gene_hash[:8], "little")
        rng = np.random.default_rng(sub_seed)
        perm_idx = rng.permutation(len(positions))
        gp: dict[int, dict[str, float]] = {}
        ge: dict[int, dict[str, float]] = {}
        gs: dict[int, dict[str, float]] = {}
        for i, pos in enumerate(positions):
            src_pos = positions[int(perm_idx[i])]
            if src_pos in p_map:
                gp[pos] = p_map[src_pos]
            if src_pos in e_map:
                ge[pos] = e_map[src_pos]
            if src_pos in s_map:
                gs[pos] = s_map[src_pos]
        if gp:
            out_prof[gene] = gp
        if ge:
            out_esm2[gene] = ge
        if gs:
            out_saprot[gene] = gs
    return out_prof, out_esm2, out_saprot


class LeanBiophysicalLemmaEncoder:
    """Coordinate-free 18-lemma biophysical encoder with fold-isolated scaling and null controls.

    Integrates directly with GRM's `grm-rep-structure-3d-v1` structure sidecar
    schema and per-isolate variant dicts. Optional per-gene `(pos, mut_aa)`
    `esm2` and `saprot` wild-type marginal delta-LLR tables default cleanly to
    `0.0` when omitted.
    """

    def __init__(
        self,
        target_genes: Iterable[str],
        structure_profiles: dict[str, Any] | str | Path | None = None,
        *,
        esm2_dllr_table: dict[str, Any] | None = None,
        saprot_dllr_table: dict[str, Any] | None = None,
        aggregation: str = "max",
        per_gene: bool = False,
        default_ligand_dist: float = 30.0,
        default_rsa: float = 0.50,
        default_contact_density: float = 0.0,
        default_plddt: float = 80.0,
        standardize: bool = True,
        permute_coords_seed: int | None = None,
        permute_rows_seed: int | None = None,
    ) -> None:
        _need(
            not isinstance(target_genes, (str, bytes, dict)),
            "LeanBiophysicalLemmaEncoder target_genes must be a sequence of gene names",
        )
        raw_tg = list(target_genes)
        _need(
            bool(raw_tg) and all(isinstance(g, str) and bool(g.strip()) for g in raw_tg),
            "LeanBiophysicalLemmaEncoder requires non-empty target_genes strings",
        )
        _need(aggregation in ("max", "clipped_sum"), "aggregation must be 'max' or 'clipped_sum'")
        _need(
            isinstance(default_ligand_dist, (int, float))
            and not isinstance(default_ligand_dist, bool)
            and math.isfinite(float(default_ligand_dist))
            and float(default_ligand_dist) >= 0.0,
            "default_ligand_dist must be finite and >= 0",
        )
        _need(
            isinstance(default_rsa, (int, float))
            and not isinstance(default_rsa, bool)
            and 0.0 <= float(default_rsa) <= 1.0,
            "default_rsa must be in [0, 1]",
        )
        _need(
            isinstance(default_contact_density, (int, float))
            and not isinstance(default_contact_density, bool)
            and math.isfinite(float(default_contact_density))
            and float(default_contact_density) >= 0.0,
            "default_contact_density must be finite and >= 0",
        )
        _need(
            isinstance(default_plddt, (int, float))
            and not isinstance(default_plddt, bool)
            and 0.0 <= float(default_plddt) <= 100.0,
            "default_plddt must be in [0, 100]",
        )
        if permute_coords_seed is not None:
            _need(
                _is_strict_int(permute_coords_seed) and permute_coords_seed >= 0,
                "permute_coords_seed must be an integer >= 0",
            )
        if permute_rows_seed is not None:
            _need(
                _is_strict_int(permute_rows_seed) and permute_rows_seed >= 0,
                "permute_rows_seed must be an integer >= 0",
            )

        self.target_genes: tuple[str, ...] = tuple(sorted({g.strip() for g in raw_tg}))
        self._gene_set: frozenset[str] = frozenset(self.target_genes)
        self._gene_index: dict[str, int] = {g: i for i, g in enumerate(self.target_genes)}
        self.aggregation = aggregation
        self.per_gene = bool(per_gene)
        self.default_ligand_dist = float(default_ligand_dist)
        self.default_rsa = float(default_rsa)
        self.default_contact_density = float(default_contact_density)
        self.default_plddt = float(default_plddt)
        self.standardize = bool(standardize)
        self.permute_coords_seed = permute_coords_seed
        self.permute_rows_seed = permute_rows_seed

        parsed_profiles: dict[str, dict[int, dict[str, float]]] = {}
        if structure_profiles is not None:
            if isinstance(structure_profiles, (str, Path)) or (
                isinstance(structure_profiles, dict)
                and structure_profiles.get("format") == "grm-rep-structure-3d-v1"
            ):
                sidecar = load_structure_sidecar(structure_profiles)
                raw_profiles: dict[str, Any] = {}
                for g, gdoc in sidecar["genes"].items():
                    _need(isinstance(gdoc, dict), "structure sidecar gene entry must be a dict")
                    res_map = gdoc.get("residues", {})
                    _need(isinstance(res_map, dict), "structure sidecar residues must be a dict")
                    raw_profiles[g] = res_map
            else:
                _need(isinstance(structure_profiles, dict), "structure_profiles must be a dict, sidecar path, or None")
                raw_profiles = structure_profiles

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
                                isinstance(val, (int, float))
                                and not isinstance(val, bool)
                                and math.isfinite(float(val)),
                                f"residue structural metric '{mk}' must be finite",
                            )
                            clean_m[mk] = float(val)
                    gene_dict[int(pos)] = clean_m
                parsed_profiles[gs] = gene_dict

        parsed_esm2 = _parse_plm_table(esm2_dllr_table, self._gene_set, "esm2_dllr_table")
        parsed_saprot = _parse_plm_table(saprot_dllr_table, self._gene_set, "saprot_dllr_table")

        if self.permute_coords_seed is not None:
            parsed_profiles, parsed_esm2, parsed_saprot = _permute_joint_residue_tables(
                parsed_profiles,
                parsed_esm2,
                parsed_saprot,
                self.target_genes,
                self.permute_coords_seed,
            )

        self._profiles = parsed_profiles
        self._esm2_table = parsed_esm2
        self._saprot_table = parsed_saprot

        if self.per_gene:
            self.feature_names_: tuple[str, ...] = tuple(
                f"lemma:{g}:{lname}" for g in self.target_genes for lname in LEMMA_NAMES
            )
        else:
            self.feature_names_ = tuple(f"lemma:{lname}" for lname in LEMMA_NAMES)

        self.fitted_: bool = False
        self.mean_: np.ndarray | None = None
        self.scale_: np.ndarray | None = None
        self._train_row_perm_: np.ndarray | None = None
        self._fit_train_digest_: str | None = None

    def _aggregate_variant_vectors(self, vecs: list[np.ndarray]) -> np.ndarray:
        n_lemmas = len(LEMMA_NAMES)
        if not vecs:
            return np.zeros(n_lemmas, dtype=np.float64)
        mat = np.vstack(vecs)
        if self.aggregation == "max":
            out = np.max(mat, axis=0)
            for s_idx in SIGNED_LEMMA_INDICES:
                col = mat[:, s_idx]
                best_i = int(np.argmax(np.abs(col)))
                out[s_idx] = float(col[best_i])
            return np.where(out == 0.0, 0.0, out)
        # clipped_sum: preserve exact [0, 1] and [-1, 1] Lipschitz envelopes.
        summed = np.sum(mat, axis=0, dtype=np.float64)
        out = np.clip(summed, 0.0, 1.0)
        for s_idx in SIGNED_LEMMA_INDICES:
            out[s_idx] = float(np.clip(summed[s_idx], -1.0, 1.0))
        return np.where(out == 0.0, 0.0, out)

    def _raw_matrix(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        n = len(isolates)
        n_lemmas = len(LEMMA_NAMES)
        X = np.zeros((n, len(self.feature_names_)), dtype=np.float64)
        for row_i, iso in enumerate(isolates):
            _need(isinstance(iso, (list, tuple)), f"isolate {row_i} of {n} variant list must be a list")
            grouped_vecs: dict[str, list[np.ndarray]] = {}
            all_vecs: list[np.ndarray] = []
            for entry in iso:
                gene, _, pos_start, _, _, wt_aa, mut_aa, is_syn, is_lof = _parse_biophysical_variant(entry)
                if gene not in self._gene_set or is_syn:
                    continue
                g_prof = self._profiles.get(gene, {})
                res_m = g_prof.get(pos_start, {}) if pos_start is not None else {}
                d_lig = res_m.get("ligand_dist", self.default_ligand_dist)
                rsa = res_m.get("rsa", self.default_rsa)
                contact_density = res_m.get("contact_density", self.default_contact_density)
                plddt = res_m.get("plddt", self.default_plddt)

                esm2_val = 0.0
                saprot_val = 0.0
                if pos_start is not None and mut_aa is not None:
                    esm2_val = self._esm2_table.get(gene, {}).get(pos_start, {}).get(mut_aa, 0.0)
                    saprot_val = self._saprot_table.get(gene, {}).get(pos_start, {}).get(mut_aa, 0.0)

                vec = compute_variant_lemmas(
                    wt=wt_aa,
                    mut=mut_aa,
                    d_lig=d_lig,
                    rsa=rsa,
                    contact_density=contact_density,
                    plddt=plddt,
                    esm2_dllr=esm2_val,
                    saprot_dllr=saprot_val,
                    is_trunc_lof=is_lof,
                )
                if self.per_gene:
                    grouped_vecs.setdefault(gene, []).append(vec)
                else:
                    all_vecs.append(vec)

            if self.per_gene:
                for g, gi in self._gene_index.items():
                    base = gi * n_lemmas
                    X[row_i, base : base + n_lemmas] = self._aggregate_variant_vectors(grouped_vecs.get(g, []))
            else:
                X[row_i, :] = self._aggregate_variant_vectors(all_vecs)
        return X

    @staticmethod
    def _matrix_digest(mat: np.ndarray) -> str:
        h = hashlib.sha256()
        h.update(f"{mat.shape[0]}:{mat.shape[1]}".encode("ascii"))
        h.update(np.ascontiguousarray(mat, dtype="<f8").tobytes())
        return h.hexdigest()

    def fit(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> "LeanBiophysicalLemmaEncoder":
        _need(len(train_isolates) > 0, "LeanBiophysicalLemmaEncoder.fit requires at least one training isolate")
        raw = self._raw_matrix(train_isolates)
        if self.standardize and raw.shape[1] > 0:
            self.mean_, self.scale_ = _fit_standardizer(raw)
        else:
            self.mean_ = np.zeros(raw.shape[1], dtype=np.float64)
            self.scale_ = np.ones(raw.shape[1], dtype=np.float64)

        if self.permute_rows_seed is not None:
            seed_bytes = hashlib.sha256(f"rows:{self.permute_rows_seed}:{raw.shape[0]}".encode("ascii")).digest()
            rng = np.random.default_rng(int.from_bytes(seed_bytes[:8], "little"))
            self._train_row_perm_ = rng.permutation(raw.shape[0])
            self._fit_train_digest_ = self._matrix_digest(raw)
        else:
            self._train_row_perm_ = None
            self._fit_train_digest_ = None

        self.fitted_ = True
        return self

    def transform(self, isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "LeanBiophysicalLemmaEncoder must be fitted before transform",
        )
        raw = self._raw_matrix(isolates)
        if self.standardize and raw.shape[1] > 0:
            out = _apply_standardizer(raw, self.mean_, self.scale_)
        else:
            out = raw
        if (
            self._train_row_perm_ is not None
            and self._fit_train_digest_ is not None
            and raw.shape[0] == self._train_row_perm_.shape[0]
            and self._matrix_digest(raw) == self._fit_train_digest_
        ):
            return np.ascontiguousarray(out[self._train_row_perm_], dtype=np.float64)
        return out

    def fit_transform(self, train_isolates: Sequence[Sequence[dict[str, Any]]]) -> np.ndarray:
        return self.fit(train_isolates).transform(train_isolates)

    def state_fingerprint(self) -> str:
        _need(
            self.fitted_ and self.mean_ is not None and self.scale_ is not None,
            "LeanBiophysicalLemmaEncoder must be fitted before fingerprinting",
        )
        h = hashlib.sha256()
        h.update(_canonical_json_bytes({
            "feature_names": list(self.feature_names_),
            "aggregation": self.aggregation,
            "per_gene": self.per_gene,
            "standardize": self.standardize,
            "permute_coords_seed": self.permute_coords_seed,
            "permute_rows_seed": self.permute_rows_seed,
        }))
        h.update(np.ascontiguousarray(self.mean_, dtype="<f8").tobytes())
        h.update(np.ascontiguousarray(self.scale_, dtype="<f8").tobytes())
        if self._train_row_perm_ is not None:
            h.update(np.ascontiguousarray(self._train_row_perm_, dtype="<i8").tobytes())
        return h.hexdigest()


# --------------------------------------------------------- Pure-NumPy Statistical Utilities


def _roc_auc_score(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact rank-based ROC AUC with average-rank tie handling (pure NumPy)."""
    y = np.asarray(y_true, dtype=np.float64)
    s = np.asarray(scores, dtype=np.float64)
    n = y.shape[0]
    n_pos = int(np.sum(y > 0.5))
    n_neg = n - n_pos
    if n_pos == 0 or n_neg == 0:
        return 0.5
    order = np.argsort(s, kind="mergesort")
    s_sorted = s[order]
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and s_sorted[j] == s_sorted[i]:
            j += 1
        avg_rank = 0.5 * (float(i + 1) + float(j))
        ranks[order[i:j]] = avg_rank
        i = j
    pos_rank_sum = float(np.sum(ranks[y > 0.5]))
    auc = (pos_rank_sum - 0.5 * n_pos * (n_pos + 1)) / float(n_pos * n_neg)
    return float(min(1.0, max(0.0, auc)))


def _fit_ridge(X: np.ndarray, y: np.ndarray, l2_reg: float) -> tuple[np.ndarray, float]:
    """Closed-form centered Ridge regression (unpenalized intercept)."""
    x_mean = np.mean(X, axis=0, dtype=np.float64)
    y_mean = float(np.mean(y, dtype=np.float64))
    Xc = X - x_mean
    yc = y - y_mean
    d = X.shape[1]
    if d == 0:
        return np.zeros(0, dtype=np.float64), y_mean
    gram = Xc.T @ Xc
    gram[np.diag_indices(d)] += float(l2_reg)
    rhs = Xc.T @ yc
    try:
        w = np.linalg.solve(gram, rhs)
    except np.linalg.LinAlgError:
        w, _, _, _ = np.linalg.lstsq(gram, rhs, rcond=None)
    intercept = y_mean - float(x_mean @ w)
    return np.asarray(w, dtype=np.float64), float(intercept)


def _fit_l2_logistic(
    X: np.ndarray,
    y: np.ndarray,
    l2_reg: float,
    max_iter: int = 80,
    tol: float = 1e-8,
) -> tuple[np.ndarray, float]:
    """Pure-NumPy Newton-IRLS solver for L2-regularized binary logistic regression."""
    n, d = X.shape
    y_f = np.asarray(y, dtype=np.float64)
    p_bar = min(1.0 - 1e-6, max(1e-6, float(np.mean(y_f))))
    theta = np.zeros(d + 1, dtype=np.float64)
    theta[d] = math.log(p_bar / (1.0 - p_bar))

    X_aug = np.empty((n, d + 1), dtype=np.float64)
    if d > 0:
        X_aug[:, :d] = X
    X_aug[:, d] = 1.0

    pen = np.full(d + 1, float(l2_reg), dtype=np.float64)
    pen[d] = 0.0

    def _obj(th: np.ndarray) -> float:
        eta = np.clip(X_aug @ th, -35.0, 35.0)
        nll = float(np.sum(np.logaddexp(0.0, eta) - y_f * eta, dtype=np.float64))
        reg = 0.5 * float(l2_reg) * float(np.dot(th[:d], th[:d])) if d > 0 else 0.0
        return nll + reg

    cur_obj = _obj(theta)
    for _ in range(max_iter):
        eta = np.clip(X_aug @ theta, -35.0, 35.0)
        prob = 1.0 / (1.0 + np.exp(-eta))
        grad = X_aug.T @ (prob - y_f) + pen * theta
        if float(np.linalg.norm(grad, ord=np.inf)) < tol:
            break
        w_diag = np.maximum(prob * (1.0 - prob), 1e-12)
        hess = (X_aug.T * w_diag) @ X_aug
        hess[np.diag_indices(d + 1)] += pen
        hess[d, d] += 1e-10
        try:
            step = np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            step, _, _, _ = np.linalg.lstsq(hess, grad, rcond=None)
        alpha = 1.0
        accepted = False
        for _ls in range(20):
            cand = theta - alpha * step
            cand_obj = _obj(cand)
            if cand_obj <= cur_obj + 1e-12:
                theta = cand
                cur_obj = cand_obj
                accepted = True
                break
            alpha *= 0.5
        if not accepted or float(np.linalg.norm(alpha * step, ord=np.inf)) < tol:
            break

    return np.asarray(theta[:d], dtype=np.float64), float(theta[d])


def _pearson_corr(x: np.ndarray, y: np.ndarray) -> float:
    """Numerically safe Pearson correlation returning 0.0 for constant vectors."""
    xc = x - float(np.mean(x, dtype=np.float64))
    yc = y - float(np.mean(y, dtype=np.float64))
    denom = math.sqrt(float(np.dot(xc, xc)) * float(np.dot(yc, yc)))
    if not math.isfinite(denom) or denom <= 1e-15:
        return 0.0
    r = float(np.dot(xc, yc)) / denom
    return float(min(1.0, max(-1.0, r)))


def _benjamini_hochberg(p_values: Sequence[float]) -> np.ndarray:
    """Compute Benjamini-Hochberg step-up FDR `q`-values (pure NumPy)."""
    p = np.clip(np.asarray(p_values, dtype=np.float64), 0.0, 1.0)
    m = p.shape[0]
    if m == 0:
        return np.zeros(0, dtype=np.float64)
    order = np.argsort(p, kind="mergesort")
    ranks = np.arange(1, m + 1, dtype=np.float64)
    raw_q = p[order] * (float(m) / ranks)
    monotone_q = np.minimum.accumulate(raw_q[::-1])[::-1]
    out = np.empty(m, dtype=np.float64)
    out[order] = np.clip(monotone_q, 0.0, 1.0)
    return out


def compute_domain_auc(
    X_train: np.ndarray,
    X_test: np.ndarray,
    l2_reg: float = 1.0,
    n_splits: int = 5,
    seed: int = 42,
) -> float:
    """Compute cross-validated Ben-David Domain-AUC separating test from train features.

    Fits training-fold standardization and L2-regularized logistic regression
    inside each stratified split and returns mean validation ROC AUC in `[0, 1]`.
    Values near `0.50` indicate coordinate-free / domain-invariant features;
    values near `1.0` indicate strong train/test covariate shift.
    """
    X_tr = np.asarray(X_train, dtype=np.float64)
    X_te = np.asarray(X_test, dtype=np.float64)
    _need(X_tr.ndim == 2 and X_te.ndim == 2, "X_train and X_test must be 2D matrices")
    _need(X_tr.shape[1] == X_te.shape[1] and X_tr.shape[1] > 0, "X_train and X_test must have matching non-zero columns")
    _need(X_tr.shape[0] >= 2 and X_te.shape[0] >= 2, "X_train and X_test must each have at least 2 rows")
    _need(bool(np.all(np.isfinite(X_tr))) and bool(np.all(np.isfinite(X_te))), "domain features must be finite")
    _need(
        isinstance(l2_reg, (int, float)) and not isinstance(l2_reg, bool) and math.isfinite(float(l2_reg)) and l2_reg > 0.0,
        "l2_reg must be finite and > 0",
    )
    _need(_is_strict_int(n_splits) and n_splits >= 2, "n_splits must be an integer >= 2")
    _need(_is_strict_int(seed) and seed >= 0, "seed must be an integer >= 0")

    n_tr = X_tr.shape[0]
    n_te = X_te.shape[0]
    k = min(int(n_splits), n_tr, n_te)

    X_all = np.vstack([X_tr, X_te])
    y_dom = np.concatenate([np.zeros(n_tr, dtype=np.float64), np.ones(n_te, dtype=np.float64)])

    rng = np.random.default_rng(int(seed))
    idx_zero = rng.permutation(n_tr)
    idx_one = n_tr + rng.permutation(n_te)
    fold_ids = np.empty(n_tr + n_te, dtype=np.int64)
    for pos, idx in enumerate(idx_zero):
        fold_ids[idx] = pos % k
    for pos, idx in enumerate(idx_one):
        fold_ids[idx] = pos % k

    fold_aucs: list[float] = []
    for f in range(k):
        va_mask = fold_ids == f
        tr_mask = ~va_mask
        mean, scale = _fit_standardizer(X_all[tr_mask])
        X_f_tr = _apply_standardizer(X_all[tr_mask], mean, scale)
        X_f_va = _apply_standardizer(X_all[va_mask], mean, scale)
        w, b = _fit_l2_logistic(X_f_tr, y_dom[tr_mask], float(l2_reg))
        scores = X_f_va @ w + b
        fold_aucs.append(_roc_auc_score(y_dom[va_mask], scores))

    return float(np.mean(fold_aucs, dtype=np.float64))


def _backward_rank_features(X_scaled: np.ndarray, y: np.ndarray, l2_reg: float) -> tuple[int, ...]:
    """Greedy backward elimination ordering of features (most important first)."""
    d = X_scaled.shape[1]
    remaining = list(range(d))
    eliminated: list[int] = []
    while len(remaining) > 1:
        w, _ = _fit_ridge(X_scaled[:, remaining], y, float(l2_reg))
        abs_w = np.abs(w)
        # Break ties deterministically by removing largest feature index first.
        drop_local = int(np.argmin(abs_w))
        eliminated.append(remaining.pop(drop_local))
    if remaining:
        eliminated.append(remaining[0])
    eliminated.reverse()
    return tuple(eliminated)


def select_short_basis_lemmas(
    X_lemmas_train: np.ndarray,
    y_train: np.ndarray,
    inner_folds: Sequence[int] | np.ndarray,
    candidate_ks: Sequence[int] = (4, 8, 12, 18),
    l2_reg: float = 1.0,
) -> dict[str, Any]:
    """Strictly fold-isolated nested inner-CV backward-pruning short-basis lemma selector.

    Fits feature standardization, backward elimination ranking, and predictive
    models strictly inside each inner training fold, selects the optimal basis
    size `k` from `candidate_ks` (breaking ties toward smaller `k`), and returns
    the refit training-only lemma indices and per-`k` inner validation scores.
    """
    X = np.asarray(X_lemmas_train, dtype=np.float64)
    y = np.asarray(y_train, dtype=np.float64)
    folds = np.asarray(inner_folds, dtype=np.int64)
    _need(X.ndim == 2 and X.shape[0] > 0 and X.shape[1] > 0, "X_lemmas_train must be a non-empty 2D matrix")
    _need(y.ndim == 1 and y.shape[0] == X.shape[0], "y_train length must match X_lemmas_train rows")
    _need(folds.ndim == 1 and folds.shape[0] == X.shape[0], "inner_folds length must match X_lemmas_train rows")
    _need(bool(np.all(np.isfinite(X))) and bool(np.all(np.isfinite(y))), "training inputs must be finite")
    _need(
        isinstance(l2_reg, (int, float)) and not isinstance(l2_reg, bool) and math.isfinite(float(l2_reg)) and l2_reg > 0.0,
        "l2_reg must be finite and > 0",
    )

    n_features = X.shape[1]
    unique_folds = sorted(int(f) for f in np.unique(folds) if int(f) >= 0)
    _need(len(unique_folds) >= 2, "inner_folds must contain at least 2 non-negative fold identifiers")

    valid_ks = sorted({min(int(k), n_features) for k in candidate_ks if _is_strict_int(k) and int(k) >= 1})
    _need(bool(valid_ks), "candidate_ks must contain at least one positive integer")

    uniq_y = np.unique(y)
    is_binary = bool(uniq_y.shape[0] == 2 and np.all((uniq_y == 0.0) | (uniq_y == 1.0)))
    score_metric = "neg_log_loss" if is_binary else "neg_mse"

    per_k_scores: dict[int, list[float]] = {k: [] for k in valid_ks}
    for f in unique_folds:
        va_mask = folds == f
        tr_mask = (folds >= 0) & (~va_mask)
        _need(int(np.sum(tr_mask)) >= 2 and int(np.sum(va_mask)) >= 1, "each inner fold requires >= 2 train and >= 1 val rows")
        mean, scale = _fit_standardizer(X[tr_mask])
        X_tr_s = _apply_standardizer(X[tr_mask], mean, scale)
        X_va_s = _apply_standardizer(X[va_mask], mean, scale)
        y_tr = y[tr_mask]
        y_va = y[va_mask]

        ranking_f = _backward_rank_features(X_tr_s, y_tr, float(l2_reg))
        use_logistic = is_binary and np.unique(y_tr).shape[0] == 2

        for k in valid_ks:
            cols = list(ranking_f[:k])
            if use_logistic:
                w, b = _fit_l2_logistic(X_tr_s[:, cols], y_tr, float(l2_reg))
                eta = np.clip(X_va_s[:, cols] @ w + b, -35.0, 35.0)
                loss = float(np.mean(np.logaddexp(0.0, eta) - y_va * eta, dtype=np.float64))
                per_k_scores[k].append(-loss)
            else:
                w, b = _fit_ridge(X_tr_s[:, cols], y_tr, float(l2_reg))
                preds = X_va_s[:, cols] @ w + b
                mse = float(np.mean((y_va - preds) ** 2, dtype=np.float64))
                per_k_scores[k].append(-mse)

    inner_scores = {k: float(np.mean(vals, dtype=np.float64)) for k, vals in per_k_scores.items()}
    best_k = valid_ks[0]
    best_score = inner_scores[best_k]
    for k in valid_ks[1:]:
        if inner_scores[k] > best_score + 1e-12:
            best_score = inner_scores[k]
            best_k = k

    mean_full, scale_full = _fit_standardizer(X)
    X_full_s = _apply_standardizer(X, mean_full, scale_full)
    full_ranking = _backward_rank_features(X_full_s, y, float(l2_reg))
    ranked_selected = full_ranking[:best_k]
    selected_indices = tuple(sorted(ranked_selected))

    return {
        "selected_indices": selected_indices,
        "ranked_indices": ranked_selected,
        "best_k": int(best_k),
        "inner_scores": inner_scores,
        "score_metric": score_metric,
        "full_ranking": full_ranking,
    }


def _cluster_bootstrap_stats(
    r_obs: float,
    boot_rs: np.ndarray,
    n_clusters: int,
) -> tuple[float, float, float, float]:
    """Compute Fisher-z cluster-bootstrap two-sided `p`, percentile `p`, and 95% CI."""
    finite = boot_rs[np.isfinite(boot_rs)]
    if n_clusters < 2 or finite.shape[0] < 10:
        return 1.0, 1.0, float(r_obs), float(r_obs)
    ci_low, ci_high = (float(v) for v in np.percentile(finite, [2.5, 97.5]))
    n_b = finite.shape[0]
    p_lo = (1.0 + float(np.sum(finite <= 0.0))) / float(n_b + 1)
    p_hi = (1.0 + float(np.sum(finite >= 0.0))) / float(n_b + 1)
    p_percentile = float(min(1.0, 2.0 * min(p_lo, p_hi)))

    z_obs = math.atanh(min(0.999999, max(-0.999999, float(r_obs))))
    z_boot = np.arctanh(np.clip(finite, -0.999999, 0.999999))
    se_z = float(np.std(z_boot, ddof=1, dtype=np.float64))
    if not math.isfinite(se_z) or se_z <= 1e-12:
        p_val = 1.0
    else:
        z_stat = abs(z_obs) / se_z
        p_val = float(min(1.0, max(0.0, math.erfc(z_stat / math.sqrt(2.0)))))
    return p_val, p_percentile, ci_low, ci_high


def evaluate_gate_k1_residual_signal(
    X_cand_explore: np.ndarray,
    resid_explore: np.ndarray,
    X_cand_gate: np.ndarray,
    resid_gate: np.ndarray,
    clusters_gate: Sequence[Any] | np.ndarray,
    X_ctrl_explore: np.ndarray | None = None,
    X_ctrl_gate: np.ndarray | None = None,
    n_boot: int = 500,
    seed: int = 42,
    *,
    alpha: float = 0.05,
    l2_reg: float = 1.0,
) -> dict[str, Any]:
    """Double-sealed Fold-0 Gate K1 orthogonal partial correlation test (pure NumPy).

    1. Fits optional control-PC orthogonalization strictly on `F0-Explore` and
       applies the exact frozen linear projection to `F0-Gate`.
    2. Fits an omnibus Ridge direction strictly on orthogonalized `F0-Explore`
       features and residuals, then evaluates partial correlations on `F0-Gate`.
    3. Tests both the omnibus direction and every individual candidate lemma on
       `F0-Gate` for sign agreement with `F0-Explore`, cluster-bootstrap
       two-sided `p`-values over `clusters_gate`, and Benjamini-Hochberg FDR
       `q`-values.
    """
    X_e = np.asarray(X_cand_explore, dtype=np.float64)
    r_e = np.asarray(resid_explore, dtype=np.float64)
    X_g = np.asarray(X_cand_gate, dtype=np.float64)
    r_g = np.asarray(resid_gate, dtype=np.float64)
    c_g = list(clusters_gate)

    _need(X_e.ndim == 2 and X_g.ndim == 2, "X_cand_explore and X_cand_gate must be 2D matrices")
    _need(X_e.shape[1] == X_g.shape[1] and X_e.shape[1] > 0, "candidate feature counts must match and be > 0")
    _need(X_e.shape[0] >= 4 and X_g.shape[0] >= 4, "F0-Explore and F0-Gate must each have at least 4 rows")
    _need(r_e.ndim == 1 and r_e.shape[0] == X_e.shape[0], "resid_explore length must match X_cand_explore rows")
    _need(r_g.ndim == 1 and r_g.shape[0] == X_g.shape[0], "resid_gate length must match X_cand_gate rows")
    _need(len(c_g) == X_g.shape[0], "clusters_gate length must match X_cand_gate rows")
    _need(
        bool(np.all(np.isfinite(X_e)))
        and bool(np.all(np.isfinite(r_e)))
        and bool(np.all(np.isfinite(X_g)))
        and bool(np.all(np.isfinite(r_g))),
        "Gate K1 candidate and residual inputs must be finite",
    )
    _need(_is_strict_int(n_boot) and n_boot >= 10, "n_boot must be an integer >= 10")
    _need(_is_strict_int(seed) and seed >= 0, "seed must be an integer >= 0")
    _need(0.0 < float(alpha) < 1.0, "alpha must be in (0, 1)")
    _need(
        isinstance(l2_reg, (int, float)) and not isinstance(l2_reg, bool) and math.isfinite(float(l2_reg)) and l2_reg > 0.0,
        "l2_reg must be finite and > 0",
    )

    n_e, n_cand = X_e.shape
    n_g = X_g.shape[0]

    # Step 1: Optional control-PC orthogonalization fit strictly on F0-Explore.
    n_ctrl_pcs = 0
    if X_ctrl_explore is not None or X_ctrl_gate is not None:
        _need(
            X_ctrl_explore is not None and X_ctrl_gate is not None,
            "X_ctrl_explore and X_ctrl_gate must both be provided or both be None",
        )
        C_e = np.asarray(X_ctrl_explore, dtype=np.float64)
        C_g = np.asarray(X_ctrl_gate, dtype=np.float64)
        _need(C_e.ndim == 2 and C_g.ndim == 2, "control matrices must be 2D")
        _need(C_e.shape[0] == n_e and C_g.shape[0] == n_g, "control matrix row counts must match candidate matrices")
        _need(C_e.shape[1] == C_g.shape[1] and C_e.shape[1] > 0, "control matrices must have matching non-zero columns")
        _need(bool(np.all(np.isfinite(C_e))) and bool(np.all(np.isfinite(C_g))), "control matrices must be finite")

        c_mean, c_scale = _fit_standardizer(C_e)
        C_e_s = _apply_standardizer(C_e, c_mean, c_scale)
        C_g_s = _apply_standardizer(C_g, c_mean, c_scale)

        max_pcs = min(C_e_s.shape[1], max(1, n_e - 2))
        comps = _deterministic_pca_components(C_e_s, max_pcs)
        c_center = np.mean(C_e_s, axis=0, dtype=np.float64)
        Z_e_all = (C_e_s - c_center) @ comps.T
        pc_stds = np.std(Z_e_all, axis=0, dtype=np.float64)
        keep_pcs = pc_stds > 1e-10
        n_ctrl_pcs = int(np.sum(keep_pcs))

        if n_ctrl_pcs > 0:
            Z_e = Z_e_all[:, keep_pcs]
            Z_g = ((C_g_s - c_center) @ comps.T)[:, keep_pcs]
            z_mean = np.mean(Z_e, axis=0, dtype=np.float64)
            Zc_e = Z_e - z_mean
            Zc_g = Z_g - z_mean
            gram = Zc_e.T @ Zc_e
            gram[np.diag_indices(n_ctrl_pcs)] += 1e-6

            r_e_mean = float(np.mean(r_e, dtype=np.float64))
            beta_r = np.linalg.solve(gram, Zc_e.T @ (r_e - r_e_mean))
            r_e_orth = r_e - (Zc_e @ beta_r + r_e_mean)
            r_g_orth = r_g - (Zc_g @ beta_r + r_e_mean)

            X_e_mean = np.mean(X_e, axis=0, dtype=np.float64)
            beta_X = np.linalg.solve(gram, Zc_e.T @ (X_e - X_e_mean))
            X_e_orth = X_e - (Zc_e @ beta_X + X_e_mean)
            X_g_orth = X_g - (Zc_g @ beta_X + X_e_mean)
        else:
            X_e_orth = X_e.copy()
            X_g_orth = X_g.copy()
            r_e_orth = r_e.copy()
            r_g_orth = r_g.copy()
    else:
        X_e_orth = X_e.copy()
        X_g_orth = X_g.copy()
        r_e_orth = r_e.copy()
        r_g_orth = r_g.copy()

    # Step 2: Omnibus Ridge direction fit strictly on F0-Explore.
    x_mean, x_scale = _fit_standardizer(X_e_orth)
    X_e_s = _apply_standardizer(X_e_orth, x_mean, x_scale)
    X_g_s = _apply_standardizer(X_g_orth, x_mean, x_scale)
    w_omni, b_omni = _fit_ridge(X_e_s, r_e_orth, float(l2_reg))
    omni_e = X_e_s @ w_omni + b_omni
    omni_g = X_g_s @ w_omni + b_omni

    r_omni_explore = _pearson_corr(omni_e, r_e_orth)
    r_omni_gate = _pearson_corr(omni_g, r_g_orth)
    omni_sign_agree = bool(r_omni_explore * r_omni_gate > 0.0)

    # Step 3: Per-lemma orthogonal partial correlations.
    r_lemma_explore = np.array([_pearson_corr(X_e_orth[:, j], r_e_orth) for j in range(n_cand)], dtype=np.float64)
    r_lemma_gate = np.array([_pearson_corr(X_g_orth[:, j], r_g_orth) for j in range(n_cand)], dtype=np.float64)
    lemma_sign_agree = [bool(r_lemma_explore[j] * r_lemma_gate[j] > 0.0) for j in range(n_cand)]

    # Step 4: Deterministic cluster bootstrap on F0-Gate.
    cluster_map: dict[Any, list[int]] = {}
    for row_i, cid in enumerate(c_g):
        cluster_map.setdefault(cid, []).append(row_i)
    sorted_keys = sorted(cluster_map.keys(), key=lambda x: str(x))
    cluster_arrays = [np.asarray(cluster_map[k], dtype=np.int64) for k in sorted_keys]
    n_clusters = len(cluster_arrays)

    boot_omni = np.empty(int(n_boot), dtype=np.float64)
    boot_lemmas = np.empty((int(n_boot), n_cand), dtype=np.float64)
    rng = np.random.default_rng(int(seed))

    for b in range(int(n_boot)):
        sampled_clusters = rng.integers(0, n_clusters, size=n_clusters)
        idx = np.concatenate([cluster_arrays[int(ci)] for ci in sampled_clusters])
        rg_b = r_g_orth[idx]
        boot_omni[b] = _pearson_corr(omni_g[idx], rg_b)

        # Vectorized Pearson correlation across all candidate lemmas.
        Xb = X_g_orth[idx]
        yc = rg_b - float(np.mean(rg_b, dtype=np.float64))
        y_norm = math.sqrt(float(np.dot(yc, yc)))
        if not math.isfinite(y_norm) or y_norm <= 1e-15:
            boot_lemmas[b, :] = 0.0
        else:
            Xc = Xb - np.mean(Xb, axis=0, dtype=np.float64)
            x_norms = np.sqrt(np.sum(Xc * Xc, axis=0, dtype=np.float64))
            denom = x_norms * y_norm
            dots = Xc.T @ yc
            with np.errstate(divide="ignore", invalid="ignore"):
                rs = np.where(denom > 1e-15, dots / denom, 0.0)
            boot_lemmas[b, :] = np.clip(rs, -1.0, 1.0)

    p_omni, p_omni_pct, omni_lo, omni_hi = _cluster_bootstrap_stats(r_omni_gate, boot_omni, n_clusters)
    omni_passed = bool(omni_sign_agree and p_omni < float(alpha))

    raw_lemma_ps: list[float] = []
    lemma_pct_ps: list[float] = []
    lemma_cis: list[tuple[float, float]] = []
    for j in range(n_cand):
        p_j, p_pct_j, lo_j, hi_j = _cluster_bootstrap_stats(float(r_lemma_gate[j]), boot_lemmas[:, j], n_clusters)
        raw_lemma_ps.append(p_j)
        lemma_pct_ps.append(p_pct_j)
        lemma_cis.append((lo_j, hi_j))

    lemma_qs = _benjamini_hochberg(raw_lemma_ps)
    per_lemma: list[dict[str, Any]] = []
    for j in range(n_cand):
        q_j = float(lemma_qs[j])
        passed_j = bool(lemma_sign_agree[j] and q_j < float(alpha))
        per_lemma.append({
            "index": j,
            "r_explore": float(r_lemma_explore[j]),
            "r_gate": float(r_lemma_gate[j]),
            "sign_agree": lemma_sign_agree[j],
            "p_value": float(raw_lemma_ps[j]),
            "q_value": q_j,
            "p_percentile": float(lemma_pct_ps[j]),
            "ci_low": float(lemma_cis[j][0]),
            "ci_high": float(lemma_cis[j][1]),
            "passed": passed_j,
        })

    n_lemmas_passed = sum(1 for row in per_lemma if row["passed"])
    min_lemma_q = float(min(row["q_value"] for row in per_lemma))
    passed = bool(omni_passed or n_lemmas_passed > 0)

    return {
        "passed": passed,
        "omnibus": {
            "r_explore": float(r_omni_explore),
            "r_gate": float(r_omni_gate),
            "sign_agree": omni_sign_agree,
            "p_value": float(p_omni),
            "q_value": float(p_omni),
            "p_percentile": float(p_omni_pct),
            "ci_low": float(omni_lo),
            "ci_high": float(omni_hi),
            "passed": omni_passed,
        },
        "per_lemma": per_lemma,
        "min_q_value": float(min(p_omni, min_lemma_q)),
        "min_lemma_q_value": min_lemma_q,
        "n_lemmas_passed": int(n_lemmas_passed),
        "n_explore": int(n_e),
        "n_gate": int(n_g),
        "n_clusters_gate": int(n_clusters),
        "n_ctrl_pcs": int(n_ctrl_pcs),
        "alpha": float(alpha),
    }
