"""Wave 7C/8B `reg7c_strict` feature schema validation and artifact guards.

Implements the four verified Wave 7C/8B regulatory hygiene guards:
1. Core vs. accessory presence-rate gate (`presence_rate >= 0.80` for core ORFs).
2. Fold-safe susceptible-majority consensus minority orientation
   (`carrier_freq <= 0.50`, fitted strictly on training folds with a SHA-256
   `state_fingerprint()`).
3. Porin hypervariable-loop compensated frameshift guard (excludes non-stop
   compensated loop indels while retaining true premature-stop / disrupted LoF).
4. In-frame insertion codon-register alignment guard (eliminates shifted
   downstream pseudo-missense calls after multi-codon insertions).
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

REG7C_SCHEMA_VERSION = "grm-reg7c-strict-1"
CORE_PRESENCE_MIN = 0.80
CONSENSUS_MINORITY_MAX = 0.50


@dataclass(frozen=True)
class Reg7cFeatureRecord:
    """Aggregate metadata describing one candidate regulatory or ORF feature."""

    name: str
    feature_class: str  # "core_orf", "promoter", "porin_lof", "acquired_amr", "syn_control"
    presence_rate: float
    carrier_freq: float
    has_premature_stop: Optional[bool] = None
    has_loop_frameshift_only: bool = False
    codon_register_shifted: bool = False


@dataclass
class Reg7cSchemaReport:
    """Zero-ID aggregate validation report for a `reg7c_strict` feature schema."""

    schema: str = REG7C_SCHEMA_VERSION
    total_features: int = 0
    admitted: List[str] = field(default_factory=list)
    rejected: Dict[str, List[str]] = field(default_factory=dict)

    @property
    def valid(self) -> bool:
        return len(self.rejected) == 0


def validate_reg7c_schema(
    records: Sequence[Reg7cFeatureRecord],
    *,
    core_presence_min: float = CORE_PRESENCE_MIN,
    minority_freq_max: float = CONSENSUS_MINORITY_MAX,
) -> Reg7cSchemaReport:
    """Validate candidate feature metadata against strict Wave 7C/8B guards.

    Enforces:
    - Core-ORF features (`core_orf`, `porin_lof`, `syn_control`) must have
      `presence_rate >= core_presence_min` (default `0.80`).
    - All oriented binary features must satisfy `0.0 <= carrier_freq <= minority_freq_max`
      (default `0.50`; flags reference-inverted alleles like ST131-indexed `acrR`).
    - Porin LoF features must not arise from compensated loop-only frameshifts
      without a premature stop (`has_loop_frameshift_only=True` & `has_premature_stop=False`).
    - Amino-acid features must not exhibit unaligned codon-register shifts
      (`codon_register_shifted=True`).
    """
    if not (0.0 < core_presence_min <= 1.0):
        raise ValueError(f"core_presence_min must be in (0, 1], got {core_presence_min}")
    if not (0.0 < minority_freq_max <= 0.5):
        raise ValueError(f"minority_freq_max must be in (0, 0.5], got {minority_freq_max}")

    report = Reg7cSchemaReport(total_features=len(records))
    core_classes = {"core_orf", "porin_lof", "syn_control"}

    for rec in records:
        reasons: List[str] = []
        if not np.isfinite(rec.presence_rate) or not (0.0 <= rec.presence_rate <= 1.0):
            reasons.append("invalid_presence_rate")
        elif rec.feature_class in core_classes and rec.presence_rate < core_presence_min:
            reasons.append(f"below_core_presence_min({rec.presence_rate:.4f}<{core_presence_min:.2f})")

        if not np.isfinite(rec.carrier_freq) or not (0.0 <= rec.carrier_freq <= 1.0):
            reasons.append("invalid_carrier_freq")
        elif rec.carrier_freq > minority_freq_max + 1e-12:
            reasons.append(f"majority_oriented({rec.carrier_freq:.4f}>{minority_freq_max:.2f})")

        if rec.has_loop_frameshift_only and rec.has_premature_stop is False:
            reasons.append("porin_compensated_loop_frameshift")

        if rec.codon_register_shifted:
            reasons.append("codon_register_shift_artifact")

        if reasons:
            report.rejected[rec.name] = reasons
        else:
            report.admitted.append(rec.name)

    return report


@dataclass(frozen=True)
class PorinCall:
    """Single-isolate porin CDS call summary (zero genome identifiers)."""

    has_frameshift: bool
    has_premature_stop: bool
    cds_absent: bool = False
    is_disrupted: bool = False
    indel_in_hypervariable_loop: bool = False


def porin_loop_fs_guard(calls: Sequence[PorinCall]) -> np.ndarray:
    """Return clean binary porin LoF vector excluding compensated loop frameshifts.

    True LoF is retained when `has_premature_stop`, `cds_absent`, `is_disrupted`,
    or a non-loop `has_frameshift` is present. Compensated hypervariable-loop
    indels (`indel_in_hypervariable_loop=True`, `has_frameshift=True`,
    `has_premature_stop=False`, intact non-disrupted CDS) are excluded (`0`).
    """
    out = np.zeros(len(calls), dtype=np.int8)
    for idx, call in enumerate(calls):
        if call.cds_absent or call.is_disrupted or call.has_premature_stop:
            out[idx] = 1
        elif call.has_frameshift and not call.indel_in_hypervariable_loop:
            out[idx] = 1
    return out


def codon_register_guard(
    aa_seq: str,
    ref_seq: str,
    *,
    insertion_pos_1based: int,
    insertion_len: int,
) -> Tuple[str, bool]:
    """Re-align an in-frame amino-acid insertion back to reference codon register.

    Given `aa_seq` of length `len(ref_seq) + insertion_len` carrying a verified
    in-frame insertion at 1-based coordinate `insertion_pos_1based`, excises the
    inserted residues so downstream positions map 1:1 onto `ref_seq` without
    false shifted missense calls. Returns `(aligned_seq, insertion_detected)`.
    """
    if insertion_pos_1based < 1 or insertion_len < 1:
        raise ValueError("insertion_pos_1based and insertion_len must be >= 1")
    if len(aa_seq) == len(ref_seq):
        return aa_seq, False
    if len(aa_seq) == len(ref_seq) + insertion_len:
        cut0 = insertion_pos_1based - 1
        cut1 = cut0 + insertion_len
        if cut1 <= len(aa_seq):
            realigned = aa_seq[:cut0] + aa_seq[cut1:]
            if len(realigned) == len(ref_seq):
                return realigned, True
    # Length does not match reference or expected in-frame insertion -> unaligned.
    return aa_seq, False


class FoldSafeConsensusOrientator:
    """Strictly fold-isolated susceptible-majority consensus minority orientator.

    Fits presence-rate filtering (`>= core_presence_min`), allele orientation
    (flipping any feature with training carrier frequency `> 0.50` so every
    oriented feature represents the minority state `<= 0.50`), and optional
    maximum MAF filtering strictly on training rows. Test rows are never read
    during `fit()`.
    """

    def __init__(
        self,
        *,
        core_presence_min: float = CORE_PRESENCE_MIN,
        minority_freq_max: float = CONSENSUS_MINORITY_MAX,
        max_maf: Optional[float] = None,
        min_mac: int = 1,
    ) -> None:
        self.core_presence_min = float(core_presence_min)
        self.minority_freq_max = float(minority_freq_max)
        self.max_maf = None if max_maf is None else float(max_maf)
        self.min_mac = int(min_mac)
        self.fitted_: bool = False
        self.flipped_: Optional[np.ndarray] = None
        self.kept_mask_: Optional[np.ndarray] = None
        self.train_presence_: Optional[np.ndarray] = None
        self.train_oriented_freq_: Optional[np.ndarray] = None
        self.n_features_in_: int = 0

    def fit(
        self,
        X_train: np.ndarray,
        *,
        y_train_susceptible: Optional[np.ndarray] = None,
        presence_mask_train: Optional[np.ndarray] = None,
    ) -> "FoldSafeConsensusOrientator":
        """Fit orientation & filter masks strictly on training rows.

        Parameters
        ----------
        X_train : ndarray of shape (n_train, p)
            Binary (0/1) or NaN-for-missing feature matrix for training samples ONLY.
        y_train_susceptible : optional bool ndarray of shape (n_train,)
            When provided, allele orientation is anchored to the susceptible-majority
            consensus inside `X_train` (falls back to all `X_train` if fewer than 2
            susceptible isolates exist).
        presence_mask_train : optional bool ndarray of shape (n_train, p)
            True where locus was observed (non-missing). Defaults to `np.isfinite(X_train)`.
        """
        arr = np.asarray(X_train, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[0] == 0:
            raise ValueError("X_train must be a non-empty 2D array")
        n_train, p = arr.shape
        self.n_features_in_ = p

        if presence_mask_train is None:
            pres = np.isfinite(arr)
        else:
            pres = np.asarray(presence_mask_train, dtype=bool)
            if pres.shape != arr.shape:
                raise ValueError("presence_mask_train shape mismatch")

        presence_rate = pres.mean(axis=0)

        if y_train_susceptible is not None:
            s_mask = np.asarray(y_train_susceptible, dtype=bool)
            if s_mask.shape != (n_train,):
                raise ValueError("y_train_susceptible shape mismatch")
            used_susc_anchor = int(s_mask.sum()) >= 2
            anchor_mask = s_mask if used_susc_anchor else np.ones(n_train, dtype=bool)
        else:
            used_susc_anchor = False
            anchor_mask = np.ones(n_train, dtype=bool)

        flipped = np.zeros(p, dtype=bool)
        oriented_freq = np.zeros(p, dtype=np.float64)
        kept = np.zeros(p, dtype=bool)

        for j in range(p):
            if presence_rate[j] < self.core_presence_min:
                continue
            obs_anchor = anchor_mask & pres[:, j]
            if not np.any(obs_anchor):
                continue
            anchor_vals = (arr[obs_anchor, j] > 0.5).astype(np.float64)
            anchor_freq = float(anchor_vals.mean())
            # Flip whenever anchor frequency exceeds 0.50 (strict minority orientation).
            flip_j = anchor_freq > self.minority_freq_max
            obs_all = pres[:, j]
            all_vals = (arr[obs_all, j] > 0.5).astype(np.int8)
            if flip_j:
                all_vals = 1 - all_vals
            freq_all = float(all_vals.mean()) if all_vals.size > 0 else 0.0
            # Secondary safety guard when no susceptible anchor was supplied.
            if not used_susc_anchor and freq_all > self.minority_freq_max:
                flip_j = not flip_j
                all_vals = 1 - all_vals
                freq_all = float(all_vals.mean())

            mac = int(all_vals.sum())
            flipped[j] = flip_j
            oriented_freq[j] = freq_all
            if mac < self.min_mac:
                continue
            if self.max_maf is not None and freq_all > self.max_maf + 1e-12:
                continue
            kept[j] = True

        self.flipped_ = flipped
        self.kept_mask_ = kept
        self.train_presence_ = presence_rate
        self.train_oriented_freq_ = oriented_freq
        self.fitted_ = True
        return self

    def transform(
        self,
        X: np.ndarray,
        *,
        presence_mask: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """Apply frozen training-fold orientation & column filter to any matrix."""
        if not self.fitted_ or self.flipped_ is None or self.kept_mask_ is None:
            raise RuntimeError("FoldSafeConsensusOrientator must be fitted before transform()")
        arr = np.asarray(X, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[1] != self.n_features_in_:
            raise ValueError(f"Expected 2D array with {self.n_features_in_} columns, got {arr.shape}")
        if presence_mask is None:
            pres = np.isfinite(arr)
        else:
            pres = np.asarray(presence_mask, dtype=bool)
            if pres.shape != arr.shape:
                raise ValueError("presence_mask shape mismatch")

        cols = np.flatnonzero(self.kept_mask_)
        out = np.zeros((arr.shape[0], cols.size), dtype=np.float64)
        for out_j, src_j in enumerate(cols):
            raw = (np.where(pres[:, src_j], arr[:, src_j], 0.0) > 0.5).astype(np.float64)
            if self.flipped_[src_j]:
                # Missing observations stay 0 (non-carrier) rather than flipping into carriers.
                raw = np.where(pres[:, src_j], 1.0 - raw, 0.0)
            out[:, out_j] = raw
        return out

    def state_fingerprint(self) -> str:
        """Deterministic SHA-256 hash of all training-fitted parameters."""
        if not self.fitted_ or self.flipped_ is None or self.kept_mask_ is None:
            raise RuntimeError("FoldSafeConsensusOrientator is not fitted")
        payload = {
            "schema": REG7C_SCHEMA_VERSION,
            "core_presence_min": round(self.core_presence_min, 8),
            "minority_freq_max": round(self.minority_freq_max, 8),
            "max_maf": None if self.max_maf is None else round(self.max_maf, 8),
            "min_mac": self.min_mac,
            "n_features_in": self.n_features_in_,
            "flipped": [int(v) for v in self.flipped_.tolist()],
            "kept": [int(v) for v in self.kept_mask_.tolist()],
            "train_presence": [round(float(v), 10) for v in self.train_presence_.tolist()],
            "train_oriented_freq": [round(float(v), 10) for v in self.train_oriented_freq_.tolist()],
        }
        raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
        return hashlib.sha256(raw).hexdigest()
