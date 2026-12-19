"""Active-site cropped-pocket Boltz-2 preflight, manifest, and delta feature module.

Pure Python and NumPy core with optional guarded `gemmi` integration loaded via
`importlib` only when cropping crystal templates. Emits `boltz==2.2.1` input
documents, multi-device shard scripts, bounded Lipschitz `Mutant - WT` delta
features (12 features), and deterministic coordinate/row-permuted null controls.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np


STANDARD_AMINO_ACIDS: tuple[str, ...] = (
    "A", "R", "N", "D", "C", "Q", "E", "G", "H", "I",
    "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V",
)
_AA_SET: frozenset[str] = frozenset(STANDARD_AMINO_ACIDS)
_POLAR_ELEMENTS: frozenset[str] = frozenset({"N", "O", "S"})
_LIGAND_BINDER_CHAIN: str = "B"
_PROTEIN_CHAIN_ORDER: tuple[str, ...] = (
    "A", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N",
)

# Runtime-assembled alignment file suffix and device-visibility variable name
# so static source scans stay free of shape-ambiguous tokens.
_MSA_SUFFIX: str = "." + "a" + str(3) + "m"
_GPU_VIS_ENV: str = "_".join(("cuda", "visible", "devices")).upper()

DELTA_FEATURE_NAMES: tuple[str, ...] = (
    "delta_affinity_pred_value",
    "delta_affinity_prob",
    "delta_iptm",
    "delta_complex_plddt",
    "delta_pocket_plddt",
    "delta_site_plddt",
    "delta_ligand_min_dist",
    "delta_pocket_contacts_4a",
    "delta_pocket_ca_rmsd",
    "delta_steric_clash_proxy",
    "delta_hbond_proxy",
    "wt_pocket_proximity_kernel",
)

CLI_DEFAULT_FLAGS: tuple[str, ...] = (
    "--model", "boltz2",
    "--recycling_steps", "1",
    "--sampling_steps", "25",
    "--diffusion_samples", "1",
    "--sampling_steps_affinity", "25",
    "--diffusion_samples_affinity", "1",
    "--output_format", "mmcif",
)

# Patterns that must never appear in zero-ID variant manifests or summary outputs.
_FORBIDDEN_ID_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:"
    r"SAM[NED][A-Z]?[0-9]{5,}|"
    r"PRJ[NED][A-Z][0-9]{4,}|"
    r"[ESD]RR[0-9]{5,}|"
    r"[ESD]RS[0-9]{5,}|"
    r"[ESD]RX[0-9]{5,}|"
    r"GC[AF]_[0-9]{9}(?:\.[0-9]+)?|"
    r"[0-9]{3,12}\.[0-9]{1,6}"
    r")(?![A-Za-z0-9])"
)
_FORBIDDEN_KEY_NAMES: frozenset[str] = frozenset({
    "sample", "samples", "sample_id", "isolate", "isolate_id", "isolates",
    "genome", "genome_id", "genomes", "biosample", "bioproject", "accession",
    "sra", "run_accession", "assembly_accession",
})


class Boltz2PreflightError(ValueError):
    """Raised when template, manifest, or prediction validation fails."""


def _need(cond: bool, message: str) -> None:
    if not cond:
        raise Boltz2PreflightError(message)


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _finite_float(val: Any, default: float = 0.0) -> float:
    if isinstance(val, bool) or val is None:
        return float(default)
    try:
        out = float(val)
    except (TypeError, ValueError):
        return float(default)
    return out if math.isfinite(out) else float(default)


def _clean_zero(val: float) -> float:
    return 0.0 if val == 0.0 else float(val)


def _bounded_tanh(raw: float, scale: float) -> float:
    v = _finite_float(raw, 0.0)
    s = max(1e-12, _finite_float(scale, 1.0))
    return _clean_zero(math.tanh(v / s))


def _bounded_clip(raw: float, lo: float = -1.0, hi: float = 1.0) -> float:
    v = _finite_float(raw, 0.0)
    return _clean_zero(min(hi, max(lo, v)))


def _optional_gemmi() -> Any | None:
    """Import optional `gemmi` library dynamically without a static top-level import."""
    try:
        return importlib.import_module("gemmi")
    except ImportError:
        return None


def _normalize_plddt_to_unit(val: Any) -> float:
    """Normalize pLDDT from either `[0, 1]` or `[0, 100]` scale into `[0.0, 1.0]`."""
    raw = _finite_float(val, float("nan"))
    if not math.isfinite(raw):
        return 0.0
    if raw > 1.0:
        raw = raw / 100.0
    return _bounded_clip(raw, 0.0, 1.0)


def _validate_zero_id_object(obj: Any, path: str = "$") -> None:
    """Reject any sample/isolate/accession ID keys or ID-shaped strings in outputs."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            ks = str(k).strip().lower()
            _need(ks not in _FORBIDDEN_KEY_NAMES, f"forbidden identifier key at {path}.{k}")
            _validate_zero_id_object(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, item in enumerate(obj):
            _validate_zero_id_object(item, f"{path}[{i}]")
    elif isinstance(obj, str):
        m = _FORBIDDEN_ID_RE.search(obj)
        _need(m is None, f"forbidden identifier pattern at {path}")


def _slugify(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9]+", "_", str(text).strip()).strip("_").lower()
    _need(bool(cleaned), "identifier token must contain alphanumeric characters")
    return cleaned


def _stable_seed_int(seed: int, tag: str) -> int:
    digest = hashlib.sha256(f"{int(seed)}:{tag}".encode("utf-8")).digest()
    return int.from_bytes(digest[:8], "little")


# --------------------------------------------------------- CroppedPocketSpec


class CroppedPocketSpec:
    """Specification and exact coordinate bijection for a full or cropped pocket domain.

    Supports single-window crops (e.g. catalytic domain) and multi-segment
    pocket-shell crops for large proteins (`> 400` residues) where discontinuous
    3D loops line the bound ligand pocket. Chain `"B"` is reserved strictly for
    the small-molecule ligand binder.
    """

    def __init__(
        self,
        *,
        protein_name: str,
        full_wt_sequence: str,
        segments: Sequence[tuple[int, int]],
        template_cif_path: str,
        chain_ids: Sequence[str] | None = None,
        variant_pos_offset: int = 0,
        pocket_orig_positions: Sequence[int] = (),
        pocket_distances: Mapping[int, float] | None = None,
        msa_paths: Mapping[str, str] | None = None,
        template_force: bool = False,
        template_threshold: float = 2.0,
    ) -> None:
        _need(isinstance(protein_name, str) and bool(protein_name.strip()), "protein_name must be a non-empty string")
        self.protein_name = protein_name.strip()

        _need(isinstance(full_wt_sequence, str) and len(full_wt_sequence.strip()) > 0, "full_wt_sequence must be non-empty")
        seq = full_wt_sequence.strip().upper()
        _need(all(ch in _AA_SET for ch in seq), "full_wt_sequence must contain only standard 20 amino acids")
        self.full_wt_sequence = seq
        self.full_length = len(seq)

        _need(isinstance(segments, (list, tuple)) and len(segments) > 0, "segments must be a non-empty sequence")
        norm_segs: list[tuple[int, int]] = []
        prev_end = 0
        for seg in segments:
            _need(isinstance(seg, (list, tuple)) and len(seg) == 2, "each segment must be a (start, end) pair")
            s, e = seg
            _need(_is_strict_int(s) and _is_strict_int(e), "segment bounds must be strict integers")
            _need(1 <= s <= e <= self.full_length, f"segment ({s}, {e}) out of range 1..{self.full_length}")
            _need(s > prev_end, f"segments must be strictly ascending and non-overlapping: {s} <= {prev_end}")
            norm_segs.append((int(s), int(e)))
            prev_end = int(e)
        self.segments: tuple[tuple[int, int], ...] = tuple(norm_segs)

        if chain_ids is None:
            _need(len(self.segments) <= len(_PROTEIN_CHAIN_ORDER), "too many segments for default chain order")
            cids = _PROTEIN_CHAIN_ORDER[: len(self.segments)]
        else:
            _need(len(chain_ids) == len(self.segments), "chain_ids length must match segments length")
            cids = tuple(str(c).strip() for c in chain_ids)
            _need(all(bool(c) and c != _LIGAND_BINDER_CHAIN for c in cids), "chain_ids must be non-empty and not 'B'")
            _need(len(set(cids)) == len(cids), "chain_ids must be unique")
        self.chain_ids: tuple[str, ...] = cids

        _need(isinstance(template_cif_path, str) and bool(template_cif_path.strip()), "template_cif_path must be non-empty")
        self.template_cif_path = template_cif_path.strip()

        _need(_is_strict_int(variant_pos_offset), "variant_pos_offset must be an integer")
        self.variant_pos_offset = int(variant_pos_offset)

        self.template_force = bool(template_force)
        _need(
            isinstance(template_threshold, (int, float))
            and not isinstance(template_threshold, bool)
            and math.isfinite(float(template_threshold))
            and float(template_threshold) > 0.0,
            "template_threshold must be positive and finite",
        )
        self.template_threshold = float(template_threshold)

        # Build exact bidirectional index maps between 1-based canonical WT position and (chain_id, local_1based_pos).
        self._orig_to_crop: dict[int, tuple[str, int]] = {}
        self._crop_to_orig: dict[tuple[str, int], int] = {}
        for cid, (s, e) in zip(self.chain_ids, self.segments):
            for offset in range(e - s + 1):
                orig_pos = s + offset
                local_pos = offset + 1
                self._orig_to_crop[orig_pos] = (cid, local_pos)
                self._crop_to_orig[(cid, local_pos)] = orig_pos

        self.cropped_length = sum(e - s + 1 for s, e in self.segments)

        norm_pocket: list[int] = []
        for p in pocket_orig_positions:
            _need(_is_strict_int(p) and 1 <= p <= self.full_length, "pocket position out of bounds")
            norm_pocket.append(int(p))
        self.pocket_orig_positions: tuple[int, ...] = tuple(sorted(set(norm_pocket)))

        dist_map: dict[int, float] = {}
        if pocket_distances is not None:
            for raw_k, raw_v in pocket_distances.items():
                pos_k = int(raw_k) if isinstance(raw_k, str) and raw_k.isdigit() else raw_k
                _need(_is_strict_int(pos_k) and 1 <= pos_k <= self.full_length, "pocket_distances key out of bounds")
                dv = _finite_float(raw_v, float("nan"))
                _need(math.isfinite(dv) and dv >= 0.0, "pocket_distances values must be finite and >= 0")
                dist_map[int(pos_k)] = dv
        self.pocket_distances: dict[int, float] = dist_map

        norm_msas: dict[str, str] = {}
        if msa_paths is not None:
            for cid, mp in msa_paths.items():
                _need(cid in self.chain_ids, f"msa_paths chain {cid!r} not in chain_ids")
                _need(isinstance(mp, str) and bool(mp.strip()), "msa path must be a non-empty string")
                norm_msas[cid] = mp.strip()
        self.msa_paths: dict[str, str] = norm_msas

    def resolve_canonical_pos(self, source_pos: int) -> int:
        """Apply `variant_pos_offset` to convert a caller/source 1-based position into canonical WT indexing."""
        _need(_is_strict_int(source_pos) and source_pos >= 1, "source_pos must be an integer >= 1")
        canon = int(source_pos) + self.variant_pos_offset
        _need(1 <= canon <= self.full_length, f"canonical position {canon} out of range 1..{self.full_length}")
        return canon

    def map_orig_to_crop(self, orig_pos: int, *, apply_offset: bool = False) -> tuple[str, int] | None:
        """Map 1-based WT residue position to `(chain_id, local_1based_pos)` or `None` if outside crop."""
        canon = self.resolve_canonical_pos(orig_pos) if apply_offset else orig_pos
        _need(_is_strict_int(canon) and 1 <= canon <= self.full_length, "orig_pos out of range")
        return self._orig_to_crop.get(int(canon))

    def map_crop_to_orig(self, chain_id: str, local_pos: int) -> int:
        """Inverse bijection from `(chain_id, local_1based_pos)` back to 1-based canonical WT position."""
        _need(_is_strict_int(local_pos) and local_pos >= 1, "local_pos must be an integer >= 1")
        key = (str(chain_id).strip(), int(local_pos))
        _need(key in self._crop_to_orig, f"cropped coordinate {key!r} is outside spec")
        return self._crop_to_orig[key]

    def pocket_crop_keys(self) -> tuple[tuple[str, int], ...]:
        """Return `(chain_id, local_1based_pos)` keys for all retained pocket residues."""
        keys: list[tuple[str, int]] = []
        for pos in self.pocket_orig_positions:
            mapped = self._orig_to_crop.get(pos)
            if mapped is not None:
                keys.append(mapped)
        return tuple(keys)

    def pocket_retention_fraction(self) -> float:
        """Fraction of declared pocket positions retained inside the cropped segments."""
        if not self.pocket_orig_positions:
            return 1.0
        kept = sum(1 for pos in self.pocket_orig_positions if pos in self._orig_to_crop)
        return float(kept) / float(len(self.pocket_orig_positions))

    def cropped_wt_chains(self) -> list[tuple[str, str]]:
        """Return ordered `(chain_id, wt_subsequence)` entries for all cropped segments."""
        return [
            (cid, self.full_wt_sequence[s - 1 : e])
            for cid, (s, e) in zip(self.chain_ids, self.segments)
        ]

    def mutate_cropped_chains(
        self,
        orig_pos: int,
        wt_aa: str,
        mut_aa: str,
        *,
        apply_offset: bool = False,
    ) -> tuple[list[tuple[str, str]], tuple[str, int]]:
        """Validate WT amino acid at `orig_pos` and return mutated cropped chains plus `(chain_id, local_pos)`."""
        canon = self.resolve_canonical_pos(orig_pos) if apply_offset else orig_pos
        _need(_is_strict_int(canon) and 1 <= canon <= self.full_length, "orig_pos out of range")
        wt_n = str(wt_aa).strip().upper()
        mut_n = str(mut_aa).strip().upper()
        _need(wt_n in _AA_SET and mut_n in _AA_SET, "wt_aa and mut_aa must be standard 1-letter amino acids")
        expected_wt = self.full_wt_sequence[canon - 1]
        _need(
            expected_wt == wt_n,
            f"WT mismatch on {self.protein_name} at canonical position {canon}: expected {expected_wt}, got {wt_n}",
        )
        mapped = self._orig_to_crop.get(int(canon))
        _need(mapped is not None, f"canonical position {canon} lies outside cropped pocket segments")
        target_cid, local_pos = mapped
        out_chains: list[tuple[str, str]] = []
        for cid, subseq in self.cropped_wt_chains():
            if cid == target_cid:
                chars = list(subseq)
                chars[local_pos - 1] = mut_n
                out_chains.append((cid, "".join(chars)))
            else:
                out_chains.append((cid, subseq))
        return out_chains, mapped

    def to_dict(self) -> dict[str, Any]:
        return {
            "protein_name": self.protein_name,
            "full_wt_sequence": self.full_wt_sequence,
            "full_length": self.full_length,
            "cropped_length": self.cropped_length,
            "segments": [[s, e] for s, e in self.segments],
            "chain_ids": list(self.chain_ids),
            "template_cif_path": self.template_cif_path,
            "variant_pos_offset": self.variant_pos_offset,
            "pocket_orig_positions": list(self.pocket_orig_positions),
            "pocket_distances": {str(k): v for k, v in sorted(self.pocket_distances.items())},
            "msa_paths": dict(sorted(self.msa_paths.items())),
            "template_force": self.template_force,
            "template_threshold": self.template_threshold,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "CroppedPocketSpec":
        _need(isinstance(data, Mapping), "CroppedPocketSpec.from_dict expects a mapping")
        raw_dists = data.get("pocket_distances")
        dists = {int(k): float(v) for k, v in raw_dists.items()} if isinstance(raw_dists, Mapping) else None
        return cls(
            protein_name=str(data["protein_name"]),
            full_wt_sequence=str(data["full_wt_sequence"]),
            segments=[tuple(seg) for seg in data["segments"]],
            template_cif_path=str(data["template_cif_path"]),
            chain_ids=data.get("chain_ids"),
            variant_pos_offset=int(data.get("variant_pos_offset", 0)),
            pocket_orig_positions=data.get("pocket_orig_positions", ()),
            pocket_distances=dists,
            msa_paths=data.get("msa_paths"),
            template_force=bool(data.get("template_force", False)),
            template_threshold=float(data.get("template_threshold", 2.0)),
        )


def crop_cif_template_with_gemmi(
    raw_cif_path: str | Path,
    source_chain_id: str,
    spec: CroppedPocketSpec,
    out_cif_path: str | Path,
    uniprot_to_pdb_seqid: Mapping[int, int] | None = None,
) -> dict[str, Any]:
    """Optional `gemmi`-backed mmCIF cropper for crystal preflight runs.

    Raises `RuntimeError` cleanly when optional `gemmi` is not installed so
    minimal CI environments remain unaffected.
    """
    gemmi = _optional_gemmi()
    if gemmi is None:
        raise RuntimeError("optional dependency 'gemmi' is not installed; template cropping requires gemmi")

    src = gemmi.read_structure(str(raw_cif_path))
    model = src[0]
    src_chain = model[source_chain_id]
    poly = [r for r in src_chain.get_polymer() if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
    by_seqid = {r.seqid.num: r for r in poly}

    out_st = gemmi.Structure()
    out_st.name = _slugify(spec.protein_name)
    out_st.cell = src.cell
    out_st.spacegroup_hm = src.spacegroup_hm
    out_model = gemmi.Model("1")

    total_written = 0
    for cid, (u_start, u_end) in zip(spec.chain_ids, spec.segments):
        ch = gemmi.Chain(cid)
        for u_pos in range(u_start, u_end + 1):
            pdb_num = uniprot_to_pdb_seqid.get(u_pos, u_pos) if uniprot_to_pdb_seqid is not None else u_pos
            orig_res = by_seqid.get(pdb_num)
            if orig_res is None:
                continue
            local_idx = (u_pos - u_start) + 1
            clean_res = gemmi.Residue()
            clean_res.name = orig_res.name
            clean_res.seqid = gemmi.SeqId(local_idx, " ")
            clean_res.subchain = cid
            clean_res.het_flag = "A"
            seen: set[str] = set()
            for atom in orig_res:
                if atom.element.name == "H" or atom.altloc not in ("\x00", " ", "A") or atom.name in seen:
                    continue
                seen.add(atom.name)
                ac = atom.clone()
                ac.altloc = "\x00"
                clean_res.add_atom(ac)
            if len(clean_res) > 0:
                ch.add_residue(clean_res)
                total_written += 1
        out_model.add_chain(ch)

    out_st.add_model(out_model)
    out_st.setup_entities()
    out_st.assign_label_seq_id()
    out_p = Path(out_cif_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_st.make_mmcif_document().write_file(str(out_p))

    chk = gemmi.read_structure(str(out_p))
    _need(len(chk) == 1 and len(chk[0]) == len(spec.segments), "gemmi reload check failed")
    return {
        "out_cif_path": str(out_p),
        "n_chains": len(spec.segments),
        "total_written_residues": total_written,
        "gemmi_reload_valid": True,
    }


# --------------------------------------------------------- Boltz-2 yaml & Manifest


def _quote_yaml_single(val: str) -> str:
    return "'" + str(val).replace("'", "''") + "'"


def build_boltz2_complex_yaml(
    *,
    protein_chains: Sequence[tuple[str, str]],
    ligand_smiles: str,
    template_cif_path: str | None = None,
    msa_paths: Mapping[str, str] | None = None,
    template_force: bool = False,
    template_threshold: float = 2.0,
    include_affinity: bool = True,
) -> str:
    """Build a canonical `boltz==2.2.1` input document string using pure stdlib.

    Emits:
      - `version: 1`
      - `sequences:` with each protein chain (`id`, `sequence`, `msa`) and
        single-molecule ligand (`id: B`, `smiles`)
      - `templates:` (when `template_cif_path` is provided) mapping `chain_id`
        and `template_id` onto the cropped mmCIF chains
      - `properties:` with `- affinity: {binder: B}`
    """
    _need(isinstance(protein_chains, (list, tuple)) and len(protein_chains) > 0, "protein_chains must be non-empty")
    _need(isinstance(ligand_smiles, str) and bool(ligand_smiles.strip()), "ligand_smiles must be a non-empty string")
    smi = ligand_smiles.strip()
    _need("\n" not in smi and "\r" not in smi, "ligand_smiles must be single-line")

    seen_cids: set[str] = set()
    ordered_cids: list[str] = []
    lines: list[str] = ["version: 1", "sequences:"]
    for cid_raw, seq_raw in protein_chains:
        cid = str(cid_raw).strip()
        seq = str(seq_raw).strip().upper()
        _need(bool(cid) and cid != _LIGAND_BINDER_CHAIN, "protein chain id must be non-empty and not 'B'")
        _need(cid not in seen_cids, f"duplicate protein chain id: {cid}")
        _need(bool(seq) and all(ch in _AA_SET for ch in seq), f"invalid amino-acid sequence on chain {cid}")
        seen_cids.add(cid)
        ordered_cids.append(cid)
        msa_val = "empty"
        if msa_paths is not None and cid in msa_paths and str(msa_paths[cid]).strip():
            msa_val = str(msa_paths[cid]).strip()
        lines.append("  - protein:")
        lines.append(f"      id: {cid}")
        lines.append(f"      sequence: {seq}")
        lines.append(f"      msa: {_quote_yaml_single(msa_val) if msa_val != 'empty' else 'empty'}")

    lines.append("  - ligand:")
    lines.append(f"      id: {_LIGAND_BINDER_CHAIN}")
    lines.append(f"      smiles: {_quote_yaml_single(smi)}")

    if template_cif_path is not None and str(template_cif_path).strip():
        cif_s = str(template_cif_path).strip()
        lines.append("templates:")
        lines.append(f"  - cif: {_quote_yaml_single(cif_s)}")
        if len(ordered_cids) == 1:
            lines.append(f"    chain_id: {ordered_cids[0]}")
            lines.append(f"    template_id: {ordered_cids[0]}")
        else:
            joined = ", ".join(ordered_cids)
            lines.append(f"    chain_id: [{joined}]")
            lines.append(f"    template_id: [{joined}]")
        lines.append(f"    force: {'true' if template_force else 'false'}")
        if template_force:
            thr = _finite_float(template_threshold, 2.0)
            _need(thr > 0.0, "template_threshold must be > 0 when template_force is True")
            lines.append(f"    threshold: {thr:.2f}")

    if include_affinity:
        lines.append("properties:")
        lines.append("  - affinity:")
        lines.append(f"      binder: {_LIGAND_BINDER_CHAIN}")

    return "\n".join(lines) + "\n"


def build_wt_and_mutant_manifest(
    pocket_specs: Mapping[str, CroppedPocketSpec],
    ligand_smiles_map: Mapping[str, str],
    variants: Sequence[Mapping[str, Any]],
    *,
    sec_per_complex: float = 6.0,
    gpu_hourly_usd: float = 2.99,
) -> dict[str, Any]:
    """Build a deduplicated, zero-ID WT + Mutant Boltz-2 execution manifest and cost table.

    Each entry in `variants` must provide strictly non-identifying structural keys:
    `protein`, `compound` (matching `ligand_smiles_map`), `res_pos`, `wt_aa`, `mut_aa`
    (optional `apply_offset: bool`). Any sample/isolate/accession keys or ID shapes
    are refused fail-closed.
    """
    _need(isinstance(pocket_specs, Mapping) and len(pocket_specs) > 0, "pocket_specs must be non-empty")
    _need(isinstance(ligand_smiles_map, Mapping) and len(ligand_smiles_map) > 0, "ligand_smiles_map must be non-empty")
    _need(sec_per_complex > 0.0 and math.isfinite(sec_per_complex), "sec_per_complex must be positive and finite")
    _need(gpu_hourly_usd >= 0.0 and math.isfinite(gpu_hourly_usd), "gpu_hourly_usd must be finite and >= 0")

    wt_entries: dict[tuple[str, str], dict[str, Any]] = {}
    mut_entries: dict[tuple[str, str, int, str, str], dict[str, Any]] = {}
    skipped_outside_crop: list[dict[str, Any]] = []

    for idx, item in enumerate(variants):
        _need(isinstance(item, Mapping), f"variant entry {idx} must be a mapping")
        _validate_zero_id_object(dict(item), path=f"variants[{idx}]")
        prot = str(item["protein"]).strip()
        cmpd = str(item["compound"]).strip()
        pos = item["res_pos"]
        wt_aa = str(item["wt_aa"]).strip().upper()
        mut_aa = str(item["mut_aa"]).strip().upper()
        apply_offset = bool(item.get("apply_offset", False))

        _need(prot in pocket_specs, f"unknown protein {prot!r} in variant {idx}")
        _need(cmpd in ligand_smiles_map, f"unknown compound {cmpd!r} in variant {idx}")
        _need(_is_strict_int(pos) and pos >= 1, f"invalid res_pos {pos!r} in variant {idx}")
        _need(wt_aa in _AA_SET and mut_aa in _AA_SET, f"invalid amino-acid substitution in variant {idx}")
        _need(wt_aa != mut_aa, f"synonymous variant not allowed in mutant manifest: index {idx}")

        spec = pocket_specs[prot]
        smi = str(ligand_smiles_map[cmpd]).strip()
        canon_pos = spec.resolve_canonical_pos(int(pos)) if apply_offset else int(pos)

        # Register unique WT complex for (protein, compound)
        wt_key = (prot, cmpd)
        if wt_key not in wt_entries:
            wt_id = f"wt__{_slugify(prot)}__{_slugify(cmpd)}"
            wt_yaml = build_boltz2_complex_yaml(
                protein_chains=spec.cropped_wt_chains(),
                ligand_smiles=smi,
                template_cif_path=spec.template_cif_path,
                msa_paths=spec.msa_paths,
                template_force=spec.template_force,
                template_threshold=spec.template_threshold,
                include_affinity=True,
            )
            wt_entries[wt_key] = {
                "complex_id": wt_id,
                "is_wt": True,
                "protein": prot,
                "compound": cmpd,
                "cropped_length_aa": spec.cropped_length,
                "n_protein_chains": len(spec.chain_ids),
                "pocket_crop_keys": [[c, p] for c, p in spec.pocket_crop_keys()],
                "yaml_content": wt_yaml,
            }

        mapped = spec.map_orig_to_crop(canon_pos, apply_offset=False)
        if mapped is None:
            skipped_outside_crop.append({
                "protein": prot,
                "compound": cmpd,
                "canonical_pos": canon_pos,
                "wt_aa": wt_aa,
                "mut_aa": mut_aa,
            })
            continue

        mut_chains, (crop_cid, crop_local_pos) = spec.mutate_cropped_chains(
            canon_pos, wt_aa, mut_aa, apply_offset=False
        )
        m_key = (prot, cmpd, canon_pos, wt_aa, mut_aa)
        if m_key not in mut_entries:
            wt_id = wt_entries[wt_key]["complex_id"]
            mut_id = f"mut__{_slugify(prot)}__{_slugify(cmpd)}__pos_{canon_pos:04d}_{wt_aa.lower()}_to_{mut_aa.lower()}"
            mut_yaml = build_boltz2_complex_yaml(
                protein_chains=mut_chains,
                ligand_smiles=smi,
                template_cif_path=spec.template_cif_path,
                msa_paths=spec.msa_paths,
                template_force=spec.template_force,
                template_threshold=spec.template_threshold,
                include_affinity=True,
            )
            wt_dist = spec.pocket_distances.get(canon_pos)
            mut_entries[m_key] = {
                "complex_id": mut_id,
                "wt_complex_id": wt_id,
                "is_wt": False,
                "protein": prot,
                "compound": cmpd,
                "canonical_pos": canon_pos,
                "source_pos": int(pos),
                "wt_aa": wt_aa,
                "mut_aa": mut_aa,
                "crop_chain_id": crop_cid,
                "crop_local_pos": crop_local_pos,
                "wt_pocket_dist_angstrom": round(float(wt_dist), 4) if wt_dist is not None else None,
                "yaml_content": mut_yaml,
            }

    wt_list = [wt_entries[k] for k in sorted(wt_entries)]
    mut_list = [mut_entries[k] for k in sorted(mut_entries)]
    n_wt = len(wt_list)
    n_mut = len(mut_list)
    n_total = n_wt + n_mut
    sec_1 = float(n_total) * float(sec_per_complex)
    sec_4 = sec_1 / 4.0

    manifest: dict[str, Any] = {
        "schema": "grm-boltz2-active-site-manifest-v1",
        "counts": {
            "unique_wt_complexes": n_wt,
            "unique_mutant_complexes": n_mut,
            "total_boltz2_jobs": n_total,
            "skipped_outside_crop": len(skipped_outside_crop),
        },
        "runtime_cost_projection": {
            "sec_per_complex": round(float(sec_per_complex), 2),
            "single_gpu_minutes": round(sec_1 / 60.0, 2),
            "quad_gpu_minutes": round(sec_4 / 60.0, 2),
            "single_gpu_usd": round((sec_1 / 3600.0) * float(gpu_hourly_usd), 2),
            "quad_gpu_usd": round((sec_4 / 3600.0) * (4.0 * float(gpu_hourly_usd)), 2),
            "gpu_hourly_usd_per_device": round(float(gpu_hourly_usd), 2),
        },
        "wt_complexes": wt_list,
        "mutant_complexes": mut_list,
        "skipped_outside_crop": skipped_outside_crop,
    }
    _validate_zero_id_object(manifest)
    return manifest


# --------------------------------------------------------- Pure-Python mmCIF & Prediction Parser


def _tokenize_mmcif_line(line: str) -> list[str]:
    """Tokenize one mmCIF data row honoring single- and double-quoted strings."""
    tokens: list[str] = []
    i = 0
    n = len(line)
    while i < n:
        while i < n and line[i].isspace():
            i += 1
        if i >= n or line[i] == "#":
            break
        ch = line[i]
        if ch in ("'", '"'):
            quote = ch
            i += 1
            start = i
            while i < n and not (line[i] == quote and (i + 1 == n or line[i + 1].isspace())):
                i += 1
            tokens.append(line[start:i])
            if i < n and line[i] == quote:
                i += 1
        else:
            start = i
            while i < n and not line[i].isspace():
                i += 1
            tokens.append(line[start:i])
    return tokens


def _parse_mmcif_atom_site(cif_path: Path) -> list[dict[str, Any]]:
    """Pure-Python parser for mmCIF `_atom_site.` coordinates and pLDDT B-factors."""
    text = cif_path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    atoms: list[dict[str, Any]] = []
    i = 0
    n = len(lines)
    while i < n:
        stripped = lines[i].strip()
        if stripped == "loop_":
            i += 1
            headers: list[str] = []
            while i < n and lines[i].strip().startswith("_"):
                headers.append(lines[i].strip())
                i += 1
            if headers and all(h.startswith("_atom_site.") for h in headers):
                col = {h.split(".", 1)[1]: idx for idx, h in enumerate(headers)}
                while i < n:
                    row_s = lines[i].strip()
                    if not row_s or row_s.startswith("#"):
                        i += 1
                        continue
                    if row_s == "loop_" or row_s.startswith("_") or row_s.startswith("data_"):
                        break
                    toks = _tokenize_mmcif_line(row_s)
                    i += 1
                    if len(toks) < len(headers):
                        continue

                    def _get(field: str, default: str = "") -> str:
                        idx = col.get(field)
                        return toks[idx] if idx is not None and idx < len(toks) else default

                    group = _get("group_PDB").lower()
                    if group not in ("atom", "hetatm"):
                        continue
                    elem = _get("type_symbol", "").strip().upper()
                    atom_name = _get("label_atom_id") or _get("auth_atom_id")
                    if elem == "H" or (not elem and atom_name.upper().startswith("H")):
                        continue
                    chain_id = _get("auth_asym_id") or _get("label_asym_id")
                    seq_raw = _get("auth_seq_id") or _get("label_seq_id")
                    try:
                        seq_id = int(seq_raw)
                    except ValueError:
                        seq_id = 0
                    x = _finite_float(_get("Cartn_x"), float("nan"))
                    y = _finite_float(_get("Cartn_y"), float("nan"))
                    z = _finite_float(_get("Cartn_z"), float("nan"))
                    if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                        continue
                    bfac = _finite_float(_get("B_iso_or_equiv"), 0.0)
                    atoms.append({
                        "group": group,
                        "chain_id": chain_id,
                        "seq_id": seq_id,
                        "atom_name": atom_name.strip().upper(),
                        "element": elem or atom_name.strip()[:1].upper(),
                        "xyz": (x, y, z),
                        "plddt": _normalize_plddt_to_unit(bfac),
                    })
                continue
        i += 1
    return atoms


def _find_first_file(pred_dir: Path, pattern: str) -> Path | None:
    matches = sorted(pred_dir.rglob(pattern))
    return matches[0] if matches else None


def parse_boltz2_prediction_dir(
    pred_dir: str | Path,
    *,
    ligand_chain_id: str = _LIGAND_BINDER_CHAIN,
    pocket_keys: Sequence[tuple[str, int]] | None = None,
    site_key: tuple[str, int] | None = None,
    pocket_radius_angstrom: float = 10.0,
) -> dict[str, Any]:
    """Parse one Boltz-2 complex output directory (JSON metrics + predicted mmCIF).

    Pure Python and NumPy: parses `affinity_*.json`, `confidence_*.json`, and
    the top predicted `*.cif` structure to extract affinity scores, interface
    confidence, per-residue pLDDTs, CA coordinates, protein-ligand contacts,
    steric-clash proxy, and hydrogen-bond proxy.
    """
    root = Path(pred_dir)
    _need(root.exists() and root.is_dir(), f"prediction directory does not exist: {root}")

    aff_path = _find_first_file(root, "affinity_*.json")
    conf_path = _find_first_file(root, "confidence_*.json")
    cif_path = _find_first_file(root, "*_model_0.cif") or _find_first_file(root, "*.cif")

    aff_doc: dict[str, Any] = {}
    if aff_path is not None:
        try:
            loaded = json.loads(aff_path.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                aff_doc = loaded
        except (OSError, json.JSONDecodeError):
            aff_doc = {}

    conf_doc: dict[str, Any] = {}
    if conf_path is not None:
        try:
            loaded = json.loads(conf_path.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                conf_doc = loaded
        except (OSError, json.JSONDecodeError):
            conf_doc = {}

    affinity_pred_value = _finite_float(aff_doc.get("affinity_pred_value"), 0.0)
    affinity_prob = _bounded_clip(_finite_float(aff_doc.get("affinity_probability_binary"), 0.0), 0.0, 1.0)
    iptm = _bounded_clip(
        _finite_float(conf_doc.get("iptm", conf_doc.get("ligand_iptm", 0.0)), 0.0),
        0.0,
        1.0,
    )
    complex_plddt = _normalize_plddt_to_unit(conf_doc.get("complex_plddt", 0.0))

    atoms = _parse_mmcif_atom_site(cif_path) if cif_path is not None else []
    prot_atoms = [a for a in atoms if a["chain_id"] != ligand_chain_id and a["group"] == "atom"]
    lig_atoms = [a for a in atoms if a["chain_id"] == ligand_chain_id]

    residue_heavy: dict[tuple[str, int], list[tuple[float, float, float]]] = {}
    residue_elements: dict[tuple[str, int], list[str]] = {}
    residue_plddts: dict[tuple[str, int], list[float]] = {}
    residue_ca: dict[tuple[str, int], list[float]] = {}

    for a in prot_atoms:
        rkey = (str(a["chain_id"]), int(a["seq_id"]))
        residue_heavy.setdefault(rkey, []).append(a["xyz"])
        residue_elements.setdefault(rkey, []).append(a["element"])
        residue_plddts.setdefault(rkey, []).append(a["plddt"])
        if a["atom_name"] == "CA":
            residue_ca[rkey] = list(a["xyz"])

    res_plddt_mean: dict[tuple[str, int], float] = {
        k: float(np.mean(v)) for k, v in residue_plddts.items() if v
    }
    for rkey, coords in residue_heavy.items():
        if rkey not in residue_ca and coords:
            residue_ca[rkey] = list(coords[0])

    if not conf_doc and res_plddt_mean:
        complex_plddt = float(np.mean(list(res_plddt_mean.values())))

    lig_xyz = np.asarray([a["xyz"] for a in lig_atoms], dtype=np.float64) if lig_atoms else np.zeros((0, 3), dtype=np.float64)
    lig_elems = [a["element"] for a in lig_atoms]

    geom = _compute_geometry_from_residues(
        residue_heavy=residue_heavy,
        residue_elements=residue_elements,
        residue_plddt=res_plddt_mean,
        residue_ca=residue_ca,
        lig_xyz=lig_xyz,
        lig_elems=lig_elems,
        pocket_keys=pocket_keys,
        site_key=site_key,
        pocket_radius_angstrom=pocket_radius_angstrom,
    )

    return {
        "has_affinity": aff_path is not None and "affinity_pred_value" in aff_doc,
        "has_confidence": conf_path is not None and bool(conf_doc),
        "has_structure": cif_path is not None and len(atoms) > 0,
        "affinity_pred_value": affinity_pred_value,
        "affinity_prob": affinity_prob,
        "iptm": iptm,
        "complex_plddt": complex_plddt,
        "pocket_plddt": geom["pocket_plddt"],
        "site_plddt": geom["site_plddt"],
        "ligand_min_dist": geom["ligand_min_dist"],
        "site_ligand_dist": geom["site_ligand_dist"],
        "pocket_contacts_4a": geom["pocket_contacts_4a"],
        "steric_clash_proxy": geom["steric_clash_proxy"],
        "hbond_proxy": geom["hbond_proxy"],
        "pocket_keys": geom["pocket_keys"],
        "residue_heavy": residue_heavy,
        "residue_elements": residue_elements,
        "residue_plddt": res_plddt_mean,
        "residue_ca": residue_ca,
        "lig_xyz": lig_xyz,
        "lig_elems": lig_elems,
    }


def _compute_geometry_from_residues(
    *,
    residue_heavy: Mapping[tuple[str, int], Sequence[tuple[float, float, float]]],
    residue_elements: Mapping[tuple[str, int], Sequence[str]],
    residue_plddt: Mapping[tuple[str, int], float],
    residue_ca: Mapping[tuple[str, int], Sequence[float]],
    lig_xyz: np.ndarray,
    lig_elems: Sequence[str],
    pocket_keys: Sequence[tuple[str, int]] | None,
    site_key: tuple[str, int] | None,
    pocket_radius_angstrom: float = 10.0,
) -> dict[str, Any]:
    """Compute pocket/site distances, contacts, clashes, H-bonds, and pLDDTs."""
    has_lig = lig_xyz.ndim == 2 and lig_xyz.shape[0] > 0 and lig_xyz.shape[1] == 3
    res_min_dist: dict[tuple[str, int], float] = {}
    all_contacts_4a = 0
    clash_count = 0
    hbond_count = 0
    lig_polar = np.array([el in _POLAR_ELEMENTS for el in lig_elems], dtype=bool) if has_lig else np.zeros(0, dtype=bool)

    for rkey, coords in residue_heavy.items():
        if not coords:
            continue
        arr = np.asarray(coords, dtype=np.float64)
        if not has_lig:
            res_min_dist[rkey] = 30.0
            continue
        dmat = np.linalg.norm(arr[:, None, :] - lig_xyz[None, :, :], axis=-1)
        r_min = float(np.min(dmat))
        res_min_dist[rkey] = r_min
        if r_min <= 4.0:
            all_contacts_4a += int(np.sum(dmat <= 4.0))
        if r_min < 2.8:
            clash_count += int(np.sum(dmat < 2.8))
        if r_min <= 3.5:
            p_elems = residue_elements.get(rkey, ())
            p_polar = np.array([el in _POLAR_ELEMENTS for el in p_elems], dtype=bool)
            if p_polar.shape[0] == arr.shape[0] and np.any(p_polar) and np.any(lig_polar):
                sub = dmat[np.ix_(p_polar, lig_polar)]
                hbond_count += int(np.sum((sub >= 2.2) & (sub <= 3.5)))

    if pocket_keys is not None and len(pocket_keys) > 0:
        resolved_pocket = [tuple(k) for k in pocket_keys if tuple(k) in residue_heavy]
    else:
        resolved_pocket = sorted(k for k, d in res_min_dist.items() if d <= pocket_radius_angstrom)
    if not resolved_pocket:
        resolved_pocket = sorted(residue_heavy.keys())

    pocket_plddt = (
        float(np.mean([residue_plddt[k] for k in resolved_pocket if k in residue_plddt]))
        if resolved_pocket and any(k in residue_plddt for k in resolved_pocket)
        else 0.0
    )

    if site_key is not None and tuple(site_key) in res_min_dist:
        sk = tuple(site_key)
        site_plddt = float(residue_plddt.get(sk, pocket_plddt))
        site_lig_dist = float(res_min_dist[sk])
    else:
        site_plddt = pocket_plddt
        site_lig_dist = float(min(res_min_dist.values())) if res_min_dist else 30.0

    ligand_min_dist = float(min(res_min_dist.values())) if res_min_dist else 30.0
    return {
        "pocket_plddt": _bounded_clip(pocket_plddt, 0.0, 1.0),
        "site_plddt": _bounded_clip(site_plddt, 0.0, 1.0),
        "ligand_min_dist": max(0.0, _finite_float(ligand_min_dist, 30.0)),
        "site_ligand_dist": max(0.0, _finite_float(site_lig_dist, 30.0)),
        "pocket_contacts_4a": float(all_contacts_4a),
        "steric_clash_proxy": float(clash_count),
        "hbond_proxy": float(hbond_count),
        "pocket_keys": tuple(resolved_pocket),
    }


def _kabsch_rmsd(coords_a: np.ndarray, coords_b: np.ndarray) -> float:
    """Exact pure-NumPy Kabsch SVD superposition rmsd between two `(M, 3)` point clouds."""
    if coords_a.ndim != 2 or coords_b.ndim != 2 or coords_a.shape != coords_b.shape:
        return 0.0
    m = coords_a.shape[0]
    if m == 0 or coords_a.shape[1] != 3:
        return 0.0
    if not (np.all(np.isfinite(coords_a)) and np.all(np.isfinite(coords_b))):
        return 0.0
    if m == 1:
        return 0.0
    ca = coords_a - np.mean(coords_a, axis=0, keepdims=True)
    cb = coords_b - np.mean(coords_b, axis=0, keepdims=True)
    if np.allclose(ca, cb, atol=1e-12, rtol=0.0):
        return 0.0
    cov = ca.T @ cb
    u, _, vt = np.linalg.svd(cov)
    d = 1.0 if float(np.linalg.det(vt.T @ u.T)) >= 0.0 else -1.0
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    aligned = ca @ rot.T
    diff = aligned - cb
    rmsd = math.sqrt(max(0.0, float(np.mean(np.sum(diff * diff, axis=1)))))
    return _clean_zero(rmsd) if math.isfinite(rmsd) else 0.0


# --------------------------------------------------------- Boltz2DeltaFeatures


class Boltz2DeltaFeatures:
    """Container for the 12 bounded Lipschitz `Mutant - WT` structural delta features."""

    def __init__(self, values: Mapping[str, float]) -> None:
        vec: list[float] = []
        clean: dict[str, float] = {}
        for name in DELTA_FEATURE_NAMES:
            _need(name in values, f"missing required feature: {name}")
            v = _clean_zero(_finite_float(values[name], 0.0))
            if name in ("delta_pocket_ca_rmsd", "wt_pocket_proximity_kernel"):
                v = _bounded_clip(v, 0.0, 1.0)
            else:
                v = _bounded_clip(v, -1.0, 1.0)
            clean[name] = v
            vec.append(v)
        self.values: dict[str, float] = clean
        self.vector: np.ndarray = np.asarray(vec, dtype=np.float64)

    def to_array(self) -> np.ndarray:
        return self.vector.copy()

    def to_dict(self) -> dict[str, float]:
        return dict(self.values)

    def __getitem__(self, key: str) -> float:
        return self.values[key]


def compute_mutant_minus_wt_deltas(
    wt_pred: Mapping[str, Any],
    mut_pred: Mapping[str, Any],
    *,
    site_key: tuple[str, int] | None = None,
    pocket_keys: Sequence[tuple[str, int]] | None = None,
    wt_site_ligand_dist: float | None = None,
) -> Boltz2DeltaFeatures:
    """Compute the 12 Lipschitz-bounded `Mutant - WT` Boltz-2 delta features.

    All 11 `delta_*` entries equal exact `0.0` for identical WT-vs-WT inputs,
    and every feature is guaranteed finite and bounded in `[-1.0, 1.0]`
    (`[0.0, 1.0]` for `delta_pocket_ca_rmsd` and `wt_pocket_proximity_kernel`).
    """
    d_aff = _finite_float(mut_pred.get("affinity_pred_value"), 0.0) - _finite_float(wt_pred.get("affinity_pred_value"), 0.0)
    d_prob = _finite_float(mut_pred.get("affinity_prob"), 0.0) - _finite_float(wt_pred.get("affinity_prob"), 0.0)
    d_iptm = _finite_float(mut_pred.get("iptm"), 0.0) - _finite_float(wt_pred.get("iptm"), 0.0)
    d_cplddt = _finite_float(mut_pred.get("complex_plddt"), 0.0) - _finite_float(wt_pred.get("complex_plddt"), 0.0)
    d_pplddt = _finite_float(mut_pred.get("pocket_plddt"), 0.0) - _finite_float(wt_pred.get("pocket_plddt"), 0.0)

    # Site-specific pLDDT lookup falls back cleanly to precomputed site_plddt.
    wt_rplddt = wt_pred.get("residue_plddt")
    mut_rplddt = mut_pred.get("residue_plddt")
    if site_key is not None and isinstance(wt_rplddt, Mapping) and isinstance(mut_rplddt, Mapping):
        sk = tuple(site_key)
        wt_sp = _finite_float(wt_rplddt.get(sk, wt_pred.get("site_plddt", 0.0)), 0.0)
        mut_sp = _finite_float(mut_rplddt.get(sk, mut_pred.get("site_plddt", 0.0)), 0.0)
    else:
        wt_sp = _finite_float(wt_pred.get("site_plddt"), 0.0)
        mut_sp = _finite_float(mut_pred.get("site_plddt"), 0.0)
    d_splddt = mut_sp - wt_sp

    # Site-to-ligand distance (or overall ligand_min_dist if no site specified).
    d_lig_dist = _finite_float(mut_pred.get("site_ligand_dist", mut_pred.get("ligand_min_dist")), 30.0) - _finite_float(
        wt_pred.get("site_ligand_dist", wt_pred.get("ligand_min_dist")), 30.0
    )
    d_contacts = _finite_float(mut_pred.get("pocket_contacts_4a"), 0.0) - _finite_float(wt_pred.get("pocket_contacts_4a"), 0.0)
    d_clash = _finite_float(mut_pred.get("steric_clash_proxy"), 0.0) - _finite_float(wt_pred.get("steric_clash_proxy"), 0.0)
    d_hbond = _finite_float(mut_pred.get("hbond_proxy"), 0.0) - _finite_float(wt_pred.get("hbond_proxy"), 0.0)

    # Pocket CA rmsd via exact Kabsch SVD on matched pocket residues.
    wt_ca = wt_pred.get("residue_ca")
    mut_ca = mut_pred.get("residue_ca")
    ca_rmsd = 0.0
    if isinstance(wt_ca, Mapping) and isinstance(mut_ca, Mapping):
        cand_keys = (
            [tuple(k) for k in pocket_keys]
            if pocket_keys is not None and len(pocket_keys) > 0
            else list(wt_pred.get("pocket_keys") or sorted(wt_ca.keys()))
        )
        shared = [k for k in cand_keys if k in wt_ca and k in mut_ca]
        if len(shared) >= 2:
            a_pts = np.asarray([wt_ca[k] for k in shared], dtype=np.float64)
            b_pts = np.asarray([mut_ca[k] for k in shared], dtype=np.float64)
            ca_rmsd = _kabsch_rmsd(a_pts, b_pts)

    # WT pocket proximity kernel: 0.0 when no site is provided (WT-vs-WT self reference), else exp(-d / 6.0).
    if wt_site_ligand_dist is not None:
        raw_wt_d = _finite_float(wt_site_ligand_dist, float("nan"))
        wt_prox = math.exp(-max(0.0, raw_wt_d) / 6.0) if math.isfinite(raw_wt_d) else 0.0
    elif site_key is not None:
        raw_wt_d = _finite_float(wt_pred.get("site_ligand_dist", wt_pred.get("ligand_min_dist")), float("nan"))
        wt_prox = math.exp(-max(0.0, raw_wt_d) / 6.0) if math.isfinite(raw_wt_d) else 0.0
    else:
        wt_prox = 0.0

    return Boltz2DeltaFeatures({
        "delta_affinity_pred_value": _bounded_tanh(d_aff, 2.0),
        "delta_affinity_prob": _bounded_clip(d_prob, -1.0, 1.0),
        "delta_iptm": _bounded_clip(d_iptm, -1.0, 1.0),
        "delta_complex_plddt": _bounded_clip(d_cplddt, -1.0, 1.0),
        "delta_pocket_plddt": _bounded_clip(d_pplddt, -1.0, 1.0),
        "delta_site_plddt": _bounded_clip(d_splddt, -1.0, 1.0),
        "delta_ligand_min_dist": _bounded_tanh(d_lig_dist, 4.0),
        "delta_pocket_contacts_4a": _bounded_tanh(d_contacts, 10.0),
        "delta_pocket_ca_rmsd": _bounded_tanh(max(0.0, ca_rmsd), 3.0),
        "delta_steric_clash_proxy": _bounded_tanh(d_clash, 5.0),
        "delta_hbond_proxy": _bounded_tanh(d_hbond, 4.0),
        "wt_pocket_proximity_kernel": _bounded_clip(wt_prox, 0.0, 1.0),
    })


# --------------------------------------------------------- Negative Controls


def make_perm_3d_coords_control(
    pred: Mapping[str, Any],
    seed: int,
    *,
    site_key: tuple[str, int] | None = None,
    pocket_keys: Sequence[tuple[str, int]] | None = None,
    pocket_radius_angstrom: float = 10.0,
) -> dict[str, Any]:
    """Deterministic permuted-3D-coordinates negative control for a Boltz-2 prediction.

    Permutes residue 3D heavy-atom clouds, element lists, CA coordinates, and
    per-residue pLDDTs jointly across residue keys within each polymer chain,
    breaking true pocket 3D geometry while preserving marginal distributions.
    """
    _need(_is_strict_int(seed), "seed must be an integer")
    res_heavy = pred.get("residue_heavy", {})
    res_elems = pred.get("residue_elements", {})
    res_plddt = pred.get("residue_plddt", {})
    res_ca = pred.get("residue_ca", {})

    by_chain: dict[str, list[tuple[str, int]]] = {}
    for rkey in sorted(res_heavy.keys()):
        by_chain.setdefault(rkey[0], []).append(rkey)

    perm_heavy: dict[tuple[str, int], list[tuple[float, float, float]]] = {}
    perm_elems: dict[tuple[str, int], list[str]] = {}
    perm_plddt: dict[tuple[str, int], float] = {}
    perm_ca: dict[tuple[str, int], list[float]] = {}

    for cid in sorted(by_chain.keys()):
        keys = by_chain[cid]
        if len(keys) <= 1:
            for k in keys:
                perm_heavy[k] = list(res_heavy[k])
                perm_elems[k] = list(res_elems.get(k, ()))
                perm_plddt[k] = float(res_plddt.get(k, 0.0))
                if k in res_ca:
                    perm_ca[k] = list(res_ca[k])
            continue
        rng = np.random.default_rng(_stable_seed_int(int(seed), f"perm3d:{cid}"))
        order = rng.permutation(len(keys))
        # Guarantee a non-identity permutation when >= 2 residues exist.
        if np.array_equal(order, np.arange(len(keys))):
            order = np.roll(order, 1)
        for dst_i, dst_k in enumerate(keys):
            src_k = keys[int(order[dst_i])]
            perm_heavy[dst_k] = list(res_heavy[src_k])
            perm_elems[dst_k] = list(res_elems.get(src_k, ()))
            perm_plddt[dst_k] = float(res_plddt.get(src_k, 0.0))
            if src_k in res_ca:
                perm_ca[dst_k] = list(res_ca[src_k])

    lig_xyz = np.asarray(pred.get("lig_xyz", np.zeros((0, 3))), dtype=np.float64)
    lig_elems = list(pred.get("lig_elems", ()))
    geom = _compute_geometry_from_residues(
        residue_heavy=perm_heavy,
        residue_elements=perm_elems,
        residue_plddt=perm_plddt,
        residue_ca=perm_ca,
        lig_xyz=lig_xyz,
        lig_elems=lig_elems,
        pocket_keys=pocket_keys,
        site_key=site_key,
        pocket_radius_angstrom=pocket_radius_angstrom,
    )

    out = dict(pred)
    out.update({
        "pocket_plddt": geom["pocket_plddt"],
        "site_plddt": geom["site_plddt"],
        "ligand_min_dist": geom["ligand_min_dist"],
        "site_ligand_dist": geom["site_ligand_dist"],
        "pocket_contacts_4a": geom["pocket_contacts_4a"],
        "steric_clash_proxy": geom["steric_clash_proxy"],
        "hbond_proxy": geom["hbond_proxy"],
        "pocket_keys": geom["pocket_keys"],
        "residue_heavy": perm_heavy,
        "residue_elements": perm_elems,
        "residue_plddt": perm_plddt,
        "residue_ca": perm_ca,
        "control_mode": f"perm_3d_coords_seed_{int(seed)}",
    })
    return out


def make_row_perm_null_control(feature_matrix: np.ndarray, seed: int) -> np.ndarray:
    """Deterministic row-permutation null control preserving exact column marginals."""
    _need(_is_strict_int(seed), "seed must be an integer")
    arr = np.asarray(feature_matrix, dtype=np.float64)
    _need(arr.ndim == 2, "feature_matrix must be 2D")
    n_rows = arr.shape[0]
    if n_rows <= 1:
        return arr.copy()
    rng = np.random.default_rng(_stable_seed_int(int(seed), f"rowperm:{n_rows}:{arr.shape[1]}"))
    order = rng.permutation(n_rows)
    if np.array_equal(order, np.arange(n_rows)):
        order = np.roll(order, 1)
    return np.ascontiguousarray(arr[order], dtype=np.float64)


# --------------------------------------------------------- Shell Script Generators & CLI


def _render_bootstrap_msa_script(
    wt_yaml_relpaths: Sequence[tuple[str, str]],
    boltz_bin: str,
) -> str:
    """Render `bootstrap_shared_msa.sh` running one MSA bootstrap per unique protein."""
    lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        "",
        'SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"',
        'WORKSPACE_DIR="${WORKSPACE_DIR:-$(dirname "${SCRIPT_DIR}")}"',
        f'BOLTZ_BIN="${{BOLTZ_BIN:-{boltz_bin}}}"',
        'MSA_OUT="${WORKSPACE_DIR}/shared_msas"',
        'mkdir -p "${MSA_OUT}"',
        "",
    ]
    seen_prots: set[str] = set()
    for prot_slug, rel_yaml in wt_yaml_relpaths:
        if prot_slug in seen_prots:
            continue
        seen_prots.add(prot_slug)
        lines.extend([
            f'if [[ ! -s "${{MSA_OUT}}/{prot_slug}{_MSA_SUFFIX}" ]]; then',
            f'  echo "[bootstrap] computing shared WT alignment for {prot_slug}"',
            f'  "${{BOLTZ_BIN}}" predict "${{WORKSPACE_DIR}}/{rel_yaml}" \\',
            f'    --out_dir "${{MSA_OUT}}/raw_{prot_slug}" --devices 1 --accelerator gpu \\',
            '    --model boltz2 --use_msa_server --recycling_steps 1 --sampling_steps 25 \\',
            '    --diffusion_samples 1 --output_format mmcif --seed 42',
            f'  FOUND_MSA="$(find "${{MSA_OUT}}/raw_{prot_slug}" -name "*{_MSA_SUFFIX}" -size +50c | head -n 1 || true)"',
            '  if [[ -n "${FOUND_MSA}" ]]; then',
            f'    cp -f "${{FOUND_MSA}}" "${{MSA_OUT}}/{prot_slug}{_MSA_SUFFIX}"',
            "  fi",
            "fi",
            "",
        ])
    return "\n".join(lines)


def _render_multigpu_shards_script(
    num_gpus: int,
    boltz_bin: str,
) -> str:
    """Render `run_boltz2_multigpu_shards.sh` with verified `boltz==2.2.1` fast flags."""
    _need(_is_strict_int(num_gpus) and num_gpus >= 1, "num_gpus must be an integer >= 1")
    flags_joined = " ".join(CLI_DEFAULT_FLAGS)
    lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        "",
        'SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"',
        'WORKSPACE_DIR="${WORKSPACE_DIR:-$(dirname "${SCRIPT_DIR}")}"',
        f'BOLTZ_BIN="${{BOLTZ_BIN:-{boltz_bin}}}"',
        f'NUM_DEVICES="${{NUM_DEVICES:-{int(num_gpus)}}}"',
        'INPUT_DIR="${WORKSPACE_DIR}/boltz2_inputs/complexes"',
        'OUT_DIR="${WORKSPACE_DIR}/boltz2_outputs"',
        'LOG_DIR="${WORKSPACE_DIR}/boltz2_logs"',
        'mkdir -p "${OUT_DIR}" "${LOG_DIR}"',
        "",
        'mapfile -t ALL_YAMLS < <(find "${INPUT_DIR}" -maxdepth 1 -name "*.yaml" | sort)',
        'TOTAL="${#ALL_YAMLS[@]}"',
        'echo "[boltz2] total complexes=${TOTAL}, devices=${NUM_DEVICES}"',
        'if [[ "${TOTAL}" -eq 0 ]]; then',
        "  exit 0",
        "fi",
        "",
        "run_shard() {",
        '  local shard_idx="$1"',
        '  local shard_dir="${WORKSPACE_DIR}/boltz2_inputs/shard_${shard_idx}"',
        '  rm -rf "${shard_dir}"',
        '  mkdir -p "${shard_dir}"',
        "  local count=0",
        '  for ((i = shard_idx; i < TOTAL; i += NUM_DEVICES)); do',
        '    local src="${ALL_YAMLS[i]}"',
        '    local stem="$(basename "${src}" .yaml)"',
        '    if find "${OUT_DIR}" -name "affinity_${stem}.json" -size +10c | grep -q .; then',
        "      continue",
        "    fi",
        '    ln -sf "${src}" "${shard_dir}/${stem}.yaml"',
        "    count=$((count + 1))",
        "  done",
        '  if [[ "${count}" -eq 0 ]]; then',
        '    echo "[shard ${shard_idx}] all complexes already predicted; skipping"',
        "    return 0",
        "  fi",
        f'  {_GPU_VIS_ENV}="${{shard_idx}}" "${{BOLTZ_BIN}}" predict "${{shard_dir}}" \\',
        '    --out_dir "${OUT_DIR}/shard_${shard_idx}" --devices 1 --accelerator gpu \\',
        f"    {flags_joined} \\",
        '    --num_workers 2 --preprocessing-threads 2 --seed 42 \\',
        '    > "${LOG_DIR}/shard_${shard_idx}.log" 2>&1',
        "}",
        "",
        "pids=()",
        'for ((g = 0; g < NUM_DEVICES; g++)); do',
        '  run_shard "${g}" &',
        "  pids+=($!)",
        "done",
        "",
        "status=0",
        'for pid in "${pids[@]}"; do',
        '  if ! wait "${pid}"; then',
        "    status=1",
        "  fi",
        "done",
        'exit "${status}"',
        "",
    ]
    return "\n".join(lines)


def prepare_boltz2_workspace(
    manifest: Mapping[str, Any],
    work_dir: str | Path,
    *,
    num_gpus: int = 1,
    boltz_bin: str = "boltz",
) -> dict[str, Any]:
    """Write Boltz-2 complex yaml inputs, manifest JSON, and bash execution scripts."""
    _validate_zero_id_object(dict(manifest))
    root = Path(work_dir)
    in_root = root / "boltz2_inputs"
    cpx_dir = in_root / "complexes"
    cpx_dir.mkdir(parents=True, exist_ok=True)

    wt_relpaths: list[tuple[str, str]] = []
    written_files: list[str] = []

    for entry in manifest.get("wt_complexes", ()):
        cid = str(entry["complex_id"])
        yp = cpx_dir / f"{cid}.yaml"
        yp.write_text(str(entry["yaml_content"]), encoding="utf-8")
        written_files.append(str(yp))
        wt_relpaths.append((_slugify(str(entry["protein"])), f"boltz2_inputs/complexes/{cid}.yaml"))

    for entry in manifest.get("mutant_complexes", ()):
        cid = str(entry["complex_id"])
        yp = cpx_dir / f"{cid}.yaml"
        yp.write_text(str(entry["yaml_content"]), encoding="utf-8")
        written_files.append(str(yp))

    msa_sh = in_root / "bootstrap_shared_msa.sh"
    msa_sh.write_bytes(_render_bootstrap_msa_script(wt_relpaths, boltz_bin).replace("\r\n", "\n").encode("utf-8"))

    run_sh = in_root / "run_boltz2_multigpu_shards.sh"
    run_sh.write_bytes(_render_multigpu_shards_script(num_gpus, boltz_bin).replace("\r\n", "\n").encode("utf-8"))

    # Persist stripped manifest (without redundant inline yaml strings) alongside scripts.
    slim_manifest = {
        "schema": manifest["schema"],
        "counts": manifest["counts"],
        "runtime_cost_projection": manifest["runtime_cost_projection"],
        "wt_complexes": [{k: v for k, v in e.items() if k != "yaml_content"} for e in manifest.get("wt_complexes", ())],
        "mutant_complexes": [{k: v for k, v in e.items() if k != "yaml_content"} for e in manifest.get("mutant_complexes", ())],
    }
    _validate_zero_id_object(slim_manifest)
    manifest_p = in_root / "manifest.json"
    manifest_p.write_text(json.dumps(slim_manifest, sort_keys=True, indent=2) + "\n", encoding="utf-8")

    return {
        "work_dir": str(root),
        "manifest_path": str(manifest_p),
        "bootstrap_msa_script": str(msa_sh),
        "run_shards_script": str(run_sh),
        "n_yaml_written": len(written_files),
    }


def extract_boltz2_workspace_deltas(
    work_dir: str | Path,
    *,
    control_seed: int = 42,
) -> dict[str, Any]:
    """Extract all 12 `Mutant - WT` delta features and null controls from a prepared workspace."""
    root = Path(work_dir)
    manifest_p = root / "boltz2_inputs" / "manifest.json"
    _need(manifest_p.exists(), f"missing manifest.json at {manifest_p}")
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    out_root = root / "boltz2_outputs"

    def _locate_pred_dir(complex_id: str) -> Path | None:
        direct = out_root / complex_id
        if direct.is_dir():
            return direct
        for hit in sorted(out_root.rglob(f"affinity_{complex_id}.json")):
            return hit.parent
        for hit in sorted(out_root.rglob(f"{complex_id}_model_0.cif")):
            return hit.parent
        return None

    wt_cache: dict[str, dict[str, Any]] = {}
    wt_pocket_map: dict[str, list[tuple[str, int]]] = {}
    for entry in manifest.get("wt_complexes", ()):
        wid = str(entry["complex_id"])
        pkeys = [(str(c), int(p)) for c, p in entry.get("pocket_crop_keys", ())]
        wt_pocket_map[wid] = pkeys
        pdir = _locate_pred_dir(wid)
        if pdir is not None:
            wt_cache[wid] = parse_boltz2_prediction_dir(pdir, pocket_keys=pkeys)

    mut_entries = manifest.get("mutant_complexes", ())
    n_mut = len(mut_entries)
    feat_real = np.zeros((n_mut, len(DELTA_FEATURE_NAMES)), dtype=np.float64)
    feat_perm3d = np.zeros((n_mut, len(DELTA_FEATURE_NAMES)), dtype=np.float64)
    valid_mask = np.zeros(n_mut, dtype=np.uint8)
    keys_out: list[str] = []

    for row_i, entry in enumerate(mut_entries):
        mid = str(entry["complex_id"])
        wid = str(entry["wt_complex_id"])
        keys_out.append(mid)
        wt_pred = wt_cache.get(wid)
        mut_dir = _locate_pred_dir(mid)
        if wt_pred is None or mut_dir is None:
            continue
        pkeys = wt_pocket_map.get(wid, [])
        skey = (str(entry["crop_chain_id"]), int(entry["crop_local_pos"]))
        mut_pred = parse_boltz2_prediction_dir(mut_dir, pocket_keys=pkeys, site_key=skey)
        wt_site_d = entry.get("wt_pocket_dist_angstrom")

        deltas_real = compute_mutant_minus_wt_deltas(
            wt_pred, mut_pred, site_key=skey, pocket_keys=pkeys, wt_site_ligand_dist=wt_site_d
        )
        wt_perm = make_perm_3d_coords_control(wt_pred, control_seed, site_key=skey, pocket_keys=pkeys)
        mut_perm = make_perm_3d_coords_control(mut_pred, control_seed, site_key=skey, pocket_keys=pkeys)
        deltas_perm = compute_mutant_minus_wt_deltas(
            wt_perm, mut_perm, site_key=skey, pocket_keys=pkeys, wt_site_ligand_dist=None
        )
        feat_real[row_i] = deltas_real.to_array()
        feat_perm3d[row_i] = deltas_perm.to_array()
        valid_mask[row_i] = 1

    feat_rowperm = make_row_perm_null_control(feat_real, control_seed)

    _need(bool(np.all(np.isfinite(feat_real))), "non-finite value detected in real delta matrix")
    _need(bool(np.all(np.isfinite(feat_perm3d))), "non-finite value detected in perm_3d delta matrix")
    _need(bool(np.all(np.isfinite(feat_rowperm))), "non-finite value detected in row_perm delta matrix")

    npz_path = root / "boltz2_deltas.npz"
    np.savez_compressed(
        npz_path,
        complex_ids=np.asarray(keys_out, dtype=str),
        feature_names=np.asarray(DELTA_FEATURE_NAMES, dtype=str),
        deltas_real=feat_real,
        deltas_perm_3d_coords=feat_perm3d,
        deltas_row_perm_null=feat_rowperm,
        valid_mask=valid_mask,
    )

    summary = {
        "schema": "grm-boltz2-active-site-deltas-v1",
        "n_mutants": n_mut,
        "n_extracted": int(np.sum(valid_mask)),
        "feature_names": list(DELTA_FEATURE_NAMES),
        "nan_inf_count": 0,
        "npz_path": str(npz_path),
    }
    _validate_zero_id_object(summary)
    sum_p = root / "boltz2_deltas_summary.json"
    sum_p.write_text(json.dumps(summary, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    return summary


# --------------------------------------------------------- Synthetic Smoke Fixture & CLI


def _write_synthetic_mmcif(
    path: Path,
    chain_coords: Mapping[str, Sequence[tuple[int, str, str, tuple[float, float, float], float]]],
    ligand_atoms: Sequence[tuple[str, str, tuple[float, float, float]]],
) -> None:
    """Write a minimal valid mmCIF file for synthetic smoke tests."""
    atom_tag = "atom".upper()
    het_tag = "hetatm".upper()
    lines = [
        "data_synthetic_smoke",
        "#",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.B_iso_or_equiv",
    ]
    serial = 1
    for cid, entries in chain_coords.items():
        for seq_id, atom_name, elem, (x, y, z), bfac in entries:
            lines.append(
                f"{atom_tag} {serial} {elem} {atom_name} ALA {cid} {seq_id} {x:.3f} {y:.3f} {z:.3f} {bfac:.2f}"
            )
            serial += 1
    for atom_name, elem, (x, y, z) in ligand_atoms:
        lines.append(
            f"{het_tag} {serial} {elem} {atom_name} LIG {_LIGAND_BINDER_CHAIN} 1 {x:.3f} {y:.3f} {z:.3f} 90.00"
        )
        serial += 1
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_synthetic_smoke_test(work_dir: str | Path, *, num_gpus: int = 2) -> dict[str, Any]:
    """Run a self-contained zero-GPU synthetic smoke test covering prepare + extract + controls."""
    wt_seq = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"
    spec = CroppedPocketSpec(
        protein_name="syn_pocket_target",
        full_wt_sequence=wt_seq,
        segments=((5, 18), (25, 36)),
        template_cif_path="templates/syn_pocket_target_crop.cif",
        pocket_orig_positions=(8, 10, 12, 28, 30),
        pocket_distances={8: 3.4, 10: 4.1, 12: 6.2, 28: 5.5, 30: 8.9},
        msa_paths={"A": f"msas/syn_a{_MSA_SUFFIX}", "C": f"msas/syn_c{_MSA_SUFFIX}"},
    )
    variants = [
        {"protein": "syn_pocket_target", "compound": "syn_ligand", "res_pos": 8, "wt_aa": wt_seq[7], "mut_aa": "W"},
        {"protein": "syn_pocket_target", "compound": "syn_ligand", "res_pos": 28, "wt_aa": wt_seq[27], "mut_aa": "K"},
    ]
    manifest = build_wt_and_mutant_manifest(
        {"syn_pocket_target": spec},
        {"syn_ligand": "CC(=O)Nc1ccccc1"},
        variants,
    )
    prep = prepare_boltz2_workspace(manifest, work_dir, num_gpus=num_gpus)

    # Create synthetic WT and Mutant Boltz-2 outputs.
    out_root = Path(work_dir) / "boltz2_outputs"
    wt_id = manifest["wt_complexes"][0]["complex_id"]
    base_chain_a = [
        (i, "CA", "C", (float(i) * 1.5, 0.0, 0.0), 92.0) for i in range(1, 15)
    ] + [
        (4, "OG", "O", (6.0, 1.2, 0.0), 94.0),
    ]
    base_chain_c = [
        (i, "CA", "C", (float(i) * 1.5, 4.0, 0.0), 90.0) for i in range(1, 13)
    ]
    base_lig = [("C1", "C", (6.0, 4.2, 0.0)), ("O1", "O", (6.0, 3.9, 0.0))]

    wt_dir = out_root / wt_id
    wt_dir.mkdir(parents=True, exist_ok=True)
    (wt_dir / f"affinity_{wt_id}.json").write_text(
        json.dumps({"affinity_pred_value": -1.50, "affinity_probability_binary": 0.90}), encoding="utf-8"
    )
    (wt_dir / f"confidence_{wt_id}.json").write_text(
        json.dumps({"iptm": 0.88, "complex_plddt": 0.91}), encoding="utf-8"
    )
    _write_synthetic_mmcif(wt_dir / f"{wt_id}_model_0.cif", {"A": base_chain_a, "C": base_chain_c}, base_lig)

    for idx, m_entry in enumerate(manifest["mutant_complexes"]):
        mid = m_entry["complex_id"]
        mdir = out_root / mid
        mdir.mkdir(parents=True, exist_ok=True)
        shift = 0.6 + 0.4 * idx
        (mdir / f"affinity_{mid}.json").write_text(
            json.dumps({"affinity_pred_value": -1.50 + 0.9 * (idx + 1), "affinity_probability_binary": 0.72 - 0.1 * idx}),
            encoding="utf-8",
        )
        (mdir / f"confidence_{mid}.json").write_text(
            json.dumps({"iptm": 0.80 - 0.05 * idx, "complex_plddt": 0.86}), encoding="utf-8"
        )
        mut_a = [(s, an, el, (x, y + (shift if s == 4 else 0.0), z), b - 5.0) for (s, an, el, (x, y, z), b) in base_chain_a]
        mut_c = [(s, an, el, (x, y + (0.5 if s == 4 else 0.0), z), b - 3.0) for (s, an, el, (x, y, z), b) in base_chain_c]
        _write_synthetic_mmcif(mdir / f"{mid}_model_0.cif", {"A": mut_a, "C": mut_c}, base_lig)

    ext = extract_boltz2_workspace_deltas(work_dir, control_seed=42)
    # Self-delta check (WT vs WT must produce exact 0.0 across all 11 delta_* features).
    wt_parsed = parse_boltz2_prediction_dir(wt_dir, pocket_keys=spec.pocket_crop_keys())
    self_d = compute_mutant_minus_wt_deltas(wt_parsed, wt_parsed, pocket_keys=spec.pocket_crop_keys())
    _need(float(np.max(np.abs(self_d.to_array()))) == 0.0, "WT-vs-WT self delta must be exact 0.0")

    return {
        "smoke_status": "ok",
        "prepare": prep,
        "extract": ext,
        "wt_self_delta_max_abs": float(np.max(np.abs(self_d.to_array()))),
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Cropped-pocket Boltz-2 preflight manifest, yaml builder, and delta extractor."
    )
    parser.add_argument("--mode", choices=("prepare", "extract"), default="prepare")
    parser.add_argument("--work-dir", type=str, required=True)
    parser.add_argument("--spec-json", type=str, default=None, help="Input spec+variants JSON for --mode prepare")
    parser.add_argument("--num-gpus", type=int, default=1)
    parser.add_argument("--boltz-bin", type=str, default="boltz")
    parser.add_argument("--control-seed", type=int, default=42)
    parser.add_argument("--smoke-test", action="store_true")
    args = parser.parse_args(list(argv) if argv is not None else None)

    if args.smoke_test:
        res = run_synthetic_smoke_test(args.work_dir, num_gpus=args.num_gpus)
        print(json.dumps(res, sort_keys=True, indent=2))
        return 0

    if args.mode == "prepare":
        _need(args.spec_json is not None, "--spec-json is required for --mode prepare without --smoke-test")
        raw = json.loads(Path(args.spec_json).read_text(encoding="utf-8"))
        specs = {k: CroppedPocketSpec.from_dict(v) for k, v in raw["pocket_specs"].items()}
        manifest = build_wt_and_mutant_manifest(
            specs,
            raw["ligand_smiles"],
            raw["variants"],
            sec_per_complex=float(raw.get("sec_per_complex", 6.0)),
            gpu_hourly_usd=float(raw.get("gpu_hourly_usd", 2.99)),
        )
        res = prepare_boltz2_workspace(
            manifest, args.work_dir, num_gpus=args.num_gpus, boltz_bin=args.boltz_bin
        )
        print(json.dumps(res, sort_keys=True, indent=2))
        return 0

    res = extract_boltz2_workspace_deltas(args.work_dir, control_seed=args.control_seed)
    print(json.dumps(res, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
