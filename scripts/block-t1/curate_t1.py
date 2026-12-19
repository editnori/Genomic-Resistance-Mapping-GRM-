#!/usr/bin/env python3
"""Deterministic, zero-leakage Block T1 cohort curation and integrity checks.

Verifies the sealed holdout SHA-256 digests (`later-records.jsonl` / `.gz` and
`later-genomes.jsonl`), applies the locked rev14 `r-or-s-wins` label rule plus
`without_i_records` tagging (exact parity with `src/curate.rs`), parses
interval-censored MIC values, flags genomes scored in the 12 Nov outside-study
test (`first_look` vs `second_look_20261112`), and excludes pre-cut release
genomes and known BioSample duplicates.
"""

from __future__ import annotations

import collections
import csv
import gzip
import hashlib
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

LATER_RECORDS_SHA256 = "2efc5328ce4267a7963b93578899545758035d4b6bf004034ac41596d3f6a7dc"
LATER_RECORDS_GZ_SHA256 = "e53ce1f7cc47bdba592f9e6dd386b81065bef15e655a88c15e7a111733c40b57"
LATER_GENOMES_SHA256 = "592a806aef1ca006c1bad54aaa8419ea7ebecbaac8cfa5907bd5d672972fe6c6"

# The 36 M-set datasets (marked for mixed-category I-record dual reading).
SINGLE_STUDY_CAVEAT_DATASETS: frozenset[str] = frozenset({
    "staphylococcus_aureus__clindamycin",
    "campylobacter_coli__clindamycin",
    "enterococcus_faecium__clindamycin",
    "campylobacter_jejuni__clindamycin",
    "streptococcus_agalactiae__clindamycin",
    "staphylococcus_aureus__vancomycin",
})

_NUM_RE = re.compile(
    r"^\s*(<=|>=|=<|=>|≤|≥|==|[<>=])?\s*([0-9]+(?:\.[0-9]+)?)(?:\s*/\s*[0-9]+(?:\.[0-9]+)?)?\s*$"
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_sealed_hashes(
    later_records_path: Path,
    later_genomes_path: Optional[Path] = None,
    *,
    allow_synthetic_hashes: bool = False,
) -> Dict[str, str]:
    """Verify sealed holdout SHA-256 digests before reading a single record."""
    rec_digest = sha256_file(later_records_path)
    out = {"later_records_file_sha256": rec_digest}

    is_gz = later_records_path.suffix == ".gz"
    if not allow_synthetic_hashes:
        if is_gz:
            if rec_digest != LATER_RECORDS_GZ_SHA256:
                raise ValueError(
                    f"Sealed later-records.jsonl.gz SHA-256 mismatch: "
                    f"got {rec_digest}, expected {LATER_RECORDS_GZ_SHA256}"
                )
            h_inner = hashlib.sha256()
            with gzip.open(later_records_path, "rb") as gfh:
                for chunk in iter(lambda: gfh.read(1 << 20), b""):
                    h_inner.update(chunk)
            inner_digest = h_inner.hexdigest()
            if inner_digest != LATER_RECORDS_SHA256:
                raise ValueError(
                    f"Decompressed later-records.jsonl SHA-256 mismatch: "
                    f"got {inner_digest}, expected {LATER_RECORDS_SHA256}"
                )
            out["later_records_inner_sha256"] = inner_digest
        else:
            if rec_digest != LATER_RECORDS_SHA256:
                raise ValueError(
                    f"Sealed later-records.jsonl SHA-256 mismatch: "
                    f"got {rec_digest}, expected {LATER_RECORDS_SHA256}"
                )
            out["later_records_inner_sha256"] = rec_digest

    if later_genomes_path is not None:
        gen_digest = sha256_file(later_genomes_path)
        out["later_genomes_sha256"] = gen_digest
        if not allow_synthetic_hashes and gen_digest != LATER_GENOMES_SHA256:
            raise ValueError(
                f"Sealed later-genomes.jsonl SHA-256 mismatch: "
                f"got {gen_digest}, expected {LATER_GENOMES_SHA256}"
            )
    return out


def slug(text: str) -> str:
    t = "".join(c if (c.isascii() and c.isalnum()) else "_" for c in text.lower())
    return "_".join(p for p in t.split("_") if p)


def value_text(v: Any) -> Optional[str]:
    """Parity with `src/bvbrc.rs::value_text`."""
    if v is None:
        return None
    if isinstance(v, str):
        t = v.strip()
        return t or None
    if isinstance(v, list):
        parts = [p for p in (value_text(x) for x in v) if p is not None]
        return ";".join(parts) if parts else None
    t = str(v).strip()
    return t or None


def species_of(genome_row: Dict[str, Any]) -> Optional[str]:
    """Parity with `src/curate.rs::species_of`."""
    for field_name in ("species", "genome_name"):
        raw = value_text(genome_row.get(field_name))
        if not raw:
            continue
        words = raw.split()
        if len(words) >= 2 and words[0] and words[0][0].isupper():
            return f"{words[0]} {words[1]}"
    return None


def parse_call(raw: Optional[str]) -> Optional[str]:
    """Parity with `src/curate.rs::parse_call`."""
    if not raw:
        return None
    low = raw.strip().lower()
    if low in ("resistant", "nonsusceptible", "non-susceptible"):
        return "R"
    if low == "susceptible":
        return "S"
    if low in ("intermediate", "susceptible-dose dependent", "reduced susceptibility"):
        return "I"
    return None


def parse_mic_record(row: Dict[str, Any]) -> Optional[Tuple[int, str]]:
    """Parse an AMR row into `(log2_step: int, censor: 'exact'|'left'|'right')`.

    Matches `src/curate.rs::parse_mic`: accepts `mg/L` (or `ug/mL`) MIC dilution
    rows, rejects disc-diffusion mm values and non-positive values, and snaps
    to nearest integer log2 dilution step (within 0.15 tolerance, else rounds
    matching `src/curate.rs` `value.log2().round() as i32`).
    """
    unit = (value_text(row.get("measurement_unit")) or "").lower()
    method = (value_text(row.get("laboratory_typing_method")) or "").lower()
    if "mm" in unit or "disk" in method or "disc" in method:
        return None
    if unit and not any(tok in unit for tok in ("mg/l", "ug/ml", "µg/ml", "mcg/ml", "ug/l")):
        return None

    sign_raw = value_text(row.get("measurement_sign")) or ""
    val_raw = value_text(row.get("measurement_value")) or value_text(row.get("measurement")) or ""
    if not val_raw:
        return None

    # Handle inline sign in measurement / measurement_value
    m = _NUM_RE.match(val_raw)
    if not m:
        return None
    inline_sign = m.group(1) or ""
    try:
        val = float(m.group(2))
    except ValueError:
        return None
    if not math.isfinite(val) or val <= 0.0:
        return None
    if "ug/l" in unit:
        val = val / 1000.0
        if val <= 0.0:
            return None

    eff_sign = (sign_raw or inline_sign).strip()
    step = int(round(math.log2(val)))
    if step < -12 or step > 14:
        return None
    # Exact 1-to-1 parity with `src/curate.rs::parse_mic` (lines 207-228) and
    # `src/mic_forensics.rs::curate_mic_from_val` (lines 174-204):
    # - `<=` -> AtMost(step)         (Y <= step)
    # - `<`  -> AtMost(step - 1)     (Y <= step - 1, i.e., strictly < step)
    # - `>`  -> Above(step)          (Y > step, i.e., Y >= step + 1)
    # - `>=` -> Above(step - 1)      (Y > step - 1, i.e., Y >= step)
    # - `=`  -> Exact(step)          (Y == step)
    if eff_sign in ("<=", "=<", "≤"):
        censor = "left"
        log2_step = step
    elif eff_sign == "<":
        censor = "left"
        log2_step = step - 1
    elif eff_sign == ">":
        censor = "right"
        log2_step = step
    elif eff_sign in (">=", "=>", "≥"):
        censor = "right"
        log2_step = step - 1
    elif eff_sign in ("", "=", "=="):
        censor = "exact"
        log2_step = step
    else:
        return None

    return (log2_step, censor)


def aggregate_r_or_s_wins(calls: Iterable[str]) -> Tuple[Optional[str], bool]:
    """Apply locked rev14 `r-or-s-wins` rule and return `(label, has_i_record)`.

    - Both R and S present -> `(None, has_i)` (conflict dropped)
    - Any R (with or without I) -> `("R", has_i)`
    - Any S (with or without I) -> `("S", has_i)`
    - Pure I or empty -> `(None, has_i)`
    """
    seen = set(calls)
    has_i = "I" in seen
    has_r = "R" in seen
    has_s = "S" in seen
    if has_r and has_s:
        return (None, has_i)
    if has_r:
        return ("R", has_i)
    if has_s:
        return ("S", has_i)
    return (None, has_i)


def aggregate_mics(mics: Sequence[Tuple[int, str]]) -> Optional[Tuple[int, str]]:
    """Consolidate multiple MIC records for one (genome, drug) pair.

    Exact values take priority over censored values when present; median log2
    step is used when consistent (spread <= 1 dilution), otherwise dropped to
    prevent noisy multi-method conflicts.
    """
    if not mics:
        return None
    exacts = [step for step, c in mics if c == "exact"]
    if exacts:
        if max(exacts) - min(exacts) > 1:
            return None
        exacts.sort()
        return (exacts[len(exacts) // 2], "exact")
    censors = {c for _, c in mics}
    if len(censors) > 1:
        return None
    censor = next(iter(censors))
    steps = sorted(step for step, _ in mics)
    if max(steps) - min(steps) > 1:
        return None
    return (steps[len(steps) // 2], censor)


def load_drug_map(drug_names_path: Path) -> Dict[str, str]:
    """Load `raw_lower -> canonical` map from `drug_names.json` (`names` or `drug_names` key) or `corpus.json`."""
    doc = json.loads(drug_names_path.read_text(encoding="utf-8"))
    if isinstance(doc, dict):
        entries = doc.get("names", doc.get("drug_names", doc))
    else:
        entries = doc
    out: Dict[str, str] = {}
    if isinstance(entries, list):
        for item in entries:
            if not isinstance(item, dict):
                continue
            kind = str(item.get("kind", "drug")).lower()
            if kind != "drug":
                continue
            raw = str(item.get("raw", "")).strip().lower()
            canon = str(item.get("canonical", "")).strip()
            if raw and canon:
                out[raw] = canon
    elif isinstance(entries, dict):
        for raw, canon in entries.items():
            if isinstance(canon, str) and canon.strip():
                out[str(raw).strip().lower()] = canon.strip()
    return out


def load_outside_study_genomes(candidates_tsv_gz: Optional[Path]) -> Set[str]:
    """Return genome IDs scored in the 12 Nov outside-study test (for first/second-look split)."""
    if candidates_tsv_gz is None or not candidates_tsv_gz.exists():
        return set()
    opener = gzip.open if candidates_tsv_gz.suffix == ".gz" else open
    scored: Set[str] = set()
    with opener(candidates_tsv_gz, "rt", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            gid = (row.get("genome_id") or "").strip()
            if not gid:
                continue
            in_primary = (row.get("in_frozen_test") or "").strip().lower() in ("1", "true", "yes")
            in_same = (row.get("in_same_study_set") or "").strip().lower() in ("1", "true", "yes")
            if in_primary or in_same:
                scored.add(gid)
    return scored


def open_jsonl(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else open(path, "rt", encoding="utf-8")


@dataclass
class CuratedPair:
    genome_id: str
    dataset: str
    species_slug: str
    drug_slug: str
    label: str  # "R" or "S"
    has_i_record: bool
    mic_log2: Optional[int]
    mic_censor: Optional[str]  # "exact" | "left" | "right" | None
    in_outside_study_20261112: bool
    bioproject: Optional[str] = None
    biosample: Optional[str] = None
    assembly_accession: Optional[str] = None


def curate_later_records(
    later_records_path: Path,
    later_genomes_path: Optional[Path],
    drug_map: Dict[str, str],
    eligible_datasets: Set[str],
    release_genome_ids: Set[str],
    release_biosamples_by_dataset: Optional[Dict[str, Set[str]]] = None,
    outside_study_genomes: Optional[Set[str]] = None,
    *,
    allow_synthetic_hashes: bool = False,
) -> Tuple[List[CuratedPair], Dict[str, Any]]:
    """Curate `later-records.jsonl` under locked Area 4B `r-or-s-wins` + dual-read rules.

    Returns `(pairs, aggregate_audit_counts)` where `aggregate_audit_counts` contains
    ZERO genome identifiers.
    """
    hashes = verify_sealed_hashes(
        later_records_path,
        later_genomes_path,
        allow_synthetic_hashes=allow_synthetic_hashes,
    )
    outside_set = outside_study_genomes or set()
    bs_by_ds = release_biosamples_by_dataset or {}

    # Load genome metadata (species, biosample, bioproject, assembly_accession, QC fields).
    genome_meta: Dict[str, Dict[str, Any]] = {}
    if later_genomes_path is not None:
        with open_jsonl(later_genomes_path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                row = json.loads(line)
                gid = value_text(row.get("genome_id"))
                if gid:
                    genome_meta[gid] = row

    # Group records by (genome_id, canonical_drug)
    calls_by_pair: Dict[Tuple[str, str], List[str]] = collections.defaultdict(list)
    mics_by_pair: Dict[Tuple[str, str], List[Tuple[int, str]]] = collections.defaultdict(list)
    species_from_amr: Dict[str, str] = {}

    n_records = 0
    n_unmapped_drug = 0
    with open_jsonl(later_records_path) as rec_fh:
        for line in rec_fh:
            line = line.strip()
            if not line:
                continue
            n_records += 1
            row = json.loads(line)
            gid = value_text(row.get("genome_id"))
            if not gid:
                continue
            if gid not in species_from_amr:
                sp_name = species_of(row)
                if sp_name:
                    species_from_amr[gid] = slug(sp_name)
            ab_raw = (value_text(row.get("antibiotic")) or "").lower()
            canon = drug_map.get(ab_raw)
            if not canon:
                # Fallback direct slug match if drug_map already holds canonical names
                canon_slug = slug(ab_raw)
                if canon_slug and any(ds.endswith(f"__{canon_slug}") for ds in eligible_datasets):
                    canon = canon_slug
                else:
                    n_unmapped_drug += 1
                    continue
            call = parse_call(value_text(row.get("resistant_phenotype")))
            if call is not None:
                calls_by_pair[(gid, slug(canon))].append(call)
            mic = parse_mic_record(row)
            if mic is not None:
                mics_by_pair[(gid, slug(canon))].append(mic)

    # Resolve species slug per genome (prefer later-genomes.jsonl, fallback to AMR genome_name)
    pairs: List[CuratedPair] = []
    excluded_in_release = 0
    excluded_biosample_dup = 0
    excluded_outside_274 = 0
    excluded_no_rs_label = 0
    excluded_qc = 0

    for (gid, drug_sl), calls in sorted(calls_by_pair.items()):
        if gid in release_genome_ids:
            excluded_in_release += 1
            continue
        meta = genome_meta.get(gid, {})
        # Basic metadata QC parity with src/curate.rs (poor quality / >1000 contigs / CheckM)
        if value_text(meta.get("genome_quality")) == "Poor":
            excluded_qc += 1
            continue
        contigs = meta.get("contigs")
        if isinstance(contigs, (int, float)) and contigs > 1000:
            excluded_qc += 1
            continue
        comp = meta.get("checkm_completeness")
        if isinstance(comp, (int, float)) and comp < 90.0:
            excluded_qc += 1
            continue
        contam = meta.get("checkm_contamination")
        if isinstance(contam, (int, float)) and contam > 10.0:
            excluded_qc += 1
            continue

        sp_name = species_of(meta)
        sp_sl = slug(sp_name) if sp_name else species_from_amr.get(gid, "")
        if not sp_sl:
            excluded_outside_274 += 1
            continue
        ds = f"{sp_sl}__{drug_sl}"
        if ds not in eligible_datasets:
            excluded_outside_274 += 1
            continue

        bs = (value_text(meta.get("biosample_accession")) or "").upper() or None
        if bs and bs in bs_by_ds.get(ds, set()):
            excluded_biosample_dup += 1
            continue

        label, has_i = aggregate_r_or_s_wins(calls)
        if label is None:
            excluded_no_rs_label += 1
            continue

        mic_agg = aggregate_mics(mics_by_pair.get((gid, drug_sl), ()))
        pairs.append(
            CuratedPair(
                genome_id=gid,
                dataset=ds,
                species_slug=sp_sl,
                drug_slug=drug_sl,
                label=label,
                has_i_record=has_i,
                mic_log2=mic_agg[0] if mic_agg else None,
                mic_censor=mic_agg[1] if mic_agg else None,
                in_outside_study_20261112=(gid in outside_set),
                bioproject=value_text(meta.get("bioproject_accession")),
                biosample=bs,
                assembly_accession=value_text(meta.get("assembly_accession")),
            )
        )

    by_ds_r: Dict[str, int] = collections.Counter()
    by_ds_s: Dict[str, int] = collections.Counter()
    by_ds_i: Dict[str, int] = collections.Counter()
    by_ds_mic: Dict[str, int] = collections.Counter()
    by_ds_exact: Dict[str, int] = collections.Counter()
    by_ds_second_look: Dict[str, int] = collections.Counter()
    for p in pairs:
        if p.label == "R":
            by_ds_r[p.dataset] += 1
        else:
            by_ds_s[p.dataset] += 1
        if p.has_i_record:
            by_ds_i[p.dataset] += 1
        if p.mic_log2 is not None:
            by_ds_mic[p.dataset] += 1
            if p.mic_censor == "exact":
                by_ds_exact[p.dataset] += 1
        if p.in_outside_study_20261112:
            by_ds_second_look[p.dataset] += 1

    scorable_ge25 = sorted(
        ds for ds in (set(by_ds_r) | set(by_ds_s)) if by_ds_r[ds] >= 25 and by_ds_s[ds] >= 25
    )
    scorable_mic_ge100_50 = sorted(
        ds for ds in scorable_ge25 if by_ds_mic[ds] >= 100 and by_ds_exact[ds] >= 50
    )

    audit = {
        "hashes": hashes,
        "n_records_read": n_records,
        "n_unmapped_drug_records": n_unmapped_drug,
        "excluded_in_release": excluded_in_release,
        "excluded_biosample_dup": excluded_biosample_dup,
        "excluded_outside_274": excluded_outside_274,
        "excluded_no_rs_label": excluded_no_rs_label,
        "excluded_qc": excluded_qc,
        "n_curated_pairs_in_274": len(pairs),
        "n_unique_genomes_in_274": len({p.genome_id for p in pairs}),
        "n_scorable_ge25_datasets": len(scorable_ge25),
        "n_scorable_mic_ge100_exact50_datasets": len(scorable_mic_ge100_50),
        "n_pairs_with_i_record": sum(by_ds_i.values()),
        "n_pairs_in_outside_study_20261112": sum(by_ds_second_look.values()),
        "scorable_ge25_datasets": scorable_ge25,
        "scorable_mic_ge100_exact50_datasets": scorable_mic_ge100_50,
    }
    return pairs, audit
