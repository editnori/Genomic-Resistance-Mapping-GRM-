#!/usr/bin/env python3
"""Strictly fold-isolated Area 4B-v2 multi-block feature pipeline & calibration wrapper.

Wires all frozen Area 4B modules directly (zero reimplementation):
- Block 0: Explicit `known_gene_v2` catalog anchor (`X_block0`) with its own L2 penalty
  (`block0_kg_plus_b1`) so L2 regularization never dilutes causal catalog calls across
  200+ correlated Block-1 genes
- Block 1: AMRFinderPlus allele + subclass + Layer-2 intactness/disruption
- Block 2: Multi-scale `k = 15 + 31` union screened via lineage-stratified CMH strictly
  on training rows, gated by a lineage-clustered inner-CV `1-SE` balanced-accuracy guard
- Legacy opt-in Blocks 3 & 4 (retired from default Area 4B-v2):
  `ProteinVariantEncoder` + `BurdenEncoder` + `SitePositionContextEncoder` and `reg7c_strict`
- Block 6 (optional): Wave 9B `Static3DPocketEncoder` + `Spatial3DKernelEncoder` when 3D sidecar supplied
- Learner: Wave 7B `block_l2_full` (`evaluate_block_l2_fold` + `fit_block_l2_logistic`)
- Clinical calibration: Wave 8D `PlattScaler` + Bayes prior-odds shift + `3:1`/`5:1` thresholds
  + fixed-temperature Mondrian & LSWC conformal sets
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]


def _load_module(name: str, rel_path: str):
    if name in sys.modules:
        return sys.modules[name]
    full = REPO_ROOT / rel_path
    spec = importlib.util.spec_from_file_location(name, str(full))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {full}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# Ensure repo sub-packages resolve cleanly without relying on cwd.
for _sub in (
    "scripts/point-mutations",
    "scripts/mechanism",
    "scripts/selective",
    "scripts/regulatory",
):
    _p = str(REPO_ROOT / _sub)
    if _p not in sys.path:
        sys.path.insert(0, _p)

pm_features = _load_module("grm_pm_features", "scripts/point-mutations/features.py")
pm_compare = _load_module("grm_pm_compare", "scripts/point-mutations/compare.py")
amr_rule = _load_module("grm_amr_rule", "scripts/mechanism/amr_rule.py")
sel_cal = _load_module("grm_sel_cal", "scripts/selective/calibration.py")
reg7c = _load_module("grm_reg7c_strict", "scripts/regulatory/reg7c_strict.py")

# Regex matching AMRFinderPlus point mutation tokens like `gyrA_S83L`, `rpoB_S450L`, `ampC_C-42T`.
_AA_SUB_RE = re.compile(r"^([A-Za-z0-9\-]+)_([A-Z*])(\d+)([A-Z*])$")
_PROMOTER_RE = re.compile(r"^([A-Za-z0-9\-]+)_[acgtACGT]-?\d+[acgtACGT]$")
_PORIN_REPRESSOR_GENES: frozenset[str] = frozenset({
    "ompf", "ompc", "ompk35", "ompk36", "ompk37", "oprd",
    "marr", "acrr", "ramr", "soxr", "mgrb", "pmrb", "phoq",
    "glpk", "mmpr5", "rv0678", "ampc", "ampd", "ampr", "pbp2x", "pbp1a", "pbp2b",
    "inha", "fabg1", "pnca", "katg", "rpob", "gyra", "gyrb", "parc", "embb",
})

# Standard drug -> AMRFinderPlus rule tokens matching `scripts/mechanism/amr_rule.py` conventions.
DRUG_CLASS_FALLBACK: Dict[str, Tuple[str, ...]] = {
    "amikacin": ("AMIKACIN", "AMINOGLYCOSIDE"),
    "amoxicillin": ("AMOXICILLIN", "BETA-LACTAM"),
    "amoxicillin_clavulanate": ("BETA-LACTAM", "AMOXICILLIN-CLAVULANIC ACID", "CEPHALOSPORIN"),
    "ampicillin": ("AMPICILLIN", "BETA-LACTAM"),
    "ampicillin_sulbactam": ("BETA-LACTAM", "AMPICILLIN-SULBACTAM"),
    "azithromycin": ("AZITHROMYCIN", "MACROLIDE"),
    "aztreonam": ("AZTREONAM", "BETA-LACTAM", "CEPHALOSPORIN"),
    "bedaquiline": ("BEDAQUILINE",),
    "capreomycin": ("CAPREOMYCIN",),
    "cefazolin": ("CEFAZOLIN", "CEPHALOSPORIN", "BETA-LACTAM"),
    "cefepime": ("CEFEPIME", "CEPHALOSPORIN", "BETA-LACTAM"),
    "cefotaxime": ("CEFOTAXIME", "CEPHALOSPORIN", "BETA-LACTAM"),
    "cefoxitin": ("CEFOXITIN", "CEPHALOSPORIN", "BETA-LACTAM", "METHICILLIN"),
    "ceftazidime": ("CEFTAZIDIME", "CEPHALOSPORIN", "BETA-LACTAM"),
    "ceftiofur": ("CEFTIOFUR", "CEPHALOSPORIN", "BETA-LACTAM"),
    "ceftriaxone": ("CEFTRIAXONE", "CEPHALOSPORIN", "BETA-LACTAM"),
    "cefuroxime": ("CEFUROXIME", "CEPHALOSPORIN", "BETA-LACTAM"),
    "chloramphenicol": ("CHLORAMPHENICOL", "PHENICOL"),
    "ciprofloxacin": ("CIPROFLOXACIN", "QUINOLONE"),
    "clindamycin": ("CLINDAMYCIN", "LINCOSAMIDE"),
    "clofazimine": ("CLOFAZIMINE",),
    "colistin": ("COLISTIN", "POLYMYXIN"),
    "cycloserine": ("CYCLOSERINE",),
    "daptomycin": ("DAPTOMYCIN",),
    "delamanid": ("DELAMANID",),
    "doxycycline": ("DOXYCYCLINE", "TETRACYCLINE"),
    "ertapenem": ("ERTAPENEM", "CARBAPENEM"),
    "erythromycin": ("ERYTHROMYCIN", "MACROLIDE"),
    "ethambutol": ("ETHAMBUTOL",),
    "ethionamide": ("ETHIONAMIDE",),
    "fosfomycin": ("FOSFOMYCIN",),
    "fusidic_acid": ("FUSIDIC ACID", "FUSIDIC_ACID"),
    "gentamicin": ("GENTAMICIN", "AMINOGLYCOSIDE"),
    "imipenem": ("IMIPENEM", "CARBAPENEM"),
    "isoniazid": ("ISONIAZID",),
    "kanamycin": ("KANAMYCIN", "AMINOGLYCOSIDE"),
    "levofloxacin": ("LEVOFLOXACIN", "QUINOLONE"),
    "linezolid": ("LINEZOLID", "OXAZOLIDINONE"),
    "meropenem": ("MEROPENEM", "CARBAPENEM"),
    "methicillin": ("METHICILLIN", "BETA-LACTAM"),
    "minocycline": ("MINOCYCLINE", "TETRACYCLINE"),
    "moxifloxacin": ("MOXIFLOXACIN", "QUINOLONE"),
    "mupirocin": ("MUPIROCIN",),
    "nalidixic_acid": ("NALIDIXIC ACID", "QUINOLONE"),
    "nicotinamide": ("NICOTINAMIDE", "PYRAZINAMIDE"),
    "nitrofurantoin": ("NITROFURANTOIN",),
    "ofloxacin": ("OFLOXACIN", "QUINOLONE"),
    "oxacillin": ("METHICILLIN", "BETA-LACTAM"),
    "para_aminosalicylic_acid": ("PARA_AMINOSALICYLIC_ACID",),
    "pefloxacin": ("PEFLOXACIN", "QUINOLONE"),
    "penicillin": ("PENICILLIN", "BETA-LACTAM"),
    "piperacillin_tazobactam": ("PIPERACILLIN-TAZOBACTAM", "BETA-LACTAM", "CEPHALOSPORIN"),
    "pretomanid": ("PRETOMANID",),
    "prothionamide": ("PROTHIONAMIDE", "ETHIONAMIDE"),
    "pyrazinamide": ("PYRAZINAMIDE",),
    "rifabutin": ("RIFABUTIN", "RIFAMPIN", "RIFAMYCIN"),
    "rifampin": ("RIFAMPIN", "RIFAMYCIN"),
    "spectinomycin": ("SPECTINOMYCIN",),
    "streptomycin": ("STREPTOMYCIN", "AMINOGLYCOSIDE"),
    "sulfamethoxazole": ("SULFONAMIDE",),
    "sulfamethoxazole_trimethoprim": ("SULFONAMIDE", "TRIMETHOPRIM"),
    "sulfisoxazole": ("SULFONAMIDE",),
    "teicoplanin": ("TEICOPLANIN", "GLYCOPEPTIDE"),
    "tetracycline": ("TETRACYCLINE",),
    "tigecycline": ("TIGECYCLINE", "TETRACYCLINE"),
    "tobramycin": ("TOBRAMYCIN", "AMINOGLYCOSIDE"),
    "trimethoprim": ("TRIMETHOPRIM",),
    "vancomycin": ("VANCOMYCIN", "GLYCOPEPTIDE"),
}


def parse_amr_tsv(path: Optional[Path]) -> List[Dict[str, str]]:
    """Read an AMRFinderPlus TSV table if present; return empty list if missing."""
    if path is None or not path.exists():
        return []
    return list(amr_rule.read_table(path))


def _row_field(row: Dict[str, str], *names: str) -> str:
    for n in names:
        val = row.get(n)
        if val is not None and str(val).strip():
            return str(val).strip()
    return ""


def _normalize_amr_row(row: Dict[str, str]) -> Dict[str, str]:
    """Normalize either `amr_rule.read_table()` canonical lowercase rows or raw TSV rows."""
    if "symbol" in row and "subtype" in row and "scope" in row and "method" in row:
        return row
    sym = _row_field(row, "symbol", "Element symbol", "Gene symbol")
    typ = _row_field(row, "type", "Element type", "Type") or "AMR"
    method = _row_field(row, "method", "Method") or "EXACTX"
    sub = _row_field(row, "subtype", "Element subtype", "Subtype")
    if not sub:
        sub = "POINT" if "POINT" in method.upper() else "AMR"
    scope = _row_field(row, "scope", "Scope") or "core"
    cls = _row_field(row, "class", "Class")
    subcls = _row_field(row, "subclass", "Subclass")
    return {
        "symbol": sym,
        "type": typ,
        "subtype": sub,
        "scope": scope,
        "class": cls,
        "subclass": subcls,
        "method": method,
    }


def extract_protein_variants_from_amr(rows: Sequence[Dict[str, str]]) -> List[Dict[str, Any]]:
    """Convert AMRFinderPlus `POINT` and disrupted `AMR` rows into Track B variant records."""
    variants: List[Dict[str, Any]] = []
    for raw_row in rows:
        row = _normalize_amr_row(raw_row)
        sym = row["symbol"]
        if not sym:
            continue
        m = _AA_SUB_RE.match(sym)
        if m:
            gene, ref_aa, pos_s, alt_aa = m.group(1), m.group(2), m.group(3), m.group(4)
            if ref_aa == alt_aa:
                continue  # Strictly exclude synonymous substitutions.
            kind = "nonsense" if alt_aa == "*" else "missense"
            variants.append({
                "gene": gene,
                "change": f"{ref_aa}{pos_s}{alt_aa}",
                "pos": int(pos_s),
                "ref": ref_aa,
                "alt": alt_aa,
                "kind": kind,
                "effect": kind,
            })
            continue
        # Capture premature stops / frameshifts / disrupted AMR target genes as LoF burden events.
        if amr_rule.is_disrupt(row):
            gene = sym.split("_")[0]
            if gene:
                kind = "frameshift" if "FRAME" in row["method"].upper() else "nonsense"
                variants.append({
                    "gene": gene,
                    "change": f"{kind}_disrupt",
                    "pos": 1,
                    "ref": "X",
                    "alt": "*",
                    "kind": kind,
                    "effect": "lof",
                })
    return variants


import csv as _csv

_DRUG_RULES_BY_DATASET: Dict[str, Tuple[Tuple[str, ...], ...]] = {}
_DRUG_RULES_BY_DRUG: Dict[str, Tuple[Tuple[str, ...], ...]] = {}
_DRUG_RULES_PATH = REPO_ROOT / "scripts" / "mechanism" / "drug_rules.tsv"
if _DRUG_RULES_PATH.exists():
    _mtb_rules_pending: List[Tuple[str, Tuple[Tuple[str, ...], ...]]] = []
    with open(_DRUG_RULES_PATH, "rt", encoding="utf-8") as _rf:
        for _row in _csv.DictReader(_rf, delimiter="\t"):
            _ds = (_row.get("dataset") or "").strip()
            _rt = (_row.get("rule") or "").strip()
            if _ds and _rt:
                _parsed = tuple(tuple(g) for g in amr_rule.parse_rule(_rt))
                _DRUG_RULES_BY_DATASET[_ds] = _parsed
                if "__" in _ds:
                    _sp_key, _dr_key = _ds.split("__", 1)
                    if _sp_key == "mycobacterium_tuberculosis":
                        _mtb_rules_pending.append((_dr_key, _parsed))
                    else:
                        _DRUG_RULES_BY_DRUG.setdefault(_dr_key, _parsed)
    for _dr_key, _parsed in _mtb_rules_pending:
        _DRUG_RULES_BY_DRUG.setdefault(_dr_key, _parsed)


def _norm_slug(text: str) -> str:
    t = "".join(c if (c.isascii() and c.isalnum()) else "_" for c in text.strip().lower())
    return "_".join(p for p in t.split("_") if p)


def resolve_catalog_rule(
    species_slug: str,
    drug_slug: str,
    rule_tokens: Optional[Sequence[str]] = None,
) -> Tuple[Tuple[str, ...], ...]:
    """Resolve species-specific `drug_rules.tsv` rule cleanly without cross-species C: mismatch."""
    if rule_tokens is not None:
        # CNF rule with a single OR-group: `((tok1, tok2, ...),)` matching `amr_rule.parse_rule`.
        or_tokens: List[str] = []
        for tok in rule_tokens:
            if tok.startswith(("C:", "S:")):
                or_tokens.append(tok)
            else:
                or_tokens.append(f"S:{tok}")
                or_tokens.append(f"C:{tok}")
        return (tuple(or_tokens),)

    sp = _norm_slug(species_slug)
    dr = _norm_slug(drug_slug)
    ds_key = f"{sp}__{dr}"
    rule = _DRUG_RULES_BY_DATASET.get(ds_key)
    if rule is not None:
        return rule
    # Never let M. tuberculosis inherit a non-MTB C: class-only rule from `_DRUG_RULES_BY_DRUG`.
    if sp == "mycobacterium_tuberculosis":
        fb = DRUG_CLASS_FALLBACK.get(dr, (dr.upper(),))
        return (tuple(f"S:{t}" for t in fb),)
    rule = _DRUG_RULES_BY_DRUG.get(dr)
    if rule is not None:
        return rule
    fb = DRUG_CLASS_FALLBACK.get(dr, (dr.upper().replace("_", " "),))
    return (tuple(f"{pref}:{t}" for t in fb for pref in ("S", "C")),)


def evaluate_catalog_rule(
    rows: Sequence[Dict[str, str]],
    species_slug: str,
    drug_slug: str,
    rule_tokens: Optional[Sequence[str]] = None,
    *,
    catalog_v2: bool = False,
) -> int:
    """Return 1 if AMRFinderPlus/TB-Profiler calls resistance under v1 or Wave 8E `--catalog-v2`, else 0."""
    norm_rows = [_normalize_amr_row(r) for r in rows]
    rule = resolve_catalog_rule(species_slug, drug_slug, rule_tokens=rule_tokens)
    called = amr_rule.program_call(
        norm_rows,
        rule,
        variant="tool_default",
        catalog_v2=catalog_v2,
        species_slug=species_slug,
        drug=drug_slug,
    )
    return 1 if called else 0


def build_block0_catalog_v2_matrix(
    amr_rows_by_sample: Sequence[Sequence[Dict[str, str]]],
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    species_slug: str,
    drug_slug: str,
    rule_tokens: Optional[Sequence[str]] = None,
) -> Tuple[np.ndarray, np.ndarray, str]:
    """Expose `known_gene_v2` as an explicit separate Block 0 `(n, 1)` matrix (`X_block0`).

    Keeps the causal catalog anchor in its own L2 penalty block so regularization
    across 200+ correlated Block-1 genes never dilutes `known_gene_v2`.
    """
    rule = resolve_catalog_rule(species_slug, drug_slug, rule_tokens=rule_tokens)
    X_tr = np.zeros((len(train_idx), 1), dtype=np.float64)
    for r, i in enumerate(train_idx):
        X_tr[r, 0] = float(
            evaluate_catalog_rule(
                amr_rows_by_sample[int(i)],
                species_slug,
                drug_slug,
                rule_tokens=rule_tokens,
                catalog_v2=True,
            )
        )
    X_te = np.zeros((len(test_idx), 1), dtype=np.float64)
    for r, i in enumerate(test_idx):
        X_te[r, 0] = float(
            evaluate_catalog_rule(
                amr_rows_by_sample[int(i)],
                species_slug,
                drug_slug,
                rule_tokens=rule_tokens,
                catalog_v2=True,
            )
        )
    fp = hashlib.sha256(
        json.dumps(
            {
                "block": "block0_known_gene_v2",
                "species": _norm_slug(species_slug),
                "drug": _norm_slug(drug_slug),
                "rule": amr_rule.format_rule(rule),
                "train_hits": int(np.sum(X_tr > 0.5)),
                "n_train": int(len(train_idx)),
            },
            sort_keys=True,
        ).encode()
    ).hexdigest()
    return X_tr, X_te, fp


def build_block1_amr_matrix(
    amr_rows_by_sample: Sequence[Sequence[Dict[str, str]]],
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    species_slug: str,
    drug_slug: str,
    rule_tokens: Optional[Sequence[str]] = None,
    *,
    min_support: int = 2,
    include_catalog_v2: bool = True,
) -> Tuple[np.ndarray, np.ndarray, str]:
    """Fit Block 1 (AMRFinderPlus allele + subclass + Layer-2 intactness [+ optional catalog-v2]) on `train_idx` only."""
    def _tokens_for(rows: Sequence[Dict[str, str]]) -> set[str]:
        toks: set[str] = set()
        for raw_row in rows:
            row = _normalize_amr_row(raw_row)
            elem_type = row["type"].upper()
            if elem_type and elem_type != "AMR":
                continue
            sym = row["symbol"]
            sub = row["subclass"]
            if sym:
                toks.add(f"sym::{sym}")
                if amr_rule.is_disrupt(row) or amr_rule.is_partial(row):
                    toks.add(f"disrupt::{sym}")
                else:
                    toks.add(f"intact::{sym}")
            if sub:
                for part in sub.split("/"):
                    p = part.strip()
                    if p:
                        toks.add(f"sub::{p}")
        if include_catalog_v2 and evaluate_catalog_rule(rows, species_slug, drug_slug, rule_tokens, catalog_v2=True):
            toks.add("rule::catalog_v2")
        return toks

    counts: Dict[str, int] = {}
    tr_sets: List[set[str]] = []
    for i in train_idx:
        s = _tokens_for(amr_rows_by_sample[int(i)])
        tr_sets.append(s)
        for t in s:
            counts[t] = counts.get(t, 0) + 1

    vocab = sorted(t for t, c in counts.items() if c >= min_support or (include_catalog_v2 and t == "rule::catalog_v2"))
    col_of = {t: j for j, t in enumerate(vocab)}
    p = len(vocab)
    X_tr = np.zeros((len(train_idx), p), dtype=np.float64)
    for r, s in enumerate(tr_sets):
        for t in s:
            j = col_of.get(t)
            if j is not None:
                X_tr[r, j] = 1.0

    X_te = np.zeros((len(test_idx), p), dtype=np.float64)
    for r, i in enumerate(test_idx):
        for t in _tokens_for(amr_rows_by_sample[int(i)]):
            j = col_of.get(t)
            if j is not None:
                X_te[r, j] = 1.0

    fp = hashlib.sha256(
        json.dumps({"block": "block1_amr", "include_catalog_v2": include_catalog_v2, "vocab": vocab}, sort_keys=True).encode()
    ).hexdigest()
    return X_tr, X_te, fp


def build_block0_kg_plus_b1_matrices(
    amr_rows_by_sample: Sequence[Sequence[Dict[str, str]]],
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    species_slug: str,
    drug_slug: str,
    rule_tokens: Optional[Sequence[str]] = None,
    *,
    min_support: int = 2,
) -> Tuple[np.ndarray, np.ndarray, str, np.ndarray, np.ndarray, str]:
    """Return separate `(X_block0_tr, X_block0_te, fp0, X_block1_tr, X_block1_te, fp1)` arrays for `block0_kg_plus_b1`."""
    X_b0_tr, X_b0_te, fp0 = build_block0_catalog_v2_matrix(
        amr_rows_by_sample, train_idx, test_idx, species_slug, drug_slug, rule_tokens=rule_tokens
    )
    X_b1_tr, X_b1_te, fp1 = build_block1_amr_matrix(
        amr_rows_by_sample,
        train_idx,
        test_idx,
        species_slug,
        drug_slug,
        rule_tokens=rule_tokens,
        min_support=min_support,
        include_catalog_v2=False,
    )
    return X_b0_tr, X_b0_te, fp0, X_b1_tr, X_b1_te, fp1


def cmh_screen_scores(
    X_bin: np.ndarray,
    y: np.ndarray,
    strata: np.ndarray,
    *,
    min_support: int = 3,
) -> np.ndarray:
    """Vectorized Cochran-Mantel-Haenszel Z^2 statistic across lineage strata (training rows only)."""
    n, p = X_bin.shape
    if p == 0 or n == 0:
        return np.zeros(p, dtype=np.float64)
    y_f = (np.asarray(y, dtype=bool)).astype(np.float64)
    x_f = (X_bin > 0.5).astype(np.float64)
    sup = x_f.sum(axis=0)
    valid = (sup >= float(min_support)) & (sup <= float(n - min_support))

    num = np.zeros(p, dtype=np.float64)
    den = np.zeros(p, dtype=np.float64)
    used_strata = 0
    for s_id in np.unique(strata):
        mask = strata == s_id
        n_k = int(mask.sum())
        if n_k < 2:
            continue
        yk = y_f[mask]
        m1 = float(yk.sum())
        m0 = float(n_k) - m1
        if m1 <= 0.0 or m0 <= 0.0:
            continue
        used_strata += 1
        Xk = x_f[mask]
        n1 = Xk.sum(axis=0)
        n0 = float(n_k) - n1
        a = Xk.T @ yk
        e_a = (n1 * m1) / float(n_k)
        v_a = (n1 * n0 * m1 * m0) / (float(n_k) * float(n_k) * float(n_k - 1))
        num += a - e_a
        den += v_a

    # Fallback to unstratified Pearson chi-square when every lineage cluster is monomorphic.
    if used_strata == 0 and n >= 2:
        m1 = float(y_f.sum())
        m0 = float(n) - m1
        if m1 > 0.0 and m0 > 0.0:
            n1 = x_f.sum(axis=0)
            n0 = float(n) - n1
            a = x_f.T @ y_f
            num = a - (n1 * m1) / float(n)
            den = (n1 * n0 * m1 * m0) / (float(n) * float(n) * float(n - 1))

    stat = np.zeros(p, dtype=np.float64)
    pos = valid & (den > 1e-12)
    stat[pos] = (num[pos] * num[pos]) / den[pos]
    return stat


def screen_k15_k31_union_cmh(
    X_k15_tr: Optional[np.ndarray],
    X_k15_te: Optional[np.ndarray],
    X_k31_tr: np.ndarray,
    X_k31_te: np.ndarray,
    y_tr: np.ndarray,
    strata_tr: np.ndarray,
    *,
    budget: int = 4000,
    min_support: Optional[int] = None,
) -> Tuple[np.ndarray, np.ndarray, str]:
    """Screen `k=15 + k=31` union strictly on `train` via lineage-stratified CMH (`K15` first on ties)."""
    n_tr = int(X_k31_tr.shape[0])
    sup = max(3, n_tr // 200) if min_support is None else int(min_support)
    if X_k15_tr is not None and X_k15_tr.shape[1] > 0:
        assert X_k15_te is not None
        # Deduplicate identical training column patterns, keeping K15 first (parity with src/input_arms.rs).
        X_all_tr = np.concatenate([X_k15_tr, X_k31_tr], axis=1)
        X_all_te = np.concatenate([X_k15_te, X_k31_te], axis=1)
        n_k15 = int(X_k15_tr.shape[1])
    else:
        X_all_tr = X_k31_tr
        X_all_te = X_k31_te
        n_k15 = 0

    scores = cmh_screen_scores(X_all_tr, y_tr, strata_tr, min_support=sup)
    # Deterministic sort: descending CMH score, then K15 before K31 (lower index first).
    order = sorted(
        (j for j in range(X_all_tr.shape[1]) if scores[j] > 0.0),
        key=lambda j: (-round(float(scores[j]), 10), j),
    )
    # Deduplicate identical binary training columns in priority order.
    seen_hashes: set[bytes] = set()
    kept: List[int] = []
    for j in order:
        col_bytes = np.packbits((X_all_tr[:, j] > 0.5).astype(np.uint8)).tobytes()
        if col_bytes in seen_hashes:
            continue
        seen_hashes.add(col_bytes)
        kept.append(j)
        if len(kept) >= budget:
            break

    if not kept:
        fp = hashlib.sha256(b"block2_k15_k31:empty").hexdigest()
        return (
            np.zeros((n_tr, 0), dtype=np.float64),
            np.zeros((X_all_te.shape[0], 0), dtype=np.float64),
            fp,
        )
    idx = np.array(kept, dtype=np.int64)
    n_kept_k15 = int(np.sum(idx < n_k15))
    fp = hashlib.sha256(
        json.dumps({"block": "block2_k15_k31", "n_k15": n_kept_k15, "kept": kept[:64], "total": len(kept)}).encode()
    ).hexdigest()
    return (
        np.ascontiguousarray(X_all_tr[:, idx], dtype=np.float64),
        np.ascontiguousarray(X_all_te[:, idx], dtype=np.float64),
        fp,
    )


def build_block4_reg7c_matrix(
    amr_rows_by_sample: Sequence[Sequence[Dict[str, str]]],
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    y_train: np.ndarray,
    *,
    extra_reg_matrix: Optional[np.ndarray] = None,
    extra_reg_names: Optional[Sequence[str]] = None,
    min_support: int = 2,
) -> Tuple[np.ndarray, np.ndarray, str]:
    """Build Wave 7C/8B `reg7c_strict` regulatory/porin/repressor block oriented strictly on `train_idx`."""
    def _reg_tokens(rows: Sequence[Dict[str, str]]) -> set[str]:
        toks: set[str] = set()
        for raw_row in rows:
            row = _normalize_amr_row(raw_row)
            sym = row["symbol"]
            if not sym:
                continue
            gene_low = sym.split("_")[0].lower()
            if _PROMOTER_RE.match(sym):
                toks.add(f"prom::{sym}")
            elif gene_low in _PORIN_REPRESSOR_GENES:
                if amr_rule.is_disrupt(row):
                    # Apply porin loop frameshift guard: require premature stop or non-loop disruption.
                    method_u = row["method"].upper()
                    has_stop = "STOP" in method_u or "*" in sym
                    is_fs = "FRAME" in method_u
                    call = reg7c.PorinCall(
                        has_frameshift=is_fs,
                        has_premature_stop=has_stop,
                        cds_absent=False,
                        is_disrupted=True,
                        indel_in_hypervariable_loop=False,
                    )
                    if int(reg7c.porin_loop_fs_guard([call])[0]) == 1:
                        toks.add(f"lof::{gene_low}")
                elif "_" in sym:
                    toks.add(f"reg_var::{sym}")
        return toks

    counts: Dict[str, int] = {}
    tr_sets: List[set[str]] = []
    for i in train_idx:
        s = _reg_tokens(amr_rows_by_sample[int(i)])
        tr_sets.append(s)
        for t in s:
            counts[t] = counts.get(t, 0) + 1

    vocab = sorted(t for t, c in counts.items() if c >= min_support)
    col_of = {t: j for j, t in enumerate(vocab)}
    X_tr = np.zeros((len(train_idx), len(vocab)), dtype=np.float64)
    for r, s in enumerate(tr_sets):
        for t in s:
            j = col_of.get(t)
            if j is not None:
                X_tr[r, j] = 1.0

    X_te = np.zeros((len(test_idx), len(vocab)), dtype=np.float64)
    for r, i in enumerate(test_idx):
        for t in _reg_tokens(amr_rows_by_sample[int(i)]):
            j = col_of.get(t)
            if j is not None:
                X_te[r, j] = 1.0

    names = list(vocab)
    if extra_reg_matrix is not None and extra_reg_matrix.shape[1] > 0:
        X_tr = np.concatenate([X_tr, np.asarray(extra_reg_matrix[train_idx], dtype=np.float64)], axis=1)
        X_te = np.concatenate([X_te, np.asarray(extra_reg_matrix[test_idx], dtype=np.float64)], axis=1)
        if extra_reg_names is not None:
            names.extend(list(extra_reg_names))
        else:
            names.extend(f"ext_reg_{k}" for k in range(extra_reg_matrix.shape[1]))

    if X_tr.shape[1] == 0:
        return X_tr, X_te, hashlib.sha256(b"block4_reg7c:empty").hexdigest()

    # Strictly fit Wave 7C susceptible-anchored minority consensus orientation on training rows ONLY.
    orientator = reg7c.FoldSafeConsensusOrientator(minority_freq_max=reg7c.CONSENSUS_MINORITY_MAX)
    susc_mask = ~np.asarray(y_train, dtype=bool)
    orientator.fit(X_tr, y_train_susceptible=susc_mask)
    X_tr_o = orientator.transform(X_tr)
    X_te_o = orientator.transform(X_te)
    kept_names = [nm for nm, k in zip(names, orientator.kept_mask_) if k]
    if X_tr_o.shape[1] == 0:
        return X_tr_o, X_te_o, orientator.state_fingerprint()

    # Validate post-orientation schema strictly on training statistics.
    records = []
    for j, nm in enumerate(kept_names):
        freq = float(np.mean(X_tr_o[:, j] > 0.5))
        records.append(
            reg7c.Reg7cFeatureRecord(
                name=nm,
                feature_class="promoter" if nm.startswith("prom::") else "acquired_amr",
                presence_rate=1.0,
                carrier_freq=min(freq, 0.50),
            )
        )
    report = reg7c.validate_reg7c_schema(records)
    admitted_set = set(report.admitted)
    keep_cols = [j for j, nm in enumerate(kept_names) if nm in admitted_set]
    if not keep_cols:
        return (
            np.zeros((len(train_idx), 0), dtype=np.float64),
            np.zeros((len(test_idx), 0), dtype=np.float64),
            orientator.state_fingerprint(),
        )
    return (
        np.ascontiguousarray(X_tr_o[:, keep_cols], dtype=np.float64),
        np.ascontiguousarray(X_te_o[:, keep_cols], dtype=np.float64),
        orientator.state_fingerprint(),
    )


def make_grouped_inner_folds(
    y_train: np.ndarray,
    groups_train: np.ndarray,
    inner_k: int = 5,
) -> np.ndarray:
    """Deterministic greedy balanced group-stratified inner fold assignment strictly inside `train`."""
    n = len(y_train)
    k = max(2, min(int(inner_k), len(np.unique(groups_train))))
    yb = np.asarray(y_train, dtype=bool)
    by_grp: Dict[int, List[int]] = {}
    for idx, g in enumerate(groups_train):
        by_grp.setdefault(int(g), []).append(idx)

    # Sort groups deterministically: descending size, then descending positive count, then group ID.
    ordered_grps = sorted(
        by_grp.items(),
        key=lambda kv: (-len(kv[1]), -int(yb[kv[1]].sum()), kv[0]),
    )
    fold_tot = [0] * k
    fold_pos = [0] * k
    assign = np.zeros(n, dtype=np.int64)
    for _, members in ordered_grps:
        pos_c = int(yb[members].sum())
        # Assign to fold with lowest positive count (when group has positives), else lowest total.
        if pos_c > 0:
            best_f = min(range(k), key=lambda f: (fold_pos[f], fold_tot[f], f))
        else:
            best_f = min(range(k), key=lambda f: (fold_tot[f], fold_pos[f], f))
        for idx in members:
            assign[idx] = best_f
        fold_tot[best_f] += len(members)
        fold_pos[best_f] += pos_c
    return assign


@dataclass
class Area4BBinaryFitResult:
    test_probs_raw: np.ndarray
    test_probs_platt: np.ndarray
    oof_probs_raw: np.ndarray
    oof_probs_platt: np.ndarray
    picked_lambdas: Tuple[float, ...]
    block_names: Tuple[str, ...]
    block_widths: Tuple[int, ...]
    platt_scaler: Any
    conformal: Any
    state_fingerprints: Dict[str, str]
    pi_train: float
    candidate_block_names: Tuple[str, ...] = ()
    guard_info: Optional[Dict[str, Any]] = None


def fit_and_score_area4b_binary(
    block_specs: Sequence[Tuple[str, Any]],
    y_all: np.ndarray,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    train_groups: np.ndarray,
    *,
    inner_k: int = 5,
    lambda_grid: Sequence[float] = pm_compare.BLOCK_LAMBDA_GRID,
    block2_guard_1se: bool = True,
    guard_se_mult: float = 1.0,
    guarded_from_index: Optional[int] = None,
    block2_ratio_guard: bool = False,
    guard_min_oof_dll: float = 0.0,
    guard_require_ll_mean_pos: bool = False,
    block2_ratio_floor_alphas: Optional[Sequence[float]] = None,
) -> Area4BBinaryFitResult:
    """Fit Area 4B-v2 `block0_kg_plus_b1` (+ 1-SE guarded Block 2) + Wave 8D Platt/LSWC strictly on `train_idx`.

    Guarantees ZERO outer test reads during feature fitting, inner-CV block-lambda
    selection, 1-SE Block-2 gating, fixed-temperature OOF calibration, Platt scaling,
    and conformal nonconformity scoring.
    """
    n_total = len(y_all)
    tr_idx = np.asarray(train_idx, dtype=np.int64)
    te_idx = np.asarray(test_idx, dtype=np.int64)
    y_bool = np.asarray(y_all, dtype=bool)
    y_tr = y_bool[tr_idx]

    train_mask = np.zeros(n_total, dtype=bool)
    train_mask[tr_idx] = True
    test_mask = np.zeros(n_total, dtype=bool)
    test_mask[te_idx] = True

    inner_local = make_grouped_inner_folds(y_tr, np.asarray(train_groups, dtype=np.int64), inner_k=inner_k)
    eff_k = int(len(np.unique(inner_local)))
    inner_full = np.full(n_total, -1, dtype=np.int64)
    inner_full[tr_idx] = inner_local

    fo = {"fold": 0, "train": train_mask, "test": test_mask, "inner": inner_full}
    arm_specs = [spec for _, spec in block_specs]
    candidate_block_names = tuple(name for name, _ in block_specs)

    eff_guard_idx = guarded_from_index
    if eff_guard_idx is None and block2_guard_1se:
        b2_idx = next((i for i, nm in enumerate(candidate_block_names) if nm.startswith("block2")), None)
        if b2_idx is not None and b2_idx >= 1:
            eff_guard_idx = b2_idx

    eff_se_mult = max(float(guard_se_mult), 1.5) if block2_ratio_guard else float(guard_se_mult)
    eff_min_dll = max(float(guard_min_oof_dll), 0.010) if block2_ratio_guard else float(guard_min_oof_dll)
    eff_req_ll_pos = True if block2_ratio_guard else bool(guard_require_ll_mean_pos)
    eff_rf_alphas = (0.5, 1.0) if (block2_ratio_guard and block2_ratio_floor_alphas is None) else block2_ratio_floor_alphas
    fold_row, te_probs_raw, fit_state = pm_compare.evaluate_block_l2_fold(
        arm_specs,
        y_bool,
        fo,
        inner_k=eff_k,
        lambda_grid=lambda_grid,
        search="auto",
        max_sweeps=3,
        guarded_from_index=eff_guard_idx,
        guard_se_mult=eff_se_mult,
        guard_min_oof_dll=eff_min_dll,
        guard_require_ll_mean_pos=eff_req_ll_pos,
        block2_ratio_floor_alphas=eff_rf_alphas,
    )
    picked_lambdas = tuple(float(x) for x in fit_state["picked_lambdas"])
    active_indices = tuple(int(i) for i in fit_state.get("active_block_indices", tuple(range(len(arm_specs)))))
    active_specs = [arm_specs[idx] for idx in active_indices]
    active_block_names = tuple(candidate_block_names[idx] for idx in active_indices)

    # Compute FIXED-TEMPERATURE inner OOF probabilities strictly at `picked_lambdas` on active blocks (Wave 8D guardrail).
    oof_probs_raw = np.full(len(tr_idx), float(np.mean(y_tr)), dtype=np.float64)
    local_pos = {int(g_i): l_i for l_i, g_i in enumerate(tr_idx)}
    for j in range(eff_k):
        in_tr = np.flatnonzero(train_mask & (inner_full != j))
        in_va = np.flatnonzero(train_mask & (inner_full == j))
        if len(in_tr) == 0 or len(in_va) == 0:
            continue
        y_in_tr = y_bool[in_tr]
        if int(y_in_tr.sum()) == 0 or int(y_in_tr.sum()) == len(y_in_tr):
            va_loc = np.array([local_pos[int(g_i)] for g_i in in_va], dtype=np.int64)
            oof_probs_raw[va_loc] = float(np.mean(y_in_tr))
            continue
        tr_blocks = []
        va_blocks = []
        for spec in active_specs:
            Xb_tr, Xb_va, _ = spec.fit_transform_pair(in_tr, in_va, y_in_tr)
            tr_blocks.append(Xb_tr)
            va_blocks.append(Xb_va)
        nonempty_va = [b for b in va_blocks if b.shape[1] > 0]
        X_va_cat = (
            np.ascontiguousarray(np.concatenate(nonempty_va, axis=1), dtype=np.float64)
            if nonempty_va
            else np.zeros((len(in_va), 0), dtype=np.float64)
        )
        fit_j = pm_compare.fit_block_l2_logistic(tr_blocks, y_in_tr, picked_lambdas)
        if fit_j["null_fit"]:
            preds_j = np.full(len(in_va), float(np.mean(y_in_tr)), dtype=np.float64)
        else:
            preds_j = pm_compare.predict_l2_logistic(X_va_cat, fit_j["coef"], fit_j["intercept"])
        va_loc = np.array([local_pos[int(g_i)] for g_i in in_va], dtype=np.int64)
        oof_probs_raw[va_loc] = preds_j

    # Fit Wave 8D FixedTempConformalPredictor (PlattScaler + Mondrian + LSWC) strictly on training OOF.
    conformal = sel_cal.FixedTempConformalPredictor()
    conformal.fit(oof_probs_raw, y_tr.astype(np.float64))
    platt = conformal.scaler
    oof_probs_platt = platt.transform(oof_probs_raw)
    test_probs_platt = platt.transform(te_probs_raw)

    fps: Dict[str, str] = {
        "platt": platt.state_fingerprint(),
        "conformal": conformal.state_fingerprint(),
    }
    for bname, enc in fit_state.get("encoders", {}).items():
        if isinstance(enc, str):
            fps[bname] = enc
        elif hasattr(enc, "state_fingerprint"):
            fps[bname] = enc.state_fingerprint()

    block_widths = tuple(int(w) for w in fit_state.get("block_widths", ()))
    pi_train = float(np.clip(np.mean(y_tr), sel_cal.PROB_CLIP_EPS, 1.0 - sel_cal.PROB_CLIP_EPS))

    return Area4BBinaryFitResult(
        test_probs_raw=np.asarray(te_probs_raw, dtype=np.float64),
        test_probs_platt=np.asarray(test_probs_platt, dtype=np.float64),
        oof_probs_raw=oof_probs_raw,
        oof_probs_platt=oof_probs_platt,
        picked_lambdas=picked_lambdas,
        block_names=active_block_names,
        block_widths=block_widths,
        platt_scaler=platt,
        conformal=conformal,
        state_fingerprints=fps,
        pi_train=pi_train,
        candidate_block_names=candidate_block_names,
        guard_info=fit_state.get("guard"),
    )


class CallableBlockArm:
    """Adapter turning any strictly fold-isolated `(tr_idx, te_idx, y_tr) -> (X_tr, X_te, state)` into an `ArmSpec`."""

    def __init__(self, name: str, fn) -> None:
        self.name = name
        self._fn = fn

    def fit_transform_pair(
        self,
        tr_idx: np.ndarray,
        te_idx: np.ndarray,
        y_tr: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray, Any]:
        return self._fn(tr_idx, te_idx, y_tr)


def build_area4b_block_specs(
    amr_rows_by_sample: Sequence[Sequence[Dict[str, str]]],
    species_slug: str,
    drug_slug: str,
    *,
    X_k15_all: Optional[np.ndarray] = None,
    X_k31_all: Optional[np.ndarray] = None,
    strata_all: Optional[np.ndarray] = None,
    kmer_budget: int = 4000,
    rule_tokens: Optional[Sequence[str]] = None,
    extra_reg_matrix: Optional[np.ndarray] = None,
    extra_reg_names: Optional[Sequence[str]] = None,
    structure_sidecar: Optional[Dict[str, Any]] = None,
    include_block0: bool = True,
    include_legacy_blocks34: bool = False,
) -> List[Tuple[str, CallableBlockArm]]:
    """Construct the Area 4B-v2 multi-block list (`Block 0` + `Block 1` + optional `Block 2`; legacy B3/B4 opt-in)."""
    specs: List[Tuple[str, CallableBlockArm]] = []

    # Block 0: Explicit separate `known_gene_v2` catalog anchor (avoids L2 dilution across Block-1 genes).
    if include_block0:
        def _b0(tr_idx: np.ndarray, te_idx: np.ndarray, y_tr: np.ndarray):
            return build_block0_catalog_v2_matrix(
                amr_rows_by_sample, tr_idx, te_idx, species_slug, drug_slug, rule_tokens=rule_tokens
            )

        specs.append(("block0_known_gene_v2", CallableBlockArm("block0_known_gene_v2", _b0)))

    # Block 1: AMRFinderPlus/TB-Profiler allele + subclass + Layer-2 intactness (+ catalog-v2 only if Block 0 off).
    def _b1(tr_idx: np.ndarray, te_idx: np.ndarray, y_tr: np.ndarray):
        return build_block1_amr_matrix(
            amr_rows_by_sample,
            tr_idx,
            te_idx,
            species_slug,
            drug_slug,
            rule_tokens=rule_tokens,
            include_catalog_v2=not include_block0,
        )

    specs.append(("block1_amr_v2", CallableBlockArm("block1_amr_v2", _b1)))

    # Block 2: Multi-scale k=15+31 CMH union screened strictly on training indices.
    if X_k31_all is not None and X_k31_all.shape[1] > 0:
        strata_vec = (
            np.asarray(strata_all, dtype=np.int64)
            if strata_all is not None
            else np.zeros(len(amr_rows_by_sample), dtype=np.int64)
        )

        def _b2(tr_idx: np.ndarray, te_idx: np.ndarray, y_tr: np.ndarray):
            xk15_tr = X_k15_all[tr_idx] if X_k15_all is not None else None
            xk15_te = X_k15_all[te_idx] if X_k15_all is not None else None
            return screen_k15_k31_union_cmh(
                xk15_tr,
                xk15_te,
                X_k31_all[tr_idx],
                X_k31_all[te_idx],
                y_tr,
                strata_vec[tr_idx],
                budget=kmer_budget,
            )

        specs.append(("block2_k15_k31_cmh", CallableBlockArm("block2_k15_k31_cmh", _b2)))

    variants_all: Optional[List[List[Dict[str, Any]]]] = None
    any_variants = False
    if include_legacy_blocks34 or structure_sidecar is not None:
        variants_all = [extract_protein_variants_from_amr(rows) for rows in amr_rows_by_sample]
        any_variants = any(bool(v) for v in variants_all)

    # Retired from default Area 4B-v2 selection; opt-in via `include_legacy_blocks34=True` for backward reproducibility.
    if include_legacy_blocks34:
        assert variants_all is not None
        if any_variants:
            def _b3(tr_idx: np.ndarray, te_idx: np.ndarray, y_tr: np.ndarray):
                tr_v = [variants_all[int(i)] for i in tr_idx]
                te_v = [variants_all[int(i)] for i in te_idx]
                tr_genes = sorted({rec["gene"] for iso in tr_v for rec in iso})
                if not tr_genes:
                    return (
                        np.zeros((len(tr_idx), 0), dtype=np.float64),
                        np.zeros((len(te_idx), 0), dtype=np.float64),
                        "block3_empty",
                    )
                enc_pv = pm_features.ProteinVariantEncoder(include_synonymous=False, min_support=2).fit(tr_v)
                enc_bd = pm_features.BurdenEncoder(tr_genes, include_synonymous=False).fit(tr_v)
                enc_sp = pm_features.SitePositionContextEncoder(tr_genes, include_synonymous=False).fit(tr_v)
                parts_tr = [enc_pv.transform(tr_v), enc_bd.transform(tr_v), enc_sp.transform(tr_v)]
                parts_te = [enc_pv.transform(te_v), enc_bd.transform(te_v), enc_sp.transform(te_v)]
                nonempty_tr = [p for p in parts_tr if p.shape[1] > 0]
                nonempty_te = [p for p in parts_te if p.shape[1] > 0]
                if not nonempty_tr:
                    return (
                        np.zeros((len(tr_idx), 0), dtype=np.float64),
                        np.zeros((len(te_idx), 0), dtype=np.float64),
                        "block3_empty",
                    )
                fp = hashlib.sha256(
                    (enc_pv.state_fingerprint() + enc_bd.state_fingerprint() + enc_sp.state_fingerprint()).encode()
                ).hexdigest()
                return (
                    np.ascontiguousarray(np.concatenate(nonempty_tr, axis=1), dtype=np.float64),
                    np.ascontiguousarray(np.concatenate(nonempty_te, axis=1), dtype=np.float64),
                    fp,
                )

            specs.append(("block3_protein_site", CallableBlockArm("block3_protein_site", _b3)))

        def _b4(tr_idx: np.ndarray, te_idx: np.ndarray, y_tr: np.ndarray):
            return build_block4_reg7c_matrix(
                amr_rows_by_sample,
                tr_idx,
                te_idx,
                y_tr,
                extra_reg_matrix=extra_reg_matrix,
                extra_reg_names=extra_reg_names,
            )

        specs.append(("block4_reg7c_strict", CallableBlockArm("block4_reg7c_strict", _b4)))

    # Block 6 (optional): Wave 9B 3D static pocket proximity + spatial kernel when sidecar provided.
    if structure_sidecar is not None and any_variants:
        assert variants_all is not None
        sidecar_genes = set(structure_sidecar.get("genes", {}).keys())

        def _b6(tr_idx: np.ndarray, te_idx: np.ndarray, y_tr: np.ndarray):
            tr_v = [variants_all[int(i)] for i in tr_idx]
            te_v = [variants_all[int(i)] for i in te_idx]
            tr_genes = sorted({rec["gene"] for iso in tr_v for rec in iso} & sidecar_genes)
            if not tr_genes:
                return (
                    np.zeros((len(tr_idx), 0), dtype=np.float64),
                    np.zeros((len(te_idx), 0), dtype=np.float64),
                    "block6_empty",
                )
            enc_st = pm_features.Static3DPocketEncoder(tr_genes, structure_sidecar, include_synonymous=False).fit(tr_v)
            enc_sk = pm_features.Spatial3DKernelEncoder(tr_genes, structure_sidecar, include_synonymous=False).fit(tr_v)
            parts_tr = [enc_st.transform(tr_v), enc_sk.transform(tr_v)]
            parts_te = [enc_st.transform(te_v), enc_sk.transform(te_v)]
            nonempty_tr = [p for p in parts_tr if p.shape[1] > 0]
            nonempty_te = [p for p in parts_te if p.shape[1] > 0]
            if not nonempty_tr:
                return (
                    np.zeros((len(tr_idx), 0), dtype=np.float64),
                    np.zeros((len(te_idx), 0), dtype=np.float64),
                    "block6_empty",
                )
            fp = hashlib.sha256((enc_st.state_fingerprint() + enc_sk.state_fingerprint()).encode()).hexdigest()
            return (
                np.ascontiguousarray(np.concatenate(nonempty_tr, axis=1), dtype=np.float64),
                np.ascontiguousarray(np.concatenate(nonempty_te, axis=1), dtype=np.float64),
                fp,
            )

        specs.append(("block6_3d_pocket", CallableBlockArm("block6_3d_pocket", _b6)))

    return specs

