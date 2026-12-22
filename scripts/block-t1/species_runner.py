#!/usr/bin/env python3
"""Per-species one-shot Area 4B Block T1 evaluation driver.

Executes the pre-registered Block T1 evaluation for one species strictly using
pre-cut training data for all feature screening, encoder fitting, hyperparameter
selection, Platt scaling, and fixed-temperature conformal calibration, and
scores unseen Block T1 genomes once. Emits ONLY strictly sanitized zero-ID
aggregate JSON summaries (`triage_cli.py sanitize --strict` verified).
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
SELECTIVE_DIR = SCRIPT_DIR.parent / "selective"
for _p in (SCRIPT_DIR, SELECTIVE_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import aggregate_t1 as agg  # noqa: E402
import curate_t1 as cur  # noqa: E402
import data_hygiene_gate as dhg  # noqa: E402
import eval_guardrails as eg  # noqa: E402
import features_t1 as feat  # noqa: E402

REPO_ROOT = SCRIPT_DIR.parent.parent
STEP8_CACHE_SCHEMA = "grm-block-t1-step8-cache-v2"

# Exact repo-relative code and rule-table dependencies consumed by Step 8 workers
# (including transitive imports from `features_t1.py`, `eval_guardrails.py`, `compare.py`, `features.py`).
# Note: `feature_admission_gate.py` and `mic_clinical_prob.py` are not invoked by Step 8.
STEP8_CODE_DEPS: Tuple[str, ...] = (
    "scripts/block-t1/aggregate_t1.py",
    "scripts/block-t1/curate_t1.py",
    "scripts/block-t1/data_hygiene_gate.py",
    "scripts/block-t1/features_t1.py",
    "scripts/block-t1/species_runner.py",
    "scripts/mechanism/amr_rule.py",
    "scripts/mechanism/drug_rules.tsv",
    "scripts/point-mutations/compare.py",
    "scripts/point-mutations/exposure_audit.py",
    "scripts/point-mutations/features.py",
    "scripts/regulatory/reg7c_strict.py",
    "scripts/selective/calibration.py",
    "scripts/selective/eval_guardrails.py",
    "scripts/selective/gp_applicability_uq.py",
    "scripts/selective/prob_combiner.py",
)

# Exact `src/dedup.rs::Disposition` serde enum names (1-to-1 parity).
VALID_DEDUP_DISPOSITIONS: frozenset[str] = frozenset({
    "certified_clean",
    "excluded_C4_ref_metadata",
    "excluded_EXACT_ASSEMBLY",
    "excluded_EXACT_KSET",
    "excluded_D3_mash_near_dup",
    "excluded_D4_within_batch_dup",
    "excluded_UNRESOLVED_OVERLAP",
})

# Exact `src/learn/micplan.rs::Arm::accepts_program_tables()` set.
MIC_ARMS_ACCEPTING_PROGRAM_TABLES: frozenset[str] = frozenset({
    "aft-amr",
    "linear-aft-amr",
    "amr-plus-k31-resid",
    "tobit-amr",
    "tobit-re",
    "plate-clamped-sigma15-clip",
    "censoradmet-auglag",
    "oof-auglag-b1",
    "oof-auglag-ens-b1",
})

# Subset of arms scored and reported by `_run_native_rust_mic_t1`.
SUPPORTED_BLOCK_T1_MIC_ARMS: frozenset[str] = frozenset({
    "released",
    "aft-amr",
    "amr-plus-k31-resid",
    "plate-clamped-sigma15-clip",
    "censoradmet-auglag",
    "oof-auglag-b1",
})


def _reject_duplicate_json_keys(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError("Duplicate JSON key detected")
        out[k] = v
    return out


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"Non-standard JSON constant is forbidden: {token!r}")


def _parse_strict_json_float(token: str) -> float:
    val = float(token)
    if not math.isfinite(val):
        raise ValueError("Non-finite JSON float overflow is forbidden")
    return val


def _json_loads_strict(text: str) -> Any:
    return json.loads(
        text,
        object_pairs_hook=_reject_duplicate_json_keys,
        parse_constant=_reject_json_constant,
        parse_float=_parse_strict_json_float,
    )


def _sha256_canonical_json(obj: Any) -> str:
    payload = json.dumps(
        agg._json_safe(obj),
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()

# AMRFinderPlus `--organism` flag per species slug (exact C3 parity).
AMRFINDER_ORGANISM: Dict[str, str] = {
    "acinetobacter_baumannii": "Acinetobacter_baumannii",
    "campylobacter_coli": "Campylobacter",
    "campylobacter_jejuni": "Campylobacter",
    "clostridioides_difficile": "Clostridioides_difficile",
    "enterobacter_cloacae": "Enterobacter_cloacae",
    "enterococcus_faecium": "Enterococcus_faecium",
    "escherichia_coli": "Escherichia",
    "klebsiella_oxytoca": "Klebsiella_oxytoca",
    "klebsiella_pneumoniae": "Klebsiella_pneumoniae",
    "neisseria_gonorrhoeae": "Neisseria_gonorrhoeae",
    "pseudomonas_aeruginosa": "Pseudomonas_aeruginosa",
    "salmonella_enterica": "Salmonella",
    "shigella_flexneri": "Escherichia",
    "shigella_sonnei": "Escherichia",
    "staphylococcus_aureus": "Staphylococcus_aureus",
    "streptococcus_agalactiae": "Streptococcus_agalactiae",
    "streptococcus_pneumoniae": "Streptococcus_pneumoniae",
    "vibrio_cholerae": "Vibrio_cholerae",
}

BVBRC_API = "https://www.bv-brc.org/api"


def kmer_space_params(k: int) -> Tuple[int, int, Tuple[int, int, int], Tuple[int, int]]:
    """Exact bit-for-bit parity with `src/dna.rs::KmerSpace::new(k)`."""
    bits = 2 * k
    mask = (1 << 64) - 1 if bits == 64 else ((1 << bits) - 1)
    s1 = max(1, (30 * bits) // 64)
    s2 = max(1, (27 * bits) // 64)
    s3 = max(1, (31 * bits) // 64)
    m0 = (0xBF58476D1CE4E5B9 & mask) | 1
    m1 = (0x94D049BB133111EB & mask) | 1
    return bits, mask, (s1, s2, s3), (m0, m1)


def kmer_mix(x: int, k: int) -> int:
    """Exact bit-for-bit parity with `src/dna.rs::KmerSpace::mix`."""
    _, mask, (s1, s2, s3), (m0, m1) = kmer_space_params(k)
    x &= mask
    x ^= x >> s1
    x = (x * m0) & mask
    x ^= x >> s2
    x = (x * m1) & mask
    return (x ^ (x >> s3)) & mask


_CPP_KMER_SCANNER = r"""
#include <zlib.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <thread>
#include <atomic>

struct KmerSpace {
    int k;
    uint32_t bits;
    uint64_t mask;
    uint32_t s1, s2, s3;
    uint64_t m0, m1;
    explicit KmerSpace(int k_) : k(k_), bits(2 * k_) {
        mask = (bits == 64) ? ~uint64_t(0) : ((uint64_t(1) << bits) - 1);
        auto sc = [&](uint32_t s) { uint32_t v = (s * bits) / 64; return v < 1 ? 1u : v; };
        s1 = sc(30); s2 = sc(27); s3 = sc(31);
        m0 = (0xbf58476d1ce4e5b9ULL & mask) | 1ULL;
        m1 = (0x94d049bb133111ebULL & mask) | 1ULL;
    }
    inline uint64_t mix(uint64_t x) const {
        x ^= x >> s1;
        x = (x * m0) & mask;
        x ^= x >> s2;
        x = (x * m1) & mask;
        return (x ^ (x >> s3)) & mask;
    }
};

static uint8_t CODE[256];
static void init_code() {
    std::memset(CODE, 4, sizeof(CODE));
    CODE['A'] = CODE['a'] = 0;
    CODE['C'] = CODE['c'] = 1;
    CODE['G'] = CODE['g'] = 2;
    CODE['T'] = CODE['t'] = 3;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        std::cerr << "usage: kscan <k> <targets_u64.txt> <fastas.txt> <out.bin> <threads>\n";
        return 2;
    }
    init_code();
    int k = std::atoi(argv[1]);
    std::string targets_path = argv[2];
    std::string fastas_path = argv[3];
    std::string out_path = argv[4];
    int n_threads = std::max(1, std::atoi(argv[5]));

    KmerSpace sp(k);
    uint32_t rc_shift = 2 * (k - 1);

    std::unordered_map<uint64_t, uint32_t> target_col;
    uint32_t n_targets = 0;
    {
        std::ifstream tf(targets_path);
        uint64_t v = 0;
        while (tf >> v) {
            if (target_col.find(v) == target_col.end()) {
                target_col.emplace(v, n_targets);
            }
            n_targets++;
        }
    }
    // Map each unique hash to all columns sharing it (in case of duplicates)
    std::unordered_map<uint64_t, std::vector<uint32_t>> col_lists;
    {
        std::ifstream tf(targets_path);
        uint64_t v = 0;
        uint32_t c = 0;
        while (tf >> v) {
            col_lists[v].push_back(c++);
        }
    }

    std::vector<std::string> fastas;
    {
        std::ifstream ff(fastas_path);
        std::string line;
        while (std::getline(ff, line)) {
            if (!line.empty()) fastas.push_back(line);
        }
    }

    size_t n_genomes = fastas.size();
    std::vector<uint8_t> out(n_genomes * n_targets, 0);
    std::atomic<size_t> next_idx(0);

    auto worker = [&]() {
        std::vector<char> buf(1 << 20);
        while (true) {
            size_t gi = next_idx.fetch_add(1);
            if (gi >= n_genomes) break;
            gzFile gz = gzopen(fastas[gi].c_str(), "rb");
            if (!gz) continue;
            uint8_t* row = out.data() + gi * n_targets;
            bool in_hdr = false;
            uint64_t fwd = 0, rev = 0;
            int run = 0;
            int nread = 0;
            while ((nread = gzread(gz, buf.data(), (unsigned)buf.size())) > 0) {
                for (int i = 0; i < nread; ++i) {
                    unsigned char ch = (unsigned char)buf[i];
                    if (ch == '>') { in_hdr = true; run = 0; fwd = 0; rev = 0; continue; }
                    if (ch == '\n' || ch == '\r') { if (in_hdr) in_hdr = false; continue; }
                    if (in_hdr) continue;
                    uint8_t b = CODE[ch];
                    if (b >= 4) { run = 0; fwd = 0; rev = 0; continue; }
                    fwd = ((fwd << 2) | uint64_t(b)) & sp.mask;
                    rev = (rev >> 2) | (uint64_t(3 - b) << rc_shift);
                    if (++run >= k) {
                        uint64_t can = (fwd < rev) ? fwd : rev;
                        uint64_t h = sp.mix(can);
                        auto it = col_lists.find(h);
                        if (it != col_lists.end()) {
                            for (uint32_t col : it->second) row[col] = 1;
                        }
                    }
                }
            }
            gzclose(gz);
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < n_threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();

    std::ofstream of(out_path, std::ios::binary);
    of.write(reinterpret_cast<const char*>(out.data()), (std::streamsize)out.size());
    return of.good() ? 0 : 1;
}
"""


def compile_kmer_scanner(work_dir: Path) -> Path:
    """Compile the bit-exact `KmerSpace::mix` C++ FASTA scanner once per run (source-hash verified)."""
    bin_path = work_dir / "kscan"
    src_sha_path = work_dir / "kscan.source.sha256"
    want_src_sha = hashlib.sha256(_CPP_KMER_SCANNER.encode("utf-8")).hexdigest()
    if (
        bin_path.is_file()
        and src_sha_path.is_file()
        and src_sha_path.read_text(encoding="utf-8").strip() == want_src_sha
    ):
        return bin_path
    src_path = work_dir / "kscan.cpp"
    src_path.write_text(_CPP_KMER_SCANNER, encoding="utf-8")
    subprocess.run(
        ["g++", "-O3", "-std=c++17", "-pthread", str(src_path), "-lz", "-o", str(bin_path)],
        check=True,
    )
    src_sha_path.write_text(want_src_sha + "\n", encoding="utf-8")
    return bin_path


def scan_kmers_in_fastas(
    scanner_bin: Path,
    k: int,
    target_mixed_u64s: Sequence[int],
    fasta_paths: Sequence[Path],
    work_dir: Path,
    *,
    threads: int = 16,
    tag: str = "",
) -> np.ndarray:
    """Scan exact canonical k-mers (`KmerSpace::mix`) across FASTA(.gz) files -> `(n_genomes, n_targets)` uint8."""
    if not target_mixed_u64s or not fasta_paths:
        return np.zeros((len(fasta_paths), len(target_mixed_u64s)), dtype=np.float64)
    suf = f"_{tag}" if tag else ""
    t_file = work_dir / f"scan_k{k}{suf}_targets.txt"
    f_file = work_dir / f"scan_k{k}{suf}_fastas.txt"
    o_file = work_dir / f"scan_k{k}{suf}_out.bin"
    try:
        t_file.write_text("\n".join(str(int(v)) for v in target_mixed_u64s) + "\n", encoding="utf-8")
        f_file.write_text("\n".join(str(p) for p in fasta_paths) + "\n", encoding="utf-8")
        subprocess.run(
            [str(scanner_bin), str(k), str(t_file), str(f_file), str(o_file), str(threads)],
            check=True,
        )
        raw = np.fromfile(o_file, dtype=np.uint8)
        mat = raw.reshape((len(fasta_paths), len(target_mixed_u64s))).astype(np.float64)
        return mat
    finally:
        for p in (t_file, f_file, o_file):
            p.unlink(missing_ok=True)


def fetch_bvbrc_assembly(genome_id: str, out_path: Path, *, max_retries: int = 4) -> Tuple[bool, int]:
    """Fetch one assembly from BV-BRC `genome_sequence` REST API as `.fna.gz` (parity with `src/bvbrc.rs`)."""
    if out_path.exists() and out_path.stat().st_size > 100:
        return True, int(out_path.stat().st_size)
    url = f"{BVBRC_API}/genome_sequence/?eq(genome_id,{urllib.parse.quote(genome_id)})&limit(25000)&http_accept=application/dna+fasta"
    part = out_path.with_suffix(out_path.suffix + ".part")
    for attempt in range(max_retries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/dna+fasta", "User-Agent": "grm-block-t1/1.0"})
            with urllib.request.urlopen(req, timeout=90) as resp:
                data = resp.read()
            if not data or b">" not in data[:4096]:
                time.sleep(1.5 * (attempt + 1))
                continue
            with gzip.open(part, "wb", compresslevel=6) as gz:
                gz.write(data)
            part.replace(out_path)
            return True, len(data)
        except (urllib.error.URLError, TimeoutError, OSError):
            time.sleep(2.0 * (attempt + 1))
    return False, 0


def load_species_matrix_train_cmh(
    matrix_dir: Path,
    train_genome_ids: Sequence[str],
    y_train: np.ndarray,
    strata_train: np.ndarray,
    *,
    top_n: int = 4000,
    min_support: Optional[int] = None,
) -> Tuple[np.ndarray, List[int]]:
    """Read a pre-cut GRM `matrix/` directory, screen top CMH patterns strictly on `train_genome_ids`.

    Returns `(X_tr_selected [n_train x p], rep_mixed_u64_kmers [p])`.
    Reads ONLY pre-cut training genomes; zero unseen genomes exist in `matrix_dir`.
    """
    meta = json.loads((matrix_dir / "matrix.json").read_text(encoding="utf-8"))
    mat_genomes: List[str] = list(meta["genomes"])
    n_patterns = int(meta["n_patterns"])
    words = int(meta.get("words") or ((len(mat_genomes) + 63) // 64))
    col_of = {g: idx for idx, g in enumerate(mat_genomes)}

    keep_cols = [col_of[g] for g in train_genome_ids if g in col_of]
    if len(keep_cols) != len(train_genome_ids):
        missing = len(train_genome_ids) - len(keep_cols)
        raise ValueError(f"Training matrix {matrix_dir} missing {missing} of {len(train_genome_ids)} training genomes")

    n_tr = len(train_genome_ids)
    sup = max(3, n_tr // 200) if min_support is None else int(min_support)

    # Stream patterns.bin in chunks to cap RAM strictly under 1 GB even on large matrices.
    pat_path = matrix_dir / "patterns.bin"
    off_path = matrix_dir / "kmer_offsets.bin"
    km_path = matrix_dir / "kmers.bin"

    word_idx = np.array([c // 64 for c in keep_cols], dtype=np.int64)
    bit_mask = np.array([1 << (c % 64) for c in keep_cols], dtype=np.uint64)

    y_f = np.asarray(y_train, dtype=bool).astype(np.float64)
    uniq_strata = np.unique(strata_train)
    strata_masks = []
    for s_id in uniq_strata:
        m = strata_train == s_id
        n_k = int(m.sum())
        m1 = float(y_f[m].sum())
        m0 = float(n_k) - m1
        if n_k >= 2 and m1 > 0.0 and m0 > 0.0:
            strata_masks.append((m, n_k, m1, m0, y_f[m]))
    # Fallback to unstratified Pearson chi-square if every lineage cluster is monomorphic.
    if not strata_masks and n_tr >= 2:
        m1 = float(y_f.sum())
        m0 = float(n_tr) - m1
        if m1 > 0.0 and m0 > 0.0:
            strata_masks.append((np.ones(n_tr, dtype=bool), n_tr, m1, m0, y_f))

    chunk_rows = 8192
    all_scores = np.zeros(n_patterns, dtype=np.float64)
    with open(pat_path, "rb") as pf:
        for start in range(0, n_patterns, chunk_rows):
            cnt = min(chunk_rows, n_patterns - start)
            raw_w = np.fromfile(pf, dtype="<u8", count=cnt * words).reshape((cnt, words))
            sub = ((raw_w[:, word_idx] & bit_mask[None, :]) != 0).astype(np.float64)
            s_tot = sub.sum(axis=1)
            valid = (s_tot >= float(sup)) & (s_tot <= float(n_tr - sup))
            if not np.any(valid):
                continue
            num = np.zeros(cnt, dtype=np.float64)
            den = np.zeros(cnt, dtype=np.float64)
            for m, n_k, m1, m0, yk in strata_masks:
                Xk = sub[:, m]
                n1 = Xk.sum(axis=1)
                n0 = float(n_k) - n1
                a = Xk @ yk
                num += a - (n1 * m1) / float(n_k)
                den += (n1 * n0 * m1 * m0) / (float(n_k) * float(n_k) * float(n_k - 1))
            pos = valid & (den > 1e-12)
            all_scores[start : start + cnt][pos] = (num[pos] * num[pos]) / den[pos]

    # Pick top `top_n` patterns deterministically.
    pos_idx = np.flatnonzero(all_scores > 0.0)
    if pos_idx.size == 0:
        return np.zeros((n_tr, 0), dtype=np.float64), []
    order = sorted(pos_idx.tolist(), key=lambda r: (-round(float(all_scores[r]), 10), r))
    chosen = order[:top_n]

    # Extract exact training binary columns and first representative mixed u64 k-mer for each chosen pattern.
    X_sel = np.zeros((n_tr, len(chosen)), dtype=np.float64)
    rep_kmers: List[int] = []
    offsets = np.memmap(off_path, dtype="<u8", mode="r")
    kmers = np.memmap(km_path, dtype="<u8", mode="r")
    row_bytes = words * 8
    with open(pat_path, "rb") as pf:
        for j, pat_id in enumerate(chosen):
            pf.seek(pat_id * row_bytes)
            w = np.frombuffer(pf.read(row_bytes), dtype="<u8")
            X_sel[:, j] = ((w[word_idx] & bit_mask) != 0).astype(np.float64)
            rep_kmers.append(int(kmers[int(offsets[pat_id])]))

    return np.ascontiguousarray(X_sel, dtype=np.float64), rep_kmers


def evaluate_clinical_calibration_suite(
    y_true: np.ndarray,
    probs_raw: np.ndarray,
    probs_platt: np.ndarray,
    conformal_obj: Any,
    pi_train: float,
    dataset: str,
    vivli_priors_by_program: Dict[str, Dict[str, float]],
) -> Dict[str, Any]:
    """Evaluate Area 4B-v2 Platt + Bayes prior-odds + zero-oracle `nonempty_mondrian` conformal, plus prior-grid diagnostics."""
    yb = np.asarray(y_true, dtype=bool).ravel()
    pi_t1 = float(np.clip(np.mean(yb), 1e-4, 1.0 - 1e-4))
    t_3to1 = feat.sel_cal.asymmetric_cost_threshold(agg.PRIMARY_COST_RATIO)
    t_5to1 = feat.sel_cal.asymmetric_cost_threshold(agg.HIGH_ACUITY_COST_RATIO)

    # 1. Native Block T1 evaluation
    raw_050 = agg.binary_metrics(yb, probs_raw, threshold=0.50)
    platt_050 = agg.binary_metrics(yb, probs_platt, threshold=0.50)
    probs_native_bayes = feat.sel_cal.bayes_prior_odds_shift(probs_platt, pi_train, pi_t1)
    bayes_native_3to1 = agg.binary_metrics(yb, probs_native_bayes, threshold=t_3to1)
    bayes_native_5to1 = agg.binary_metrics(yb, probs_native_bayes, threshold=t_5to1)

    # Area 4B-v2 blind clinical conformal abstention (`nonempty_mondrian`, zero oracle `pi_t1 = mean(y_test)`).
    # Guarantees `empty_rate == 0.0` identically via `{}` -> `{R, S}` conservative abstention.
    conformal_native = feat.sel_cal.calibrate_clinical_conformal_v2(
        probs_raw,
        yb,
        predictor=conformal_obj,
        alphas=agg.CONFORMAL_ALPHAS,
        include_asymmetric_clinical=True,
    )

    # 2. Canonical clinical prevalence grid {1%, 5%, 10%, 25%, 50%} (explicit diagnostic sweep)
    canonical_grid: Dict[str, Any] = {}
    for pi_t in agg.CANONICAL_PREVALENCE_GRID:
        p_shift = feat.sel_cal.bayes_prior_odds_shift(probs_platt, pi_train, pi_t)
        m_raw = agg.target_prevalence_ece_and_metrics(yb, probs_raw, probs_raw, pi_t1, pi_t, threshold=0.50)
        m_cal_3 = agg.target_prevalence_ece_and_metrics(yb, probs_platt, p_shift, pi_t1, pi_t, threshold=t_3to1)
        m_cal_5 = agg.target_prevalence_ece_and_metrics(yb, probs_platt, p_shift, pi_t1, pi_t, threshold=t_5to1)
        l_r, l_s = conformal_obj.predict_sets(
            probs_raw,
            mode="lswc",
            alpha=agg.PRIMARY_ALPHA,
            pi_target=pi_t,
            allow_oracle_diagnostic=True,
        )
        canonical_grid[f"pi_{int(round(pi_t * 100)):02d}pct"] = {
            "pi_target": pi_t,
            "raw_t050": m_raw,
            "platt_bayes_3to1": m_cal_3,
            "platt_bayes_5to1": m_cal_5,
            "lswc_a10": _summarize_conformal_sets_weighted(yb, l_r, l_s, pi_t),
        }

    # 3. Unpooled per-program Vivli reference priors (strictly separate per program, NEVER pooled!)
    vivli_by_program: Dict[str, Any] = {}
    for prog, ds_map in sorted(vivli_priors_by_program.items()):
        if dataset not in ds_map:
            continue
        pi_prog = ds_map[dataset]
        p_shift = feat.sel_cal.bayes_prior_odds_shift(probs_platt, pi_train, pi_prog)
        m_raw = agg.target_prevalence_ece_and_metrics(yb, probs_raw, probs_raw, pi_t1, pi_prog, threshold=0.50)
        m_cal_3 = agg.target_prevalence_ece_and_metrics(yb, probs_platt, p_shift, pi_t1, pi_prog, threshold=t_3to1)
        m_cal_5 = agg.target_prevalence_ece_and_metrics(yb, probs_platt, p_shift, pi_t1, pi_prog, threshold=t_5to1)
        l_r, l_s = conformal_obj.predict_sets(
            probs_raw,
            mode="lswc",
            alpha=agg.PRIMARY_ALPHA,
            pi_target=pi_prog,
            allow_oracle_diagnostic=True,
        )
        vivli_by_program[prog] = {
            "pi_program_clsi": pi_prog,
            "raw_t050": m_raw,
            "platt_bayes_3to1": m_cal_3,
            "platt_bayes_5to1": m_cal_5,
            "lswc_a10": _summarize_conformal_sets_weighted(yb, l_r, l_s, pi_prog),
        }

    return {
        "pi_train": pi_train,
        "pi_t1": pi_t1,
        "primary_p4_ece_source": "platt_050",
        "primary_p4_oracle_prevalence_used": False,
        "raw_050": raw_050,
        "platt_050": platt_050,
        "conformal_native": conformal_native,
        "nonconfirmatory_prevalence_shift_diagnostics": {
            "confirmatory_holm_endpoint": False,
            "oracle_prevalence_used": True,
            "pi_t1_oracle": pi_t1,
            "platt_bayes_native_3to1": bayes_native_3to1,
            "platt_bayes_native_5to1": bayes_native_5to1,
        },
        "canonical_grid": canonical_grid,
        "vivli_unpooled_by_program": vivli_by_program,
    }


evaluate_selective_triage_suite = eg.evaluate_selective_triage_suite


def _summarize_conformal_sets(yb: np.ndarray, in_r: np.ndarray, in_s: np.ndarray) -> Dict[str, float]:
    inc_r = np.asarray(in_r, dtype=bool)
    inc_s = np.asarray(in_s, dtype=bool)
    covered = np.where(yb, inc_r, inc_s)
    cov_r = float(np.mean(covered[yb])) if np.any(yb) else float("nan")
    cov_s = float(np.mean(covered[~yb])) if np.any(~yb) else float("nan")
    size = inc_r.astype(int) + inc_s.astype(int)
    return {
        "marginal_cov": float(np.mean(covered)) if yb.size > 0 else float("nan"),
        "cov_r": cov_r,
        "cov_s": cov_s,
        "mondrian_abs_gap": abs(cov_r - cov_s) if (math.isfinite(cov_r) and math.isfinite(cov_s)) else float("nan"),
        "singleton_rate": float(np.mean(size == 1)),
        "abstention_rate": float(np.mean(size == 2)),
        "empty_rate": float(np.mean(size == 0)),
    }


def _summarize_conformal_sets_weighted(yb: np.ndarray, in_r: np.ndarray, in_s: np.ndarray, pi_target: float) -> Dict[str, float]:
    inc_r = np.asarray(in_r, dtype=bool)
    inc_s = np.asarray(in_s, dtype=bool)
    covered = np.where(yb, inc_r, inc_s)
    size = inc_r.astype(int) + inc_s.astype(int)
    n_r = int(np.sum(yb))
    n_s = int(np.sum(~yb))
    if n_r == 0 or n_s == 0:
        return {"weighted_cov": float("nan"), "cov_r": float("nan"), "cov_s": float("nan"), "singleton_rate": float("nan"), "abstention_rate": float("nan")}
    w = np.where(yb, pi_target / float(n_r), (1.0 - pi_target) / float(n_s))
    return {
        "weighted_cov": float(np.sum(w * covered)),
        "cov_r": float(np.mean(covered[yb])),
        "cov_s": float(np.mean(covered[~yb])),
        "singleton_rate": float(np.sum(w * (size == 1))),
        "abstention_rate": float(np.sum(w * (size == 2))),
        "empty_rate": float(np.sum(w * (size == 0))),
    }


def _eval_one_dataset_worker(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Fit & score Area 4B multi-block logistic + ablations + Wave 8D calibration for one dataset."""
    ds_id = str(payload["ds_id"])
    species = str(payload["species"])
    drug_slug = ds_id.split("__", 1)[1]
    tr_samples: List[Tuple[str, bool]] = payload["tr_samples"]
    t1_rows: List[Tuple[str, bool, bool, bool, bool]] = payload["t1_pairs_all"]
    train_lineage_of: Dict[str, int] = payload["train_lineage_of"]
    k15_matrix_dir = Path(payload["k15_matrix_dir"])
    train_matrix_dir = Path(payload["train_matrix_dir"])
    t1_fasta_dir = Path(payload["t1_fasta_dir"])
    scanner_bin = Path(payload["scanner_bin"])
    work_dir = Path(payload["work_dir"])
    amr_slice: Dict[str, List[Dict[str, str]]] = payload["amr_slice"]
    rev14_ds: Dict[str, Dict[str, float]] = payload["rev14_ds"]
    vivli_priors: Dict[str, Dict[str, Dict[str, float]]] = payload["vivli_priors"]
    scan_threads = int(payload.get("scan_threads", 1))
    include_legacy_blocks34 = bool(payload.get("include_legacy_blocks34", False))
    block2_guard_1se = bool(payload.get("block2_guard_1se", True))
    enable_selective_triage = bool(payload.get("enable_selective_triage", True))

    tr_gids = [g for g, _ in tr_samples]
    y_tr = np.array([lbl for _, lbl in tr_samples], dtype=bool)
    n_tr_r = int(y_tr.sum())
    if n_tr_r == 0 or n_tr_r == len(y_tr):
        raise RuntimeError(
            f"Fail-closed: pre-cut training labels for {ds_id} are single-class ({n_tr_r}/{len(y_tr)})"
        )
    tr_groups = np.array([train_lineage_of.get(g, i + 100000) for i, g in enumerate(tr_gids)], dtype=np.int64)

    te_gids = [r[0] for r in t1_rows]
    y_te = np.array([r[1] for r in t1_rows], dtype=bool)
    clean_mask = np.array([r[2] for r in t1_rows], dtype=bool)
    no_i_mask = np.array([r[3] for r in t1_rows], dtype=bool)
    first_look_mask = np.array([r[4] for r in t1_rows], dtype=bool)
    second_look_mask = ~first_look_mask

    # Screen top k=15 and k=31 CMH k-mers STRICTLY on pre-cut training genomes, then scan ONLY those on T1 FASTAs.
    X_k15_tr, km_k15 = load_species_matrix_train_cmh(k15_matrix_dir, tr_gids, y_tr, tr_groups, top_n=4000)
    X_k31_tr, km_k31 = load_species_matrix_train_cmh(train_matrix_dir, tr_gids, y_tr, tr_groups, top_n=4000)
    if X_k31_tr.shape[1] == 0:
        raise RuntimeError(
            f"Fail-closed: pre-cut k=31 CMH screening returned 0 features for {ds_id} "
            f"(n_tr={len(tr_gids)}, n_tr_r={n_tr_r})"
        )
    te_fastas = [t1_fasta_dir / f"{g}.fna.gz" for g in te_gids]
    X_k15_te = scan_kmers_in_fastas(scanner_bin, 15, km_k15, te_fastas, work_dir, threads=scan_threads, tag=ds_id)
    X_k31_te = scan_kmers_in_fastas(scanner_bin, 31, km_k31, te_fastas, work_dir, threads=scan_threads, tag=ds_id)

    X_k15_all = np.vstack([X_k15_tr, X_k15_te]) if X_k15_tr.shape[1] > 0 else None
    X_k31_all = np.vstack([X_k31_tr, X_k31_te]) if X_k31_tr.shape[1] > 0 else None

    all_gids = tr_gids + te_gids
    all_amr = [amr_slice.get(g, []) for g in all_gids]
    y_all = np.concatenate([y_tr, y_te])
    tr_idx = np.arange(len(tr_gids), dtype=np.int64)
    te_idx = np.arange(len(tr_gids), len(all_gids), dtype=np.int64)
    strata_all = np.concatenate([tr_groups, np.full(len(te_gids), -1, dtype=np.int64)])

    block_specs = feat.build_area4b_block_specs(
        all_amr,
        species,
        drug_slug,
        X_k15_all=X_k15_all,
        X_k31_all=X_k31_all,
        strata_all=strata_all,
        kmer_budget=4000,
        include_block0=True,
        include_legacy_blocks34=include_legacy_blocks34,
    )
    fit_full = feat.fit_and_score_area4b_binary(
        block_specs,
        y_all,
        tr_idx,
        te_idx,
        tr_groups,
        inner_k=5,
        block2_guard_1se=block2_guard_1se,
    )

    # Ablation arms: explicit `block0_kg_plus_b1`, standalone Block 1, and unguarded Block 1+2.
    b0_b1_specs = [s for s in block_specs if s[0] in ("block0_known_gene_v2", "block1_amr_v2")]
    if fit_full.block_names == tuple(n for n, _ in b0_b1_specs):
        fit_b0_b1 = fit_full
    else:
        fit_b0_b1 = feat.fit_and_score_area4b_binary(
            b0_b1_specs, y_all, tr_idx, te_idx, tr_groups, inner_k=5, block2_guard_1se=False
        )
    b1_only_specs = feat.build_area4b_block_specs(
        all_amr,
        species,
        drug_slug,
        include_block0=False,
        include_legacy_blocks34=False,
    )
    fit_b1 = feat.fit_and_score_area4b_binary(
        b1_only_specs, y_all, tr_idx, te_idx, tr_groups, inner_k=5, block2_guard_1se=False
    )
    b12_specs = feat.build_area4b_block_specs(
        all_amr,
        species,
        drug_slug,
        X_k15_all=X_k15_all,
        X_k31_all=X_k31_all,
        strata_all=strata_all,
        kmer_budget=4000,
        include_block0=False,
        include_legacy_blocks34=False,
    )
    fit_b12 = (
        feat.fit_and_score_area4b_binary(
            b12_specs, y_all, tr_idx, te_idx, tr_groups, inner_k=5, block2_guard_1se=False
        )
        if len(b12_specs) >= 2
        else fit_b1
    )

    # Known-gene v1 vs Wave 8E catalog-v2 standalone calls on Block T1
    kg_v1 = np.array([feat.evaluate_catalog_rule(amr_slice.get(g, []), species, drug_slug, catalog_v2=False) for g in te_gids], dtype=np.float64)
    kg_v2 = np.array([feat.evaluate_catalog_rule(amr_slice.get(g, []), species, drug_slug, catalog_v2=True) for g in te_gids], dtype=np.float64)

    # Assemble rev14 predictions in te_gids order
    rev14_scores: Dict[str, Optional[np.ndarray]] = {}
    for lrn in ("scm", "cart", "rf", "gbt", "lasso"):
        lmap = rev14_ds.get(lrn, {})
        if lmap and all(g in lmap for g in te_gids):
            rev14_scores[lrn] = np.array([lmap[g] for g in te_gids], dtype=np.float64)
        else:
            rev14_scores[lrn] = None

    def _eval_subset(mask: np.ndarray) -> Dict[str, Any]:
        if int(mask.sum()) == 0:
            return {"n": 0, "n_r": 0, "n_s": 0}
        ym = y_te[mask]
        out_s: Dict[str, Any] = {
            "n": int(mask.sum()),
            "n_r": int(ym.sum()),
            "n_s": int((~ym).sum()),
            "area4b_full_050": agg.binary_metrics(ym, fit_full.test_probs_raw[mask], threshold=0.50),
            "area4b_platt_050": agg.binary_metrics(ym, fit_full.test_probs_platt[mask], threshold=0.50),
            "area4b_block0_kg_plus_b1_050": agg.binary_metrics(ym, fit_b0_b1.test_probs_raw[mask], threshold=0.50),
            "area4b_block1_050": agg.binary_metrics(ym, fit_b1.test_probs_raw[mask], threshold=0.50),
            "area4b_block12_050": agg.binary_metrics(ym, fit_b12.test_probs_raw[mask], threshold=0.50),
            "known_gene_v1": agg.binary_metrics(ym, kg_v1[mask], threshold=0.50),
            "known_gene_v2": agg.binary_metrics(ym, kg_v2[mask], threshold=0.50),
            "catalog_v2_reclassified_n": int(np.sum(kg_v1[mask] != kg_v2[mask])),
            "catalog_v2_net_tp_gain": int(np.sum((kg_v2[mask] > 0.5) & ym)) - int(np.sum((kg_v1[mask] > 0.5) & ym)),
            "catalog_v2_net_fp_change": int(np.sum((kg_v2[mask] > 0.5) & (~ym))) - int(np.sum((kg_v1[mask] > 0.5) & (~ym))),
        }
        for lrn, vec in rev14_scores.items():
            if vec is not None:
                out_s[f"rev14_{lrn}"] = agg.binary_metrics(ym, vec[mask], threshold=0.50)
        return out_s

    n_clean_tot = int(clean_mask.sum())
    n_clean_r = int(y_te[clean_mask].sum()) if n_clean_tot > 0 else 0
    n_clean_s = n_clean_tot - n_clean_r
    cal_clean = (
        evaluate_clinical_calibration_suite(
            y_te[clean_mask],
            fit_full.test_probs_raw[clean_mask],
            fit_full.test_probs_platt[clean_mask],
            fit_full.conformal,
            fit_full.pi_train,
            ds_id,
            vivli_priors,
        )
        if (n_clean_r > 0 and n_clean_s > 0)
        else {}
    )

    selective_triage_clean: Optional[Dict[str, Any]] = None
    if enable_selective_triage and int(clean_mask.sum()) > 0:
        oof_views = np.column_stack([
            fit_full.oof_probs_platt,
            fit_b0_b1.oof_probs_platt,
            fit_b1.oof_probs_platt,
            fit_b12.oof_probs_platt,
        ])
        te_views = np.column_stack([
            fit_full.test_probs_platt[clean_mask],
            fit_b0_b1.test_probs_platt[clean_mask],
            fit_b1.test_probs_platt[clean_mask],
            fit_b12.test_probs_platt[clean_mask],
        ])
        uq_tr_parts: List[np.ndarray] = []
        uq_te_parts: List[np.ndarray] = []
        clean_te_idx = te_idx[clean_mask]
        for _, spec in b0_b1_specs:
            xb_tr, xb_te, _ = spec.fit_transform_pair(tr_idx, clean_te_idx, y_tr)
            if xb_tr.shape[1] > 0:
                uq_tr_parts.append(np.asarray(xb_tr, dtype=np.float64))
                uq_te_parts.append(np.asarray(xb_te, dtype=np.float64))
        X_uq_tr = np.concatenate(uq_tr_parts, axis=1) if uq_tr_parts else None
        X_uq_te = np.concatenate(uq_te_parts, axis=1) if uq_te_parts else None
        selective_triage_clean = evaluate_selective_triage_suite(
            oof_views,
            y_tr,
            te_views,
            y_te[clean_mask],
            view_families=("area4b_full", "block0_b1", "block1_amr", "block12_kmer"),
            dataset=ds_id,
            species=species,
            X_uq_train=X_uq_tr,
            X_uq_test=X_uq_te,
        )

    out_ds: Dict[str, Any] = {
        "dataset": ds_id,
        "species": species,
        "drug": drug_slug,
        "single_study_caveat": ds_id in cur.SINGLE_STUDY_CAVEAT_DATASETS,
        "n_train": len(tr_gids),
        "n_train_r": int(y_tr.sum()),
        "n_t1_fetched": len(te_gids),
        "n_t1_dedup_clean": int(clean_mask.sum()),
        "n_t1_with_i_record_clean": int(np.sum(clean_mask & (~no_i_mask))),
        "n_t1_first_look_clean": int(np.sum(clean_mask & first_look_mask)),
        "n_t1_second_look_20261112_clean": int(np.sum(clean_mask & second_look_mask)),
        "excluded_reason": (
            "zero_dedup_clean"
            if int(clean_mask.sum()) == 0
            else (
                "single_class_cohort"
                if (int(y_te[clean_mask].sum()) == 0 or int((~y_te[clean_mask]).sum()) == 0)
                else None
            )
        ),
        "block_names": list(fit_full.block_names),
        "candidate_block_names": list(fit_full.candidate_block_names),
        "block_widths": list(fit_full.block_widths),
        "picked_lambdas": [
            int(round(x)) if abs(x - round(x)) < 1e-12 else round(float(x), 6)
            for x in fit_full.picked_lambdas
        ],
        "block2_1se_guard": fit_full.guard_info,
        "state_fingerprints": fit_full.state_fingerprints,
        "dedup_clean": _eval_subset(clean_mask),
        "full_unfiltered": _eval_subset(np.ones(len(te_gids), dtype=bool)),
        "dedup_clean_without_i": _eval_subset(clean_mask & no_i_mask),
        "dedup_clean_first_look": _eval_subset(clean_mask & first_look_mask),
        "dedup_clean_second_look_20261112": _eval_subset(clean_mask & second_look_mask),
        "clinical_calibration": cal_clean,
    }
    if selective_triage_clean is not None:
        out_ds["selective_triage"] = selective_triage_clean
    return out_ds


def _build_zero_dedup_clean_dataset_entry(
    *,
    ds_id: str,
    species: str,
    tr_samples: Sequence[Tuple[str, bool]],
    t1_pairs_all: Sequence[Any],
) -> Dict[str, Any]:
    """Build an explicit zero-count exclusion record so zero-clean datasets never vanish from manifests."""
    drug_slug = ds_id.split("__", 1)[1] if "__" in ds_id else ds_id
    empty_slice = {"n": 0, "n_r": 0, "n_s": 0}
    return {
        "dataset": ds_id,
        "species": species,
        "drug": drug_slug,
        "single_study_caveat": ds_id in cur.SINGLE_STUDY_CAVEAT_DATASETS,
        "n_train": len(tr_samples),
        "n_train_r": int(sum(1 for _, is_r in tr_samples if is_r)),
        "n_t1_fetched": len(t1_pairs_all),
        "n_t1_dedup_clean": 0,
        "n_t1_with_i_record_clean": 0,
        "n_t1_first_look_clean": 0,
        "n_t1_second_look_20261112_clean": 0,
        "excluded_reason": "zero_dedup_clean",
        "dedup_clean": dict(empty_slice),
        "full_unfiltered": dict(empty_slice),
        "dedup_clean_without_i": dict(empty_slice),
        "dedup_clean_first_look": dict(empty_slice),
        "dedup_clean_second_look_20261112": dict(empty_slice),
        "clinical_calibration": {},
    }


def _compute_step8_code_sha256(repo_root: Path = REPO_ROOT) -> Dict[str, str]:
    """Hash every pinned Step-8 code and rule-table dependency fail-closed."""
    out: Dict[str, str] = {}
    for rel in STEP8_CODE_DEPS:
        path = repo_root / rel
        if not path.is_file():
            raise FileNotFoundError(f"Missing required Step-8 code dependency: {rel}")
        out[rel] = cur.sha256_file(path)
    return out


def _resolve_repo_git_provenance(
    repo_root: Path = REPO_ROOT,
    *,
    explicit_commit_sha: Optional[str] = None,
) -> Dict[str, Any]:
    """Inspect git HEAD and dirty status; cross-check `explicit_commit_sha` if provided."""
    pinned_sha: Optional[str] = None
    if explicit_commit_sha is not None:
        pinned_sha = agg.validate_commit_sha(explicit_commit_sha)

    git_available = False
    head_sha: Optional[str] = None
    git_dirty = True
    try:
        p_head = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=False,
        )
        p_stat = subprocess.run(
            ["git", "-C", str(repo_root), "status", "--porcelain"],
            capture_output=True,
            text=True,
            check=False,
        )
        if p_head.returncode == 0 and p_stat.returncode == 0:
            raw_head = p_head.stdout.strip()
            if agg.is_valid_commit_sha(raw_head):
                git_available = True
                head_sha = raw_head
                git_dirty = bool(p_stat.stdout.strip())
    except OSError:
        git_available = False

    if pinned_sha is not None and git_available and head_sha != pinned_sha:
        raise ValueError(
            f"Explicit --frozen-commit-sha ({pinned_sha}) does not match git HEAD ({head_sha})"
        )

    return {
        "git_available": git_available,
        "git_commit_sha": pinned_sha or head_sha,
        "git_head_sha": head_sha,
        "git_dirty": git_dirty,
    }


def _hash_matrix_dir(matrix_dir: Path) -> Dict[str, str]:
    """Hash all consumed metadata and binary files in a GRM matrix directory fail-closed."""
    required_files = ("matrix.json", "patterns.bin", "kmer_offsets.bin", "kmers.bin")
    out: Dict[str, str] = {}
    for fname in required_files:
        fp = matrix_dir / fname
        if not fp.is_file():
            raise FileNotFoundError(f"Missing required matrix file for provenance: {fp}")
        out[fname] = cur.sha256_file(fp)
    return out


def build_step8_cache_provenance(
    *,
    species: str,
    is_sealed_run: bool,
    step8_flags: Dict[str, bool],
    curate_hashes: Dict[str, str],
    input_file_paths: Dict[str, Optional[Path]],
    train_matrix_dir: Path,
    k15_matrix_dir: Path,
    scanner_bin: Path,
    dedup_summary: Dict[str, Any],
    dedup_clean_gids: Set[str],
    ds_payloads: Sequence[Dict[str, Any]],
    git_provenance: Dict[str, Any],
    code_sha256: Optional[Dict[str, str]] = None,
) -> Dict[str, Any]:
    """Build a zero-ID immutable SHA-256 provenance manifest binding all Step-8 inputs, binaries, and code."""
    code_hashes = code_sha256 if code_sha256 is not None else _compute_step8_code_sha256()
    file_hashes: Dict[str, Optional[str]] = {}
    for key, maybe_path in sorted(input_file_paths.items()):
        if maybe_path is None:
            file_hashes[key] = None
        else:
            p = Path(maybe_path)
            if not p.is_file():
                raise FileNotFoundError(f"Missing Step-8 provenance input {key!r}: {p}")
            file_hashes[key] = cur.sha256_file(p)

    if not scanner_bin.is_file():
        raise FileNotFoundError(f"Missing compiled k-mer scanner binary for provenance: {scanner_bin}")

    # Hash per-dataset inputs including T1 FASTA contents without storing any raw genome IDs.
    fasta_sha_cache: Dict[str, str] = {}
    datasets_input_sha256: Dict[str, str] = {}
    for pl in sorted(ds_payloads, key=lambda x: str(x["ds_id"])):
        ds_id = str(pl["ds_id"])
        t1_fdir = Path(pl["t1_fasta_dir"])
        te_fasta_digests: List[Tuple[str, Optional[str]]] = []
        for row in pl["t1_pairs_all"]:
            gid = str(row[0])
            fpath = t1_fdir / f"{gid}.fna.gz"
            fkey = str(fpath)
            if fkey not in fasta_sha_cache:
                fasta_sha_cache[fkey] = cur.sha256_file(fpath) if fpath.is_file() else ""
            te_fasta_digests.append((gid, fasta_sha_cache[fkey] or None))
        datasets_input_sha256[ds_id] = _sha256_canonical_json({
            "ds_id": ds_id,
            "tr_samples": pl["tr_samples"],
            "t1_pairs_all": pl["t1_pairs_all"],
            "train_lineage_of": pl["train_lineage_of"],
            "amr_slice": pl["amr_slice"],
            "rev14_ds": pl["rev14_ds"],
            "vivli_priors": pl["vivli_priors"],
            "te_fastas": te_fasta_digests,
        })

    prov_body: Dict[str, Any] = {
        "schema": STEP8_CACHE_SCHEMA,
        "species": str(species),
        "is_sealed_run": bool(is_sealed_run),
        "flags": {
            "enable_selective_triage": bool(step8_flags["enable_selective_triage"]),
            "include_legacy_blocks34": bool(step8_flags["include_legacy_blocks34"]),
            "block2_guard_1se": bool(step8_flags["block2_guard_1se"]),
        },
        "git_available": bool(git_provenance.get("git_available", False)),
        "git_commit_sha": git_provenance.get("git_commit_sha"),
        "git_dirty": bool(git_provenance.get("git_dirty", True)),
        "code_sha256": dict(sorted(code_hashes.items())),
        "curate_hashes": dict(sorted(curate_hashes.items())),
        "input_files_sha256": file_hashes,
        "train_matrix_sha256": _hash_matrix_dir(train_matrix_dir),
        "k15_matrix_sha256": _hash_matrix_dir(k15_matrix_dir),
        "scanner_bin_sha256": cur.sha256_file(scanner_bin),
        "scanner_source_sha256": hashlib.sha256(_CPP_KMER_SCANNER.encode("utf-8")).hexdigest(),
        "dedup_summary_sha256": _sha256_canonical_json(dedup_summary),
        "dedup_clean_gids_sha256": _sha256_canonical_json(sorted(dedup_clean_gids)),
        "datasets_input_sha256": datasets_input_sha256,
    }
    manifest_sha = _sha256_canonical_json(prov_body)
    return {**prov_body, "manifest_sha256": manifest_sha}


def _provenance_digest_matches(prov: Any) -> bool:
    if not isinstance(prov, dict):
        return False
    claimed = prov.get("manifest_sha256")
    if not isinstance(claimed, str) or len(claimed) != 64:
        return False
    body = {k: v for k, v in prov.items() if k != "manifest_sha256"}
    return _sha256_canonical_json(body) == claimed


def _step8_cache_is_valid(
    cached: Any,
    want_ids: Set[str],
    *,
    enable_selective_triage: bool,
    include_legacy_blocks34: bool,
    block2_guard_1se: bool,
    expected_provenance: Optional[Dict[str, Any]] = None,
    is_sealed_run: bool = True,
    allow_cache_reuse: bool = False,
) -> bool:
    """Validate provenance-bound Step-8 cache envelope fail-closed.

    Cache reuse is unconditionally forbidden during sealed runs (`is_sealed_run=True`)
    and disabled by default (`allow_cache_reuse=False`) during non-sealed runs.
    Even when explicitly opted in for a non-sealed run, requires v2 envelope, exact
    SHA-256 provenance match, clean verified 40-hex git commit provenance, dataset
    payload integrity (`datasets_sha256`), and exact 1-to-1 dataset coverage.
    """
    if is_sealed_run or not allow_cache_reuse:
        return False
    if not _provenance_digest_matches(expected_provenance):
        return False
    assert isinstance(expected_provenance, dict)

    # Reject unknown git state or unverified commit provenance on any cache reuse;
    # additionally forbid dirty working trees.
    if expected_provenance.get("git_available") is not True:
        return False
    if expected_provenance.get("git_dirty") is not False:
        return False
    if not agg.is_valid_commit_sha(expected_provenance.get("git_commit_sha")):
        return False
    if bool(expected_provenance.get("is_sealed_run")) != bool(is_sealed_run):
        return False

    if not isinstance(cached, dict):
        return False
    if cached.get("schema") != STEP8_CACHE_SCHEMA:
        return False
    cached_prov = cached.get("provenance")
    if not _provenance_digest_matches(cached_prov):
        return False
    expected_sha = expected_provenance["manifest_sha256"]
    if cached_prov != expected_provenance or cached.get("provenance_sha256") != expected_sha:
        return False

    datasets = cached.get("datasets")
    if not isinstance(datasets, list) or not datasets:
        return False
    if not all(isinstance(r, dict) for r in datasets):
        return False
    if len(datasets) != len(want_ids):
        return False
    cached_ids = {r.get("dataset") for r in datasets}
    if cached_ids != want_ids:
        return False

    expected_ds_sha = cached.get("datasets_sha256")
    if not isinstance(expected_ds_sha, str) or _sha256_canonical_json(datasets) != expected_ds_sha:
        return False

    want_flags = {
        "enable_selective_triage": bool(enable_selective_triage),
        "include_legacy_blocks34": bool(include_legacy_blocks34),
        "block2_guard_1se": bool(block2_guard_1se),
    }
    if cached.get("flags") != want_flags:
        return False
    for r in datasets:
        has_triage = r.get("selective_triage") is not None
        if bool(enable_selective_triage) != has_triage:
            return False
        if r.get("step8_cache_flags") != want_flags:
            return False
        if r.get("step8_provenance_sha256") != expected_sha:
            return False
    return True


def _normalize_precut_censor_code(raw: Any) -> str:
    """Normalize known Rust/Python MIC censor spellings while preserving unknown tokens for hygiene rejection."""
    s = str(raw).strip()
    low = s.lower()
    if low == "exact":
        return "Exact"
    if low in ("atmost", "at_most", "left"):
        return "AtMost"
    if low in ("above", "right"):
        return "Above"
    return s


def _run_pre_unseal_data_hygiene_gate(
    raw_binary_obs: Sequence[Tuple[str, str, Any]],
    raw_mic_obs: Sequence[Tuple[str, str, Any, Any, Optional[Any]]],
    *,
    forbidden_ids: Sequence[str] = (),
    strict_edge_spike: bool = False,
) -> Dict[str, Any]:
    """Execute S03 `data_hygiene_gate.run_data_hygiene_gate()` strictly pre-unseal on pre-cut training data.

    Raises `RuntimeError` fail-closed before any sealed Block T1 file is read if any blocking assertion
    fails or if required binary training observations are empty. Emits zero sample/project/accession IDs.
    """
    if not raw_binary_obs:
        raise RuntimeError(
            "Pre-unseal data hygiene gate failed: 0 pre-cut training binary observations loaded"
        )

    bin_cohorts = [str(ds_id) for ds_id, _, _ in raw_binary_obs]
    bin_keys = [(str(ds_id), str(gid)) for ds_id, gid, _ in raw_binary_obs]
    bin_labels_raw = [lbl for _, _, lbl in raw_binary_obs]
    try:
        bin_report = dhg.run_data_hygiene_gate(
            y_binary=bin_labels_raw,
            cohort_labels=bin_cohorts,
            observation_keys=bin_keys,
            require_non_empty=True,
        )
    except ValueError:
        raise RuntimeError(
            "Pre-unseal binary data hygiene validation error (malformed label or array shape)"
        ) from None

    dhg.assert_zero_id_hygiene(bin_report, forbidden_ids=forbidden_ids)

    mic_report: Optional[dhg.HygieneReport] = None
    if raw_mic_obs:
        mic_cohorts = [str(ds_id) for ds_id, _, _, _, _ in raw_mic_obs]
        mic_keys = [(str(ds_id), str(gid)) for ds_id, gid, _, _, _ in raw_mic_obs]
        mic_censors = [_normalize_precut_censor_code(c) for _, _, _, c, _ in raw_mic_obs]
        mic_y_quant: List[float] = []
        mic_concs: List[float] = []
        for idx, (_, _, raw_log2, _, _) in enumerate(raw_mic_obs):
            if isinstance(raw_log2, bool):
                raise RuntimeError(
                    f"Pre-unseal MIC data hygiene failed: boolean log2 MIC at row index {idx}"
                )
            try:
                lv = float(raw_log2)
            except (TypeError, ValueError):
                raise RuntimeError(
                    f"Pre-unseal MIC data hygiene failed: non-numeric log2 MIC at row index {idx}"
                ) from None
            mic_y_quant.append(lv)
            mic_concs.append(math.pow(2.0, lv) if (math.isfinite(lv) and -50.0 <= lv <= 50.0) else float("nan"))

        has_all_bin = all(b is not None for _, _, _, _, b in raw_mic_obs)
        mic_y_bin = [b for _, _, _, _, b in raw_mic_obs] if has_all_bin else None
        try:
            mic_report = dhg.run_data_hygiene_gate(
                y_quant=mic_y_quant,
                y_binary=mic_y_bin,
                censor=mic_censors,
                concentrations=mic_concs,
                cohort_labels=mic_cohorts,
                observation_keys=mic_keys,
                values_are_log2=True,
                warn_only_edge_spike=not strict_edge_spike,
                require_non_empty=True,
            )
        except ValueError:
            raise RuntimeError(
                "Pre-unseal MIC data hygiene validation error (malformed target, censor, or array shape)"
            ) from None
        dhg.assert_zero_id_hygiene(mic_report, forbidden_ids=forbidden_ids)

    def _summarize_report(rep: dhg.HygieneReport) -> Dict[str, Any]:
        evaluated = [a.name for a in rep.assertions if a.metrics.get("evaluated") is not False]
        skipped = [a.name for a in rep.assertions if a.metrics.get("evaluated") is False]
        failed = [a.name for a in rep.assertions if not a.passed]
        return {
            **rep.to_dict(),
            "evaluated_assertions": evaluated,
            "skipped_assertions": skipped,
            "failed_assertions": failed,
        }

    bin_dict = _summarize_report(bin_report)
    mic_dict = _summarize_report(mic_report) if mic_report is not None else None
    overall_passed = bool(bin_report.passed and (mic_report is None or mic_report.passed))

    summary = {
        "schema": dhg.GATE_SCHEMA,
        "executed_pre_unseal": True,
        "passed": overall_passed,
        "binary": bin_dict,
        "mic": mic_dict,
    }
    dhg.assert_zero_id_hygiene(summary, forbidden_ids=forbidden_ids)
    if not overall_passed:
        bad_bin = bin_dict["failed_assertions"]
        bad_mic = mic_dict["failed_assertions"] if mic_dict is not None else []
        raise RuntimeError(
            f"Pre-unseal data hygiene gate failed before sealed unseal "
            f"(binary_failed={bad_bin}, mic_failed={bad_mic})"
        )
    return summary


def run_species_pipeline(args: argparse.Namespace) -> Dict[str, Any]:
    """Execute full one-shot Area 4B Block T1 scoring for one species."""
    t0 = time.time()
    species = args.species
    refit_root = Path(args.refit_root)
    work_dir = Path(args.work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    train_amr_dir = Path(args.train_amr_dir) if args.train_amr_dir else (work_dir / "train_tb_amr")
    grm_bin = Path(args.grm_bin)
    is_sealed_run = not bool(getattr(args, "allow_synthetic_hashes", False))
    evaluation_mode = "sealed" if is_sealed_run else "synthetic"
    allow_step8_cache = bool(getattr(args, "allow_step8_cache", False))
    if is_sealed_run and allow_step8_cache:
        raise ValueError(
            "Step-8 cache reuse (--allow-step8-cache) is unconditionally forbidden during sealed runs"
        )

    git_prov = _resolve_repo_git_provenance(
        REPO_ROOT,
        explicit_commit_sha=getattr(args, "frozen_commit_sha", None),
    )
    producer_commit_sha = git_prov.get("git_commit_sha")
    if is_sealed_run:
        if not git_prov.get("git_available") or git_prov.get("git_dirty"):
            raise RuntimeError(
                "Sealed run requires a clean git checkout with a verified 40-hex HEAD commit SHA"
            )
        producer_commit_sha = agg.validate_commit_sha(producer_commit_sha)
    else:
        if not agg.is_valid_commit_sha(producer_commit_sha):
            raise RuntimeError(
                "Unable to resolve a valid 40-hex producer_commit_sha; pass --frozen-commit-sha"
            )
        producer_commit_sha = agg.validate_commit_sha(producer_commit_sha)

    # 1. Load pre-cut corpus metadata (strictly pre-cut!)
    drug_names_path = refit_root / "curated" / "drug_names.json"
    datasets_path = refit_root / "curated" / "datasets.json"
    pheno_path = refit_root / "curated" / "phenotypes.jsonl"
    train_genomes_path = refit_root / "bvbrc" / "genomes.jsonl"
    train_fasta_dir = refit_root / "fasta"
    if not train_fasta_dir.exists():
        train_fasta_dir = refit_root / "species" / species / "fasta"
    train_results_dir = refit_root / "species" / species / "results"
    train_matrix_dir = refit_root / "species" / species / "matrix"
    train_struct_path = refit_root / "species" / species / "structure.json"

    try:
        drug_map = cur.load_drug_map(drug_names_path)
    except ValueError:
        raise RuntimeError(
            "Pre-unseal data hygiene gate failed: malformed or duplicate-key JSON in curated/drug_names.json"
        ) from None
    try:
        ds_doc = _json_loads_strict(datasets_path.read_text(encoding="utf-8"))
    except ValueError:
        raise RuntimeError(
            "Pre-unseal data hygiene gate failed: malformed or duplicate-key JSON in curated/datasets.json"
        ) from None
    ds_entries = ds_doc.get("datasets", ds_doc) if isinstance(ds_doc, dict) else ds_doc
    sp_datasets = sorted(
        d["id"] for d in ds_entries if isinstance(d, dict) and d.get("id", "").startswith(f"{species}__")
    )
    eligible_set = set(sp_datasets)

    def _require_clean_precut_id(raw_id: Any, *, source_desc: str) -> str:
        """Enforce identical strict genome_id validation (no whitespace padding) across pre-cut sources."""
        if not isinstance(raw_id, str) or not raw_id or raw_id != raw_id.strip() or any(ch.isspace() for ch in raw_id):
            raise RuntimeError(
                f"Pre-unseal data hygiene gate failed: malformed or whitespace-padded genome_id in {source_desc}"
            )
        return raw_id

    # Collect pre-cut species selected genomes (covers BOTH non-M and M-set datasets!)
    selected_genomes_file = refit_root / "species" / species / "genomes.txt"
    selected_gids: Set[str] = set()
    if selected_genomes_file.exists():
        for g_idx, raw_line in enumerate(selected_genomes_file.read_text(encoding="utf-8").splitlines(), start=1):
            if raw_line == "":
                continue
            selected_gids.add(_require_clean_precut_id(raw_line, source_desc=f"genomes.txt line {g_idx}"))

    def _parse_precut_sample_label(sample: Dict[str, Any], *, ds_name: str, row_idx: int) -> bool:
        """Strictly parse and reconcile pre-cut report sample binary labels (`src/analysis.rs:139`)."""
        if not isinstance(sample, dict):
            raise RuntimeError(
                f"Pre-unseal data hygiene gate failed: malformed sample object in {ds_name} at row index {row_idx}"
            )
        res_bool: Optional[bool] = None
        lbl_bool: Optional[bool] = None
        if "resistant" in sample:
            val = sample["resistant"]
            if type(val) is not bool:
                raise RuntimeError(
                    f"Pre-unseal data hygiene gate failed: non-boolean 'resistant' field "
                    f"(type={type(val).__name__}) in {ds_name} at row index {row_idx}"
                )
            res_bool = val
        if "label" in sample and sample["label"] is not None:
            lbl = sample["label"]
            if not isinstance(lbl, str):
                raise RuntimeError(
                    f"Pre-unseal data hygiene gate failed: non-string 'label' field "
                    f"(type={type(lbl).__name__}) in {ds_name} at row index {row_idx}"
                )
            norm = lbl.strip().upper()
            if norm == "R":
                lbl_bool = True
            elif norm == "S":
                lbl_bool = False
            else:
                raise RuntimeError(
                    f"Pre-unseal data hygiene gate failed: invalid categorical 'label' in {ds_name} at row index {row_idx}"
                )
        if res_bool is not None and lbl_bool is not None and res_bool != lbl_bool:
            raise RuntimeError(
                f"Pre-unseal data hygiene gate failed: contradictory 'resistant' and 'label' fields "
                f"in {ds_name} at row index {row_idx}"
            )
        if res_bool is not None:
            return res_bool
        if lbl_bool is not None:
            return lbl_bool
        raise RuntimeError(
            f"Pre-unseal data hygiene gate failed: missing 'resistant'/'label' field in {ds_name} at row index {row_idx}"
        )

    release_gids: Set[str] = set(selected_gids)
    train_samples_by_ds: Dict[str, List[Tuple[str, bool]]] = {}
    raw_train_binary_obs: List[Tuple[str, str, bool]] = []
    for rep_path in sorted(train_results_dir.glob(f"{species}__*.json")):
        try:
            rep = _json_loads_strict(rep_path.read_text(encoding="utf-8"))
        except ValueError:
            raise RuntimeError(
                f"Pre-unseal data hygiene gate failed: malformed or duplicate-key JSON in results/{rep_path.name}"
            ) from None
        if not isinstance(rep, dict):
            raise RuntimeError(
                f"Pre-unseal data hygiene gate failed: non-object JSON in results/{rep_path.name}"
            )
        ds_id = rep.get("id") or rep.get("dataset") or rep_path.stem
        slist = []
        for s_idx, s in enumerate(rep.get("samples", [])):
            if not isinstance(s, dict) or "id" not in s:
                raise RuntimeError(
                    f"Pre-unseal data hygiene gate failed: missing sample id in {ds_id} at row index {s_idx}"
                )
            gid = _require_clean_precut_id(s["id"], source_desc=f"results/{rep_path.name} sample index {s_idx}")
            release_gids.add(gid)
            is_res = _parse_precut_sample_label(s, ds_name=ds_id, row_idx=s_idx)
            slist.append((gid, is_res))
            raw_train_binary_obs.append((ds_id, gid, is_res))
        train_samples_by_ds[ds_id] = slist

    # Also validate and ingest pre-cut labels from `curated/phenotypes.jsonl` across ALL eligible
    # datasets (reconciling cross-source conflicts against `results/*.json`, and populating any
    # dataset absent from `results/` such as M-set datasets with exact parity to `src/analysis.rs::cohort`).
    pheno_samples_by_ds: Dict[str, List[Tuple[str, bool]]] = collections.defaultdict(list)
    if pheno_path.exists() and release_gids:
        with cur.open_jsonl(pheno_path) as fh:
            for p_line_num, line in enumerate(fh, start=1):
                if not line.strip():
                    continue
                try:
                    row = _json_loads_strict(line)
                except ValueError:
                    raise RuntimeError(
                        f"Pre-unseal data hygiene gate failed: malformed or duplicate-key JSON "
                        f"in phenotypes.jsonl line {p_line_num}"
                    ) from None
                if not isinstance(row, dict):
                    raise RuntimeError(
                        f"Pre-unseal data hygiene gate failed: non-object JSON in phenotypes.jsonl line {p_line_num}"
                    )
                raw_gid = row.get("genome_id")
                gid = _require_clean_precut_id(raw_gid, source_desc=f"phenotypes.jsonl line {p_line_num}")
                if gid not in release_gids:
                    continue
                drug = cur.slug(cur.value_text(row.get("antibiotic")) or cur.value_text(row.get("drug")) or "")
                ds_id = f"{species}__{drug}"
                if ds_id not in eligible_set:
                    continue

                explicit_calls: List[bool] = []
                rep_bool: Optional[bool] = None
                rep_raw = row.get("reported")
                if rep_raw is not None:
                    if not isinstance(rep_raw, str):
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: non-string 'reported' field "
                            f"(type={type(rep_raw).__name__}) in phenotypes.jsonl line {p_line_num}"
                        )
                    rep_call = rep_raw.strip().upper()
                    if rep_call in ("R", "S"):
                        rep_bool = (rep_call == "R")
                        explicit_calls.append(rep_bool)
                    elif rep_call not in ("", "I"):
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: unrecognized 'reported' value in phenotypes.jsonl line {p_line_num}"
                        )

                lbl_raw = row.get("label")
                if lbl_raw is not None:
                    if not isinstance(lbl_raw, str):
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: non-string 'label' field "
                            f"(type={type(lbl_raw).__name__}) in phenotypes.jsonl line {p_line_num}"
                        )
                    lbl_call = lbl_raw.strip().upper()
                    if lbl_call in ("R", "S"):
                        explicit_calls.append(lbl_call == "R")
                    elif lbl_call not in ("", "I"):
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: unrecognized 'label' value in phenotypes.jsonl line {p_line_num}"
                        )

                if "resistant" in row and row["resistant"] is not None:
                    r_val = row["resistant"]
                    if type(r_val) is not bool:
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: non-boolean 'resistant' field "
                            f"(type={type(r_val).__name__}) in phenotypes.jsonl line {p_line_num}"
                        )
                    explicit_calls.append(r_val)

                if len(set(explicit_calls)) > 1:
                    raise RuntimeError(
                        f"Pre-unseal data hygiene gate failed: contradictory binary label fields "
                        f"in phenotypes.jsonl line {p_line_num}"
                    )

                if explicit_calls:
                    resolved_bin = explicit_calls[0]
                    # Always feed into hygiene gate so conflicts against `results/*.json` fail closed!
                    raw_train_binary_obs.append((ds_id, gid, resolved_bin))
                    if rep_bool is not None and gid in selected_gids:
                        pheno_samples_by_ds[ds_id].append((gid, rep_bool))

    for ds_id, slist in sorted(pheno_samples_by_ds.items()):
        if ds_id not in train_samples_by_ds:
            # Deterministic order matching species matrix order
            seen_g: Set[str] = set()
            deduped = []
            for g, lbl in sorted(slist, key=lambda x: x[0]):
                if g not in seen_g:
                    seen_g.add(g)
                    deduped.append((g, lbl))
            train_samples_by_ds[ds_id] = deduped

    # Map pre-cut BioSamples per dataset
    gid_to_bs: Dict[str, str] = {}
    train_forbidden_ids: Set[str] = set(release_gids)
    train_lengths: List[int] = []
    if train_genomes_path.exists():
        with cur.open_jsonl(train_genomes_path) as fh:
            for g_line_num, line in enumerate(fh, start=1):
                if not line.strip():
                    continue
                try:
                    row = _json_loads_strict(line)
                except ValueError:
                    raise RuntimeError(
                        f"Pre-unseal data hygiene gate failed: malformed or duplicate-key JSON "
                        f"in genomes.jsonl line {g_line_num}"
                    ) from None
                if not isinstance(row, dict):
                    raise RuntimeError(
                        f"Pre-unseal data hygiene gate failed: non-object JSON in genomes.jsonl line {g_line_num}"
                    )
                gid = _require_clean_precut_id(row.get("genome_id"), source_desc=f"genomes.jsonl line {g_line_num}")
                if gid in release_gids:
                    bs = (cur.value_text(row.get("biosample_accession")) or "").upper()
                    if bs:
                        gid_to_bs[gid] = bs
                        train_forbidden_ids.add(bs)
                    bp_acc = cur.value_text(row.get("bioproject_accession"))
                    if bp_acc:
                        train_forbidden_ids.add(bp_acc)
                    asm_acc = cur.value_text(row.get("assembly_accession"))
                    if asm_acc:
                        train_forbidden_ids.add(asm_acc)
                    gl = row.get("genome_length")
                    if isinstance(gl, (int, float)) and not isinstance(gl, bool) and gl > 0:
                        train_lengths.append(int(gl))
    release_bs_by_ds: Dict[str, Set[str]] = {}
    for ds_id, slist in train_samples_by_ds.items():
        release_bs_by_ds[ds_id] = {gid_to_bs[g] for g, _ in slist if g in gid_to_bs}

    # Load pre-cut lineage clusters (strictly train-only: `src/species.rs::Structure`)
    try:
        struct_doc = _json_loads_strict(train_struct_path.read_text(encoding="utf-8"))
    except ValueError:
        raise RuntimeError(
            "Pre-unseal data hygiene gate failed: malformed or duplicate-key JSON in structure.json"
        ) from None
    if not isinstance(struct_doc, dict):
        raise RuntimeError(
            "Pre-unseal data hygiene gate failed: non-object JSON in structure.json"
        )
    train_lineage_of: Dict[str, int] = {}
    has_genomes_rep = ("genomes" in struct_doc) or ("lineages" in struct_doc)
    has_clusters_rep = "clusters" in struct_doc
    if not has_genomes_rep and not has_clusters_rep:
        raise RuntimeError(
            "Pre-unseal data hygiene gate failed: structure.json missing genomes/lineages and clusters"
        )
    if has_genomes_rep:
        s_genomes = struct_doc.get("genomes")
        lin_obj = struct_doc.get("lineages")
        s_labels = lin_obj.get("labels") if isinstance(lin_obj, dict) else None
        if (
            not isinstance(s_genomes, list)
            or not s_genomes
            or not isinstance(s_labels, list)
            or len(s_genomes) != len(s_labels)
        ):
            raise RuntimeError(
                "Pre-unseal data hygiene gate failed: malformed or mismatched genomes/lineages.labels in structure.json"
            )
        for s_idx, (gid_raw, cl) in enumerate(zip(s_genomes, s_labels)):
            gid = _require_clean_precut_id(gid_raw, source_desc=f"structure.json genomes[{s_idx}]")
            if type(cl) is not int or not (0 <= cl <= 0xFFFFFFFF):
                raise RuntimeError(
                    f"Pre-unseal data hygiene gate failed: lineage label out of u32 range or non-integer at structure.json index {s_idx}"
                )
            if gid in train_lineage_of:
                raise RuntimeError(
                    f"Pre-unseal data hygiene gate failed: duplicate genome entry in structure.json at index {s_idx}"
                )
            train_lineage_of[gid] = cl
    if has_clusters_rep:
        clusters_obj = struct_doc.get("clusters")
        if not isinstance(clusters_obj, list) or not clusters_obj:
            raise RuntimeError(
                "Pre-unseal data hygiene gate failed: malformed or empty clusters in structure.json"
            )
        cluster_lineage_of: Dict[str, int] = {}
        for cl_id, members in enumerate(clusters_obj):
            if not isinstance(members, list) or not members:
                raise RuntimeError(
                    f"Pre-unseal data hygiene gate failed: malformed cluster entry at structure.json clusters[{cl_id}]"
                )
            for m_idx, gid_raw in enumerate(members):
                gid = _require_clean_precut_id(gid_raw, source_desc=f"structure.json clusters[{cl_id}][{m_idx}]")
                if gid in cluster_lineage_of:
                    raise RuntimeError(
                        f"Pre-unseal data hygiene gate failed: duplicate genome assignment in structure.json clusters[{cl_id}][{m_idx}]"
                    )
                cluster_lineage_of[gid] = cl_id
        if has_genomes_rep:
            if set(cluster_lineage_of) != set(train_lineage_of):
                raise RuntimeError(
                    "Pre-unseal data hygiene gate failed: structure.json genomes and clusters disagree on member set"
                )
            # Verify cluster partition agrees with lineages.labels up to bijection.
            cl_to_lbl: Dict[int, int] = {}
            lbl_to_cl: Dict[int, int] = {}
            for gid, cl_id in cluster_lineage_of.items():
                lbl = train_lineage_of[gid]
                if (cl_id in cl_to_lbl and cl_to_lbl[cl_id] != lbl) or (lbl in lbl_to_cl and lbl_to_cl[lbl] != cl_id):
                    raise RuntimeError(
                        "Pre-unseal data hygiene gate failed: structure.json lineages.labels and clusters disagree on partition"
                    )
                cl_to_lbl[cl_id] = lbl
                lbl_to_cl[lbl] = cl_id
        else:
            train_lineage_of = cluster_lineage_of

    required_train_gids = set(release_gids)
    missing_lineage_n = len(required_train_gids - set(train_lineage_of))
    if missing_lineage_n > 0:
        raise RuntimeError(
            f"Pre-unseal data hygiene gate failed: structure.json missing lineage assignment "
            f"for {missing_lineage_n} pre-cut training genome(s)"
        )

    # Load pre-cut MICs from phenotypes.jsonl (preserve raw censor strings for pre-unseal hygiene gate!)
    train_mic_by_ds: Dict[str, Dict[str, Tuple[int, str]]] = collections.defaultdict(dict)
    raw_train_mic_obs: List[Tuple[str, str, Any, Any, Optional[bool]]] = []
    if pheno_path.exists():
        with cur.open_jsonl(pheno_path) as fh:
            for m_line_num, line in enumerate(fh, start=1):
                if not line.strip():
                    continue
                try:
                    row = _json_loads_strict(line)
                except ValueError:
                    raise RuntimeError(
                        f"Pre-unseal data hygiene gate failed: malformed or duplicate-key JSON "
                        f"in phenotypes.jsonl line {m_line_num}"
                    ) from None
                raw_gid = row.get("genome_id")
                gid = _require_clean_precut_id(raw_gid, source_desc=f"phenotypes.jsonl line {m_line_num}")
                if gid not in release_gids:
                    continue
                drug = cur.slug(cur.value_text(row.get("antibiotic")) or cur.value_text(row.get("drug")) or "")
                ds_id = f"{species}__{drug}"
                if ds_id not in eligible_set:
                    continue
                if "mic" in row and row["mic"] is not None:
                    mic_obj = row["mic"]
                    if not isinstance(mic_obj, dict):
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: non-object 'mic' field "
                            f"(type={type(mic_obj).__name__}) in phenotypes.jsonl line {m_line_num}"
                        )
                    if "log2" not in mic_obj or mic_obj["log2"] is None:
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: missing 'mic.log2' in phenotypes.jsonl line {m_line_num}"
                        )
                    raw_log2 = mic_obj["log2"]
                    if type(raw_log2) is not int:
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: non-integer 'mic.log2' "
                            f"(type={type(raw_log2).__name__}) in phenotypes.jsonl line {m_line_num}"
                        )
                    if "censor" not in mic_obj or mic_obj["censor"] is None:
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: missing 'mic.censor' in phenotypes.jsonl line {m_line_num}"
                        )
                    c_raw = mic_obj["censor"]
                    if not isinstance(c_raw, str):
                        raise RuntimeError(
                            f"Pre-unseal data hygiene gate failed: non-string 'mic.censor' "
                            f"(type={type(c_raw).__name__}) in phenotypes.jsonl line {m_line_num}"
                        )
                    rep_call = (cur.value_text(row.get("reported")) or "").upper()
                    y_bin_opt = (rep_call == "R") if rep_call in ("R", "S") else None
                    raw_train_mic_obs.append((ds_id, gid, raw_log2, c_raw, y_bin_opt))
                    c_norm_gate = _normalize_precut_censor_code(c_raw)
                    if c_norm_gate == "Exact":
                        c_norm = "exact"
                    elif c_norm_gate == "AtMost":
                        c_norm = "left"
                    elif c_norm_gate == "Above":
                        c_norm = "right"
                    else:
                        continue
                    train_mic_by_ds[ds_id][gid] = (raw_log2, c_norm)

    # 1b. Pre-unseal S03 data hygiene gate strictly on pre-cut training corpus BEFORE reading any sealed byte.
    pre_unseal_hygiene = _run_pre_unseal_data_hygiene_gate(
        raw_train_binary_obs,
        raw_train_mic_obs,
        forbidden_ids=sorted(train_forbidden_ids),
        strict_edge_spike=bool(getattr(args, "strict_hygiene_edge_spike", False)),
    )

    # 2. Curate sealed Block T1 records (SHA-256 verified before reading!)
    outside_gids, outside_study_meta = cur.load_outside_study_genomes_with_metadata(
        Path(args.outside_study_candidates) if args.outside_study_candidates else None,
        schema=str(getattr(args, "outside_study_schema", "auto")),
    )
    pairs, curate_audit = cur.curate_later_records(
        Path(args.later_records),
        Path(args.later_genomes) if args.later_genomes else None,
        drug_map,
        eligible_set,
        release_gids,
        release_bs_by_ds,
        outside_gids,
        allow_synthetic_hashes=args.allow_synthetic_hashes,
    )
    curate_audit["outside_study_metadata"] = outside_study_meta

    scorable_ds = curate_audit["scorable_ge25_datasets"]
    pairs_by_ds: Dict[str, List[cur.CuratedPair]] = collections.defaultdict(list)
    for p in pairs:
        if p.dataset in scorable_ds:
            pairs_by_ds[p.dataset].append(p)

    t1_unique_gids = sorted({p.genome_id for ds in scorable_ds for p in pairs_by_ds[ds]})
    t1_fasta_dir = work_dir / "t1_fasta"
    t1_fasta_dir.mkdir(parents=True, exist_ok=True)

    # 3. Fetch unseen Block T1 assemblies
    fetched_ok: Set[str] = set()
    if args.t1_fasta_dir:
        src_dir = Path(args.t1_fasta_dir)
        for gid in t1_unique_gids:
            cand = src_dir / f"{gid}.fna.gz"
            if cand.exists():
                dst = t1_fasta_dir / f"{gid}.fna.gz"
                if not dst.exists():
                    os.symlink(cand.resolve(), dst)
                fetched_ok.add(gid)
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
            futs = {
                ex.submit(fetch_bvbrc_assembly, gid, t1_fasta_dir / f"{gid}.fna.gz"): gid
                for gid in t1_unique_gids
            }
            for fut in concurrent.futures.as_completed(futs):
                gid = futs[fut]
                ok, _ = fut.result()
                if ok:
                    fetched_ok.add(gid)

    # 4. Calibrated `grm dedup` Quarantine (s=10,000, k=21, + Stage-2 MTB exact tie-break)
    dedup_clean_gids, dedup_summary = _run_calibrated_dedup(
        grm_bin,
        species,
        train_fasta_dir,
        train_genomes_path,
        t1_fasta_dir,
        sorted(fetched_ok),
        Path(args.dedup_thresholds),
        work_dir,
        threads=args.jobs,
    )

    # 5. Run pinned AMRFinderPlus (or pinned TB-Profiler 6.6.3 for M. tuberculosis) on Block T1 assemblies
    t1_amr_dir = work_dir / "t1_amr"
    t1_amr_dir.mkdir(parents=True, exist_ok=True)
    if args.tbprofiler_bin:
        # Convert pre-cut TB-Profiler JSONs into standard TSVs if provided
        if args.train_tbprofiler_dir:
            train_amr_dir = work_dir / "train_tb_amr"
            train_amr_dir.mkdir(parents=True, exist_ok=True)
            _convert_tbprofiler_dir(Path(args.train_tbprofiler_dir), release_gids, train_amr_dir)
        _run_tbprofiler_batch(
            sorted(fetched_ok),
            t1_fasta_dir,
            t1_amr_dir,
            tbprofiler_bin=args.tbprofiler_bin,
            work_dir=work_dir,
            jobs=args.jobs,
        )
    elif args.t1_amr_dir:
        src_amr = Path(args.t1_amr_dir)
        for gid in sorted(fetched_ok):
            cand = src_amr / f"{gid}.tsv"
            if cand.exists():
                dst = t1_amr_dir / f"{gid}.tsv"
                if not dst.exists():
                    os.symlink(cand.resolve(), dst)
    else:
        _run_amrfinder_batch(
            species,
            sorted(fetched_ok),
            t1_fasta_dir,
            t1_amr_dir,
            amrkit_tar=Path(args.amrkit_tar) if args.amrkit_tar else None,
            amrfinder_bin=args.amrfinder_bin,
            amrfinder_db=args.amrfinder_db,
            work_dir=work_dir,
            jobs=args.jobs,
        )

    # 6. Pre-Cut Rev14 Baseline Models (`grm learn --save-models` strictly on pre-cut root -> `grm predict --models`)
    t1_gids_by_ds = {
        ds_id: sorted({p.genome_id for p in pairs_by_ds[ds_id] if p.genome_id in fetched_ok})
        for ds_id in scorable_ds
    }
    rev14_preds_by_ds = _run_rev14_refit_and_predict(
        grm_bin,
        refit_root,
        species,
        scorable_ds,
        t1_fasta_dir,
        t1_gids_by_ds,
        work_dir,
    )

    # 7. Build pre-cut k=15 training matrix strictly on pre-cut root (air-gapped from Block T1!)
    k15_dir = work_dir / "k15_train"
    if not (k15_dir / "matrix" / "matrix.json").exists():
        subprocess.run(
            [str(grm_bin), "--data", str(refit_root), "exp-input-build", "k15", "--species", species, "--out", str(k15_dir)],
            check=True,
        )
    k15_matrix_dir = k15_dir / "matrix"

    scanner_bin = compile_kmer_scanner(work_dir)
    vivli_priors = agg.load_vivli_unpooled_priors(Path(args.vivli_priors_tsv) if args.vivli_priors_tsv else None)

    # Load AMRFinderPlus rows for all train & test genomes once into memory
    amr_cache: Dict[str, List[Dict[str, str]]] = {}
    for gid in release_gids:
        amr_cache[gid] = feat.parse_amr_tsv(train_amr_dir / f"{gid}.tsv")
    for gid in fetched_ok:
        amr_cache[gid] = feat.parse_amr_tsv(t1_amr_dir / f"{gid}.tsv")

    # 8. Fit & Score Area 4B Binary (`block_l2_full` + Ablations + Wave 8D Calibration) per scorable dataset
    # Parallelized across datasets (bit-for-bit deterministic; avoids single-threaded BLAS bottleneck).
    ds_payloads: List[Dict[str, Any]] = []
    zero_clean_entries: List[Dict[str, Any]] = []
    for ds_id in scorable_ds:
        tr_samples = train_samples_by_ds.get(ds_id, [])
        t1_pairs_all = [p for p in pairs_by_ds[ds_id] if p.genome_id in fetched_ok]
        t1_pairs_clean = [p for p in t1_pairs_all if p.genome_id in dedup_clean_gids]
        if not tr_samples:
            raise RuntimeError(
                f"Scorable dataset {ds_id!r} has 0 pre-cut training samples; "
                "refusing to silently drop manifest dataset"
            )
        if not t1_pairs_clean:
            zero_clean_entries.append(
                _build_zero_dedup_clean_dataset_entry(
                    ds_id=ds_id,
                    species=species,
                    tr_samples=tr_samples,
                    t1_pairs_all=t1_pairs_all,
                )
            )
            continue
        tr_gids = [g for g, _ in tr_samples]
        te_gids = [p.genome_id for p in t1_pairs_all]
        needed_gids = set(tr_gids) | set(te_gids)
        ds_amr_slice = {g: amr_cache.get(g, []) for g in needed_gids}
        ds_payloads.append({
            "ds_id": ds_id,
            "species": species,
            "tr_samples": tr_samples,
            "t1_pairs_all": [
                (p.genome_id, p.label == "R", p.genome_id in dedup_clean_gids, not p.has_i_record, not p.in_outside_study_20261112)
                for p in t1_pairs_all
            ],
            "train_lineage_of": {g: train_lineage_of[g] for g in tr_gids if g in train_lineage_of},
            "k15_matrix_dir": str(k15_matrix_dir),
            "train_matrix_dir": str(train_matrix_dir),
            "t1_fasta_dir": str(t1_fasta_dir),
            "scanner_bin": str(scanner_bin),
            "work_dir": str(work_dir),
            "amr_slice": ds_amr_slice,
            "rev14_ds": rev14_preds_by_ds.get(ds_id, {}),
            "vivli_priors": vivli_priors,
            "include_legacy_blocks34": bool(getattr(args, "include_legacy_blocks34", False)),
            "block2_guard_1se": not bool(getattr(args, "disable_block2_1se_guard", False)),
            "enable_selective_triage": not bool(getattr(args, "disable_selective_triage", False)),
        })

    ds_workers = max(1, min(int(args.ds_workers), len(ds_payloads)))
    scan_threads = 1 if ds_workers > 1 else max(1, int(args.jobs))
    for pl in ds_payloads:
        pl["scan_threads"] = scan_threads

    step8_enable_triage = not bool(getattr(args, "disable_selective_triage", False))
    step8_include_legacy = bool(getattr(args, "include_legacy_blocks34", False))
    step8_block2_guard = not bool(getattr(args, "disable_block2_1se_guard", False))
    step8_flags = {
        "enable_selective_triage": step8_enable_triage,
        "include_legacy_blocks34": step8_include_legacy,
        "block2_guard_1se": step8_block2_guard,
    }
    step8_provenance = build_step8_cache_provenance(
        species=species,
        is_sealed_run=is_sealed_run,
        step8_flags=step8_flags,
        curate_hashes=curate_audit["hashes"],
        input_file_paths={
            "grm_bin": grm_bin,
            "drug_names": drug_names_path,
            "datasets": datasets_path,
            "phenotypes": pheno_path if pheno_path.is_file() else None,
            "train_genomes": train_genomes_path if train_genomes_path.is_file() else None,
            "train_structure": train_struct_path,
            "dedup_thresholds": Path(args.dedup_thresholds),
            "outside_study_candidates": Path(args.outside_study_candidates) if args.outside_study_candidates else None,
            "vivli_priors_tsv": Path(args.vivli_priors_tsv) if args.vivli_priors_tsv else None,
        },
        train_matrix_dir=train_matrix_dir,
        k15_matrix_dir=k15_matrix_dir,
        scanner_bin=scanner_bin,
        dedup_summary=dedup_summary,
        dedup_clean_gids=dedup_clean_gids,
        ds_payloads=ds_payloads,
        git_provenance=git_prov,
    )
    step8_provenance_sha256 = step8_provenance["manifest_sha256"]

    # Step-8 cache reuse is unconditionally forbidden during sealed runs and disabled by default otherwise.
    # Check both guards BEFORE opening or reading `step8_datasets_cache.json`.
    step8_cache_path = work_dir / "step8_datasets_cache.json"
    dataset_results: List[Dict[str, Any]] = []
    step8_cache_reused = False
    if (not is_sealed_run) and allow_step8_cache and step8_cache_path.is_file() and step8_cache_path.stat().st_size > 100:
        try:
            cached = _json_loads_strict(step8_cache_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError, ValueError):
            cached = None
        want_ids = {pl["ds_id"] for pl in ds_payloads}
        if _step8_cache_is_valid(
            cached,
            want_ids,
            enable_selective_triage=step8_enable_triage,
            include_legacy_blocks34=step8_include_legacy,
            block2_guard_1se=step8_block2_guard,
            expected_provenance=step8_provenance,
            is_sealed_run=is_sealed_run,
            allow_cache_reuse=allow_step8_cache,
        ):
            dataset_results = list(cached["datasets"])
            step8_cache_reused = True

    if not dataset_results and ds_payloads:
        if ds_workers <= 1 or len(ds_payloads) <= 1:
            dataset_results = [_eval_one_dataset_worker(pl) for pl in ds_payloads]
        else:
            ds_order = {ds_id: idx for idx, ds_id in enumerate(scorable_ds)}
            with concurrent.futures.ProcessPoolExecutor(max_workers=ds_workers) as ex:
                dataset_results = list(ex.map(_eval_one_dataset_worker, ds_payloads))
            dataset_results.sort(key=lambda r: ds_order.get(r["dataset"], 0))
        for rec in dataset_results:
            rec["step8_cache_flags"] = dict(step8_flags)
            rec["step8_provenance_sha256"] = step8_provenance_sha256
        safe_datasets = agg._json_safe(dataset_results)
        cache_envelope = {
            "schema": STEP8_CACHE_SCHEMA,
            "provenance": step8_provenance,
            "provenance_sha256": step8_provenance_sha256,
            "flags": dict(step8_flags),
            "datasets_sha256": _sha256_canonical_json(safe_datasets),
            "datasets": safe_datasets,
        }
        step8_cache_path.write_text(
            json.dumps(cache_envelope, indent=2, sort_keys=True, allow_nan=False),
            encoding="utf-8",
        )

    if zero_clean_entries:
        ds_order_all = {ds_id: idx for idx, ds_id in enumerate(scorable_ds)}
        for rec in zero_clean_entries:
            rec["step8_cache_flags"] = dict(step8_flags)
            rec["step8_provenance_sha256"] = step8_provenance_sha256
        dataset_results = sorted(
            list(dataset_results) + list(zero_clean_entries),
            key=lambda r: ds_order_all.get(r["dataset"], 0),
        )

    # 9. Quantitative MIC Evaluation (`P3`) via Native Audited Rust `grm learn --exp-mic --fold-file`
    mic_arms_raw = getattr(args, "mic_arms", None)
    mic_arms_list = (
        [a.strip() for a in str(mic_arms_raw).split(",") if a.strip()]
        if mic_arms_raw
        else None
    )
    mic_results = _run_native_rust_mic_t1(
        grm_bin,
        refit_root,
        species,
        scorable_ds,
        train_samples_by_ds,
        train_mic_by_ds,
        train_lineage_of,
        pairs_by_ds,
        dedup_clean_gids,
        fetched_ok,
        train_fasta_dir,
        t1_fasta_dir,
        train_amr_dir,
        t1_amr_dir,
        work_dir,
        mic_arms=mic_arms_list,
    )

    out_doc = agg._json_safe({
        "schema": "grm-area4b-block-t1-species-v1",
        "species": species,
        "producer_commit_sha": producer_commit_sha,
        "evaluation_mode": evaluation_mode,
        "step8_flags": dict(step8_flags),
        "step8_provenance_sha256": step8_provenance_sha256,
        "step8_cache_reused": step8_cache_reused,
        "pre_unseal_data_hygiene": pre_unseal_hygiene,
        "outside_study_metadata": outside_study_meta,
        "elapsed_sec": int(round(time.time() - t0)),
        "curate_audit": curate_audit,
        "dedup_summary": dedup_summary,
        "n_t1_unique_genomes": len(t1_unique_gids),
        "n_t1_fetched": len(fetched_ok),
        "n_t1_dedup_clean_genomes": len(dedup_clean_gids),
        "datasets": dataset_results,
        "mic_datasets": mic_results,
        "vivli_acknowledgment": agg.VIVLI_ACKNOWLEDGMENT,
    })
    out_path = Path(args.out_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps(out_doc, indent=2, sort_keys=True, allow_nan=False),
        encoding="utf-8",
    )
    agg.sanitize_files_strict([out_path])
    return out_doc


def validate_dedup_index_manifest(idx_dir: Path) -> Dict[str, Any]:
    """Validate `grm dedup index` `<idx_dir>/manifest.json` fail-closed against `src/dedup.rs::IndexManifest`."""
    manifest_p = idx_dir / "manifest.json"
    if not manifest_p.is_file():
        raise FileNotFoundError(
            f"grm dedup index did not write required manifest.json under {idx_dir}"
        )
    try:
        m_doc = _json_loads_strict(manifest_p.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, ValueError):
        raise ValueError("Malformed dedup index manifest.json (invalid JSON or duplicate key)") from None
    if not isinstance(m_doc, dict):
        raise ValueError("Dedup index manifest.json must be a JSON object")
    counts = m_doc.get("counts")
    if not isinstance(counts, dict) or "records" not in counts:
        raise ValueError(
            "Dedup index manifest.json missing required counts.records field "
            "(expected src/dedup.rs::IndexManifest schema)"
        )
    rec_cnt = counts["records"]
    if type(rec_cnt) is not int or rec_cnt <= 0:
        raise ValueError(
            f"Dedup index manifest.json counts.records must be a positive integer "
            f"(got type={type(rec_cnt).__name__})"
        )
    idx_sha = m_doc.get("index_sha256")
    if not isinstance(idx_sha, str) or not idx_sha.strip():
        raise ValueError("Dedup index manifest.json missing non-empty index_sha256")
    return m_doc


def parse_dedup_decisions(
    screen_dir: Path,
    expected_query_ids: Sequence[str],
) -> Tuple[Set[str], Dict[str, Any]]:
    """Parse `<screen_dir>/decisions.jsonl` fail-closed with exact 1-to-1 query-ID coverage.

    Zero-ID hygiene: exception messages emit line numbers and aggregate counts only,
    never raw genome identifiers.
    """
    expected_set: Set[str] = set()
    for raw_gid in expected_query_ids:
        if not isinstance(raw_gid, str) or not raw_gid or raw_gid != raw_gid.strip() or any(ch.isspace() for ch in raw_gid):
            raise ValueError("expected_query_ids contains empty, non-string, or whitespace-padded identifier")
        if raw_gid in expected_set:
            raise ValueError("expected_query_ids contains duplicate identifier")
        expected_set.add(raw_gid)

    verdicts_path = screen_dir / "decisions.jsonl"
    if not verdicts_path.is_file():
        raise FileNotFoundError(
            f"grm dedup screen did not write required decisions.jsonl under {screen_dir}"
        )

    counts: Dict[str, int] = collections.Counter()
    clean_gids: Set[str] = set()
    seen_gids: Set[str] = set()

    with open(verdicts_path, "rt", encoding="utf-8") as vf:
        for line_num, raw_line in enumerate(vf, start=1):
            if not raw_line.strip():
                continue
            try:
                row = _json_loads_strict(raw_line)
            except (json.JSONDecodeError, ValueError):
                raise ValueError(
                    f"Malformed JSON or duplicate key in decisions.jsonl at line {line_num}"
                ) from None
            if not isinstance(row, dict):
                raise ValueError(
                    f"decisions.jsonl line {line_num} must be a JSON object"
                )

            gid_val = row.get("genome_id")
            if (
                not isinstance(gid_val, str)
                or not gid_val
                or gid_val != gid_val.strip()
                or any(ch.isspace() for ch in gid_val)
            ):
                raise ValueError(
                    f"decisions.jsonl line {line_num} missing valid non-padded string 'genome_id'"
                )
            gid = gid_val
            if gid in seen_gids:
                raise ValueError(
                    f"decisions.jsonl line {line_num} contains duplicate genome_id record"
                )

            if "disposition" not in row:
                raise ValueError(
                    f"decisions.jsonl line {line_num} missing required 'disposition' field"
                )
            disp = row["disposition"]
            if not isinstance(disp, str) or disp not in VALID_DEDUP_DISPOSITIONS:
                raise ValueError(
                    f"decisions.jsonl line {line_num} has invalid disposition "
                    f"(type={type(disp).__name__}); expected one of {sorted(VALID_DEDUP_DISPOSITIONS)}"
                )

            if "certified_clean" not in row:
                raise ValueError(
                    f"decisions.jsonl line {line_num} missing required 'certified_clean' field"
                )
            is_clean = row["certified_clean"]
            if type(is_clean) is not bool:
                raise ValueError(
                    f"decisions.jsonl line {line_num} 'certified_clean' must be a strict boolean, "
                    f"got {type(is_clean).__name__}"
                )
            expected_clean = disp == "certified_clean"
            if is_clean != expected_clean:
                raise ValueError(
                    f"decisions.jsonl line {line_num} contradicts disposition={disp!r} "
                    f"with certified_clean={is_clean!r}"
                )

            seen_gids.add(gid)
            counts[disp] += 1
            if is_clean:
                clean_gids.add(gid)

    missing_n = len(expected_set - seen_gids)
    unexpected_n = len(seen_gids - expected_set)
    if missing_n > 0 or unexpected_n > 0:
        raise ValueError(
            f"Dedup decisions.jsonl 1-to-1 query coverage mismatch: "
            f"expected={len(expected_set)}, seen={len(seen_gids)}, "
            f"missing={missing_n}, unexpected={unexpected_n}"
        )

    return clean_gids, {
        "n_screened": len(expected_set),
        "n_clean": len(clean_gids),
        "counts_by_class": dict(sorted(counts.items())),
    }


def _run_calibrated_dedup(
    grm_bin: Path,
    species: str,
    train_fasta_dir: Path,
    train_genomes_path: Path,
    t1_fasta_dir: Path,
    t1_gids: Sequence[str],
    thresholds_path: Path,
    work_dir: Path,
    *,
    threads: int = 16,
) -> Tuple[Set[str], Dict[str, Any]]:
    """Run Wave 8E calibrated `grm dedup` (`s=10000`, `k=21`, + Stage-2 MTB exact tie-break)."""
    if not t1_gids:
        return set(), {"n_screened": 0, "n_clean": 0, "counts_by_class": {}}
    idx_dir = work_dir / "dedup_ref_idx"
    screen_dir = work_dir / "dedup_screen_out"
    sp_display = species.replace("_", " ").capitalize()
    query_jsonl = work_dir / "dedup_query.jsonl"
    with open(query_jsonl, "wt", encoding="utf-8") as qf:
        for gid in t1_gids:
            qf.write(json.dumps({"genome_id": gid, "species": sp_display}) + "\n")

    # Build reference metadata JSONL from train_fasta_dir if bvbrc/genomes.jsonl is absent or empty.
    ref_meta_path = train_genomes_path
    if not ref_meta_path.exists() or ref_meta_path.stat().st_size == 0:
        ref_meta_path = work_dir / "dedup_ref_meta.jsonl"
        with open(ref_meta_path, "wt", encoding="utf-8") as rf:
            for fa in sorted(train_fasta_dir.glob("*.fna.gz")):
                gid = fa.name[:-7]
                rf.write(json.dumps({"genome_id": gid, "species": sp_display}) + "\n")

    # Remove any stale index manifest so validation strictly checks freshly generated output.
    (idx_dir / "manifest.json").unlink(missing_ok=True)
    cmd_idx = [
        str(grm_bin), "dedup", "index",
        "--metadata", str(ref_meta_path),
        "--fasta-dir", str(train_fasta_dir),
        "--sketch-size", "10000",
        "--k-sketch", "21",
        "--threads", str(threads),
        "--out", str(idx_dir),
    ]
    subprocess.run(cmd_idx, check=True)
    validate_dedup_index_manifest(idx_dir)

    # Remove any stale decisions.jsonl prior to running `grm dedup screen`.
    (screen_dir / "decisions.jsonl").unlink(missing_ok=True)
    cmd_scr = [
        str(grm_bin), "dedup", "screen",
        "--reference", str(idx_dir),
        "--query", str(query_jsonl),
        "--query-fasta-dir", str(t1_fasta_dir),
        "--thresholds", str(thresholds_path),
        "--sketch-size", "10000",
        "--k-sketch", "21",
        "--threads", str(threads),
        "--out", str(screen_dir),
    ]
    if species == "mycobacterium_tuberculosis":
        cmd_scr.extend(["--stage2-exact-ref-fasta-dir", str(train_fasta_dir), "--stage2-exact-k", "21"])
    subprocess.run(cmd_scr, check=True)

    return parse_dedup_decisions(screen_dir, t1_gids)


def _run_amrfinder_batch(
    species: str,
    gids: Sequence[str],
    fasta_dir: Path,
    out_dir: Path,
    *,
    amrkit_tar: Optional[Path],
    amrfinder_bin: Optional[str],
    amrfinder_db: Optional[str],
    work_dir: Path,
    jobs: int = 16,
) -> None:
    """Run pinned AMRFinderPlus across unseen Block T1 assemblies in parallel."""
    bin_p = amrfinder_bin
    db_p = amrfinder_db
    if amrkit_tar is not None and amrkit_tar.exists() and not bin_p:
        kit_dir = work_dir / "amrkit"
        if not kit_dir.exists():
            kit_dir.mkdir(parents=True, exist_ok=True)
            subprocess.run(["tar", "-xf", str(amrkit_tar), "-C", str(kit_dir)], check=True)
        for cand in kit_dir.rglob("amrfinder"):
            if cand.is_file() and os.access(cand, os.X_OK):
                bin_p = str(cand)
                break
        for cand in kit_dir.rglob("AMRProt*"):
            db_p = str(cand.parent)
            break
    if not bin_p:
        bin_p = shutil.which("amrfinder")
    if not bin_p:
        raise RuntimeError("AMRFinderPlus binary not found (provide --amrkit-tar or --amrfinder-bin)")

    org = AMRFINDER_ORGANISM.get(species)
    todo = [g for g in gids if not (out_dir / f"{g}.tsv").exists()]
    amr_env = os.environ.copy()
    bin_dir = str(Path(bin_p).resolve().parent)
    amr_env["PATH"] = f"{bin_dir}:{amr_env.get('PATH', '')}"

    def _one(gid: str) -> None:
        gz_fa = fasta_dir / f"{gid}.fna.gz"
        tmp_fa = work_dir / f"tmp_amr_{gid}.fna"
        out_tsv = out_dir / f"{gid}.tsv"
        try:
            with gzip.open(gz_fa, "rb") as src, open(tmp_fa, "wb") as dst:
                shutil.copyfileobj(src, dst)
            cmd = [bin_p, "-n", str(tmp_fa), "--plus", "--threads", "1", "-o", str(out_tsv)]
            if db_p:
                cmd.extend(["-d", str(db_p)])
            if org:
                cmd.extend(["-O", org])
            subprocess.run(cmd, check=True, env=amr_env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        finally:
            if tmp_fa.exists():
                tmp_fa.unlink()

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        list(ex.map(_one, todo))


_AA3_TO_1: Dict[str, str] = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*", "Stop": "*", "*": "*",
}
_HGVS_PROT_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|fs)$")
_HGVS_PROM_RE = re.compile(r"^[cn]\.(-?\d+)([ACGT])>([ACGT])$")
_TB_WHO_COUNTED = {"Assoc w R", "Assoc w R - Interim"}
_TB_DRUG_SUBCLASSES: Dict[str, Tuple[str, ...]] = {
    "rifampicin": ("RIFAMPIN", "RIFAMPICIN", "RIFABUTIN"),
    "rifampin": ("RIFAMPIN", "RIFAMPICIN", "RIFABUTIN"),
    "rifabutin": ("RIFABUTIN",),
    "levofloxacin": ("LEVOFLOXACIN", "OFLOXACIN", "CIPROFLOXACIN", "QUINOLONE"),
    "moxifloxacin": ("MOXIFLOXACIN", "OFLOXACIN", "CIPROFLOXACIN", "QUINOLONE"),
    "ofloxacin": ("OFLOXACIN", "QUINOLONE"),
    "ciprofloxacin": ("CIPROFLOXACIN", "QUINOLONE"),
    "pyrazinamide": ("PYRAZINAMIDE", "NICOTINAMIDE"),
    "nicotinamide": ("NICOTINAMIDE", "PYRAZINAMIDE"),
    "ethionamide": ("ETHIONAMIDE", "PROTHIONAMIDE"),
    "prothionamide": ("PROTHIONAMIDE", "ETHIONAMIDE"),
    "linezolid": ("LINEZOLID",),
    "isoniazid": ("ISONIAZID",),
    "ethambutol": ("ETHAMBUTOL",),
    "amikacin": ("AMIKACIN",),
    "kanamycin": ("KANAMYCIN",),
    "streptomycin": ("STREPTOMYCIN",),
    "capreomycin": ("CAPREOMYCIN",),
    "bedaquiline": ("BEDAQUILINE",),
    "clofazimine": ("CLOFAZIMINE",),
    "delamanid": ("DELAMANID",),
    "pretomanid": ("PRETOMANID",),
    "cycloserine": ("CYCLOSERINE",),
    "para_aminosalicylic_acid": ("PARA_AMINOSALICYLIC_ACID",),
}
_TB_DRUG_CLASSES: Dict[str, str] = {
    "rifampicin": "RIFAMYCIN",
    "rifampin": "RIFAMYCIN",
    "rifabutin": "RIFAMYCIN",
    "levofloxacin": "QUINOLONE",
    "moxifloxacin": "QUINOLONE",
    "ofloxacin": "QUINOLONE",
    "ciprofloxacin": "QUINOLONE",
    "fluoroquinolones": "QUINOLONE",
    "linezolid": "OXAZOLIDINONE",
    "amikacin": "AMINOGLYCOSIDE",
    "kanamycin": "AMINOGLYCOSIDE",
    "streptomycin": "AMINOGLYCOSIDE",
    "capreomycin": "CAPREOMYCIN",
    "pyrazinamide": "PYRAZINAMIDE",
    "nicotinamide": "PYRAZINAMIDE",
    "isoniazid": "ISONIAZID",
    "ethambutol": "ETHAMBUTOL",
    "ethionamide": "ETHIONAMIDE",
    "prothionamide": "ETHIONAMIDE",
    "bedaquiline": "BEDAQUILINE",
    "clofazimine": "CLOFAZIMINE",
    "delamanid": "DELAMANID",
    "pretomanid": "PRETOMANID",
    "cycloserine": "CYCLOSERINE",
    "para_aminosalicylic_acid": "PARA_AMINOSALICYLIC_ACID",
}


def tbprofiler_json_to_amr_tsv(json_path: Path, out_tsv: Path) -> None:
    """Convert one pinned TB-Profiler 6.6.3 `.results.json` into standard AMRFinderPlus TSV schema."""
    header = "Element symbol\tScope\tType\tSubtype\tClass\tSubclass\tMethod\n"
    if not json_path.exists():
        out_tsv.write_text(header, encoding="utf-8")
        return
    try:
        doc = json.loads(json_path.read_text(encoding="utf-8"))
    except Exception:
        out_tsv.write_text(header, encoding="utf-8")
        return

    rows_out: List[str] = [header]
    seen: Set[Tuple[str, str, str, str, str]] = set()
    for is_dr, key in ((True, "dr_variants"), (False, "other_variants")):
        for v in doc.get(key, []):
            if str(v.get("filter", "pass")).lower() != "pass":
                continue
            gene = str(v.get("gene_name") or v.get("gene") or "").strip()
            chg = str(v.get("change") or "").strip()
            vtype = str(v.get("type") or "").lower()
            if not gene or not chg:
                continue

            # Normalize HGVS change into AMRFinderPlus symbol convention for Blocks 1/3/4/5
            m_p = _HGVS_PROT_RE.match(chg)
            m_n = _HGVS_PROM_RE.match(chg)
            method = "POINTX"
            subtype = "POINT"
            if m_p:
                r1 = _AA3_TO_1.get(m_p.group(1), "")
                pos = m_p.group(2)
                alt_tok = m_p.group(3)
                if alt_tok == "fs":
                    sym = f"{gene}_{r1}{pos}fs"
                    method = "POINT_FRAMESHIFT"
                    subtype = "POINT_DISRUPT"
                else:
                    a1 = _AA3_TO_1.get(alt_tok, "")
                    if not r1 or not a1:
                        continue
                    if r1 == a1:
                        continue  # skip synonymous variants (Wave 7B parity)
                    sym = f"{gene}_{r1}{pos}{a1}"
                    if a1 == "*":
                        method = "INTERNAL_STOP"
                        subtype = "POINT_DISRUPT"
            elif m_n:
                sym = f"{gene}_{m_n.group(2)}{m_n.group(1)}{m_n.group(3)}"
                method = "POINTX"
            elif "frameshift" in vtype or "stop_gained" in vtype or "ablation" in vtype or "large_deletion" in vtype:
                clean_chg = re.sub(r"[^A-Za-z0-9._*-]", "_", chg)
                sym = f"{gene}_{clean_chg}"
                method = "INTERNAL_STOP" if "stop" in vtype else "POINT_FRAMESHIFT"
                subtype = "POINT_DISRUPT"
            else:
                clean_chg = re.sub(r"[^A-Za-z0-9._*-]", "_", chg)
                sym = f"{gene}_{clean_chg}"

            subclasses: List[str] = []
            classes: List[str] = []
            if is_dr:
                for d_ent in v.get("drugs", []):
                    if d_ent.get("type") != "drug_resistance":
                        continue
                    if d_ent.get("confidence") in _TB_WHO_COUNTED:
                        dlow = str(d_ent.get("drug") or "").strip().lower()
                        dslug = cur.slug(dlow)
                        sc_list = _TB_DRUG_SUBCLASSES.get(dlow) or _TB_DRUG_SUBCLASSES.get(dslug) or (dslug.upper(),)
                        for sc in sc_list:
                            if sc and sc not in subclasses:
                                subclasses.append(sc)
                        cls_tok = _TB_DRUG_CLASSES.get(dlow) or _TB_DRUG_CLASSES.get(dslug) or "TB_DRUG"
                        if cls_tok and cls_tok not in classes:
                            classes.append(cls_tok)
            sc_str = "/".join(subclasses) if subclasses else "VARIANT_ONLY"
            cls_str = "/".join(classes) if classes else ("TB_DRUG" if subclasses else "VARIANT_ONLY")
            sig = (sym, subtype, cls_str, sc_str, method)
            if sig in seen:
                continue
            seen.add(sig)
            rows_out.append(f"{sym}\tcore\tAMR\t{subtype}\t{cls_str}\t{sc_str}\t{method}\n")

    out_tsv.write_text("".join(rows_out), encoding="utf-8")


def _convert_tbprofiler_dir(json_dir: Path, gids: Set[str], out_tsv_dir: Path) -> None:
    out_tsv_dir.mkdir(parents=True, exist_ok=True)
    for gid in sorted(gids):
        dst = out_tsv_dir / f"{gid}.tsv"
        if dst.exists() and dst.stat().st_size > 0:
            continue
        tbprofiler_json_to_amr_tsv(json_dir / f"{gid}.results.json", dst)


def _run_tbprofiler_batch(
    gids: Sequence[str],
    fasta_dir: Path,
    out_tsv_dir: Path,
    *,
    tbprofiler_bin: str,
    work_dir: Path,
    jobs: int = 16,
) -> None:
    """Run pinned TB-Profiler 6.6.3 (`tbdb 3ed1cb99`) on unseen MTB assemblies and emit standard TSVs."""
    tb_out_json = work_dir / "t1_tbprofiler_json"
    tb_out_json.mkdir(parents=True, exist_ok=True)
    out_tsv_dir.mkdir(parents=True, exist_ok=True)
    bin_dir = str(Path(tbprofiler_bin).resolve().parent)
    tb_env = os.environ.copy()
    tb_env["PATH"] = f"{bin_dir}:{tb_env.get('PATH', '')}"

    todo = [g for g in gids if not (out_tsv_dir / f"{g}.tsv").exists()]

    def _one(gid: str) -> None:
        res_json = tb_out_json / f"{gid}.results.json"
        out_tsv = out_tsv_dir / f"{gid}.tsv"
        if not res_json.exists():
            gz_fa = fasta_dir / f"{gid}.fna.gz"
            tmp_dir = Path(tempfile.mkdtemp(prefix=f"tb_{gid}_", dir=str(work_dir)))
            try:
                tmp_fa = tmp_dir / f"{gid}.fa"
                with gzip.open(gz_fa, "rb") as src, open(tmp_fa, "wb") as dst:
                    shutil.copyfileobj(src, dst)
                out_sub = tmp_dir / "out"
                cmd = [
                    tbprofiler_bin, "profile",
                    "--fasta", str(tmp_fa),
                    "--prefix", gid,
                    "--dir", str(out_sub),
                    "--threads", "1",
                ]
                subprocess.run(cmd, check=False, env=tb_env, cwd=str(tmp_dir), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
                cand = out_sub / "results" / f"{gid}.results.json"
                if cand.exists():
                    shutil.copy2(cand, res_json)
            finally:
                shutil.rmtree(tmp_dir, ignore_errors=True)
        tbprofiler_json_to_amr_tsv(res_json, out_tsv)

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, min(jobs, 14))) as ex:
        list(ex.map(_one, todo))


def _run_rev14_refit_and_predict(
    grm_bin: Path,
    refit_root: Path,
    species: str,
    scorable_ds: Sequence[str],
    t1_fasta_dir: Path,
    t1_gids_by_ds: Dict[str, List[str]],
    work_dir: Path,
) -> Dict[str, Dict[str, Dict[str, float]]]:
    """Fit rev14 saved models strictly on pre-cut root and score Block T1 FASTAs via `grm predict --models`."""
    models_dir = work_dir / "rev14_models"
    models_dir.mkdir(parents=True, exist_ok=True)
    missing_ds = [
        ds_id for ds_id in scorable_ds
        if not ((models_dir / f"{ds_id}.models.json").exists() and (refit_root / "species" / species / "results" / f"{ds_id}.json").exists())
    ]
    if missing_ds:
        subprocess.run(
            [
                str(grm_bin), "--data", str(refit_root),
                "learn", "--species", species,
                "--only", ",".join(missing_ds),
                "--force",
                "--save-models", str(models_dir),
            ],
            check=True,
        )

    preds: Dict[str, Dict[str, Dict[str, float]]] = {}

    # Predict in batches of 128 FASTAs to avoid ARG_MAX limits (only genomes labeled for `ds_id`).
    for ds_id in scorable_ds:
        rep_path = refit_root / "species" / species / "results" / f"{ds_id}.json"
        mod_path = models_dir / f"{ds_id}.models.json"
        if not rep_path.exists() or not mod_path.exists():
            continue
        t1_fastas = [
            t1_fasta_dir / f"{g}.fna.gz"
            for g in t1_gids_by_ds.get(ds_id, [])
            if (t1_fasta_dir / f"{g}.fna.gz").exists()
        ]
        if not t1_fastas:
            continue
        ds_map: Dict[str, Dict[str, float]] = collections.defaultdict(dict)
        for start in range(0, len(t1_fastas), 128):
            batch = t1_fastas[start : start + 128]
            out_jsonl = work_dir / f"pred_{ds_id}_{start}.jsonl"
            subprocess.run(
                [
                    str(grm_bin), "predict",
                    "--report", str(rep_path),
                    "--models", str(mod_path),
                    "--fasta", ",".join(str(p) for p in batch),
                    "--out", str(out_jsonl),
                ],
                check=True,
            )
            with open(out_jsonl, "rt", encoding="utf-8") as pf:
                for line in pf:
                    if not line.strip():
                        continue
                    row = json.loads(line)
                    lrn = str(row.get("learner", "")).lower()
                    raw_id = str(row.get("genome") or row.get("sample") or row.get("input") or "")
                    gid = Path(raw_id).name.replace(".fna.gz", "").replace(".fna", "")
                    score = row.get("score")
                    if score is None:
                        call = str(row.get("call") or "").strip().lower()
                        if call in ("resistant", "r"):
                            score = 1.0
                        elif call in ("susceptible", "s"):
                            score = 0.0
                        else:
                            continue
                    ds_map[lrn][gid] = float(score)
            out_jsonl.unlink(missing_ok=True)
        preds[ds_id] = dict(ds_map)
    return preds


DEFAULT_MIC_ARMS_V2: Tuple[str, ...] = (
    "released",
    "aft-amr",
    "amr-plus-k31-resid",
    "plate-clamped-sigma15-clip",
    "censoradmet-auglag",
    "oof-auglag-b1",
)
LEGACY_MIC_ARMS: Tuple[str, ...] = (
    "released",
    "aft-amr",
    "amr-plus-k31-resid",
    "plate-clamped-sigma15-clip",
    "censoradmet-auglag",
)


def _resolve_mic_arms(mic_arms: Optional[Sequence[str]] = None) -> Tuple[str, ...]:
    """Resolve requested `--exp-mic` arms fail-closed, rejecting unsupported reporting arms."""
    if not mic_arms:
        return DEFAULT_MIC_ARMS_V2
    cleaned: List[str] = []
    for raw in mic_arms:
        for tok in str(raw).split(","):
            name = tok.strip()
            if name and name not in cleaned:
                cleaned.append(name)
    if not cleaned:
        return DEFAULT_MIC_ARMS_V2
    unsupported = [a for a in cleaned if a not in SUPPORTED_BLOCK_T1_MIC_ARMS]
    if unsupported:
        raise ValueError(
            f"Unsupported --mic-arms for Block T1 reporting: {unsupported}; "
            f"supported arms are {sorted(SUPPORTED_BLOCK_T1_MIC_ARMS)}"
        )
    return tuple(cleaned)


def _mic_arms_accept_program_tables(arms: Sequence[str]) -> bool:
    """Return True iff at least one requested MIC arm accepts `--exp-mic-program-tables` in `src/learn/micplan.rs`."""
    return any(str(a).strip() in MIC_ARMS_ACCEPTING_PROGRAM_TABLES for a in arms)


def _build_native_mic_learn_cmd(
    grm_bin: Path,
    ch_root: Path,
    species: str,
    fold_path: Path,
    mic_out_dir: Path,
    resolved_arms: Sequence[str],
    groups_tsv: Path,
    amr_all_dir: Optional[Path] = None,
) -> List[str]:
    """Construct `grm learn --exp-mic` command, attaching `--exp-mic-program-tables` only when accepted."""
    arms_arg = ",".join(resolved_arms)
    cmd = [
        str(grm_bin), "--data", str(ch_root),
        "learn", "--species", species,
        "--fold-file", str(fold_path),
        "--fold-out", str(mic_out_dir),
        "--exp-mic", arms_arg,
    ]
    if _mic_arms_accept_program_tables(resolved_arms):
        if amr_all_dir is None:
            raise ValueError(
                "amr_all_dir is required when an AMR-program MIC arm is requested"
            )
        cmd.extend(["--exp-mic-program-tables", str(amr_all_dir)])
    cmd.extend([
        "--exp-mic-groups", str(groups_tsv),
        "--force",
    ])
    return cmd


def _run_native_rust_mic_t1(
    grm_bin: Path,
    refit_root: Path,
    species: str,
    scorable_ds: Sequence[str],
    train_samples_by_ds: Dict[str, List[Tuple[str, bool]]],
    train_mic_by_ds: Dict[str, Dict[str, Tuple[int, str]]],
    train_lineage_of: Dict[str, int],
    pairs_by_ds: Dict[str, List[cur.CuratedPair]],
    dedup_clean_gids: Set[str],
    fetched_ok: Set[str],
    train_fasta_dir: Path,
    t1_fasta_dir: Path,
    train_amr_dir: Path,
    t1_amr_dir: Path,
    work_dir: Path,
    *,
    mic_arms: Optional[Sequence[str]] = None,
) -> List[Dict[str, Any]]:
    """Run native audited Rust `grm learn --exp-mic --fold-file` on all scorable Block T1 MIC datasets."""
    eligible_mic_ds: List[Tuple[str, bool]] = []
    for ds_id in scorable_ds:
        tr_mics = train_mic_by_ds.get(ds_id, {})
        tr_ex = sum(1 for _, c in tr_mics.values() if c == "exact")
        t1_clean_mics = [
            p for p in pairs_by_ds[ds_id]
            if p.genome_id in fetched_ok and p.genome_id in dedup_clean_gids and p.mic_log2 is not None
        ]
        t1_ex = sum(1 for p in t1_clean_mics if p.mic_censor == "exact")
        if len(tr_mics) >= 100 and tr_ex >= 50 and len(t1_clean_mics) >= 25:
            is_primary_p3 = (len(t1_clean_mics) >= 100 and t1_ex >= 50)
            eligible_mic_ds.append((ds_id, is_primary_p3))

    if not eligible_mic_ds:
        return []

    resolved_arms = _resolve_mic_arms(mic_arms)
    requested_arms = set(resolved_arms)
    use_program_tables = _mic_arms_accept_program_tables(resolved_arms)

    # Run per-dataset (and chunk T1 if train+T1 > 4000) to strictly respect `src/matrix.rs::REVIEWED_COLUMNS = 4096`.
    # Copy real files (NOT symlinks!) because `src/analysis.rs::load_mic_program_block` explicitly refuses symlinks.
    # Clean any stale directory before repopulating, and skip populating entirely when no AMR-program arm is requested.
    amr_all: Optional[Path] = None
    amr_all_dir = work_dir / "mic_amr_all"
    if amr_all_dir.exists():
        shutil.rmtree(amr_all_dir)
    if use_program_tables:
        amr_all = amr_all_dir
        amr_all.mkdir(parents=True, exist_ok=True)
        for src_d in (train_amr_dir, t1_amr_dir):
            if src_d.exists():
                for p_tsv in sorted(src_d.glob("*.tsv")):
                    dst = amr_all / p_tsv.name
                    if not dst.exists():
                        shutil.copy2(p_tsv.resolve(), dst)

    orig_ds = json.loads((refit_root / "curated" / "datasets.json").read_text(encoding="utf-8"))
    orig_entries = orig_ds.get("datasets", orig_ds) if isinstance(orig_ds, dict) else orig_ds
    ds_entry_by_id = {d["id"]: d for d in orig_entries if isinstance(d, dict) and "id" in d}

    # Index pre-cut reported R/S phenotype lines by (ds_id, genome_id) for exact `cohort()` & `FoldFile::roles()` parity.
    precut_pheno_by_ds_gid: Dict[str, Dict[str, str]] = collections.defaultdict(dict)
    with open(refit_root / "curated" / "phenotypes.jsonl", "rt", encoding="utf-8") as src_p:
        for line in src_p:
            if not line.strip():
                continue
            r = json.loads(line)
            gid = cur.value_text(r.get("genome_id"))
            dr = cur.slug(cur.value_text(r.get("antibiotic")) or cur.value_text(r.get("drug")) or "")
            rep_call = (cur.value_text(r.get("reported")) or "").upper()
            if gid and dr and rep_call in ("R", "S"):
                precut_pheno_by_ds_gid[f"{species}__{dr}"][gid] = line

    mic_summaries: List[Dict[str, Any]] = []

    for ds_id, is_primary_p3 in eligible_mic_ds:
        drug_sl = ds_id.split("__", 1)[1]
        ds_pheno_map = precut_pheno_by_ds_gid.get(ds_id, {})
        tr_ids_all = [
            g for g, _ in train_samples_by_ds.get(ds_id, [])
            if g in ds_pheno_map and (train_fasta_dir / f"{g}.fna.gz").exists()
        ]
        t1_clean = [
            p for p in pairs_by_ds[ds_id]
            if p.genome_id in fetched_ok
            and p.genome_id in dedup_clean_gids
            and (t1_fasta_dir / f"{p.genome_id}.fna.gz").exists()
        ]
        if not tr_ids_all or not t1_clean:
            continue
        max_chunk = max(1, 4000 - len(tr_ids_all))

        all_tested: List[Dict[str, Any]] = []
        bp: Optional[int] = None
        sigma_aft = 1.0
        sigma_dual = 1.0
        sigma_oof_b1 = 1.0
        dual_clin_disagreements = 0
        oof_b1_clin_disagreements = 0
        oof_b1_grouping: Optional[Dict[str, Any]] = None

        for ch_idx, start in enumerate(range(0, len(t1_clean), max_chunk)):
            chunk_pairs = t1_clean[start : start + max_chunk]
            chunk_ids = [p.genome_id for p in chunk_pairs]
            ch_root = work_dir / f"mic_root_{ds_id}_c{ch_idx}"
            if ch_root.exists():
                shutil.rmtree(ch_root)
            fa_dir = ch_root / "fasta"
            sp_dir = ch_root / "species" / species
            cur_dir = ch_root / "curated"
            bvbrc_dir = ch_root / "bvbrc"
            mic_out_dir = ch_root / "mic_out"
            for d in (fa_dir, sp_dir, cur_dir, bvbrc_dir, mic_out_dir):
                d.mkdir(parents=True, exist_ok=True)
            # `src/analysis.rs::load_inputs` requires `bvbrc/genomes.jsonl` to exist (empty is valid).
            (bvbrc_dir / "genomes.jsonl").write_text("", encoding="utf-8")

            present_ids: List[str] = []
            for gid in tr_ids_all:
                src_fa = train_fasta_dir / f"{gid}.fna.gz"
                os.symlink(src_fa.resolve(), fa_dir / f"{gid}.fna.gz")
                present_ids.append(gid)
            for gid in chunk_ids:
                src_fa = t1_fasta_dir / f"{gid}.fna.gz"
                os.symlink(src_fa.resolve(), fa_dir / f"{gid}.fna.gz")
                present_ids.append(gid)
            (sp_dir / "genomes.txt").write_text("\n".join(present_ids) + "\n", encoding="utf-8")

            shutil.copy2(refit_root / "curated" / "drug_names.json", cur_dir / "drug_names.json")
            ds_entry = ds_entry_by_id.get(ds_id)
            if ds_entry is None:
                continue
            (cur_dir / "datasets.json").write_text(json.dumps([ds_entry], indent=2), encoding="utf-8")

            with open(cur_dir / "phenotypes.jsonl", "wt", encoding="utf-8") as pfh:
                for gid in tr_ids_all:
                    pfh.write(ds_pheno_map[gid])
                ab_name = str(ds_entry.get("antibiotic") or drug_sl.replace("_", " "))
                sp_name = str(ds_entry.get("species") or species.replace("_", " ").capitalize())
                censor_to_rust = {"exact": "Exact", "left": "AtMost", "right": "Above"}
                for p in chunk_pairs:
                    rec: Dict[str, Any] = {
                        "genome_id": p.genome_id,
                        "species": sp_name,
                        "antibiotic": ab_name,
                        "reported": p.label,
                        "conflict": False,
                        "mic": (
                            {"log2": int(p.mic_log2), "censor": censor_to_rust[p.mic_censor]}
                            if (p.mic_log2 is not None and p.mic_censor in censor_to_rust)
                            else None
                        ),
                        "mic_spread": 0,
                        "label": p.label,
                        "label_from_mic": False,
                        "methods": [],
                        "standards": [],
                        "n_records": 1,
                    }
                    pfh.write(json.dumps(rec) + "\n")

            subprocess.run([str(grm_bin), "--data", str(ch_root), "count", "--species", species, "--allow-missing-catalog"], check=True)
            subprocess.run([str(grm_bin), "--data", str(ch_root), "structure", "--species", species], check=True)
            subprocess.run([str(grm_bin), "--data", str(ch_root), "matrix", "--species", species], check=True)

            groups_tsv = ch_root / "train_groups.tsv"
            with open(groups_tsv, "wt", encoding="utf-8") as gfh:
                for gid in tr_ids_all:
                    gfh.write(f"{gid}\ttrain_lin_{train_lineage_of.get(gid, 0)}\n")
                for i, gid in enumerate(chunk_ids):
                    gfh.write(f"{gid}\tt1_singleton_{i}\n")

            test_ids_active = list(chunk_ids)
            unused_ids: List[str] = []
            copy_re = re.compile(r"tests genome\s+([^\s]+)\s+and trains on genome\s+([^\s,]+),\s+its k-mer-identical copy")
            for _attempt in range(32):
                if not test_ids_active:
                    break
                fold_doc = {
                    "format": "grm-fold-file-v1",
                    "dataset": ds_id,
                    "scheme": "block-t1-dedup-clean",
                    "test": [test_ids_active],
                    "train": tr_ids_all,
                    "unused": unused_ids,
                }
                fold_path = ch_root / "fold.json"
                fold_path.write_text(json.dumps(fold_doc), encoding="utf-8")

                mic_cmd = _build_native_mic_learn_cmd(
                    grm_bin,
                    ch_root,
                    species,
                    fold_path,
                    mic_out_dir,
                    resolved_arms,
                    groups_tsv,
                    amr_all,
                )
                proc = subprocess.run(
                    mic_cmd,
                    capture_output=True,
                    text=True,
                )
                if proc.returncode == 0:
                    break
                m_dup = copy_re.search(proc.stderr or "")
                if m_dup and m_dup.group(1) in test_ids_active:
                    dup_gid = m_dup.group(1)
                    test_ids_active.remove(dup_gid)
                    unused_ids.append(dup_gid)
                    continue
                raise RuntimeError(
                    f"grm learn --exp-mic failed for {ds_id} rc={proc.returncode}: {(proc.stderr or '')[-800:]}"
                )

            res_file = mic_out_dir / f"{ds_id}.block-t1-dedup-clean.mic.json"
            if not res_file.exists():
                cands = list(mic_out_dir.glob(f"{ds_id}*.mic.json"))
                if cands:
                    res_file = cands[0]
            if res_file.exists():
                mdoc = _json_loads_strict(res_file.read_text(encoding="utf-8"))
                folds = mdoc.get("folds", [])
                all_tested.extend(mdoc.get("tested", []))
                if folds:
                    f0 = folds[0]
                    if bp is None:
                        bp_obj = f0.get("breakpoint")
                        if isinstance(bp_obj, dict):
                            bp_val = bp_obj.get("r_above")
                            if bp_val is None:
                                bp_val = bp_obj.get("step")
                            if bp_val is not None:
                                bp = int(bp_val)
                        if isinstance(f0.get("aft_amr"), dict) and f0["aft_amr"].get("sigma"):
                            sigma_aft = float(f0["aft_amr"]["sigma"])
                        if isinstance(f0.get("plate_clamped_sigma15_clip"), dict) and f0["plate_clamped_sigma15_clip"].get("sigma"):
                            sigma_dual = float(f0["plate_clamped_sigma15_clip"]["sigma"])
                        if isinstance(f0.get("oof_auglag_b1"), dict) and f0["oof_auglag_b1"].get("sigma"):
                            sigma_oof_b1 = float(f0["oof_auglag_b1"]["sigma"])
                            if isinstance(f0["oof_auglag_b1"].get("oof_grouping"), dict):
                                oof_b1_grouping = dict(f0["oof_auglag_b1"]["oof_grouping"])
                    if isinstance(f0.get("plate_clamped_sigma15_clip"), dict):
                        dual_clin_disagreements += int(f0["plate_clamped_sigma15_clip"].get("clinical_disagreements_vs_latent", 0))
                    if isinstance(f0.get("oof_auglag_b1"), dict):
                        oof_b1_clin_disagreements += int(f0["oof_auglag_b1"].get("clinical_disagreements_vs_latent", 0))
            shutil.rmtree(ch_root, ignore_errors=True)

        if not all_tested:
            continue
        mic_entry = _summarize_mic_tested_rows(
            ds_id=ds_id,
            species=species,
            drug_sl=drug_sl,
            tested=all_tested,
            requested_arms=requested_arms,
            is_primary_p3_prespecified=is_primary_p3,
            bp=bp,
            sigma_aft=sigma_aft,
            sigma_dual=sigma_dual,
            sigma_oof_b1=sigma_oof_b1,
            dual_clin_disagreements=dual_clin_disagreements,
            oof_b1_clin_disagreements=oof_b1_clin_disagreements,
            oof_b1_grouping=oof_b1_grouping,
        )
        mic_summaries.append(mic_entry)

    return mic_summaries


def _has_valid_mic_prediction(
    row: Dict[str, Any],
    arm_field: str,
    *,
    latent_field: Optional[str] = None,
) -> bool:
    pred = row.get(arm_field)
    if pred is None or isinstance(pred, bool) or not isinstance(pred, (int, float, np.integer, np.floating)):
        return False
    if not math.isfinite(float(pred)):
        return False
    if latent_field is not None:
        lat = row.get(latent_field)
        if lat is not None:
            if isinstance(lat, bool) or not isinstance(lat, (int, float, np.integer, np.floating)):
                return False
            if not math.isfinite(float(lat)):
                return False
    return True


def _summarize_mic_tested_rows(
    *,
    ds_id: str,
    species: str,
    drug_sl: str,
    tested: Sequence[Dict[str, Any]],
    requested_arms: Set[str],
    is_primary_p3_prespecified: bool,
    bp: Optional[int],
    sigma_aft: float = 1.0,
    sigma_dual: float = 1.0,
    sigma_oof_b1: float = 1.0,
    dual_clin_disagreements: int = 0,
    oof_b1_clin_disagreements: int = 0,
    oof_b1_grouping: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Score MIC tested rows on strictly matched paired observations for P3 eligibility."""
    primary_arm_slug: Optional[str] = None
    primary_arm_field: Optional[str] = None
    primary_latent_field: Optional[str] = None
    has_any_oof_b1 = any(
        _has_valid_mic_prediction(row, "oof_auglag_b1", latent_field="oof_auglag_b1_latent")
        for row in tested
    )
    if "oof-auglag-b1" in requested_arms and (has_any_oof_b1 or "plate-clamped-sigma15-clip" not in requested_arms):
        primary_arm_slug = "oof-auglag-b1"
        primary_arm_field = "oof_auglag_b1"
        primary_latent_field = "oof_auglag_b1_latent"
    elif "plate-clamped-sigma15-clip" in requested_arms:
        primary_arm_slug = "plate-clamped-sigma15-clip"
        primary_arm_field = "plate_clamped_sigma15_clip"
        primary_latent_field = "plate_clamped_sigma15_latent"

    if "released" in requested_arms and primary_arm_field is not None:
        paired_rows = [
            row
            for row in tested
            if _has_valid_mic_prediction(row, "released")
            and _has_valid_mic_prediction(row, primary_arm_field, latent_field=primary_latent_field)
        ]
    elif "released" in requested_arms:
        paired_rows = [row for row in tested if _has_valid_mic_prediction(row, "released")]
    elif primary_arm_field is not None:
        paired_rows = [
            row
            for row in tested
            if _has_valid_mic_prediction(row, primary_arm_field, latent_field=primary_latent_field)
        ]
    else:
        paired_rows = list(tested)

    scored_arms: Dict[str, Any] = {
        "median": agg.score_mic_predictions(tested, "median", sigma=1.0, breakpoint_step=bp),
    }
    if "released" in requested_arms:
        scored_arms["released"] = agg.score_mic_predictions(paired_rows, "released", sigma=1.0, breakpoint_step=bp)
    if "aft-amr" in requested_arms:
        scored_arms["aft_amr"] = agg.score_mic_predictions(tested, "aft_amr", sigma=sigma_aft, breakpoint_step=bp)
    if "amr-plus-k31-resid" in requested_arms:
        scored_arms["amr_plus_k31_resid"] = agg.score_mic_predictions(tested, "amr_plus_k31_resid", sigma=sigma_aft, breakpoint_step=bp)
    if "plate-clamped-sigma15-clip" in requested_arms:
        dual_rows = paired_rows if primary_arm_slug == "plate-clamped-sigma15-clip" else tested
        scored_arms["plate_clamped_sigma15_clip"] = agg.score_mic_predictions(
            dual_rows,
            "plate_clamped_sigma15_clip",
            latent_field="plate_clamped_sigma15_latent",
            sigma=sigma_dual,
            breakpoint_step=bp,
        )
    if "censoradmet-auglag" in requested_arms:
        scored_arms["censoradmet_auglag"] = agg.score_mic_predictions(tested, "censoradmet_auglag", sigma=1.0, breakpoint_step=bp)
    if "oof-auglag-b1" in requested_arms:
        oof_rows = paired_rows if primary_arm_slug == "oof-auglag-b1" else tested
        scored_arms["oof_auglag_b1"] = agg.score_mic_predictions(
            oof_rows,
            "oof_auglag_b1",
            latent_field="oof_auglag_b1_latent",
            sigma=sigma_oof_b1,
            breakpoint_step=bp,
        )

    n_paired_mic = len(paired_rows)
    n_paired_exact = sum(1 for t in paired_rows if str(t.get("censor", "")).lower() == "exact")
    rel_arm = scored_arms.get("released")
    prim_arm = scored_arms.get(primary_arm_field) if primary_arm_field else None
    arms_matched = bool(
        rel_arm is not None
        and prim_arm is not None
        and rel_arm.get("n_mic") == n_paired_mic
        and prim_arm.get("n_mic") == n_paired_mic
        and rel_arm.get("n_exact") == n_paired_exact
        and prim_arm.get("n_exact") == n_paired_exact
        and rel_arm.get("n_ca") == n_paired_mic
        and prim_arm.get("n_ca") == n_paired_mic
        and rel_arm.get("n_nll") == n_paired_mic
        and prim_arm.get("n_nll") == n_paired_mic
        and math.isfinite(float(rel_arm.get("interval_nll", float("nan"))))
        and math.isfinite(float(prim_arm.get("interval_nll", float("nan"))))
        and math.isfinite(float(rel_arm.get("ca", float("nan"))))
        and math.isfinite(float(prim_arm.get("ca", float("nan"))))
        and math.isfinite(float(rel_arm.get("ea_exact", float("nan"))))
        and math.isfinite(float(prim_arm.get("ea_exact", float("nan"))))
    )
    is_primary_p3_actual = bool(
        is_primary_p3_prespecified
        and bp is not None
        and arms_matched
        and n_paired_mic >= 100
        and n_paired_exact >= 50
    )
    mic_excluded_reason: Optional[str] = None
    if not is_primary_p3_actual:
        if not is_primary_p3_prespecified:
            mic_excluded_reason = "not_prespecified_primary_p3"
        elif bp is None:
            mic_excluded_reason = "missing_breakpoint"
        elif n_paired_mic < 100 or n_paired_exact < 50:
            mic_excluded_reason = "below_p3_sample_floor"
        else:
            mic_excluded_reason = "unpaired_or_missing_arm_predictions"
    mic_entry: Dict[str, Any] = {
        "dataset": ds_id,
        "species": species,
        "drug": drug_sl,
        "primary_arm": primary_arm_field,
        "primary_p3_eligible": is_primary_p3_actual,
        "excluded_reason": mic_excluded_reason,
        "n_test_mic": n_paired_mic,
        "n_test_exact": n_paired_exact,
        "n_paired_mic": n_paired_mic,
        "n_paired_exact": n_paired_exact,
        "n_test_mic_raw": len(tested),
        "breakpoint_r_above": bp,
        "dual_head_clinical_disagreements": dual_clin_disagreements,
        "arms": scored_arms,
    }
    if "oof-auglag-b1" in requested_arms:
        mic_entry["oof_auglag_b1_sigma"] = sigma_oof_b1
        mic_entry["oof_auglag_b1_clinical_disagreements"] = oof_b1_clin_disagreements
        if oof_b1_grouping is not None:
            mic_entry["oof_auglag_b1_grouping"] = oof_b1_grouping
    return mic_entry


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Area 4B Block T1 per-species frozen evaluation runner")
    ap.add_argument("--species", required=True)
    ap.add_argument("--grm-bin", required=True)
    ap.add_argument("--refit-root", required=True)
    ap.add_argument("--train-amr-dir", default=None)
    ap.add_argument("--later-records", required=True)
    ap.add_argument("--later-genomes", default=None)
    ap.add_argument(
        "--outside-study-candidates",
        "--outside-study-pairs",
        dest="outside_study_candidates",
        default=None,
        help="Path to outside-study candidates.tsv(.gz) or pairs.tsv(.gz) for first/second-look stratification (fail-closed schema check)",
    )
    ap.add_argument(
        "--outside-study-schema",
        default="auto",
        choices=("auto", "candidates", "pairs"),
        help="Enforce a specific outside-study table schema ('candidates', 'pairs', or 'auto')",
    )
    ap.add_argument("--dedup-thresholds", required=True)
    ap.add_argument(
        "--frozen-commit-sha",
        default=None,
        help="Optional expected 40-hex lowercase git commit SHA pinned into report and Step-8 provenance",
    )
    ap.add_argument(
        "--allow-step8-cache",
        action="store_true",
        help="Opt-in reuse of provenance-verified step8_datasets_cache.json (disabled unconditionally by default)",
    )
    ap.add_argument(
        "--strict-hygiene-edge-spike",
        action="store_true",
        help="Treat plate-edge MIC pile-ups >=50%% as blocking failures in pre-unseal data hygiene gate",
    )
    ap.add_argument("--amrkit-tar", default=None)
    ap.add_argument("--amrfinder-bin", default=None)
    ap.add_argument("--amrfinder-db", default=None)
    ap.add_argument("--tbprofiler-bin", default=None, help="Pinned TB-Profiler 6.6.3 binary (for M. tuberculosis)")
    ap.add_argument("--train-tbprofiler-dir", default=None, help="Pre-cut TB-Profiler *.results.json dir")
    ap.add_argument("--vivli-priors-tsv", default=None)
    ap.add_argument("--t1-fasta-dir", default=None, help="Optional pre-fetched T1 FASTA dir")
    ap.add_argument("--t1-amr-dir", default=None, help="Optional pre-computed T1 AMRFinderPlus TSV dir")
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--ds-workers", type=int, default=8, help="Parallel dataset workers for Step 8 multi-block L2")
    ap.add_argument(
        "--include-legacy-blocks34",
        action="store_true",
        help="Opt-in inclusion of retired legacy Blocks 3 & 4 for backward reproducibility",
    )
    ap.add_argument(
        "--disable-block2-1se-guard",
        action="store_true",
        help="Opt-in legacy unguarded Block 2 admission (default: Area 4B-v2 1-SE inner-CV guard)",
    )
    ap.add_argument(
        "--disable-selective-triage",
        action="store_true",
        help="Disable live Wave 12B/13B Zero-Clone + LOCKED_M + sigma_GP selective triage suite",
    )
    ap.add_argument(
        "--mic-arms",
        default=None,
        help=(
            "Comma-separated `--exp-mic` arms to evaluate "
            "(default: Area 4B-v2 `oof-auglag-b1` plus legacy comparison arms)"
        ),
    )
    ap.add_argument("--allow-synthetic-hashes", action="store_true")
    args = ap.parse_args(argv)
    run_species_pipeline(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
