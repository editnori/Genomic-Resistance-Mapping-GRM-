"""Unified scoring core (`grm-bench-result-v1`) and zero-ID hygiene validator.

Implements (using Python stdlib + numpy only; zero scipy dependency):
- Exact Clopper-Pearson 95% CIs (Lentz continued-fraction regularized incomplete
  beta + 64-step bisection), capped at n <= 10,000,000 (largest observed
  absolute error 2.875e-12 [2.874604306434e-12] vs 60-digit Decimal reference
  at n = 10,000,000 across 1,095 measured k values -- 95-point grid + 1,000
  seeded random k values with seed 20261204 -- worst at k = 4,472,495, lo
  bound, via scripts/bench/measure_stat_caps.py; this is the largest error on
  the 1,095 measured k values and is NOT a bound over every k; refuses
  n > 10,000,000 with a single-line ValueError).
- Wilson 95% CIs (matching scripts/c9-pick/score.py).
- Exact two-sided McNemar p-values on paired discordance counts
  (tool_only_right vs learner_only_right): exact integer math.comb for
  m <= 1,000 and O(1)-memory log-space ratio sum for 1,000 < m <= 100,000
  (measured max absolute error 2.441e-10 over all 50,001 k values at m = 100,000,
  worst at k = 49,980, via scripts/bench/measure_stat_caps.py; refuses
  m > 100,000 with a single-line ValueError).
- Worst-case and best-case sensitivity, specificity, VME, ME, and balanced
  accuracy bounds under `no_call + failure` (and all uncalled categories).
- Pairwise common-support comparison on identical called isolates requiring
  >= 25 R and >= 25 S, alongside full-denominator coverage across all 4 tiers.
- Side-by-side dual readings for datasets marked M (`all_scored` and
  `without_i_records`, no refit) per docs/assumption-plan-corrections.md,
  resolved and verified against the committed 274-dataset M-mark registry
  (refusing any explicit `in_m` that differs from the committed table with
  `ValueError`, and stopping on datasets outside the 274 unless the caller
  states an explicit boolean `in_m`).
- Strict separation of support tiers (`supported_primary` only in primary
  medians; `supported_ungraded` and `proxy_class` reported separately;
  `unsupported` counted in coverage denominator only and NEVER mapped to S).
- 4,000-draw deterministic SHA-256 species-clustered bootstrap (warning below
  20 species based on measured synthetic coverage) and lineage-clustered
  bootstrap (recording valid_draw_count / total_draws and omitting intervals
  below the 95% floor of 3,800 of 4,000 valid draws).
- Literal-token zero-ID hygiene validation across the six tested ID shapes
  (letters with hyphens, letters with underscores, pure numeric, dot-separated
  numeric, plain alphanumeric, and punctuation-bearing tokens) and tested
  delimited contexts (standalone, trailing dot, file extension, numeric ending,
  between dots, hyphenated, and underscored, alongside scripts/c7-outside/scan.py),
  strict recursive schema allow-lists, and banned sequence/accession patterns.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import re
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

from scripts.bench.pretrained import ProjectedEndpoint
from scripts.bench.protocol import (
    AdapterSpec,
    BenchError,
    EVALUATION_REVISION,
    MODE_PRETRAINED,
    MODE_TRAINABLE,
    RESULT_FORMAT,
    TIER_PROXY_CLASS,
    TIER_SUPPORTED_PRIMARY,
    TIER_SUPPORTED_UNGRADED,
    TIER_UNSUPPORTED,
    canonical_json_bytes,
    holds_listed_id,
    reject_caller_pin_date_overrides,
    require,
    resolve_dataset_in_m,
    validate_time_provenance,
)

SCRIPTS_DIR = Path(__file__).resolve().parent.parent
SCAN_PY = SCRIPTS_DIR / "c7-outside" / "scan.py"

MIN_CLASS = 25
Z_95 = 1.959963984540054
CLOPPER_PEARSON_MAX_N = 10_000_000
CLOPPER_PEARSON_CAP_MEASURED_K_COUNT = 1095
CLOPPER_PEARSON_CAP_MEASURED_MAX_ERR = 2.875e-12
CLOPPER_PEARSON_CAP_MEASURED_MAX_ERR_12 = "2.874604306434e-12"
MCNEMAR_MAX_DISCORDANT = 100_000
MCNEMAR_CAP_MEASURED_MAX_ERR = 2.441e-10
BOOTSTRAP_RESAMPLES = 4000
BOOTSTRAP_LO_INDEX = 100   # 101st of 4,000 (0-based)
BOOTSTRAP_HI_INDEX = 3899  # 3,900th of 4,000 (0-based)
MIN_VALID_RESAMPLE_FRACTION = 0.95
MIN_VALID_RESAMPLES = 3800  # 95% of 4,000 draws
MIN_SPECIES_UNWARNED = 20

# General literal identifier token rule plus numeric dot-token rule matching scan.py
LITERAL_ID_TOKEN = re.compile(r"[A-Za-z0-9_.-]+")
ID_SEGMENT_RE = re.compile(r"[^_.-]+")
GENOME_ID_TOKEN = re.compile(r"(?<![\w.])\d+\.\d+(?!\d)")

# Banned patterns for zero-ID / zero-sequence hygiene
BANNED_PATTERNS = (
    ("nucleotide_run", re.compile(r"(?i)[acgt]{20,}")),
    ("bioproject_accession", re.compile(r"\bPRJ[A-Z]{1,2}\d+")),
    ("biosample_accession", re.compile(r"\bSAM[NED][A-Z]?\d+")),
    ("assembly_accession", re.compile(r"\bGC[AF]_\d+")),
    ("sra_accession", re.compile(r"\b[SE]R[RSX]\d{5,}")),
)

# Forbidden keys anywhere inside grm-bench-result-v1
FORBIDDEN_KEYS = frozenset({
    "genome_id",
    "genome_ids",
    "samples",
    "sample_ids",
    "sid",
    "predictions",
    "scores",
    "raw_features",
    "features",
    "kmers",
    "weights",
    "wall_s",
    "cpu_s",
    "peak_rss_kb",
    "peak_kb",
    "oof_scratch_path",
    "fasta_path",
    "i_record_genome_ids",
})

RESULT_TOP_KEYS = frozenset({
    "format",
    "evaluation_revision",
    "tool",
    "display_name",
    "mode",
    "comparison_kind",
    "reading",
    "split_scheme",
    "selection_role",
    "time_provenance",
    "bootstrap_cluster_unit",
    "bootstrap_resamples",
    "min_class",
    "software_pin",
    "database_pin",
    "i_handling",
    "genotype_to_drug_rule",
    "adapter_hashes",
    "full_denominator_coverage",
    "summary_primary",
    "summary_ungraded",
    "summary_proxy_class",
    "endpoints",
})


def _load_scan() -> Any:
    spec = importlib.util.spec_from_file_location("bench_c7_scan", SCAN_PY)
    if spec is None or spec.loader is None:
        raise BenchError(f"cannot load {SCAN_PY}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _r12(x: float | None) -> float | None:
    if x is None:
        return None
    val = round(float(x), 12)
    return 0.0 if val == 0.0 else val


# ------------------------------------------------------------------ exact Clopper-Pearson & Wilson


def wilson_ci(k: int, n: int, z: float = Z_95) -> tuple[float | None, float | None]:
    """Wilson score 95% CI for binomial proportion k / n."""
    if n <= 0:
        return None, None
    require(0 <= k <= n, f"wilson_ci: invalid k={k}, n={n}")
    p = k / n
    z2 = z * z
    d = 1.0 + z2 / n
    c = (p + z2 / (2.0 * n)) / d
    h = z * math.sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n)) / d
    return _r12(max(0.0, c - h)), _r12(min(1.0, c + h))


def _betacf(a: float, b: float, x: float) -> float:
    """Modified Lentz continued fraction for regularized incomplete beta I_x(a, b)."""
    max_iter = 400
    eps = 3.0e-15
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def regularized_incomplete_beta(x: float, a: float, b: float) -> float:
    """Compute regularized incomplete beta function I_x(a, b) in [0, 1]."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    ln_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = math.exp(ln_bt) if ln_bt > -745.0 else 0.0
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _beta_ppf(q: float, a: float, b: float) -> float:
    """Inverse of regularized incomplete beta I_x(a, b) = q via 64-step bisection."""
    if q <= 0.0:
        return 0.0
    if q >= 1.0:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        if regularized_incomplete_beta(mid, a, b) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float | None, float | None]:
    """Exact Clopper-Pearson (1 - alpha) CI for binomial proportion k / n.

    Tested upper cap: n <= CLOPPER_PEARSON_MAX_N (10,000,000).
    Largest observed absolute error at n = 10,000,000 against a 60-digit
    Decimal reference across 1,095 measured k values (95-point deterministic
    grid + 1,000 seeded random k values, seed 20261204): 2.875e-12
    (2.874604306434e-12 at k = 4,472,495, lo bound; no bound inversion,
    lo <= k/n <= hi across measured k; largest error on the 1,095 measured k
    values, NOT a bound over every k). Refuses n > 10,000,000 with a
    single-line ValueError.
    """
    if isinstance(k, bool) or isinstance(n, bool) or not isinstance(k, int) or not isinstance(n, int):
        raise ValueError(f"clopper_pearson_ci requires integer k and n, got k={k!r}, n={n!r}")
    if n < 0:
        raise ValueError(f"clopper_pearson_ci: n must be non-negative, got {n}")
    if n == 0:
        return None, None
    if n > CLOPPER_PEARSON_MAX_N:
        raise ValueError(f"clopper_pearson_ci: n={n} exceeds tested cap {CLOPPER_PEARSON_MAX_N}")
    if k < 0 or k > n:
        raise ValueError(f"clopper_pearson_ci: invalid k={k}, n={n}")
    half = alpha / 2.0
    lo = 0.0 if k == 0 else _beta_ppf(half, float(k), float(n - k + 1))
    hi = 1.0 if k == n else _beta_ppf(1.0 - half, float(k + 1), float(n - k))
    return _r12(max(0.0, lo)), _r12(min(1.0, hi))


# ------------------------------------------------------------------ exact McNemar test


def mcnemar_exact_p(tool_only_right: int, learner_only_right: int) -> float:
    """Exact two-sided McNemar test p-value from discordant pair counts (b, c).

    Uses exact integer math.comb for m = b + c <= 1,000 and an O(1)-memory
    log-space ratio recurrence for 1,000 < m <= MCNEMAR_MAX_DISCORDANT (100,000).
    Measured max absolute error over all 50,001 k values at m = 100,000 against
    an exact big-integer binomial sum: 2.441e-10 at k = 49,980
    (scripts/bench/measure_stat_caps.py; zero list allocation).
    Refuses m > 100,000 with a single-line ValueError.
    """
    if (
        isinstance(tool_only_right, bool)
        or isinstance(learner_only_right, bool)
        or not isinstance(tool_only_right, int)
        or not isinstance(learner_only_right, int)
    ):
        raise ValueError("mcnemar_exact_p requires integer counts")
    if tool_only_right < 0 or learner_only_right < 0:
        raise ValueError("mcnemar_exact_p counts must be non-negative")
    m = tool_only_right + learner_only_right
    if m > MCNEMAR_MAX_DISCORDANT:
        raise ValueError(
            f"mcnemar_exact_p: discordant count m={m} exceeds tested cap {MCNEMAR_MAX_DISCORDANT}"
        )
    if m == 0:
        return 1.0
    k = min(tool_only_right, learner_only_right)
    if m <= 1000:
        numer = sum(math.comb(m, i) for i in range(k + 1))
        p = math.ldexp(float(numer), 1 - m)
        return _r12(min(1.0, p)) or 0.0
    # O(1)-memory log-space mode term + downward binomial ratio sum for 1,000 < m <= 100,000
    log_pk = (
        math.lgamma(m + 1)
        - math.lgamma(k + 1)
        - math.lgamma(m - k + 1)
        - m * math.log(2.0)
    )
    if log_pk < -745.0:
        return 0.0
    pk = math.exp(log_pk)
    ratio_sum = 1.0
    cur = 1.0
    for i in range(k, 0, -1):
        cur *= i / (m - i + 1)
        ratio_sum += cur
        if cur < 1.0e-18 * ratio_sum:
            break
    return _r12(min(1.0, 2.0 * pk * ratio_sum)) or 0.0


# ------------------------------------------------------------------ rates and bounds


def rate_with_cis(k: int, n: int) -> dict[str, Any]:
    val = _r12(k / n) if n > 0 else None
    cp_lo, cp_hi = clopper_pearson_ci(k, n)
    w_lo, w_hi = wilson_ci(k, n)
    return {
        "count": int(k),
        "denom": int(n),
        "value": val,
        "clopper_pearson_lo": cp_lo,
        "clopper_pearson_hi": cp_hi,
        "wilson_lo": w_lo,
        "wilson_hi": w_hi,
    }


def bounds_under_uncalled(
    tp: int,
    fp: int,
    tn: int,
    fn: int,
    uncalled_r: int,
    uncalled_s: int,
) -> dict[str, float | None]:
    """Worst-case and best-case sensitivity, specificity, VME, ME, and balanced accuracy bounds."""
    denom_r = tp + fn + uncalled_r
    denom_s = tn + fp + uncalled_s
    sens_worst = _r12(tp / denom_r) if denom_r > 0 else None
    sens_best = _r12((tp + uncalled_r) / denom_r) if denom_r > 0 else None
    spec_worst = _r12(tn / denom_s) if denom_s > 0 else None
    spec_best = _r12((tn + uncalled_s) / denom_s) if denom_s > 0 else None
    vme_best = _r12(fn / denom_r) if denom_r > 0 else None
    vme_worst = _r12((fn + uncalled_r) / denom_r) if denom_r > 0 else None
    me_best = _r12(fp / denom_s) if denom_s > 0 else None
    me_worst = _r12((fp + uncalled_s) / denom_s) if denom_s > 0 else None
    ba_worst = _r12(0.5 * (sens_worst + spec_worst)) if (sens_worst is not None and spec_worst is not None) else None
    ba_best = _r12(0.5 * (sens_best + spec_best)) if (sens_best is not None and spec_best is not None) else None
    return {
        "denom_r": int(denom_r),
        "denom_s": int(denom_s),
        "sensitivity_worst": sens_worst,
        "sensitivity_best": sens_best,
        "specificity_worst": spec_worst,
        "specificity_best": spec_best,
        "vme_best": vme_best,
        "vme_worst": vme_worst,
        "me_best": me_best,
        "me_worst": me_worst,
        "balanced_accuracy_worst": ba_worst,
        "balanced_accuracy_best": ba_best,
    }


def compute_binary_metrics(tp: int, fp: int, tn: int, fn: int, loss_sum: float | None = None) -> dict[str, Any]:
    called_r = tp + fn
    called_s = tn + fp
    called_n = called_r + called_s
    sens = rate_with_cis(tp, called_r)
    spec = rate_with_cis(tn, called_s)
    vme = rate_with_cis(fn, called_r)
    me = rate_with_cis(fp, called_s)
    ba = (
        _r12(0.5 * (sens["value"] + spec["value"]))
        if (sens["value"] is not None and spec["value"] is not None)
        else None
    )
    out: dict[str, Any] = {
        "called_n": int(called_n),
        "called_r": int(called_r),
        "called_s": int(called_s),
        "tp": int(tp),
        "fp": int(fp),
        "tn": int(tn),
        "fn": int(fn),
        "sensitivity": sens,
        "specificity": spec,
        "balanced_accuracy": ba,
        "vme": vme,
        "me": me,
    }
    if loss_sum is not None and called_n > 0:
        out["log_loss"] = _r12(loss_sum / called_n)
    return out


# ------------------------------------------------------------------ deterministic SHA-256 bootstraps


def sha256_seed_int(seed_key: str) -> int:
    digest = hashlib.sha256(seed_key.encode("utf-8")).digest()
    return int.from_bytes(digest[:8], "little")


def _percentile_95_indices(n: int) -> tuple[int, int]:
    """Return 0-based (lo, hi) 95% percentile indices (100, 3899 at n=4,000)."""
    if n == BOOTSTRAP_RESAMPLES:
        return BOOTSTRAP_LO_INDEX, BOOTSTRAP_HI_INDEX
    lo_idx = round(0.025 * (n - 1))
    return lo_idx, n - 1 - lo_idx


def min_valid_draws_for(n_resamples: int) -> int:
    """Minimum valid draws required to print a lineage bootstrap interval (95%, 3,800 of 4,000)."""
    if n_resamples == BOOTSTRAP_RESAMPLES:
        return MIN_VALID_RESAMPLES
    return math.ceil(MIN_VALID_RESAMPLE_FRACTION * n_resamples)


def species_cluster_bootstrap(
    values_by_species: dict[str, list[float]],
    seed_key: str,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
) -> dict[str, Any]:
    """Species-clustered bootstrap (default 4,000 draws, deterministic SHA-256 seed).

    Resamples sorted species with replacement, pools all eligible endpoint values
    of each drawn species, and returns 95% percentile intervals (101st and 3,900th
    sorted draws at 4,000 resamples). Sets `coarse_cluster_warning: True` below
    MIN_SPECIES_UNWARNED (20 species) where empirical 200-case synthetic coverage
    falls short of nominal 95%.
    """
    sp_keys = sorted(k for k, vals in values_by_species.items() if vals)
    n_species = len(sp_keys)
    all_vals = [float(x) for k in sp_keys for x in values_by_species[k]]
    if not all_vals:
        return {
            "cluster_unit": "species",
            "n_clusters": 0,
            "n_endpoints": 0,
            "resamples": n_resamples,
            "seed_sha256_prefix": hashlib.sha256(seed_key.encode("utf-8")).hexdigest()[:16],
            "median": None,
            "median_ci_lo": None,
            "median_ci_hi": None,
            "mean": None,
            "mean_ci_lo": None,
            "mean_ci_hi": None,
            "coarse_cluster_warning": True,
        }

    pt_med = _r12(float(np.median(all_vals)))
    pt_mean = _r12(float(np.mean(all_vals)))
    if n_species < 2:
        return {
            "cluster_unit": "species",
            "n_clusters": n_species,
            "n_endpoints": len(all_vals),
            "resamples": n_resamples,
            "seed_sha256_prefix": hashlib.sha256(seed_key.encode("utf-8")).hexdigest()[:16],
            "median": pt_med,
            "median_ci_lo": None,
            "median_ci_hi": None,
            "mean": pt_mean,
            "mean_ci_lo": None,
            "mean_ci_hi": None,
            "coarse_cluster_warning": True,
        }

    arrays = [np.asarray(values_by_species[k], dtype=np.float64) for k in sp_keys]
    rng = np.random.default_rng(sha256_seed_int(seed_key))
    draws = rng.integers(0, n_species, size=(n_resamples, n_species))
    if len({a.shape[0] for a in arrays}) == 1:
        mat = np.stack(arrays, axis=0)
        samples = mat[draws].reshape(n_resamples, -1)
        meds = np.median(samples, axis=1)
        means = np.mean(samples, axis=1)
    else:
        meds = np.empty(n_resamples, dtype=np.float64)
        means = np.empty(n_resamples, dtype=np.float64)
        for b in range(n_resamples):
            sample = np.concatenate([arrays[int(i)] for i in draws[b]])
            meds[b] = float(np.median(sample))
            means[b] = float(np.mean(sample))
    meds.sort()
    means.sort()
    lo_idx, hi_idx = _percentile_95_indices(n_resamples)
    return {
        "cluster_unit": "species",
        "n_clusters": n_species,
        "n_endpoints": len(all_vals),
        "resamples": n_resamples,
        "seed_sha256_prefix": hashlib.sha256(seed_key.encode("utf-8")).hexdigest()[:16],
        "median": pt_med,
        "median_ci_lo": _r12(float(meds[lo_idx])),
        "median_ci_hi": _r12(float(meds[hi_idx])),
        "mean": pt_mean,
        "mean_ci_lo": _r12(float(means[lo_idx])),
        "mean_ci_hi": _r12(float(means[hi_idx])),
        "coarse_cluster_warning": n_species < MIN_SPECIES_UNWARNED,
    }


def join_lineage_groups(endpoints: list[ProjectedEndpoint]) -> tuple[dict[str, int], int]:
    """Union-find lineage clusters across endpoints, numbered by smallest genome_id.

    Mirrors scripts/tbprofiler-comparison/record.py::lineage_groups.
    Genomes with None lineage form singleton groups.
    """
    parent: dict[str, str] = {}

    def find(a: str) -> str:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for ep in endpoints:
        first_in_lin: dict[tuple[str, str], str] = {}
        for gid, lin in zip(ep.genome_ids, ep.lineages):
            parent.setdefault(gid, gid)
            if lin is None:
                continue
            lkey = (ep.species_slug, str(lin))
            if lkey in first_in_lin:
                ra, rb = find(first_in_lin[lkey]), find(gid)
                if ra != rb:
                    parent[max(ra, rb)] = min(ra, rb)
            else:
                first_in_lin[lkey] = gid
    roots = sorted({find(g) for g in parent})
    idx = {r: i for i, r in enumerate(roots)}
    return {g: idx[find(g)] for g in parent}, len(roots)


def _interval_from_valid(
    values: list[float | None],
    total_draws: int | None = None,
) -> tuple[float | None, float | None, int]:
    """Return 95% interval from valid draws, or (None, None, nv) below the 95% valid-draw floor."""
    n_total = len(values) if total_draws is None else total_draws
    floor = min_valid_draws_for(n_total)
    valid = sorted(x for x in values if x is not None)
    nv = len(valid)
    if nv < floor:
        return None, None, nv
    lo_idx, hi_idx = _percentile_95_indices(nv)
    return _r12(valid[lo_idx]), _r12(valid[hi_idx]), nv


def _is_pairwise_eligible(
    ep: ProjectedEndpoint,
    ccalls: tuple[str, ...],
    min_class: int = MIN_CLASS,
) -> bool:
    """Return True iff `ep` meets the pairwise common-support floor against `ccalls`."""
    if ep.support_tier == TIER_UNSUPPORTED:
        return False
    p_r = 0
    p_s = 0
    for y, tc, lc in zip(ep.truth, ep.calls, ccalls):
        if tc not in ("R", "S") or lc not in ("R", "S"):
            continue
        if y:
            p_r += 1
        else:
            p_s += 1
    return p_r >= min_class and p_s >= min_class and p_r > 0 and p_s > 0


def _draw_lineage_weights(n_groups: int, seed_key: str, n_resamples: int) -> np.ndarray:
    """Draw deterministic (n_resamples, n_groups) multinomial cluster weight matrix."""
    rng = np.random.default_rng(sha256_seed_int(seed_key))
    # Pre-draw (n_resamples, n_groups) multinomial weight matrix W where each row sums to n_groups.
    draws = rng.integers(0, n_groups, size=(n_resamples, n_groups))
    weights = np.zeros((n_resamples, n_groups), dtype=np.float64)
    row_ids = np.repeat(np.arange(n_resamples), n_groups)
    np.add.at(weights, (row_ids, draws.ravel()), 1.0)
    return weights


def lineage_cluster_bootstrap(
    endpoints: list[ProjectedEndpoint],
    seed_key: str,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
    *,
    min_class: int = MIN_CLASS,
    comparator_eligible_datasets: dict[str, set[str]] | None = None,
) -> dict[str, Any]:
    """Lineage-cluster bootstrap (4,000 draws, deterministic SHA-256 seed) for single-species tools.

    Resamples joined lineage clusters with replacement across all passed endpoints
    and computes per-endpoint and across-endpoint median 95% CIs for sensitivity,
    specificity, balanced accuracy, VME, ME, and comparator BA differences.
    For each comparator, only endpoints whose pairwise reading is eligible enter
    that comparator's lineage-cluster bootstrap (using `comparator_eligible_datasets`
    when provided, or `min_class` on common-called isolates otherwise), and
    comparators with zero eligible endpoints omit any interval.
    Records `valid_draw_count` and `total_draws` and omits intervals when
    `valid_draw_count < min_valid_draws` (3,800 of 4,000 = 95%).
    """
    min_valid = min_valid_draws_for(n_resamples)
    if not endpoints:
        return {
            "cluster_unit": "lineage",
            "n_clusters": 0,
            "n_endpoints": 0,
            "resamples": n_resamples,
            "total_draws": n_resamples,
            "min_valid_draws": min_valid,
            "seed_sha256_prefix": hashlib.sha256(seed_key.encode("utf-8")).hexdigest()[:16],
            "per_endpoint": {},
            "median_metrics": {},
            "median_comparator_diffs": {},
        }

    group_of, n_groups = join_lineage_groups(endpoints)
    if n_groups < 2:
        return {
            "cluster_unit": "lineage",
            "n_clusters": n_groups,
            "n_endpoints": len(endpoints),
            "resamples": n_resamples,
            "total_draws": n_resamples,
            "min_valid_draws": min_valid,
            "seed_sha256_prefix": hashlib.sha256(seed_key.encode("utf-8")).hexdigest()[:16],
            "per_endpoint": {},
            "median_metrics": {},
            "median_comparator_diffs": {},
        }

    weights = _draw_lineage_weights(n_groups, seed_key, n_resamples)

    comp_names = sorted({
        cname
        for ep in endpoints
        if ep.comparator_calls
        for cname in ep.comparator_calls
    })

    # Per-endpoint draw vectors: shape (n_resamples,) with NaN when class absent in draw
    ep_metric_draws: dict[str, dict[str, np.ndarray]] = {}
    per_endpoint_ci: dict[str, dict[str, Any]] = {}

    for ep in endpoints:
        # Pack tool (tp, fp, tn, fn) per lineage group over called isolates
        tool_mat = np.zeros((n_groups, 4), dtype=np.float64)
        for gid, y, c in zip(ep.genome_ids, ep.truth, ep.calls):
            if c not in ("R", "S"):
                continue
            g = group_of[gid]
            if y and c == "R":
                tool_mat[g, 0] += 1.0
            elif (not y) and c == "R":
                tool_mat[g, 1] += 1.0
            elif (not y) and c == "S":
                tool_mat[g, 2] += 1.0
            else:
                tool_mat[g, 3] += 1.0

        agg = weights @ tool_mat  # (n_resamples, 4)
        tp, fp, tn, fn = agg[:, 0], agg[:, 1], agg[:, 2], agg[:, 3]
        pos = tp + fn
        neg = tn + fp
        valid_both = (pos > 0) & (neg > 0)

        sens = np.where(pos > 0, tp / np.where(pos > 0, pos, 1.0), np.nan)
        spec = np.where(neg > 0, tn / np.where(neg > 0, neg, 1.0), np.nan)
        ba = np.where(valid_both, 0.5 * (sens + spec), np.nan)
        vme = np.where(pos > 0, fn / np.where(pos > 0, pos, 1.0), np.nan)
        me = np.where(neg > 0, fp / np.where(neg > 0, neg, 1.0), np.nan)

        mdict = {
            "sensitivity": sens,
            "specificity": spec,
            "balanced_accuracy": ba,
            "vme": vme,
            "me": me,
        }
        ep_metric_draws[ep.dataset] = mdict
        ep_out: dict[str, Any] = {}
        for mname, arr in mdict.items():
            vals = [None if math.isnan(float(v)) else float(v) for v in arr]
            lo, hi, nv = _interval_from_valid(vals, total_draws=n_resamples)
            ep_out[mname] = {
                "ci_lo": lo,
                "ci_hi": hi,
                "valid_draw_count": nv,
                "total_draws": n_resamples,
                "min_valid_draws": min_valid,
                "valid_resamples": nv,
            }
        ep_out["comparator_diffs"] = {}
        per_endpoint_ci[ep.dataset] = ep_out

    # Across-endpoint medians per resample
    def _median_draws_interval(mat: np.ndarray) -> tuple[float | None, float | None, int]:
        if mat.shape[0] == 1:
            row = mat[0]
            finite = row[~np.isnan(row)]
            return _interval_from_valid([float(v) for v in finite], total_draws=n_resamples)
        has_any = ~np.all(np.isnan(mat), axis=0)
        if not np.any(has_any):
            return None, None, 0
        meds = np.nanmedian(mat[:, has_any], axis=0)
        return _interval_from_valid([float(v) for v in meds], total_draws=n_resamples)

    median_metrics: dict[str, Any] = {}
    for mname in ("sensitivity", "specificity", "balanced_accuracy", "vme", "me"):
        mat = np.vstack([ep_metric_draws[ep.dataset][mname] for ep in endpoints])  # (E, B)
        lo, hi, nv = _median_draws_interval(mat)
        median_metrics[mname] = {
            "median_ci_lo": lo,
            "median_ci_hi": hi,
            "valid_draw_count": nv,
            "total_draws": n_resamples,
            "min_valid_draws": min_valid,
            "valid_resamples": nv,
        }

    # Paired comparator common-support bootstrap restricted per comparator to its
    # pairwise-eligible endpoints alone (never altering tool metric draws/bounds).
    all_ep_key = frozenset(ep.dataset for ep in endpoints)
    subset_draws_cache: dict[frozenset[str], tuple[dict[str, int], int, np.ndarray | None]] = {
        all_ep_key: (group_of, n_groups, weights),
    }

    median_comp_diffs: dict[str, Any] = {}
    for cname in comp_names:
        if comparator_eligible_datasets is not None:
            elig_set = comparator_eligible_datasets.get(cname, set())
            comp_eps = [
                ep
                for ep in endpoints
                if ep.comparator_calls and cname in ep.comparator_calls and ep.dataset in elig_set
            ]
        else:
            comp_eps = [
                ep
                for ep in endpoints
                if ep.comparator_calls
                and cname in ep.comparator_calls
                and _is_pairwise_eligible(ep, ep.comparator_calls[cname], min_class=min_class)
            ]
        if not comp_eps:
            continue

        comp_key = frozenset(ep.dataset for ep in comp_eps)
        if comp_key not in subset_draws_cache:
            c_group_of, c_n_groups = join_lineage_groups(comp_eps)
            c_weights = (
                _draw_lineage_weights(c_n_groups, seed_key, n_resamples)
                if c_n_groups >= 2
                else None
            )
            subset_draws_cache[comp_key] = (c_group_of, c_n_groups, c_weights)

        c_group_of, c_n_groups, c_weights = subset_draws_cache[comp_key]
        if c_weights is None:
            continue

        cols: list[np.ndarray] = []
        for ep in comp_eps:
            comp_calls = ep.comparator_calls
            if not comp_calls or cname not in comp_calls:
                continue
            ccalls = comp_calls[cname]
            t_pair = np.zeros((c_n_groups, 4), dtype=np.float64)
            l_pair = np.zeros((c_n_groups, 4), dtype=np.float64)
            for gid, y, tc, lc in zip(ep.genome_ids, ep.truth, ep.calls, ccalls):
                if tc not in ("R", "S") or lc not in ("R", "S"):
                    continue
                g = c_group_of[gid]
                t_pair[g, 0 if (y and tc == "R") else 1 if ((not y) and tc == "R") else 2 if ((not y) and tc == "S") else 3] += 1.0
                l_pair[g, 0 if (y and lc == "R") else 1 if ((not y) and lc == "R") else 2 if ((not y) and lc == "S") else 3] += 1.0
            ta = c_weights @ t_pair
            la = c_weights @ l_pair
            p_pos = ta[:, 0] + ta[:, 3]
            p_neg = ta[:, 2] + ta[:, 1]
            ok = (p_pos > 0) & (p_neg > 0)
            t_ba = np.where(ok, 0.5 * (ta[:, 0] / np.where(ok, p_pos, 1.0) + ta[:, 2] / np.where(ok, p_neg, 1.0)), np.nan)
            l_ba = np.where(ok, 0.5 * (la[:, 0] / np.where(ok, p_pos, 1.0) + la[:, 2] / np.where(ok, p_neg, 1.0)), np.nan)
            diff = t_ba - l_ba
            cols.append(diff)
            dvals = [None if math.isnan(float(v)) else float(v) for v in diff]
            lo, hi, nv = _interval_from_valid(dvals, total_draws=n_resamples)
            per_endpoint_ci[ep.dataset]["comparator_diffs"][cname] = {
                "ba_diff_ci_lo": lo,
                "ba_diff_ci_hi": hi,
                "valid_draw_count": nv,
                "total_draws": n_resamples,
                "min_valid_draws": min_valid,
                "valid_resamples": nv,
            }

        mat = np.vstack(cols)
        lo, hi, nv = _median_draws_interval(mat)
        median_comp_diffs[cname] = {
            "median_ba_diff_ci_lo": lo,
            "median_ba_diff_ci_hi": hi,
            "valid_draw_count": nv,
            "total_draws": n_resamples,
            "min_valid_draws": min_valid,
            "valid_resamples": nv,
        }

    return {
        "cluster_unit": "lineage",
        "n_clusters": n_groups,
        "n_endpoints": len(endpoints),
        "resamples": n_resamples,
        "total_draws": n_resamples,
        "min_valid_draws": min_valid,
        "seed_sha256_prefix": hashlib.sha256(seed_key.encode("utf-8")).hexdigest()[:16],
        "per_endpoint": per_endpoint_ci,
        "median_metrics": median_metrics,
        "median_comparator_diffs": median_comp_diffs,
    }


# ------------------------------------------------------------------ endpoint & cohort scoring


def _score_projected_subset(
    dataset: str,
    support_tier: str,
    unsupported_reason: str,
    truth: list[bool] | tuple[bool, ...],
    calls: list[str] | tuple[str, ...],
    comparator_calls: dict[str, tuple[str, ...]] | None,
    min_class: int,
    listed_ids: Any = (),
) -> dict[str, Any]:
    tp = fp = tn = fn = 0
    no_call_r = no_call_s = 0
    i_r = i_s = 0
    failure_r = failure_s = 0
    unsupported_r = unsupported_s = 0

    for y, c in zip(truth, calls):
        if c == "R":
            tp += int(y)
            fp += int(not y)
        elif c == "S":
            fn += int(y)
            tn += int(not y)
        elif c == "no_call":
            no_call_r += int(y)
            no_call_s += int(not y)
        elif c == "I":
            i_r += int(y)
            i_s += int(not y)
        elif c == "failure":
            failure_r += int(y)
            failure_s += int(not y)
        elif c == "unsupported":
            unsupported_r += int(y)
            unsupported_s += int(not y)
        else:
            raise BenchError(
                f"{_shown_dataset(dataset, listed_ids)}: invalid projected call {_shown_value(c, listed_ids)}"
            )

    total_r = tp + fn + no_call_r + i_r + failure_r + unsupported_r
    total_s = tn + fp + no_call_s + i_s + failure_s + unsupported_s
    total_n = total_r + total_s
    called_r = tp + fn
    called_s = tn + fp
    called_n = called_r + called_s

    eligible = (
        support_tier != TIER_UNSUPPORTED
        and called_r >= min_class
        and called_s >= min_class
    )
    if support_tier == TIER_UNSUPPORTED:
        ineligible_reason: str | None = f"unsupported:{unsupported_reason}"
    elif not eligible:
        ineligible_reason = f"below_min_class_{min_class}"
    else:
        ineligible_reason = None

    # Pairwise common-support comparisons on identical called isolates
    pairwise: dict[str, Any] = {}
    if support_tier != TIER_UNSUPPORTED and comparator_calls:
        for cname, ccalls in sorted(comparator_calls.items()):
            p_t_tp = p_t_fp = p_t_tn = p_t_fn = 0
            p_l_tp = p_l_fp = p_l_tn = p_l_fn = 0
            tool_only = learner_only = both_right = both_wrong = 0
            for y, tc, lc in zip(truth, calls, ccalls):
                if tc not in ("R", "S") or lc not in ("R", "S"):
                    continue
                t_r = tc == "R"
                l_r = lc == "R"
                if y:
                    p_t_tp += int(t_r)
                    p_t_fn += int(not t_r)
                    p_l_tp += int(l_r)
                    p_l_fn += int(not l_r)
                else:
                    p_t_fp += int(t_r)
                    p_t_tn += int(not t_r)
                    p_l_fp += int(l_r)
                    p_l_tn += int(not l_r)
                t_ok = t_r == y
                l_ok = l_r == y
                if t_ok and not l_ok:
                    tool_only += 1
                elif l_ok and not t_ok:
                    learner_only += 1
                elif t_ok and l_ok:
                    both_right += 1
                else:
                    both_wrong += 1

            p_r = p_t_tp + p_t_fn
            p_s = p_t_tn + p_t_fp
            p_n = p_r + p_s
            p_elig = p_r >= min_class and p_s >= min_class
            t_m = compute_binary_metrics(p_t_tp, p_t_fp, p_t_tn, p_t_fn)
            l_m = compute_binary_metrics(p_l_tp, p_l_fp, p_l_tn, p_l_fn)

            def _diff(a: float | None, b: float | None) -> float | None:
                return None if (a is None or b is None) else _r12(a - b)

            pairwise[cname] = {
                "eligible_common_support": p_elig,
                "common_called_n": p_n,
                "common_called_r": p_r,
                "common_called_s": p_s,
                "tool_metrics": t_m,
                "learner_metrics": l_m,
                "diff_tool_minus_learner": {
                    "balanced_accuracy": _diff(t_m["balanced_accuracy"], l_m["balanced_accuracy"]),
                    "sensitivity": _diff(t_m["sensitivity"]["value"], l_m["sensitivity"]["value"]),
                    "specificity": _diff(t_m["specificity"]["value"], l_m["specificity"]["value"]),
                    "vme": _diff(t_m["vme"]["value"], l_m["vme"]["value"]),
                    "me": _diff(t_m["me"]["value"], l_m["me"]["value"]),
                },
                "discordance": {
                    "tool_only_right": tool_only,
                    "learner_only_right": learner_only,
                    "both_right": both_right,
                    "both_wrong": both_wrong,
                    "calls_agree": both_right + both_wrong,
                    "mcnemar_p": mcnemar_exact_p(tool_only, learner_only),
                },
            }

    return {
        "eligible_common_support": eligible,
        "ineligible_reason": ineligible_reason,
        "counts": {
            "total_n": total_n,
            "total_r": total_r,
            "total_s": total_s,
            "called_n": called_n,
            "called_r": called_r,
            "called_s": called_s,
            "tp": tp,
            "fp": fp,
            "tn": tn,
            "fn": fn,
            "no_call_r": no_call_r,
            "no_call_s": no_call_s,
            "i_r": i_r,
            "i_s": i_s,
            "failure_r": failure_r,
            "failure_s": failure_s,
            "unsupported_r": unsupported_r,
            "unsupported_s": unsupported_s,
        },
        "coverage": {
            "all": _r12(called_n / total_n) if total_n > 0 else None,
            "resistant": _r12(called_r / total_r) if total_r > 0 else None,
            "susceptible": _r12(called_s / total_s) if total_s > 0 else None,
        },
        "metrics": compute_binary_metrics(tp, fp, tn, fn),
        "bounds_no_call_failure": bounds_under_uncalled(
            tp, fp, tn, fn, no_call_r + failure_r, no_call_s + failure_s
        ),
        "bounds_all_uncalled": bounds_under_uncalled(
            tp,
            fp,
            tn,
            fn,
            no_call_r + failure_r + i_r + unsupported_r,
            no_call_s + failure_s + i_s + unsupported_s,
        ),
        "pairwise_common_support": pairwise,
    }


def _score_projected_endpoint(
    ep: ProjectedEndpoint, min_class: int = MIN_CLASS, listed_ids: Any = ()
) -> dict[str, Any]:
    in_m = resolve_dataset_in_m(ep.dataset, ep.in_m, listed_ids=listed_ids)
    primary_reading = _score_projected_subset(
        ep.dataset,
        ep.support_tier,
        ep.unsupported_reason,
        ep.truth,
        ep.calls,
        ep.comparator_calls,
        min_class,
        listed_ids,
    )
    m_readings: dict[str, Any] = {
        "all_scored": {
            "reading_kind": "r_or_s_wins_all_scored",
            **primary_reading,
        }
    }
    if in_m:
        i_set = set(ep.i_record_genome_ids)
        keep_idx = [idx for idx, gid in enumerate(ep.genome_ids) if gid not in i_set]
        drop_idx = [idx for idx, gid in enumerate(ep.genome_ids) if gid in i_set]
        dropped_r = sum(1 for idx in drop_idx if ep.truth[idx])
        dropped_s = sum(1 for idx in drop_idx if not ep.truth[idx])
        kept_truth = [ep.truth[idx] for idx in keep_idx]
        kept_calls = [ep.calls[idx] for idx in keep_idx]
        kept_comp: dict[str, tuple[str, ...]] | None = None
        if ep.comparator_calls is not None:
            kept_comp = {
                cname: tuple(ccalls[idx] for idx in keep_idx)
                for cname, ccalls in ep.comparator_calls.items()
            }
        second_reading = _score_projected_subset(
            ep.dataset,
            ep.support_tier,
            ep.unsupported_reason,
            kept_truth,
            kept_calls,
            kept_comp,
            min_class,
            listed_ids,
        )
        m_readings["without_i_records"] = {
            "reading_kind": "without_i_records_no_refit",
            "dropped_r": dropped_r,
            "dropped_s": dropped_s,
            "dropped_n": dropped_r + dropped_s,
            "small_list_flag": (0 < dropped_r < 5) or (0 < dropped_s < 5),
            **second_reading,
        }

    return {
        "dataset": ep.dataset,
        "species_slug": ep.species_slug,
        "canonical_drug": ep.canonical_drug,
        "support_tier": ep.support_tier,
        "unsupported_reason": ep.unsupported_reason,
        "in_m": bool(in_m),
        "eligible_common_support": primary_reading["eligible_common_support"],
        "ineligible_reason": primary_reading["ineligible_reason"],
        "fold_file_sha256": ep.fold_file_sha256,
        "counts": primary_reading["counts"],
        "coverage": primary_reading["coverage"],
        "metrics": primary_reading["metrics"],
        "bounds_no_call_failure": primary_reading["bounds_no_call_failure"],
        "bounds_all_uncalled": primary_reading["bounds_all_uncalled"],
        "pairwise_common_support": primary_reading["pairwise_common_support"],
        "m_readings": m_readings,
    }


def _summarize_tier(
    tier_name: str,
    endpoint_rows: list[dict[str, Any]],
    projected_map: dict[str, ProjectedEndpoint],
    cluster_unit: str,
    seed_prefix: str,
    n_resamples: int,
) -> dict[str, Any]:
    """Summarize one support tier (never pooling other tiers into it)."""
    eligible_rows = [r for r in endpoint_rows if r["eligible_common_support"]]
    eligible_eps = [projected_map[r["dataset"]] for r in eligible_rows if r["dataset"] in projected_map]

    metrics_summary: dict[str, Any] = {}
    for mname in ("balanced_accuracy", "sensitivity", "specificity", "vme", "me"):
        by_sp: dict[str, list[float]] = {}
        for r in eligible_rows:
            val = r["metrics"]["balanced_accuracy"] if mname == "balanced_accuracy" else r["metrics"][mname]["value"]
            if val is not None:
                by_sp.setdefault(r["species_slug"], []).append(float(val))
        if cluster_unit == "species":
            metrics_summary[mname] = species_cluster_bootstrap(
                by_sp, f"{seed_prefix}|{tier_name}|metric|{mname}", n_resamples=n_resamples
            )
        else:
            vals = [x for xs in by_sp.values() for x in xs]
            metrics_summary[mname] = {
                "cluster_unit": "lineage",
                "n_endpoints": len(vals),
                "median": _r12(float(np.median(vals))) if vals else None,
                "mean": _r12(float(np.mean(vals))) if vals else None,
            }

    comp_names = sorted({
        cname
        for r in eligible_rows
        for cname in r["pairwise_common_support"]
    })
    pairwise_summary: dict[str, Any] = {}
    pairwise_eligible_datasets: dict[str, set[str]] = {}
    for cname in comp_names:
        by_sp_diff: dict[str, list[float]] = {}
        comp_elig_ds: set[str] = set()
        tool_ahead = learner_ahead = equal = 0
        tot_t_only = tot_l_only = 0
        for r in eligible_rows:
            pw = r["pairwise_common_support"].get(cname)
            if not pw or not pw["eligible_common_support"]:
                continue
            d = pw["diff_tool_minus_learner"]["balanced_accuracy"]
            if d is None:
                continue
            comp_elig_ds.add(r["dataset"])
            by_sp_diff.setdefault(r["species_slug"], []).append(float(d))
            if d > 0:
                tool_ahead += 1
            elif d < 0:
                learner_ahead += 1
            else:
                equal += 1
            tot_t_only += pw["discordance"]["tool_only_right"]
            tot_l_only += pw["discordance"]["learner_only_right"]
        pairwise_eligible_datasets[cname] = comp_elig_ds
        if cluster_unit == "species":
            boot = species_cluster_bootstrap(
                by_sp_diff, f"{seed_prefix}|{tier_name}|pairwise|{cname}|ba", n_resamples=n_resamples
            )
        else:
            vals = [x for xs in by_sp_diff.values() for x in xs]
            boot = {
                "cluster_unit": "lineage",
                "n_endpoints": len(vals),
                "median": _r12(float(np.median(vals))) if vals else None,
                "mean": _r12(float(np.mean(vals))) if vals else None,
            }
        pairwise_summary[cname] = {
            "tool_ahead": tool_ahead,
            "learner_ahead": learner_ahead,
            "equal": equal,
            "pooled_tool_only_right": tot_t_only,
            "pooled_learner_only_right": tot_l_only,
            "pooled_mcnemar_p": mcnemar_exact_p(tot_t_only, tot_l_only),
            "ba_diff_tool_minus_learner": boot,
        }

    lineage_boot: dict[str, Any] | None = None
    if cluster_unit == "lineage" and eligible_eps:
        lineage_boot = lineage_cluster_bootstrap(
            eligible_eps,
            f"{seed_prefix}|{tier_name}|lineage",
            n_resamples=n_resamples,
            comparator_eligible_datasets=pairwise_eligible_datasets,
        )
        # Attach lineage bootstrap CIs into metrics_summary and pairwise_summary
        for mname, ci in lineage_boot.get("median_metrics", {}).items():
            if mname in metrics_summary:
                metrics_summary[mname].update(ci)
        for cname, ci in lineage_boot.get("median_comparator_diffs", {}).items():
            if cname in pairwise_summary:
                pairwise_summary[cname]["ba_diff_tool_minus_learner"].update(ci)

    return {
        "support_tier": tier_name,
        "total_endpoints": len(endpoint_rows),
        "eligible_endpoints": len(eligible_rows),
        "species_count": len({r["species_slug"] for r in eligible_rows}),
        "metrics": metrics_summary,
        "pairwise_common_support": pairwise_summary,
        "lineage_bootstrap": lineage_boot,
    }


def _full_denominator_coverage(ep_rows: list[dict[str, Any]], listed_ids: Any = ()) -> dict[str, Any]:
    """Count datasets per support tier and genome-drug rows per call kind over every endpoint row,
    with the primary call rate over primary rows alone. Stops with the field name when a row has no
    support tier or unsupported reason. Stops when an unsupported row's reason is not text, or is empty
    or "-" once white space at its ends is dropped, the registry's own rule, printing `redacted` in place
    of a dataset name that holds a listed ID, or the field name when that row has no dataset."""
    for r in ep_rows:
        for field in ("support_tier", "unsupported_reason"):
            require(field in r, f"an endpoint row has no {field}")
        reason = r["unsupported_reason"]
        if not (
            r["support_tier"] != TIER_UNSUPPORTED or (isinstance(reason, str) and str.strip(reason) not in ("", "-"))
        ):
            require("dataset" in r, "an endpoint row has no dataset")
            shown = _shown_dataset(r["dataset"], listed_ids)
            raise BenchError(f"{shown}: the unsupported reason is missing or not text")
    tier_counts = Counter(r["support_tier"] for r in ep_rows)
    unsup_reasons = Counter(r["unsupported_reason"] for r in ep_rows if r["support_tier"] == TIER_UNSUPPORTED)
    tot_rows = sum(r["counts"]["total_n"] for r in ep_rows)
    called_rows = sum(r["counts"]["called_n"] for r in ep_rows)
    primary_rows = [r for r in ep_rows if r["support_tier"] == TIER_SUPPORTED_PRIMARY]
    prim_tot = sum(r["counts"]["total_n"] for r in primary_rows)
    prim_called = sum(r["counts"]["called_n"] for r in primary_rows)
    return {
        "total_datasets": len(ep_rows),
        "supported_primary_datasets": tier_counts[TIER_SUPPORTED_PRIMARY],
        "eligible_primary_datasets": sum(1 for r in primary_rows if r["eligible_common_support"]),
        "supported_ungraded_datasets": tier_counts[TIER_SUPPORTED_UNGRADED],
        "proxy_class_datasets": tier_counts[TIER_PROXY_CLASS],
        "unsupported_datasets": tier_counts[TIER_UNSUPPORTED],
        "unsupported_reasons": dict(sorted(unsup_reasons.items())),
        "total_genome_drug_rows": tot_rows,
        "called_rows": called_rows,
        "no_call_rows": sum(r["counts"]["no_call_r"] + r["counts"]["no_call_s"] for r in ep_rows),
        "i_rows": sum(r["counts"]["i_r"] + r["counts"]["i_s"] for r in ep_rows),
        "failure_rows": sum(r["counts"]["failure_r"] + r["counts"]["failure_s"] for r in ep_rows),
        "unsupported_rows": sum(r["counts"]["unsupported_r"] + r["counts"]["unsupported_s"] for r in ep_rows),
        "full_cohort_call_rate": _r12(called_rows / tot_rows) if tot_rows > 0 else None,
        "supported_primary_call_rate": _r12(prim_called / prim_tot) if prim_tot > 0 else None,
    }


def _format_scheme_for_error(val: Any, listed_ids: set[str]) -> str:
    """Format a split_scheme for refusal text: repr only for a string with no listed ID."""
    if val is None:
        return "missing"
    if not isinstance(val, str):
        return "invalid"
    if holds_listed_id(val, listed_ids):
        return "redacted"
    return repr(str.__str__(val))


def _shown_dataset(dataset: Any, listed_ids: Any) -> Any:
    """A dataset name for refusal text: as given, or `redacted` when it holds a listed ID."""
    return "redacted" if holds_listed_id(dataset, listed_ids) else dataset


def _shown_value(value: Any, listed_ids: Any) -> str:
    """A value for refusal text: the repr of text, the type name of anything else, or `redacted` when that
    holds a listed ID."""
    text = str.__str__(value) if isinstance(value, str) else type(value).__name__
    if holds_listed_id(text, listed_ids):
        return "redacted"
    return repr(text) if isinstance(value, str) else text


def _shown_values(values: Any, listed_ids: Any) -> str:
    """A set of values for refusal text as a sorted list, or `redacted` when the printed list holds a listed ID.
    Text sorts first, by its plain text, and anything else after it, by its type name."""
    order = sorted(
        values,
        key=lambda v: (0, str.__str__(v)) if isinstance(v, str) else (1, type(v).__name__),
    )
    shown = "[" + ", ".join(_shown_value(v, listed_ids) for v in order) + "]"
    return "redacted" if holds_listed_id(shown, listed_ids) else shown


def _scheme_mismatch_text(kind: str, req_display: str, bad_schemes: list[str], listed_ids: Any) -> str:
    """The scheme-mismatch refusal text. The schemes it got print as `redacted` when the whole text holds a
    listed ID, so an ID that runs across the `, ` between 2 schemes stays out."""
    text = f"{kind} split_scheme mismatch: requested {req_display}, got {', '.join(bad_schemes)}"
    if holds_listed_id(text, listed_ids):
        return f"{kind} split_scheme mismatch: requested {req_display}, got redacted"
    return text


def _endpoint_tool_matches(e: Any, tool: str) -> bool:
    """True when an endpoint's tool is exactly the adapter's tool; a missing or unreadable tool fails."""
    try:
        value = e.tool
    except Exception:
        return False
    return type(value) is str and value == tool


def score_pretrained_cohort(
    adapter: AdapterSpec,
    endpoints: list[ProjectedEndpoint],
    *,
    split_scheme: str,
    time_provenance: dict[str, Any],
    min_class: int = MIN_CLASS,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
    known_genome_ids: set[str] | None = None,
) -> dict[str, Any]:
    """Build a deterministic, zero-ID `grm-bench-result-v1` document for a pretrained tool."""
    require(
        adapter.mode == MODE_PRETRAINED,
        f"{adapter.tool}: expected {MODE_PRETRAINED!r} adapter, got mode {adapter.mode!r}",
    )
    require(len(endpoints) >= 1, "score_pretrained_cohort requires at least one endpoint")
    listed_ids: set[str] = {gid for gid in _text_known_ids(known_genome_ids) if gid}
    for e in endpoints:
        for gid in (*e.genome_ids, *e.i_record_genome_ids):
            if isinstance(gid, str) and gid:
                listed_ids.add(gid)
    req_display = _format_scheme_for_error(split_scheme, listed_ids)
    require(
        isinstance(split_scheme, str) and bool(split_scheme.strip()) and split_scheme == split_scheme.strip(),
        f"split_scheme must be a non-empty string, got {req_display}",
    )
    bad_schemes = sorted(
        {
            _format_scheme_for_error(e.split_scheme, listed_ids)
            for e in endpoints
            if not isinstance(e.split_scheme, str)
            or not e.split_scheme.strip()
            or e.split_scheme != split_scheme
        }
    )
    if bad_schemes:
        raise BenchError(_scheme_mismatch_text("endpoint", req_display, bad_schemes, listed_ids))
    bad_tool_count = sum(
        1
        for e in endpoints
        if not _endpoint_tool_matches(e, adapter.tool)
    )
    require(
        bad_tool_count == 0,
        f"pretrained endpoint tool mismatch: {bad_tool_count} endpoint(s) do not match adapter tool {adapter.tool!r}",
    )
    sorted_eps = sorted(endpoints, key=lambda e: e.dataset)
    require(len({e.dataset for e in sorted_eps}) == len(sorted_eps), "duplicate dataset in endpoints")
    roles = {e.selection_role for e in sorted_eps}
    if len(roles) != 1:
        raise BenchError(f"cannot mix selection_roles in one result: {_shown_values(roles, listed_ids)}")
    selection_role = next(iter(roles))
    readings = {e.reading for e in sorted_eps}
    if len(readings) != 1:
        raise BenchError(f"cannot mix readings in one result: {_shown_values(readings, listed_ids)}")
    reading = next(iter(readings))

    # Validate time provenance strictly from adapter manifest pins (never caller overrides!)
    reject_caller_pin_date_overrides(time_provenance)
    prov = validate_time_provenance(
        split_scheme=split_scheme,
        declared_label=time_provenance["label"],
        fold_cutoff_date=time_provenance.get("fold_cutoff_date"),
        software_release_date=adapter.manifest["software_pin"].get("release_date"),
        database_release_date=(adapter.manifest["database_pin"] or {}).get("release_date"),
        weights_release_date=(adapter.manifest.get("weights_pin") or {}).get("release_date"),
        training_labels_max_date=time_provenance.get("training_labels_max_date"),
        mode=adapter.mode,
        is_bvbrc_insertion_time_split=bool(time_provenance.get("is_bvbrc_insertion_time_split", False)),
    )

    projected_map = {e.dataset: e for e in sorted_eps}
    ep_rows = [_score_projected_endpoint(e, min_class=min_class, listed_ids=listed_ids) for e in sorted_eps]

    # Full-denominator coverage across ALL tiers
    coverage = _full_denominator_coverage(ep_rows, listed_ids)
    primary_rows = [r for r in ep_rows if r["support_tier"] == TIER_SUPPORTED_PRIMARY]
    ungraded_rows = [r for r in ep_rows if r["support_tier"] == TIER_SUPPORTED_UNGRADED]
    proxy_rows = [r for r in ep_rows if r["support_tier"] == TIER_PROXY_CLASS]

    seed_prefix = f"grm-bench-v1|{adapter.tool}|{reading}|{split_scheme}"
    cluster_unit = adapter.bootstrap_cluster_unit

    doc = {
        "format": RESULT_FORMAT,
        "evaluation_revision": EVALUATION_REVISION,
        "tool": adapter.tool,
        "display_name": adapter.manifest["display_name"],
        "mode": adapter.mode,
        "comparison_kind": adapter.comparison_kind,
        "reading": reading,
        "split_scheme": split_scheme,
        "selection_role": selection_role,
        "time_provenance": prov,
        "bootstrap_cluster_unit": cluster_unit,
        "bootstrap_resamples": n_resamples,
        "min_class": min_class,
        "software_pin": adapter.manifest["software_pin"],
        "database_pin": adapter.manifest["database_pin"],
        "i_handling": adapter.manifest["i_handling"],
        "genotype_to_drug_rule": adapter.manifest["genotype_to_drug_rule"],
        "adapter_hashes": {
            "manifest_sha256": adapter.manifest_sha256,
            "drug_map_sha256": adapter.drug_map_sha256,
            "species_support_sha256": adapter.species_support_sha256,
        },
        "full_denominator_coverage": coverage,
        "summary_primary": _summarize_tier(
            TIER_SUPPORTED_PRIMARY, primary_rows, projected_map, cluster_unit, seed_prefix, n_resamples
        ),
        "summary_ungraded": _summarize_tier(
            TIER_SUPPORTED_UNGRADED, ungraded_rows, projected_map, cluster_unit, seed_prefix, n_resamples
        ),
        "summary_proxy_class": _summarize_tier(
            TIER_PROXY_CLASS, proxy_rows, projected_map, cluster_unit, seed_prefix, n_resamples
        ),
        "endpoints": ep_rows,
    }

    # The final scan holds the caller's known IDs and every genome ID the endpoints carry, their I-record IDs
    # included, so a dataset name that holds one stops the scorer even when the caller lists no known IDs.
    check_zero_id_hygiene(doc, known_genome_ids=listed_ids)
    return doc


def _aggregate_trainable_folds(
    folds: list[dict[str, Any]],
    tier: str,
    unsupported_reason: str,
    unavail: str | None,
    min_class: int,
) -> dict[str, Any]:
    tp = sum(int(f["tp"]) for f in folds)
    fp = sum(int(f["fp"]) for f in folds)
    tn = sum(int(f["tn"]) for f in folds)
    fn = sum(int(f["fn"]) for f in folds)
    nc_r = sum(int(f["no_call_r"]) for f in folds)
    nc_s = sum(int(f["no_call_s"]) for f in folds)
    i_r = sum(int(f.get("i_r", 0)) for f in folds)
    i_s = sum(int(f.get("i_s", 0)) for f in folds)
    fail_r = sum(int(f["failure_r"]) for f in folds)
    fail_s = sum(int(f["failure_s"]) for f in folds)
    loss_vals = [f["loss_sum"] for f in folds if "loss_sum" in f and f["loss_sum"] is not None]
    loss_sum = float(math.fsum(loss_vals)) if (loss_vals and len(loss_vals) == len(folds)) else None

    called_r = tp + fn
    called_s = tn + fp
    called_n = called_r + called_s
    total_r = called_r + nc_r + i_r + fail_r
    total_s = called_s + nc_s + i_s + fail_s
    total_n = total_r + total_s

    eligible = unavail is None and tier != TIER_UNSUPPORTED and called_r >= min_class and called_s >= min_class
    if unavail is not None:
        inelig_reason: str | None = f"unavailable:{unavail}"
    elif tier == TIER_UNSUPPORTED:
        inelig_reason = f"unsupported:{unsupported_reason}"
    elif not eligible:
        inelig_reason = f"below_min_class_{min_class}"
    else:
        inelig_reason = None
    return {
        "eligible_common_support": eligible,
        "ineligible_reason": inelig_reason,
        "counts": {
            "total_n": total_n,
            "total_r": total_r,
            "total_s": total_s,
            "called_n": called_n,
            "called_r": called_r,
            "called_s": called_s,
            "tp": tp,
            "fp": fp,
            "tn": tn,
            "fn": fn,
            "no_call_r": nc_r,
            "no_call_s": nc_s,
            "i_r": i_r,
            "i_s": i_s,
            "failure_r": fail_r,
            "failure_s": fail_s,
            "unsupported_r": 0,
            "unsupported_s": 0,
        },
        "coverage": {
            "all": _r12(called_n / total_n) if total_n > 0 else None,
            "resistant": _r12(called_r / total_r) if total_r > 0 else None,
            "susceptible": _r12(called_s / total_s) if total_s > 0 else None,
        },
        "metrics": compute_binary_metrics(tp, fp, tn, fn, loss_sum=loss_sum),
        "bounds_no_call_failure": bounds_under_uncalled(tp, fp, tn, fn, nc_r + fail_r, nc_s + fail_s),
        "bounds_all_uncalled": bounds_under_uncalled(tp, fp, tn, fn, nc_r + fail_r + i_r, nc_s + fail_s + i_s),
        "pairwise_common_support": {},
    }


def score_trainable_cohort(
    adapter: AdapterSpec,
    dataset_runs: list[dict[str, Any]],
    *,
    split_scheme: str,
    time_provenance: dict[str, Any],
    min_class: int = MIN_CLASS,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
    known_genome_ids: set[str] | None = None,
) -> dict[str, Any]:
    """Aggregate trainable per-fold runs into a deterministic, zero-ID `grm-bench-result-v1`."""
    require(
        adapter.mode == MODE_TRAINABLE,
        f"{adapter.tool}: expected {MODE_TRAINABLE!r} adapter, got mode {adapter.mode!r}",
    )
    require(len(dataset_runs) >= 1, "score_trainable_cohort requires at least one dataset run")
    listed_ids: set[str] = {gid for gid in _text_known_ids(known_genome_ids) if gid}
    req_display = _format_scheme_for_error(split_scheme, listed_ids)
    require(
        isinstance(split_scheme, str) and bool(split_scheme.strip()) and split_scheme == split_scheme.strip(),
        f"split_scheme must be a non-empty string, got {req_display}",
    )
    # Each run's scheme is read once, as stored, as the tool check below reads the tool, so a dict subclass
    # that answers a second read differently cannot pass the check with one value and print another.
    run_schemes = [dict.get(r, "split_scheme") if isinstance(r, dict) else None for r in dataset_runs]
    bad_schemes = sorted(
        {
            _format_scheme_for_error(scheme, listed_ids)
            for scheme in run_schemes
            if not isinstance(scheme, str) or not scheme.strip() or scheme != split_scheme
        }
    )
    if bad_schemes:
        raise BenchError(_scheme_mismatch_text("trainable run", req_display, bad_schemes, listed_ids))
    bad_tool_count = sum(
        1
        for r in dataset_runs
        if not isinstance(dict.get(r, "tool"), str)
        or str.__str__(dict.get(r, "tool")) != adapter.tool
    )
    require(
        bad_tool_count == 0,
        f"trainable run tool mismatch: {bad_tool_count} run(s) do not match adapter tool {adapter.tool!r}",
    )
    sorted_runs = sorted(dataset_runs, key=lambda r: r["dataset"])
    require(len({r["dataset"] for r in sorted_runs}) == len(sorted_runs), "duplicate dataset in trainable runs")
    roles = {r["selection_role"] for r in sorted_runs}
    if len(roles) != 1:
        raise BenchError(f"cannot mix selection_roles: {_shown_values(roles, listed_ids)}")
    selection_role = next(iter(roles))

    # Release dates strictly from adapter manifest pins (never caller overrides!)
    reject_caller_pin_date_overrides(time_provenance)
    prov = validate_time_provenance(
        split_scheme=split_scheme,
        declared_label=time_provenance["label"],
        fold_cutoff_date=time_provenance.get("fold_cutoff_date"),
        software_release_date=adapter.manifest["software_pin"].get("release_date"),
        database_release_date=(adapter.manifest["database_pin"] or {}).get("release_date"),
        weights_release_date=(adapter.manifest.get("weights_pin") or {}).get("release_date"),
        training_labels_max_date=time_provenance.get("training_labels_max_date"),
        mode=adapter.mode,
        is_bvbrc_insertion_time_split=bool(time_provenance.get("is_bvbrc_insertion_time_split", False)),
    )

    ep_rows: list[dict[str, Any]] = []
    for run in sorted_runs:
        folds = run.get("folds") or []
        tier = run["support_tier"]
        unsup_reason = run.get("unsupported_reason", "-")
        unavail = run.get("unavailable_reason")
        primary_agg = _aggregate_trainable_folds(folds, tier, unsup_reason, unavail, min_class)
        in_m = resolve_dataset_in_m(run["dataset"], run.get("in_m"), listed_ids=listed_ids)
        m_readings: dict[str, Any] = {
            "all_scored": {
                "reading_kind": "r_or_s_wins_all_scored",
                **primary_agg,
            }
        }
        if in_m:
            no_i_folds = run.get("folds_without_i_records")
            require(
                no_i_folds is not None,
                f"{_shown_dataset(run['dataset'], listed_ids)}: marked M trainable run missing folds_without_i_records",
            )
            second_agg = _aggregate_trainable_folds(no_i_folds, tier, unsup_reason, unavail, min_class)
            drops = run.get("m_dropped_counts") or {"dropped_r": 0, "dropped_s": 0, "dropped_n": 0}
            dr = int(drops.get("dropped_r", 0))
            ds = int(drops.get("dropped_s", 0))
            m_readings["without_i_records"] = {
                "reading_kind": "without_i_records_no_refit",
                "dropped_r": dr,
                "dropped_s": ds,
                "dropped_n": dr + ds,
                "small_list_flag": (0 < dr < 5) or (0 < ds < 5),
                **second_agg,
            }

        ep_rows.append({
            "dataset": run["dataset"],
            "species_slug": run["species_slug"],
            "canonical_drug": run["canonical_drug"],
            "support_tier": tier,
            "unsupported_reason": unsup_reason,
            "in_m": in_m,
            "eligible_common_support": primary_agg["eligible_common_support"],
            "ineligible_reason": primary_agg["ineligible_reason"],
            "input_fingerprint": run.get("input_fingerprint"),
            "matrix_sha256": run.get("matrix_sha256"),
            "plan_sha256": run.get("plan_sha256"),
            "fold_file_sha256": run.get("fold_file_sha256"),
            "folds": folds,
            "counts": primary_agg["counts"],
            "coverage": primary_agg["coverage"],
            "metrics": primary_agg["metrics"],
            "bounds_no_call_failure": primary_agg["bounds_no_call_failure"],
            "bounds_all_uncalled": primary_agg["bounds_all_uncalled"],
            "pairwise_common_support": primary_agg["pairwise_common_support"],
            "m_readings": m_readings,
        })

    coverage = _full_denominator_coverage(ep_rows, listed_ids)
    primary_rows = [r for r in ep_rows if r["support_tier"] == TIER_SUPPORTED_PRIMARY]
    ungraded_rows = [r for r in ep_rows if r["support_tier"] == TIER_SUPPORTED_UNGRADED]
    proxy_rows = [r for r in ep_rows if r["support_tier"] == TIER_PROXY_CLASS]

    seed_prefix = f"grm-bench-v1|{adapter.tool}|{adapter.primary_reading}|{split_scheme}"
    doc = {
        "format": RESULT_FORMAT,
        "evaluation_revision": EVALUATION_REVISION,
        "tool": adapter.tool,
        "display_name": adapter.manifest["display_name"],
        "mode": adapter.mode,
        "comparison_kind": adapter.comparison_kind,
        "reading": adapter.primary_reading,
        "split_scheme": split_scheme,
        "selection_role": selection_role,
        "time_provenance": prov,
        "bootstrap_cluster_unit": adapter.bootstrap_cluster_unit,
        "bootstrap_resamples": n_resamples,
        "min_class": min_class,
        "software_pin": adapter.manifest["software_pin"],
        "database_pin": adapter.manifest["database_pin"],
        "i_handling": adapter.manifest["i_handling"],
        "genotype_to_drug_rule": adapter.manifest["genotype_to_drug_rule"],
        "adapter_hashes": {
            "manifest_sha256": adapter.manifest_sha256,
            "drug_map_sha256": adapter.drug_map_sha256,
            "species_support_sha256": adapter.species_support_sha256,
        },
        "full_denominator_coverage": coverage,
        "summary_primary": _summarize_tier(
            TIER_SUPPORTED_PRIMARY, primary_rows, {}, adapter.bootstrap_cluster_unit, seed_prefix, n_resamples
        ),
        "summary_ungraded": _summarize_tier(
            TIER_SUPPORTED_UNGRADED, ungraded_rows, {}, adapter.bootstrap_cluster_unit, seed_prefix, n_resamples
        ),
        "summary_proxy_class": _summarize_tier(
            TIER_PROXY_CLASS, proxy_rows, {}, adapter.bootstrap_cluster_unit, seed_prefix, n_resamples
        ),
        "endpoints": ep_rows,
    }
    check_zero_id_hygiene(doc, known_genome_ids=listed_ids)
    return doc


# ------------------------------------------------------------------ zero-ID hygiene (all ID shapes + scan.py)


def _strip_file_endings(token: str):
    """Yield token, trailing-dot-stripped token, and stems with alphanumeric dot endings removed."""
    yield token
    cur = token.rstrip(".")
    if cur and cur != token:
        yield cur
    while "." in cur:
        stem, ext = cur.rsplit(".", 1)
        if not stem or not ext or not any(ch.isalnum() for ch in ext):
            break
        cur = stem
        yield cur


def _compile_extra_id_pattern(ids: set[str]) -> re.Pattern[str] | None:
    extra = [gid for gid in ids if gid and not LITERAL_ID_TOKEN.fullmatch(gid)]
    if not extra:
        return None
    return re.compile(
        r"(?<![A-Za-z0-9])(?:"
        + "|".join(re.escape(gid) for gid in sorted(extra, key=lambda gid: (-len(gid), gid)))
        + r")(?![A-Za-z0-9])"
    )


def find_known_id_spans(text: str, known_ids: set[str]) -> list[tuple[int, int]]:
    """Return sorted non-overlapping (start, end) spans of matched known IDs in `text`.

    Matches all six tested ID shapes (letters with hyphens, letters with
    underscores, pure numeric, dot-separated numeric, plain alphanumeric, and
    punctuation-bearing tokens) across standalone, trailing-dot, file-extension,
    numeric-ending, dot-bounded, hyphenated, and underscored contexts.
    """
    return _known_id_spans(text, *_prepare_known_ids(known_ids))


def _prepare_known_ids(known_ids: set[str]) -> tuple[set[str], int, re.Pattern[str] | None]:
    """The known IDs, their most segments and their extra pattern, built once so that many texts can share them."""
    ids = {gid for gid in known_ids if isinstance(gid, str) and gid}
    max_parts = max((len(ID_SEGMENT_RE.findall(gid)) or 1 for gid in ids), default=1)
    return ids, max_parts, _compile_extra_id_pattern(ids)


def _known_id_spans(
    text: str, ids: set[str], max_parts: int, extra_pattern: re.Pattern[str] | None
) -> list[tuple[int, int]]:
    """`find_known_id_spans` for one text, with the known IDs prepared by `_prepare_known_ids`."""
    if not ids:
        return []
    matched: set[tuple[int, int]] = set()

    for m in LITERAL_ID_TOKEN.finditer(text):
        tok = m.group(0)
        matched_whole = False
        for cand in _strip_file_endings(tok):
            if cand in ids:
                matched.add((m.start(), m.start() + len(cand)))
                matched_whole = True
                break
        if matched_whole:
            continue
        if "_" in tok or "-" in tok or "." in tok:
            segs = [(s.start(), s.end()) for s in ID_SEGMENT_RE.finditer(tok)]
            i = 0
            while i < len(segs):
                found = False
                max_j = min(len(segs), i + max_parts)
                for j in range(max_j, i, -1):
                    seg_start = segs[i][0]
                    seg_end = segs[j - 1][1]
                    sub = tok[seg_start:seg_end]
                    for cand in _strip_file_endings(sub):
                        if cand in ids:
                            matched.add((m.start() + seg_start, m.start() + seg_start + len(cand)))
                            i = j
                            found = True
                            break
                    if found:
                        break
                if not found:
                    i += 1

    for m in GENOME_ID_TOKEN.finditer(text):
        if m.group(0) in ids:
            matched.add((m.start(), m.end()))

    if extra_pattern is not None:
        for m in extra_pattern.finditer(text):
            matched.add((m.start(), m.end()))

    # Merge/remove overlapping spans (keep longest first)
    ordered = sorted(matched, key=lambda sp: (sp[0], -(sp[1] - sp[0])))
    clean: list[tuple[int, int]] = []
    last_end = -1
    for start, end in ordered:
        if start >= last_end:
            clean.append((start, end))
            last_end = end
    return clean


def count_known_id_hits(text: str, known_ids: set[str]) -> int:
    """Count occurrences of matched known genome IDs in `text` across all tested shapes and contexts."""
    return len(find_known_id_spans(text, known_ids))


def scan_text_zero_id(
    raw_text: str,
    *,
    known_genome_ids: set[str] | None = None,
    species_json_paths: list[Path | str] | None = None,
    label: str = "file",
    decoded_strings: list[str] | None = None,
) -> dict[str, int]:
    """Scan arbitrary text written by a unit for banned patterns and every known genome ID.

    A known ID that is not text stops the scan, which gives only how many are not. `decoded_strings`, when given,
    holds the parts of a JSON document: each decoded key and string value, and each number as the raw text writes
    it. Known IDs are then read in each part alone, so no match runs across JSON punctuation or 2 neighbouring
    strings, and the raw text is read for banned patterns alone. Text given without parts is read whole.
    """
    known_ids = _text_known_ids(known_genome_ids)
    for pat_label, pat in BANNED_PATTERNS:
        hits = len(pat.findall(raw_text))
        require(hits == 0, f"{label} hygiene violation: {hits} hit(s) matching banned pattern {pat_label}")

    scan = _load_scan()
    ids: set[str] = set(known_ids) | _species_file_ids(scan, species_json_paths)

    genome_hits = 0
    if ids:
        # Match known ID tokens across all tested shapes and delimited contexts (plus scan.py dot-token rule).
        # JSON escaping respells an ID that holds a quote, a backslash, a control character or a non-ASCII
        # character, so a JSON document is read in its decoded parts, each part alone. The known IDs are prepared
        # once for every part.
        prepared = _prepare_known_ids(ids)

        def text_hits(text: str) -> int:
            return max(
                len(_known_id_spans(text, *prepared)),
                sum(1 for m in scan.TOKEN.finditer(text) if m.group(0) in ids),
            )

        if decoded_strings is None:
            genome_hits = text_hits(raw_text)
        else:
            genome_hits = sum(text_hits(part) for part in decoded_strings)
        require(genome_hits == 0, f"zero-ID scan violation: {genome_hits} genome id hit(s) in {label}")

    return {"genome_id_hits": genome_hits, "banned_pattern_hits": 0}


def _species_file_ids(scan: Any, species_json_paths: Any) -> set[Any]:
    """Every genome ID the species files list, each file read once. A file that cannot be read stops with its
    place among the files, the error's type and its reason, and no part of its path."""
    paths = list(species_json_paths or ())
    ids: set[Any] = set()
    for place, sp_path in enumerate(paths, start=1):
        try:
            ids |= scan.ids_of(str(sp_path))
            continue
        except Exception as exc:
            # An OSError's own text names the path, so the stop takes its reason alone.
            error = f"{type(exc).__name__}: {exc.strerror if isinstance(exc, OSError) else exc}"
        # Raised outside the except clause, so the stop's traceback chains no read error and shows no path.
        raise BenchError(f"species file {place} of {len(paths)} cannot be read: {error}")
    return ids


def _text_known_ids(known_genome_ids: Any) -> list[str]:
    """The caller's known genome IDs, read once. Stops when any is not text, giving only how many are not."""
    known = list(known_genome_ids or ())
    not_text = sum(1 for gid in known if not isinstance(gid, str))
    require(not_text == 0, f"{not_text} known genome ID(s) are not text")
    return known


def _read_json_parts(raw_text: str) -> tuple[Any, list[str], int]:
    """Decode a JSON text. Returns the document, the parts the known-ID reading takes (each decoded key and string
    value, then each number as the text writes it), and how many extra copies of a repeated key its objects
    hold, so a key written 3 times counts 2."""
    numbers: list[str] = []
    repeats = 0

    def keep(convert: Any) -> Any:
        def parse(token: str) -> Any:
            numbers.append(token)
            return convert(token)
        return parse

    def pairs(items: list[tuple[str, Any]]) -> dict[str, Any]:
        nonlocal repeats
        obj = dict(items)
        repeats += len(items) - len(obj)
        return obj

    doc = json.loads(
        raw_text, object_pairs_hook=pairs, parse_int=keep(int), parse_float=keep(float), parse_constant=keep(float)
    )
    return doc, _json_strings(doc) + numbers, repeats


def _json_strings(obj: Any) -> list[str]:
    """Every string key and string value of a decoded JSON document, in document order."""
    found: list[str] = []
    if isinstance(obj, str):
        found.append(obj)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(k, str):
                found.append(k)
            found.extend(_json_strings(v))
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            found.extend(_json_strings(item))
    return found


def _walk_keys(obj: Any, path: str = "$") -> list[str]:
    bad: list[str] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in FORBIDDEN_KEYS:
                bad.append(f"{path}.{k}")
            bad.extend(_walk_keys(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            bad.extend(_walk_keys(item, f"{path}[{idx}]"))
    return bad


def check_zero_id_hygiene(
    doc_or_path: dict[str, Any] | Path | str,
    *,
    known_genome_ids: set[str] | None = None,
    species_json_paths: list[Path | str] | None = None,
) -> dict[str, int]:
    """Validate `grm-bench-result-v1` schema keys and literal-token zero-ID hygiene.

    Refuses any known genome ID hit across the six tested token shapes (letters
    with hyphens, letters with underscores, pure numeric, dot-separated numeric,
    plain alphanumeric, and punctuation-bearing tokens) and tested delimited
    contexts, any banned sequence/accession shape, any unlisted top-level key,
    any forbidden nested key, a result file that repeats a key, or a known ID
    that is not text. Known IDs are matched in each decoded key and string
    value alone and in each number as the JSON text writes it, so an ID that
    JSON escaping respells still stops and no match runs across JSON
    punctuation. Never prints matched genome IDs: the known-ID, forbidden-key
    and repeated-key stops give counts alone, and the format stop prints
    `redacted` for a format that holds a caller's ID or a species file's
    text ID. A species file that cannot be read stops with its place among
    the files, the error's type and its reason, and no part of its path.
    """
    known_ids = _text_known_ids(known_genome_ids)
    if isinstance(doc_or_path, (Path, str)):
        p = Path(doc_or_path)
        raw_text = p.read_text(encoding="utf-8")
        doc, parts, repeats = _read_json_parts(raw_text)
        require(repeats == 0, f"result file repeats keys: {repeats} extra {'copy' if repeats == 1 else 'copies'}")
    else:
        doc = doc_or_path
        raw_text = canonical_json_bytes(doc).decode("utf-8")
        # Decoding the written text gives each key as JSON spells it, a number key included.
        _, parts, _ = _read_json_parts(raw_text)

    require(isinstance(doc, dict), "result document must be a JSON object")
    fmt = doc.get("format")
    if fmt != RESULT_FORMAT:
        # The scan below never runs after this stop, so the stop reads the species files itself, once, and keeps
        # out each text ID the scan would match.
        species_ids = _species_file_ids(_load_scan(), species_json_paths)
        listed_ids = [*known_ids, *(gid for gid in species_ids if isinstance(gid, str))]
        raise BenchError(f"result format {_shown_value(fmt, listed_ids)} != {RESULT_FORMAT!r}")
    extra_top = set(doc) - RESULT_TOP_KEYS
    missing_top = RESULT_TOP_KEYS - set(doc)
    require(not extra_top, f"result holds {len(extra_top)} unlisted top-level key(s)")
    require(not missing_top, f"result missing top-level keys: {sorted(missing_top)}")

    forbidden = _walk_keys(doc)
    require(not forbidden, f"result holds {len(forbidden)} forbidden zero-ID/timing key(s)")

    counts = scan_text_zero_id(
        raw_text,
        known_genome_ids=known_ids,
        species_json_paths=species_json_paths,
        label="result",
        decoded_strings=parts,
    )
    return {
        "genome_id_hits": counts["genome_id_hits"],
        "banned_pattern_hits": counts["banned_pattern_hits"],
        "forbidden_key_hits": 0,
    }


def write_result_atomic(path: Path | str, doc: dict[str, Any], *, known_genome_ids: set[str] | None = None) -> str:
    """Validate hygiene and atomically write deterministic `grm-bench-result-v1` JSON bytes."""
    check_zero_id_hygiene(doc, known_genome_ids=known_genome_ids)
    raw = canonical_json_bytes(doc)
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp")
    tmp.write_bytes(raw)
    tmp.replace(p)
    return hashlib.sha256(raw).hexdigest()
