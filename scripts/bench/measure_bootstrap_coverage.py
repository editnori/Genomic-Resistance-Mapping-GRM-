"""Deterministic synthetic empirical 95% CI coverage generator for bootstrap settings.

Generates all 7 coverage rows reported on `docs/benchmark-harness.md` using
Python stdlib and NumPy only (zero real genomes, scores, or external files):
- 6 species-cluster bootstrap rows (6, 8, 10, 12, 15, and 20 clusters;
  200 synthetic cases each; base seed 20261203; species means N(0.80, 0.08^2),
  3 endpoints per species with N(0, 0.02^2) noise; true mean and median 0.80).
- 1 lineage-cluster bootstrap row (40 clusters x 10 genomes, 5 R and 5 S per
  cluster; 200 synthetic cases; seed 20261204; cluster R sensitivity
  Uniform(0.65, 0.95) with true mean 0.80, cluster S specificity
  Uniform(0.75, 0.95) with true mean 0.85, true BA 0.825).

Run from the repository root:
    python3 -I -B scripts/bench/measure_bootstrap_coverage.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.bench.pretrained import ProjectedEndpoint
from scripts.bench.protocol import SELECTION_ROLE_INTERNAL_CV, TIER_SUPPORTED_PRIMARY
from scripts.bench.score import (
    BOOTSTRAP_RESAMPLES,
    MIN_SPECIES_UNWARNED,
    lineage_cluster_bootstrap,
    species_cluster_bootstrap,
)

SPECIES_COVERAGE_SEED = 20261203
LINEAGE_COVERAGE_SEED = 20261204
SYNTHETIC_CASES = 200
SPECIES_CLUSTER_COUNTS: tuple[int, ...] = (6, 8, 10, 12, 15, 20)
SPECIES_ENDPOINTS_PER_CLUSTER = 3
SPECIES_TRUE_CENTER = 0.80
SPECIES_BETWEEN_SD = 0.08
SPECIES_WITHIN_SD = 0.02

LINEAGE_CLUSTERS = 40
LINEAGE_GENOMES_PER_CLUSTER = 10
LINEAGE_R_PER_CLUSTER = 5
LINEAGE_S_PER_CLUSTER = 5
LINEAGE_TRUE_SENS = 0.80
LINEAGE_TRUE_SPEC = 0.85
LINEAGE_TRUE_BA = 0.825


def measure_species_coverage_row(
    n_clusters: int,
    *,
    n_cases: int = SYNTHETIC_CASES,
    seed: int = SPECIES_COVERAGE_SEED,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
) -> dict[str, Any]:
    """Run `n_cases` synthetic species-cluster bootstrap cases for one cluster count."""
    rng = np.random.default_rng([seed, n_clusters])
    mean_covered = 0
    median_covered = 0
    warn_flag = n_clusters < MIN_SPECIES_UNWARNED

    for case_idx in range(n_cases):
        sp_means = rng.normal(SPECIES_TRUE_CENTER, SPECIES_BETWEEN_SD, size=n_clusters)
        vals_by_sp: dict[str, list[float]] = {}
        for i in range(n_clusters):
            noise = rng.normal(0.0, SPECIES_WITHIN_SD, size=SPECIES_ENDPOINTS_PER_CLUSTER)
            vals_by_sp[f"sp_{i:02d}"] = [float(sp_means[i] + e) for e in noise]
        res = species_cluster_bootstrap(
            vals_by_sp,
            f"coverage|species|{seed}|{n_clusters}|{case_idx}",
            n_resamples=n_resamples,
        )
        assert res["coarse_cluster_warning"] is warn_flag
        if res["mean_ci_lo"] <= SPECIES_TRUE_CENTER <= res["mean_ci_hi"]:
            mean_covered += 1
        if res["median_ci_lo"] <= SPECIES_TRUE_CENTER <= res["median_ci_hi"]:
            median_covered += 1

    mean_pct = 100.0 * mean_covered / n_cases
    median_pct = 100.0 * median_covered / n_cases
    return {
        "setting": f"Species, {n_clusters} clusters",
        "kind": "species",
        "n_clusters": n_clusters,
        "seed": seed,
        "cases": n_cases,
        "resamples": n_resamples,
        "mean_covered": mean_covered,
        "mean_pct": round(mean_pct, 1),
        "median_covered": median_covered,
        "median_pct": round(median_pct, 1),
        "coarse_cluster_warning": warn_flag,
        "markdown_row": (
            f"| Species, {n_clusters} clusters | {n_cases} | "
            f"mean {mean_covered}/{n_cases} ({mean_pct:.1f}%), "
            f"median {median_covered}/{n_cases} ({median_pct:.1f}%) | "
            f"`{'true' if warn_flag else 'false'}` |"
        ),
    }


def measure_lineage_coverage_row(
    *,
    n_clusters: int = LINEAGE_CLUSTERS,
    n_cases: int = SYNTHETIC_CASES,
    seed: int = LINEAGE_COVERAGE_SEED,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
) -> dict[str, Any]:
    """Run `n_cases` synthetic lineage-cluster bootstrap cases (40 clusters x 10 genomes)."""
    rng = np.random.default_rng(seed)
    n_total = n_clusters * LINEAGE_GENOMES_PER_CLUSTER
    gids = tuple(f"syn_cov_{i:04d}" for i in range(n_total))
    truth = tuple(
        (j < LINEAGE_R_PER_CLUSTER)
        for _ in range(n_clusters)
        for j in range(LINEAGE_GENOMES_PER_CLUSTER)
    )
    lineages = tuple(
        g for g in range(n_clusters) for _ in range(LINEAGE_GENOMES_PER_CLUSTER)
    )
    fold_of = tuple(0 for _ in range(n_total))

    ba_covered = 0
    sens_covered = 0
    spec_covered = 0

    for case_idx in range(n_cases):
        p_r = rng.uniform(0.65, 0.95, size=n_clusters)
        p_s = rng.uniform(0.75, 0.95, size=n_clusters)
        u = rng.random(size=(n_clusters, LINEAGE_GENOMES_PER_CLUSTER))
        calls_list: list[str] = []
        for g in range(n_clusters):
            for j in range(LINEAGE_R_PER_CLUSTER):
                calls_list.append("R" if u[g, j] < p_r[g] else "S")
            for j in range(LINEAGE_R_PER_CLUSTER, LINEAGE_GENOMES_PER_CLUSTER):
                calls_list.append("S" if u[g, j] < p_s[g] else "R")

        ep = ProjectedEndpoint(
            dataset="mycobacterium_tuberculosis__rifampin",
            species_slug="mycobacterium_tuberculosis",
            canonical_drug="rifampin",
            split_scheme="lineage",
            selection_role=SELECTION_ROLE_INTERNAL_CV,
            support_tier=TIER_SUPPORTED_PRIMARY,
            unsupported_reason="-",
            reading="who_assoc",
            genome_ids=gids,
            truth=truth,
            lineages=lineages,
            calls=tuple(calls_list),
            fold_of=fold_of,
            in_m=False,
        )
        res = lineage_cluster_bootstrap(
            [ep],
            f"coverage|lineage|{seed}|{n_clusters}|{case_idx}",
            n_resamples=n_resamples,
        )
        ep_ci = res["per_endpoint"][ep.dataset]
        ba_ci = ep_ci["balanced_accuracy"]
        sens_ci = ep_ci["sensitivity"]
        spec_ci = ep_ci["specificity"]
        if ba_ci["ci_lo"] is not None and ba_ci["ci_lo"] <= LINEAGE_TRUE_BA <= ba_ci["ci_hi"]:
            ba_covered += 1
        if sens_ci["ci_lo"] is not None and sens_ci["ci_lo"] <= LINEAGE_TRUE_SENS <= sens_ci["ci_hi"]:
            sens_covered += 1
        if spec_ci["ci_lo"] is not None and spec_ci["ci_lo"] <= LINEAGE_TRUE_SPEC <= spec_ci["ci_hi"]:
            spec_covered += 1

    ba_pct = 100.0 * ba_covered / n_cases
    sens_pct = 100.0 * sens_covered / n_cases
    spec_pct = 100.0 * spec_covered / n_cases
    return {
        "setting": f"Lineage, {n_clusters} clusters",
        "kind": "lineage",
        "n_clusters": n_clusters,
        "seed": seed,
        "cases": n_cases,
        "resamples": n_resamples,
        "ba_covered": ba_covered,
        "ba_pct": round(ba_pct, 1),
        "sens_covered": sens_covered,
        "sens_pct": round(sens_pct, 1),
        "spec_covered": spec_covered,
        "spec_pct": round(spec_pct, 1),
        "coarse_cluster_warning": None,
        "markdown_row": (
            f"| Lineage, {n_clusters} clusters | {n_cases} | "
            f"BA {ba_covered}/{n_cases} ({ba_pct:.1f}%), "
            f"sens {sens_covered}/{n_cases} ({sens_pct:.1f}%), "
            f"spec {spec_covered}/{n_cases} ({spec_pct:.1f}%) | N/A |"
        ),
    }


def measure_all_coverage_rows(
    *,
    n_cases: int = SYNTHETIC_CASES,
    n_resamples: int = BOOTSTRAP_RESAMPLES,
) -> list[dict[str, Any]]:
    rows = [
        measure_species_coverage_row(k, n_cases=n_cases, n_resamples=n_resamples)
        for k in SPECIES_CLUSTER_COUNTS
    ]
    rows.append(measure_lineage_coverage_row(n_cases=n_cases, n_resamples=n_resamples))
    return rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="measure_bootstrap_coverage.py",
        description="Reproduce all 7 empirical 95% CI bootstrap coverage rows in docs/benchmark-harness.md.",
    )
    ap.add_argument("--cases", type=int, default=SYNTHETIC_CASES)
    ap.add_argument("--resamples", type=int, default=BOOTSTRAP_RESAMPLES)
    ap.add_argument("--format", choices=("json", "markdown"), default="json")
    args = ap.parse_args(argv)

    rows = measure_all_coverage_rows(n_cases=args.cases, n_resamples=args.resamples)
    if args.format == "markdown":
        print("| Bootstrap setting | Synthetic cases | Measured 95% CI coverage | `coarse_cluster_warning` |")
        print("| --- | --- | --- | --- |")
        for r in rows:
            print(r["markdown_row"])
    else:
        print(json.dumps(rows, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
