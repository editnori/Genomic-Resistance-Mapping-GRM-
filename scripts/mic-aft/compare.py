"""Predeclared paired contrast scorer for MIC AFT and AMR-hybrid arms.

  python3 -I scripts/mic-aft/compare.py --out DIR --suite <stage1|stage2|all|hetero> [--results N] [--lineage N] [--study N] [--species N] SCORE_DIR...

Each SCORE_DIR is one species' score folder written by scripts/mic-aft/score.py,
holding scores.tsv and checks.tsv, with expect.tsv in the folder above it.

Predeclared contrast suites:
  - stage1:
      C0: twin - released               (seeds 45-47 vs 42-44 null control)
      C1: grouped-holdout - released
      C2: censored-screen - grouped-holdout
      C3: aft - censored-screen
      C4: aft - median
  - stage2:
      C5: aft-amr - aft
      C6: linear-aft-amr - aft-amr
      C7: amr-plus-k31-resid - aft-amr
  - all:
      C0 through C7 combined; the ONE deciding Holm family is these 8 lineage
      contrasts read together at constant level 0.05 (no CLI option changes
      the level). Stage-only suites leave holm_p and holm_below_0.05 blank and
      print their stage-subset Holm values in secondary_holm_p and
      secondary_holm_below_0.05 without deciding.
  - hetero (exploratory, non-deciding):
      C8: hetero-aft-amr - linear-aft-amr
      Standalone exploratory contrast outside the C0-C7 deciding family;
      always leaves holm_p and holm_below_0.05 blank and marks decides as
      "no, exploratory non-deciding".

Rules:
  1. Primary metric is EA-exact as an exact Fraction three-draw mean over paired
     seeds 42, 43 and 44 (and 45, 46 and 47 for twin).
  2. A dataset enters a contrast only when both sides are defined at all three
     paired draws on identical test rows (with at least 10 genomes per draw).
     Excluded datasets are logged in left_out.tsv with explicit reasons; no
     seed is dropped or imputed.
  3. Per contrast: compared, better (> +0.02), same ([-0.02, +0.02]), worse
     (< -0.02), exact median difference, 4,000-resample species-cluster 95% CI
     seeded deterministically with "micaft-20261128|<suite>|<split>|<pair>|<metric>"
     using rng.randrange over the sorted species list (one draw per species),
     one-sided exact binomial sign test, and Holm step-down adjustment at
     constant level 0.05 over the one deciding 8-contrast lineage family
     (--suite all; stage-only runs print secondary Holm values without deciding,
     and study split does not decide).
  4. Secondary probabilistic contrasts (nll_pairs.tsv) for contrasts where both
     sides are probabilistic (C5, C6, C7): reports nll_reduction = second - first
     (positive means the first arm has lower held-out interval NLL), median,
     4,000-resample species-cluster 95% CI, and one-sided sign-test p-value.
  5. Censor-type summary (censor_summary.tsv): per arm and split, pooled and
     median agreement and interval NLL broken down by All, Exact, AtMost and Above.
  6. Reused 100-lineage and 28-study BV-BRC cohorts are explicitly labeled as
     a retrospective split inside one database, for research use, not external
     validation.
  7. Outputs hold aggregates only: zero genome IDs, zero sequences, zero
     gene/element names, and zero figures over fewer than 10 genomes. Standard
     library only; run with python3 -I.
"""

import argparse
import csv
import math
import os
import random
import re
import statistics
import sys
from fractions import Fraction

SAME = Fraction(1, 50)
RESAMPLES = 4000
LOW_RANK = round(0.025 * (RESAMPLES - 1))  # 100: 101st and 3,900th sorted resamples
ALPHA = Fraction(1, 20)  # Constant decision level 0.05 (no CLI override).
MIN_FIGURE_N = 10
SEED_TEMPLATE = "micaft-20261128|<suite>|<split>|<pair>|<metric>"
ASCII_COUNT_RE = re.compile(r"[0-9]+", re.ASCII)
ASCII_DECIMAL_RE = re.compile(r"-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?", re.ASCII)

SPLITS = ["lineage", "study"]
DRAW_SEEDS = ["42", "43", "44"]
TWIN_SEEDS = ["45", "46", "47"]
SEEDS = DRAW_SEEDS + TWIN_SEEDS

FITTABLE_ARMS = frozenset({
    "released", "ordered", "grouped-holdout", "censored-screen",
    "aft", "aft-amr", "linear-aft-amr", "hetero-aft-amr", "amr-plus-k31-resid",
})
PROBABILISTIC_ARMS = frozenset({
    "aft", "aft-amr", "linear-aft-amr", "hetero-aft-amr", "amr-plus-k31-resid",
})

ALL_VALUES = [
    ("released", "released", DRAW_SEEDS),
    ("median", "median", DRAW_SEEDS),
    ("grouped-holdout", "grouped-holdout", DRAW_SEEDS),
    ("censored-screen", "censored-screen", DRAW_SEEDS),
    ("aft", "aft", DRAW_SEEDS),
    ("aft-amr", "aft-amr", DRAW_SEEDS),
    ("linear-aft-amr", "linear-aft-amr", DRAW_SEEDS),
    ("hetero-aft-amr", "hetero-aft-amr", DRAW_SEEDS),
    ("amr-plus-k31-resid", "amr-plus-k31-resid", DRAW_SEEDS),
    ("twin", "released", TWIN_SEEDS),
]
VALUE_BY_NAME = {name: (arm, seeds) for name, arm, seeds in ALL_VALUES}

SUITE_PAIRS = {
    "stage1": [
        ("C0", "twin", "released"),
        ("C1", "grouped-holdout", "released"),
        ("C2", "censored-screen", "grouped-holdout"),
        ("C3", "aft", "censored-screen"),
        ("C4", "aft", "median"),
    ],
    "stage2": [
        ("C5", "aft-amr", "aft"),
        ("C6", "linear-aft-amr", "aft-amr"),
        ("C7", "amr-plus-k31-resid", "aft-amr"),
    ],
    "all": [
        ("C0", "twin", "released"),
        ("C1", "grouped-holdout", "released"),
        ("C2", "censored-screen", "grouped-holdout"),
        ("C3", "aft", "censored-screen"),
        ("C4", "aft", "median"),
        ("C5", "aft-amr", "aft"),
        ("C6", "linear-aft-amr", "aft-amr"),
        ("C7", "amr-plus-k31-resid", "aft-amr"),
    ],
    "hetero": [
        ("C8", "hetero-aft-amr", "linear-aft-amr"),
    ],
}

BESIDE = [
    ("category_agreement", "category_count", "category_n"),
    ("very_major_rate", "very_major_count", "very_major_n"),
    ("major_rate", "major_count", "major_n"),
]
CENSOR_SPECS = [
    ("All", "ea_all_count", "ea_all_n", "interval_nll", "interval_nll_n"),
    ("Exact", "ea_exact_count", "ea_exact_n", "interval_nll_exact", "interval_nll_exact_n"),
    ("AtMost", "ea_atmost_count", "ea_atmost_n", "interval_nll_atmost", "interval_nll_atmost_n"),
    ("Above", "ea_above_count", "ea_above_n", "interval_nll_above", "interval_nll_above_n"),
]
COHORT_COUNT_COLS = (
    "folds", "folds_scored",
    "ea_all_n", "ea_exact_n", "ea_atmost_n", "ea_above_n",
    "category_n", "very_major_n", "major_n",
)
NLL_COLS = (
    "interval_nll", "interval_nll_n",
    "interval_nll_exact", "interval_nll_exact_n",
    "interval_nll_atmost", "interval_nll_atmost_n",
    "interval_nll_above", "interval_nll_above_n",
)

EXPECT_COLUMNS = ["dataset", "species_slug", "antibiotic", "split", "plan", "seed", "arms", "file"]
CHECK_COLUMNS = [
    "dataset", "split", "plan", "seed", "file",
    "exists", "format", "fingerprint", "plan_and_arms",
    "fold_counts", "median_check", "predictions",
    "zero_tree_check", "nll_check", "program_check",
    "ok",
]
SCORE_COLUMNS = [
    "dataset", "species_slug", "antibiotic", "split", "plan", "seed", "draw", "arm",
    "unavailable", "folds", "folds_scored", "folds_undefined", "folds_without_breakpoint",
    "ea_exact", "ea_exact_count", "ea_exact_n",
    "ea_all", "ea_all_count", "ea_all_n",
    "ea_atmost", "ea_atmost_count", "ea_atmost_n",
    "ea_above", "ea_above_count", "ea_above_n",
    "interval_nll", "interval_nll_n",
    "interval_nll_exact", "interval_nll_exact_n",
    "interval_nll_atmost", "interval_nll_atmost_n",
    "interval_nll_above", "interval_nll_above_n",
    "category_agreement", "category_count", "category_n",
    "very_major_rate", "very_major_count", "very_major_n",
    "major_rate", "major_count", "major_n",
    "ea_exact_reads", "category_reads",
]

PAIR_COLUMNS = [
    "suite", "split", "pair", "first", "second",
    "datasets", "compared", "left_out", "better", "same", "worse",
    "species", "median_difference", "median_exact", "interval_low", "interval_high",
    "median_sign", "sign_p_one_sided", "holm_p", "holm_below_0.05",
    "secondary_holm_p", "secondary_holm_below_0.05",
    "decides", "seed_string", "reads",
]
NLL_PAIR_COLUMNS = [
    "suite", "split", "pair", "first", "second",
    "datasets", "compared", "left_out", "improved", "tied", "worsened",
    "species", "median_nll_reduction", "interval_low", "interval_high",
    "median_sign", "sign_p_one_sided", "role", "seed_string", "reads",
]
CENSOR_COLUMNS = [
    "split", "arm", "censor", "datasets",
    "ea_defined", "ea_median", "ea_pooled", "ea_pooled_count", "ea_pooled_n",
    "nll_defined", "nll_median", "nll_pooled", "nll_pooled_n",
    "reads",
]
LEFT_OUT_COLUMNS = [
    "suite", "split", "pair", "metric", "first", "second", "dataset", "species_slug", "reason",
]

EA_READS = "MIC values only"
NLL_READS = "MIC values and censor bounds only"
BESIDE_READS = "R and S labels and the training breakpoint"
COHORT_SCOPE = (
    "reused 100-lineage and 28-study BV-BRC cohorts: a retrospective split inside one database, "
    "for research use, not external validation"
)


class Stop(Exception):
    """An input condition the scorer refuses to read past."""


def suite_values(suite: str):
    names = set()
    for _, first, second in SUITE_PAIRS[suite]:
        names.add(first)
        names.add(second)
    return [v for v in ALL_VALUES if v[0] in names]


def suite_nll_pairs(suite: str):
    return [
        (pair, first, second)
        for pair, first, second in SUITE_PAIRS[suite]
        if first in PROBABILISTIC_ARMS and second in PROBABILISTIC_ARMS
    ]


def required_seed_arms(suite: str):
    return {
        (seed, score_arm)
        for _, score_arm, seeds in suite_values(suite)
        for seed in seeds
    }


def seed_string(suite: str, split: str, pair: str, metric: str) -> str:
    return (
        SEED_TEMPLATE
        .replace("<suite>", suite)
        .replace("<split>", split)
        .replace("<pair>", pair)
        .replace("<metric>", metric)
    )


# ---------------------------------------------------------------- inputs

def read_tsv(path, columns):
    if not os.path.isfile(path):
        raise Stop(f"{path}: missing")
    try:
        with open(path, newline="", encoding="utf-8") as f:
            reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
            rows = list(reader)
    except (OSError, UnicodeDecodeError, csv.Error) as e:
        raise Stop(f"{path}: cannot read ({e})") from None
    if not rows or rows[0] != columns:
        raise Stop(f"{path}: columns {rows[0] if rows else []}, want {columns}")
    out = []
    for i, cells in enumerate(rows[1:], start=2):
        if len(cells) != len(columns):
            raise Stop(f"{path}: line {i} has {len(cells)} cells, want {len(columns)}")
        out.append(dict(zip(columns, cells)))
    return out


def keyed(rows, key, path):
    out = {}
    for r in rows:
        k = tuple(r[c] for c in key)
        if k in out:
            raise Stop(f"{path}: row {k} twice")
        out[k] = r
    return out


def parse_arms(arms_text, where):
    parts = arms_text.split(",") if arms_text else []
    if not parts or len(parts) != len(set(parts)) or not all(a in FITTABLE_ARMS for a in parts):
        raise Stop(f"{where}: invalid arms {arms_text!r}")
    return parts


def read_species(score_dir, suite: str):
    """One species' rows: (species_slug, {(dataset, split): {(seed, arm): score row}}, results)."""
    expect_path = os.path.join(os.path.dirname(os.path.normpath(score_dir)), "expect.tsv")
    checks_path = os.path.join(score_dir, "checks.tsv")
    scores_path = os.path.join(score_dir, "scores.tsv")
    expect = read_tsv(expect_path, EXPECT_COLUMNS)
    checks = read_tsv(checks_path, CHECK_COLUMNS)
    scores = read_tsv(scores_path, SCORE_COLUMNS)
    if not expect:
        raise Stop(f"{expect_path}: no result listed")
    species = {r["species_slug"] for r in expect}
    if len(species) != 1:
        raise Stop(f"{expect_path}: species {sorted(species)}, want one")
    (slug,) = species

    exp = keyed(expect, ["dataset", "split", "seed"], expect_path)
    plan_of = {}
    ab_of = {}
    want_scores = set()
    for (dataset, split, seed), r in exp.items():
        if split not in SPLITS or seed not in SEEDS:
            raise Stop(f"{expect_path}: {dataset} {split} seed {seed} is not in the reading")
        arms = parse_arms(r["arms"], f"{expect_path}: {dataset} {split} seed {seed}")
        plan_of[(dataset, split, seed)] = r["plan"]
        ab_of[(dataset, split, seed)] = r["antibiotic"]
        for arm in ["median"] + arms:
            want_scores.add((dataset, split, seed, arm))

    sets = sorted({(d, s) for d, s, _ in exp})
    req = required_seed_arms(suite)
    for d, s in sets:
        for seed, arm in sorted(req):
            if (d, s, seed) not in exp:
                raise Stop(f"{expect_path}: {d} {s} lacks required seed {seed} for suite {suite}")
            if (d, s, seed, arm) not in want_scores:
                raise Stop(f"{expect_path}: {d} {s} seed {seed} lacks required arm {arm} for suite {suite}")

    chk = keyed(checks, ["dataset", "split", "plan", "seed", "file"], checks_path)
    want_checks = {tuple(r[c] for c in ["dataset", "split", "plan", "seed", "file"]) for r in expect}
    for k in sorted(want_checks - set(chk)):
        raise Stop(f"{checks_path}: lacks the row of {k}")
    for k in sorted(set(chk) - want_checks):
        raise Stop(f"{checks_path}: holds {k}, which expect.tsv does not list")
    for k, r in sorted(chk.items()):
        if r["ok"] != "yes":
            raise Stop(f"{checks_path}: {k} is not ok")

    sc = keyed(scores, ["dataset", "split", "seed", "arm"], scores_path)
    for k in sorted(want_scores - set(sc)):
        raise Stop(f"{scores_path}: lacks the row of {k}")
    for k in sorted(set(sc) - want_scores):
        raise Stop(f"{scores_path}: holds {k}, which expect.tsv does not list")

    by_set = {}
    for (d, s, seed, arm), r in sc.items():
        if r["species_slug"] != slug:
            raise Stop(f"{scores_path}: {d} {s} seed {seed} {arm} is species {r['species_slug']}")
        if r["plan"] != plan_of[(d, s, seed)]:
            raise Stop(
                f"{scores_path}: {d} {s} seed {seed} {arm} has plan {r['plan']}, "
                f"expect.tsv {plan_of[(d, s, seed)]}"
            )
        if r["antibiotic"] != ab_of[(d, s, seed)]:
            raise Stop(
                f"{scores_path}: {d} {s} seed {seed} {arm} has antibiotic {r['antibiotic']!r}, "
                f"expect.tsv {ab_of[(d, s, seed)]!r}"
            )
        if r["draw"] != ("draw" if seed in DRAW_SEEDS else "twin"):
            raise Stop(f"{scores_path}: {d} {s} seed {seed} {arm} is marked {r['draw']}")
        validate_score_row(r, f"{scores_path}: {d} {s} seed {seed} {arm}")
        by_set.setdefault((d, s), {})[(seed, arm)] = r

    for (d, s), rows in by_set.items():
        names = {r["antibiotic"] for r in rows.values()}
        if len(names) != 1 or "" in names:
            raise Stop(f"{scores_path}: {d} {s} has antibiotic {sorted(names)}")
        by_seed = {}
        for (seed, arm), r in rows.items():
            by_seed.setdefault(seed, []).append((arm, r))
        for seed, arm_rows in sorted(by_seed.items()):
            ref_arm, ref = arm_rows[0]
            ref_counts = tuple(ref[c] for c in COHORT_COUNT_COLS)
            for arm, r in arm_rows[1:]:
                got_counts = tuple(r[c] for c in COHORT_COUNT_COLS)
                if got_counts != ref_counts:
                    raise Stop(
                        f"{scores_path}: {d} {s} seed {seed} cohort counts differ between "
                        f"{ref_arm} and {arm}"
                    )
    return slug, by_set, len(expect)


def read_all(score_dirs, suite: str):
    """{(dataset, split): rows} over every species, sorted species, and result count."""
    by_set, species, results = {}, [], 0
    for score_dir in score_dirs:
        slug, rows, n = read_species(score_dir, suite)
        if slug in species:
            raise Stop(f"{score_dir}: species {slug} twice")
        species.append(slug)
        for key in rows:
            if key in by_set:
                raise Stop(f"{score_dir}: {key} twice")
        by_set.update(rows)
        results += n
    return by_set, sorted(species), results


# ---------------------------------------------------------------- math & rules

def integer(cell, what):
    if not ASCII_COUNT_RE.fullmatch(cell):
        raise Stop(f"{what}: {cell!r} is not a count")
    return int(cell)


def exact_decimal(cell, what):
    if not ASCII_DECIMAL_RE.fullmatch(cell):
        raise Stop(f"{what}: {cell!r} is not a finite number")
    try:
        val = float(cell)
        if not math.isfinite(val):
            raise ValueError("non-finite")
        return Fraction(cell)
    except (ValueError, OverflowError, ZeroDivisionError):
        raise Stop(f"{what}: {cell!r} is not a finite number") from None


def validate_score_row(row, where):
    """Fail-closed validation of numeric and cross-count invariants on every scores.tsv row."""
    if row["unavailable"] not in ("yes", "no"):
        raise Stop(f"{where}: unavailable={row['unavailable']!r} must be 'yes' or 'no'")
    is_unavail = row["unavailable"] == "yes"
    fold_vals = {}
    for col in ("folds", "folds_scored", "folds_undefined", "folds_without_breakpoint"):
        val = integer(row[col], where)
        if val < 0:
            raise Stop(f"{where}: negative {col}={val}")
        fold_vals[col] = val
    if fold_vals["folds_scored"] > fold_vals["folds"]:
        raise Stop(f"{where}: folds_scored={fold_vals['folds_scored']} exceeds folds={fold_vals['folds']}")
    if fold_vals["folds_undefined"] > fold_vals["folds_scored"]:
        raise Stop(
            f"{where}: folds_undefined={fold_vals['folds_undefined']} "
            f"exceeds folds_scored={fold_vals['folds_scored']}"
        )
    if fold_vals["folds_without_breakpoint"] > fold_vals["folds_scored"]:
        raise Stop(
            f"{where}: folds_without_breakpoint={fold_vals['folds_without_breakpoint']} "
            f"exceeds folds_scored={fold_vals['folds_scored']}"
        )
    folds_undef = fold_vals["folds_undefined"]
    folds_no_bp = fold_vals["folds_without_breakpoint"]
    avail = (not is_unavail) and folds_undef == 0

    ea_ns = {}
    ea_cs = {}
    for c_col, n_col in (
        ("ea_exact_count", "ea_exact_n"),
        ("ea_all_count", "ea_all_n"),
        ("ea_atmost_count", "ea_atmost_n"),
        ("ea_above_count", "ea_above_n"),
    ):
        n = integer(row[n_col], where)
        if n < 0:
            raise Stop(f"{where}: negative {n_col}={n}")
        ea_ns[n_col] = n
        if avail:
            if n >= MIN_FIGURE_N:
                if row[c_col] == "":
                    raise Stop(f"{where}: blank {c_col} with {n_col}={n}")
                c = integer(row[c_col], where)
                if c < 0 or c > n:
                    raise Stop(f"{where}: {c_col}={c} outside [0, {n}]")
                ea_cs[c_col] = c
            else:
                if row[c_col] != "":
                    raise Stop(f"{where}: non-blank {c_col} with {n_col}={n} < {MIN_FIGURE_N}")
        elif is_unavail:
            if row[c_col] != "":
                raise Stop(f"{where}: non-blank {c_col} on unavailable arm")
        elif row[c_col] != "":
            c = integer(row[c_col], where)
            if c < 0 or c > n:
                raise Stop(f"{where}: {c_col}={c} outside [0, {n}]")

    if ea_ns["ea_exact_n"] + ea_ns["ea_atmost_n"] + ea_ns["ea_above_n"] != ea_ns["ea_all_n"]:
        raise Stop(
            f"{where}: stratum denominators "
            f"{ea_ns['ea_exact_n']}+{ea_ns['ea_atmost_n']}+{ea_ns['ea_above_n']} != ea_all_n={ea_ns['ea_all_n']}"
        )
    if avail and ea_ns["ea_all_n"] >= MIN_FIGURE_N:
        known_c = 0
        blank_n = 0
        for c_col, n_col in (
            ("ea_exact_count", "ea_exact_n"),
            ("ea_atmost_count", "ea_atmost_n"),
            ("ea_above_count", "ea_above_n"),
        ):
            if ea_ns[n_col] >= MIN_FIGURE_N:
                known_c += ea_cs[c_col]
            elif ea_ns[n_col] > 0:
                blank_n += ea_ns[n_col]
        c_all = ea_cs["ea_all_count"]
        if blank_n == 0:
            if known_c != c_all:
                raise Stop(f"{where}: stratum counts sum to {known_c} != ea_all_count={c_all}")
        elif not (known_c <= c_all <= known_c + blank_n):
            raise Stop(
                f"{where}: ea_all_count={c_all} inconsistent with strata [{known_c}, {known_c + blank_n}]"
            )

    cat_ns = {}
    cat_cs = {}
    for c_col, n_col in (
        ("category_count", "category_n"),
        ("very_major_count", "very_major_n"),
        ("major_count", "major_n"),
    ):
        n = integer(row[n_col], where)
        if n < 0:
            raise Stop(f"{where}: negative {n_col}={n}")
        cat_ns[n_col] = n
        if avail:
            if n >= MIN_FIGURE_N:
                if row[c_col] == "":
                    if folds_no_bp == 0:
                        raise Stop(f"{where}: blank {c_col} with {n_col}={n}")
                else:
                    c = integer(row[c_col], where)
                    if c < 0 or c > n:
                        raise Stop(f"{where}: {c_col}={c} outside [0, {n}]")
                    cat_cs[c_col] = c
            else:
                if row[c_col] != "":
                    raise Stop(f"{where}: non-blank {c_col} with {n_col}={n} < {MIN_FIGURE_N}")
        elif is_unavail:
            if row[c_col] != "":
                raise Stop(f"{where}: non-blank {c_col} on unavailable arm")
        elif row[c_col] != "":
            c = integer(row[c_col], where)
            if c < 0 or c > n:
                raise Stop(f"{where}: {c_col}={c} outside [0, {n}]")

    if cat_ns["category_n"] != ea_ns["ea_all_n"]:
        raise Stop(f"{where}: category_n={cat_ns['category_n']} != ea_all_n={ea_ns['ea_all_n']}")
    if cat_ns["very_major_n"] + cat_ns["major_n"] != cat_ns["category_n"]:
        raise Stop(
            f"{where}: very_major_n+major_n="
            f"{cat_ns['very_major_n'] + cat_ns['major_n']} != category_n={cat_ns['category_n']}"
        )
    if (
        avail
        and folds_no_bp == 0
        and len(cat_cs) == 3
        and cat_cs["category_count"] != (cat_ns["very_major_n"] - cat_cs["very_major_count"])
        + (cat_ns["major_n"] - cat_cs["major_count"])
    ):
        raise Stop(f"{where}: category_count inconsistent with very_major_count and major_count")

    if row["arm"] in PROBABILISTIC_ARMS:
        for nll_col, n_col, ea_n_col in (
            ("interval_nll", "interval_nll_n", "ea_all_n"),
            ("interval_nll_exact", "interval_nll_exact_n", "ea_exact_n"),
            ("interval_nll_atmost", "interval_nll_atmost_n", "ea_atmost_n"),
            ("interval_nll_above", "interval_nll_above_n", "ea_above_n"),
        ):
            if row[n_col] == "":
                raise Stop(f"{where}: blank {n_col} for probabilistic arm")
            n = integer(row[n_col], where)
            if n < 0:
                raise Stop(f"{where}: negative {n_col}={n}")
            if n != ea_ns[ea_n_col]:
                raise Stop(f"{where}: {n_col}={n} != {ea_n_col}={ea_ns[ea_n_col]}")
            if avail:
                if n >= MIN_FIGURE_N:
                    if row[nll_col] == "":
                        raise Stop(f"{where}: blank {nll_col} with {n_col}={n}")
                    val = exact_decimal(row[nll_col], where)
                    if val < 0:
                        raise Stop(f"{where}: negative {nll_col}={row[nll_col]}")
                elif row[nll_col] != "":
                    raise Stop(f"{where}: non-blank {nll_col} with {n_col}={n} < {MIN_FIGURE_N}")
            elif is_unavail:
                if row[nll_col] != "":
                    raise Stop(f"{where}: non-blank {nll_col} on unavailable arm")
            elif row[nll_col] != "":
                val = exact_decimal(row[nll_col], where)
                if val < 0:
                    raise Stop(f"{where}: negative {nll_col}={row[nll_col]}")
    else:
        for col in NLL_COLS:
            if row[col] != "":
                raise Stop(f"{where}: non-blank {col} on non-probabilistic arm")


def draw_fraction(row, count_col, n_col, empty_reason):
    where = f"{row['dataset']} {row['split']} seed {row['seed']} {row['arm']}"
    folds_undef = integer(row["folds_undefined"], where)
    if folds_undef < 0:
        raise Stop(f"{where}: negative folds_undefined={folds_undef}")
    if row["unavailable"] == "yes":
        if row[n_col] != "" and integer(row[n_col], where) < 0:
            raise Stop(f"{where}: negative {n_col}={row[n_col]}")
        return None, f"unavailable at seed {row['seed']}"
    if folds_undef > 0:
        return None, f"{row['folds_undefined']} fold(s) undefined at seed {row['seed']}"
    n = integer(row[n_col], where)
    if n < 0:
        raise Stop(f"{where}: negative {n_col}={n}")
    if n == 0:
        return None, f"{empty_reason} at seed {row['seed']}"
    if n < MIN_FIGURE_N:
        return None, f"fewer than {MIN_FIGURE_N} genomes ({n}) at seed {row['seed']}"
    if row[count_col] == "":
        raise Stop(f"{where}: blank {count_col} with {n_col}={n}")
    c = integer(row[count_col], where)
    if c < 0 or c > n:
        raise Stop(f"{where}: {count_col}={c} outside [0, {n}]")
    return Fraction(c, n), None


def arm_ea_value(rows, arm, seeds, count_col="ea_exact_count", n_col="ea_exact_n",
                 empty_reason="no exact MIC tested"):
    """(three-draw Fraction mean, count sum, n sum, None) or (None, None, None, why)."""
    values, why = [], []
    count = n = 0
    for seed in seeds:
        row = rows[(seed, arm)]
        v, reason = draw_fraction(row, count_col, n_col, empty_reason)
        if v is None:
            why.append(reason)
        else:
            values.append(v)
            count += int(row[count_col])
            n += int(row[n_col])
    if why:
        return None, None, None, "; ".join(why)
    return sum(values) / len(values), count, n, None


def arm_nll_value(rows, arm, seeds, nll_col="interval_nll", n_col="interval_nll_n"):
    """(three-draw Fraction mean, weighted sum, n sum, None) or (None, None, None, why)."""
    values, why = [], []
    weighted = Fraction(0)
    n_total = 0
    for seed in seeds:
        row = rows[(seed, arm)]
        where = f"{row['dataset']} {row['split']} seed {seed} {arm}"
        folds_undef = integer(row["folds_undefined"], where)
        if folds_undef < 0:
            raise Stop(f"{where}: negative folds_undefined={folds_undef}")
        if row["unavailable"] == "yes":
            if row[n_col] != "" and integer(row[n_col], where) < 0:
                raise Stop(f"{where}: negative {n_col}={row[n_col]}")
            why.append(f"unavailable at seed {seed}")
            continue
        if folds_undef > 0:
            why.append(f"{row['folds_undefined']} fold(s) undefined at seed {seed}")
            continue
        if row[n_col] == "":
            raise Stop(f"{where}: blank {n_col} for available probabilistic arm")
        n = integer(row[n_col], where)
        if n < 0:
            raise Stop(f"{where}: negative {n_col}={n}")
        if n == 0:
            why.append(f"no tested rows for {nll_col} at seed {seed}")
            continue
        if n < MIN_FIGURE_N:
            why.append(f"fewer than {MIN_FIGURE_N} genomes ({n}) for {nll_col} at seed {seed}")
            continue
        if row[nll_col] == "":
            raise Stop(f"{where}: blank {nll_col} with {n_col}={n}")
        val = exact_decimal(row[nll_col], where)
        if val < 0:
            raise Stop(f"{where}: negative {nll_col}={row[nll_col]}")
        values.append(val)
        weighted += val * n
        n_total += n
    if why:
        return None, None, None, "; ".join(why)
    return sum(values) / len(values), weighted, n_total, None


def beside_value(rows, arm, seeds, count_col, n_col):
    values = []
    count = n = 0
    for seed in seeds:
        row = rows[(seed, arm)]
        where = f"{row['dataset']} {row['split']} seed {seed} {arm}"
        folds_undef = integer(row["folds_undefined"], where)
        if folds_undef < 0:
            raise Stop(f"{where}: negative folds_undefined={folds_undef}")
        folds_no_bp = integer(row["folds_without_breakpoint"], where)
        if folds_no_bp < 0:
            raise Stop(f"{where}: negative folds_without_breakpoint={folds_no_bp}")
        if row["unavailable"] == "yes" or folds_undef > 0:
            return None, None, None
        d = integer(row[n_col], where)
        if d < 0:
            raise Stop(f"{where}: negative {n_col}={d}")
        if d < MIN_FIGURE_N:
            return None, None, None
        if row[count_col] == "":
            if folds_no_bp > 0:
                return None, None, None
            raise Stop(f"{where}: blank {count_col} with {n_col}={d}")
        c = integer(row[count_col], where)
        if c < 0 or c > d:
            raise Stop(f"{where}: {count_col}={c} outside [0, {d}]")
        values.append(Fraction(c, d))
        count, n = count + c, n + d
    return sum(values) / len(values), count, n


def count_class(diff: Fraction) -> str:
    """better above 0.02, worse below -0.02, else same."""
    if diff > SAME:
        return "better"
    if diff < -SAME:
        return "worse"
    return "same"


def sign_p(better: int, worse: int) -> Fraction:
    """One-sided exact binomial P(X >= better), X ~ Bin(better + worse, 1/2)."""
    n = better + worse
    if n == 0:
        return Fraction(1)
    return Fraction(sum(math.comb(n, i) for i in range(better, n + 1)), 2 ** n)


def holm(ps):
    """Holm step-down adjusted p-values, returned in input order."""
    m = len(ps)
    order = sorted(range(m), key=lambda i: (ps[i], i))
    out, running = [None] * m, Fraction(0)
    for rank, i in enumerate(order):
        running = max(running, min(Fraction(1), (m - rank) * ps[i]))
        out[i] = running
    return out


def species_interval(by_species, seed: str):
    """4,000 species-cluster resamples read at the 101st and 3,900th sorted medians."""
    sp = sorted(by_species)
    if not sp:
        return None
    flt = {s: [float(x) for x in by_species[s]] for s in sp}
    rng = random.Random(seed)
    meds = []
    for _ in range(RESAMPLES):
        xs = []
        for _ in range(len(sp)):
            s = sp[rng.randrange(len(sp))]
            xs.extend(flt[s])
        meds.append(statistics.median(xs))
    meds.sort()
    return meds[LOW_RANK], meds[RESAMPLES - 1 - LOW_RANK]


def sign_word(x):
    return "above 0" if x > 0 else "below 0" if x < 0 else "0"


# ---------------------------------------------------------------- aggregation

def one_count(rows, col):
    vals = []
    for r in rows.values():
        v = integer(r[col], f"{r['dataset']} {r['split']} {col}")
        if v < 0:
            raise Stop(f"{r['dataset']} {r['split']} {col}: negative count {v}")
        vals.append(v)
    uniq = sorted(set(vals))
    return str(uniq[0]) if len(uniq) == 1 else f"{uniq[0]}-{uniq[-1]}"


def read_sets(by_set, suite: str):
    values = suite_values(suite)
    pairs = SUITE_PAIRS[suite]
    nll_pairs = suite_nll_pairs(suite)
    out = []
    for (dataset, split), rows in sorted(by_set.items(), key=lambda kv: (SPLITS.index(kv[0][1]), kv[0][0])):
        one = next(iter(rows.values()))
        rec = {
            "dataset": dataset,
            "species_slug": one["species_slug"],
            "antibiotic": one["antibiotic"],
            "split": split,
            "mic_genomes": one_count(rows, "ea_all_n"),
            "exact_mics": one_count(rows, "ea_exact_n"),
            "atmost_mics": one_count(rows, "ea_atmost_n"),
            "above_mics": one_count(rows, "ea_above_n"),
            "values": {},
            "nll_values": {},
            "censor_ea": {},
            "censor_nll": {},
            "pairs": {},
            "nll_pairs": {},
            "beside": {},
        }
        for name, arm, seeds in values:
            rec["values"][name] = arm_ea_value(rows, arm, seeds)
            if name in PROBABILISTIC_ARMS:
                rec["nll_values"][name] = arm_nll_value(rows, arm, seeds)
            for cname, ea_c, ea_n, nll_c, nll_n in CENSOR_SPECS:
                rec["censor_ea"][(name, cname)] = arm_ea_value(
                    rows, arm, seeds, count_col=ea_c, n_col=ea_n,
                    empty_reason=f"no {cname} MIC tested",
                )
                if name in PROBABILISTIC_ARMS:
                    rec["censor_nll"][(name, cname)] = arm_nll_value(
                        rows, arm, seeds, nll_col=nll_c, n_col=nll_n,
                    )
            for m, count_col, n_col in BESIDE:
                rec["beside"][(name, m)] = beside_value(rows, arm, seeds, count_col, n_col)

        for pair, first, second in pairs:
            a, b = rec["values"][first], rec["values"][second]
            why = []
            if a[0] is None:
                why.append(f"{first}: {a[3]}")
            if b[0] is None:
                why.append(f"{second}: {b[3]}")
            if why:
                rec["pairs"][pair] = (None, "left out", "; ".join(why))
            else:
                diff = a[0] - b[0]
                rec["pairs"][pair] = (diff, count_class(diff), "")

        for pair, first, second in nll_pairs:
            a, b = rec["nll_values"][first], rec["nll_values"][second]
            why = []
            if a[0] is None:
                why.append(f"{first}: {a[3]}")
            if b[0] is None:
                why.append(f"{second}: {b[3]}")
            if why:
                rec["nll_pairs"][pair] = (None, "; ".join(why))
            else:
                # Positive nll_reduction means first arm has LOWER held-out interval NLL.
                reduction = b[0] - a[0]
                rec["nll_pairs"][pair] = (reduction, "")
        out.append(rec)
    return out


def read_pairs(sets, suite: str):
    pairs = SUITE_PAIRS[suite]
    out = []
    for split in SPLITS:
        mine = [r for r in sets if r["split"] == split]
        for pair, first, second in pairs:
            diffs = [(r, r["pairs"][pair][0]) for r in mine if r["pairs"][pair][0] is not None]
            left = [r for r in mine if r["pairs"][pair][0] is None]
            better = sum(1 for _, d in diffs if d > SAME)
            worse = sum(1 for _, d in diffs if d < -SAME)
            row = {
                "suite": suite,
                "split": split,
                "pair": pair,
                "first": first,
                "second": second,
                "datasets": len(mine),
                "compared": len(diffs),
                "left_out": len(left),
                "better": better,
                "same": len(diffs) - better - worse,
                "worse": worse,
                "species": len({r["species_slug"] for r, _ in diffs}),
                "median": None,
                "low": None,
                "high": None,
                "sign_p": sign_p(better, worse),
                "holm_p": None,
                "secondary_holm_p": None,
                "seed_string": seed_string(suite, split, pair, "ea_exact"),
                "left": [(r["dataset"], r["species_slug"], r["pairs"][pair][2]) for r in left],
            }
            if diffs:
                row["median"] = statistics.median([d for _, d in diffs])
                by_species = {}
                for r, d in diffs:
                    by_species.setdefault(r["species_slug"], []).append(d)
                row["low"], row["high"] = species_interval(by_species, row["seed_string"])
            out.append(row)
    # One deciding Holm family: the 8 lineage contrasts C0..C7 read together (--suite all).
    # Stage-only suites print their lineage Holm values as secondary (non-deciding).
    lineage = [r for r in out if r["split"] == "lineage"]
    if suite == "all":
        for r, p in zip(lineage, holm([r["sign_p"] for r in lineage])):
            r["holm_p"] = p
    else:
        for r, p in zip(lineage, holm([r["sign_p"] for r in lineage])):
            r["secondary_holm_p"] = p
    return out


def read_nll_pairs(sets, suite: str):
    pairs = suite_nll_pairs(suite)
    out = []
    for split in SPLITS:
        mine = [r for r in sets if r["split"] == split]
        for pair, first, second in pairs:
            diffs = [(r, r["nll_pairs"][pair][0]) for r in mine if r["nll_pairs"][pair][0] is not None]
            left = [r for r in mine if r["nll_pairs"][pair][0] is None]
            improved = sum(1 for _, d in diffs if d > 0)
            worsened = sum(1 for _, d in diffs if d < 0)
            tied = len(diffs) - improved - worsened
            row = {
                "suite": suite,
                "split": split,
                "pair": pair,
                "first": first,
                "second": second,
                "datasets": len(mine),
                "compared": len(diffs),
                "left_out": len(left),
                "improved": improved,
                "tied": tied,
                "worsened": worsened,
                "species": len({r["species_slug"] for r, _ in diffs}),
                "median": None,
                "low": None,
                "high": None,
                "sign_p": sign_p(improved, worsened),
                "seed_string": seed_string(suite, split, pair, "interval_nll"),
                "left": [(r["dataset"], r["species_slug"], r["nll_pairs"][pair][1]) for r in left],
            }
            if diffs:
                row["median"] = statistics.median([d for _, d in diffs])
                by_species = {}
                for r, d in diffs:
                    by_species.setdefault(r["species_slug"], []).append(d)
                row["low"], row["high"] = species_interval(by_species, row["seed_string"])
            out.append(row)
    return out


def read_censor_summary(sets, suite: str):
    values = suite_values(suite)
    out = []
    for split in SPLITS:
        mine = [r for r in sets if r["split"] == split]
        for name, _, _ in values:
            is_prob = name in PROBABILISTIC_ARMS
            for cname, *_ in CENSOR_SPECS:
                got_ea = [
                    r["censor_ea"][(name, cname)]
                    for r in mine
                    if r["censor_ea"][(name, cname)][0] is not None
                ]
                ea_count = sum(g[1] for g in got_ea)
                ea_n = sum(g[2] for g in got_ea)
                rec = {
                    "split": split,
                    "arm": name,
                    "censor": cname,
                    "datasets": len(mine),
                    "ea_defined": len(got_ea),
                    "ea_median": statistics.median([g[0] for g in got_ea]) if got_ea else None,
                    "ea_pooled": Fraction(ea_count, ea_n) if ea_n else None,
                    "ea_pooled_count": ea_count,
                    "ea_pooled_n": ea_n,
                    "nll_defined": "",
                    "nll_median": None,
                    "nll_pooled": None,
                    "nll_pooled_n": "",
                    "reads": NLL_READS if is_prob else EA_READS,
                }
                if is_prob:
                    got_nll = [
                        r["censor_nll"][(name, cname)]
                        for r in mine
                        if r["censor_nll"][(name, cname)][0] is not None
                    ]
                    nll_weighted = sum((g[1] for g in got_nll), Fraction(0))
                    nll_n = sum(g[2] for g in got_nll)
                    rec["nll_defined"] = len(got_nll)
                    rec["nll_median"] = statistics.median([g[0] for g in got_nll]) if got_nll else None
                    rec["nll_pooled"] = (nll_weighted / nll_n) if nll_n else None
                    rec["nll_pooled_n"] = nll_n
                out.append(rec)
    return out


def read_beside(sets, suite: str):
    values = suite_values(suite)
    out = []
    for split in SPLITS:
        mine = [r for r in sets if r["split"] == split]
        for name, _, _ in values:
            for m, _, _ in BESIDE:
                got = [r["beside"][(name, m)] for r in mine if r["beside"][(name, m)][0] is not None]
                out.append({
                    "split": split,
                    "arm": name,
                    "measure": m,
                    "datasets": len(mine),
                    "defined": len(got),
                    "median": statistics.median([g[0] for g in got]) if got else None,
                    "count": sum(g[1] for g in got),
                    "n": sum(g[2] for g in got),
                })
    return out


# ---------------------------------------------------------------- outputs

def f6(x):
    if x is None:
        return ""
    s = "%.6f" % float(x)
    return "0.000000" if s == "-0.000000" else s


def p6(x):
    return "" if x is None else "%.6g" % float(x)


def set_columns(suite: str):
    values = suite_values(suite)
    pairs = SUITE_PAIRS[suite]
    nll_pairs = suite_nll_pairs(suite)
    cols = [
        "dataset", "species_slug", "antibiotic", "split",
        "mic_genomes", "exact_mics", "atmost_mics", "above_mics",
    ]
    for name, _, _ in values:
        cols += [f"{name}_ea_exact", f"{name}_ea_count", f"{name}_ea_n", f"{name}_defined"]
        if name in PROBABILISTIC_ARMS:
            cols += [f"{name}_interval_nll", f"{name}_interval_nll_n", f"{name}_nll_defined"]
    for pair, _, _ in pairs:
        cols += [f"{pair}_difference", f"{pair}_class", f"{pair}_left_out"]
    for pair, _, _ in nll_pairs:
        cols += [f"{pair}_nll_reduction", f"{pair}_nll_left_out"]
    for name, _, _ in values:
        for m, _, _ in BESIDE:
            cols += [f"{name}_{m}", f"{name}_{m}_count", f"{name}_{m}_n"]
    return cols + ["ea_exact_reads", "beside_reads", "cohort_scope"]


def set_row(r, suite: str):
    values = suite_values(suite)
    pairs = SUITE_PAIRS[suite]
    nll_pairs = suite_nll_pairs(suite)
    out = {
        k: r[k]
        for k in [
            "dataset", "species_slug", "antibiotic", "split",
            "mic_genomes", "exact_mics", "atmost_mics", "above_mics",
        ]
    }
    for name, _, _ in values:
        v, c, n, why = r["values"][name]
        out[f"{name}_ea_exact"] = f6(v)
        out[f"{name}_ea_count"] = "" if c is None else c
        out[f"{name}_ea_n"] = "" if n is None else n
        out[f"{name}_defined"] = "yes" if why is None else why
        if name in PROBABILISTIC_ARMS:
            nv, _, nn, nwhy = r["nll_values"][name]
            out[f"{name}_interval_nll"] = f6(nv)
            out[f"{name}_interval_nll_n"] = "" if nn is None else nn
            out[f"{name}_nll_defined"] = "yes" if nwhy is None else nwhy
    for pair, _, _ in pairs:
        d, cls, why = r["pairs"][pair]
        out[f"{pair}_difference"], out[f"{pair}_class"], out[f"{pair}_left_out"] = f6(d), cls, why
    for pair, _, _ in nll_pairs:
        d, why = r["nll_pairs"][pair]
        out[f"{pair}_nll_reduction"], out[f"{pair}_nll_left_out"] = f6(d), why
    for name, _, _ in values:
        for m, _, _ in BESIDE:
            v, c, n = r["beside"][(name, m)]
            out[f"{name}_{m}"] = f6(v)
            out[f"{name}_{m}_count"] = "" if c is None else c
            out[f"{name}_{m}_n"] = "" if n is None else n
    out.update({
        "ea_exact_reads": EA_READS,
        "beside_reads": BESIDE_READS,
        "cohort_scope": COHORT_SCOPE,
    })
    return out


def pair_row(r):
    decides_family = r["suite"] == "all" and r["split"] == "lineage"
    if decides_family:
        decides = "Holm family (C0-C7, 0.05)"
    elif r["suite"] == "hetero":
        decides = "no, exploratory non-deciding"
    elif r["split"] == "lineage":
        decides = "no, stage subset"
    else:
        decides = "no, shown beside"
    return {
        "suite": r["suite"],
        "split": r["split"],
        "pair": r["pair"],
        "first": r["first"],
        "second": r["second"],
        "datasets": r["datasets"],
        "compared": r["compared"],
        "left_out": r["left_out"],
        "better": r["better"],
        "same": r["same"],
        "worse": r["worse"],
        "species": r["species"],
        "median_difference": f6(r["median"]),
        "median_exact": "" if r["median"] is None else str(r["median"]),
        "interval_low": f6(r["low"]),
        "interval_high": f6(r["high"]),
        "median_sign": "" if r["median"] is None else sign_word(r["median"]),
        "sign_p_one_sided": p6(r["sign_p"]),
        "holm_p": p6(r["holm_p"]),
        "holm_below_0.05": "" if r["holm_p"] is None else ("yes" if r["holm_p"] < ALPHA else "no"),
        "secondary_holm_p": p6(r["secondary_holm_p"]),
        "secondary_holm_below_0.05": (
            "" if r["secondary_holm_p"] is None else ("yes" if r["secondary_holm_p"] < ALPHA else "no")
        ),
        "decides": decides,
        "seed_string": r["seed_string"],
        "reads": EA_READS,
    }


def nll_pair_row(r):
    return {
        "suite": r["suite"],
        "split": r["split"],
        "pair": r["pair"],
        "first": r["first"],
        "second": r["second"],
        "datasets": r["datasets"],
        "compared": r["compared"],
        "left_out": r["left_out"],
        "improved": r["improved"],
        "tied": r["tied"],
        "worsened": r["worsened"],
        "species": r["species"],
        "median_nll_reduction": f6(r["median"]),
        "interval_low": f6(r["low"]),
        "interval_high": f6(r["high"]),
        "median_sign": "" if r["median"] is None else sign_word(r["median"]),
        "sign_p_one_sided": p6(r["sign_p"]),
        "role": "secondary, decides nothing",
        "seed_string": r["seed_string"],
        "reads": NLL_READS,
    }


def censor_row(r):
    return {
        "split": r["split"],
        "arm": r["arm"],
        "censor": r["censor"],
        "datasets": r["datasets"],
        "ea_defined": r["ea_defined"],
        "ea_median": f6(r["ea_median"]),
        "ea_pooled": f6(r["ea_pooled"]),
        "ea_pooled_count": r["ea_pooled_count"],
        "ea_pooled_n": r["ea_pooled_n"],
        "nll_defined": r["nll_defined"],
        "nll_median": f6(r["nll_median"]),
        "nll_pooled": f6(r["nll_pooled"]),
        "nll_pooled_n": r["nll_pooled_n"],
        "reads": r["reads"],
    }


def left_out_rows(pairs, nll_pairs):
    rows = []
    for r in pairs:
        for dataset, slug, reason in r["left"]:
            rows.append({
                "suite": r["suite"],
                "split": r["split"],
                "pair": r["pair"],
                "metric": "ea_exact",
                "first": r["first"],
                "second": r["second"],
                "dataset": dataset,
                "species_slug": slug,
                "reason": reason,
            })
    for r in nll_pairs:
        for dataset, slug, reason in r["left"]:
            rows.append({
                "suite": r["suite"],
                "split": r["split"],
                "pair": r["pair"],
                "metric": "interval_nll",
                "first": r["first"],
                "second": r["second"],
                "dataset": dataset,
                "species_slug": slug,
                "reason": reason,
            })
    return rows


def format_tsv(path, columns, rows):
    lines = ["\t".join(columns)]
    for r in rows:
        cells = []
        for c in columns:
            text = str(r[c])
            if any(ch in text for ch in ("\t", "\n", "\r")):
                raise Stop(f"{path}: cell for {c} contains tab or newline")
            cells.append(text)
        lines.append("\t".join(cells))
    return "\n".join(lines) + "\n"


def write_tsv(path, columns, rows):
    payload = format_tsv(path, columns, rows)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(payload)


def summary(suite, species, results, by_set, sets, pairs, nll_pairs, censor_rows, beside, left_rows):
    n_split = {s: sum(1 for r in sets if r["split"] == s) for s in SPLITS}
    if suite == "hetero":
        score_row_count = sum(len(v) for v in by_set.values())
    else:
        score_row_count = sum(
            1 for v in by_set.values() for (_, arm) in v if arm != "hetero-aft-amr"
        )
    lines = [
        f"MIC AFT and AMR-hybrid contrast reading (suite: {suite})",
        f"cohort scope: {COHORT_SCOPE}",
        f"results: {results} in {len(species)} species: {', '.join(species)}",
        f"score rows: {score_row_count}",
        f"datasets: lineage {n_split['lineage']}, study {n_split['study']}",
        "",
        "primary EA-exact contrasts (better > 0.02, same within 0.02, worse < -0.02; difference = first minus second)",
    ]
    for r in pairs:
        if r["holm_p"] is not None:
            holm_tail = f", Holm p {p6(r['holm_p'])} (level 0.05)"
        elif r["secondary_holm_p"] is not None and r["suite"] == "hetero":
            holm_tail = (
                f", secondary Holm p {p6(r['secondary_holm_p'])} "
                f"(level 0.05, decides nothing; exploratory non-deciding)"
            )
        elif r["suite"] == "hetero":
            holm_tail = ", decides nothing; exploratory non-deciding"
        elif r["secondary_holm_p"] is not None:
            holm_tail = (
                f", secondary Holm p {p6(r['secondary_holm_p'])} "
                f"(level 0.05, decides nothing; stage subset)"
            )
        else:
            holm_tail = ", decides nothing"
        lines.append(
            f"{r['split']} {r['pair']} {r['first']} - {r['second']}: compared {r['compared']} of {r['datasets']}, "
            f"left out {r['left_out']}, better {r['better']}, same {r['same']}, worse {r['worse']}; "
            f"median {f6(r['median'])} ({f6(r['low'])} to {f6(r['high'])}) over {r['species']} species, "
            f"sign {sign_word(r['median']) if r['median'] is not None else 'none'}; "
            f"one-sided sign p {p6(r['sign_p'])}{holm_tail}"
        )
    lines += [
        "",
        "secondary interval-NLL contrasts (nll_reduction = second minus first; positive means lower NLL for first arm)",
    ]
    if nll_pairs:
        for r in nll_pairs:
            lines.append(
                f"{r['split']} {r['pair']} {r['first']} vs {r['second']}: compared {r['compared']} of {r['datasets']}, "
                f"left out {r['left_out']}, improved {r['improved']}, tied {r['tied']}, worsened {r['worsened']}; "
                f"median reduction {f6(r['median'])} ({f6(r['low'])} to {f6(r['high'])}) over {r['species']} species, "
                f"sign {sign_word(r['median']) if r['median'] is not None else 'none'}; "
                f"one-sided sign p {p6(r['sign_p'])}, secondary"
            )
    else:
        lines.append("none (no contrast in this suite has probabilistic models on both sides)")
    lines += [
        "",
        "censor-type summary (median over datasets of three-draw mean; pooled agreement and pooled NLL)",
    ]
    for c in censor_rows:
        if c["datasets"] == 0:
            continue
        nll_part = (
            f"; NLL median {f6(c['nll_median'])}, pooled {f6(c['nll_pooled'])} over {c['nll_pooled_n']}"
            if c["nll_defined"] != "" else ""
        )
        lines.append(
            f"{c['split']} {c['arm']} {c['censor']}: EA median {f6(c['ea_median'])}, "
            f"defined {c['ea_defined']} of {c['datasets']}, pooled {c['ea_pooled_count']}/{c['ea_pooled_n']}"
            f"{nll_part}"
        )
    lines += [
        "",
        "beside it (median over datasets of three-draw mean; datasets defined; pooled count / pooled n)",
    ]
    for b in beside:
        if b["datasets"] == 0:
            continue
        lines.append(
            f"{b['split']} {b['arm']} {b['measure']}: median {f6(b['median'])}, "
            f"defined {b['defined']} of {b['datasets']}, pooled {b['count']}/{b['n']}"
        )
    lines += ["", "left out"]
    lines += [
        f"{r['split']} {r['pair']} [{r['metric']}] {r['dataset']}: {r['reason']}"
        for r in left_rows
    ] or ["none"]
    lines += [
        "",
        "labels and scope",
        f"EA-exact reads {EA_READS}.",
        f"Interval NLL reads {NLL_READS}.",
        f"Category agreement and both error rates read {BESIDE_READS}.",
        f"Cohort scope: {COHORT_SCOPE}.",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--suite", required=True, choices=sorted(SUITE_PAIRS))
    ap.add_argument("--results", type=int)
    ap.add_argument("--lineage", type=int)
    ap.add_argument("--study", type=int)
    ap.add_argument("--species", type=int)
    ap.add_argument("score_dirs", nargs="+")
    args = ap.parse_args(argv)
    names = [
        "datasets.tsv", "pairs.tsv", "nll_pairs.tsv",
        "censor_summary.tsv", "left_out.tsv", "summary.txt",
    ]
    try:
        for name in names:
            if os.path.exists(os.path.join(args.out, name)):
                raise Stop(f"{os.path.join(args.out, name)} exists")
        by_set, species, results = read_all(args.score_dirs, args.suite)
        got = {
            "results": results,
            "species": len(species),
            "lineage": sum(1 for _, s in by_set if s == "lineage"),
            "study": sum(1 for _, s in by_set if s == "study"),
        }
        for k in ["results", "lineage", "study", "species"]:
            want = getattr(args, k)
            if want is not None and got[k] != want:
                raise Stop(f"{k}: {got[k]}, want {want}")
        sets = read_sets(by_set, args.suite)
        pairs = read_pairs(sets, args.suite)
        nll_pairs = read_nll_pairs(sets, args.suite)
        censor_rows = read_censor_summary(sets, args.suite)
        beside = read_beside(sets, args.suite)
        left_rows = left_out_rows(pairs, nll_pairs)
        outputs = {
            "datasets.tsv": format_tsv(
                os.path.join(args.out, "datasets.tsv"),
                set_columns(args.suite),
                [set_row(r, args.suite) for r in sets],
            ),
            "pairs.tsv": format_tsv(
                os.path.join(args.out, "pairs.tsv"),
                PAIR_COLUMNS,
                [pair_row(r) for r in pairs],
            ),
            "nll_pairs.tsv": format_tsv(
                os.path.join(args.out, "nll_pairs.tsv"),
                NLL_PAIR_COLUMNS,
                [nll_pair_row(r) for r in nll_pairs],
            ),
            "censor_summary.tsv": format_tsv(
                os.path.join(args.out, "censor_summary.tsv"),
                CENSOR_COLUMNS,
                [censor_row(r) for r in censor_rows],
            ),
            "left_out.tsv": format_tsv(
                os.path.join(args.out, "left_out.tsv"),
                LEFT_OUT_COLUMNS,
                left_rows,
            ),
            "summary.txt": summary(
                args.suite, species, results, by_set, sets, pairs,
                nll_pairs, censor_rows, beside, left_rows,
            ),
        }
    except Stop as e:
        print(f"stop: {e}", file=sys.stderr)
        return 2

    try:
        os.makedirs(args.out, exist_ok=True)
        for name, payload in outputs.items():
            with open(os.path.join(args.out, name), "w", encoding="utf-8", newline="\n") as f:
                f.write(payload)
    except OSError as e:
        print(f"stop: {e}", file=sys.stderr)
        return 2
    print(outputs["summary.txt"], end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
