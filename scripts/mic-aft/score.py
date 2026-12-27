"""Scores `grm learn --exp-mic` results across all legacy, AFT, and AMR-hybrid arms.

  python3 -I scripts/mic-aft/score.py <expect.tsv> <results dir> <release dir> <out dir> [<probe dir>]

<expect.tsv> lists every result the run must hold, one per line, with columns
dataset, species_slug, antibiotic, split (lineage or study), plan (lineage-s42,
study-whole, ...), seed, arms (comma list of fittable arms) and file (the
result's path under <results dir>).

Supports all nine protocol arms plus the optional experimental arm:
  - legacy: released, ordered, median
  - stage 1: grouped-holdout, censored-screen, aft
  - stage 2: aft-amr, linear-aft-amr, amr-plus-k31-resid
  - optional experimental: hetero-aft-amr (folds.tsv aliases mean_test_sigma
    into `sigma` and lambda_mu into `lambda`, omitting lambda_sigma to keep the
    legacy folds.tsv header unchanged)

Every result is checked before any score is written (fail-closed):
  - exists: the file exists;
  - format: valid JSON object with all required keys, format is
    grm-mic-plan-result-v1, evaluation_revision is 14, and id, species_slug,
    and antibiotic match expect.tsv;
  - fingerprint: release settings/fingerprint match, probe confirmation for
    rebuilt breakpoints, or seed 43..47 lineage cohort equality with seed 42;
  - plan_and_arms: plan kind/scheme/seed and sorted arm list match expect.tsv,
    a lineage plan's seed equals eval_config's seed, and no 2 study results
    of one dataset give 2 schemes for one plan.fold_file_sha256;
  - fold_counts: each fold's test_mic, test_exact and test_resistant recount
    from tested rows, with holdout unit and fallback in the writer's closed
    lists and all integer/float fields within i32/f64 bounds;
  - median_check: n_mic agrees with the release report, every tested row's
    median equals its fold's median, and when every used MIC genome is tested
    each fold's training median equals micbase's B2 lower median recounted
    from the other folds' exact MICs;
  - predictions: every available arm predicts every tested row with a valid
    finite value (i32 for integer arms, finite f64 for continuous arms), and
    every unavailable or unrequested arm predicts none;
  - zero_tree_check: when amr-plus-k31-resid is present and available, each
    scored fold has base_arm == "aft-amr", finite sigma > 0, sigma equal to
    aft-amr's sigma when aft-amr is present, and exact bit-level float equality
    with aft-amr before rounding on every tested row of folds with
    residual_trees == 0;
  - nll_check: for every available probabilistic arm (aft, aft-amr,
    linear-aft-amr, hetero-aft-amr, amr-plus-k31-resid), independently
    recomputed Logistic-AFT interval NLL matches each scored fold's test_nll
    within 1e-9, and for hetero-aft-amr the recomputed fold mean of per-row
    hetero_aft_amr_sigma matches mean_test_sigma within 1e-9;
  - program_check: whenever any AMR arm (aft-amr, linear-aft-amr,
    hetero-aft-amr, amr-plus-k31-resid) is listed in arms, program_inputs is
    present with
    tables_read == samples, 64-char lowercase hex tables_sha256, and valid
    column and rows values.

Stale checks.tsv, scores.tsv, and folds.tsv in <out dir> are removed before
any input is read. checks.tsv is written whenever expect.tsv is valid. If any
expected file is missing (exit 2) or any check fails (exit 1), scores.tsv and
folds.tsv are not written. Outputs hold aggregates only: zero genome IDs, zero
sequences, zero gene/element names, zero free-text result strings, and every
figure computed over fewer than 10 genomes is blank.
"""

from dataclasses import dataclass
import csv
import json
import math
import os
import re
import struct
import sys

FORMAT = "grm-mic-plan-result-v1"
REVISION = 14
MIN_FIGURE_N = 10
I32_MIN = -(1 << 31)
I32_MAX = (1 << 31) - 1
U32_MAX = (1 << 32) - 1
U64_MAX = (1 << 64) - 1
F64_MAX = sys.float_info.max


@dataclass(frozen=True)
class ArmSpec:
    cli_name: str
    json_key: str
    fold_key: str
    rounded: bool
    probabilistic: bool
    amr: bool


ARM_SPECS = (
    ArmSpec("released", "released", "released_trees", True, False, False),
    ArmSpec("ordered", "ordered", "ordered", False, False, False),
    ArmSpec("median", "median", "median", False, False, False),
    ArmSpec("grouped-holdout", "grouped_holdout", "grouped_holdout", True, False, False),
    ArmSpec("censored-screen", "censored_screen", "censored_screen", True, False, False),
    ArmSpec("aft", "aft", "aft", True, True, False),
    ArmSpec("aft-amr", "aft_amr", "aft_amr", True, True, True),
    ArmSpec("linear-aft-amr", "linear_aft_amr", "linear_aft_amr", True, True, True),
    ArmSpec("hetero-aft-amr", "hetero_aft_amr", "hetero_aft_amr", True, True, True),
    ArmSpec("amr-plus-k31-resid", "amr_plus_k31_resid", "amr_plus_k31_resid", True, True, True),
)

EXPERIMENTAL_ARMS = frozenset({"hetero-aft-amr"})
ARMS = [spec.cli_name for spec in ARM_SPECS if spec.cli_name not in EXPERIMENTAL_ARMS]
ALL_ARMS = [spec.cli_name for spec in ARM_SPECS]
ARM_BY_NAME = {spec.cli_name: spec for spec in ARM_SPECS}
FITTABLE_ARMS = frozenset(spec.cli_name for spec in ARM_SPECS if spec.cli_name != "median")
PROBABILISTIC_ARMS = frozenset(spec.cli_name for spec in ARM_SPECS if spec.probabilistic)
AMR_ARMS = frozenset(spec.cli_name for spec in ARM_SPECS if spec.amr)

VALID_CENSORS = frozenset({"Exact", "AtMost", "Above"})
VALID_PROGRAM_COLUMNS = frozenset({"symbol", "subclass", "class"})
VALID_PROGRAM_ROWS = frozenset({"amr", "all"})
VALID_TIE_RULES = frozenset({"float", "exact"})
# Exact key allowlists matching EvalConfig, ForestParams, and GbtParams in src/learn/.
EVAL_CONFIG_INT_KEYS = (
    "folds",
    "inner_folds",
    "scm_max_rules",
    "cart_max_depth",
    "screened_features",
    "lasso_lambdas",
    "seed",
)
EVAL_CONFIG_FOREST_INT_KEYS = ("n_trees", "max_depth", "min_leaf")
EVAL_CONFIG_FOREST_FLOAT_KEYS = ("subsample",)
EVAL_CONFIG_FOREST_ALLOWED_KEYS = frozenset((
    *EVAL_CONFIG_FOREST_INT_KEYS,
    *EVAL_CONFIG_FOREST_FLOAT_KEYS,
))
EVAL_CONFIG_GBT_INT_KEYS = ("rounds", "max_depth", "patience")
EVAL_CONFIG_GBT_FLOAT_KEYS = ("learning_rate", "lambda", "min_child_weight", "colsample")
EVAL_CONFIG_GBT_ALLOWED_KEYS = frozenset((
    *EVAL_CONFIG_GBT_INT_KEYS,
    *EVAL_CONFIG_GBT_FLOAT_KEYS,
))
EVAL_CONFIG_ALLOWED_KEYS = frozenset((
    *EVAL_CONFIG_INT_KEYS,
    "learner_seed",
    "tie_rule",
    "forest",
    "gbt",
))
# The integer fields that are u32 in Rust. The others are usize or u64.
EVAL_CONFIG_U32_KEYS = frozenset({"cart_max_depth"})
EVAL_CONFIG_FOREST_U32_KEYS = frozenset({"max_depth", "min_leaf"})
EVAL_CONFIG_GBT_U32_KEYS = frozenset({"max_depth"})
# Closed allowlists from src/learn/micplan.rs (`mic_grouped_holdout`) and src/analysis.rs.
VALID_HOLDOUT_UNITS = frozenset({"lineage", "study", "outer-fold", "copy", "sample"})
VALID_HOLDOUT_FALLBACKS = frozenset({
    "no_study_groups_used_outer_folds",
    "no_study_groups_used_lineages",
    "lineage_no_two_class_split_kept_groups",
    "study_no_two_class_split_kept_groups",
    "outer-fold_no_two_class_split_kept_groups",
    "no_study_groups_used_outer_folds;outer-fold_no_two_class_split_kept_groups",
    "no_study_groups_used_lineages;lineage_no_two_class_split_kept_groups",
    "primary_single_group_fallback_lineage",
    "primary_single_group_fallback_lineage_any_class",
    "few_groups_fallback_copy_groups",
    "few_groups_fallback_copy_groups_any_class",
    "single_copy_group_fallback_sample_holdout",
    "no_grouping_provided_fallback_sample_holdout",
})

REQUIRED_UNAVAILABLE_KEYS = (
    "unavailable",
    "released_unavailable",
    "ordered_unavailable",
    "median_unavailable",
)
RESULT_REQUIRED_KEYS = (
    "format",
    "evaluation_revision",
    "input_fingerprint",
    "eval_config",
    "id",
    "species_slug",
    "antibiotic",
    "plan",
    "arms",
    "min_support",
    "samples",
    "resistant",
    "n_groups",
    "class_check",
    "n_mic",
    "n_exact",
    *REQUIRED_UNAVAILABLE_KEYS,
    "folds",
    "tested",
    "seconds",
)
OPTIONAL_UNAVAILABLE_KEYS = (
    "grouped_holdout_unavailable",
    "censored_screen_unavailable",
    "aft_unavailable",
    "aft_amr_unavailable",
    "linear_aft_amr_unavailable",
    "hetero_aft_amr_unavailable",
    "amr_plus_k31_resid_unavailable",
)
# Exact key allowlists matching MicPlanResult, MicPlan, FoldFit, Breakpoint,
# CensoredScreenStats, HoldoutInfo, and TestedMic in #224 and #226.
RESULT_ALLOWED_KEYS = frozenset((
    *RESULT_REQUIRED_KEYS,
    *OPTIONAL_UNAVAILABLE_KEYS,
    "program_inputs",
))
PLAN_ALLOWED_KEYS = {
    "lineage": frozenset({"kind", "seed"}),
    "fold-file": frozenset({"kind", "scheme", "fold_file_sha256"}),
}
FOLD_REQUIRED_KEYS = (
    "train_mic",
    "train_exact",
    "test_mic",
    "test_exact",
    "test_resistant",
    "breakpoint",
    "median",
    "released_trees",
    "ordered",
)
FOLD_ALLOWED_KEYS = frozenset((
    *FOLD_REQUIRED_KEYS,
    *(spec.fold_key for spec in ARM_SPECS),
))
BREAKPOINT_ALLOWED_KEYS = frozenset({"r_above", "agreement", "n"})
ORDERED_REQUIRED_KEYS = (
    "lo",
    "hi",
    "thresholds",
    "fitted",
    "constant",
    "undecided",
    "null_fits",
    "pav_changed",
)
HOLDOUT_REQUIRED_KEYS = ("unit", "groups", "fit_mic", "val_mic")
HOLDOUT_ALLOWED_KEYS = frozenset((*HOLDOUT_REQUIRED_KEYS, "fallback"))
SCREEN_REQUIRED_KEYS = ("fit_samples", "comparable_samples", "comparable_pairs")
SCREEN_ALLOWED_KEYS = frozenset((*SCREEN_REQUIRED_KEYS, "fallback"))
TESTED_REQUIRED_KEYS = ("fold", "log2", "censor", "resistant", "released", "ordered", "median")
TESTED_ALLOWED_KEYS = frozenset((
    *TESTED_REQUIRED_KEYS,
    *(spec.json_key for spec in ARM_SPECS),
    "hetero_aft_amr_sigma",
))

# Exact per-arm fold dict key allowlists matching src/learn/micplan.rs in #224 and #226.
ARM_FOLD_ALLOWED_KEYS = {
    "ordered": frozenset(ORDERED_REQUIRED_KEYS),
    "grouped-holdout": frozenset({"trees", "candidates", "holdout"}),
    "censored-screen": frozenset({"trees", "candidates", "holdout", "screen"}),
    "aft": frozenset({"trees", "candidates", "sigma", "val_nll", "test_nll", "holdout", "screen"}),
    "aft-amr": frozenset({"trees", "candidates", "sigma", "val_nll", "test_nll", "holdout", "screen"}),
    "linear-aft-amr": frozenset({
        "candidates", "features_used", "sigma", "lambda", "iterations",
        "val_nll", "test_nll", "holdout",
    }),
    "amr-plus-k31-resid": frozenset({
        "base_arm", "base_trees", "residual_trees", "base_candidates", "k31_candidates",
        "sigma", "base_val_nll", "val_nll", "test_nll", "holdout", "base_screen",
    }),
}

EXPERIMENTAL_ARM_FOLD_ALLOWED_KEYS = {
    "hetero-aft-amr": frozenset({
        "candidates", "features_used", "lambda_mu", "lambda_sigma", "iterations",
        "val_nll", "test_nll", "mean_test_sigma", "holdout",
    }),
}
EXPERIMENTAL_ARM_FOLD_COPIED_KEYS = {
    "hetero-aft-amr": frozenset({"mean_test_sigma", "lambda_mu", "holdout"}),
}

# Exact per-arm fold keys copied into folds.tsv (strict subset of ARM_FOLD_ALLOWED_KEYS).
ARM_FOLD_COPIED_KEYS = {
    "ordered": frozenset(),
    "grouped-holdout": frozenset({"trees", "holdout"}),
    "censored-screen": frozenset({"trees", "holdout"}),
    "aft": frozenset({"sigma", "trees", "holdout"}),
    "aft-amr": frozenset({"sigma", "trees", "holdout"}),
    "linear-aft-amr": frozenset({"sigma", "lambda", "holdout"}),
    "amr-plus-k31-resid": frozenset({"sigma", "base_trees", "residual_trees", "holdout"}),
}

FOLD_SCREEN_FIELDS = tuple(
    (ARM_BY_NAME[arm].fold_key, screen_key)
    for arm, keys in ARM_FOLD_ALLOWED_KEYS.items()
    for screen_key in sorted(keys)
    if screen_key.endswith("screen")
)

# Every free-text field that may pass validation in grm-mic-plan-result-v1:
# REQUIRED_UNAVAILABLE_KEYS, OPTIONAL_UNAVAILABLE_KEYS, class_check, and
# screen/base_screen fallback strings.
# Four additional fields (id, species_slug, antibiotic, and plan.scheme) accept
# text pinned to their expect.tsv cell (outputs print the expect.tsv cell, not
# the result field). Every other validated object (eval_config and its inner
# forest/gbt objects, program_inputs, folds, breakpoint, holdout, screen counts,
# per-arm fold dicts, and tested rows) refuses unknown keys and free text via
# strict key allowlists and field-type or closed-enum validators.
# program_inputs.catalog_version_sha256 is a digest: grm writes the SHA-256 of
# the version text with outer white space trimmed, never the text itself, and
# no key when none was typed.
FREE_TEXT_RESULT_PATHS = (
    *REQUIRED_UNAVAILABLE_KEYS,
    *OPTIONAL_UNAVAILABLE_KEYS,
    "class_check",
    *(f"folds.{fold_key}.{screen_key}.fallback" for fold_key, screen_key in FOLD_SCREEN_FIELDS),
)

PROGRAM_REQUIRED_COUNTS = (
    "program_names_seen",
    "program_names_out_of_range",
    "program_names_collapsed",
    "program_rows",
)
PROGRAM_ALLOWED_KEYS = frozenset({
    "column",
    "rows",
    "tables_read",
    "tables_sha256",
    *PROGRAM_REQUIRED_COUNTS,
    "catalog_version_sha256",
})
FINGERPRINT_RE = re.compile(r"^[0-9a-f]{16}$")
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
SEED_INT_RE = re.compile(r"^-?[0-9]+$")
NLL_TOL = 1e-9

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
FOLD_COLUMNS = [
    "dataset", "species_slug", "antibiotic", "split", "plan", "seed", "draw", "fold", "arm",
    "unavailable",
    "test_mic",
    "ea_all_count", "ea_all",
    "interval_nll", "sigma", "lambda", "trees", "residual_trees",
    "holdout_unit", "holdout_groups", "holdout_fallback",
]
NLL_SCORE_COLUMNS = frozenset({
    "interval_nll", "interval_nll_exact", "interval_nll_atmost", "interval_nll_above",
})
COHORT = ["samples", "resistant", "n_groups", "min_support", "n_mic", "n_exact", "unavailable"]
EA_READS = "MIC values only"
CATEGORY_READS = "R and S labels and the training breakpoint"


def is_int(value) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def is_i32(value) -> bool:
    return is_int(value) and I32_MIN <= value <= I32_MAX


def is_nonneg_int(value) -> bool:
    return is_int(value) and value >= 0 and value <= I32_MAX


def is_u32(value) -> bool:
    return is_int(value) and 0 <= value <= U32_MAX


def is_u64(value) -> bool:
    return is_int(value) and 0 <= value <= U64_MAX


def is_nonempty_str(value) -> bool:
    return isinstance(value, str) and bool(value)


def is_valid_fingerprint(value) -> bool:
    return isinstance(value, str) and bool(FINGERPRINT_RE.fullmatch(value))


def is_finite_number(value) -> bool:
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return False
    try:
        fv = float(value)
    except OverflowError:
        return False
    return math.isfinite(fv) and abs(fv) <= F64_MAX


def f64_bits_equal(a, b) -> bool:
    """Exact IEEE-754 64-bit equality (matching Rust f64::to_bits(), distinguishing -0.0 and +0.0)."""
    if not (is_finite_number(a) and is_finite_number(b)):
        return False
    return struct.pack("!d", float(a)) == struct.pack("!d", float(b))


def valid_arm_list(arms) -> bool:
    return isinstance(arms, list) and all(isinstance(a, str) for a in arms)


def load_json_safe(path):
    """Load JSON from path without raising on IO, UTF-8, or JSON decode errors."""
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f), True
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError, RecursionError):
        return None, False


def rround(x: float) -> int:
    """Rust f64::round: nearest integer, half away from zero (micbase)."""
    a = abs(x)
    f = math.floor(a)
    r = f + 1 if a - f >= 0.5 else f  # a - f is exact for finite doubles
    return int(r) if x >= 0 else -int(r)


def agrees(p: int, mic: dict) -> bool:
    """Essential agreement of a predicted step with an MIC (micbase)."""
    v, c = mic["log2"], mic["censor"]
    if c == "Exact":
        return abs(p - v) <= 1
    if c == "AtMost":
        return p <= v + 1
    if c == "Above":
        return p >= v
    raise ValueError(c)


def lower_median(values):
    """micbase's B2: the lower median, the value at position ceil(m/2)."""
    exact = sorted(values)
    if not exact:
        return None
    return exact[math.ceil(len(exact) / 2) - 1]


def step(arm: str, value):
    """An arm's predicted step: continuous margins rounded half away from zero, else integer."""
    if value is None:
        return None
    return rround(float(value)) if ARM_BY_NAME[arm].rounded else int(value)


def softplus(u: float) -> float:
    """Overflow-free log(1 + exp(u)), matching src/learn/gbt.rs."""
    if not math.isfinite(u):
        raise ValueError(f"non-finite softplus input: {u!r}")
    if u > 0.0:
        return u + math.log1p(math.exp(-u))
    return math.log1p(math.exp(u))


def aft_interval_nll(pred: float, log2: float, censor: str, sigma: float) -> float:
    """Overflow-free Logistic-AFT interval NLL matching src/learn/gbt.rs.

    - AtMost: softplus(-((v + 0.5 - f) / sigma))
    - Above:  softplus(((v + 0.5 - f) / sigma))
    - Exact:  max(0.0, softplus((v - 0.5 - f) / sigma)
                       + softplus(-((v + 0.5 - f) / sigma))
                       - math.log(-math.expm1(-1.0 / sigma)))
    """
    if not (is_finite_number(pred) and is_finite_number(log2) and is_finite_number(sigma)):
        raise ValueError("pred, log2, and sigma must be finite numbers")
    f = float(pred)
    v = float(log2)
    s = float(sigma)
    if s <= 0.0:
        raise ValueError(f"sigma must be positive: {s!r}")
    inv = 1.0 / s
    if not math.isfinite(inv):
        raise ValueError(f"reciprocal of sigma is not finite: {s!r}")
    if censor == "AtMost":
        return softplus(-((v + 0.5 - f) * inv))
    if censor == "Above":
        return softplus((v + 0.5 - f) * inv)
    if censor == "Exact":
        a = (v - 0.5 - f) * inv
        b = (v + 0.5 - f) * inv
        denom = -math.expm1(-inv)
        if denom <= 0.0 or not math.isfinite(denom):
            raise ValueError(f"sigma too large for finite exact interval probability: {s!r}")
        nll = softplus(a) + softplus(-b) - math.log(denom)
        return 0.0 if nll < 0.0 else nll
    raise ValueError(f"unknown censor: {censor!r}")


def read_expect(path):
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        rows = list(reader)
    if not rows or rows[0] != EXPECT_COLUMNS:
        raise ValueError(f"{path}: columns {rows[0] if rows else []}, want {EXPECT_COLUMNS}")
    out = []
    seen = set()
    for i, cells in enumerate(rows[1:], start=2):
        if len(cells) != len(EXPECT_COLUMNS):
            raise ValueError(f"{path}: line {i} has {len(cells)} cells, want {len(EXPECT_COLUMNS)}")
        rec = dict(zip(EXPECT_COLUMNS, cells))
        for col in EXPECT_COLUMNS:
            if not rec[col] or any(ch in rec[col] for ch in ("\t", "\n", "\r")):
                raise ValueError(f"{path}: line {i} has invalid {col}")
        if not SEED_INT_RE.fullmatch(rec["seed"]) or not is_i32(int(rec["seed"])):
            raise ValueError(f"{path}: line {i} has invalid seed {rec['seed']!r}")
        key = (rec["dataset"], rec["split"], rec["seed"])
        if key in seen:
            raise ValueError(f"{path}: line {i} repeats {key}")
        seen.add(key)
        out.append(rec)
    return out


def _report_n_mic(doc):
    if "mic" in doc and doc["mic"] is not None:
        mic = doc["mic"]
        if not isinstance(mic, dict) or not is_nonneg_int(mic.get("n")):
            return None
        return mic["n"]
    if "n_mic" in doc and is_nonneg_int(doc["n_mic"]):
        return doc["n_mic"]
    samples = doc.get("samples")
    if isinstance(samples, list) and all(isinstance(s, dict) and "mic" in s for s in samples):
        return sum(1 for s in samples if s["mic"] is not None)
    return None


def read_report(release_dir, dataset):
    """The settings, input fingerprint, and n_mic of the dataset's release report."""
    path = os.path.join(release_dir, "datasets", dataset + ".json")
    if not os.path.isfile(path):
        return None
    doc, ok = load_json_safe(path)
    if not ok or not isinstance(doc, dict):
        return {"_bad": True}
    return {
        "eval_config": doc.get("eval_config"),
        "input_fingerprint": doc.get("input_fingerprint"),
        "n_mic": _report_n_mic(doc),
    }


def _valid_eval_config_inner(obj, int_keys, u32_keys, float_keys, allowed_keys) -> bool:
    if not isinstance(obj, dict):
        return False
    if not set(obj.keys()).issubset(allowed_keys):
        return False
    for k in int_keys:
        if k in obj and not (is_u32 if k in u32_keys else is_u64)(obj[k]):
            return False
    for k in float_keys:
        if k in obj and not is_finite_number(obj[k]):
            return False
    return True


def _valid_eval_config(cfg) -> bool:
    if not isinstance(cfg, dict):
        return False
    if "seed" not in cfg:
        return False
    if not set(cfg.keys()).issubset(EVAL_CONFIG_ALLOWED_KEYS):
        return False
    for k in EVAL_CONFIG_INT_KEYS:
        if k in cfg and not (is_u32 if k in EVAL_CONFIG_U32_KEYS else is_u64)(cfg[k]):
            return False
    if "learner_seed" in cfg and cfg["learner_seed"] is not None and not is_u64(cfg["learner_seed"]):
        return False
    if "tie_rule" in cfg:
        tr = cfg["tie_rule"]
        if not isinstance(tr, str) or tr not in VALID_TIE_RULES:
            return False
    if "forest" in cfg and not _valid_eval_config_inner(
        cfg["forest"],
        EVAL_CONFIG_FOREST_INT_KEYS,
        EVAL_CONFIG_FOREST_U32_KEYS,
        EVAL_CONFIG_FOREST_FLOAT_KEYS,
        EVAL_CONFIG_FOREST_ALLOWED_KEYS,
    ):
        return False
    if "gbt" in cfg and not _valid_eval_config_inner(
        cfg["gbt"],
        EVAL_CONFIG_GBT_INT_KEYS,
        EVAL_CONFIG_GBT_U32_KEYS,
        EVAL_CONFIG_GBT_FLOAT_KEYS,
        EVAL_CONFIG_GBT_ALLOWED_KEYS,
    ):
        return False
    return True


def at_release_settings(result, report):
    return (
        isinstance(result, dict)
        and report is not None
        and not report.get("_bad")
        and _valid_eval_config(report.get("eval_config"))
        and is_valid_fingerprint(report.get("input_fingerprint"))
        and _valid_eval_config(result.get("eval_config"))
        and result["eval_config"] == report["eval_config"]
        and result.get("input_fingerprint") == report["input_fingerprint"]
    )


def strip(result):
    """A result without its input fingerprint and its wall time."""
    return {k: v for k, v in result.items() if k not in ("input_fingerprint", "seconds")}


def probe_confirms(result, report, probe_dir, dataset):
    """`result`, the run's seed-42 lineage result, read the release's inputs
    but the dataset breakpoint: its probe holds the release's settings and
    fingerprint and is the same result otherwise."""
    if not probe_dir or report is None or report.get("_bad") or not isinstance(result, dict):
        return False
    path = os.path.join(probe_dir, f"{dataset}.lineage-s42.mic.json")
    if not os.path.isfile(path):
        return False
    probe, ok = load_json_safe(path)
    return (
        ok
        and isinstance(probe, dict)
        and at_release_settings(probe, report)
        and _valid_eval_config(result.get("eval_config"))
        and result["eval_config"] == report["eval_config"]
        and is_valid_fingerprint(result.get("input_fingerprint"))
        and result["input_fingerprint"] != report["input_fingerprint"]
        and strip(probe) == strip(result)
    )


def cohort(result):
    """What a result reads of its dataset apart from the plan: its counts and
    each tested genome's MIC, censor and call, in sample order."""
    if not isinstance(result, dict):
        return None
    tested = result.get("tested")
    if not isinstance(tested, list):
        return None
    rows = [
        (r.get("log2"), r.get("censor"), r.get("resistant")) if isinstance(r, dict) else None
        for r in tested
    ]
    return [result.get(k) for k in COHORT], rows


def but_seed(cfg):
    return {k: v for k, v in cfg.items() if k != "seed"}


def fingerprint_check(result, exp, report, anchor, rebuilt=None):
    """'equal', "equal with the release's breakpoint", 'seed <S>, cohort as
    at 42', 'differs' or 'no report'."""
    if report is None:
        return "no report"
    if report.get("_bad"):
        return "differs"
    cfg = result.get("eval_config")
    rep_cfg = report.get("eval_config")
    fp = result.get("input_fingerprint")
    if not (_valid_eval_config(cfg) and _valid_eval_config(rep_cfg) and is_valid_fingerprint(fp)):
        return "differs"
    if cfg == rep_cfg:
        if at_release_settings(result, report):
            return "equal"
        if rebuilt is not None and fp == rebuilt:
            return "equal with the release's breakpoint"
        return "differs"
    seed_val = cfg.get("seed")
    if (
        exp["split"] == "lineage"
        and anchor is not None
        and but_seed(cfg) == but_seed(rep_cfg)
        and is_i32(seed_val)
        and str(seed_val) == exp["seed"]
        and fp not in (report["input_fingerprint"], rebuilt)
        and (c := cohort(result)) is not None
        and c == cohort(anchor)
    ):
        return f"seed {exp['seed']}, cohort as at 42"
    return "differs"


def parse_exp_arms(arms_text: str):
    parts = arms_text.split(",") if arms_text else []
    if not parts or len(parts) != len(set(parts)):
        return None
    if not all(a in FITTABLE_ARMS for a in parts):
        return None
    return parts


def plan_matches(result, exp):
    exp_arms = parse_exp_arms(exp["arms"])
    if exp_arms is None:
        return False
    res_arms = result.get("arms")
    if not valid_arm_list(res_arms):
        return False
    if len(res_arms) != len(set(res_arms)) or not all(a in FITTABLE_ARMS for a in res_arms):
        return False
    plan = result.get("plan")
    if not isinstance(plan, dict):
        return False
    if exp["split"] == "lineage":
        plan_seed = plan.get("seed")
        # grm sets a lineage plan's seed from eval_config.seed (src/analysis.rs,
        # `MicPlan::Lineage { seed: cfg.seed }`), so the two must be equal.
        cfg = result.get("eval_config")
        cfg_seed = cfg.get("seed") if isinstance(cfg, dict) else None
        ok = (
            set(plan.keys()) == PLAN_ALLOWED_KEYS["lineage"]
            and plan.get("kind") == "lineage"
            and is_i32(plan_seed)
            and exp["plan"] == f"lineage-s{plan_seed}"
            and str(plan_seed) == exp["seed"]
            and is_int(cfg_seed)
            and cfg_seed == plan_seed
        )
    elif exp["split"] == "study":
        fold_sha = plan.get("fold_file_sha256")
        ok = (
            set(plan.keys()) == PLAN_ALLOWED_KEYS["fold-file"]
            and plan.get("kind") == "fold-file"
            and isinstance(plan.get("scheme"), str)
            and plan["scheme"] == exp["plan"]
            and isinstance(fold_sha, str)
            and bool(SHA256_RE.fullmatch(fold_sha))
        )
    else:
        return False
    return ok and set(res_arms) == set(exp_arms)


def fold_file_key(result, exp):
    """(dataset, plan.fold_file_sha256) of a study result, else None. grm sets
    a study plan's scheme and digest from the one fold file it loads, so 2
    study results of one dataset that share the digest ran on one fold file,
    and they give one scheme unless one was relabelled."""
    if exp["split"] != "study" or not isinstance(result, dict):
        return None
    plan = result.get("plan")
    sha = plan.get("fold_file_sha256") if isinstance(plan, dict) else None
    return (exp["dataset"], sha) if isinstance(sha, str) else None


def _valid_holdout(holdout) -> bool:
    if not isinstance(holdout, dict):
        return False
    if not all(k in holdout for k in HOLDOUT_REQUIRED_KEYS):
        return False
    if not set(holdout.keys()).issubset(HOLDOUT_ALLOWED_KEYS):
        return False
    unit = holdout["unit"]
    if not isinstance(unit, str) or unit not in VALID_HOLDOUT_UNITS:
        return False
    if not (
        is_nonneg_int(holdout["groups"])
        and is_nonneg_int(holdout["fit_mic"])
        and is_nonneg_int(holdout["val_mic"])
    ):
        return False
    if "fallback" in holdout and holdout["fallback"] is not None:
        fb = holdout["fallback"]
        if not isinstance(fb, str) or fb not in VALID_HOLDOUT_FALLBACKS:
            return False
    return True


def _valid_ordered_fold(ordered) -> bool:
    if not isinstance(ordered, dict):
        return False
    if not all(k in ordered for k in ORDERED_REQUIRED_KEYS):
        return False
    if not set(ordered.keys()).issubset(ARM_FOLD_ALLOWED_KEYS["ordered"]):
        return False
    if not (is_i32(ordered["lo"]) and is_i32(ordered["hi"])):
        return False
    for k in ("thresholds", "fitted", "constant", "undecided", "null_fits", "pav_changed"):
        if not is_nonneg_int(ordered[k]):
            return False
    return True


def _valid_screen(screen) -> bool:
    if not isinstance(screen, dict):
        return False
    if not all(k in screen for k in SCREEN_REQUIRED_KEYS):
        return False
    if not set(screen.keys()).issubset(SCREEN_ALLOWED_KEYS):
        return False
    if not (
        is_nonneg_int(screen["fit_samples"])
        and is_nonneg_int(screen["comparable_samples"])
        and is_u64(screen["comparable_pairs"])
    ):
        return False
    if "fallback" in screen and screen["fallback"] is not None:
        if not is_nonempty_str(screen["fallback"]):
            return False
    return True


def _valid_fold_metadata(fold: dict) -> bool:
    if not all(k in fold for k in FOLD_REQUIRED_KEYS):
        return False
    if not set(fold.keys()).issubset(FOLD_ALLOWED_KEYS):
        return False
    bp = fold["breakpoint"]
    if bp is not None and (
        not isinstance(bp, dict)
        or not set(bp.keys()).issubset(BREAKPOINT_ALLOWED_KEYS)
        or "r_above" not in bp
        or not is_i32(bp["r_above"])
    ):
        return False
    if bp is not None:
        if "agreement" in bp and not is_finite_number(bp["agreement"]):
            return False
        if "n" in bp and not is_nonneg_int(bp["n"]):
            return False
    med = fold["median"]
    if med is not None and not is_i32(med):
        return False
    rel_trees = fold["released_trees"]
    if rel_trees is not None and not is_nonneg_int(rel_trees):
        return False
    ordered = fold["ordered"]
    if ordered is not None and not _valid_ordered_fold(ordered):
        return False
    for arm_name, key in (
        ("grouped-holdout", "grouped_holdout"),
        ("censored-screen", "censored_screen"),
        ("aft", "aft"),
        ("aft-amr", "aft_amr"),
    ):
        arm_fold = fold.get(key)
        if arm_fold is not None:
            if (
                not isinstance(arm_fold, dict)
                or not set(arm_fold.keys()).issubset(ARM_FOLD_ALLOWED_KEYS[arm_name])
                or "trees" not in arm_fold
                or "holdout" not in arm_fold
                or not is_nonneg_int(arm_fold["trees"])
                or not _valid_holdout(arm_fold["holdout"])
            ):
                return False
            if "candidates" in arm_fold and not is_nonneg_int(arm_fold["candidates"]):
                return False
            if "screen" in arm_fold and not _valid_screen(arm_fold["screen"]):
                return False
            if "sigma" in ARM_FOLD_COPIED_KEYS[arm_name]:
                if (
                    "sigma" not in arm_fold
                    or not (is_finite_number(arm_fold["sigma"]) and float(arm_fold["sigma"]) > 0.0)
                ):
                    return False
                for nll_k in ("val_nll", "test_nll"):
                    if nll_k in arm_fold and not (is_finite_number(arm_fold[nll_k]) and float(arm_fold[nll_k]) >= 0.0):
                        return False
    lin_fold = fold.get("linear_aft_amr")
    if lin_fold is not None:
        if (
            not isinstance(lin_fold, dict)
            or not set(lin_fold.keys()).issubset(ARM_FOLD_ALLOWED_KEYS["linear-aft-amr"])
            or "holdout" not in lin_fold
            or not _valid_holdout(lin_fold["holdout"])
            or "sigma" not in lin_fold
            or not (is_finite_number(lin_fold["sigma"]) and float(lin_fold["sigma"]) > 0.0)
            or "lambda" not in lin_fold
            or not (is_finite_number(lin_fold["lambda"]) and float(lin_fold["lambda"]) > 0.0)
        ):
            return False
        for k in ("candidates", "features_used", "iterations"):
            if k in lin_fold and not is_nonneg_int(lin_fold[k]):
                return False
        for nll_k in ("val_nll", "test_nll"):
            if nll_k in lin_fold and not (is_finite_number(lin_fold[nll_k]) and float(lin_fold[nll_k]) >= 0.0):
                return False
    het_fold = fold.get("hetero_aft_amr")
    if het_fold is not None:
        if fold.get("test_mic") == 0:
            return False
        if (
            not isinstance(het_fold, dict)
            or set(het_fold.keys()) != EXPERIMENTAL_ARM_FOLD_ALLOWED_KEYS["hetero-aft-amr"]
            or not _valid_holdout(het_fold["holdout"])
            or not is_nonneg_int(het_fold["candidates"])
            or not is_nonneg_int(het_fold["features_used"])
            or not is_nonneg_int(het_fold["iterations"])
            or not (is_finite_number(het_fold["lambda_mu"]) and float(het_fold["lambda_mu"]) > 0.0)
            or not (is_finite_number(het_fold["lambda_sigma"]) and float(het_fold["lambda_sigma"]) > 0.0)
            or not (is_finite_number(het_fold["mean_test_sigma"]) and float(het_fold["mean_test_sigma"]) > 0.0)
            or not (is_finite_number(het_fold["val_nll"]) and float(het_fold["val_nll"]) >= 0.0)
            or not (is_finite_number(het_fold["test_nll"]) and float(het_fold["test_nll"]) >= 0.0)
        ):
            return False
    res_fold = fold.get("amr_plus_k31_resid")
    if res_fold is not None:
        if (
            not isinstance(res_fold, dict)
            or not set(res_fold.keys()).issubset(ARM_FOLD_ALLOWED_KEYS["amr-plus-k31-resid"])
            or "base_trees" not in res_fold
            or "residual_trees" not in res_fold
            or "holdout" not in res_fold
            or not is_nonneg_int(res_fold["base_trees"])
            or not is_nonneg_int(res_fold["residual_trees"])
            or not _valid_holdout(res_fold["holdout"])
            or "sigma" not in res_fold
            or not (is_finite_number(res_fold["sigma"]) and float(res_fold["sigma"]) > 0.0)
        ):
            return False
        for k in ("base_candidates", "k31_candidates"):
            if k in res_fold and not is_nonneg_int(res_fold[k]):
                return False
        if "base_arm" in res_fold and res_fold["base_arm"] != "aft-amr":
            return False
        if "base_screen" in res_fold and not _valid_screen(res_fold["base_screen"]):
            return False
        for nll_k in ("base_val_nll", "val_nll", "test_nll"):
            if nll_k in res_fold and not (is_finite_number(res_fold[nll_k]) and float(res_fold[nll_k]) >= 0.0):
                return False
    return True


def fold_counts_equal(result):
    rows, folds = result.get("tested"), result.get("folds")
    if not isinstance(rows, list) or not isinstance(folds, list):
        return False
    for r in rows:
        if not isinstance(r, dict):
            return False
        if not all(k in r for k in TESTED_REQUIRED_KEYS):
            return False
        if not set(r.keys()).issubset(TESTED_ALLOWED_KEYS):
            return False
        if not is_nonneg_int(r["fold"]) or not is_i32(r["log2"]):
            return False
        censor = r["censor"]
        if not isinstance(censor, str) or censor not in VALID_CENSORS:
            return False
        if not isinstance(r["resistant"], bool):
            return False
        if not (0 <= r["fold"] < len(folds)):
            return False
    for f, fold in enumerate(folds):
        if not isinstance(fold, dict):
            return False
        if not all(k in fold for k in FOLD_REQUIRED_KEYS):
            return False
        test_mic = fold["test_mic"]
        test_exact = fold["test_exact"]
        test_resistant = fold["test_resistant"]
        if not (is_nonneg_int(test_mic) and is_nonneg_int(test_exact) and is_nonneg_int(test_resistant)):
            return False
        mine = [r for r in rows if r["fold"] == f]
        if (
            test_mic != len(mine)
            or test_exact != sum(1 for r in mine if r["censor"] == "Exact")
            or test_resistant != sum(1 for r in mine if r["resistant"])
        ):
            return False
        if not _valid_fold_metadata(fold):
            return False
    return True


def median_check(result, exp, report):
    """'equal', 'differs' or 'not possible': verifies n_mic against the release
    report, checks every row's median against its fold's median always, and
    recounts each fold's training median against micbase's B2 when every used
    MIC genome is tested."""
    rows, folds = result.get("tested"), result.get("folds")
    if not isinstance(rows, list) or not isinstance(folds, list):
        return "differs"
    n_mic = result.get("n_mic")
    n_exact = result.get("n_exact")
    if not (is_nonneg_int(n_mic) and is_nonneg_int(n_exact)) or n_exact > n_mic:
        return "differs"
    if result.get("unavailable") is not None:
        return "not possible" if (not rows and not folds) else "differs"
    if not folds:
        return "differs"
    if report is not None and not report.get("_bad"):
        rep_n_mic = report.get("n_mic")
        if rep_n_mic is None:
            return "differs"
        if exp["split"] == "lineage":
            if n_mic != rep_n_mic:
                return "differs"
        else:
            if n_mic > rep_n_mic:
                return "differs"
    total_test_mic = sum(f["test_mic"] for f in folds)
    if total_test_mic > n_mic:
        return "differs"
    if total_test_mic != n_mic:
        if exp["split"] == "lineage":
            return "differs"
        for f, fold in enumerate(folds):
            train_exact = fold.get("train_exact")
            train_mic = fold.get("train_mic")
            if not (is_nonneg_int(train_exact) and is_nonneg_int(train_mic)):
                return "differs"
            if train_mic + fold["test_mic"] != n_mic or train_exact + fold["test_exact"] != n_exact:
                return "differs"
            fold_med = fold.get("median")
            if fold["test_mic"] == 0:
                if fold_med is not None:
                    return "differs"
            else:
                if fold_med is not None and not is_i32(fold_med):
                    return "differs"
                if result.get("median_unavailable") is None and fold_med is None:
                    return "differs"
            mine = [r for r in rows if r["fold"] == f]
            if result.get("median_unavailable") is None:
                for r in mine:
                    r_med = r.get("median")
                    if not is_i32(r_med) or r_med != fold_med:
                        return "differs"
        return "not possible"
    for f, fold in enumerate(folds):
        train_exact = fold.get("train_exact")
        train_mic = fold.get("train_mic")
        if not (is_nonneg_int(train_exact) and is_nonneg_int(train_mic)):
            return "differs"
        train = [r["log2"] for r in rows if r["fold"] != f and r["censor"] == "Exact"]
        if train_exact != len(train) or train_mic != sum(1 for r in rows if r["fold"] != f):
            return "differs"
        want = lower_median(train) if fold["test_mic"] > 0 else None
        fold_med = fold.get("median")
        if want is None:
            if fold_med is not None:
                return "differs"
        elif not is_i32(fold_med) or fold_med != want:
            return "differs"
        mine = [r for r in rows if r["fold"] == f]
        if result.get("median_unavailable") is None:
            for r in mine:
                r_med = r.get("median")
                if want is None:
                    if r_med is not None:
                        return "differs"
                elif not is_i32(r_med) or r_med != want:
                    return "differs"
    return "equal"


def arm_unavailable(result, arm):
    key = ARM_BY_NAME[arm].json_key
    return result.get("unavailable") or result.get(f"{key}_unavailable")


def valid_prediction(arm: str, value) -> bool:
    spec = ARM_BY_NAME[arm]
    if spec.rounded:
        return is_finite_number(value)
    return is_i32(value)


def predictions_whole(result):
    """Every available requested arm predicts every tested row with a valid
    finite value, and every unavailable or unrequested arm predicts none.
    For hetero-aft-amr, location (`hetero_aft_amr`), positive scale
    (`hetero_aft_amr_sigma`), and fold diagnostics (`folds[*].hetero_aft_amr`)
    are strictly inseparable."""
    raw_arms = result.get("arms")
    if not valid_arm_list(raw_arms):
        return False
    res_arms = set(raw_arms)
    rows = result.get("tested")
    folds = result.get("folds")
    if not isinstance(rows, list) or not isinstance(folds, list):
        return False
    for spec in ARM_SPECS:
        in_run = spec.cli_name == "median" or spec.cli_name in res_arms
        vals = [r.get(spec.json_key) for r in rows]
        if not in_run or arm_unavailable(result, spec.cli_name):
            if any(v is not None for v in vals):
                return False
            if spec.cli_name == "hetero-aft-amr":
                if any(r.get("hetero_aft_amr_sigma") is not None for r in rows):
                    return False
                if any(isinstance(fl, dict) and fl.get("hetero_aft_amr") is not None for fl in folds):
                    return False
        else:
            if not all(spec.json_key in r and r[spec.json_key] is not None and valid_prediction(spec.cli_name, r[spec.json_key]) for r in rows):
                return False
            if spec.cli_name == "hetero-aft-amr":
                if not all(
                    "hetero_aft_amr_sigma" in r
                    and is_finite_number(r["hetero_aft_amr_sigma"])
                    and float(r["hetero_aft_amr_sigma"]) > 0.0
                    for r in rows
                ):
                    return False
                for fl in folds:
                    if not isinstance(fl, dict):
                        return False
                    if fl.get("test_mic", 0) == 0:
                        if fl.get("hetero_aft_amr") is not None:
                            return False
                    elif not isinstance(fl.get("hetero_aft_amr"), dict):
                        return False
    return True


def zero_tree_check(result):
    """Verify frozen Stage-1 scale and exact IEEE-754 bit-level zero-tree equality for amr-plus-k31-resid."""
    raw_arms = result.get("arms")
    if not valid_arm_list(raw_arms):
        return "differs"
    res_arms = set(raw_arms)
    if "amr-plus-k31-resid" not in res_arms or arm_unavailable(result, "amr-plus-k31-resid"):
        return "not applicable"
    has_aft_amr = "aft-amr" in res_arms
    if has_aft_amr and arm_unavailable(result, "aft-amr"):
        return "differs"
    rows = result.get("tested")
    folds = result.get("folds")
    if not isinstance(rows, list) or not isinstance(folds, list):
        return "differs"
    for f, fold in enumerate(folds):
        if not isinstance(fold, dict) or not is_nonneg_int(fold.get("test_mic")):
            return "differs"
        if fold["test_mic"] == 0:
            continue
        res_fold = fold.get("amr_plus_k31_resid")
        if not isinstance(res_fold, dict):
            return "differs"
        if res_fold.get("base_arm") != "aft-amr":
            return "differs"
        sigma = res_fold.get("sigma")
        if not is_finite_number(sigma) or float(sigma) <= 0.0:
            return "differs"
        resid_trees = res_fold.get("residual_trees")
        base_trees = res_fold.get("base_trees")
        if not (is_nonneg_int(resid_trees) and is_nonneg_int(base_trees)):
            return "differs"
        res_base_val = res_fold.get("base_val_nll")
        res_val = res_fold.get("val_nll")
        if not (
            is_finite_number(res_base_val) and float(res_base_val) >= 0.0
            and is_finite_number(res_val) and float(res_val) >= 0.0
        ):
            return "differs"
        if has_aft_amr:
            base_fold = fold.get("aft_amr")
            if not isinstance(base_fold, dict):
                return "differs"
            base_sigma = base_fold.get("sigma")
            if not is_finite_number(base_sigma) or float(base_sigma) <= 0.0:
                return "differs"
            if not f64_bits_equal(sigma, base_sigma):
                return "differs"
            if not is_nonneg_int(base_fold.get("trees")) or base_trees != base_fold["trees"]:
                return "differs"
            base_val = base_fold.get("val_nll")
            if not (is_finite_number(base_val) and float(base_val) >= 0.0):
                return "differs"
            if not f64_bits_equal(res_base_val, base_val):
                return "differs"
            if resid_trees == 0:
                if not f64_bits_equal(res_val, base_val):
                    return "differs"
                mine = [r for r in rows if r["fold"] == f]
                for r in mine:
                    p_resid = r.get("amr_plus_k31_resid")
                    p_base = r.get("aft_amr")
                    if not f64_bits_equal(p_resid, p_base):
                        return "differs"
    return "ok"


def nll_check(result):
    """Independently recompute held-out interval NLL for every available probabilistic arm."""
    raw_arms = result.get("arms")
    if not valid_arm_list(raw_arms):
        return "differs"
    res_arms = set(raw_arms)
    active = [
        spec for spec in ARM_SPECS
        if spec.probabilistic and spec.cli_name in res_arms and not arm_unavailable(result, spec.cli_name)
    ]
    if not active:
        return "not applicable"
    rows = result.get("tested")
    folds = result.get("folds")
    if not isinstance(rows, list) or not isinstance(folds, list):
        return "differs"
    for spec in active:
        for f, fold in enumerate(folds):
            if fold.get("test_mic", 0) <= 0:
                continue
            arm_fold = fold.get(spec.fold_key)
            if not isinstance(arm_fold, dict):
                return "differs"
            reported = arm_fold.get("test_nll")
            val_nll = arm_fold.get("val_nll")
            if not (
                is_finite_number(reported) and float(reported) >= 0.0
                and is_finite_number(val_nll) and float(val_nll) >= 0.0
            ):
                return "differs"
            if spec.cli_name == "hetero-aft-amr":
                l_mu = arm_fold.get("lambda_mu")
                l_sig = arm_fold.get("lambda_sigma")
                m_sig = arm_fold.get("mean_test_sigma")
                if not (
                    is_finite_number(l_mu) and float(l_mu) > 0.0
                    and is_finite_number(l_sig) and float(l_sig) > 0.0
                    and is_finite_number(m_sig) and float(m_sig) > 0.0
                ):
                    return "differs"
                sigma = None
            else:
                sigma = arm_fold.get("sigma")
                if not (is_finite_number(sigma) and float(sigma) > 0.0):
                    return "differs"
            if spec.cli_name == "linear-aft-amr":
                lam = arm_fold.get("lambda")
                if not (is_finite_number(lam) and float(lam) > 0.0):
                    return "differs"
            if spec.cli_name == "amr-plus-k31-resid":
                base_val_nll = arm_fold.get("base_val_nll")
                if not (is_finite_number(base_val_nll) and float(base_val_nll) >= 0.0):
                    return "differs"
            mine = [r for r in rows if r["fold"] == f]
            if not mine:
                return "differs"
            total = 0.0
            sig_total = 0.0
            for r in mine:
                pred = r.get(spec.json_key)
                if not is_finite_number(pred) or not is_finite_number(r.get("log2")):
                    return "differs"
                if spec.cli_name == "hetero-aft-amr":
                    row_sig = r.get("hetero_aft_amr_sigma")
                    if not (is_finite_number(row_sig) and float(row_sig) > 0.0):
                        return "differs"
                    eff_sigma = float(row_sig)
                    sig_total += eff_sigma
                else:
                    eff_sigma = float(sigma)
                try:
                    val = aft_interval_nll(float(pred), float(r["log2"]), r["censor"], eff_sigma)
                except (ValueError, OverflowError):
                    return "differs"
                if not math.isfinite(val):
                    return "differs"
                total += val
            mean_nll = total / len(mine)
            if not math.isfinite(mean_nll) or abs(mean_nll - float(reported)) > NLL_TOL:
                return "differs"
            if spec.cli_name == "hetero-aft-amr":
                mean_sig = sig_total / len(mine)
                if not math.isfinite(mean_sig) or abs(mean_sig - float(m_sig)) > NLL_TOL:
                    return "differs"
    return "ok"


def program_check(result, exp):
    """Validate program_inputs provenance whenever any AMR arm is listed in arms."""
    raw_arms = result.get("arms")
    res_arms = set(raw_arms) if valid_arm_list(raw_arms) else set()
    exp_arms = set(parse_exp_arms(exp["arms"]) or [])
    if not ((res_arms | exp_arms) & AMR_ARMS):
        return "differs" if result.get("program_inputs") is not None else "not applicable"
    pi = result.get("program_inputs")
    if not isinstance(pi, dict):
        return "differs"
    if not set(pi.keys()).issubset(PROGRAM_ALLOWED_KEYS):
        return "differs"
    col = pi.get("column")
    if not isinstance(col, str) or col not in VALID_PROGRAM_COLUMNS:
        return "differs"
    rows_mode = pi.get("rows")
    if not isinstance(rows_mode, str) or rows_mode not in VALID_PROGRAM_ROWS:
        return "differs"
    tables_read = pi.get("tables_read")
    samples = result.get("samples")
    if not (is_nonneg_int(tables_read) and is_nonneg_int(samples) and tables_read == samples):
        return "differs"
    sha = pi.get("tables_sha256")
    if not (isinstance(sha, str) and SHA256_RE.fullmatch(sha)):
        return "differs"
    for count_key in PROGRAM_REQUIRED_COUNTS:
        if count_key not in pi or not is_nonneg_int(pi[count_key]):
            return "differs"
    if "catalog_version_sha256" in pi:
        version_sha = pi["catalog_version_sha256"]
        if not (isinstance(version_sha, str) and SHA256_RE.fullmatch(version_sha)):
            return "differs"
    return "ok"


def fold_has_fit(fold, arm):
    return fold.get(ARM_BY_NAME[arm].fold_key) is not None


def score_arm(result, exp, arm):
    spec = ARM_BY_NAME[arm]
    rows, folds = result["tested"], result["folds"]
    scored = [f for f, fold in enumerate(folds) if fold["test_mic"] > 0]
    why = arm_unavailable(result, arm)
    exact = [r for r in rows if r["censor"] == "Exact"]
    atmost = [r for r in rows if r["censor"] == "AtMost"]
    above = [r for r in rows if r["censor"] == "Above"]
    resistant = [r for r in rows if r["resistant"]]
    susceptible = [r for r in rows if not r["resistant"]]
    no_bp = [f for f in scored if folds[f].get("breakpoint") is None]
    out = {
        "dataset": exp["dataset"],
        "species_slug": exp["species_slug"],
        "antibiotic": exp["antibiotic"],
        "split": exp["split"],
        "plan": exp["plan"],
        "seed": exp["seed"],
        "draw": "draw" if int(exp["seed"]) in (42, 43, 44) else "twin",
        "arm": arm,
        "unavailable": "yes" if why else "no",
        "folds": len(folds),
        "folds_scored": len(scored),
        "folds_undefined": sum(1 for f in scored if not fold_has_fit(folds[f], arm)),
        "folds_without_breakpoint": len(no_bp),
        "ea_exact_n": len(exact),
        "ea_all_n": len(rows),
        "ea_atmost_n": len(atmost),
        "ea_above_n": len(above),
        "interval_nll_n": len(rows) if spec.probabilistic else "",
        "interval_nll_exact_n": len(exact) if spec.probabilistic else "",
        "interval_nll_atmost_n": len(atmost) if spec.probabilistic else "",
        "interval_nll_above_n": len(above) if spec.probabilistic else "",
        "category_n": len(rows),
        "very_major_n": len(resistant),
        "major_n": len(susceptible),
        "ea_exact_reads": EA_READS,
        "category_reads": CATEGORY_READS,
    }
    for key in [
        "ea_exact", "ea_exact_count",
        "ea_all", "ea_all_count",
        "ea_atmost", "ea_atmost_count",
        "ea_above", "ea_above_count",
        "interval_nll", "interval_nll_exact", "interval_nll_atmost", "interval_nll_above",
        "category_agreement", "category_count",
        "very_major_rate", "very_major_count",
        "major_rate", "major_count",
    ]:
        out[key] = ""
    if why:
        return out

    raw = [r.get(spec.json_key) for r in rows]
    pred = [step(arm, v) for v in raw]
    if any(p is None for p in pred):
        raise ValueError(f"{exp['file']}: arm {arm} lacks a prediction")

    def count_ea(subset_censor=None):
        c = n = 0
        for r, p in zip(rows, pred):
            if subset_censor is not None and r["censor"] != subset_censor:
                continue
            n += 1
            if agrees(p, r):
                c += 1
        if n < MIN_FIGURE_N:
            return "", ""
        return c, c / n

    out["ea_exact_count"], out["ea_exact"] = count_ea("Exact")
    out["ea_all_count"], out["ea_all"] = count_ea(None)
    out["ea_atmost_count"], out["ea_atmost"] = count_ea("AtMost")
    out["ea_above_count"], out["ea_above"] = count_ea("Above")

    if spec.probabilistic:
        all_nlls, exact_nlls, atmost_nlls, above_nlls = [], [], [], []
        for r, val in zip(rows, raw):
            if arm == "hetero-aft-amr":
                sigma = float(r["hetero_aft_amr_sigma"])
            else:
                sigma = float(folds[r["fold"]][spec.fold_key]["sigma"])
            nll = aft_interval_nll(float(val), float(r["log2"]), r["censor"], sigma)
            all_nlls.append(nll)
            if r["censor"] == "Exact":
                exact_nlls.append(nll)
            elif r["censor"] == "AtMost":
                atmost_nlls.append(nll)
            else:
                above_nlls.append(nll)
        out["interval_nll"] = sum(all_nlls) / len(all_nlls) if len(all_nlls) >= MIN_FIGURE_N else ""
        out["interval_nll_exact"] = sum(exact_nlls) / len(exact_nlls) if len(exact_nlls) >= MIN_FIGURE_N else ""
        out["interval_nll_atmost"] = sum(atmost_nlls) / len(atmost_nlls) if len(atmost_nlls) >= MIN_FIGURE_N else ""
        out["interval_nll_above"] = sum(above_nlls) / len(above_nlls) if len(above_nlls) >= MIN_FIGURE_N else ""

    if no_bp or not rows:
        return out
    call = [p > folds[r["fold"]]["breakpoint"]["r_above"] for r, p in zip(rows, pred)]
    same = sum(1 for r, c in zip(rows, call) if c == r["resistant"])
    vme = sum(1 for r, c in zip(rows, call) if r["resistant"] and not c)
    me = sum(1 for r, c in zip(rows, call) if not r["resistant"] and c)
    if len(rows) >= MIN_FIGURE_N:
        out["category_count"], out["category_agreement"] = same, same / len(rows)
    if len(resistant) >= MIN_FIGURE_N:
        out["very_major_count"], out["very_major_rate"] = vme, vme / len(resistant)
    if len(susceptible) >= MIN_FIGURE_N:
        out["major_count"], out["major_rate"] = me, me / len(susceptible)
    return out


def fold_rows_for_arm(result, exp, arm):
    spec = ARM_BY_NAME[arm]
    rows, folds = result["tested"], result["folds"]
    why = arm_unavailable(result, arm)
    draw = "draw" if int(exp["seed"]) in (42, 43, 44) else "twin"
    out = []
    for f, fold in enumerate(folds):
        mine = [r for r in rows if r["fold"] == f]
        rec = {
            "dataset": exp["dataset"],
            "species_slug": exp["species_slug"],
            "antibiotic": exp["antibiotic"],
            "split": exp["split"],
            "plan": exp["plan"],
            "seed": exp["seed"],
            "draw": draw,
            "fold": f,
            "arm": arm,
            "unavailable": "yes" if why else "no",
            "test_mic": len(mine),
            "ea_all_count": "",
            "ea_all": "",
            "interval_nll": "",
            "sigma": "",
            "lambda": "",
            "trees": "",
            "residual_trees": "",
            "holdout_unit": "",
            "holdout_groups": "",
            "holdout_fallback": "",
        }
        arm_fold = fold.get(spec.fold_key)
        if arm == "released":
            if arm_fold is not None:
                rec["trees"] = arm_fold
        elif (arm in ARM_FOLD_COPIED_KEYS or arm in EXPERIMENTAL_ARM_FOLD_COPIED_KEYS) and isinstance(arm_fold, dict):
            copied = ARM_FOLD_COPIED_KEYS[arm] if arm in ARM_FOLD_COPIED_KEYS else EXPERIMENTAL_ARM_FOLD_COPIED_KEYS[arm]
            if "sigma" in copied and "sigma" in arm_fold and arm_fold["sigma"] is not None:
                rec["sigma"] = f"{float(arm_fold['sigma']):.12g}"
            elif "mean_test_sigma" in copied and "mean_test_sigma" in arm_fold and arm_fold["mean_test_sigma"] is not None:
                rec["sigma"] = f"{float(arm_fold['mean_test_sigma']):.12g}"
            if "lambda" in copied and "lambda" in arm_fold and arm_fold["lambda"] is not None:
                rec["lambda"] = f"{float(arm_fold['lambda']):.12g}"
            elif "lambda_mu" in copied and "lambda_mu" in arm_fold and arm_fold["lambda_mu"] is not None:
                rec["lambda"] = f"{float(arm_fold['lambda_mu']):.12g}"
            if "trees" in copied and "trees" in arm_fold and arm_fold["trees"] is not None:
                rec["trees"] = arm_fold["trees"]
            elif "base_trees" in copied and "base_trees" in arm_fold and arm_fold["base_trees"] is not None:
                rec["trees"] = arm_fold["base_trees"]
            if "residual_trees" in copied and "residual_trees" in arm_fold and arm_fold["residual_trees"] is not None:
                rec["residual_trees"] = arm_fold["residual_trees"]
            if "holdout" in copied:
                holdout = arm_fold.get("holdout")
                if isinstance(holdout, dict):
                    rec["holdout_unit"] = holdout.get("unit", "")
                    rec["holdout_groups"] = holdout.get("groups", "")
                    rec["holdout_fallback"] = holdout.get("fallback") or ""

        if not why and len(mine) >= MIN_FIGURE_N:
            pred = [step(arm, r.get(spec.json_key)) for r in mine]
            ea_c = sum(1 for r, p in zip(mine, pred) if agrees(p, r))
            rec["ea_all_count"] = ea_c
            rec["ea_all"] = ea_c / len(mine)
            if spec.probabilistic:
                if arm == "hetero-aft-amr":
                    nlls = [
                        aft_interval_nll(
                            float(r.get(spec.json_key)),
                            float(r["log2"]),
                            r["censor"],
                            float(r["hetero_aft_amr_sigma"]),
                        )
                        for r in mine
                    ]
                else:
                    sigma = float(arm_fold["sigma"])
                    nlls = [
                        aft_interval_nll(float(r.get(spec.json_key)), float(r["log2"]), r["censor"], sigma)
                        for r in mine
                    ]
                rec["interval_nll"] = sum(nlls) / len(nlls)
        out.append(rec)
    return out


def _valid_result_format(result, exp) -> bool:
    if not isinstance(result, dict):
        return False
    if not all(k in result for k in RESULT_REQUIRED_KEYS):
        return False
    if not set(result.keys()).issubset(RESULT_ALLOWED_KEYS):
        return False
    if not (isinstance(result["format"], str) and result["format"] == FORMAT):
        return False
    if not (is_i32(result["evaluation_revision"]) and result["evaluation_revision"] == REVISION):
        return False
    if not (isinstance(result["id"], str) and result["id"] == exp["dataset"]):
        return False
    if not (isinstance(result["species_slug"], str) and result["species_slug"] == exp["species_slug"]):
        return False
    if not (is_nonempty_str(result["antibiotic"]) and result["antibiotic"] == exp["antibiotic"]):
        return False
    for k in ("min_support", "samples", "resistant", "n_groups", "n_mic", "n_exact"):
        if not is_nonneg_int(result[k]):
            return False
    if result["class_check"] is not None and not is_nonempty_str(result["class_check"]):
        return False
    if not (is_finite_number(result["seconds"]) and float(result["seconds"]) >= 0.0):
        return False
    if not _valid_eval_config(result["eval_config"]):
        return False
    for k in REQUIRED_UNAVAILABLE_KEYS:
        if result[k] is not None and not is_nonempty_str(result[k]):
            return False
    for k in OPTIONAL_UNAVAILABLE_KEYS:
        if k in result and result[k] is not None and not is_nonempty_str(result[k]):
            return False
    return True


def check_one(exp, results_dir, release_dir, anchors, rebuilt, shared_fold_files=frozenset()):
    """Return (check_row, result_or_None)."""
    row = {c: "" for c in CHECK_COLUMNS}
    row.update({c: exp[c] for c in ["dataset", "split", "plan", "seed", "file"]})
    path = os.path.join(results_dir, exp["file"])
    row["exists"] = "yes" if os.path.isfile(path) else "no"
    if row["exists"] == "no":
        row["ok"] = "no"
        return row, None
    result, loaded = load_json_safe(path)
    if not loaded or not isinstance(result, dict):
        row["format"] = "differs"
        row["ok"] = "no"
        return row, None
    row["format"] = "ok" if _valid_result_format(result, exp) else "differs"
    report = read_report(release_dir, exp["dataset"])
    row["fingerprint"] = fingerprint_check(
        result, exp, report, anchors.get(exp["dataset"]), rebuilt.get(exp["dataset"])
    )
    row["plan_and_arms"] = "ok" if (
        plan_matches(result, exp) and fold_file_key(result, exp) not in shared_fold_files
    ) else "differs"
    row["fold_counts"] = "equal" if fold_counts_equal(result) else "differs"
    row["median_check"] = median_check(result, exp, report) if row["fold_counts"] == "equal" else "differs"
    row["predictions"] = "whole" if (row["fold_counts"] == "equal" and predictions_whole(result)) else "partial"
    row["zero_tree_check"] = zero_tree_check(result) if row["fold_counts"] == "equal" else "differs"
    row["nll_check"] = nll_check(result) if row["fold_counts"] == "equal" else "differs"
    row["program_check"] = program_check(result, exp)
    row["ok"] = "yes" if (
        row["format"] == "ok"
        and (
            row["fingerprint"] in ("equal", "equal with the release's breakpoint")
            or row["fingerprint"].startswith("seed ")
        )
        and row["plan_and_arms"] == "ok"
        and row["fold_counts"] == "equal"
        and row["median_check"] != "differs"
        and row["predictions"] == "whole"
        and row["zero_tree_check"] != "differs"
        and row["nll_check"] != "differs"
        and row["program_check"] != "differs"
    ) else "no"
    return row, result


def format_cell(col, v):
    if isinstance(v, float):
        if col in NLL_SCORE_COLUMNS:
            s = f"{v:.9f}"
            return "0.000000000" if s == "-0.000000000" else s
        s = f"{v:.6f}"
        return "0.000000" if s == "-0.000000" else s
    text = str(v)
    if any(ch in text for ch in ("\t", "\n", "\r")):
        raise ValueError(f"TSV cell for {col} contains tab or newline: {text!r}")
    return text


def write_tsv(path, columns, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(columns) + "\n")
        for r in rows:
            f.write("\t".join(format_cell(c, r[c]) for c in columns) + "\n")


def main(argv):
    if len(argv) not in (4, 5):
        print(__doc__.strip().splitlines()[2], file=sys.stderr)
        return 3
    expect_path, results_dir, release_dir, out = argv[:4]
    probe_dir = argv[4] if len(argv) == 5 else None
    try:
        os.makedirs(out, exist_ok=True)
        for name in ("checks.tsv", "scores.tsv", "folds.tsv"):
            stale = os.path.join(out, name)
            if os.path.exists(stale):
                os.remove(stale)
    except OSError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    try:
        expect = read_expect(expect_path)
    except (OSError, UnicodeDecodeError, ValueError, csv.Error) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2

    anchors, rebuilt = {}, {}
    for exp in expect:
        path = os.path.join(results_dir, exp["file"])
        if exp["split"] == "lineage" and exp["seed"] == "42" and os.path.isfile(path):
            result, loaded = load_json_safe(path)
            if not loaded or not isinstance(result, dict):
                continue
            report = read_report(release_dir, exp["dataset"])
            if at_release_settings(result, report):
                anchors[exp["dataset"]] = result
            elif probe_confirms(result, report, probe_dir, exp["dataset"]):
                anchors[exp["dataset"]] = result
                rebuilt[exp["dataset"]] = result["input_fingerprint"]

    # A fold file run twice gives one scheme twice and passes; one digest under
    # 2 schemes means a result was relabelled, so each result on it fails.
    fold_file_schemes = {}
    for exp in expect:
        path = os.path.join(results_dir, exp["file"])
        if exp["split"] == "study" and os.path.isfile(path):
            result, loaded = load_json_safe(path)
            key = fold_file_key(result, exp) if loaded else None
            if key is not None:
                scheme = result["plan"].get("scheme")
                fold_file_schemes.setdefault(key, set()).add(scheme if isinstance(scheme, str) else None)
    shared_fold_files = frozenset(k for k, schemes in fold_file_schemes.items() if len(schemes) > 1)

    checks, scored, fold_rows = [], [], []
    for exp in expect:
        row, result = check_one(exp, results_dir, release_dir, anchors, rebuilt, shared_fold_files)
        checks.append(row)
        if result is not None and row["ok"] == "yes":
            exp_arms = set(parse_exp_arms(exp["arms"]))
            arms = [a for a in ALL_ARMS if a == "median" or a in exp_arms]
            scored.extend(score_arm(result, exp, arm) for arm in arms)
            for arm in arms:
                fold_rows.extend(fold_rows_for_arm(result, exp, arm))

    try:
        write_tsv(os.path.join(out, "checks.tsv"), CHECK_COLUMNS, checks)
    except (OSError, ValueError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    missing = sum(1 for r in checks if r["exists"] == "no")
    failed = sum(1 for r in checks if r["ok"] == "no")
    print(f"checks: {len(checks)} results expected, {missing} missing, {failed} failed")
    if missing:
        return 2
    if failed:
        return 1
    try:
        write_tsv(os.path.join(out, "scores.tsv"), SCORE_COLUMNS, scored)
        write_tsv(os.path.join(out, "folds.tsv"), FOLD_COLUMNS, fold_rows)
    except (OSError, ValueError) as e:
        for name in ("scores.tsv", "folds.tsv"):
            stale = os.path.join(out, name)
            if os.path.exists(stale):
                os.remove(stale)
        print(f"error: {e}", file=sys.stderr)
        return 2
    print(f"scores: {len(scored)} rows written, folds: {len(fold_rows)} rows written")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
