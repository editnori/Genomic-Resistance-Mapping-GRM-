"""Scores `grm learn --exp-mic` results across all legacy, AFT, and AMR-hybrid arms.

  python3 -I scripts/mic-aft/score.py <expect.tsv> <results dir> <release dir> <out dir> [<probe dir>]

<expect.tsv> lists every result the run must hold, one per line, with columns
dataset, species_slug, split (lineage or study), plan (lineage-s42,
study-whole, ...), seed, arms (comma list of fittable arms) and file (the
result's path under <results dir>).

Supports all nine arms:
  - legacy: released, ordered, median
  - stage 1: grouped-holdout, censored-screen, aft
  - stage 2: aft-amr, linear-aft-amr, amr-plus-k31-resid

Every result is checked before any score is written (fail-closed):
  - exists: the file exists;
  - format: format is grm-mic-plan-result-v1, evaluation_revision is 14, and id
    and species_slug match expect.tsv;
  - fingerprint: release settings/fingerprint match, probe confirmation for
    rebuilt breakpoints, or seed 43..47 lineage cohort equality with seed 42;
  - plan_and_arms: plan kind/scheme/seed and sorted arm list match expect.tsv;
  - fold_counts: each fold's test_mic, test_exact and test_resistant recount
    from tested rows;
  - median_check: each fold's training median equals micbase's B2 lower median
    recounted from the other folds' exact MICs;
  - predictions: every available arm predicts every tested row with a valid
    finite value, and every unavailable or unrequested arm predicts none;
  - zero_tree_check: when amr-plus-k31-resid is present and available, each
    scored fold has base_arm == "aft-amr", finite sigma > 0, sigma equal to
    aft-amr's sigma when aft-amr is present, and exact bit-level float equality
    with aft-amr before rounding on every tested row of folds with
    residual_trees == 0;
  - nll_check: for every available probabilistic arm (aft, aft-amr,
    linear-aft-amr, amr-plus-k31-resid), independently recomputed Logistic-AFT
    interval NLL matches each scored fold's test_nll within 1e-9;
  - program_check: whenever any AMR arm (aft-amr, linear-aft-amr,
    amr-plus-k31-resid) is listed in arms, program_inputs is present with
    tables_read == samples, 64-char lowercase hex tables_sha256, and valid
    column and rows values.

checks.tsv is always written. If any expected file is missing (exit 2) or any
check fails (exit 1), scores.tsv and folds.tsv are not written. Outputs hold
aggregates only: zero genome IDs, zero sequences, and zero gene/element names.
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
    ArmSpec("amr-plus-k31-resid", "amr_plus_k31_resid", "amr_plus_k31_resid", True, True, True),
)

ARMS = [spec.cli_name for spec in ARM_SPECS]
ARM_BY_NAME = {spec.cli_name: spec for spec in ARM_SPECS}
FITTABLE_ARMS = frozenset(spec.cli_name for spec in ARM_SPECS if spec.cli_name != "median")
PROBABILISTIC_ARMS = frozenset(spec.cli_name for spec in ARM_SPECS if spec.probabilistic)
AMR_ARMS = frozenset(spec.cli_name for spec in ARM_SPECS if spec.amr)

VALID_CENSORS = frozenset({"Exact", "AtMost", "Above"})
VALID_PROGRAM_COLUMNS = frozenset({"symbol", "subclass", "class"})
VALID_PROGRAM_ROWS = frozenset({"amr", "all"})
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
    "catalog_version",
})
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
NLL_TOL = 1e-9

EXPECT_COLUMNS = ["dataset", "species_slug", "split", "plan", "seed", "arms", "file"]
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
    "test_mic", "test_exact", "test_atmost", "test_above",
    "ea_exact_count", "ea_exact_n",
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


def is_nonneg_int(value) -> bool:
    return is_int(value) and value >= 0


def is_nonempty_str(value) -> bool:
    return isinstance(value, str) and bool(value)


def is_finite_number(value) -> bool:
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return False
    try:
        return math.isfinite(float(value))
    except OverflowError:
        return False


def f64_bits_equal(a, b) -> bool:
    """Exact IEEE-754 64-bit equality (matching Rust f64::to_bits(), distinguishing -0.0 and +0.0)."""
    if not (is_finite_number(a) and is_finite_number(b)):
        return False
    return struct.pack("!d", float(a)) == struct.pack("!d", float(b))


def valid_arm_list(arms) -> bool:
    return isinstance(arms, list) and all(isinstance(a, str) for a in arms)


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
    for i, cells in enumerate(rows[1:], start=2):
        if len(cells) != len(EXPECT_COLUMNS):
            raise ValueError(f"{path}: line {i} has {len(cells)} cells, want {len(EXPECT_COLUMNS)}")
        out.append(dict(zip(EXPECT_COLUMNS, cells)))
    return out


def read_report(release_dir, dataset):
    """The settings and input fingerprint of the dataset's release report, or None."""
    path = os.path.join(release_dir, "datasets", dataset + ".json")
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as f:
        doc = json.load(f)
    if not isinstance(doc, dict):
        return None
    return {"eval_config": doc.get("eval_config"), "input_fingerprint": doc.get("input_fingerprint")}


def at_release_settings(result, report):
    return (
        isinstance(result, dict)
        and report is not None
        and isinstance(report.get("eval_config"), dict)
        and is_nonempty_str(report.get("input_fingerprint"))
        and isinstance(result.get("eval_config"), dict)
        and is_nonempty_str(result.get("input_fingerprint"))
        and result["eval_config"] == report["eval_config"]
        and result["input_fingerprint"] == report["input_fingerprint"]
    )


def strip(result):
    """A result without its input fingerprint and its wall time."""
    return {k: v for k, v in result.items() if k not in ("input_fingerprint", "seconds")}


def probe_confirms(result, report, probe_dir, dataset):
    """`result`, the run's seed-42 lineage result, read the release's inputs
    but the dataset breakpoint: its probe holds the release's settings and
    fingerprint and is the same result otherwise."""
    if not probe_dir or report is None or not isinstance(result, dict):
        return False
    path = os.path.join(probe_dir, f"{dataset}.lineage-s42.mic.json")
    if not os.path.isfile(path):
        return False
    with open(path, encoding="utf-8") as f:
        probe = json.load(f)
    return (
        isinstance(probe, dict)
        and at_release_settings(probe, report)
        and isinstance(result.get("eval_config"), dict)
        and result["eval_config"] == report["eval_config"]
        and is_nonempty_str(result.get("input_fingerprint"))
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
    cfg = result.get("eval_config")
    rep_cfg = report.get("eval_config")
    fp = result.get("input_fingerprint")
    if not (isinstance(cfg, dict) and isinstance(rep_cfg, dict) and is_nonempty_str(fp)):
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
        and is_int(seed_val)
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
        ok = (
            plan.get("kind") == "lineage"
            and is_int(plan_seed)
            and exp["plan"] == f"lineage-s{plan_seed}"
            and str(plan_seed) == exp["seed"]
        )
    elif exp["split"] == "study":
        ok = (
            plan.get("kind") == "fold-file"
            and isinstance(plan.get("scheme"), str)
            and plan["scheme"] == exp["plan"]
        )
    else:
        return False
    return ok and sorted(res_arms) == sorted(exp_arms)


def _valid_holdout(holdout) -> bool:
    if not isinstance(holdout, dict):
        return False
    if not isinstance(holdout.get("unit"), str):
        return False
    if not is_nonneg_int(holdout.get("groups")):
        return False
    fb = holdout.get("fallback")
    if fb is not None and not isinstance(fb, str):
        return False
    return True


def _valid_fold_metadata(fold: dict) -> bool:
    bp = fold.get("breakpoint")
    if bp is not None and (not isinstance(bp, dict) or not is_int(bp.get("r_above"))):
        return False
    rel_trees = fold.get("released_trees")
    if rel_trees is not None and not is_nonneg_int(rel_trees):
        return False
    ordered = fold.get("ordered")
    if ordered is not None and not isinstance(ordered, dict):
        return False
    for key in ("grouped_holdout", "censored_screen", "aft", "aft_amr"):
        arm_fold = fold.get(key)
        if arm_fold is not None:
            if (
                not isinstance(arm_fold, dict)
                or not is_nonneg_int(arm_fold.get("trees"))
                or not _valid_holdout(arm_fold.get("holdout"))
            ):
                return False
    lin_fold = fold.get("linear_aft_amr")
    if lin_fold is not None:
        if not isinstance(lin_fold, dict) or not _valid_holdout(lin_fold.get("holdout")):
            return False
    res_fold = fold.get("amr_plus_k31_resid")
    if res_fold is not None:
        if (
            not isinstance(res_fold, dict)
            or not is_nonneg_int(res_fold.get("base_trees"))
            or not is_nonneg_int(res_fold.get("residual_trees"))
            or not _valid_holdout(res_fold.get("holdout"))
        ):
            return False
    return True


def fold_counts_equal(result):
    rows, folds = result.get("tested"), result.get("folds")
    if not isinstance(rows, list) or not isinstance(folds, list):
        return False
    for r in rows:
        if not isinstance(r, dict):
            return False
        if not is_int(r.get("fold")) or not is_int(r.get("log2")):
            return False
        if r.get("censor") not in VALID_CENSORS or not isinstance(r.get("resistant"), bool):
            return False
        if not (0 <= r["fold"] < len(folds)):
            return False
    for f, fold in enumerate(folds):
        if not isinstance(fold, dict):
            return False
        test_mic = fold.get("test_mic")
        test_exact = fold.get("test_exact")
        test_resistant = fold.get("test_resistant")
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


def median_check(result):
    """'equal', 'differs' or 'not possible': each fold's training median
    against micbase's B2 on the other folds' tested exact MICs."""
    rows, folds = result.get("tested"), result.get("folds")
    if not isinstance(rows, list) or not isinstance(folds, list):
        return "differs"
    if result.get("unavailable"):
        return "not possible"
    if not folds:
        return "differs"
    n_mic = result.get("n_mic")
    if not is_nonneg_int(n_mic):
        return "differs"
    total_test_mic = sum(f["test_mic"] for f in folds)
    if total_test_mic > n_mic:
        return "differs"
    if total_test_mic != n_mic:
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
        elif not is_int(fold_med) or fold_med != want:
            return "differs"
        mine = [r for r in rows if r["fold"] == f]
        if result.get("median_unavailable") is None:
            for r in mine:
                r_med = r.get("median")
                if want is None:
                    if r_med is not None:
                        return "differs"
                elif not is_int(r_med) or r_med != want:
                    return "differs"
    return "equal"


def arm_unavailable(result, arm):
    key = ARM_BY_NAME[arm].json_key
    return result.get("unavailable") or result.get(f"{key}_unavailable")


def valid_prediction(arm: str, value) -> bool:
    spec = ARM_BY_NAME[arm]
    if spec.rounded:
        return is_finite_number(value)
    return is_int(value)


def predictions_whole(result):
    """Every available requested arm predicts every tested row with a valid
    finite value, and every unavailable or unrequested arm predicts none."""
    raw_arms = result.get("arms")
    if not valid_arm_list(raw_arms):
        return False
    res_arms = set(raw_arms)
    rows = result.get("tested")
    if not isinstance(rows, list):
        return False
    for spec in ARM_SPECS:
        in_run = spec.cli_name == "median" or spec.cli_name in res_arms
        vals = [r.get(spec.json_key) for r in rows]
        if not in_run or arm_unavailable(result, spec.cli_name):
            if any(v is not None for v in vals):
                return False
        else:
            if not all(v is not None and valid_prediction(spec.cli_name, v) for v in vals):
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
            sigma = arm_fold.get("sigma")
            reported = arm_fold.get("test_nll")
            val_nll = arm_fold.get("val_nll")
            if not (
                is_finite_number(sigma) and float(sigma) > 0.0
                and is_finite_number(reported) and float(reported) >= 0.0
                and is_finite_number(val_nll) and float(val_nll) >= 0.0
            ):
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
            for r in mine:
                pred = r.get(spec.json_key)
                if not is_finite_number(pred):
                    return "differs"
                try:
                    val = aft_interval_nll(float(pred), float(r["log2"]), r["censor"], float(sigma))
                except ValueError:
                    return "differs"
                if not math.isfinite(val):
                    return "differs"
                total += val
            mean_nll = total / len(mine)
            if not math.isfinite(mean_nll) or abs(mean_nll - float(reported)) > NLL_TOL:
                return "differs"
    return "ok"


def program_check(result, exp):
    """Validate program_inputs provenance whenever any AMR arm is listed in arms."""
    raw_arms = result.get("arms")
    res_arms = set(raw_arms) if valid_arm_list(raw_arms) else set()
    exp_arms = set(parse_exp_arms(exp["arms"]) or [])
    if not ((res_arms | exp_arms) & AMR_ARMS):
        return "not applicable"
    pi = result.get("program_inputs")
    if not isinstance(pi, dict):
        return "differs"
    if not set(pi.keys()).issubset(PROGRAM_ALLOWED_KEYS):
        return "differs"
    if pi.get("column") not in VALID_PROGRAM_COLUMNS:
        return "differs"
    if pi.get("rows") not in VALID_PROGRAM_ROWS:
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
    if "catalog_version" in pi and pi["catalog_version"] is not None:
        if not isinstance(pi["catalog_version"], str) or not pi["catalog_version"].strip():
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
        "antibiotic": result.get("antibiotic", ""),
        "split": exp["split"],
        "plan": exp["plan"],
        "seed": exp["seed"],
        "draw": "draw" if int(exp["seed"]) in (42, 43, 44) else "twin",
        "arm": arm,
        "unavailable": why or "",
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
        return c, (c / n if n else "")

    out["ea_exact_count"], out["ea_exact"] = count_ea("Exact")
    out["ea_all_count"], out["ea_all"] = count_ea(None)
    out["ea_atmost_count"], out["ea_atmost"] = count_ea("AtMost")
    out["ea_above_count"], out["ea_above"] = count_ea("Above")

    if spec.probabilistic:
        all_nlls, exact_nlls, atmost_nlls, above_nlls = [], [], [], []
        for r, val in zip(rows, raw):
            sigma = float(folds[r["fold"]][spec.fold_key]["sigma"])
            nll = aft_interval_nll(float(val), float(r["log2"]), r["censor"], sigma)
            all_nlls.append(nll)
            if r["censor"] == "Exact":
                exact_nlls.append(nll)
            elif r["censor"] == "AtMost":
                atmost_nlls.append(nll)
            else:
                above_nlls.append(nll)
        out["interval_nll"] = sum(all_nlls) / len(all_nlls) if all_nlls else ""
        out["interval_nll_exact"] = sum(exact_nlls) / len(exact_nlls) if exact_nlls else ""
        out["interval_nll_atmost"] = sum(atmost_nlls) / len(atmost_nlls) if atmost_nlls else ""
        out["interval_nll_above"] = sum(above_nlls) / len(above_nlls) if above_nlls else ""

    if no_bp or not rows:
        return out
    call = [p > folds[r["fold"]]["breakpoint"]["r_above"] for r, p in zip(rows, pred)]
    same = sum(1 for r, c in zip(rows, call) if c == r["resistant"])
    vme = sum(1 for r, c in zip(rows, call) if r["resistant"] and not c)
    me = sum(1 for r, c in zip(rows, call) if not r["resistant"] and c)
    out["category_count"], out["category_agreement"] = same, same / len(rows)
    out["very_major_count"] = vme
    out["very_major_rate"] = vme / len(resistant) if resistant else ""
    out["major_count"] = me
    out["major_rate"] = me / len(susceptible) if susceptible else ""
    return out


def fold_rows_for_arm(result, exp, arm):
    spec = ARM_BY_NAME[arm]
    rows, folds = result["tested"], result["folds"]
    why = arm_unavailable(result, arm)
    draw = "draw" if int(exp["seed"]) in (42, 43, 44) else "twin"
    out = []
    for f, fold in enumerate(folds):
        mine = [r for r in rows if r["fold"] == f]
        exact = [r for r in mine if r["censor"] == "Exact"]
        atmost = [r for r in mine if r["censor"] == "AtMost"]
        above = [r for r in mine if r["censor"] == "Above"]
        rec = {
            "dataset": exp["dataset"],
            "species_slug": exp["species_slug"],
            "antibiotic": result.get("antibiotic", ""),
            "split": exp["split"],
            "plan": exp["plan"],
            "seed": exp["seed"],
            "draw": draw,
            "fold": f,
            "arm": arm,
            "unavailable": why or "",
            "test_mic": len(mine),
            "test_exact": len(exact),
            "test_atmost": len(atmost),
            "test_above": len(above),
            "ea_exact_count": "",
            "ea_exact_n": len(exact),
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
        elif isinstance(arm_fold, dict):
            if "sigma" in arm_fold and arm_fold["sigma"] is not None:
                rec["sigma"] = f"{float(arm_fold['sigma']):.12g}"
            if "lambda" in arm_fold and arm_fold["lambda"] is not None:
                rec["lambda"] = f"{float(arm_fold['lambda']):.12g}"
            if "trees" in arm_fold and arm_fold["trees"] is not None:
                rec["trees"] = arm_fold["trees"]
            elif "base_trees" in arm_fold and arm_fold["base_trees"] is not None:
                rec["trees"] = arm_fold["base_trees"]
            if "residual_trees" in arm_fold and arm_fold["residual_trees"] is not None:
                rec["residual_trees"] = arm_fold["residual_trees"]
            holdout = arm_fold.get("holdout")
            if isinstance(holdout, dict):
                rec["holdout_unit"] = holdout.get("unit", "")
                rec["holdout_groups"] = holdout.get("groups", "")
                rec["holdout_fallback"] = holdout.get("fallback") or ""

        if not why and mine:
            pred = [step(arm, r.get(spec.json_key)) for r in mine]
            rec["ea_exact_count"] = sum(
                1 for r, p in zip(mine, pred) if r["censor"] == "Exact" and agrees(p, r)
            )
            if spec.probabilistic:
                sigma = float(arm_fold["sigma"])
                nlls = [
                    aft_interval_nll(float(r.get(spec.json_key)), float(r["log2"]), r["censor"], sigma)
                    for r in mine
                ]
                rec["interval_nll"] = sum(nlls) / len(nlls)
        out.append(rec)
    return out


def check_one(exp, results_dir, release_dir, anchors, rebuilt):
    """Return (check_row, result_or_None)."""
    row = {c: "" for c in CHECK_COLUMNS}
    row.update({c: exp[c] for c in ["dataset", "split", "plan", "seed", "file"]})
    path = os.path.join(results_dir, exp["file"])
    row["exists"] = "yes" if os.path.isfile(path) else "no"
    if row["exists"] == "no":
        row["ok"] = "no"
        return row, None
    with open(path, encoding="utf-8") as f:
        result = json.load(f)
    row["format"] = "ok" if (
        isinstance(result, dict)
        and isinstance(result.get("format"), str)
        and result["format"] == FORMAT
        and is_int(result.get("evaluation_revision"))
        and result["evaluation_revision"] == REVISION
        and isinstance(result.get("id"), str)
        and result["id"] == exp["dataset"]
        and isinstance(result.get("species_slug"), str)
        and result["species_slug"] == exp["species_slug"]
    ) else "differs"
    if not isinstance(result, dict):
        row["ok"] = "no"
        return row, None
    report = read_report(release_dir, exp["dataset"])
    row["fingerprint"] = fingerprint_check(
        result, exp, report, anchors.get(exp["dataset"]), rebuilt.get(exp["dataset"])
    )
    row["plan_and_arms"] = "ok" if plan_matches(result, exp) else "differs"
    row["fold_counts"] = "equal" if fold_counts_equal(result) else "differs"
    row["median_check"] = median_check(result) if row["fold_counts"] == "equal" else "differs"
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
    os.makedirs(out, exist_ok=True)
    expect = read_expect(expect_path)
    anchors, rebuilt = {}, {}
    for exp in expect:
        path = os.path.join(results_dir, exp["file"])
        if exp["split"] == "lineage" and exp["seed"] == "42" and os.path.isfile(path):
            with open(path, encoding="utf-8") as f:
                result = json.load(f)
            report = read_report(release_dir, exp["dataset"])
            if at_release_settings(result, report):
                anchors[exp["dataset"]] = result
            elif probe_confirms(result, report, probe_dir, exp["dataset"]):
                anchors[exp["dataset"]] = result
                rebuilt[exp["dataset"]] = result["input_fingerprint"]

    checks, scored, fold_rows = [], [], []
    for exp in expect:
        row, result = check_one(exp, results_dir, release_dir, anchors, rebuilt)
        checks.append(row)
        if result is not None and row["ok"] == "yes":
            exp_arms = set(parse_exp_arms(exp["arms"]))
            arms = [a for a in ARMS if a == "median" or a in exp_arms]
            scored.extend(score_arm(result, exp, arm) for arm in arms)
            for arm in arms:
                fold_rows.extend(fold_rows_for_arm(result, exp, arm))

    write_tsv(os.path.join(out, "checks.tsv"), CHECK_COLUMNS, checks)
    missing = sum(1 for r in checks if r["exists"] == "no")
    failed = sum(1 for r in checks if r["ok"] == "no")
    print(f"checks: {len(checks)} results expected, {missing} missing, {failed} failed")
    for name in ("scores.tsv", "folds.tsv"):
        stale = os.path.join(out, name)
        if os.path.exists(stale):
            os.remove(stale)
    if missing:
        return 2
    if failed:
        return 1
    write_tsv(os.path.join(out, "scores.tsv"), SCORE_COLUMNS, scored)
    write_tsv(os.path.join(out, "folds.tsv"), FOLD_COLUMNS, fold_rows)
    print(f"scores: {len(scored)} rows written, folds: {len(fold_rows)} rows written")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
