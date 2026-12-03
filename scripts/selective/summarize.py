"""Species-level cross-split aggregator for nested selective calling (`grm-selective-v1`).

Usage:
  python3 -I scripts/selective/summarize.py <input...> --out <out_dir>
      [--scan-species-json <species.json>...]

Reads `grm-selective-v1` JSON outputs written by `grm learn --exp-selective <DIR>`
across `lineage` and `study-whole` splits (as well as any other splits present),
validates schema, pre-committed constants, and raw count accounting, and computes:

1. Pre-committed contrasts on `vme_called` at target coverage c = 0.85:
   - `score_margin_vs_outcome_blind`: vme_called(outcome_blind) - vme_called(score_margin)
   - `margin_plus_distance_vs_score_margin`: vme_called(score_margin) - vme_called(margin_plus_distance)
   Positive values indicate an incremental reduction in `vme_called` by the arm.
2. Strict sparse-denominator filtering: datasets with called_r < 25 on either side of
   a paired contrast are flagged `excluded_sparse = 1` and excluded from primary
   species medians and sign tests while raw counts stay recorded in `datasets.tsv`.
3. Species-level paired aggregation: each eligible species contributes one paired
   difference (median over its eligible datasets), yielding absolute species
   differences, wins/ties/losses, and the one-sided exact binomial sign test on
   non-tied species (explicitly annotated as testing direction across species, not
   mean magnitude).
4. Frozen pass rule (`ALPHA = 0.05`, `TIE_TOL = 1e-4`, constants with no CLI override):
   a split passes iff non_ties > 0, wins > losses, species median > TIE_TOL, and
   exact binomial sign-test p < ALPHA.
5. Primary vs secondary claim tiers:
   - Primary claim (`claim_tier = "primary"`): calibrated layer
     (`calibrated_operating_point`), `gbt`, `score_margin_vs_outcome_blind` at c = 0.85,
     requiring a pass on BOTH `lineage` and `study-whole` at `ALPHA = 0.05`.
   - Secondary claims (`claim_tier = "secondary"`): all remaining 19 joint claims
     (other learners, `margin_plus_distance_vs_score_margin`, and ALL `matched_coverage`
     claims), evaluated under Holm-Bonferroni step-down correction across all 19
     secondary claims (`holm_alpha`, `holm_p`, `secondary_holm_pass`). The
     `matched_coverage` layer stays out of the primary pass rule.
6. Zero-ID hygiene verification: when `--scan-species-json` is passed, every genome ID
   in the species JSON is scanned as a literal token across inputs and generated
   outputs before any output file is written; any hit exits 1 without writing outputs.
"""

import argparse
import collections
import json
import math
import os
import re
import shutil
import statistics
import sys
import tempfile
from pathlib import Path

FORMAT = "grm-selective-v1"
EVALUATION_REVISION = 14
PRIMARY_COVERAGE = 0.85
COVERAGE_LADDER = (1.0, 0.95, 0.9, 0.85, 0.8, 0.7, 0.6, 0.5)
SPARSE_DENOMINATOR_MIN = 25
ALPHA = 0.05
TIE_TOL = 1e-4
LEARNERS = ("scm", "cart", "rf", "gbt", "lasso")
POLICIES = ("outcome_blind", "score_margin", "mash_distance", "margin_plus_distance")
LAYERS = ("matched_coverage", "calibrated_operating_point")
REQUIRED_SPLITS = ("lineage", "study-whole")
PRIMARY_LAYER = "calibrated_operating_point"
PRIMARY_LEARNER = "gbt"
PRIMARY_CONTRAST = "score_margin_vs_outcome_blind"
PRIMARY_CONTRASTS = (
    ("score_margin_vs_outcome_blind", "score_margin", "outcome_blind"),
    ("margin_plus_distance_vs_score_margin", "margin_plus_distance", "score_margin"),
)
REQUIRED_ABSTAIN_KEYS = (
    "null_fit",
    "ood_mash_distance",
    "uncertain_score",
    "conformal_both",
    "conformal_empty",
)
SIGN_TEST_ANNOTATION = (
    "One-sided exact binomial sign test on non-tied species (H0: P(win) <= 0.5); "
    "tests direction of paired differences across species, not mean magnitude."
)
# General literal identifier token rule plus the numeric dot-token rule from scripts/c7-outside/scan.py.
LITERAL_ID_TOKEN = re.compile(r"[A-Za-z0-9_.-]+")
ID_SEGMENT_RE = re.compile(r"[^_-]+")
GENOME_ID_TOKEN = re.compile(r"(?<![\w.])\d+\.\d+(?![A-Za-z0-9])")
VALID_INNER_GROUPINGS = ("study", "lineage", "duplicate_group", "random")
_UNSET = object()


def r12(value):
    return None if value is None else round(float(value), 12)


def retention_count(coverage, n):
    if coverage >= 1.0:
        return n
    if coverage <= 0.0 or n == 0:
        return 0
    pct = round(coverage * 100.0)
    if abs(coverage * 100.0 - pct) < 1e-12 and 0 <= pct <= 100:
        return (pct * n) // 100
    return int(math.floor(coverage * n))


def exact_one_sided_sign_test(wins, losses):
    """Exact one-sided binomial sign test P(X >= wins | n = wins + losses, p = 0.5)."""
    n = wins + losses
    if n == 0:
        return 1.0
    return sum(math.comb(n, k) for k in range(wins, n + 1)) / (2 ** n)


def _is_nonneg_int(val):
    return isinstance(val, int) and not isinstance(val, bool) and val >= 0


def _is_finite_number(val):
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val)


def validate_accounting(acc, context, require_conformal=False):
    if not isinstance(acc, dict):
        raise ValueError(f"{context}: expected accounting object")
    for key in ("n", "n_r", "n_s", "called", "called_r", "called_s", "abstain_r", "abstain_s", "tp", "fp", "tn", "fn"):
        if not _is_nonneg_int(acc.get(key)):
            raise ValueError(f"{context}: invalid count field {key!r}")
    if acc["n_r"] + acc["n_s"] != acc["n"]:
        raise ValueError(f"{context}: n_r + n_s != n")
    if acc["tp"] + acc["fn"] != acc["called_r"]:
        raise ValueError(f"{context}: tp + fn != called_r")
    if acc["tn"] + acc["fp"] != acc["called_s"]:
        raise ValueError(f"{context}: tn + fp != called_s")
    if acc["called_r"] + acc["called_s"] != acc["called"]:
        raise ValueError(f"{context}: called_r + called_s != called")
    if acc["called_r"] + acc["abstain_r"] != acc["n_r"]:
        raise ValueError(f"{context}: called_r + abstain_r != n_r")
    if acc["called_s"] + acc["abstain_s"] != acc["n_s"]:
        raise ValueError(f"{context}: called_s + abstain_s != n_s")

    reasons = acc.get("abstain_reasons")
    if not isinstance(reasons, dict):
        raise ValueError(f"{context}: missing abstain_reasons object")
    for k in REQUIRED_ABSTAIN_KEYS:
        if not _is_nonneg_int(reasons.get(k)):
            raise ValueError(f"{context}: invalid abstain_reasons.{k}")
    if any(not _is_nonneg_int(v) for v in reasons.values()):
        raise ValueError(f"{context}: non-integer value in abstain_reasons")
    if sum(reasons.values()) != acc["abstain_r"] + acc["abstain_s"]:
        raise ValueError(f"{context}: abstain_reasons sum != abstain_r + abstain_s")

    for cname, num, den in (
        ("coverage", acc["called"], acc["n"]),
        ("coverage_r", acc["called_r"], acc["n_r"]),
        ("coverage_s", acc["called_s"], acc["n_s"]),
    ):
        if cname not in acc:
            raise ValueError(f"{context}: missing {cname}")
        cval = acc[cname]
        if den == 0:
            if cval is not None:
                raise ValueError(f"{context}: {cname} must be null when denominator is 0")
        else:
            if not _is_finite_number(cval):
                raise ValueError(f"{context}: {cname} must be a finite number")
            if not math.isclose(float(cval), num / den, abs_tol=1e-12):
                raise ValueError(f"{context}: {cname} differs from {num} / {den}")

    def check_rate(name, want_x, want_n):
        obj = acc.get(name)
        if not isinstance(obj, dict):
            raise ValueError(f"{context}: missing rate object {name}")
        if not _is_nonneg_int(obj.get("x")) or not _is_nonneg_int(obj.get("n")):
            raise ValueError(f"{context}: {name} has invalid integer counts")
        if obj["x"] != want_x or obj["n"] != want_n:
            raise ValueError(f"{context}: {name} counts ({obj['x']}/{obj['n']}) != ({want_x}/{want_n})")
        want_sparse = want_n < SPARSE_DENOMINATOR_MIN
        if obj.get("sparse_denominator") is not want_sparse:
            raise ValueError(f"{context}: {name}.sparse_denominator mismatch")
        if "rate" not in obj:
            raise ValueError(f"{context}: {name} missing rate")
        rate = obj["rate"]
        if want_n == 0:
            if rate is not None:
                raise ValueError(f"{context}: {name}.rate must be null when n == 0")
        else:
            if not _is_finite_number(rate):
                raise ValueError(f"{context}: {name}.rate must be a finite number")
            if not math.isclose(float(rate), want_x / want_n, abs_tol=1e-12):
                raise ValueError(f"{context}: {name}.rate differs from x / n")

    check_rate("vme_called", acc["fn"], acc["called_r"])
    check_rate("me_called", acc["fp"], acc["called_s"])
    check_rate("npv", acc["tn"], acc["tn"] + acc["fn"])
    check_rate("for_s", acc["fn"], acc["tn"] + acc["fn"])
    check_rate("ppv", acc["tp"], acc["tp"] + acc["fp"])
    check_rate("vme_all", acc["fn"], acc["n_r"])
    check_rate("me_all", acc["fp"], acc["n_s"])

    want_sparse_r = acc["called_r"] < SPARSE_DENOMINATOR_MIN
    want_sparse_s = acc["called_s"] < SPARSE_DENOMINATOR_MIN
    if acc.get("sparse_denominator_r") is not want_sparse_r:
        raise ValueError(f"{context}: sparse_denominator_r mismatch")
    if acc.get("sparse_denominator_s") is not want_sparse_s:
        raise ValueError(f"{context}: sparse_denominator_s mismatch")
    if acc.get("sparse_denominator") is not (want_sparse_r or want_sparse_s):
        raise ValueError(f"{context}: sparse_denominator mismatch")

    if require_conformal and not isinstance(acc.get("set_true_label_coverage"), dict):
        raise ValueError(f"{context}: conformal point missing set_true_label_coverage")


def _check_utf8_strings(obj, source):
    """Iteratively verify every string key and value in a decoded JSON structure encodes to UTF-8."""
    stack = [obj]
    while stack:
        cur = stack.pop()
        if isinstance(cur, str):
            try:
                cur.encode("utf-8")
            except UnicodeEncodeError as exc:
                raise ValueError(f"{source}: invalid UTF-8 string value ({exc})") from exc
        elif isinstance(cur, dict):
            for k, v in cur.items():
                stack.append(v)
                stack.append(k)
        elif isinstance(cur, list):
            stack.extend(cur)


def validate_doc(doc, source="<memory>"):
    _check_utf8_strings(doc, source)
    if not isinstance(doc, dict):
        raise ValueError(f"{source}: top-level JSON must be an object")
    if "seconds" in doc:
        raise ValueError(f"{source}: unexpected wall-clock field 'seconds'")
    if doc.get("format") != FORMAT:
        raise ValueError(f"{source}: format {doc.get('format')!r} != {FORMAT!r}")
    if not _is_nonneg_int(doc.get("evaluation_revision")) or doc["evaluation_revision"] != EVALUATION_REVISION:
        raise ValueError(f"{source}: evaluation_revision {doc.get('evaluation_revision')!r} != {EVALUATION_REVISION}")
    for key in ("dataset", "species_slug", "antibiotic", "scheme"):
        if not isinstance(doc.get(key), str) or not doc[key]:
            raise ValueError(f"{source}: missing string field {key!r}")
    if not _is_nonneg_int(doc.get("samples")):
        raise ValueError(f"{source}: samples must be a non-negative integer count, never a list")
    for key in ("seed", "folds", "inner_folds", "tested", "tested_resistant", "tested_susceptible"):
        if not _is_nonneg_int(doc.get(key)):
            raise ValueError(f"{source}: invalid integer field {key!r}")

    consts = doc.get("constants")
    if not isinstance(consts, dict):
        raise ValueError(f"{source}: missing constants metadata")
    pc = consts.get("primary_coverage")
    if not _is_finite_number(pc) or not math.isclose(float(pc), PRIMARY_COVERAGE, abs_tol=1e-12):
        raise ValueError(f"{source}: primary_coverage != {PRIMARY_COVERAGE}")
    sdm = consts.get("sparse_denominator_min")
    if not _is_nonneg_int(sdm) or sdm != SPARSE_DENOMINATOR_MIN:
        raise ValueError(f"{source}: sparse_denominator_min != {SPARSE_DENOMINATOR_MIN}")
    ladder = consts.get("coverage_ladder")
    if (
        not isinstance(ladder, list)
        or len(ladder) != len(COVERAGE_LADDER)
        or not all(
            _is_finite_number(a) and math.isclose(float(a), b, abs_tol=1e-12)
            for a, b in zip(ladder, COVERAGE_LADDER)
        )
    ):
        raise ValueError(f"{source}: coverage_ladder mismatch")

    if doc.get("unavailable_reason") is not None:
        if not isinstance(doc["unavailable_reason"], str) or not doc["unavailable_reason"]:
            raise ValueError(f"{source}: unavailable_reason must be a non-empty string")
        if doc.get("learners"):
            raise ValueError(f"{source}: unavailable split must have empty learners")
        return

    if doc["tested_resistant"] + doc["tested_susceptible"] != doc["tested"]:
        raise ValueError(f"{source}: tested_resistant + tested_susceptible != tested")

    learners = doc.get("learners")
    if (
        not isinstance(learners, list)
        or not all(isinstance(lr, dict) for lr in learners)
        or [lr.get("learner") for lr in learners] != list(LEARNERS)
    ):
        raise ValueError(f"{source}: learners must match {list(LEARNERS)} in pipeline order")

    for lr in learners:
        lname = lr["learner"]
        cals = lr.get("calibrations")
        if not isinstance(cals, list) or len(cals) != doc["folds"]:
            raise ValueError(f"{source} {lname}: expected {doc['folds']} fold calibration records")
        for fi, cal in enumerate(cals):
            cctx = f"{source} {lname} calibrations[{fi}]"
            if not isinstance(cal, dict):
                raise ValueError(f"{cctx}: calibration record must be an object")
            if not _is_nonneg_int(cal.get("fold")) or cal["fold"] != fi:
                raise ValueError(f"{cctx}: invalid fold index")
            if not _is_nonneg_int(cal.get("inner_folds_run")) or cal["inner_folds_run"] < 1:
                raise ValueError(f"{cctx}: inner_folds_run must be a positive integer")
            if cal.get("inner_grouping") not in VALID_INNER_GROUPINGS:
                raise ValueError(f"{cctx}: invalid inner_grouping {cal.get('inner_grouping')!r}")

        policies = lr.get("policies")
        if (
            not isinstance(policies, list)
            or not all(isinstance(p, dict) for p in policies)
            or [p.get("policy") for p in policies] != list(POLICIES)
        ):
            raise ValueError(f"{source} {lname}: policies must match {list(POLICIES)} in order")
        for pol in policies:
            pname = pol["policy"]
            if not isinstance(pol.get("available"), bool):
                raise ValueError(f"{source} {lname} {pname}: available must be a boolean")
            if not pol["available"]:
                if not isinstance(pol.get("unavailable_reason"), str) or not pol["unavailable_reason"]:
                    raise ValueError(f"{source} {lname} {pname}: unavailable policy must state unavailable_reason")
                continue
            for layer in LAYERS:
                pts = pol.get(layer)
                if not isinstance(pts, list) or len(pts) != len(COVERAGE_LADDER):
                    raise ValueError(f"{source} {lname} {pname} {layer}: expected {len(COVERAGE_LADDER)} rungs")
                for idx, (pt, want_c) in enumerate(zip(pts, COVERAGE_LADDER)):
                    ctx = f"{source} {lname} {pname} {layer}[{idx}]"
                    if not isinstance(pt, dict):
                        raise ValueError(f"{ctx}: operating point must be an object")
                    tc = pt.get("target_coverage")
                    if not _is_finite_number(tc) or not math.isclose(float(tc), want_c, abs_tol=1e-12):
                        raise ValueError(f"{ctx}: target_coverage mismatch")
                    validate_accounting(pt, ctx, require_conformal=False)
                    if pt["n"] != doc["tested"] or pt["n_r"] != doc["tested_resistant"]:
                        raise ValueError(f"{ctx}: accounting totals differ from split tested counts")
                    folds = pt.get("folds")
                    if not isinstance(folds, list) or len(folds) != doc["folds"]:
                        raise ValueError(f"{ctx}: expected {doc['folds']} fold records")
                    for fi, f in enumerate(folds):
                        fctx = f"{ctx} fold[{fi}]"
                        if not isinstance(f, dict):
                            raise ValueError(f"{fctx}: fold record must be an object")
                        for fkey in (
                            "fold", "n", "n_r", "n_s", "called", "called_r", "called_s",
                            "abstain_r", "abstain_s", "tp", "fp", "tn", "fn",
                        ):
                            if not _is_nonneg_int(f.get(fkey)):
                                raise ValueError(f"{fctx}: invalid integer field {fkey!r}")
                        if f["n_r"] + f["n_s"] != f["n"]:
                            raise ValueError(f"{fctx}: n_r + n_s != n")
                        if f["called_r"] + f["called_s"] != f["called"]:
                            raise ValueError(f"{fctx}: called_r + called_s != called")
                        if f["tp"] + f["fn"] != f["called_r"] or f["tn"] + f["fp"] != f["called_s"]:
                            raise ValueError(f"{fctx}: confusion counts mismatch")
                        if f["called_r"] + f["abstain_r"] != f["n_r"] or f["called_s"] + f["abstain_s"] != f["n_s"]:
                            raise ValueError(f"{fctx}: called + abstain != class total")
                    if sum(f["called"] for f in folds) != pt["called"] or sum(f["n"] for f in folds) != pt["n"]:
                        raise ValueError(f"{ctx}: fold counts do not sum to pooled counts")
                    if layer == "matched_coverage":
                        for f in folds:
                            want_keep = retention_count(want_c, f["n"])
                            if f["called"] != want_keep:
                                raise ValueError(
                                    f"{ctx} fold {f['fold']}: matched_coverage called={f['called']} "
                                    f"!= floor({want_c} * {f['n']})={want_keep}"
                                )
        mc_avail = lr.get("mondrian_conformal_available")
        if not isinstance(mc_avail, bool):
            raise ValueError(f"{source} {lname}: mondrian_conformal_available must be a boolean")
        if mc_avail:
            mc_pts = lr.get("mondrian_conformal")
            if not isinstance(mc_pts, list):
                raise ValueError(f"{source} {lname}: mondrian_conformal must be a list")
            for ci, pt in enumerate(mc_pts):
                validate_accounting(pt, f"{source} {lname} mondrian_conformal[{ci}]", require_conformal=True)


def discover_result_files(paths):
    found = []
    for raw in paths:
        p = Path(raw)
        if p.is_file():
            found.append(p)
        elif p.is_dir():
            for child in sorted(p.rglob("*.selective.json")):
                if child.is_file():
                    found.append(child)
        else:
            raise FileNotFoundError(f"input path does not exist: {p}")
    return sorted(set(found), key=lambda x: x.as_posix())


def load_results(paths):
    files = discover_result_files(paths)
    docs = []
    seen = {}
    for path in files:
        try:
            text = path.read_text(encoding="utf-8")
        except OSError as exc:
            raise ValueError(f"{path}: failed to read file ({exc})") from exc
        except UnicodeDecodeError as exc:
            raise ValueError(f"{path}: invalid UTF-8 ({exc})") from exc
        try:
            doc = json.loads(text)
        except (json.JSONDecodeError, RecursionError) as exc:
            raise ValueError(f"{path}: invalid JSON ({exc})") from exc
        validate_doc(doc, source=str(path))
        key = (doc["dataset"], doc["scheme"], doc["seed"])
        if key in seen:
            raise ValueError(
                f"{path}: duplicate result for dataset={key[0]}, scheme={key[1]}, seed={key[2]} "
                f"(already loaded from {seen[key]})"
            )
        seen[key] = path
        docs.append(doc)
    return docs


def _find_coverage_point(points, target_c):
    for pt in points:
        if math.isclose(float(pt["target_coverage"]), target_c, abs_tol=1e-12):
            return pt
    return None


def summarize(docs):
    """Compute dataset paired rows, species differences, exact sign tests, and joint claims.

    Uses the frozen constants ALPHA = 0.05 and TIE_TOL = 1e-4, marks the single
    primary claim `(calibrated_operating_point, gbt, score_margin_vs_outcome_blind)`
    at c = 0.85, and evaluates all 19 remaining claims under Holm-Bonferroni
    step-down correction.
    """
    # Group docs by (dataset, scheme) to handle single-seed and multi-seed cleanly.
    grouped = collections.defaultdict(list)
    for doc in docs:
        grouped[(doc["dataset"], doc["scheme"])].append(doc)
    for k in grouped:
        grouped[k].sort(key=lambda d: d["seed"])

    dataset_rows = []
    schemes_seen = sorted({doc["scheme"] for doc in docs})

    for layer in LAYERS:
        for (dataset, scheme), seed_docs in sorted(grouped.items()):
            species_slug = seed_docs[0]["species_slug"]
            antibiotic = seed_docs[0]["antibiotic"]
            for learner in LEARNERS:
                for contrast_name, arm_policy, base_policy in PRIMARY_CONTRASTS:
                    deltas = []
                    arm_vmes = []
                    base_vmes = []
                    arm_covs = []
                    base_covs = []
                    arm_cov_rs = []
                    base_cov_rs = []
                    min_called_r_arm = None
                    min_called_r_base = None
                    sum_n = sum_n_r = sum_called_r_arm = sum_called_r_base = 0
                    sum_fn_arm = sum_fn_base = 0
                    excluded_reason = ""
                    excluded_sparse = False
                    unavailable = False

                    for doc in seed_docs:
                        if doc.get("unavailable_reason") is not None:
                            unavailable = True
                            excluded_reason = "split_unavailable"
                            break
                        lr = next(x for x in doc["learners"] if x["learner"] == learner)
                        pol_map = {p["policy"]: p for p in lr["policies"]}
                        p_arm = pol_map[arm_policy]
                        p_base = pol_map[base_policy]
                        if not p_arm["available"] or not p_base["available"]:
                            unavailable = True
                            excluded_reason = "policy_unavailable"
                            break
                        pt_arm = _find_coverage_point(p_arm[layer], PRIMARY_COVERAGE)
                        pt_base = _find_coverage_point(p_base[layer], PRIMARY_COVERAGE)
                        if pt_arm is None or pt_base is None:
                            unavailable = True
                            excluded_reason = "missing_primary_coverage"
                            break

                        sum_n += pt_arm["n"]
                        sum_n_r += pt_arm["n_r"]
                        cr_arm = pt_arm["called_r"]
                        cr_base = pt_base["called_r"]
                        sum_called_r_arm += cr_arm
                        sum_called_r_base += cr_base
                        sum_fn_arm += pt_arm["fn"]
                        sum_fn_base += pt_base["fn"]
                        min_called_r_arm = cr_arm if min_called_r_arm is None else min(min_called_r_arm, cr_arm)
                        min_called_r_base = cr_base if min_called_r_base is None else min(min_called_r_base, cr_base)

                        if pt_arm["vme_called"]["sparse_denominator"] or pt_base["vme_called"]["sparse_denominator"]:
                            excluded_sparse = True
                            excluded_reason = "sparse_denominator"

                        r_arm = pt_arm["vme_called"]["rate"]
                        r_base = pt_base["vme_called"]["rate"]
                        if r_arm is not None and r_base is not None:
                            arm_vmes.append(r_arm)
                            base_vmes.append(r_base)
                            deltas.append(r_base - r_arm)
                        if pt_arm["coverage"] is not None and pt_base["coverage"] is not None:
                            arm_covs.append(pt_arm["coverage"])
                            base_covs.append(pt_base["coverage"])
                        if pt_arm["coverage_r"] is not None and pt_base["coverage_r"] is not None:
                            arm_cov_rs.append(pt_arm["coverage_r"])
                            base_cov_rs.append(pt_base["coverage_r"])

                    eligible = (not unavailable) and (not excluded_sparse) and len(deltas) == len(seed_docs)
                    mean_delta = r12(sum(deltas) / len(deltas)) if len(deltas) == len(seed_docs) and deltas else None
                    dataset_rows.append(
                        {
                            "layer": layer,
                            "scheme": scheme,
                            "species_slug": species_slug,
                            "dataset": dataset,
                            "antibiotic": antibiotic,
                            "learner": learner,
                            "contrast": contrast_name,
                            "arm_policy": arm_policy,
                            "base_policy": base_policy,
                            "target_coverage": PRIMARY_COVERAGE,
                            "seeds": len(seed_docs),
                            "n": sum_n,
                            "n_r": sum_n_r,
                            "called_r_arm": sum_called_r_arm,
                            "called_r_base": sum_called_r_base,
                            "min_called_r_arm": min_called_r_arm,
                            "min_called_r_base": min_called_r_base,
                            "fn_arm": sum_fn_arm,
                            "fn_base": sum_fn_base,
                            "arm_vme_called": r12(sum(arm_vmes) / len(arm_vmes)) if arm_vmes else None,
                            "base_vme_called": r12(sum(base_vmes) / len(base_vmes)) if base_vmes else None,
                            "vme_reduction": mean_delta,
                            "arm_minus_base": r12(-mean_delta) if mean_delta is not None else None,
                            "arm_coverage": r12(sum(arm_covs) / len(arm_covs)) if arm_covs else None,
                            "base_coverage": r12(sum(base_covs) / len(base_covs)) if base_covs else None,
                            "arm_coverage_r": r12(sum(arm_cov_rs) / len(arm_cov_rs)) if arm_cov_rs else None,
                            "base_coverage_r": r12(sum(base_cov_rs) / len(base_cov_rs)) if base_cov_rs else None,
                            "excluded_sparse": int(excluded_sparse),
                            "unavailable": int(unavailable),
                            "eligible": int(eligible),
                            "exclusion_reason": excluded_reason,
                        }
                    )

    # Aggregate by species.
    species_rows = []
    by_species_bucket = collections.defaultdict(list)
    for row in dataset_rows:
        by_species_bucket[
            (row["layer"], row["scheme"], row["learner"], row["contrast"], row["species_slug"])
        ].append(row)

    for (layer, scheme, learner, contrast, sp), rows in sorted(by_species_bucket.items()):
        elig = [r for r in rows if r["eligible"]]
        sparse_excl = sum(1 for r in rows if r["excluded_sparse"] and not r["unavailable"])
        unavail = sum(1 for r in rows if r["unavailable"])
        if elig:
            med_red = r12(statistics.median(r["vme_reduction"] for r in elig))
            mean_red = r12(sum(r["vme_reduction"] for r in elig) / len(elig))
            med_arm = r12(statistics.median(r["arm_vme_called"] for r in elig))
            med_base = r12(statistics.median(r["base_vme_called"] for r in elig))
            med_cov_arm = r12(statistics.median(r["arm_coverage"] for r in elig))
            med_cov_base = r12(statistics.median(r["base_coverage"] for r in elig))
            med_cov_r_arm = r12(statistics.median(r["arm_coverage_r"] for r in elig))
            med_cov_r_base = r12(statistics.median(r["base_coverage_r"] for r in elig))
            if med_red > TIE_TOL:
                direction = "win"
            elif med_red < -TIE_TOL:
                direction = "loss"
            else:
                direction = "tie"
        else:
            med_red = mean_red = med_arm = med_base = None
            med_cov_arm = med_cov_base = med_cov_r_arm = med_cov_r_base = None
            direction = "ineligible"

        species_rows.append(
            {
                "layer": layer,
                "scheme": scheme,
                "learner": learner,
                "contrast": contrast,
                "species_slug": sp,
                "datasets_total": len(rows),
                "datasets_eligible": len(elig),
                "datasets_sparse_excluded": sparse_excl,
                "datasets_unavailable": unavail,
                "median_vme_reduction": med_red,
                "mean_vme_reduction": mean_red,
                "median_arm_vme_called": med_arm,
                "median_base_vme_called": med_base,
                "median_arm_coverage": med_cov_arm,
                "median_base_coverage": med_cov_base,
                "median_arm_coverage_r": med_cov_r_arm,
                "median_base_coverage_r": med_cov_r_base,
                "direction": direction,
            }
        )

    # Exact one-sided binomial sign test across species per (layer, scheme, learner, contrast).
    sign_test_rows = []
    sign_index = {}
    sign_raw_p = {}
    for layer in LAYERS:
        for scheme in schemes_seen:
            for learner in LEARNERS:
                for contrast_name, arm_policy, base_policy in PRIMARY_CONTRASTS:
                    sp_rows = [
                        r
                        for r in species_rows
                        if (r["layer"], r["scheme"], r["learner"], r["contrast"])
                        == (layer, scheme, learner, contrast_name)
                    ]
                    elig_sp = [r for r in sp_rows if r["datasets_eligible"] > 0]
                    wins = sum(1 for r in elig_sp if r["direction"] == "win")
                    losses = sum(1 for r in elig_sp if r["direction"] == "loss")
                    ties = sum(1 for r in elig_sp if r["direction"] == "tie")
                    non_ties = wins + losses
                    med_species = (
                        r12(statistics.median(r["median_vme_reduction"] for r in elig_sp)) if elig_sp else None
                    )
                    raw_p = exact_one_sided_sign_test(wins, losses)
                    p_val = r12(raw_p)
                    ds_total = sum(r["datasets_total"] for r in sp_rows)
                    ds_elig = sum(r["datasets_eligible"] for r in sp_rows)
                    ds_sparse = sum(r["datasets_sparse_excluded"] for r in sp_rows)
                    ds_unavail = sum(r["datasets_unavailable"] for r in sp_rows)
                    split_pass = (
                        non_ties > 0
                        and wins > losses
                        and med_species is not None
                        and med_species > TIE_TOL
                        and raw_p < ALPHA
                    )
                    row = {
                        "layer": layer,
                        "scheme": scheme,
                        "learner": learner,
                        "contrast": contrast_name,
                        "arm_policy": arm_policy,
                        "base_policy": base_policy,
                        "target_coverage": PRIMARY_COVERAGE,
                        "datasets_total": ds_total,
                        "datasets_eligible": ds_elig,
                        "datasets_sparse_excluded": ds_sparse,
                        "datasets_unavailable": ds_unavail,
                        "species_total": len(sp_rows),
                        "species_eligible": len(elig_sp),
                        "wins": wins,
                        "ties": ties,
                        "losses": losses,
                        "non_ties": non_ties,
                        "median_species_vme_reduction": med_species,
                        "sign_test_p": p_val,
                        "alpha": ALPHA,
                        "split_pass": int(split_pass),
                        "sign_test_note": SIGN_TEST_ANNOTATION,
                    }
                    sign_test_rows.append(row)
                    sign_index[(layer, scheme, learner, contrast_name)] = row
                    sign_raw_p[(layer, scheme, learner, contrast_name)] = raw_p

    # Joint cross-split verdict requiring BOTH lineage AND study-whole to pass.
    # Primary claim: calibrated_operating_point / gbt / score_margin_vs_outcome_blind at ALPHA.
    # Secondary claims: all remaining 19 claims under Holm-Bonferroni step-down correction.
    joint_rows = []
    joint_dir_ok = []
    joint_rank_p = []
    for layer in LAYERS:
        for learner in LEARNERS:
            for contrast_name, arm_policy, base_policy in PRIMARY_CONTRASTS:
                lin = sign_index.get((layer, "lineage", learner, contrast_name))
                stu = sign_index.get((layer, "study-whole", learner, contrast_name))
                lin_raw_p = sign_raw_p.get((layer, "lineage", learner, contrast_name))
                stu_raw_p = sign_raw_p.get((layer, "study-whole", learner, contrast_name))
                lin_dir_ok = bool(
                    lin
                    and lin["non_ties"] > 0
                    and lin["wins"] > lin["losses"]
                    and lin["median_species_vme_reduction"] is not None
                    and lin["median_species_vme_reduction"] > TIE_TOL
                )
                stu_dir_ok = bool(
                    stu
                    and stu["non_ties"] > 0
                    and stu["wins"] > stu["losses"]
                    and stu["median_species_vme_reduction"] is not None
                    and stu["median_species_vme_reduction"] > TIE_TOL
                )
                both_dir_ok = lin_dir_ok and stu_dir_ok
                lin_pass = bool(lin and lin["split_pass"])
                stu_pass = bool(stu and stu["split_pass"])
                joint_p_raw = (
                    max(lin_raw_p, stu_raw_p)
                    if (lin_raw_p is not None and stu_raw_p is not None)
                    else None
                )
                rank_p = joint_p_raw if (both_dir_ok and joint_p_raw is not None) else 1.0

                is_primary = (
                    layer == PRIMARY_LAYER
                    and learner == PRIMARY_LEARNER
                    and contrast_name == PRIMARY_CONTRAST
                )
                claim_tier = "primary" if is_primary else "secondary"

                reasons = []
                if lin is None:
                    reasons.append("lineage split missing")
                elif not lin_pass:
                    reasons.append("lineage did not pass")
                if stu is None:
                    reasons.append("study-whole split missing")
                elif not stu_pass:
                    reasons.append("study-whole did not pass")
                unadj_ok = lin_pass and stu_pass
                reason = "both lineage and study-whole passed" if unadj_ok else "; ".join(reasons)

                joint_rows.append(
                    {
                        "claim_tier": claim_tier,
                        "layer": layer,
                        "learner": learner,
                        "contrast": contrast_name,
                        "arm_policy": arm_policy,
                        "base_policy": base_policy,
                        "target_coverage": PRIMARY_COVERAGE,
                        "alpha": ALPHA,
                        "lineage_present": int(lin is not None),
                        "lineage_species_eligible": lin["species_eligible"] if lin else 0,
                        "lineage_wins": lin["wins"] if lin else 0,
                        "lineage_ties": lin["ties"] if lin else 0,
                        "lineage_losses": lin["losses"] if lin else 0,
                        "lineage_median_vme_reduction": lin["median_species_vme_reduction"] if lin else None,
                        "lineage_sign_test_p": lin["sign_test_p"] if lin else None,
                        "lineage_pass": int(lin_pass),
                        "study_whole_present": int(stu is not None),
                        "study_whole_species_eligible": stu["species_eligible"] if stu else 0,
                        "study_whole_wins": stu["wins"] if stu else 0,
                        "study_whole_ties": stu["ties"] if stu else 0,
                        "study_whole_losses": stu["losses"] if stu else 0,
                        "study_whole_median_vme_reduction": stu["median_species_vme_reduction"] if stu else None,
                        "study_whole_sign_test_p": stu["sign_test_p"] if stu else None,
                        "study_whole_pass": int(stu_pass),
                        "joint_p": r12(joint_p_raw),
                        "holm_alpha": None,
                        "holm_p": None,
                        "secondary_holm_pass": None,
                        "joint_claim_supported": int(unadj_ok),
                        "reason": reason,
                        "sign_test_note": SIGN_TEST_ANNOTATION,
                    }
                )
                joint_dir_ok.append(both_dir_ok)
                joint_rank_p.append(rank_p)

    # Holm-Bonferroni step-down across all secondary claims (intersection-union joint p-values).
    sec_indices = [idx for idx, r in enumerate(joint_rows) if r["claim_tier"] == "secondary"]
    m_sec = len(sec_indices)
    ranked_sec = sorted(
        sec_indices,
        key=lambda idx: (
            joint_rank_p[idx],
            joint_rows[idx]["layer"],
            joint_rows[idx]["learner"],
            joint_rows[idx]["contrast"],
        ),
    )
    prev_holm_p = 0.0
    step_open = True
    for rank, idx in enumerate(ranked_sec):
        denom = m_sec - rank
        h_alpha = ALPHA / denom
        p_raw = joint_rank_p[idx]
        h_p = min(1.0, max(prev_holm_p, denom * p_raw))
        prev_holm_p = h_p
        passed = step_open and joint_dir_ok[idx] and (p_raw < h_alpha)
        if not passed:
            step_open = False
        row = joint_rows[idx]
        row["holm_alpha"] = r12(h_alpha)
        row["holm_p"] = r12(h_p)
        row["secondary_holm_pass"] = int(passed)
        row["joint_claim_supported"] = int(passed)
        if passed:
            row["reason"] = "both lineage and study-whole passed under secondary Holm-Bonferroni correction"
        elif row["lineage_pass"] and row["study_whole_pass"]:
            row["reason"] = (
                f"both splits passed unadjusted alpha={ALPHA}, "
                f"but secondary claim failed Holm-Bonferroni correction"
            )

    return {
        "format": "grm-selective-summary-v1",
        "source_format": FORMAT,
        "evaluation_revision": EVALUATION_REVISION,
        "primary_coverage": PRIMARY_COVERAGE,
        "sparse_denominator_min": SPARSE_DENOMINATOR_MIN,
        "alpha": ALPHA,
        "tie_tol": TIE_TOL,
        "primary_claim": {
            "layer": PRIMARY_LAYER,
            "learner": PRIMARY_LEARNER,
            "contrast": PRIMARY_CONTRAST,
            "target_coverage": PRIMARY_COVERAGE,
        },
        "secondary_claim_count": m_sec,
        "secondary_correction": "holm-bonferroni",
        "required_joint_splits": list(REQUIRED_SPLITS),
        "sign_test_note": SIGN_TEST_ANNOTATION,
        "datasets": dataset_rows,
        "species_differences": species_rows,
        "sign_tests": sign_test_rows,
        "joint_claims": joint_rows,
    }


def _fmt(value):
    if value is None:
        return ""
    if isinstance(value, bool):
        return str(int(value))
    if isinstance(value, float):
        return "" if math.isnan(value) else repr(round(value, 12))
    return str(value)


def format_tsv(rows, columns):
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(_fmt(row.get(c)) for c in columns))
    return "\n".join(lines) + "\n"


def write_tsv(path, rows, columns):
    Path(path).write_text(format_tsv(rows, columns), encoding="utf-8")


DATASET_COLUMNS = [
    "layer", "scheme", "species_slug", "dataset", "antibiotic", "learner", "contrast",
    "arm_policy", "base_policy", "target_coverage", "seeds", "n", "n_r",
    "called_r_arm", "called_r_base", "min_called_r_arm", "min_called_r_base",
    "fn_arm", "fn_base", "arm_vme_called", "base_vme_called", "vme_reduction",
    "arm_minus_base", "arm_coverage", "base_coverage", "arm_coverage_r",
    "base_coverage_r", "excluded_sparse", "unavailable", "eligible", "exclusion_reason",
]
SPECIES_COLUMNS = [
    "layer", "scheme", "learner", "contrast", "species_slug", "datasets_total",
    "datasets_eligible", "datasets_sparse_excluded", "datasets_unavailable",
    "median_vme_reduction", "mean_vme_reduction", "median_arm_vme_called",
    "median_base_vme_called", "median_arm_coverage", "median_base_coverage",
    "median_arm_coverage_r", "median_base_coverage_r", "direction",
]
SIGN_TEST_COLUMNS = [
    "layer", "scheme", "learner", "contrast", "arm_policy", "base_policy",
    "target_coverage", "datasets_total", "datasets_eligible",
    "datasets_sparse_excluded", "datasets_unavailable", "species_total",
    "species_eligible", "wins", "ties", "losses", "non_ties",
    "median_species_vme_reduction", "sign_test_p", "alpha", "split_pass",
    "sign_test_note",
]
JOINT_COLUMNS = [
    "claim_tier", "layer", "learner", "contrast", "arm_policy", "base_policy",
    "target_coverage", "alpha", "lineage_present", "lineage_species_eligible",
    "lineage_wins", "lineage_ties", "lineage_losses", "lineage_median_vme_reduction",
    "lineage_sign_test_p", "lineage_pass", "study_whole_present",
    "study_whole_species_eligible", "study_whole_wins", "study_whole_ties",
    "study_whole_losses", "study_whole_median_vme_reduction",
    "study_whole_sign_test_p", "study_whole_pass", "joint_p", "holm_alpha",
    "holm_p", "secondary_holm_pass", "joint_claim_supported", "reason",
    "sign_test_note",
]


def render_summary_files(summary):
    return {
        "datasets.tsv": format_tsv(summary["datasets"], DATASET_COLUMNS),
        "species_differences.tsv": format_tsv(summary["species_differences"], SPECIES_COLUMNS),
        "sign_tests.tsv": format_tsv(summary["sign_tests"], SIGN_TEST_COLUMNS),
        "joint_claims.tsv": format_tsv(summary["joint_claims"], JOINT_COLUMNS),
        "summary.json": json.dumps(summary, indent=2, sort_keys=True) + "\n",
    }


def write_summary(out_dir, summary):
    write_rendered_summary(out_dir, render_summary_files(summary))


def write_rendered_summary(out_dir, rendered):
    out = Path(out_dir)
    encoded = {}
    for name, text in rendered.items():
        try:
            encoded[name] = text.encode("utf-8")
        except UnicodeEncodeError as exc:
            raise ValueError(f"{name}: cannot encode output as UTF-8 ({exc})") from exc

    out_existed = out.exists()
    out.mkdir(parents=True, exist_ok=True)
    stage_dir = Path(tempfile.mkdtemp(prefix=".selective-summary-tmp-", dir=str(out)))
    try:
        staged = []
        for name, raw in encoded.items():
            dst = stage_dir / name
            dst.write_bytes(raw)
            staged.append((dst, out / name))
        for src, dst in staged:
            os.replace(src, dst)
    except Exception:
        shutil.rmtree(stage_dir, ignore_errors=True)
        if not out_existed:
            try:
                out.rmdir()
            except OSError:
                pass
        raise
    else:
        shutil.rmtree(stage_dir, ignore_errors=True)


def load_species_ids(species_json_paths):
    ids = set()
    for sp in species_json_paths:
        p = Path(sp)
        try:
            raw = p.read_text(encoding="utf-8")
        except OSError as exc:
            raise ValueError(f"{p}: failed to read species JSON ({exc})") from exc
        except UnicodeDecodeError as exc:
            raise ValueError(f"{p}: invalid UTF-8 in species JSON ({exc})") from exc
        try:
            data = json.loads(raw)
        except (json.JSONDecodeError, RecursionError) as exc:
            raise ValueError(f"{p}: invalid JSON in species JSON ({exc})") from exc
        _check_utf8_strings(data, str(p))
        genomes = data.get("genomes") if isinstance(data, dict) else None
        if not isinstance(genomes, list):
            raise ValueError(f"{p}: species JSON missing 'genomes' list")
        for g in genomes:
            if not isinstance(g, dict) or not isinstance(g.get("id"), str) or not g["id"]:
                raise ValueError(f"{p}: invalid genome entry in species JSON")
            ids.add(g["id"])
    if not ids:
        raise ValueError("species json files list no genome ids")
    return ids


def _compile_extra_id_pattern(ids):
    extra = [gid for gid in ids if not LITERAL_ID_TOKEN.fullmatch(gid)]
    if not extra:
        return None
    return re.compile(
        r"(?<![A-Za-z0-9.])(?:"
        + "|".join(re.escape(gid) for gid in sorted(extra, key=len, reverse=True))
        + r")(?![A-Za-z0-9])"
    )


def _strip_file_endings(token):
    """Yield token, trailing-dot-stripped token, and stems with letter file endings removed."""
    yield token
    cur = token.rstrip(".")
    if cur and cur != token:
        yield cur
    while "." in cur:
        stem, ext = cur.rsplit(".", 1)
        if not stem or not ext or not any(ch.isalpha() for ch in ext):
            break
        cur = stem
        yield cur


def _max_id_parts(ids):
    return max((len(ID_SEGMENT_RE.findall(gid)) or 1 for gid in ids), default=1)


def count_id_hits_in_text(text, ids, extra_pattern=_UNSET, max_parts=None):
    """Count occurrences of any genome ID in `ids` as a literal token or `_`/`-` segment in `text`."""
    if extra_pattern is _UNSET:
        extra_pattern = _compile_extra_id_pattern(ids)
    if max_parts is None:
        max_parts = _max_id_parts(ids)
    hits = 0
    matched_spans = set()
    for m in LITERAL_ID_TOKEN.finditer(text):
        tok = m.group(0)
        matched_whole = False
        for cand in _strip_file_endings(tok):
            if cand in ids:
                hits += 1
                matched_spans.add((m.start(), m.start() + len(cand)))
                matched_whole = True
                break
        if matched_whole:
            continue
        if "_" in tok or "-" in tok:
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
                            hits += 1
                            matched_spans.add(
                                (m.start() + seg_start, m.start() + seg_start + len(cand))
                            )
                            i = j
                            found = True
                            break
                    if found:
                        break
                if not found:
                    i += 1
    for m in GENOME_ID_TOKEN.finditer(text):
        if m.group(0) in ids and (m.start(), m.end()) not in matched_spans:
            hits += 1
    if extra_pattern is not None:
        hits += sum(1 for _ in extra_pattern.finditer(text))
    return hits


def scan_ids_against_species_json(species_json_paths, target_paths, extra_texts=None):
    """Verify zero-ID hygiene by scanning every genome ID in the species JSON as a literal token."""
    ids = load_species_ids(species_json_paths)
    extra_pattern = _compile_extra_id_pattern(ids)
    max_parts = _max_id_parts(ids)

    files_to_scan = []
    for raw in target_paths:
        p = Path(raw)
        if p.is_file():
            files_to_scan.append(p)
        elif p.is_dir():
            for root, _, names in os.walk(p):
                for name in sorted(names):
                    files_to_scan.append(Path(root) / name)
        else:
            raise FileNotFoundError(f"scan path does not exist: {p}")

    hits = 0
    for fp in sorted(files_to_scan, key=lambda x: x.as_posix()):
        try:
            text = fp.read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            raise ValueError(f"{fp}: failed to read file during ID scan ({exc})") from exc
        hits += count_id_hits_in_text(text, ids, extra_pattern=extra_pattern, max_parts=max_parts)

    n_scanned = len(files_to_scan)
    if extra_texts:
        for text in extra_texts:
            hits += count_id_hits_in_text(text, ids, extra_pattern=extra_pattern, max_parts=max_parts)
            n_scanned += 1
    return hits, n_scanned


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Species-level cross-split summary and exact sign test for grm-selective-v1 results."
    )
    parser.add_argument("inputs", nargs="+", help="Input .selective.json files or directories.")
    parser.add_argument("--out", required=True, type=Path, help="Output directory for TSV and JSON summaries.")
    parser.add_argument(
        "--scan-species-json",
        action="append",
        default=[],
        help="Optional species JSON file(s) to scan inputs and outputs for every listed genome ID as a literal token.",
    )
    args = parser.parse_args(argv)

    try:
        docs = load_results(args.inputs)
        if not docs:
            print("no grm-selective-v1 files found", file=sys.stderr)
            return 1

        summary = summarize(docs)
        rendered = render_summary_files(summary)

        if args.scan_species_json:
            hits, n_files = scan_ids_against_species_json(
                args.scan_species_json,
                args.inputs,
                extra_texts=[rendered[k] for k in sorted(rendered)],
            )
            print(f"genome ids: {hits} in {n_files} files")
            if hits != 0:
                return 1

        write_rendered_summary(args.out, rendered)
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    supported = sum(r["joint_claim_supported"] for r in summary["joint_claims"])
    print(
        f"selective summary: {len(docs)} input files, {len(summary['datasets'])} dataset rows, "
        f"{len(summary['species_differences'])} species rows, {supported} of {len(summary['joint_claims'])} "
        f"joint claims supported"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
