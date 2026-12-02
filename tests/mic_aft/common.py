"""Shared loaders and SYNTHETIC fixtures for scripts/mic-aft (docs/mic-aft-protocol.md).

Every cohort, result, and release report here is synthetic and built in-memory
during tests. No real genome, MIC, call, or gene name is used.
"""

import importlib.util
import json
import math
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
KIT = ROOT / "scripts" / "mic-aft"

ALL_FITTABLE_ARMS = (
    "released",
    "ordered",
    "grouped-holdout",
    "censored-screen",
    "aft",
    "aft-amr",
    "linear-aft-amr",
    "amr-plus-k31-resid",
)
VALID_SHA = "a" * 64
VALID_VERSION_SHA = "b" * 64
DEFAULT_FP = "f00d00000000002a"


def load(name):
    spec = importlib.util.spec_from_file_location(f"mic_aft_{name}", KIT / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


SCORE = load("score")


def b2(values):
    """Lower median (micbase B2), independent helper for synthetic fixtures."""
    if not values:
        return None
    s = sorted(values)
    return s[math.ceil(len(s) / 2) - 1]


def row(
    fold,
    log2,
    censor="Exact",
    resistant=False,
    *,
    released=None,
    ordered=None,
    grouped_holdout=None,
    censored_screen=None,
    aft=None,
    aft_amr=None,
    linear_aft_amr=None,
    amr_plus_k31_resid=None,
):
    """One SYNTHETIC tested genome with an MIC."""
    return {
        "fold": fold,
        "log2": log2,
        "censor": censor,
        "resistant": resistant,
        "released": released,
        "ordered": ordered,
        "median": None,
        "grouped_holdout": grouped_holdout,
        "censored_screen": censored_screen,
        "aft": aft,
        "aft_amr": aft_amr,
        "linear_aft_amr": linear_aft_amr,
        "amr_plus_k31_resid": amr_plus_k31_resid,
    }


def settings(seed=42):
    return {"folds": 5, "forest": {"n_trees": 200, "subsample": 0.632}, "seed": seed}


def full_eval_config(seed=42, *, learner_seed=None, tie_rule=None):
    """Full serialized EvalConfig matching src/learn/eval.rs, tree.rs, gbt.rs, and tie.rs."""
    cfg = {
        "folds": 5,
        "inner_folds": 3,
        "scm_max_rules": 6,
        "cart_max_depth": 8,
        "forest": {
            "n_trees": 200,
            "subsample": 0.632,
            "max_depth": 30,
            "min_leaf": 1,
        },
        "gbt": {
            "rounds": 400,
            "learning_rate": 0.1,
            "max_depth": 4,
            "lambda": 1.0,
            "min_child_weight": 1.0,
            "colsample": 0.5,
            "patience": 25,
        },
        "screened_features": 4000,
        "lasso_lambdas": 30,
        "seed": seed,
    }
    if learner_seed is not None:
        cfg["learner_seed"] = learner_seed
    if tie_rule is not None:
        cfg["tie_rule"] = tie_rule
    return cfg


def program_inputs(samples, *, column="symbol", rows="amr", sha=VALID_SHA, version_sha=VALID_VERSION_SHA):
    doc = {
        "column": column,
        "rows": rows,
        "tables_read": samples,
        "tables_sha256": sha,
        "program_names_seen": 12,
        "program_names_out_of_range": 2,
        "program_names_collapsed": 1,
        "program_rows": 9,
    }
    if version_sha is not None:
        doc["catalog_version_sha256"] = version_sha
    return doc


def _holdout(unit, groups, fit_mic, val_mic, fallback=None):
    out = {"unit": unit, "groups": groups, "fit_mic": fit_mic, "val_mic": val_mic}
    if fallback is not None:
        out["fallback"] = fallback
    return out


def _screen(fit_samples=6):
    return {
        "fit_samples": fit_samples,
        "comparable_samples": fit_samples,
        "comparable_pairs": max(0, fit_samples * (fit_samples - 1) // 2),
        "fallback": None,
    }


def result(
    rows,
    *,
    dataset="synthia_coli__drug_a",
    antibiotic=None,
    seed=42,
    arms=ALL_FITTABLE_ARMS,
    r_above=(2, 2, 2, 2, 2),
    folds=5,
    unavailable=None,
    arm_unavailable=None,
    fingerprint=None,
    plan=None,
    sigmas=None,
    lambdas=(0.1, 0.1, 1.0, 1.0, 0.01),
    residual_trees=(0, 2, 0, 3, 0),
    holdout_unit=None,
    holdout_fallbacks=None,
    extra_samples=10,
    prog_inputs="auto",
):
    """Build a valid SYNTHETIC grm-mic-plan-result-v1 document covering any subset of all 9 arms."""
    arms = tuple(arms)
    arm_unavailable = dict(arm_unavailable or {})
    cfg_seed = seed if plan is None else 42
    if fingerprint is None:
        fingerprint = DEFAULT_FP if cfg_seed == 42 else f"f00d{cfg_seed & 0xffffffffffff:012x}"
    unit = holdout_unit or ("lineage" if plan is None else "study")
    fallbacks = holdout_fallbacks or (None,) * folds
    default_sigmas = {
        "aft": (0.5, 1.0, 1.5, 1.0, 0.5),
        "aft-amr": (1.0, 0.5, 1.5, 1.0, 0.5),
        "linear-aft-amr": (1.0, 1.0, 1.5, 0.5, 1.0),
        "amr-plus-k31-resid": (1.0, 0.5, 1.5, 1.0, 0.5),
    }
    if sigmas:
        default_sigmas.update(sigmas)

    rows = [dict(r) for r in rows]
    fold_docs = []
    median_missing = False

    def mean_nll(mine, json_key, sigma):
        vals = [SCORE.aft_interval_nll(r[json_key], r["log2"], r["censor"], sigma) for r in mine]
        return sum(vals) / len(vals)

    for f in range(folds):
        mine = [r for r in rows if r["fold"] == f]
        train = [r for r in rows if r["fold"] != f]
        doc = {
            "train_mic": len(train),
            "train_exact": sum(1 for r in train if r["censor"] == "Exact"),
            "test_mic": len(mine),
            "test_exact": sum(1 for r in mine if r["censor"] == "Exact"),
            "test_resistant": sum(1 for r in mine if r["resistant"]),
            "breakpoint": None,
            "median": None,
            "released_trees": None,
            "ordered": None,
        }
        if mine:
            doc["median"] = b2([r["log2"] for r in train if r["censor"] == "Exact"])
            median_missing |= doc["median"] is None
            if r_above[f] is not None:
                doc["breakpoint"] = {"r_above": r_above[f], "agreement": 1.0, "n": len(train)}
            hinfo = _holdout(unit, max(2, len(train) // 2), max(1, len(train) - 2), min(2, len(train)), fallbacks[f])
            if "released" in arms and not arm_unavailable.get("released"):
                doc["released_trees"] = 7 + f
            if "ordered" in arms and not arm_unavailable.get("ordered"):
                doc["ordered"] = {
                    "lo": -3, "hi": 6, "thresholds": 9, "fitted": 7,
                    "constant": 1, "undecided": 1, "null_fits": 0, "pav_changed": 0,
                }
            if "grouped-holdout" in arms and not arm_unavailable.get("grouped-holdout"):
                doc["grouped_holdout"] = {"trees": 6 + f, "candidates": 20, "holdout": hinfo}
            if "censored-screen" in arms and not arm_unavailable.get("censored-screen"):
                doc["censored_screen"] = {
                    "trees": 5 + f, "candidates": 20, "holdout": hinfo, "screen": _screen(hinfo["fit_mic"]),
                }
            if "aft" in arms and not arm_unavailable.get("aft"):
                s = default_sigmas["aft"][f]
                doc["aft"] = {
                    "trees": 8 + f, "candidates": 20, "sigma": s,
                    "val_nll": 0.9, "test_nll": mean_nll(mine, "aft", s),
                    "holdout": hinfo, "screen": _screen(hinfo["fit_mic"]),
                }
            if "aft-amr" in arms and not arm_unavailable.get("aft-amr"):
                s = default_sigmas["aft-amr"][f]
                doc["aft_amr"] = {
                    "trees": 4 + f, "candidates": 9, "sigma": s,
                    "val_nll": 0.85, "test_nll": mean_nll(mine, "aft_amr", s),
                    "holdout": hinfo, "screen": _screen(hinfo["fit_mic"]),
                }
            if "linear-aft-amr" in arms and not arm_unavailable.get("linear-aft-amr"):
                s = default_sigmas["linear-aft-amr"][f]
                doc["linear_aft_amr"] = {
                    "candidates": 9, "features_used": 6, "sigma": s, "lambda": lambdas[f],
                    "iterations": 14, "val_nll": 0.88,
                    "test_nll": mean_nll(mine, "linear_aft_amr", s),
                    "holdout": hinfo,
                }
            if "amr-plus-k31-resid" in arms and not arm_unavailable.get("amr-plus-k31-resid"):
                s = default_sigmas["amr-plus-k31-resid"][f]
                rt = residual_trees[f]
                if rt == 0 and "aft-amr" in arms and not arm_unavailable.get("aft-amr"):
                    for r in mine:
                        r["amr_plus_k31_resid"] = r["aft_amr"]
                doc["amr_plus_k31_resid"] = {
                    "base_arm": "aft-amr",
                    "base_trees": 4 + f,
                    "residual_trees": rt,
                    "base_candidates": 9,
                    "k31_candidates": 20,
                    "sigma": s,
                    "base_val_nll": 0.85,
                    "val_nll": 0.85 if rt == 0 else 0.80,
                    "test_nll": mean_nll(mine, "amr_plus_k31_resid", s),
                    "holdout": hinfo,
                    "base_screen": _screen(hinfo["fit_mic"]),
                }
        fold_docs.append(doc)

    clean_rows = []
    for r in rows:
        out_r = {
            "fold": r["fold"],
            "log2": r["log2"],
            "censor": r["censor"],
            "resistant": r["resistant"],
            "released": r["released"] if ("released" in arms and not arm_unavailable.get("released")) else None,
            "ordered": r["ordered"] if ("ordered" in arms and not arm_unavailable.get("ordered")) else None,
            "median": None if median_missing else fold_docs[r["fold"]]["median"],
        }
        for cli, key in (
            ("grouped-holdout", "grouped_holdout"),
            ("censored-screen", "censored_screen"),
            ("aft", "aft"),
            ("aft-amr", "aft_amr"),
            ("linear-aft-amr", "linear_aft_amr"),
            ("amr-plus-k31-resid", "amr_plus_k31_resid"),
        ):
            if cli in arms and not arm_unavailable.get(cli):
                out_r[key] = r[key]
        clean_rows.append(out_r)

    samples = len(clean_rows) + extra_samples
    if unavailable:
        clean_rows, fold_docs = [], []

    doc = {
        "format": "grm-mic-plan-result-v1",
        "evaluation_revision": 14,
        "input_fingerprint": fingerprint,
        "eval_config": settings(cfg_seed),
        "id": dataset,
        "species_slug": dataset.split("__")[0],
        "antibiotic": dataset.split("__")[1].replace("_", " ") if antibiotic is None else antibiotic,
        "plan": plan or {"kind": "lineage", "seed": seed},
        "arms": sorted(arms),
        "min_support": 3,
        "samples": samples,
        "resistant": sum(1 for r in clean_rows if r["resistant"]),
        "n_groups": 12,
        "class_check": None,
        "n_mic": len(clean_rows),
        "n_exact": sum(1 for r in clean_rows if r["censor"] == "Exact"),
        "unavailable": unavailable,
        "released_unavailable": arm_unavailable.get("released") if "released" in arms else None,
        "ordered_unavailable": arm_unavailable.get("ordered") if "ordered" in arms else None,
        "median_unavailable": (
            arm_unavailable.get("median", "fold 0's training genomes hold no exact MIC")
            if median_missing
            else arm_unavailable.get("median")
        ),
        "folds": fold_docs,
        "tested": clean_rows,
        "seconds": 0.5,
    }
    for cli, key in (
        ("grouped-holdout", "grouped_holdout"),
        ("censored-screen", "censored_screen"),
        ("aft", "aft"),
        ("aft-amr", "aft_amr"),
        ("linear-aft-amr", "linear_aft_amr"),
        ("amr-plus-k31-resid", "amr_plus_k31_resid"),
    ):
        if cli in arms and arm_unavailable.get(cli):
            doc[f"{key}_unavailable"] = arm_unavailable[cli]

    has_amr = any(a in SCORE.AMR_ARMS for a in arms)
    if prog_inputs == "auto":
        if has_amr:
            doc["program_inputs"] = program_inputs(samples)
    elif prog_inputs is not None:
        doc["program_inputs"] = prog_inputs
    return doc


def expect_row(
    dataset="synthia_coli__drug_a",
    split="lineage",
    plan="lineage-s42",
    seed=42,
    arms=",".join(ALL_FITTABLE_ARMS),
    antibiotic=None,
):
    sub = "lineage" if split == "lineage" else "study"
    return {
        "dataset": dataset,
        "species_slug": dataset.split("__")[0],
        "antibiotic": dataset.split("__")[1].replace("_", " ") if antibiotic is None else antibiotic,
        "split": split,
        "plan": plan,
        "seed": str(seed),
        "arms": arms,
        "file": f"{sub}/{dataset}.{plan}.mic.json",
    }


def write_run(tmp, entries, fingerprint=DEFAULT_FP, report_n_mic=None, report_eval_config=None):
    tmp = pathlib.Path(tmp)
    results, release = tmp / "results", tmp / "release"
    (release / "datasets").mkdir(parents=True, exist_ok=True)
    cols = SCORE.EXPECT_COLUMNS
    lines = ["\t".join(cols)]
    inferred_n_mic = {}
    for exp, doc in entries:
        ds = exp["dataset"]
        if isinstance(doc, dict) and isinstance(doc.get("tested"), list):
            inferred_n_mic[ds] = max(inferred_n_mic.get(ds, 0), len(doc["tested"]))
    for exp, doc in entries:
        lines.append("\t".join(exp[c] for c in cols))
        ds = exp["dataset"]
        if isinstance(report_n_mic, dict) and ds in report_n_mic:
            rep_n = report_n_mic[ds]
        elif isinstance(report_n_mic, int):
            rep_n = report_n_mic
        else:
            rep_n = inferred_n_mic.get(ds, 0)
        rep_cfg = settings(42) if report_eval_config is None else report_eval_config
        report_doc = {
            "id": ds,
            "input_fingerprint": fingerprint,
            "eval_config": rep_cfg,
            "samples": [{"id": "SYNTHETIC"}],
        }
        if rep_n is not None:
            report_doc["mic"] = {"n": rep_n}
        report = release / "datasets" / f"{ds}.json"
        report.write_text(json.dumps(report_doc), encoding="utf-8")
        if doc is not None:
            path = results / exp["file"]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(doc), encoding="utf-8")
    expect = tmp / "expect.tsv"
    expect.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return expect, results, release


def read_tsv(path):
    lines = pathlib.Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return head, [dict(zip(head, line.split("\t"))) for line in lines[1:]]
