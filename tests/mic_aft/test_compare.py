"""Tests for scripts/mic-aft/compare.py on SYNTHETIC scores (docs/mic-aft-protocol.md)."""

import contextlib
import importlib.util
import io
import os
import tempfile
import unittest
from fractions import Fraction
from unittest import mock

try:
    from tests.mic_aft import common
    from tests.mic_aft.test_score import cohort_a
except ModuleNotFoundError:
    import common
    from test_score import cohort_a

score = common.SCORE
compare = common.load("compare")

STUDY_PLANS = {
    "42": "study-whole", "43": "study-d1", "44": "study-d2",
    "45": "study-d3", "46": "study-d4", "47": "c6mic-s47",
}
STAGE1_DRAW_ARMS = "released,grouped-holdout,censored-screen,aft"
STAGE2_DRAW_ARMS = "aft,aft-amr,linear-aft-amr,amr-plus-k31-resid"
ALL_DRAW_ARMS = "released,grouped-holdout,censored-screen,aft,aft-amr,linear-aft-amr,amr-plus-k31-resid"


def load_record():
    path = common.ROOT / "scripts" / "amrfinderplus-comparison" / "record.py"
    spec = importlib.util.spec_from_file_location("mic_aft_test_record", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def plan(split, seed):
    return f"lineage-s{seed}" if split == "lineage" else STUDY_PLANS[seed]


def score_row(
    slug,
    dataset,
    split,
    seed,
    arm,
    *,
    ea=(50, 100),
    atmost=(16, 20),
    above=(14, 20),
    nll=None,
    nll_exact=None,
    nll_atmost=None,
    nll_above=None,
    unavailable="",
    folds_undefined=0,
    category=(100, 140),
    very_major=(5, 40),
    major=(4, 100),
):
    blank = bool(unavailable)
    is_prob = arm in compare.PROBABILISTIC_ARMS
    ea_c, ea_n = ea
    am_c, am_n = atmost
    ab_c, ab_n = above
    all_c, all_n = ea_c + am_c + ab_c, ea_n + am_n + ab_n

    row = {
        "dataset": dataset,
        "species_slug": slug,
        "antibiotic": "drug " + dataset.split("__")[1],
        "split": split,
        "plan": plan(split, seed),
        "seed": seed,
        "draw": "draw" if seed in compare.DRAW_SEEDS else "twin",
        "arm": arm,
        "unavailable": unavailable,
        "folds": 5,
        "folds_scored": 5,
        "folds_undefined": folds_undefined,
        "folds_without_breakpoint": 0,
        "ea_exact_reads": "MIC values only",
        "category_reads": "R and S labels and the training breakpoint",
    }
    for prefix, rate_col, (c, n) in [
        ("ea_exact", "ea_exact", (ea_c, ea_n)),
        ("ea_all", "ea_all", (all_c, all_n)),
        ("ea_atmost", "ea_atmost", (am_c, am_n)),
        ("ea_above", "ea_above", (ab_c, ab_n)),
        ("category", "category_agreement", category),
        ("very_major", "very_major_rate", very_major),
        ("major", "major_rate", major),
    ]:
        row[f"{prefix}_count"] = "" if blank else c
        row[f"{prefix}_n"] = n
        row[rate_col] = "" if blank or n == 0 else f"{c / n:.6f}"

    if not is_prob:
        for col in (
            "interval_nll", "interval_nll_n",
            "interval_nll_exact", "interval_nll_exact_n",
            "interval_nll_atmost", "interval_nll_atmost_n",
            "interval_nll_above", "interval_nll_above_n",
        ):
            row[col] = ""
    else:
        base_nll = 1.0 if nll is None else nll
        ne = base_nll if nll_exact is None else nll_exact
        nam = (base_nll * 0.5) if nll_atmost is None else nll_atmost
        nab = (base_nll * 0.7) if nll_above is None else nll_above
        # Weighted total when caller didn't override nll explicitly
        if nll is None and all_n > 0:
            ntot = (ne * ea_n + nam * am_n + nab * ab_n) / all_n
        else:
            ntot = base_nll
        row["interval_nll_n"] = all_n
        row["interval_nll_exact_n"] = ea_n
        row["interval_nll_atmost_n"] = am_n
        row["interval_nll_above_n"] = ab_n
        row["interval_nll"] = "" if blank or all_n == 0 else f"{ntot:.9f}"
        row["interval_nll_exact"] = "" if blank or ea_n == 0 else f"{ne:.9f}"
        row["interval_nll_atmost"] = "" if blank or am_n == 0 else f"{nam:.9f}"
        row["interval_nll_above"] = "" if blank or ab_n == 0 else f"{nab:.9f}"
    return row


def write_species(
    root,
    slug,
    sets,
    *,
    draw_arms=ALL_DRAW_ARMS,
    include_twin=True,
    extra=None,
    drop=None,
    check_not_ok=None,
):
    top = os.path.join(root, slug)
    os.makedirs(os.path.join(top, "score"))
    expect, checks, scores = [], [], []
    seeds = compare.SEEDS if include_twin else compare.DRAW_SEEDS
    draw_arm_list = draw_arms.split(",")
    for (dataset, split), over in sets.items():
        for seed in seeds:
            arms_str = draw_arms if seed in compare.DRAW_SEEDS else "released"
            arm_list = ["median"] + (draw_arm_list if seed in compare.DRAW_SEEDS else ["released"])
            file = f"{split}/{dataset}.{plan(split, seed)}.mic.json"
            expect.append([dataset, slug, split, plan(split, seed), seed, arms_str, file])
            ok = "no" if check_not_ok == (dataset, split, seed) else "yes"
            checks.append([
                dataset, split, plan(split, seed), seed, file,
                "yes", "ok", "equal", "ok", "equal", "equal", "whole",
                "ok" if "amr-plus-k31-resid" in arm_list else "not applicable",
                "ok" if any(a in compare.PROBABILISTIC_ARMS for a in arm_list) else "not applicable",
                "ok" if any(a in score.AMR_ARMS for a in arm_list) else "not applicable",
                ok,
            ])
            for arm in arm_list:
                key = (dataset, split, seed, arm)
                if key == drop:
                    continue
                row = score_row(slug, dataset, split, seed, arm, **over(seed, arm))
                scores.append([row[c] for c in compare.SCORE_COLUMNS])
                if key == extra:
                    scores.append([row[c] for c in compare.SCORE_COLUMNS])
    for path, cols, rows in [
        (os.path.join(top, "expect.tsv"), compare.EXPECT_COLUMNS, expect),
        (os.path.join(top, "score", "checks.tsv"), compare.CHECK_COLUMNS, checks),
        (os.path.join(top, "score", "scores.tsv"), compare.SCORE_COLUMNS, scores),
    ]:
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join(str(c) for c in r) + "\n")
    return os.path.join(top, "score")


def arm_table(ea_map, nll_map=None, denom=100):
    """Build per-(seed, arm) override callback from arm -> count (or 3-tuple of counts)."""
    nll_map = nll_map or {}

    def pick(val, seed, seeds):
        return val[seeds.index(seed)] if isinstance(val, tuple) else val

    def over(seed, arm):
        if seed in compare.DRAW_SEEDS:
            c = pick(ea_map.get(arm, 50), seed, compare.DRAW_SEEDS)
            kw = {"ea": (c, denom)}
            if arm in nll_map:
                kw["nll"] = pick(nll_map[arm], seed, compare.DRAW_SEEDS)
            return kw
        if arm == "released":
            c = pick(ea_map.get("twin", ea_map.get("released", 50)), seed, compare.TWIN_SEEDS)
            return {"ea": (c, denom)}
        return {"ea": (50, denom)}

    return over


def run(species, suite, *flags):
    with tempfile.TemporaryDirectory() as tmp:
        dirs = [write_species(os.path.join(tmp, "in"), slug, sets, **kw) for slug, sets, kw in species]
        out = os.path.join(tmp, "out")
        so, se = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
            code = compare.main(["--out", out, "--suite", suite, *flags, *dirs])
        files = {}
        if os.path.isdir(out):
            for name in sorted(os.listdir(out)):
                with open(os.path.join(out, name), encoding="utf-8") as f:
                    files[name] = f.read()
        return code, so.getvalue(), se.getvalue(), files


def tsv(text):
    lines = text.rstrip("\n").split("\n")
    head = lines[0].split("\t")
    return head, [dict(zip(head, line.split("\t"))) for line in lines[1:]]


def find_row(files, fname, split, pair_id):
    _, rows = tsv(files[fname])
    return next(r for r in rows if r["split"] == split and r["pair"] == pair_id)


class SchemaParity(unittest.TestCase):
    def test_columns_match_score_py_exactly(self):
        self.assertEqual(compare.EXPECT_COLUMNS, score.EXPECT_COLUMNS)
        self.assertEqual(compare.CHECK_COLUMNS, score.CHECK_COLUMNS)
        self.assertEqual(compare.SCORE_COLUMNS, score.SCORE_COLUMNS)


class BoundariesAndFractions(unittest.TestCase):
    def test_exact_002_and_0020001_boundaries(self):
        # Use denominator 1_000_000 so +0.020001 is exact Fraction(20001, 1000000).
        # Also verify the classic IEEE float trap 0.51 - 0.49 > 0.02 stays "same".
        self.assertGreater(0.51 - 0.49, 0.02)
        sets = {
            ("synthia_a__d1", "lineage"): arm_table({"released": 490000, "grouped-holdout": 510000}, denom=1000000),  # +0.02 exact -> same
            ("synthia_a__d2", "lineage"): arm_table({"released": 490000, "grouped-holdout": 510001}, denom=1000000),  # +0.020001 -> better
            ("synthia_a__d3", "lineage"): arm_table({"released": 490000, "grouped-holdout": 470000}, denom=1000000),  # -0.02 exact -> same
            ("synthia_a__d4", "lineage"): arm_table({"released": 490000, "grouped-holdout": 469999}, denom=1000000),  # -0.020001 -> worse
        }
        code, _, _, files = run([("synthia_a", sets, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code, 0)
        c1 = find_row(files, "pairs.tsv", "lineage", "C1")
        self.assertEqual((c1["compared"], c1["better"], c1["same"], c1["worse"]), ("4", "1", "2", "1"))
        _, drows = tsv(files["datasets.tsv"])
        cls = {r["dataset"]: r["C1_class"] for r in drows}
        self.assertEqual(cls, {
            "synthia_a__d1": "same",
            "synthia_a__d2": "better",
            "synthia_a__d3": "same",
            "synthia_a__d4": "worse",
        })


class SuitesHolmAndSeededCI(unittest.TestCase):
    def test_stage1_stage2_and_all_suites_holm_and_retrospective_label(self):
        # 6 datasets across 2 species on lineage, 2 on study.
        def mk(idx):
            return arm_table(
                {
                    "median": 40,
                    "released": 50,
                    "twin": 50,
                    "grouped-holdout": 55,       # C1: +0.05 better (6/6)
                    "censored-screen": 59,       # C2: +0.04 better (6/6)
                    "aft": 64 if idx < 5 else 59,  # C3: +0.05 on 5/6, 0 on 1
                    "aft-amr": 70,               # C5: +0.06/+0.11 better (6/6)
                    "linear-aft-amr": 66,        # C6: -0.04 worse (0 better, 6 worse)
                    "amr-plus-k31-resid": 74 if idx < 4 else 70,  # C7: +0.04 on 4/6
                },
                nll_map={
                    "aft": 1.20,
                    "aft-amr": 0.90,             # C5 nll_reduction = 1.20 - 0.90 = +0.30 (improved)
                    "linear-aft-amr": 1.05,      # C6 nll_reduction = 0.90 - 1.05 = -0.15 (worsened)
                    "amr-plus-k31-resid": 0.85 if idx < 4 else 0.90,  # C7: 4 improved, 2 tied
                },
            )

        sp1 = {
            (f"synthia_a__d{i}", "lineage"): mk(i) for i in range(3)
        }
        sp1[("synthia_a__d0", "study")] = mk(0)
        sp2 = {
            (f"synthia_b__d{i}", "lineage"): mk(i + 3) for i in range(3)
        }
        sp2[("synthia_b__d0", "study")] = mk(3)

        # Stage 1
        code1, out1, _, files1 = run([("synthia_a", sp1, {}), ("synthia_b", sp2, {})], "stage1")
        self.assertEqual(code1, 0)
        _, p1_rows = tsv(files1["pairs.tsv"])
        self.assertEqual([r["pair"] for r in p1_rows if r["split"] == "lineage"], ["C0", "C1", "C2", "C3", "C4"])
        _, nll1_rows = tsv(files1["nll_pairs.tsv"])
        self.assertEqual(nll1_rows, [])  # No stage1 contrast has probabilistic arms on both sides
        self.assertIn("retrospective internal splits, not external validation", out1)

        # Stage 2 on a Stage 2-only run (seeds 42-44 only, no twin!)
        code2, _, _, files2 = run(
            [
                ("synthia_a", sp1, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False}),
                ("synthia_b", sp2, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False}),
            ],
            "stage2",
        )
        self.assertEqual(code2, 0)
        _, p2_rows = tsv(files2["pairs.tsv"])
        self.assertEqual([r["pair"] for r in p2_rows if r["split"] == "lineage"], ["C5", "C6", "C7"])
        # Study split has empty holm_p and decides nothing
        study_c5 = find_row(files2, "pairs.tsv", "study", "C5")
        self.assertEqual((study_c5["holm_p"], study_c5["decides"]), ("", "no, shown beside"))

        # Check secondary nll_pairs.tsv sign convention: lower NLL = positive nll_reduction!
        nll_c5 = find_row(files2, "nll_pairs.tsv", "lineage", "C5")
        nll_c6 = find_row(files2, "nll_pairs.tsv", "lineage", "C6")
        nll_c7 = find_row(files2, "nll_pairs.tsv", "lineage", "C7")
        self.assertEqual(nll_c5["median_nll_reduction"], "0.300000")
        self.assertEqual((nll_c5["improved"], nll_c5["tied"], nll_c5["worsened"]), ("6", "0", "0"))
        self.assertEqual(nll_c5["role"], "secondary, decides nothing")
        self.assertEqual(nll_c6["median_nll_reduction"], "-0.150000")
        self.assertEqual((nll_c6["improved"], nll_c6["tied"], nll_c6["worsened"]), ("0", "0", "6"))
        self.assertEqual((nll_c7["improved"], nll_c7["tied"], nll_c7["worsened"]), ("4", "2", "0"))
        self.assertEqual(nll_c7["seed_string"], "micaft-20261128|stage2|lineage|C7|interval_nll")

        # All suite: C0..C7 in ONE 8-contrast Holm family on lineage!
        code_all, _, _, files_all = run([("synthia_a", sp1, {}), ("synthia_b", sp2, {})], "all")
        self.assertEqual(code_all, 0)
        _, pall_rows = tsv(files_all["pairs.tsv"])
        lin_all = [r for r in pall_rows if r["split"] == "lineage"]
        self.assertEqual([r["pair"] for r in lin_all], ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7"])
        # Verify Holm adjustment manually on the 8 raw sign_p values
        raw_ps = [compare.sign_p(int(r["better"]), int(r["worse"])) for r in lin_all]
        want_holm = [compare.p6(p) for p in compare.holm(raw_ps)]
        self.assertEqual([r["holm_p"] for r in lin_all], want_holm)
        # Reproducibility: running again gives identical pairs.tsv and nll_pairs.tsv byte for byte.
        code_all2, _, _, files_all2 = run([("synthia_a", sp1, {}), ("synthia_b", sp2, {})], "all")
        self.assertEqual(code_all2, 0)
        self.assertEqual(files_all["pairs.tsv"], files_all2["pairs.tsv"])
        self.assertEqual(files_all["nll_pairs.tsv"], files_all2["nll_pairs.tsv"])

    def test_species_interval_matches_record_py_and_101st_3900th_ranks(self):
        values = iter(range(compare.RESAMPLES - 1, -1, -1))
        with mock.patch.object(compare.statistics, "median", side_effect=lambda xs: next(values)):
            self.assertEqual(compare.species_interval({"a": [0.1], "b": [0.2]}, "seed"), (100, 3899))

        record = load_record()
        by_species = {f"synthia_{k}": [Fraction(k * 7 % 11 - 5, 100), Fraction(k, 300)] for k in range(1, 8)}
        seed = compare.seed_string("all", "lineage", "C5", "ea_exact")
        self.assertEqual(seed, "micaft-20261128|all|lineage|C5|ea_exact")
        ends = record.redraw(by_species, seed)
        self.assertEqual(compare.species_interval(by_species, seed), (ends[0], ends[1]))

    def test_holm_step_down_ordering(self):
        ps = [Fraction(1, 100), Fraction(4, 100), Fraction(3, 100), Fraction(2, 100)]
        # Sorted: p0=0.01 (*4=0.04), p3=0.02 (*3=0.06), p2=0.03 (*2=0.06), p1=0.04 (*1=0.04 -> max 0.06)
        self.assertEqual(
            compare.holm(ps),
            [Fraction(4, 100), Fraction(6, 100), Fraction(6, 100), Fraction(6, 100)],
        )


class CensorSummaryAndLeftOut(unittest.TestCase):
    def test_censor_summary_pools_agreement_and_weighted_nll_by_censor_type(self):
        def d1(seed, arm):
            return {
                "ea": (80, 100), "atmost": (18, 20), "above": (12, 20),
                "nll_exact": 0.60, "nll_atmost": 0.20, "nll_above": 0.40,
            }

        def d2(seed, arm):
            # Zero Above rows on d2: tests clean exclusion from Above while keeping Exact & AtMost.
            return {
                "ea": (30, 50), "atmost": (8, 10), "above": (0, 0),
                "nll_exact": 1.20, "nll_atmost": 0.50, "nll_above": 0.0,
            }

        sets = {("synthia_a__d1", "lineage"): d1, ("synthia_a__d2", "lineage"): d2}
        code, _, _, files = run(
            [("synthia_a", sets, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False})],
            "stage2",
        )
        self.assertEqual(code, 0)
        _, crows = tsv(files["censor_summary.tsv"])
        by_key = {(r["split"], r["arm"], r["censor"]): r for r in crows}

        # Exact for aft: d1 = 0.80 (300 rows across 3 draws, 240 agree, NLL 0.60),
        #                d2 = 0.60 (150 rows across 3 draws, 90 agree, NLL 1.20).
        # Median EA = 0.70, pooled EA = 330/450 = 0.733333.
        # Median NLL = 0.90, weighted pooled NLL = (0.60*300 + 1.20*150)/450 = 360/450 = 0.800000.
        ex = by_key[("lineage", "aft", "Exact")]
        self.assertEqual(ex["ea_defined"], "2")
        self.assertEqual(ex["ea_median"], "0.700000")
        self.assertEqual((ex["ea_pooled_count"], ex["ea_pooled_n"]), ("330", "450"))
        self.assertEqual(ex["ea_pooled"], f"{330 / 450:.6f}")
        self.assertEqual(ex["nll_defined"], "2")
        self.assertEqual(ex["nll_median"], "0.900000")
        self.assertEqual(ex["nll_pooled"], "0.800000")
        self.assertEqual(ex["nll_pooled_n"], "450")

        # Above for aft: only d1 defined (1 of 2 datasets).
        ab = by_key[("lineage", "aft", "Above")]
        self.assertEqual(ab["ea_defined"], "1")
        self.assertEqual((ab["ea_pooled_count"], ab["ea_pooled_n"]), ("36", "60"))
        self.assertEqual(ab["nll_defined"], "1")
        self.assertEqual(ab["nll_pooled"], "0.400000")

    def test_partial_seed_unavailable_or_row_mismatch_logs_left_out_without_imputing(self):
        base = arm_table({"aft": 60, "aft-amr": 70, "linear-aft-amr": 68, "amr-plus-k31-resid": 72},
                         nll_map={"aft": 1.0, "aft-amr": 0.8, "linear-aft-amr": 0.85, "amr-plus-k31-resid": 0.78})

        def partial_unavail(seed, arm):
            kw = base(seed, arm)
            if (seed, arm) == ("43", "amr-plus-k31-resid"):
                kw["unavailable"] = "fold 1 failed"
            return kw

        def mismatched_rows(seed, arm):
            kw = base(seed, arm)
            if (seed, arm) == ("44", "linear-aft-amr"):
                kw["ea"] = (68, 99)  # differs from aft-amr's 100 test rows at seed 44!
            return kw

        sets = {
            ("synthia_a__d1", "lineage"): partial_unavail,
            ("synthia_a__d2", "lineage"): mismatched_rows,
            ("synthia_a__d3", "lineage"): base,
        }
        code, _, _, files = run(
            [("synthia_a", sets, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False})],
            "stage2",
        )
        self.assertEqual(code, 0)
        # C5 (aft-amr - aft) has all 3 compared
        self.assertEqual(find_row(files, "pairs.tsv", "lineage", "C5")["compared"], "3")
        # C6 excludes d2 (mismatched test rows at seed 44)
        self.assertEqual((find_row(files, "pairs.tsv", "lineage", "C6")["compared"],
                          find_row(files, "pairs.tsv", "lineage", "C6")["left_out"]), ("2", "1"))
        # C7 excludes d1 (unavailable at seed 43)
        self.assertEqual((find_row(files, "pairs.tsv", "lineage", "C7")["compared"],
                          find_row(files, "pairs.tsv", "lineage", "C7")["left_out"]), ("2", "1"))
        _, lrows = tsv(files["left_out.tsv"])
        reasons = {(r["pair"], r["metric"], r["dataset"]): r["reason"] for r in lrows}
        self.assertIn("unavailable at seed 43", reasons[("C7", "ea_exact", "synthia_a__d1")])
        self.assertIn("unavailable at seed 43", reasons[("C7", "interval_nll", "synthia_a__d1")])
        self.assertIn("test rows differ", reasons[("C6", "ea_exact", "synthia_a__d2")])
        self.assertIn("test rows differ", reasons[("C6", "interval_nll", "synthia_a__d2")])


class FailClosedStops(unittest.TestCase):
    def _sets(self):
        return {("synthia_a__d1", "lineage"): arm_table({"aft": 60, "aft-amr": 65, "linear-aft-amr": 62, "amr-plus-k31-resid": 66})}

    def check_stop(self, kw, words, suite="all", *flags):
        code, out, err, files = run([("synthia_a", self._sets(), kw)], suite, *flags)
        self.assertEqual(code, 2)
        self.assertIn(words, err)
        self.assertEqual((out, files), ("", {}))

    def test_missing_row_stops(self):
        self.check_stop({"drop": ("synthia_a__d1", "lineage", "42", "aft-amr")}, "lacks the row")

    def test_duplicate_row_stops(self):
        self.check_stop({"extra": ("synthia_a__d1", "lineage", "43", "aft")}, "twice")

    def test_not_ok_check_stops(self):
        self.check_stop({"check_not_ok": ("synthia_a__d1", "lineage", "44")}, "is not ok")

    def test_missing_required_arm_for_suite_stops(self):
        self.check_stop({"draw_arms": STAGE1_DRAW_ARMS}, "lacks required arm", suite="stage2")

    def test_wrong_cli_totals_stop(self):
        self.check_stop({}, "results: 6, want 99", "all", "--results", "99")
        code, _, _, _ = run([("synthia_a", self._sets(), {})], "all",
                            "--results", "6", "--lineage", "1", "--study", "0", "--species", "1")
        self.assertEqual(code, 0)

    def test_existing_output_file_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            sdir = write_species(os.path.join(tmp, "in"), "synthia_a", self._sets())
            out = os.path.join(tmp, "out")
            os.makedirs(out)
            with open(os.path.join(out, "pairs.tsv"), "w", encoding="utf-8") as f:
                f.write("existing\n")
            so, se = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                code = compare.main(["--out", out, "--suite", "all", sdir])
            self.assertEqual(code, 2)
            self.assertIn("exists", se.getvalue())

    def test_corrupted_scores_fail_closed_with_stop_instead_of_left_out(self):
        # Verify every corrupted numeric/blank score row raises Stop (exit 2, writes nothing),
        # while legitimate folds_without_breakpoint > 0 blank category counts still succeed.
        def run_mutated(mutate, suite="stage2"):
            with tempfile.TemporaryDirectory() as tmp:
                sdir = write_species(
                    os.path.join(tmp, "in"),
                    "synthia_a",
                    self._sets(),
                    draw_arms=STAGE2_DRAW_ARMS,
                    include_twin=False,
                )
                spath = os.path.join(sdir, "scores.tsv")
                with open(spath, encoding="utf-8") as f:
                    head, rows = tsv(f.read())
                mutate(rows)
                with open(spath, "w", encoding="utf-8", newline="\n") as f:
                    f.write("\t".join(head) + "\n")
                    for r in rows:
                        f.write("\t".join(str(r[c]) for c in head) + "\n")
                out = os.path.join(tmp, "out")
                so, se = io.StringIO(), io.StringIO()
                with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                    code = compare.main(["--out", out, "--suite", suite, sdir])
                files = os.listdir(out) if os.path.isdir(out) else []
                return code, so.getvalue(), se.getvalue(), files

        bad_cases = [
            ("neg_folds_undefined", "negative folds_undefined", lambda rs: rs[0].__setitem__("folds_undefined", "-1")),
            ("neg_ea_exact_n", "negative", lambda rs: rs[0].__setitem__("ea_exact_n", "-5")),
            ("neg_interval_nll", "negative interval_nll",
             lambda rs: next(r for r in rs if r["arm"] == "aft").__setitem__("interval_nll", "-0.001000000")),
            ("category_gt_n", "outside", lambda rs: rs[0].__setitem__("category_count", "999")),
            ("vme_negative", "outside", lambda rs: rs[0].__setitem__("very_major_count", "-1")),
            ("blank_ea_exact_count", "blank ea_exact_count",
             lambda rs: next(r for r in rs if r["arm"] == "aft").__setitem__("ea_exact_count", "")),
            ("blank_ea_atmost_count", "blank ea_atmost_count",
             lambda rs: next(r for r in rs if r["arm"] == "aft").__setitem__("ea_atmost_count", "")),
            ("blank_interval_nll", "blank interval_nll",
             lambda rs: next(r for r in rs if r["arm"] == "aft").__setitem__("interval_nll", "")),
            ("blank_interval_nll_n", "blank interval_nll_n",
             lambda rs: next(r for r in rs if r["arm"] == "aft").__setitem__("interval_nll_n", "")),
            ("blank_category_with_bp", "blank category_count",
             lambda rs: next(r for r in rs if r["arm"] == "aft").__setitem__("category_count", "")),
        ]
        for label, needle, mutate in bad_cases:
            code, out_s, err_s, files = run_mutated(mutate)
            self.assertEqual(code, 2, (label, err_s))
            self.assertIn(needle, err_s, label)
            self.assertEqual((out_s, files), ("", []), label)

        # Legitimate no-breakpoint fold: blank category_count with folds_without_breakpoint=1 passes!
        def no_bp(rs):
            r = next(r for r in rs if r["arm"] == "aft")
            r["folds_without_breakpoint"] = "1"
            r["category_count"] = ""
            r["category_agreement"] = ""

        code, _, err_s, files = run_mutated(no_bp)
        self.assertEqual(code, 0, err_s)
        self.assertIn("pairs.tsv", files)

    def test_invalid_tsv_cell_stops_cleanly_before_writing_any_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            sdir = write_species(os.path.join(tmp, "in"), "synthia_a", self._sets())
            out = os.path.join(tmp, "out")
            orig_set_row = compare.set_row

            def inject_cr(r, suite):
                row = orig_set_row(r, suite)
                row["antibiotic"] = "drug\ra"
                return row

            so, se = io.StringIO(), io.StringIO()
            with mock.patch.object(compare, "set_row", side_effect=inject_cr), \
                 contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                code = compare.main(["--out", out, "--suite", "all", sdir])
            self.assertEqual(code, 2)
            self.assertIn("tab or newline", se.getvalue())
            self.assertFalse(os.path.exists(out))


class EndToEndScoreToCompare(unittest.TestCase):
    def test_score_py_feeds_compare_py_directly(self):
        with tempfile.TemporaryDirectory() as tmp:
            sp_dir = os.path.join(tmp, "synthia_coli")
            os.makedirs(sp_dir)
            entries = []
            for seed in (42, 43, 44, 45, 46, 47):
                arms = common.ALL_FITTABLE_ARMS if seed < 45 else ("released",)
                exp = common.expect_row(seed=seed, plan=f"lineage-s{seed}", arms=",".join(arms))
                entries.append((exp, common.result(cohort_a(), seed=seed, arms=arms)))
            expect, results, release = common.write_run(sp_dir, entries)
            score_out = os.path.join(sp_dir, "score")
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(score.main([str(expect), str(results), str(release), score_out]), 0)

            cmp_out = os.path.join(tmp, "compare")
            so, se = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                code = compare.main(["--out", cmp_out, "--suite", "all", "--results", "6",
                                     "--lineage", "1", "--study", "0", "--species", "1", score_out])
            self.assertEqual(code, 0, se.getvalue())
            for name in ("pairs.tsv", "nll_pairs.tsv", "datasets.tsv",
                         "censor_summary.tsv", "left_out.tsv", "summary.txt"):
                self.assertTrue(os.path.isfile(os.path.join(cmp_out, name)), name)


if __name__ == "__main__":
    unittest.main()
