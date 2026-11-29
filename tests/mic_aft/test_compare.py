"""Tests for scripts/mic-aft/compare.py on SYNTHETIC scores (docs/mic-aft-protocol.md)."""

import contextlib
import importlib.util
import io
import os
import pathlib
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
    unavailable="no",
    folds_undefined=0,
    category=None,
    very_major=None,
    major=None,
    antibiotic=None,
):
    unavail = unavailable == "yes"
    is_prob = arm in compare.PROBABILISTIC_ARMS
    ea_c, ea_n = ea
    am_c, am_n = atmost
    ab_c, ab_n = above
    all_c, all_n = ea_c + am_c + ab_c, ea_n + am_n + ab_n

    if very_major is None and major is None:
        if all_n >= 20:
            vm_n = max(10, min(40, all_n // 3))
            m_n = all_n - vm_n
            vm_c = min(5, vm_n)
            m_c = min(4, m_n)
            very_major = (vm_c, vm_n)
            major = (m_c, m_n)
        else:
            very_major = (0, 0)
            major = (0, all_n)
    if category is None:
        vm_c, vm_n = very_major
        m_c, m_n = major
        cat_c = (vm_n - vm_c) + (m_n - m_c)
        category = (cat_c, all_n)

    row = {
        "dataset": dataset,
        "species_slug": slug,
        "antibiotic": ("drug " + dataset.split("__")[1]) if antibiotic is None else antibiotic,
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
        hide = unavail or n < compare.MIN_FIGURE_N
        row[f"{prefix}_count"] = "" if hide else c
        row[f"{prefix}_n"] = n
        row[rate_col] = "" if hide else f"{c / n:.6f}"

    if not is_prob:
        for col in compare.NLL_COLS:
            row[col] = ""
    else:
        base_nll = 1.0 if nll is None else nll
        ne = base_nll if nll_exact is None else nll_exact
        nam = (base_nll * 0.5) if nll_atmost is None else nll_atmost
        nab = (base_nll * 0.7) if nll_above is None else nll_above
        if nll is None and all_n > 0:
            ntot = (ne * ea_n + nam * am_n + nab * ab_n) / all_n
        else:
            ntot = base_nll
        row["interval_nll_n"] = all_n
        row["interval_nll_exact_n"] = ea_n
        row["interval_nll_atmost_n"] = am_n
        row["interval_nll_above_n"] = ab_n
        row["interval_nll"] = "" if (unavail or all_n < compare.MIN_FIGURE_N) else f"{ntot:.9f}"
        row["interval_nll_exact"] = "" if (unavail or ea_n < compare.MIN_FIGURE_N) else f"{ne:.9f}"
        row["interval_nll_atmost"] = "" if (unavail or am_n < compare.MIN_FIGURE_N) else f"{nam:.9f}"
        row["interval_nll_above"] = "" if (unavail or ab_n < compare.MIN_FIGURE_N) else f"{nab:.9f}"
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
            ab = "drug " + dataset.split("__")[1]
            expect.append([dataset, slug, ab, split, plan(split, seed), seed, arms_str, file])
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


def run_mutated_files(sets, mutate_fn, *, suite="all", draw_arms=ALL_DRAW_ARMS, include_twin=True):
    """Write one synthetic species, let mutate_fn edit files on disk, run compare.main."""
    with tempfile.TemporaryDirectory() as tmp:
        sdir = write_species(
            os.path.join(tmp, "in"),
            "synthia_a",
            sets,
            draw_arms=draw_arms,
            include_twin=include_twin,
        )
        mutate_fn(os.path.dirname(sdir), sdir)
        out = os.path.join(tmp, "out")
        so, se = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
            code = compare.main(["--out", out, "--suite", suite, sdir])
        files = os.listdir(out) if os.path.isdir(out) else []
        return code, so.getvalue(), se.getvalue(), files


class SchemaParity(unittest.TestCase):
    def test_columns_match_score_py_exactly(self):
        self.assertEqual(compare.EXPECT_COLUMNS, score.EXPECT_COLUMNS)
        self.assertEqual(compare.CHECK_COLUMNS, score.CHECK_COLUMNS)
        self.assertEqual(compare.SCORE_COLUMNS, score.SCORE_COLUMNS)
        self.assertEqual(
            compare.COHORT_COUNT_COLS,
            (
                "folds", "folds_scored",
                "ea_all_n", "ea_exact_n", "ea_atmost_n", "ea_above_n",
                "category_n", "very_major_n", "major_n",
            ),
        )


class BoundariesAndFractions(unittest.TestCase):
    def test_exact_002_and_0020001_boundaries(self):
        self.assertGreater(0.51 - 0.49, 0.02)
        sets = {
            ("synthia_a__d1", "lineage"): arm_table({"released": 490000, "grouped-holdout": 510000}, denom=1000000),
            ("synthia_a__d2", "lineage"): arm_table({"released": 490000, "grouped-holdout": 510001}, denom=1000000),
            ("synthia_a__d3", "lineage"): arm_table({"released": 490000, "grouped-holdout": 470000}, denom=1000000),
            ("synthia_a__d4", "lineage"): arm_table({"released": 490000, "grouped-holdout": 469999}, denom=1000000),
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
    def test_stage1_stage2_and_all_suites_one_deciding_holm_family_and_scope_label(self):
        def mk(idx):
            return arm_table(
                {
                    "median": 40,
                    "released": 50,
                    "twin": 50,
                    "grouped-holdout": 55,
                    "censored-screen": 59,
                    "aft": 64 if idx < 5 else 59,
                    "aft-amr": 70,
                    "linear-aft-amr": 66,
                    "amr-plus-k31-resid": 74 if idx < 4 else 70,
                },
                nll_map={
                    "aft": 1.20,
                    "aft-amr": 0.90,
                    "linear-aft-amr": 1.05,
                    "amr-plus-k31-resid": 0.85 if idx < 4 else 0.90,
                },
            )

        sp1 = {(f"synthia_a__d{i}", "lineage"): mk(i) for i in range(3)}
        sp1[("synthia_a__d0", "study")] = mk(0)
        sp2 = {(f"synthia_b__d{i}", "lineage"): mk(i + 3) for i in range(3)}
        sp2[("synthia_b__d0", "study")] = mk(3)

        # Stage 1: secondary subset — deciding Holm columns blank; secondary Holm columns populated.
        code1, out1, _, files1 = run([("synthia_a", sp1, {}), ("synthia_b", sp2, {})], "stage1")
        self.assertEqual(code1, 0)
        _, p1_rows = tsv(files1["pairs.tsv"])
        lin1 = [r for r in p1_rows if r["split"] == "lineage"]
        stu1 = [r for r in p1_rows if r["split"] == "study"]
        self.assertEqual([r["pair"] for r in lin1], ["C0", "C1", "C2", "C3", "C4"])
        raw_ps1 = [compare.sign_p(int(r["better"]), int(r["worse"])) for r in lin1]
        want_sec1 = compare.holm(raw_ps1)
        for r, hp in zip(lin1, want_sec1):
            self.assertEqual((r["holm_p"], r["holm_below_0.05"], r["decides"]),
                             ("", "", "no, stage subset"))
            self.assertEqual(r["secondary_holm_p"], compare.p6(hp))
            self.assertEqual(r["secondary_holm_below_0.05"], "yes" if hp < compare.ALPHA else "no")
            line = next(ln for ln in files1["summary.txt"].splitlines() if ln.startswith(f"lineage {r['pair']} "))
            self.assertIn(f", secondary Holm p {compare.p6(hp)} (level 0.05, decides nothing; stage subset)", line)
        for r in stu1:
            self.assertEqual(
                (r["holm_p"], r["holm_below_0.05"], r["secondary_holm_p"], r["secondary_holm_below_0.05"], r["decides"]),
                ("", "", "", "", "no, shown beside"),
            )
            line = next(ln for ln in files1["summary.txt"].splitlines() if ln.startswith(f"study {r['pair']} "))
            self.assertTrue(line.endswith(", decides nothing"), line)
        _, nll1_rows = tsv(files1["nll_pairs.tsv"])
        self.assertEqual(nll1_rows, [])
        # Finding 51 + Fault 99: exact retrospective scope and research-use wording.
        self.assertIn("a retrospective split inside one database, for research use, not external validation", out1)

        # Stage 2 on a Stage 2-only run (seeds 42-44 only, no twin!): secondary Holm columns populated.
        code2, _, _, files2 = run(
            [
                ("synthia_a", sp1, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False}),
                ("synthia_b", sp2, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False}),
            ],
            "stage2",
        )
        self.assertEqual(code2, 0)
        _, p2_rows = tsv(files2["pairs.tsv"])
        lin2 = [r for r in p2_rows if r["split"] == "lineage"]
        self.assertEqual([r["pair"] for r in lin2], ["C5", "C6", "C7"])
        raw_ps2 = [compare.sign_p(int(r["better"]), int(r["worse"])) for r in lin2]
        want_sec2 = compare.holm(raw_ps2)
        for r, hp in zip(lin2, want_sec2):
            self.assertEqual((r["holm_p"], r["holm_below_0.05"], r["decides"]),
                             ("", "", "no, stage subset"))
            self.assertEqual(r["secondary_holm_p"], compare.p6(hp))
            self.assertEqual(r["secondary_holm_below_0.05"], "yes" if hp < compare.ALPHA else "no")
            line = next(ln for ln in files2["summary.txt"].splitlines() if ln.startswith(f"lineage {r['pair']} "))
            self.assertIn(f", secondary Holm p {compare.p6(hp)} (level 0.05, decides nothing; stage subset)", line)
        study_c5 = find_row(files2, "pairs.tsv", "study", "C5")
        self.assertEqual(
            (study_c5["holm_p"], study_c5["secondary_holm_p"], study_c5["secondary_holm_below_0.05"], study_c5["decides"]),
            ("", "", "", "no, shown beside"),
        )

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

        # All suite: the ONE deciding Holm family is C0..C7 on lineage at constant level 0.05!
        # Secondary Holm columns are blank on all 16 rows under --suite all.
        code_all, _, _, files_all = run([("synthia_a", sp1, {}), ("synthia_b", sp2, {})], "all")
        self.assertEqual(code_all, 0)
        _, pall_rows = tsv(files_all["pairs.tsv"])
        lin_all = [r for r in pall_rows if r["split"] == "lineage"]
        stu_all = [r for r in pall_rows if r["split"] == "study"]
        self.assertEqual([r["pair"] for r in lin_all], ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7"])
        raw_ps = [compare.sign_p(int(r["better"]), int(r["worse"])) for r in lin_all]
        want_holm = [compare.p6(p) for p in compare.holm(raw_ps)]
        self.assertEqual([r["holm_p"] for r in lin_all], want_holm)
        self.assertEqual({r["decides"] for r in lin_all}, {"Holm family (C0-C7, 0.05)"})
        for r in lin_all:
            self.assertEqual((r["secondary_holm_p"], r["secondary_holm_below_0.05"]), ("", ""))
            line = next(ln for ln in files_all["summary.txt"].splitlines() if ln.startswith(f"lineage {r['pair']} "))
            self.assertIn(f", Holm p {r['holm_p']} (level 0.05)", line)
            self.assertNotIn("decides nothing", line)
        for r in stu_all:
            self.assertEqual(
                (r["holm_p"], r["holm_below_0.05"], r["secondary_holm_p"], r["secondary_holm_below_0.05"], r["decides"]),
                ("", "", "", "", "no, shown beside"),
            )
            line = next(ln for ln in files_all["summary.txt"].splitlines() if ln.startswith(f"study {r['pair']} "))
            self.assertTrue(line.endswith(", decides nothing"), line)

        # Constant 0.05 level: no CLI flag to override alpha.
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                compare.main(["--out", "unused", "--suite", "all", "--alpha", "0.10", "unused_dir"])
        self.assertEqual(cm.exception.code, 2)

        # Deterministic reproducibility byte-for-byte.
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

        ex = by_key[("lineage", "aft", "Exact")]
        self.assertEqual(ex["ea_defined"], "2")
        self.assertEqual(ex["ea_median"], "0.700000")
        self.assertEqual((ex["ea_pooled_count"], ex["ea_pooled_n"]), ("330", "450"))
        self.assertEqual(ex["ea_pooled"], f"{330 / 450:.6f}")
        self.assertEqual(ex["nll_defined"], "2")
        self.assertEqual(ex["nll_median"], "0.900000")
        self.assertEqual(ex["nll_pooled"], "0.800000")
        self.assertEqual(ex["nll_pooled_n"], "450")

        ab = by_key[("lineage", "aft", "Above")]
        self.assertEqual(ab["ea_defined"], "1")
        self.assertEqual((ab["ea_pooled_count"], ab["ea_pooled_n"]), ("36", "60"))
        self.assertEqual(ab["nll_defined"], "1")
        self.assertEqual(ab["nll_pooled"], "0.400000")

    def test_partial_seed_unavailable_and_small_n_stratum_log_left_out_without_imputing(self):
        base = arm_table({"aft": 60, "aft-amr": 70, "linear-aft-amr": 68, "amr-plus-k31-resid": 72},
                         nll_map={"aft": 1.0, "aft-amr": 0.8, "linear-aft-amr": 0.85, "amr-plus-k31-resid": 0.78})

        def partial_unavail(seed, arm):
            kw = base(seed, arm)
            if (seed, arm) == ("43", "amr-plus-k31-resid"):
                kw["unavailable"] = "yes"
            return kw

        def small_exact_stratum(seed, arm):
            kw = base(seed, arm)
            # Only 5 Exact rows (< 10 floor) while AtMost/Above are >= 10 -> ea_exact blanked -> left out.
            kw["ea"] = (3, 5)
            kw["atmost"] = (16, 20)
            kw["above"] = (14, 20)
            return kw

        sets = {
            ("synthia_a__d1", "lineage"): partial_unavail,
            ("synthia_a__d2", "lineage"): small_exact_stratum,
            ("synthia_a__d3", "lineage"): base,
        }
        code, _, _, files = run(
            [("synthia_a", sets, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False})],
            "stage2",
        )
        self.assertEqual(code, 0)
        self.assertEqual((find_row(files, "pairs.tsv", "lineage", "C5")["compared"],
                          find_row(files, "pairs.tsv", "lineage", "C5")["left_out"]), ("2", "1"))
        self.assertEqual((find_row(files, "pairs.tsv", "lineage", "C7")["compared"],
                          find_row(files, "pairs.tsv", "lineage", "C7")["left_out"]), ("1", "2"))
        _, lrows = tsv(files["left_out.tsv"])
        reasons = {(r["pair"], r["metric"], r["dataset"]): r["reason"] for r in lrows}
        self.assertIn("unavailable at seed 43", reasons[("C7", "ea_exact", "synthia_a__d1")])
        self.assertIn("unavailable at seed 43", reasons[("C7", "interval_nll", "synthia_a__d1")])
        self.assertIn("fewer than 10 genomes", reasons[("C5", "ea_exact", "synthia_a__d2")])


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

    def test_finding3_invalid_utf8_files_stop_cleanly_without_traceback(self):
        for target_rel in ("expect.tsv", os.path.join("score", "checks.tsv"), os.path.join("score", "scores.tsv")):
            code, out_s, err_s, files = run_mutated_files(
                self._sets(),
                lambda top, sdir, rel=target_rel: pathlib.Path(top, rel).write_bytes(b"\xff\xfe\x00"),
                suite="all",
            )
            self.assertEqual(code, 2, target_rel)
            self.assertIn("cannot read", err_s, target_rel)
            self.assertEqual((out_s, files), ("", []), target_rel)

    def test_finding50_cross_count_and_cross_arm_consistency_stops(self):
        def mutate_scores(mut):
            def fn(top, sdir):
                spath = os.path.join(sdir, "scores.tsv")
                head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
                mut(rows)
                pathlib.Path(spath).write_text(
                    "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                    encoding="utf-8",
                )
            return fn

        # 1. Inflating ea_exact_n 10x without updating ea_all_n fails stratum sum check!
        code, _, err, files = run_mutated_files(
            self._sets(),
            mutate_scores(lambda rs: next(r for r in rs if r["seed"] == "45" and r["arm"] == "released").__setitem__("ea_exact_n", "1000")),
            suite="all",
        )
        self.assertEqual(code, 2)
        self.assertIn("stratum denominators", err)
        self.assertEqual(files, [])

        # 2. Stratum counts not summing to ea_all_count fails!
        code, _, err, files = run_mutated_files(
            self._sets(),
            mutate_scores(lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "aft").__setitem__("ea_all_count", "99")),
            suite="all",
        )
        self.assertEqual(code, 2)
        self.assertIn("stratum counts", err)
        self.assertEqual(files, [])

        # 3. Cross-arm cohort count mismatch at same (dataset, split, seed) fails even when each row's own sums balance!
        def mismatch_one_arm(rs):
            r = next(r for r in rs if r["seed"] == "44" and r["arm"] == "linear-aft-amr")
            r["ea_exact_n"] = "99"
            r["ea_all_n"] = "139"
            r["interval_nll_n"] = "139"
            r["interval_nll_exact_n"] = "99"
            r["category_n"] = "139"
            r["major_n"] = "99"
            r["category_count"] = str((int(r["very_major_n"]) - int(r["very_major_count"])) + (99 - int(r["major_count"])))

        code, _, err, files = run_mutated_files(self._sets(), mutate_scores(mismatch_one_arm), suite="all")
        self.assertEqual(code, 2)
        self.assertIn("cohort counts differ", err)
        self.assertEqual(files, [])

        # 4. Free-text unavailable value (not "yes"/"no") fails!
        code, _, err, files = run_mutated_files(
            self._sets(),
            mutate_scores(lambda rs: rs[0].__setitem__("unavailable", "fold 0 failed")),
            suite="all",
        )
        self.assertEqual(code, 2)
        self.assertIn("must be 'yes' or 'no'", err)
        self.assertEqual(files, [])

    def test_corrupted_scores_fail_closed_with_stop_instead_of_left_out(self):
        def run_mutated(mutate, suite="stage2"):
            def fn(top, sdir):
                spath = os.path.join(sdir, "scores.tsv")
                head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
                mutate(rows)
                pathlib.Path(spath).write_text(
                    "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                    encoding="utf-8",
                )
            return run_mutated_files(self._sets(), fn, suite=suite, draw_arms=STAGE2_DRAW_ARMS, include_twin=False)

        bad_cases = [
            ("neg_folds_undefined", "is not a count", lambda rs: rs[0].__setitem__("folds_undefined", "-1")),
            ("neg_ea_exact_n", "is not a count", lambda rs: rs[0].__setitem__("ea_exact_n", "-5")),
            ("neg_interval_nll", "negative interval_nll",
             lambda rs: next(r for r in rs if r["arm"] == "aft").__setitem__("interval_nll", "-0.001000000")),
            ("category_gt_n", "outside", lambda rs: rs[0].__setitem__("category_count", "999")),
            ("vme_negative", "is not a count", lambda rs: rs[0].__setitem__("very_major_count", "-1")),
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


class PlantedFaultKillersCompare(unittest.TestCase):
    def _base_sets(self):
        return {("synthia_a__d1", "lineage"): arm_table({
            "median": 40, "released": 50, "twin": 50,
            "grouped-holdout": 55, "censored-screen": 58,
            "aft": 60, "aft-amr": 65, "linear-aft-amr": 62, "amr-plus-k31-resid": 68,
        })}

    def test_f26_fault61_holm_p_0_07_marks_holm_below_0_05_no(self):
        # Direct unit check at exact holm_p = 0.07.
        fake = {
            "suite": "all", "split": "lineage", "pair": "C1", "first": "grouped-holdout",
            "second": "released", "datasets": 10, "compared": 10, "left_out": 0,
            "better": 9, "same": 0, "worse": 1, "species": 2,
            "median": Fraction(1, 20), "low": 0.01, "high": 0.09,
            "sign_p": Fraction(11, 1024), "holm_p": Fraction(7, 100),
            "secondary_holm_p": None,
            "seed_string": "s", "left": [],
        }
        self.assertEqual(compare.pair_row(fake)["holm_below_0.05"], "no")

        # End-to-end --suite all check: 10 datasets where C1 has 9 better and 1 worse
        # (and C0, C2..C7 have 0 better / 0 worse): sign_p(9, 1) = 11/1024, Holm * 8 = 11/128 = 0.0859375.
        # 0.05 < 0.0859375 < 0.10 -> MUST be "no" (kills ALPHA = Fraction(1, 10)).
        sets = {}
        for i in range(10):
            g = 60 if i < 9 else 40
            sets[(f"synthia_a__d{i}", "lineage")] = arm_table({
                "median": g, "released": 50, "twin": 50,
                "grouped-holdout": g, "censored-screen": g,
                "aft": g, "aft-amr": g, "linear-aft-amr": g, "amr-plus-k31-resid": g,
            })
        code, _, err, files = run([("synthia_a", sets, {})], "all")
        self.assertEqual(code, 0, err)
        c1 = find_row(files, "pairs.tsv", "lineage", "C1")
        self.assertEqual(c1["holm_p"], compare.p6(Fraction(11, 128)))
        self.assertEqual(c1["holm_below_0.05"], "no")

    def test_f27_fault65_c0_on_differing_twin_gives_nonzero_difference(self):
        sets = {("synthia_a__d1", "lineage"): arm_table({"released": 50, "twin": 70})}
        code, _, err, files = run([("synthia_a", sets, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code, 0, err)
        c0 = find_row(files, "pairs.tsv", "lineage", "C0")
        self.assertEqual((c0["median_difference"], c0["better"], c0["worse"]), ("0.200000", "1", "0"))

    def test_f28_fault66_c4_sign_aft_minus_median(self):
        sets = {("synthia_a__d1", "lineage"): arm_table({"aft": 80, "median": 40})}
        for suite, kw in (("stage1", {"draw_arms": STAGE1_DRAW_ARMS}), ("all", {})):
            code, _, err, files = run([("synthia_a", sets, kw)], suite)
            self.assertEqual(code, 0, err)
            c4 = find_row(files, "pairs.tsv", "lineage", "C4")
            self.assertEqual((c4["median_difference"], c4["better"], c4["worse"]), ("0.400000", "1", "0"), suite)

    def test_f29_fault67_c7_sign_resid_minus_aft_amr_under_all(self):
        sets = {("synthia_a__d1", "lineage"): arm_table({"aft-amr": 60, "amr-plus-k31-resid": 80})}
        code, _, err, files = run([("synthia_a", sets, {})], "all")
        self.assertEqual(code, 0, err)
        c7 = find_row(files, "pairs.tsv", "lineage", "C7")
        self.assertEqual((c7["median_difference"], c7["better"], c7["worse"]), ("0.200000", "1", "0"))

    def test_f30_fault71_exact_sign_p_7_better_3_worse_is_0_171875(self):
        self.assertEqual(compare.sign_p(7, 3), Fraction(11, 64))
        self.assertEqual(compare.p6(compare.sign_p(7, 3)), "0.171875")
        sets = {
            (f"synthia_a__d{i}", "lineage"): arm_table({"released": 50, "grouped-holdout": 60 if i < 7 else 40})
            for i in range(10)
        }
        code, _, err, files = run([("synthia_a", sets, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code, 0, err)
        c1 = find_row(files, "pairs.tsv", "lineage", "C1")
        self.assertEqual((c1["better"], c1["worse"], c1["sign_p_one_sided"]), ("7", "3", "0.171875"))

    def test_f31_fault79_even_count_median_averages_two_middle_values(self):
        sets = {
            ("synthia_a__d1", "lineage"): arm_table({"released": 50, "grouped-holdout": 60}),  # +0.10
            ("synthia_a__d2", "lineage"): arm_table({"released": 50, "grouped-holdout": 80}),  # +0.30
        }
        code, _, err, files = run([("synthia_a", sets, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code, 0, err)
        c1 = find_row(files, "pairs.tsv", "lineage", "C1")
        self.assertEqual((c1["median_difference"], c1["median_exact"]), ("0.200000", "1/5"))

    def test_f32_fault86_dataset_with_one_undefined_fold_is_left_out(self):
        base = arm_table({"aft": 60, "aft-amr": 70, "linear-aft-amr": 68, "amr-plus-k31-resid": 72})

        def one_undef(seed, arm):
            kw = base(seed, arm)
            if (seed, arm) == ("42", "aft-amr"):
                kw["folds_undefined"] = 1
            return kw

        sets = {
            ("synthia_a__d1", "lineage"): one_undef,
            ("synthia_a__d2", "lineage"): base,
        }
        code, _, err, files = run(
            [("synthia_a", sets, {"draw_arms": STAGE2_DRAW_ARMS, "include_twin": False})],
            "stage2",
        )
        self.assertEqual(code, 0, err)
        c5 = find_row(files, "pairs.tsv", "lineage", "C5")
        self.assertEqual((c5["compared"], c5["left_out"]), ("1", "1"))
        _, lrows = tsv(files["left_out.tsv"])
        reasons = {(r["pair"], r["metric"], r["dataset"]): r["reason"] for r in lrows}
        self.assertIn("1 fold(s) undefined at seed 42", reasons[("C5", "ea_exact", "synthia_a__d1")])

    def test_f33_fault87_three_draw_mean_differs_from_pooled_rate_on_unequal_denominators(self):
        # Study split with unequal ea_exact_n across seeds 42, 43, 44 (20, 20, 100), identical across arms per seed!
        # aft: 10/20 (0.5), 10/20 (0.5), 80/100 (0.8) -> mean of 3 = 3/5 = 0.600000; pooled = 100/140 = 0.714286.
        # median: 10/20 (0.5), 10/20 (0.5), 50/100 (0.5) -> mean of 3 = 0.500000.
        denoms = {"42": 20, "43": 20, "44": 100, "45": 100, "46": 100, "47": 100}

        def over(seed, arm):
            d = denoms[seed]
            if arm == "aft":
                c = 10 if seed in ("42", "43") else 80
            else:
                c = d // 2
            return {"ea": (c, d)}

        sets = {("synthia_a__d1", "study"): over}
        code, _, err, files = run([("synthia_a", sets, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code, 0, err)
        _, drows = tsv(files["datasets.tsv"])
        self.assertEqual(drows[0]["aft_ea_exact"], "0.600000")
        c4 = find_row(files, "pairs.tsv", "study", "C4")
        self.assertEqual((c4["median_difference"], c4["median_exact"]), ("0.100000", "1/10"))

    def test_f34_fault92_score_row_of_another_plan_stops(self):
        def mutate(top, sdir):
            spath = os.path.join(sdir, "scores.tsv")
            head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            rows[0]["plan"] = "lineage-s99"
            pathlib.Path(spath).write_text(
                "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), mutate, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("has plan lineage-s99", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_f38_fault76_species_sorted_alphabetically_apart_from_dataset_id_order(self):
        # Dataset IDs sort ds00..ds12 while species slugs sort in scrambled order, with
        # varied multi-dataset species and distinct values on denom=1000 so the 101st and
        # 3,900th resample medians change if species keep dataset order instead of sorted order!
        import random as _random
        import statistics as _statistics

        # (species_slug, list of (dataset_id, grouped_holdout_count_out_of_1000))
        # Released is 500/1000, so diff = (g - 500) / 1000.
        spec = [
            ("synthia_g", [("ds00__d1", 511), ("ds01__d2", 597)]),
            ("synthia_a", [("ds02__d1", 523), ("ds03__d2", 641), ("ds04__d3", 799)]),
            ("synthia_f", [("ds05__d1", 537)]),
            ("synthia_b", [("ds06__d1", 553), ("ds07__d2", 733)]),
            ("synthia_e", [("ds08__d1", 571), ("ds09__d2", 781), ("ds10__d3", 912)]),
            ("synthia_c", [("ds11__d1", 589)]),
            ("synthia_d", [("ds12__d1", 613), ("ds13__d2", 879)]),
        ]
        species_args = [
            (
                slug,
                {(ds, "lineage"): arm_table({"released": 500, "grouped-holdout": g}, denom=1000) for ds, g in items},
                {"draw_arms": STAGE1_DRAW_ARMS},
            )
            for slug, items in spec
        ]
        code, _, err, files = run(species_args, "stage1")
        self.assertEqual(code, 0, err)
        c1 = find_row(files, "pairs.tsv", "lineage", "C1")

        # Independent oracle explicitly sorting species alphabetically before rng.randrange draws.
        seed_str = compare.seed_string("stage1", "lineage", "C1", "ea_exact")
        by_sp = {slug: [Fraction(g - 500, 1000) for _, g in items] for slug, items in spec}
        sp_sorted = sorted(by_sp)
        rng = _random.Random(seed_str)
        meds = []
        for _ in range(compare.RESAMPLES):
            xs = []
            for _ in range(len(sp_sorted)):
                s = sp_sorted[rng.randrange(len(sp_sorted))]
                xs.extend(float(v) for v in by_sp[s])
            meds.append(_statistics.median(xs))
        meds.sort()
        want_low, want_high = meds[compare.LOW_RANK], meds[compare.RESAMPLES - 1 - compare.LOW_RANK]
        self.assertEqual((c1["interval_low"], c1["interval_high"]), (compare.f6(want_low), compare.f6(want_high)))
        # Insertion order into by_species must not change species_interval!
        rev = {slug: by_sp[slug] for slug in reversed(sp_sorted)}
        fwd = {slug: by_sp[slug] for slug in sp_sorted}
        self.assertEqual(compare.species_interval(rev, seed_str), compare.species_interval(fwd, seed_str))

    def test_f39_fault89_score_row_unlisted_in_expect_stops(self):
        def add_unlisted(top, sdir):
            spath = os.path.join(sdir, "scores.tsv")
            head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            extra = dict(rows[0])
            extra["arm"] = "ordered"  # unlisted arm on an existing (dataset, split, seed)!
            for col in compare.NLL_COLS:
                extra[col] = ""
            rows.append(extra)
            pathlib.Path(spath).write_text(
                "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), add_unlisted, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("which expect.tsv does not list", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_f40_fault90_seed42_row_marked_twin_stops(self):
        def mark_twin(top, sdir):
            spath = os.path.join(sdir, "scores.tsv")
            head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            next(r for r in rows if r["seed"] == "42")["draw"] = "twin"
            pathlib.Path(spath).write_text(
                "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), mark_twin, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("is marked twin", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_f41_fault91_two_antibiotics_in_one_dataset_stops(self):
        # Change antibiotic on seed 43 in BOTH expect.tsv and scores.tsv so per-seed match passes
        # and ONLY `len(names) != 1 or "" in names` catches the two antibiotics in one dataset!
        def two_ab(top, sdir):
            epath = os.path.join(top, "expect.tsv")
            ehead, erows = tsv(pathlib.Path(epath).read_text(encoding="utf-8"))
            for r in erows:
                if r["seed"] == "43":
                    r["antibiotic"] = "drug other"
            pathlib.Path(epath).write_text(
                "\t".join(ehead) + "\n" + "\n".join("\t".join(str(r[c]) for c in ehead) for r in erows) + "\n",
                encoding="utf-8",
            )
            spath = os.path.join(sdir, "scores.tsv")
            shead, srows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            for r in srows:
                if r["seed"] == "43":
                    r["antibiotic"] = "drug other"
            pathlib.Path(spath).write_text(
                "\t".join(shead) + "\n" + "\n".join("\t".join(str(r[c]) for c in shead) for r in srows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), two_ab, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("has antibiotic", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_f42_fault93_count_above_denominator_on_unread_twin_seed_arm_stops(self):
        # On seed 45 (twin) of unread arm `median`, set ea_exact_count = 101 (> ea_exact_n = 100)
        # while keeping 101 + 15 + 14 == 130 == ea_all_count (<= 140), so ONLY `c > n` catches it!
        def bad_unread(top, sdir):
            spath = os.path.join(sdir, "scores.tsv")
            head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            r = next(r for r in rows if r["seed"] == "45" and r["arm"] == "median")
            r["ea_exact_count"] = "101"
            r["ea_atmost_count"] = "15"
            r["ea_above_count"] = "14"
            r["ea_all_count"] = "130"
            pathlib.Path(spath).write_text(
                "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), bad_unread, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("outside [0, 100]", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_f43_fault100_nll_cell_1e400_stops(self):
        def bad_nll(top, sdir):
            spath = os.path.join(sdir, "scores.tsv")
            head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            next(r for r in rows if r["arm"] == "aft")["interval_nll"] = "1e400"
            pathlib.Path(spath).write_text(
                "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), bad_nll, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("is not a finite number", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_f44_fault101_count_cell_fractional_stops(self):
        # Exact integer precision above 2^53 (int(float(...)) loses the low bit; kills Fault 101).
        self.assertEqual(compare.integer("9007199254740993", "count"), 9007199254740993)
        for bad_val in ("50.5", "0.5"):
            def bad_cnt(top, sdir, v=bad_val):
                spath = os.path.join(sdir, "scores.tsv")
                head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
                next(r for r in rows if r["seed"] == "42" and r["arm"] == "aft")["ea_exact_count"] = v
                pathlib.Path(spath).write_text(
                    "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                    encoding="utf-8",
                )

            code, out_s, err_s, files = run_mutated_files(self._base_sets(), bad_cnt, suite="all")
            self.assertEqual(code, 2, bad_val)
            self.assertIn("is not a count", err_s, bad_val)
            self.assertEqual((out_s, files), ("", []), bad_val)

    def test_f45_fault104_seed_48_and_third_split_stop(self):
        # Case 1: seed 48 added consistently to expect.tsv, checks.tsv, and scores.tsv.
        def add_seed48(top, sdir):
            epath = os.path.join(top, "expect.tsv")
            ehead, erows = tsv(pathlib.Path(epath).read_text(encoding="utf-8"))
            e48 = dict(erows[-1])
            e48["seed"] = "48"
            e48["plan"] = "lineage-s48"
            e48["file"] = "lineage/synthia_a__d1.lineage-s48.mic.json"
            erows.append(e48)
            pathlib.Path(epath).write_text(
                "\t".join(ehead) + "\n" + "\n".join("\t".join(str(r[c]) for c in ehead) for r in erows) + "\n",
                encoding="utf-8",
            )
            cpath = os.path.join(sdir, "checks.tsv")
            chead, crows = tsv(pathlib.Path(cpath).read_text(encoding="utf-8"))
            c48 = dict(crows[-1])
            c48["seed"] = "48"
            c48["plan"] = "lineage-s48"
            c48["file"] = e48["file"]
            crows.append(c48)
            pathlib.Path(cpath).write_text(
                "\t".join(chead) + "\n" + "\n".join("\t".join(str(r[c]) for c in chead) for r in crows) + "\n",
                encoding="utf-8",
            )
            spath = os.path.join(sdir, "scores.tsv")
            shead, srows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            for arm in ("median", "released"):
                r = dict(next(x for x in srows if x["seed"] == "47" and x["arm"] == arm))
                r["seed"] = "48"
                r["plan"] = "lineage-s48"
                srows.append(r)
            pathlib.Path(spath).write_text(
                "\t".join(shead) + "\n" + "\n".join("\t".join(str(r[c]) for c in shead) for r in srows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), add_seed48, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("is not in the reading", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Case 2: a third split name ("time") in expect.tsv.
        def bad_split(top, sdir):
            epath = os.path.join(top, "expect.tsv")
            ehead, erows = tsv(pathlib.Path(epath).read_text(encoding="utf-8"))
            erows[0]["split"] = "time"
            pathlib.Path(epath).write_text(
                "\t".join(ehead) + "\n" + "\n".join("\t".join(str(r[c]) for c in ehead) for r in erows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), bad_split, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("is not in the reading", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_f46_fault105_expect_listing_arm_twice_stops(self):
        def dup_arm(top, sdir):
            epath = os.path.join(top, "expect.tsv")
            ehead, erows = tsv(pathlib.Path(epath).read_text(encoding="utf-8"))
            erows[0]["arms"] = "released," + erows[0]["arms"]
            pathlib.Path(epath).write_text(
                "\t".join(ehead) + "\n" + "\n".join("\t".join(str(r[c]) for c in ehead) for r in erows) + "\n",
                encoding="utf-8",
            )

        code, out_s, err_s, files = run_mutated_files(self._base_sets(), dup_arm, suite="all")
        self.assertEqual(code, 2)
        self.assertIn("invalid arms", err_s)
        self.assertEqual((out_s, files), ("", []))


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


class Ruling84FixesAndFaultKillersCompare(unittest.TestCase):
    def _base_sets(self):
        return {("synthia_a__d1", "lineage"): arm_table({
            "median": 40, "released": 50, "twin": 50,
            "grouped-holdout": 55, "censored-screen": 58,
            "aft": 60, "aft-amr": 65, "linear-aft-amr": 62, "amr-plus-k31-resid": 68,
        })}

    def _mutate_scores(self, mut, sets=None, suite="all"):
        def fn(top, sdir):
            spath = os.path.join(sdir, "scores.tsv")
            head, rows = tsv(pathlib.Path(spath).read_text(encoding="utf-8"))
            mut(rows)
            pathlib.Path(spath).write_text(
                "\t".join(head) + "\n" + "\n".join("\t".join(str(r[c]) for c in head) for r in rows) + "\n",
                encoding="utf-8",
            )
        return run_mutated_files(sets if sets is not None else self._base_sets(), fn, suite=suite)

    def test_f3_f8_secondary_holm_thresholds_and_all_summary_deciding_lines(self):
        # 10 datasets in stage1:
        #   C1 (grouped-holdout - released): 9 better, 1 worse -> sign_p = 11/1024;
        #   C4 (aft - median): 10 better, 0 worse -> sign_p = 1/1024;
        #   C0, C2, C3: 0 better, 0 worse -> sign_p = 1.
        # Stage 1 Holm over 5 lineage contrasts:
        #   C4: 5 * 1/1024 = 5/1024 = 0.0048828125 < 0.05 -> secondary_holm_below_0.05 == "yes".
        #   C1: 4 * 11/1024 = 44/1024 = 0.04296875 < 0.05 -> wait, test boundary > 0.05 too:
        # Make C4 = 10/0 (5/1024 < 0.05 -> "yes") and C1 = 8/2 (sign_p = 56/1024, 4*56/1024 = 224/1024 -> "no")
        # AND test 9/1 alone (5*11/1024 = 55/1024 = 0.0537109375, between 0.05 and 0.10 -> "no")!
        sets_mix = {}
        for i in range(10):
            g = 60 if i < 8 else 40
            sets_mix[(f"synthia_a__d{i}", "lineage")] = arm_table({
                "median": 20, "released": 50, "twin": 50,
                "grouped-holdout": g, "censored-screen": g,
                "aft": g, "aft-amr": g, "linear-aft-amr": g, "amr-plus-k31-resid": g,
            })
        code, _, err, files = run([("synthia_a", sets_mix, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code, 0, err)
        c4 = find_row(files, "pairs.tsv", "lineage", "C4")
        c1 = find_row(files, "pairs.tsv", "lineage", "C1")
        self.assertEqual((c4["holm_p"], c4["holm_below_0.05"]), ("", ""))
        self.assertEqual((c4["secondary_holm_p"], c4["secondary_holm_below_0.05"]),
                         (compare.p6(Fraction(5, 1024)), "yes"))
        self.assertEqual((c1["secondary_holm_p"], c1["secondary_holm_below_0.05"]),
                         (compare.p6(Fraction(7, 32)), "no"))

        # Boundary between 0.05 and 0.10 for secondary_holm_below_0.05:
        # 10 datasets with ONLY C1 having 9 better, 1 worse -> 5 * 11/1024 = 55/1024 = 0.0537109375.
        sets_b = {}
        for i in range(10):
            g = 60 if i < 9 else 40
            sets_b[(f"synthia_a__d{i}", "lineage")] = arm_table({
                "median": g, "released": 50, "twin": 50,
                "grouped-holdout": g, "censored-screen": g, "aft": g,
            })
        code_b, _, err_b, files_b = run([("synthia_a", sets_b, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code_b, 0, err_b)
        c1_b = find_row(files_b, "pairs.tsv", "lineage", "C1")
        self.assertEqual(c1_b["secondary_holm_p"], compare.p6(Fraction(55, 1024)))
        self.assertEqual(c1_b["secondary_holm_below_0.05"], "no")

        # F8 (Fault 174): --suite all summary.txt prints deciding Holm p on lineage contrasts.
        code_a, _, err_a, files_a = run([("synthia_a", sets_mix, {})], "all")
        self.assertEqual(code_a, 0, err_a)
        c4_a = find_row(files_a, "pairs.tsv", "lineage", "C4")
        line = next(ln for ln in files_a["summary.txt"].splitlines() if ln.startswith("lineage C4 "))
        self.assertIn(f", Holm p {c4_a['holm_p']} (level 0.05)", line)
        self.assertNotIn("decides nothing", line)

    def test_f14_strict_ascii_digits_in_integer(self):
        bad_cells = ("", " 0", "0 ", "+0", "0_0", "\u0660", "\uff10", "-0")
        for cell in bad_cells:
            with self.assertRaises(compare.Stop):
                compare.integer(cell, "test")
            code, out_s, err_s, files = self._mutate_scores(
                lambda rs, v=cell: rs[0].__setitem__("folds_undefined", v)
            )
            self.assertEqual(code, 2, repr(cell))
            self.assertIn("is not a count", err_s, repr(cell))
            self.assertEqual((out_s, files), ("", []), repr(cell))

    def test_ruling87_f8_empty_folds_cell_stops_cleanly_without_traceback(self):
        with self.assertRaises(compare.Stop):
            compare.integer("", "folds")
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: rs[0].__setitem__("folds", "")
        )
        self.assertEqual(code, 2)
        self.assertTrue(err_s.startswith("stop:"), err_s)
        self.assertIn("is not a count", err_s)
        self.assertNotIn("Traceback", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_ruling87_exact_decimal_strict_ascii_on_all_four_nll_columns(self):
        self.assertEqual(compare.exact_decimal("0", "t"), Fraction(0))
        self.assertEqual(compare.exact_decimal("0.500000000", "t"), Fraction(1, 2))
        self.assertEqual(compare.exact_decimal("-0.25", "t"), Fraction(-1, 4))
        self.assertEqual(compare.exact_decimal("1e-5", "t"), Fraction(1, 100000))
        self.assertEqual(compare.exact_decimal("1.25E+2", "t"), Fraction(125))

        bad_decimals = (
            " 1.25",
            "1.25 ",
            "+1.25",
            "1_2.5",
            "\u0661" + ".25",
            "\uff11" + ".25",
            "",
            "nan",
            "inf",
            "-inf",
            "1e400",
        )
        for cell in bad_decimals:
            with self.assertRaises(compare.Stop):
                compare.exact_decimal(cell, "test")

        nll_cols = (
            "interval_nll",
            "interval_nll_exact",
            "interval_nll_atmost",
            "interval_nll_above",
        )
        for col in nll_cols:
            for cell in bad_decimals:
                code, out_s, err_s, files = self._mutate_scores(
                    lambda rs, c=col, v=cell: next(
                        r for r in rs if r["seed"] == "42" and r["arm"] == "aft"
                    ).__setitem__(c, v)
                )
                self.assertEqual(code, 2, (col, repr(cell)))
                self.assertTrue(err_s.startswith("stop:"), (col, repr(cell), err_s))
                self.assertNotIn("Traceback", err_s, (col, repr(cell)))
                self.assertEqual((out_s, files), ("", []), (col, repr(cell)))

    def test_f7_faults_165_166_170_below_ten_genome_floor_enforcement(self):
        # Base dataset with ea_above_n == 9 (< 10) on every seed and arm.
        def nine_above(seed, arm):
            return {"ea": (50, 100), "atmost": (16, 20), "above": (5, 9)}

        sets_9ab = {("synthia_a__d1", "lineage"): nine_above}

        # Fault 165: non-blank ea_above_count with ea_above_n == 9 < 10 must stop.
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "aft").__setitem__(
                "ea_above_count", "5"
            ),
            sets=sets_9ab,
        )
        self.assertEqual(code, 2)
        self.assertIn("non-blank ea_above_count with ea_above_n=9 < 10", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 166: non-blank interval_nll_above with interval_nll_above_n == 9 < 10 must stop.
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "aft").__setitem__(
                "interval_nll_above", "0.500000000"
            ),
            sets=sets_9ab,
        )
        self.assertEqual(code, 2)
        self.assertIn("non-blank interval_nll_above with interval_nll_above_n=9 < 10", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 170: dataset with very_major_n == 9 (< 10, so very_major_count is blank, folds_without_breakpoint == 0)
        # must succeed with blank very_major_rate, and beside_value must ignore counts at n < 10.
        def nine_vm(seed, arm):
            return {"ea": (50, 100), "atmost": (16, 20), "above": (14, 20),
                    "very_major": (2, 9), "major": (4, 131)}

        sets_9vm = {("synthia_a__d1", "lineage"): nine_vm}
        code, _, err_s, files = run([("synthia_a", sets_9vm, {"draw_arms": STAGE1_DRAW_ARMS})], "stage1")
        self.assertEqual(code, 0, err_s)
        _, drows = tsv(files["datasets.tsv"])
        self.assertEqual(drows[0]["aft_very_major_rate"], "")
        self.assertNotEqual(drows[0]["aft_major_rate"], "")

        # Direct unit check for Fault 170 on beside_value with a filled count at n == 9.
        fake_rows = {
            (s, "aft"): {
                "dataset": "synthia_a__d1", "split": "lineage", "seed": s, "arm": "aft",
                "unavailable": "no", "folds_undefined": "0", "folds_without_breakpoint": "0",
                "very_major_n": "9", "very_major_count": "3",
            }
            for s in compare.DRAW_SEEDS
        }
        self.assertEqual(
            compare.beside_value(fake_rows, "aft", compare.DRAW_SEEDS, "very_major_count", "very_major_n"),
            (None, None, None),
        )

    def test_f10_faults_152_154_155_156_159_160_161_162_163_164_167_count_ties(self):
        # Fault 152: antibiotic on ALL score rows differs from expect.tsv (so len(names) == 1 still passes).
        def all_wrong_ab(rs):
            for r in rs:
                r["antibiotic"] = "drug wrong"

        code, out_s, err_s, files = self._mutate_scores(all_wrong_ab)
        self.assertEqual(code, 2)
        self.assertIn("has antibiotic", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 154: folds_scored > folds (applied across all arms of seed 42 so cross-arm check passes).
        def scored_gt_folds(rs):
            for r in rs:
                if r["seed"] == "42":
                    r["folds_scored"] = "6"

        code, out_s, err_s, files = self._mutate_scores(scored_gt_folds)
        self.assertEqual(code, 2)
        self.assertIn("folds_scored=6 exceeds folds=5", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 155: folds_undefined > folds_scored.
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "aft").__setitem__(
                "folds_undefined", "6"
            )
        )
        self.assertEqual(code, 2)
        self.assertIn("folds_undefined=6 exceeds folds_scored=5", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 156: folds_without_breakpoint > folds_scored.
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "aft").__setitem__(
                "folds_without_breakpoint", "6"
            )
        )
        self.assertEqual(code, 2)
        self.assertIn("folds_without_breakpoint=6 exceeds folds_scored=5", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 159: ea_all_count outside [known_c, known_c + blank_n] when one stratum is blank (<10).
        def five_above(seed, arm):
            return {"ea": (50, 100), "atmost": (16, 20), "above": (2, 5)}

        sets_5ab = {("synthia_a__d1", "lineage"): five_above}
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "aft").__setitem__(
                "ea_all_count", "80"
            ),
            sets=sets_5ab,
        )
        self.assertEqual(code, 2)
        self.assertIn("inconsistent with strata [66, 71]", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 160: category_n != ea_all_n (all arms of seed 42 balanced on very_major_n + major_n == category_n).
        def cat_n_ne_ea(rs):
            for r in rs:
                if r["seed"] == "42":
                    r["category_n"] = "139"
                    r["major_n"] = "99"
                    r["category_count"] = str(
                        (int(r["very_major_n"]) - int(r["very_major_count"])) + (99 - int(r["major_count"]))
                    )

        code, out_s, err_s, files = self._mutate_scores(cat_n_ne_ea)
        self.assertEqual(code, 2)
        self.assertIn("category_n=139 != ea_all_n=140", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 161: very_major_n + major_n != category_n (with category_count adjusted so line 528 still passes).
        def vm_plus_m_ne_cat(rs):
            for r in rs:
                if r["seed"] == "42":
                    r["major_n"] = "99"
                    r["category_count"] = str(
                        (int(r["very_major_n"]) - int(r["very_major_count"])) + (99 - int(r["major_count"]))
                    )

        code, out_s, err_s, files = self._mutate_scores(vm_plus_m_ne_cat)
        self.assertEqual(code, 2)
        self.assertIn("very_major_n+major_n=139 != category_n=140", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 162: category_count disagrees with very_major_count and major_count.
        def bad_cat_count(rs):
            r = next(x for x in rs if x["seed"] == "42" and x["arm"] == "aft")
            r["category_count"] = str(int(r["category_count"]) - 1)

        code, out_s, err_s, files = self._mutate_scores(bad_cat_count)
        self.assertEqual(code, 2)
        self.assertIn("category_count inconsistent with very_major_count and major_count", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 163: interval_nll_exact_n != ea_exact_n.
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "aft").__setitem__(
                "interval_nll_exact_n", "99"
            )
        )
        self.assertEqual(code, 2)
        self.assertIn("interval_nll_exact_n=99 != ea_exact_n=100", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 164: non-blank NLL figure on non-probabilistic arm.
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "42" and r["arm"] == "released").__setitem__(
                "interval_nll", "0.500000000"
            )
        )
        self.assertEqual(code, 2)
        self.assertIn("non-blank interval_nll on non-probabilistic arm", err_s)
        self.assertEqual((out_s, files), ("", []))

        # Fault 167: blank category_count with folds_without_breakpoint == 0 on unread twin seed 45 median
        # (so beside_value does not read it and ONLY validate_score_row line 499 catches it!).
        code, out_s, err_s, files = self._mutate_scores(
            lambda rs: next(r for r in rs if r["seed"] == "45" and r["arm"] == "median").__setitem__(
                "category_count", ""
            )
        )
        self.assertEqual(code, 2)
        self.assertIn("blank category_count with category_n=140", err_s)
        self.assertEqual((out_s, files), ("", []))

    def test_ruling91_f7_fault_n39_trailing_dot_nll_cells_stop(self):
        # Kills rvk227d Fault N39 ((?:\.[0-9]+)? -> (?:\.[0-9]*)? at compare.py:72):
        # trailing-dot spellings "1.", "0.", "-0.", "1.e3" (and ".5") MUST stop compare.py with exit 2.
        bad_dot_cells = ("1.", "0.", "-0.", "1.e3", ".5")
        for cell in bad_dot_cells:
            with self.assertRaises(compare.Stop, msg=repr(cell)):
                compare.exact_decimal(cell, "test")

        for col in (
            "interval_nll",
            "interval_nll_exact",
            "interval_nll_atmost",
            "interval_nll_above",
        ):
            for cell in bad_dot_cells:
                code, out_s, err_s, files = self._mutate_scores(
                    lambda rs, c=col, v=cell: next(
                        r for r in rs if r["seed"] == "42" and r["arm"] == "aft"
                    ).__setitem__(c, v)
                )
                self.assertEqual(code, 2, (col, repr(cell)))
                self.assertTrue(err_s.startswith("stop:"), (col, repr(cell), err_s))
                self.assertIn("is not a finite number", err_s, (col, repr(cell)))
                self.assertNotIn("Traceback", err_s, (col, repr(cell)))
                self.assertEqual((out_s, files), ("", []), (col, repr(cell)))


if __name__ == "__main__":
    unittest.main()
