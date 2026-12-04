"""Tests for scripts/mic-aft/score.py on SYNTHETIC cohorts across all 9 arms.

Base 10-row pattern (replicated 5x in cohort_a so each fold has 10 genomes and
every censor/category stratum has >= 10 genomes: 30 Exact, 10 AtMost, 10 Above;
25 R, 25 S):

  fold  MIC        call  rel   ord  grp   cens  aft   aft_amr lin_amr resid
  0     exact 1    S     1.4    1   1.2   1.1   1.0   1.0     1.2     1.0   (resid trees=0)
  0     at most -3 S    -2.6   -3  -2.4  -2.2  -2.8  -2.7    -2.5    -2.7   (resid trees=0)
  1     exact 2    S     0.5    4   1.8   2.1   2.2   2.0     1.9     2.1   (resid trees=2)
  1     above 6    R     6.2    6   5.8   6.0   6.1   6.2     5.5     6.3   (resid trees=2)
  2     exact 4    R     2.5    4   3.6   3.9   4.0   3.8     3.7     3.8   (resid trees=0)
  2     exact 3    R     1.49   3   2.6   3.0   3.1   3.0     2.8     3.0   (resid trees=0)
  3     exact 0    S    -0.5    0   0.1  -0.2   0.0   0.2     0.1    -0.1   (resid trees=3)
  3     at most -3 S    -1.5   -3  -2.1  -2.8  -3.0  -2.9    -1.2    -3.1   (resid trees=3)
  4     exact 5    R     5.5    5   5.2   5.1   5.0   4.9     4.6     4.9   (resid trees=0)
  4     above 6    R     5.0    6   5.4   5.6   6.4   6.2     4.4     6.2   (resid trees=0)
"""

import contextlib
import decimal
import io
import json
import math
import os
import pathlib
import tempfile
import unittest
from unittest import mock

try:
    from tests.mic_aft import common
except ModuleNotFoundError:
    import common

score = common.SCORE
compare = common.load("compare")
R = common.row


def _base_rows():
    return [
        R(0, 1, "Exact", False, released=1.4, ordered=1, grouped_holdout=1.2, censored_screen=1.1,
          aft=1.0, aft_amr=1.0, linear_aft_amr=1.2, amr_plus_k31_resid=1.0),
        R(0, -3, "AtMost", False, released=-2.6, ordered=-3, grouped_holdout=-2.4, censored_screen=-2.2,
          aft=-2.8, aft_amr=-2.7, linear_aft_amr=-2.5, amr_plus_k31_resid=-2.7),
        R(1, 2, "Exact", False, released=0.5, ordered=4, grouped_holdout=1.8, censored_screen=2.1,
          aft=2.2, aft_amr=2.0, linear_aft_amr=1.9, amr_plus_k31_resid=2.1),
        R(1, 6, "Above", True, released=6.2, ordered=6, grouped_holdout=5.8, censored_screen=6.0,
          aft=6.1, aft_amr=6.2, linear_aft_amr=5.5, amr_plus_k31_resid=6.3),
        R(2, 4, "Exact", True, released=2.5, ordered=4, grouped_holdout=3.6, censored_screen=3.9,
          aft=4.0, aft_amr=3.8, linear_aft_amr=3.7, amr_plus_k31_resid=3.8),
        R(2, 3, "Exact", True, released=1.49, ordered=3, grouped_holdout=2.6, censored_screen=3.0,
          aft=3.1, aft_amr=3.0, linear_aft_amr=2.8, amr_plus_k31_resid=3.0),
        R(3, 0, "Exact", False, released=-0.5, ordered=0, grouped_holdout=0.1, censored_screen=-0.2,
          aft=0.0, aft_amr=0.2, linear_aft_amr=0.1, amr_plus_k31_resid=-0.1),
        R(3, -3, "AtMost", False, released=-1.5, ordered=-3, grouped_holdout=-2.1, censored_screen=-2.8,
          aft=-3.0, aft_amr=-2.9, linear_aft_amr=-1.2, amr_plus_k31_resid=-3.1),
        R(4, 5, "Exact", True, released=5.5, ordered=5, grouped_holdout=5.2, censored_screen=5.1,
          aft=5.0, aft_amr=4.9, linear_aft_amr=4.6, amr_plus_k31_resid=4.9),
        R(4, 6, "Above", True, released=5.0, ordered=6, grouped_holdout=5.4, censored_screen=5.6,
          aft=6.4, aft_amr=6.2, linear_aft_amr=4.4, amr_plus_k31_resid=6.2),
    ]


def cohort_a():
    """50-row SYNTHETIC cohort (5 folds x 10 genomes; 30 Exact, 10 AtMost, 10 Above; 25 R, 25 S)."""
    return [dict(r) for _ in range(5) for r in _base_rows()]


def run(entries, probe=None, preseed_stale=False, report_n_mic=None,
        report_fingerprint=common.DEFAULT_FP, report_eval_config=None):
    """Run score.main on a SYNTHETIC fixture: (code, checks, scores_or_None, folds_or_None)."""
    with tempfile.TemporaryDirectory() as tmp:
        expect, results, release = common.write_run(
            tmp,
            entries,
            fingerprint=report_fingerprint,
            report_n_mic=report_n_mic,
            report_eval_config=report_eval_config,
        )
        out = os.path.join(tmp, "out")
        if preseed_stale:
            os.makedirs(out, exist_ok=True)
            for name in ("scores.tsv", "folds.tsv"):
                with open(os.path.join(out, name), "w", encoding="utf-8") as f:
                    f.write("stale\n")
        args = [str(expect), str(results), str(release), out]
        if probe is not None:
            pdir = os.path.join(tmp, "probe")
            os.makedirs(pdir)
            for name, doc in probe.items():
                with open(os.path.join(pdir, name), "w", encoding="utf-8") as f:
                    json.dump(doc, f)
            args.append(pdir)
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            code = score.main(args)
        cp = os.path.join(out, "checks.tsv")
        checks = common.read_tsv(cp)[1] if os.path.exists(cp) else None
        sp = os.path.join(out, "scores.tsv")
        fp = os.path.join(out, "folds.tsv")
        scores = common.read_tsv(sp) if os.path.exists(sp) else None
        folds = common.read_tsv(fp) if os.path.exists(fp) else None
        return code, checks, scores, folds


def by_arm(scores):
    _, rows = scores
    return {r["arm"]: r for r in rows}


class AftIntervalNllParity(unittest.TestCase):
    @staticmethod
    def _analytic_nll(f, v, censor, sigma):
        """80-digit arbitrary-precision analytic oracle for -ln P(Y* in I)."""
        with decimal.localcontext() as ctx:
            ctx.prec = 80
            df = decimal.Decimal(str(f))
            dv = decimal.Decimal(str(v))
            ds = decimal.Decimal(str(sigma))
            half = decimal.Decimal("0.5")
            one = decimal.Decimal(1)
            a = (dv - half - df) / ds
            b = (dv + half - df) / ds
            if censor == "AtMost":
                if b >= 0:
                    return float((one + (-b).exp()).ln())
                return float(-b + (one + b.exp()).ln())
            if censor == "Above":
                if b <= 0:
                    return float((one + b.exp()).ln())
                return float(b + (one + (-b).exp()).ln())
            if censor == "Exact":
                fb = one / (one + (-b).exp()) if b >= 0 else b.exp() / (one + b.exp())
                fa = one / (one + (-a).exp()) if a >= 0 else a.exp() / (one + a.exp())
                if fb - fa > 0:
                    return float(-(fb - fa).ln())
                inv = one / ds
                sp_a = a + (one + (-a).exp()).ln() if a > 0 else (one + a.exp()).ln()
                sp_nb = -b + (one + b.exp()).ln() if -b > 0 else (one + (-b).exp()).ln()
                return float(sp_a + sp_nb - (one - (-inv).exp()).ln())
            raise ValueError(censor)

    def test_matches_direct_analytic_logistic_cdf_across_censors_and_sigmas(self):
        for sigma in (0.25, 0.5, 1.0, 1.5, 4.0, 12.0):
            for v in (-4, 0, 3, 7):
                for f in (v - 3.2, v - 0.5, v + 0.0, v + 0.4, v + 2.7):
                    for censor in ("Exact", "AtMost", "Above"):
                        got = score.aft_interval_nll(f, v, censor, sigma)
                        want = self._analytic_nll(f, v, censor, sigma)
                        self.assertAlmostEqual(got, want, places=12, msg=(sigma, v, f, censor))

    def test_extreme_tails_stay_finite_and_match_asymptotics(self):
        for sigma in (0.1, 0.5, 1.0, 1.5, 5.0, 50.0):
            inv = 1.0 / sigma
            exact_const = -math.log(-math.expm1(-inv))
            for f in (-50.0, 50.0, -500.0, 500.0):
                for censor in ("Exact", "AtMost", "Above"):
                    val = score.aft_interval_nll(f, 0.0, censor, sigma)
                    self.assertTrue(math.isfinite(val), (sigma, f, censor))
                    self.assertGreaterEqual(val, 0.0, (sigma, f, censor))
                    oracle = self._analytic_nll(f, 0.0, censor, sigma)
                    self.assertAlmostEqual(val, oracle, places=10, msg=(sigma, f, censor))
            self.assertAlmostEqual(
                score.aft_interval_nll(50.0, 0.0, "Exact", sigma),
                score.aft_interval_nll(-50.0, 0.0, "Exact", sigma),
                places=12,
            )
            self.assertAlmostEqual(
                score.aft_interval_nll(50.5, 0.0, "AtMost", sigma),
                score.aft_interval_nll(-49.5, 0.0, "Above", sigma),
                places=12,
            )
            self.assertLess(score.aft_interval_nll(-500.0, 0.0, "AtMost", 0.5), 1e-12)
            self.assertLess(score.aft_interval_nll(500.0, 0.0, "Above", 0.5), 1e-12)
            center = score.aft_interval_nll(0.0, 0.0, "Exact", sigma)
            self.assertAlmostEqual(center, 2.0 * score.softplus(-0.5 * inv) + exact_const, places=12)

    def test_invalid_inputs_raise(self):
        for bad in (
            (float("nan"), 0.0, "Exact", 1.0),
            (0.0, 0.0, "Exact", 0.0),
            (0.0, 0.0, "Exact", -1.0),
            (0.0, 0.0, "Exact", float("inf")),
            (0.0, 0.0, "Unknown", 1.0),
        ):
            with self.assertRaises(ValueError):
                score.aft_interval_nll(*bad)


class AllNineArmsEndToEnd(unittest.TestCase):
    def test_all_nine_arms_score_and_fold_breakdown(self):
        doc = common.result(
            cohort_a(),
            holdout_fallbacks=(None, "few_groups_fallback_copy_groups", None, None, None),
        )
        code, checks, scores, folds = run([(common.expect_row(), doc)])
        self.assertEqual(code, 0)
        self.assertEqual(checks[0]["ok"], "yes")
        self.assertEqual(checks[0]["zero_tree_check"], "ok")
        self.assertEqual(checks[0]["nll_check"], "ok")
        self.assertEqual(checks[0]["program_check"], "ok")

        head, srows = scores
        self.assertEqual(head, score.SCORE_COLUMNS)
        self.assertEqual([r["arm"] for r in srows], score.ARMS)
        arm = by_arm(scores)

        # Released (5x base pattern):
        # Exact (30): 25/30; AtMost (10): 10/10; Above (10): 5/10; All (50): 40/50.
        self.assertEqual(
            (arm["released"]["ea_exact_count"], arm["released"]["ea_exact_n"],
             arm["released"]["ea_atmost_count"], arm["released"]["ea_atmost_n"],
             arm["released"]["ea_above_count"], arm["released"]["ea_above_n"],
             arm["released"]["ea_all_count"], arm["released"]["ea_all_n"]),
            ("25", "30", "10", "10", "5", "10", "40", "50"),
        )
        self.assertEqual(arm["released"]["unavailable"], "no")
        self.assertEqual(arm["released"]["antibiotic"], "drug a")

        # Non-probabilistic arms have blank NLL columns.
        for non_prob in ("released", "ordered", "median", "grouped-holdout", "censored-screen"):
            for col in ("interval_nll", "interval_nll_n", "interval_nll_exact",
                        "interval_nll_atmost", "interval_nll_above"):
                self.assertEqual(arm[non_prob][col], "", (non_prob, col))

        # linear-aft-amr (5x): Exact 30/30, AtMost 5/10, Above 5/10, All 40/50.
        self.assertEqual(
            (arm["linear-aft-amr"]["ea_exact_count"], arm["linear-aft-amr"]["ea_atmost_count"],
             arm["linear-aft-amr"]["ea_above_count"], arm["linear-aft-amr"]["ea_all_count"]),
            ("30", "5", "5", "40"),
        )

        # Probabilistic arms record exact recomputed NLL pooled over test rows overall and by censor.
        for prob in ("aft", "aft-amr", "linear-aft-amr", "amr-plus-k31-resid"):
            spec = score.ARM_BY_NAME[prob]
            nlls = [
                score.aft_interval_nll(r[spec.json_key], r["log2"], r["censor"],
                                       doc["folds"][r["fold"]][spec.fold_key]["sigma"])
                for r in doc["tested"]
            ]
            exact_nlls = [v for r, v in zip(doc["tested"], nlls) if r["censor"] == "Exact"]
            atmost_nlls = [v for r, v in zip(doc["tested"], nlls) if r["censor"] == "AtMost"]
            above_nlls = [v for r, v in zip(doc["tested"], nlls) if r["censor"] == "Above"]
            self.assertEqual(arm[prob]["interval_nll"], f"{sum(nlls) / len(nlls):.9f}")
            self.assertEqual(arm[prob]["interval_nll_n"], "50")
            self.assertEqual(arm[prob]["interval_nll_exact"], f"{sum(exact_nlls) / len(exact_nlls):.9f}")
            self.assertEqual(arm[prob]["interval_nll_exact_n"], "30")
            self.assertEqual(arm[prob]["interval_nll_atmost"], f"{sum(atmost_nlls) / len(atmost_nlls):.9f}")
            self.assertEqual(arm[prob]["interval_nll_atmost_n"], "10")
            self.assertEqual(arm[prob]["interval_nll_above"], f"{sum(above_nlls) / len(above_nlls):.9f}")
            self.assertEqual(arm[prob]["interval_nll_above_n"], "10")

        # folds.tsv has 5 folds * 9 arms = 45 rows, ZERO censor-stratum columns, and exact fold metadata.
        fhead, frows = folds
        self.assertEqual(fhead, score.FOLD_COLUMNS)
        for banned in ("test_exact", "test_atmost", "test_above", "ea_exact_count", "ea_exact_n"):
            self.assertNotIn(banned, fhead)
        self.assertEqual(len(frows), 5 * 9)
        by_fa = {(int(r["fold"]), r["arm"]): r for r in frows}
        self.assertEqual(by_fa[(0, "released")]["trees"], "7")
        self.assertEqual(by_fa[(0, "released")]["sigma"], "")
        self.assertEqual(by_fa[(0, "released")]["unavailable"], "no")
        self.assertEqual(by_fa[(0, "released")]["test_mic"], "10")
        self.assertEqual(by_fa[(0, "released")]["ea_all_count"], "10")
        self.assertEqual(by_fa[(0, "released")]["ea_all"], "1.000000")
        self.assertEqual(by_fa[(1, "grouped-holdout")]["holdout_fallback"],
                         "few_groups_fallback_copy_groups")
        self.assertEqual(by_fa[(1, "grouped-holdout")]["holdout_unit"], "lineage")
        self.assertEqual(by_fa[(2, "linear-aft-amr")]["lambda"], "1")
        self.assertEqual(by_fa[(4, "linear-aft-amr")]["lambda"], "0.01")
        self.assertEqual(by_fa[(0, "amr-plus-k31-resid")]["residual_trees"], "0")
        self.assertEqual(by_fa[(1, "amr-plus-k31-resid")]["residual_trees"], "2")
        self.assertEqual(by_fa[(0, "amr-plus-k31-resid")]["interval_nll"], by_fa[(0, "aft-amr")]["interval_nll"])
        self.assertNotEqual(by_fa[(0, "amr-plus-k31-resid")]["interval_nll"], "")

        # Outputs hold aggregates only: no genome IDs, sequences, or gene names.
        for col in head + fhead:
            self.assertNotIn(col, {"genome", "genome_id", "sequence", "gene", "element", "tested"})


class ZeroTreeCheck(unittest.TestCase):
    def test_zero_tree_passes_when_exact_and_fails_on_1e9_perturbation(self):
        doc = common.result(cohort_a(), residual_trees=(0, 2, 0, 3, 0))
        code, checks, scores, folds = run([(common.expect_row(), doc)])
        self.assertEqual((code, checks[0]["zero_tree_check"], checks[0]["ok"]), (0, "ok", "yes"))
        self.assertIsNotNone(scores)
        self.assertIsNotNone(folds)

        bad = common.result(cohort_a(), residual_trees=(0, 2, 0, 3, 0))
        bad["tested"][0]["amr_plus_k31_resid"] += 1e-9
        sigma0 = bad["folds"][0]["amr_plus_k31_resid"]["sigma"]
        mine0 = [r for r in bad["tested"] if r["fold"] == 0]
        bad["folds"][0]["amr_plus_k31_resid"]["test_nll"] = (
            sum(score.aft_interval_nll(r["amr_plus_k31_resid"], r["log2"], r["censor"], sigma0) for r in mine0)
            / len(mine0)
        )
        code, checks, scores, folds = run([(common.expect_row(), bad)], preseed_stale=True)
        self.assertEqual(code, 1)
        self.assertEqual(checks[0]["nll_check"], "ok")
        self.assertEqual(checks[0]["zero_tree_check"], "differs")
        self.assertEqual(checks[0]["ok"], "no")
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_zero_tree_fails_on_unfrozen_sigma_or_wrong_base_arm(self):
        bad_sigma = common.result(
            cohort_a(),
            sigmas={
                "aft-amr": (1.0, 0.5, 1.5, 1.0, 0.5),
                "amr-plus-k31-resid": (1.0, 1.0, 1.5, 1.0, 0.5),
            },
            residual_trees=(0, 2, 0, 3, 0),
        )
        code, checks, scores, folds = run([(common.expect_row(), bad_sigma)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["zero_tree_check"]), (1, "ok", "differs"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

        bad_base = common.result(cohort_a())
        bad_base["folds"][1]["amr_plus_k31_resid"]["base_arm"] = "aft"
        code, checks, scores, _ = run([(common.expect_row(), bad_base)])
        self.assertEqual((code, checks[0]["zero_tree_check"]), (1, "differs"))
        self.assertIsNone(scores)

    def test_zero_tree_rejects_signed_zero_and_one_ulp_difference(self):
        rows = cohort_a()
        rows[0]["aft_amr"] = 0.0
        rows[0]["amr_plus_k31_resid"] = 0.0
        bad_neg_zero = common.result(rows, residual_trees=(0, 2, 0, 3, 0))
        bad_neg_zero["tested"][0]["amr_plus_k31_resid"] = -0.0
        code, checks, scores, folds = run([(common.expect_row(), bad_neg_zero)], preseed_stale=True)
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["zero_tree_check"], checks[0]["ok"]),
                         (1, "ok", "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

        bad_ulp = common.result(cohort_a(), residual_trees=(0, 2, 0, 3, 0))
        bad_ulp["tested"][0]["amr_plus_k31_resid"] = math.nextafter(
            bad_ulp["tested"][0]["aft_amr"], math.inf
        )
        code, checks, scores, folds = run([(common.expect_row(), bad_ulp)], preseed_stale=True)
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["zero_tree_check"], checks[0]["ok"]),
                         (1, "ok", "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_zero_tree_rejects_mismatched_base_trees_and_val_nlls(self):
        bad_bt = common.result(cohort_a())
        bad_bt["folds"][1]["amr_plus_k31_resid"]["base_trees"] += 1
        code, checks, scores, _ = run([(common.expect_row(), bad_bt)])
        self.assertEqual((code, checks[0]["zero_tree_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        bad_bvn = common.result(cohort_a())
        bad_bvn["folds"][1]["amr_plus_k31_resid"]["base_val_nll"] = math.nextafter(0.85, math.inf)
        code, checks, scores, _ = run([(common.expect_row(), bad_bvn)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["zero_tree_check"]), (1, "ok", "differs"))
        self.assertIsNone(scores)

        bad_rvn = common.result(cohort_a(), residual_trees=(0, 2, 0, 3, 0))
        bad_rvn["folds"][0]["amr_plus_k31_resid"]["val_nll"] = 0.84
        code, checks, scores, _ = run([(common.expect_row(), bad_rvn)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["zero_tree_check"]), (1, "ok", "differs"))
        self.assertIsNone(scores)

    def test_zero_tree_kills_f25_fault57_aft_amr_unavailable_while_resid_available(self):
        # Case A: aft-amr marked unavailable with fold dicts omitted.
        doc = common.result(cohort_a(), arm_unavailable={"aft-amr": "fold 0 failed"})
        code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
        self.assertEqual((code, checks[0]["predictions"], checks[0]["nll_check"],
                          checks[0]["zero_tree_check"], checks[0]["ok"]),
                         (1, "whole", "ok", "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

        # Case B (kills Fault 57 specifically): aft-amr is marked unavailable with None predictions,
        # residual_trees are all > 0, and fold["aft_amr"] dicts STILL carry matching sigma/trees/val_nll,
        # so ONLY `has_aft_amr and arm_unavailable(result, "aft-amr")` catches it.
        doc_with_folds = common.result(cohort_a(), residual_trees=(1, 2, 1, 3, 1))
        doc_with_folds["aft_amr_unavailable"] = "fold 0 failed"
        for r in doc_with_folds["tested"]:
            r.pop("aft_amr", None)
        code, checks, scores, folds = run([(common.expect_row(), doc_with_folds)], preseed_stale=True)
        self.assertEqual((code, checks[0]["predictions"], checks[0]["nll_check"],
                          checks[0]["zero_tree_check"], checks[0]["ok"]),
                         (1, "whole", "ok", "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_zero_tree_not_applicable_without_residual_arm(self):
        arms = ("released", "grouped-holdout", "censored-screen", "aft")
        doc = common.result(cohort_a(), arms=arms)
        exp = common.expect_row(arms=",".join(arms))
        code, checks, scores, _ = run([(exp, doc)])
        self.assertEqual((code, checks[0]["zero_tree_check"], checks[0]["program_check"]),
                         (0, "not applicable", "not applicable"))
        self.assertIsNotNone(scores)


class NllAndProgramChecks(unittest.TestCase):
    def test_nll_check_fails_closed_when_test_nll_tampered_by_1e6(self):
        for arm in ("aft", "aft-amr", "linear-aft-amr", "amr-plus-k31-resid"):
            fold_key = score.ARM_BY_NAME[arm].fold_key
            doc = common.result(cohort_a())
            doc["folds"][2][fold_key]["test_nll"] += 1e-6
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual(code, 1, arm)
            self.assertEqual(checks[0]["nll_check"], "differs", arm)
            self.assertEqual(checks[0]["ok"], "no", arm)
            self.assertIsNone(scores, arm)
            self.assertIsNone(folds, arm)

    def test_nll_check_rejects_null_missing_negative_val_nll_base_val_nll_and_bad_lambda(self):
        for label, mutate in [
            ("val_nll_null", lambda d: d["folds"][0]["aft"].__setitem__("val_nll", None)),
            ("val_nll_missing", lambda d: d["folds"][0]["aft"].pop("val_nll")),
            ("val_nll_neg", lambda d: d["folds"][0]["aft"].__setitem__("val_nll", -0.01)),
            ("lambda_missing", lambda d: d["folds"][0]["linear_aft_amr"].pop("lambda")),
            ("lambda_null", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", None)),
            ("lambda_nan", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", float("nan"))),
            ("lambda_zero", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", 0.0)),
            ("lambda_neg", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", -0.1)),
            ("base_val_nll_null", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("base_val_nll", None)),
            ("base_val_nll_missing", lambda d: d["folds"][0]["amr_plus_k31_resid"].pop("base_val_nll")),
            ("base_val_nll_neg", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("base_val_nll", -1e-6)),
        ]:
            doc = common.result(cohort_a())
            mutate(doc)
            self.assertEqual(score.nll_check(doc), "differs", label)
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["nll_check"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

    def test_program_check_requires_all_four_counts_and_rejects_extra_keys(self):
        for key in score.PROGRAM_REQUIRED_COUNTS:
            doc = common.result(cohort_a())
            del doc["program_inputs"][key]
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["program_check"], checks[0]["ok"]), (1, "differs", "no"), key)
            self.assertIsNone(scores, key)
            self.assertIsNone(folds, key)

        doc_extra = common.result(cohort_a())
        doc_extra["program_inputs"]["leaked_gene_names"] = ["SYNTHETIC"]
        code, checks, scores, folds = run([(common.expect_row(), doc_extra)], preseed_stale=True)
        self.assertEqual((code, checks[0]["program_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_program_check_takes_the_version_as_a_digest_and_never_as_text(self):
        # grm writes program_inputs.catalog_version_sha256, the SHA-256 of the version text with
        # outer white space trimmed, and no key when no version was typed. The digest of SYNTHETIC
        # text below is made here.
        self.assertIn("catalog_version_sha256", score.PROGRAM_ALLOWED_KEYS)
        self.assertNotIn("catalog_version", score.PROGRAM_ALLOWED_KEYS)
        base = common.result(cohort_a())
        self.assertEqual(base["program_inputs"]["catalog_version_sha256"], common.VALID_VERSION_SHA)
        absent = common.result(cohort_a())
        del absent["program_inputs"]["catalog_version_sha256"]
        for label, doc in (("digest", base), ("no version typed", absent)):
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["program_check"], checks[0]["ok"]), (0, "ok", "yes"), label)
            self.assertIsNotNone(scores, label)
            self.assertIsNotNone(folds, label)

        digest = common.VALID_VERSION_SHA
        bad_values = [
            ("text", "SYNTHETIC 2026.1"),
            ("uppercase", digest.upper()),
            ("short", digest[:63]),
            ("long", digest + "b"),
            ("not_hex", "g" * 64),
            ("trailing_newline", digest + "\n"),
            ("leading_space", " " + digest[:63]),
            ("empty", ""),
            ("null", None),
            ("number", 7),
            ("number_of_64_digits", int("1" * 64)),
            ("true", True),
            ("list", [digest]),
        ]
        cases = []
        for label, value in bad_values:
            doc = common.result(cohort_a())
            doc["program_inputs"]["catalog_version_sha256"] = value
            cases.append((label, doc))
        old_key = common.result(cohort_a())
        del old_key["program_inputs"]["catalog_version_sha256"]
        old_key["program_inputs"]["catalog_version"] = "SYNTHETIC 2026.1"
        cases.append(("old_key_text", old_key))
        old_key_digest = common.result(cohort_a())
        del old_key_digest["program_inputs"]["catalog_version_sha256"]
        old_key_digest["program_inputs"]["catalog_version"] = digest
        cases.append(("old_key_digest", old_key_digest))
        both = common.result(cohort_a())
        both["program_inputs"]["catalog_version"] = "SYNTHETIC 2026.1"
        cases.append(("both_keys", both))
        for label, doc in cases:
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["program_check"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

    def test_nll_check_not_applicable_when_only_non_probabilistic_arms(self):
        arms = ("released", "ordered", "grouped-holdout", "censored-screen")
        doc = common.result(cohort_a(), arms=arms)
        exp = common.expect_row(arms=",".join(arms))
        code, checks, scores, _ = run([(exp, doc)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["ok"]), (0, "not applicable", "yes"))
        self.assertIsNotNone(scores)

    def test_program_check_rejects_missing_malformed_sha_bad_count_or_bad_column_rows(self):
        cases = []
        cases.append(("missing", common.result(cohort_a(), prog_inputs=None)))
        doc_up = common.result(cohort_a())
        doc_up["program_inputs"]["tables_sha256"] = "A" * 64
        cases.append(("uppercase_sha", doc_up))
        doc_short = common.result(cohort_a())
        doc_short["program_inputs"]["tables_sha256"] = "a" * 63
        cases.append(("short_sha", doc_short))
        doc_cnt = common.result(cohort_a())
        doc_cnt["program_inputs"]["tables_read"] = doc_cnt["samples"] - 1
        cases.append(("count_mismatch", doc_cnt))
        doc_col = common.result(cohort_a())
        doc_col["program_inputs"]["column"] = "gene"
        cases.append(("bad_column", doc_col))
        doc_rows = common.result(cohort_a())
        doc_rows["program_inputs"]["rows"] = "stress"
        cases.append(("bad_rows", doc_rows))

        for label, doc in cases:
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual(code, 1, label)
            self.assertEqual(checks[0]["program_check"], "differs", label)
            self.assertEqual(checks[0]["ok"], "no", label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

    def test_missing_file_returns_exit_2_and_clears_stale_outputs(self):
        entries = [
            (common.expect_row(seed=42, plan="lineage-s42"), common.result(cohort_a(), seed=42)),
            (common.expect_row(seed=43, plan="lineage-s43"), None),
        ]
        code, checks, scores, folds = run(entries, preseed_stale=True)
        self.assertEqual(code, 2)
        self.assertEqual([c["exists"] for c in checks], ["yes", "no"])
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_probe_anchor_and_study_fold_breakdown(self):
        arms = ("released", "grouped-holdout", "censored-screen", "aft")
        arms_str = ",".join(arms)
        exp42 = common.expect_row(seed=42, plan="lineage-s42", arms=arms_str)
        exp43 = common.expect_row(seed=43, plan="lineage-s43", arms=arms_str)
        exp_st = common.expect_row(split="study", plan="study-whole", seed=42, arms=arms_str)
        s42 = common.result(cohort_a(), seed=42, arms=arms, fingerprint="beef00000000002a")
        s43 = common.result(cohort_a(), seed=43, arms=arms)
        st = common.result(
            cohort_a(),
            seed=42,
            arms=arms,
            fingerprint="beef00000000002a",
            plan={"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": common.VALID_SHA},
        )
        probe_doc = common.result(cohort_a(), seed=42, arms=arms, fingerprint=common.DEFAULT_FP)
        probe_doc["seconds"] = 7.7
        code, checks, scores, folds = run(
            [(exp42, s42), (exp43, s43), (exp_st, st)],
            probe={"synthia_coli__drug_a.lineage-s42.mic.json": probe_doc},
        )
        self.assertEqual(code, 0)
        self.assertEqual(
            [c["fingerprint"] for c in checks],
            ["equal with the release's breakpoint", "seed 43, cohort as at 42",
             "equal with the release's breakpoint"],
        )
        study_folds = [r for r in folds[1] if r["split"] == "study" and r["arm"] == "aft"]
        self.assertEqual(len(study_folds), 5)
        self.assertEqual({r["holdout_unit"] for r in study_folds}, {"study"})

    def test_unavailable_arm_writes_yes_leaves_metrics_blank_and_counts_folds(self):
        doc = common.result(
            cohort_a(),
            arm_unavailable={"amr-plus-k31-resid": "fold 2 failed"},
        )
        code, checks, scores, folds = run([(common.expect_row(), doc)])
        self.assertEqual(code, 0)
        self.assertEqual(checks[0]["zero_tree_check"], "not applicable")
        arm = by_arm(scores)
        self.assertEqual(arm["amr-plus-k31-resid"]["unavailable"], "yes")
        self.assertEqual(arm["aft-amr"]["unavailable"], "no")
        self.assertEqual(arm["amr-plus-k31-resid"]["ea_exact"], "")
        self.assertEqual(arm["amr-plus-k31-resid"]["interval_nll"], "")
        self.assertEqual(arm["amr-plus-k31-resid"]["folds_undefined"], "5")
        self.assertEqual(arm["aft-amr"]["ea_exact_count"], "30")
        resid_folds = [r for r in folds[1] if r["arm"] == "amr-plus-k31-resid"]
        self.assertEqual({r["unavailable"] for r in resid_folds}, {"yes"})

    def test_rround_half_away_from_zero_and_median_leak_rejection(self):
        self.assertEqual(
            [score.rround(v) for v in (2.5, -2.5, 0.5, -0.5, 1.49, -1.5)],
            [3, -3, 1, -1, 1, -2],
        )
        bad = common.result(cohort_a())
        for f in bad["folds"]:
            f["median"] = 2
        for r in bad["tested"]:
            r["median"] = 2
        code, checks, scores, folds = run([(common.expect_row(), bad)])
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_nonfinite_prediction_and_nonpositive_sigma_fail_closed(self):
        bad_sig = common.result(cohort_a())
        bad_sig["folds"][0]["aft"]["sigma"] = 0.0
        code, checks, scores, folds = run([(common.expect_row(), bad_sig)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

        bad_pred = common.result(cohort_a())
        bad_pred["tested"][0]["aft"] = float("nan")
        code, checks, scores, folds = run([(common.expect_row(), bad_pred)])
        self.assertEqual((code, checks[0]["predictions"], checks[0]["nll_check"], checks[0]["ok"]),
                         (1, "partial", "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)


class StrictTypesAndContainers(unittest.TestCase):
    def test_bool_masquerading_as_int_or_float_rejected_everywhere(self):
        cases = [
            ("pred_released_bool", "predictions", lambda d: d["tested"][0].__setitem__("released", True)),
            ("pred_ordered_bool", "predictions", lambda d: d["tested"][0].__setitem__("ordered", True)),
            ("pred_aft_bool", "predictions", lambda d: d["tested"][0].__setitem__("aft", True)),
            ("pred_median_bool", "predictions",
             lambda d: next(r for r in d["tested"] if r["fold"] == 2).__setitem__("median", True)),
            ("sigma_bool", "nll_check", lambda d: d["folds"][0]["aft_amr"].__setitem__("sigma", True)),
            ("test_exact_bool", "fold_counts", lambda d: d["folds"][0].__setitem__("test_exact", True)),
            ("test_resistant_bool", "fold_counts", lambda d: d["folds"][0].__setitem__("test_resistant", False)),
            ("fold_median_bool", "median_check", lambda d: d["folds"][2].__setitem__("median", True)),
            ("r_above_bool", "fold_counts", lambda d: d["folds"][0]["breakpoint"].__setitem__("r_above", True)),
            ("breakpoint_empty_dict", "fold_counts", lambda d: d["folds"][0].__setitem__("breakpoint", {})),
            ("released_trees_bool", "fold_counts", lambda d: d["folds"][0].__setitem__("released_trees", True)),
            ("grouped_trees_bool", "fold_counts", lambda d: d["folds"][0]["grouped_holdout"].__setitem__("trees", True)),
            ("resid_trees_bool", "fold_counts", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("residual_trees", False)),
            ("holdout_groups_bool", "fold_counts", lambda d: d["folds"][0]["aft"]["holdout"].__setitem__("groups", True)),
            ("program_collapsed_bool", "program_check",
             lambda d: d["program_inputs"].__setitem__("program_names_collapsed", True)),
            ("tables_read_bool", "program_check", lambda d: (
                d.__setitem__("samples", 1),
                d["program_inputs"].__setitem__("tables_read", True),
            )),
            ("plan_seed_bool", "plan_and_arms", lambda d: d["plan"].__setitem__("seed", True)),
        ]
        for label, check_col, mutate in cases:
            doc = common.result(cohort_a(), r_above=(1, 2, 2, 2, 2))
            mutate(doc)
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual(code, 1, label)
            self.assertEqual(checks[0]["ok"], "no", label)
            self.assertNotIn(checks[0][check_col], ("ok", "equal", "whole"), (label, checks[0][check_col]))
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

        tiny = [
            R(0, 1, "Exact", False, released=1.0, ordered=1, grouped_holdout=1.0, censored_screen=1.0,
              aft=1.0, aft_amr=1.0, linear_aft_amr=1.0, amr_plus_k31_resid=1.0),
            R(1, 2, "Exact", True, released=2.0, ordered=2, grouped_holdout=2.0, censored_screen=2.0,
              aft=2.0, aft_amr=2.0, linear_aft_amr=2.0, amr_plus_k31_resid=2.0),
        ]
        for field in ("train_exact", "train_mic"):
            doc = common.result(tiny, folds=2, r_above=(1, 1), residual_trees=(0, 0),
                                sigmas={"aft": (1.0, 1.0), "aft-amr": (1.0, 1.0),
                                        "linear-aft-amr": (1.0, 1.0), "amr-plus-k31-resid": (1.0, 1.0)},
                                lambdas=(0.1, 0.1))
            doc["folds"][0][field] = True
            code, checks, scores, _ = run([(common.expect_row(), doc)])
            self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"), field)
            self.assertIsNone(scores, field)

    def test_malformed_containers_and_huge_integers_fail_closed_into_checks_tsv(self):
        cases = [
            ("top_level_list", []),
            ("eval_config_list", lambda d: d.__setitem__("eval_config", [])),
            ("plan_list", lambda d: d.__setitem__("plan", [])),
            ("arms_unhashable", lambda d: d.__setitem__("arms", [{}])),
            ("folds_str", lambda d: d.__setitem__("folds", "bad")),
            ("tested_non_dict", lambda d: d.__setitem__("tested", [123])),
            ("program_inputs_list", lambda d: d.__setitem__("program_inputs", [])),
            ("huge_int_pred", lambda d: d["tested"][0].__setitem__("aft", 10 ** 400)),
            ("huge_int_sigma", lambda d: d["folds"][0]["aft"].__setitem__("sigma", 10 ** 400)),
        ]
        self.assertFalse(score.is_finite_number(10 ** 400))
        for label, spec in cases:
            if callable(spec):
                doc = common.result(cohort_a())
                spec(doc)
            else:
                doc = spec
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["ok"]), (1, "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

    def test_empty_input_fingerprint_rejected(self):
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")
        s42_ok = common.result(cohort_a(), seed=42)
        s43_empty = common.result(cohort_a(), seed=43, fingerprint="")
        code, checks, scores, _ = run([(exp42, s42_ok), (exp43, s43_empty)])
        self.assertEqual((code, checks[1]["fingerprint"], checks[1]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        s42_empty = common.result(cohort_a(), seed=42, fingerprint="")
        probe_doc = common.result(cohort_a(), seed=42, fingerprint=common.DEFAULT_FP)
        code, checks, scores, _ = run(
            [(exp42, s42_empty)],
            probe={"synthia_coli__drug_a.lineage-s42.mic.json": probe_doc},
        )
        self.assertEqual((code, checks[0]["fingerprint"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_median_check_impossibility_guards(self):
        doc_bool = common.result(cohort_a())
        doc_bool["n_mic"] = False
        code, checks, scores, _ = run([(common.expect_row(), doc_bool)])
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        doc_gt = common.result(cohort_a())
        doc_gt["n_mic"] = 5
        code, checks, scores, _ = run([(common.expect_row(), doc_gt)])
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        doc_empty = common.result(cohort_a())
        doc_empty["folds"] = []
        doc_empty["tested"] = []
        code, checks, scores, _ = run([(common.expect_row(), doc_empty)])
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)


class Ruling79HygieneAndFailClosed(unittest.TestCase):
    def test_finding1_zero_free_text_leaks_across_all_outputs_and_closed_allowlists(self):
        fake_id = "SYNTH" + "_ID_" + "0000017" + "." + "1"
        fake_gene = "zqx" + "Synth" + "Gene7"
        tag = f"{fake_id} {fake_gene}"

        def fresh_doc(dataset, seed, arms):
            doc = common.result(cohort_a(), dataset=dataset, seed=seed, arms=arms)
            for key in score.REQUIRED_UNAVAILABLE_KEYS:
                doc.setdefault(key, None)
            return doc

        base = fresh_doc("synthia_coli__drug_probe", 42, common.ALL_FITTABLE_ARMS)
        (folds_list_key,) = (
            k for k, v in base.items()
            if isinstance(v, list) and v and isinstance(v[0], dict)
            and set(score.FOLD_REQUIRED_KEYS).issubset(v[0])
        )
        (tested_list_key,) = (
            k for k, v in base.items()
            if isinstance(v, list) and v and isinstance(v[0], dict)
            and set(score.TESTED_REQUIRED_KEYS).issubset(v[0])
        )
        nested_schemas = (
            (score.SCREEN_REQUIRED_KEYS, score.SCREEN_ALLOWED_KEYS),
            (score.HOLDOUT_REQUIRED_KEYS, score.HOLDOUT_ALLOWED_KEYS),
        )
        nested_prototypes = (
            {k: 0 for k in score.SCREEN_REQUIRED_KEYS},
            {},
        )

        def accepts_fold_mutation(doc):
            return (
                score.fold_counts_equal(doc)
                and score.nll_check(doc) != "differs"
                and score.zero_tree_check(doc) != "differs"
            )

        def apply_path(doc, segs, value, create_missing):
            def walk(node, rem, proto):
                if isinstance(node, list):
                    changed = False
                    for item in node:
                        if walk(item, rem, proto):
                            changed = True
                    return changed
                if not isinstance(node, dict):
                    return False
                head = rem[0]
                if len(rem) == 1:
                    node[head] = value
                    return True
                child = node.get(head)
                if not isinstance(child, (dict, list)):
                    if not create_missing:
                        return False
                    child = dict(proto)
                    node[head] = child
                return walk(child, rem[1:], proto)

            for proto in nested_prototypes:
                trial = json.loads(json.dumps(doc))
                if walk(trial, segs, proto) and accepts_fold_mutation(trial):
                    return trial, True
            trial = json.loads(json.dumps(doc))
            changed = walk(trial, segs, {})
            return trial, changed

        # Derive every free-text target dynamically from score.py's exported allowlists
        # with zero name filters, zero typed path pieces, and zero hardcoded counts.
        derived_paths = set()
        for path_str in score.FREE_TEXT_RESULT_PATHS:
            derived_paths.add(tuple(path_str.split(".")))
        for key in (*score.REQUIRED_UNAVAILABLE_KEYS, *score.OPTIONAL_UNAVAILABLE_KEYS):
            derived_paths.add((key,))

        arm_discovered = set()
        for arm_name, allowed_keys in score.ARM_FOLD_ALLOWED_KEYS.items():
            fold_key = score.ARM_BY_NAME[arm_name].fold_key
            sample_arm = next(
                (f[fold_key] for f in base[folds_list_key] if isinstance(f.get(fold_key), dict)),
                None,
            )
            self.assertIsNotNone(sample_arm, arm_name)
            for key in sorted(allowed_keys):
                direct_segs = (folds_list_key, fold_key, key)
                trial, changed = apply_path(base, direct_segs, tag, create_missing=True)
                if changed and accepts_fold_mutation(trial):
                    arm_discovered.add(direct_segs)
                    continue
                cur_val = sample_arm.get(key)
                candidate_subkeys = set()
                if isinstance(cur_val, dict):
                    candidate_subkeys.update(cur_val.keys())
                    for _, allowed_sub in nested_schemas:
                        if set(cur_val.keys()).issubset(allowed_sub):
                            candidate_subkeys.update(allowed_sub)
                else:
                    for _, allowed_sub in nested_schemas:
                        candidate_subkeys.update(allowed_sub)
                for subkey in sorted(candidate_subkeys):
                    sub_segs = (folds_list_key, fold_key, key, subkey)
                    trial, changed = apply_path(base, sub_segs, tag, create_missing=True)
                    if changed and accepts_fold_mutation(trial):
                        arm_discovered.add(sub_segs)

        derived_paths |= arm_discovered
        must_pass_paths = (
            {(k,) for k in score.REQUIRED_UNAVAILABLE_KEYS}
            | {(k,) for k in score.OPTIONAL_UNAVAILABLE_KEYS}
            | arm_discovered
        )

        def build_tagged_doc(segs, dataset, seed, arms, *, create_missing):
            doc = fresh_doc(dataset, seed, arms)
            label = ".".join(segs)
            tagged, changed = apply_path(doc, segs, f"tag-{label}-{tag}", create_missing)
            if not changed:
                return doc
            if len(segs) == 1:
                if all(score.arm_unavailable(tagged, spec.cli_name) for spec in score.ARM_SPECS):
                    doc = common.result(
                        cohort_a(),
                        dataset=dataset,
                        seed=seed,
                        arms=arms,
                        unavailable=f"tag-{label}-{tag}",
                    )
                    for key in score.REQUIRED_UNAVAILABLE_KEYS:
                        doc.setdefault(key, None)
                    doc[segs[0]] = f"tag-{label}-{tag}"
                    return doc
                for spec in score.ARM_SPECS:
                    if score.arm_unavailable(tagged, spec.cli_name):
                        for r in tagged[tested_list_key]:
                            r[spec.json_key] = None
                if score.zero_tree_check(tagged) == "differs":
                    for opt_key in score.OPTIONAL_UNAVAILABLE_KEYS:
                        cand = json.loads(json.dumps(tagged))
                        cand[opt_key] = f"coupled-{opt_key}-{tag}"
                        for spec in score.ARM_SPECS:
                            if score.arm_unavailable(cand, spec.cli_name):
                                for r in cand[tested_list_key]:
                                    r[spec.json_key] = None
                        if score.zero_tree_check(cand) != "differs":
                            tagged = cand
                            break
            return tagged

        def assert_no_tag_leaks(out_dir, stdout_text, stderr_text, label):
            for text in (stdout_text, stderr_text):
                self.assertNotIn(fake_id, text, label)
                self.assertNotIn(fake_gene, text, label)
            if os.path.isdir(out_dir):
                for name in sorted(os.listdir(out_dir)):
                    fpath = os.path.join(out_dir, name)
                    if os.path.isfile(fpath):
                        for line in pathlib.Path(fpath).read_text(encoding="utf-8").splitlines():
                            self.assertNotIn(fake_id, line, (label, name))
                            self.assertNotIn(fake_gene, line, (label, name))

        # 1a. Tag EVERY derived path individually, confirm the tag is serialized into the
        #     result JSON, run score.py, and verify 0 leaks in stdout, stderr, and every output file.
        tagged_paths = set()
        passing_paths = []
        for idx, segs in enumerate(sorted(derived_paths)):
            label = ".".join(segs)
            with tempfile.TemporaryDirectory() as tmp:
                ds = f"synthia_coli__drug_p{idx}"
                exp = common.expect_row(
                    dataset=ds, seed=42, plan="lineage-s42", arms=",".join(common.ALL_FITTABLE_ARMS)
                )
                doc = build_tagged_doc(segs, ds, 42, common.ALL_FITTABLE_ARMS, create_missing=True)
                self.assertIn(tag, json.dumps(doc), f"path {label!r} was not tagged in result JSON")
                tagged_paths.add(segs)
                expect, results, release = common.write_run(tmp, [(exp, doc)])
                score_out = os.path.join(tmp, "score")
                so, se = io.StringIO(), io.StringIO()
                with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                    code = score.main([str(expect), str(results), str(release), score_out])
                if segs in must_pass_paths:
                    self.assertEqual(code, 0, label)
                else:
                    self.assertIn(code, (0, 1), label)
                assert_no_tag_leaks(score_out, so.getvalue(), se.getvalue(), label)
                if code == 0:
                    self.assertTrue(os.path.isfile(os.path.join(score_out, "scores.tsv")), label)
                    self.assertTrue(os.path.isfile(os.path.join(score_out, "folds.tsv")), label)
                    passing_paths.append(segs)
                else:
                    self.assertFalse(os.path.exists(os.path.join(score_out, "scores.tsv")), label)
                    self.assertFalse(os.path.exists(os.path.join(score_out, "folds.tsv")), label)

        self.assertEqual(tagged_paths, derived_paths)
        self.assertGreater(len(passing_paths), 0)

        # 1b. Run all passing tagged paths together through score.py AND compare.py --suite all
        #     and verify 0 lines in ALL 9 written files carry either tag.
        with tempfile.TemporaryDirectory() as tmp:
            sp_dir = os.path.join(tmp, "synthia_coli")
            os.makedirs(sp_dir)
            entries = []
            twin_arm = compare.VALUE_BY_NAME["twin"][0]
            for idx, segs in enumerate(passing_paths):
                ds = f"synthia_coli__drug_p{idx}"
                for seed in (42, 43, 44, 45, 46, 47):
                    arms = common.ALL_FITTABLE_ARMS if seed < 45 else (twin_arm,)
                    exp = common.expect_row(
                        dataset=ds, seed=seed, plan=f"lineage-s{seed}", arms=",".join(arms)
                    )
                    doc = build_tagged_doc(segs, ds, seed, arms, create_missing=(seed < 45))
                    entries.append((exp, doc))

            expect, results, release = common.write_run(sp_dir, entries)
            score_out = os.path.join(sp_dir, "score")
            so1, se1 = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(so1), contextlib.redirect_stderr(se1):
                self.assertEqual(score.main([str(expect), str(results), str(release), score_out]), 0)
            assert_no_tag_leaks(score_out, so1.getvalue(), se1.getvalue(), "combined_score")

            cmp_out = os.path.join(tmp, "compare")
            so2, se2 = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(so2), contextlib.redirect_stderr(se2):
                self.assertEqual(compare.main(["--out", cmp_out, "--suite", "all", score_out]), 0)
            assert_no_tag_leaks(cmp_out, so2.getvalue(), se2.getvalue(), "combined_compare")

            for name in ("checks.tsv", "scores.tsv", "folds.tsv"):
                self.assertTrue(os.path.isfile(os.path.join(score_out, name)), name)
            for name in (
                "datasets.tsv", "pairs.tsv", "nll_pairs.tsv",
                "censor_summary.tsv", "left_out.tsv", "summary.txt",
            ):
                self.assertTrue(os.path.isfile(os.path.join(cmp_out, name)), name)

            _, srows = common.read_tsv(os.path.join(score_out, "scores.tsv"))
            _, frows = common.read_tsv(os.path.join(score_out, "folds.tsv"))
            self.assertEqual({r["unavailable"] for r in srows}, {"yes", "no"})
            self.assertEqual({r["unavailable"] for r in frows}, {"yes", "no"})

    def test_finding1_closed_holdout_allowlists_and_antibiotic_refused(self):
        fake_id = "SYNTH" + "_ID_" + "0000017" + "." + "1"
        fake_gene = "zqx" + "Synth" + "Gene7"
        tag = f"{fake_id} {fake_gene}"

        # Planting made-up ID/gene in holdout_unit, holdout_fallback, or antibiotic MUST BE REFUSED.
        for label, mutate in [
            ("bad_holdout_unit", lambda d: d["folds"][0]["aft"]["holdout"].__setitem__("unit", tag)),
            ("bad_holdout_fallback", lambda d: d["folds"][0]["aft"]["holdout"].__setitem__("fallback", tag)),
            ("free_text_fallback",
             lambda d: d["folds"][0]["aft"]["holdout"].__setitem__("fallback", "fewer than 2 groups")),
            ("mismatched_antibiotic", lambda d: d.__setitem__("antibiotic", tag)),
        ]:
            doc = common.result(cohort_a())
            mutate(doc)
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["ok"]), (1, "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)
            for v in checks[0].values():
                self.assertNotIn(fake_id, str(v), label)
                self.assertNotIn(fake_gene, str(v), label)

        # Every closed-list unit and fallback from src/learn/micplan.rs is accepted.
        for unit in sorted(score.VALID_HOLDOUT_UNITS):
            doc = common.result(cohort_a(), holdout_unit=unit)
            code, checks, _, _ = run([(common.expect_row(), doc)])
            self.assertEqual((code, checks[0]["ok"]), (0, "yes"), unit)
        for fb in sorted(score.VALID_HOLDOUT_FALLBACKS):
            doc = common.result(cohort_a(), holdout_fallbacks=(fb, None, None, None, None))
            code, checks, _, _ = run([(common.expect_row(), doc)])
            self.assertEqual((code, checks[0]["ok"]), (0, "yes"), fb)

    def test_finding2_folds_omit_strata_and_blank_below_ten_genomes(self):
        # Build 3 folds: fold 0 has 10 genomes (Exact), fold 1 has 9 genomes (AtMost), fold 2 has 1 genome (Above).
        # Totals: ea_all_n=20 (>=10), ea_exact_n=10 (>=10), ea_atmost_n=9 (<10), ea_above_n=1 (<10);
        # 10 R (>=10), 10 S (>=10).
        rows = []
        for i in range(10):
            rows.append(R(0, 1, "Exact", False, released=1.0, ordered=1, grouped_holdout=1.0,
                          censored_screen=1.0, aft=1.0, aft_amr=1.0, linear_aft_amr=1.0, amr_plus_k31_resid=1.0))
        for i in range(9):
            rows.append(R(1, -2, "AtMost", True, released=-2.0, ordered=-2, grouped_holdout=-2.0,
                          censored_screen=-2.0, aft=-2.0, aft_amr=-2.0, linear_aft_amr=-2.0, amr_plus_k31_resid=-2.0))
        rows.append(R(2, 5, "Above", True, released=5.0, ordered=5, grouped_holdout=5.0,
                      censored_screen=5.0, aft=5.0, aft_amr=5.0, linear_aft_amr=5.0, amr_plus_k31_resid=5.0))
        # Ensure fold 0's training set has at least one Exact MIC too (move 1 Exact to fold 1 -> 9 Exact in fold 0
        # would break fold 0's 10; instead add a 4th fold with 10 Exact so all training medians exist!).
        for i in range(10):
            rows.append(R(3, 3, "Exact", True, released=3.0, ordered=3, grouped_holdout=3.0,
                          censored_screen=3.0, aft=3.0, aft_amr=3.0, linear_aft_amr=3.0, amr_plus_k31_resid=3.0))
        doc = common.result(
            rows,
            folds=4,
            r_above=(2, 2, 2, 2),
            residual_trees=(0, 0, 0, 0),
            sigmas={a: (1.0, 1.0, 1.0, 1.0) for a in ("aft", "aft-amr", "linear-aft-amr", "amr-plus-k31-resid")},
            lambdas=(0.1, 0.1, 0.1, 0.1),
        )
        code, checks, scores, folds = run([(common.expect_row(), doc)])
        self.assertEqual((code, checks[0]["ok"]), (0, "yes"))

        # Check folds.tsv: fold 0 (n=10) and fold 3 (n=10) populated; fold 1 (n=9) and fold 2 (n=1) BLANKED.
        fhead, frows = folds
        for banned in ("test_exact", "test_atmost", "test_above", "ea_exact_count", "ea_exact_n"):
            self.assertNotIn(banned, fhead)
        aft_folds = {int(r["fold"]): r for r in frows if r["arm"] == "aft"}
        self.assertEqual((aft_folds[0]["test_mic"], aft_folds[0]["ea_all_count"], aft_folds[0]["ea_all"]),
                         ("10", "10", "1.000000"))
        self.assertNotEqual(aft_folds[0]["interval_nll"], "")
        self.assertEqual((aft_folds[1]["test_mic"], aft_folds[1]["ea_all_count"],
                          aft_folds[1]["ea_all"], aft_folds[1]["interval_nll"]),
                         ("9", "", "", ""))
        self.assertEqual((aft_folds[2]["test_mic"], aft_folds[2]["ea_all_count"],
                          aft_folds[2]["ea_all"], aft_folds[2]["interval_nll"]),
                         ("1", "", "", ""))

        # Check scores.tsv: Exact (n=20) & All (n=30) populated; AtMost (n=9) & Above (n=1) BLANKED.
        arm = by_arm(scores)["aft"]
        self.assertEqual((arm["ea_exact_n"], arm["ea_exact_count"]), ("20", "20"))
        self.assertNotEqual(arm["interval_nll_exact"], "")
        self.assertEqual((arm["ea_atmost_n"], arm["ea_atmost_count"], arm["ea_atmost"], arm["interval_nll_atmost"]),
                         ("9", "", "", ""))
        self.assertEqual((arm["ea_above_n"], arm["ea_above_count"], arm["ea_above"], arm["interval_nll_above"]),
                         ("1", "", "", ""))

    def test_finding3_stale_tables_removed_first_and_zero_tracebacks_on_damaged_inputs(self):
        # Helper that pre-seeds stale outputs, mutates a file on disk, and verifies exact exit code
        # (1 for unreadable result/report or failed check, 2 for missing/unreadable/invalid expect.tsv),
        # no uncaught exception, and stale scores.tsv/folds.tsv deleted.
        def check_damaged(label, corrupt_fn, expected_code=1, expect_checks_file=True):
            with tempfile.TemporaryDirectory() as tmp:
                exp = common.expect_row()
                doc = common.result(cohort_a())
                expect, results, release = common.write_run(tmp, [(exp, doc)])
                out = os.path.join(tmp, "out")
                os.makedirs(out, exist_ok=True)
                for name in ("checks.tsv", "scores.tsv", "folds.tsv"):
                    pathlib.Path(out, name).write_text("stale\n", encoding="utf-8")
                corrupt_fn(tmp, expect, results, release, exp)
                so, se = io.StringIO(), io.StringIO()
                with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                    code = score.main([str(expect), str(results), str(release), out])
                self.assertEqual(code, expected_code, label)
                self.assertFalse(os.path.exists(os.path.join(out, "scores.tsv")), label)
                self.assertFalse(os.path.exists(os.path.join(out, "folds.tsv")), label)
                if expect_checks_file:
                    self.assertTrue(os.path.exists(os.path.join(out, "checks.tsv")), label)
                    _, ch = common.read_tsv(os.path.join(out, "checks.tsv"))
                    self.assertEqual(ch[0]["ok"], "no", label)
                else:
                    self.assertFalse(os.path.exists(os.path.join(out, "checks.tsv")), label)

        check_damaged(
            "truncated_result_json",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_text('{"format": "grm', encoding="utf-8"),
            expected_code=1,
        )
        check_damaged(
            "empty_result_file",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_text("", encoding="utf-8"),
            expected_code=1,
        )
        check_damaged(
            "invalid_utf8_result",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_bytes(b"\xff\xfe{}"),
            expected_code=1,
        )
        check_damaged(
            "trailing_bytes_result",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_text(
                (res / exp["file"]).read_text(encoding="utf-8") + " trailing", encoding="utf-8"
            ),
            expected_code=1,
        )
        check_damaged(
            "truncated_report_json",
            lambda t, e, res, rel, exp: (rel / "datasets" / f"{exp['dataset']}.json").write_text(
                '{"id":', encoding="utf-8"
            ),
            expected_code=1,
        )
        check_damaged(
            "invalid_utf8_report",
            lambda t, e, res, rel, exp: (rel / "datasets" / f"{exp['dataset']}.json").write_bytes(b"\x80\xff"),
            expected_code=1,
        )
        check_damaged(
            "log2_overflow_10_400",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_text(
                json.dumps(
                    (lambda d: (d["tested"][0].__setitem__("log2", 10 ** 400), d)[1])(common.result(cohort_a()))
                ),
                encoding="utf-8",
            ),
            expected_code=1,
        )
        check_damaged(
            "empty_list_censor",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_text(
                json.dumps(
                    (lambda d: (d["tested"][0].__setitem__("censor", []), d)[1])(common.result(cohort_a()))
                ),
                encoding="utf-8",
            ),
            expected_code=1,
        )
        check_damaged(
            "empty_list_program_column",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_text(
                json.dumps(
                    (lambda d: (d["program_inputs"].__setitem__("column", []), d)[1])(common.result(cohort_a()))
                ),
                encoding="utf-8",
            ),
            expected_code=1,
        )
        check_damaged(
            "empty_list_program_rows",
            lambda t, e, res, rel, exp: (res / exp["file"]).write_text(
                json.dumps(
                    (lambda d: (d["program_inputs"].__setitem__("rows", []), d)[1])(common.result(cohort_a()))
                ),
                encoding="utf-8",
            ),
            expected_code=1,
        )
        check_damaged(
            "damaged_expect_bad_header",
            lambda t, e, res, rel, exp: e.write_text("bad\theader\n1\t2\n", encoding="utf-8"),
            expected_code=2,
            expect_checks_file=False,
        )
        check_damaged(
            "damaged_expect_empty",
            lambda t, e, res, rel, exp: e.write_text("", encoding="utf-8"),
            expected_code=2,
            expect_checks_file=False,
        )
        check_damaged(
            "damaged_expect_missing",
            lambda t, e, res, rel, exp: e.unlink(),
            expected_code=2,
            expect_checks_file=False,
        )
        check_damaged(
            "damaged_expect_invalid_utf8",
            lambda t, e, res, rel, exp: e.write_bytes(b"\xff\xfe\n"),
            expected_code=2,
            expect_checks_file=False,
        )
        check_damaged(
            "damaged_expect_bad_seed",
            lambda t, e, res, rel, exp: e.write_text(
                e.read_text(encoding="utf-8").replace("\t42\t", "\tnot_a_seed\t"), encoding="utf-8"
            ),
            expected_code=2,
            expect_checks_file=False,
        )

    def test_finding4_median_check_always_checks_row_medians_and_report_n_mic(self):
        study_plan = {"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": common.VALID_SHA}
        exp_st = common.expect_row(split="study", plan="study-whole", seed=42)

        # Attack 1 (rvk227 median_probe): raise n_mic by 5 above release report and set row/fold medians to 99.
        tampered = common.result(cohort_a(), plan=study_plan)
        tampered["n_mic"] += 5
        for f in tampered["folds"]:
            f["train_mic"] += 5
            f["median"] = 99
        for r in tampered["tested"]:
            r["median"] = 99
        code, checks, scores, folds = run([(exp_st, tampered)], preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

        # Attack 2: genuine train-only study plan (report_n_mic = 55, n_mic = 55, total_test_mic = 50),
        # but row medians are tampered to 99 while fold medians are valid -> MUST STILL FAIL median_check.
        row_tampered = common.result(cohort_a(), plan=study_plan)
        row_tampered["n_mic"] = 55
        row_tampered["n_exact"] = 35
        for f in row_tampered["folds"]:
            f["train_mic"] += 5
            f["train_exact"] += 5
        for r in row_tampered["tested"]:
            r["median"] = 99
        code, checks, scores, _ = run([(exp_st, row_tampered)], report_n_mic=55, preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Legitimate study plan with 5 train-only MIC genomes verified against report_n_mic = 55
        # and consistent row medians == fold medians passes with median_check == "not possible".
        legit = common.result(cohort_a(), plan=study_plan)
        legit["n_mic"] = 55
        legit["n_exact"] = 35
        for f in legit["folds"]:
            f["train_mic"] += 5
            f["train_exact"] += 5
        code, checks, scores, _ = run([(exp_st, legit)], report_n_mic=55)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (0, "not possible", "yes"))
        self.assertIsNotNone(scores)

        # Lineage split cannot claim n_mic different from the release report.
        lin_bad = common.result(cohort_a())
        lin_bad["n_mic"] += 5
        code, checks, scores, _ = run([(common.expect_row(), lin_bad)], preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_finding49_missing_keys_nonstring_antibiotic_and_i32_f64_bounds(self):
        cases = [
            ("missing_unavailable", lambda d: d.pop("unavailable")),
            ("missing_released_unavailable", lambda d: d.pop("released_unavailable")),
            ("missing_median_unavailable", lambda d: d.pop("median_unavailable")),
            ("missing_antibiotic", lambda d: d.pop("antibiotic")),
            ("nonstring_antibiotic_bool", lambda d: d.__setitem__("antibiotic", True)),
            ("nonstring_antibiotic_int", lambda d: d.__setitem__("antibiotic", 42)),
            ("nonstring_antibiotic_list", lambda d: d.__setitem__("antibiotic", ["drug a"])),
            ("missing_breakpoint_key", lambda d: d["folds"][0].pop("breakpoint")),
            ("missing_fold_median_key", lambda d: d["folds"][0].pop("median")),
            ("missing_tested_ordered_key", lambda d: d["tested"][0].pop("ordered")),
            ("r_above_over_i32", lambda d: d["folds"][0]["breakpoint"].__setitem__("r_above", 1 << 40)),
            ("r_above_under_i32", lambda d: d["folds"][0]["breakpoint"].__setitem__("r_above", -(1 << 32))),
            ("log2_over_i32", lambda d: d["tested"][0].__setitem__("log2", 1 << 40)),
            ("ordered_pred_10_400", lambda d: d["tested"][0].__setitem__("ordered", 10 ** 400)),
            ("ordered_pred_over_i32", lambda d: d["tested"][0].__setitem__("ordered", 1 << 40)),
            ("median_pred_over_i32", lambda d: d["tested"][0].__setitem__("median", 1 << 40)),
            ("released_pred_10_400", lambda d: d["tested"][0].__setitem__("released", 10 ** 400)),
            ("released_pred_inf", lambda d: d["tested"][0].__setitem__("released", float("inf"))),
            ("samples_over_i32", lambda d: d.__setitem__("samples", 1 << 40)),
        ]
        for label, mutate in cases:
            doc = common.result(cohort_a())
            mutate(doc)
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["ok"]), (1, "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)


class PlantedFaultKillersScore(unittest.TestCase):
    def test_f7_fault16_seed43_settings_carry_seed44_fails(self):
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")
        s42 = common.result(cohort_a(), seed=42)
        s43 = common.result(cohort_a(), seed=43)
        s43["eval_config"]["seed"] = 44  # mismatches exp["seed"] == "43"
        code, checks, scores, _ = run([(exp42, s42), (exp43, s43)], preseed_stale=True)
        self.assertEqual((code, checks[0]["ok"], checks[1]["fingerprint"], checks[1]["ok"]),
                         (1, "yes", "differs", "no"))
        self.assertIsNone(scores)

    def test_f8_fault17_seed43_carrying_release_fingerprint_fails(self):
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")
        s42 = common.result(cohort_a(), seed=42, fingerprint=common.DEFAULT_FP)
        s43 = common.result(cohort_a(), seed=43, fingerprint=common.DEFAULT_FP)  # release's own fingerprint!
        code, checks, scores, _ = run([(exp42, s42), (exp43, s43)], preseed_stale=True)
        self.assertEqual((code, checks[0]["ok"], checks[1]["fingerprint"], checks[1]["ok"]),
                         (1, "yes", "differs", "no"))
        self.assertIsNone(scores)

    def test_f9_fault18_seed43_cohort_differs_from_seed42_fails(self):
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")
        s42 = common.result(cohort_a(), seed=42)
        s43 = common.result(cohort_a(), seed=43, extra_samples=15)  # samples differs from seed 42!
        code, checks, scores, _ = run([(exp42, s42), (exp43, s43)], preseed_stale=True)
        self.assertEqual((code, checks[0]["ok"], checks[1]["fingerprint"], checks[1]["ok"]),
                         (1, "yes", "differs", "no"))
        self.assertIsNone(scores)

    def test_f10_fault19_result_arms_differ_from_expect_fails(self):
        res_arms = ("released", "grouped-holdout", "censored-screen", "aft")
        exp = common.expect_row(arms="released,ordered")
        doc = common.result(cohort_a(), arms=res_arms)
        code, checks, scores, _ = run([(exp, doc)], preseed_stale=True)
        self.assertEqual((code, checks[0]["plan_and_arms"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f11_fault20_study_result_wrong_scheme_fails(self):
        exp = common.expect_row(split="study", plan="study-whole", seed=42)
        doc = common.result(
            cohort_a(),
            seed=42,
            plan={"kind": "fold-file", "scheme": "study-d1", "fold_file_sha256": common.VALID_SHA},
        )
        code, checks, scores, _ = run([(exp, doc)], preseed_stale=True)
        self.assertEqual((code, checks[0]["plan_and_arms"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f12_f13_faults23_24_fold_test_exact_and_test_resistant_off_by_one_fail(self):
        doc_ex = common.result(cohort_a())
        doc_ex["folds"][0]["test_exact"] += 1
        code, checks, scores, _ = run([(common.expect_row(), doc_ex)], preseed_stale=True)
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        doc_res = common.result(cohort_a())
        doc_res["folds"][0]["test_resistant"] += 1
        code, checks, scores, _ = run([(common.expect_row(), doc_res)], preseed_stale=True)
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f14_fault25_n_mic_one_below_tested_count_fails(self):
        # Study plan with n_mic = total_test_mic - 1 (49 < 50) and train_mic adjusted so
        # train_mic + test_mic == n_mic and n_mic <= report_n_mic; ONLY total_test_mic > n_mic catches it.
        study_plan = {"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": common.VALID_SHA}
        exp = common.expect_row(split="study", plan="study-whole", seed=42)
        doc = common.result(cohort_a(), plan=study_plan)
        doc["n_mic"] = len(doc["tested"]) - 1
        for f in doc["folds"]:
            f["train_mic"] = doc["n_mic"] - f["test_mic"]
        code, checks, scores, _ = run([(exp, doc)], report_n_mic=len(doc["tested"]), preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f15_f16_faults26_27_fold_median_and_row_median_off_by_one_fail(self):
        # F15 (Fault 26): fold 0 median off by +1 while tested row medians remain at true B2 want.
        doc_fold = common.result(cohort_a())
        doc_fold["folds"][0]["median"] += 1
        code, checks, scores, _ = run([(common.expect_row(), doc_fold)], preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # F16 (Fault 27): tested row 0 median off by +1 while fold 0 median remains at true B2 want.
        doc_row = common.result(cohort_a())
        doc_row["tested"][0]["median"] += 1
        code, checks, scores, _ = run([(common.expect_row(), doc_row)], preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f17_fault28_unrequested_or_unavailable_arm_carries_predictions_fails(self):
        # Unrequested arm (`ordered` not in arms) carrying a prediction on row 0.
        arms = ("released", "grouped-holdout", "censored-screen", "aft")
        exp = common.expect_row(arms=",".join(arms))
        doc_unreq = common.result(cohort_a(), arms=arms)
        doc_unreq["tested"][0]["ordered"] = 1
        code, checks, scores, _ = run([(exp, doc_unreq)], preseed_stale=True)
        self.assertEqual((code, checks[0]["predictions"], checks[0]["ok"]), (1, "partial", "no"))
        self.assertIsNone(scores)

        # Unavailable arm (`aft` unavailable) carrying a prediction on row 0.
        doc_unavail = common.result(cohort_a(), arm_unavailable={"aft": "fold 0 failed"})
        doc_unavail["tested"][0]["aft"] = 1.0
        code, checks, scores, _ = run([(common.expect_row(), doc_unavail)], preseed_stale=True)
        self.assertEqual((code, checks[0]["predictions"], checks[0]["ok"]), (1, "partial", "no"))
        self.assertIsNone(scores)

    def test_f18_fault29_ordered_and_median_fractional_prediction_fails(self):
        doc_ord = common.result(cohort_a())
        doc_ord["tested"][0]["ordered"] = 2.5
        code, checks, scores, _ = run([(common.expect_row(), doc_ord)], preseed_stale=True)
        self.assertEqual((code, checks[0]["predictions"], checks[0]["ok"]), (1, "partial", "no"))
        self.assertIsNone(scores)

        doc_med = common.result(cohort_a())
        doc_med["tested"][0]["median"] = 2.5
        code, checks, scores, _ = run([(common.expect_row(), doc_med)], preseed_stale=True)
        self.assertEqual((code, checks[0]["predictions"], checks[0]["ok"]), (1, "partial", "no"))
        self.assertIsNone(scores)

    def test_f19_fault39_step_equal_to_r_above_is_called_S(self):
        # 2 folds x 10 rows (10 R, 10 S), r_above = 2 on every fold.
        # Every S row has predicted step == 2 (== r_above) -> MUST be called S (0 major errors).
        # 2 of 10 R rows have predicted step == 2 (== r_above) -> MUST be called S (2 very major errors).
        rows = []
        for i in range(10):
            f = 0 if i < 5 else 1
            rows.append(R(f, 1, "Exact", False, released=2.0, ordered=2))
        for i in range(10):
            f = 0 if i < 5 else 1
            pred = 2 if i < 2 else 4
            rows.append(R(f, 4, "Exact", True, released=float(pred), ordered=pred))
        arms = ("released", "ordered")
        exp = common.expect_row(arms=",".join(arms))
        doc = common.result(rows, folds=2, arms=arms, r_above=(2, 2))
        code, checks, scores, _ = run([(exp, doc)])
        self.assertEqual((code, checks[0]["ok"]), (0, "yes"))
        arm = by_arm(scores)["ordered"]
        self.assertEqual((arm["major_count"], arm["major_n"]), ("0", "10"))
        self.assertEqual((arm["very_major_count"], arm["very_major_n"]), ("2", "10"))
        self.assertEqual((arm["category_count"], arm["category_n"]), ("18", "20"))

    def test_f20_f21_faults40_41_exact_very_major_and_major_counts(self):
        # 2 folds x 12 rows = 24 rows (12 R, 12 S), r_above = 2.
        # R (12): 9 called R (step=4), 3 called S (step=1) -> VME = 3/12 (not 9/12!).
        # S (12): 10 called S (step=1), 2 called R (step=4) -> ME = 2/12 (not 10/12!).
        # Category agreement: 19/24.
        rows = []
        for i in range(12):
            f = 0 if i < 6 else 1
            pred = 1 if i < 3 else 4
            rows.append(R(f, 4, "Exact", True, released=float(pred), ordered=pred))
        for i in range(12):
            f = 0 if i < 6 else 1
            pred = 4 if i < 2 else 1
            rows.append(R(f, 0, "Exact", False, released=float(pred), ordered=pred))
        arms = ("released", "ordered")
        exp = common.expect_row(arms=",".join(arms))
        doc = common.result(rows, folds=2, arms=arms, r_above=(2, 2))
        code, checks, scores, _ = run([(exp, doc)])
        self.assertEqual((code, checks[0]["ok"]), (0, "yes"))
        arm = by_arm(scores)["released"]
        self.assertEqual((arm["very_major_count"], arm["very_major_n"], arm["very_major_rate"]),
                         ("3", "12", f"{3 / 12:.6f}"))
        self.assertEqual((arm["major_count"], arm["major_n"], arm["major_rate"]),
                         ("2", "12", f"{2 / 12:.6f}"))
        self.assertEqual((arm["category_count"], arm["category_n"], arm["category_agreement"]),
                         ("19", "24", f"{19 / 24:.6f}"))

    def test_f22_fault50_atmost_agrees_while_exact_disagrees(self):
        # 2 folds x 10 rows (10 Exact that DISAGREE, 10 AtMost that AGREE).
        # Verifies scores.tsv ea_exact_count == 0 while ea_atmost_count == 10 and ea_all_count == 10,
        # and folds.tsv omits censor strata and records ea_all_count == 5 per 10-row fold.
        rows = []
        for i in range(10):
            f = 0 if i < 5 else 1
            rows.append(R(f, 4, "Exact", True, released=0.0, ordered=0))  # |0 - 4| > 1 -> disagree
            rows.append(R(f, 0, "AtMost", False, released=0.0, ordered=0))  # 0 <= 0 + 1 -> agree
        arms = ("released", "ordered")
        exp = common.expect_row(arms=",".join(arms))
        doc = common.result(rows, folds=2, arms=arms, r_above=(2, 2))
        code, checks, scores, folds = run([(exp, doc)])
        self.assertEqual((code, checks[0]["ok"]), (0, "yes"))
        arm = by_arm(scores)["released"]
        self.assertEqual((arm["ea_exact_count"], arm["ea_exact_n"], arm["ea_exact"]), ("0", "10", "0.000000"))
        self.assertEqual((arm["ea_atmost_count"], arm["ea_atmost_n"], arm["ea_atmost"]), ("10", "10", "1.000000"))
        self.assertEqual((arm["ea_all_count"], arm["ea_all_n"], arm["ea_all"]), ("10", "20", "0.500000"))
        fhead, frows = folds
        self.assertNotIn("ea_exact_count", fhead)
        rel_folds = [r for r in frows if r["arm"] == "released"]
        self.assertEqual([r["ea_all_count"] for r in rel_folds], ["5", "5"])

    def test_f23_fault51_evaluation_revision_13_fails(self):
        doc = common.result(cohort_a())
        doc["evaluation_revision"] = 13
        code, checks, scores, _ = run([(common.expect_row(), doc)], preseed_stale=True)
        self.assertEqual((code, checks[0]["format"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f24_fault52_other_dataset_id_fails(self):
        doc = common.result(cohort_a())
        doc["id"] = "synthia_coli__drug_other"
        code, checks, scores, _ = run([(common.expect_row(), doc)], preseed_stale=True)
        self.assertEqual((code, checks[0]["format"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f35_fault2_negative_one_counts_fail(self):
        for label, check_col, mutate in [
            ("program_rows_neg1", "program_check", lambda d: d["program_inputs"].__setitem__("program_rows", -1)),
            ("grouped_trees_neg1", "fold_counts", lambda d: d["folds"][0]["grouped_holdout"].__setitem__("trees", -1)),
            ("holdout_groups_neg1", "fold_counts", lambda d: d["folds"][0]["aft"]["holdout"].__setitem__("groups", -1)),
            ("released_trees_neg1", "fold_counts", lambda d: d["folds"][0].__setitem__("released_trees", -1)),
        ]:
            doc = common.result(cohort_a())
            mutate(doc)
            code, checks, scores, _ = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0][check_col], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)

    def test_f36_fault21_duplicate_arm_in_result_fails(self):
        doc = common.result(cohort_a(), arms=("released",))
        doc["arms"] = ["released", "released"]
        exp = common.expect_row(arms="released")
        code, checks, scores, _ = run([(exp, doc)], preseed_stale=True)
        self.assertEqual((code, checks[0]["plan_and_arms"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_f37_fault22_row_in_fold_past_last_fails_cleanly(self):
        # Add an extra tested row at fold == len(folds) (5) so folds 0..4 counts still match;
        # ONLY `0 <= r["fold"] < len(folds)` catches it, cleanly without a traceback!
        doc = common.result(cohort_a())
        extra = dict(doc["tested"][0])
        extra["fold"] = len(doc["folds"])
        doc["tested"].append(extra)
        code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)


class Ruling84FixesAndFaultKillersScore(unittest.TestCase):
    def test_f1_f2_per_arm_fold_key_allowlist_and_strict_copied_value_validation(self):
        fake_id = "SYNTH" + "_ID_" + "0000017" + "." + "1"
        fake_gene = "zqx" + "Synth" + "Gene7"
        tag = f"{fake_id} {fake_gene}"

        # All 17 rvk227b fold-key probes plus malformed copied keys on every dict arm.
        probes = [
            # Extra keys that the form never writes for that arm (F1)
            ("linear_extra_trees", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("trees", tag)),
            ("resid_extra_trees", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("trees", tag)),
            ("aft_extra_residual_trees", lambda d: d["folds"][0]["aft"].__setitem__("residual_trees", tag)),
            ("aft_holdout_extra_key", lambda d: d["folds"][0]["aft"]["holdout"].__setitem__("extra", tag)),
            ("ordered_extra_key", lambda d: d["folds"][0]["ordered"].__setitem__("trees", tag)),
            ("grouped_extra_sigma_1e400", lambda d: d["folds"][0]["grouped_holdout"].__setitem__("sigma", "1e400")),
            ("aft_extra_lambda_nan", lambda d: d["folds"][0]["aft"].__setitem__("lambda", "nan")),
            ("grouped_extra_sigma_word", lambda d: d["folds"][0]["grouped_holdout"].__setitem__("sigma", "word")),
            ("grouped_extra_sigma_list", lambda d: d["folds"][0]["grouped_holdout"].__setitem__("sigma", [1])),
            ("censored_extra_lambda_word", lambda d: d["folds"][0]["censored_screen"].__setitem__("lambda", "word")),
            ("aft_amr_extra_unknown", lambda d: d["folds"][0]["aft_amr"].__setitem__("note", tag)),
            # Valid keys with bad types/bounds (F2)
            ("released_trees_str", lambda d: d["folds"][0].__setitem__("released_trees", tag)),
            ("grouped_trees_float", lambda d: d["folds"][0]["grouped_holdout"].__setitem__("trees", 1.5)),
            ("aft_sigma_str_1e400", lambda d: d["folds"][0]["aft"].__setitem__("sigma", "1e400")),
            ("aft_sigma_str_nan", lambda d: d["folds"][0]["aft"].__setitem__("sigma", "nan")),
            ("aft_sigma_str_word", lambda d: d["folds"][0]["aft"].__setitem__("sigma", "word")),
            ("aft_sigma_list", lambda d: d["folds"][0]["aft"].__setitem__("sigma", [1])),
            ("aft_sigma_missing", lambda d: d["folds"][0]["aft"].pop("sigma")),
            ("aft_amr_sigma_zero", lambda d: d["folds"][0]["aft_amr"].__setitem__("sigma", 0.0)),
            ("linear_sigma_str", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("sigma", "1e400")),
            ("linear_sigma_missing", lambda d: d["folds"][0]["linear_aft_amr"].pop("sigma")),
            ("linear_sigma_zero", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("sigma", 0.0)),
            ("linear_lambda_str_word", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", "word")),
            ("linear_lambda_list", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", [1])),
            ("linear_lambda_zero", lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", 0.0)),
            ("resid_sigma_str", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("sigma", "nan")),
            ("resid_sigma_1e400", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("sigma", "1e400")),
            ("resid_sigma_missing", lambda d: d["folds"][0]["amr_plus_k31_resid"].pop("sigma")),
            ("resid_sigma_zero", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("sigma", 0.0)),
            ("resid_base_trees_str", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("base_trees", tag)),
            ("resid_trees_str", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("residual_trees", tag)),
        ]
        for label, mutate in probes:
            doc = common.result(cohort_a())
            mutate(doc)
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)
            for v in checks[0].values():
                self.assertNotIn(fake_id, str(v), label)
                self.assertNotIn(fake_gene, str(v), label)

        # Even on an unavailable arm (which nll_check skips), malformed sigma/lambda in a fold dict
        # MUST still be refused in _valid_fold_metadata (zero tracebacks, zero tables).
        for label, unavail_arm, mutate in [
            ("unavail_aft_sigma_bad", "aft", lambda d: d["folds"][0]["aft"].__setitem__("sigma", "word")),
            ("unavail_aft_sigma_1e400", "aft", lambda d: d["folds"][0]["aft"].__setitem__("sigma", "1e400")),
            ("unavail_aft_sigma_zero", "aft", lambda d: d["folds"][0]["aft"].__setitem__("sigma", 0.0)),
            ("unavail_linear_sigma_1e400", "linear-aft-amr",
             lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("sigma", "1e400")),
            ("unavail_linear_sigma_zero", "linear-aft-amr",
             lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("sigma", 0.0)),
            ("unavail_linear_lambda_bad", "linear-aft-amr",
             lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", "1e400")),
            ("unavail_linear_lambda_zero", "linear-aft-amr",
             lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("lambda", 0.0)),
            ("unavail_resid_sigma_1e400", "amr-plus-k31-resid",
             lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("sigma", "1e400")),
            ("unavail_resid_sigma_zero", "amr-plus-k31-resid",
             lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("sigma", 0.0)),
        ]:
            doc = common.result(cohort_a())
            doc[f"{score.ARM_BY_NAME[unavail_arm].json_key}_unavailable"] = "arm failed"
            for r in doc["tested"]:
                r.pop(score.ARM_BY_NAME[unavail_arm].json_key, None)
            mutate(doc)
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

        # Defense in depth: fold_rows_for_arm itself copies ONLY keys declared in ARM_FOLD_COPIED_KEYS.
        exp = common.expect_row()
        doc = common.result(cohort_a())
        doc["folds"][0]["ordered"]["trees"] = tag
        doc["folds"][0]["ordered"]["sigma"] = 0.75
        doc["folds"][0]["ordered"]["holdout"] = {"unit": "lineage", "groups": 3, "fallback": None}
        doc["folds"][0]["grouped_holdout"]["sigma"] = 0.75
        doc["folds"][0]["grouped_holdout"]["lambda"] = 0.25
        doc["folds"][0]["grouped_holdout"]["base_trees"] = 99
        doc["folds"][0]["grouped_holdout"]["residual_trees"] = tag
        doc["folds"][0]["aft"]["lambda"] = 0.25
        doc["folds"][0]["aft"]["residual_trees"] = tag
        doc["folds"][0]["linear_aft_amr"]["trees"] = tag
        doc["folds"][0]["linear_aft_amr"]["base_trees"] = 99
        doc["folds"][0]["linear_aft_amr"]["residual_trees"] = tag
        doc["folds"][0]["amr_plus_k31_resid"]["trees"] = tag
        doc["folds"][0]["amr_plus_k31_resid"]["lambda"] = 0.25

        ord_row0 = score.fold_rows_for_arm(doc, exp, "ordered")[0]
        self.assertEqual((ord_row0["trees"], ord_row0["sigma"], ord_row0["holdout_unit"]), ("", "", ""))
        grp_row0 = score.fold_rows_for_arm(doc, exp, "grouped-holdout")[0]
        self.assertEqual((grp_row0["sigma"], grp_row0["lambda"], grp_row0["residual_trees"]), ("", "", ""))
        aft_row0 = score.fold_rows_for_arm(doc, exp, "aft")[0]
        self.assertEqual((aft_row0["lambda"], aft_row0["residual_trees"]), ("", ""))
        lin_row0 = score.fold_rows_for_arm(doc, exp, "linear-aft-amr")[0]
        self.assertEqual((lin_row0["trees"], lin_row0["residual_trees"]), ("", ""))
        res_row0 = score.fold_rows_for_arm(doc, exp, "amr-plus-k31-resid")[0]
        self.assertEqual((res_row0["trees"], res_row0["lambda"]), (4, ""))

    def test_f13_duplicate_expect_row_refused_cleanly(self):
        for label, dup_other_file in (("identical_dup", False), ("same_key_other_file", True)):
            with tempfile.TemporaryDirectory() as tmp:
                exp = common.expect_row()
                doc = common.result(cohort_a())
                expect, results, release = common.write_run(tmp, [(exp, doc)])
                lines = expect.read_text(encoding="utf-8").splitlines()
                dup_line = lines[1].replace(".mic.json", ".dup.mic.json") if dup_other_file else lines[1]
                expect.write_text("\n".join(lines + [dup_line]) + "\n", encoding="utf-8")
                out = os.path.join(tmp, "out")
                os.makedirs(out, exist_ok=True)
                for name in ("checks.tsv", "scores.tsv", "folds.tsv"):
                    pathlib.Path(out, name).write_text("stale\n", encoding="utf-8")
                so, se = io.StringIO(), io.StringIO()
                with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                    code = score.main([str(expect), str(results), str(release), out])
                self.assertEqual(code, 2, label)
                self.assertIn("repeats", se.getvalue(), label)
                for name in ("checks.tsv", "scores.tsv", "folds.tsv"):
                    self.assertFalse(os.path.exists(os.path.join(out, name)), (label, name))

    def test_f5_faults_130_131_exact_stratum_and_resistant_below_ten_blanked(self):
        # 2 folds: 9 Exact (<10), 10 AtMost (>=10), 10 Above (>=10) = 29 rows;
        # 9 Resistant (<10) and 20 Susceptible (>=10). Both folds have >=10 rows and Exact in train.
        rows = []
        for i in range(5):
            rows.append(R(0, 1, "Exact", False, released=1.0, ordered=1, grouped_holdout=1.0,
                          censored_screen=1.0, aft=1.0, aft_amr=1.0, linear_aft_amr=1.0, amr_plus_k31_resid=1.0))
        for i in range(5):
            rows.append(R(0, -2, "AtMost", False, released=-2.0, ordered=-2, grouped_holdout=-2.0,
                          censored_screen=-2.0, aft=-2.0, aft_amr=-2.0, linear_aft_amr=-2.0, amr_plus_k31_resid=-2.0))
        for i in range(5):
            rows.append(R(0, 5, "Above", True, released=5.0, ordered=5, grouped_holdout=5.0,
                          censored_screen=5.0, aft=5.0, aft_amr=5.0, linear_aft_amr=5.0, amr_plus_k31_resid=5.0))
        for i in range(4):
            rows.append(R(1, 1, "Exact", False, released=1.0, ordered=1, grouped_holdout=1.0,
                          censored_screen=1.0, aft=1.0, aft_amr=1.0, linear_aft_amr=1.0, amr_plus_k31_resid=1.0))
        for i in range(5):
            rows.append(R(1, -2, "AtMost", False, released=-2.0, ordered=-2, grouped_holdout=-2.0,
                          censored_screen=-2.0, aft=-2.0, aft_amr=-2.0, linear_aft_amr=-2.0, amr_plus_k31_resid=-2.0))
        for i in range(5):
            # 4 resistant + 1 susceptible -> total resistant = 5 + 4 = 9 (<10), susceptible = 20 (>=10).
            is_r = i < 4
            rows.append(R(1, 5, "Above", is_r, released=5.0, ordered=5, grouped_holdout=5.0,
                          censored_screen=5.0, aft=5.0, aft_amr=5.0, linear_aft_amr=5.0, amr_plus_k31_resid=5.0))

        doc = common.result(
            rows,
            folds=2,
            r_above=(2, 2),
            residual_trees=(0, 0),
            sigmas={a: (1.0, 1.0) for a in ("aft", "aft-amr", "linear-aft-amr", "amr-plus-k31-resid")},
            lambdas=(0.1, 0.1),
        )
        code, checks, scores, _ = run([(common.expect_row(), doc)])
        self.assertEqual((code, checks[0]["ok"]), (0, "yes"))
        aft = by_arm(scores)["aft"]
        # Fault 130 killer: interval_nll_exact MUST be blank at ea_exact_n == 9.
        self.assertEqual((aft["ea_exact_n"], aft["ea_exact_count"], aft["ea_exact"],
                          aft["interval_nll_exact_n"], aft["interval_nll_exact"]),
                         ("9", "", "", "9", ""))
        self.assertNotEqual(aft["interval_nll"], "")
        self.assertNotEqual(aft["interval_nll_atmost"], "")
        self.assertNotEqual(aft["interval_nll_above"], "")
        # Fault 131 killer: very_major_count and very_major_rate MUST be blank at very_major_n == 9.
        self.assertEqual((aft["very_major_n"], aft["very_major_count"], aft["very_major_rate"]),
                         ("9", "", ""))
        self.assertEqual((aft["major_n"], aft["category_n"]), ("20", "29"))
        self.assertNotEqual(aft["major_count"], "")
        self.assertNotEqual(aft["category_count"], "")

    def test_f5_f12_faults_148_149_midwrite_tab_error_cleans_scores_tsv(self):
        # Fault 149 direct check on format_cell.
        for bad in ("a\tb", "a\nb", "a\rb"):
            with self.assertRaises(ValueError):
                score.format_cell("arm", bad)

        # Fault 148 + 149 end-to-end check: scores.tsv writes cleanly, then folds.tsv hits a tab
        # cell -> score.main MUST remove scores.tsv and return exit 2.
        orig_fold_rows = score.fold_rows_for_arm

        def inject_tab(result, exp, arm):
            rows = orig_fold_rows(result, exp, arm)
            if rows and arm == "released":
                rows[0]["arm"] = "released\tbad"
            return rows

        with tempfile.TemporaryDirectory() as tmp:
            exp = common.expect_row()
            doc = common.result(cohort_a())
            expect, results, release = common.write_run(tmp, [(exp, doc)])
            out = os.path.join(tmp, "out")
            so, se = io.StringIO(), io.StringIO()
            with mock.patch.object(score, "fold_rows_for_arm", side_effect=inject_tab), \
                 contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                code = score.main([str(expect), str(results), str(release), out])
            self.assertEqual(code, 2)
            self.assertIn("tab or newline", se.getvalue())
            self.assertTrue(os.path.exists(os.path.join(out, "checks.tsv")))
            self.assertFalse(os.path.exists(os.path.join(out, "scores.tsv")))
            self.assertFalse(os.path.exists(os.path.join(out, "folds.tsv")))

    def test_f6_faults_111_112_113_115_117_118_119_121_n_mic_and_median_checks(self):
        study_plan = {"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": common.VALID_SHA}
        exp_st = common.expect_row(split="study", plan="study-whole", seed=42)

        # Fault 111: report with non-count mic.n (out of i32 range or string) must fail median_check cleanly.
        for bad_n in (1 << 40, "bad"):
            with tempfile.TemporaryDirectory() as tmp:
                doc = common.result(cohort_a(), plan=study_plan)
                expect, results, release = common.write_run(tmp, [(exp_st, doc)])
                rpath = release / "datasets" / f"{exp_st['dataset']}.json"
                rdoc = json.loads(rpath.read_text(encoding="utf-8"))
                rdoc["mic"] = {"n": bad_n}
                rpath.write_text(json.dumps(rdoc), encoding="utf-8")
                out = os.path.join(tmp, "out")
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    code = score.main([str(expect), str(results), str(release), out])
                _, ch = common.read_tsv(os.path.join(out, "checks.tsv"))
                self.assertEqual((code, ch[0]["median_check"], ch[0]["ok"]), (1, "differs", "no"), bad_n)
                self.assertFalse(os.path.exists(os.path.join(out, "scores.tsv")))

        # Fault 112: report without mic/n_mic whose samples list mixes non-null and null mic entries.
        with tempfile.TemporaryDirectory() as tmp:
            exp = common.expect_row()
            doc = common.result(cohort_a())
            expect, results, release = common.write_run(tmp, [(exp, doc)])
            rpath = release / "datasets" / f"{exp['dataset']}.json"
            rdoc = json.loads(rpath.read_text(encoding="utf-8"))
            rdoc.pop("mic", None)
            rdoc.pop("n_mic", None)
            rdoc["samples"] = [{"mic": 1}] * 50 + [{"mic": None}] * 10
            rpath.write_text(json.dumps(rdoc), encoding="utf-8")
            out = os.path.join(tmp, "out")
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                code = score.main([str(expect), str(results), str(release), out])
            _, ch = common.read_tsv(os.path.join(out, "checks.tsv"))
            self.assertEqual((code, ch[0]["median_check"], ch[0]["ok"]), (0, "equal", "yes"))

        # Fault 113: lineage result with n_mic 1 below report's mic.n fails median_check.
        code, checks, scores, _ = run([(common.expect_row(), common.result(cohort_a()))],
                                      report_n_mic=51, preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 115: study report with no mic/n_mic/sample-mic fields fails median_check cleanly (no TypeError).
        with tempfile.TemporaryDirectory() as tmp:
            doc = common.result(cohort_a(), plan=study_plan)
            expect, results, release = common.write_run(tmp, [(exp_st, doc)])
            rpath = release / "datasets" / f"{exp_st['dataset']}.json"
            rdoc = json.loads(rpath.read_text(encoding="utf-8"))
            rdoc.pop("mic", None)
            rdoc.pop("n_mic", None)
            rdoc["samples"] = [{"id": "SYNTHETIC"}]
            rpath.write_text(json.dumps(rdoc), encoding="utf-8")
            out = os.path.join(tmp, "out")
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                code = score.main([str(expect), str(results), str(release), out])
            _, ch = common.read_tsv(os.path.join(out, "checks.tsv"))
            self.assertEqual((code, ch[0]["median_check"], ch[0]["ok"]), (1, "differs", "no"))
            self.assertFalse(os.path.exists(os.path.join(out, "scores.tsv")))

        # Fault 117: study result with n_exact > n_mic (while fold sums balance) fails median_check.
        bad_exact = common.result(cohort_a(), plan=study_plan)
        bad_exact["n_mic"] = 55
        bad_exact["n_exact"] = 56
        for f in bad_exact["folds"]:
            f["train_mic"] = 55 - f["test_mic"]
            f["train_exact"] = 56 - f["test_exact"]
        code, checks, scores, _ = run([(exp_st, bad_exact)], report_n_mic=55, preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 118: train-only study fold with train_exact + test_exact != n_exact fails median_check.
        bad_te = common.result(cohort_a(), plan=study_plan)
        bad_te["n_mic"] = 55
        bad_te["n_exact"] = 35
        for f in bad_te["folds"]:
            f["train_mic"] += 5
            f["train_exact"] += 5
        bad_te["folds"][0]["train_exact"] += 1
        code, checks, scores, _ = run([(exp_st, bad_te)], report_n_mic=55, preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 119: train-only study fold with train_mic + test_mic != n_mic fails median_check.
        bad_tm = common.result(cohort_a(), plan=study_plan)
        bad_tm["n_mic"] = 55
        bad_tm["n_exact"] = 35
        for f in bad_tm["folds"]:
            f["train_mic"] += 5
            f["train_exact"] += 5
        bad_tm["folds"][0]["train_mic"] += 1
        code, checks, scores, _ = run([(exp_st, bad_tm)], report_n_mic=55, preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 121: fold median is None while median_unavailable is None on a train-only study fold.
        bad_fmed = common.result(cohort_a(), plan=study_plan)
        bad_fmed["n_mic"] = 55
        bad_fmed["n_exact"] = 35
        for f in bad_fmed["folds"]:
            f["train_mic"] += 5
            f["train_exact"] += 5
        bad_fmed["folds"][0]["median"] = None
        code, checks, scores, _ = run([(exp_st, bad_fmed)], report_n_mic=55, preseed_stale=True)
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        # Direct unit check isolating line 727 (where rows is empty so row loop does not shadow it).
        direct_fmed = dict(bad_fmed, tested=[])
        self.assertEqual(score.median_check(direct_fmed, exp_st, {"n_mic": 55}), "differs")

    def test_f11_faults_110_123_124_126_143_146_147_bounds_and_types(self):
        # Fault 110: min_support == 2^31 (I32_MAX + 1) must fail format.
        doc_ms = common.result(cohort_a())
        doc_ms["min_support"] = 1 << 31
        code, checks, scores, _ = run([(common.expect_row(), doc_ms)], preseed_stale=True)
        self.assertEqual((code, checks[0]["format"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 123: ordered fold lo/hi outside i32 bounds must fail fold_counts.
        for field, val in (("lo", -(1 << 31) - 1), ("hi", 1 << 31)):
            doc_ord = common.result(cohort_a())
            doc_ord["folds"][0]["ordered"][field] = val
            code, checks, scores, _ = run([(common.expect_row(), doc_ord)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), field)
            self.assertIsNone(scores, field)

        # Fault 124: ordered fold pav_changed negative or bool must fail fold_counts.
        for bad_pav in (-1, True):
            doc_pav = common.result(cohort_a())
            doc_pav["folds"][0]["ordered"]["pav_changed"] = bad_pav
            code, checks, scores, _ = run([(common.expect_row(), doc_pav)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), bad_pav)
            self.assertIsNone(scores, bad_pav)

        # Fault 126: expect.tsv seed outside i32 (2^31) must fail read_expect (exit 2, no checks.tsv).
        with tempfile.TemporaryDirectory() as tmp:
            exp = common.expect_row()
            doc = common.result(cohort_a())
            expect, results, release = common.write_run(tmp, [(exp, doc)])
            expect.write_text(
                expect.read_text(encoding="utf-8").replace("\t42\t", f"\t{1 << 31}\t"),
                encoding="utf-8",
            )
            out = os.path.join(tmp, "out")
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                code = score.main([str(expect), str(results), str(release), out])
            self.assertEqual(code, 2)
            self.assertFalse(os.path.exists(os.path.join(out, "checks.tsv")))

        # Fault 143: breakpoint agreement as string must fail fold_counts.
        doc_bp = common.result(cohort_a())
        doc_bp["folds"][0]["breakpoint"]["agreement"] = "high"
        code, checks, scores, _ = run([(common.expect_row(), doc_bp)], preseed_stale=True)
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 146: tested resistant as int 0/1 instead of bool must fail fold_counts.
        for want_bool, bad_int in ((False, 0), (True, 1)):
            doc_r = common.result(cohort_a())
            target = next(r for r in doc_r["tested"] if r["resistant"] is want_bool)
            target["resistant"] = bad_int
            code, checks, scores, _ = run([(common.expect_row(), doc_r)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), bad_int)
            self.assertIsNone(scores, bad_int)

        # Fault 147: invalid censor string on an AtMost row in a non-probabilistic run (so all counts,
        # medians, predictions, and NLL checks stay valid and ONLY VALID_CENSORS catches it!).
        arms = ("released",)
        exp_rel = common.expect_row(arms="released")
        doc_cen = common.result(cohort_a(), arms=arms)
        target = next(r for r in doc_cen["tested"] if r["censor"] == "AtMost")
        target["censor"] = "Between"
        self.assertFalse(score.fold_counts_equal(doc_cen))
        code, checks, scores, folds = run([(exp_rel, doc_cen)], preseed_stale=True)
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_f12_faults_125_127_136_137_138_139_140_text_and_optional_keys(self):
        # Fault 125: empty cell in expect.tsv fails read_expect (exit 2, no checks.tsv).
        with tempfile.TemporaryDirectory() as tmp:
            exp = common.expect_row()
            doc = common.result(cohort_a())
            expect, results, release = common.write_run(tmp, [(exp, doc)])
            expect.write_text(
                expect.read_text(encoding="utf-8").replace("\tdrug a\t", "\t\t"),
                encoding="utf-8",
            )
            out = os.path.join(tmp, "out")
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                code = score.main([str(expect), str(results), str(release), out])
            self.assertEqual(code, 2)
            self.assertFalse(os.path.exists(os.path.join(out, "checks.tsv")))

        # Fault 127: release report JSON array [] must fail cleanly into checks.tsv (no AttributeError).
        with tempfile.TemporaryDirectory() as tmp:
            exp = common.expect_row()
            doc = common.result(cohort_a())
            expect, results, release = common.write_run(tmp, [(exp, doc)])
            (release / "datasets" / f"{exp['dataset']}.json").write_text("[]", encoding="utf-8")
            out = os.path.join(tmp, "out")
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                code = score.main([str(expect), str(results), str(release), out])
            _, ch = common.read_tsv(os.path.join(out, "checks.tsv"))
            self.assertEqual((code, ch[0]["fingerprint"], ch[0]["ok"]), (1, "differs", "no"))
            self.assertFalse(os.path.exists(os.path.join(out, "scores.tsv")))

        # Fault 136: non-string or empty class_check must fail format.
        for bad_cc in (123, ""):
            doc_cc = common.result(cohort_a())
            doc_cc["class_check"] = bad_cc
            code, checks, scores, _ = run([(common.expect_row(), doc_cc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["format"], checks[0]["ok"]), (1, "differs", "no"), bad_cc)
            self.assertIsNone(scores, bad_cc)

        # Fault 137: negative seconds must fail format.
        doc_sec = common.result(cohort_a())
        doc_sec["seconds"] = -0.1
        code, checks, scores, _ = run([(common.expect_row(), doc_sec)], preseed_stale=True)
        self.assertEqual((code, checks[0]["format"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 138: optional *_unavailable holding non-string truthy value (123 or list) must fail format.
        for bad_unavail in (123, ["bad"]):
            doc_u = common.result(cohort_a(), arm_unavailable={"aft": "failed"})
            doc_u["aft_unavailable"] = bad_unavail
            code, checks, scores, _ = run([(common.expect_row(), doc_u)], preseed_stale=True)
            self.assertEqual((code, checks[0]["format"], checks[0]["ok"]), (1, "differs", "no"), bad_unavail)
            self.assertIsNone(scores, bad_unavail)

        # Fault 139: fold candidates == -1 must fail fold_counts.
        doc_cand = common.result(cohort_a())
        doc_cand["folds"][0]["grouped_holdout"]["candidates"] = -1
        code, checks, scores, _ = run([(common.expect_row(), doc_cand)], preseed_stale=True)
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Fault 140: linear_aft_amr iterations == -1 must fail fold_counts.
        doc_iter = common.result(cohort_a())
        doc_iter["folds"][0]["linear_aft_amr"]["iterations"] = -1
        code, checks, scores, _ = run([(common.expect_row(), doc_iter)], preseed_stale=True)
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)


class Ruling87FixesAndFaultKillersScore(unittest.TestCase):
    def test_ruling87_f2_strict_allowlists_on_all_six_newly_allowlisted_objects(self):
        tag = "SYNTH" + "_ID_" + "0000017" + "." + "1"
        study_plan = {"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": common.VALID_SHA}
        exp_lin = common.expect_row()
        exp_st = common.expect_row(split="study", plan="study-whole", seed=42)

        lineage_cases = [
            ("top_level_extra_key", "format", lambda d: d.__setitem__("note", tag)),
            ("plan_lineage_extra_key", "plan_and_arms", lambda d: d["plan"].__setitem__("note", tag)),
            ("plan_lineage_cross_variant_scheme", "plan_and_arms",
             lambda d: d["plan"].__setitem__("scheme", "study-whole")),
            ("fold_extra_key", "fold_counts", lambda d: d["folds"][0].__setitem__("note", tag)),
            ("breakpoint_extra_key", "fold_counts", lambda d: d["folds"][0]["breakpoint"].__setitem__("note", tag)),
            ("censored_screen_extra_key", "fold_counts",
             lambda d: d["folds"][0]["censored_screen"]["screen"].__setitem__("note", tag)),
            ("aft_screen_extra_key", "fold_counts",
             lambda d: d["folds"][0]["aft"]["screen"].__setitem__("note", tag)),
            ("aft_amr_screen_extra_key", "fold_counts",
             lambda d: d["folds"][0]["aft_amr"]["screen"].__setitem__("note", tag)),
            ("base_screen_extra_key", "fold_counts",
             lambda d: d["folds"][0]["amr_plus_k31_resid"]["base_screen"].__setitem__("note", tag)),
            ("tested_row_extra_key", "fold_counts", lambda d: d["tested"][0].__setitem__("note", tag)),
        ]
        for label, check_col, mutate in lineage_cases:
            doc = common.result(cohort_a())
            mutate(doc)
            code, checks, scores, folds = run([(exp_lin, doc)], preseed_stale=True)
            self.assertEqual((code, checks[0][check_col], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

        study_cases = [
            ("plan_study_extra_key", lambda d: d["plan"].__setitem__("note", tag)),
            ("plan_study_cross_variant_seed", lambda d: d["plan"].__setitem__("seed", 42)),
            ("plan_study_missing_sha", lambda d: d["plan"].pop("fold_file_sha256")),
            ("plan_study_text_sha", lambda d: d["plan"].__setitem__("fold_file_sha256", tag)),
            ("plan_study_short_sha", lambda d: d["plan"].__setitem__("fold_file_sha256", "a" * 63)),
            ("plan_study_upper_sha", lambda d: d["plan"].__setitem__("fold_file_sha256", "A" * 64)),
            ("plan_study_int_sha", lambda d: d["plan"].__setitem__("fold_file_sha256", 123)),
        ]
        for label, mutate in study_cases:
            doc = common.result(cohort_a(), plan=dict(study_plan))
            mutate(doc)
            code, checks, scores, folds = run([(exp_st, doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["plan_and_arms"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

        # Non-AMR run must refuse non-null program_inputs.
        non_amr = ("released", "ordered", "grouped-holdout", "censored-screen", "aft")
        exp_na = common.expect_row(arms=",".join(non_amr))
        doc_na = common.result(cohort_a(), arms=non_amr, prog_inputs=common.program_inputs(60))
        code, checks, scores, folds = run([(exp_na, doc_na)], preseed_stale=True)
        self.assertEqual((code, checks[0]["program_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_ruling87_f6_input_fingerprint_and_screen_field_validation(self):
        tag = "SYNTH" + "_ID_" + "0000017" + "." + "1"
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")
        s42_ok = common.result(cohort_a(), seed=42)

        # Seed 43..47 input_fingerprint MUST match 16-char lowercase hex FNV-1a (src/fnv.rs).
        for bad_fp in (tag, "not-a-hex-digest", "a" * 15, "a" * 17, "A" * 16, 123):
            s43_bad = common.result(cohort_a(), seed=43, fingerprint=bad_fp)
            code, checks, scores, folds = run([(exp42, s42_ok), (exp43, s43_bad)], preseed_stale=True)
            self.assertEqual((code, checks[0]["ok"], checks[1]["fingerprint"], checks[1]["ok"]),
                             (1, "yes", "differs", "no"), repr(bad_fp))
            self.assertIsNone(scores, repr(bad_fp))
            self.assertIsNone(folds, repr(bad_fp))

        # Seed 42 with non-hex input_fingerprint cannot become a probe-confirmed anchor for seed 43.
        s42_bad_fp = common.result(cohort_a(), seed=42, fingerprint="nothex1234567890")
        s43_ok = common.result(cohort_a(), seed=43)
        probe_doc = common.result(cohort_a(), seed=42, fingerprint=common.DEFAULT_FP)
        code, checks, scores, _ = run(
            [(exp42, s42_bad_fp), (exp43, s43_ok)],
            probe={"synthia_coli__drug_a.lineage-s42.mic.json": probe_doc},
            preseed_stale=True,
        )
        self.assertEqual(
            (code, checks[0]["fingerprint"], checks[1]["fingerprint"], checks[0]["ok"], checks[1]["ok"]),
            (1, "differs", "differs", "no", "no"),
        )
        self.assertIsNone(scores)

        # Release report with non-hex input_fingerprint is refused by at_release_settings too.
        self.assertFalse(score.at_release_settings(
            {"eval_config": common.settings(42), "input_fingerprint": "f00d"},
            {"eval_config": common.settings(42), "input_fingerprint": "f00d"},
        ))

        # screen and base_screen validation: fit_samples, comparable_samples, comparable_pairs, fallback.
        screen_bad_cases = [
            ("screen_not_dict", lambda d: d["folds"][0]["aft"].__setitem__("screen", "bad")),
            ("screen_null", lambda d: d["folds"][0]["aft"].__setitem__("screen", None)),
            ("base_screen_not_dict", lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("base_screen", [])),
            ("screen_missing_fit_samples", lambda d: d["folds"][0]["aft"]["screen"].pop("fit_samples")),
            ("screen_missing_comp_samples", lambda d: d["folds"][0]["aft"]["screen"].pop("comparable_samples")),
            ("screen_missing_comp_pairs", lambda d: d["folds"][0]["aft"]["screen"].pop("comparable_pairs")),
            ("screen_fit_samples_text", lambda d: d["folds"][0]["aft"]["screen"].__setitem__("fit_samples", tag)),
            ("base_screen_fit_samples_text",
             lambda d: d["folds"][0]["amr_plus_k31_resid"]["base_screen"].__setitem__("fit_samples", tag)),
            ("screen_fit_samples_neg", lambda d: d["folds"][0]["aft"]["screen"].__setitem__("fit_samples", -1)),
            ("screen_fit_samples_bool", lambda d: d["folds"][0]["aft"]["screen"].__setitem__("fit_samples", True)),
            ("screen_comp_samples_text",
             lambda d: d["folds"][0]["censored_screen"]["screen"].__setitem__("comparable_samples", tag)),
            ("screen_comp_pairs_text",
             lambda d: d["folds"][0]["aft_amr"]["screen"].__setitem__("comparable_pairs", tag)),
            ("screen_comp_pairs_neg",
             lambda d: d["folds"][0]["aft_amr"]["screen"].__setitem__("comparable_pairs", -1)),
            ("screen_comp_pairs_bool",
             lambda d: d["folds"][0]["aft_amr"]["screen"].__setitem__("comparable_pairs", False)),
            ("screen_comp_pairs_over_u64",
             lambda d: d["folds"][0]["aft_amr"]["screen"].__setitem__("comparable_pairs", 1 << 64)),
            ("screen_fallback_empty",
             lambda d: d["folds"][0]["aft"]["screen"].__setitem__("fallback", "")),
            ("base_screen_fallback_int",
             lambda d: d["folds"][0]["amr_plus_k31_resid"]["base_screen"].__setitem__("fallback", 7)),
        ]
        for label, mutate in screen_bad_cases:
            doc = common.result(cohort_a())
            mutate(doc)
            code, checks, scores, folds = run([(exp42, doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

        # Realistic u64 comparable_pairs above I32_MAX (e.g. 70,000+ genomes) MUST pass.
        doc_big_pairs = common.result(cohort_a())
        doc_big_pairs["folds"][0]["aft"]["screen"]["comparable_pairs"] = 2_500_000_000
        code, checks, scores, _ = run([(exp42, doc_big_pairs)])
        self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (0, "equal", "yes"))
        self.assertIsNotNone(scores)

        # Unavailable probabilistic arms with non-numeric/negative NLL or wrong base_arm in fold dicts
        # MUST still be refused by _valid_fold_metadata (even though nll_check / zero_tree_check skip them).
        unavail_fold_bad = [
            ("unavail_aft_val_nll_text", "aft", lambda d: d["folds"][0]["aft"].__setitem__("val_nll", tag)),
            ("unavail_aft_test_nll_neg", "aft", lambda d: d["folds"][0]["aft"].__setitem__("test_nll", -0.1)),
            ("unavail_lin_val_nll_text", "linear-aft-amr",
             lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("val_nll", tag)),
            ("unavail_lin_test_nll_neg", "linear-aft-amr",
             lambda d: d["folds"][0]["linear_aft_amr"].__setitem__("test_nll", -0.1)),
            ("unavail_resid_base_arm_text", "amr-plus-k31-resid",
             lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("base_arm", tag)),
            ("unavail_resid_base_val_nll_text", "amr-plus-k31-resid",
             lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("base_val_nll", tag)),
            ("unavail_resid_val_nll_neg", "amr-plus-k31-resid",
             lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("val_nll", -0.1)),
            ("unavail_resid_test_nll_text", "amr-plus-k31-resid",
             lambda d: d["folds"][0]["amr_plus_k31_resid"].__setitem__("test_nll", tag)),
        ]
        for label, uarm, mutate in unavail_fold_bad:
            doc = common.result(cohort_a())
            ukey = score.ARM_BY_NAME[uarm].json_key
            doc[f"{ukey}_unavailable"] = "arm failed"
            for r in doc["tested"]:
                r.pop(ukey, None)
            mutate(doc)
            code, checks, scores, folds = run([(exp42, doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

        # Direct zero_tree_check call confirms its own base_arm != "aft-amr" guard independently.
        bad_base = common.result(cohort_a())
        bad_base["folds"][1]["amr_plus_k31_resid"]["base_arm"] = "aft"
        self.assertEqual(score.zero_tree_check(bad_base), "differs")

    def test_ruling87_f6_zero_extra_free_text_bypasses_outside_free_text_paths(self):
        tag = "SYNTH" + "_ID_" + "0000017" + "." + "1"
        allowed_free_text = set(score.FREE_TEXT_RESULT_PATHS)

        # Walk every leaf key across both a lineage seed-43 result (anchored by seed-42) and a
        # study result, plus an extra sibling key at every dict node; assert ONLY paths listed in
        # FREE_TEXT_RESULT_PATHS pass validation with exit 0!
        def collect_leaf_paths(obj, prefix=()):
            out = []
            if isinstance(obj, dict):
                out.append((*prefix, "__extra_probe_key__"))
                for k, v in obj.items():
                    if isinstance(v, dict):
                        out.extend(collect_leaf_paths(v, (*prefix, k)))
                    elif isinstance(v, list) and v and isinstance(v[0], dict):
                        out.extend(collect_leaf_paths(v[0], (*prefix, k, 0)))
                    else:
                        out.append((*prefix, k))
            return out

        def set_path(obj, path_tuple, value):
            cur = obj
            for seg in path_tuple[:-1]:
                cur = cur[seg]
            cur[path_tuple[-1]] = value

        def normalize_path(path_tuple):
            return ".".join(str(seg) for seg in path_tuple if not isinstance(seg, int))

        # 1. Lineage seed 43 (anchored by seed 42) covers every top-level, plan.lineage,
        #    eval_config, program_inputs, fold, breakpoint, ordered, arm fold, holdout,
        #    screen/base_screen, and tested row leaf.
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")
        s42 = common.result(cohort_a(), seed=42)
        base43 = common.result(cohort_a(), seed=43)
        passing_norm = set()
        for p in collect_leaf_paths(base43):
            doc = common.result(cohort_a(), seed=43)
            set_path(doc, p, tag)
            code, _, _, _ = run([(exp42, s42), (exp43, doc)])
            norm = normalize_path(p)
            if code == 0:
                passing_norm.add(norm)
                self.assertIn(norm, allowed_free_text, f"unexpected free-text bypass at {p!r}")

        # 2. Study plan covers plan.fold-file leaves (kind, scheme, fold_file_sha256, extra).
        study_plan = {"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": common.VALID_SHA}
        exp_st = common.expect_row(split="study", plan="study-whole", seed=42)
        for p in collect_leaf_paths(study_plan, ("plan",)):
            doc = common.result(cohort_a(), plan=dict(study_plan))
            set_path(doc, p, tag)
            code, _, _, _ = run([(exp_st, doc)])
            self.assertNotEqual(code, 0, f"unexpected study plan free-text bypass at {p!r}")

        # Every non-unavailable free-text path in a normal passing run MUST be in FREE_TEXT_RESULT_PATHS
        # (and removing class_check from FREE_TEXT_RESULT_PATHS fails!).
        self.assertTrue(passing_norm.issubset(allowed_free_text))
        self.assertIn("class_check", passing_norm)
        # The version field is a digest, so the tag there is refused and no program_inputs path passes text.
        self.assertIn("catalog_version_sha256", base43["program_inputs"])
        self.assertEqual({p for p in passing_norm if p.startswith("program_inputs")}, set())
        self.assertEqual({p for p in allowed_free_text if p.startswith("program_inputs")}, set())

    def test_ruling87_f3_holdout_and_ordered_note_extra_key_refused(self):
        # Kills rvk227c faults 207 (holdout "note") and 209 (ordered "note").
        for label, mutate in (
            ("holdout_note", lambda d: d["folds"][0]["aft"]["holdout"].__setitem__("note", "extra")),
            ("ordered_note", lambda d: d["folds"][0]["ordered"].__setitem__("note", "extra")),
        ):
            doc = common.result(cohort_a())
            mutate(doc)
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]), (1, "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)

    def test_ruling87_f4_all_nine_arms_folds_tsv_copied_columns_exact(self):
        # Kills rvk227c faults 220 (aft-amr trees), 222 (censored-screen holdout),
        # 249 (holdout groups vs fit_mic), and 253 (holdout fallback None -> "None").
        doc = common.result(
            cohort_a(),
            holdout_fallbacks=(None, "few_groups_fallback_copy_groups", None, None, None),
        )
        # Put explicit JSON null fallback on fold 2 while fold 0 omits "fallback" entirely.
        for arm_key in ("grouped_holdout", "censored_screen", "aft", "aft_amr", "linear_aft_amr", "amr_plus_k31_resid"):
            doc["folds"][2][arm_key]["holdout"]["fallback"] = None
            for f in range(5):
                h = doc["folds"][f][arm_key]["holdout"]
                self.assertNotEqual(h["groups"], h["fit_mic"], (f, arm_key))

        code, checks, scores, folds = run([(common.expect_row(), doc)])
        self.assertEqual((code, checks[0]["ok"]), (0, "yes"))
        self.assertIsNotNone(scores)
        _, frows = folds
        by_fa = {(int(r["fold"]), r["arm"]): r for r in frows}
        self.assertEqual(len(by_fa), 5 * len(score.ARMS))

        for f, fold in enumerate(doc["folds"]):
            for arm_name in score.ARMS:
                row = by_fa[(f, arm_name)]
                if arm_name == "released":
                    want = ("", "", str(fold["released_trees"]), "", "", "", "")
                elif arm_name in ("ordered", "median"):
                    want = ("", "", "", "", "", "", "")
                elif arm_name == "grouped-holdout":
                    af = fold["grouped_holdout"]
                    h = af["holdout"]
                    want = ("", "", str(af["trees"]), "", h["unit"], str(h["groups"]), h.get("fallback") or "")
                elif arm_name == "censored-screen":
                    af = fold["censored_screen"]
                    h = af["holdout"]
                    want = ("", "", str(af["trees"]), "", h["unit"], str(h["groups"]), h.get("fallback") or "")
                elif arm_name == "aft":
                    af = fold["aft"]
                    h = af["holdout"]
                    want = (
                        f"{float(af['sigma']):.12g}", "", str(af["trees"]), "",
                        h["unit"], str(h["groups"]), h.get("fallback") or "",
                    )
                elif arm_name == "aft-amr":
                    af = fold["aft_amr"]
                    h = af["holdout"]
                    want = (
                        f"{float(af['sigma']):.12g}", "", str(af["trees"]), "",
                        h["unit"], str(h["groups"]), h.get("fallback") or "",
                    )
                elif arm_name == "linear-aft-amr":
                    af = fold["linear_aft_amr"]
                    h = af["holdout"]
                    want = (
                        f"{float(af['sigma']):.12g}", f"{float(af['lambda']):.12g}", "", "",
                        h["unit"], str(h["groups"]), h.get("fallback") or "",
                    )
                elif arm_name == "amr-plus-k31-resid":
                    af = fold["amr_plus_k31_resid"]
                    h = af["holdout"]
                    want = (
                        f"{float(af['sigma']):.12g}", "", str(af["base_trees"]), str(af["residual_trees"]),
                        h["unit"], str(h["groups"]), h.get("fallback") or "",
                    )
                else:
                    raise AssertionError(arm_name)
                got = (
                    row["sigma"], row["lambda"], row["trees"], row["residual_trees"],
                    row["holdout_unit"], row["holdout_groups"], row["holdout_fallback"],
                )
                self.assertEqual(got, want, (f, arm_name))
                self.assertNotEqual(row["holdout_fallback"], "None", (f, arm_name))

    def test_ruling87_f7_empty_required_unavailable_and_twelve_digit_sigma_lambda(self):
        # Kills rvk227c fault 230: empty string "" in released_unavailable (and all REQUIRED_UNAVAILABLE_KEYS).
        for key in score.REQUIRED_UNAVAILABLE_KEYS:
            doc = common.result(cohort_a())
            doc[key] = ""
            code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
            self.assertEqual((code, checks[0]["format"], checks[0]["ok"]), (1, "differs", "no"), key)
            self.assertIsNone(scores, key)
            self.assertIsNone(folds, key)

        # Kills rvk227c faults 251 and 252: 9+ significant digit sigma and lambda preserve .12g precision.
        sig_aft = 0.123456789
        sig_amr = 0.234567891
        sig_lin = 0.345678912
        lam_hi = 0.987654321
        doc_prec = common.result(
            cohort_a(),
            sigmas={
                "aft": (sig_aft, 1.0, 1.5, 1.0, 0.5),
                "aft-amr": (sig_amr, 0.5, 1.5, 1.0, 0.5),
                "linear-aft-amr": (sig_lin, 1.0, 1.5, 0.5, 1.0),
                "amr-plus-k31-resid": (sig_amr, 0.5, 1.5, 1.0, 0.5),
            },
            lambdas=(lam_hi, 0.1, 1.0, 1.0, 0.01),
        )
        code, checks, _, folds = run([(common.expect_row(), doc_prec)])
        self.assertEqual((code, checks[0]["ok"]), (0, "yes"))
        by_fa = {(int(r["fold"]), r["arm"]): r for r in folds[1]}
        self.assertEqual(by_fa[(0, "aft")]["sigma"], "0.123456789")
        self.assertEqual(by_fa[(0, "aft-amr")]["sigma"], "0.234567891")
        self.assertEqual(by_fa[(0, "amr-plus-k31-resid")]["sigma"], "0.234567891")
        self.assertEqual(by_fa[(0, "linear-aft-amr")]["sigma"], "0.345678912")
        self.assertEqual(by_fa[(0, "linear-aft-amr")]["lambda"], "0.987654321")

    def test_ruling87_info_wrong_arg_count_exits_3_with_usage(self):
        for argv in ([], ["a", "b", "c"], ["a", "b", "c", "d", "e", "f"]):
            so, se = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                code = score.main(argv)
            self.assertEqual(code, 3, argv)
            self.assertEqual(so.getvalue(), "", argv)
            self.assertIn("scripts/mic-aft/score.py", se.getvalue(), argv)


class Ruling91FixesAndFaultKillersScore(unittest.TestCase):
    def test_ruling91_f2_eval_config_strict_allowlist_and_types_refuse_text_in_both_files(self):
        tag = "SYNTH" + "_ID_" + "0000017" + "." + "1"
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")

        # 1. Full real Rust EvalConfig (default, learner_seed, tie_rule, u64 max seed) MUST pass.
        for label, cfg in [
            ("default_full", common.full_eval_config(42)),
            ("with_learner_seed", common.full_eval_config(42, learner_seed=99)),
            ("with_null_learner_seed", dict(common.full_eval_config(42), learner_seed=None)),
            ("with_tie_exact", common.full_eval_config(42, tie_rule="exact")),
            ("with_tie_float", common.full_eval_config(42, tie_rule="float")),
        ]:
            doc = common.result(cohort_a(), seed=42)
            doc["eval_config"] = cfg
            code, checks, scores, folds = run([(exp42, doc)], report_eval_config=cfg)
            self.assertEqual((code, checks[0]["format"], checks[0]["fingerprint"], checks[0]["ok"]),
                             (0, "ok", "equal", "yes"), label)
            self.assertIsNotNone(scores, label)
            self.assertIsNotNone(folds, label)

        # Full EvalConfig across lineage seed 42 + seed 43 anchor.
        cfg42 = common.full_eval_config(42)
        cfg43 = common.full_eval_config(43)
        s42 = common.result(cohort_a(), seed=42)
        s42["eval_config"] = cfg42
        s43 = common.result(cohort_a(), seed=43)
        s43["eval_config"] = cfg43
        code, checks, scores, _ = run([(exp42, s42), (exp43, s43)], report_eval_config=cfg42)
        self.assertEqual((code, checks[0]["ok"], checks[1]["fingerprint"], checks[1]["ok"]),
                         (0, "yes", "seed 43, cohort as at 42", "yes"))
        self.assertIsNotNone(scores)

        # Boundary u64 max on EvalConfig integer fields passes cleanly.
        cfg_u64 = common.full_eval_config(score.U64_MAX, learner_seed=score.U64_MAX)
        self.assertTrue(score._valid_eval_config(cfg_u64))
        self.assertEqual(score.VALID_TIE_RULES, frozenset({"float", "exact"}))

        # 2. Bad eval_config carried in BOTH result AND release report MUST fail format and fingerprint
        #    with exit 1, 0 tables written, and 0 stale tables left.
        bad_configs = [
            ("extra_top_key", lambda c: c.__setitem__("note", tag)),
            ("extra_forest_key", lambda c: c["forest"].__setitem__("note", tag)),
            ("extra_gbt_key", lambda c: c["gbt"].__setitem__("note", tag)),
            ("missing_seed", lambda c: c.pop("seed")),
            ("forest_not_dict", lambda c: c.__setitem__("forest", tag)),
            ("forest_null", lambda c: c.__setitem__("forest", None)),
            ("gbt_not_dict", lambda c: c.__setitem__("gbt", [])),
            ("gbt_null", lambda c: c.__setitem__("gbt", None)),
            ("tie_rule_text", lambda c: c.__setitem__("tie_rule", tag)),
            ("tie_rule_note", lambda c: c.__setitem__("tie_rule", "note")),
            ("tie_rule_empty", lambda c: c.__setitem__("tie_rule", "")),
            ("tie_rule_upper", lambda c: c.__setitem__("tie_rule", "Exact")),
            ("tie_rule_null", lambda c: c.__setitem__("tie_rule", None)),
            ("tie_rule_int", lambda c: c.__setitem__("tie_rule", 1)),
            ("learner_seed_text", lambda c: c.__setitem__("learner_seed", tag)),
            ("learner_seed_bool", lambda c: c.__setitem__("learner_seed", True)),
            ("learner_seed_neg", lambda c: c.__setitem__("learner_seed", -1)),
            ("learner_seed_over_u64", lambda c: c.__setitem__("learner_seed", 1 << 64)),
        ]
        top_int_keys = (
            "folds", "inner_folds", "scm_max_rules", "cart_max_depth",
            "screened_features", "lasso_lambdas", "seed",
        )
        forest_int_keys = ("n_trees", "max_depth", "min_leaf")
        forest_float_keys = ("subsample",)
        gbt_int_keys = ("rounds", "max_depth", "patience")
        gbt_float_keys = ("learning_rate", "lambda", "min_child_weight", "colsample")
        for k in top_int_keys:
            for vname, val in (("text", tag), ("bool", True), ("neg", -1), ("float", 1.5),
                               ("null", None), ("over_u64", 1 << 64)):
                bad_configs.append((f"top_{k}_{vname}", lambda c, key=k, v=val: c.__setitem__(key, v)))
        for k in forest_int_keys:
            for vname, val in (("text", tag), ("bool", True), ("neg", -1), ("float", 1.5),
                               ("null", None), ("over_u64", 1 << 64)):
                bad_configs.append((f"forest_{k}_{vname}", lambda c, key=k, v=val: c["forest"].__setitem__(key, v)))
        for k in forest_float_keys:
            for vname, val in (("text", tag), ("bool", True), ("null", None),
                               ("nan", float("nan")), ("inf", float("inf")), ("huge", 10 ** 400)):
                bad_configs.append((f"forest_{k}_{vname}", lambda c, key=k, v=val: c["forest"].__setitem__(key, v)))
        for k in gbt_int_keys:
            for vname, val in (("text", tag), ("bool", True), ("neg", -1), ("float", 1.5),
                               ("null", None), ("over_u64", 1 << 64)):
                bad_configs.append((f"gbt_{k}_{vname}", lambda c, key=k, v=val: c["gbt"].__setitem__(key, v)))
        for k in gbt_float_keys:
            for vname, val in (("text", tag), ("bool", True), ("null", None),
                               ("nan", float("nan")), ("inf", float("inf")), ("huge", 10 ** 400)):
                bad_configs.append((f"gbt_{k}_{vname}", lambda c, key=k, v=val: c["gbt"].__setitem__(key, v)))

        for label, mutate in bad_configs:
            bad_cfg = common.full_eval_config(42)
            mutate(bad_cfg)
            self.assertFalse(score._valid_eval_config(bad_cfg), label)
            doc = common.result(cohort_a(), seed=42)
            doc["eval_config"] = bad_cfg
            code, checks, scores, folds = run(
                [(exp42, doc)],
                report_eval_config=bad_cfg,
                preseed_stale=True,
            )
            self.assertEqual((code, checks[0]["format"], checks[0]["fingerprint"], checks[0]["ok"]),
                             (1, "differs", "differs", "no"), label)
            self.assertIsNone(scores, label)
            self.assertIsNone(folds, label)
            for v in checks[0].values():
                self.assertNotIn(tag, str(v), label)

        # Non-dict eval_config in BOTH result and report fails cleanly.
        for bad_top in ("bad", None, []):
            doc = common.result(cohort_a(), seed=42)
            doc["eval_config"] = bad_top
            code, checks, scores, folds = run(
                [(exp42, doc)],
                report_eval_config=bad_top,
                preseed_stale=True,
            )
            self.assertEqual((code, checks[0]["format"], checks[0]["fingerprint"], checks[0]["ok"]),
                             (1, "differs", "differs", "no"), repr(bad_top))
            self.assertIsNone(scores, repr(bad_top))
            self.assertIsNone(folds, repr(bad_top))

        # 3. Report-side validation and Python bool==int equality traps (1 == True, 42 == 42.0):
        #    at_release_settings, probe_confirms, and fingerprint_check MUST reject every one.
        rep_int = {"eval_config": common.full_eval_config(1), "input_fingerprint": common.DEFAULT_FP}
        res_bool = {"eval_config": common.full_eval_config(True), "input_fingerprint": common.DEFAULT_FP}
        self.assertEqual(rep_int["eval_config"], res_bool["eval_config"])
        self.assertFalse(score.at_release_settings(res_bool, rep_int))
        self.assertFalse(score.at_release_settings(rep_int, res_bool))
        self.assertEqual(score.fingerprint_check(res_bool, exp42, rep_int, None), "differs")
        self.assertEqual(score.fingerprint_check(rep_int, exp42, res_bool, None), "differs")

        # Report with invalid seed="bad" cannot validate a seed-43 result whose non-seed keys match.
        rep_bad_seed = {"eval_config": {"folds": 5, "seed": "bad"}, "input_fingerprint": common.DEFAULT_FP}
        s43_plain = common.result(cohort_a(), seed=43)
        s43_plain["eval_config"] = {"folds": 5, "seed": 43}
        self.assertEqual(score.fingerprint_check(s43_plain, exp43, rep_bad_seed, s42), "differs")

        # Seed-43 result with bool folds=True vs valid report folds=1 (True == 1 in Python!)
        # and rebuilt breakpoint with bool seed=True vs valid report seed=1 MUST both return "differs".
        rep_folds1 = {"eval_config": {"folds": 1, "seed": 42}, "input_fingerprint": common.DEFAULT_FP}
        s43_bool_folds = common.result(cohort_a(), seed=43)
        s43_bool_folds["eval_config"] = {"folds": True, "seed": 43}
        self.assertEqual(score.fingerprint_check(s43_bool_folds, exp43, rep_folds1, s42), "differs")
        res_bool_rebuilt = {"eval_config": common.full_eval_config(True), "input_fingerprint": "beef000000000001"}
        self.assertEqual(
            score.fingerprint_check(res_bool_rebuilt, exp42, rep_int, None, rebuilt="beef000000000001"),
            "differs",
        )

        # probe_confirms rejects result with bool seed=True even when probe & report share valid seed=1.
        with tempfile.TemporaryDirectory() as tmp:
            probe_doc = common.result(cohort_a(), seed=1, fingerprint=common.DEFAULT_FP)
            probe_doc["eval_config"] = common.full_eval_config(1)
            res_probe = common.result(cohort_a(), seed=1, fingerprint="beef000000000001")
            res_probe["eval_config"] = common.full_eval_config(True)
            pfile = pathlib.Path(tmp, f"{exp42['dataset']}.lineage-s42.mic.json")
            pfile.write_text(json.dumps(probe_doc), encoding="utf-8")
            self.assertFalse(score.probe_confirms(res_probe, rep_int, tmp, exp42["dataset"]))

    def test_ruling91_f5_fault_n24_trailing_newline_fingerprint_rejected(self):
        # Kills rvk227d Fault N24 (FINGERPRINT_RE.fullmatch -> FINGERPRINT_RE.match):
        # Python's `$` matches before a final newline, so match() passes "0123456789abcdef\n".
        nl_fp = "0123456789abcdef\n"
        self.assertFalse(score.is_valid_fingerprint(nl_fp))

        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        s42_ok = common.result(cohort_a(), seed=42)
        for seed in (43, 44, 45, 46, 47):
            exp_s = common.expect_row(seed=seed, plan=f"lineage-s{seed}")
            s_bad = common.result(cohort_a(), seed=seed, fingerprint=nl_fp)
            code, checks, scores, folds = run([(exp42, s42_ok), (exp_s, s_bad)], preseed_stale=True)
            self.assertEqual((code, checks[0]["ok"], checks[1]["fingerprint"], checks[1]["ok"]),
                             (1, "yes", "differs", "no"), seed)
            self.assertIsNone(scores, seed)
            self.assertIsNone(folds, seed)

        # Also refused at seed 42 even when BOTH result and release report carry the newline.
        s42_nl = common.result(cohort_a(), seed=42, fingerprint=nl_fp)
        code, checks, scores, folds = run(
            [(exp42, s42_nl)],
            report_fingerprint=nl_fp,
            preseed_stale=True,
        )
        self.assertEqual((code, checks[0]["fingerprint"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)
        self.assertIsNone(folds)

    def test_ruling91_f6_fault_n34_u64_max_comparable_pairs_passes_and_plus_one_fails(self):
        # Kills rvk227d Fault N34 (0 <= value <= U64_MAX -> 0 <= value < U64_MAX)
        # and Fault N35 (U64_MAX = (1 << 64) - 1 -> (1 << 64)).
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        u64_max = (1 << 64) - 1
        self.assertTrue(score.is_u64(0))
        self.assertTrue(score.is_u64(u64_max))
        self.assertFalse(score.is_u64(-1))
        self.assertFalse(score.is_u64(1 << 64))

        for fold_key, screen_key in score.FOLD_SCREEN_FIELDS:
            doc_max = common.result(cohort_a())
            doc_max["folds"][0][fold_key][screen_key]["comparable_pairs"] = u64_max
            code, checks, scores, folds = run([(exp42, doc_max)])
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]),
                             (0, "equal", "yes"), (fold_key, screen_key))
            self.assertIsNotNone(scores)
            self.assertIsNotNone(folds)

            doc_over = common.result(cohort_a())
            doc_over["folds"][0][fold_key][screen_key]["comparable_pairs"] = 1 << 64
            code, checks, scores, folds = run([(exp42, doc_over)], preseed_stale=True)
            self.assertEqual((code, checks[0]["fold_counts"], checks[0]["ok"]),
                             (1, "differs", "no"), (fold_key, screen_key))
            self.assertIsNone(scores)
            self.assertIsNone(folds)


class Ruling95FollowUpsScore(unittest.TestCase):
    """SYNTHETIC eval_config cases, each carried in both the result and the release report."""

    def score_config(self, cfg):
        doc = common.result(cohort_a(), seed=42)
        doc["eval_config"] = cfg
        code, checks, scores, folds = run([(common.expect_row(), doc)], report_eval_config=cfg,
                                          preseed_stale=True)
        return (code, checks[0]["format"], checks[0]["fingerprint"], checks[0]["ok"]), scores, folds

    def test_ruling95_f02_f04_f06_extra_eval_config_key_holding_a_number_refused(self):
        for place, value in (("top", 7), ("top", 0.5), ("forest", 7), ("forest", 0.5),
                             ("gbt", 3), ("gbt", 0.5)):
            cfg = common.full_eval_config(42)
            (cfg if place == "top" else cfg[place])["note"] = value
            cells, scores, folds = self.score_config(cfg)
            self.assertEqual(cells, (1, "differs", "differs", "no"), (place, value))
            self.assertIsNone(scores, (place, value))
            self.assertIsNone(folds, (place, value))

    def test_ruling95_f12_inner_usize_settings_take_2_to_31_and_more(self):
        for place, key, value in (("forest", "n_trees", 1 << 31), ("gbt", "rounds", 1 << 40),
                                  ("gbt", "patience", (1 << 64) - 1)):
            cfg = common.full_eval_config(42)
            cfg[place][key] = value
            cells, scores, folds = self.score_config(cfg)
            self.assertEqual(cells, (0, "ok", "equal", "yes"), (place, key, value))
            self.assertIsNotNone(scores, (place, key, value))

    def test_ruling95_f20_list_or_object_tie_rule_fails_without_a_traceback(self):
        # score.main runs in this process, so a traceback would end the test with an error.
        for value in (["exact"], {"exact": 1}):
            cfg = common.full_eval_config(42)
            cfg["tie_rule"] = value
            cells, scores, folds = self.score_config(cfg)
            self.assertEqual(cells, (1, "differs", "differs", "no"), repr(value))
            self.assertIsNone(scores, repr(value))
            self.assertIsNone(folds, repr(value))

    def test_ruling95_u32_settings_take_2_to_32_minus_1_and_refuse_2_to_32(self):
        # cart_max_depth, forest max_depth and min_leaf, and gbt max_depth are u32 in src/learn/.
        for place, key in (("top", "cart_max_depth"), ("forest", "max_depth"), ("forest", "min_leaf"),
                           ("gbt", "max_depth")):
            for value, want in ((0, (0, "ok", "equal", "yes")),
                                ((1 << 32) - 1, (0, "ok", "equal", "yes")),
                                (1 << 32, (1, "differs", "differs", "no"))):
                cfg = common.full_eval_config(42)
                (cfg if place == "top" else cfg[place])[key] = value
                cells, scores, folds = self.score_config(cfg)
                self.assertEqual(cells, want, (place, key, value))
                self.assertEqual((scores is None, folds is None), (cells[0] == 1,) * 2, (place, key, value))


class Ruling114PlanChecksScore(unittest.TestCase):
    def test_ruling114_seed_42_result_relabelled_as_seed_43_fails_plan_and_arms(self):
        # SYNTHETIC: cohort_a drawn at seed 42 with plan.seed alone changed to 43,
        # scored against a lineage-s43 row. Its settings and fingerprint are the
        # release's, so the fingerprint check reads it as equal.
        exp42 = common.expect_row(seed=42, plan="lineage-s42")
        exp43 = common.expect_row(seed=43, plan="lineage-s43")
        s42 = common.result(cohort_a(), seed=42)
        relabelled = common.result(cohort_a(), seed=42)
        relabelled["plan"]["seed"] = 43
        code, checks, scores, folds = run([(exp42, s42), (exp43, relabelled)], preseed_stale=True)
        self.assertEqual(
            (code, checks[0]["ok"], checks[1]["fingerprint"], checks[1]["plan_and_arms"], checks[1]["ok"]),
            (1, "yes", "equal", "differs", "no"),
        )
        self.assertIsNone(scores)
        self.assertIsNone(folds)

        # The same relabel to a seed above 43 and to one below 42 fails too.
        for seed in (44, 41):
            exp = common.expect_row(seed=seed, plan=f"lineage-s{seed}")
            other = common.result(cohort_a(), seed=42)
            other["plan"]["seed"] = seed
            code, checks, scores, folds = run([(exp42, s42), (exp, other)])
            self.assertEqual((code, checks[1]["plan_and_arms"], checks[1]["ok"]), (1, "differs", "no"), seed)
            self.assertIsNone(scores, seed)

        # A seed-43 result the suite builds still passes beside the same seed-42 result.
        s43 = common.result(cohort_a(), seed=43)
        code, checks, scores, folds = run([(exp42, s42), (exp43, s43)])
        self.assertEqual(
            (code, checks[1]["fingerprint"], checks[1]["plan_and_arms"], checks[1]["ok"]),
            (0, "seed 43, cohort as at 42", "ok", "yes"),
        )
        self.assertEqual(len(scores[1]), 18)

    def test_ruling114_study_result_relabelled_as_another_scheme_fails_both_rows(self):
        # SYNTHETIC: a study-whole result, and a copy with plan.scheme alone
        # changed to study-d1, so both carry one fold_file_sha256.
        def study(scheme, sha):
            plan = {"kind": "fold-file", "scheme": scheme, "fold_file_sha256": sha}
            return common.result(cohort_a(), seed=42, plan=plan)

        e_whole = common.expect_row(split="study", plan="study-whole", seed=42)
        e_d1 = common.expect_row(split="study", plan="study-d1", seed=43)
        whole = study("study-whole", common.VALID_SHA)
        relabelled = json.loads(json.dumps(whole))
        relabelled["plan"]["scheme"] = "study-d1"
        code, checks, scores, folds = run([(e_whole, whole), (e_d1, relabelled)], preseed_stale=True)
        self.assertEqual(
            (code, [c["fingerprint"] for c in checks], [c["plan_and_arms"] for c in checks],
             [c["ok"] for c in checks]),
            (1, ["equal", "equal"], ["differs", "differs"], ["no", "no"]),
        )
        self.assertIsNone(scores)
        self.assertIsNone(folds)

        # 2 results on 2 fold files still pass.
        other = study("study-d1", "ab" * 32)
        code, checks, scores, folds = run([(e_whole, whole), (e_d1, other)])
        self.assertEqual(
            (code, [c["plan_and_arms"] for c in checks], [c["ok"] for c in checks]),
            (0, ["ok", "ok"], ["yes", "yes"]),
        )
        self.assertEqual(len(scores[1]), 18)

    def test_ruling117_one_fold_file_run_twice_and_2_datasets_on_one_digest_pass(self):
        # SYNTHETIC: grm writes both pairs. One fold file run twice into a second
        # folder gives one scheme twice; 2 datasets may load fold files with one digest.
        def study(scheme, dataset="synthia_coli__drug_a"):
            plan = {"kind": "fold-file", "scheme": scheme, "fold_file_sha256": common.VALID_SHA}
            return common.result(cohort_a(), dataset=dataset, seed=42, plan=plan)

        first = common.expect_row(split="study", plan="study-whole", seed=42)
        again = dict(common.expect_row(split="study", plan="study-whole", seed=43))
        again["file"] = "rerun/" + again["file"]
        code, checks, scores, folds = run([(first, study("study-whole")), (again, study("study-whole"))])
        self.assertEqual(
            (code, [c["plan_and_arms"] for c in checks], [c["ok"] for c in checks]),
            (0, ["ok", "ok"], ["yes", "yes"]),
        )
        self.assertEqual(len(scores[1]), 18)

        other = "synthia_coli__drug_b"
        e_other = common.expect_row(dataset=other, split="study", plan="study-d1", seed=42)
        code, checks, scores, folds = run([(first, study("study-whole")), (e_other, study("study-d1", other))])
        self.assertEqual(
            (code, [c["plan_and_arms"] for c in checks], [c["ok"] for c in checks]),
            (0, ["ok", "ok"], ["yes", "yes"]),
        )
        self.assertEqual(len(scores[1]), 18)

    def test_ruling118_honest_study_row_fails_beside_a_copy_whose_scheme_is_not_a_string(self):
        # SYNTHETIC: the honest study-whole result, beside a copy on its fold file
        # whose scheme is a list (filed as study-d1) or 5 (filed as a rerun).
        def study(scheme):
            plan = {"kind": "fold-file", "scheme": scheme, "fold_file_sha256": common.VALID_SHA}
            return common.result(cohort_a(), seed=42, plan=plan)

        honest = common.expect_row(split="study", plan="study-whole", seed=42)
        filed_d1 = common.expect_row(split="study", plan="study-d1", seed=43)
        rerun = dict(common.expect_row(split="study", plan="study-whole", seed=43))
        rerun["file"] = "rerun/" + rerun["file"]
        for exp, scheme in ((filed_d1, ["study-whole"]), (rerun, 5)):
            code, checks, scores, folds = run([(honest, study("study-whole")), (exp, study(scheme))])
            self.assertEqual(
                (code, checks[0]["plan_and_arms"], [c["ok"] for c in checks]),
                (1, "differs", ["no", "no"]),
                repr(scheme),
            )
            self.assertIsNone(scores, repr(scheme))

    def test_ruling117_list_or_object_fold_file_digest_fails_without_a_traceback(self):
        # score.main runs in this process, so a traceback would end the test with an error.
        for value in (["a" * 64], {"sha": "a" * 64}):
            plan = {"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": value}
            doc = common.result(cohort_a(), seed=42, plan=plan)
            exp = common.expect_row(split="study", plan="study-whole", seed=42)
            code, checks, scores, folds = run([(exp, doc)])
            self.assertEqual((code, checks[0]["ok"]), (1, "no"), repr(value))
            self.assertIsNone(scores, repr(value))


if __name__ == "__main__":
    unittest.main()
