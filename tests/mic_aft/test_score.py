"""Tests for scripts/mic-aft/score.py on SYNTHETIC cohorts across all 9 arms.

Cohort A has 5 folds of 2 genomes (6 Exact, 2 AtMost, 2 Above; 5 R, 5 S):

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
import tempfile
import unittest

try:
    from tests.mic_aft import common
except ModuleNotFoundError:
    import common

score = common.SCORE
R = common.row


def cohort_a():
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


def run(entries, probe=None, preseed_stale=False):
    """Run score.main on a SYNTHETIC fixture: (code, checks, scores_or_None, folds_or_None)."""
    with tempfile.TemporaryDirectory() as tmp:
        expect, results, release = common.write_run(tmp, entries)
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
        with contextlib.redirect_stdout(io.StringIO()):
            code = score.main(args)
        _, checks = common.read_tsv(os.path.join(out, "checks.tsv"))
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
                # -ln(1 / (1 + exp(-b))) = ln(1 + exp(-b))
                if b >= 0:
                    return float((one + (-b).exp()).ln())
                return float(-b + (one + b.exp()).ln())
            if censor == "Above":
                # -ln(1 / (1 + exp(b))) = ln(1 + exp(b))
                if b <= 0:
                    return float((one + b.exp()).ln())
                return float(b + (one + (-b).exp()).ln())
            if censor == "Exact":
                # F(b) - F(a) computed directly in 80-digit precision
                fb = one / (one + (-b).exp()) if b >= 0 else b.exp() / (one + b.exp())
                fa = one / (one + (-a).exp()) if a >= 0 else a.exp() / (one + a.exp())
                if fb - fa > 0:
                    return float(-(fb - fa).ln())
                # For extreme |a|, |b| > 180 where even 80 digits underflow F(b) - F(a),
                # use the exact algebraic factorization in 80-digit precision.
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
        # At |f| = 50 (and 500), naive float CDF subtraction underflows to 0.0,
        # while the overflow-free softplus identity matches the 80-digit oracle.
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
            # Symmetry for Exact around v, and AtMost/Above mirror around v + 0.5.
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
            # AtMost far left and Above far right have NLL ~ 0.
            self.assertLess(score.aft_interval_nll(-500.0, 0.0, "AtMost", 0.5), 1e-12)
            self.assertLess(score.aft_interval_nll(500.0, 0.0, "Above", 0.5), 1e-12)
            # Exact constant term is exact at the center f = 0.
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
            holdout_fallbacks=(None, "fewer than 2 lineage groups; fell back to copy groups", None, None, None),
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

        # Released: steps [1,-3 | 1,6 | 3,1 | -1,-2 | 6,5]
        # Exact (6): 1,2,4,3,0,5 vs 1,1,3,1,-1,6 -> 5/6
        # AtMost (2): -3,-3 vs -3,-2 -> both <= -2 -> 2/2
        # Above (2): 6,6 vs 6,5 -> 6>=6 (ok), 5>=6 (miss) -> 1/2
        # All (10): 8/10
        self.assertEqual(
            (arm["released"]["ea_exact_count"], arm["released"]["ea_exact_n"],
             arm["released"]["ea_atmost_count"], arm["released"]["ea_atmost_n"],
             arm["released"]["ea_above_count"], arm["released"]["ea_above_n"],
             arm["released"]["ea_all_count"], arm["released"]["ea_all_n"]),
            ("5", "6", "2", "2", "1", "2", "8", "10"),
        )
        # Non-probabilistic arms have blank NLL columns.
        for non_prob in ("released", "ordered", "median", "grouped-holdout", "censored-screen"):
            for col in ("interval_nll", "interval_nll_n", "interval_nll_exact",
                        "interval_nll_atmost", "interval_nll_above"):
                self.assertEqual(arm[non_prob][col], "", (non_prob, col))

        # linear-aft-amr: steps [1,-3 | 2,6 | 4,3 | 0,-1 | 5,4]
        # AtMost: fold 0 (-3 <= -2 ok), fold 3 (-1 <= -2 miss) -> 1/2
        # Above: fold 1 (6 >= 6 ok), fold 4 (4 >= 6 miss) -> 1/2
        # Exact: 6/6
        self.assertEqual(
            (arm["linear-aft-amr"]["ea_exact_count"], arm["linear-aft-amr"]["ea_atmost_count"],
             arm["linear-aft-amr"]["ea_above_count"], arm["linear-aft-amr"]["ea_all_count"]),
            ("6", "1", "1", "8"),
        )

        # Probabilistic arms record exact recomputed NLL overall and by censor type.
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
            self.assertEqual(arm[prob]["interval_nll_n"], "10")
            self.assertEqual(arm[prob]["interval_nll_exact"], f"{sum(exact_nlls) / len(exact_nlls):.9f}")
            self.assertEqual(arm[prob]["interval_nll_exact_n"], "6")
            self.assertEqual(arm[prob]["interval_nll_atmost"], f"{sum(atmost_nlls) / len(atmost_nlls):.9f}")
            self.assertEqual(arm[prob]["interval_nll_atmost_n"], "2")
            self.assertEqual(arm[prob]["interval_nll_above"], f"{sum(above_nlls) / len(above_nlls):.9f}")
            self.assertEqual(arm[prob]["interval_nll_above_n"], "2")

        # folds.tsv has 5 folds * 9 arms = 45 rows with exact metadata.
        fhead, frows = folds
        self.assertEqual(fhead, score.FOLD_COLUMNS)
        self.assertEqual(len(frows), 5 * 9)
        by_fa = {(int(r["fold"]), r["arm"]): r for r in frows}
        self.assertEqual(by_fa[(0, "released")]["trees"], "7")
        self.assertEqual(by_fa[(0, "released")]["sigma"], "")
        self.assertEqual(by_fa[(1, "grouped-holdout")]["holdout_fallback"],
                         "fewer than 2 lineage groups; fell back to copy groups")
        self.assertEqual(by_fa[(1, "grouped-holdout")]["holdout_unit"], "lineage")
        self.assertEqual(by_fa[(2, "linear-aft-amr")]["lambda"], "1")
        self.assertEqual(by_fa[(4, "linear-aft-amr")]["lambda"], "0.01")
        self.assertEqual(by_fa[(0, "amr-plus-k31-resid")]["residual_trees"], "0")
        self.assertEqual(by_fa[(1, "amr-plus-k31-resid")]["residual_trees"], "2")
        self.assertEqual(by_fa[(0, "amr-plus-k31-resid")]["interval_nll"], by_fa[(0, "aft-amr")]["interval_nll"])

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

        # Perturb one tested row in fold 0 (where residual_trees == 0) by 1e-9.
        # Also update fold 0's test_nll so nll_check still passes and isolates zero_tree_check!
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
        # Different sigma from aft-amr even on a fold with residual_trees > 0.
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

        # Wrong base_arm string.
        bad_base = common.result(cohort_a())
        bad_base["folds"][1]["amr_plus_k31_resid"]["base_arm"] = "aft"
        code, checks, scores, _ = run([(common.expect_row(), bad_base)])
        self.assertEqual((code, checks[0]["zero_tree_check"]), (1, "differs"))
        self.assertIsNone(scores)

    def test_zero_tree_rejects_signed_zero_and_one_ulp_difference(self):
        # Fold 0 has residual_trees == 0. Set aft_amr to +0.0 and amr_plus_k31_resid to -0.0
        # on row 0; float(-0.0) == float(0.0) is True, but IEEE-754 bits differ!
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

        # 1 ULP difference via math.nextafter on a residual_trees == 0 fold.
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
        # base_trees != aft_amr.trees
        bad_bt = common.result(cohort_a())
        bad_bt["folds"][1]["amr_plus_k31_resid"]["base_trees"] += 1
        code, checks, scores, _ = run([(common.expect_row(), bad_bt)])
        self.assertEqual((code, checks[0]["zero_tree_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # base_val_nll != aft_amr.val_nll
        bad_bvn = common.result(cohort_a())
        bad_bvn["folds"][1]["amr_plus_k31_resid"]["base_val_nll"] = math.nextafter(0.85, math.inf)
        code, checks, scores, _ = run([(common.expect_row(), bad_bvn)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["zero_tree_check"]), (1, "ok", "differs"))
        self.assertIsNone(scores)

        # residual_trees == 0 with val_nll != aft_amr.val_nll
        bad_rvn = common.result(cohort_a(), residual_trees=(0, 2, 0, 3, 0))
        bad_rvn["folds"][0]["amr_plus_k31_resid"]["val_nll"] = 0.84
        code, checks, scores, _ = run([(common.expect_row(), bad_rvn)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["zero_tree_check"]), (1, "ok", "differs"))
        self.assertIsNone(scores)

    def test_zero_tree_kills_m10_aft_amr_unavailable_while_resid_available(self):
        # Mutant M10: aft-amr is in arms and marked unavailable while amr-plus-k31-resid stays available.
        doc = common.result(cohort_a(), arm_unavailable={"aft-amr": "fold 0 failed"})
        code, checks, scores, folds = run([(common.expect_row(), doc)], preseed_stale=True)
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
        # val_nll: None (serde_json NaN/Inf), missing val_nll, negative val_nll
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

    def test_nll_check_not_applicable_when_only_non_probabilistic_arms(self):
        arms = ("released", "ordered", "grouped-holdout", "censored-screen")
        doc = common.result(cohort_a(), arms=arms)
        exp = common.expect_row(arms=",".join(arms))
        code, checks, scores, _ = run([(exp, doc)])
        self.assertEqual((code, checks[0]["nll_check"], checks[0]["ok"]), (0, "not applicable", "yes"))
        self.assertIsNotNone(scores)

    def test_program_check_rejects_missing_malformed_sha_bad_count_or_bad_column_rows(self):
        cases = []
        # Missing program_inputs
        cases.append(("missing", common.result(cohort_a(), prog_inputs=None)))
        # Uppercase hex in sha256
        doc_up = common.result(cohort_a())
        doc_up["program_inputs"]["tables_sha256"] = "A" * 64
        cases.append(("uppercase_sha", doc_up))
        # Short sha256
        doc_short = common.result(cohort_a())
        doc_short["program_inputs"]["tables_sha256"] = "a" * 63
        cases.append(("short_sha", doc_short))
        # tables_read != samples
        doc_cnt = common.result(cohort_a())
        doc_cnt["program_inputs"]["tables_read"] = doc_cnt["samples"] - 1
        cases.append(("count_mismatch", doc_cnt))
        # Invalid column
        doc_col = common.result(cohort_a())
        doc_col["program_inputs"]["column"] = "gene"
        cases.append(("bad_column", doc_col))
        # Invalid rows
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
        s42 = common.result(cohort_a(), seed=42, arms=arms, fingerprint="beef")
        s43 = common.result(cohort_a(), seed=43, arms=arms)
        st = common.result(
            cohort_a(),
            seed=42,
            arms=arms,
            fingerprint="beef",
            plan={"kind": "fold-file", "scheme": "study-whole", "fold_file_sha256": "ab"},
        )
        probe_doc = common.result(cohort_a(), seed=42, arms=arms, fingerprint="f00d")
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

    def test_unavailable_arm_leaves_metrics_blank_and_counts_folds(self):
        doc = common.result(
            cohort_a(),
            arm_unavailable={"amr-plus-k31-resid": "fold 2 failed"},
        )
        code, checks, scores, folds = run([(common.expect_row(), doc)])
        self.assertEqual(code, 0)
        self.assertEqual(checks[0]["zero_tree_check"], "not applicable")
        arm = by_arm(scores)
        self.assertEqual(arm["amr-plus-k31-resid"]["unavailable"], "fold 2 failed")
        self.assertEqual(arm["amr-plus-k31-resid"]["ea_exact"], "")
        self.assertEqual(arm["amr-plus-k31-resid"]["interval_nll"], "")
        self.assertEqual(arm["amr-plus-k31-resid"]["folds_undefined"], "5")
        self.assertEqual(arm["aft-amr"]["ea_exact_count"], "6")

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
        # Kills mutant M5: every bool below equals the true numeric value under Python ==
        # (True == 1 == 1.0, False == 0), so only strict bool rejection catches it.
        cases = [
            ("pred_released_bool", "predictions", lambda d: d["tested"][0].__setitem__("released", True)),
            ("pred_ordered_bool", "predictions", lambda d: d["tested"][0].__setitem__("ordered", True)),
            ("pred_aft_bool", "predictions", lambda d: d["tested"][0].__setitem__("aft", True)),
            ("pred_median_bool", "predictions", lambda d: d["tested"][4].__setitem__("median", True)),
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

        # Also test train_exact / train_mic as bool matching exact 1 / 1 on a 2-genome 2-fold cohort.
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
            doc["folds"][0][field] = True  # True == 1, matches true count 1!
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

        # Empty fingerprint on seed-42 must also fail probe confirmation
        s42_empty = common.result(cohort_a(), seed=42, fingerprint="")
        probe_doc = common.result(cohort_a(), seed=42, fingerprint="f00d")
        code, checks, scores, _ = run(
            [(exp42, s42_empty)],
            probe={"synthia_coli__drug_a.lineage-s42.mic.json": probe_doc},
        )
        self.assertEqual((code, checks[0]["fingerprint"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

    def test_median_check_impossibility_guards(self):
        # Bool n_mic
        doc_bool = common.result(cohort_a())
        doc_bool["n_mic"] = False
        code, checks, scores, _ = run([(common.expect_row(), doc_bool)])
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # sum(test_mic) > n_mic (10 > 5)
        doc_gt = common.result(cohort_a())
        doc_gt["n_mic"] = 5
        code, checks, scores, _ = run([(common.expect_row(), doc_gt)])
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)

        # Not unavailable, yet folds is empty
        doc_empty = common.result(cohort_a())
        doc_empty["folds"] = []
        doc_empty["tested"] = []
        code, checks, scores, _ = run([(common.expect_row(), doc_empty)])
        self.assertEqual((code, checks[0]["median_check"], checks[0]["ok"]), (1, "differs", "no"))
        self.assertIsNone(scores)


if __name__ == "__main__":
    unittest.main()
