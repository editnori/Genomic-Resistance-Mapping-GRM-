"""Unit tests for scripts/selective/summarize.py on SYNTHETIC grm-selective-v1 inputs."""

import importlib.util
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "selective" / "summarize.py"
C7_SCAN = ROOT / "scripts" / "c7-outside" / "scan.py"


def _load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


summarize = _load_module("selective_summarize", SCRIPT)
c7_scan = _load_module("c7_outside_scan", C7_SCAN)


def _rate_ci(x, n):
    sparse = n < summarize.SPARSE_DENOMINATOR_MIN
    if n == 0:
        return {"x": x, "n": n, "rate": None, "ci_lo": None, "ci_hi": None, "sparse_denominator": sparse}
    p = x / n
    return {
        "x": x,
        "n": n,
        "rate": p,
        "ci_lo": max(0.0, p - 0.05),
        "ci_hi": min(1.0, p + 0.05),
        "sparse_denominator": sparse,
    }


def _make_accounting(n_r, n_s, called_r, called_s, fn, fp, reason_key="uncertain_score", conformal=False):
    tp = called_r - fn
    tn = called_s - fp
    abstain_r = n_r - called_r
    abstain_s = n_s - called_s
    abstain_total = abstain_r + abstain_s
    reasons = {
        "null_fit": 0,
        "ood_mash_distance": 0,
        "uncertain_score": 0,
        "conformal_both": 0,
        "conformal_empty": 0,
        "random_thinning": 0,
    }
    reasons[reason_key] = abstain_total
    n = n_r + n_s
    called = called_r + called_s
    sparse_r = called_r < summarize.SPARSE_DENOMINATOR_MIN
    sparse_s = called_s < summarize.SPARSE_DENOMINATOR_MIN
    acc = {
        "n": n,
        "n_r": n_r,
        "n_s": n_s,
        "called": called,
        "called_r": called_r,
        "called_s": called_s,
        "abstain_r": abstain_r,
        "abstain_s": abstain_s,
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "abstain_reasons": reasons,
        "coverage": called / n if n else None,
        "coverage_r": called_r / n_r if n_r else None,
        "coverage_s": called_s / n_s if n_s else None,
        "vme_called": _rate_ci(fn, called_r),
        "me_called": _rate_ci(fp, called_s),
        "npv": _rate_ci(tn, tn + fn),
        "for_s": _rate_ci(fn, tn + fn),
        "ppv": _rate_ci(tp, tp + fp),
        "balanced_accuracy_called": 0.5 * (tp / called_r + tn / called_s) if (called_r and called_s) else None,
        "vme_all": _rate_ci(fn, n_r),
        "me_all": _rate_ci(fp, n_s),
        "per_100_r": {
            "caught": 100.0 * tp / n_r if n_r else None,
            "missed": 100.0 * fn / n_r if n_r else None,
            "deferred": 100.0 * abstain_r / n_r if n_r else None,
        },
        "per_100_s": {
            "cleared": 100.0 * tn / n_s if n_s else None,
            "overcalled": 100.0 * fp / n_s if n_s else None,
            "deferred": 100.0 * abstain_s / n_s if n_s else None,
        },
        "sparse_denominator": sparse_r or sparse_s,
        "sparse_denominator_r": sparse_r,
        "sparse_denominator_s": sparse_s,
    }
    if conformal:
        acc["set_true_label_coverage"] = _rate_ci(tp + tn + abstain_total, n)
    return acc


def _make_selective_doc(
    species_slug,
    antibiotic,
    scheme,
    vme_by_policy,
    *,
    n_r=40,
    n_s=60,
    called_r_at_85=34,
    called_r_by_policy=None,
    vme_by_learner=None,
    seed=42,
    distance_available=True,
):
    """Build a valid SYNTHETIC grm-selective-v1 document with exact fold counts."""
    dataset = f"{species_slug}__{antibiotic}"
    n_total = n_r + n_s
    assert n_total % 2 == 0 and n_r % 2 == 0 and n_s % 2 == 0
    f_n = n_total // 2
    f_nr = n_r // 2
    f_ns = n_s // 2

    def build_policy(lname, pname):
        if pname in ("mash_distance", "margin_plus_distance") and not distance_available:
            return {
                "policy": pname,
                "available": False,
                "unavailable_reason": "synthetic missing sketches",
                "calibrated_operating_point": [],
                "matched_coverage": [],
            }
        reason_key = {
            "outcome_blind": "random_thinning",
            "score_margin": "uncertain_score",
            "mash_distance": "ood_mash_distance",
            "margin_plus_distance": "uncertain_score",
        }[pname]
        cal_pts = []
        match_pts = []
        if vme_by_learner and lname in vme_by_learner:
            target_vme = vme_by_learner[lname][pname]
        else:
            target_vme = vme_by_policy[pname]
        cr_85 = called_r_by_policy[pname] if (called_r_by_policy and pname in called_r_by_policy) else called_r_at_85
        for c in summarize.COVERAGE_LADDER:
            keep_fold = summarize.retention_count(c, f_n)
            keep_total = 2 * keep_fold
            if math.isclose(c, summarize.PRIMARY_COVERAGE, abs_tol=1e-12):
                cr = min(cr_85, keep_total, n_r)
            else:
                cr = min(round(n_r * c), keep_total, n_r)
            cs = keep_total - cr
            if cs > n_s:
                cs = n_s
                cr = keep_total - cs
            fn = round(target_vme * cr)
            fp = min(2, cs)
            acc = _make_accounting(n_r, n_s, cr, cs, fn, fp, reason_key=reason_key)
            cr0 = min(cr // 2, f_nr, keep_fold)
            cr1 = cr - cr0
            if cr1 > f_nr:
                cr0 += cr1 - f_nr
                cr1 = f_nr
            cs0 = keep_fold - cr0
            cs1 = keep_fold - cr1
            fn0 = min(fn // 2, cr0)
            fn1 = fn - fn0
            fp0 = min(fp // 2, cs0)
            fp1 = fp - fp0
            f0 = _make_accounting(f_nr, f_ns, cr0, cs0, fn0, fp0, reason_key=reason_key)
            f1 = _make_accounting(f_nr, f_ns, cr1, cs1, fn1, fp1, reason_key=reason_key)
            fold_recs = [
                {
                    "fold": idx,
                    "n": fd["n"],
                    "n_r": fd["n_r"],
                    "n_s": fd["n_s"],
                    "called": fd["called"],
                    "called_r": fd["called_r"],
                    "called_s": fd["called_s"],
                    "abstain_r": fd["abstain_r"],
                    "abstain_s": fd["abstain_s"],
                    "tp": fd["tp"],
                    "fp": fd["fp"],
                    "tn": fd["tn"],
                    "fn": fd["fn"],
                    "abstain_reasons": fd["abstain_reasons"],
                }
                for idx, fd in enumerate((f0, f1))
            ]
            pt = {"target_coverage": c, **acc, "folds": fold_recs}
            cal_pts.append(pt)
            match_pts.append(pt)
        return {
            "policy": pname,
            "available": True,
            "unavailable_reason": None,
            "calibrated_operating_point": cal_pts,
            "matched_coverage": match_pts,
        }

    default_grouping = (
        "study"
        if scheme == "study-whole" or scheme.startswith("study-")
        else ("lineage" if scheme == "lineage" else "random")
    )
    learners = []
    for lname in summarize.LEARNERS:
        learners.append(
            {
                "learner": lname,
                "outer_null_folds": 0,
                "calibrations": [
                    {"fold": 0, "inner_folds_run": 2, "inner_grouping": default_grouping},
                    {"fold": 1, "inner_folds_run": 2, "inner_grouping": default_grouping},
                ],
                "policies": [build_policy(lname, p) for p in summarize.POLICIES],
                "mondrian_conformal_available": False,
                "mondrian_conformal_unavailable_reason": "synthetic omitted",
                "mondrian_conformal": [],
            }
        )

    return {
        "format": summarize.FORMAT,
        "evaluation_revision": summarize.EVALUATION_REVISION,
        "dataset": dataset,
        "species_slug": species_slug,
        "antibiotic": antibiotic,
        "scheme": scheme,
        "seed": seed,
        "folds": 2,
        "inner_folds": 2,
        "min_support": 3,
        "samples": n_total,
        "tested": n_total,
        "tested_resistant": n_r,
        "tested_susceptible": n_s,
        "fold_file_sha256": None if scheme in ("random", "lineage") else "0" * 64,
        "companion_report_sha256": "a" * 64,
        "unavailable_reason": None,
        "constants": {
            "primary_coverage": summarize.PRIMARY_COVERAGE,
            "coverage_ladder": list(summarize.COVERAGE_LADDER),
            "conformal_alphas": [0.01, 0.02, 0.05, 0.1, 0.15, 0.2],
            "sparse_denominator_min": summarize.SPARSE_DENOMINATOR_MIN,
            "ci_alpha": 0.05,
            "joint_l2_lambda": 0.05,
            "tie_rule": "splitmix64(fnv1a64(selective-tie/<seed>/<scheme>/<fold>/<sample_pos>))",
        },
        "distances": {
            "available": distance_available,
            "source": "species_check_cache" if distance_available else None,
            "k": 21 if distance_available else None,
            "sketch_size": 1000 if distance_available else None,
            "unavailable_reason": None if distance_available else "synthetic missing sketches",
        },
        "learners": learners,
    }


def _make_six_id_forms():
    """Build all six synthetic ID forms at runtime without static accession shapes."""
    return [
        "rvkg" + "0001",
        ".".join(["9999", "10001"]),
        "".join(["RVKX", "0000", "0101", ".1"]),
        "-".join(["rvk", "1", "zz"]),
        "_".join(["rvk", "1", "q"]),
        "".join(["7700", "0101"]),
    ]


def _run_cli(args):
    return subprocess.run(
        [sys.executable, "-I", "-B", "-W", "error", str(SCRIPT), *args],
        capture_output=True,
        text=True,
        check=False,
    )


class TestSelectiveSummarize(unittest.TestCase):
    def test_exact_one_sided_binomial_sign_test(self):
        self.assertAlmostEqual(summarize.exact_one_sided_sign_test(5, 0), 1 / 32, places=12)
        self.assertAlmostEqual(summarize.exact_one_sided_sign_test(6, 0), 1 / 64, places=12)
        self.assertAlmostEqual(summarize.exact_one_sided_sign_test(5, 1), 7 / 64, places=12)
        self.assertEqual(summarize.exact_one_sided_sign_test(0, 0), 1.0)

    def test_constants_and_cli_forbids_alpha_and_tie_tol_flags(self):
        self.assertEqual(summarize.ALPHA, 0.05)
        self.assertEqual(summarize.TIE_TOL, 1e-4)
        self.assertEqual(summarize.PRIMARY_LAYER, "calibrated_operating_point")
        self.assertEqual(summarize.PRIMARY_LEARNER, "gbt")
        self.assertEqual(summarize.PRIMARY_CONTRAST, "score_margin_vs_outcome_blind")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            p_alpha = _run_cli([str(root), "--out", str(root / "o1"), "--alpha", "0.10"])
            self.assertNotEqual(p_alpha.returncode, 0)
            self.assertIn("unrecognized arguments: --alpha", p_alpha.stderr)
            p_tie = _run_cli([str(root), "--out", str(root / "o2"), "--tie-tol", "0.0"])
            self.assertNotEqual(p_tie.returncode, 0)
            self.assertIn("unrecognized arguments: --tie-tol", p_tie.stderr)

    def test_primary_claim_and_holm_bonferroni_over_secondary_claims(self):
        # 5 winning species (p = 1/32 = 0.03125 < ALPHA=0.05, but >= ALPHA/19 = 0.00263):
        # - Primary claim (calibrated_operating_point, gbt, score_margin_vs_outcome_blind): PASSES (tier="primary").
        # - All 19 remaining claims (other learners, other contrast, ALL matched_coverage):
        #   tier="secondary", evaluated under Holm-Bonferroni -> FAIL Holm (secondary_holm_pass=0)!
        docs = []
        for idx in range(1, 6):
            sp = f"species_{idx}"
            drugs = ["drug_a", "drug_b"] if idx == 1 else ["drug_a"]
            for drug in drugs:
                docs.append(
                    _make_selective_doc(
                        sp,
                        drug,
                        "lineage",
                        {
                            "outcome_blind": 0.30,
                            "score_margin": 0.15,
                            "mash_distance": 0.25,
                            "margin_plus_distance": 0.05,
                        },
                        n_r=40,
                        n_s=60,
                        called_r_at_85=34,
                    )
                )
                mpd_study = 0.05 if idx <= 2 else 0.25
                docs.append(
                    _make_selective_doc(
                        sp,
                        drug,
                        "study-whole",
                        {
                            "outcome_blind": 0.30,
                            "score_margin": 0.15,
                            "mash_distance": 0.25,
                            "margin_plus_distance": mpd_study,
                        },
                        n_r=40,
                        n_s=60,
                        called_r_at_85=34,
                    )
                )

        # sp6: exact tie on both contrasts and both splits.
        for sch in ("lineage", "study-whole"):
            docs.append(
                _make_selective_doc(
                    "species_6",
                    "drug_a",
                    sch,
                    {
                        "outcome_blind": 0.20,
                        "score_margin": 0.20,
                        "mash_distance": 0.20,
                        "margin_plus_distance": 0.20,
                    },
                    n_r=40,
                    n_s=60,
                    called_r_at_85=34,
                )
            )

        # sp7: sparse denominator (called_r = 24 < 25) with huge adversarial loss; MUST be excluded!
        for sch in ("lineage", "study-whole"):
            docs.append(
                _make_selective_doc(
                    "species_7",
                    "drug_a",
                    sch,
                    {
                        "outcome_blind": 0.00,
                        "score_margin": 0.50,
                        "mash_distance": 0.50,
                        "margin_plus_distance": 0.75,
                    },
                    n_r=30,
                    n_s=70,
                    called_r_at_85=24,
                )
            )

        for d in docs:
            summarize.validate_doc(d)

        res = summarize.summarize(docs)
        self.assertEqual(res["alpha"], 0.05)
        self.assertEqual(res["tie_tol"], 1e-4)
        self.assertEqual(res["secondary_claim_count"], 19)
        self.assertEqual(res["secondary_correction"], "holm-bonferroni")
        self.assertIn("direction", res["sign_test_note"])
        self.assertIn("not mean magnitude", res["sign_test_note"])

        # Sparse sp7 stays recorded in datasets with excluded_sparse=1, eligible=0.
        sp7_rows = [
            r
            for r in res["datasets"]
            if r["species_slug"] == "species_7"
            and r["layer"] == "calibrated_operating_point"
            and r["learner"] == "gbt"
            and r["contrast"] == "score_margin_vs_outcome_blind"
        ]
        self.assertEqual(len(sp7_rows), 2)
        for row in sp7_rows:
            self.assertEqual(row["excluded_sparse"], 1)
            self.assertEqual(row["eligible"], 0)
            self.assertEqual(row["called_r_arm"], 24)
            self.assertEqual(row["n_r"], 30)

        # Exactly 1 primary claim and 19 secondary claims (all matched_coverage are secondary).
        primaries = [r for r in res["joint_claims"] if r["claim_tier"] == "primary"]
        secondaries = [r for r in res["joint_claims"] if r["claim_tier"] == "secondary"]
        self.assertEqual(len(primaries), 1)
        self.assertEqual(len(secondaries), 19)
        self.assertTrue(
            all(r["claim_tier"] == "secondary" for r in res["joint_claims"] if r["layer"] == "matched_coverage")
        )

        primary = primaries[0]
        self.assertEqual(
            (primary["layer"], primary["learner"], primary["contrast"]),
            ("calibrated_operating_point", "gbt", "score_margin_vs_outcome_blind"),
        )
        self.assertEqual(primary["lineage_pass"], 1)
        self.assertEqual(primary["study_whole_pass"], 1)
        self.assertAlmostEqual(primary["joint_p"], 1 / 32, places=12)
        self.assertIsNone(primary["holm_alpha"])
        self.assertIsNone(primary["holm_p"])
        self.assertIsNone(primary["secondary_holm_pass"])
        self.assertEqual(primary["joint_claim_supported"], 1)

        # Secondary claim with 5/5 wins (p = 0.03125 >= 0.05/19) fails Holm.
        rf_cal = next(
            r
            for r in secondaries
            if r["layer"] == "calibrated_operating_point"
            and r["learner"] == "rf"
            and r["contrast"] == "score_margin_vs_outcome_blind"
        )
        self.assertEqual((rf_cal["lineage_pass"], rf_cal["study_whole_pass"]), (1, 1))
        self.assertEqual(rf_cal["secondary_holm_pass"], 0)
        self.assertEqual(rf_cal["joint_claim_supported"], 0)
        self.assertIsNotNone(rf_cal["holm_alpha"])
        self.assertIsNotNone(rf_cal["holm_p"])
        self.assertGreater(rf_cal["holm_p"], 0.05)

        # Secondary matched_coverage gbt is also secondary and fails Holm at 5/5.
        gbt_matched = next(
            r
            for r in secondaries
            if r["layer"] == "matched_coverage"
            and r["learner"] == "gbt"
            and r["contrast"] == "score_margin_vs_outcome_blind"
        )
        self.assertEqual(gbt_matched["claim_tier"], "secondary")
        self.assertEqual(gbt_matched["secondary_holm_pass"], 0)
        self.assertEqual(gbt_matched["joint_claim_supported"], 0)

        # Contrast failing study-whole has study_whole_pass == 0 and joint_claim_supported == 0.
        mpd_cal = next(
            r
            for r in secondaries
            if r["layer"] == "calibrated_operating_point"
            and r["learner"] == "rf"
            and r["contrast"] == "margin_plus_distance_vs_score_margin"
        )
        self.assertEqual(mpd_cal["lineage_pass"], 1)
        self.assertEqual(mpd_cal["study_whole_pass"], 0)
        self.assertEqual(mpd_cal["joint_claim_supported"], 0)
        self.assertIn("study-whole did not pass", mpd_cal["reason"])

    def test_holm_bonferroni_step_down_passes_strong_secondary_and_stops_at_failure(self):
        # 10 synthetic species:
        # - For `rf` on score_margin_vs_outcome_blind: 10/10 wins on BOTH splits -> p = 1/1024 = 0.0009765625
        #   (< 0.05/19 = 0.002631578947) on both calibrated & matched -> ranks 0 and 1 PASS Holm!
        # - For `cart` on score_margin_vs_outcome_blind: 8 wins, 0 losses, 2 ties -> p = 1/256 = 0.00390625
        #   (>= 0.05/17 = 0.002941176471) -> FAILS Holm at rank 2, halting step-down for all remaining ranks!
        # - Other learners: ties (p = 1.0).
        docs = []
        for idx in range(1, 11):
            sp = f"sp_{idx:02d}"
            for sch in ("lineage", "study-whole"):
                cart_sm = 0.15 if idx <= 8 else 0.30
                vme_by_learner = {
                    "scm": {"outcome_blind": 0.30, "score_margin": 0.30, "mash_distance": 0.30, "margin_plus_distance": 0.30},
                    "cart": {"outcome_blind": 0.30, "score_margin": cart_sm, "mash_distance": 0.30, "margin_plus_distance": cart_sm},
                    "rf": {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.30, "margin_plus_distance": 0.15},
                    "gbt": {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.30, "margin_plus_distance": 0.15},
                    "lasso": {"outcome_blind": 0.30, "score_margin": 0.30, "mash_distance": 0.30, "margin_plus_distance": 0.30},
                }
                docs.append(
                    _make_selective_doc(
                        sp,
                        "drug_a",
                        sch,
                        vme_by_learner["rf"],
                        vme_by_learner=vme_by_learner,
                        n_r=40,
                        n_s=60,
                        called_r_at_85=34,
                    )
                )
        res = summarize.summarize(docs)
        jc = {(r["layer"], r["learner"], r["contrast"]): r for r in res["joint_claims"]}

        # Primary (calibrated, gbt, score_margin_vs_outcome_blind) passes at ALPHA=0.05.
        self.assertEqual(jc[("calibrated_operating_point", "gbt", "score_margin_vs_outcome_blind")]["claim_tier"], "primary")
        self.assertEqual(jc[("calibrated_operating_point", "gbt", "score_margin_vs_outcome_blind")]["joint_claim_supported"], 1)

        # 3 secondary claims have 10/10 wins (p = 1/1024):
        # (calibrated, rf), (matched, gbt), (matched, rf) -> ranks 0, 1, 2 -> holm_alpha = 0.05/19, 0.05/18, 0.05/17.
        # All 3 have 1/1024 < 0.05/19 -> ALL 3 PASS Holm!
        for key in (
            ("calibrated_operating_point", "rf", "score_margin_vs_outcome_blind"),
            ("matched_coverage", "gbt", "score_margin_vs_outcome_blind"),
            ("matched_coverage", "rf", "score_margin_vs_outcome_blind"),
        ):
            row = jc[key]
            self.assertEqual(row["claim_tier"], "secondary")
            self.assertEqual(row["secondary_holm_pass"], 1, key)
            self.assertEqual(row["joint_claim_supported"], 1, key)
            self.assertAlmostEqual(row["holm_p"], 19 / 1024, places=12)

        # Next rank (rank 3, denom=16, holm_alpha = 0.05/16 = 0.003125):
        # cart has p = 1/256 = 0.00390625 >= 0.003125 -> FAILS Holm!
        for key in (
            ("calibrated_operating_point", "cart", "score_margin_vs_outcome_blind"),
            ("matched_coverage", "cart", "score_margin_vs_outcome_blind"),
        ):
            row = jc[key]
            self.assertEqual(row["lineage_pass"], 1)
            self.assertEqual(row["study_whole_pass"], 1)
            self.assertEqual(row["secondary_holm_pass"], 0, key)
            self.assertEqual(row["joint_claim_supported"], 0, key)

    def test_one_sparse_side_excludes_contrast_p07(self):
        # P07: one side sparse (24) and the other non-sparse (26) MUST exclude the contrast.
        doc_arm_sparse = _make_selective_doc(
            "sp_1",
            "drug_a",
            "lineage",
            {"outcome_blind": 0.30, "score_margin": 0.10, "mash_distance": 0.25, "margin_plus_distance": 0.10},
            n_r=40,
            n_s=60,
            called_r_by_policy={
                "outcome_blind": 26,
                "score_margin": 24,
                "mash_distance": 26,
                "margin_plus_distance": 26,
            },
        )
        doc_base_sparse = _make_selective_doc(
            "sp_2",
            "drug_a",
            "lineage",
            {"outcome_blind": 0.30, "score_margin": 0.10, "mash_distance": 0.25, "margin_plus_distance": 0.10},
            n_r=40,
            n_s=60,
            called_r_by_policy={
                "outcome_blind": 24,
                "score_margin": 26,
                "mash_distance": 26,
                "margin_plus_distance": 26,
            },
        )
        res = summarize.summarize([doc_arm_sparse, doc_base_sparse])
        for sp in ("sp_1", "sp_2"):
            row = next(
                r
                for r in res["datasets"]
                if r["species_slug"] == sp
                and r["layer"] == "calibrated_operating_point"
                and r["learner"] == "gbt"
                and r["contrast"] == "score_margin_vs_outcome_blind"
            )
            self.assertEqual(row["excluded_sparse"], 1, sp)
            self.assertEqual(row["eligible"], 0, sp)
            self.assertEqual(row["exclusion_reason"], "sparse_denominator", sp)

    def test_species_aggregation_uses_median_not_mean_p09(self):
        # P09: 3 datasets in one species with vme_reductions (-0.05, -0.05, +0.90):
        # median = -0.05 (loss), mean = +0.2667 (win).
        # Use n_r=100, called_r_at_85=80 so exact VME rates are multiples of 1/80 = 0.0125.
        # -0.05 = 0.20 - 0.25, -0.05 = 0.20 - 0.25, +0.85 = 0.90 - 0.05.
        docs = [
            _make_selective_doc(
                "sp_skew",
                "drug_1",
                "lineage",
                {"outcome_blind": 0.20, "score_margin": 0.25, "mash_distance": 0.20, "margin_plus_distance": 0.20},
                n_r=100,
                n_s=100,
                called_r_at_85=80,
            ),
            _make_selective_doc(
                "sp_skew",
                "drug_2",
                "lineage",
                {"outcome_blind": 0.20, "score_margin": 0.25, "mash_distance": 0.20, "margin_plus_distance": 0.20},
                n_r=100,
                n_s=100,
                called_r_at_85=80,
            ),
            _make_selective_doc(
                "sp_skew",
                "drug_3",
                "lineage",
                {"outcome_blind": 0.90, "score_margin": 0.05, "mash_distance": 0.20, "margin_plus_distance": 0.20},
                n_r=100,
                n_s=100,
                called_r_at_85=80,
            ),
        ]
        res = summarize.summarize(docs)
        sp_row = next(
            r
            for r in res["species_differences"]
            if r["species_slug"] == "sp_skew"
            and r["layer"] == "calibrated_operating_point"
            and r["learner"] == "gbt"
            and r["contrast"] == "score_margin_vs_outcome_blind"
        )
        self.assertAlmostEqual(sp_row["median_vme_reduction"], -0.05, places=12)
        self.assertAlmostEqual(sp_row["mean_vme_reduction"], 0.25, places=12)
        self.assertEqual(sp_row["direction"], "loss")

    def test_pass_rule_requires_species_median_above_tie_tol_p13(self):
        # P13: 5 wins (+0.15), 0 losses, 6 ties (0.0) -> p = 1/32 = 0.03125 < ALPHA (0.05),
        # wins > losses, non_ties = 5 > 0, BUT median across all 11 eligible species is 0.0 <= TIE_TOL!
        # Pass rule MUST fail this split (split_pass == 0).
        docs = []
        for idx in range(1, 12):
            sm_vme = 0.15 if idx <= 5 else 0.30
            docs.append(
                _make_selective_doc(
                    f"sp_{idx:02d}",
                    "drug_a",
                    "lineage",
                    {"outcome_blind": 0.30, "score_margin": sm_vme, "mash_distance": 0.30, "margin_plus_distance": sm_vme},
                    n_r=40,
                    n_s=60,
                    called_r_at_85=34,
                )
            )
        res = summarize.summarize(docs)
        st = next(
            r
            for r in res["sign_tests"]
            if r["layer"] == "calibrated_operating_point"
            and r["scheme"] == "lineage"
            and r["learner"] == "gbt"
            and r["contrast"] == "score_margin_vs_outcome_blind"
        )
        self.assertEqual((st["wins"], st["ties"], st["losses"], st["non_ties"]), (5, 6, 0, 5))
        self.assertAlmostEqual(st["sign_test_p"], 1 / 32, places=12)
        self.assertAlmostEqual(st["median_species_vme_reduction"], 0.0, places=12)
        self.assertEqual(st["split_pass"], 0)

    def test_missing_study_whole_blocks_joint_claim(self):
        docs = [
            _make_selective_doc(
                f"sp_{i}",
                "drug",
                "lineage",
                {"outcome_blind": 0.30, "score_margin": 0.10, "mash_distance": 0.25, "margin_plus_distance": 0.05},
            )
            for i in range(6)
        ]
        res = summarize.summarize(docs)
        jc = next(
            r
            for r in res["joint_claims"]
            if r["layer"] == "calibrated_operating_point"
            and r["learner"] == "gbt"
            and r["contrast"] == "score_margin_vs_outcome_blind"
        )
        self.assertEqual(jc["claim_tier"], "primary")
        self.assertEqual(jc["lineage_pass"], 1)
        self.assertEqual(jc["study_whole_present"], 0)
        self.assertEqual(jc["joint_claim_supported"], 0)
        self.assertIn("study-whole split missing", jc["reason"])

    def test_validation_rejects_tampered_counts_wrong_matched_retention_and_seconds(self):
        doc = _make_selective_doc(
            "sp_1",
            "drug",
            "lineage",
            {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.25, "margin_plus_distance": 0.10},
        )
        bad = json.loads(json.dumps(doc))
        bad["learners"][0]["policies"][0]["matched_coverage"][3]["folds"][0]["called"] += 1
        with self.assertRaises(ValueError):
            summarize.validate_doc(bad)

        bad2 = json.loads(json.dumps(doc))
        bad2["learners"][0]["policies"][0]["matched_coverage"][3]["vme_called"]["sparse_denominator"] = True
        with self.assertRaises(ValueError):
            summarize.validate_doc(bad2)

        bad_sec = json.loads(json.dumps(doc))
        bad_sec["seconds"] = 0.5
        with self.assertRaises(ValueError):
            summarize.validate_doc(bad_sec)

    def test_bad_inputs_exit_cleanly_naming_file_without_traceback(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            valid_doc = _make_selective_doc(
                "sp_1",
                "drug",
                "lineage",
                {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.25, "margin_plus_distance": 0.10},
            )

            # 1. Empty file
            d_empty = root / "empty"
            d_empty.mkdir()
            f_empty = d_empty / "empty.selective.json"
            f_empty.write_text("", encoding="utf-8")
            proc = _run_cli([str(d_empty), "--out", str(root / "o_empty")])
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr + proc.stdout)
            self.assertIn("empty.selective.json", proc.stderr)

            # 2. Cut-short JSON
            d_cut = root / "cut"
            d_cut.mkdir()
            f_cut = d_cut / "cut.selective.json"
            full_text = json.dumps(valid_doc)
            f_cut.write_text(full_text[: len(full_text) // 2], encoding="utf-8")
            proc = _run_cli([str(d_cut), "--out", str(root / "o_cut")])
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr + proc.stdout)
            self.assertIn("cut.selective.json", proc.stderr)

            # 3. Missing input path
            missing_path = root / "does_not_exist"
            proc = _run_cli([str(missing_path), "--out", str(root / "o_missing")])
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr + proc.stdout)
            self.assertIn("does_not_exist", proc.stderr)

            # 4. Duplicate dataset/scheme/seed across two files
            d_dup = root / "dup"
            d_dup.mkdir()
            (d_dup / "a.selective.json").write_text(full_text, encoding="utf-8")
            (d_dup / "b.selective.json").write_text(full_text, encoding="utf-8")
            proc = _run_cli([str(d_dup), "--out", str(root / "o_dup")])
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr + proc.stdout)
            self.assertIn("b.selective.json", proc.stderr)
            self.assertIn("a.selective.json", proc.stderr)

            # 5. Missing learners on available split
            d_nolearn = root / "nolearn"
            d_nolearn.mkdir()
            bad_nl = json.loads(full_text)
            bad_nl["learners"] = []
            (d_nolearn / "nolearn.selective.json").write_text(json.dumps(bad_nl), encoding="utf-8")
            proc = _run_cli([str(d_nolearn), "--out", str(root / "o_nolearn")])
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr + proc.stdout)
            self.assertIn("nolearn.selective.json", proc.stderr)

            # 6. Standard report named *.selective.json
            d_std = root / "std"
            d_std.mkdir()
            (d_std / "std_report.selective.json").write_text(
                json.dumps({"schema": 2, "id": "sp__drug"}), encoding="utf-8"
            )
            proc = _run_cli([str(d_std), "--out", str(root / "o_std")])
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr + proc.stdout)
            self.assertIn("std_report.selective.json", proc.stderr)

            # 7. Bad --scan-species-json file
            d_ok = root / "ok"
            d_ok.mkdir()
            (d_ok / "ok.selective.json").write_text(full_text, encoding="utf-8")
            bad_sp = root / "bad_species.json"
            bad_sp.write_text("{not-json", encoding="utf-8")
            proc = _run_cli([str(d_ok), "--out", str(root / "o_sp"), "--scan-species-json", str(bad_sp)])
            self.assertEqual(proc.returncode, 1)
            self.assertNotIn("Traceback", proc.stderr + proc.stdout)
            self.assertIn("bad_species.json", proc.stderr)

    def test_zero_id_scan_detects_all_six_id_forms_and_fails_before_writing_p22(self):
        # Ruling 78 Finding 39 + P22: all 6 made-up ID forms must be detected as literal tokens
        # and cause exit 1 BEFORE writing any output files.
        six_forms = _make_six_id_forms()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            species_json = root / "species.json"
            species_json.write_text(
                json.dumps({"genomes": [{"id": gid} for gid in six_forms]}), encoding="utf-8"
            )

            base_doc = _make_selective_doc(
                "sp_clean",
                "drug_a",
                "lineage",
                {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.25, "margin_plus_distance": 0.10},
            )

            for idx, gid in enumerate(six_forms):
                in_dir = root / f"in_{idx}"
                in_dir.mkdir()
                out_dir = root / f"out_{idx}"
                (in_dir / "clean.selective.json").write_text(json.dumps(base_doc), encoding="utf-8")
                # Plant the genome ID in a valid unavailable split's reason field.
                leaked = json.loads(json.dumps(base_doc))
                leaked["scheme"] = "study-whole"
                leaked["unavailable_reason"] = f"synthetic note referencing {gid} here"
                leaked["learners"] = []
                leaked["tested"] = 0
                leaked["tested_resistant"] = 0
                leaked["tested_susceptible"] = 0
                (in_dir / "leaked.selective.json").write_text(json.dumps(leaked), encoding="utf-8")

                proc = _run_cli([str(in_dir), "--out", str(out_dir), "--scan-species-json", str(species_json)])
                self.assertEqual(proc.returncode, 1, f"form {gid}: expected exit 1, got {proc.returncode}")
                self.assertIn("genome ids: 1 in ", proc.stdout, f"form {gid}: {proc.stdout}")
                self.assertNotIn(gid, proc.stdout + proc.stderr, f"scanner leaked ID {gid}")
                self.assertFalse(out_dir.exists(), f"form {gid}: outputs were written despite ID hit")

    def test_cli_determinism_and_zero_id_scan_matches_c7_outside_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            in_dir = root / "in"
            in_dir.mkdir()
            out_a = root / "out_a"
            out_b = root / "out_b"

            for i in range(1, 7):
                sp = f"escherichia_coli_{i}"
                for sch in ("lineage", "study-whole"):
                    doc = _make_selective_doc(
                        sp,
                        "meropenem",
                        sch,
                        {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.20, "margin_plus_distance": 0.10},
                    )
                    (in_dir / f"{sp}__meropenem.{sch}-s42.selective.json").write_text(
                        json.dumps(doc), encoding="utf-8"
                    )

            species_json = root / "species.json"
            fake_ids = [f"562.{80000 + i}" for i in range(50)] + _make_six_id_forms()
            species_json.write_text(
                json.dumps({"genomes": [{"id": gid} for gid in fake_ids]}), encoding="utf-8"
            )

            for out_dir in (out_a, out_b):
                proc = _run_cli([str(in_dir), "--out", str(out_dir), "--scan-species-json", str(species_json)])
                self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
                self.assertIn("genome ids: 0 in 17 files", proc.stdout)

            hits, n_files = c7_scan.scan(set(fake_ids), [str(in_dir), str(out_a)])
            self.assertEqual(hits, 0)
            self.assertGreater(n_files, 0)

            for name in ("datasets.tsv", "species_differences.tsv", "sign_tests.tsv", "joint_claims.tsv", "summary.json"):
                self.assertEqual((out_a / name).read_bytes(), (out_b / name).read_bytes(), name)

            # Verify joint_claims.tsv header includes primary/Holm columns.
            jc_header = (out_a / "joint_claims.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
            for col in ("claim_tier", "joint_p", "holm_alpha", "holm_p", "secondary_holm_pass"):
                self.assertIn(col, jc_header)

    def test_holm_hand_computed_step_down_divisor_stop_direction_gate_and_joint_max(self):
        # Kills Q06 (m - rank divisor vs Bonferroni), Q07 (stop after first failure),
        # Q10 (direction-gate failures excluded from Holm ranking), Q11 (max of 2 split p-values).
        def _vme_row(sm_win, mpd_win=False, sm_loss=False):
            sm = 0.15 if sm_win else (0.45 if sm_loss else 0.30)
            mpd = (sm - 0.10) if mpd_win else sm
            return {
                "outcome_blind": 0.30,
                "score_margin": sm,
                "mash_distance": 0.30,
                "margin_plus_distance": mpd,
            }

        # Case A (Q06 + Q11): 10 species.
        # - gbt, rf, cart, lasso on score_margin_vs_outcome_blind: 10/10 wins on both splits (p = 1/1024).
        #   => 1 primary + 7 secondary claims at ranks 0..6 (denom = 19..13), all PASS.
        # - scm on score_margin_vs_outcome_blind: 8 wins + 2 ties on both splits (p = 1/256 = 0.00390625).
        #   => rank 7 (denom = 19 - 7 = 12): holm_alpha = 0.05/12 = 0.004166666667 > 0.00390625 -> PASSES!
        #      Under Q06 (Bonferroni 0.05/19 = 0.0026316), scm would FAIL!
        # - rf on margin_plus_distance_vs_score_margin: 10/10 wins on lineage (1/1024),
        #   6 wins + 4 ties on study-whole (1/64 = 0.015625).
        #   => true joint_p = max(1/1024, 1/64) = 1/64 (FAILS Holm; Q11 min gives 1/1024 and PASSES!).
        docs_a = []
        for idx in range(1, 11):
            sp = f"sp_a_{idx:02d}"
            for sch in ("lineage", "study-whole"):
                rf_mpd_win = True if sch == "lineage" else (idx <= 6)
                vme_by_learner = {
                    "gbt": _vme_row(True),
                    "rf": _vme_row(True, mpd_win=rf_mpd_win),
                    "cart": _vme_row(True),
                    "lasso": _vme_row(True),
                    "scm": _vme_row(idx <= 8),
                }
                docs_a.append(
                    _make_selective_doc(
                        sp,
                        "drug_a",
                        sch,
                        vme_by_learner["gbt"],
                        vme_by_learner=vme_by_learner,
                        n_r=40,
                        n_s=60,
                        called_r_at_85=34,
                    )
                )
        res_a = summarize.summarize(docs_a)
        jc_a = {(r["layer"], r["learner"], r["contrast"]): r for r in res_a["joint_claims"]}
        scm_cal = jc_a[("calibrated_operating_point", "scm", "score_margin_vs_outcome_blind")]
        scm_mat = jc_a[("matched_coverage", "scm", "score_margin_vs_outcome_blind")]
        self.assertAlmostEqual(scm_cal["joint_p"], 1 / 256, places=12)
        self.assertAlmostEqual(scm_cal["holm_alpha"], 0.05 / 12, places=12)
        self.assertAlmostEqual(scm_cal["holm_p"], 12 / 256, places=12)
        self.assertEqual(scm_cal["secondary_holm_pass"], 1)
        self.assertEqual(scm_cal["joint_claim_supported"], 1)
        self.assertAlmostEqual(scm_mat["holm_alpha"], 0.05 / 11, places=12)
        self.assertEqual(scm_mat["secondary_holm_pass"], 1)

        rf_mpd_cal = jc_a[("calibrated_operating_point", "rf", "margin_plus_distance_vs_score_margin")]
        self.assertAlmostEqual(rf_mpd_cal["lineage_sign_test_p"], 1 / 1024, places=12)
        self.assertAlmostEqual(rf_mpd_cal["study_whole_sign_test_p"], 1 / 64, places=12)
        self.assertAlmostEqual(rf_mpd_cal["joint_p"], 1 / 64, places=12)
        self.assertEqual(rf_mpd_cal["secondary_holm_pass"], 0)
        self.assertEqual(rf_mpd_cal["joint_claim_supported"], 0)

        # Case B (Q07): stop after first Holm failure.
        # 10 species: rf, cart, lasso have 10/10 wins (6 secondary claims at ranks 0..5, denom 19..14).
        # gbt has ties (0/0). scm has 8 wins + 2 ties -> p = 1/256 = 0.00390625 on both layers:
        # - rank 6 (calibrated, scm): denom = 13, holm_alpha = 0.05/13 = 0.00384615 <= 0.00390625 -> FAILS!
        # - rank 7 (matched, scm):    denom = 12, holm_alpha = 0.05/12 = 0.00416667 > 0.00390625 ->
        #   MUST ALSO FAIL because Holm step-down stopped at rank 6!
        docs_b = []
        for idx in range(1, 11):
            sp = f"sp_b_{idx:02d}"
            for sch in ("lineage", "study-whole"):
                vme_by_learner = {
                    "gbt": _vme_row(False),
                    "rf": _vme_row(True),
                    "cart": _vme_row(True),
                    "lasso": _vme_row(True),
                    "scm": _vme_row(idx <= 8),
                }
                docs_b.append(
                    _make_selective_doc(
                        sp,
                        "drug_a",
                        sch,
                        vme_by_learner["rf"],
                        vme_by_learner=vme_by_learner,
                        n_r=40,
                        n_s=60,
                        called_r_at_85=34,
                    )
                )
        res_b = summarize.summarize(docs_b)
        jc_b = {(r["layer"], r["learner"], r["contrast"]): r for r in res_b["joint_claims"]}
        scm_b_cal = jc_b[("calibrated_operating_point", "scm", "score_margin_vs_outcome_blind")]
        scm_b_mat = jc_b[("matched_coverage", "scm", "score_margin_vs_outcome_blind")]
        self.assertAlmostEqual(scm_b_cal["holm_alpha"], 0.05 / 13, places=12)
        self.assertAlmostEqual(scm_b_mat["holm_alpha"], 0.05 / 12, places=12)
        self.assertEqual(scm_b_cal["secondary_holm_pass"], 0)
        self.assertEqual(scm_b_mat["secondary_holm_pass"], 0)
        self.assertEqual(scm_b_mat["joint_claim_supported"], 0)

        # Case C (Q10): claims failing direction gates (median <= TIE_TOL) must NOT enter Holm ranking.
        # 23 species:
        # - scm: 11 wins (+0.15) + 12 ties (0.0) -> median = 0.0 <= TIE_TOL (both_dir_ok = False!),
        #   joint_p = 1/2048 = 0.00048828125. Must be assigned rank_p = 1.0 (end of ranking).
        # - rf: 12 wins (+0.15) + 1 loss (-0.15) + 10 ties (0.0) -> median = +0.15 > TIE_TOL (both_dir_ok = True),
        #   joint_p = 14/8192 = 0.001708984375 < 0.05/19 = 0.002631578947.
        # Unfaulted: rf gets rank 0 and PASSES Holm; under Q10, scm takes rank 0, fails dir gate,
        # closes step_open, and forces rf to FAIL Holm!
        docs_c = []
        for idx in range(1, 24):
            sp = f"sp_c_{idx:02d}"
            for sch in ("lineage", "study-whole"):
                vme_by_learner = {
                    "gbt": _vme_row(False),
                    "rf": _vme_row(idx <= 12, sm_loss=(idx == 13)),
                    "cart": _vme_row(False),
                    "lasso": _vme_row(False),
                    "scm": _vme_row(idx <= 11),
                }
                docs_c.append(
                    _make_selective_doc(
                        sp,
                        "drug_a",
                        sch,
                        vme_by_learner["rf"],
                        vme_by_learner=vme_by_learner,
                        n_r=40,
                        n_s=60,
                        called_r_at_85=34,
                    )
                )
        res_c = summarize.summarize(docs_c)
        jc_c = {(r["layer"], r["learner"], r["contrast"]): r for r in res_c["joint_claims"]}
        rf_c_cal = jc_c[("calibrated_operating_point", "rf", "score_margin_vs_outcome_blind")]
        scm_c_cal = jc_c[("calibrated_operating_point", "scm", "score_margin_vs_outcome_blind")]
        self.assertAlmostEqual(rf_c_cal["joint_p"], 14 / 8192, places=12)
        self.assertAlmostEqual(rf_c_cal["holm_alpha"], 0.05 / 19, places=12)
        self.assertEqual(rf_c_cal["secondary_holm_pass"], 1)
        self.assertEqual(rf_c_cal["joint_claim_supported"], 1)
        self.assertAlmostEqual(scm_c_cal["joint_p"], 1 / 2048, places=12)
        self.assertAlmostEqual(scm_c_cal["holm_p"], 1.0, places=12)
        self.assertEqual(scm_c_cal["secondary_holm_pass"], 0)

    def test_damaged_inputs_all_finding_38_cases_and_invalid_utf8_no_traceback(self):
        # Finding 38 (all 4 traceback inputs from rvk209c) + Q21 (invalid UTF-8)
        # + F1/F2 calibration validation + type/presence validation across all fields.
        valid_doc = _make_selective_doc(
            "sp_1",
            "drug",
            "lineage",
            {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.25, "margin_plus_distance": 0.10},
        )
        valid_json = json.dumps(valid_doc)

        def _mut_point(mutator):
            d = json.loads(valid_json)
            mutator(d["learners"][0]["policies"][0]["calibrated_operating_point"][3])
            return d

        def _mut_doc(mutator):
            d = json.loads(valid_json)
            mutator(d)
            return d

        zero_fn_doc = _make_selective_doc(
            "sp_1",
            "drug",
            "lineage",
            {"outcome_blind": 0.0, "score_margin": 0.0, "mash_distance": 0.0, "margin_plus_distance": 0.0},
        )
        zero_fn_json = json.dumps(zero_fn_doc)

        def _mut_zero_point(mutator):
            d = json.loads(zero_fn_json)
            mutator(d["learners"][0]["policies"][0]["calibrated_operating_point"][3])
            return d

        def _mut_rung0(mutator):
            d = json.loads(valid_json)
            mutator(d["learners"][0]["policies"][0]["calibrated_operating_point"][0])
            return d

        def _mut_fold_nr_only(pt):
            pt["folds"][0]["n_r"] += 1
            pt["folds"][0]["abstain_r"] += 1

        def _mut_fold_called_rs_only(pt):
            pt["folds"][0]["called_r"] += 1
            pt["folds"][0]["tp"] += 1
            pt["folds"][0]["abstain_r"] -= 1

        cases = [
            # The 4 exact Finding 38 traceback cases from rvk209c line 269:
            ("missing_coverage", _mut_point(lambda pt: pt.pop("coverage"))),
            ("fold_missing_called", _mut_point(lambda pt: pt["folds"][0].pop("called"))),
            ("vme_missing_rate", _mut_point(lambda pt: pt["vme_called"].pop("rate"))),
            ("rate_as_text", _mut_point(lambda pt: pt["vme_called"].__setitem__("rate", "not-a-number"))),
            # Exact-value string/bool/float edge cases ensuring type guards are not bypassed by equality/float():
            ("rate_matching_text", _mut_point(lambda pt: pt["vme_called"].__setitem__("rate", str(pt["vme_called"]["rate"])))),
            ("missing_coverage_r", _mut_point(lambda pt: pt.pop("coverage_r"))),
            ("coverage_matching_text", _mut_point(lambda pt: pt.__setitem__("coverage", str(pt["coverage"])))),
            ("coverage_true_at_1", _mut_rung0(lambda pt: pt.__setitem__("coverage", True))),
            ("coverage_wrong_val", _mut_point(lambda pt: pt.__setitem__("coverage", 0.5))),
            ("rate_false_at_0", _mut_zero_point(lambda pt: pt["vme_called"].__setitem__("rate", False))),
            ("rate_x_false_at_0", _mut_zero_point(lambda pt: pt["vme_called"].__setitem__("x", False))),
            ("rate_nan", _mut_point(lambda pt: pt["vme_called"].__setitem__("rate", float("nan")))),
            ("coverage_inf", _mut_point(lambda pt: pt.__setitem__("coverage", float("inf")))),
            ("fold_not_dict", _mut_point(lambda pt: pt["folds"].__setitem__(0, "bad"))),
            ("fold_called_bool", _mut_point(lambda pt: pt["folds"][0].__setitem__("called", True))),
            ("fold_nr_ns_mismatch", _mut_point(_mut_fold_nr_only)),
            ("fold_called_rs_mismatch", _mut_point(_mut_fold_called_rs_only)),
            ("fold_conf_mismatch", _mut_point(lambda pt: pt["folds"][0].__setitem__("tp", pt["folds"][0]["tp"] + 1))),
            ("fold_abstain_mismatch", _mut_point(lambda pt: pt["folds"][0].__setitem__("abstain_r", pt["folds"][0]["abstain_r"] + 1))),
            ("pt_not_dict", _mut_doc(lambda d: d["learners"][0]["policies"][0]["calibrated_operating_point"].__setitem__(0, "bad"))),
            ("target_cov_text", _mut_point(lambda pt: pt.__setitem__("target_coverage", "0.85"))),
            ("primary_cov_none", _mut_doc(lambda d: d["constants"].__setitem__("primary_coverage", None))),
            ("sparse_min_float", _mut_doc(lambda d: d["constants"].__setitem__("sparse_denominator_min", 25.0))),
            ("ladder_text", _mut_doc(lambda d: d["constants"]["coverage_ladder"].__setitem__(0, "1.0"))),
            ("eval_rev_float", _mut_doc(lambda d: d.__setitem__("evaluation_revision", 14.0))),
            ("unavail_non_str", _mut_doc(lambda d: (d.__setitem__("unavailable_reason", 123), d.__setitem__("learners", [])))),
            ("learner_not_dict", _mut_doc(lambda d: d["learners"].__setitem__(0, None))),
            ("policy_not_dict", _mut_doc(lambda d: d["learners"][0]["policies"].__setitem__(0, 123))),
            ("available_not_bool", _mut_doc(lambda d: d["learners"][0]["policies"][0].__setitem__("available", 1))),
            ("unavail_pol_no_str", _mut_doc(lambda d: (d["learners"][0]["policies"][0].__setitem__("available", False), d["learners"][0]["policies"][0].__setitem__("unavailable_reason", 7)))),
            ("mc_avail_not_bool", _mut_doc(lambda d: d["learners"][0].__setitem__("mondrian_conformal_available", 1))),
            ("mc_not_list", _mut_doc(lambda d: (d["learners"][0].__setitem__("mondrian_conformal_available", True), d["learners"][0].__setitem__("mondrian_conformal", {})))),
            ("mc_pt_not_dict", _mut_doc(lambda d: (d["learners"][0].__setitem__("mondrian_conformal_available", True), d["learners"][0].__setitem__("mondrian_conformal", ["bad"])))),
            # F1 & F2 fold calibration record validations:
            ("cal_missing", _mut_doc(lambda d: d["learners"][0].pop("calibrations"))),
            ("cal_not_dict", _mut_doc(lambda d: d["learners"][0]["calibrations"].__setitem__(0, "bad"))),
            ("cal_bad_fold_idx", _mut_doc(lambda d: d["learners"][0]["calibrations"][0].__setitem__("fold", 5))),
            ("cal_zero_inner_folds", _mut_doc(lambda d: d["learners"][0]["calibrations"][0].__setitem__("inner_folds_run", 0))),
            ("cal_bool_inner_folds", _mut_doc(lambda d: d["learners"][0]["calibrations"][0].__setitem__("inner_folds_run", True))),
            ("cal_bad_grouping", _mut_doc(lambda d: d["learners"][0]["calibrations"][0].__setitem__("inner_grouping", "bogus"))),
        ]

        # Test all damaged dicts via validate_doc (fast) AND key Finding 38 + Q21 cases via CLI.
        for name, bad_doc in cases:
            with self.assertRaises(ValueError, msg=f"case {name} should fail validation") as ctx:
                summarize.validate_doc(bad_doc, source=f"{name}.selective.json")
            self.assertIn(f"{name}.selective.json", str(ctx.exception), name)
            if name in ("rate_nan", "coverage_inf"):
                self.assertIn("finite number", str(ctx.exception), name)

        # Also test zero-denominator coverage must be null when den == 0.
        zero_acc = _make_accounting(0, 10, 0, 10, 0, 0)
        zero_acc["coverage_r"] = 0.0
        with self.assertRaises(ValueError):
            summarize.validate_accounting(zero_acc, "zero.selective.json")

        cli_cases = {
            "missing_coverage": cases[0][1],
            "fold_missing_called": cases[1][1],
            "vme_missing_rate": cases[2][1],
            "rate_as_text": cases[3][1],
            "cal_bad_grouping": cases[-1][1],
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, bad_doc in cli_cases.items():
                in_dir = root / f"in_{name}"
                in_dir.mkdir()
                out_dir = root / f"out_{name}"
                fname = f"{name}.selective.json"
                (in_dir / fname).write_text(json.dumps(bad_doc), encoding="utf-8")
                proc = _run_cli([str(in_dir), "--out", str(out_dir)])
                self.assertEqual(proc.returncode, 1, f"{name}: {proc.stderr}")
                self.assertNotIn("Traceback", proc.stderr + proc.stdout, name)
                self.assertIn(fname, proc.stderr, name)
                self.assertFalse(out_dir.exists(), f"{name}: output dir written on damaged input")

            # Q21: invalid UTF-8 bytes in input .selective.json must name the file with zero traceback.
            d_utf8 = root / "in_bad_utf8"
            d_utf8.mkdir()
            out_utf8 = root / "out_bad_utf8"
            (d_utf8 / "bad_utf8.selective.json").write_bytes(b"\xff\xfe\xfd{not-utf8")
            proc_u = _run_cli([str(d_utf8), "--out", str(out_utf8)])
            self.assertEqual(proc_u.returncode, 1)
            self.assertNotIn("Traceback", proc_u.stderr + proc_u.stdout)
            self.assertIn("bad_utf8.selective.json", proc_u.stderr)
            self.assertFalse(out_utf8.exists())

    def test_zero_id_scan_all_six_forms_seven_settings_colon_rendered_empty_and_decoys(self):
        # Kills F3, Q14, Q15, Q16, Q17, Q18, Q22.
        six_forms = _make_six_id_forms()
        all_ids = set(six_forms)

        for gid in six_forms:
            settings = {
                "json_value": f'{{"note": "{gid}"}}',
                "sentence_end": f"See isolate {gid}. Next line.",
                "json_ext": f"path/{gid}.json",
                "tsv_cell": f"col1\t{gid}\tcol3\n",
                "fna_ext": f"reads/{gid}.fna",
                "underscore_scores": f"{gid}_scores.tsv",
                "hyphen_contigs": f"{gid}-contigs",
                "double_ext": f"{gid}.fna.gz",
                "prefix_suffix_ext": f"pre_{gid}.fna_post",
            }
            for sname, text in settings.items():
                got = summarize.count_id_hits_in_text(text, all_ids)
                self.assertEqual(
                    got,
                    1,
                    f"form={gid} setting={sname} text={text!r}: expected 1 hit, got {got}",
                )

            # Decoys inside longer alphanumeric word or longer number / decimal float must count 0.
            decoys = [
                f"X{gid}Y",
                f"1{gid}2",
                f"{gid}Z",
                f"A{gid}",
            ]
            if gid.isdigit():
                decoys.extend([f"0.{gid}", f"{gid}.5"])
            for decoy in decoys:
                got = summarize.count_id_hits_in_text(decoy, all_ids)
                self.assertEqual(got, 0, f"form={gid} decoy={decoy!r}: expected 0, got {got}")

        # Q16: ID containing ':' (outside LITERAL_ID_TOKEN) detected in text and via CLI.
        colon_id = ":".join(["org", "rvk01"])
        self.assertEqual(summarize.count_id_hits_in_text(f"note {colon_id} ok", {colon_id}), 1)
        self.assertEqual(summarize.count_id_hits_in_text(f"{colon_id}_scores.tsv", {colon_id}), 1)
        self.assertEqual(summarize.count_id_hits_in_text(f"{colon_id}.fna", {colon_id}), 1)
        self.assertEqual(summarize.count_id_hits_in_text(f"X{colon_id}Y", {colon_id}), 0)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base_doc = _make_selective_doc(
                "sp_clean",
                "drug_a",
                "lineage",
                {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.25, "margin_plus_distance": 0.10},
            )

            # Q16 CLI check with colon ID planted in unavailable_reason.
            in_colon = root / "in_colon"
            in_colon.mkdir()
            (in_colon / "clean.selective.json").write_text(json.dumps(base_doc), encoding="utf-8")
            leaked_c = json.loads(json.dumps(base_doc))
            leaked_c["scheme"] = "study-whole"
            leaked_c["unavailable_reason"] = f"note {colon_id} here"
            leaked_c["learners"] = []
            leaked_c["tested"] = 0
            leaked_c["tested_resistant"] = 0
            leaked_c["tested_susceptible"] = 0
            (in_colon / "leaked.selective.json").write_text(json.dumps(leaked_c), encoding="utf-8")
            sp_colon = root / "sp_colon.json"
            sp_colon.write_text(json.dumps({"genomes": [{"id": colon_id}]}), encoding="utf-8")
            out_colon = root / "out_colon"
            proc_c = _run_cli([str(in_colon), "--out", str(out_colon), "--scan-species-json", str(sp_colon)])
            self.assertEqual(proc_c.returncode, 1)
            self.assertIn("genome ids: 1 in ", proc_c.stdout)
            self.assertFalse(out_colon.exists())

            # Q17: ID present ONLY in rendered summary.json (NOT in input .selective.json!)
            # MUST be caught before writing any output files.
            in_rend = root / "in_rend"
            in_rend.mkdir()
            (in_rend / "clean.selective.json").write_text(json.dumps(base_doc), encoding="utf-8")
            sp_rend = root / "sp_rend.json"
            sp_rend.write_text(
                json.dumps({"genomes": [{"id": "grm-selective-summary-v1"}]}), encoding="utf-8"
            )
            out_rend = root / "out_rend"
            proc_r = _run_cli([str(in_rend), "--out", str(out_rend), "--scan-species-json", str(sp_rend)])
            self.assertEqual(proc_r.returncode, 1)
            self.assertIn("genome ids: 1 in 6 files", proc_r.stdout)
            self.assertFalse(out_rend.exists())

            # Q18: Empty species JSON file (0 genome IDs) MUST fail cleanly without writing outputs.
            sp_empty = root / "sp_empty.json"
            sp_empty.write_text(json.dumps({"genomes": []}), encoding="utf-8")
            with self.assertRaises(ValueError):
                summarize.load_species_ids([sp_empty])
            out_empty = root / "out_empty"
            proc_e = _run_cli([str(in_rend), "--out", str(out_empty), "--scan-species-json", str(sp_empty)])
            self.assertEqual(proc_e.returncode, 1)
            self.assertNotIn("Traceback", proc_e.stderr + proc_e.stdout)
            self.assertFalse(out_empty.exists())

    def test_extra_id_pattern_right_boundary_rejects_near_misses_and_catches_exact_e17(self):
        # Ruling 92 Finding 7 (kills E17): IDs holding characters outside [A-Za-z0-9_.-]
        # must keep their right boundary so a letter or digit immediately after the ID
        # produces 0 hits and exits 0 cleanly, while exact bounded IDs are caught.
        plus_a = "+".join(["syn", "401"])
        plus_b = "+".join(["mup", "812"])
        colon_id = ":".join(["org", "rvk01"])
        ids = {plus_a, plus_b, colon_id}

        # Right-boundary and left-boundary near misses must count 0.
        for near_miss in (
            f"note {plus_a}x here",
            f"note {plus_a}a here",
            f"note {plus_a}9 here",
            f"note {plus_b}z here",
            f"note {colon_id}Y here",
            f"note x{plus_a} here",
        ):
            self.assertEqual(
                summarize.count_id_hits_in_text(near_miss, ids),
                0,
                f"near miss {near_miss!r} should not match",
            )

        # Exact bounded occurrences must count 1 each.
        for exact in (
            f"note {plus_a} here",
            f"note {plus_a}. Next sentence.",
            f"note {plus_a}, next item",
            f"{plus_a}_scores.tsv",
            f"note {plus_b}.",
            f"note {colon_id}, ok",
        ):
            self.assertEqual(
                summarize.count_id_hits_in_text(exact, ids),
                1,
                f"exact bounded {exact!r} should match once",
            )

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sp_file = root / "species_plus.json"
            sp_file.write_text(
                json.dumps({"genomes": [{"id": plus_a}, {"id": plus_b}]}),
                encoding="utf-8",
            )
            base_doc = _make_selective_doc(
                "sp_clean",
                "drug_a",
                "lineage",
                {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.25, "margin_plus_distance": 0.10},
            )

            # Clean input holding only right-suffixed near misses must exit 0 and write outputs.
            in_clean = root / "in_clean"
            in_clean.mkdir()
            (in_clean / "clean.selective.json").write_text(json.dumps(base_doc), encoding="utf-8")
            near_doc = json.loads(json.dumps(base_doc))
            near_doc["scheme"] = "study-whole"
            near_doc["unavailable_reason"] = f"clean note {plus_a}x and {plus_b}a only"
            near_doc["learners"] = []
            near_doc["tested"] = 0
            near_doc["tested_resistant"] = 0
            near_doc["tested_susceptible"] = 0
            (in_clean / "near.selective.json").write_text(json.dumps(near_doc), encoding="utf-8")
            out_clean = root / "out_clean"
            proc_clean = _run_cli([str(in_clean), "--out", str(out_clean), "--scan-species-json", str(sp_file)])
            self.assertEqual(proc_clean.returncode, 0, proc_clean.stderr + proc_clean.stdout)
            self.assertIn("genome ids: 0 in ", proc_clean.stdout)
            self.assertTrue((out_clean / "summary.json").exists())
            self.assertEqual(
                sorted(p.name for p in out_clean.iterdir()),
                ["datasets.tsv", "joint_claims.tsv", "sign_tests.tsv", "species_differences.tsv", "summary.json"],
            )

            # Input holding exact bounded IDs (with '.' and ',') must exit 1 and write 0 outputs.
            in_hit = root / "in_hit"
            in_hit.mkdir()
            (in_hit / "clean.selective.json").write_text(json.dumps(base_doc), encoding="utf-8")
            hit_doc = json.loads(json.dumps(base_doc))
            hit_doc["scheme"] = "study-whole"
            hit_doc["unavailable_reason"] = f"leaked {plus_a}. and {plus_b}, here"
            hit_doc["learners"] = []
            hit_doc["tested"] = 0
            hit_doc["tested_resistant"] = 0
            hit_doc["tested_susceptible"] = 0
            (in_hit / "hit.selective.json").write_text(json.dumps(hit_doc), encoding="utf-8")
            out_hit = root / "out_hit"
            proc_hit = _run_cli([str(in_hit), "--out", str(out_hit), "--scan-species-json", str(sp_file)])
            self.assertEqual(proc_hit.returncode, 1, proc_hit.stderr + proc_hit.stdout)
            self.assertIn("genome ids: 2 in ", proc_hit.stdout)
            self.assertNotIn(plus_a, proc_hit.stdout + proc_hit.stderr)
            self.assertNotIn(plus_b, proc_hit.stdout + proc_hit.stderr)
            self.assertFalse(out_hit.exists())

    def test_deep_nesting_lone_surrogates_and_atomic_write_staging_finding_8(self):
        # Ruling 92 Finding 8:
        # 1. 100,000 nested arrays in either a flag file or species JSON must exit 1 with
        #    0 tracebacks, name the file path, and write 0 outputs.
        # 2. Lone UTF-16 surrogate escapes (\ud800) in dataset, another text field, a key,
        #    or species JSON must exit 1 with 0 tracebacks, name the file path, and write 0 outputs.
        # 3. write_rendered_summary must stage into a temporary directory and leave 0 partial
        #    files in --out on encoding or mid-write I/O failure.
        valid_doc = _make_selective_doc(
            "sp_1",
            "drug_a",
            "lineage",
            {"outcome_blind": 0.30, "score_margin": 0.15, "mash_distance": 0.25, "margin_plus_distance": 0.10},
        )
        valid_text = json.dumps(valid_doc)
        deep_nested = "[" * 100000 + "]" * 100000

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            # 1a. 100,000 nested arrays in a flag file.
            in_nest = root / "in_nest"
            in_nest.mkdir()
            (in_nest / "deep_nest.selective.json").write_text(deep_nested, encoding="utf-8")
            out_nest = root / "out_nest"
            proc_n = _run_cli([str(in_nest), "--out", str(out_nest)])
            self.assertEqual(proc_n.returncode, 1)
            self.assertNotIn("Traceback", proc_n.stderr + proc_n.stdout)
            self.assertIn("deep_nest.selective.json", proc_n.stderr)
            self.assertFalse(out_nest.exists())

            # 1b. 100,000 nested arrays in a species JSON file.
            in_ok = root / "in_ok"
            in_ok.mkdir()
            (in_ok / "ok.selective.json").write_text(valid_text, encoding="utf-8")
            sp_nest = root / "deep_species.json"
            sp_nest.write_text(deep_nested, encoding="utf-8")
            out_sp_nest = root / "out_sp_nest"
            proc_sn = _run_cli([str(in_ok), "--out", str(out_sp_nest), "--scan-species-json", str(sp_nest)])
            self.assertEqual(proc_sn.returncode, 1)
            self.assertNotIn("Traceback", proc_sn.stderr + proc_sn.stdout)
            self.assertIn("deep_species.json", proc_sn.stderr)
            self.assertFalse(out_sp_nest.exists())

            # 2a. Lone surrogate escape in dataset value.
            in_surr_ds = root / "in_surr_ds"
            in_surr_ds.mkdir()
            surr_ds_text = valid_text.replace('"sp_1__drug_a"', '"sp_1\\ud800__drug_a"', 1)
            self.assertIn("\\ud800", surr_ds_text)
            (in_surr_ds / "surr_dataset.selective.json").write_text(surr_ds_text, encoding="utf-8")
            out_surr_ds = root / "out_surr_ds"
            proc_sds = _run_cli([str(in_surr_ds), "--out", str(out_surr_ds)])
            self.assertEqual(proc_sds.returncode, 1)
            self.assertNotIn("Traceback", proc_sds.stderr + proc_sds.stdout)
            self.assertIn("surr_dataset.selective.json", proc_sds.stderr)
            self.assertFalse(out_surr_ds.exists())

            # 2b. Lone surrogate escape in another text field (antibiotic) and in an unavailable_reason.
            in_surr_abx = root / "in_surr_abx"
            in_surr_abx.mkdir()
            surr_abx_text = valid_text.replace('"drug_a"', '"drug_\\ud800a"', 1)
            (in_surr_abx / "surr_abx.selective.json").write_text(surr_abx_text, encoding="utf-8")
            out_surr_abx = root / "out_surr_abx"
            proc_sabx = _run_cli([str(in_surr_abx), "--out", str(out_surr_abx)])
            self.assertEqual(proc_sabx.returncode, 1)
            self.assertNotIn("Traceback", proc_sabx.stderr + proc_sabx.stdout)
            self.assertIn("surr_abx.selective.json", proc_sabx.stderr)
            self.assertFalse(out_surr_abx.exists())

            # 2c. Lone surrogate escape inside an extra JSON key.
            in_surr_key = root / "in_surr_key"
            in_surr_key.mkdir()
            surr_key_text = '{"extra_\\ud800": 1, ' + valid_text[1:]
            (in_surr_key / "surr_key.selective.json").write_text(surr_key_text, encoding="utf-8")
            out_surr_key = root / "out_surr_key"
            proc_sk = _run_cli([str(in_surr_key), "--out", str(out_surr_key)])
            self.assertEqual(proc_sk.returncode, 1)
            self.assertNotIn("Traceback", proc_sk.stderr + proc_sk.stdout)
            self.assertIn("surr_key.selective.json", proc_sk.stderr)
            self.assertFalse(out_surr_key.exists())

            # 2d. Lone surrogate escape inside a species JSON file.
            sp_surr = root / "surr_species.json"
            sp_surr.write_text('{"genomes": [{"id": "syn\\ud800"}]}', encoding="utf-8")
            out_sp_surr = root / "out_sp_surr"
            proc_ss = _run_cli([str(in_ok), "--out", str(out_sp_surr), "--scan-species-json", str(sp_surr)])
            self.assertEqual(proc_ss.returncode, 1)
            self.assertNotIn("Traceback", proc_ss.stderr + proc_ss.stdout)
            self.assertIn("surr_species.json", proc_ss.stderr)
            self.assertFalse(out_sp_surr.exists())

            # 3a. Direct write_rendered_summary with bad UTF-8 in 2nd file leaves 0 files in --out.
            out_bad_enc = root / "out_bad_enc"
            with self.assertRaises(ValueError):
                summarize.write_rendered_summary(
                    out_bad_enc,
                    {"datasets.tsv": "ok\n", "species_differences.tsv": "bad\ud800\n"},
                )
            self.assertFalse(out_bad_enc.exists())

            # 3b. Mid-write I/O failure on 2nd of 5 files leaves 0 files (and no staging dir) in --out.
            rendered = {
                "datasets.tsv": "a\n",
                "species_differences.tsv": "b\n",
                "sign_tests.tsv": "c\n",
                "joint_claims.tsv": "d\n",
                "summary.json": "{}\n",
            }
            orig_write_bytes = Path.write_bytes
            orig_write_text = Path.write_text

            for label, precreate in (("new_dir", False), ("existing_empty_dir", True)):
                out_io = root / f"out_io_{label}"
                if precreate:
                    out_io.mkdir()
                calls = {"n": 0}

                def _flaky_write_bytes(self_path, data):
                    calls["n"] += 1
                    if calls["n"] == 2:
                        raise OSError("simulated disk write failure")
                    return orig_write_bytes(self_path, data)

                def _flaky_write_text(self_path, data, *args, **kwargs):
                    calls["n"] += 1
                    if calls["n"] == 2:
                        raise OSError("simulated disk write failure")
                    return orig_write_text(self_path, data, *args, **kwargs)

                with (
                    mock.patch.object(Path, "write_bytes", _flaky_write_bytes),
                    mock.patch.object(Path, "write_text", _flaky_write_text),
                ):
                    with self.assertRaises(OSError):
                        summarize.write_rendered_summary(out_io, rendered)

                if precreate:
                    self.assertEqual(list(out_io.iterdir()), [], f"{label}: partial files left behind")
                else:
                    self.assertFalse(out_io.exists(), f"{label}: partial out dir left behind")

            # 3c. A good write_rendered_summary run leaves only the 5 outputs in --out
            # (no leftover hidden staging directory; kills H15).
            out_good_stage = root / "out_good_stage"
            summarize.write_rendered_summary(out_good_stage, rendered)
            self.assertEqual(
                sorted(p.name for p in out_good_stage.iterdir()),
                sorted(rendered.keys()),
            )


if __name__ == "__main__":
    unittest.main()
