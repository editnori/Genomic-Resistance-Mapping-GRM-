"""Synthetic end-to-end contract tests for the optional `hetero-aft-amr` MIC arm in score.py and compare.py."""

import io
import json
import math
import pathlib
import tempfile
import unittest
from contextlib import redirect_stdout, redirect_stderr

try:
    from tests.mic_aft import common
except ModuleNotFoundError:
    import common

score = common.load("score")
compare = common.load("compare")


def _make_hetero_doc(
    seed=42,
    dataset="synthia_coli__drug_a",
    arms=("released", "linear-aft-amr", "hetero-aft-amr"),
    include_hetero=True,
    split="lineage",
    plan=None,
):
    rows = []
    for f in range(5):
        for j in range(12):
            res = j >= 6
            log2 = 4 if res else -1
            censor = "Exact" if (j % 3 != 0) else ("Above" if res else "AtMost")
            rows.append(
                common.row(
                    f,
                    log2,
                    censor,
                    res,
                    released=float(log2),
                    ordered=log2,
                    grouped_holdout=float(log2),
                    censored_screen=float(log2),
                    aft=float(log2) + 0.1,
                    aft_amr=float(log2) + 0.05,
                    linear_aft_amr=float(log2) + (0.25 if j % 2 == 0 else -0.25),
                    amr_plus_k31_resid=float(log2) + 0.05,
                )
            )
    base_arms = tuple(a for a in arms if a != "hetero-aft-amr")
    doc = common.result(rows, dataset=dataset, arms=base_arms, seed=seed, plan=plan)
    doc["arms"] = list(arms)
    if include_hetero and "hetero-aft-amr" in arms:
        for f, fold in enumerate(doc["folds"]):
            mine = [r for r in doc["tested"] if r["fold"] == f]
            nlls = []
            sigmas = []
            for idx, r in enumerate(mine):
                mu = float(r["linear_aft_amr"]) * 0.9 + float(r["log2"]) * 0.1
                sig = 0.65 if (idx % 2 == 0) else 1.35
                r["hetero_aft_amr"] = mu
                r["hetero_aft_amr_sigma"] = sig
                sigmas.append(sig)
                nlls.append(score.aft_interval_nll(mu, float(r["log2"]), r["censor"], sig))
            fold["hetero_aft_amr"] = {
                "candidates": 9,
                "features_used": 6,
                "lambda_mu": 0.1,
                "lambda_sigma": 0.15,
                "iterations": 14,
                "val_nll": sum(nlls) / len(nlls),
                "test_nll": sum(nlls) / len(nlls),
                "mean_test_sigma": sum(sigmas) / len(sigmas),
                "holdout": json.loads(json.dumps(fold["linear_aft_amr"]["holdout"])),
            }
    plan_label = f"{split}-s{seed}"
    exp = common.expect_row(dataset=dataset, split=split, plan=plan_label, seed=seed, arms=",".join(arms))
    return doc, exp


class HeteroAftAmrContractTests(unittest.TestCase):
    def test_valid_hetero_aft_amr_passes_end_to_end_cli_scoring(self):
        doc, exp = _make_hetero_doc()
        self.assertEqual(score.nll_check(doc), "ok")
        self.assertEqual(score.program_check(doc, exp), "ok")
        self.assertTrue(score.predictions_whole(doc))
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            expect, results, release = common.write_run(tmp, [(exp, doc)])
            out_dir = tmp / "out"
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc = score.main([str(expect), str(results), str(release), str(out_dir)])
            self.assertEqual(rc, 0)
            _, srows = common.read_tsv(out_dir / "scores.tsv")
            arms_seen = [r["arm"] for r in srows]
            self.assertIn("hetero-aft-amr", arms_seen)
            hrow = [r for r in srows if r["arm"] == "hetero-aft-amr"][0]
            self.assertEqual(hrow["unavailable"], "no")
            self.assertNotEqual(hrow["interval_nll"], "")

            _, frows = common.read_tsv(out_dir / "folds.tsv")
            hfrows = [r for r in frows if r["arm"] == "hetero-aft-amr"]
            self.assertEqual(len(hfrows), 5)
            for fr in hfrows:
                self.assertAlmostEqual(float(fr["sigma"]), 1.0, places=9)
                self.assertAlmostEqual(float(fr["lambda"]), 0.1, places=9)
                self.assertNotEqual(fr["interval_nll"], "")

    def test_inseparable_location_scale_and_fold_diagnostics_contract(self):
        # 1. Unrequested arm with orphan hetero_aft_amr_sigma or fold dict must fail.
        doc_no_req, _ = _make_hetero_doc(arms=("released", "linear-aft-amr"), include_hetero=False)
        self.assertTrue(score.predictions_whole(doc_no_req))
        orphan_sig = json.loads(json.dumps(doc_no_req))
        orphan_sig["tested"][0]["hetero_aft_amr_sigma"] = 1.0
        self.assertFalse(score.predictions_whole(orphan_sig))

        orphan_fold = json.loads(json.dumps(doc_no_req))
        orphan_fold["folds"][0]["hetero_aft_amr"] = {"candidates": 1}
        self.assertFalse(score.predictions_whole(orphan_fold))

        # 2. Unavailable arm must clear both location, scale, and fold diagnostics.
        doc_unavail, _ = _make_hetero_doc()
        doc_unavail["hetero_aft_amr_unavailable"] = "fold 4 failed"
        for r in doc_unavail["tested"]:
            r.pop("hetero_aft_amr", None)
        # Leaving scale behind after unavailability must fail predictions_whole.
        self.assertFalse(score.predictions_whole(doc_unavail))
        for r in doc_unavail["tested"]:
            r.pop("hetero_aft_amr_sigma", None)
        # Leaving partial fold diagnostic behind must also fail predictions_whole.
        self.assertFalse(score.predictions_whole(doc_unavail))
        for fl in doc_unavail["folds"]:
            fl.pop("hetero_aft_amr", None)
        self.assertTrue(score.predictions_whole(doc_unavail))

        # 3. Active arm: missing partner, null, string, bool, nonfinite, nonpositive scale all fail.
        doc, _ = _make_hetero_doc()
        missing_partner = json.loads(json.dumps(doc))
        missing_partner["tested"][0].pop("hetero_aft_amr_sigma")
        self.assertFalse(score.predictions_whole(missing_partner))

        for bad_val in (None, "1.0", True, False, 0.0, -0.5, math.nan, math.inf):
            bad = json.loads(json.dumps(doc))
            bad["tested"][0]["hetero_aft_amr_sigma"] = bad_val
            self.assertFalse(score.predictions_whole(bad), repr(bad_val))

    def test_nll_and_mean_sigma_recomputation_and_strict_fold_schema(self):
        doc, _ = _make_hetero_doc()
        # Perturbed test_nll fails nll_check.
        bad_nll = json.loads(json.dumps(doc))
        bad_nll["folds"][0]["hetero_aft_amr"]["test_nll"] += 0.05
        self.assertEqual(score.nll_check(bad_nll), "differs")

        # Perturbed positive mean_test_sigma alone MUST fail nll_check.
        bad_mean_sig = json.loads(json.dumps(doc))
        bad_mean_sig["folds"][0]["hetero_aft_amr"]["mean_test_sigma"] += 0.01
        self.assertEqual(score.nll_check(bad_mean_sig), "differs")

        # Missing ANY required concrete HeteroAftAmrFold key fails _valid_fold_metadata.
        for key in sorted(score.EXPERIMENTAL_ARM_FOLD_ALLOWED_KEYS["hetero-aft-amr"]):
            missing = json.loads(json.dumps(doc))
            missing["folds"][0]["hetero_aft_amr"].pop(key)
            self.assertFalse(score._valid_fold_metadata(missing["folds"][0]), f"missing {key}")

        # Negative / zero / extra key / free-text injection all fail _valid_fold_metadata.
        bad_ls = json.loads(json.dumps(doc))
        bad_ls["folds"][0]["hetero_aft_amr"]["lambda_sigma"] = -0.1
        self.assertFalse(score._valid_fold_metadata(bad_ls["folds"][0]))

        extra = json.loads(json.dumps(doc))
        extra["folds"][0]["hetero_aft_amr"]["unexpected_key"] = 1
        self.assertFalse(score._valid_fold_metadata(extra["folds"][0]))

        for key in sorted(score.EXPERIMENTAL_ARM_FOLD_ALLOWED_KEYS["hetero-aft-amr"]):
            injected = json.loads(json.dumps(doc))
            injected["folds"][0]["hetero_aft_amr"][key] = "SYNTHETIC_FREE_TEXT_TAG"
            self.assertFalse(score._valid_fold_metadata(injected["folds"][0]), key)

        # Populated hetero_aft_amr on an empty fold (test_mic == 0) must fail.
        empty_fold = json.loads(json.dumps(doc))
        empty_fold["folds"][0]["test_mic"] = 0
        self.assertFalse(score._valid_fold_metadata(empty_fold["folds"][0]))

    def test_compare_end_to_end_hetero_exploratory_label_and_legacy_invariance(self):
        # Registry invariants for frozen legacy 9-arm contract (membership and exact order).
        self.assertEqual(len(score.ARMS), 9)
        self.assertIn("hetero-aft-amr", score.ALL_ARMS)
        self.assertEqual(
            compare.SUITE_PAIRS["stage1"],
            [
                ("C0", "twin", "released"),
                ("C1", "grouped-holdout", "released"),
                ("C2", "censored-screen", "grouped-holdout"),
                ("C3", "aft", "censored-screen"),
                ("C4", "aft", "median"),
            ],
        )
        self.assertEqual(
            compare.SUITE_PAIRS["stage2"],
            [
                ("C5", "aft-amr", "aft"),
                ("C6", "linear-aft-amr", "aft-amr"),
                ("C7", "amr-plus-k31-resid", "aft-amr"),
            ],
        )
        self.assertEqual(
            compare.SUITE_PAIRS["all"],
            compare.SUITE_PAIRS["stage1"] + compare.SUITE_PAIRS["stage2"],
        )
        self.assertEqual(compare.SUITE_PAIRS["hetero"], [("C8", "hetero-aft-amr", "linear-aft-amr")])

        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            sp_dir = tmp / "synthia_coli"
            sp_dir.mkdir()
            # Build 3 paired draws (42, 43, 44) across 2 lineage datasets + 1 study dataset:
            # dataset A has both linear-aft-amr and hetero-aft-amr available (lineage & study);
            # dataset B marks hetero-aft-amr unavailable (left out in C8).
            entries = []
            for seed in (42, 43, 44):
                d_a, e_a = _make_hetero_doc(seed=seed, dataset="synthia_coli__drug_a")
                entries.append((e_a, d_a))
                d_s, e_s = _make_hetero_doc(
                    seed=seed,
                    dataset="synthia_coli__drug_a",
                    split="study",
                    plan={"kind": "fold-file", "scheme": f"study-s{seed}", "fold_file_sha256": f"{seed:064x}"},
                )
                entries.append((e_s, d_s))
                d_b, e_b = _make_hetero_doc(seed=seed, dataset="synthia_coli__drug_b")
                d_b["hetero_aft_amr_unavailable"] = "synthetic unavailable"
                for r in d_b["tested"]:
                    r.pop("hetero_aft_amr", None)
                    r.pop("hetero_aft_amr_sigma", None)
                for fl in d_b["folds"]:
                    fl.pop("hetero_aft_amr", None)
                entries.append((e_b, d_b))
            expect, results, release = common.write_run(sp_dir, entries)
            score_out = sp_dir / "scored"
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                rc = score.main([str(expect), str(results), str(release), str(score_out)])
            self.assertEqual(rc, 0)

            cmp_out = tmp / "cmp_hetero"
            buf = io.StringIO()
            with redirect_stdout(buf), redirect_stderr(io.StringIO()):
                rc_cmp = compare.main(["--out", str(cmp_out), "--suite", "hetero", str(score_out)])
            self.assertEqual(rc_cmp, 0)
            _, prows = common.read_tsv(cmp_out / "pairs.tsv")
            self.assertEqual(len(prows), 2)
            lin_c8 = [r for r in prows if r["split"] == "lineage" and r["pair"] == "C8"][0]
            stu_c8 = [r for r in prows if r["split"] == "study" and r["pair"] == "C8"][0]
            self.assertEqual(lin_c8["decides"], "no, exploratory non-deciding")
            self.assertEqual(lin_c8["holm_p"], "")
            self.assertEqual(lin_c8["holm_below_0.05"], "")
            self.assertEqual(lin_c8["compared"], "1")
            self.assertEqual(lin_c8["left_out"], "1")
            self.assertEqual(stu_c8["decides"], "no, exploratory non-deciding")
            self.assertEqual(stu_c8["holm_p"], "")
            self.assertEqual(stu_c8["holm_below_0.05"], "")
            self.assertEqual(stu_c8["secondary_holm_p"], "")
            self.assertEqual(stu_c8["secondary_holm_below_0.05"], "")
            self.assertEqual(stu_c8["compared"], "1")
            self.assertEqual(stu_c8["left_out"], "0")
            summary_txt = (cmp_out / "summary.txt").read_text(encoding="utf-8")
            lin_line = [ln for ln in summary_txt.splitlines() if ln.startswith("lineage C8 ")][0]
            stu_line = [ln for ln in summary_txt.splitlines() if ln.startswith("study C8 ")][0]
            self.assertIn("exploratory non-deciding", lin_line)
            self.assertIn("exploratory non-deciding", stu_line)
            self.assertNotIn("stage subset", summary_txt)

            # Missing score key on hetero path fails closed with exit 2.
            mk_sp = tmp / "synthia_mk"
            miss_key_dir = mk_sp / "scored"
            miss_key_dir.mkdir(parents=True)
            (mk_sp / "expect.tsv").write_text(expect.read_text(encoding="utf-8"), encoding="utf-8")
            for fn in ("checks.tsv", "scores.tsv"):
                text = (score_out / fn).read_text(encoding="utf-8")
                if fn == "scores.tsv":
                    lines = text.splitlines()
                    kept = [lines[0]] + [
                        ln for ln in lines[1:]
                        if not ("synthia_coli__drug_a" in ln and "\tlineage\t" in ln and "\t42\t" in ln and "\thetero-aft-amr\t" in ln)
                    ]
                    text = "\n".join(kept) + "\n"
                (miss_key_dir / fn).write_text(text, encoding="utf-8")
            err_mk = io.StringIO()
            with redirect_stdout(io.StringIO()), redirect_stderr(err_mk):
                self.assertEqual(compare.main(["--out", str(tmp / "cmp_mk"), "--suite", "hetero", str(miss_key_dir)]), 2)
            self.assertIn("lacks the row of", err_mk.getvalue())

            # Duplicate score key on hetero path fails closed with exit 2.
            dk_sp = tmp / "synthia_dk"
            dup_key_dir = dk_sp / "scored"
            dup_key_dir.mkdir(parents=True)
            (dk_sp / "expect.tsv").write_text(expect.read_text(encoding="utf-8"), encoding="utf-8")
            for fn in ("checks.tsv", "scores.tsv"):
                text = (score_out / fn).read_text(encoding="utf-8")
                if fn == "scores.tsv":
                    lines = text.splitlines()
                    h_line = [ln for ln in lines[1:] if "\thetero-aft-amr\t" in ln][0]
                    text = "\n".join(lines + [h_line]) + "\n"
                (dup_key_dir / fn).write_text(text, encoding="utf-8")
            err_dk = io.StringIO()
            with redirect_stdout(io.StringIO()), redirect_stderr(err_dk):
                self.assertEqual(compare.main(["--out", str(tmp / "cmp_dk"), "--suite", "hetero", str(dup_key_dir)]), 2)
            self.assertIn("twice", err_dk.getvalue())

            # Missing required draw (drop seed 44 for drug_a lineage) fails closed with exit 2.
            entries_missing = [
                (e, d) for (e, d) in entries
                if not (e["dataset"] == "synthia_coli__drug_a" and e["split"] == "lineage" and e["seed"] == "44")
            ]
            sp_miss = tmp / "synthia_miss"
            sp_miss.mkdir()
            exp_m, res_m, rel_m = common.write_run(sp_miss, entries_missing)
            sc_m = sp_miss / "scored"
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                self.assertEqual(score.main([str(exp_m), str(res_m), str(rel_m), str(sc_m)]), 0)
            cmp_m = tmp / "cmp_miss"
            err_m = io.StringIO()
            with redirect_stdout(io.StringIO()), redirect_stderr(err_m):
                self.assertEqual(compare.main(["--out", str(cmp_m), "--suite", "hetero", str(sc_m)]), 2)
            self.assertIn("lacks required seed 44", err_m.getvalue())

            # Byte-for-byte legacy suite invariance across ALL SIX output files (including summary.txt):
            # stage2 outputs match identically whether hetero-aft-amr was also present or absent.
            sp_leg = tmp / "synthia_leg"
            sp_leg.mkdir()
            leg_arms = tuple(common.ALL_FITTABLE_ARMS)
            leg_plus = tuple(list(common.ALL_FITTABLE_ARMS) + ["hetero-aft-amr"])
            entries_leg = []
            entries_plus = []
            for seed in (42, 43, 44):
                d1, e1 = _make_hetero_doc(seed=seed, arms=leg_arms, include_hetero=False)
                entries_leg.append((e1, d1))
                d2, e2 = _make_hetero_doc(seed=seed, arms=leg_plus, include_hetero=True)
                entries_plus.append((e2, d2))
            sp_plus = tmp / "synthia_plus"
            sp_plus.mkdir()
            exp_l, res_l, rel_l = common.write_run(sp_leg, entries_leg)
            exp_p, res_p, rel_p = common.write_run(sp_plus, entries_plus)
            sc_l, sc_p = sp_leg / "scored", sp_plus / "scored"
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                self.assertEqual(score.main([str(exp_l), str(res_l), str(rel_l), str(sc_l)]), 0)
                self.assertEqual(score.main([str(exp_p), str(res_p), str(rel_p), str(sc_p)]), 0)
            cmp_l, cmp_p = tmp / "cmp_leg_s2", tmp / "cmp_plus_s2"
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                self.assertEqual(compare.main(["--out", str(cmp_l), "--suite", "stage2", str(sc_l)]), 0)
                self.assertEqual(compare.main(["--out", str(cmp_p), "--suite", "stage2", str(sc_p)]), 0)
            for fname in ("datasets.tsv", "pairs.tsv", "nll_pairs.tsv", "censor_summary.tsv", "left_out.tsv", "summary.txt"):
                self.assertEqual(
                    (cmp_l / fname).read_bytes(),
                    (cmp_p / fname).read_bytes(),
                    f"legacy stage2 {fname} changed when hetero-aft-amr present",
                )


if __name__ == "__main__":
    unittest.main()
