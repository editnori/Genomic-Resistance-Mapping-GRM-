"""Wave 16 synthetic fail-closed regression tests for Block T1 temporal harness repairs.

Covers all 6 blocking P1 defects (`P1-A1`, `P1-A2`, `P1-03`, `P1-04`, `P1-05`, `P1-06`)
plus the 2 recommended P2 fixes (`P2-A3`, `P2-A4`) using strictly synthetic, non-sealed
in-memory/temporary fixtures only.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import sys
import tempfile
import traceback
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
BLOCK_T1_DIR = REPO_ROOT / "scripts" / "block-t1"
if str(BLOCK_T1_DIR) not in sys.path:
    sys.path.insert(0, str(BLOCK_T1_DIR))

import aggregate_t1 as agg  # noqa: E402
import curate_t1 as cur  # noqa: E402
import data_hygiene_gate as dhg  # noqa: E402
import features_t1 as feat  # noqa: E402
import species_runner as spr  # noqa: E402

try:
    from scipy.stats import spearmanr as _scipy_spearmanr
except ImportError:  # pragma: no cover
    _scipy_spearmanr = None

VALID_SHA_1 = "1a2b3c4d5e6f708192a3b4c5d6e7f80910213243"
VALID_SHA_2 = "9f8e7d6c5b4a3928172635445362718091a2b3c4"


def _make_blind_conformal_v2(
    *,
    n: int = 120,
    coverage: float = 0.90,
    cov_r: float = 55.0 / 60.0,
    cov_s: float = 53.0 / 60.0,
    class_gap: float = 2.0 / 60.0,
    singleton_rate: float | None = 0.80,
    abstain_rate: float | None = 0.20,
    empty_rate: float = 0.0,
    alpha_r: float = 0.10,
    alpha_s: float = 0.10,
    policy: str = "nonempty_mondrian",
    oracle_prevalence_used: bool = False,
    online_aci_enabled: bool = False,
) -> dict:
    nm: dict = {
        "n": n,
        "mode": "nonempty_mondrian",
        "alpha_r": alpha_r,
        "alpha_s": alpha_s,
        "coverage": coverage,
        "cov_r": cov_r,
        "cov_s": cov_s,
        "class_gap": class_gap,
        "empty_rate": empty_rate,
    }
    if singleton_rate is not None:
        nm["singleton_rate"] = singleton_rate
    if abstain_rate is not None:
        nm["abstain_rate"] = abstain_rate
    return {
        "policy": policy,
        "oracle_prevalence_used": oracle_prevalence_used,
        "online_aci_enabled": online_aci_enabled,
        "by_alpha": {
            "a10": {
                "nonempty_mondrian": nm,
            }
        },
    }


def _make_species_report(
    sp: str,
    idx: int,
    *,
    commit_sha: str = VALID_SHA_1,
    evaluation_mode: str = "synthetic",
    ece_raw: float = 0.12,
    ece_platt_blind: float | None = 0.04,
    ece_platt_oracle: float = 0.04,
    conformal_native: dict | None = None,
    include_mic: bool = True,
    delta_ba: float = 0.05,
    delta_vme: float = -0.05,
    delta_mic_nll: float = -0.55,
    ds_name: str | None = None,
) -> dict:
    ds_id = ds_name or f"{sp}__drug_{idx}"
    a4_ba = round(0.85 + delta_ba, 12)
    a4_vme = round(0.15 + delta_vme, 12)
    a4_me = round(2.0 * (1.0 - a4_ba) - a4_vme, 12)
    cal: dict = {
        "pi_train": 0.50,
        "pi_t1": 0.50,
        "primary_p4_ece_source": "platt_050",
        "primary_p4_oracle_prevalence_used": False,
        "raw_050": {"n": 120, "n_r": 60, "n_s": 60, "ece": ece_raw},
        "nonconfirmatory_prevalence_shift_diagnostics": {
            "confirmatory_holm_endpoint": False,
            "oracle_prevalence_used": True,
            "pi_t1_oracle": 0.50,
            "platt_bayes_native_3to1": {
                "ece": ece_platt_oracle,
                "vme": 0.05,
                "me": 0.15,
                "ppv": 0.85,
                "npv": 0.94,
            },
            "platt_bayes_native_5to1": {"vme": 0.03},
        },
        "conformal_native": conformal_native if conformal_native is not None else _make_blind_conformal_v2(),
        "vivli_unpooled_by_program": {},
    }
    if ece_platt_blind is not None:
        cal["platt_050"] = {"n": 120, "n_r": 60, "n_s": 60, "ece": ece_platt_blind}

    doc: dict = {
        "schema": "grm-area4b-block-t1-species-v1",
        "species": sp,
        "producer_commit_sha": commit_sha,
        "evaluation_mode": evaluation_mode,
        "n_t1_unique_genomes": 150,
        "n_t1_fetched": 140,
        "n_t1_dedup_clean_genomes": 120,
        "dedup_summary": {
            "n_screened": 140,
            "n_clean": 120,
            "counts_by_class": {"certified_clean": 120, "excluded_D3_mash_near_dup": 20},
        },
        "datasets": [{
            "dataset": ds_id,
            "species": sp,
            "drug": ds_id.split("__", 1)[1],
            "single_study_caveat": False,
            "n_train": 200,
            "n_t1_with_i_record_clean": 0,
            "dedup_clean": {
                "n": 120,
                "n_r": 60,
                "n_s": 60,
                "area4b_full_050": {
                    "n": 120,
                    "n_r": 60,
                    "n_s": 60,
                    "balanced_accuracy": a4_ba,
                    "vme": a4_vme,
                    "me": a4_me,
                    "log_loss": 0.30,
                },
                "rev14_gbt": {"n": 120, "n_r": 60, "n_s": 60, "balanced_accuracy": 0.85, "vme": 0.15, "me": 0.15},
            },
            "full_unfiltered": {
                "n": 140,
                "n_r": 80,
                "n_s": 60,
                "area4b_full_050": {
                    "balanced_accuracy": a4_ba,
                    "vme": a4_vme,
                    "me": a4_me,
                    "log_loss": 0.30,
                },
                "rev14_gbt": {"balanced_accuracy": 0.85, "vme": 0.15, "me": 0.15},
            },
            "dedup_clean_without_i": {"n": 120},
            "dedup_clean_first_look": {"n": 80, "area4b_full_050": {"balanced_accuracy": a4_ba}, "rev14_gbt": {"balanced_accuracy": 0.85}},
            "dedup_clean_second_look_20261112": {"n": 40, "area4b_full_050": {"balanced_accuracy": a4_ba}, "rev14_gbt": {"balanced_accuracy": 0.85}},
            "clinical_calibration": cal,
        }],
        "mic_datasets": [],
    }
    if include_mic:
        doc["mic_datasets"] = [{
            "dataset": ds_id,
            "species": sp,
            "drug": ds_id.split("__", 1)[1],
            "primary_arm": "oof_auglag_b1",
            "primary_p3_eligible": True,
            "n_test_mic": 120,
            "n_test_exact": 80,
            "n_paired_mic": 120,
            "n_paired_exact": 80,
            "n_test_mic_raw": 120,
            "breakpoint_r_above": 1,
            "arms": {
                "released": {
                    "n_mic": 120,
                    "n_exact": 80,
                    "n_ca": 120,
                    "n_nll": 120,
                    "interval_nll": 1.80,
                    "ca": 0.80,
                    "ea_exact": 0.70,
                    "ea_all": 0.80,
                    "vme": 0.20,
                },
                "oof_auglag_b1": {
                    "n_mic": 120,
                    "n_exact": 80,
                    "n_ca": 120,
                    "n_nll": 120,
                    "interval_nll": 1.80 + delta_mic_nll,
                    "ca": 0.90,
                    "ea_exact": 0.75,
                    "ea_all": 0.80,
                    "vme": 0.10,
                },
            },
        }]
    return doc


class TestP1A1OutsideStudySchema(unittest.TestCase):
    def test_candidates_and_pairs_schemas_distinct_membership_and_gz_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            # Synthetic candidates table matching `scripts/outside-study/rehearsal.py::CANDIDATE_COLS`.
            # Note `g_only_i` is eligible in candidates (predicted) but has no R/S pair in pairs.tsv.
            cand_text = (
                "genome_id\tspecies_slug\tpopulation\ton_eligible_dataset\n"
                "g_prim\tescherichia_coli\tprimary (other-study)\tyes\n"
                "g_only_i\tescherichia_coli\tprimary (other-study)\tyes\n"
                "g_same\tescherichia_coli\tsame-study\tyes\n"
                "g_inelig\tescherichia_coli\tprimary (other-study)\tno\n"
                "g_drop\tescherichia_coli\tdropped\tno\n"
                "g_drop_empty\tescherichia_coli\tdropped\t\n"
            )
            cand_tsv = td / "candidates.tsv"
            cand_gz = td / "candidates.tsv.gz"
            cand_tsv.write_text(cand_text, encoding="utf-8")
            with gzip.open(cand_gz, "wt", encoding="utf-8") as fh:
                fh.write(cand_text)

            gids_c, meta_c = cur.load_outside_study_genomes_with_metadata(cand_gz, schema="candidates")
            self.assertEqual(gids_c, {"g_prim", "g_only_i", "g_same"})
            self.assertEqual(meta_c["outside_study_schema"], "candidates")
            self.assertEqual(meta_c["outside_study_membership_criterion"], "outside_study_predicted_population")
            self.assertEqual(cur.load_outside_study_genomes(cand_tsv), {"g_prim", "g_only_i", "g_same"})

            pairs_text = (
                "genome_id\tdataset_id\tcall\tgenome_population\tin_frozen_test\tin_same_study_set\n"
                "g_prim\tescherichia_coli__drug\tR\tprimary (other-study)\tyes\tno\n"
                "g_only_i\tescherichia_coli__drug\tI\tprimary (other-study)\tno\tno\n"
                "g_same\tescherichia_coli__drug\tS\tsame-study\tno\tyes\n"
                "g_drop\tescherichia_coli__drug\tR\tdropped\tno\tno\n"
            )
            pairs_gz = td / "pairs.tsv.gz"
            with gzip.open(pairs_gz, "wt", encoding="utf-8") as fh:
                fh.write(pairs_text)

            gids_p, meta_p = cur.load_outside_study_genomes_with_metadata(pairs_gz, schema="pairs")
            self.assertEqual(gids_p, {"g_prim", "g_same"})
            self.assertNotIn("g_only_i", gids_p)
            self.assertEqual(meta_p["outside_study_schema"], "pairs")
            self.assertEqual(meta_p["outside_study_membership_criterion"], "outside_study_scored_rs_pairs")

            # Explicit schema lock rejects mismatched table type fail-closed.
            with self.assertRaises(ValueError):
                cur.load_outside_study_genomes(cand_gz, schema="pairs")
            with self.assertRaises(ValueError):
                cur.load_outside_study_genomes(pairs_gz, schema="candidates")

    def test_fail_closed_refusals_on_missing_malformed_ambiguous_or_contradictory_tables(self) -> None:
        self.assertEqual(cur.load_outside_study_genomes(None), set())
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            with self.assertRaises(FileNotFoundError):
                cur.load_outside_study_genomes(td / "does_not_exist.tsv.gz")

            bad_cases = {
                "empty.tsv": "",
                "header_only_cands.tsv": "genome_id\tpopulation\ton_eligible_dataset\n",
                "header_only_pairs.tsv": (
                    "genome_id\tdataset_id\tcall\tgenome_population\tin_frozen_test\tin_same_study_set\n"
                ),
                "wrong_cols.tsv": "genome_id\tother_col\ng1\t1\n",
                "partial_pairs.tsv": "genome_id\tin_frozen_test\ng1\tyes\n",
                "reduced_pairs_missing_parity_cols.tsv": "genome_id\tin_frozen_test\tin_same_study_set\ng1\tyes\tno\n",
                "partial_cands.tsv": "genome_id\tpopulation\ng1\tprimary (other-study)\n",
                "ambiguous.tsv": (
                    "genome_id\tdataset_id\tcall\tgenome_population\tpopulation\ton_eligible_dataset\tin_frozen_test\tin_same_study_set\n"
                    "g1\tescherichia_coli__drug\tR\tprimary (other-study)\tprimary (other-study)\tyes\tyes\tno\n"
                ),
                "dup_header.tsv": "genome_id\tpopulation\tpopulation\ton_eligible_dataset\ng1\tdropped\tdropped\tno\n",
                "ragged.tsv": "genome_id\tpopulation\ton_eligible_dataset\ng1\tprimary (other-study)\n",
                "empty_gid.tsv": "genome_id\tpopulation\ton_eligible_dataset\n\tprimary (other-study)\tyes\n",
                "dup_cand_gid.tsv": (
                    "genome_id\tpopulation\ton_eligible_dataset\n"
                    "g1\tprimary (other-study)\tyes\n"
                    "g1\tprimary (other-study)\tyes\n"
                ),
                "unknown_pop.tsv": "genome_id\tpopulation\ton_eligible_dataset\ng1\tmystery_pop\tyes\n",
                "bad_bool.tsv": "genome_id\tpopulation\ton_eligible_dataset\ng1\tprimary (other-study)\tmaybe\n",
                "dropped_eligible.tsv": "genome_id\tpopulation\ton_eligible_dataset\ng1\tdropped\tyes\n",
                "both_pair_flags.tsv": (
                    "genome_id\tdataset_id\tcall\tgenome_population\tin_frozen_test\tin_same_study_set\n"
                    "g1\tescherichia_coli__drug\tR\tprimary (other-study)\tyes\tyes\n"
                ),
                "pair_i_flagged.tsv": (
                    "genome_id\tdataset_id\tcall\tgenome_population\tin_frozen_test\tin_same_study_set\n"
                    "g1\tescherichia_coli__drug\tI\tprimary (other-study)\tyes\tno\n"
                ),
                "pair_cross_pop.tsv": (
                    "genome_id\tdataset_id\tcall\tgenome_population\tin_frozen_test\tin_same_study_set\n"
                    "g1\tescherichia_coli__drug\tR\tprimary (other-study)\tno\tyes\n"
                ),
                "pair_dup_key.tsv": (
                    "genome_id\tdataset_id\tcall\tgenome_population\tin_frozen_test\tin_same_study_set\n"
                    "g1\tescherichia_coli__drug\tR\tprimary (other-study)\tyes\tno\n"
                    "g1\tescherichia_coli__drug\tI\tprimary (other-study)\tno\tno\n"
                ),
                "pair_conflicting_gpop.tsv": (
                    "genome_id\tdataset_id\tcall\tgenome_population\tin_frozen_test\tin_same_study_set\n"
                    "g1\tescherichia_coli__drug_a\tR\tprimary (other-study)\tyes\tno\n"
                    "g1\tescherichia_coli__drug_b\tR\tsame-study\tno\tyes\n"
                ),
            }
            for fname, body in bad_cases.items():
                p = td / fname
                p.write_text(body, encoding="utf-8")
                with self.assertRaises(ValueError, msg=f"Expected ValueError for {fname}"):
                    cur.load_outside_study_genomes(p)

            # Duplicate header name embedding a synthetic accession must never echo into exception or traceback.
            secret_hdr_id = "SAMN55443322"
            dup_hdr_path = td / "dup_secret_hdr.tsv"
            dup_hdr_path.write_text(
                f"genome_id\t{secret_hdr_id}\t{secret_hdr_id}\tpopulation\ton_eligible_dataset\n"
                "g1\tx\tx\tprimary (other-study)\tyes\n",
                encoding="utf-8",
            )
            try:
                cur.load_outside_study_genomes(dup_hdr_path)
            except ValueError as exc_hdr:
                self.assertNotIn(secret_hdr_id, str(exc_hdr))
                self.assertNotIn(secret_hdr_id, traceback.format_exc())
            else:
                self.fail("Duplicate header with accession must raise ValueError")


class TestP1A2BlindP4Calibration(unittest.TestCase):
    def test_primary_p4_reads_strictly_blind_platt_050_not_oracle_bayes_shift(self) -> None:
        species_panel = tuple(f"sp_{i}" for i in range(7))
        ds_panel = tuple(f"{sp}__drug_{i}" for i, sp in enumerate(species_panel))

        # Case 1: Blind platt_050 has 0% ECE reduction (0.12 -> 0.12), while oracle bayes shift has 92% (0.12 -> 0.01).
        # Primary Holm P4 MUST FAIL, proving zero oracle leakage into P4.
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            sp_dir = td / "sp_fail"
            out_dir = td / "out_fail"
            sp_dir.mkdir()
            for i, sp in enumerate(species_panel):
                doc = _make_species_report(sp, i, ece_raw=0.12, ece_platt_blind=0.12, ece_platt_oracle=0.01)
                (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")

            res = agg.aggregate_species_reports(
                list(sp_dir.glob("*.json")),
                out_dir,
                frozen_commit_sha=VALID_SHA_1,
                expected_species=species_panel,
                expected_binary_datasets=ds_panel,
                expected_mic_datasets=ds_panel,
                n_boot=200,
                seed=7,
            )
            p4 = res["holm_primary_dedup_clean"]["P4"]
            self.assertFalse(p4["preregistered_pass"])
            self.assertEqual(p4["ece_source"], "platt_050")
            self.assertFalse(p4["oracle_prevalence_used"])
            self.assertAlmostEqual(p4["relative_ece_reduction"]["median"], 0.0, places=6)

            # Non-confirmatory oracle diagnostic is retained strictly outside Holm.
            diag = res["holm_primary_dedup_clean"]["diagnostics_nonconfirmatory"]["prevalence_shift_ece_reduction"]
            self.assertFalse(diag["in_holm_family"])
            self.assertTrue(diag["oracle_prevalence_used"])
            self.assertAlmostEqual(diag["median"], (0.12 - 0.01) / 0.12, places=6)

        # Case 2: Blind platt_050 achieves 67% ECE reduction while oracle bayes shift is worse (0% reduction).
        # Primary Holm P4 MUST PASS using blind platt_050.
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            sp_dir = td / "sp_pass"
            out_dir = td / "out_pass"
            sp_dir.mkdir()
            for i, sp in enumerate(species_panel):
                doc = _make_species_report(sp, i, ece_raw=0.12, ece_platt_blind=0.04, ece_platt_oracle=0.12)
                (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")

            res = agg.aggregate_species_reports(
                list(sp_dir.glob("*.json")),
                out_dir,
                frozen_commit_sha=VALID_SHA_1,
                expected_species=species_panel,
                expected_binary_datasets=ds_panel,
                expected_mic_datasets=ds_panel,
                n_boot=200,
                seed=7,
            )
            p4 = res["holm_primary_dedup_clean"]["P4"]
            self.assertTrue(p4["preregistered_pass"])
            self.assertAlmostEqual(p4["relative_ece_reduction"]["median"], (0.12 - 0.04) / 0.12, places=6)

    def test_missing_blind_platt_050_fails_closed_and_legacy_conformal_cannot_pass_p4(self) -> None:
        species_panel = tuple(f"sp_{i}" for i in range(7))
        ds_panel = tuple(f"{sp}__drug_{i}" for i, sp in enumerate(species_panel))

        # Missing platt_050 raises ValueError (no fallback to oracle platt_bayes_native_3to1).
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            sp_dir = td / "sp_missing_blind"
            sp_dir.mkdir()
            for i, sp in enumerate(species_panel):
                doc = _make_species_report(sp, i, ece_raw=0.12, ece_platt_blind=None, ece_platt_oracle=0.01)
                (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    list(sp_dir.glob("*.json")),
                    td / "out",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=100,
                )

        # Unverifiable legacy conformal dicts, oracle_prevalence_used=True, missing by_alpha.a10,
        # negative class_gap (-0.20), inconsistent |cov_r - cov_s| != class_gap, or out-of-range coverage
        # remain strictly descriptive and cannot pass confirmatory P4.
        unverified_conformals = [
            {"a10": {"lswc": {"marginal_cov": 0.90}, "mondrian": {"cov_r": 0.90, "cov_s": 0.90, "mondrian_abs_gap": 0.0}}},
            _make_blind_conformal_v2(oracle_prevalence_used=True),
            _make_blind_conformal_v2(empty_rate=0.05),
            _make_blind_conformal_v2(cov_r=0.80, cov_s=1.00, class_gap=-0.20),
            _make_blind_conformal_v2(cov_r=0.80, cov_s=1.00, class_gap=0.02),
            _make_blind_conformal_v2(coverage=1.20),
            # Overall coverage inconsistent with class-weighted coverage (cov_r=cov_s=0.20 vs coverage=0.90).
            _make_blind_conformal_v2(coverage=0.90, cov_r=0.20, cov_s=0.20, class_gap=0.0),
            # Missing singleton_rate and abstain_rate cannot pass confirmatory P4.
            _make_blind_conformal_v2(singleton_rate=None, abstain_rate=None),
            # 100% abstention with 90% coverage is impossible for nonempty binary prediction sets.
            _make_blind_conformal_v2(coverage=0.90, cov_r=0.90, cov_s=0.90, class_gap=0.0, singleton_rate=0.0, abstain_rate=1.0),
            # Mismatched conformal denominator n != dedup_clean.n (120).
            _make_blind_conformal_v2(n=50),
            # Gate B v10 P1 #3: coverage=0.90 with singleton_rate=1.0, abstain_rate=0.0, empty_rate=0.0,
            # and vme_called=me_called=0.0 is mathematically impossible (0 called errors on 100% called implies cov=1.0).
            {
                "policy": "nonempty_mondrian",
                "oracle_prevalence_used": False,
                "online_aci_enabled": False,
                "by_alpha": {
                    "a10": {
                        "nonempty_mondrian": {
                            "n": 120,
                            "mode": "nonempty_mondrian",
                            "alpha_r": 0.10,
                            "alpha_s": 0.10,
                            "coverage": 0.90,
                            "cov_r": 0.90,
                            "cov_s": 0.90,
                            "class_gap": 0.0,
                            "singleton_rate": 1.0,
                            "abstain_rate": 0.0,
                            "empty_rate": 0.0,
                            "vme_called": 0.0,
                            "me_called": 0.0,
                        }
                    }
                },
            },
            {"policy": "nonempty_mondrian", "oracle_prevalence_used": False, "online_aci_enabled": False, "coverage": 0.90, "class_gap": 0.01, "empty_rate": 0.0, "by_alpha": {}},
        ]
        for idx_case, bad_cn in enumerate(unverified_conformals):
            with tempfile.TemporaryDirectory() as tmp:
                td = Path(tmp)
                sp_dir = td / f"sp_leg_{idx_case}"
                out_dir = td / f"out_leg_{idx_case}"
                sp_dir.mkdir()
                for i, sp in enumerate(species_panel):
                    doc = _make_species_report(sp, i, conformal_native=bad_cn)
                    (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
                res = agg.aggregate_species_reports(
                    list(sp_dir.glob("*.json")),
                    out_dir,
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=100,
                )
                p4 = res["holm_primary_dedup_clean"]["P4"]
                self.assertFalse(p4["preregistered_pass"], msg=f"case {idx_case} must not pass P4")
                self.assertEqual(p4["n_legacy_unverified_conformal_excluded"], 7)
                self.assertEqual(p4["relative_ece_reduction"]["n_datasets"], 0)
                self.assertEqual(p4["conformal_n_datasets"], 0)

        # Contradictory P4 provenance metadata or null/missing calibration denominators raise ValueError fail-closed.
        for bad_meta in (
            {"primary_p4_oracle_prevalence_used": True},
            {"primary_p4_ece_source": "platt_bayes_native_3to1"},
            {"raw_050": {"n": None, "n_r": 50, "n_s": 50, "ece": 0.12}},
            {"platt_050": {"ece": 0.04}},
        ):
            with tempfile.TemporaryDirectory() as tmp:
                td = Path(tmp)
                sp_dir = td / "sp_bad_meta"
                sp_dir.mkdir()
                for i, sp in enumerate(species_panel):
                    doc = _make_species_report(sp, i)
                    doc["datasets"][0]["clinical_calibration"].update(bad_meta)
                    (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
                with self.assertRaises(ValueError):
                    agg.aggregate_species_reports(
                        list(sp_dir.glob("*.json")),
                        td / "out",
                        frozen_commit_sha=VALID_SHA_1,
                        expected_species=species_panel,
                        expected_binary_datasets=ds_panel,
                        expected_mic_datasets=ds_panel,
                        n_boot=50,
                    )

        # Direct evaluate_holm_family rejects impossible 100% abstention + 90% coverage and missing rates.
        bad_direct_cal = [
            {
                "species": f"sp_{i}",
                "n_test": 100,
                "n_test_r": 50,
                "n_test_s": 50,
                "ece_raw": 0.12,
                "ece_platt_blind": 0.04,
                "calibration_blind_verified": True,
                "conformal_blind_verified": True,
                "lswc_cov_a10": 0.90,
                "mondrian_cov_r_a10": 0.90,
                "mondrian_cov_s_a10": 0.90,
                "mondrian_abs_gap_a10": 0.0,
                "lswc_singleton_a10": 0.0,
                "lswc_abstain_a10": 1.0,
                "conformal_empty_rate_a10": 0.0,
            }
            for i in range(7)
        ]
        direct_res = agg.evaluate_holm_family([], [], bad_direct_cal, n_boot=50)
        self.assertFalse(direct_res["P4"]["preregistered_pass"])
        self.assertEqual(direct_res["P4"]["conformal_n_datasets"], 0)

        # Direct P4 rejects explicit null `conformal_vme_called_a10=None` with cov_r=0.90 and inconsistent `conformal_vme_all_a10`.
        for extra_cal in (
            {"conformal_vme_called_a10": None, "conformal_me_called_a10": None},
            {"conformal_vme_all_a10": 0.0},
        ):
            bad_direct_v11 = [
                {
                    "species": f"sp_{i}",
                    "n_test": 120,
                    "n_test_r": 60,
                    "n_test_s": 60,
                    "ece_raw": 0.12,
                    "ece_platt_blind": 0.04,
                    "calibration_blind_verified": True,
                    "conformal_blind_verified": True,
                    "lswc_cov_a10": 0.90,
                    "mondrian_cov_r_a10": 0.90,
                    "mondrian_cov_s_a10": 0.90,
                    "mondrian_abs_gap_a10": 0.0,
                    "lswc_singleton_a10": 0.80,
                    "lswc_abstain_a10": 0.20,
                    "conformal_empty_rate_a10": 0.0,
                    **extra_cal,
                }
                for i in range(7)
            ]
            d_res = agg.evaluate_holm_family([], [], bad_direct_v11, n_boot=50)
            self.assertFalse(d_res["P4"]["preregistered_pass"], msg=f"direct P4 must reject {extra_cal}")
            self.assertEqual(d_res["P4"]["conformal_n_datasets"], 0)


class TestP103FailClosedDedupParser(unittest.TestCase):
    def test_valid_decisions_all_seven_rust_dispositions(self) -> None:
        disps = sorted(spr.VALID_DEDUP_DISPOSITIONS)
        expected_ids = [f"syn_gid_{i}" for i in range(len(disps))]
        with tempfile.TemporaryDirectory() as tmp:
            sdir = Path(tmp)
            lines = [
                json.dumps({
                    "genome_id": gid,
                    "disposition": disp,
                    "certified_clean": (disp == "certified_clean"),
                })
                for gid, disp in zip(expected_ids, disps)
            ]
            (sdir / "decisions.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
            clean, summary = spr.parse_dedup_decisions(sdir, expected_ids)
            self.assertEqual(clean, {expected_ids[disps.index("certified_clean")]})
            self.assertEqual(summary["n_screened"], len(disps))
            self.assertEqual(summary["n_clean"], 1)
            self.assertEqual(sum(summary["counts_by_class"].values()), len(disps))

    def test_rejects_wildcard_fallback_malformed_fields_and_coverage_gaps_zero_id_errors(self) -> None:
        secret_id = "SAMN99887766"
        with tempfile.TemporaryDirectory() as tmp:
            sdir = Path(tmp)
            # Only non-decisions *.jsonl exists -> must raise FileNotFoundError (no *.jsonl glob fallback!).
            (sdir / "other.jsonl").write_text(
                json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": True}) + "\n",
                encoding="utf-8",
            )
            with self.assertRaises(FileNotFoundError):
                spr.parse_dedup_decisions(sdir, [secret_id])

            bad_payloads = [
                # Missing disposition (previously defaulted to certified_clean!)
                (json.dumps({"genome_id": secret_id, "certified_clean": True}), [secret_id]),
                # Unknown disposition (embedding a secret ID must NEVER echo into exception or traceback!)
                (json.dumps({"genome_id": secret_id, "disposition": secret_id, "certified_clean": True}), [secret_id]),
                # Missing certified_clean
                (json.dumps({"genome_id": secret_id, "disposition": "certified_clean"}), [secret_id]),
                # Non-bool certified_clean
                (json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": 1}), [secret_id]),
                (json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": "true"}), [secret_id]),
                # Contradictory disposition vs certified_clean
                (json.dumps({"genome_id": secret_id, "disposition": "excluded_D3_mash_near_dup", "certified_clean": True}), [secret_id]),
                (json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": False}), [secret_id]),
                # Duplicate JSON key attack
                ('{"genome_id":"' + secret_id + '","disposition":"excluded_D3_mash_near_dup","disposition":"certified_clean","certified_clean":true}', [secret_id]),
                # Whitespace-padded genome_id in decisions.jsonl must be rejected (not silently stripped)
                (json.dumps({"genome_id": f" {secret_id} ", "disposition": "certified_clean", "certified_clean": True}), [secret_id]),
                # Whitespace-padded genome_id in expected_query_ids must be rejected
                (json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": True}), [f" {secret_id} "]),
                # Missing query coverage (expected 2, saw 1)
                (json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": True}), [secret_id, "SAMN99887767"]),
                # Unexpected extra query ID
                (
                    json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": True}) + "\n"
                    + json.dumps({"genome_id": "SAMN99887799", "disposition": "certified_clean", "certified_clean": True}),
                    [secret_id],
                ),
                # Duplicate genome_id rows
                (
                    json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": True}) + "\n"
                    + json.dumps({"genome_id": secret_id, "disposition": "certified_clean", "certified_clean": True}),
                    [secret_id],
                ),
            ]
            for idx, (content, exp_ids) in enumerate(bad_payloads):
                (sdir / "decisions.jsonl").write_text(content + "\n", encoding="utf-8")
                try:
                    spr.parse_dedup_decisions(sdir, exp_ids)
                except ValueError as exc:
                    self.assertNotIn(secret_id, str(exc))
                    self.assertNotIn(secret_id, traceback.format_exc())
                else:
                    self.fail(f"case {idx} must raise ValueError")

    def test_validate_dedup_index_manifest_requires_rust_counts_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            idx_dir = Path(tmp)
            with self.assertRaises(FileNotFoundError):
                spr.validate_dedup_index_manifest(idx_dir)

            # Valid `src/dedup.rs::IndexManifest`
            (idx_dir / "manifest.json").write_text(
                json.dumps({"counts": {"records": 42}, "index_sha256": "a" * 64}),
                encoding="utf-8",
            )
            doc = spr.validate_dedup_index_manifest(idx_dir)
            self.assertEqual(doc["counts"]["records"], 42)

            for bad in (
                {"counts": {"records": 0}, "index_sha256": "a" * 64},
                {"counts": {"records": True}, "index_sha256": "a" * 64},
                {"record_count": 42, "index_sha256": "a" * 64},  # legacy wrong key must fail!
                {"counts": {"records": 42}},  # missing index_sha256
            ):
                (idx_dir / "manifest.json").write_text(json.dumps(bad), encoding="utf-8")
                with self.assertRaises(ValueError):
                    spr.validate_dedup_index_manifest(idx_dir)


class TestP104Step8CacheProvenance(unittest.TestCase):
    def test_build_provenance_binds_all_code_matrices_scanner_and_inputs_and_invalidates_on_mutation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            tr_mat = td / "tr_mat"
            k15_mat = td / "k15_mat"
            t1_fa = td / "t1_fa"
            for d in (tr_mat, k15_mat, t1_fa):
                d.mkdir()
            for d in (tr_mat, k15_mat):
                (d / "matrix.json").write_text('{"genomes":["g0"],"n_patterns":1}', encoding="utf-8")
                (d / "patterns.bin").write_bytes(b"\x01\x00\x00\x00\x00\x00\x00\x00")
                (d / "kmer_offsets.bin").write_bytes(b"\x00\x00\x00\x00\x00\x00\x00\x00")
                (d / "kmers.bin").write_bytes(b"\x02\x00\x00\x00\x00\x00\x00\x00")
            scanner = td / "kscan"
            scanner.write_bytes(b"ELF_FAKE_SCANNER_V1")
            grm_bin = td / "grm"
            grm_bin.write_bytes(b"ELF_FAKE_GRM_V1")
            (t1_fa / "g_te1.fna.gz").write_bytes(b"FAKE_GZ_FASTA_V1")

            flags = {
                "enable_selective_triage": True,
                "include_legacy_blocks34": False,
                "block2_guard_1se": True,
            }
            payloads = [{
                "ds_id": "escherichia_coli__cefoxitin",
                "tr_samples": [("g0", True)],
                "t1_pairs_all": [("g_te1", True, True, True, True)],
                "train_lineage_of": {"g0": 0},
                "t1_fasta_dir": str(t1_fa),
                "amr_slice": {"g0": [], "g_te1": []},
                "rev14_ds": {},
                "vivli_priors": {},
            }]
            git_prov = {
                "git_available": True,
                "git_commit_sha": VALID_SHA_1,
                "git_dirty": False,
            }
            prov_1 = spr.build_step8_cache_provenance(
                species="escherichia_coli",
                is_sealed_run=True,
                step8_flags=flags,
                curate_hashes={"later_records_file_sha256": "1" * 64},
                input_file_paths={"grm_bin": grm_bin},
                train_matrix_dir=tr_mat,
                k15_matrix_dir=k15_mat,
                scanner_bin=scanner,
                dedup_summary={"n_screened": 1, "n_clean": 1, "counts_by_class": {"certified_clean": 1}},
                dedup_clean_gids={"g_te1"},
                ds_payloads=payloads,
                git_provenance=git_prov,
            )
            # Verify transitive selective/point-mutations/rule-table deps are all pinned in code_sha256.
            for required_dep in (
                "scripts/selective/gp_applicability_uq.py",
                "scripts/selective/prob_combiner.py",
                "scripts/point-mutations/exposure_audit.py",
                "scripts/mechanism/drug_rules.tsv",
            ):
                self.assertIn(required_dep, prov_1["code_sha256"])
            # Zero raw genome IDs in provenance JSON.
            self.assertNotIn("g_te1", json.dumps(prov_1))

            ds_records = [{
                "dataset": "escherichia_coli__cefoxitin",
                "selective_triage": {"schema": "grm-selective-triage-suite-v1"},
                "step8_cache_flags": dict(flags),
                "step8_provenance_sha256": prov_1["manifest_sha256"],
            }]
            cache_env = {
                "schema": spr.STEP8_CACHE_SCHEMA,
                "provenance": prov_1,
                "provenance_sha256": prov_1["manifest_sha256"],
                "flags": dict(flags),
                "datasets_sha256": spr._sha256_canonical_json(ds_records),
                "datasets": ds_records,
            }

            # Unconditionally forbidden during sealed runs — even with allow_cache_reuse=True and matching provenance!
            for allow_flag in (False, True):
                self.assertFalse(
                    spr._step8_cache_is_valid(
                        cache_env,
                        {"escherichia_coli__cefoxitin"},
                        **flags,
                        expected_provenance=prov_1,
                        is_sealed_run=True,
                        allow_cache_reuse=allow_flag,
                    )
                )
            with self.assertRaises(ValueError):
                spr.run_species_pipeline(
                    argparse.Namespace(
                        species="escherichia_coli",
                        refit_root=str(td),
                        work_dir=str(td / "sealed_cache_reject"),
                        train_amr_dir=None,
                        grm_bin=str(grm_bin),
                        allow_synthetic_hashes=False,
                        allow_step8_cache=True,
                    )
                )

            # Build non-sealed (synthetic) provenance envelope to test opt-in reuse & mutation invalidation.
            prov_syn = spr.build_step8_cache_provenance(
                species="escherichia_coli",
                is_sealed_run=False,
                step8_flags=flags,
                curate_hashes={"later_records_file_sha256": "1" * 64},
                input_file_paths={"grm_bin": grm_bin},
                train_matrix_dir=tr_mat,
                k15_matrix_dir=k15_mat,
                scanner_bin=scanner,
                dedup_summary={"n_screened": 1, "n_clean": 1, "counts_by_class": {"certified_clean": 1}},
                dedup_clean_gids={"g_te1"},
                ds_payloads=payloads,
                git_provenance=git_prov,
            )
            ds_records_syn = [{
                "dataset": "escherichia_coli__cefoxitin",
                "selective_triage": {"schema": "grm-selective-triage-suite-v1"},
                "step8_cache_flags": dict(flags),
                "step8_provenance_sha256": prov_syn["manifest_sha256"],
            }]
            cache_env_syn = {
                "schema": spr.STEP8_CACHE_SCHEMA,
                "provenance": prov_syn,
                "provenance_sha256": prov_syn["manifest_sha256"],
                "flags": dict(flags),
                "datasets_sha256": spr._sha256_canonical_json(ds_records_syn),
                "datasets": ds_records_syn,
            }
            # Disabled by default even in synthetic mode; valid only when opted in with clean matching provenance.
            self.assertFalse(
                spr._step8_cache_is_valid(
                    cache_env_syn,
                    {"escherichia_coli__cefoxitin"},
                    **flags,
                    expected_provenance=prov_syn,
                    is_sealed_run=False,
                    allow_cache_reuse=False,
                )
            )
            self.assertTrue(
                spr._step8_cache_is_valid(
                    cache_env_syn,
                    {"escherichia_coli__cefoxitin"},
                    **flags,
                    expected_provenance=prov_syn,
                    is_sealed_run=False,
                    allow_cache_reuse=True,
                )
            )

            # Mutating matrix binary `patterns.bin` invalidates provenance.
            (tr_mat / "patterns.bin").write_bytes(b"\xff\x00\x00\x00\x00\x00\x00\x00")
            prov_mut_mat = spr.build_step8_cache_provenance(
                species="escherichia_coli",
                is_sealed_run=False,
                step8_flags=flags,
                curate_hashes={"later_records_file_sha256": "1" * 64},
                input_file_paths={"grm_bin": grm_bin},
                train_matrix_dir=tr_mat,
                k15_matrix_dir=k15_mat,
                scanner_bin=scanner,
                dedup_summary={"n_screened": 1, "n_clean": 1, "counts_by_class": {"certified_clean": 1}},
                dedup_clean_gids={"g_te1"},
                ds_payloads=payloads,
                git_provenance=git_prov,
            )
            self.assertNotEqual(prov_mut_mat["manifest_sha256"], prov_syn["manifest_sha256"])
            self.assertFalse(
                spr._step8_cache_is_valid(
                    cache_env_syn,
                    {"escherichia_coli__cefoxitin"},
                    **flags,
                    expected_provenance=prov_mut_mat,
                    is_sealed_run=False,
                    allow_cache_reuse=True,
                )
            )

            # Tampering cached metric fails `datasets_sha256` integrity check.
            tampered_env = json.loads(json.dumps(cache_env_syn))
            tampered_env["datasets"][0]["selective_triage"]["schema"] = "tampered"
            self.assertFalse(
                spr._step8_cache_is_valid(
                    tampered_env,
                    {"escherichia_coli__cefoxitin"},
                    **flags,
                    expected_provenance=prov_syn,
                    is_sealed_run=False,
                    allow_cache_reuse=True,
                )
            )

            # Dirty git state or unavailable git must reject cache reuse even when opted in
            # (unconfounded: update per-dataset provenance + datasets_sha256 so ONLY git state differs).
            for bad_git in (
                {"git_available": True, "git_commit_sha": VALID_SHA_1, "git_dirty": True},
                {"git_available": False, "git_commit_sha": VALID_SHA_1, "git_dirty": False},
                {"git_available": True, "git_commit_sha": "0" * 40, "git_dirty": False},
            ):
                prov_bad_git = spr.build_step8_cache_provenance(
                    species="escherichia_coli",
                    is_sealed_run=False,
                    step8_flags=flags,
                    curate_hashes={"later_records_file_sha256": "1" * 64},
                    input_file_paths={"grm_bin": grm_bin},
                    train_matrix_dir=tr_mat,
                    k15_matrix_dir=k15_mat,
                    scanner_bin=scanner,
                    dedup_summary={"n_screened": 1, "n_clean": 1, "counts_by_class": {"certified_clean": 1}},
                    dedup_clean_gids={"g_te1"},
                    ds_payloads=payloads,
                    git_provenance=bad_git,
                )
                bad_ds = [{
                    **ds_records_syn[0],
                    "step8_provenance_sha256": prov_bad_git["manifest_sha256"],
                }]
                bad_env = {
                    "schema": spr.STEP8_CACHE_SCHEMA,
                    "provenance": prov_bad_git,
                    "provenance_sha256": prov_bad_git["manifest_sha256"],
                    "flags": dict(flags),
                    "datasets_sha256": spr._sha256_canonical_json(bad_ds),
                    "datasets": bad_ds,
                }
                self.assertFalse(
                    spr._step8_cache_is_valid(
                        bad_env,
                        {"escherichia_coli__cefoxitin"},
                        **flags,
                        expected_provenance=prov_bad_git,
                        is_sealed_run=False,
                        allow_cache_reuse=True,
                    )
                )


class TestP105AggregationManifestAndCommitLock(unittest.TestCase):
    def test_validate_commit_sha_rejects_placeholders_and_malformed_strings(self) -> None:
        self.assertEqual(agg.validate_commit_sha(VALID_SHA_1), VALID_SHA_1)
        for bad in ("unrecorded", "", "HEAD", "0" * 40, "f" * 40, "a" * 40, "7d09541e", VALID_SHA_1.upper(), "z" * 40, None, 123):
            with self.assertRaises(ValueError, msg=f"commit_sha={bad!r} must be rejected"):
                agg.validate_commit_sha(bad)

    def test_rejects_duplicates_manifest_mismatch_commit_mismatch_and_mixed_eval_modes(self) -> None:
        species_panel = ("sp_a", "sp_b", "sp_c")
        ds_panel = ("sp_a__drug_0", "sp_b__drug_1", "sp_c__drug_2")

        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            base_dir = td / "base"
            base_dir.mkdir()
            for i, sp in enumerate(species_panel):
                (base_dir / f"{sp}.json").write_text(
                    json.dumps(_make_species_report(sp, i)), encoding="utf-8"
                )
            paths = sorted(base_dir.glob("*.json"))

            # 1. Missing species vs manifest
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    paths[:2], td / "o1",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=50,
                )

            # 2. Unexpected extra species vs manifest
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    paths, td / "o2",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel[:2],
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=50,
                )

            # 3. Duplicate species report
            dup_path = td / "sp_a_dup.json"
            dup_path.write_text((base_dir / "sp_a.json").read_text(encoding="utf-8"), encoding="utf-8")
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    paths + [dup_path], td / "o3",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=50,
                )

            # 4. Binary dataset manifest mismatch (independent of species)
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    paths, td / "o4",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel + ("sp_c__missing_drug",),
                    expected_mic_datasets=ds_panel,
                    n_boot=50,
                )

            # 5. MIC dataset manifest mismatch (independent of binary manifest)
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    paths, td / "o5",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel[:2],
                    n_boot=50,
                )

            # 6. Producer commit SHA mismatch
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    paths, td / "o6",
                    frozen_commit_sha=VALID_SHA_2,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=50,
                )

            # 7. Mixed evaluation_mode across reports
            mix_dir = td / "mix"
            mix_dir.mkdir()
            for i, sp in enumerate(species_panel):
                mode = "sealed" if i == 0 else "synthetic"
                (mix_dir / f"{sp}.json").write_text(
                    json.dumps(_make_species_report(sp, i, evaluation_mode=mode)),
                    encoding="utf-8",
                )
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    sorted(mix_dir.glob("*.json")), td / "o7",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=50,
                )

            # 8. CLI requires --frozen-commit-sha and manifest; succeeds with JSON manifest
            with self.assertRaises(SystemExit):
                agg.main(["--species-results-dir", str(base_dir), "--out-dir", str(td / "cli_bad")])
            manifest_p = td / "manifest.json"
            manifest_p.write_text(
                json.dumps({
                    "species": list(species_panel),
                    "binary_datasets": list(ds_panel),
                    "mic_datasets": list(ds_panel),
                }),
                encoding="utf-8",
            )
            rc = agg.main([
                "--species-results-dir", str(base_dir),
                "--out-dir", str(td / "cli_ok"),
                "--frozen-commit-sha", VALID_SHA_1,
                "--expected-manifest", str(manifest_p),
                "--n-boot", "100",
            ])
            self.assertEqual(rc, 0)
            out_doc = json.loads((td / "cli_ok" / "results.json").read_text(encoding="utf-8"))
            self.assertTrue(out_doc["manifest_verified"])
            self.assertEqual(out_doc["frozen_commit_sha"], VALID_SHA_1)

            # 9. Species-replication inflation guard: datasets carrying `escherichia_coli__` prefix
            # cannot be placed under 7 fake species reports to inflate independent cluster count.
            infl_dir = td / "inflate"
            infl_dir.mkdir()
            fake_species = tuple(f"fake_sp_{i}" for i in range(7))
            ecoli_ds = tuple(f"escherichia_coli__drug_{i}" for i in range(7))
            for i, sp in enumerate(fake_species):
                doc = _make_species_report(sp, i, ds_name=ecoli_ds[i])
                (infl_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    sorted(infl_dir.glob("*.json")), td / "o_inflate",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=fake_species,
                    expected_binary_datasets=ecoli_ds,
                    expected_mic_datasets=ecoli_ds,
                    n_boot=50,
                )

            # 10. P3 post-attrition count enforcement and strict boolean `primary_p3_eligible`.
            for bad_mic_patch in (
                {"primary_p3_eligible": "false", "n_test_mic": 120, "n_test_exact": 80},
                {"primary_p3_eligible": True, "n_test_mic": 1, "n_test_exact": 1},
                {"primary_p3_eligible": True, "n_test_mic": 99, "n_test_exact": 50},
                {"primary_p3_eligible": True, "n_test_mic": 100, "n_test_exact": 49},
                {"primary_p3_eligible": False, "n_test_mic": 50, "n_test_exact": 60},
            ):
                p3_dir = td / f"bad_p3_{abs(hash(str(bad_mic_patch)))}"
                p3_dir.mkdir()
                for i, sp in enumerate(species_panel):
                    doc = _make_species_report(sp, i)
                    doc["mic_datasets"][0].update(bad_mic_patch)
                    (p3_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
                with self.assertRaises(ValueError, msg=f"bad mic patch {bad_mic_patch} must fail closed"):
                    agg.aggregate_species_reports(
                        sorted(p3_dir.glob("*.json")), td / f"out_{p3_dir.name}",
                        frozen_commit_sha=VALID_SHA_1,
                        expected_species=species_panel,
                        expected_binary_datasets=ds_panel,
                        expected_mic_datasets=ds_panel,
                        n_boot=50,
                    )

            # 11. P3 paired arm scoring parity: 120 rows in reference arm vs 1 row in comparison arm
            # MUST fail closed in both `_summarize_mic_tested_rows` and `aggregate_species_reports`.
            tested_partial = [
                {
                    "log2": 2,
                    "censor": "exact" if j < 80 else "right",
                    "resistant": (j % 2 == 0),
                    "median": 2.0,
                    "released": 2.0,
                    "oof_auglag_b1": 2.0 if j == 0 else None,
                    "oof_auglag_b1_latent": 2.0 if j == 0 else None,
                }
                for j in range(120)
            ]
            partial_summary = spr._summarize_mic_tested_rows(
                ds_id="escherichia_coli__cefoxitin",
                species="escherichia_coli",
                drug_sl="cefoxitin",
                tested=tested_partial,
                requested_arms={"released", "oof-auglag-b1"},
                is_primary_p3_prespecified=True,
                bp=1,
            )
            self.assertFalse(partial_summary["primary_p3_eligible"])
            self.assertEqual(partial_summary["n_test_mic"], 1)
            self.assertEqual(partial_summary["n_paired_mic"], 1)
            self.assertEqual(partial_summary["arms"]["released"]["n_mic"], 1)
            self.assertEqual(partial_summary["arms"]["oof_auglag_b1"]["n_mic"], 1)

            unpaired_dir = td / "unpaired_p3"
            unpaired_dir.mkdir()
            for i, sp in enumerate(species_panel):
                doc = _make_species_report(sp, i)
                doc["mic_datasets"][0]["arms"]["oof_auglag_b1"]["n_mic"] = 1
                doc["mic_datasets"][0]["arms"]["oof_auglag_b1"]["n_exact"] = 1
                doc["mic_datasets"][0]["arms"]["oof_auglag_b1"]["n_ca"] = 1
                (unpaired_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    sorted(unpaired_dir.glob("*.json")), td / "out_unpaired",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=ds_panel,
                    n_boot=50,
                )

            # 12. Boolean/out-of-range metrics, zero class support, first/second-look exports,
            # unknown MIC censor / fractional dilution steps, n_nll mismatch, JSON overflow, and inf bootstrap.
            with self.assertRaises(ValueError):
                agg.score_mic_predictions(
                    [{"log2": 2, "censor": "BogusCensor", "resistant": True, "released": 2.0}],
                    "released",
                )
            with self.assertRaises(ValueError):
                agg.score_mic_predictions(
                    [{"log2": 2.5, "censor": "exact", "resistant": True, "released": 2.0}],
                    "released",
                )
            with self.assertRaises(ValueError):
                agg._json_loads_strict('{"x": 1e999}')
            with self.assertRaises(ValueError):
                spr._json_loads_strict('{"x": 1e999}')
            with self.assertRaises(ValueError):
                agg.species_clustered_bootstrap_ci([0.1, float("inf"), 0.1], ["a", "b", "c"], n_boot=50)

            bool_metric_mutations = [
                lambda doc: doc["datasets"][0]["dedup_clean"]["area4b_full_050"].__setitem__("balanced_accuracy", True),
                lambda doc: doc["datasets"][0]["dedup_clean"]["area4b_full_050"].__setitem__("vme", False),
                lambda doc: doc["mic_datasets"][0]["arms"]["oof_auglag_b1"].__setitem__("interval_nll", False),
                lambda doc: doc["mic_datasets"][0]["arms"]["oof_auglag_b1"].__setitem__("ca", True),
                lambda doc: doc["mic_datasets"][0]["arms"]["oof_auglag_b1"].__setitem__("ea_exact", True),
                lambda doc: doc["mic_datasets"][0]["arms"]["oof_auglag_b1"].__setitem__("n_nll", 50),
                lambda doc: doc["datasets"][0]["dedup_clean"].__setitem__("n_r", 10),  # n_r + n_s != n
                lambda doc: (doc["datasets"][0]["dedup_clean"].__setitem__("n_r", 0), doc["datasets"][0]["dedup_clean"].__setitem__("n_s", 120)),
                lambda doc: doc["datasets"][0]["dedup_clean_first_look"]["area4b_full_050"].__setitem__("balanced_accuracy", True),
                lambda doc: doc["datasets"][0]["dedup_clean_second_look_20261112"]["area4b_full_050"].__setitem__("balanced_accuracy", 2.5),
                lambda doc: doc["datasets"][0]["dedup_clean"].__setitem__("catalog_v2_net_tp_gain", 1.9),
                lambda doc: doc["datasets"][0]["dedup_clean"].__setitem__("catalog_v2_net_fp_change", "-2"),
                # Stub binary dataset carrying only its ID cannot silently drop out of P1/P2/P4!
                lambda doc: doc.__setitem__("datasets", [{"dataset": doc["datasets"][0]["dataset"]}]),
                # Empty dedup_clean without an explicit excluded_reason must fail closed.
                lambda doc: doc["datasets"][0].__setitem__("dedup_clean", {"n": 0, "n_r": 0, "n_s": 0}),
                # Stub MIC dataset missing required eligibility/count/arms fields must fail closed.
                lambda doc: doc.__setitem__("mic_datasets", [{"dataset": doc["mic_datasets"][0]["dataset"]}]),
                # Inconsistent arm denominators inside dedup_clean (10 vs 120) must fail closed.
                lambda doc: doc["datasets"][0]["dedup_clean"]["area4b_full_050"].__setitem__("n", 10),
                # Null n_t1_dedup_clean and boolean n_t1_with_i_record_clean must fail closed.
                lambda doc: doc["datasets"][0].__setitem__("n_t1_dedup_clean", None),
                lambda doc: doc["datasets"][0].__setitem__("n_t1_with_i_record_clean", True),
                # Species-level zero clean genomes contradicting positive dataset denominators must fail closed.
                lambda doc: (
                    doc.__setitem__("n_t1_dedup_clean_genomes", 0),
                    doc["dedup_summary"].__setitem__("n_clean", 0),
                    doc["dedup_summary"].__setitem__("counts_by_class", {"certified_clean": 0, "excluded_D3_mash_near_dup": 140}),
                ),
                # First-look slice arm denominator mismatch (10 vs 80), BA with n=0, excess n_r (70 > 60), and n=0 with n_r+n_s>0.
                lambda doc: doc["datasets"][0]["dedup_clean_first_look"]["area4b_full_050"].__setitem__("n", 10),
                lambda doc: doc["datasets"][0]["dedup_clean_first_look"].__setitem__("n", 0),
                lambda doc: doc["datasets"][0]["dedup_clean_first_look"].update({"n": 80, "n_r": 70, "n_s": 10}),
                lambda doc: doc["datasets"][0]["dedup_clean_second_look_20261112"].update({"n": 0, "n_r": 50, "n_s": 30, "area4b_full_050": {}, "rev14_gbt": {}}),
                # Dataset n_t1_fetched=0 with positive clean counts, and n_train=0 on scored dataset.
                lambda doc: doc["datasets"][0].__setitem__("n_t1_fetched", 0),
                lambda doc: doc["datasets"][0].__setitem__("n_train", 0),
                # Zero clean binary observations with 120 paired MIC observations must fail closed.
                lambda doc: doc["datasets"][0].update({
                    "excluded_reason": "zero_dedup_clean",
                    "dedup_clean": {"n": 0, "n_r": 0, "n_s": 0},
                    "full_unfiltered": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_without_i": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_first_look": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_second_look_20261112": {"n": 0, "n_r": 0, "n_s": 0},
                    "clinical_calibration": {},
                }),
                # Contradictory MIC excluded_reason="quarantined" with primary_p3_eligible=True must fail closed.
                lambda doc: doc["mic_datasets"][0].__setitem__("excluded_reason", "quarantined"),
                # Zero-clean entry with invalid shared metadata (`n_train=False` or `single_study_caveat="false"`) must fail closed.
                lambda doc: doc["datasets"][0].update({
                    "excluded_reason": "zero_dedup_clean",
                    "dedup_clean": {"n": 0, "n_r": 0, "n_s": 0},
                    "full_unfiltered": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_without_i": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_first_look": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_second_look_20261112": {"n": 0, "n_r": 0, "n_s": 0},
                    "clinical_calibration": {},
                    "n_train": False,
                }),
                lambda doc: doc["datasets"][0].update({
                    "excluded_reason": "zero_dedup_clean",
                    "dedup_clean": {"n": 0, "n_r": 0, "n_s": 0},
                    "full_unfiltered": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_without_i": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_first_look": {"n": 0, "n_r": 0, "n_s": 0},
                    "dedup_clean_second_look_20261112": {"n": 0, "n_r": 0, "n_s": 0},
                    "clinical_calibration": {},
                    "single_study_caveat": "false",
                }),
                # Gate B v8 P1 #1: Omitted primary MIC eligibility fields (`breakpoint_r_above`, `n_paired_mic`,
                # `n_paired_exact`, `n_test_mic_raw`) must fail closed.
                lambda doc: doc["mic_datasets"][0].pop("breakpoint_r_above", None),
                lambda doc: (doc["mic_datasets"][0].pop("n_paired_mic", None), doc["mic_datasets"][0].pop("n_paired_exact", None)),
                lambda doc: doc["mic_datasets"][0].pop("n_test_mic_raw", None),
                lambda doc: (
                    doc["mic_datasets"][0].__setitem__("primary_p3_eligible", False),
                    doc["mic_datasets"][0].pop("n_paired_mic", None),
                    doc["mic_datasets"][0].pop("n_paired_exact", None),
                ),
                # Gate B v8 P1 #2: Contradictory binary confusion counts (`tp=tn=0, fp=fn=60` with `ba=1.0, vme=me=0`)
                # and algebraically inconsistent rate-only values (`ba != 1 - 0.5*(vme+me)`) must fail closed.
                lambda doc: doc["datasets"][0]["dedup_clean"]["area4b_full_050"].update({
                    "tp": 0, "tn": 0, "fp": 60, "fn": 60, "balanced_accuracy": 1.0, "vme": 0.0, "me": 0.0,
                }),
                lambda doc: doc["datasets"][0]["dedup_clean"]["area4b_full_050"].update({
                    "tp": 55, "fn": 5, "fp": 7,  # partial confusion counts missing tn
                }),
                lambda doc: doc["datasets"][0]["dedup_clean"]["area4b_full_050"].update({
                    "balanced_accuracy": 0.99, "vme": 0.20, "me": 0.20,
                }),
                # Gate B v8 P1 #3: Contradictory duplicate ECE measurements between dedup_clean and clinical_calibration.
                lambda doc: doc["datasets"][0]["dedup_clean"]["area4b_full_050"].__setitem__("ece", 0.02),
                lambda doc: doc["datasets"][0]["dedup_clean"].__setitem__(
                    "area4b_platt_050", {"n": 120, "n_r": 60, "n_s": 60, "ece": 0.30}
                ),
                lambda doc: doc["datasets"][0]["clinical_calibration"].__setitem__("pi_t1", 0.20),
                # Gate B v8 P2 #1: Complementary slice partition totals (`without_i + with_i != dc_n`,
                # `first_look + second_look != dc_n`, and complementary class totals) must fail closed.
                lambda doc: doc["datasets"][0].__setitem__("n_t1_with_i_record_clean", 120),
                lambda doc: (
                    doc["datasets"][0]["dedup_clean_first_look"].__setitem__("n", 50),
                    doc["datasets"][0]["dedup_clean_second_look_20261112"].__setitem__("n", 40),
                ),
                lambda doc: (
                    doc["datasets"][0]["dedup_clean_first_look"].update({"n": 80, "n_r": 40, "n_s": 40}),
                    doc["datasets"][0]["dedup_clean_second_look_20261112"].update({"n": 40, "n_r": 10, "n_s": 30}),
                ),
                # Gate B v9 P1 #1: Partial binary rate infeasibility (`me` removed, BA=1.0, VME=0.10 -> implied spec=1.10).
                lambda doc: (
                    doc["datasets"][0]["dedup_clean"]["area4b_full_050"].pop("me", None),
                    doc["datasets"][0]["dedup_clean"]["area4b_full_050"].update({"balanced_accuracy": 1.0, "vme": 0.10}),
                ),
                # Gate B v9 P1 #2: Cross-block derived contradiction (`tp=tn=0, fp=fn=60` exclusively in `raw_050`
                # vs `ba=1.0, vme=me=0.0` in `dedup_clean.area4b_full_050`).
                lambda doc: (
                    doc["datasets"][0]["dedup_clean"]["area4b_full_050"].update({"balanced_accuracy": 1.0, "vme": 0.0, "me": 0.0}),
                    doc["datasets"][0]["clinical_calibration"]["raw_050"].update({"tp": 0, "tn": 0, "fp": 60, "fn": 60}),
                ),
                # Gate B v9 P1 #3: Weighted MIC NLL component contradiction (`interval_nll=1.25` vs component NLLs=3.0)
                # and infeasible `ca=1.0, vme=1.0, me=1.0`.
                lambda doc: doc["mic_datasets"][0]["arms"]["oof_auglag_b1"].update({"nll_exact": 3.0, "nll_censored": 3.0}),
                lambda doc: doc["mic_datasets"][0]["arms"]["oof_auglag_b1"].update({"ca": 1.0, "vme": 1.0, "me": 1.0}),
                lambda doc: doc["mic_datasets"][0]["arms"]["oof_auglag_b1"].update({"ea_exact": 0.10, "ea_all": 1.0}),
                # Gate B v9 P2 #1: Ineligible arm with zero counts + finite metrics, and auxiliary arm with CA + null breakpoint.
                lambda doc: doc["mic_datasets"][0].update({
                    "primary_p3_eligible": False,
                    "arms": {
                        **doc["mic_datasets"][0]["arms"],
                        "aft_amr": {"n_mic": 0, "n_exact": 0, "n_ca": 0, "n_nll": 0, "ca": 0.90, "interval_nll": 1.0},
                    },
                }),
                lambda doc: doc["mic_datasets"][0].update({
                    "primary_p3_eligible": False,
                    "breakpoint_r_above": None,
                    "arms": {
                        "released": {"n_mic": 120, "n_exact": 80, "n_ca": 0, "n_nll": 120, "interval_nll": 1.80, "ea_exact": 0.72},
                        "oof_auglag_b1": {"n_mic": 120, "n_exact": 80, "n_ca": 0, "n_nll": 120, "interval_nll": 1.25, "ea_exact": 0.76},
                        "aft_amr": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "ca": 0.88},
                    },
                }),
                # Gate B v9 P2 #3: First-look arm reporting 79 R + 1 S inside parent with only 60 R when slice counts absent.
                lambda doc: doc["datasets"][0]["dedup_clean_first_look"]["area4b_full_050"].update({
                    "n": 80, "n_r": 79, "n_s": 1,
                }),
                # Gate B v10 P1 #1: Paired MIC arms implying incompatible resistant class counts (40 vs 60 on n=100).
                lambda doc: doc["mic_datasets"][0].update({
                    "n_test_mic": 100,
                    "n_test_exact": 80,
                    "n_paired_mic": 100,
                    "n_paired_exact": 80,
                    "n_test_mic_raw": 100,
                    "arms": {
                        "released": {"n_mic": 100, "n_exact": 80, "n_ca": 100, "n_nll": 100, "interval_nll": 1.80, "ca": 0.40, "ea_exact": 0.72, "vme": 0.0, "me": 1.0},
                        "oof_auglag_b1": {"n_mic": 100, "n_exact": 80, "n_ca": 100, "n_nll": 100, "interval_nll": 1.25, "ca": 0.60, "ea_exact": 0.76, "vme": 0.0, "me": 1.0},
                    },
                }),
                # Gate B v10 P1 #2: Parent arm reports 120 correct predictions while complementary 80+40 slices report 0 correct.
                lambda doc: (
                    doc["datasets"][0]["dedup_clean"]["area4b_full_050"].update({
                        "tp": 60, "tn": 60, "fp": 0, "fn": 0, "balanced_accuracy": 1.0, "vme": 0.0, "me": 0.0,
                    }),
                    doc["datasets"][0]["dedup_clean_first_look"].update({
                        "n": 80, "n_r": 40, "n_s": 40,
                        "area4b_full_050": {"n": 80, "n_r": 40, "n_s": 40, "tp": 0, "tn": 0, "fp": 40, "fn": 40, "balanced_accuracy": 0.0, "vme": 1.0, "me": 1.0},
                    }),
                    doc["datasets"][0]["dedup_clean_second_look_20261112"].update({
                        "n": 40, "n_r": 20, "n_s": 20,
                        "area4b_full_050": {"n": 40, "n_r": 20, "n_s": 20, "tp": 0, "tn": 0, "fp": 20, "fn": 20, "balanced_accuracy": 0.0, "vme": 1.0, "me": 1.0},
                    }),
                ),
                # Gate B v10 P2 #1: BA=1, VME=0, PPV=NPV=0 with omitted ME (implied specificity=1 must feed PPV/NPV checks).
                lambda doc: (
                    doc["datasets"][0]["dedup_clean"]["area4b_full_050"].pop("me", None),
                    doc["datasets"][0]["dedup_clean"]["area4b_full_050"].update({
                        "balanced_accuracy": 1.0, "vme": 0.0, "ppv": 0.0, "npv": 0.0,
                    }),
                ),
                # Gate B v10 P2 #2: Zero raw/paired MIC with auxiliary arm reporting `ca=1.0` without denominators.
                lambda doc: doc["mic_datasets"][0].update({
                    "primary_p3_eligible": False,
                    "n_test_mic": 0,
                    "n_test_exact": 0,
                    "n_paired_mic": 0,
                    "n_paired_exact": 0,
                    "n_test_mic_raw": 0,
                    "arms": {
                        "released": {"n_mic": 0, "n_exact": 0, "n_ca": 0, "n_nll": 0},
                        "oof_auglag_b1": {"n_mic": 0, "n_exact": 0, "n_ca": 0, "n_nll": 0},
                        "aft_amr": {"ca": 1.0},
                    },
                }),
                # Gate B v10 P2 #2 (positive raw MIC, still missing supporting arm denominators on auxiliary arm).
                lambda doc: doc["mic_datasets"][0]["arms"].__setitem__("aft_amr", {"ca": 0.90}),
                # Auxiliary arm scoring all 120 raw paired rows reports n_exact=0 (vs shared 80),
                # and all-exact cohort accepts auxiliary nll_censored=1.0 with n_exact omitted.
                lambda doc: doc["mic_datasets"][0]["arms"].__setitem__(
                    "aft_amr", {"n_mic": 120, "n_exact": 0, "n_ca": 120, "n_nll": 120, "ca": 0.85}
                ),
                lambda doc: doc["mic_datasets"][0].update({
                    "n_test_mic": 120,
                    "n_test_exact": 120,
                    "n_paired_mic": 120,
                    "n_paired_exact": 120,
                    "n_test_mic_raw": 120,
                    "arms": {
                        "released": {"n_mic": 120, "n_exact": 120, "n_ca": 120, "n_nll": 120, "interval_nll": 1.80, "ca": 0.80, "ea_exact": 0.70, "vme": 0.20},
                        "oof_auglag_b1": {"n_mic": 120, "n_exact": 120, "n_ca": 120, "n_nll": 120, "interval_nll": 1.25, "ca": 0.90, "ea_exact": 0.75, "vme": 0.10},
                        "aft_amr": {"n_mic": 120, "n_ca": 120, "n_nll": 120, "nll_censored": 1.0},
                    },
                }),
                # Ineligible MIC dataset without explicit excluded_reason (with empty arms or complete arms) must fail closed.
                lambda doc: doc["mic_datasets"][0].update({"primary_p3_eligible": False, "arms": {}}),
                lambda doc: doc["mic_datasets"][0].__setitem__("primary_p3_eligible", False),
                # Top-level first/second_look clean counts with missing nested slice payloads must fail closed (not zero out).
                lambda doc: (
                    doc["datasets"][0].update({"n_t1_first_look_clean": 80, "n_t1_second_look_20261112_clean": 40}),
                    doc["datasets"][0].pop("dedup_clean_first_look", None),
                    doc["datasets"][0].pop("dedup_clean_second_look_20261112", None),
                ),
            ]
            for mut_idx, mutate_fn in enumerate(bool_metric_mutations):
                bm_dir = td / f"bool_metric_{mut_idx}"
                bm_dir.mkdir()
                for i, sp in enumerate(species_panel):
                    doc = _make_species_report(sp, i)
                    mutate_fn(doc)
                    (bm_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
                with self.assertRaises(ValueError, msg=f"metric mutation {mut_idx} must raise ValueError"):
                    agg.aggregate_species_reports(
                        sorted(bm_dir.glob("*.json")), td / f"out_bm_{mut_idx}",
                        frozen_commit_sha=VALID_SHA_1,
                        expected_species=species_panel,
                        expected_binary_datasets=ds_panel,
                        expected_mic_datasets=ds_panel,
                        n_boot=50,
                    )
            # Single-class excluded datasets (`n_r=120, n_s=0, excluded_reason="single_class_cohort"`)
            # MUST stay out of `ds_flat` / primary P2 (never producing a Holm pass even at 7 species!).
            sc_species = tuple(f"sp_{i}" for i in range(7))
            sc_ds = tuple(f"{sp}__drug_{i}" for i, sp in enumerate(sc_species))
            sc_dir = td / "single_class_excl"
            sc_dir.mkdir()
            for i, sp in enumerate(sc_species):
                doc = _make_species_report(sp, i, include_mic=False)
                doc["datasets"][0]["excluded_reason"] = "single_class_cohort"
                doc["datasets"][0]["dedup_clean"] = {
                    "n": 120, "n_r": 120, "n_s": 0,
                    "area4b_full_050": {"n": 120, "n_r": 120, "n_s": 0, "vme": 0.05},
                    "rev14_gbt": {"n": 120, "n_r": 120, "n_s": 0, "vme": 0.15},
                }
                doc["datasets"][0]["full_unfiltered"] = {
                    "n": 140, "n_r": 140, "n_s": 0,
                    "area4b_full_050": {"vme": 0.05},
                    "rev14_gbt": {"vme": 0.15},
                }
                doc["datasets"][0]["dedup_clean_first_look"] = {"n": 80}
                doc["datasets"][0]["dedup_clean_second_look_20261112"] = {"n": 40}
                doc["datasets"][0]["clinical_calibration"] = {}
                (sc_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            sc_res = agg.aggregate_species_reports(
                sorted(sc_dir.glob("*.json")), td / "out_sc_excl",
                frozen_commit_sha=VALID_SHA_1,
                expected_species=sc_species,
                expected_binary_datasets=sc_ds,
                expected_mic_datasets=(),
                n_boot=50,
            )
            self.assertEqual(sc_res["n_datasets_dedup_clean"], 0)
            self.assertEqual(sc_res["n_excluded_binary_datasets"], 7)
            self.assertFalse(sc_res["holm_primary_dedup_clean"]["P2"]["superiority_pass"])
            self.assertFalse(sc_res["holm_primary_dedup_clean"]["P2"]["non_inferiority_pass"])

            # Zero-clean exclusion helper produces a manifest-valid exclusion entry accepted by aggregator.
            zc_entry = spr._build_zero_dedup_clean_dataset_entry(
                ds_id="sp_0__drug_0",
                species="sp_0",
                tr_samples=[("g1", True), ("g2", False)],
                t1_pairs_all=[],
            )
            self.assertEqual(zc_entry["excluded_reason"], "zero_dedup_clean")
            self.assertEqual(zc_entry["dedup_clean"], {"n": 0, "n_r": 0, "n_s": 0})
            zc_dir = td / "zero_clean_valid"
            zc_dir.mkdir()
            doc_zc = _make_species_report("sp_0", 0, include_mic=False)
            doc_zc["datasets"] = [zc_entry]
            (zc_dir / "sp_0.json").write_text(json.dumps(doc_zc), encoding="utf-8")
            zc_res = agg.aggregate_species_reports(
                [zc_dir / "sp_0.json"], td / "out_zc",
                frozen_commit_sha=VALID_SHA_1,
                expected_species=("sp_0",),
                expected_binary_datasets=("sp_0__drug_0",),
                expected_mic_datasets=(),
                n_boot=50,
            )
            self.assertEqual(zc_res["n_datasets_dedup_clean"], 0)
            self.assertEqual(zc_res["n_excluded_binary_datasets"], 1)

            # Direct evaluate_holm_family P3 guards: reject missing eligibility/counts, string "false",
            # and disjoint incomplete P3 metrics (NLL-only / CA-only / EA-only groups).
            for bad_direct_mic in (
                [{"species": f"sp_{i}", "area4b_mic_nll": 1.0, "released_mic_nll": 1.8} for i in range(7)],
                [{"species": f"sp_{i}", "primary_p3_eligible": "false", "n_test_mic": 120, "n_test_exact": 80, "area4b_mic_nll": 1.0, "released_mic_nll": 1.8} for i in range(7)],
                [{"species": f"sp_{i}", "primary_p3_eligible": True, "area4b_mic_nll": 1.0, "released_mic_nll": 1.8} for i in range(7)],
                (
                    [{"species": f"a_{i}", "primary_p3_eligible": True, "n_test_mic": 120, "n_test_exact": 80, "area4b_mic_nll": 1.0, "released_mic_nll": 1.8} for i in range(7)]
                    + [{"species": f"b_{i}", "primary_p3_eligible": True, "n_test_mic": 120, "n_test_exact": 80, "area4b_mic_ca": 0.9, "released_mic_ca": 0.8} for i in range(7)]
                    + [{"species": f"c_{i}", "primary_p3_eligible": True, "n_test_mic": 120, "n_test_exact": 80, "area4b_mic_ea_exact": 0.8, "released_mic_ea_exact": 0.7} for i in range(7)]
                ),
            ):
                with self.assertRaises(ValueError):
                    agg.evaluate_holm_family([], bad_direct_mic, [], n_boot=50, confirmatory=True)

            # Direct evaluate_holm_family P1/P2/bootstrap guards: reject whitespace/case species variants
            # (preventing one species with 7 whitespace variants from inflating cluster count to 7).
            with self.assertRaises(ValueError):
                agg.species_clustered_bootstrap_ci(
                    [0.1] * 7,
                    ["escherichia_coli", " escherichia_coli", "escherichia_coli ", "escherichia_coli\t", "escherichia_coli\n", "  escherichia_coli", "escherichia_coli  "],
                    n_boot=50,
                )
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [
                        {
                            "species": sp_var,
                            "n_test": 100,
                            "n_test_r": 50,
                            "n_test_s": 50,
                            "area4b_ba": 0.92,
                            "rev14_gbt_ba": 0.84,
                        }
                        for sp_var in ("sp_0", " sp_0", "sp_0 ", "sp_0\t", "SP_0", "sp_0\n", "sp_0  ")
                    ],
                    [],
                    [],
                    n_boot=50,
                    confirmatory=True,
                )

            # Direct evaluate_holm_family P2 guards: reject excluded single-class rows (`n_test_s=0` or `excluded_reason`).
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [
                        {
                            "species": f"sp_{i}",
                            "excluded_reason": "single_class_cohort",
                            "n_test": 100,
                            "n_test_r": 100,
                            "n_test_s": 0,
                            "area4b_vme_050": 0.05,
                            "rev14_gbt_vme_050": 0.15,
                        }
                        for i in range(7)
                    ],
                    [],
                    [],
                    n_boot=50,
                    confirmatory=True,
                )
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [
                        {
                            "species": f"sp_{i}",
                            "n_test": 100,
                            "n_test_r": 100,
                            "n_test_s": 0,
                            "area4b_vme_050": 0.05,
                            "rev14_gbt_vme_050": 0.15,
                        }
                        for i in range(7)
                    ],
                    [],
                    [],
                    n_boot=50,
                    confirmatory=True,
                )
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [{"species": "sp_0", "n_test": 100, "n_test_r": 50, "n_test_s": 50, "area4b_ba": True, "rev14_gbt_ba": 0.5}],
                    [], [], n_boot=50,
                )
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [{"species": "sp_0", "n_test": 100, "n_test_r": 0, "n_test_s": 100, "area4b_ba": 0.9, "rev14_gbt_ba": 0.8}],
                    [], [], n_boot=50,
                )
            # Direct evaluate_holm_family must reject rows omitting n_test_r / n_test_s denominators
            # and partial rate infeasibility (`ba=1.0, vme=0.10` with `me` omitted -> implied spec=1.10).
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [{"species": f"sp_{i}", "area4b_ba": 0.90, "rev14_gbt_ba": 0.80} for i in range(7)],
                    [], [], n_boot=50,
                )
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [{"species": f"sp_{i}", "area4b_vme_050": 0.05, "rev14_gbt_vme_050": 0.15} for i in range(7)],
                    [], [], n_boot=50,
                )
            with self.assertRaises(ValueError):
                agg.evaluate_holm_family(
                    [
                        {
                            "species": f"sp_{i}",
                            "n_test": 120,
                            "n_test_r": 60,
                            "n_test_s": 60,
                            "area4b_ba": 1.0,
                            "area4b_vme_050": 0.10,
                            "rev14_gbt_ba": 0.84,
                            "rev14_gbt_vme_050": 0.14,
                        }
                        for i in range(7)
                    ],
                    [], [], n_boot=50,
                )

            # Gate B v9 P2 #2: Runner-generated MIC entry where `released` has zero predictions while
            # auxiliary `plate_clamped_sigma15_clip` has 120 rows must persist `primary_arm="oof_auglag_b1"`
            # and aggregate cleanly without switching primary arms or falsely rejecting.
            tested_no_rel = [
                {
                    "log2": 2,
                    "censor": "exact" if j < 80 else "right",
                    "resistant": (j < 60),
                    "median": 2.0,
                    "released": None,
                    "plate_clamped_sigma15_clip": 2.0,
                    "plate_clamped_sigma15_latent": 2.0,
                    "oof_auglag_b1": 2.0,
                    "oof_auglag_b1_latent": 2.0,
                }
                for j in range(120)
            ]
            no_rel_mic = agg._json_safe(
                spr._summarize_mic_tested_rows(
                    ds_id="sp_a__drug_0",
                    species="sp_a",
                    drug_sl="drug_0",
                    tested=tested_no_rel,
                    requested_arms={"released", "oof-auglag-b1", "plate-clamped-sigma15-clip"},
                    is_primary_p3_prespecified=True,
                    bp=1,
                )
            )
            self.assertEqual(no_rel_mic["primary_arm"], "oof_auglag_b1")
            self.assertFalse(no_rel_mic["primary_p3_eligible"])
            self.assertEqual(no_rel_mic["n_test_mic"], 0)
            self.assertEqual(no_rel_mic["arms"]["plate_clamped_sigma15_clip"]["n_mic"], 120)
            norel_dir = td / "no_rel_mic"
            norel_dir.mkdir()
            doc_nr = _make_species_report("sp_a", 0)
            doc_nr["mic_datasets"] = [no_rel_mic]
            (norel_dir / "sp_a.json").write_text(json.dumps(doc_nr, allow_nan=False), encoding="utf-8")
            nr_res = agg.aggregate_species_reports(
                [norel_dir / "sp_a.json"], td / "out_norel",
                frozen_commit_sha=VALID_SHA_1,
                expected_species=("sp_a",),
                expected_binary_datasets=("sp_a__drug_0",),
                expected_mic_datasets=("sp_a__drug_0",),
                n_boot=50,
            )
            self.assertEqual(nr_res["n_datasets_mic_primary_p3"], 0)
            self.assertEqual(nr_res["n_datasets_mic_all"], 1)

            # Gate B v8 P1 #1: Unmatched MIC dataset ID (absent from binary manifest/datasets) must fail closed.
            orphan_mic_dir = td / "orphan_mic"
            orphan_mic_dir.mkdir()
            orphan_mic_ds = tuple(f"{sp}__other_drug_{i}" for i, sp in enumerate(species_panel))
            for i, sp in enumerate(species_panel):
                doc = _make_species_report(sp, i)
                doc["mic_datasets"][0]["dataset"] = orphan_mic_ds[i]
                doc["mic_datasets"][0]["drug"] = f"other_drug_{i}"
                (orphan_mic_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    sorted(orphan_mic_dir.glob("*.json")), td / "out_orphan_mic",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=species_panel,
                    expected_binary_datasets=ds_panel,
                    expected_mic_datasets=orphan_mic_ds,
                    n_boot=50,
                )
            bad_manifest_p = td / "orphan_manifest.json"
            bad_manifest_p.write_text(
                json.dumps({
                    "species": list(species_panel),
                    "binary_datasets": list(ds_panel),
                    "mic_datasets": list(orphan_mic_ds),
                }),
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                agg.load_expected_manifest(bad_manifest_p)

            # Sensitivity analysis (`holm_sensitivity_full_unfiltered`) must NEVER emit preregistered_pass=True
            # on explicitly ineligible 1-observation MIC datasets.
            sens_dir = td / "sens_inelig"
            sens_dir.mkdir()
            for i, sp in enumerate(species_panel):
                doc = _make_species_report(sp, i)
                doc["mic_datasets"][0].update({
                    "primary_p3_eligible": False,
                    "excluded_reason": "below_p3_sample_floor",
                    "n_test_mic": 1,
                    "n_test_exact": 1,
                    "n_paired_mic": 1,
                    "n_paired_exact": 1,
                    "n_test_mic_raw": 1,
                    "arms": {
                        "released": {"n_mic": 1, "n_exact": 1, "n_ca": 1, "n_nll": 1, "interval_nll": 1.80, "ca": 0.0, "ea_exact": 0.0, "ea_all": 0.0, "vme": 1.0},
                        "oof_auglag_b1": {"n_mic": 1, "n_exact": 1, "n_ca": 1, "n_nll": 1, "interval_nll": 0.50, "ca": 1.0, "ea_exact": 1.0, "ea_all": 1.0, "vme": 0.0},
                    },
                })
                (sens_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            sens_res = agg.aggregate_species_reports(
                sorted(sens_dir.glob("*.json")), td / "out_sens",
                frozen_commit_sha=VALID_SHA_1,
                expected_species=species_panel,
                expected_binary_datasets=ds_panel,
                expected_mic_datasets=ds_panel,
                n_boot=50,
            )
            self.assertEqual(sens_res["n_datasets_mic_primary_p3"], 0)
            self.assertEqual(sens_res["n_excluded_mic_datasets"], 3)
            self.assertFalse(sens_res["holm_primary_dedup_clean"]["P3"]["preregistered_pass"])
            self.assertFalse(sens_res["holm_sensitivity_full_unfiltered"]["P3"]["preregistered_pass"])
            self.assertTrue(sens_res["holm_sensitivity_full_unfiltered"]["descriptive_sensitivity_only"])

            # 6-species P2 verdict: raw_p=0.015625 <= 0.025 but holm_p=0.0625 > 0.05 (holm_reject=False);
            # summary.md must NOT report a Holm-adjusted PASS when holm_reject is False.
            six_sp = tuple(f"sp_{i}" for i in range(6))
            six_ds = tuple(f"{sp}__drug_{i}" for i, sp in enumerate(six_sp))
            six_dir = td / "six_sp"
            six_out = td / "out_six"
            six_dir.mkdir()
            for i, sp in enumerate(six_sp):
                doc = _make_species_report(sp, i)
                (six_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            six_res = agg.aggregate_species_reports(
                sorted(six_dir.glob("*.json")), six_out,
                frozen_commit_sha=VALID_SHA_1,
                expected_species=six_sp,
                expected_binary_datasets=six_ds,
                expected_mic_datasets=six_ds,
                n_boot=50,
            )
            self.assertFalse(six_res["holm_primary_dedup_clean"]["holm_family"]["P2_binary_delta_vme"]["holm_reject"])
            self.assertFalse(six_res["holm_primary_dedup_clean"]["P2"]["preregistered_holm_pass"])
            self.assertFalse(six_res["holm_primary_dedup_clean"]["P2"]["non_inferiority_holm_adjusted"])
            six_md = (six_out / "summary.md").read_text(encoding="utf-8")
            self.assertIn("FAIL (HOLM); UNADJUSTED_NONINF_MET", six_md)
            self.assertNotIn("PASS (NON-INFERIOR)", six_md)


class TestP106ClusterBootstrapAndNullCalibration(unittest.TestCase):
    def test_single_and_two_cluster_suppress_significance_and_emit_strict_json_null(self) -> None:
        # Previously n_species == 1 returned p_cluster_boot = 1/(n_boot+1) = 1/10001!
        for n_sp in (0, 1, 2):
            deltas = [0.15] * (n_sp * 4)
            species = [f"sp_{i}" for i in range(n_sp) for _ in range(4)]
            st = agg.species_clustered_bootstrap_ci(deltas, species, direction="greater", n_boot=500, seed=42)
            self.assertFalse(st["sufficient_replication"])
            self.assertIsNone(st["p_cluster_boot"])
            self.assertIsNone(st["p_species_signflip"])
            self.assertIsNone(st["ci95_lo"])
            self.assertIsNone(st["ci95_hi"])
            # Strict RFC 8259 JSON (no NaN/Infinity tokens)
            serialized = json.dumps(st, allow_nan=False)
            self.assertIn('"p_cluster_boot": null', serialized)

    def test_exact_signflip_null_calibration_and_holm_preservation(self) -> None:
        # 3 all-positive clusters: exact p_species_signflip == 1/8 == 0.125 (NOT spurious 1/10001!).
        st3 = agg.species_clustered_bootstrap_ci([0.1, 0.1, 0.1], ["a", "b", "c"], direction="greater", n_boot=500, seed=42)
        self.assertTrue(st3["sufficient_replication"])
        self.assertAlmostEqual(st3["p_species_signflip"], 0.125, places=12)

        # 5 all-positive clusters: exact p_species_signflip == 1/32 == 0.03125 (> 0.0125 Holm rank-1 threshold).
        st5 = agg.species_clustered_bootstrap_ci([0.1] * 5, list("abcde"), direction="greater", n_boot=500, seed=42)
        self.assertAlmostEqual(st5["p_species_signflip"], 1.0 / 32.0, places=12)

        # 7 all-positive clusters: exact p_species_signflip == 1/128 == 0.0078125 (<= 0.0125 Holm rank-1).
        st7 = agg.species_clustered_bootstrap_ci([0.1] * 7, list("abcdefg"), direction="greater", n_boot=500, seed=42)
        self.assertAlmostEqual(st7["p_species_signflip"], 1.0 / 128.0, places=12)

        # Three-species floor cannot be bypassed via `min_species=2` or `--min-bootstrap-species 2`.
        with self.assertRaises(ValueError):
            agg.species_clustered_bootstrap_ci([0.1, 0.1], ["a", "b"], direction="greater", n_boot=50, min_species=2)

        # Exact finite-sample sign-flip holds up to 30 species (15-species exact p = 1/32768, invariant to n_boot).
        sp15 = [f"sp_{i:02d}" for i in range(15)]
        st15_50 = agg.species_clustered_bootstrap_ci([0.1] * 15, sp15, direction="greater", n_boot=50, seed=1)
        st15_200 = agg.species_clustered_bootstrap_ci([0.1] * 15, sp15, direction="greater", n_boot=200, seed=2)
        self.assertEqual(st7["signflip_method"], "exact")
        self.assertEqual(st15_50["signflip_method"], "exact")
        self.assertEqual(st15_200["signflip_method"], "exact")
        self.assertAlmostEqual(st15_50["p_species_signflip"], 1.0 / 32768.0, places=12)
        self.assertAlmostEqual(st15_200["p_species_signflip"], 1.0 / 32768.0, places=12)
        st31 = agg.species_clustered_bootstrap_ci([0.1] * 31, [f"sp_{i:02d}" for i in range(31)], direction="greater", n_boot=50, seed=42)
        self.assertEqual(st31["signflip_method"], "monte_carlo")

        # Exact null calibration under Rademacher(+-1) cluster null at n_sp=3: P(p_signflip <= 0.05) == 0.0 <= 0.05.
        n_reject_005 = 0
        for mask in range(1 << 3):
            d = [1.0 if ((mask >> i) & 1) == 0 else -1.0 for i in range(3)]
            s = agg.species_clustered_bootstrap_ci(d, ["a", "b", "c"], direction="greater", n_boot=50, seed=1)
            if s["p_species_signflip"] <= 0.05:
                n_reject_005 += 1
        self.assertEqual(n_reject_005, 0)

        # Holm with a suppressed `None` endpoint keeps full m=4 denominator and never rejects the None endpoint.
        h = agg.holm_bonferroni({"P1": 0.005, "P2": None, "P3": 0.015, "P4": 0.040}, alpha=0.05)
        self.assertTrue(h["P1"]["holm_reject"])  # 0.005 <= 0.05/4 = 0.0125
        self.assertTrue(h["P3"]["holm_reject"])  # 0.015 <= 0.05/3 = 0.01667
        self.assertFalse(h["P4"]["holm_reject"])  # 0.040 > 0.05/2 = 0.025
        self.assertFalse(h["P2"]["holm_reject"])
        self.assertTrue(h["P2"]["suppressed_insufficient_replication"])
        self.assertIsNone(h["P2"]["raw_p"])
        self.assertIsNone(h["P2"]["holm_p"])
        self.assertEqual(h["P2"]["rank"], 4)

    def test_single_species_aggregation_suppresses_all_confirmatory_verdicts_and_writes_valid_json(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            sp_dir = td / "sp1"
            out_dir = td / "out1"
            sp_dir.mkdir()
            doc = _make_species_report("escherichia_coli", 0)
            (sp_dir / "escherichia_coli.json").write_text(json.dumps(doc), encoding="utf-8")
            res = agg.aggregate_species_reports(
                list(sp_dir.glob("*.json")),
                out_dir,
                frozen_commit_sha=VALID_SHA_1,
                expected_species=("escherichia_coli",),
                expected_binary_datasets=("escherichia_coli__drug_0",),
                expected_mic_datasets=("escherichia_coli__drug_0",),
                n_boot=200,
                seed=7,
            )
            hp = res["holm_primary_dedup_clean"]
            self.assertFalse(hp["P1"]["preregistered_pass"])
            self.assertFalse(hp["P2"]["non_inferiority_pass"])
            self.assertFalse(hp["P2"]["superiority_pass"])
            self.assertFalse(hp["P3"]["preregistered_pass"])
            self.assertFalse(hp["P4"]["preregistered_pass"])
            self.assertIsNone(hp["P1"]["p_cluster_boot"])
            self.assertIsNone(hp["P1"]["p_species_signflip"])
            md_text = (out_dir / "summary.md").read_text(encoding="utf-8")
            self.assertIn("INSUFFICIENT_REPLICATION", md_text)
            # summary.md must be pure ASCII so Windows cp1252 console/logging never throws UnicodeEncodeError.
            md_text.encode("ascii")
            # Confirm results.json parses strictly without NaN/Inf.
            raw_json = (out_dir / "results.json").read_text(encoding="utf-8")
            self.assertNotIn("NaN", raw_json)
            self.assertNotIn("Infinity", raw_json)
            # CLI / API min_bootstrap_species < 3 must fail closed.
            with self.assertRaises(ValueError):
                agg.aggregate_species_reports(
                    list(sp_dir.glob("*.json")),
                    td / "out_bad_min",
                    frozen_commit_sha=VALID_SHA_1,
                    expected_species=("escherichia_coli",),
                    expected_binary_datasets=("escherichia_coli__drug_0",),
                    expected_mic_datasets=("escherichia_coli__drug_0",),
                    n_boot=50,
                    min_bootstrap_species=2,
                )


class TestP2A3PreUnsealHygieneGateWiring(unittest.TestCase):
    def test_pre_unseal_hygiene_passes_clean_rejects_corrupt_and_blocks_before_sealed_read(self) -> None:
        # Clean synthetic observations pass with zero forbidden IDs emitted.
        bin_obs = [
            ("escherichia_coli__cefoxitin", f"SAMN10000{i}", (i % 2 == 0))
            for i in range(10)
        ]
        mic_obs = [
            ("escherichia_coli__cefoxitin", f"SAMN10000{i}", (i % 5) - 1, "Exact", (i % 2 == 0))
            for i in range(10)
        ]
        forbidden = [f"SAMN10000{i}" for i in range(10)]
        summary = spr._run_pre_unseal_data_hygiene_gate(bin_obs, mic_obs, forbidden_ids=forbidden)
        self.assertTrue(summary["passed"])
        self.assertTrue(summary["executed_pre_unseal"])
        self.assertIn("label_conflict_integrity", summary["binary"]["evaluated_assertions"])
        self.assertIn("breakpoint_concordance", summary["binary"]["skipped_assertions"])
        serialized = json.dumps(summary, allow_nan=False)
        for fid in forbidden:
            self.assertNotIn(fid, serialized)

        # Empty required binary observations fail closed.
        with self.assertRaises(RuntimeError):
            spr._run_pre_unseal_data_hygiene_gate([], [])

        # Conflicting duplicate binary label fails closed without leaking ID.
        bad_bin = [
            ("escherichia_coli__cefoxitin", "SAMN7777777", True),
            ("escherichia_coli__cefoxitin", "SAMN7777777", False),
        ]
        with self.assertRaises(RuntimeError) as ctx_bin:
            spr._run_pre_unseal_data_hygiene_gate(bad_bin, [], forbidden_ids=["SAMN7777777"])
        self.assertNotIn("SAMN7777777", str(ctx_bin.exception))

        # Non-numeric log2 MIC embedding a secret ID must suppress chained traceback cause (zero-ID hygiene).
        secret_mic_id = "SAMN8888889"
        bad_mic_num = [
            ("escherichia_coli__cefoxitin", secret_mic_id, secret_mic_id, "Exact", True),
        ]
        try:
            spr._run_pre_unseal_data_hygiene_gate(bin_obs, bad_mic_num, forbidden_ids=[secret_mic_id])
        except RuntimeError as exc_num:
            self.assertIsNone(exc_num.__cause__)
            self.assertTrue(exc_num.__suppress_context__)
            self.assertNotIn(secret_mic_id, str(exc_num))
            self.assertNotIn(secret_mic_id, traceback.format_exc())
        else:
            self.fail("Non-numeric log2 MIC must raise RuntimeError")

        # Invalid raw MIC censor code fails closed (never coerced silently to 'right'!).
        bad_mic = [
            ("escherichia_coli__cefoxitin", "SAMN8888888", 2, "BogusCensor", True),
        ]
        with self.assertRaises(RuntimeError) as ctx_mic:
            spr._run_pre_unseal_data_hygiene_gate(bin_obs, bad_mic, forbidden_ids=["SAMN8888888"])
        self.assertNotIn("SAMN8888888", str(ctx_mic.exception))

    def test_run_species_pipeline_aborts_on_hygiene_failure_before_touching_later_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            refit = td / "refit"
            sp = "escherichia_coli"
            (refit / "curated").mkdir(parents=True)
            (refit / "bvbrc").mkdir(parents=True)
            (refit / "species" / sp / "results").mkdir(parents=True)
            (refit / "species" / sp / "matrix").mkdir(parents=True)

            (refit / "curated" / "drug_names.json").write_text(
                json.dumps({"names": [{"raw": "cefoxitin", "canonical": "cefoxitin"}]}),
                encoding="utf-8",
            )
            (refit / "curated" / "datasets.json").write_text(
                json.dumps([{"id": f"{sp}__cefoxitin", "species": "Escherichia coli", "antibiotic": "cefoxitin"}]),
                encoding="utf-8",
            )
            (refit / "species" / sp / "genomes.txt").write_text("g1\ng2\n", encoding="utf-8")
            (refit / "species" / sp / "structure.json").write_text(
                json.dumps({"genomes": ["g1", "g2"], "lineages": {"labels": [0, 1]}}),
                encoding="utf-8",
            )
            # Plant a conflicting duplicate binary label + invalid MIC censor in pre-cut phenotypes.jsonl.
            (refit / "curated" / "phenotypes.jsonl").write_text(
                json.dumps({"genome_id": "g1", "antibiotic": "cefoxitin", "reported": "R", "mic": {"log2": 2, "censor": "Bogus"}}) + "\n"
                + json.dumps({"genome_id": "g1", "antibiotic": "cefoxitin", "reported": "S"}) + "\n",
                encoding="utf-8",
            )

            args = argparse.Namespace(
                species=sp,
                grm_bin=str(td / "grm"),
                refit_root=str(refit),
                train_amr_dir=None,
                later_records=str(td / "never_read_later.jsonl"),
                later_genomes=None,
                outside_study_candidates=None,
                outside_study_schema="auto",
                dedup_thresholds=str(td / "thresh.json"),
                amrkit_tar=None,
                amrfinder_bin=None,
                amrfinder_db=None,
                tbprofiler_bin=None,
                train_tbprofiler_dir=None,
                vivli_priors_tsv=None,
                t1_fasta_dir=None,
                t1_amr_dir=None,
                work_dir=str(td / "work"),
                out_json=str(td / "out.json"),
                jobs=1,
                ds_workers=1,
                include_legacy_blocks34=False,
                disable_block2_1se_guard=False,
                disable_selective_triage=False,
                mic_arms=None,
                allow_synthetic_hashes=True,
                frozen_commit_sha=None,
                allow_step8_cache=False,
                strict_hygiene_edge_spike=False,
            )
            mock_git = {
                "git_available": True,
                "git_commit_sha": VALID_SHA_1,
                "git_head_sha": VALID_SHA_1,
                "git_dirty": False,
            }
            with (
                mock.patch.object(spr, "_resolve_repo_git_provenance", return_value=mock_git),
                mock.patch.object(cur, "curate_later_records", side_effect=AssertionError("sealed read must never execute")) as m_cur,
            ):
                with self.assertRaisesRegex(RuntimeError, "Pre-unseal data hygiene gate failed"):
                    spr.run_species_pipeline(args)
                self.assertEqual(m_cur.call_count, 0)

            # Malformed string `resistant: "false"` in results/*.json must NOT be coerced by `bool(...)` to True.
            (refit / "curated" / "phenotypes.jsonl").write_text("", encoding="utf-8")
            res_json_path = refit / "species" / sp / "results" / f"{sp}__cefoxitin.json"
            res_json_path.write_text(
                json.dumps({
                    "id": f"{sp}__cefoxitin",
                    "samples": [{"id": "g1", "resistant": "false"}, {"id": "g2", "resistant": True}],
                }),
                encoding="utf-8",
            )
            with (
                mock.patch.object(spr, "_resolve_repo_git_provenance", return_value=mock_git),
                mock.patch.object(cur, "curate_later_records", side_effect=AssertionError("sealed read must never execute")) as m_cur2,
            ):
                with self.assertRaisesRegex(RuntimeError, "non-boolean 'resistant'"):
                    spr.run_species_pipeline(args)
                self.assertEqual(m_cur2.call_count, 0)

            # Duplicate conflicting JSON keys, contradictory resistant/label, and report-vs-phenotype
            # label disagreements MUST ALL abort pre-unseal before touching sealed records.
            precut_corrupt_cases = [
                (
                    "duplicate_keys_results",
                    '{"id":"' + f"{sp}__cefoxitin" + '","samples":[{"id":"g1","resistant":false,"resistant":true}]}',
                    "",
                ),
                (
                    "contradictory_resistant_and_label",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1", "resistant": True, "label": "S"}],
                    }),
                    "",
                ),
                (
                    "report_vs_phenotype_conflict",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1", "resistant": True}, {"id": "g2", "resistant": False}],
                    }),
                    json.dumps({"genome_id": "g1", "antibiotic": "cefoxitin", "reported": "S"}) + "\n",
                ),
                (
                    "duplicate_keys_phenotypes",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1", "resistant": True}, {"id": "g2", "resistant": False}],
                    }),
                    '{"genome_id":"g1","antibiotic":"cefoxitin","reported":"S","reported":"R"}\n',
                ),
                (
                    "whitespace_padded_sample_id_conflict",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1 ", "resistant": True}, {"id": "g2", "resistant": False}],
                    }),
                    json.dumps({"genome_id": "g1", "antibiotic": "cefoxitin", "reported": "S"}) + "\n",
                ),
                (
                    "whitespace_padded_phenotype_id",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1", "resistant": True}, {"id": "g2", "resistant": False}],
                    }),
                    json.dumps({"genome_id": "g1 ", "antibiotic": "cefoxitin", "reported": "S"}) + "\n",
                ),
                (
                    "malformed_mic_non_dict",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1", "resistant": True}, {"id": "g2", "resistant": False}],
                    }),
                    json.dumps({"genome_id": "g1", "antibiotic": "cefoxitin", "reported": "R", "mic": "bad"}) + "\n",
                ),
                (
                    "missing_mic_censor",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1", "resistant": True}, {"id": "g2", "resistant": False}],
                    }),
                    json.dumps({"genome_id": "g1", "antibiotic": "cefoxitin", "reported": "R", "mic": {"log2": 2}}) + "\n",
                ),
                (
                    "fractional_mic_log2",
                    json.dumps({
                        "id": f"{sp}__cefoxitin",
                        "samples": [{"id": "g1", "resistant": True}, {"id": "g2", "resistant": False}],
                    }),
                    json.dumps({"genome_id": "g1", "antibiotic": "cefoxitin", "reported": "R", "mic": {"log2": 2.5, "censor": "Exact"}}) + "\n",
                ),
            ]
            for cname, res_body, pheno_body in precut_corrupt_cases:
                res_json_path.write_text(res_body, encoding="utf-8")
                (refit / "curated" / "phenotypes.jsonl").write_text(pheno_body, encoding="utf-8")
                with (
                    mock.patch.object(spr, "_resolve_repo_git_provenance", return_value=mock_git),
                    mock.patch.object(cur, "curate_later_records", side_effect=AssertionError("sealed read must never execute")) as m_cur_c,
                ):
                    with self.assertRaisesRegex(RuntimeError, "Pre-unseal data hygiene", msg=f"case {cname} must abort pre-unseal"):
                        spr.run_species_pipeline(args)
                    self.assertEqual(m_cur_c.call_count, 0, msg=f"case {cname} reached curate_later_records")

            # Duplicate drug_names.json keys must also abort pre-unseal before touching sealed records.
            (refit / "curated" / "drug_names.json").write_text(
                '{"cefoxitin":"cefoxitin","cefoxitin":"ampicillin"}',
                encoding="utf-8",
            )
            res_json_path.write_text(
                json.dumps({"id": f"{sp}__cefoxitin", "samples": [{"id": "g1", "resistant": True}]}),
                encoding="utf-8",
            )
            (refit / "curated" / "phenotypes.jsonl").write_text("", encoding="utf-8")
            with (
                mock.patch.object(spr, "_resolve_repo_git_provenance", return_value=mock_git),
                mock.patch.object(cur, "curate_later_records", side_effect=AssertionError("sealed read must never execute")) as m_cur_dm,
            ):
                with self.assertRaisesRegex(RuntimeError, "Pre-unseal data hygiene"):
                    spr.run_species_pipeline(args)
                self.assertEqual(m_cur_dm.call_count, 0)

            # Malformed/mismatched structure.json (`genomes=[" g1 ", "g2"]`, negative/overflow u32 labels,
            # or missing training member) must abort pre-unseal before touching sealed records.
            (refit / "curated" / "drug_names.json").write_text(
                json.dumps({"names": [{"raw": "cefoxitin", "canonical": "cefoxitin"}]}),
                encoding="utf-8",
            )
            bad_structs = [
                {"genomes": [" g1 ", "g2"], "lineages": {"labels": [0]}},
                {"genomes": ["g1", "g2"], "lineages": {"labels": [-1, 0]}},
                {"genomes": ["g1", "g2"], "lineages": {"labels": [0, 2**64]}},
                {"genomes": ["g1"], "lineages": {"labels": [0]}},  # missing training member g2
            ]
            for s_idx, bad_st in enumerate(bad_structs):
                (refit / "species" / sp / "structure.json").write_text(
                    json.dumps(bad_st), encoding="utf-8"
                )
                with (
                    mock.patch.object(spr, "_resolve_repo_git_provenance", return_value=mock_git),
                    mock.patch.object(cur, "curate_later_records", side_effect=AssertionError("sealed read must never execute")) as m_cur_st,
                ):
                    with self.assertRaisesRegex(RuntimeError, "Pre-unseal data hygiene", msg=f"bad_struct {s_idx} must abort"):
                        spr.run_species_pipeline(args)
                    self.assertEqual(m_cur_st.call_count, 0)

            # Scorable dataset missing pre-cut training samples must raise explicit RuntimeError (never silently dropped).
            (refit / "curated" / "datasets.json").write_text(
                json.dumps([
                    {"id": f"{sp}__cefoxitin", "species": "Escherichia coli", "antibiotic": "cefoxitin"},
                    {"id": f"{sp}__ampicillin", "species": "Escherichia coli", "antibiotic": "ampicillin"},
                ]),
                encoding="utf-8",
            )
            (refit / "species" / sp / "structure.json").write_text(
                json.dumps({"genomes": ["g1", "g2"], "lineages": {"labels": [0, 1]}}),
                encoding="utf-8",
            )
            res_json_path.write_text(
                json.dumps({"id": f"{sp}__cefoxitin", "samples": [{"id": "g1", "resistant": True}, {"id": "g2", "resistant": False}]}),
                encoding="utf-8",
            )
            (refit / "curated" / "phenotypes.jsonl").write_text("", encoding="utf-8")
            (refit / "species" / sp / "matrix" / "matrix.json").write_text(json.dumps({"genomes": ["g1", "g2"], "n_patterns": 1}), encoding="utf-8")
            (td / "k15_train" / "matrix").mkdir(parents=True, exist_ok=True)
            k15_mat = td / "work" / "k15_train" / "matrix"
            k15_mat.mkdir(parents=True, exist_ok=True)
            (k15_mat / "matrix.json").write_text(json.dumps({"genomes": ["g1", "g2"], "n_patterns": 1}), encoding="utf-8")
            t1_fdir = td / "t1_fastas"
            t1_fdir.mkdir(exist_ok=True)
            (t1_fdir / "t1_g1.fna.gz").write_bytes(b"")
            (td / "work" / "t1_fasta").mkdir(parents=True, exist_ok=True)
            (td / "work" / "t1_fasta" / "t1_g1.fna.gz").write_bytes(b"")
            args_empty_tr = argparse.Namespace(**vars(args))
            args_empty_tr.t1_fasta_dir = str(t1_fdir)
            args_empty_tr.t1_amr_dir = str(td / "t1_amr")
            (td / "t1_amr").mkdir(exist_ok=True)
            (td / "train_amr").mkdir(exist_ok=True)
            args_empty_tr.train_amr_dir = str(td / "train_amr")
            fake_pair = cur.CuratedPair(
                genome_id="t1_g1",
                dataset=f"{sp}__ampicillin",
                species_slug=sp,
                drug_slug="ampicillin",
                label="R",
                has_i_record=False,
                mic_log2=None,
                mic_censor=None,
                in_outside_study_20261112=False,
            )
            with (
                mock.patch.object(spr, "_resolve_repo_git_provenance", return_value=mock_git),
                mock.patch.object(cur, "curate_later_records", return_value=([fake_pair], {"scorable_ge25_datasets": [f"{sp}__ampicillin"], "hashes": {}})),
                mock.patch.object(spr, "_run_calibrated_dedup", return_value=(set(), {"n_screened": 1, "n_clean": 0, "counts_by_class": {"excluded_D3_mash_near_dup": 1}})),
                mock.patch.object(spr, "_run_rev14_refit_and_predict", return_value={}),
                mock.patch.object(spr, "compile_kmer_scanner", return_value=td / "scanner"),
                mock.patch.object(feat, "parse_amr_tsv", return_value=[]),
            ):
                with self.assertRaisesRegex(RuntimeError, "0 pre-cut training samples"):
                    spr.run_species_pipeline(args_empty_tr)

    def test_pure_numpy_spearman_fallback_matches_scipy(self) -> None:
        x = np.array([0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0], dtype=np.float64)
        y = np.array([-2.0, -1.0, 1.0, 1.0, 0.0, 3.0, -2.0, 4.0], dtype=np.float64)
        with mock.patch.object(dhg, "_sp_spearmanr", None):
            rho_np = dhg._spearman_rho(x, y)
        if _scipy_spearmanr is not None:
            rho_sp = float(_scipy_spearmanr(x, y).statistic)
            self.assertAlmostEqual(rho_np, rho_sp, places=12)
        else:
            self.assertTrue(math.isfinite(rho_np))


class TestP2A4ConditionalMicProgramTables(unittest.TestCase):
    def test_mic_program_tables_flag_attached_only_for_amr_program_arms(self) -> None:
        grm = Path("/fake/grm")
        root = Path("/fake/root")
        fold = Path("/fake/fold.json")
        out_dir = Path("/fake/mic_out")
        groups = Path("/fake/groups.tsv")
        amr_dir = Path("/fake/mic_amr_all")

        # Pure non-AMR arm (`released`) must OMIT `--exp-mic-program-tables`.
        cmd_rel = spr._build_native_mic_learn_cmd(
            grm, root, "escherichia_coli", fold, out_dir, ("released",), groups, amr_dir
        )
        self.assertNotIn("--exp-mic-program-tables", cmd_rel)
        self.assertIn("--exp-mic", cmd_rel)
        self.assertEqual(cmd_rel[cmd_rel.index("--exp-mic") + 1], "released")

        # Default 6-arm v2 and any AMR-program arm must ATTACH `--exp-mic-program-tables`.
        for arms in (
            spr.DEFAULT_MIC_ARMS_V2,
            ("released", "oof-auglag-b1"),
            ("aft-amr",),
            ("plate-clamped-sigma15-clip",),
            ("censoradmet-auglag",),
            ("amr-plus-k31-resid",),
        ):
            cmd = spr._build_native_mic_learn_cmd(
                grm, root, "escherichia_coli", fold, out_dir, arms, groups, amr_dir
            )
            self.assertIn("--exp-mic-program-tables", cmd, msg=f"missing flag for arms={arms}")
            self.assertEqual(cmd[cmd.index("--exp-mic-program-tables") + 1], str(amr_dir))

        # Exact parity check with `src/learn/micplan.rs::Arm::accepts_program_tables()`.
        for arm in ("aft-amr", "linear-aft-amr", "amr-plus-k31-resid", "tobit-amr", "tobit-re",
                    "plate-clamped-sigma15-clip", "censoradmet-auglag", "oof-auglag-b1", "oof-auglag-ens-b1"):
            self.assertTrue(spr._mic_arms_accept_program_tables((arm,)))
        for arm in ("released", "ordered", "grouped-holdout", "censored-screen", "aft", "tobit"):
            self.assertFalse(spr._mic_arms_accept_program_tables((arm,)))

        # Unsupported reporting arms are rejected fail-closed by `_resolve_mic_arms`.
        with self.assertRaises(ValueError):
            spr._resolve_mic_arms(["tobit-re"])
        with self.assertRaises(ValueError):
            spr._resolve_mic_arms(["released,unknown-arm"])


if __name__ == "__main__":
    unittest.main()
