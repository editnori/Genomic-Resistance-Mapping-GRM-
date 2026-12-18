"""Synthetic unit, outer-label poisoning, negative-control, and sanitizer tests for `scripts/block-t1`."""

from __future__ import annotations

import gzip
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
BLOCK_T1_DIR = REPO_ROOT / "scripts" / "block-t1"
if str(BLOCK_T1_DIR) not in sys.path:
    sys.path.insert(0, str(BLOCK_T1_DIR))

import aggregate_t1 as agg  # noqa: E402
import curate_t1 as cur  # noqa: E402
import features_t1 as feat  # noqa: E402
import species_runner as spr  # noqa: E402


class TestBlockT1CurationAndHashes(unittest.TestCase):
    def test_sealed_hash_refusal_on_tampered_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "later-records.jsonl"
            p.write_text('{"genome_id":"syn_1","antibiotic":"ampicillin"}\n', encoding="utf-8")
            with self.assertRaises(ValueError):
                cur.verify_sealed_hashes(p, allow_synthetic_hashes=False)

            pgz = Path(tmp) / "later-records.jsonl.gz"
            with gzip.open(pgz, "wt", encoding="utf-8") as fh:
                fh.write('{"genome_id":"syn_1","antibiotic":"ampicillin"}\n')
            with self.assertRaises(ValueError):
                cur.verify_sealed_hashes(pgz, allow_synthetic_hashes=False)

            ok = cur.verify_sealed_hashes(p, allow_synthetic_hashes=True)
            self.assertIn("later_records_file_sha256", ok)

    def test_r_or_s_wins_and_dual_i_tagging(self) -> None:
        self.assertEqual(cur.aggregate_r_or_s_wins(["S", "I"]), ("S", True))
        self.assertEqual(cur.aggregate_r_or_s_wins(["I", "R"]), ("R", True))
        self.assertEqual(cur.aggregate_r_or_s_wins(["S", "R"]), (None, False))
        self.assertEqual(cur.aggregate_r_or_s_wins(["I"]), (None, True))
        self.assertEqual(cur.aggregate_r_or_s_wins(["R", "R"]), ("R", False))

    def test_mic_parsing_rejects_disc_zones_and_snaps_dilutions(self) -> None:
        self.assertIsNone(cur.parse_mic_record({"measurement_unit": "mm", "measurement_value": "18"}))
        self.assertIsNone(cur.parse_mic_record({"laboratory_typing_method": "Disk diffusion", "measurement_value": "22"}))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": "4", "measurement_sign": "="}), (2, "exact"))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "ug/mL", "measurement_value": "<=0.25"}), (-2, "left"))
        self.assertEqual(cur.parse_mic_record({"measurement_unit": "mg/L", "measurement_value": ">64"}), (6, "right"))

    def test_curate_later_records_excludes_release_and_tags_outside_study(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            rec_path = td / "later-records.jsonl"
            gen_path = td / "later-genomes.jsonl"
            recs = [
                {"genome_id": "g_rel", "antibiotic": "cefoxitin", "resistant_phenotype": "Resistant"},
                {"genome_id": "g_bsdup", "antibiotic": "cefoxitin", "resistant_phenotype": "Susceptible"},
                {"genome_id": "g_new1", "antibiotic": "cefoxitin", "resistant_phenotype": "Resistant", "measurement_unit": "mg/L", "measurement_value": "32", "measurement_sign": "="},
                {"genome_id": "g_new1", "antibiotic": "cefoxitin", "resistant_phenotype": "Intermediate"},
                {"genome_id": "g_new2", "antibiotic": "cefoxitin", "resistant_phenotype": "Susceptible", "measurement_unit": "mg/L", "measurement_value": "<=2"},
            ]
            gens = [
                {"genome_id": "g_rel", "species": "Escherichia coli", "biosample_accession": "BS_DUP1"},
                {"genome_id": "g_bsdup", "species": "Escherichia coli", "biosample_accession": "BS_DUP1"},
                {"genome_id": "g_new1", "species": "Escherichia coli", "biosample_accession": "BS_NEW1"},
                {"genome_id": "g_new2", "species": "Escherichia coli", "biosample_accession": "BS_NEW2"},
            ]
            rec_path.write_text("\n".join(json.dumps(r) for r in recs) + "\n", encoding="utf-8")
            gen_path.write_text("\n".join(json.dumps(g) for g in gens) + "\n", encoding="utf-8")

            pairs, audit = cur.curate_later_records(
                rec_path,
                gen_path,
                {"cefoxitin": "cefoxitin"},
                {"escherichia_coli__cefoxitin"},
                release_genome_ids={"g_rel"},
                release_biosamples_by_dataset={"escherichia_coli__cefoxitin": {"BS_DUP1"}},
                outside_study_genomes={"g_new2"},
                allow_synthetic_hashes=True,
            )
            self.assertEqual(audit["excluded_in_release"], 1)
            self.assertEqual(audit["excluded_biosample_dup"], 1)
            self.assertEqual(len(pairs), 2)
            by_g = {p.genome_id: p for p in pairs}
            self.assertEqual(by_g["g_new1"].label, "R")
            self.assertTrue(by_g["g_new1"].has_i_record)
            self.assertEqual((by_g["g_new1"].mic_log2, by_g["g_new1"].mic_censor), (5, "exact"))
            self.assertFalse(by_g["g_new1"].in_outside_study_20261112)
            self.assertEqual(by_g["g_new2"].label, "S")
            self.assertFalse(by_g["g_new2"].has_i_record)
            self.assertTrue(by_g["g_new2"].in_outside_study_20261112)

    def test_load_drug_map_supports_real_names_key(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "drug_names.json"
            p.write_text(
                json.dumps({"names": [{"raw": "Cefoxitin", "canonical": "cefoxitin"}, {"raw": "TMP/SMX", "canonical": "trimethoprim/sulfamethoxazole"}]}),
                encoding="utf-8",
            )
            dmap = cur.load_drug_map(p)
            self.assertEqual(dmap["cefoxitin"], "cefoxitin")
            self.assertEqual(dmap["tmp/smx"], "trimethoprim/sulfamethoxazole")


class TestBlockT1FeaturesLeakageAndControls(unittest.TestCase):
    def _synthetic_cohort(self, seed: int = 7, *, null_labels: bool = False):
        rng = np.random.default_rng(seed)
        n_tr, n_te = 120, 40
        n = n_tr + n_te
        groups_tr = np.repeat(np.arange(12), n_tr // 12)

        # True causal gene + causal k-mer + causal point mutation + decoy noise
        causal_gene = rng.random(n) < 0.45
        causal_mut = rng.random(n) < 0.25
        y = causal_gene | causal_mut
        flip = rng.random(n) < 0.05
        y = np.where(flip, ~y, y)
        if null_labels:
            y = rng.permutation(y)

        amr_rows = []
        for i in range(n):
            rows = []
            if causal_gene[i]:
                rows.append({"Element type": "AMR", "Element symbol": "blaCTX-M-15", "Subclass": "CEPHALOSPORIN", "Class": "BETA-LACTAM", "Method": "EXACTX"})
            if causal_mut[i]:
                rows.append({"Element type": "AMR", "Element symbol": "gyrA_S83L", "Subclass": "QUINOLONE", "Class": "QUINOLONE", "Method": "POINTX"})
            if i % 3 == 0:
                rows.append({"Element type": "AMR", "Element symbol": "ampC_C-42T", "Subclass": "CEPHALOSPORIN", "Class": "BETA-LACTAM", "Method": "POINTX"})
            amr_rows.append(rows)

        X_k15 = (rng.random((n, 24)) < 0.3).astype(np.float64)
        X_k31 = (rng.random((n, 40)) < 0.3).astype(np.float64)
        if not null_labels:
            X_k15[:, 0] = causal_gene.astype(np.float64)
            X_k31[:, 1] = causal_mut.astype(np.float64)

        tr_idx = np.arange(n_tr, dtype=np.int64)
        te_idx = np.arange(n_tr, n, dtype=np.int64)
        strata_all = np.concatenate([groups_tr, np.full(n_te, -1, dtype=np.int64)])
        return amr_rows, X_k15, X_k31, y, tr_idx, te_idx, groups_tr, strata_all

    def test_outer_label_poisoning_zero_diff(self) -> None:
        """Flipping ALL outer test labels must produce bit-for-bit identical predictions & fingerprints."""
        amr_rows, X_k15, X_k31, y, tr_idx, te_idx, groups_tr, strata_all = self._synthetic_cohort(seed=11)
        y_poison = y.copy()
        y_poison[te_idx] = ~y_poison[te_idx]

        specs_a = feat.build_area4b_block_specs(
            amr_rows, "escherichia_coli", "ceftriaxone", X_k15_all=X_k15, X_k31_all=X_k31, strata_all=strata_all, kmer_budget=20
        )
        specs_b = feat.build_area4b_block_specs(
            amr_rows, "escherichia_coli", "ceftriaxone", X_k15_all=X_k15, X_k31_all=X_k31, strata_all=strata_all, kmer_budget=20
        )
        res_a = feat.fit_and_score_area4b_binary(specs_a, y, tr_idx, te_idx, groups_tr, inner_k=4)
        res_b = feat.fit_and_score_area4b_binary(specs_b, y_poison, tr_idx, te_idx, groups_tr, inner_k=4)

        self.assertEqual(float(np.max(np.abs(res_a.test_probs_raw - res_b.test_probs_raw))), 0.0)
        self.assertEqual(float(np.max(np.abs(res_a.test_probs_platt - res_b.test_probs_platt))), 0.0)
        self.assertEqual(res_a.picked_lambdas, res_b.picked_lambdas)
        self.assertEqual(res_a.state_fingerprints, res_b.state_fingerprints)

    def test_permuted_label_negative_control_near_chance(self) -> None:
        """Under permuted labels, multi-block Area 4B must stay near 0.50 BA (zero leakage)."""
        bas = []
        for sd in range(5):
            amr_rows, X_k15, X_k31, y, tr_idx, te_idx, groups_tr, strata_all = self._synthetic_cohort(seed=100 + sd, null_labels=True)
            specs = feat.build_area4b_block_specs(
                amr_rows, "escherichia_coli", "ceftriaxone", X_k15_all=X_k15, X_k31_all=X_k31, strata_all=strata_all, kmer_budget=20
            )
            res = feat.fit_and_score_area4b_binary(specs, y, tr_idx, te_idx, groups_tr, inner_k=4)
            m = agg.binary_metrics(y[te_idx], res.test_probs_raw, threshold=0.50)
            bas.append(m["balanced_accuracy"])
        self.assertLessEqual(abs(float(np.mean(bas)) - 0.50), 0.08)

    def test_catalog_v2_overrides_and_kmer_mix_bijection(self) -> None:
        row_aac = [{"Element type": "AMR", "Element symbol": "aac(3)-IId", "Class": "AMINOGLYCOSIDE", "Subclass": "GENTAMICIN", "Method": "EXACTX"}]
        self.assertEqual(feat.evaluate_catalog_rule(row_aac, "escherichia_coli", "tobramycin", rule_tokens=("TOBRAMYCIN",), catalog_v2=False), 0)
        self.assertEqual(feat.evaluate_catalog_rule(row_aac, "escherichia_coli", "tobramycin", rule_tokens=("TOBRAMYCIN",), catalog_v2=True), 1)

        row_n605t = [{"Element type": "AMR", "Element symbol": "pbp2x_N605T", "Class": "BETA-LACTAM", "Subclass": "BETA-LACTAM", "Method": "POINTX"}]
        self.assertEqual(feat.evaluate_catalog_rule(row_n605t, "streptococcus_pneumoniae", "cefuroxime", rule_tokens=("CEFUROXIME",), catalog_v2=True), 1)
        self.assertEqual(feat.evaluate_catalog_rule(row_n605t, "streptococcus_pneumoniae", "meropenem", rule_tokens=("MEROPENEM",), catalog_v2=True), 0)

        # Verify KmerSpace::mix stays within 2k-bit mask and is distinct on distinct k-mers
        for k in (15, 31):
            _, mask, _, _ = spr.kmer_space_params(k)
            vals = {spr.kmer_mix(x, k) for x in range(256)}
            self.assertEqual(len(vals), 256)
            self.assertTrue(all(0 <= v <= mask for v in vals))

    def test_cmh_screen_monomorphic_strata_unstratified_fallback(self) -> None:
        # Every lineage cluster is purely R or purely S -> CMH strata are all monomorphic;
        # fallback must still rank the causal column > 0 instead of returning all zeros.
        y = np.array([True] * 20 + [False] * 20, dtype=bool)
        strata = np.array([0] * 10 + [1] * 10 + [2] * 10 + [3] * 10, dtype=np.int64)
        X = np.zeros((40, 3), dtype=np.float64)
        X[:, 0] = y.astype(np.float64)
        X[::2, 1] = 1.0  # balanced decoy
        X[:5, 2] = 1.0
        scores = feat.cmh_screen_scores(X, y, strata, min_support=2)
        self.assertGreater(float(scores[0]), 20.0)
        self.assertGreater(float(scores[0]), float(scores[1]))

    def test_tbprofiler_json_to_amr_tsv_conversion(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            jp = td / "g1.results.json"
            tp = td / "g1.tsv"
            jp.write_text(
                json.dumps({
                    "id": "g1",
                    "dr_variants": [
                        {"gene_name": "rpoB", "change": "p.Ser450Leu", "type": "missense_variant", "filter": "pass",
                         "drugs": [{"type": "drug_resistance", "drug": "rifampicin", "confidence": "Assoc w R"}]},
                        {"gene_name": "fabG1", "change": "c.-15C>T", "type": "upstream_gene_variant", "filter": "pass",
                         "drugs": [{"type": "drug_resistance", "drug": "isoniazid", "confidence": "Assoc w R"}]},
                    ],
                    "other_variants": [
                        {"gene_name": "pncA", "change": "p.Gln20Ter", "type": "stop_gained", "filter": "pass"},
                        {"gene_name": "rpoB", "change": "p.Leu452Leu", "type": "synonymous_variant", "filter": "pass"},
                    ],
                }),
                encoding="utf-8",
            )
            spr.tbprofiler_json_to_amr_tsv(jp, tp)
            rows = feat.parse_amr_tsv(tp)
            syms = {r["symbol"]: r for r in rows}
            self.assertIn("rpoB_S450L", syms)
            self.assertIn("RIFAMPIN", syms["rpoB_S450L"]["subclass"])
            self.assertIn("fabG1_C-15T", syms)
            self.assertIn("ISONIAZID", syms["fabG1_C-15T"]["subclass"])
            self.assertIn("pncA_Q20*", syms)
            self.assertEqual(syms["pncA_Q20*"]["method"], "INTERNAL_STOP")
            self.assertNotIn("rpoB_L452L", syms)
            self.assertEqual(feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "rifampin"), 1)
            self.assertEqual(feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "isoniazid"), 1)
            self.assertEqual(feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "pyrazinamide"), 0)


class TestBlockT1AggregationHolmAndSanitizer(unittest.TestCase):
    def test_holm_bonferroni_and_mic_scoring(self) -> None:
        h = agg.holm_bonferroni({"P1": 0.004, "P2": 0.030, "P3": 0.015, "P4": 0.060}, alpha=0.05)
        self.assertTrue(h["P1"]["holm_reject"])   # 0.004 * 4 = 0.016 <= 0.05
        self.assertTrue(h["P3"]["holm_reject"])   # 0.015 * 3 = 0.045 <= 0.05
        self.assertFalse(h["P2"]["holm_reject"])  # 0.030 * 2 = 0.060 > 0.05
        self.assertFalse(h["P4"]["holm_reject"])

        tested = [
            {"fold": 0, "log2": 2, "censor": "Exact", "resistant": True, "plate_clamped_sigma15_clip": 2.1, "plate_clamped_sigma15_latent": 2.4},
            {"fold": 0, "log2": -2, "censor": "AtMost", "resistant": False, "plate_clamped_sigma15_clip": -2.0, "plate_clamped_sigma15_latent": -3.5},
            {"fold": 0, "log2": 5, "censor": "Above", "resistant": True, "plate_clamped_sigma15_clip": 5.0, "plate_clamped_sigma15_latent": 6.5},
        ]
        ms = agg.score_mic_predictions(
            tested,
            "plate_clamped_sigma15_clip",
            latent_field="plate_clamped_sigma15_latent",
            sigma=1.0,
            breakpoint_step=1,
        )
        self.assertEqual(ms["ea_exact"], 1.0)
        self.assertEqual(ms["ea_all"], 1.0)
        self.assertEqual(ms["ca"], 1.0)
        self.assertEqual(ms["vme"], 0.0)
        self.assertTrue(math.isfinite(ms["interval_nll"]))

        # Verify exact Rust `clinical_resistant(r_above)` boundary parity: lat > r_above + 0.5
        boundary_rows = [
            {"fold": 0, "log2": 1, "censor": "Exact", "resistant": False, "pred": 1.4},
            {"fold": 0, "log2": 2, "censor": "Exact", "resistant": True, "pred": 1.6},
        ]
        ms_b = agg.score_mic_predictions(boundary_rows, "pred", sigma=1.0, breakpoint_step=1)
        self.assertEqual(ms_b["ca"], 1.0)
        self.assertEqual(ms_b["vme"], 0.0)
        self.assertEqual(ms_b["me"], 0.0)

    def test_aggregate_reports_and_strict_sanitizer(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            sp_dir = td / "species"
            out_dir = td / "out"
            sp_dir.mkdir()
            for idx, sp in enumerate(("species_a", "species_b", "species_c", "species_d", "species_e")):
                doc = {
                    "schema": "grm-area4b-block-t1-species-v1",
                    "species": sp,
                    "n_t1_unique_genomes": 100,
                    "n_t1_fetched": 100,
                    "n_t1_dedup_clean_genomes": 95,
                    "dedup_summary": {"n_screened": 100, "n_clean": 95, "counts_by_class": {"CLEAN": 95, "NEAR_DUP": 5}},
                    "datasets": [{
                        "dataset": f"{sp}__drug_{idx}",
                        "species": sp,
                        "drug": f"drug_{idx}",
                        "single_study_caveat": False,
                        "n_train": 200,
                        "n_t1_with_i_record_clean": 0,
                        "dedup_clean": {
                            "n": 95, "n_r": 45, "n_s": 50,
                            "area4b_full_050": {"balanced_accuracy": 0.90, "vme": 0.08, "me": 0.12, "log_loss": 0.30},
                            "area4b_block1_050": {"balanced_accuracy": 0.85},
                            "area4b_block12_050": {"balanced_accuracy": 0.88},
                            "rev14_gbt": {"balanced_accuracy": 0.84, "vme": 0.14, "me": 0.18},
                            "known_gene_v1": {"balanced_accuracy": 0.80},
                            "known_gene_v2": {"balanced_accuracy": 0.82},
                            "catalog_v2_reclassified_n": 2, "catalog_v2_net_tp_gain": 2, "catalog_v2_net_fp_change": 0,
                        },
                        "full_unfiltered": {
                            "n": 100, "n_r": 48, "n_s": 52,
                            "area4b_full_050": {"balanced_accuracy": 0.90, "vme": 0.08, "me": 0.12, "log_loss": 0.30},
                            "rev14_gbt": {"balanced_accuracy": 0.84, "vme": 0.14, "me": 0.18},
                        },
                        "dedup_clean_without_i": {"n": 95},
                        "dedup_clean_first_look": {"n": 80, "area4b_full_050": {"balanced_accuracy": 0.90}, "rev14_gbt": {"balanced_accuracy": 0.84}},
                        "dedup_clean_second_look_20261112": {"n": 15, "area4b_full_050": {"balanced_accuracy": 0.89}, "rev14_gbt": {"balanced_accuracy": 0.83}},
                        "clinical_calibration": {
                            "pi_train": 0.50, "pi_t1": 0.47,
                            "raw_050": {"ece": 0.12},
                            "platt_bayes_native_3to1": {"ece": 0.04, "vme": 0.05, "me": 0.15, "ppv": 0.85, "npv": 0.94},
                            "platt_bayes_native_5to1": {"vme": 0.03},
                            "conformal_native": {"a10": {"lswc": {"marginal_cov": 0.90, "singleton_rate": 0.82, "abstention_rate": 0.18}, "mondrian": {"cov_r": 0.91, "cov_s": 0.89, "mondrian_abs_gap": 0.02}}},
                            "vivli_unpooled_by_program": {},
                        },
                    }],
                    "mic_datasets": [{
                        "dataset": f"{sp}__drug_{idx}",
                        "species": sp,
                        "drug": f"drug_{idx}",
                        "primary_p3_eligible": True,
                        "n_test_mic": 120,
                        "n_test_exact": 80,
                        "arms": {
                            "released": {"interval_nll": 1.80, "ca": 0.82, "ea_exact": 0.72, "ea_all": 0.80, "vme": 0.18},
                            "plate_clamped_sigma15_clip": {"interval_nll": 1.25, "ca": 0.90, "ea_exact": 0.76, "ea_all": 0.88, "vme": 0.10},
                            "censoradmet_auglag": {"interval_nll": 1.35, "ca": 0.89, "ea_exact": 0.75, "vme": 0.09},
                            "aft_amr": {"ca": 0.89},
                            "amr_plus_k31_resid": {"ca": 0.90},
                        },
                    }],
                }
                (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")

            res = agg.aggregate_species_reports(list(sp_dir.glob("*.json")), out_dir, frozen_commit_sha="0" * 40, n_boot=500, seed=42)
            self.assertTrue(res["holm_primary_dedup_clean"]["P1"]["preregistered_pass"])
            self.assertTrue(res["holm_primary_dedup_clean"]["P2"]["superiority_pass"])
            self.assertTrue(res["holm_primary_dedup_clean"]["P3"]["preregistered_pass"])
            self.assertTrue(res["holm_primary_dedup_clean"]["P4"]["preregistered_pass"])
            self.assertIn(agg.VIVLI_ACKNOWLEDGMENT, (out_dir / "summary.md").read_text(encoding="utf-8"))

            # Verify strict sanitizer catches a leaked synthetic BioSample ID!
            bad_file = td / "leaked.tsv"
            bad_file.write_text("col\nSAMN12345678\n", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                agg.sanitize_files_strict([bad_file])


if __name__ == "__main__":
    unittest.main()
