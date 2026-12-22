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

    def test_tbprofiler_mtb_who_v2_fq_linezolid_nicotinamide_rules(self) -> None:
        """MTB WHO-v2 fluoroquinolone, linezolid, nicotinamide, rifamycin & aminoglycoside hits must not drop."""
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            jp = td / "mtb_mdr.results.json"
            tp = td / "mtb_mdr.tsv"
            jp.write_text(
                json.dumps({
                    "id": "mtb_mdr",
                    "dr_variants": [
                        {
                            "gene_name": "gyrA",
                            "change": "p.Asp94Gly",
                            "type": "missense_variant",
                            "filter": "pass",
                            "drugs": [
                                {"type": "drug_resistance", "drug": "levofloxacin", "confidence": "Assoc w R"},
                                {"type": "drug_resistance", "drug": "moxifloxacin", "confidence": "Assoc w R"},
                            ],
                        },
                        {
                            "gene_name": "rplC",
                            "change": "p.Cys154Arg",
                            "type": "missense_variant",
                            "filter": "pass",
                            "drugs": [
                                {"type": "drug_resistance", "drug": "linezolid", "confidence": "Assoc w R"},
                            ],
                        },
                        {
                            "gene_name": "pncA",
                            "change": "p.His57Asp",
                            "type": "missense_variant",
                            "filter": "pass",
                            "drugs": [
                                {"type": "drug_resistance", "drug": "pyrazinamide", "confidence": "Assoc w R"},
                            ],
                        },
                        {
                            "gene_name": "rpoB",
                            "change": "p.Ser450Leu",
                            "type": "missense_variant",
                            "filter": "pass",
                            "drugs": [
                                {"type": "drug_resistance", "drug": "rifampicin", "confidence": "Assoc w R"},
                            ],
                        },
                        {
                            "gene_name": "rrs",
                            "change": "n.1401A>G",
                            "type": "non_coding_transcript_exon_variant",
                            "filter": "pass",
                            "drugs": [
                                {"type": "drug_resistance", "drug": "amikacin", "confidence": "Assoc w R"},
                                {"type": "drug_resistance", "drug": "kanamycin", "confidence": "Assoc w R"},
                            ],
                        },
                        {
                            "gene_name": "embB",
                            "change": "p.Met306Val",
                            "type": "missense_variant",
                            "filter": "pass",
                            "drugs": [
                                {"type": "drug_resistance", "drug": "ethambutol", "confidence": "Not assoc w R"},
                            ],
                        },
                    ],
                    "other_variants": [],
                }),
                encoding="utf-8",
            )
            spr.tbprofiler_json_to_amr_tsv(jp, tp)
            header = tp.read_text(encoding="utf-8").splitlines()[0]
            self.assertEqual(header, "Element symbol\tScope\tType\tSubtype\tClass\tSubclass\tMethod")

            rows = feat.parse_amr_tsv(tp)
            by_sym = {r["symbol"]: r for r in rows}
            self.assertEqual(by_sym["gyrA_D94G"]["class"], "QUINOLONE")
            self.assertEqual(by_sym["rplC_C154R"]["class"], "OXAZOLIDINONE")
            self.assertEqual(by_sym["pncA_H57D"]["class"], "PYRAZINAMIDE")
            self.assertIn("NICOTINAMIDE", by_sym["pncA_H57D"]["subclass"])
            self.assertEqual(by_sym["rpoB_S450L"]["class"], "RIFAMYCIN")
            self.assertEqual(by_sym["rrs_A1401G"]["class"], "AMINOGLYCOSIDE")
            self.assertEqual(by_sym["embB_M306V"]["class"], "VARIANT_ONLY")

            for cat_v2 in (False, True):
                for fq in ("levofloxacin", "moxifloxacin", "ofloxacin", "ciprofloxacin"):
                    self.assertEqual(
                        feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", fq, catalog_v2=cat_v2),
                        1,
                        msg=f"MTB {fq} (catalog_v2={cat_v2}) should call resistant",
                    )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "linezolid", catalog_v2=cat_v2), 1
                )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "pyrazinamide", catalog_v2=cat_v2), 1
                )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "nicotinamide", catalog_v2=cat_v2), 1
                )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "rifampin", catalog_v2=cat_v2), 1
                )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "rifabutin", catalog_v2=cat_v2), 1
                )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "amikacin", catalog_v2=cat_v2), 1
                )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "kanamycin", catalog_v2=cat_v2), 1
                )
                # Ungraded / uncalled drugs must remain 0.
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "ethambutol", catalog_v2=cat_v2), 0
                )
                self.assertEqual(
                    feat.evaluate_catalog_rule(rows, "mycobacterium_tuberculosis", "streptomycin", catalog_v2=cat_v2), 0
                )

    def test_salmonella_pefloxacin_and_spectinomycin_rules(self) -> None:
        self.assertEqual(feat.resolve_catalog_rule("salmonella_enterica", "pefloxacin"), (("C:QUINOLONE",),))
        self.assertEqual(feat.resolve_catalog_rule("salmonella_enterica", "spectinomycin"), (("S:SPECTINOMYCIN",),))

        row_gyra = [{"Element type": "AMR", "Element symbol": "gyrA_S83F", "Class": "QUINOLONE", "Subclass": "QUINOLONE", "Method": "POINTX"}]
        row_qnr = [{"Element type": "AMR", "Element symbol": "qnrS1", "Class": "QUINOLONE", "Subclass": "QUINOLONE", "Method": "EXACTX"}]
        row_bla = [{"Element type": "AMR", "Element symbol": "blaTEM-1", "Class": "BETA-LACTAM", "Subclass": "BETA-LACTAM", "Method": "EXACTX"}]
        self.assertEqual(feat.evaluate_catalog_rule(row_gyra, "salmonella_enterica", "pefloxacin", catalog_v2=True), 1)
        self.assertEqual(feat.evaluate_catalog_rule(row_qnr, "salmonella_enterica", "pefloxacin", catalog_v2=True), 1)
        self.assertEqual(feat.evaluate_catalog_rule(row_bla, "salmonella_enterica", "pefloxacin", catalog_v2=True), 0)

        row_spw = [{"Element type": "AMR", "Element symbol": "spw", "Class": "AMINOGLYCOSIDE", "Subclass": "SPECTINOMYCIN", "Method": "EXACTX"}]
        row_aada = [{"Element type": "AMR", "Element symbol": "aadA13", "Class": "AMINOGLYCOSIDE", "Subclass": "STREPTOMYCIN/SPECTINOMYCIN", "Method": "EXACTX"}]
        row_str = [{"Element type": "AMR", "Element symbol": "aph(3'')-Ib", "Class": "AMINOGLYCOSIDE", "Subclass": "STREPTOMYCIN", "Method": "EXACTX"}]
        self.assertEqual(feat.evaluate_catalog_rule(row_spw, "salmonella_enterica", "spectinomycin", catalog_v2=True), 1)
        self.assertEqual(feat.evaluate_catalog_rule(row_aada, "salmonella_enterica", "spectinomycin", catalog_v2=True), 1)
        self.assertEqual(feat.evaluate_catalog_rule(row_str, "salmonella_enterica", "spectinomycin", catalog_v2=True), 0)

    def test_area4b_v2_default_excludes_blocks34_and_exposes_block0(self) -> None:
        amr_rows, X_k15, X_k31, y, tr_idx, te_idx, groups_tr, strata_all = self._synthetic_cohort(seed=31)
        default_specs = feat.build_area4b_block_specs(
            amr_rows,
            "escherichia_coli",
            "ceftriaxone",
            X_k15_all=X_k15,
            X_k31_all=X_k31,
            strata_all=strata_all,
            kmer_budget=20,
        )
        default_names = [n for n, _ in default_specs]
        self.assertEqual(default_names, ["block0_known_gene_v2", "block1_amr_v2", "block2_k15_k31_cmh"])
        self.assertNotIn("block3_protein_site", default_names)
        self.assertNotIn("block4_reg7c_strict", default_names)

        # Opt-in legacy flag restores Blocks 3 & 4 for backward reproducibility.
        legacy_specs = feat.build_area4b_block_specs(
            amr_rows,
            "escherichia_coli",
            "ceftriaxone",
            X_k15_all=X_k15,
            X_k31_all=X_k31,
            strata_all=strata_all,
            kmer_budget=20,
            include_legacy_blocks34=True,
        )
        legacy_names = [n for n, _ in legacy_specs]
        self.assertIn("block3_protein_site", legacy_names)
        self.assertIn("block4_reg7c_strict", legacy_names)

        # Separate Block 0 + Block 1 exposure: X_block0 is (n, 1) and Block 1 omits duplicate catalog_v2.
        Xb0_tr, Xb0_te, _, Xb1_tr, Xb1_te, _ = feat.build_block0_kg_plus_b1_matrices(
            amr_rows, tr_idx, te_idx, "escherichia_coli", "ceftriaxone"
        )
        self.assertEqual(Xb0_tr.shape, (len(tr_idx), 1))
        self.assertEqual(Xb0_te.shape, (len(te_idx), 1))
        Xb1_with_cat, _, _ = feat.build_block1_amr_matrix(
            amr_rows, tr_idx, te_idx, "escherichia_coli", "ceftriaxone", include_catalog_v2=True
        )
        self.assertEqual(Xb1_tr.shape[1] + 1, Xb1_with_cat.shape[1])

    def test_block0_kg_plus_b1_separate_l2_rescues_catalog_from_block1_dilution(self) -> None:
        rng = np.random.default_rng(20261219)
        clade_n = 28
        n_clades = 6  # 5 train clades + 1 held-out test clade
        n = clade_n * n_clades
        n_tr = clade_n * 5
        clade_id = np.repeat(np.arange(n_clades, dtype=np.int64), clade_n)

        # True causal resistance follows catalog_v2 (blaCTX-M-15) across all clades.
        # 120 decoy non-target AMR genes carry strong clade-confounded patterns inside training clades.
        causal_cat = rng.random(n) < 0.45
        y = causal_cat.copy()
        flip = rng.random(n) < 0.04
        y = np.where(flip, ~y, y)

        clade_decoy_probs = rng.uniform(0.15, 0.85, size=(n_clades, 120))
        amr_rows: list[list[dict[str, str]]] = []
        for i in range(n):
            rows: list[dict[str, str]] = []
            if causal_cat[i]:
                rows.append({
                    "Element type": "AMR",
                    "Element symbol": f"blaCTX-M-{(i % 25) + 1}",  # fragmented across 25 rare alleles!
                    "Subclass": "CEPHALOSPORIN",
                    "Class": "BETA-LACTAM",
                    "Method": "EXACTX",
                })
            c = int(clade_id[i])
            # Add correlated clade-linked decoy genes (other drug classes).
            for g in range(120):
                p_g = clade_decoy_probs[c, g]
                if c < 5 and g < 40:
                    p_g = 0.85 if (y[i] == (c % 2 == 0)) else 0.15
                if rng.random() < p_g:
                    rows.append({
                        "Element type": "AMR",
                        "Element symbol": f"decoyGene_{g}",
                        "Subclass": "TETRACYCLINE",
                        "Class": "TETRACYCLINE",
                        "Method": "EXACTX",
                    })
            amr_rows.append(rows)

        tr_idx = np.arange(n_tr, dtype=np.int64)
        te_idx = np.arange(n_tr, n, dtype=np.int64)
        groups_tr = clade_id[:n_tr]

        b01_specs = feat.build_area4b_block_specs(
            amr_rows, "escherichia_coli", "ceftriaxone", include_block0=True, include_legacy_blocks34=False
        )
        b1_specs = feat.build_area4b_block_specs(
            amr_rows, "escherichia_coli", "ceftriaxone", include_block0=False, include_legacy_blocks34=False
        )
        res_b01 = feat.fit_and_score_area4b_binary(b01_specs, y, tr_idx, te_idx, groups_tr, inner_k=5, block2_guard_1se=False)
        res_b1 = feat.fit_and_score_area4b_binary(b1_specs, y, tr_idx, te_idx, groups_tr, inner_k=5, block2_guard_1se=False)

        self.assertEqual(res_b01.block_names, ("block0_known_gene_v2", "block1_amr_v2"))
        # Block 0 receives a strictly lighter L2 penalty than the 120+ noisy Block-1 genes.
        self.assertLess(res_b01.picked_lambdas[0], res_b01.picked_lambdas[1])
        ba_b01 = agg.binary_metrics(y[te_idx], res_b01.test_probs_raw, threshold=0.50)["balanced_accuracy"]
        ba_b1 = agg.binary_metrics(y[te_idx], res_b1.test_probs_raw, threshold=0.50)["balanced_accuracy"]
        self.assertGreaterEqual(ba_b01, ba_b1)
        self.assertGreater(ba_b01, 0.85)

    def test_block2_1se_guard_rejects_noise_kmers_and_admits_true_kmer_signal(self) -> None:
        # Case A: Pure random noise k-mers in Block 2 alongside strong Block 0 + Block 1 -> REJECTED.
        rng = np.random.default_rng(20261221)
        n_tr, n_te = 150, 50
        n = n_tr + n_te
        groups_tr = np.repeat(np.arange(15, dtype=np.int64), n_tr // 15)
        causal = rng.random(n) < 0.50
        y = np.where(rng.random(n) < 0.05, ~causal, causal)
        amr_rows = [
            [{"Element type": "AMR", "Element symbol": "blaCTX-M-15", "Subclass": "CEPHALOSPORIN", "Class": "BETA-LACTAM", "Method": "EXACTX"}]
            if causal[i]
            else []
            for i in range(n)
        ]
        X_k31_noise = (rng.random((n, 200)) < 0.35).astype(np.float64)
        tr_idx = np.arange(n_tr, dtype=np.int64)
        te_idx = np.arange(n_tr, n, dtype=np.int64)
        strata_all = np.concatenate([groups_tr, np.full(n_te, -1, dtype=np.int64)])

        specs_guarded = feat.build_area4b_block_specs(
            amr_rows, "escherichia_coli", "ceftriaxone", X_k31_all=X_k31_noise, strata_all=strata_all, kmer_budget=100
        )
        specs_base = feat.build_area4b_block_specs(
            amr_rows, "escherichia_coli", "ceftriaxone"
        )
        res_guarded = feat.fit_and_score_area4b_binary(specs_guarded, y, tr_idx, te_idx, groups_tr, inner_k=5, block2_guard_1se=True)
        res_base = feat.fit_and_score_area4b_binary(specs_base, y, tr_idx, te_idx, groups_tr, inner_k=5, block2_guard_1se=False)

        assert res_guarded.guard_info is not None
        self.assertTrue(res_guarded.guard_info["guard_applied"])
        self.assertFalse(res_guarded.guard_info["admitted"])
        self.assertEqual(res_guarded.block_names, ("block0_known_gene_v2", "block1_amr_v2"))
        self.assertEqual(float(np.max(np.abs(res_guarded.test_probs_raw - res_base.test_probs_raw))), 0.0)

        # Case B: Genuine lineage-transferable causal k-mers where Block 0 + Block 1 have zero signal -> ADMITTED.
        amr_empty: list[list[dict[str, str]]] = [[] for _ in range(n)]
        X_k31_sig = (rng.random((n, 60)) < 0.30).astype(np.float64)
        X_k31_sig[:, 0] = causal.astype(np.float64)
        X_k31_sig[:, 1] = causal.astype(np.float64)
        specs_sig = feat.build_area4b_block_specs(
            amr_empty, "escherichia_coli", "ceftriaxone", X_k31_all=X_k31_sig, strata_all=strata_all, kmer_budget=40
        )
        res_sig = feat.fit_and_score_area4b_binary(specs_sig, y, tr_idx, te_idx, groups_tr, inner_k=5, block2_guard_1se=True)
        assert res_sig.guard_info is not None
        self.assertTrue(res_sig.guard_info["guard_applied"])
        self.assertTrue(res_sig.guard_info["admitted"])
        self.assertIn("block2_k15_k31_cmh", res_sig.block_names)
        ba_sig = agg.binary_metrics(y[te_idx], res_sig.test_probs_raw, threshold=0.50)["balanced_accuracy"]
        self.assertGreater(ba_sig, 0.85)

    def test_five_of_five_outer_label_poisoning_proof_area4b_v2(self) -> None:
        """Deterministic 5/5-fold outer-label poisoning proof for Area 4B-v2 (`max_abs_diff == 0.0`)."""
        rng = np.random.default_rng(20261225)
        n_groups = 15
        per_group = 12
        n = n_groups * per_group
        groups = np.repeat(np.arange(n_groups, dtype=np.int64), per_group)
        outer_folds = groups % 5

        causal_gene = rng.random(n) < 0.45
        causal_kmer = rng.random(n) < 0.25
        y = np.where(rng.random(n) < 0.05, ~(causal_gene | causal_kmer), (causal_gene | causal_kmer))

        amr_rows = []
        for i in range(n):
            rows = []
            if causal_gene[i]:
                rows.append({"Element type": "AMR", "Element symbol": "blaCTX-M-15", "Subclass": "CEPHALOSPORIN", "Class": "BETA-LACTAM", "Method": "EXACTX"})
            if i % 4 == 0:
                rows.append({"Element type": "AMR", "Element symbol": "tet(A)", "Subclass": "TETRACYCLINE", "Class": "TETRACYCLINE", "Method": "EXACTX"})
            amr_rows.append(rows)

        X_k15 = (rng.random((n, 20)) < 0.3).astype(np.float64)
        X_k31 = (rng.random((n, 40)) < 0.3).astype(np.float64)
        X_k31[:, 0] = causal_kmer.astype(np.float64)

        global_max_abs_diff = 0.0
        for fold_id in range(5):
            te_idx = np.flatnonzero(outer_folds == fold_id)
            tr_idx = np.flatnonzero(outer_folds != fold_id)
            groups_tr = groups[tr_idx]
            strata_all = np.full(n, -1, dtype=np.int64)
            strata_all[tr_idx] = groups_tr

            y_poison = y.copy()
            y_poison[te_idx] = ~y_poison[te_idx]

            specs_clean = feat.build_area4b_block_specs(
                amr_rows, "escherichia_coli", "ceftriaxone", X_k15_all=X_k15, X_k31_all=X_k31, strata_all=strata_all, kmer_budget=25
            )
            specs_poison = feat.build_area4b_block_specs(
                amr_rows, "escherichia_coli", "ceftriaxone", X_k15_all=X_k15, X_k31_all=X_k31, strata_all=strata_all, kmer_budget=25
            )
            res_c = feat.fit_and_score_area4b_binary(specs_clean, y, tr_idx, te_idx, groups_tr, inner_k=4, block2_guard_1se=True)
            res_p = feat.fit_and_score_area4b_binary(specs_poison, y_poison, tr_idx, te_idx, groups_tr, inner_k=4, block2_guard_1se=True)

            diff_raw = float(np.max(np.abs(res_c.test_probs_raw - res_p.test_probs_raw)))
            diff_platt = float(np.max(np.abs(res_c.test_probs_platt - res_p.test_probs_platt)))
            global_max_abs_diff = max(global_max_abs_diff, diff_raw, diff_platt)
            self.assertEqual(diff_raw, 0.0, msg=f"fold {fold_id} raw probs leaked outer labels")
            self.assertEqual(diff_platt, 0.0, msg=f"fold {fold_id} platt probs leaked outer labels")
            self.assertEqual(res_c.picked_lambdas, res_p.picked_lambdas)
            self.assertEqual(res_c.block_names, res_p.block_names)
            self.assertEqual(res_c.guard_info, res_p.guard_info)
            self.assertEqual(res_c.state_fingerprints, res_p.state_fingerprints)

        self.assertEqual(global_max_abs_diff, 0.0)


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
        test_sha = "a1b2c3d4e5f60718293a4b5c6d7e8f9012345678"
        species_panel = ("species_a", "species_b", "species_c", "species_d", "species_e", "species_f", "species_g")
        expected_ds = tuple(f"{sp}__drug_{idx}" for idx, sp in enumerate(species_panel))
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            sp_dir = td / "species"
            out_dir = td / "out"
            sp_dir.mkdir()
            for idx, sp in enumerate(species_panel):
                doc = {
                    "schema": "grm-area4b-block-t1-species-v1",
                    "species": sp,
                    "producer_commit_sha": test_sha,
                    "evaluation_mode": "synthetic",
                    "n_t1_unique_genomes": 150,
                    "n_t1_fetched": 140,
                    "n_t1_dedup_clean_genomes": 120,
                    "dedup_summary": {"n_screened": 140, "n_clean": 120, "counts_by_class": {"certified_clean": 120, "excluded_D3_mash_near_dup": 20}},
                    "datasets": [{
                        "dataset": f"{sp}__drug_{idx}",
                        "species": sp,
                        "drug": f"drug_{idx}",
                        "single_study_caveat": False,
                        "n_train": 200,
                        "n_t1_with_i_record_clean": 0,
                        "dedup_clean": {
                            "n": 120, "n_r": 60, "n_s": 60,
                            "area4b_full_050": {"n": 120, "n_r": 60, "n_s": 60, "balanced_accuracy": 0.90, "vme": 0.10, "me": 0.10, "log_loss": 0.30},
                            "area4b_block1_050": {"balanced_accuracy": 0.85},
                            "area4b_block12_050": {"balanced_accuracy": 0.875},
                            "rev14_gbt": {"n": 120, "n_r": 60, "n_s": 60, "balanced_accuracy": 0.85, "vme": 0.15, "me": 0.15},
                            "known_gene_v1": {"balanced_accuracy": 0.80},
                            "known_gene_v2": {"balanced_accuracy": 0.825},
                            "catalog_v2_reclassified_n": 3, "catalog_v2_net_tp_gain": 3, "catalog_v2_net_fp_change": 0,
                        },
                        "full_unfiltered": {
                            "n": 140, "n_r": 80, "n_s": 60,
                            "area4b_full_050": {"balanced_accuracy": 0.90, "vme": 0.10, "me": 0.10, "log_loss": 0.30},
                            "rev14_gbt": {"balanced_accuracy": 0.85, "vme": 0.15, "me": 0.15},
                        },
                        "dedup_clean_without_i": {"n": 120},
                        "dedup_clean_first_look": {"n": 80, "area4b_full_050": {"balanced_accuracy": 0.90}, "rev14_gbt": {"balanced_accuracy": 0.85}},
                        "dedup_clean_second_look_20261112": {"n": 40, "area4b_full_050": {"balanced_accuracy": 0.90}, "rev14_gbt": {"balanced_accuracy": 0.85}},
                        "clinical_calibration": {
                            "pi_train": 0.50, "pi_t1": 0.50,
                            "primary_p4_ece_source": "platt_050",
                            "primary_p4_oracle_prevalence_used": False,
                            "raw_050": {"n": 120, "n_r": 60, "n_s": 60, "ece": 0.12},
                            "platt_050": {"n": 120, "n_r": 60, "n_s": 60, "ece": 0.04},
                            "nonconfirmatory_prevalence_shift_diagnostics": {
                                "confirmatory_holm_endpoint": False,
                                "oracle_prevalence_used": True,
                                "platt_bayes_native_3to1": {"ece": 0.04, "vme": 0.05, "me": 0.15, "ppv": 0.85, "npv": 0.94},
                                "platt_bayes_native_5to1": {"vme": 0.03},
                            },
                            "conformal_native": {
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
                                            "cov_r": 55.0 / 60.0,
                                            "cov_s": 53.0 / 60.0,
                                            "class_gap": 2.0 / 60.0,
                                            "singleton_rate": 0.80,
                                            "abstain_rate": 0.20,
                                            "empty_rate": 0.0,
                                        }
                                    }
                                },
                            },
                            "vivli_unpooled_by_program": {},
                        },
                    }],
                    "mic_datasets": [{
                        "dataset": f"{sp}__drug_{idx}",
                        "species": sp,
                        "drug": f"drug_{idx}",
                        "primary_arm": "plate_clamped_sigma15_clip",
                        "primary_p3_eligible": True,
                        "n_test_mic": 120,
                        "n_test_exact": 80,
                        "n_paired_mic": 120,
                        "n_paired_exact": 80,
                        "n_test_mic_raw": 120,
                        "breakpoint_r_above": 1,
                        "arms": {
                            "released": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "interval_nll": 1.80, "ca": 0.80, "ea_exact": 0.70, "ea_all": 0.80, "vme": 0.20},
                            "plate_clamped_sigma15_clip": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "interval_nll": 1.25, "ca": 0.90, "ea_exact": 0.75, "ea_all": 0.80, "vme": 0.10},
                            "censoradmet_auglag": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "interval_nll": 1.35, "ca": 0.85, "ea_exact": 0.75, "vme": 0.15},
                            "aft_amr": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "ca": 0.85},
                            "amr_plus_k31_resid": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "ca": 0.90},
                        },
                    }],
                }
                (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")

            res = agg.aggregate_species_reports(
                list(sp_dir.glob("*.json")),
                out_dir,
                frozen_commit_sha=test_sha,
                expected_species=species_panel,
                expected_binary_datasets=expected_ds,
                expected_mic_datasets=expected_ds,
                n_boot=500,
                seed=42,
            )
            self.assertTrue(res["holm_primary_dedup_clean"]["P1"]["preregistered_pass"])
            self.assertTrue(res["holm_primary_dedup_clean"]["P2"]["superiority_pass"])
            self.assertTrue(res["holm_primary_dedup_clean"]["P3"]["preregistered_pass"])
            self.assertTrue(res["holm_primary_dedup_clean"]["P4"]["preregistered_pass"])
            self.assertEqual(res["holm_primary_dedup_clean"]["P4"]["ece_source"], "platt_050")
            self.assertFalse(res["holm_primary_dedup_clean"]["P4"]["oracle_prevalence_used"])
            self.assertIn(agg.VIVLI_ACKNOWLEDGMENT, (out_dir / "summary.md").read_text(encoding="utf-8"))

            # Verify strict sanitizer catches a leaked synthetic BioSample ID!
            bad_file = td / "leaked.tsv"
            bad_file.write_text("col\nSAMN12345678\n", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                agg.sanitize_files_strict([bad_file])

    def test_species_runner_conformal_v2_zero_oracle_and_diagnostic_quarantine(self) -> None:
        """Wired `evaluate_clinical_calibration_suite` uses zero-oracle `nonempty_mondrian`
        (`empty_rate == 0.0`) on native T1 and passes `allow_oracle_diagnostic=True` ONLY
        on explicit canonical/Vivli prior-grid diagnostic LSWC sweeps."""
        rng = np.random.default_rng(20261219)
        y_tr = np.array([0] * 60 + [1] * 60, dtype=np.int8)
        # Cleanly separated training OOF probabilities so legacy Mondrian creates `{}` at p ~ 0.5
        s_tr = np.concatenate([
            rng.uniform(0.01, 0.12, size=60),
            rng.uniform(0.88, 0.99, size=60),
        ])
        pred = feat.sel_cal.FixedTempConformalPredictor().fit(s_tr, y_tr)

        # Include ambiguous probabilities at 0.50 where raw legacy Mondrian emits `{}` empty sets
        s_te = np.concatenate([
            rng.uniform(0.02, 0.15, size=40),
            np.full(40, 0.50, dtype=np.float64),
            rng.uniform(0.85, 0.98, size=40),
        ])
        y_te = np.array([False] * 60 + [True] * 60, dtype=bool)
        p_platt = pred.scaler.transform(s_te)

        # Confirm the test fixture genuinely triggers legacy empty sets (non-trivial guard test)
        leg_r, leg_s = pred.predict_sets(s_te, mode="legacy_mondrian", alpha=0.10)
        self.assertGreater(float(np.mean((~leg_r) & (~leg_s))), 0.0)

        # Spy on `pred.predict_sets` to verify exact quarantine discipline
        recorded_calls: list[dict[str, object]] = []
        orig_predict_sets = pred.predict_sets

        def _spy_predict_sets(*args, **kwargs):
            recorded_calls.append(dict(kwargs))
            return orig_predict_sets(*args, **kwargs)

        pred.predict_sets = _spy_predict_sets  # type: ignore[method-assign]
        vivli_priors = {"ATLAS": {"escherichia_coli__ceftriaxone": 0.18}}
        suite = spr.evaluate_clinical_calibration_suite(
            y_te,
            s_te,
            p_platt,
            pred,
            pi_train=float(pred.scaler.pi_train_),
            dataset="escherichia_coli__ceftriaxone",
            vivli_priors_by_program=vivli_priors,
        )

        cn = suite["conformal_native"]
        self.assertEqual(cn["policy"], "nonempty_mondrian")
        self.assertFalse(cn["oracle_prevalence_used"])
        self.assertFalse(cn["online_aci_enabled"])
        self.assertEqual(cn["empty_rate"], 0.0)
        self.assertIn("asymmetric_clinical", cn)
        self.assertEqual(cn["asymmetric_clinical"]["empty_rate"], 0.0)
        self.assertFalse(cn["asymmetric_clinical"]["oracle_prevalence_used"])
        for alpha in agg.CONFORMAL_ALPHAS:
            key = f"a{int(round(alpha * 100)):02d}"
            self.assertIn(key, cn["by_alpha"])
            self.assertEqual(cn["by_alpha"][key]["nonempty_mondrian"]["empty_rate"], 0.0)

        # Verify `allow_oracle_diagnostic=True` is ONLY used on explicit prior-grid LSWC sweeps
        oracle_calls = [c for c in recorded_calls if c.get("allow_oracle_diagnostic")]
        blind_calls = [c for c in recorded_calls if not c.get("allow_oracle_diagnostic")]
        expected_diag_priors = list(agg.CANONICAL_PREVALENCE_GRID) + [0.18]
        self.assertEqual(len(oracle_calls), len(expected_diag_priors))
        for call in oracle_calls:
            self.assertEqual(call.get("mode"), "lswc")
            self.assertIn(call.get("pi_target"), expected_diag_priors)
        self.assertGreater(len(blind_calls), 0)
        for call in blind_calls:
            self.assertEqual(call.get("mode"), "nonempty_mondrian")
            self.assertIsNone(call.get("pi_target"))

        # Verify default Area 4B-v2 MIC arm list includes `oof-auglag-b1` plus legacy comparators
        self.assertIn("oof-auglag-b1", spr.DEFAULT_MIC_ARMS_V2)
        self.assertIn("plate-clamped-sigma15-clip", spr.DEFAULT_MIC_ARMS_V2)
        self.assertEqual(spr._resolve_mic_arms(None), spr.DEFAULT_MIC_ARMS_V2)
        self.assertEqual(spr._resolve_mic_arms(spr.LEGACY_MIC_ARMS), spr.LEGACY_MIC_ARMS)
        self.assertEqual(spr._resolve_mic_arms(["released,oof-auglag-b1"]), ("released", "oof-auglag-b1"))

        # Verify `aggregate_species_reports` ingests Area 4B-v2 `conformal_native` and `oof_auglag_b1` cleanly
        self.assertEqual(suite["primary_p4_ece_source"], "platt_050")
        self.assertFalse(suite["primary_p4_oracle_prevalence_used"])
        self.assertNotIn("platt_bayes_native_3to1", suite)
        self.assertTrue(suite["nonconfirmatory_prevalence_shift_diagnostics"]["oracle_prevalence_used"])
        self.assertFalse(suite["nonconfirmatory_prevalence_shift_diagnostics"]["confirmatory_holm_endpoint"])
        test_sha = "b2c3d4e5f60718293a4b5c6d7e8f90123456789a"
        sp_list = ("sp_a", "sp_b", "sp_c", "sp_d", "sp_e", "sp_f", "sp_g")
        ds_list = tuple(f"{sp}__ceftriaxone" for sp in sp_list)
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            sp_dir = td / "species"
            out_dir = td / "out"
            sp_dir.mkdir()
            for idx, sp in enumerate(sp_list):
                doc = {
                    "schema": "grm-area4b-block-t1-species-v1",
                    "species": sp,
                    "producer_commit_sha": test_sha,
                    "evaluation_mode": "synthetic",
                    "n_t1_unique_genomes": 130,
                    "n_t1_fetched": 125,
                    "n_t1_dedup_clean_genomes": 120,
                    "dedup_summary": {"n_screened": 125, "n_clean": 120, "counts_by_class": {"certified_clean": 120, "excluded_D3_mash_near_dup": 5}},
                    "datasets": [{
                        "dataset": f"{sp}__ceftriaxone",
                        "species": sp,
                        "drug": "ceftriaxone",
                        "n_train": 120,
                        "dedup_clean": {
                            "n": 120, "n_r": 60, "n_s": 60,
                            "area4b_full_050": suite["raw_050"],
                            "area4b_platt_050": suite["platt_050"],
                            "rev14_gbt": {"n": 120, "n_r": 60, "n_s": 60, "balanced_accuracy": 0.85, "vme": 0.15, "me": 0.15},
                        },
                        "clinical_calibration": suite,
                    }],
                    "mic_datasets": [{
                        "dataset": f"{sp}__ceftriaxone",
                        "species": sp,
                        "drug": "ceftriaxone",
                        "primary_arm": "oof_auglag_b1",
                        "primary_p3_eligible": True,
                        "n_test_mic": 120,
                        "n_test_exact": 80,
                        "n_paired_mic": 120,
                        "n_paired_exact": 80,
                        "n_test_mic_raw": 120,
                        "breakpoint_r_above": 1,
                        "arms": {
                            "released": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "interval_nll": 1.85, "ca": 0.80, "ea_exact": 0.70, "ea_all": 0.80, "vme": 0.20},
                            "plate_clamped_sigma15_clip": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "interval_nll": 1.40, "ca": 0.85, "ea_exact": 0.75, "ea_all": 0.80, "vme": 0.15},
                            "oof_auglag_b1": {"n_mic": 120, "n_exact": 80, "n_ca": 120, "n_nll": 120, "interval_nll": 1.15, "ca": 0.90, "ea_exact": 0.80, "ea_all": 0.85, "vme": 0.10},
                        },
                    }],
                }
                (sp_dir / f"{sp}.json").write_text(json.dumps(doc), encoding="utf-8")
            agg_res = agg.aggregate_species_reports(
                list(sp_dir.glob("*.json")),
                out_dir,
                frozen_commit_sha=test_sha,
                expected_species=sp_list,
                expected_binary_datasets=ds_list,
                expected_mic_datasets=ds_list,
                n_boot=200,
                seed=7,
            )
            self.assertTrue(agg_res["holm_primary_dedup_clean"]["P3"]["preregistered_pass"])
            self.assertAlmostEqual(agg_res["holm_primary_dedup_clean"]["P3"]["interval_nll"]["median"], -0.70, places=6)
            self.assertTrue(math.isfinite(agg_res["holm_primary_dedup_clean"]["P4"]["median_lswc_cov_alpha10"]))
            self.assertTrue(math.isfinite(agg_res["holm_primary_dedup_clean"]["P4"]["median_mondrian_abs_gap_alpha10"]))

    def test_species_runner_wires_live_selective_triage_suite(self) -> None:
        rng = np.random.default_rng(20261220)
        y_tr = (rng.random(80) < 0.30).astype(np.int8)
        y_te = (rng.random(40) < 0.30).astype(np.int8)
        p_tr = np.column_stack([
            np.where(y_tr == 1, rng.uniform(0.65, 0.95, 80), rng.uniform(0.05, 0.35, 80)),
            np.where(y_tr == 1, rng.uniform(0.60, 0.90, 80), rng.uniform(0.10, 0.40, 80)),
        ])
        p_te = np.column_stack([
            np.where(y_te == 1, rng.uniform(0.65, 0.95, 40), rng.uniform(0.05, 0.35, 40)),
            np.where(y_te == 1, rng.uniform(0.60, 0.90, 40), rng.uniform(0.10, 0.40, 40)),
        ])
        X_tr = np.maximum(rng.normal(1.5, 0.3, size=(80, 6)), 0.05)
        X_te = np.maximum(rng.normal(1.5, 0.3, size=(40, 6)), 0.05)
        rep = spr.evaluate_selective_triage_suite(
            p_tr,
            y_tr,
            p_te,
            y_te,
            view_families=("area4b_full", "block0_b1"),
            dataset="escherichia_coli__ciprofloxacin",
            species="escherichia_coli",
            X_uq_train=X_tr,
            X_uq_test=X_te,
        )
        self.assertEqual(rep["schema"], "grm-selective-triage-suite-v1")
        self.assertIn("locked_analytic_bal_1p5_vs_oof_ba_reference", rep["tradeoff_cards"])
        self.assertFalse(rep["gp_applicability_uq"]["conformal_rescaling_allowed"])

        # Step 8 cache validator must invalidate legacy, default-off, or mismatched-flag/provenance caches.
        prov_body = {
            "schema": spr.STEP8_CACHE_SCHEMA,
            "species": "escherichia_coli",
            "is_sealed_run": False,
            "flags": {
                "enable_selective_triage": True,
                "include_legacy_blocks34": False,
                "block2_guard_1se": True,
            },
            "git_available": True,
            "git_commit_sha": "c3d4e5f60718293a4b5c6d7e8f90123456789abc",
            "git_dirty": False,
            "code_sha256": {"dummy": "1" * 64},
            "curate_hashes": {"later_records_file_sha256": "2" * 64},
            "input_files_sha256": {},
            "train_matrix_sha256": {},
            "k15_matrix_sha256": {},
            "scanner_bin_sha256": "3" * 64,
            "scanner_source_sha256": "4" * 64,
            "dedup_summary_sha256": "5" * 64,
            "dedup_clean_gids_sha256": "6" * 64,
            "datasets_input_sha256": {"escherichia_coli__ciprofloxacin": "7" * 64},
        }
        prov_sha = spr._sha256_canonical_json(prov_body)
        prov = {**prov_body, "manifest_sha256": prov_sha}

        legacy_cache = [{"dataset": "escherichia_coli__ciprofloxacin"}]
        self.assertFalse(
            spr._step8_cache_is_valid(
                legacy_cache,
                {"escherichia_coli__ciprofloxacin"},
                enable_selective_triage=True,
                include_legacy_blocks34=False,
                block2_guard_1se=True,
                expected_provenance=prov,
                is_sealed_run=False,
                allow_cache_reuse=True,
            )
        )
        ds_entries = [{
            "dataset": "escherichia_coli__ciprofloxacin",
            "selective_triage": rep,
            "step8_cache_flags": {
                "enable_selective_triage": True,
                "include_legacy_blocks34": False,
                "block2_guard_1se": True,
            },
            "step8_provenance_sha256": prov_sha,
        }]
        valid_cache = {
            "schema": spr.STEP8_CACHE_SCHEMA,
            "provenance": prov,
            "provenance_sha256": prov_sha,
            "flags": dict(prov_body["flags"]),
            "datasets_sha256": spr._sha256_canonical_json(ds_entries),
            "datasets": ds_entries,
        }
        # Unconditionally disabled by default (`allow_cache_reuse=False`).
        self.assertFalse(
            spr._step8_cache_is_valid(
                valid_cache,
                {"escherichia_coli__ciprofloxacin"},
                enable_selective_triage=True,
                include_legacy_blocks34=False,
                block2_guard_1se=True,
                expected_provenance=prov,
                is_sealed_run=False,
            )
        )
        self.assertTrue(
            spr._step8_cache_is_valid(
                valid_cache,
                {"escherichia_coli__ciprofloxacin"},
                enable_selective_triage=True,
                include_legacy_blocks34=False,
                block2_guard_1se=True,
                expected_provenance=prov,
                is_sealed_run=False,
                allow_cache_reuse=True,
            )
        )
        self.assertFalse(
            spr._step8_cache_is_valid(
                valid_cache,
                {"escherichia_coli__ciprofloxacin"},
                enable_selective_triage=False,
                include_legacy_blocks34=False,
                block2_guard_1se=True,
                expected_provenance=prov,
                is_sealed_run=False,
                allow_cache_reuse=True,
            )
        )


if __name__ == "__main__":
    unittest.main()
