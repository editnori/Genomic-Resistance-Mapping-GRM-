"""Synthetic tests for Wave 7C/8B/8C regulatory schema, 4-gate SNP-GRM sieve,
and Wave 8E Python catalog-v2 opt-in rule parity.

All genotypes, clades, studies, and phenotypes are 100% synthetic (zero real
genome IDs or accessions).
"""

from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
REGULATORY_SCRIPTS_DIR = REPO / "scripts" / "regulatory"
if str(REGULATORY_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(REGULATORY_SCRIPTS_DIR))

from reg7c_strict import (  # noqa: E402
    CONSENSUS_MINORITY_MAX,
    CORE_PRESENCE_MIN,
    FoldSafeConsensusOrientator,
    PorinCall,
    Reg7cFeatureRecord,
    codon_register_guard,
    porin_loop_fs_guard,
    validate_reg7c_schema,
)
from snp_grm_sieve import (  # noqa: E402
    FourGateConfig,
    build_low_rank_snp_grm,
    fit_lmm_reml,
    run_four_gate_sieve,
)


def _load_amr_rule_module():
    path = REPO / "scripts" / "mechanism" / "amr_rule.py"
    spec = importlib.util.spec_from_file_location("amr_rule_v2_test", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


class TestReg7cStrictSchemaAndGuards(unittest.TestCase):
    def test_schema_validation_enforces_all_four_wave7c_guards(self):
        records = [
            # Valid core ORF (presence >= 0.80, minority <= 0.50).
            Reg7cFeatureRecord("core_reg_lof", "core_orf", presence_rate=0.95, carrier_freq=0.042),
            # Valid non-coding promoter.
            Reg7cFeatureRecord("prom_minus42", "promoter", presence_rate=0.98, carrier_freq=0.015),
            # Valid acquired AMR (accessory presence < 0.80 allowed for acquired_amr).
            Reg7cFeatureRecord("acquired_bl", "acquired_amr", presence_rate=0.12, carrier_freq=0.12),
            # Rejected: core ORF below 0.80 presence threshold.
            Reg7cFeatureRecord("sparse_core_orf", "core_orf", presence_rate=0.62, carrier_freq=0.05),
            # Rejected: ST131-inverted majority-oriented allele (> 0.50).
            Reg7cFeatureRecord("inverted_repressor", "core_orf", presence_rate=0.99, carrier_freq=0.968),
            # Rejected: porin compensated hypervariable-loop frameshift (no premature stop).
            Reg7cFeatureRecord(
                "porin_loop_fs",
                "porin_lof",
                presence_rate=0.97,
                carrier_freq=0.41,
                has_premature_stop=False,
                has_loop_frameshift_only=True,
            ),
            # Rejected: unaligned codon-register shifted amino-acid variant.
            Reg7cFeatureRecord(
                "shifted_pbp_aa",
                "core_orf",
                presence_rate=0.99,
                carrier_freq=0.012,
                codon_register_shifted=True,
            ),
        ]
        report = validate_reg7c_schema(records)
        self.assertEqual(CORE_PRESENCE_MIN, 0.80)
        self.assertEqual(CONSENSUS_MINORITY_MAX, 0.50)
        self.assertFalse(report.valid)
        self.assertEqual(report.admitted, ["core_reg_lof", "prom_minus42", "acquired_bl"])
        self.assertIn("sparse_core_orf", report.rejected)
        self.assertIn("inverted_repressor", report.rejected)
        self.assertIn("porin_loop_fs", report.rejected)
        self.assertIn("shifted_pbp_aa", report.rejected)
        self.assertTrue(any("below_core_presence_min" in r for r in report.rejected["sparse_core_orf"]))
        self.assertTrue(any("majority_oriented" in r for r in report.rejected["inverted_repressor"]))
        self.assertIn("porin_compensated_loop_frameshift", report.rejected["porin_loop_fs"])
        self.assertIn("codon_register_shift_artifact", report.rejected["shifted_pbp_aa"])

    def test_porin_loop_fs_guard_excludes_compensated_loop_indels(self):
        calls = [
            # Intact wild-type -> 0
            PorinCall(has_frameshift=False, has_premature_stop=False),
            # Compensated hypervariable-loop frameshift (no stop) -> 0 (EXCLUDED!)
            PorinCall(has_frameshift=True, has_premature_stop=False, indel_in_hypervariable_loop=True),
            # True premature stop inside loop -> 1 (KEPT)
            PorinCall(has_frameshift=True, has_premature_stop=True, indel_in_hypervariable_loop=True),
            # Non-loop beta-barrel frameshift -> 1 (KEPT)
            PorinCall(has_frameshift=True, has_premature_stop=False, indel_in_hypervariable_loop=False),
            # CDS absent -> 1 (KEPT)
            PorinCall(has_frameshift=False, has_premature_stop=False, cds_absent=True),
            # IS-disrupted contig break -> 1 (KEPT)
            PorinCall(has_frameshift=False, has_premature_stop=False, is_disrupted=True),
        ]
        clean = porin_loop_fs_guard(calls)
        np.testing.assert_array_equal(clean, np.array([0, 0, 1, 1, 1, 1], dtype=np.int8))

    def test_codon_register_guard_realigns_inframe_4aa_insertion(self):
        ref_seq = "M" + "ACDEFGHIKL" * 5  # len = 51
        # Insert 4 residues ("YRIN") after residue 20 -> len = 55; naive index comparison
        # would report ~30 spurious downstream missense changes.
        ins_seq = ref_seq[:20] + "YRIN" + ref_seq[20:]
        realigned, detected = codon_register_guard(
            ins_seq, ref_seq, insertion_pos_1based=21, insertion_len=4
        )
        self.assertTrue(detected)
        self.assertEqual(realigned, ref_seq)
        # Wild-type length stays untouched with detected=False.
        wt_aligned, wt_det = codon_register_guard(
            ref_seq, ref_seq, insertion_pos_1based=21, insertion_len=4
        )
        self.assertFalse(wt_det)
        self.assertEqual(wt_aligned, ref_seq)

    def test_fold_safe_consensus_orientator_and_outer_poisoning_zero_diff(self):
        rng = np.random.default_rng(7711)
        n = 160
        # Col 0: ST131-inverted core ORF (96% "1" in S, 4% "0" rare true LoF -> must flip!).
        # Col 1: Normal rare core ORF (5% "1" -> keep unflipped).
        # Col 2: Accessory ORF with 60% presence (< 0.80 -> must be dropped).
        X = np.zeros((n, 3), dtype=np.float64)
        X[:, 0] = (rng.random(n) < 0.96).astype(np.float64)
        X[:, 1] = (rng.random(n) < 0.06).astype(np.float64)
        X[:, 2] = (rng.random(n) < 0.15).astype(np.float64)
        X[:64, 2] = np.nan  # 60% present overall
        y_susc = rng.random(n) < 0.70

        train_mask = np.zeros(n, dtype=bool)
        train_mask[:120] = True
        test_mask = ~train_mask

        ori_a = FoldSafeConsensusOrientator(core_presence_min=0.80, minority_freq_max=0.50)
        ori_a.fit(X[train_mask], y_train_susceptible=y_susc[train_mask])
        self.assertTrue(bool(ori_a.flipped_[0]))
        self.assertFalse(bool(ori_a.flipped_[1]))
        self.assertEqual(ori_a.kept_mask_.tolist(), [True, True, False])
        self.assertLessEqual(float(ori_a.train_oriented_freq_[0]), 0.50)
        self.assertLessEqual(float(ori_a.train_oriented_freq_[1]), 0.50)

        Z_train_a = ori_a.transform(X[train_mask])
        Z_test_a = ori_a.transform(X[test_mask])
        fp_a = ori_a.state_fingerprint()

        # Gate 4 Outer-Label & Outer-Feature Poisoning Proof (+999.0 on test slice):
        X_poison = X.copy()
        X_poison[test_mask] = 999.0
        y_poison = y_susc.copy()
        y_poison[test_mask] = ~y_poison[test_mask]

        ori_b = FoldSafeConsensusOrientator(core_presence_min=0.80, minority_freq_max=0.50)
        ori_b.fit(X_poison[train_mask], y_train_susceptible=y_poison[train_mask])
        fp_b = ori_b.state_fingerprint()
        self.assertEqual(fp_a, fp_b)

        # Transforming clean test features with poisoned-outer model must be bit-for-bit identical.
        Z_train_b = ori_b.transform(X[train_mask])
        Z_test_b = ori_b.transform(X[test_mask])
        self.assertEqual(float(np.max(np.abs(Z_train_a - Z_train_b))), 0.0)
        self.assertEqual(float(np.max(np.abs(Z_test_a - Z_test_b))), 0.0)

    def test_orientator_preserves_susceptible_anchor_on_high_resistance_cohort(self):
        # 60% resistant cohort (40 S, 60 R):
        # Col 0: True causal allele (2.5% in S, 95% in R -> 58% overall). MUST NOT flip!
        # Col 1: Reference-inverted allele (90% in S, 5% in R -> 39% overall). MUST flip!
        y_susc = np.array([True] * 40 + [False] * 60, dtype=bool)
        col0 = np.array([1.0] * 1 + [0.0] * 39 + [1.0] * 57 + [0.0] * 3, dtype=np.float64)
        col1 = np.array([1.0] * 36 + [0.0] * 4 + [1.0] * 3 + [0.0] * 57, dtype=np.float64)
        X = np.column_stack([col0, col1])

        ori = FoldSafeConsensusOrientator(core_presence_min=0.80, minority_freq_max=0.50)
        ori.fit(X, y_train_susceptible=y_susc)
        self.assertFalse(bool(ori.flipped_[0]))
        self.assertTrue(bool(ori.flipped_[1]))
        Z = ori.transform(X)
        # In both columns, resistant carriers are now encoded as 1 and susceptible WT as 0.
        self.assertAlmostEqual(float(Z[:40, 0].mean()), 0.025, places=6)
        self.assertAlmostEqual(float(Z[40:, 0].mean()), 0.95, places=6)
        self.assertAlmostEqual(float(Z[:40, 1].mean()), 0.10, places=6)
        self.assertAlmostEqual(float(Z[40:, 1].mean()), 0.95, places=6)


class TestFourGateSnpGrmSieve(unittest.TestCase):
    def _synthetic_clonal_cohort(self, seed: int, include_true_causal: bool):
        rng = np.random.default_rng(seed)
        n_clades = 12
        per_clade = 24
        n = n_clades * per_clade  # 288 synthetic isolates
        clades = np.repeat(np.arange(n_clades), per_clade)
        studies = rng.integers(0, 6, size=n)

        # Build strong clonal chromosomal SNP background (300 SNPs) driven by clade ancestry.
        clade_profiles = rng.binomial(1, 0.35, size=(n_clades, 300)).astype(np.float64)
        G_bg = clade_profiles[clades].copy()
        # Add 4% within-clade mutation noise.
        noise_flip = rng.random(G_bg.shape) < 0.04
        G_bg = np.where(noise_flip, 1.0 - G_bg, G_bg)

        # Strong clonal heritability on phenotype (clade means spanning [-1.8, +1.8] wells).
        clade_effects = rng.normal(0.0, 1.2, size=n_clades)
        study_effects = rng.normal(0.0, 0.25, size=6)
        y = clade_effects[clades] + study_effects[studies] + rng.normal(0.0, 0.45, size=n)

        # 30 candidate features:
        # - cols 0..14: pure clade-confounded neutral variants (carry strong OLS association
        #   with phenotype due to clade structure, ZERO within-clade causal effect!)
        # - cols 15..29: random sparse neutral variants across clades (0 causal effect)
        X_cand = np.zeros((n, 30), dtype=np.float64)
        for j in range(15):
            active_clades = rng.choice(n_clades, size=3, replace=False)
            in_clade = np.isin(clades, active_clades)
            X_cand[:, j] = (in_clade & (rng.random(n) < 0.85)).astype(np.float64)
        for j in range(15, 30):
            X_cand[:, j] = (rng.random(n) < 0.12).astype(np.float64)

        # Optional planted convergent true regulatory locus at col 0 (present across 8 clades & all studies).
        if include_true_causal:
            causal = np.zeros(n, dtype=np.float64)
            for c in range(8):
                idx = np.flatnonzero(clades == c)
                picks = rng.choice(idx, size=4, replace=False)
                causal[picks] = 1.0
            X_cand[:, 0] = causal
            y = y + 1.45 * causal

        # Disjoint neutral synonymous negative control panel (20 loci).
        X_neg = np.zeros((n, 20), dtype=np.float64)
        for j in range(10):
            active_clades = rng.choice(n_clades, size=2, replace=False)
            X_neg[:, j] = (np.isin(clades, active_clades) & (rng.random(n) < 0.80)).astype(np.float64)
        for j in range(10, 20):
            X_neg[:, j] = (rng.random(n) < 0.10).astype(np.float64)

        return X_cand, y, clades, studies, G_bg, X_neg

    def test_four_gate_snp_grm_sieve_zero_fps_on_clonal_null_fixture(self):
        X_cand, y, clades, studies, G_bg, X_neg = self._synthetic_clonal_cohort(
            seed=20261217, include_true_causal=False
        )
        cfg = FourGateConfig(n_permutations=25, seed=9001, max_grm_rank=100)
        res = run_four_gate_sieve(
            X_cand, y, clades, studies, G_bg, X_neg_ctrl=X_neg, config=cfg
        )
        # SNP-GRM must detect strong clonal heritability (h2 > 0.5) and yield ZERO FPs!
        self.assertGreater(res.h2, 0.50)
        self.assertEqual(res.gate123_hits, [])
        self.assertEqual(res.gate1234_hits, [])
        self.assertEqual(res.neg_ctrl_gate123_fps, 0)
        self.assertTrue(res.gate4_passed)
        # Calibrated null lambda_GC must not blow up like unadjusted clonal OLS.
        self.assertLess(res.lambda_gc, 2.0)

    def test_four_gate_snp_grm_sieve_recovers_convergent_causal_locus_with_zero_negctrl_fps(self):
        X_cand, y, clades, studies, G_bg, X_neg = self._synthetic_clonal_cohort(
            seed=20261218, include_true_causal=True
        )
        cfg = FourGateConfig(n_permutations=25, seed=9002, max_grm_rank=100)
        res = run_four_gate_sieve(
            X_cand, y, clades, studies, G_bg, X_neg_ctrl=X_neg, config=cfg
        )
        self.assertIn(0, res.gate1234_hits)
        self.assertEqual(res.gate1234_hits, [0])
        self.assertEqual(res.neg_ctrl_gate123_fps, 0)
        self.assertTrue(res.gate4_passed)
        self.assertIsNotNone(res.emp_fdr)
        self.assertLessEqual(res.emp_fdr, 0.05)

    def test_low_rank_snp_grm_reml_unit_trace_and_finite(self):
        rng = np.random.default_rng(1234)
        G = rng.binomial(1, 0.3, size=(60, 80)).astype(np.float64)
        U, s2 = build_low_rank_snp_grm(G, max_rank=40)
        self.assertAlmostEqual(float(s2.sum()) / 60.0, 1.0, places=10)
        y = rng.normal(0.0, 1.0, size=60)
        null_fit = fit_lmm_reml(y, U, s2)
        self.assertTrue(np.isfinite(null_fit.delta) and null_fit.delta > 0.0)
        self.assertTrue(0.0 <= null_fit.h2 <= 1.0)


class TestPythonCatalogV2OptIn(unittest.TestCase):
    def test_amr_rule_catalog_v2_catches_all_seven_wave8e_gaps_and_preserves_rev14_default(self):
        amr_rule = _load_amr_rule_module()

        # Synthetic hits matching AMRFinderPlus class/subclass tokens for all 7 Wave 8E pairs.
        hits = {
            "fusA_L461K": [{"group": "fusA_L461K", "class": "FUSIDIC_ACID", "subclass": "FUSIDIC_ACID"}],
            "fusA_L461S": [{"group": "fusA_L461S", "class": "FUSIDIC_ACID", "subclass": "FUSIDIC_ACID"}],
            "fusA_H457Y": [{"group": "fusA_H457Y", "class": "FUSIDIC_ACID", "subclass": "FUSIDIC_ACID"}],
            "aac(3)-IId": [{"group": "aac(3)-IId", "class": "AMINOGLYCOSIDE", "subclass": "GENTAMICIN"}],
            "pbp2x_I371T": [{"group": "pbp2x_I371T", "class": "BETA-LACTAM", "subclass": "BETA-LACTAM"}],
            "pbp2x_N605T": [{"group": "pbp2x_N605T", "class": "BETA-LACTAM", "subclass": "BETA-LACTAM"}],
        }
        rules = {
            "fusidic_acid": [["C:FUSIDIC ACID", "S:FUSIDIC ACID"]],
            "tobramycin": [["S:TOBRAMYCIN"]],
            "cefuroxime": [["S:CEFUROXIME"]],
            "meropenem": [["S:MEROPENEM"]],
        }
        # 1. Default rev14 (catalog_v2=False) misses all 7 cases; catalog_v2=True catches all 7.
        for sym in ("fusA_L461K", "fusA_L461S", "fusA_H457Y"):
            met_def, used_def = amr_rule.explain(
                rules["fusidic_acid"],
                hits[sym],
                species_slug="staphylococcus_aureus",
                drug="fusidic_acid",
            )
            self.assertFalse(met_def)
            self.assertEqual(used_def, [])

            met_v2, used_v2 = amr_rule.explain(
                rules["fusidic_acid"],
                hits[sym],
                catalog_v2=True,
                species_slug="staphylococcus_aureus",
                drug="fusidic_acid",
            )
            self.assertTrue(met_v2)
            self.assertEqual(used_v2, [sym])

        # 2. aac(3)-IId -> tobramycin in E. coli ONLY (not wrong species).
        met_def, _ = amr_rule.explain(
            rules["tobramycin"],
            hits["aac(3)-IId"],
            species_slug="escherichia_coli",
            drug="tobramycin",
        )
        self.assertFalse(met_def)
        met_v2, used_v2 = amr_rule.explain(
            rules["tobramycin"],
            hits["aac(3)-IId"],
            catalog_v2=True,
            species_slug="escherichia_coli",
            drug="tobramycin",
        )
        self.assertTrue(met_v2)
        self.assertEqual(used_v2, ["aac(3)-IId"])

        met_wrong_sp, _ = amr_rule.explain(
            rules["tobramycin"],
            hits["aac(3)-IId"],
            catalog_v2=True,
            species_slug="klebsiella_pneumoniae",
            drug="tobramycin",
        )
        self.assertFalse(met_wrong_sp)

        # 3. pbp2x_I371T -> cefuroxime & meropenem in S. pneumoniae.
        for abx in ("cefuroxime", "meropenem"):
            met_def, _ = amr_rule.explain(
                rules[abx],
                hits["pbp2x_I371T"],
                species_slug="streptococcus_pneumoniae",
                drug=abx,
            )
            self.assertFalse(met_def)
            met_v2, used_v2 = amr_rule.explain(
                rules[abx],
                hits["pbp2x_I371T"],
                catalog_v2=True,
                species_slug="streptococcus_pneumoniae",
                drug=abx,
            )
            self.assertTrue(met_v2)
            self.assertEqual(used_v2, ["pbp2x_I371T"])

        # 4. pbp2x_N605T -> cefuroxime ONLY (meropenem excluded by Wave 8E Gate 4).
        met_cef, used_cef = amr_rule.explain(
            rules["cefuroxime"],
            hits["pbp2x_N605T"],
            catalog_v2=True,
            species_slug="streptococcus_pneumoniae",
            drug="cefuroxime",
        )
        self.assertTrue(met_cef)
        self.assertEqual(used_cef, ["pbp2x_N605T"])
        met_mer, _ = amr_rule.explain(
            rules["meropenem"],
            hits["pbp2x_N605T"],
            catalog_v2=True,
            species_slug="streptococcus_pneumoniae",
            drug="meropenem",
        )
        self.assertFalse(met_mer)


if __name__ == "__main__":
    unittest.main()
