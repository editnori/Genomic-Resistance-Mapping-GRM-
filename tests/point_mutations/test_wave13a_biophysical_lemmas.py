"""Unit, mechanistic, statistical gate, and 5-fold invariance tests for Wave 13A Track 1
(`scripts/point-mutations/biophysical_lemmas.py`).

All locus names, structural profiles, PLM delta-LLR tables, and isolate cohorts
are purely synthetic and built at run time; no real genome, gene, variant, or
residue coordinate is referenced.
"""

from __future__ import annotations

import copy
import json
import tempfile
import unittest
from pathlib import Path
from typing import Any

import numpy as np

from tests.point_mutations.common import (
    load_module,
    synthetic_change,
    synthetic_locus,
)


BL = load_module("biophysical_lemmas")


def _build_synthetic_sidecar(target_genes: list[str], n_residues: int = 80) -> dict[str, Any]:
    """Build deterministic wild-type 3D structural profiles for synthetic loci.

    - Positions 10..19: exposed active-site pocket (`ligand_dist` ~ 2.5..4.5, `rsa` ~ 0.55)
    - Positions 40..49: deeply buried core (`ligand_dist` ~ 20..25, `rsa` ~ 0.03, high packing)
    - All other positions: distant exposed surface (`ligand_dist` ~ 26..34, `rsa` ~ 0.70)
    """
    genes_doc: dict[str, Any] = {}
    for gi, gene in enumerate(target_genes):
        residues: dict[str, dict[str, float]] = {}
        coords: dict[str, list[float]] = {}
        for pos in range(1, n_residues + 1):
            if 10 <= pos <= 19:
                d_lig = 2.5 + 0.2 * float(pos - 10)
                rsa = 0.55
                cd = 12.0
                plddt = 94.0
                xyz = [float(pos - 15), 1.0 + 0.1 * gi, 0.5]
            elif 40 <= pos <= 49:
                d_lig = 21.0 + 0.4 * float(pos - 40)
                rsa = 0.03
                cd = 24.0
                plddt = 96.0
                xyz = [22.0 + float(pos - 45), -14.0, -8.0]
            else:
                d_lig = 26.0 + 0.1 * float(pos)
                rsa = 0.70
                cd = 6.0
                plddt = 82.0
                xyz = [35.0 + float(pos), 18.0, 12.0]
            residues[str(pos)] = {
                "ligand_dist": round(d_lig, 4),
                "rsa": round(rsa, 4),
                "contact_density": round(cd, 4),
                "plddt": round(plddt, 4),
            }
            coords[str(pos)] = [round(v, 4) for v in xyz]
        genes_doc[gene] = {"residues": residues, "coords": coords}
    return {
        "format": "grm-rep-structure-3d-v1",
        "genes": genes_doc,
    }


class BiophysicalLemmaEncoderTests(unittest.TestCase):
    def test_physicochemical_tables_and_blosum62_symmetry(self):
        aas = BL.STANDARD_AMINO_ACIDS
        self.assertEqual(len(aas), 20)
        for table in (BL.AA_VOLUME, BL.AA_HYDROPATHY, BL.AA_CHARGE, BL.AA_HBOND_CAP, BL.AA_AROMATIC):
            self.assertEqual(set(table.keys()), set(aas))
            for val in table.values():
                self.assertTrue(np.isfinite(val))

        # H-bond capacity stays in [0, 3], aromaticity in {0, 1}.
        for aa in aas:
            self.assertGreaterEqual(BL.AA_HBOND_CAP[aa], 0.0)
            self.assertLessEqual(BL.AA_HBOND_CAP[aa], 3.0)
            self.assertIn(BL.AA_AROMATIC[aa], (0.0, 1.0))

        # Full symmetric substitution matrix across all 400 pairs.
        self.assertEqual(len(BL.BLOSUM_62), 400)
        for a in aas:
            self.assertGreater(BL.blosum62_score(a, a), 0.0)
            for b in aas:
                self.assertEqual(BL.blosum62_score(a, b), BL.blosum62_score(b, a))
        self.assertEqual(BL.blosum62_score("W", "W"), 11.0)
        self.assertEqual(BL.blosum62_score("G", "W"), -2.0)
        self.assertEqual(BL.blosum62_score("D", "L"), -4.0)
        self.assertEqual(BL.blosum62_score("?", "A"), 0.0)

    def test_lipschitz_boundedness_under_extreme_inputs_and_aggregations(self):
        loc_a = synthetic_locus(1)
        extreme_profiles = {
            loc_a: {
                10: {"ligand_dist": -500.0, "rsa": -5.0, "contact_density": 1e9, "plddt": 5000.0},
                11: {"ligand_dist": 1e9, "rsa": 99.0, "contact_density": -100.0, "plddt": -50.0},
                12: {"ligand_dist": 0.0, "rsa": 1.0, "contact_density": 1e12, "plddt": 100.0},
            }
        }
        extreme_esm2 = {loc_a: {(10, "W"): -1e12, (11, "D"): 1e12, (12, "P"): -1e9}}
        extreme_saprot = {loc_a: {(10, "W"): 1e12, (11, "D"): -1e12, (12, "P"): -1e9}}

        isolates = [
            [
                {"gene": loc_a, "change": synthetic_change("ext_a", 10), "pos": 10, "ref": "G", "alt": "W", "kind": "missense"},
                {"gene": loc_a, "change": synthetic_change("ext_b", 11), "pos": 11, "ref": "R", "alt": "D", "kind": "missense"},
                {"gene": loc_a, "change": synthetic_change("ext_c", 12), "pos": 12, "ref": "F", "alt": "P", "kind": "missense"},
                {"gene": loc_a, "change": synthetic_change("ext_d", 10), "pos": 10, "ref": "Q", "alt": "A", "kind": "missense"},
                {"gene": loc_a, "change": synthetic_change("lof_x", 12), "pos": 12, "kind": "nonsense"},
            ],
            [],
        ]
        for agg in ("max", "clipped_sum"):
            enc = BL.LeanBiophysicalLemmaEncoder(
                [loc_a],
                extreme_profiles,
                esm2_dllr_table=extreme_esm2,
                saprot_dllr_table=extreme_saprot,
                aggregation=agg,
                standardize=False,
            )
            X = enc.fit_transform(isolates)
            self.assertEqual(X.shape, (2, 18))
            self.assertTrue(bool(np.all(np.isfinite(X))))
            for col_i in range(18):
                if col_i in BL.SIGNED_LEMMA_INDICES:
                    self.assertTrue(bool(np.all(X[:, col_i] >= -1.0)))
                    self.assertTrue(bool(np.all(X[:, col_i] <= 1.0)))
                else:
                    self.assertTrue(bool(np.all(X[:, col_i] >= 0.0)))
                    self.assertTrue(bool(np.all(X[:, col_i] <= 1.0)))
            np.testing.assert_array_equal(X[1], np.zeros(18, dtype=np.float64))

        # Geometry-only mode (no PLM tables supplied) produces finite values and zero PLM-only lemmas.
        enc_geom = BL.LeanBiophysicalLemmaEncoder(
            [loc_a],
            extreme_profiles,
            standardize=False,
        )
        X_geom = enc_geom.fit_transform(isolates)
        names = list(enc_geom.feature_names_)
        self.assertTrue(bool(np.all(np.isfinite(X_geom))))
        for plm_only in (
            "lemma:active_site_saprot_escape",
            "lemma:buried_esm2_lof",
            "lemma:packing_esm2_destab",
            "lemma:rigid_pocket_saprot",
            "lemma:pocket_vs_fold_quotient",
        ):
            self.assertEqual(X_geom[0, names.index(plm_only)], 0.0)

    def test_mechanistic_separation_active_site_clash_vs_buried_charge_and_plm(self):
        loc_a = synthetic_locus(1)
        sidecar = _build_synthetic_sidecar([loc_a])
        esm2_tbl = {
            loc_a: {
                (12, "W"): -0.5,
                (44, "D"): -8.5,
            }
        }
        saprot_tbl = {
            loc_a: {
                (12, "W"): -7.5,
                (44, "D"): -1.0,
            }
        }
        isolates = [
            # Row 0: active-site bulky steric clash (G -> W at exposed pocket pos 12).
            [{"gene": loc_a, "change": synthetic_change("clash", 12), "pos": 12, "wt": "G", "mut": "W", "kind": "missense"}],
            # Row 1: buried core hydrophobic-to-charged substitution (L -> D at buried pos 44).
            [{"gene": loc_a, "change": synthetic_change("buried", 44), "pos": 44, "wt": "L", "mut": "D", "kind": "missense"}],
            # Row 2: truncating LoF variant at surface pos 60.
            [{"gene": loc_a, "change": synthetic_change("trunc", 60), "pos": 60, "kind": "frameshift"}],
            # Row 3: synonymous variant at pocket pos 12 (strictly excluded -> all zeros).
            [{"gene": loc_a, "change": synthetic_change("syn", 12), "pos": 12, "wt": "G", "mut": "G", "kind": "synonymous"}],
        ]
        enc = BL.LeanBiophysicalLemmaEncoder(
            [loc_a],
            sidecar,
            esm2_dllr_table=esm2_tbl,
            saprot_dllr_table=saprot_tbl,
            standardize=False,
        )
        X = enc.fit_transform(isolates)
        names = list(enc.feature_names_)
        idx = {nm: i for i, nm in enumerate(names)}

        # Active-site steric clash lights up steric clash, exposed pocket escape, and positive pocket_vs_fold_quotient.
        self.assertGreater(X[0, idx["lemma:active_site_steric_clash"]], 0.55)
        self.assertGreater(X[0, idx["lemma:exposed_pocket_escape"]], 0.25)
        self.assertGreater(X[0, idx["lemma:active_site_saprot_escape"]], 0.50)
        self.assertGreater(X[0, idx["lemma:pocket_vs_fold_quotient"]], 0.40)
        self.assertLess(X[0, idx["lemma:buried_charge_intro"]], 0.01)

        # Buried hydrophobic-to-charged lights up buried core hydro/vol, buried charge intro, buried esm2 LoF, unified LoF.
        self.assertGreater(X[1, idx["lemma:buried_core_hydro_vol"]], 0.65)
        self.assertGreater(X[1, idx["lemma:buried_charge_intro"]], 0.90)
        self.assertGreater(X[1, idx["lemma:buried_esm2_lof"]], 0.85)
        self.assertGreater(X[1, idx["lemma:packing_esm2_destab"]], 0.70)
        self.assertGreater(X[1, idx["lemma:unified_lof_envelope"]], 0.85)
        # Active-site lemmas remain near zero for deeply buried core residue far from ligand.
        self.assertLess(X[1, idx["lemma:active_site_steric_clash"]], 0.05)
        self.assertLess(X[1, idx["lemma:exposed_pocket_escape"]], 0.01)

        # Truncating LoF hits unified_lof_envelope == 1.0 directly.
        self.assertEqual(X[2, idx["lemma:unified_lof_envelope"]], 1.0)

        # Synonymous mutation yields exact zero vector.
        np.testing.assert_array_equal(X[3], np.zeros(18, dtype=np.float64))

    def test_structure_sidecar_json_and_per_gene_mode_parity(self):
        loc_a = synthetic_locus(1)
        loc_b = synthetic_locus(2)
        sidecar = _build_synthetic_sidecar([loc_a, loc_b])
        isolates = [
            [{"gene": loc_a, "pos": 12, "ref": "A", "alt": "W", "kind": "missense"}],
            [{"gene": loc_b, "pos": 44, "ref": "I", "alt": "E", "kind": "missense"}],
            [],
        ]
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "sidecar.json"
            p.write_text(json.dumps(sidecar), encoding="utf-8")
            enc_file = BL.LeanBiophysicalLemmaEncoder([loc_a, loc_b], p, standardize=True).fit(isolates)
            enc_doc = BL.LeanBiophysicalLemmaEncoder([loc_a, loc_b], sidecar, standardize=True).fit(isolates)
            self.assertEqual(enc_file.state_fingerprint(), enc_doc.state_fingerprint())
            np.testing.assert_array_equal(enc_file.transform(isolates), enc_doc.transform(isolates))

        enc_pg = BL.LeanBiophysicalLemmaEncoder([loc_a, loc_b], sidecar, per_gene=True, standardize=False)
        X_pg = enc_pg.fit_transform(isolates)
        self.assertEqual(X_pg.shape, (3, 36))
        self.assertEqual(X_pg[0, :18].max() > 0.0, True)
        np.testing.assert_array_equal(X_pg[0, 18:], np.zeros(18, dtype=np.float64))
        np.testing.assert_array_equal(X_pg[1, :18], np.zeros(18, dtype=np.float64))
        self.assertEqual(X_pg[1, 18:].max() > 0.0, True)

    def test_clean_nonsyn_gene_encoder_strictly_ignores_synonymous_variants(self):
        loc_a = synthetic_locus(1)
        loc_b = synthetic_locus(2)
        isolates = [
            # 25 synonymous variants + 1 silent ref==alt -> must all be ignored.
            [
                {"gene": loc_a, "change": synthetic_change("syn", k), "pos": k, "kind": "synonymous"}
                for k in range(1, 26)
            ]
            + [{"gene": loc_b, "pos": 10, "ref": "V", "alt": "V"}],
            # 2 distinct missense in loc_a, 0 LoF.
            [
                {"gene": loc_a, "change": synthetic_change("mis", 12), "pos": 12, "ref": "A", "alt": "V", "kind": "missense"},
                {"gene": loc_a, "change": synthetic_change("mis", 15), "pos": 15, "ref": "G", "alt": "D", "kind": "missense"},
            ],
            # 1 truncating nonsense in loc_b.
            [
                {"gene": loc_b, "change": synthetic_change("stop", 22), "pos": 22, "ref": "Q", "alt": "*", "kind": "nonsense"},
            ],
            [],
        ]
        enc = BL.CleanNonSynGeneEncoder([loc_a, loc_b], include_counts=True, standardize=False)
        X = enc.fit_transform(isolates)
        names = list(enc.feature_names_)
        idx = {nm: i for i, nm in enumerate(names)}

        # Synonymous-only isolate equals wild-type isolate identically.
        np.testing.assert_array_equal(X[0], X[3])
        np.testing.assert_array_equal(X[0], np.zeros(len(names), dtype=np.float64))

        # Missense-only isolate lights up has_nonsyn and nonsyn_count, NOT has_lof_trunc.
        self.assertEqual(X[1, idx[f"clean_nonsyn:{loc_a}:has_nonsyn"]], 1.0)
        self.assertEqual(X[1, idx[f"clean_nonsyn:{loc_a}:has_lof_trunc"]], 0.0)
        self.assertEqual(X[1, idx[f"clean_nonsyn:{loc_a}:nonsyn_count"]], 2.0)
        self.assertEqual(X[1, idx[f"clean_nonsyn:{loc_a}:lof_trunc_count"]], 0.0)

        # Truncating isolate lights up both has_nonsyn and has_lof_trunc.
        self.assertEqual(X[2, idx[f"clean_nonsyn:{loc_b}:has_nonsyn"]], 1.0)
        self.assertEqual(X[2, idx[f"clean_nonsyn:{loc_b}:has_lof_trunc"]], 1.0)
        self.assertEqual(X[2, idx[f"clean_nonsyn:{loc_b}:nonsyn_count"]], 1.0)
        self.assertEqual(X[2, idx[f"clean_nonsyn:{loc_b}:lof_trunc_count"]], 1.0)

    def test_matched_negative_controls_permute_coords_and_permute_rows(self):
        loc_a = synthetic_locus(1)
        sidecar = _build_synthetic_sidecar([loc_a], n_residues=80)
        isolates = [
            [{"gene": loc_a, "pos": 10 + i, "ref": "G", "alt": "W", "kind": "missense"}]
            for i in range(10)
        ] + [
            [{"gene": loc_a, "pos": 40 + i, "ref": "L", "alt": "D", "kind": "missense"}]
            for i in range(10)
        ]

        enc_clean = BL.CleanNonSynGeneEncoder([loc_a], standardize=False).fit(isolates)
        X_clean = enc_clean.transform(isolates)
        # Every isolate carries exactly 1 non-synonymous mutation.
        self.assertTrue(bool(np.all(X_clean[:, 0] == 1.0)))
        self.assertTrue(bool(np.all(X_clean[:, 2] == 1.0)))

        # Coordinate-permuted control shuffles structural context deterministically.
        enc_real = BL.LeanBiophysicalLemmaEncoder([loc_a], sidecar, standardize=False).fit(isolates)
        enc_perm_a = BL.LeanBiophysicalLemmaEncoder([loc_a], sidecar, standardize=False, permute_coords_seed=17).fit(isolates)
        enc_perm_b = BL.LeanBiophysicalLemmaEncoder([loc_a], sidecar, standardize=False, permute_coords_seed=17).fit(isolates)
        X_real = enc_real.transform(isolates)
        X_perm_a = enc_perm_a.transform(isolates)
        X_perm_b = enc_perm_b.transform(isolates)

        np.testing.assert_array_equal(X_perm_a, X_perm_b)
        self.assertEqual(enc_perm_a.state_fingerprint(), enc_perm_b.state_fingerprint())
        self.assertGreater(float(np.max(np.abs(X_real - X_perm_a))), 0.25)

        # Row-permuted control permutes training rows strictly inside fit and preserves column moments.
        enc_rows = BL.LeanBiophysicalLemmaEncoder([loc_a], sidecar, standardize=True, permute_rows_seed=23)
        X_tr_perm = enc_rows.fit_transform(isolates)
        enc_unperm = BL.LeanBiophysicalLemmaEncoder([loc_a], sidecar, standardize=True)
        X_tr_orig = enc_unperm.fit_transform(isolates)

        self.assertGreater(float(np.max(np.abs(X_tr_perm - X_tr_orig))), 0.1)
        np.testing.assert_allclose(np.mean(X_tr_perm, axis=0), np.mean(X_tr_orig, axis=0), atol=1e-12)
        np.testing.assert_allclose(np.std(X_tr_perm, axis=0), np.std(X_tr_orig, axis=0), atol=1e-12)

        # Unseen test rows are transformed in original row order (not permuted).
        test_isos = [
            [{"gene": loc_a, "pos": 12, "ref": "G", "alt": "W", "kind": "missense"}],
            [{"gene": loc_a, "pos": 44, "ref": "L", "alt": "D", "kind": "missense"}],
        ]
        np.testing.assert_allclose(enc_rows.transform(test_isos), enc_unperm.transform(test_isos), atol=1e-12)


class StatisticalGatesAndInvarianceTests(unittest.TestCase):
    def test_compute_domain_auc_invariant_vs_shifted(self):
        rng = np.random.default_rng(20261219)
        X_tr_inv = rng.normal(0.0, 1.0, size=(120, 12))
        X_te_inv = rng.normal(0.0, 1.0, size=(120, 12))
        auc_inv = BL.compute_domain_auc(X_tr_inv, X_te_inv, l2_reg=2.0, n_splits=5, seed=42)
        self.assertGreaterEqual(auc_inv, 0.38)
        self.assertLessEqual(auc_inv, 0.62)

        # Constant features must yield exact 0.50.
        auc_const = BL.compute_domain_auc(np.zeros((40, 6)), np.zeros((40, 6)), l2_reg=1.0, n_splits=5, seed=42)
        self.assertAlmostEqual(auc_const, 0.50, places=12)

        # Strongly shifted covariate distribution must yield Domain-AUC > 0.90.
        X_te_shift = X_te_inv.copy()
        X_te_shift[:, 0] += 1.6
        X_te_shift[:, 1] -= 1.4
        auc_shift = BL.compute_domain_auc(X_tr_inv, X_te_shift, l2_reg=1.0, n_splits=5, seed=42)
        self.assertGreater(auc_shift, 0.90)

    def test_select_short_basis_lemmas_recovers_planted_causal_subset(self):
        rng = np.random.default_rng(20261220)
        n = 180
        d = 18
        X = rng.normal(0.0, 1.0, size=(n, d))
        causal = (2, 7, 11, 15)
        signal = 1.8 * X[:, 2] - 1.6 * X[:, 7] + 1.5 * X[:, 11] - 1.4 * X[:, 15]
        inner_folds = np.repeat(np.arange(3, dtype=np.int64), n // 3)

        # Continuous target.
        y_cont = signal + rng.normal(0.0, 0.5, size=n)
        res_cont = BL.select_short_basis_lemmas(X, y_cont, inner_folds, candidate_ks=(4, 8, 12, 18), l2_reg=1.0)
        self.assertEqual(res_cont["best_k"], 4)
        self.assertEqual(res_cont["selected_indices"], causal)
        self.assertGreater(res_cont["inner_scores"][4], res_cont["inner_scores"][18])

        # Binary target.
        probs = 1.0 / (1.0 + np.exp(-signal))
        y_bin = (rng.random(n) < probs).astype(np.float64)
        res_bin = BL.select_short_basis_lemmas(X, y_bin, inner_folds, candidate_ks=(4, 8, 12, 18), l2_reg=1.0)
        self.assertEqual(res_bin["best_k"], 4)
        self.assertEqual(res_bin["selected_indices"], causal)
        self.assertGreater(res_bin["inner_scores"][4], res_bin["inner_scores"][18])

    def test_gate_k1_passes_planted_signal_with_control_orthogonalization(self):
        rng = np.random.default_rng(20261221)
        n_e = 140
        n_g = 140
        p = 18
        clusters_g = np.repeat(np.arange(20, dtype=np.int64), n_g // 20)

        # Confounding control features (e.g. baseline gene presence / lineage PCs).
        C_e = rng.normal(0.0, 1.0, size=(n_e, 4))
        C_g = rng.normal(0.0, 1.0, size=(n_g, 4))

        # Candidate lemmas: column 0 is purely confounded by C; columns 3 and 9 carry true orthogonal signal.
        X_e = rng.normal(0.0, 1.0, size=(n_e, p))
        X_g = rng.normal(0.0, 1.0, size=(n_g, p))
        X_e[:, 0] = 1.5 * C_e[:, 0] + rng.normal(0.0, 0.3, size=n_e)
        X_g[:, 0] = 1.5 * C_g[:, 0] + rng.normal(0.0, 0.3, size=n_g)

        r_e = 1.2 * C_e[:, 0] + 0.9 * X_e[:, 3] - 0.8 * X_e[:, 9] + rng.normal(0.0, 0.7, size=n_e)
        r_g = 1.2 * C_g[:, 0] + 0.9 * X_g[:, 3] - 0.8 * X_g[:, 9] + rng.normal(0.0, 0.7, size=n_g)

        out = BL.evaluate_gate_k1_residual_signal(
            X_e,
            r_e,
            X_g,
            r_g,
            clusters_g,
            X_ctrl_explore=C_e,
            X_ctrl_gate=C_g,
            n_boot=500,
            seed=42,
        )
        self.assertTrue(out["passed"])
        self.assertTrue(out["omnibus"]["passed"])
        self.assertTrue(out["omnibus"]["sign_agree"])
        self.assertLess(out["omnibus"]["q_value"], 0.05)
        self.assertEqual(out["n_ctrl_pcs"], 4)

        # True orthogonal lemmas 3 and 9 pass with q < 0.05 and matching signs.
        for j in (3, 9):
            row = out["per_lemma"][j]
            self.assertTrue(row["sign_agree"])
            self.assertLess(row["q_value"], 0.05)
            self.assertTrue(row["passed"])

        # Confounded-only column 0 loses its spurious correlation after control orthogonalization.
        self.assertGreater(out["per_lemma"][0]["q_value"], 0.05)

    def test_gate_k1_fails_pure_null_and_rejects_sign_mismatch(self):
        rng = np.random.default_rng(20261222)
        n_e = 120
        n_g = 120
        p = 18
        clusters_g = np.repeat(np.arange(20, dtype=np.int64), n_g // 20)

        X_e = rng.normal(0.0, 1.0, size=(n_e, p))
        X_g = rng.normal(0.0, 1.0, size=(n_g, p))
        r_e = rng.normal(0.0, 1.0, size=n_e)
        r_g = rng.normal(0.0, 1.0, size=n_g)

        out_null = BL.evaluate_gate_k1_residual_signal(
            X_e, r_e, X_g, r_g, clusters_g, n_boot=500, seed=42
        )
        self.assertFalse(out_null["passed"])
        self.assertGreater(out_null["omnibus"]["q_value"], 0.2)
        self.assertGreater(out_null["min_lemma_q_value"], 0.2)

        # Sign-flipped signal between F0-Explore and F0-Gate must fail Gate K1 despite low p-value.
        r_e_pos = 1.2 * X_e[:, 0] + rng.normal(0.0, 0.4, size=n_e)
        r_g_neg = -1.2 * X_g[:, 0] + rng.normal(0.0, 0.4, size=n_g)
        out_flip = BL.evaluate_gate_k1_residual_signal(
            X_e[:, :1], r_e_pos, X_g[:, :1], r_g_neg, clusters_g, n_boot=500, seed=42
        )
        self.assertFalse(out_flip["omnibus"]["sign_agree"])
        self.assertFalse(out_flip["omnibus"]["passed"])
        self.assertFalse(out_flip["per_lemma"][0]["sign_agree"])
        self.assertFalse(out_flip["passed"])

    def test_five_fold_grouped_outer_label_perturbation_invariance_zero_diff(self):
        """Verify 5/5 grouped-fold outer-label and outer-variant perturbation invariance (max_abs_diff == 0.0)."""
        rng = np.random.default_rng(20261223)
        loc_a = synthetic_locus(1)
        loc_b = synthetic_locus(2)
        target_genes = [loc_a, loc_b]
        sidecar = _build_synthetic_sidecar(target_genes, n_residues=80)

        # 5 outer grouped clades x 3 sub-clades x 8 isolates = 120 isolates total.
        n_outer = 5
        sub_per_outer = 3
        iso_per_sub = 8
        n_total = n_outer * sub_per_outer * iso_per_sub

        outer_fold = np.empty(n_total, dtype=np.int64)
        sub_group = np.empty(n_total, dtype=np.int64)
        y = np.zeros(n_total, dtype=bool)
        isolates: list[list[dict[str, Any]]] = []
        esm2_tbl: dict[str, dict[tuple[int, str], float]] = {loc_a: {}, loc_b: {}}
        saprot_tbl: dict[str, dict[tuple[int, str], float]] = {loc_a: {}, loc_b: {}}
        for pos in range(10, 20):
            saprot_tbl[loc_a][(pos, "W")] = -6.5
            esm2_tbl[loc_a][(pos, "W")] = -1.0
        for pos in range(40, 50):
            esm2_tbl[loc_b][(pos, "D")] = -7.5
            saprot_tbl[loc_b][(pos, "D")] = -1.5

        idx = 0
        for f in range(n_outer):
            for s in range(sub_per_outer):
                for j in range(iso_per_sub):
                    outer_fold[idx] = f
                    sub_group[idx] = f * sub_per_outer + s
                    is_r = (j % 2 == 0)
                    y[idx] = is_r
                    vlist: list[dict[str, Any]] = []
                    if is_r:
                        pos_p = int(rng.integers(10, 20))
                        vlist.append({
                            "gene": loc_a,
                            "change": synthetic_change(f"p_{idx}", pos_p),
                            "pos": pos_p,
                            "ref": "G",
                            "alt": "W",
                            "kind": "missense",
                        })
                        if j % 4 == 0:
                            pos_b = int(rng.integers(40, 50))
                            vlist.append({
                                "gene": loc_b,
                                "change": synthetic_change(f"b_{idx}", pos_b),
                                "pos": pos_b,
                                "ref": "L",
                                "alt": "D",
                                "kind": "missense",
                            })
                    else:
                        pos_s = int(rng.integers(55, 75))
                        vlist.append({
                            "gene": loc_a,
                            "change": synthetic_change(f"n_{idx}", pos_s),
                            "pos": pos_s,
                            "ref": "A",
                            "alt": "V",
                            "kind": "missense",
                        })
                    isolates.append(vlist)
                    idx += 1

        def _fit_one_fold(
            all_isos: list[list[dict[str, Any]]],
            all_y: np.ndarray,
            fold_id: int,
        ) -> dict[str, Any]:
            tr_idx = np.flatnonzero(outer_fold != fold_id)
            tr_isos = [all_isos[int(i)] for i in tr_idx]
            y_tr = all_y[tr_idx].astype(np.float64)
            tr_groups = sub_group[tr_idx]
            uniq_g = sorted(int(g) for g in np.unique(tr_groups))
            g_to_inner = {g: gi % 3 for gi, g in enumerate(uniq_g)}
            inner = np.array([g_to_inner[int(g)] for g in tr_groups], dtype=np.int64)

            enc_clean = BL.CleanNonSynGeneEncoder(target_genes, standardize=True).fit(tr_isos)
            enc_lemma = BL.LeanBiophysicalLemmaEncoder(
                target_genes,
                sidecar,
                esm2_dllr_table=esm2_tbl,
                saprot_dllr_table=saprot_tbl,
                standardize=True,
            ).fit(tr_isos)
            X_tr_clean = enc_clean.transform(tr_isos)
            X_tr_lemma = enc_lemma.transform(tr_isos)
            sel = BL.select_short_basis_lemmas(
                X_tr_lemma,
                y_tr,
                inner,
                candidate_ks=(4, 8, 12, 18),
                l2_reg=1.0,
            )
            cols = list(sel["selected_indices"])
            X_design = np.hstack([X_tr_clean, X_tr_lemma[:, cols]])
            w, b = BL._fit_l2_logistic(X_design, y_tr, l2_reg=1.0)
            return {
                "fp_clean": enc_clean.state_fingerprint(),
                "fp_lemma": enc_lemma.state_fingerprint(),
                "mean_lemma": enc_lemma.mean_.copy(),
                "scale_lemma": enc_lemma.scale_.copy(),
                "X_tr_lemma": X_tr_lemma,
                "selected_indices": sel["selected_indices"],
                "inner_scores": sel["inner_scores"],
                "w": w,
                "b": b,
            }

        for fold_id in range(n_outer):
            with self.subTest(outer_fold=fold_id):
                clean_res = _fit_one_fold(isolates, y, fold_id)

                # Perturb ALL outer test labels AND mutate ALL outer test isolates.
                y_pert = y.copy()
                te_mask = outer_fold == fold_id
                y_pert[te_mask] = ~y_pert[te_mask]
                isos_pert = copy.deepcopy(isolates)
                for row_i in np.flatnonzero(te_mask):
                    isos_pert[int(row_i)] = [
                        {
                            "gene": loc_b,
                            "change": synthetic_change(f"poison_{row_i}", 15),
                            "pos": 15,
                            "ref": "G",
                            "alt": "W",
                            "kind": "missense",
                        },
                        {
                            "gene": loc_a,
                            "change": synthetic_change(f"poison_lof_{row_i}", 42),
                            "pos": 42,
                            "kind": "nonsense",
                        },
                    ]

                pert_res = _fit_one_fold(isos_pert, y_pert, fold_id)

                self.assertEqual(clean_res["fp_clean"], pert_res["fp_clean"])
                self.assertEqual(clean_res["fp_lemma"], pert_res["fp_lemma"])
                self.assertEqual(clean_res["selected_indices"], pert_res["selected_indices"])
                self.assertEqual(float(np.max(np.abs(clean_res["mean_lemma"] - pert_res["mean_lemma"]))), 0.0)
                self.assertEqual(float(np.max(np.abs(clean_res["scale_lemma"] - pert_res["scale_lemma"]))), 0.0)
                self.assertEqual(float(np.max(np.abs(clean_res["X_tr_lemma"] - pert_res["X_tr_lemma"]))), 0.0)
                self.assertEqual(float(np.max(np.abs(clean_res["w"] - pert_res["w"]))), 0.0)
                self.assertEqual(abs(clean_res["b"] - pert_res["b"]), 0.0)
                for k_val, score_c in clean_res["inner_scores"].items():
                    self.assertEqual(abs(score_c - pert_res["inner_scores"][k_val]), 0.0)


if __name__ == "__main__":
    unittest.main()
