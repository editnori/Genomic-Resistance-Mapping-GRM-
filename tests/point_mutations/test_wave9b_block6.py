"""Unit, poisoning, and permuted-3D negative-control tests for Block 5
(`SitePositionContextEncoder`), default nonsynonymous `BurdenEncoder`, and
Wave 9B Block 6 (`Static3DPocketEncoder`, `Spatial3DKernelEncoder`,
`SaProtAdapter`).

All locus labels, structural coordinates, sidecars, and variant tokens are
purely synthetic and constructed at run time; no real genome, gene, variant,
or residue coordinate is referenced.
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
    CMP,
    EA,
    FT,
    build_synthetic_dataset,
    sample_exposure_audit,
    synthetic_change,
    synthetic_locus,
)
from tests.point_mutations.test_leakage import _mutate_outer_test_fold


def _build_synthetic_3d_sidecar(target_genes: list[str], n_residues: int = 120) -> dict[str, Any]:
    """Build a deterministic wild-type 3D structural sidecar for synthetic target genes.

    Positions 10..20 and 70..80 are placed close together in 3D space around a
    synthetic active-site pocket (far apart in 1D sequence, < 5 Angstroms in 3D),
    while positions 30..60 and 90..120 lie far from the pocket.
    """
    genes_doc: dict[str, Any] = {}
    for gi, gene in enumerate(target_genes):
        residues: dict[str, dict[str, float]] = {}
        coords: dict[str, list[float]] = {}
        for pos in range(1, n_residues + 1):
            if 10 <= pos <= 20:
                offset = float(pos - 15) * 0.6
                xyz = [offset, 0.5 + 0.1 * gi, 1.0]
                ligand_dist = 3.0 + abs(offset) * 0.4
                rsa = 0.45
                contact_density = 12.0
            elif 70 <= pos <= 80:
                # Sequence-distant pocket partner folded onto the same 3D pocket.
                offset = float(pos - 75) * 0.6
                xyz = [offset, 2.0 + 0.1 * gi, 1.2]
                ligand_dist = 3.4 + abs(offset) * 0.4
                rsa = 0.42
                contact_density = 11.5
            elif 40 <= pos <= 50:
                # Deeply buried core region far from ligand pocket.
                offset = float(pos - 45) * 1.2
                xyz = [22.0 + offset, -15.0, -8.0]
                ligand_dist = 18.0 + abs(offset)
                rsa = 0.05
                contact_density = 19.0
            else:
                xyz = [35.0 + 0.8 * pos, 20.0 + 0.3 * gi, 15.0]
                ligand_dist = 24.0 + 0.1 * pos
                rsa = 0.65
                contact_density = 6.0
            residues[str(pos)] = {
                "ligand_dist": round(ligand_dist, 4),
                "rsa": round(rsa, 4),
                "contact_density": round(contact_density, 4),
                "plddt": 92.0,
            }
            coords[str(pos)] = [round(v, 4) for v in xyz]
        genes_doc[gene] = {"residues": residues, "coords": coords}
    return {
        "format": "grm-rep-structure-3d-v1",
        "genes": genes_doc,
    }


class BurdenDefaultAndBlock5Tests(unittest.TestCase):
    def test_burden_default_ignores_synonymous_outlier_spike(self):
        loc_a = synthetic_locus(1)
        train_isos = [
            [
                {"gene": loc_a, "change": synthetic_change("mis", 14), "pos": 14, "kind": "missense"},
            ],
            [
                {"gene": loc_a, "change": synthetic_change("syn", k), "pos": k, "kind": "synonymous"}
                for k in range(1, 51)
            ],
            [],
        ]
        enc_default = FT.BurdenEncoder([loc_a], standardize=False)
        X_def = enc_default.fit_transform(train_isos)
        self.assertFalse(enc_default.include_synonymous)
        self.assertFalse(any("synonymous" in name and "nonsynonymous" not in name for name in enc_default.feature_names_))
        # Clonal isolate with 50 synonymous variants has zero default burden.
        np.testing.assert_array_equal(X_def[1], np.zeros(X_def.shape[1], dtype=np.float64))
        self.assertEqual(X_def[0, 0], 1.0)

        enc_with_syn = FT.BurdenEncoder([loc_a], standardize=False, include_synonymous=True)
        X_syn = enc_with_syn.fit_transform(train_isos)
        self.assertEqual(X_syn[1, 0], 50.0)
        self.assertNotEqual(enc_default.state_fingerprint(), enc_with_syn.state_fingerprint())

    def test_site_position_context_encoder_summaries_conservation_and_fingerprint(self):
        loc_a = synthetic_locus(1)
        loc_b = synthetic_locus(2)
        train_isos = [
            [
                {"gene": loc_a, "change": synthetic_change("mis", 12), "pos": 12, "kind": "missense"},
                {"gene": loc_a, "change": synthetic_change("mis", 18), "pos": 18, "kind": "missense"},
            ],
            [
                {"gene": loc_a, "change": synthetic_change("alt", 12), "pos": 12, "kind": "missense"},
            ],
            [],
            [],
        ]
        cons = {(loc_a, 12): 3.2, (loc_a, 18): 1.5}
        enc_a = FT.SitePositionContextEncoder(
            [loc_a, loc_b],
            min_site_support=2,
            min_window_support=2,
            gene_lengths={loc_a: 100, loc_b: 100},
            site_conservation=cons,
            standardize=False,
        ).fit(train_isos)
        enc_b = FT.SitePositionContextEncoder(
            [loc_a, loc_b],
            min_site_support=2,
            min_window_support=2,
            gene_lengths={loc_a: 100, loc_b: 100},
            site_conservation=cons,
            standardize=False,
        ).fit(train_isos)
        self.assertEqual(enc_a.state_fingerprint(), enc_b.state_fingerprint())

        X_tr = enc_a.transform(train_isos)
        names = list(enc_a.feature_names_)
        self.assertEqual(X_tr[0, names.index(f"posctx:{loc_a}:site_count")], 2.0)
        self.assertAlmostEqual(X_tr[0, names.index(f"posctx:{loc_a}:mean_rel_pos")], 0.15, places=12)
        self.assertAlmostEqual(X_tr[0, names.index(f"posctx:{loc_a}:span_rel_pos")], 0.06, places=12)
        self.assertAlmostEqual(X_tr[0, names.index(f"posctx:{loc_a}:max_site_cons")], 3.2, places=12)
        self.assertAlmostEqual(X_tr[0, names.index(f"posctx:{loc_a}:sum_site_cons")], 4.7, places=12)


class Wave9BBlock6EncoderTests(unittest.TestCase):
    def test_static_3d_pocket_encoder_separates_pocket_and_buried_core_and_loads_json(self):
        loc_a = synthetic_locus(1)
        sidecar = _build_synthetic_3d_sidecar([loc_a])
        isos = [
            [{"gene": loc_a, "change": synthetic_change("pkt", 15), "pos": 15, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("bur", 45), "pos": 45, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("syn", 15), "pos": 15, "kind": "synonymous"}],
            [],
        ]
        with tempfile.TemporaryDirectory() as td:
            sc_path = Path(td) / "struct_3d.json"
            sc_path.write_text(json.dumps(sidecar), encoding="utf-8")
            enc_file = FT.Static3DPocketEncoder([loc_a], sc_path, standardize=False).fit(isos)
            enc_doc = FT.Static3DPocketEncoder([loc_a], sidecar, standardize=False).fit(isos)
            self.assertEqual(enc_file.state_fingerprint(), enc_doc.state_fingerprint())

        X = enc_file.transform(isos)
        names = list(enc_file.feature_names_)
        # Row 0: exposed pocket residue (dist=3.0 <= 6.0, rsa=0.45 > 0.20).
        self.assertAlmostEqual(X[0, names.index(f"static_3d:{loc_a}:min_ligand_dist")], 3.0, places=6)
        self.assertEqual(X[0, names.index(f"static_3d:{loc_a}:pocket_hit_count")], 1.0)
        self.assertEqual(X[0, names.index(f"static_3d:{loc_a}:exposed_pocket_count")], 1.0)
        self.assertEqual(X[0, names.index(f"static_3d:{loc_a}:buried_nonsyn_count")], 0.0)
        # Row 1: deeply buried core residue (dist=18.0 > 6.0, rsa=0.05 <= 0.20).
        self.assertEqual(X[1, names.index(f"static_3d:{loc_a}:pocket_hit_count")], 0.0)
        self.assertEqual(X[1, names.index(f"static_3d:{loc_a}:buried_nonsyn_count")], 1.0)
        # Row 2: synonymous variant at pocket residue is excluded by default (identical to wild-type row 3).
        np.testing.assert_array_equal(X[2], X[3])

    def test_spatial_3d_kernel_bridges_sequence_distant_pocket_oov_site(self):
        loc_a = synthetic_locus(1)
        sidecar = _build_synthetic_3d_sidecar([loc_a])
        # Training sees mutations at pocket site 15 and distant site 95 only.
        train_isos = [
            [{"gene": loc_a, "change": synthetic_change("tr_a", 15), "pos": 15, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("tr_b", 15), "pos": 15, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("tr_c", 95), "pos": 95, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("tr_d", 95), "pos": 95, "kind": "missense"}],
            [],
        ]
        # Test isolate has OOV mutation at pos 75 (60 residues away in 1D, but 1.51 Angstroms from pos 15 in 3D!).
        test_isos = [
            [{"gene": loc_a, "change": synthetic_change("oov_pkt", 75), "pos": 75, "kind": "missense"}],
            [{"gene": loc_a, "change": synthetic_change("oov_far", 110), "pos": 110, "kind": "missense"}],
        ]
        enc = FT.Spatial3DKernelEncoder(
            [loc_a],
            sidecar,
            bandwidths=(6.0,),
            min_anchor_support=2,
            row_center_by_gene=True,
            standardize=False,
        ).fit(train_isos)
        self.assertEqual(enc.anchors_, ((loc_a, 15), (loc_a, 95)))
        X_te = enc.transform(test_isos)
        names = list(enc.feature_names_)
        col_15 = names.index(f"spatial_3d:bw_6:{loc_a}:15")
        col_95 = names.index(f"spatial_3d:bw_6:{loc_a}:95")
        # OOV pos 75 activates anchor 15 far more strongly than anchor 95, and row centering sums to 0.
        self.assertGreater(X_te[0, col_15], X_te[0, col_95] + 0.5)
        self.assertAlmostEqual(float(np.sum(X_te[0])), 0.0, places=12)
        # Distant OOV pos 110 does not activate anchor 15 strongly.
        self.assertLess(X_te[1, col_15], X_te[0, col_15] - 0.5)

    def test_saprot_adapter_enforces_saprot_exposure_audit_and_fold_isolation(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            esm_doc = copy.deepcopy(fx["foundation_doc"])
            with self.assertRaisesRegex(EA.AuditError, "model_family == 'saprot'"):
                FT.SaProtAdapter(esm_doc, export_meta=fx["export_meta"])

            saprot_doc = copy.deepcopy(fx["foundation_doc"])
            saprot_audit = sample_exposure_audit(model_family="saprot")
            saprot_audit["checkpoint_id"] = "synthetic/saprot_35m_struct"
            saprot_doc["exposure_audit"] = saprot_audit
            adapter = FT.SaProtAdapter(
                saprot_doc,
                export_meta=fx["export_meta"],
                standardize=True,
                pca_components=4,
            )
            self.assertEqual(adapter.exposure_audit_["model_family"], "saprot")
            self.assertEqual(adapter.claim_ceiling_, "retrospective_only")
            tr_idx = np.arange(0, 30, dtype=np.int64)
            te_idx = np.arange(30, 45, dtype=np.int64)
            X_tr = adapter.fit_transform(tr_idx)
            X_te = adapter.transform(te_idx)
            self.assertEqual(X_tr.shape, (30, 4))
            self.assertEqual(X_te.shape, (15, 4))
            fp_1 = adapter.state_fingerprint()
            cloned = adapter.clone_unfitted()
            self.assertIsInstance(cloned, FT.SaProtAdapter)
            cloned.fit(tr_idx)
            self.assertEqual(fp_1, cloned.state_fingerprint())

    def test_outer_label_and_feature_poisoning_plus_999_produces_zero_diff(self):
        """Gate 4 proof: poisoning outer test labels and features (+999.0) leaves
        Block 5 + Wave 9B Block 6 encoders and multi-block L2 weights bit-identical (max diff == 0.0).
        """
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            plan_info, folds, floor, _ = CMP.load_folds(export, "lineage", 42)
            fo = folds[0]
            sidecar = _build_synthetic_3d_sidecar(fx["target_genes"])

            saprot_doc = copy.deepcopy(fx["foundation_doc"])
            saprot_audit = sample_exposure_audit(model_family="saprot")
            saprot_audit["checkpoint_id"] = "synthetic/saprot_35m_struct"
            saprot_doc["exposure_audit"] = saprot_audit

            def _run_block6_fit(exp_obj, isos, s_doc, y_vec):
                arm_kmer = CMP.make_kmer31_arm(exp_obj, floor=floor)
                arm_burd = CMP.make_burden_arm(isos, target_genes=fx["target_genes"], regions=fx["regions"])
                arm_pos = CMP.make_site_position_context_arm(
                    isos,
                    target_genes=fx["target_genes"],
                    min_site_support=1,
                    min_window_support=1,
                )
                arm_static_3d = CMP.make_static_3d_pocket_arm(isos, fx["target_genes"], sidecar)
                arm_kernel_3d = CMP.make_spatial_3d_kernel_arm(
                    isos,
                    fx["target_genes"],
                    sidecar,
                    min_anchor_support=1,
                    pca_components=3,
                )
                arm_sp = CMP.make_saprot_arm(
                    FT.SaProtAdapter(s_doc, export_meta=exp_obj.meta, standardize=True, pca_components=3)
                )
                _, _, state = CMP.evaluate_block_l2_fold(
                    [arm_kmer, arm_burd, arm_pos, arm_static_3d, arm_kernel_3d, arm_sp],
                    y_vec,
                    fo,
                    plan_info["inner_k"],
                    (0.1, 10.0, 1e4),
                    search="coordinate",
                )
                return state

            clean_state = _run_block6_fit(export, fx["isolates_variants"], saprot_doc, export.y)

            # Poison outer test rows: flip outer test labels AND add +999.0 to outer test foundation rows
            # AND inject extreme outer test variants via _mutate_outer_test_fold.
            mut_export, mut_vars, mut_sdoc = _mutate_outer_test_fold(
                export, fx["isolates_variants"], saprot_doc, fo["test"]
            )
            test_sample_set = {export.samples[int(idx)] for idx in np.flatnonzero(fo["test"])}
            poisoned_vals = copy.deepcopy(mut_sdoc["values"])
            for row_i, sid in enumerate(mut_sdoc["samples"]):
                if sid in test_sample_set:
                    poisoned_vals[row_i] = [float(v) + 999.0 for v in poisoned_vals[row_i]]
            mut_sdoc["values"] = poisoned_vals
            poisoned_y = export.y.copy()
            poisoned_y[fo["test"]] = ~poisoned_y[fo["test"]]

            poisoned_state = _run_block6_fit(mut_export, mut_vars, mut_sdoc, poisoned_y)

            self.assertEqual(clean_state["picked_lambdas"], poisoned_state["picked_lambdas"])
            self.assertEqual(float(np.max(np.abs(clean_state["coef"] - poisoned_state["coef"]))), 0.0)
            self.assertEqual(abs(clean_state["intercept"] - poisoned_state["intercept"]), 0.0)
            for name, enc_c in clean_state["encoders"].items():
                enc_p = poisoned_state["encoders"][name]
                self.assertEqual(enc_c.state_fingerprint(), enc_p.state_fingerprint())

    def test_permuted_3d_negative_control_separates_real_3d_signal_and_prevents_lift(self):
        """Gate 3 proof: real 3D coordinates recover sequence-distant pocket OOV resistance,
        while appending permuted-3D block to a signal arm produces zero spurious lift (|dBA| <= 0.005).
        """
        rng = np.random.default_rng(20261218)
        loc_a = synthetic_locus(1)
        sidecar = _build_synthetic_3d_sidecar([loc_a], n_residues=120)

        # Build 4 clades (3 train clades + 1 held-out outer test clade), 30 isolates each.
        # Train resistant mutations occur in pocket segment 10..20; held-out test resistant
        # mutations occur strictly at OOV sequence-distant pocket partner segment 70..80!
        # Susceptible isolates carry neutral missense mutations outside the pocket (30..39, 90..115).
        n_clades = 4
        clade_n = 30
        n_all = n_clades * clade_n
        n_tr = 3 * clade_n
        isolates: list[list[dict[str, Any]]] = []
        y = np.zeros(n_all, dtype=bool)
        for c_idx in range(n_clades):
            for j in range(clade_n):
                row_i = c_idx * clade_n + j
                is_r = (j % 2) == 0
                y[row_i] = is_r
                if is_r:
                    pos = int(rng.integers(10, 21)) if c_idx < 3 else int(rng.integers(70, 81))
                else:
                    pos = int(rng.integers(90, 116))
                isolates.append([
                    {"gene": loc_a, "change": synthetic_change(f"c{c_idx}_{j}", pos), "pos": pos, "kind": "missense"}
                ])

        train_mask = np.zeros(n_all, dtype=bool)
        train_mask[:n_tr] = True
        test_mask = ~train_mask
        inner = np.full(n_all, -1, dtype=np.int64)
        inner[:n_tr] = np.repeat(np.array([0, 1, 2], dtype=np.int64), clade_n)
        fo = {"fold": 0, "train": train_mask, "test": test_mask, "inner": inner}

        arm_real_static = CMP.make_static_3d_pocket_arm(isolates, [loc_a], sidecar, name="static_3d_real")
        arm_perm_static = CMP.make_static_3d_pocket_arm(
            isolates, [loc_a], sidecar, permute_coords_seed=42, name="static_3d_perm"
        )
        arm_real_kernel = CMP.make_spatial_3d_kernel_arm(
            isolates, [loc_a], sidecar, bandwidths=(6.0, 10.0), min_anchor_support=2, name="spatial_3d_real"
        )
        arm_perm_kernel = CMP.make_spatial_3d_kernel_arm(
            isolates,
            [loc_a],
            sidecar,
            bandwidths=(6.0, 10.0),
            min_anchor_support=2,
            permute_coords_seed=42,
            name="spatial_3d_perm",
        )

        row_real_s, _, _ = CMP._evaluate_arm_fold(
            arm_real_static, y, fo, 3, CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        row_perm_s, _, _ = CMP._evaluate_arm_fold(
            arm_perm_static, y, fo, 3, CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        row_real_k, _, _ = CMP._evaluate_arm_fold(
            arm_real_kernel, y, fo, 3, CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        row_perm_k, _, _ = CMP._evaluate_arm_fold(
            arm_perm_kernel, y, fo, 3, CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )

        ba_real_s = CMP.pooled_metrics([row_real_s])["balanced_accuracy"]
        ba_perm_s = CMP.pooled_metrics([row_perm_s])["balanced_accuracy"]
        ba_real_k = CMP.pooled_metrics([row_real_k])["balanced_accuracy"]
        ba_perm_k = CMP.pooled_metrics([row_perm_k])["balanced_accuracy"]
        self.assertGreater(ba_real_s, 0.90)
        self.assertGreater(ba_real_s - ba_perm_s, 0.20)
        self.assertGreater(ba_real_k, 0.90)
        self.assertGreater(ba_real_k - ba_perm_k, 0.20)

        # Negative-control fusion gate: appending permuted-3D to a clean base signal inside block_l2
        # produces zero spurious lift (|dBA| <= 0.005).
        X_base = np.column_stack([
            np.where(y, 1.4, -1.4) + rng.normal(scale=0.6, size=n_all),
            rng.normal(scale=1.0, size=(n_all, 3)),
        ])
        arm_base = CMP.ArmSpec("base_sig", "synthetic", lambda tr, ev, yt: (X_base[tr], X_base[ev], None))
        row_base, _, _ = CMP._evaluate_arm_fold(
            arm_base, y, fo, 3, CMP.BLOCK_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        row_plus_perm, _, _ = CMP.evaluate_block_l2_fold(
            [arm_base, arm_perm_static], y, fo, 3, CMP.BLOCK_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        ba_base = CMP.pooled_metrics([row_base])["balanced_accuracy"]
        ba_plus_perm = CMP.pooled_metrics([row_plus_perm])["balanced_accuracy"]
        self.assertLessEqual(abs(ba_plus_perm - ba_base), 0.005)


if __name__ == "__main__":
    unittest.main()
