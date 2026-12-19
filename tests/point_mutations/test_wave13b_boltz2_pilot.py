"""Unit tests for Wave 13B active-site cropped-pocket Boltz-2 preflight module.

All target labels, sequences, coordinates, ligand strings, and prediction files
are purely synthetic and created at run time; no real genome, gene, variant, or
residue coordinate is referenced.
"""

from __future__ import annotations

import contextlib
import io
import json
import math
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from typing import Any

import numpy as np

from tests.point_mutations.common import C7_SCAN, load_module, synthetic_genome_shape_ids, synthetic_locus

B2 = load_module("boltz2_active_site_pilot")

_SYN_WT_SEQ = (
    "ACDEFGHIKLMNPQRSTVWY"
    "ACDEFGHIKLMNPQRSTVWY"
    "ACDEFGHIKLMNPQRSTVWY"
)


def _write_pred_fixture(
    pred_dir: Path,
    complex_id: str,
    *,
    aff_val: float,
    aff_prob: float,
    iptm: float,
    complex_plddt: float,
    chain_a_atoms: list[tuple[int, str, str, tuple[float, float, float], float]],
    lig_atoms: list[tuple[str, str, tuple[float, float, float]]],
) -> Path:
    pred_dir.mkdir(parents=True, exist_ok=True)
    (pred_dir / f"affinity_{complex_id}.json").write_text(
        json.dumps({"affinity_pred_value": aff_val, "affinity_probability_binary": aff_prob}),
        encoding="utf-8",
    )
    (pred_dir / f"confidence_{complex_id}.json").write_text(
        json.dumps({"iptm": iptm, "complex_plddt": complex_plddt}),
        encoding="utf-8",
    )
    B2._write_synthetic_mmcif(
        pred_dir / f"{complex_id}_model_0.cif",
        {"A": chain_a_atoms},
        lig_atoms,
    )
    return pred_dir


class Wave13BBoltz2PilotTests(unittest.TestCase):
    def test_boltz2_yaml_schema_single_and_multi_segment(self):
        msa_ext = "." + "a" + str(3) + "m"
        single = B2.build_boltz2_complex_yaml(
            protein_chains=[("A", "ACDEFGHIKL")],
            ligand_smiles="CC(=O)O",
            template_cif_path="templates/syn_single_crop.cif",
            msa_paths={"A": f"msas/syn_single{msa_ext}"},
            template_force=False,
        )
        self.assertIn("version: 1\n", single)
        self.assertIn("sequences:\n", single)
        self.assertIn("  - protein:\n      id: A\n      sequence: ACDEFGHIKL\n", single)
        self.assertIn(f"      msa: 'msas/syn_single{msa_ext}'\n", single)
        self.assertIn("  - ligand:\n      id: B\n      smiles: 'CC(=O)O'\n", single)
        self.assertIn("templates:\n  - cif: 'templates/syn_single_crop.cif'\n", single)
        self.assertIn("    chain_id: A\n    template_id: A\n    force: false\n", single)
        self.assertNotIn("threshold:", single)
        self.assertIn("properties:\n  - affinity:\n      binder: B\n", single)

        multi = B2.build_boltz2_complex_yaml(
            protein_chains=[("A", "ACDEF"), ("C", "GHIKL")],
            ligand_smiles="O'C",
            template_cif_path="templates/syn_multi_crop.cif",
            template_force=True,
            template_threshold=2.5,
        )
        self.assertIn("smiles: 'O''C'\n", multi)
        self.assertIn("    chain_id: [A, C]\n    template_id: [A, C]\n", multi)
        self.assertIn("    force: true\n    threshold: 2.50\n", multi)

        with self.assertRaises(B2.Boltz2PreflightError):
            B2.build_boltz2_complex_yaml(protein_chains=[("B", "ACDEF")], ligand_smiles="CCO")

    def test_cropped_pocket_spec_index_remapping_offset_and_mutation(self):
        loc = synthetic_locus(1)
        spec = B2.CroppedPocketSpec(
            protein_name=loc,
            full_wt_sequence=_SYN_WT_SEQ,
            segments=((5, 14), (31, 45)),
            template_cif_path="templates/syn_target_crop.cif",
            variant_pos_offset=6,
            pocket_orig_positions=(7, 10, 35, 42),
            pocket_distances={7: 3.1, 10: 5.2, 35: 4.8, 42: 9.4},
        )
        self.assertEqual(spec.chain_ids, ("A", "C"))
        self.assertEqual(spec.cropped_length, 25)
        self.assertAlmostEqual(spec.pocket_retention_fraction(), 1.0, places=12)

        # Exact bijection across every retained residue in both segments.
        for cid, (seg_start, seg_end) in zip(spec.chain_ids, spec.segments):
            for local_i, orig_p in enumerate(range(seg_start, seg_end + 1), start=1):
                self.assertEqual(spec.map_orig_to_crop(orig_p), (cid, local_i))
                self.assertEqual(spec.map_crop_to_orig(cid, local_i), orig_p)

        # Outside-crop position maps cleanly to None.
        self.assertIsNone(spec.map_orig_to_crop(20))
        self.assertIsNone(spec.map_orig_to_crop(55))

        # Offset application: source_pos=1 + offset=6 -> canonical pos=7 -> ("A", 3).
        self.assertEqual(spec.resolve_canonical_pos(1), 7)
        self.assertEqual(spec.map_orig_to_crop(1, apply_offset=True), ("A", 3))

        # Mutation modifies exact residue on exact chain and leaves other chain untouched.
        wt_char_35 = _SYN_WT_SEQ[34]
        alt_char = "W" if wt_char_35 != "W" else "Y"
        mut_chains, mapped = spec.mutate_cropped_chains(35, wt_char_35, alt_char)
        self.assertEqual(mapped, ("C", 5))
        wt_chains = spec.cropped_wt_chains()
        self.assertEqual(mut_chains[0], wt_chains[0])
        self.assertEqual(mut_chains[1][1][4], alt_char)
        self.assertEqual(mut_chains[1][1][:4], wt_chains[1][1][:4])

        # Fail-closed on WT amino-acid mismatch or out-of-crop mutation.
        wrong_wt = "G" if wt_char_35 != "G" else "A"
        with self.assertRaises(B2.Boltz2PreflightError):
            spec.mutate_cropped_chains(35, wrong_wt, alt_char)
        with self.assertRaises(B2.Boltz2PreflightError):
            spec.mutate_cropped_chains(20, _SYN_WT_SEQ[19], alt_char)

        # Round-trip serialization preserves exact state.
        rt = B2.CroppedPocketSpec.from_dict(spec.to_dict())
        self.assertEqual(rt.to_dict(), spec.to_dict())

    def test_exact_mutant_minus_wt_delta_math_and_wt_self_delta_zero(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            wt_atoms = [
                (1, "CA", "C", (0.0, 0.0, 0.0), 90.0),
                (2, "CA", "C", (3.8, 0.0, 0.0), 92.0),
                (2, "OG", "O", (3.8, 2.0, 0.0), 92.0),
                (3, "CA", "C", (7.6, 0.0, 0.0), 88.0),
            ]
            lig_atoms = [
                ("O1", "O", (3.8, 5.0, 0.0)),  # 3.0 A from res 2 OG (1 H-bond, 1 contact <= 4 A, 0 clash)
                ("C1", "C", (5.0, 5.5, 0.0)),
            ]
            wt_dir = _write_pred_fixture(
                root / "wt_case",
                "wt_case",
                aff_val=-2.0,
                aff_prob=0.85,
                iptm=0.82,
                complex_plddt=0.90,
                chain_a_atoms=wt_atoms,
                lig_atoms=lig_atoms,
            )

            # Mutate residue 2: shift OG closer (2.5 A -> creates steric clash < 2.8 A!), perturb CA geometry,
            # shift affinity +1.0, prob -0.25, iptm -0.12, pLDDT -0.10.
            mut_atoms = [
                (1, "CA", "C", (0.0, 0.0, 0.0), 85.0),
                (2, "CA", "C", (3.8, 1.2, 0.0), 72.0),
                (2, "OG", "O", (3.8, 2.5, 0.0), 72.0),  # 2.5 A from lig O1 (clash < 2.8 A, still H-bond in [2.2, 3.5])
                (3, "CA", "C", (7.6, 0.0, 0.0), 83.0),
            ]
            mut_dir = _write_pred_fixture(
                root / "mut_case",
                "mut_case",
                aff_val=-1.0,
                aff_prob=0.60,
                iptm=0.70,
                complex_plddt=0.80,
                chain_a_atoms=mut_atoms,
                lig_atoms=lig_atoms,
            )

            pkeys = [("A", 1), ("A", 2), ("A", 3)]
            skey = ("A", 2)
            wt_pred = B2.parse_boltz2_prediction_dir(wt_dir, pocket_keys=pkeys, site_key=skey)
            mut_pred = B2.parse_boltz2_prediction_dir(mut_dir, pocket_keys=pkeys, site_key=skey)

            # 1) Exact 0.0 self-delta for WT-vs-WT (without site kernel -> all 12 == 0.0; with site -> 11 deltas == 0.0).
            self_no_site = B2.compute_mutant_minus_wt_deltas(wt_pred, wt_pred, pocket_keys=pkeys)
            np.testing.assert_array_equal(self_no_site.to_array(), np.zeros(12, dtype=np.float64))

            self_with_site = B2.compute_mutant_minus_wt_deltas(wt_pred, wt_pred, site_key=skey, pocket_keys=pkeys)
            np.testing.assert_array_equal(self_with_site.to_array()[:11], np.zeros(11, dtype=np.float64))
            self.assertAlmostEqual(
                self_with_site["wt_pocket_proximity_kernel"], math.exp(-3.0 / 6.0), places=9
            )

            # 2) Rigid rotation + translation of WT produces exact 0.0 Kabsch pocket CA rmsd!
            theta = 0.7
            rot = np.array([
                [math.cos(theta), -math.sin(theta), 0.0],
                [math.sin(theta), math.cos(theta), 0.0],
                [0.0, 0.0, 1.0],
            ])
            shift = np.array([12.5, -4.3, 8.1])
            wt_ca = np.asarray([wt_pred["residue_ca"][k] for k in pkeys], dtype=np.float64)
            rot_ca = (wt_ca @ rot.T) + shift
            self.assertAlmostEqual(B2._kabsch_rmsd(wt_ca, rot_ca), 0.0, places=10)

            # 3) Exact Mutant - WT analytical verification across all 12 features.
            deltas = B2.compute_mutant_minus_wt_deltas(wt_pred, mut_pred, site_key=skey, pocket_keys=pkeys)
            self.assertEqual(len(deltas.to_array()), 12)
            self.assertAlmostEqual(deltas["delta_affinity_pred_value"], math.tanh(1.0 / 2.0), places=10)
            self.assertAlmostEqual(deltas["delta_affinity_prob"], -0.25, places=10)
            self.assertAlmostEqual(deltas["delta_iptm"], -0.12, places=10)
            self.assertAlmostEqual(deltas["delta_complex_plddt"], -0.10, places=10)
            self.assertAlmostEqual(deltas["delta_site_plddt"], -0.20, places=10)
            self.assertAlmostEqual(deltas["delta_ligand_min_dist"], math.tanh((2.5 - 3.0) / 4.0), places=10)
            self.assertGreater(deltas["delta_pocket_ca_rmsd"], 0.0)
            self.assertAlmostEqual(deltas["delta_steric_clash_proxy"], math.tanh(1.0 / 5.0), places=10)
            self.assertAlmostEqual(deltas["wt_pocket_proximity_kernel"], math.exp(-3.0 / 6.0), places=10)

    def test_nan_inf_and_missing_file_safety(self):
        broken_wt = {
            "affinity_pred_value": float("nan"),
            "affinity_prob": float("inf"),
            "iptm": float("-inf"),
            "complex_plddt": None,
            "pocket_plddt": float("nan"),
            "site_plddt": float("inf"),
            "ligand_min_dist": float("nan"),
            "site_ligand_dist": float("-inf"),
            "pocket_contacts_4a": float("nan"),
            "steric_clash_proxy": float("inf"),
            "hbond_proxy": float("-inf"),
            "residue_ca": {("A", 1): [float("nan"), 0.0, 0.0], ("A", 2): [1.0, float("inf"), 0.0]},
        }
        broken_mut = dict(broken_wt)
        broken_mut["affinity_pred_value"] = 1e9
        deltas = B2.compute_mutant_minus_wt_deltas(
            broken_wt, broken_mut, site_key=("A", 1), pocket_keys=[("A", 1), ("A", 2)]
        )
        arr = deltas.to_array()
        self.assertTrue(bool(np.all(np.isfinite(arr))))
        self.assertTrue(bool(np.all(arr >= -1.0) and np.all(arr <= 1.0)))
        self.assertGreaterEqual(deltas["delta_pocket_ca_rmsd"], 0.0)
        self.assertGreaterEqual(deltas["wt_pocket_proximity_kernel"], 0.0)

        with tempfile.TemporaryDirectory() as td:
            empty_dir = Path(td) / "empty_pred"
            empty_dir.mkdir()
            parsed = B2.parse_boltz2_prediction_dir(empty_dir)
            self.assertFalse(parsed["has_affinity"])
            self.assertFalse(parsed["has_structure"])
            self.assertTrue(math.isfinite(parsed["affinity_pred_value"]))

    def test_negative_controls_perm_3d_coords_and_row_perm_null(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            atoms = [
                (i, "CA", "C", (float(i) * 4.0, 0.0, 0.0), 70.0 + float(i) * 2.0)
                for i in range(1, 11)
            ]
            lig = [("O1", "O", (4.0, 3.0, 0.0))]
            pdir = _write_pred_fixture(
                root / "ctrl_pred",
                "ctrl_pred",
                aff_val=-1.2,
                aff_prob=0.80,
                iptm=0.85,
                complex_plddt=0.88,
                chain_a_atoms=atoms,
                lig_atoms=lig,
            )
            pred = B2.parse_boltz2_prediction_dir(pdir, site_key=("A", 1), pocket_keys=[("A", 1), ("A", 2)])

            p_a = B2.make_perm_3d_coords_control(pred, seed=42, site_key=("A", 1), pocket_keys=[("A", 1), ("A", 2)])
            p_b = B2.make_perm_3d_coords_control(pred, seed=42, site_key=("A", 1), pocket_keys=[("A", 1), ("A", 2)])
            p_c = B2.make_perm_3d_coords_control(pred, seed=99, site_key=("A", 1), pocket_keys=[("A", 1), ("A", 2)])

            # Deterministic for same seed, distinct across different seeds, preserves sorted pLDDT multiset.
            self.assertEqual(p_a["residue_plddt"], p_b["residue_plddt"])
            self.assertNotEqual(p_a["residue_plddt"], p_c["residue_plddt"])
            self.assertEqual(sorted(p_a["residue_plddt"].values()), sorted(pred["residue_plddt"].values()))
            self.assertNotEqual(p_a["residue_ca"], pred["residue_ca"])

            # Row permutation null control: deterministic, non-identity, exact column-marginal preservation.
            rng = np.random.default_rng(20261219)
            mat = rng.normal(0.0, 0.5, size=(12, 12))
            rp_a = B2.make_row_perm_null_control(mat, seed=42)
            rp_b = B2.make_row_perm_null_control(mat, seed=42)
            rp_c = B2.make_row_perm_null_control(mat, seed=101)
            np.testing.assert_array_equal(rp_a, rp_b)
            self.assertFalse(np.array_equal(rp_a, mat))
            self.assertFalse(np.array_equal(rp_a, rp_c))
            np.testing.assert_allclose(np.sort(rp_a, axis=0), np.sort(mat, axis=0), atol=0.0, rtol=0.0)

    def test_manifest_deduplication_cost_table_and_zero_id_guard(self):
        loc = synthetic_locus(2)
        spec = B2.CroppedPocketSpec(
            protein_name=loc,
            full_wt_sequence=_SYN_WT_SEQ,
            segments=((1, 20),),
            template_cif_path="templates/syn_locus_crop.cif",
            pocket_orig_positions=(5, 8, 12),
            pocket_distances={5: 3.5, 8: 6.0, 12: 11.2},
        )
        variants = [
            {"protein": loc, "compound": "syn_drug", "res_pos": 5, "wt_aa": _SYN_WT_SEQ[4], "mut_aa": "W"},
            # Exact duplicate must be deduplicated cleanly.
            {"protein": loc, "compound": "syn_drug", "res_pos": 5, "wt_aa": _SYN_WT_SEQ[4], "mut_aa": "W"},
            {"protein": loc, "compound": "syn_drug", "res_pos": 8, "wt_aa": _SYN_WT_SEQ[7], "mut_aa": "K"},
            # Position outside crop must be recorded in skipped_outside_crop.
            {"protein": loc, "compound": "syn_drug", "res_pos": 50, "wt_aa": _SYN_WT_SEQ[49], "mut_aa": "A"},
        ]
        manifest = B2.build_wt_and_mutant_manifest(
            {loc: spec},
            {"syn_drug": "CC(=O)O"},
            variants,
            sec_per_complex=6.0,
            gpu_hourly_usd=3.0,
        )
        self.assertEqual(manifest["counts"]["unique_wt_complexes"], 1)
        self.assertEqual(manifest["counts"]["unique_mutant_complexes"], 2)
        self.assertEqual(manifest["counts"]["total_boltz2_jobs"], 3)
        self.assertEqual(manifest["counts"]["skipped_outside_crop"], 1)
        self.assertAlmostEqual(manifest["runtime_cost_projection"]["single_gpu_minutes"], 0.30, places=6)

        # Reject forbidden sample/isolate key and genome-shaped ID tokens fail-closed.
        bad_key_var = {
            "protein": loc,
            "compound": "syn_drug",
            "res_pos": 5,
            "wt_aa": _SYN_WT_SEQ[4],
            "mut_aa": "W",
            "sample_id": "syn-hidden",
        }
        with self.assertRaises(B2.Boltz2PreflightError):
            B2.build_wt_and_mutant_manifest({loc: spec}, {"syn_drug": "CC(=O)O"}, [bad_key_var])

        fake_ids = set(synthetic_genome_shape_ids(8, seed=7))
        fake_gid = sorted(fake_ids)[0]
        with self.assertRaises(B2.Boltz2PreflightError):
            B2._validate_zero_id_object({"note": f"leaked {fake_gid}"})

        # Verify written manifest and summary pass scripts/c7-outside/scan.py with zero hits!
        with tempfile.TemporaryDirectory() as td:
            work = Path(td) / "smoke_work"
            B2.run_synthetic_smoke_test(work, num_gpus=2)
            out_files = [
                str(work / "boltz2_inputs" / "manifest.json"),
                str(work / "boltz2_deltas_summary.json"),
            ]
            hits, scanned = C7_SCAN.scan(fake_ids, out_files)
            self.assertEqual(scanned, 2)
            self.assertEqual(hits, 0)
            for out_path in out_files:
                B2._validate_zero_id_object(json.loads(Path(out_path).read_text(encoding="utf-8")))

    def test_cli_smoke_test_prepare_extract_and_bash_syntax(self):
        with tempfile.TemporaryDirectory() as td:
            work_smoke = Path(td) / "cli_smoke"
            buf_smoke = io.StringIO()
            with contextlib.redirect_stdout(buf_smoke):
                rc = B2.main(["--smoke-test", "--work-dir", str(work_smoke), "--num-gpus", "4"])
            self.assertEqual(rc, 0)
            self.assertEqual(json.loads(buf_smoke.getvalue())["smoke_status"], "ok")

            msa_sh = work_smoke / "boltz2_inputs" / "bootstrap_shared_msa.sh"
            run_sh = work_smoke / "boltz2_inputs" / "run_boltz2_multigpu_shards.sh"
            self.assertTrue(msa_sh.is_file())
            self.assertTrue(run_sh.is_file())

            run_txt = run_sh.read_text(encoding="utf-8")
            for flag in (
                "--model boltz2",
                "--recycling_steps 1",
                "--sampling_steps 25",
                "--diffusion_samples 1",
                "--sampling_steps_affinity 25",
                "--diffusion_samples_affinity 1",
                "--output_format mmcif",
            ):
                self.assertIn(flag, run_txt)

            # Verify bash -n syntax validity on Linux / POSIX environments where bash is present.
            bash_path = None
            for d in os.environ.get("PATH", "").split(os.pathsep):
                cand = Path(d) / "bash"
                if cand.is_file() and os.access(cand, os.X_OK):
                    bash_path = str(cand)
                    break
            if bash_path is not None:
                for sh_p in (msa_sh, run_sh):
                    proc = subprocess.run([bash_path, "-n", str(sh_p)], capture_output=True, text=True, check=False)
                    self.assertEqual(proc.returncode, 0, f"bash -n failed on {sh_p.name}: {proc.stderr}")

            # Verify extracted npz contains all 3 delta tensors (real, perm_3d_coords, row_perm_null) with zero NaN/Inf.
            z = np.load(work_smoke / "boltz2_deltas.npz", allow_pickle=False)
            self.assertEqual(z["deltas_real"].shape, (2, 12))
            self.assertEqual(z["deltas_perm_3d_coords"].shape, (2, 12))
            self.assertEqual(z["deltas_row_perm_null"].shape, (2, 12))
            self.assertEqual(int(np.sum(z["valid_mask"])), 2)
            self.assertTrue(bool(np.all(np.isfinite(z["deltas_real"]))))
            self.assertTrue(bool(np.all(np.isfinite(z["deltas_perm_3d_coords"]))))
            self.assertTrue(bool(np.all(np.isfinite(z["deltas_row_perm_null"]))))

            # Also exercise explicit --mode prepare from --spec-json and --mode extract.
            loc = synthetic_locus(3)
            spec = B2.CroppedPocketSpec(
                protein_name=loc,
                full_wt_sequence=_SYN_WT_SEQ,
                segments=((3, 22),),
                template_cif_path="templates/syn_cli_crop.cif",
                pocket_orig_positions=(6, 9, 14),
            )
            spec_p = Path(td) / "input_spec.json"
            spec_p.write_text(
                json.dumps({
                    "pocket_specs": {loc: spec.to_dict()},
                    "ligand_smiles": {"syn_cmpd": "CCO"},
                    "variants": [
                        {"protein": loc, "compound": "syn_cmpd", "res_pos": 6, "wt_aa": _SYN_WT_SEQ[5], "mut_aa": "W"},
                    ],
                }),
                encoding="utf-8",
            )
            work_prep = Path(td) / "cli_prep"
            buf_prep = io.StringIO()
            with contextlib.redirect_stdout(buf_prep):
                rc_prep = B2.main(["--mode", "prepare", "--work-dir", str(work_prep), "--spec-json", str(spec_p)])
            self.assertEqual(rc_prep, 0)
            self.assertEqual(json.loads(buf_prep.getvalue())["n_yaml_written"], 2)
            self.assertTrue((work_prep / "boltz2_inputs" / "manifest.json").is_file())
            buf_ext = io.StringIO()
            with contextlib.redirect_stdout(buf_ext):
                rc_ext = B2.main(["--mode", "extract", "--work-dir", str(work_prep)])
            self.assertEqual(rc_ext, 0)
            self.assertEqual(json.loads(buf_ext.getvalue())["n_mutants"], 1)
            self.assertTrue((work_prep / "boltz2_deltas_summary.json").is_file())


if __name__ == "__main__":
    unittest.main()
