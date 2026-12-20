"""Unit, failure-mode, zero-ID, and 5/5 outer-fold label-perturbation invariance tests
for Frontier 1:
- `scripts/selective/eval_guardrails.py` (anti-self-deception harness invariants)
- `scripts/block-t1/species_runner.py::evaluate_selective_triage_suite` (live wiring
  of Zero-Clone Quota, LOCKED_M, honest VME/ME trade-off cards, and sigma_GP UQ).
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "selective"))

import eval_guardrails as eg  # noqa: E402


def _sigmoid(z: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.asarray(z, dtype=np.float64)))


class TestEvalGuardrails(unittest.TestCase):
    def test_disjoint_discovery_confirmation_catches_k1_k2_overlap(self):
        # Clean disjoint split (e.g., Fold 0 held out vs Folds 1-4) passes.
        ok = eg.assert_disjoint_discovery_confirmation([0, 1, 2], [3, 4, 5, 6], context="k1_k2")
        self.assertEqual(ok["status"], "DISJOINT_PASS")
        self.assertEqual(ok["n_overlap"], 0)

        # Reproducing the Wave 13B K1/K2 100% overlap bug must fail closed.
        with self.assertRaises(ValueError):
            eg.assert_disjoint_discovery_confirmation([3, 4, 5, 6], [3, 4, 5, 6], context="k1_k2")

        # Partial overlap and empty splits must also fail closed.
        with self.assertRaises(ValueError):
            eg.assert_disjoint_discovery_confirmation([0, 1, 3], [3, 4, 5])
        with self.assertRaises(ValueError):
            eg.assert_disjoint_discovery_confirmation([], [1, 2])
        with self.assertRaises(ValueError):
            eg.assert_disjoint_discovery_confirmation([1, 2], [])

    def test_negative_control_catches_partial_permutation_and_missing_kmer_block(self):
        rng = np.random.default_rng(14001)
        X_real = rng.normal(0.0, 1.0, size=(80, 12))

        # Reproducing the Perm3D bug: 7 of 12 columns left unchanged must fail closed.
        X_partial = X_real.copy()
        for col in range(5):
            X_partial[:, col] = rng.permutation(X_partial[:, col])
        with self.assertRaises(ValueError):
            eg.assert_valid_negative_control(X_real, X_partial, context="perm3d_partial")

        # Shape mismatch (e.g. 3-col Aff3 vs 12-col Perm3D) must fail closed.
        with self.assertRaises(ValueError):
            eg.assert_valid_negative_control(X_real[:, :3], X_partial, context="shape_mismatch")

        # Genuine full-column permutation passes.
        X_full = np.column_stack([rng.permutation(X_real[:, j]) for j in range(12)])
        ok = eg.assert_valid_negative_control(
            X_real,
            X_full,
            real_blocks=["block0", "block1", "clean_nonsyn", "cand_3d", "block2_kmer"],
            ctrl_blocks=["block0", "block1", "clean_nonsyn", "ctrl_perm", "block2_kmer"],
        )
        self.assertEqual(ok["status"], "VALID_CONTROL_PASS")
        self.assertEqual(ok["n_cols_changed"], 12)
        self.assertTrue(ok["blocks_matched"])

        # Reproducing the *_1se bug (omitting block2_kmer on one arm) must fail closed.
        with self.assertRaises(ValueError):
            eg.assert_valid_negative_control(
                X_real,
                X_full,
                real_blocks=["block0", "block1", "clean_nonsyn", "cand_3d"],
                ctrl_blocks=["block0", "block1", "clean_nonsyn", "ctrl_perm", "block2_kmer"],
            )
        with self.assertRaises(ValueError):
            eg.assert_valid_negative_control(
                X_real,
                X_full,
                real_blocks=["block0", "block1", "clean_nonsyn", "cand_3d", "block2_kmer"],
                ctrl_blocks=["block0", "block1", "other_block", "ctrl_perm", "block2_kmer"],
            )

    def test_rust_censor_parity_rejects_legacy_below_label(self):
        ok = eg.assert_rust_censor_parity(["Exact", "AtMost", "Above", "Exact"])
        self.assertEqual(ok["status"], "RUST_CENSOR_PARITY_PASS")
        self.assertEqual(ok["counts"], {"Exact": 2, "AtMost": 1, "Above": 1})

        # Reproducing the Python supplemental MIC "Below" mismatch must fail closed.
        with self.assertRaises(ValueError):
            eg.assert_rust_censor_parity(["Exact", "Below", "Above"])
        with self.assertRaises(ValueError):
            eg.assert_rust_censor_parity([])

    def test_within_cohort_metrics_and_global_genome_clustered_bootstrap(self):
        rng = np.random.default_rng(14002)
        # Construct 2 drug cohorts sharing the exact same 30 global strain clusters
        # with opposite base rates and pure drug-level score offsets (zero within-drug signal!).
        clusters = [f"strain_{i}" for i in range(30)]
        y_a = np.array([1] * 25 + [0] * 5, dtype=bool)
        y_b = np.array([1] * 5 + [0] * 25, dtype=bool)
        # Pure constant offset per drug (within-cohort AUROC = 0.50; cross-drug pooled would be ~0.83!)
        p_a = np.full(30, 0.80, dtype=np.float64)
        p_b = np.full(30, 0.20, dtype=np.float64)

        w = eg.compute_within_cohort_metrics([
            {"cohort_id": "sp1__drugA", "species": "sp1", "y": y_a, "probs": p_a},
            {"cohort_id": "sp1__drugB", "species": "sp1", "y": y_b, "probs": p_b},
        ])
        self.assertEqual(w["aggregation_policy"], "within_cohort_only_no_cross_drug_pooling")
        self.assertAlmostEqual(w["species_balanced_macro"]["auc"], 0.5, places=6)

        # Genome-clustered paired bootstrap must detect shared cluster reuse across cohorts.
        pb_a = _sigmoid(np.where(y_a, rng.normal(0.8, 0.8, 30), rng.normal(-0.8, 0.8, 30)))
        pc_a = _sigmoid(np.where(y_a, rng.normal(1.2, 0.8, 30), rng.normal(-1.2, 0.8, 30)))
        pb_b = _sigmoid(np.where(y_b, rng.normal(0.8, 0.8, 30), rng.normal(-0.8, 0.8, 30)))
        pc_b = _sigmoid(np.where(y_b, rng.normal(1.2, 0.8, 30), rng.normal(-1.2, 0.8, 30)))

        boot = eg.genome_clustered_paired_bootstrap(
            [
                {
                    "cohort_id": "sp1__drugA",
                    "species": "sp1",
                    "y": y_a,
                    "cluster_ids": clusters,
                    "probs_base": pb_a,
                    "probs_cand": pc_a,
                },
                {
                    "cohort_id": "sp1__drugB",
                    "species": "sp1",
                    "y": y_b,
                    "cluster_ids": clusters,
                    "probs_base": pb_b,
                    "probs_cand": pc_b,
                },
            ],
            metric="auc",
            n_boot=200,
            seed=42,
        )
        audit = boot["cross_cohort_cluster_audit"]
        self.assertEqual(audit["n_unique_global_clusters"], 30)
        self.assertEqual(audit["sum_per_cohort_clusters"], 60)
        self.assertEqual(audit["shared_cluster_reuse_count"], 30)
        self.assertTrue(audit["global_cluster_resampling_enforced"])
        self.assertIsNotNone(boot["ci_lo"])
        self.assertIsNotNone(boot["ci_hi"])

    def test_clinical_tradeoff_card_flags_sparse_species_and_reports_vme_and_me(self):
        y = np.array([1, 1, 1, 1, 0, 0, 0, 0], dtype=bool)
        p_base = np.array([0.8, 0.6, 0.4, 0.3, 0.6, 0.4, 0.2, 0.1])
        c_base = (p_base >= 0.5).astype(np.int8)  # VME=0.50, ME=0.25
        c_cand = (p_base >= 0.35).astype(np.int8)  # VME=0.25 (-25pp), ME=0.50 (+25pp)

        evals = []
        for i in range(3):
            evals.append({
                "cohort_id": f"sp_dense__d{i}",
                "species": "sp_dense",
                "y": y,
                "probs_base": p_base,
                "calls_base_oof": c_base,
                "probs_cand": p_base,
                "calls_cand": c_cand,
            })
        # Add 1 sparse species cohort (mimicking TB/Salmonella n=1 in study-whole)
        evals.append({
            "cohort_id": "sp_sparse__d0",
            "species": "sp_sparse",
            "y": y,
            "probs_base": p_base,
            "calls_base_oof": c_base,
            "probs_cand": p_base,
            "calls_cand": c_base,  # zero change on sparse species
        })

        card = eg.build_clinical_tradeoff_card(evals, min_cohorts_per_species=3)
        sm = card["species_balanced_macro"]
        self.assertAlmostEqual(sm["delta_vme"], -0.125, places=6)
        self.assertAlmostEqual(sm["delta_me"], 0.125, places=6)
        sens = card["sparse_species_sensitivity"]
        self.assertTrue(sens["sparse_species_warning"])
        self.assertEqual(sens["sparse_species"], ["sp_sparse"])
        self.assertEqual(sens["leave_sparse_out_n_cohorts"], 3)
        self.assertAlmostEqual(sens["leave_sparse_out_delta_vme"], -0.25, places=6)
        self.assertAlmostEqual(sens["leave_sparse_out_delta_me"], 0.25, places=6)

    def test_eval_guardrails_has_zero_scipy_dependency(self):
        src = (REPO / "scripts" / "selective" / "eval_guardrails.py").read_text(encoding="utf-8")
        self.assertNotIn("import scipy", src)
        self.assertNotIn("from scipy", src)


class TestLiveSelectiveTriageSuite(unittest.TestCase):
    def test_live_triage_suite_wiring_zero_leakage_and_strict_sanitization(self):
        rng = np.random.default_rng(14003)
        n_groups = 25
        per_group = 12
        n_total = n_groups * per_group
        groups = np.repeat(np.arange(n_groups), per_group)
        y_all = (rng.random(n_total) < 0.28).astype(np.int8)
        sig = np.where(y_all == 1, rng.normal(1.5, 0.85, n_total), rng.normal(-1.5, 0.85, n_total))

        # 4 base views + 1 exact clone to verify live zero-clone deduplication
        v0 = _sigmoid(sig)
        v1 = _sigmoid(0.90 * sig + rng.normal(0.0, 0.45, n_total))
        v2 = _sigmoid(0.80 * sig + rng.normal(0.0, 0.60, n_total))
        v3 = v0.copy()
        P_all = np.column_stack([v0, v1, v2, v3])
        fams = ("SAMN_FAKE_TAG_1", "block0_b1", "block12_kmer", "SAMN_FAKE_TAG_1")

        # AMR-like feature matrix for sigma_GP triage (with an OOD cluster in fold 0)
        X_all = np.maximum(rng.normal(2.0, 0.35, size=(n_total, 8)), 0.05)

        # 5/5 grouped outer-fold held-out label-perturbation invariance (0.000e+00 diff)
        for fold in range(5):
            te = (groups % 5) == fold
            tr = ~te
            y_pert = y_all.copy()
            y_pert[te] = 1 - y_pert[te]

            rep_clean = eg.evaluate_selective_triage_suite(
                P_all[tr],
                y_all[tr],
                P_all[te],
                y_all[te],
                view_families=fams,
                dataset="escherichia_coli__ciprofloxacin",
                species="escherichia_coli",
                X_uq_train=X_all[tr],
                X_uq_test=X_all[te],
            )
            # Pass INVERTED held-out test labels (`y_pert[te]`) into `evaluate_selective_triage_suite`
            # and verify all fitted combiner states, thresholds, payoff matrices, and UQ tiers/fingerprints
            # are bit-for-bit identical (zero held-out label leakage).
            rep_pert_te = eg.evaluate_selective_triage_suite(
                P_all[tr],
                y_pert[tr],
                P_all[te],
                y_pert[te],
                view_families=fams,
                dataset="escherichia_coli__ciprofloxacin",
                species="escherichia_coli",
                X_uq_train=X_all[tr],
                X_uq_test=X_all[te],
            )
            self.assertEqual(rep_clean["schema"], "grm-selective-triage-suite-v1")
            for pname in ("oof_ba_reference", "locked_analytic_bal_1p5", "locked_analytic_bal_2p0"):
                st_a = rep_clean["presets"][pname]["combiner_state"]
                st_b = rep_pert_te["presets"][pname]["combiner_state"]
                self.assertEqual(st_a["predictor_fingerprint"], st_b["predictor_fingerprint"])
                self.assertEqual(st_a["weights"], st_b["weights"])
                self.assertEqual(st_a["threshold"], st_b["threshold"])
                self.assertEqual(st_a.get("payoff_matrix"), st_b.get("payoff_matrix"))
                self.assertEqual(st_a["selection_diagnostics"]["n_dropped_clone"], 1)
            self.assertEqual(
                rep_clean["gp_applicability_uq"]["uq_fingerprint"],
                rep_pert_te["gp_applicability_uq"]["uq_fingerprint"],
            )
            self.assertEqual(
                rep_clean["gp_applicability_uq"]["tier_counts"],
                rep_pert_te["gp_applicability_uq"]["tier_counts"],
            )
            self.assertFalse(rep_clean["gp_applicability_uq"]["conformal_rescaling_allowed"])

            # Verify honest trade-off cards report BOTH VME and ME against matched OOF reference.
            card_15 = rep_clean["tradeoff_cards"]["locked_analytic_bal_1p5_vs_oof_ba_reference"]
            self.assertEqual(card_15["baseline_label"], "oof_ba_reference")
            self.assertIn("delta_vme", card_15["species_balanced_macro"])
            self.assertIn("delta_me", card_15["species_balanced_macro"])

            # Verify strict zero-ID hygiene: sensitive family label must NOT leak into JSON output.
            raw_json = json.dumps(rep_clean, indent=2, sort_keys=True)
            self.assertNotIn("SAMN_FAKE_TAG_1", raw_json)

            if fold == 0:
                with tempfile.TemporaryDirectory() as td:
                    out_p = Path(td) / "triage_report.json"
                    out_p.write_text(raw_json, encoding="utf-8")
                    cli = REPO / "scripts" / "rawread-triage" / "triage_cli.py"
                    proc = subprocess.run(
                        [sys.executable, str(cli), "sanitize", "--strict", "--input", str(out_p)],
                        capture_output=True,
                        text=True,
                    )
                    self.assertEqual(proc.returncode, 0, f"Strict sanitizer failed: {proc.stderr}")


if __name__ == "__main__":
    unittest.main()
