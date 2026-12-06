"""Fold-leakage invariance and comparator isolation tests for Track B.

All test inputs, locus labels, region labels, and variant tokens in this module
are made up and constructed at run time; no real genome, gene, variant, or
residue coordinate is used.

1. Clean invariance checks: mutate every outer test isolate's label, 31-mer
   vector, protein variants, burden counts, and foundation-model embeddings in
   each outer fold, and assert that EVERY fitted encoder vocabulary, burden
   scaler, foundation scaler/PCA projection matrix, selected inner lambda, and
   training-fold weight vector + intercept is bit-for-bit identical.
2. Leaky encoder/selector controls: this test refits five leaky encoders and
   selectors itself (full-cohort vocabulary, full-cohort burden scaling,
   full-cohort PCA, outer-test lambda selection, and outer-test refit
   inclusion) and confirms each leak alters the fitted artifact.
3. Direct comparator fold-isolation checks against `compare.py`: verify that
   inner null-fit prevalence uses inner-train labels alone, outer null-fit
   prevalence uses outer-train labels alone, and `study-whole` unused rows
   cannot enter training.
"""

from __future__ import annotations

import copy
import json
import math
import tempfile
import unittest
from pathlib import Path
from typing import Any

import numpy as np

from tests.point_mutations.common import (
    CMP,
    FT,
    build_synthetic_dataset,
    synthetic_change,
    synthetic_del,
    synthetic_locus,
)


def _mutate_outer_test_fold(
    export: CMP.ExportDataset,
    isolates_variants: list[list[dict[str, Any]]],
    foundation_doc: dict[str, Any],
    test_mask: np.ndarray,
) -> tuple[CMP.ExportDataset, list[list[dict[str, Any]]], dict[str, Any]]:
    """Return mutated copies where EVERY outer test row's label and inputs are corrupted."""
    mut_export = copy.deepcopy(export)
    te_idx = np.flatnonzero(test_mask)

    mut_export.y[te_idx] = ~mut_export.y[te_idx]
    if mut_export.n_rows > 0:
        te_words = CMP._indices_to_words(te_idx, mut_export.n, mut_export.n_words)
        mut_export.kmer_packed = np.asarray(mut_export.kmer_packed, dtype="<u8") ^ te_words

    locus_1 = synthetic_locus(1)
    locus_2 = synthetic_locus(2)
    locus_3 = synthetic_locus(3)
    mut_vars = copy.deepcopy(isolates_variants)
    for k, i in enumerate(te_idx):
        mut_vars[int(i)] = [
            {"gene": locus_1, "change": synthetic_change(f"leak_mis_{k}", 12), "pos": 12, "kind": "missense"},
            {"gene": locus_1, "change": synthetic_change(f"leak_stop_{k}", 18), "pos": 18, "kind": "nonsense"},
            {
                "gene": locus_2,
                "change": synthetic_del(20 + k, 24 + k),
                "pos_start": 20,
                "pos_end": 24,
                "kind": "inframe_deletion",
            },
            {"gene": locus_3, "change": synthetic_change(f"leak_syn_{k}", 25), "pos": 25, "kind": "synonymous"},
            {"gene": locus_3, "change": synthetic_change(f"leak_alt_{k}", 32), "pos": 32, "kind": "missense"},
        ]

    mut_fdoc = copy.deepcopy(foundation_doc)
    test_sample_set = {export.samples[int(i)] for i in te_idx}
    for row_i, sid in enumerate(mut_fdoc["samples"]):
        if sid in test_sample_set:
            mut_fdoc["values"][row_i] = [
                float((row_i + 1) * 10000.0 * ((-1) ** (d + row_i)))
                for d in range(len(mut_fdoc["feature_names"]))
            ]

    return mut_export, mut_vars, mut_fdoc


def _extract_fold_artifacts(
    export: CMP.ExportDataset,
    isolates_variants: list[list[dict[str, Any]]],
    foundation_doc: dict[str, Any],
    target_genes: list[str],
    regions: list[dict[str, Any]],
    scheme: str,
    fold_file: Path | None,
    fold_doc: dict[str, Any] | None,
    target_fold: int,
) -> dict[str, dict[str, Any]]:
    """Run all four single arms + concat arm on `target_fold` and capture exact fitted internals."""
    plan_info, folds, floor, _ = CMP.load_folds(export, scheme, 42, fold_file=fold_file)
    fo = folds[target_fold]
    arms = [
        CMP.make_kmer31_arm(export, floor=floor),
        CMP.make_protein_variant_arm(isolates_variants, target_genes=target_genes),
        CMP.make_burden_arm(isolates_variants, target_genes=target_genes, regions=regions, standardize=True),
        CMP.make_foundation_arm(
            FT.FoundationScoreAdapter(
                foundation_doc,
                export_meta=export.meta,
                fold_doc=fold_doc if fold_file is not None else None,
                standardize=True,
                pca_components=4,
            )
        ),
    ]
    arms.append(CMP.make_concat_arm("hybrid_all", list(arms)))

    captured: dict[str, dict[str, Any]] = {}
    for arm in arms:
        _, _, diag = CMP._evaluate_arm_fold(
            arm,
            export.y,
            fo,
            plan_info["inner_k"],
            CMP.DEFAULT_LAMBDA_GRID,
            CMP.DEFAULT_TOL,
            CMP.DEFAULT_MAX_ITER,
        )
        captured[arm.name] = diag
    return captured


def _assert_fold_artifacts_identical(
    tc: unittest.TestCase,
    clean: dict[str, dict[str, Any]],
    mutated: dict[str, dict[str, Any]],
) -> None:
    tc.assertEqual(set(clean.keys()), set(mutated.keys()))
    for arm_name in sorted(clean.keys()):
        c = clean[arm_name]
        m = mutated[arm_name]
        tc.assertEqual(c["picked_lambda"], m["picked_lambda"], f"{arm_name}: picked_lambda drifted")
        tc.assertEqual(c["intercept"], m["intercept"], f"{arm_name}: intercept drifted")
        tc.assertEqual(
            np.ascontiguousarray(c["coef"], dtype="<f8").tobytes(),
            np.ascontiguousarray(m["coef"], dtype="<f8").tobytes(),
            f"{arm_name}: weight vector bytes drifted",
        )
        enc_c = c["encoder"]
        enc_m = m["encoder"]
        if isinstance(enc_c, dict):
            for sub_name in sorted(enc_c.keys()):
                tc.assertEqual(
                    enc_c[sub_name].state_fingerprint(),
                    enc_m[sub_name].state_fingerprint(),
                    f"{arm_name}/{sub_name}: fitted encoder state drifted",
                )
        else:
            tc.assertEqual(
                enc_c.state_fingerprint(),
                enc_m.state_fingerprint(),
                f"{arm_name}: fitted encoder state drifted",
            )
            if isinstance(enc_c, FT.ProteinVariantEncoder):
                tc.assertEqual(enc_c.vocabulary_, enc_m.vocabulary_)
            elif isinstance(enc_c, FT.BurdenEncoder):
                tc.assertEqual(enc_c.mean_.tobytes(), enc_m.mean_.tobytes())
                tc.assertEqual(enc_c.scale_.tobytes(), enc_m.scale_.tobytes())
            elif isinstance(enc_c, FT.FoundationScoreAdapter):
                tc.assertEqual(enc_c.mean_.tobytes(), enc_m.mean_.tobytes())
                tc.assertEqual(enc_c.scale_.tobytes(), enc_m.scale_.tobytes())
                tc.assertEqual(enc_c.components_.tobytes(), enc_m.components_.tobytes())


class LeakageInvarianceTests(unittest.TestCase):
    def test_mutating_outer_test_rows_leaves_every_fitted_artifact_bit_identical(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])

            for scheme, fold_file in (("lineage", None), ("study-whole", fx["fold_file"])):
                _, folds, _, _ = CMP.load_folds(export, scheme, 42, fold_file=fold_file)
                for fo in folds:
                    f = fo["fold"]
                    with self.subTest(scheme=scheme, fold=f):
                        clean = _extract_fold_artifacts(
                            export,
                            fx["isolates_variants"],
                            fx["foundation_doc"],
                            fx["target_genes"],
                            fx["regions"],
                            scheme,
                            fold_file,
                            fx["fold_doc"],
                            target_fold=f,
                        )
                        mut_export, mut_vars, mut_fdoc = _mutate_outer_test_fold(
                            export,
                            fx["isolates_variants"],
                            fx["foundation_doc"],
                            fo["test"],
                        )
                        mutated = _extract_fold_artifacts(
                            mut_export,
                            mut_vars,
                            mut_fdoc,
                            fx["target_genes"],
                            fx["regions"],
                            scheme,
                            fold_file,
                            fx["fold_doc"],
                            target_fold=f,
                        )
                        _assert_fold_artifacts_identical(self, clean, mutated)


class ComparatorFoldIsolationTests(unittest.TestCase):
    """Direct tests catching comparator leaks (inner null rate, outer null rate, unused rows)."""

    def test_inner_null_rate_uses_inner_train_labels_only(self):
        # Outer train: 24 rows split into 3 inner folds of 8 rows each (7 R, 1 S per inner fold -> in_tr rate = 14/16 = 0.875).
        # Constant null prediction at 0.875 gives inner balanced log-loss = -0.5*(ln(0.875)+ln(0.125)) = 1.1065.
        # Outer test: 24 rows (0 R, 24 S -> global y has 21 R, 27 S = 0.4375 -> balanced log-loss = 0.7010!).
        n_tr = 24
        n_te = 24
        n = n_tr + n_te
        y = np.zeros(n, dtype=bool)
        inner = np.full(n, -1, dtype=np.int64)
        for j in range(3):
            base = j * 8
            y[base : base + 7] = True
            y[base + 7] = False
            inner[base : base + 8] = j
        # Outer test labels: heavily susceptible so global prevalence sits near 0.5 while inner-train prevalence is 0.875.
        y[n_tr : n_tr + 3] = True
        y[n_tr + 3 :] = False

        train_mask = np.zeros(n, dtype=bool)
        train_mask[:n_tr] = True
        test_mask = ~train_mask
        fo = {"fold": 0, "train": train_mask, "test": test_mask, "inner": inner}

        # Construct a 1D feature with small conflicting signs across inner folds:
        # At lam=1.0, each inner split fits a small non-null weight predicting slightly
        # wrong on inner validation, giving pooled balanced log-loss ~0.72 (strictly
        # between the leaked global null loss ~0.693 and the true inner-train null loss
        # 1.1065). At lam=1e12, coef shrinks below ZERO_COEF_TOL=1e-12 -> null_fit=True.
        # Clean code uses inner-train prevalence 14/16=0.875 (loss 1.1065 > 0.72) and
        # picks 1.0; leaking global prevalence 24/48=0.50 (loss 0.6931 < 0.72) would
        # wrongly pick 1e12.
        x = np.zeros(n, dtype=np.float64)
        x[0:7] = -0.5
        x[7] = 0.5
        x[8:15] = 0.2
        x[15] = -0.2
        x[16:23] = 0.2
        x[23] = -0.2

        arm = CMP.ArmSpec(
            "inner_null_probe",
            "synthetic_probe",
            lambda tr, ev, y_tr: (x[tr, None], x[ev, None], None),
        )
        grid = (1.0, 1e12)

        # Clean run: outer test has 3 R, 21 S -> global y = 24 R, 24 S (prevalence 0.50).
        row_a, _, diag_a = CMP._evaluate_arm_fold(arm, y, fo, 3, grid, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER)
        self.assertEqual(row_a["picked_lambda"], 1.0)

        # Mutated outer test labels: outer test flipped to 21 R, 3 S -> global y = 42 R, 6 S (prevalence 0.875).
        y_mut = y.copy()
        y_mut[test_mask] = ~y_mut[test_mask]
        row_b, _, diag_b = CMP._evaluate_arm_fold(arm, y_mut, fo, 3, grid, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER)
        self.assertEqual(row_b["picked_lambda"], 1.0)
        self.assertEqual(diag_a["picked_lambda"], diag_b["picked_lambda"])
        self.assertEqual(diag_a["coef"].tobytes(), diag_b["coef"].tobytes())

    def test_outer_null_rate_uses_outer_train_prevalence_only(self):
        # Outer train: 24 rows (18 R, 6 S -> prevalence 0.75).
        # Outer test: 24 rows (2 R, 22 S -> global y has 20 R, 28 S -> prevalence 20/48 = 0.4167 < 0.5).
        n_tr = 24
        n_te = 24
        n = n_tr + n_te
        y = np.zeros(n, dtype=bool)
        inner = np.full(n, -1, dtype=np.int64)
        for j in range(3):
            base = j * 8
            y[base : base + 6] = True
            y[base + 6 : base + 8] = False
            inner[base : base + 8] = j
        y[n_tr : n_tr + 2] = True
        y[n_tr + 2 :] = False

        train_mask = np.zeros(n, dtype=bool)
        train_mask[:n_tr] = True
        test_mask = ~train_mask
        fo = {"fold": 0, "train": train_mask, "test": test_mask, "inner": inner}

        null_arm = CMP.ArmSpec(
            "outer_null_probe",
            "synthetic_null",
            lambda tr, ev, y_tr: (
                np.zeros((tr.shape[0], 0), dtype=np.float64),
                np.zeros((ev.shape[0], 0), dtype=np.float64),
                None,
            ),
        )
        row, te_scores, _ = CMP._evaluate_arm_fold(
            null_arm, y, fo, 3, CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        self.assertEqual(row["null_fit"], 1)
        np.testing.assert_allclose(te_scores, np.full(n_te, 0.75), atol=1e-12)
        # At score 0.75 >= 0.5, all 24 test rows are called resistant (tp=2, fp=22, tn=0, fn=0).
        self.assertEqual(row["calls"]["tp"], 2)
        self.assertEqual(row["calls"]["fp"], 22)
        self.assertEqual(row["calls"]["tn"], 0)
        self.assertEqual(row["calls"]["fn"], 0)
        expected_loss = 2 * (-math.log(0.75)) + 22 * (-math.log(0.25))
        self.assertAlmostEqual(row["calls"]["loss_sum"], expected_loss, places=10)

        # Mutating outer test labels must leave null-fit test scores identical.
        y_mut = y.copy()
        y_mut[test_mask] = ~y_mut[test_mask]
        _, te_scores_mut, _ = CMP._evaluate_arm_fold(
            null_arm, y_mut, fo, 3, CMP.DEFAULT_LAMBDA_GRID, CMP.DEFAULT_TOL, CMP.DEFAULT_MAX_ITER
        )
        np.testing.assert_array_equal(te_scores, te_scores_mut)

    def test_study_whole_unused_rows_do_not_enter_training(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            export = CMP.ExportDataset(fx["export_dir"])

            # Put the last 9 samples in "unused" and split the first 36 across 3 balanced study folds (12 each).
            samples = list(export.samples)
            unused_ids = samples[36:]
            unused_mask = np.zeros(export.n, dtype=bool)
            unused_mask[36:] = True
            fold_doc = {
                "format": "grm-fold-file-v1",
                "dataset": fx["dataset_id"],
                "scheme": "study-whole",
                "test": [samples[0:12], samples[12:24], samples[24:36]],
                "train": [],
                "unused": unused_ids,
            }
            fold_path = td_path / "study_with_unused.json"
            fold_path.write_text(json.dumps(fold_doc, sort_keys=True, indent=2) + "\n", encoding="utf-8")

            _, folds, floor, _ = CMP.load_folds(export, "study-whole", 42, fold_file=fold_path)
            for fo in folds:
                self.assertFalse(bool(np.any(fo["train"] & unused_mask)))
                self.assertFalse(bool(np.any(fo["test"] & unused_mask)))
                self.assertTrue(bool(np.all(fo["inner"][unused_mask] == -1)))
                self.assertEqual(int(np.sum(fo["train"])), 24)
                self.assertEqual(int(np.sum(fo["test"])), 12)

            # Mutate ALL unused rows' labels, 31-mers, variants, and foundation embeddings:
            # fitted artifacts on every fold must stay bit-for-bit identical.
            mut_export, mut_vars, mut_fdoc = _mutate_outer_test_fold(
                export, fx["isolates_variants"], fx["foundation_doc"], unused_mask
            )
            for f in range(3):
                with self.subTest(fold=f):
                    clean = _extract_fold_artifacts(
                        export,
                        fx["isolates_variants"],
                        fx["foundation_doc"],
                        fx["target_genes"],
                        fx["regions"],
                        "study-whole",
                        fold_path,
                        fold_doc,
                        target_fold=f,
                    )
                    mutated = _extract_fold_artifacts(
                        mut_export,
                        mut_vars,
                        mut_fdoc,
                        fx["target_genes"],
                        fx["regions"],
                        "study-whole",
                        fold_path,
                        fold_doc,
                        target_fold=f,
                    )
                    _assert_fold_artifacts_identical(self, clean, mutated)


class LeakyEncoderControlTests(unittest.TestCase):
    """Refit five leaky encoders/selectors ourselves and prove invariance checks detect each."""

    def test_control1_full_cohort_variant_vocabulary_is_detected(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            _, folds, _, _ = CMP.load_folds(export, "lineage", 42)
            fo = folds[0]
            _, mut_vars, _ = _mutate_outer_test_fold(
                export, fx["isolates_variants"], fx["foundation_doc"], fo["test"]
            )
            e_clean = FT.ProteinVariantEncoder(target_genes=fx["target_genes"]).fit(fx["isolates_variants"])
            e_mut = FT.ProteinVariantEncoder(target_genes=fx["target_genes"]).fit(mut_vars)
            self.assertNotEqual(e_clean.vocabulary_, e_mut.vocabulary_)
            self.assertNotEqual(e_clean.state_fingerprint(), e_mut.state_fingerprint())

    def test_control2_full_cohort_burden_scaler_is_detected(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            _, folds, _, _ = CMP.load_folds(export, "lineage", 42)
            fo = folds[0]
            _, mut_vars, _ = _mutate_outer_test_fold(
                export, fx["isolates_variants"], fx["foundation_doc"], fo["test"]
            )
            b_clean = FT.BurdenEncoder(fx["target_genes"], regions=fx["regions"]).fit(fx["isolates_variants"])
            b_mut = FT.BurdenEncoder(fx["target_genes"], regions=fx["regions"]).fit(mut_vars)
            self.assertNotEqual(b_clean.mean_.tobytes(), b_mut.mean_.tobytes())
            self.assertNotEqual(b_clean.state_fingerprint(), b_mut.state_fingerprint())

    def test_control3_full_cohort_foundation_pca_is_detected(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            _, folds, _, _ = CMP.load_folds(export, "lineage", 42)
            fo = folds[0]
            _, _, mut_fdoc = _mutate_outer_test_fold(
                export, fx["isolates_variants"], fx["foundation_doc"], fo["test"]
            )
            all_idx = np.arange(export.n, dtype=np.int64)
            f_clean = FT.FoundationScoreAdapter(
                fx["foundation_doc"], export_meta=export.meta, pca_components=4
            ).fit(all_idx)
            f_mut = FT.FoundationScoreAdapter(
                mut_fdoc, export_meta=export.meta, pca_components=4
            ).fit(all_idx)
            self.assertNotEqual(f_clean.components_.tobytes(), f_mut.components_.tobytes())
            self.assertNotEqual(f_clean.state_fingerprint(), f_mut.state_fingerprint())

    def test_control4_outer_test_lambda_selection_is_detected(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            _, folds, _, _ = CMP.load_folds(export, "lineage", 42)
            fo = folds[0]
            tr_idx = np.flatnonzero(fo["train"])
            te_idx = np.flatnonzero(fo["test"])
            adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], export_meta=export.meta, pca_components=4)
            X_tr = adapter.fit_transform(tr_idx)
            X_te = adapter.transform(te_idx)

            def leaky_pick(y_te: np.ndarray) -> float:
                best = None
                for lam in CMP.DEFAULT_LAMBDA_GRID:
                    fit = CMP.fit_l2_logistic(X_tr, export.y[tr_idx], lam)
                    preds = CMP.predict_l2_logistic(X_te, fit["coef"], fit["intercept"])
                    loss = CMP.inner_balanced_log_loss(preds, y_te)
                    key = (round(loss, 12), -lam)
                    if best is None or key < best[0]:
                        best = (key, lam)
                assert best is not None
                return best[1]

            lam_clean = leaky_pick(export.y[te_idx])
            lam_flipped = leaky_pick(~export.y[te_idx])
            self.assertNotEqual(lam_clean, lam_flipped)

    def test_control5_outer_test_included_in_refit_is_detected(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            export = CMP.ExportDataset(fx["export_dir"])
            _, folds, _, _ = CMP.load_folds(export, "lineage", 42)
            fo = folds[0]
            all_idx = np.arange(export.n, dtype=np.int64)
            adapter = FT.FoundationScoreAdapter(fx["foundation_doc"], export_meta=export.meta, pca_components=4)
            X_all = adapter.fit_transform(all_idx)

            y_mut = export.y.copy()
            y_mut[fo["test"]] = ~y_mut[fo["test"]]
            fit_clean = CMP.fit_l2_logistic(X_all, export.y, 1.0)
            fit_mut = CMP.fit_l2_logistic(X_all, y_mut, 1.0)
            self.assertNotEqual(fit_clean["coef"].tobytes(), fit_mut["coef"].tobytes())


if __name__ == "__main__":
    unittest.main()
