"""SYNTHETIC unit tests for trainable mode (`scripts/bench/trainable.py`).

All datasets, feature matrices, fold files, and reference reports built here are
purely synthetic. Tests fold parity via `plans.py`, strict inside-outer-training-fold
screening and weighting (anti-leakage), per-inner-fold elasticnet screening,
mandatory export `selection_role`, no-executor refusal for `kover`, dual M-dataset
readings without refit, per-fold no_call/I/failure/log-loss accounting, cutoff
tie handling, and repo-root refusal on scratch OOF files.
"""

from __future__ import annotations

import copy
import json
import math
import tempfile
import traceback
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from scripts.bench.protocol import (
    BenchError,
    SELECTION_ROLE_EVAL_ONLY,
    SELECTION_ROLE_INTERNAL_CV,
    canonical_json_bytes,
    load_adapter,
    load_rev14_m_registry,
)
from scripts.bench.trainable import (
    CUTOFF,
    FoldFitContext,
    FoldPredictions,
    LOSS_CLIP,
    _default_library_fitter,
    _get_outside,
    fold_call_counts,
    run_trainable_dataset,
    scores_to_binary_calls,
    verify_fold_parity,
    write_oof_scratch,
)
from scripts.bench.vocab import DRUGS_RS, REPO_ROOT, drug_slug, load_vocabulary
from tests.bench.common import (
    build_matching_reference_docs,
    build_synthetic_export,
    build_synthetic_fold_file,
    pack_bitmatrix,
    synthetic_genome_ids,
)


def _synthetic_linear_fitter(ctx: FoldFitContext) -> FoldPredictions:
    """Deterministic training-only prototype fitter (requires numpy only).

    Computes class-balanced feature prevalence difference strictly on `ctx.fit_mask`,
    picks threshold on `ctx.hold_mask`, and predicts probabilities on `ctx.X_test`.
    """
    X_fit = ctx.X_train[ctx.fit_mask].astype(np.float64)
    y_fit = ctx.y_train[ctx.fit_mask]
    X_hold = ctx.X_train[ctx.hold_mask].astype(np.float64)
    y_hold = ctx.y_train[ctx.hold_mask]

    p_r = X_fit[y_fit].mean(axis=0)
    p_s = X_fit[~y_fit].mean(axis=0)
    w = p_r - p_s
    z_hold = X_hold @ w
    bias = float(-0.5 * (z_hold[y_hold].mean() + z_hold[~y_hold].mean()))
    z_test = ctx.X_test.astype(np.float64) @ w + bias
    probs = 1.0 / (1.0 + np.exp(-np.clip(z_test, -20.0, 20.0)))
    scores = tuple(float(p) for p in probs)
    calls = scores_to_binary_calls(scores, CUTOFF)
    return FoldPredictions(calls=calls, scores=scores, meta={"bias": bias, "w_sum": float(np.sum(np.abs(w)))})


class TrainableFoldParityTests(unittest.TestCase):
    def test_plans_py_fold_parity_passes_and_catches_single_swapped_genome(self):
        with tempfile.TemporaryDirectory() as tmp:
            ds_dir, meta, _ = build_synthetic_export(Path(tmp), n_samples=100, seed=42)
            ref_pick, ref_report, release_report = build_matching_reference_docs(meta, "lineage")

            ok = verify_fold_parity(
                ds_dir,
                42,
                scheme="lineage",
                reference_result_doc=ref_pick,
                reference_report_doc=ref_report,
                release_report_doc=release_report,
            )
            self.assertTrue(all(ok["checks"].values()))

            # Swap two SAME-CLASS genomes between two outer folds: class counts stay identical,
            # but plans.py genome-membership SHA-256 MUST catch it.
            swapped_report = copy.deepcopy(ref_report)
            tf = swapped_report["splits"][0]["test_fold"]
            y = meta["resistant"]
            i0 = next(i for i in range(len(tf)) if tf[i] == 0 and y[i])
            i1 = next(i for i in range(len(tf)) if tf[i] == 1 and y[i])
            tf[i0], tf[i1] = tf[i1], tf[i0]
            with self.assertRaisesRegex(BenchError, "membership differs"):
                verify_fold_parity(
                    ds_dir,
                    42,
                    scheme="lineage",
                    reference_result_doc=ref_pick,
                    reference_report_doc=swapped_report,
                )

            # Corrupt fold class count -> caught by result_shape
            bad_pick = copy.deepcopy(ref_pick)
            bad_pick["folds"][0]["test_resistant"] += 1
            with self.assertRaisesRegex(BenchError, "counts by class differ"):
                verify_fold_parity(ds_dir, 42, scheme="lineage", reference_result_doc=bad_pick)

            # Corrupt release input_fingerprint -> caught
            bad_rel = dict(release_report, input_fingerprint="0" * 32)
            with self.assertRaisesRegex(BenchError, "input_fingerprint differs"):
                verify_fold_parity(ds_dir, 42, scheme="lineage", release_report_doc=bad_rel)


class TrainableExecutionAndLeakageTests(unittest.TestCase):
    def test_trainable_runs_on_lineage_study_whole_and_time_splits(self):
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            ds_dir, meta, _ = build_synthetic_export(tdir, n_samples=100, seed=42)
            ref_pick, ref_report, release_report = build_matching_reference_docs(meta, "lineage")
            ff_study = build_synthetic_fold_file(tdir / "study.json", meta, scheme="study-whole", n_test_folds=2, n_unused=4)
            ff_time = build_synthetic_fold_file(tdir / "time.json", meta, scheme="time", n_test_folds=1, n_unused=4)

            for tool in ("xgboost", "lightgbm", "elasticnet"):
                adapter = load_adapter(tool)
                res_lin = run_trainable_dataset(
                    adapter,
                    ds_dir,
                    "lineage",
                    42,
                    fitter=_synthetic_linear_fitter,
                    reference_result_doc=ref_pick,
                    reference_report_doc=ref_report,
                    release_report_doc=release_report,
                )
                self.assertEqual(len(res_lin["folds"]), 5)
                self.assertEqual(sum(f["n"] for f in res_lin["folds"]), 100)
                self.assertTrue(all("loss_sum" in f for f in res_lin["folds"]))
                self.assertFalse(res_lin["in_m"])
                self.assertIsNone(res_lin["folds_without_i_records"])

            # kover without caller fitter is refused cleanly (Finding 4)
            kover = load_adapter("kover")
            self.assertFalse(kover.executor_available)
            with self.assertRaisesRegex(BenchError, "no built-in executor"):
                run_trainable_dataset(kover, ds_dir, "lineage", 42)
            # kover still accepts an explicit caller-supplied fitter
            res_kover = run_trainable_dataset(kover, ds_dir, "lineage", 42, fitter=_synthetic_linear_fitter)
            self.assertEqual(len(res_kover["folds"]), 5)

            # study-whole and time fold-file plans
            xgb = load_adapter("xgboost")
            res_study = run_trainable_dataset(xgb, ds_dir, "study-whole", 42, fold_file=ff_study, fitter=_synthetic_linear_fitter)
            self.assertEqual(len(res_study["folds"]), 2)
            self.assertEqual(sum(f["n"] for f in res_study["folds"]), 96)
            self.assertIsNotNone(res_study["fold_file_sha256"])

            res_time = run_trainable_dataset(xgb, ds_dir, "time", 42, fold_file=ff_time, fitter=_synthetic_linear_fitter)
            self.assertEqual(len(res_time["folds"]), 1)
            self.assertIsNotNone(res_time["fold_file_sha256"])

    def test_duplicate_group_split_across_train_and_test_is_refused(self):
        """Kills planted fault T03: fold file splitting a duplicate group across train/test stops."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            ds_dir, meta, _ = build_synthetic_export(tdir, n_samples=100, seed=42)
            ff = build_synthetic_fold_file(tdir / "time.json", meta, scheme="time", n_test_folds=1, n_unused=4)
            ff_doc = json.loads(ff.read_text(encoding="utf-8"))
            idx_of = {g: i for i, g in enumerate(meta["samples"])}
            dup_pair = [idx_of[ff_doc["train"][0]], idx_of[ff_doc["test"][0][0]]]

            # Rewrite export metadata declaring this train/test pair as duplicates
            meta_dup = copy.deepcopy(meta)
            meta_dup["duplicates"] = [dup_pair]
            (ds_dir / "dataset.json").write_bytes(canonical_json_bytes(meta_dup))

            xgb = load_adapter("xgboost")
            with self.assertRaisesRegex(BenchError, "duplicate group"):
                run_trainable_dataset(xgb, ds_dir, "time", 42, fold_file=ff, fitter=_synthetic_linear_fitter)

    def test_strict_anti_leakage_screen_never_reads_test_labels_above_4000_features(self):
        """Kills planted fault T07: with >4,000 candidate features on a fold file,
        flipping every outer test label MUST leave the screened training matrix
        and predicted test scores bit-for-bit identical."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            n_samples = 100
            n_features = 4080
            ds_dir_a, meta_a, X_rows = build_synthetic_export(
                tdir / "a",
                n_samples=n_samples,
                n_features=n_features,
                seed=42,
            )
            ff_a = build_synthetic_fold_file(tdir / "ff_a.json", meta_a, scheme="time", n_test_folds=1, n_unused=4)
            ff_doc = json.loads(ff_a.read_text(encoding="utf-8"))
            test_idx = [i for i, g in enumerate(meta_a["samples"]) if g in set(ff_doc["test"][0])]
            train_idx = [i for i, g in enumerate(meta_a["samples"]) if g in set(ff_doc["train"])]

            # Craft 80 features (rows 4000..4079) that are constant-random/uncorrelated on train
            # but perfectly match test labels so leaking test labels into screening changes top 4000.
            X_mod = X_rows.copy()
            y_a = np.array(meta_a["resistant"], dtype=bool)
            for row_i in range(4000, n_features):
                # Balanced 50/50 within train_r and train_s -> chi2 == 0 on train!
                tr_r = [i for i in train_idx if y_a[i]]
                tr_s = [i for i in train_idx if not y_a[i]]
                X_mod[row_i, :] = 0
                for pos, idx in enumerate(tr_r):
                    X_mod[row_i, idx] = pos % 2
                for pos, idx in enumerate(tr_s):
                    X_mod[row_i, idx] = pos % 2
                for idx in test_idx:
                    X_mod[row_i, idx] = int(y_a[idx]) if (row_i % 2 == 0) else int(not y_a[idx])

            raw_bytes, _, mat_sha = pack_bitmatrix(X_mod)
            (ds_dir_a / "matrix.bin").write_bytes(raw_bytes)
            meta_a["matrix_sha256"] = mat_sha
            (ds_dir_a / "dataset.json").write_bytes(canonical_json_bytes(meta_a))

            # Build export B with identical matrix but EVERY test genome's label flipped
            ds_dir_b = tdir / "b" / meta_a["id"]
            ds_dir_b.mkdir(parents=True, exist_ok=True)
            (ds_dir_b / "matrix.bin").write_bytes(raw_bytes)
            meta_b = copy.deepcopy(meta_a)
            for idx in test_idx:
                meta_b["resistant"][idx] = not meta_b["resistant"][idx]
            (ds_dir_b / "dataset.json").write_bytes(canonical_json_bytes(meta_b))

            captured_a: list[tuple[np.ndarray, FoldPredictions]] = []
            captured_b: list[tuple[np.ndarray, FoldPredictions]] = []

            def spy_fitter(bucket):
                def _fit(ctx: FoldFitContext) -> FoldPredictions:
                    preds = _synthetic_linear_fitter(ctx)
                    bucket.append((ctx.X_train.copy(), preds))
                    return preds
                return _fit

            adapter = load_adapter("lightgbm")
            run_trainable_dataset(adapter, ds_dir_a, "time", 42, fold_file=ff_a, fitter=spy_fitter(captured_a))
            run_trainable_dataset(adapter, ds_dir_b, "time", 42, fold_file=ff_a, fitter=spy_fitter(captured_b))

            self.assertEqual(len(captured_a), 1)
            self.assertEqual(len(captured_b), 1)
            self.assertEqual(captured_a[0][0].shape[1], 4000)
            np.testing.assert_array_equal(captured_a[0][0], captured_b[0][0])
            self.assertEqual(captured_a[0][1].scores, captured_b[0][1].scores)
            self.assertEqual(captured_a[0][1].calls, captured_b[0][1].calls)

    def test_fit_sample_weights_come_strictly_from_fit_mask_not_whole_train_fold(self):
        """Kills planted fault T08: `ctx.sample_weights_fit` balances on `fit_mask`, NOT `train`."""
        with tempfile.TemporaryDirectory() as tmp:
            ds_dir, meta, _ = build_synthetic_export(Path(tmp), n_samples=100, seed=42)
            # Skew holdout of lineage fold 0 so fit and train have different R/S proportions
            lin_split = next(s for s in meta["splits"] if s["plan"]["scheme"] == "lineage")
            plan = lin_split["plan"]
            outer = plan["outer"]
            y = meta["resistant"]
            tr0 = [i for i in range(len(outer)) if outer[i] != 0]
            tr0_r = [i for i in tr0 if y[i]]
            tr0_s = [i for i in tr0 if not y[i]]
            # Put 14 R and only 2 S into holdout -> fit has (40-14=26) R and (40-2=38) S (imbalanced!)
            plan["holdouts"][0]["gbt"] = sorted(tr0_r[:14] + tr0_s[:2])
            body = {k: v for k, v in plan.items() if k != "sha256"}
            import hashlib
            plan["sha256"] = hashlib.sha256(
                json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
            ).hexdigest()
            (ds_dir / "dataset.json").write_bytes(canonical_json_bytes(meta))

            seen: list[FoldFitContext] = []

            def capture(ctx: FoldFitContext) -> FoldPredictions:
                seen.append(ctx)
                return _synthetic_linear_fitter(ctx)

            xgb = load_adapter("xgboost")
            run_trainable_dataset(xgb, ds_dir, "lineage", 42, fitter=capture)
            ctx0 = next(c for c in seen if c.fold == 0)
            outside = _get_outside()
            expected_fit_w = outside.class_weights(ctx0.y_train, ctx0.fit_mask)
            expected_train_w = outside.class_weights(ctx0.y_train, np.ones_like(ctx0.y_train, dtype=bool))
            # Confirm the test setup genuinely separates fit weights from whole-train weights
            self.assertFalse(np.allclose(expected_fit_w, expected_train_w))
            np.testing.assert_allclose(ctx0.sample_weights_fit, expected_fit_w, rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(ctx0.sample_weights_train, expected_train_w, rtol=1e-12, atol=1e-12)

    def test_elasticnet_screens_strictly_inside_each_inner_cv_fold(self):
        """Finding 19: elasticnet screens features strictly inside each inner CV fold
        (`train & (inner != j)`), never leaking held-out inner fold labels into its screen."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            n_samples = 100
            n_features = 4080
            ds_dir_a, meta_a, X_rows = build_synthetic_export(
                tdir / "a",
                n_samples=n_samples,
                n_features=n_features,
                seed=42,
            )
            lin_split = next(s for s in meta_a["splits"] if s["plan"]["scheme"] == "lineage")
            inner0 = lin_split["plan"]["inner"][0]
            outer = lin_split["plan"]["outer"]
            y_a = np.array(meta_a["resistant"], dtype=bool)
            held_j0 = [i for i in range(n_samples) if outer[i] != 0 and inner0[i] == 0]
            fit_j0 = [i for i in range(n_samples) if outer[i] != 0 and inner0[i] in (1, 2)]

            # Craft rows 4000..4079 with zero signal on fit_j0 (chi2 == 0)
            # but perfect signal on held_j0 (so outer train screen includes them while inner fold 0 excludes them!)
            X_mod = X_rows.copy()
            fit_r = [i for i in fit_j0 if y_a[i]]
            fit_s = [i for i in fit_j0 if not y_a[i]]
            for row_i in range(4000, n_features):
                X_mod[row_i, :] = 0
                for pos, idx in enumerate(fit_r):
                    X_mod[row_i, idx] = pos % 2
                for pos, idx in enumerate(fit_s):
                    X_mod[row_i, idx] = pos % 2
                for idx in held_j0:
                    X_mod[row_i, idx] = int(y_a[idx]) if (row_i % 2 == 0) else int(not y_a[idx])

            raw_bytes, _, mat_sha = pack_bitmatrix(X_mod)
            (ds_dir_a / "matrix.bin").write_bytes(raw_bytes)
            meta_a["matrix_sha256"] = mat_sha
            (ds_dir_a / "dataset.json").write_bytes(canonical_json_bytes(meta_a))

            # Update fold 0's outer screen using chi-square on the full outer training fold
            outside = _get_outside()
            ex_a = outside.Export(str(ds_dir_a))
            train0_mask = np.array([o != 0 for o in outer], dtype=bool)
            n_cand, outer_tops = outside.screen_fold(ex_a.x, train0_mask, y_a, meta_a["min_support"], {"train": train0_mask})
            lin_split["screens"][0]["n_candidates"] = int(n_cand)
            lin_split["screens"][0]["screened_rows"] = [int(r) for r in outer_tops["train"]]
            (ds_dir_a / "dataset.json").write_bytes(canonical_json_bytes(meta_a))

            # Build export B with IDENTICAL fixed inner fold assignments, flipping EVERY label
            # in held-out inner fold 0 of outer fold 0 (both classes remain present in held_j0).
            ds_dir_b = tdir / "b" / meta_a["id"]
            ds_dir_b.mkdir(parents=True, exist_ok=True)
            (ds_dir_b / "matrix.bin").write_bytes(raw_bytes)
            meta_b = copy.deepcopy(meta_a)
            for idx in held_j0:
                meta_b["resistant"][idx] = not meta_b["resistant"][idx]
            (ds_dir_b / "dataset.json").write_bytes(canonical_json_bytes(meta_b))

            inner_a: list[np.ndarray] = []
            inner_b: list[np.ndarray] = []
            outer_a: list[np.ndarray] = []

            def spy(inner_bucket, outer_bucket=None):
                def _fit(ctx: FoldFitContext) -> FoldPredictions:
                    if ctx.fold == 0:
                        self.assertIsNotNone(ctx.inner_X_train)
                        self.assertEqual(len(ctx.inner_X_train), 3)
                        inner_bucket.append(ctx.inner_X_train[0].copy())
                        if outer_bucket is not None:
                            outer_bucket.append(ctx.X_train.copy())
                    return _synthetic_linear_fitter(ctx)
                return _fit

            enet = load_adapter("elasticnet")
            run_trainable_dataset(enet, ds_dir_a, "lineage", 42, fitter=spy(inner_a, outer_a))
            run_trainable_dataset(enet, ds_dir_b, "lineage", 42, fitter=spy(inner_b))

            # Inner fold 0's screened matrix MUST NOT change when held-out inner fold 0's labels flip!
            np.testing.assert_array_equal(inner_a[0], inner_b[0])
            # And inner fold 0's screened matrix strictly differs from outer training fold's screen
            self.assertFalse(np.array_equal(inner_a[0], outer_a[0]))

    def test_selection_role_read_from_export_and_evaluation_only_refused(self):
        """Finding 16: role comes from export dataset.json; missing, unknown, conflicting,
        and evaluation_only roles are all refused. When the export reader stops, the stop
        names the export_dir field and the error's type, never the export's revision or path."""
        adapter = load_adapter("xgboost")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # 1. Missing selection_role in export dataset.json -> refused even if caller passes internal_cv
            ds_missing, _, _ = build_synthetic_export(tdir / "missing", n_samples=100, seed=42, selection_role=None)
            with self.assertRaisesRegex(BenchError, "missing required selection_role"):
                run_trainable_dataset(adapter, ds_missing, "lineage", 42, fitter=_synthetic_linear_fitter)
            with self.assertRaisesRegex(BenchError, "missing required selection_role"):
                run_trainable_dataset(
                    adapter,
                    ds_missing,
                    "lineage",
                    42,
                    selection_role=SELECTION_ROLE_INTERNAL_CV,
                    fitter=_synthetic_linear_fitter,
                )

            # 2. Export marked evaluation_only -> refused EVEN IF caller omits selection_role!
            ds_eval, _, _ = build_synthetic_export(
                tdir / "eval_only",
                n_samples=100,
                seed=42,
                selection_role=SELECTION_ROLE_EVAL_ONLY,
            )
            with self.assertRaisesRegex(BenchError, "evaluation_only"):
                run_trainable_dataset(adapter, ds_eval, "lineage", 42, fitter=_synthetic_linear_fitter)

            # 3. Export with unknown selection_role -> refused
            ds_bad, _, _ = build_synthetic_export(tdir / "bad_role", n_samples=100, seed=42, selection_role="mystery_role")
            with self.assertRaisesRegex(BenchError, "unknown export selection_role"):
                run_trainable_dataset(adapter, ds_bad, "lineage", 42, fitter=_synthetic_linear_fitter)

            # 4. Caller conflict with export role -> refused
            ds_ok, _, _ = build_synthetic_export(tdir / "ok", n_samples=100, seed=42, selection_role=SELECTION_ROLE_INTERNAL_CV)
            with self.assertRaisesRegex(BenchError, "conflicts"):
                run_trainable_dataset(
                    adapter,
                    ds_ok,
                    "lineage",
                    42,
                    selection_role=SELECTION_ROLE_EVAL_ONLY,
                    fitter=_synthetic_linear_fitter,
                )

            # 5. The export reader's stop names the field and the error's type, never the revision or the path.
            ds_rev, meta_rev, _ = build_synthetic_export(tdir / "rev_id", n_samples=100, seed=42)
            gid = str(meta_rev["samples"][0])
            (ds_rev / "dataset.json").write_bytes(canonical_json_bytes(dict(meta_rev, evaluation_revision=gid)))
            for case, export_dir, err_type in (
                ("revision_holds_id", ds_rev, "Refuse"),
                ("path_holds_id", tdir / f"absent_{gid}", "FileNotFoundError"),
            ):
                with self.subTest(export_reader_stop=case):
                    with self.assertRaises(BenchError) as ctx:
                        run_trainable_dataset(adapter, export_dir, "lineage", 42, fitter=_synthetic_linear_fitter)
                    self.assertEqual(
                        str(ctx.exception), f"cannot load export_dir: the export reader stopped with {err_type}"
                    )
                    printed = "".join(traceback.format_exception(ctx.exception))
                    self.assertNotIn(gid, printed)
                    self.assertNotIn(str(tdir), printed)
                    # The reader's error is neither the stop's cause nor kept as its context.
                    self.assertIsNone(ctx.exception.__cause__)
                    self.assertIsNone(ctx.exception.__context__)

    def test_m_dataset_dual_reading_without_refit(self):
        """Finding 7 + Ruling 163 Finding 13: marked M trainable dataset computes
        folds_without_i_records with zero refitting (fitter called once per fold),
        both when `in_m=True` is explicit on an outside-table or held M dataset and
        when `in_m` is unset (`None`) on a committed M dataset; unknown dataset with
        `in_m=None` stops."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # 1. Explicit in_m=True on an outside-table dataset
            ds_dir, meta, _ = build_synthetic_export(
                tdir / "explicit",
                species_slug="vibrio_cholerae",
                antibiotic="meropenem",
                n_samples=100,
                seed=42,
            )
            i_ids = meta["samples"][:10]
            call_count = {"n": 0}

            def counting_fitter(ctx: FoldFitContext) -> FoldPredictions:
                call_count["n"] += 1
                return _synthetic_linear_fitter(ctx)

            xgb = load_adapter("xgboost")
            res = run_trainable_dataset(
                xgb,
                ds_dir,
                "lineage",
                42,
                fitter=counting_fitter,
                in_m=True,
                i_record_genome_ids=i_ids,
            )
            # 5 outer folds -> fitter called EXACTLY 5 times (zero refit for second reading!)
            self.assertEqual(call_count["n"], 5)
            self.assertTrue(res["in_m"])
            self.assertIsNotNone(res["folds_without_i_records"])
            self.assertEqual(len(res["folds_without_i_records"]), 5)
            self.assertEqual(sum(f["n"] for f in res["folds"]), 100)
            self.assertEqual(sum(f["n"] for f in res["folds_without_i_records"]), 90)
            self.assertEqual(res["m_dropped_counts"]["dropped_n"], 10)

            # Marked M without i_record_genome_ids -> refused
            with self.assertRaisesRegex(BenchError, "i_record_genome_ids"):
                run_trainable_dataset(xgb, ds_dir, "lineage", 42, fitter=counting_fitter, in_m=True)

            # 2. Finding 13: committed M dataset (escherichia_coli__ciprofloxacin) with in_m UNSET (None)
            # auto-loads in_m=True from committed registry and computes both readings with zero refit!
            ds_m, meta_m, _ = build_synthetic_export(
                tdir / "auto_m",
                species_slug="escherichia_coli",
                antibiotic="ciprofloxacin",
                n_samples=100,
                seed=42,
            )
            call_count["n"] = 0
            res_auto = run_trainable_dataset(
                xgb,
                ds_m,
                "lineage",
                42,
                fitter=counting_fitter,
                i_record_genome_ids=meta_m["samples"][:8],
            )
            self.assertEqual(call_count["n"], 5)
            self.assertTrue(res_auto["in_m"])
            self.assertEqual(res_auto["m_dropped_counts"]["dropped_n"], 8)
            self.assertEqual(sum(f["n"] for f in res_auto["folds_without_i_records"]), 92)
            # Without i_record_genome_ids on committed M dataset when in_m is unset -> refused
            with self.assertRaisesRegex(BenchError, "i_record_genome_ids"):
                run_trainable_dataset(xgb, ds_m, "lineage", 42, fitter=counting_fitter)

            # 3. Finding 13: dataset outside committed 274-dataset table with in_m unset -> refused!
            with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                run_trainable_dataset(xgb, ds_dir, "lineage", 42, fitter=counting_fitter)
            # Explicit in_m=False on dataset outside committed table is accepted
            res_unk = run_trainable_dataset(xgb, ds_dir, "lineage", 42, fitter=counting_fitter, in_m=False)
            self.assertFalse(res_unk["in_m"])

    def test_ruling165_p10_outside_cohort_i_ids_refused_and_empty_passes(self):
        """Kills P10 (F59 trainable.py:630): an I-record ID list containing any genome
        outside the export cohort is refused; empty list/set passes on held M dataset."""
        xgb = load_adapter("xgboost")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            ds_m, meta_m, _ = build_synthetic_export(
                tdir / "auto_m_p10",
                species_slug="escherichia_coli",
                antibiotic="ciprofloxacin",
                n_samples=100,
                seed=42,
            )
            bad_i_ids = [meta_m["samples"][0], "syn_outside_export_cohort_9999"]
            with self.assertRaisesRegex(BenchError, "outside export cohort"):
                run_trainable_dataset(
                    xgb,
                    ds_m,
                    "lineage",
                    42,
                    fitter=_synthetic_linear_fitter,
                    i_record_genome_ids=bad_i_ids,
                )
            # Also refused with explicit in_m=True on an outside-table dataset
            ds_out, meta_out, _ = build_synthetic_export(
                tdir / "out_p10",
                species_slug="vibrio_cholerae",
                antibiotic="meropenem",
                n_samples=100,
                seed=42,
            )
            with self.assertRaisesRegex(BenchError, "outside export cohort"):
                run_trainable_dataset(
                    xgb,
                    ds_out,
                    "lineage",
                    42,
                    fitter=_synthetic_linear_fitter,
                    in_m=True,
                    i_record_genome_ids=[meta_out["samples"][0], "syn_outside_export_cohort_8888"],
                )
            # Empty list [] and empty set() pass cleanly on held M dataset
            res_empty = run_trainable_dataset(
                xgb,
                ds_m,
                "lineage",
                42,
                fitter=_synthetic_linear_fitter,
                i_record_genome_ids=[],
            )
            self.assertTrue(res_empty["in_m"])
            self.assertEqual(res_empty["m_dropped_counts"]["dropped_n"], 0)
            self.assertEqual(sum(f["n"] for f in res_empty["folds_without_i_records"]), 100)

    def test_conflicting_in_m_refused_all_36_held_m_and_non_m_in_run_trainable_dataset(self):
        """Pre-review fix: run_trainable_dataset refuses in_m=False on all 36 held M
        datasets and refuses in_m=True on committed non-M datasets with ValueError,
        accepts matching explicit marks, and still serves outside-table datasets
        with explicit bool in_m."""
        xgb = load_adapter("xgboost")
        amr = load_adapter("amrfinderplus")
        vocab = load_vocabulary(DRUGS_RS)
        slug_to_ab = {drug_slug(ab): ab for ab in vocab.drugs}
        all_274, m_36 = load_rev14_m_registry()
        self.assertEqual(len(all_274), 274)
        self.assertEqual(len(m_36), 36)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # Build one base synthetic export once and clone its matrix.bin / structure per dataset
            base_dir, base_meta, _ = build_synthetic_export(
                tdir / "base",
                species_slug="escherichia_coli",
                antibiotic="tetracycline",
                n_samples=60,
                n_features=16,
                k_folds=3,
                seed=42,
            )
            base_matrix_bytes = (base_dir / "matrix.bin").read_bytes()

            def _make_export_for(tag: str, ds_id: str, sp: str, ab: str) -> tuple[Path, dict]:
                exp_dir = tdir / tag
                exp_dir.mkdir(parents=True, exist_ok=True)
                (exp_dir / "matrix.bin").write_bytes(base_matrix_bytes)
                meta = copy.deepcopy(base_meta)
                meta["id"] = ds_id
                meta["species_slug"] = sp
                meta["antibiotic"] = ab
                (exp_dir / "dataset.json").write_bytes(canonical_json_bytes(meta))
                return exp_dir, meta

            # 1. All 36 held M datasets: in_m=False refused with ValueError
            checked_m = 0
            for idx, ds_id in enumerate(sorted(m_36)):
                sp, ab_slug = ds_id.split("__", 1)
                ab = slug_to_ab.get(ab_slug)
                if ab is None:
                    ab = next(
                        cd
                        for (s, cd) in amr.species_support
                        if s == sp and drug_slug(cd) == ab_slug
                    )
                exp_dir, _ = _make_export_for(f"m_{idx:02d}", ds_id, sp, ab)
                with self.subTest(held_m_dataset=ds_id):
                    for i_arg in (None, []):
                        with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=False"):
                            run_trainable_dataset(
                                xgb,
                                exp_dir,
                                "lineage",
                                42,
                                fitter=_synthetic_linear_fitter,
                                in_m=False,
                                i_record_genome_ids=i_arg,
                            )
                checked_m += 1
            self.assertEqual(checked_m, 36)

            # Matching explicit in_m=True passes on held M datasets (including 36th dataset)
            for tag, ds_id, sp, ab in (
                ("m_match_0", "staphylococcus_aureus__vancomycin", "staphylococcus_aureus", "vancomycin"),
                ("m_match_1", "escherichia_coli__ciprofloxacin", "escherichia_coli", "ciprofloxacin"),
            ):
                exp_dir, _ = _make_export_for(tag, ds_id, sp, ab)
                res_ok = run_trainable_dataset(
                    xgb,
                    exp_dir,
                    "lineage",
                    42,
                    fitter=_synthetic_linear_fitter,
                    in_m=True,
                    i_record_genome_ids=[],
                )
                self.assertIs(res_ok["in_m"], True)
                self.assertEqual(len(res_ok["folds_without_i_records"]), 3)

            # 2. Committed non-M datasets (from the 238): in_m=True refused with ValueError;
            #    matching in_m=False passes.
            non_m_samples = (
                ("escherichia_coli__tetracycline", "escherichia_coli", "tetracycline"),
                ("klebsiella_pneumoniae__ciprofloxacin", "klebsiella_pneumoniae", "ciprofloxacin"),
                ("staphylococcus_aureus__erythromycin", "staphylococcus_aureus", "erythromycin"),
            )
            for idx, (ds_id, sp, ab) in enumerate(non_m_samples):
                self.assertIn(ds_id, all_274 - m_36)
                exp_dir, _ = _make_export_for(f"nm_{idx:02d}", ds_id, sp, ab)
                with self.subTest(non_m_dataset=ds_id):
                    with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=True"):
                        run_trainable_dataset(
                            xgb,
                            exp_dir,
                            "lineage",
                            42,
                            fitter=_synthetic_linear_fitter,
                            in_m=True,
                            i_record_genome_ids=[],
                        )
                    res_nm = run_trainable_dataset(
                        xgb,
                        exp_dir,
                        "lineage",
                        42,
                        fitter=_synthetic_linear_fitter,
                        in_m=False,
                    )
                    self.assertIs(res_nm["in_m"], False)
                    self.assertIsNone(res_nm["folds_without_i_records"])

            # 3. Outside-table dataset: in_m=None refused, explicit in_m=True and in_m=False pass
            unk_dir, unk_meta = _make_export_for(
                "unk", "vibrio_cholerae__meropenem", "vibrio_cholerae", "meropenem"
            )
            with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                run_trainable_dataset(xgb, unk_dir, "lineage", 42, fitter=_synthetic_linear_fitter)
            res_u_true = run_trainable_dataset(
                xgb,
                unk_dir,
                "lineage",
                42,
                fitter=_synthetic_linear_fitter,
                in_m=True,
                i_record_genome_ids=unk_meta["samples"][:4],
            )
            self.assertIs(res_u_true["in_m"], True)
            self.assertEqual(res_u_true["m_dropped_counts"]["dropped_n"], 4)
            res_u_false = run_trainable_dataset(
                xgb,
                unk_dir,
                "lineage",
                42,
                fitter=_synthetic_linear_fitter,
                in_m=False,
            )
            self.assertIs(res_u_false["in_m"], False)
            self.assertIsNone(res_u_false["folds_without_i_records"])

            # 4. Non-bool in_m refused with ValueError
            for bad_in_m in (0, 1, "false"):
                with self.assertRaisesRegex(ValueError, "in_m must be bool or None"):
                    run_trainable_dataset(
                        xgb,
                        unk_dir,
                        "lineage",
                        42,
                        fitter=_synthetic_linear_fitter,
                        in_m=bad_in_m,  # type: ignore[arg-type]
                    )

            # 5. From the revision stop to the I-record stop, a name or selection role that holds one of the export's
            #    sample IDs, or one of the I-record IDs read as text, prints `redacted`, and the in_m check reads the
            #    same IDs; a clean name or role still prints. A text I-record argument counts as 1 ID.
            samples = [str(g) for g in base_meta["samples"]]
            outside_gid = synthetic_genome_ids(1, seed=4437, prefix="syn_tr")[0]
            self.assertNotIn(outside_gid, samples)
            unk = "vibrio_cholerae__meropenem"
            named = f"{unk}_{samples[0]}"
            i_named = f"{unk}_{outside_gid}"
            tail_out = (
                "is outside the committed rev14 M-mark table (274 datasets); "
                "caller must explicitly state in_m=True or in_m=False"
            )
            i_tail = "i_record_genome_ids for second reading (docs/assumption-plan-corrections.md)"
            conflict = "caller selection_role 'evaluation_only' conflicts with export selection_role 'internal_cv'"
            outside_tail = "i_record_genome_ids contains genome(s) outside export cohort"
            stops = (
                ("revision_named", {"id": named, "evaluation_revision": 13}, {}, BenchError, "redacted: revision != 14"),
                ("revision_i_named", {"id": i_named, "evaluation_revision": 13}, {"i_record_genome_ids": [outside_gid]},
                 BenchError, "redacted: revision != 14"),
                ("revision_clean", {"id": unk, "evaluation_revision": 13}, {}, BenchError, f"{unk}: revision != 14"),
                ("role_absent_named", {"id": named, "selection_role": None}, {}, BenchError,
                 "redacted: export dataset.json missing required selection_role"),
                ("role_absent_i_text", {"id": i_named, "selection_role": None}, {"i_record_genome_ids": outside_gid},
                 BenchError, "redacted: export dataset.json missing required selection_role"),
                ("export_role_id", {"selection_role": f"role_{samples[1]}"}, {}, BenchError,
                 f"{unk}: unknown export selection_role redacted"),
                ("export_role_i_id", {"selection_role": f"role_{outside_gid}"}, {"i_record_genome_ids": (outside_gid,)},
                 BenchError, f"{unk}: unknown export selection_role redacted"),
                ("export_role_clean", {"selection_role": "mystery_role"}, {}, BenchError,
                 f"{unk}: unknown export selection_role 'mystery_role'"),
                ("export_role_int", {"selection_role": 7}, {}, BenchError, f"{unk}: unknown export selection_role int"),
                ("caller_role_id", {}, {"selection_role": f"role_{samples[2]}"}, BenchError,
                 "unknown selection_role redacted"),
                ("caller_role_clean", {}, {"selection_role": "mystery_role"}, BenchError,
                 "unknown selection_role 'mystery_role'"),
                ("conflict_named", {"id": named}, {"selection_role": SELECTION_ROLE_EVAL_ONLY}, BenchError,
                 f"redacted: {conflict}"),
                ("conflict_clean", {}, {"selection_role": SELECTION_ROLE_EVAL_ONLY}, BenchError, f"{unk}: {conflict}"),
                ("in_m_unset_named", {"id": named}, {}, BenchError, f"refused: dataset redacted {tail_out}"),
                ("in_m_unset_i_named", {"id": i_named}, {"i_record_genome_ids": {outside_gid}}, BenchError,
                 f"refused: dataset redacted {tail_out}"),
                ("in_m_int_named", {"id": named}, {"in_m": 0}, ValueError,
                 "redacted: in_m must be bool or None, got int"),
                ("in_m_text_id", {}, {"in_m": f"yes_{samples[1]}"}, ValueError,
                 f"{unk}: in_m must be bool or None, got redacted"),
                ("i_absent_named", {"id": named}, {"in_m": True}, BenchError, f"redacted: marked M dataset requires {i_tail}"),
                ("i_absent_clean", {}, {"in_m": True}, BenchError, f"{unk}: marked M dataset requires {i_tail}"),
                ("i_outside_named", {"id": named}, {"in_m": True, "i_record_genome_ids": [outside_gid]}, BenchError,
                 f"redacted: {outside_tail}"),
                ("i_outside_i_named", {"id": i_named}, {"in_m": True, "i_record_genome_ids": [outside_gid]}, BenchError,
                 f"redacted: {outside_tail}"),
                ("i_outside_clean", {}, {"in_m": True, "i_record_genome_ids": frozenset({outside_gid})}, BenchError,
                 f"{unk}: {outside_tail}"),
                # Any iterable that is not text is read once into a list and listed: a generator still reaches the
                # I-record check with its IDs.
                ("conflict_i_frozenset", {"id": i_named},
                 {"selection_role": SELECTION_ROLE_EVAL_ONLY, "i_record_genome_ids": frozenset({outside_gid})},
                 BenchError, f"redacted: {conflict}"),
                ("conflict_i_dict", {"id": i_named},
                 {"selection_role": SELECTION_ROLE_EVAL_ONLY, "i_record_genome_ids": {outside_gid: 1}},
                 BenchError, f"redacted: {conflict}"),
                ("conflict_i_dict_keys", {"id": i_named},
                 {"selection_role": SELECTION_ROLE_EVAL_ONLY, "i_record_genome_ids": {outside_gid: 1}.keys()},
                 BenchError, f"redacted: {conflict}"),
                ("conflict_i_generator", {"id": i_named},
                 {"selection_role": SELECTION_ROLE_EVAL_ONLY, "i_record_genome_ids": (g for g in [outside_gid])},
                 BenchError, f"redacted: {conflict}"),
                ("i_outside_i_named_generator", {"id": i_named},
                 {"in_m": True, "i_record_genome_ids": (g for g in [outside_gid])}, BenchError,
                 f"redacted: {outside_tail}"),
            )
            outside_mod = _get_outside()
            for idx, (case, changes, kwargs, exc_type, expected) in enumerate(stops):
                exp_dir = tdir / f"named_{idx:02d}"
                exp_dir.mkdir(parents=True, exist_ok=True)
                (exp_dir / "matrix.bin").write_bytes(base_matrix_bytes)
                meta = dict(copy.deepcopy(base_meta), id=unk, species_slug="vibrio_cholerae", antibiotic="meropenem")
                meta.update(changes)
                meta = {k: v for k, v in meta.items() if v is not None}
                (exp_dir / "dataset.json").write_bytes(canonical_json_bytes(meta))
                # The export reader stops on a revision other than its own, so the runner's revision stop is reached
                # with the reader's revision set to the export's.
                revision = meta["evaluation_revision"]
                with self.subTest(named_stop=case), mock.patch.object(outside_mod, "REVISION", revision):
                    with self.assertRaises(exc_type) as ctx:
                        run_trainable_dataset(xgb, exp_dir, "lineage", 42, fitter=_synthetic_linear_fitter, **kwargs)
                    self.assertEqual(str(ctx.exception), expected)
                    printed = "".join(traceback.format_exception(ctx.exception))
                    for gid in samples + [outside_gid]:
                        self.assertNotIn(gid, printed)

            # The fold file's dataset stop reads the same I-record IDs: a name that holds one prints `redacted` on
            # either side of the stop, with the IDs given as text or bytes.
            for side, export_id, ff_id, expected in (
                ("export_name", i_named, unk, f"fold file is for dataset {unk!r}, not redacted"),
                ("file_name", unk, i_named, f"fold file is for dataset redacted, not {unk!r}"),
            ):
                exp_dir = tdir / f"ff_named_{side}"
                exp_dir.mkdir(parents=True, exist_ok=True)
                (exp_dir / "matrix.bin").write_bytes(base_matrix_bytes)
                meta = dict(copy.deepcopy(base_meta), id=export_id, species_slug="vibrio_cholerae", antibiotic="meropenem")
                (exp_dir / "dataset.json").write_bytes(canonical_json_bytes(meta))
                ff_path = build_synthetic_fold_file(tdir / f"ff_named_{side}.json", dict(meta, id=ff_id))
                for form, i_arg in (("list", lambda: [outside_gid]), ("bytes_item", lambda: [outside_gid.encode()])):
                    with self.subTest(fold_file_i_record_stop=side, form=form):
                        with self.assertRaises(BenchError) as ctx:
                            run_trainable_dataset(
                                xgb, exp_dir, "study-whole", 42, fold_file=ff_path, fitter=_synthetic_linear_fitter,
                                in_m=False, i_record_genome_ids=i_arg(),
                            )
                        self.assertEqual(str(ctx.exception), expected)
                        printed = "".join(traceback.format_exception(ctx.exception))
                        for gid in samples + [outside_gid]:
                            self.assertNotIn(gid, printed)

    def test_ruling169_near_miss_held_m_names_stopped_in_run_trainable_dataset(self):
        """Ruling 169 Item 4: run_trainable_dataset stops with ValueError on all 3
        near-miss forms (spaces, case, underscore runs) across all 36 held M datasets
        (108 cases + triple underscore), even when in_m=False or in_m=True is passed."""
        xgb = load_adapter("xgboost")
        amr = load_adapter("amrfinderplus")
        vocab = load_vocabulary(DRUGS_RS)
        slug_to_ab = {drug_slug(ab): ab for ab in vocab.drugs}
        _, m_36 = load_rev14_m_registry()
        self.assertEqual(len(m_36), 36)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            exp_dir, base_meta, _ = build_synthetic_export(
                tdir / "nm_base",
                species_slug="escherichia_coli",
                antibiotic="tetracycline",
                n_samples=60,
                n_features=16,
                k_folds=3,
                seed=42,
            )
            core_cases = 0
            for ds_id in sorted(m_36):
                sp, ab_slug = ds_id.split("__", 1)
                ab = slug_to_ab.get(ab_slug)
                if ab is None:
                    ab = next(
                        cd
                        for (s, cd) in amr.species_support
                        if s == sp and drug_slug(cd) == ab_slug
                    )
                near_misses = [
                    ("spaces", f" {ds_id} "),
                    ("upper", ds_id.upper()),
                    ("single_underscore", ds_id.replace("__", "_")),
                    ("triple_underscore", ds_id.replace("__", "___")),
                ]
                for form_name, bad_ds in near_misses:
                    if form_name in ("spaces", "upper", "single_underscore"):
                        core_cases += 1
                    meta = copy.deepcopy(base_meta)
                    meta["id"] = bad_ds
                    meta["species_slug"] = sp
                    meta["antibiotic"] = ab
                    (exp_dir / "dataset.json").write_bytes(canonical_json_bytes(meta))
                    for in_m_val in (False, True, None):
                        with self.subTest(dataset=ds_id, form=form_name, in_m=in_m_val):
                            with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                                run_trainable_dataset(
                                    xgb,
                                    exp_dir,
                                    "lineage",
                                    42,
                                    fitter=_synthetic_linear_fitter,
                                    in_m=in_m_val,
                                    i_record_genome_ids=[],
                                )
            self.assertEqual(core_cases, 108)

    def test_loss_clip_partial_scores_s_call_loss_and_cutoff_tie_kills_t11_t12_t15_t16(self):
        """Kills planted faults T11 (LOSS_CLIP), T12 (partial None scores omit loss_sum),
        T15 (score == 0.5 -> R in default fitter and helper), and T16 (loss includes S calls)."""
        # T11: exact LOSS_CLIP = 1e-4 at boundaries 0.0 and 1.0
        self.assertEqual(LOSS_CLIP, 1e-4)
        c_clip = fold_call_counts(
            np.array([True, False], dtype=bool),
            ("R", "S"),
            (0.0, 1.0),
        )
        expected_clip = round(-math.log(LOSS_CLIP) - math.log(1.0 - (1.0 - LOSS_CLIP)), 12)
        self.assertAlmostEqual(c_clip["loss_sum"], expected_clip, places=12)

        # T12: missing score on a called isolate omits loss_sum completely
        c_partial = fold_call_counts(
            np.array([True, False], dtype=bool),
            ("R", "S"),
            (0.8, None),
        )
        self.assertNotIn("loss_sum", c_partial)

        # T16: S calls MUST contribute to loss_sum
        c_only_s = fold_call_counts(
            np.array([False, False], dtype=bool),
            ("S", "S"),
            (0.2, 0.3),
        )
        self.assertIn("loss_sum", c_only_s)
        self.assertAlmostEqual(c_only_s["loss_sum"], round(-math.log(0.8) - math.log(0.7), 12), places=12)

        # T15: cutoff tie 0.5 -> 'R' and non-[0,1]/NaN scores refused
        self.assertEqual(scores_to_binary_calls([0.5, 0.499999, 0.0, 1.0]), ("R", "S", "S", "R"))
        for bad_sc in (None, True, float("nan"), float("inf"), float("-inf"), -0.01, 1.01):
            with self.assertRaises(ValueError):
                scores_to_binary_calls([bad_sc])

        # T15 directly through _default_library_fitter:
        # (a) 0-feature constant prevalence = 0.5 -> 'R'
        y_bal = np.array([True, False, True, False], dtype=bool)
        ctx_zero = FoldFitContext(
            tool="xgboost",
            fold=0,
            seed=42,
            X_train=np.zeros((4, 0), dtype=np.uint8),
            y_train=y_bal,
            X_test=np.zeros((2, 0), dtype=np.uint8),
            fit_mask=np.array([True, True, False, False], dtype=bool),
            hold_mask=np.array([False, False, True, True], dtype=bool),
            inner_folds=np.array([0, 0, 1, 1], dtype=np.int64),
            sample_weights_fit=np.ones(4, dtype=np.float64),
            sample_weights_train=np.ones(4, dtype=np.float64),
        )
        pred_zero = _default_library_fitter(ctx_zero)
        self.assertEqual(pred_zero.calls, ("R", "R"))

        # (b) Mocked xgboost and lightgbm fitters returning [0.5, 0.4999] -> ("R", "S")
        outside = _get_outside()
        for tool_name, fn_name in (("xgboost", "fit_xgboost"), ("lightgbm", "fit_lightgbm")):
            ctx_lib = FoldFitContext(
                tool=tool_name,
                fold=0,
                seed=42,
                X_train=np.ones((4, 2), dtype=np.uint8),
                y_train=y_bal,
                X_test=np.ones((2, 2), dtype=np.uint8),
                fit_mask=np.array([True, True, False, False], dtype=bool),
                hold_mask=np.array([False, False, True, True], dtype=bool),
                inner_folds=np.array([0, 0, 1, 1], dtype=np.int64),
                sample_weights_fit=np.ones(4, dtype=np.float64),
                sample_weights_train=np.ones(4, dtype=np.float64),
            )
            with mock.patch.object(outside, fn_name, return_value=(np.array([0.5, 0.4999]), {"mock": 1})):
                preds = _default_library_fitter(ctx_lib)
            self.assertEqual(preds.calls, ("R", "S"))

        # (c) Mocked elasticnet default fitter uses inner_X_train[j] per inner fold & cutoff 0.5 -> 'R'
        seen_inner_widths: list[int] = []
        ctx_enet = FoldFitContext(
            tool="elasticnet",
            fold=0,
            seed=42,
            X_train=np.ones((6, 5), dtype=np.uint8),
            y_train=np.array([True, False, True, False, True, False], dtype=bool),
            X_test=np.ones((2, 5), dtype=np.uint8),
            fit_mask=np.array([True, True, True, True, False, False], dtype=bool),
            hold_mask=np.array([False, False, False, False, True, True], dtype=bool),
            inner_folds=np.array([0, 0, 1, 1, 2, 2], dtype=np.int64),
            sample_weights_fit=np.ones(6, dtype=np.float64),
            sample_weights_train=np.ones(6, dtype=np.float64),
            inner_X_train=(
                np.ones((6, 2), dtype=np.uint8),
                np.ones((6, 3), dtype=np.uint8),
                np.ones((6, 4), dtype=np.uint8),
            ),
        )

        def fake_enet_path(X_sub, y_sub, w_sub, sc, mix, lams, seed):
            seen_inner_widths.append(X_sub.shape[1])
            return [(np.ones(X_sub.shape[1], dtype=np.float64), 0.0, True)]

        def fake_predict(X_sub, sc, coef, b):
            if X_sub.shape[0] == 2 and X_sub.shape[1] == 5:
                return np.array([0.5, 0.4999], dtype=np.float64)
            return np.full(X_sub.shape[0], 0.5, dtype=np.float64)

        with (
            mock.patch.object(outside, "scaled", side_effect=lambda X, idx: (np.zeros(X.shape[1]), np.ones(X.shape[1]))),
            mock.patch.object(outside, "grid", return_value=[(0.5, [0.1])]),
            mock.patch.object(outside, "enet_path", side_effect=fake_enet_path),
            mock.patch.object(outside, "predict_linear", side_effect=fake_predict),
        ):
            pred_enet = _default_library_fitter(ctx_enet)
        self.assertEqual(seen_inner_widths, [2, 3, 4, 5])
        self.assertEqual(pred_enet.calls, ("R", "S"))

    def test_no_call_i_and_failure_accounting_never_map_to_susceptible(self):
        truth = np.array([True, True, True, False, False, False], dtype=bool)
        calls = ("R", "no_call", "failure", "S", "I", "no_call")
        scores = (0.9, None, None, 0.1, None, None)
        c = fold_call_counts(truth, calls, scores)
        self.assertEqual(c["n"], 6)
        self.assertEqual((c["tp"], c["fp"], c["tn"], c["fn"]), (1, 0, 1, 0))
        self.assertEqual((c["no_call_r"], c["no_call_s"]), (1, 1))
        self.assertEqual((c["i_r"], c["i_s"]), (0, 1))
        self.assertEqual((c["failure_r"], c["failure_s"]), (1, 0))
        self.assertIn("loss_sum", c)

        # Fitter exception -> all test genomes counted as failure_r / failure_s, NOT fn/tn
        with tempfile.TemporaryDirectory() as tmp:
            ds_dir, _, _ = build_synthetic_export(Path(tmp), n_samples=100, seed=42)
            adapter = load_adapter("elasticnet")

            def crashing_fitter(_ctx):
                raise ValueError("numerical crash")

            res = run_trainable_dataset(adapter, ds_dir, "lineage", 42, fitter=crashing_fitter)
            for f in res["folds"]:
                self.assertEqual(f["tp"] + f["fp"] + f["tn"] + f["fn"], 0)
                self.assertEqual(f["failure_r"] + f["failure_s"], f["n"])

    def test_oof_scratch_isolation_refuses_repo_root_reference_and_result_overlap(self):
        """Finding 11: write_oof_scratch refuses ANY path inside the repository root."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            ds_dir, meta, _ = build_synthetic_export(tdir / "exp", n_samples=100, seed=42)
            res_dir = tdir / "results"
            scratch_dir = tdir / "scratch_oof"
            adapter = load_adapter("xgboost")

            res = run_trainable_dataset(
                adapter,
                ds_dir,
                "lineage",
                42,
                fitter=_synthetic_linear_fitter,
                oof_scratch_dir=scratch_dir,
                result_dir=res_dir,
            )
            oof_file = Path(res["oof_scratch_path"])
            self.assertTrue(oof_file.is_file())
            oof_doc = json.loads(oof_file.read_text(encoding="utf-8"))
            self.assertTrue(oof_doc["local_only"])
            self.assertTrue(oof_doc["never_commit"])
            self.assertEqual(len(oof_doc["scores"]), 100)
            self.assertNotIn("samples", oof_doc)

            # Overlap with result_dir refused
            with self.assertRaisesRegex(BenchError, "strictly separate"):
                write_oof_scratch(
                    res_dir / "oof",
                    result_dir=res_dir,
                    tool="xgboost",
                    dataset=meta["id"],
                    split_scheme="lineage",
                    seed=42,
                    input_fingerprint=meta["input_fingerprint"],
                    fold_of=[0],
                    calls=["R"],
                    scores=[0.9],
                )

            # ANY path inside repository root refused (both root child and reference/)
            for bad_path in (REPO_ROOT / "bad_oof", REPO_ROOT / "reference" / "bad_oof"):
                with self.assertRaisesRegex(BenchError, "repository root"):
                    write_oof_scratch(
                        bad_path,
                        result_dir=None,
                        tool="xgboost",
                        dataset=meta["id"],
                        split_scheme="lineage",
                        seed=42,
                        input_fingerprint=meta["input_fingerprint"],
                        fold_of=[0],
                        calls=["R"],
                        scores=[0.9],
                    )


if __name__ == "__main__":
    unittest.main()
