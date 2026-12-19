"""Unit tests for fold-leak-free feature builders (`features.py`).

All test inputs, locus labels, region labels, and variant tokens in this module
are made up and constructed at run time; no real genome, gene, variant, or
residue coordinate is used.
"""

from __future__ import annotations

import array
import collections
import collections.abc
import copy
import hashlib
import io
import json
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numpy as np
from numpy.lib import format as np_format

from tests.point_mutations.common import (
    EA,
    FT,
    build_synthetic_dataset,
    sample_exposure_audit,
    synthetic_change,
    synthetic_del,
    synthetic_locus,
    synthetic_region,
    synthetic_sample_ids,
)


class ProteinVariantEncoderTests(unittest.TestCase):
    def test_train_only_vocabulary_and_unseen_variant_count(self):
        loc_1 = synthetic_locus(1)
        loc_2 = synthetic_locus(2)
        loc_off = synthetic_locus(99)
        c_1 = synthetic_change("mis", 12)
        c_syn_1 = synthetic_change("syn", 18)
        c_off = synthetic_change("mis", 5)
        c_2 = synthetic_change("mis", 22)
        c_u1 = synthetic_change("mis", 25)
        c_u2 = synthetic_change("mis", 32)
        c_syn_2 = synthetic_change("syn", 90)

        train = [
            [
                {"gene": loc_1, "change": c_1, "pos": 12, "kind": "missense"},
                {"gene": loc_1, "change": c_1, "pos": 12, "kind": "missense"},  # duplicate ignored
                {"gene": loc_1, "change": c_syn_1, "pos": 18, "kind": "synonymous"},  # excluded by default
                {"gene": loc_off, "change": c_off, "pos": 5, "kind": "missense"},  # outside target_genes
            ],
            [
                {"gene": loc_2, "change": c_2, "pos": 22, "kind": "missense"},
            ],
        ]
        test = [
            [
                {"gene": loc_1, "change": c_1, "pos": 12, "kind": "missense"},
                {"gene": loc_1, "change": c_u1, "pos": 25, "kind": "missense"},  # unseen 1
                {"gene": loc_2, "change": c_u2, "pos": 32, "kind": "missense"},  # unseen 2
                {"gene": loc_2, "change": c_u2, "pos": 32, "kind": "missense"},  # dup unseen counted once
                {"gene": loc_1, "change": c_syn_2, "pos": 90, "kind": "synonymous"},  # ignored
            ],
            [],
        ]
        enc = FT.ProteinVariantEncoder(target_genes=[loc_1, loc_2])
        X_tr = enc.fit_transform(train)
        self.assertEqual(enc.vocabulary_, ((loc_1, c_1), (loc_2, c_2)))
        self.assertEqual(enc.feature_names_, (f"{loc_1}:{c_1}", f"{loc_2}:{c_2}", "unseen_variant_count"))
        np.testing.assert_array_equal(X_tr, np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]))

        vocab_before = enc.vocabulary_
        X_te = enc.transform(test)
        self.assertEqual(enc.vocabulary_, vocab_before)
        np.testing.assert_array_equal(X_te, np.array([[1.0, 0.0, 2.0], [0.0, 0.0, 0.0]]))

    def test_catalogue_only_union_modes_and_exact_upper_support_bound(self):
        loc_3 = synthetic_locus(3)
        c_cat = synthetic_change("mis", 12)
        c_all = synthetic_change("mis", 15)
        c_hi = synthetic_change("mis", 32)
        c_lo = synthetic_change("mis", 25)

        train = [
            [{"gene": loc_3, "change": c_all, "kind": "missense"}, {"gene": loc_3, "change": c_hi, "kind": "missense"}],
            [{"gene": loc_3, "change": c_all, "kind": "missense"}, {"gene": loc_3, "change": c_hi, "kind": "missense"}],
            [{"gene": loc_3, "change": c_all, "kind": "missense"}, {"gene": loc_3, "change": c_hi, "kind": "missense"}],
            [{"gene": loc_3, "change": c_all, "kind": "missense"}, {"gene": loc_3, "change": c_lo, "kind": "missense"}],
        ]
        cat_only = FT.ProteinVariantEncoder(
            target_genes=[loc_3],
            frozen_catalogue_variants=[(loc_3, c_cat)],
            vocabulary_mode="catalogue_only",
        )
        X_cat = cat_only.fit_transform(train)
        self.assertEqual(cat_only.vocabulary_, ((loc_3, c_cat),))
        np.testing.assert_array_equal(X_cat, np.array([[0.0, 2.0], [0.0, 2.0], [0.0, 2.0], [0.0, 2.0]]))

        # With n_train=4 and max_support_margin=1, upper bound is exactly 3:
        # c_hi (support 3) must be kept while c_all (support 4) is excluded.
        bounded = FT.ProteinVariantEncoder(
            target_genes=[loc_3],
            vocabulary_mode="train_only",
            min_support=2,
            max_support_margin=1,
        )
        bounded.fit(train)
        self.assertEqual(bounded.vocabulary_, ((loc_3, c_hi),))

        # With max_support_margin=0, upper bound is n_train=4 so c_all is kept too.
        union = FT.ProteinVariantEncoder(
            target_genes=[loc_3],
            frozen_catalogue_variants=[(loc_3, c_cat)],
            vocabulary_mode="train_union_catalogue",
            min_support=2,
            max_support_margin=0,
        )
        union.fit(train)
        self.assertEqual(union.vocabulary_, ((loc_3, c_cat), (loc_3, c_all), (loc_3, c_hi)))

    def test_refusal_message_omits_gene_and_change_names(self):
        loc_1 = synthetic_locus(1)
        loc_out = synthetic_locus(77)
        chg_out = synthetic_change("secret", 888)
        with self.assertRaises(FT.FeatureError) as ctx:
            FT.ProteinVariantEncoder(
                target_genes=[loc_1],
                frozen_catalogue_variants=[(loc_out, chg_out)],
            )
        msg = str(ctx.exception)
        self.assertIn("entry 0 of 1", msg)
        self.assertIn("1 target genes", msg)
        self.assertNotIn(loc_out, msg)
        self.assertNotIn(chg_out, msg)

    def test_blank_catalogue_gene_or_change_refused_without_printing_tokens(self):
        loc_secret = synthetic_locus(78)
        chg_secret = synthetic_change("secret", 777)

        for blank_change in ("", "   "):
            with self.subTest(blank_change=blank_change):
                with self.assertRaises(FT.FeatureError) as ctx_chg:
                    FT.ProteinVariantEncoder(
                        target_genes=[loc_secret],
                        frozen_catalogue_variants=[(loc_secret, blank_change)],
                    )
                msg_chg = str(ctx_chg.exception)
                self.assertIn("entry 0 of 1", msg_chg)
                self.assertIn("blank gene or change", msg_chg)
                self.assertNotIn(loc_secret, msg_chg)

        for blank_gene in ("", "   "):
            with self.subTest(blank_gene=blank_gene):
                with self.assertRaises(FT.FeatureError) as ctx_gene:
                    FT.ProteinVariantEncoder(
                        target_genes=[loc_secret],
                        frozen_catalogue_variants=[(blank_gene, chg_secret)],
                    )
                msg_gene = str(ctx_gene.exception)
                self.assertIn("entry 0 of 1", msg_gene)
                self.assertIn("blank gene or change", msg_gene)
                self.assertNotIn(chg_secret, msg_gene)

        for bad_tg in (123, loc_secret, [123], [""]):
            with self.subTest(bad_target_genes=bad_tg):
                with self.assertRaises(FT.FeatureError):
                    FT.ProteinVariantEncoder(target_genes=bad_tg)

        for bad_cat in (123, [(loc_secret,)], [(loc_secret, chg_secret, "extra")]):
            with self.subTest(bad_catalogue=bad_cat):
                with self.assertRaises(FT.FeatureError):
                    FT.ProteinVariantEncoder(target_genes=[loc_secret], frozen_catalogue_variants=bad_cat)

    def test_transform_before_fit_raises(self):
        enc = FT.ProteinVariantEncoder()
        with self.assertRaises(FT.FeatureError):
            enc.transform([[]])


class BurdenEncoderTests(unittest.TestCase):
    def test_gene_and_region_burden_counts_dedupe_boundaries_stop_gained_and_population_sd(self):
        loc_3 = synthetic_locus(3)
        reg_3 = synthetic_region(3)
        regions = [
            {"gene": loc_3, "region": reg_3, "start": 20, "end": 60},
        ]
        # Row 0: duplicate entry inside region counted once; stop_gained counted as truncating (not nonsynonymous);
        #        variant ending on exact region start (pos_start=15, pos_end=20) must overlap [20, 60];
        #        variant ending at 19 (pos_end=19) must not overlap [20, 60].
        # Row 1: indel starting on exact region end (pos_start=60, pos_end=64) must overlap [20, 60];
        #        point variant at 61 must not overlap [20, 60].
        train = [
            [
                {"gene": loc_3, "change": synthetic_change("mis", 20), "pos_start": 15, "pos_end": 20, "kind": "missense"},
                {"gene": loc_3, "change": synthetic_change("mis", 20), "pos_start": 15, "pos_end": 20, "kind": "missense"},
                {"gene": loc_3, "change": synthetic_change("stop", 25), "pos": 25, "kind": "stop_gained"},
                {"gene": loc_3, "change": synthetic_change("syn", 19), "pos_start": 15, "pos_end": 19, "kind": "synonymous"},
            ],
            [
                {"gene": loc_3, "change": synthetic_del(60, 64), "pos_start": 60, "pos_end": 64, "kind": "inframe_deletion"},
                {"gene": loc_3, "change": synthetic_change("syn", 61), "pos": 61, "kind": "synonymous"},
            ],
        ]
        # Default include_synonymous=False omits synonymous counts (eliminating clonal synonymous leverage).
        enc_default = FT.BurdenEncoder(target_genes=[loc_3], regions=regions, standardize=False)
        X_default = enc_default.fit_transform(train)
        self.assertEqual(
            enc_default.feature_names_,
            (
                f"gene:{loc_3}:nonsynonymous",
                f"gene:{loc_3}:truncating",
                f"gene:{loc_3}:indel",
                f"region:{loc_3}:{reg_3}:nonsynonymous",
                f"region:{loc_3}:{reg_3}:truncating",
                f"region:{loc_3}:{reg_3}:indel",
            ),
        )
        expected_default = np.array([
            [1.0, 1.0, 0.0, 1.0, 1.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
        ])
        np.testing.assert_array_equal(X_default, expected_default)

        enc_raw = FT.BurdenEncoder(
            target_genes=[loc_3],
            regions=regions,
            standardize=False,
            include_synonymous=True,
        )
        X_raw = enc_raw.fit_transform(train)
        self.assertEqual(
            enc_raw.feature_names_,
            (
                f"gene:{loc_3}:synonymous",
                f"gene:{loc_3}:nonsynonymous",
                f"gene:{loc_3}:truncating",
                f"gene:{loc_3}:indel",
                f"region:{loc_3}:{reg_3}:synonymous",
                f"region:{loc_3}:{reg_3}:nonsynonymous",
                f"region:{loc_3}:{reg_3}:truncating",
                f"region:{loc_3}:{reg_3}:indel",
            ),
        )
        # Row 0: gene syn=1, nonsyn=1 (deduped), trunc=1 (stop_gained), indel=0;
        #        region syn=0 (15..19 outside), nonsyn=1 (15..20 touches start=20), trunc=1, indel=0
        # Row 1: gene syn=1, nonsyn=0, trunc=0, indel=1;
        #        region syn=0 (61 outside), nonsyn=0, trunc=0, indel=1 (60..64 touches end=60)
        expected = np.array([
            [1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0],
            [1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        ])
        np.testing.assert_array_equal(X_raw, expected)

        # Standardizer uses population SD (ddof=0): for column [1.0, 0.0], mean=0.5, pop sd=0.5, scale=2.0.
        enc_std = FT.BurdenEncoder(
            target_genes=[loc_3],
            regions=regions,
            standardize=True,
            include_synonymous=True,
        )
        X_std = enc_std.fit_transform(train)
        self.assertAlmostEqual(float(enc_std.mean_[1]), 0.5, places=12)
        self.assertAlmostEqual(float(enc_std.scale_[1]), 2.0, places=12)
        np.testing.assert_allclose(X_std[:, 1], np.array([1.0, -1.0]), atol=1e-12)
        # Constant region synonymous column gets scale 0 -> 0.0 even on test with a nonzero count.
        self.assertEqual(enc_std.scale_[4], 0.0)
        self.assertTrue(np.all(np.isfinite(X_std)))
        test_mut = [[{"gene": loc_3, "change": synthetic_change("syn", 35), "pos": 35, "kind": "synonymous"}]]
        X_te = enc_std.transform(test_mut)
        self.assertEqual(X_te[0, 4], 0.0)

    def test_standardizer_uses_population_sd_on_known_column(self):
        X = np.array([[0.0], [2.0]], dtype=np.float64)
        mean, scale = FT._fit_standardizer(X)
        self.assertAlmostEqual(float(mean[0]), 1.0, places=12)
        self.assertAlmostEqual(float(scale[0]), 1.0, places=12)

    def test_invalid_region_or_unknown_kind_refuses_without_printing_names(self):
        loc_1 = synthetic_locus(1)
        loc_out = synthetic_locus(83)
        reg_1 = synthetic_region(1)
        reg_out = synthetic_region(83)
        chg_bad = synthetic_change("badkind", 44)

        with self.assertRaises(FT.FeatureError) as ctx_reg:
            FT.BurdenEncoder(target_genes=[loc_1], regions=[{"gene": loc_out, "region": reg_out, "start": 20, "end": 60}])
        msg_reg = str(ctx_reg.exception)
        self.assertIn("region spec 0 of 1", msg_reg)
        self.assertNotIn(loc_out, msg_reg)
        self.assertNotIn(reg_out, msg_reg)

        with self.assertRaises(FT.FeatureError) as ctx_dup:
            FT.BurdenEncoder(
                target_genes=[loc_1],
                regions=[
                    {"gene": loc_1, "region": reg_1, "start": 10, "end": 20},
                    {"gene": loc_1, "region": reg_1, "start": 30, "end": 40},
                ],
            )
        msg_dup = str(ctx_dup.exception)
        self.assertIn("region spec 1 of 2", msg_dup)
        self.assertNotIn(loc_1, msg_dup)
        self.assertNotIn(reg_1, msg_dup)

        with self.assertRaises(FT.FeatureError):
            FT.BurdenEncoder(target_genes=[loc_1], regions=[{"gene": loc_1, "region": reg_1, "start": 40, "end": 10}])

        enc = FT.BurdenEncoder(target_genes=[loc_1])
        with self.assertRaisesRegex(FT.FeatureError, "known variant kind") as ctx_kind:
            enc.fit([[{"gene": loc_1, "change": chg_bad, "pos": 12, "kind": "unknown_kind"}]])
        msg_kind = str(ctx_kind.exception)
        self.assertIn("isolate 0 of 1, entry 0 of 1", msg_kind)
        self.assertNotIn(loc_1, msg_kind)
        self.assertNotIn(chg_bad, msg_kind)

    def test_region_start_zero_negative_bool_and_malformed_inputs_refused(self):
        loc_1 = synthetic_locus(1)
        reg_1 = synthetic_region(1)

        for bad_start in (0, -1, True):
            with self.subTest(bad_start=bad_start):
                with self.assertRaisesRegex(FT.FeatureError, "start must be integer >= 1"):
                    FT.BurdenEncoder(
                        target_genes=[loc_1],
                        regions=[{"gene": loc_1, "region": reg_1, "start": bad_start, "end": 10}],
                    )

        with self.assertRaisesRegex(FT.FeatureError, "end must be integer >= start"):
            FT.BurdenEncoder(
                target_genes=[loc_1],
                regions=[{"gene": loc_1, "region": reg_1, "start": 1, "end": True}],
            )

        for bad_tg in (123, loc_1, [123], []):
            with self.subTest(bad_target_genes=bad_tg):
                with self.assertRaises(FT.FeatureError):
                    FT.BurdenEncoder(target_genes=bad_tg)

        with self.assertRaises(FT.FeatureError):
            FT.BurdenEncoder(target_genes=[loc_1], regions=123)

    def test_standardizer_and_burden_overflow_refuse_cleanly(self):
        extreme_alt = np.array([[-1e308, 1e308], [1e308, -1e308]], dtype=np.float64)
        with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
            FT._fit_standardizer(extreme_alt)

        extreme_same = np.array([[1e308], [1e308]], dtype=np.float64)
        with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
            FT._fit_standardizer(extreme_same)

        with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
            FT._apply_standardizer(
                np.array([[1e308]], dtype=np.float64),
                np.array([0.0], dtype=np.float64),
                np.array([10.0], dtype=np.float64),
            )

        loc_1 = synthetic_locus(1)
        enc = FT.BurdenEncoder(target_genes=[loc_1], standardize=True)
        enc.fit([
            [{"gene": loc_1, "change": synthetic_change("mis", 10), "pos": 10, "kind": "missense"}],
            [],
        ])
        enc.scale_ = np.full_like(enc.scale_, 1e308)
        enc.mean_ = np.full_like(enc.mean_, -1e308)
        with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
            enc.transform([[{"gene": loc_1, "change": synthetic_change("mis", 10), "pos": 10, "kind": "missense"}]])


class FoundationScoreAdapterTests(unittest.TestCase):
    def test_missing_or_invalid_exposure_audit_and_dup_json_keys_are_refused(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            bad = copy.deepcopy(fx["foundation_doc"])
            del bad["exposure_audit"]
            with self.assertRaisesRegex(EA.AuditError, "missing required 'exposure_audit'"):
                FT.FoundationScoreAdapter(bad, export_meta=fx["export_meta"])

            ag2 = copy.deepcopy(fx["foundation_doc"])
            ag2["exposure_audit"]["model_family"] = "alphagenome2"
            with self.assertRaisesRegex(EA.AuditError, "AlphaGenome"):
                FT.FoundationScoreAdapter(ag2, export_meta=fx["export_meta"])

            raw_text = fx["foundation_file"].read_text(encoding="utf-8").strip()
            dup_path = Path(td) / "dup_foundation.json"
            dup_path.write_text(raw_text[:-1] + ', "dataset": "synthetic_species__ciprofloxacin"}', encoding="utf-8")
            with self.assertRaisesRegex(EA.AuditError, "duplicate key"):
                FT.FoundationScoreAdapter(dup_path, export_meta=fx["export_meta"])

    def test_alignment_to_export_and_fold_file_including_unused_ids(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            adapter = FT.FoundationScoreAdapter(
                fx["foundation_file"],
                export_meta=fx["export_meta"],
                fold_doc=fx["fold_doc"],
                standardize=True,
                pca_components=4,
            )
            self.assertEqual(adapter.samples_, tuple(fx["samples"]))
            self.assertEqual(adapter.claim_ceiling_, "retrospective_only")

            tr_idx = np.arange(0, 30, dtype=np.int64)
            te_idx = np.arange(30, 45, dtype=np.int64)
            X_tr = adapter.fit_transform(tr_idx)
            X_te = adapter.transform(te_idx)
            self.assertEqual(X_tr.shape, (30, 4))
            self.assertEqual(X_te.shape, (15, 4))
            self.assertEqual(adapter.feature_names_, ("pc_0", "pc_1", "pc_2", "pc_3"))

            # Aligning via fold_doc that explicitly contains train + unused samples must keep unused IDs.
            samples = fx["samples"]
            fold_with_unused = {
                "format": "grm-fold-file-v1",
                "dataset": fx["dataset_id"],
                "scheme": "study-whole",
                "test": [samples[:10], samples[10:20], samples[20:30]],
                "train": samples[30:38],
                "unused": samples[38:],
            }
            self.assertEqual(set(FT.fold_file_samples(fold_with_unused)), set(samples))
            self.assertEqual(len(FT.fold_file_samples(fold_with_unused)), len(samples))

            adapter_ff = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                fold_doc=fold_with_unused,
                sample_order=samples,
                standardize=True,
                pca_components=4,
            )
            X_tr_2 = adapter_ff.fit_transform(tr_idx)
            X_te_2 = adapter_ff.transform(te_idx)
            np.testing.assert_array_equal(X_tr, X_tr_2)
            np.testing.assert_array_equal(X_te, X_te_2)

    def test_pca_centering_sign_canonical_transform_and_more_components_than_rows(self):
        # Off-centre matrix: asymmetric mean [100.0, 200.0] (not orthogonal to [1, -1]),
        # with variance lying strictly along [1, -1] so both uncentred PCA fit and
        # uncentred PCA transform produce large errors.
        X_off = np.array(
            [
                [100.0 + 3.0, 200.0 - 3.0],
                [100.0 + 1.0, 200.0 - 1.0],
                [100.0 - 1.0, 200.0 + 1.0],
                [100.0 - 3.0, 200.0 + 3.0],
            ],
            dtype=np.float64,
        )
        comps = FT._deterministic_pca_components(X_off, n_components=1)
        expected_dir = np.array([[1.0 / np.sqrt(2.0), -1.0 / np.sqrt(2.0)]], dtype=np.float64)
        # Canonical sign: largest-abs coordinate must be strictly positive.
        self.assertGreater(float(comps[0, int(np.argmax(np.abs(comps[0])))]), 0.0)
        np.testing.assert_allclose(comps, expected_dir, atol=1e-12)

        # Also test through FoundationScoreAdapter(standardize=False, pca_components=1):
        # transform must center by pca_center_ so training rows map to zero-mean fitted scores.
        ids = synthetic_sample_ids(4, seed=701)
        manifest_off = {
            "format": "grm-rep-foundation-v1",
            "dataset": "syn_pca_offcenter",
            "representation_kind": "embedding",
            "exposure_audit": sample_exposure_audit(),
            "samples": ids,
            "feature_names": ["f0", "f1"],
            "values": X_off.tolist(),
        }
        ad_off = FT.FoundationScoreAdapter(manifest_off, standardize=False, pca_components=1)
        idx_4 = np.arange(4, dtype=np.int64)
        scores_tr = ad_off.fit_transform(idx_4)
        expected_scores = (X_off - np.mean(X_off, axis=0)) @ expected_dir.T
        np.testing.assert_allclose(scores_tr, expected_scores, atol=1e-12)
        self.assertAlmostEqual(float(np.mean(scores_tr)), 0.0, places=12)

        # More requested PCA components (12) than rows (5) must cap at k = min(12, 5, 8) = 5 without IndexError.
        rng = np.random.default_rng(702)
        X_small_n = rng.normal(5.0, 2.0, size=(5, 8))
        ids_5 = synthetic_sample_ids(5, seed=702)
        manifest_wide = {
            "format": "grm-rep-foundation-v1",
            "dataset": "syn_pca_small_n",
            "representation_kind": "embedding",
            "exposure_audit": sample_exposure_audit(),
            "samples": ids_5,
            "feature_names": [f"dim_{j}" for j in range(8)],
            "values": X_small_n.tolist(),
        }
        ad_wide = FT.FoundationScoreAdapter(manifest_wide, standardize=False, pca_components=12)
        scores_5 = ad_wide.fit_transform(np.arange(5, dtype=np.int64))
        self.assertEqual(ad_wide.components_.shape, (5, 8))
        self.assertEqual(scores_5.shape, (5, 5))
        for i in range(5):
            row = ad_wide.components_[i]
            self.assertGreater(float(row[int(np.argmax(np.abs(row)))]), 0.0)

    def test_mean_imputation_differs_from_median_on_skewed_column(self):
        ids = synthetic_sample_ids(5, seed=703)
        manifest = {
            "format": "grm-rep-foundation-v1",
            "dataset": "syn_skewed_impute",
            "representation_kind": "embedding",
            "exposure_audit": sample_exposure_audit(),
            "samples": ids,
            "feature_names": ["skew_col", "clean_col"],
            "values": [
                [0.0, 1.0],
                [0.0, 2.0],
                [0.0, 3.0],
                [100.0, 4.0],
                [None, 5.0],
            ],
        }
        ad = FT.FoundationScoreAdapter(manifest, standardize=False, impute_missing=True)
        X = ad.fit_transform(np.arange(5, dtype=np.int64))
        # Training mean of [0, 0, 0, 100] is 25.0 (whereas median would be 0.0).
        self.assertAlmostEqual(float(ad.impute_means_[0]), 25.0, places=12)
        self.assertAlmostEqual(float(X[4, 0]), 25.0, places=12)

    def test_npy_loading_and_sha256_verification(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            arr = np.asarray(fx["foundation_doc"]["values"], dtype=np.float64)
            npy_path = td_path / "emb.npy"
            np.save(npy_path, arr)
            sha = hashlib.sha256(npy_path.read_bytes()).hexdigest()

            manifest = copy.deepcopy(fx["foundation_doc"])
            del manifest["values"]
            manifest["values_npy"] = "emb.npy"
            manifest["values_sha256"] = sha
            mpath = td_path / "manifest_npy.json"
            mpath.write_text(json.dumps(manifest), encoding="utf-8")

            ad_inline = FT.FoundationScoreAdapter(fx["foundation_doc"], export_meta=fx["export_meta"])
            ad_npy = FT.FoundationScoreAdapter(mpath, export_meta=fx["export_meta"])
            idx = np.arange(len(fx["samples"]), dtype=np.int64)
            np.testing.assert_array_equal(ad_inline.fit_transform(idx), ad_npy.fit_transform(idx))

            manifest["values_sha256"] = "0" * 64
            with self.assertRaisesRegex(FT.FeatureError, "sha256 mismatch"):
                FT.FoundationScoreAdapter(manifest, export_meta=fx["export_meta"], base_dir=td_path)

    def test_sample_mismatch_extra_sample_and_missing_value_gating(self):
        with tempfile.TemporaryDirectory() as td:
            fx = build_synthetic_dataset(Path(td))
            unlisted_id = synthetic_sample_ids(1, seed=9999)[0]

            # Replaced sample (missing=1, extra=1) is refused.
            bad_samples = copy.deepcopy(fx["foundation_doc"])
            bad_samples["samples"][0] = unlisted_id
            with self.assertRaisesRegex(FT.FeatureError, "sample mismatch"):
                FT.FoundationScoreAdapter(bad_samples, export_meta=fx["export_meta"])

            # Superset manifest with all target samples plus 1 extra sample (missing=0, extra=1) must be refused.
            extra_manifest = copy.deepcopy(fx["foundation_doc"])
            extra_manifest["samples"].append(unlisted_id)
            extra_manifest["values"].append([0.0] * len(extra_manifest["feature_names"]))
            with self.assertRaisesRegex(FT.FeatureError, "missing=0, extra=1"):
                FT.FoundationScoreAdapter(extra_manifest, export_meta=fx["export_meta"])

            with_nan = copy.deepcopy(fx["foundation_doc"])
            with_nan["values"][0][0] = None
            with self.assertRaisesRegex(FT.FeatureError, "missing/NaN"):
                FT.FoundationScoreAdapter(with_nan, export_meta=fx["export_meta"], impute_missing=False)

            ad_imp = FT.FoundationScoreAdapter(with_nan, export_meta=fx["export_meta"], impute_missing=True)
            X_imp = ad_imp.fit_transform(np.arange(30, dtype=np.int64))
            self.assertTrue(np.all(np.isfinite(X_imp)))

    def test_foundation_manifest_refuses_broken_files_bad_npy_and_dotted_audit_versions(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)

            # Missing, non-UTF-8, non-JSON, and non-object manifests raise FeatureError.
            missing_path = td_path / "missing_manifest.json"
            non_utf8 = td_path / "non_utf8_manifest.json"
            non_utf8.write_bytes(b"\xff\xfe\x00\x80")
            bad_json = td_path / "bad_json_manifest.json"
            bad_json.write_text("{broken json", encoding="utf-8")
            top_list = td_path / "top_list_manifest.json"
            top_list.write_text("[1, 2]\n", encoding="utf-8")

            for label, path in (
                ("missing", missing_path),
                ("non_utf8", non_utf8),
                ("bad_json", bad_json),
                ("top_list", top_list),
            ):
                with self.subTest(manifest_case=label):
                    with self.assertRaises(FT.FeatureError):
                        FT.load_foundation_manifest(path)

            # Bad values_npy: non-npy zip header with matching sha256, and bool dtype .npy with matching sha256.
            corrupt_npy = td_path / "corrupt.npy"
            corrupt_npy.write_bytes(b"PK\x03\x04corrupt_zip_payload")
            m_zip = copy.deepcopy(fx["foundation_doc"])
            del m_zip["values"]
            m_zip["values_npy"] = "corrupt.npy"
            m_zip["values_sha256"] = hashlib.sha256(corrupt_npy.read_bytes()).hexdigest()
            with self.assertRaisesRegex(FT.FeatureError, "not a valid .npy file"):
                FT.load_foundation_manifest(m_zip, base_dir=td_path)

            bool_npy = td_path / "bool_arr.npy"
            n_rows = len(fx["samples"])
            n_cols = len(fx["foundation_doc"]["feature_names"])
            np.save(bool_npy, np.zeros((n_rows, n_cols), dtype=bool))
            m_bool = copy.deepcopy(fx["foundation_doc"])
            del m_bool["values"]
            m_bool["values_npy"] = "bool_arr.npy"
            m_bool["values_sha256"] = hashlib.sha256(bool_npy.read_bytes()).hexdigest()
            with self.assertRaisesRegex(FT.FeatureError, "dtype must be numeric"):
                FT.load_foundation_manifest(m_bool, base_dir=td_path)

            # Malformed fold_doc types raise FeatureError cleanly.
            for bad_fold in (
                {"format": "grm-fold-file-v1", "test": 123, "train": [], "unused": []},
                {"format": "grm-fold-file-v1", "test": ["abc"], "train": [], "unused": []},
                {"format": "grm-fold-file-v1", "test": [[]], "train": None, "unused": []},
                {"format": "grm-fold-file-v1", "test": [[]], "train": [], "unused": [123]},
            ):
                with self.subTest(bad_fold=bad_fold):
                    with self.assertRaises(FT.FeatureError):
                        FT.fold_file_samples(bad_fold)

            # Dotted version in audit strings is refused immediately at manifest load.
            for label, field_patch in (
                ("corpus_version", lambda a: a["training_corpus"].__setitem__("version_or_cutoff", "2021.04")),
                ("checkpoint_id", lambda a: a.__setitem__("checkpoint_id", "synthetic/esm2_v1.5")),
            ):
                with self.subTest(dotted_audit=label):
                    bad_doc = copy.deepcopy(fx["foundation_doc"])
                    field_patch(bad_doc["exposure_audit"])
                    with self.assertRaisesRegex(EA.AuditError, "genome-id shape"):
                        FT.FoundationScoreAdapter(bad_doc, export_meta=fx["export_meta"])

    def test_foundation_loader_refuses_huge_int_and_deep_nesting_cleanly(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            huge_int = td_path / "huge_int.json"
            huge_int.write_text("9" * 5000, encoding="utf-8")
            huge_int_obj = td_path / "huge_int_obj.json"
            huge_int_obj.write_text('{"x": ' + ("9" * 5000) + "}", encoding="utf-8")
            deep_brackets = td_path / "deep_brackets.json"
            deep_brackets.write_text(("[" * 100_000) + ("]" * 100_000), encoding="utf-8")

            for label, path, forbidden_echo in (
                ("huge_int_top", huge_int, "9" * 50),
                ("huge_int_obj", huge_int_obj, "9" * 50),
                ("deep_brackets", deep_brackets, "[" * 50),
            ):
                with self.subTest(case=label):
                    with self.assertRaises(FT.FeatureError) as ctx:
                        FT.load_foundation_manifest(path)
                    self.assertNotIn(forbidden_echo, str(ctx.exception))

    def test_npy_loaded_from_single_read_hashed_bytes_without_second_disk_read(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            arr = np.asarray(fx["foundation_doc"]["values"], dtype=np.float64)
            tampered = np.full_like(arr, 999.0)

            npy_path = (td_path / "single_read_emb.npy").resolve()
            np.save(npy_path, arr)
            orig_bytes = npy_path.read_bytes()
            sha = hashlib.sha256(orig_bytes).hexdigest()

            tamper_buf = io.BytesIO()
            np.save(tamper_buf, tampered)
            tamper_bytes = tamper_buf.getvalue()

            manifest = copy.deepcopy(fx["foundation_doc"])
            del manifest["values"]
            manifest["values_npy"] = npy_path.name
            manifest["values_sha256"] = sha
            mpath = td_path / "manifest_single_read.json"
            mpath.write_text(json.dumps(manifest), encoding="utf-8")

            npy_open_count = 0
            real_io_open = io.open
            real_read_bytes = Path.read_bytes
            bypass_count = False

            def _counting_open(file, *args, **kwargs):
                nonlocal npy_open_count
                if not bypass_count and isinstance(file, (str, Path)):
                    try:
                        if Path(file).resolve() == npy_path:
                            npy_open_count += 1
                    except OSError:
                        pass
                return real_io_open(file, *args, **kwargs)

            def _read_bytes_then_overwrite(self_path: Path) -> bytes:
                nonlocal bypass_count
                data = real_read_bytes(self_path)
                if self_path.resolve() == npy_path:
                    # Simulate a TOCTOU swap on disk right after the hashed read completes.
                    bypass_count = True
                    try:
                        with real_io_open(npy_path, "wb") as fh:
                            fh.write(tamper_bytes)
                    finally:
                        bypass_count = False
                return data

            with mock.patch.object(io, "open", side_effect=_counting_open), mock.patch(
                "builtins.open", side_effect=_counting_open
            ), mock.patch.object(Path, "read_bytes", autospec=True, side_effect=_read_bytes_then_overwrite):
                _, loaded_arr, _ = FT.load_foundation_manifest(mpath)

            self.assertEqual(npy_open_count, 1, f"expected 1 open of .npy file, saw {npy_open_count}")
            np.testing.assert_array_equal(loaded_arr, arr)

    def test_feature_refusal_messages_omit_raw_values(self):
        sentinel = "sentinel-unredacted-feature-probe"
        loc_1 = synthetic_locus(1)
        reg_1 = synthetic_region(1)

        with self.assertRaises(FT.FeatureError) as ctx_reg_key:
            FT.BurdenEncoder(
                target_genes=[loc_1],
                regions=[{"gene": loc_1, "region": reg_1, "start": 1, "end": 5, sentinel: 1}],
            )
        self.assertNotIn(sentinel, str(ctx_reg_key.exception))

        enc = FT.BurdenEncoder(target_genes=[loc_1])
        with self.assertRaises(FT.FeatureError) as ctx_kind:
            enc.fit([[{"gene": loc_1, "change": synthetic_change("mis", 10), "pos": 10, "kind": sentinel}]])
        self.assertNotIn(sentinel, str(ctx_kind.exception))

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)

            bad_fmt = copy.deepcopy(fx["foundation_doc"])
            bad_fmt["format"] = sentinel
            with self.assertRaises(FT.FeatureError) as ctx_fmt:
                FT.load_foundation_manifest(bad_fmt)
            self.assertNotIn(sentinel, str(ctx_fmt.exception))

            bad_rep = copy.deepcopy(fx["foundation_doc"])
            bad_rep["representation_kind"] = sentinel
            with self.assertRaises(FT.FeatureError) as ctx_rep:
                FT.load_foundation_manifest(bad_rep)
            self.assertNotIn(sentinel, str(ctx_rep.exception))

            missing_npy = copy.deepcopy(fx["foundation_doc"])
            del missing_npy["values"]
            missing_npy["values_npy"] = f"{sentinel}.npy"
            missing_npy["values_sha256"] = "0" * 64
            with self.assertRaises(FT.FeatureError) as ctx_npy_path:
                FT.load_foundation_manifest(missing_npy, base_dir=td_path)
            self.assertNotIn(sentinel, str(ctx_npy_path.exception))

            struct_npy = td_path / "struct.npy"
            n_rows = len(fx["samples"])
            n_cols = len(fx["foundation_doc"]["feature_names"])
            np.save(struct_npy, np.zeros((n_rows, n_cols), dtype=np.dtype([(sentinel, "<f8")])))
            m_struct = copy.deepcopy(fx["foundation_doc"])
            del m_struct["values"]
            m_struct["values_npy"] = struct_npy.name
            m_struct["values_sha256"] = hashlib.sha256(struct_npy.read_bytes()).hexdigest()
            with self.assertRaisesRegex(FT.FeatureError, "dtype must be numeric") as ctx_dtype:
                FT.load_foundation_manifest(m_struct, base_dir=td_path)
            self.assertNotIn(sentinel, str(ctx_dtype.exception))

            bad_ds = copy.deepcopy(fx["foundation_doc"])
            bad_ds["dataset"] = sentinel
            with self.assertRaises(FT.FeatureError) as ctx_ds:
                FT.FoundationScoreAdapter(bad_ds, export_meta=fx["export_meta"])
            self.assertNotIn(sentinel, str(ctx_ds.exception))

    def _craft_npy_bytes(
        self,
        header_text: str | bytes,
        payload: bytes,
        *,
        version: tuple[int, int] = (1, 0),
    ) -> bytes:
        hdr_raw = header_text.encode("latin1") if isinstance(header_text, str) else header_text
        if version == (1, 0):
            prefix_len = 10
            pad = (64 - ((prefix_len + len(hdr_raw) + 1) % 64)) % 64
            hdr_padded = hdr_raw + (b" " * pad) + b"\n"
            return b"\x93NUMPY\x01\x00" + len(hdr_padded).to_bytes(2, "little") + hdr_padded + payload
        prefix_len = 12
        pad = (64 - ((prefix_len + len(hdr_raw) + 1) % 64)) % 64
        hdr_padded = hdr_raw + (b" " * pad) + b"\n"
        return b"\x93NUMPY" + bytes(version) + len(hdr_padded).to_bytes(4, "little") + hdr_padded + payload

    def _manifest_for_npy(
        self,
        base_doc: dict,
        td_path: Path,
        filename: str,
        raw_bytes: bytes,
    ) -> dict:
        npy_path = td_path / filename
        npy_path.write_bytes(raw_bytes)
        manifest = copy.deepcopy(base_doc)
        del manifest["values"]
        manifest["values_npy"] = filename
        manifest["values_sha256"] = hashlib.sha256(raw_bytes).hexdigest()
        return manifest

    def test_npy_forged_huge_header_refused_before_allocation_without_memory_error(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)

            forged_cases = (
                (
                    "forged_float32_over_20gib",
                    (1, 0),
                    "{'descr': '<f4', 'fortran_order': False, 'shape': (100000, 60000), }",
                    (100_000, 60_000),
                ),
                (
                    "forged_float64_over_35gib",
                    (2, 0),
                    "{'descr': '<f8', 'fortran_order': False, 'shape': (100000, 50000), }",
                    (100_000, 50_000),
                ),
            )
            for label, ver, hdr_text, claimed_shape in forged_cases:
                with self.subTest(case=label):
                    raw_forged = self._craft_npy_bytes(hdr_text, b"\x00" * 16, version=ver)
                    manifest = self._manifest_for_npy(fx["foundation_doc"], td_path, f"{label}.npy", raw_forged)
                    with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                        with self.assertRaises(FT.FeatureError):
                            FT.load_foundation_manifest(manifest, base_dir=td_path)
                        self.assertEqual(load_spy.call_count, 0)
                        with self.assertRaises(FT.FeatureError):
                            FT.FoundationScoreAdapter(manifest, export_meta=fx["export_meta"], base_dir=td_path)
                        self.assertEqual(load_spy.call_count, 0)

                    # Even when expected_shape matches the forged header, payload byte count still refuses in O(1) memory.
                    with self.assertRaisesRegex(FT.FeatureError, "payload size mismatch"):
                        FT._validate_npy_header(raw_forged, expected_shape=claimed_shape)

    def test_npy_wrong_shape_and_expected_sample_count_refused_before_np_load(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            n_rows = len(fx["samples"])
            n_cols = len(fx["foundation_doc"]["feature_names"])

            def _save_bytes(arr: np.ndarray) -> bytes:
                buf = io.BytesIO()
                np.save(buf, arr)
                return buf.getvalue()

            wrong_shape_cases = (
                ("wrong_rows", _save_bytes(np.zeros((n_rows + 1, n_cols), dtype=np.float64))),
                ("wrong_cols", _save_bytes(np.zeros((n_rows, n_cols + 1), dtype=np.float64))),
                ("one_dimensional", _save_bytes(np.zeros((n_rows * n_cols,), dtype=np.float64))),
                ("three_dimensional", _save_bytes(np.zeros((n_rows, n_cols, 1), dtype=np.float64))),
                (
                    "bool_shape",
                    self._craft_npy_bytes(
                        f"{{'descr': '<f8', 'fortran_order': False, 'shape': (True, {n_cols}), }}",
                        b"\x00" * (n_cols * 8),
                    ),
                ),
                (
                    "negative_shape",
                    self._craft_npy_bytes(
                        f"{{'descr': '<f8', 'fortran_order': False, 'shape': (-{n_rows}, {n_cols}), }}",
                        b"\x00" * 16,
                    ),
                ),
            )
            for label, raw_bytes in wrong_shape_cases:
                with self.subTest(case=label):
                    manifest = self._manifest_for_npy(fx["foundation_doc"], td_path, f"shape_{label}.npy", raw_bytes)
                    with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                        with self.assertRaises(FT.FeatureError):
                            FT.load_foundation_manifest(manifest, base_dir=td_path)
                        self.assertEqual(load_spy.call_count, 0)

            # Manifest with n_rows + 1 samples and matching (n_rows + 1, n_cols) .npy is refused before np.load
            # when expected_n_samples / export_meta expects n_rows.
            extra_id = synthetic_sample_ids(1, seed=9911)[0]
            extra_doc = copy.deepcopy(fx["foundation_doc"])
            extra_doc["samples"].append(extra_id)
            extra_bytes = _save_bytes(np.zeros((n_rows + 1, n_cols), dtype=np.float64))
            extra_manifest = self._manifest_for_npy(extra_doc, td_path, "extra_sample.npy", extra_bytes)
            with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                with self.assertRaisesRegex(FT.FeatureError, "expected sample count"):
                    FT.load_foundation_manifest(extra_manifest, base_dir=td_path, expected_n_samples=n_rows)
                self.assertEqual(load_spy.call_count, 0)
                with self.assertRaisesRegex(FT.FeatureError, "expected sample count"):
                    FT.FoundationScoreAdapter(extra_manifest, export_meta=fx["export_meta"], base_dir=td_path)
                self.assertEqual(load_spy.call_count, 0)

    def test_npy_truncated_trailing_versions_and_corrupt_headers_validated_before_np_load(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            arr = np.asarray(fx["foundation_doc"]["values"], dtype=np.float64)
            n_rows, n_cols = arr.shape

            # Valid .npy format versions (1, 0), (2, 0), (3, 0) and Fortran-order arrays load cleanly.
            for ver in ((1, 0), (2, 0), (3, 0)):
                with self.subTest(valid_version=ver):
                    buf = io.BytesIO()
                    np_format.write_array(buf, arr, version=ver)
                    manifest = self._manifest_for_npy(
                        fx["foundation_doc"], td_path, f"valid_v_{ver[0]}_{ver[1]}.npy", buf.getvalue()
                    )
                    _, loaded, _ = FT.load_foundation_manifest(manifest, base_dir=td_path)
                    np.testing.assert_array_equal(loaded, arr)

            fortran_buf = io.BytesIO()
            np.save(fortran_buf, np.asfortranarray(arr))
            m_fortran = self._manifest_for_npy(fx["foundation_doc"], td_path, "valid_fortran.npy", fortran_buf.getvalue())
            _, loaded_f, _ = FT.load_foundation_manifest(m_fortran, base_dir=td_path)
            np.testing.assert_array_equal(loaded_f, arr)

            # Truncated payload and extra trailing bytes on exact expected shape are refused before np.load.
            valid_buf = io.BytesIO()
            np.save(valid_buf, arr)
            valid_bytes = valid_buf.getvalue()
            truncated_bytes = valid_bytes[:-16]
            trailing_bytes = valid_bytes + (b"\x00" * 8)

            for label, bad_bytes in (("truncated_payload", truncated_bytes), ("extra_trailing_bytes", trailing_bytes)):
                with self.subTest(payload_case=label):
                    manifest = self._manifest_for_npy(fx["foundation_doc"], td_path, f"{label}.npy", bad_bytes)
                    with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                        with self.assertRaisesRegex(FT.FeatureError, "payload size mismatch"):
                            FT.load_foundation_manifest(manifest, base_dir=td_path)
                        self.assertEqual(load_spy.call_count, 0)

            # Unsupported format versions, corrupt headers, and non-numeric dtypes refuse before np.load without echoing raw bytes.
            sentinel = "sentinel-raw-npy-header-token"
            bad_header_cases = (
                ("unsupported_version", b"\x93NUMPY\x04\x00" + b"\x00" * 16),
                ("corrupt_syntax", self._craft_npy_bytes(f"{{{sentinel} bad syntax", b"\x00" * 16)),
                ("non_utf8_ver_three", self._craft_npy_bytes(b"\xff\xfe\x00\x80", b"\x00" * 16, version=(3, 0))),
                (
                    "object_dtype",
                    self._craft_npy_bytes(
                        f"{{'descr': '|O', 'fortran_order': False, 'shape': ({n_rows}, {n_cols}), }}",
                        b"\x00" * 16,
                    ),
                ),
                (
                    "complex_dtype",
                    self._craft_npy_bytes(
                        f"{{'descr': '<c16', 'fortran_order': False, 'shape': ({n_rows}, {n_cols}), }}",
                        b"\x00" * (n_rows * n_cols * 16),
                    ),
                ),
                (
                    "unicode_dtype",
                    self._craft_npy_bytes(
                        f"{{'descr': '<U4', 'fortran_order': False, 'shape': ({n_rows}, {n_cols}), }}",
                        b"\x00" * (n_rows * n_cols * 16),
                    ),
                ),
            )
            for label, bad_bytes in bad_header_cases:
                with self.subTest(header_case=label):
                    manifest = self._manifest_for_npy(fx["foundation_doc"], td_path, f"hdr_{label}.npy", bad_bytes)
                    with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                        with self.assertRaises(FT.FeatureError) as ctx:
                            FT.load_foundation_manifest(manifest, base_dir=td_path)
                        self.assertEqual(load_spy.call_count, 0)
                        self.assertNotIn(sentinel, str(ctx.exception))

    def test_scaling_overflow_refused_before_svd_with_and_without_pca(self):
        ids = synthetic_sample_ids(4, seed=741)
        extreme_values = [
            [-1e308, 1e308],
            [1e308, -1e308],
            [-1e308, 1e308],
            [1e308, -1e308],
        ]
        manifest = {
            "format": "grm-rep-foundation-v1",
            "dataset": "syn_overflow_probe",
            "representation_kind": "embedding",
            "exposure_audit": sample_exposure_audit(),
            "samples": ids,
            "feature_names": ["dim_a", "dim_b"],
            "values": extreme_values,
        }
        idx = np.arange(4, dtype=np.int64)

        for std_flag, pca_k in ((True, 2), (True, None), (False, 2)):
            with self.subTest(standardize=std_flag, pca_components=pca_k):
                ad = FT.FoundationScoreAdapter(manifest, standardize=std_flag, pca_components=pca_k)
                with mock.patch.object(FT.np.linalg, "svd", wraps=FT.np.linalg.svd) as svd_spy:
                    with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
                        ad.fit_transform(idx)
                    self.assertEqual(svd_spy.call_count, 0)

        # Direct _deterministic_pca_components must also stop before svd on extreme finite values.
        with mock.patch.object(FT.np.linalg, "svd", wraps=FT.np.linalg.svd) as svd_spy:
            with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
                FT._deterministic_pca_components(np.asarray(extreme_values, dtype=np.float64), 2)
            self.assertEqual(svd_spy.call_count, 0)

        # Eval-time transform overflow (small train spread -> large scale_, extreme eval row).
        eval_overflow = copy.deepcopy(manifest)
        eval_overflow["values"] = [
            [-0.1, 0.1],
            [0.1, -0.1],
            [-0.1, 0.1],
            [1e308, -1e308],
        ]
        for pca_k in (2, None):
            with self.subTest(eval_overflow_pca=pca_k):
                ad_eval = FT.FoundationScoreAdapter(eval_overflow, standardize=True, pca_components=pca_k)
                ad_eval.fit(np.array([0, 1, 2], dtype=np.int64))
                with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
                    ad_eval.transform(np.array([3], dtype=np.int64))

        # Imputation-mean overflow with impute_missing=True must also refuse cleanly.
        imp_overflow = copy.deepcopy(manifest)
        imp_overflow["values"] = [
            [1e308, 1.0],
            [1e308, 2.0],
            [None, 3.0],
            [1e308, 4.0],
        ]
        ad_imp = FT.FoundationScoreAdapter(imp_overflow, standardize=True, impute_missing=True)
        with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling"):
            ad_imp.fit(idx)

    def test_values_npy_digest_mismatch_redacts_both_digests(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            arr = np.asarray(fx["foundation_doc"]["values"], dtype=np.float64)
            npy_path = td_path / "emb_digest_redact.npy"
            np.save(npy_path, arr)
            actual_sha = hashlib.sha256(npy_path.read_bytes()).hexdigest()
            expected_sha = hashlib.sha256(b"mismatched-expected-digest").hexdigest()
            self.assertNotEqual(actual_sha, expected_sha)

            manifest = copy.deepcopy(fx["foundation_doc"])
            del manifest["values"]
            manifest["values_npy"] = npy_path.name
            manifest["values_sha256"] = expected_sha

            with self.assertRaisesRegex(FT.FeatureError, "sha256 mismatch") as ctx_load:
                FT.load_foundation_manifest(manifest, base_dir=td_path)
            self.assertNotIn(expected_sha, str(ctx_load.exception))
            self.assertNotIn(actual_sha, str(ctx_load.exception))

            with self.assertRaisesRegex(FT.FeatureError, "sha256 mismatch") as ctx_ad:
                FT.FoundationScoreAdapter(manifest, export_meta=fx["export_meta"], base_dir=td_path)
            self.assertNotIn(expected_sha, str(ctx_ad.exception))
            self.assertNotIn(actual_sha, str(ctx_ad.exception))

    def test_values_npy_refuses_timedelta64_and_datetime64_before_np_load(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            n_rows = len(fx["samples"])
            n_cols = len(fx["foundation_doc"]["feature_names"])

            for label, dt in (
                ("timedelta64", np.dtype("timedelta64[ns]")),
                ("datetime64", np.dtype("datetime64[ns]")),
            ):
                with self.subTest(bad_dtype=label):
                    buf = io.BytesIO()
                    np.save(buf, np.zeros((n_rows, n_cols), dtype=dt))
                    manifest = self._manifest_for_npy(fx["foundation_doc"], td_path, f"bad_{label}.npy", buf.getvalue())
                    with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                        with self.assertRaisesRegex(FT.FeatureError, "dtype must be numeric"):
                            FT.load_foundation_manifest(manifest, base_dir=td_path)
                        self.assertEqual(load_spy.call_count, 0)
                        with self.assertRaisesRegex(FT.FeatureError, "dtype must be numeric"):
                            FT.FoundationScoreAdapter(manifest, export_meta=fx["export_meta"], base_dir=td_path)
                        self.assertEqual(load_spy.call_count, 0)

            # Valid float, signed integer, and unsigned integer kinds still load cleanly.
            for label, dt in (
                ("float_kind", np.float32),
                ("signed_int_kind", np.int64),
                ("unsigned_int_kind", np.uint8),
            ):
                with self.subTest(valid_dtype=label):
                    buf = io.BytesIO()
                    arr = np.ones((n_rows, n_cols), dtype=dt)
                    np.save(buf, arr)
                    manifest = self._manifest_for_npy(fx["foundation_doc"], td_path, f"ok_{label}.npy", buf.getvalue())
                    _, loaded, _ = FT.load_foundation_manifest(manifest, base_dir=td_path)
                    self.assertEqual(loaded.shape, (n_rows, n_cols))
                    self.assertEqual(loaded.dtype, np.float64)

    def test_foundation_loader_and_fold_samples_direct_fault_guards(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_doc = fx["foundation_doc"]
            arr = np.asarray(base_doc["values"], dtype=np.float64)

            # Truncated .npy header raises exact FeatureError (not plain ValueError) before np.load.
            for tlabel, raw_trunc in (
                ("trunc_magic", b"\x93NUMPY\x01"),
                ("trunc_len", b"\x93NUMPY\x01\x00"),
                ("trunc_body", b"\x93NUMPY\x01\x00\x40\x00{'descr':"),
            ):
                with self.subTest(truncated_header=tlabel):
                    manifest = self._manifest_for_npy(base_doc, td_path, f"{tlabel}.npy", raw_trunc)
                    with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                        with self.assertRaises(FT.FeatureError) as ctx:
                            FT.load_foundation_manifest(manifest, base_dir=td_path)
                        self.assertIs(type(ctx.exception), FT.FeatureError)
                        self.assertEqual(load_spy.call_count, 0)

            # Repeated sample ID refused directly on load_foundation_manifest.
            dup_samples = copy.deepcopy(base_doc)
            dup_samples["samples"][1] = dup_samples["samples"][0]
            with self.assertRaisesRegex(FT.FeatureError, "duplicate sample"):
                FT.load_foundation_manifest(dup_samples)

            # Repeated feature_names refused directly on load_foundation_manifest.
            dup_feats = copy.deepcopy(base_doc)
            dup_feats["feature_names"][1] = dup_feats["feature_names"][0]
            with self.assertRaisesRegex(FT.FeatureError, "duplicate feature_names"):
                FT.load_foundation_manifest(dup_feats)

            # Manifest with both values and values_npy refused directly on load_foundation_manifest.
            npy_path = td_path / "both_emb.npy"
            np.save(npy_path, arr)
            both_doc = copy.deepcopy(base_doc)
            both_doc["values_npy"] = npy_path.name
            both_doc["values_sha256"] = hashlib.sha256(npy_path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(FT.FeatureError, "exactly one"):
                FT.load_foundation_manifest(both_doc, base_dir=td_path)

            # Short inline row raises exact FeatureError (not plain ValueError).
            short_row = copy.deepcopy(base_doc)
            short_row["values"][0] = short_row["values"][0][:-1]
            with self.assertRaisesRegex(FT.FeatureError, "length does not match") as ctx_short:
                FT.load_foundation_manifest(short_row)
            self.assertIs(type(ctx_short.exception), FT.FeatureError)

            # Huge integer cell (10**400) raises exact FeatureError (not OverflowError), both dict and JSON file.
            huge_cell = copy.deepcopy(base_doc)
            huge_cell["values"][0][0] = 10 ** 400
            with self.assertRaisesRegex(FT.FeatureError, "overflows float64") as ctx_huge:
                FT.load_foundation_manifest(huge_cell)
            self.assertIs(type(ctx_huge.exception), FT.FeatureError)
            huge_path = td_path / "huge_cell_manifest.json"
            huge_path.write_text(json.dumps(huge_cell), encoding="utf-8")
            with self.assertRaisesRegex(FT.FeatureError, "overflows float64") as ctx_huge_file:
                FT.load_foundation_manifest(huge_path)
            self.assertIs(type(ctx_huge_file.exception), FT.FeatureError)

            # +/-inf values refused directly on load_foundation_manifest (inline and .npy).
            for inf_label, inf_val in (("pos_inf", float("inf")), ("neg_inf", float("-inf"))):
                with self.subTest(inf_inline=inf_label):
                    inf_doc = copy.deepcopy(base_doc)
                    inf_doc["values"][0][0] = inf_val
                    with self.assertRaisesRegex(FT.FeatureError, "cannot contain"):
                        FT.load_foundation_manifest(inf_doc)

            inf_arr = arr.copy()
            inf_arr[0, 0] = np.inf
            inf_buf = io.BytesIO()
            np.save(inf_buf, inf_arr)
            inf_npy_doc = self._manifest_for_npy(base_doc, td_path, "inf_vals.npy", inf_buf.getvalue())
            with self.assertRaisesRegex(FT.FeatureError, "cannot contain"):
                FT.load_foundation_manifest(inf_npy_doc, base_dir=td_path)

            # Fold file listing a sample twice refused directly on fold_file_samples.
            dup_in_test = copy.deepcopy(fx["fold_doc"])
            dup_in_test["test"][0].append(fx["samples"][0])
            with self.assertRaisesRegex(FT.FeatureError, "more than once"):
                FT.fold_file_samples(dup_in_test)

            dup_across_roles = copy.deepcopy(fx["fold_doc"])
            dup_across_roles["train"] = [fx["samples"][0]]
            with self.assertRaisesRegex(FT.FeatureError, "more than once"):
                FT.fold_file_samples(dup_across_roles)

    def test_values_npy_longdouble_overflow_refused_naming_float64_range(self):
        self.assertGreater(np.finfo(np.longdouble).max, np.longdouble("1e500"))
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path)
            base_doc = fx["foundation_doc"]
            base_ld = np.asarray(base_doc["values"], dtype=np.longdouble)

            overflow_cases = (
                ("pos_overflow", lambda a: a.__setitem__((0, 0), np.longdouble("1e500"))),
                ("neg_overflow", lambda a: a.__setitem__((0, 0), -np.longdouble("1e500"))),
                (
                    "overflow_with_nan",
                    lambda a: (
                        a.__setitem__((0, 0), np.longdouble("1e500")),
                        a.__setitem__((0, 1), np.longdouble("nan")),
                    ),
                ),
            )
            for label, mutator in overflow_cases:
                with self.subTest(longdouble_overflow=label):
                    arr_ld = base_ld.copy()
                    mutator(arr_ld)
                    self.assertTrue(bool(np.isfinite(arr_ld[0, 0])))
                    buf = io.BytesIO()
                    np.save(buf, arr_ld)
                    manifest = self._manifest_for_npy(base_doc, td_path, f"ld_{label}.npy", buf.getvalue())
                    with self.assertRaisesRegex(FT.FeatureError, "float64 range") as ctx_load:
                        FT.load_foundation_manifest(manifest, base_dir=td_path)
                    self.assertIs(type(ctx_load.exception), FT.FeatureError)
                    self.assertEqual(len(str(ctx_load.exception).splitlines()), 1)
                    with self.assertRaisesRegex(FT.FeatureError, "float64 range") as ctx_ad:
                        FT.FoundationScoreAdapter(manifest, export_meta=fx["export_meta"], base_dir=td_path)
                    self.assertIs(type(ctx_ad.exception), FT.FeatureError)
                    self.assertEqual(len(str(ctx_ad.exception).splitlines()), 1)

            # Pre-existing +/-inf in longdouble .npy still hits the explicit +/-inf refusal, not float64 range.
            for label, inf_val in (("pos_inf", np.longdouble("inf")), ("neg_inf", -np.longdouble("inf"))):
                with self.subTest(longdouble_inf=label):
                    arr_inf = base_ld.copy()
                    arr_inf[0, 0] = inf_val
                    buf = io.BytesIO()
                    np.save(buf, arr_inf)
                    manifest = self._manifest_for_npy(base_doc, td_path, f"ld_{label}.npy", buf.getvalue())
                    with self.assertRaisesRegex(FT.FeatureError, "cannot contain") as ctx_inf:
                        FT.load_foundation_manifest(manifest, base_dir=td_path)
                    self.assertNotIn("float64 range", str(ctx_inf.exception))

            # In-range longdouble and sub-float64 underflow load cleanly without RuntimeWarning.
            for label, mutator in (
                ("in_range", lambda a: None),
                ("underflow_to_zero", lambda a: a.__setitem__((0, 0), np.longdouble("1e-500"))),
            ):
                with self.subTest(longdouble_ok=label):
                    arr_ok = base_ld.copy()
                    mutator(arr_ok)
                    buf = io.BytesIO()
                    np.save(buf, arr_ok)
                    manifest = self._manifest_for_npy(base_doc, td_path, f"ld_ok_{label}.npy", buf.getvalue())
                    _, loaded, _ = FT.load_foundation_manifest(manifest, base_dir=td_path)
                    self.assertEqual(loaded.shape, base_ld.shape)
                    self.assertEqual(loaded.dtype, np.float64)
                    self.assertTrue(bool(np.all(np.isfinite(loaded))))

    def test_imputation_mean_overflow_with_scaling_off_stops_in_one_line(self):
        ids = synthetic_sample_ids(4, seed=749)
        cases = (
            (
                "missing_in_train",
                [
                    [1e308, 1.0],
                    [1e308, 2.0],
                    [None, 3.0],
                    [1e308, 4.0],
                ],
                np.array([0, 1, 2, 3], dtype=np.int64),
            ),
            (
                "missing_only_in_eval",
                [
                    [1e308, 1.0],
                    [1e308, 2.0],
                    [1e308, 3.0],
                    [None, 4.0],
                ],
                np.array([0, 1, 2], dtype=np.int64),
            ),
        )
        for label, values, train_idx in cases:
            with self.subTest(case=label):
                manifest = {
                    "format": "grm-rep-foundation-v1",
                    "dataset": "syn_impute_unscaled_probe",
                    "representation_kind": "embedding",
                    "exposure_audit": sample_exposure_audit(),
                    "samples": ids,
                    "feature_names": ["dim_a", "dim_b"],
                    "values": values,
                }
                ad_fit = FT.FoundationScoreAdapter(
                    manifest,
                    standardize=False,
                    pca_components=None,
                    impute_missing=True,
                )
                with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling") as ctx_fit:
                    ad_fit.fit(train_idx)
                self.assertIs(type(ctx_fit.exception), FT.FeatureError)
                self.assertEqual(len(str(ctx_fit.exception).splitlines()), 1)

                ad_ft = FT.FoundationScoreAdapter(
                    manifest,
                    standardize=False,
                    pca_components=None,
                    impute_missing=True,
                )
                with self.assertRaisesRegex(FT.FeatureError, "non-finite during scaling") as ctx_ft:
                    ad_ft.fit_transform(train_idx)
                self.assertIs(type(ctx_ft.exception), FT.FeatureError)
                self.assertEqual(len(str(ctx_ft.exception).splitlines()), 1)

    def test_npy_unknown_format_versions_four_and_nine_refused_with_exact_version_message(self):
        expected_msg = "values_npy uses an unsupported .npy format version"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            arr = np.asarray(fx["foundation_doc"]["values"], dtype="<f8")
            n_rows, n_cols = arr.shape
            hdr_text = f"{{'descr': '<f8', 'fortran_order': False, 'shape': ({n_rows}, {n_cols}), }}"
            payload = arr.tobytes()

            for major, minor in ((4, 0), (9, 9)):
                with self.subTest(version=(major, minor)):
                    raw_bytes = self._craft_npy_bytes(hdr_text, payload, version=(major, minor))
                    with self.assertRaises(FT.FeatureError) as ctx_hdr:
                        FT._validate_npy_header(raw_bytes, expected_shape=(n_rows, n_cols))
                    self.assertIs(type(ctx_hdr.exception), FT.FeatureError)
                    self.assertEqual(str(ctx_hdr.exception), expected_msg)
                    self.assertEqual(len(str(ctx_hdr.exception).splitlines()), 1)

                    manifest = self._manifest_for_npy(
                        fx["foundation_doc"],
                        td_path,
                        f"unknown_ver_{major}_{minor}.npy",
                        raw_bytes,
                    )
                    with mock.patch.object(FT.np, "load", wraps=FT.np.load) as load_spy:
                        with self.assertRaises(FT.FeatureError) as ctx_load:
                            FT.load_foundation_manifest(manifest, base_dir=td_path)
                        self.assertIs(type(ctx_load.exception), FT.FeatureError)
                        self.assertEqual(str(ctx_load.exception), expected_msg)
                        self.assertEqual(load_spy.call_count, 0)

                        with self.assertRaises(FT.FeatureError) as ctx_ad:
                            FT.FoundationScoreAdapter(
                                manifest,
                                export_meta=fx["export_meta"],
                                base_dir=td_path,
                            )
                        self.assertIs(type(ctx_ad.exception), FT.FeatureError)
                        self.assertEqual(str(ctx_ad.exception), expected_msg)
                        self.assertEqual(load_spy.call_count, 0)

                    for msg in (str(ctx_hdr.exception), str(ctx_load.exception), str(ctx_ad.exception)):
                        for sid in fx["samples"]:
                            self.assertNotIn(sid, msg)

    def _invalid_samples_cases(self, samples: list[str]):
        def _make_char_array() -> array.array:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                return array.array("u", "".join(samples))

        def _make_object_user_string() -> np.ndarray:
            arr = np.empty(len(samples), dtype=object)
            arr[0] = collections.UserString(samples[0])
            for idx in range(1, len(samples)):
                arr[idx] = samples[idx]
            return arr

        class _BareIndexedSamples:
            def __init__(self, items: list[str]) -> None:
                self._items = tuple(items)

            def __len__(self) -> int:
                return len(self._items)

            def __getitem__(self, idx: int) -> str:
                return self._items[idx]

        bare = _BareIndexedSamples(samples)
        self.assertNotIsInstance(bare, collections.abc.Sequence)
        self.assertGreaterEqual(len(samples), 3)

        return (
            ("str", lambda: ",".join(samples)),
            ("bytes", lambda: samples[0].encode("utf-8")),
            ("bytearray", lambda: bytearray(samples[0].encode("utf-8"))),
            ("memoryview", lambda: memoryview(samples[0].encode("utf-8"))),
            ("user_string", lambda: collections.UserString(",".join(samples))),
            ("array_char", _make_char_array),
            ("array_byte", lambda: array.array("B", samples[0].encode("ascii"))),
            ("array_byte_empty", lambda: array.array("B", b"")),
            ("range", lambda: range(len(samples))),
            ("list_int", lambda: list(range(len(samples)))),
            (
                "list_int_middle",
                lambda: [*samples[: len(samples) // 2], 42, *samples[len(samples) // 2 + 1 :]],
            ),
            ("tuple_bytes", lambda: tuple(sid.encode("ascii") for sid in samples)),
            ("list_user_string", lambda: [collections.UserString(samples[0]), *samples[1:]]),
            ("tuple_none", lambda: (None, *samples[1:])),
            ("bare_indexed", lambda: _BareIndexedSamples(samples)),
            ("numpy_bytes", lambda: np.array([sid.encode("ascii") for sid in samples])),
            ("numpy_bytes_empty", lambda: np.array([], dtype="S1")),
            ("numpy_int", lambda: np.arange(len(samples), dtype=np.int64)),
            ("numpy_int_empty", lambda: np.array([], dtype=np.int64)),
            ("numpy_object_int", lambda: np.array([1, *samples[1:]], dtype=object)),
            ("numpy_object_bytes", lambda: np.array([samples[0].encode("ascii"), *samples[1:]], dtype=object)),
            ("numpy_object_user_string", _make_object_user_string),
            ("numpy_object_none", lambda: np.array([None, *samples[1:]], dtype=object)),
            ("numpy_object_none_last", lambda: np.array([*samples[:-1], None], dtype=object)),
            ("numpy_0d", lambda: np.array(samples[0])),
            ("numpy_2d_row", lambda: np.array([samples])),
            ("numpy_2d_col", lambda: np.array(samples).reshape(-1, 1)),
            ("set", lambda: set(samples)),
            ("dict", lambda: {sid: idx for idx, sid in enumerate(samples)}),
            ("generator", lambda: (sid for sid in samples)),
            ("none", lambda: None),
            ("int_scalar", lambda: 42),
        )

    def test_foundation_adapter_snapshot_deep_copy_and_docstring_coverage(self):
        coerce_doc = " ".join((FT._coerce_sample_ids.__doc__ or "").split())
        self.assertIn("1-D collections.abc.Sequence or 1-D numpy array of strings", coerce_doc)
        self.assertIn("text, bytes, and array.array", coerce_doc)

        doc = " ".join((FT.FoundationScoreAdapter.__doc__ or "").split())
        for phrase in (
            "1-D collections.abc.Sequence or 1-D numpy array of strings",
            "array.array",
            "make_foundation_arm",
            "snapshot copy",
            "stops before any fit",
            "_select_rows",
            "takes samples_ as the rows' order",
            "comparison's own context",
            "context copied during",
            "keeps the check after",
            "Every other read is unchecked",
            "overwriting samples_",
            "another context on any thread",
            "fresh context on the comparison's thread",
            "context copied before the call",
            "another process",
            "subclass that replaces",
            "_raw_matrix",
        ):
            self.assertIn(phrase, doc, f"missing docstring coverage phrase: {phrase!r}")
        self.assertNotIn("spawned or forked before the call", doc)

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")

            adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=fx["export_meta"],
                pca_components=4,
            )
            snap = adapter.snapshot()
            expected_raw = snap._raw_matrix.copy()
            expected_samples = snap.samples_
            expected_audit = copy.deepcopy(snap.exposure_audit_)

            adapter._raw_matrix[:] = -99.0
            adapter.samples_ = tuple(reversed(adapter.samples_))
            adapter.exposure_audit_["checkpoint_id"] = "mutated/checkpoint"
            adapter.exposure_audit_["training_corpus"]["name"] = "mutated_nested_corpus"
            adapter.exposure_audit_["training_corpus"]["sources"][0] = "mutated_nested_source"
            adapter.manifest_meta_["samples"].reverse()
            adapter.standardize = False
            adapter.impute_missing = True
            adapter.pca_components = 1

            np.testing.assert_array_equal(snap._raw_matrix, expected_raw)
            self.assertIsInstance(snap.samples_, tuple)
            self.assertEqual(snap.samples_, expected_samples)
            self.assertEqual(snap.exposure_audit_, expected_audit)
            self.assertTrue(snap.standardize)
            self.assertFalse(snap.impute_missing)
            self.assertEqual(snap.pca_components, 4)

            # Snapshot also copies mutable 1-D numpy array and list samples_ into an independent tuple.
            adapter_np = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=fx["export_meta"],
                pca_components=4,
            )
            samples_arr = np.array(fx["samples"])
            adapter_np.samples_ = samples_arr
            snap_np = adapter_np.snapshot()
            samples_arr[:] = samples_arr[::-1]
            self.assertIsInstance(snap_np.samples_, tuple)
            self.assertEqual(snap_np.samples_, tuple(fx["samples"]))

            adapter_list = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=fx["export_meta"],
                pca_components=4,
            )
            samples_list = list(fx["samples"])
            adapter_list.samples_ = samples_list
            snap_list = adapter_list.snapshot()
            samples_list.reverse()
            self.assertIsInstance(snap_list.samples_, tuple)
            self.assertEqual(snap_list.samples_, tuple(fx["samples"]))

            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())
            with FT.active_export_sample_order(fx["samples"]):
                self.assertEqual(FT._ACTIVE_EXPORT_SAMPLES.get(), tuple(fx["samples"]))
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())
            with self.assertRaises(RuntimeError):
                with FT.active_export_sample_order(fx["samples"]):
                    self.assertEqual(FT._ACTIVE_EXPORT_SAMPLES.get(), tuple(fx["samples"]))
                    raise RuntimeError("forced exit")
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())

    def test_foundation_adapter_samples_property_coerces_valid_and_refuses_invalid_forms(self):
        expected_invalid_msg = "foundation adapter samples_ must be a 1-D sequence or 1-D numpy array of strings"

        class _StringSequence(collections.abc.Sequence):
            def __init__(self, items: list[str]) -> None:
                self._items = tuple(items)

            def __len__(self) -> int:
                return len(self._items)

            def __getitem__(self, idx):
                return self._items[idx]

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=fx["export_meta"],
                pca_components=4,
            )

            # Valid 1-D numpy unicode array, 1-D numpy object array of strings, and custom Sequence.
            arr_unicode = np.array(fx["samples"])
            adapter.samples_ = arr_unicode
            coerced_unicode = adapter.samples
            arr_unicode[:] = arr_unicode[::-1]
            self.assertIsInstance(coerced_unicode, tuple)
            self.assertEqual(coerced_unicode, tuple(fx["samples"]))

            arr_object = np.array(fx["samples"], dtype=object)
            adapter.samples_ = arr_object
            coerced_object = adapter.samples
            arr_object[:] = arr_object[::-1]
            self.assertIsInstance(coerced_object, tuple)
            self.assertEqual(coerced_object, tuple(fx["samples"]))

            adapter.samples_ = _StringSequence(fx["samples"])
            coerced_seq = adapter.samples
            self.assertIsInstance(coerced_seq, tuple)
            self.assertEqual(coerced_seq, tuple(fx["samples"]))

            for label, make_bad in self._invalid_samples_cases(fx["samples"]):
                with self.subTest(invalid_samples=label):
                    adapter.samples_ = make_bad()
                    with self.assertRaises(FT.FeatureError) as ctx:
                        _ = adapter.samples
                    self.assertIs(type(ctx.exception), FT.FeatureError)
                    self.assertEqual(str(ctx.exception), expected_invalid_msg)
                    self.assertEqual(len(str(ctx.exception).splitlines()), 1)
                    for sid in fx["samples"]:
                        self.assertNotIn(sid, str(ctx.exception))

    def test_foundation_adapter_snapshot_refuses_invalid_samples_forms(self):
        expected_invalid_msg = "foundation adapter samples_ must be a 1-D sequence or 1-D numpy array of strings"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=fx["export_meta"],
                pca_components=4,
            )

            arr_object = np.array(fx["samples"], dtype=object)
            adapter.samples_ = arr_object
            snap_object = adapter.snapshot()
            arr_object[:] = arr_object[::-1]
            self.assertIsInstance(snap_object.samples_, tuple)
            self.assertEqual(snap_object.samples_, tuple(fx["samples"]))

            for label, make_bad in self._invalid_samples_cases(fx["samples"]):
                with self.subTest(invalid_samples=label):
                    adapter.samples_ = make_bad()
                    with self.assertRaises(FT.FeatureError) as ctx:
                        adapter.snapshot()
                    self.assertIs(type(ctx.exception), FT.FeatureError)
                    self.assertEqual(str(ctx.exception), expected_invalid_msg)
                    self.assertEqual(len(str(ctx.exception).splitlines()), 1)
                    for sid in fx["samples"]:
                        self.assertNotIn(sid, str(ctx.exception))

    def test_non_string_sample_id_at_every_position_refused_across_samples_snapshot_and_select_rows(self):
        """Placing 42 or None at every sample ID index in a list or 1-D NumPy object array is refused with the exact type message by samples, snapshot, and _select_rows."""
        expected_msg = "foundation adapter samples_ must be a 1-D sequence or 1-D numpy array of strings"
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, id_mode="genome_shape")
            adapter = FT.FoundationScoreAdapter(
                fx["foundation_doc"],
                export_meta=fx["export_meta"],
                pca_components=4,
            )
            base_samples = tuple(adapter.samples)
            self.assertGreaterEqual(len(base_samples), 4)
            idx = np.arange(min(4, len(base_samples)), dtype=np.int64)

            for pos in range(len(base_samples)):
                for bad_val in (42, None):
                    bad_list = list(base_samples)
                    bad_list[pos] = bad_val
                    bad_arr = np.empty(len(base_samples), dtype=object)
                    bad_arr[:] = base_samples
                    bad_arr[pos] = bad_val

                    for form_name, bad_samples in (("list", bad_list), ("numpy_object", bad_arr)):
                        adapter.samples_ = bad_samples
                        with self.assertRaises(FT.FeatureError) as ctx_s:
                            _ = adapter.samples
                        self.assertIs(type(ctx_s.exception), FT.FeatureError)
                        self.assertEqual(
                            str(ctx_s.exception),
                            expected_msg,
                            f"samples {form_name} pos={pos} val={bad_val!r}",
                        )

                        adapter.samples_ = bad_samples
                        with self.assertRaises(FT.FeatureError) as ctx_sn:
                            adapter.snapshot()
                        self.assertIs(type(ctx_sn.exception), FT.FeatureError)
                        self.assertEqual(
                            str(ctx_sn.exception),
                            expected_msg,
                            f"snapshot {form_name} pos={pos} val={bad_val!r}",
                        )

                        adapter.samples_ = bad_samples
                        with FT.active_export_sample_order(base_samples):
                            with self.assertRaises(FT.FeatureError) as ctx_sr:
                                adapter._select_rows(idx)
                        self.assertIs(type(ctx_sr.exception), FT.FeatureError)
                        self.assertEqual(
                            str(ctx_sr.exception),
                            expected_msg,
                            f"_select_rows {form_name} pos={pos} val={bad_val!r}",
                        )

            adapter.samples_ = base_samples
            self.assertEqual(adapter.samples, base_samples)
            self.assertIsNone(FT._ACTIVE_EXPORT_SAMPLES.get())


if __name__ == "__main__":
    unittest.main()
