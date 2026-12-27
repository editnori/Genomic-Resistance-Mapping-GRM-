"""Synthetic unit and fold-isolation tests for BiophysicalVariantEncoder and .npy v3 header parsing."""

from __future__ import annotations

import copy
import hashlib
from pathlib import Path
import tempfile
import unittest

import numpy as np

from tests.point_mutations.common import SCRIPTS_DIR, build_synthetic_dataset, load_module

FEATURES = load_module("grm_pm_test_features_biophys", SCRIPTS_DIR / "features.py")


class TestBiophysicalVariantEncoder(unittest.TestCase):
    def _fixture(self):
        genes = ["locus_alpha", "locus_beta"]
        regions = [
            {"gene": "locus_alpha", "region": "pocket_one", "start": 80, "end": 100},
            {"gene": "locus_beta", "region": "pocket_two", "start": 200, "end": 220},
        ]
        train = [
            [{"gene": "locus_alpha", "change": "sub_one", "pos": 85, "ref_aa": "S", "alt_aa": "L"}],
            [{"gene": "locus_alpha", "change": "sub_two", "pos": 90, "ref_aa": "D", "alt_aa": "N"}],
            [{"gene": "locus_beta", "change": "sub_three", "pos": 210, "ref_aa": "R", "alt_aa": "P"}],
            [],
        ]
        test = [
            [{"gene": "locus_alpha", "change": "novel_in_pocket", "pos": 88, "ref_aa": "D", "alt_aa": "G"}],
            [{"gene": "locus_alpha", "change": "novel_outside", "pos": 130, "ref_aa": "A", "alt_aa": "V"}],
        ]
        return genes, regions, train, test

    def test_substitution_metrics_symmetry_and_values(self):
        m_same = FEATURES.substitution_biophysical_metrics("A", "A")
        self.assertEqual(m_same["sub_score"], 4.0)
        self.assertEqual(m_same["grantham"], 0.0)
        self.assertEqual(m_same["abs_hydro_delta"], 0.0)
        self.assertEqual(m_same["helix_breaker_change"], 0.0)

        m_ab = FEATURES.substitution_biophysical_metrics("D", "K")
        m_ba = FEATURES.substitution_biophysical_metrics("K", "D")
        self.assertEqual(m_ab["sub_score"], m_ba["sub_score"])
        self.assertAlmostEqual(m_ab["grantham"], m_ba["grantham"], places=12)
        self.assertAlmostEqual(m_ab["abs_charge_delta"], 2.0, places=12)

        m_pro = FEATURES.substitution_biophysical_metrics("L", "P")
        self.assertEqual(m_pro["helix_breaker_change"], 1.0)

    def test_rejects_invalid_residue_codes(self):
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES.substitution_biophysical_metrics("X", "A")
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES.substitution_biophysical_metrics("A", "Z")

    def test_unstandardized_region_distance_and_unseen_count(self):
        genes, regions, train, test = self._fixture()
        enc = FEATURES.BiophysicalVariantEncoder(
            target_genes=genes, regions=regions, standardize=False, default_far_distance=100.0
        )
        X_train = enc.fit_transform(train)
        X_test = enc.transform(test)
        self.assertEqual(X_train.shape, (4, len(enc.feature_names_)))
        self.assertEqual(X_test.shape, (2, len(enc.feature_names_)))

        names = list(enc.feature_names_)
        unseen_i = names.index("unseen_variant_count")
        dist_i = names.index("biophys:11#locus_alpha:min_region_distance")
        inreg_i = names.index("biophys:11#locus_alpha:in_region_count")
        reg_cnt_i = names.index("biophys_region:11#locus_alpha:10#pocket_one:80-100:variant_count")

        self.assertTrue(np.all(X_train[:, unseen_i] == 0.0))
        self.assertTrue(np.all(X_test[:, unseen_i] == 1.0))
        self.assertEqual(X_test[0, dist_i], 0.0)
        self.assertEqual(X_test[0, inreg_i], 1.0)
        self.assertEqual(X_test[0, reg_cnt_i], 1.0)
        self.assertEqual(X_test[1, dist_i], 30.0)
        self.assertEqual(X_test[1, inreg_i], 0.0)
        self.assertEqual(X_test[1, reg_cnt_i], 0.0)

    def test_fold_leakage_invariance_under_test_mutation(self):
        genes, regions, train, test = self._fixture()
        enc_a = FEATURES.BiophysicalVariantEncoder(target_genes=genes, regions=regions, standardize=True)
        enc_b = FEATURES.BiophysicalVariantEncoder(target_genes=genes, regions=regions, standardize=True)

        enc_a.fit(train)
        _ = enc_a.transform(test)

        mutated_test = [
            [
                {"gene": "locus_alpha", "change": "extreme_mut", "pos": 81, "ref_aa": "W", "alt_aa": "G"},
                {"gene": "locus_beta", "change": "extreme_mut_two", "pos": 205, "ref_aa": "C", "alt_aa": "R"},
            ]
        ]
        enc_b.fit(train)
        _ = enc_b.transform(mutated_test)

        self.assertEqual(enc_a.state_fingerprint(), enc_b.state_fingerprint())
        self.assertTrue(np.array_equal(enc_a.transform(test), enc_b.transform(test)))

    def test_deterministic_re_fit_and_zero_variance_scaling(self):
        genes, regions, train, test = self._fixture()
        enc_one = FEATURES.BiophysicalVariantEncoder(target_genes=genes, regions=regions, standardize=True)
        enc_two = FEATURES.BiophysicalVariantEncoder(target_genes=genes, regions=regions, standardize=True)
        mat_one = enc_one.fit_transform(train)
        mat_two = enc_two.fit_transform(train)
        self.assertTrue(np.array_equal(mat_one, mat_two))
        self.assertEqual(enc_one.state_fingerprint(), enc_two.state_fingerprint())
        self.assertTrue(np.all(np.isfinite(enc_one.transform(test))))

    def test_ignores_out_of_scope_genes_and_deduplicates_within_isolate(self):
        genes, regions, train, _ = self._fixture()
        enc = FEATURES.BiophysicalVariantEncoder(target_genes=genes, regions=regions, standardize=False)
        enc.fit(train)
        dup_iso = [
            [
                {"gene": "locus_alpha", "change": "sub_one", "pos": 85, "ref_aa": "S", "alt_aa": "L"},
                {"gene": "locus_alpha", "change": "sub_one", "pos": 85, "ref_aa": "S", "alt_aa": "L"},
                {"gene": "other_locus", "change": "ignored", "pos": 10, "ref_aa": "A", "alt_aa": "V"},
            ]
        ]
        X = enc.transform(dup_iso)
        cnt_i = enc.feature_names_.index("biophys:11#locus_alpha:variant_count")
        self.assertEqual(X[0, cnt_i], 1.0)

    def test_rejects_unfitted_transform_and_empty_fit(self):
        enc = FEATURES.BiophysicalVariantEncoder(target_genes=["locus_alpha"])
        with self.assertRaises(FEATURES.FeatureError):
            enc.transform([[]])
        with self.assertRaises(FEATURES.FeatureError):
            enc.fit([])

    def test_validates_region_specs_and_far_distance(self):
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES.BiophysicalVariantEncoder(target_genes=[])
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES.BiophysicalVariantEncoder(
                target_genes=["locus_alpha"],
                regions=[{"gene": "unknown_locus", "region": "r", "start": 1, "end": 5}],
            )
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES.BiophysicalVariantEncoder(target_genes=["locus_alpha"], default_far_distance=0.0)

    def test_npy_v3_header_validation_compatible_with_numpy25(self):
        arr = np.array([[1.0, 2.0], [3.0, 4.0]], dtype="<f8")
        header_dict = "{'descr': '<f8', 'fortran_order': False, 'shape': (2, 2), }"
        raw_hdr = header_dict.encode("utf-8")
        pad = 64 - ((12 + len(raw_hdr) + 1) % 64)
        padded = raw_hdr + (b" " * pad) + b"\n"
        npy_v3 = b"\x93NUMPY\x03\x00" + len(padded).to_bytes(4, "little") + padded + arr.tobytes()

        shape, dtype, offset = FEATURES._validate_npy_header(npy_v3, (2, 2), expected_n_samples=2)
        self.assertEqual(shape, (2, 2))
        self.assertEqual(dtype, np.dtype("<f8"))
        self.assertEqual(offset, 12 + len(padded))

    def test_npy_v3_header_rejects_malformed_dict_and_non_numeric(self):
        bad_hdr = b"{'descr': '|O', 'fortran_order': False, 'shape': (1, 1)}\n"
        bad_v3 = b"\x93NUMPY\x03\x00" + len(bad_hdr).to_bytes(4, "little") + bad_hdr + b"\x00" * 8
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES._validate_npy_header(bad_v3, (1, 1))

    def test_npy_v3_header_rejects_duplicate_keys(self):
        dup_hdr = b"{'descr': '<f8', 'descr': '<f8', 'fortran_order': False, 'shape': (1, 1)}\n"
        payload = b"\x93NUMPY\x03\x00" + len(dup_hdr).to_bytes(4, "little") + dup_hdr + b"\x00" * 8
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES._validate_npy_header(payload, (1, 1))

    def test_npy_v3_header_rejects_unknown_and_uppercase_keys(self):
        extra_hdr = b"{'descr': '<f8', 'fortran_order': False, 'shape': (1, 1), 'Extra': 1}\n"
        payload = b"\x93NUMPY\x03\x00" + len(extra_hdr).to_bytes(4, "little") + extra_hdr + b"\x00" * 8
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES._validate_npy_header(payload, (1, 1))

    def test_npy_v3_header_rejects_empty_shape_token_and_trailing_garbage(self):
        empty_dim = b"{'descr': '<f8', 'fortran_order': False, 'shape': (1, , 1)}\n"
        p_dim = b"\x93NUMPY\x03\x00" + len(empty_dim).to_bytes(4, "little") + empty_dim + b"\x00" * 8
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES._validate_npy_header(p_dim, (1, 1))

        trailing = b"{'descr': '<f8', 'fortran_order': False, 'shape': (1, 1)} extra\n"
        p_tr = b"\x93NUMPY\x03\x00" + len(trailing).to_bytes(4, "little") + trailing + b"\x00" * 8
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES._validate_npy_header(p_tr, (1, 1))

    def test_npy_v3_header_rejects_malformed_boolean_and_missing_comma(self):
        bad_bool = b"{'descr': '<f8', 'fortran_order': Falsehood, 'shape': (1, 1)}\n"
        p_bool = b"\x93NUMPY\x03\x00" + len(bad_bool).to_bytes(4, "little") + bad_bool + b"\x00" * 8
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES._validate_npy_header(p_bool, (1, 1))

        no_comma = b"{'descr': '<f8' 'fortran_order': False, 'shape': (1, 1)}\n"
        p_nc = b"\x93NUMPY\x03\x00" + len(no_comma).to_bytes(4, "little") + no_comma + b"\x00" * 8
        with self.assertRaises(FEATURES.FeatureError):
            FEATURES._validate_npy_header(p_nc, (1, 1))

    def test_biophysical_state_fingerprint_tracks_region_bounds_and_order_invariance(self):
        genes, regions_a, train, _ = self._fixture()
        # Same region names, identical training data, standardization OFF, ONLY bounds differ.
        regions_b = [
            {"gene": "locus_alpha", "region": "pocket_one", "start": 80, "end": 105},
            {"gene": "locus_beta", "region": "pocket_two", "start": 200, "end": 220},
        ]
        enc_a = FEATURES.BiophysicalVariantEncoder(
            target_genes=genes, regions=regions_a, standardize=False
        ).fit(train)
        enc_b = FEATURES.BiophysicalVariantEncoder(
            target_genes=genes, regions=regions_b, standardize=False
        ).fit(train)
        self.assertNotEqual(enc_a.state_fingerprint(), enc_b.state_fingerprint())

        # Equivalent reordered target_genes and regions produce identical state fingerprint.
        enc_reordered = FEATURES.BiophysicalVariantEncoder(
            target_genes=list(reversed(genes)),
            regions=list(reversed(regions_a)),
            standardize=False,
        ).fit(train)
        self.assertEqual(enc_a.state_fingerprint(), enc_reordered.state_fingerprint())

    def test_biophysical_feature_names_cannot_collide_across_delimiters(self):
        enc = FEATURES.BiophysicalVariantEncoder(
            target_genes=["loc_a", "loc_a:seg"],
            regions=[
                {"gene": "loc_a", "region": "seg:one", "start": 1, "end": 10},
                {"gene": "loc_a:seg", "region": "one", "start": 1, "end": 10},
            ],
            standardize=False,
        )
        self.assertEqual(len(enc.feature_names_), len(set(enc.feature_names_)))

    def test_npy_v3_end_to_end_loader_precheck_rejects_malformed_before_np_load(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fx = build_synthetic_dataset(td_path, n_samples=6, seed=7)
            n_rows = len(fx["samples"])
            n_cols = len(fx["foundation_doc"]["feature_names"])
            arr = np.arange(n_rows * n_cols, dtype="<f8").reshape(n_rows, n_cols)
            payload_bytes = arr.tobytes()

            def make_v3_bytes(body: bytes, *, add_lf: bool = True, pad_byte: bytes = b" ") -> bytes:
                term = b"\n" if add_lf else b""
                rem = (12 + len(body) + len(term)) % 64
                pad = (64 - rem) % 64
                hdr = body + (pad_byte * pad) + term
                return b"\x93NUMPY\x03\x00" + len(hdr).to_bytes(4, "little") + hdr + payload_bytes

            # 1. Valid v1, v2, and v3 fixtures load cleanly end-to-end.
            valid_v1 = td_path / "valid_v1.npy"
            np.save(valid_v1, arr)
            m_v1 = copy.deepcopy(fx["foundation_doc"])
            del m_v1["values"]
            m_v1["values_npy"] = valid_v1.name
            m_v1["values_sha256"] = hashlib.sha256(valid_v1.read_bytes()).hexdigest()
            _, loaded_v1, _ = FEATURES.load_foundation_manifest(
                m_v1, base_dir=td_path, expected_n_samples=n_rows
            )
            np.testing.assert_array_equal(loaded_v1, arr)

            hdr_dict = f"{{'descr': '<f8', 'fortran_order': False, 'shape': ({n_rows}, {n_cols}), }}".encode("utf-8")
            rem_v2 = (10 + len(hdr_dict) + 1) % 64
            pad_v2 = (64 - rem_v2) % 64
            hdr_v2 = hdr_dict + b" " * pad_v2 + b"\n"
            valid_v2 = td_path / "valid_v2.npy"
            valid_v2.write_bytes(b"\x93NUMPY\x02\x00" + len(hdr_v2).to_bytes(4, "little") + hdr_v2 + payload_bytes)
            m_v2 = copy.deepcopy(fx["foundation_doc"])
            del m_v2["values"]
            m_v2["values_npy"] = valid_v2.name
            m_v2["values_sha256"] = hashlib.sha256(valid_v2.read_bytes()).hexdigest()
            _, loaded_v2, _ = FEATURES.load_foundation_manifest(
                m_v2, base_dir=td_path, expected_n_samples=n_rows
            )
            np.testing.assert_array_equal(loaded_v2, arr)

            valid_v3 = td_path / "valid_v3.npy"
            valid_v3.write_bytes(make_v3_bytes(hdr_dict))
            m_v3 = copy.deepcopy(fx["foundation_doc"])
            del m_v3["values"]
            m_v3["values_npy"] = valid_v3.name
            m_v3["values_sha256"] = hashlib.sha256(valid_v3.read_bytes()).hexdigest()
            _, loaded_v3, _ = FEATURES.load_foundation_manifest(
                m_v3, base_dir=td_path, expected_n_samples=n_rows
            )
            np.testing.assert_array_equal(loaded_v3, arr)

            # 2. Guard np.load so any malformed v3 header fails in precheck before np.load.
            orig_load = FEATURES.np.load

            def forbid_load(*_a, **_kw):
                raise AssertionError("np.load must not be reached on malformed v3 header")

            FEATURES.np.load = forbid_load
            try:
                arabic_six = chr(1638)
                bad_cases = [
                    ("leading_zero", make_v3_bytes(f"{{'descr': '<f8', 'fortran_order': False, 'shape': (0{n_rows}, {n_cols})}}".encode("utf-8"))),
                    ("unicode_digit", make_v3_bytes(f"{{'descr': '<f8', 'fortran_order': False, 'shape': ({arabic_six}, {n_cols})}}".encode("utf-8"))),
                    ("bare_singleton", make_v3_bytes(f"{{'descr': '<f8', 'fortran_order': False, 'shape': ({n_rows})}}".encode("utf-8"))),
                    ("missing_lf", make_v3_bytes(hdr_dict, add_lf=False)),
                    ("tab_padding", make_v3_bytes(hdr_dict, pad_byte=b"\t")),
                    ("duplicate_key", make_v3_bytes(f"{{'descr': '<f8', 'descr': '<f8', 'fortran_order': False, 'shape': ({n_rows}, {n_cols})}}".encode("utf-8"))),
                    ("unknown_key", make_v3_bytes(f"{{'descr': '<f8', 'fortran_order': False, 'shape': ({n_rows}, {n_cols}), 'extra': 'x'}}".encode("utf-8"))),
                ]
                for label, raw in bad_cases:
                    bad_file = td_path / f"bad_{label}.npy"
                    bad_file.write_bytes(raw)
                    m_bad = copy.deepcopy(fx["foundation_doc"])
                    del m_bad["values"]
                    m_bad["values_npy"] = bad_file.name
                    m_bad["values_sha256"] = hashlib.sha256(raw).hexdigest()
                    with self.subTest(case=label):
                        with self.assertRaises(FEATURES.FeatureError):
                            FEATURES.load_foundation_manifest(
                                m_bad, base_dir=td_path, expected_n_samples=n_rows
                            )
            finally:
                FEATURES.np.load = orig_load


if __name__ == "__main__":
    unittest.main()
