"""Unit tests for src/drugs.rs vocabulary parsing, adapter registries, and protocol guards.

This module reads only the repository's committed tables (src/drugs.rs,
scripts/c3-inputs/lists.tsv, and scripts/bench/adapters/) plus synthetic
mutated copies created in temporary directories outside the repository; it
reads no real genome, isolate, or phenotype record.
"""

from __future__ import annotations

import csv
import json
import shutil
import tempfile
import traceback
import unittest
from pathlib import Path

from scripts.bench.protocol import (
    ADAPTERS_DIR,
    ALL_ADAPTER_REGISTRIES,
    ALL_TOOLS,
    BenchError,
    COMPARISON_END_TO_END,
    COMPARISON_FIXED_LEARNER,
    EXTERNAL_COHORT_FORMAT,
    FOLD_FILE_FORMAT,
    MAX_I_RECORD_IDS,
    MODE_PRETRAINED,
    MODE_TRAINABLE,
    NO_EXECUTOR_TOOLS,
    PRETRAINED_TOOLS,
    TIER_PROXY_CLASS,
    TIER_SUPPORTED_PRIMARY,
    TIER_SUPPORTED_UNGRADED,
    TIER_UNSUPPORTED,
    TRAINABLE_TOOLS,
    VALID_TIME_PROVENANCES,
    load_adapter,
    load_all_adapters,
    load_fold_file,
    load_m_datasets,
    load_rev14_m_registry,
    normalize_dataset_name,
    parse_iso_date,
    read_i_record_ids,
    resolve_dataset_in_m,
    validate_external_cohort,
    validate_genome_call_record,
    validate_time_provenance,
)
from scripts.bench.vocab import DRUGS_RS, REPO_ROOT, _extract_slice, dataset_id, drug_slug, load_vocabulary
from tests.bench.common import synthetic_genome_ids


class VocabularyTests(unittest.TestCase):
    def test_parses_src_drugs_rs_vocabulary_and_inhibitors(self):
        v = load_vocabulary(DRUGS_RS)
        self.assertGreaterEqual(len(v.drugs), 130)
        self.assertIn("meropenem", v.drugs)
        self.assertIn("rifampin", v.drugs)
        self.assertIn("para-aminosalicylic acid", v.drugs)
        self.assertIn("clavulanate", v.inhibitors)
        self.assertIn("avibactam", v.inhibitors)
        self.assertEqual(v.overrides["rifampicin"], "rifampin")

    def test_v01_empty_drug_list_refused(self):
        # Kills planted fault V01 (vocab.py:37 empty slice accepted)
        empty_rs = 'const GRM_VOCABULARY: &[&str] = &[];\n'
        with self.assertRaisesRegex(ValueError, "parsed empty"):
            _extract_slice(empty_rs, "GRM_VOCABULARY")

    def test_canonical_rules_match_src_drugs_rs(self):
        v = load_vocabulary(DRUGS_RS)
        for good in (
            "meropenem",
            "amoxicillin/clavulanate",
            "ceftazidime/avibactam",
            "sulfamethoxazole/trimethoprim",
            "dalfopristin/quinupristin",
            "para-aminosalicylic acid",
            "cefpodoxime/ceftriaxone",
        ):
            self.assertTrue(v.is_canonical(good), good)

        for bad in (
            "rifampicin",
            "trimethoprim/sulfamethoxazole",
            "clavulanate/amoxicillin",
            "quinupristin/dalfopristin",
            "Meropenem",
            "meropenem/meropenem",
            "clavulanate",
            "not_a_drug",
            "",
        ):
            self.assertFalse(v.is_canonical(bad), bad)

        self.assertEqual(v.canonicalize("Rifampicin"), "rifampin")
        self.assertEqual(v.canonicalize("trimethoprim/sulfamethoxazole"), "sulfamethoxazole/trimethoprim")
        self.assertEqual(v.canonicalize("amoxicillin/clavulanic acid"), "amoxicillin/clavulanate")
        self.assertEqual(v.class_of("meropenem"), "carbapenem")
        self.assertEqual(v.class_of("amoxicillin/clavulanate"), "penicillin + inhibitor")
        self.assertEqual(v.class_of("ceftazidime/avibactam"), "cephalosporin + inhibitor")
        self.assertEqual(v.class_of("sulfamethoxazole/trimethoprim"), "folate pathway combination")

    def test_rev14_lists_match_canonical_vocab_and_m_datasets(self):
        v = load_vocabulary(DRUGS_RS)
        lists_tsv = REPO_ROOT / "scripts" / "c3-inputs" / "lists.tsv"
        with lists_tsv.open(encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(rows), 268)
        for r in rows:
            ab = r["antibiotic"]
            self.assertTrue(v.is_canonical(ab), f"rev14 antibiotic not canonical: {ab}")
            self.assertEqual(dataset_id(r["species_slug"], ab), r["dataset"])
            self.assertEqual(r["dataset"].split("__", 1)[1], drug_slug(ab))
        all_274, m_36 = load_rev14_m_registry()
        self.assertEqual(len(all_274), 274)
        self.assertEqual(len(m_36), 36)
        m_sets = load_m_datasets()
        self.assertEqual(m_sets, m_36)
        l_m_sets = load_m_datasets(lists_tsv)
        self.assertEqual(len(l_m_sets), 35)
        self.assertTrue(l_m_sets < m_36)
        # 36th held M dataset (outside lineage set L and outside the 238 non-M refit datasets)
        self.assertEqual(m_36 - l_m_sets, frozenset({"staphylococcus_aureus__vancomycin"}))
        self.assertIn("mycobacterium_tuberculosis__isoniazid", m_sets)

        # Finding 13: resolve_dataset_in_m auto-resolves known rev14 datasets and stops on unknown when unset
        self.assertIs(resolve_dataset_in_m("staphylococcus_aureus__vancomycin", None), True)
        self.assertIs(resolve_dataset_in_m("mycobacterium_tuberculosis__isoniazid", None), True)
        self.assertIs(resolve_dataset_in_m("mycobacterium_tuberculosis__rifampin", None), False)
        self.assertIs(resolve_dataset_in_m("synthetic_sp__unknown_drug", True), True)
        self.assertIs(resolve_dataset_in_m("synthetic_sp__unknown_drug", False), False)
        with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
            resolve_dataset_in_m("synthetic_sp__unknown_drug", None)

    def test_resolve_dataset_in_m_refuses_conflicting_marks_all_274_and_non_bool(self):
        """Pre-review fix: for all 274 committed datasets (36 held M + 238 non-M),
        a stated in_m differing from the table raises ValueError; matching marks
        pass; datasets outside the 274 accept explicit bool in_m and refuse None
        or non-bool."""
        all_274, m_36 = load_rev14_m_registry()
        non_m_238 = all_274 - m_36
        self.assertEqual(len(all_274), 274)
        self.assertEqual(len(m_36), 36)
        self.assertEqual(len(non_m_238), 238)

        # All 36 held M datasets: None -> True, True -> True, False -> ValueError
        for ds in sorted(m_36):
            with self.subTest(held_m_dataset=ds):
                self.assertIs(resolve_dataset_in_m(ds, None), True)
                self.assertIs(resolve_dataset_in_m(ds, True), True)
                with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=False"):
                    resolve_dataset_in_m(ds, False)

        # All 238 committed non-M datasets: None -> False, False -> False, True -> ValueError
        for ds in sorted(non_m_238):
            with self.subTest(non_m_dataset=ds):
                self.assertIs(resolve_dataset_in_m(ds, None), False)
                self.assertIs(resolve_dataset_in_m(ds, False), False)
                with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=True"):
                    resolve_dataset_in_m(ds, True)

        # Outside-table datasets: explicit bool accepted, None refused
        for ds_out in ("vibrio_cholerae__meropenem", "synthetic_sp__unknown_drug"):
            self.assertNotIn(ds_out, all_274)
            self.assertIs(resolve_dataset_in_m(ds_out, True), True)
            self.assertIs(resolve_dataset_in_m(ds_out, False), False)
            with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                resolve_dataset_in_m(ds_out, None)

        # Non-bool explicit_in_m refused across held M, non-M, and outside-table datasets
        for ds in (
            "staphylococcus_aureus__vancomycin",
            "escherichia_coli__tetracycline",
            "vibrio_cholerae__meropenem",
        ):
            for bad_val in (0, 1, "true", "false", "", []):
                with self.subTest(dataset=ds, bad_in_m=bad_val):
                    with self.assertRaisesRegex(ValueError, "in_m must be bool or None"):
                        resolve_dataset_in_m(ds, bad_val)  # type: ignore[arg-type]

        # A stop prints a type name for a value that is not text and `redacted` for a name or value that holds a
        # listed ID; a clean name and a clean text value still print.
        gid = synthetic_genome_ids(1, seed=4419)[0]
        number_id = 31  # a made-up number listed as an ID, as a caller's numeric IDs would be
        held_name = "staphylococcus_aureus__vancomycin"
        for dataset, in_m, listed, expected in (
            (number_id, None, [str(number_id)], "dataset must be str, got int"),
            (number_id, True, [], "dataset must be str, got int"),
            (f"synthetic_sp__{gid}", 0, [gid], "redacted: in_m must be bool or None, got int"),
            (f"synthetic_sp__{gid}", [gid], [gid], "redacted: in_m must be bool or None, got list"),
            (held_name, f"true_{gid}", [gid], f"{held_name}: in_m must be bool or None, got redacted"),
            (held_name, "true", [gid], f"{held_name}: in_m must be bool or None, got 'true'"),
            (held_name, 1, [gid], f"{held_name}: in_m must be bool or None, got int"),
            # A listed ID with a tab, held in the name as its own repr spelling (a backslash and `t`).
            (f"synthetic_sp__{gid}\\t1", 0, [f"{gid}\t1"], "redacted: in_m must be bool or None, got int"),
            (held_name, f"true_{gid}\\t1", [f"{gid}\t1"], f"{held_name}: in_m must be bool or None, got redacted"),
        ):
            with self.subTest(stop=expected):
                with self.assertRaises(ValueError) as ctx:
                    resolve_dataset_in_m(dataset, in_m, listed_ids=listed)  # type: ignore[arg-type]
                self.assertEqual(str(ctx.exception), expected)
                self.assertNotIn(gid, "".join(traceback.format_exception(ctx.exception)))

    def test_ruling169_resolve_dataset_in_m_near_miss_all_36_held_m_and_zero_collisions(self):
        """Ruling 169 Item 4: any dataset name matching one of the 36 held M datasets
        after trimming spaces, lowercasing, and folding underscore runs stops with
        ValueError even when explicit_in_m is False, True, or None (108 core near-miss
        cases across all 36 held M datasets plus expanded/mixed forms), and 0 of the
        238 non-M datasets collide with the 36 held M datasets under normalization."""
        all_274, m_36 = load_rev14_m_registry()
        non_m_238 = all_274 - m_36
        self.assertEqual(len(m_36), 36)
        self.assertEqual(len(non_m_238), 238)

        # Verify 0 collisions among the 36 held M datasets and 0 collisions against the 238 non-M datasets
        m_norms = {normalize_dataset_name(ds): ds for ds in m_36}
        self.assertEqual(len(m_norms), 36)
        collisions = [ds for ds in non_m_238 if normalize_dataset_name(ds) in m_norms]
        self.assertEqual(collisions, [])

        # 3 primary near-miss forms on ALL 36 held M datasets = 108 cases (plus triple underscore & mixed case)
        core_cases = 0
        for ds in sorted(m_36):
            forms = [
                ("spaces", f" {ds} "),
                ("upper", ds.upper()),
                ("single_underscore", ds.replace("__", "_")),
                ("mixed_case", ds.title()),
                ("triple_underscore", ds.replace("__", "___")),
                ("combined", f"  {ds.upper().replace('__', '___')}  "),
            ]
            for form_name, near_miss in forms:
                self.assertNotEqual(near_miss, ds)
                self.assertEqual(normalize_dataset_name(near_miss), normalize_dataset_name(ds))
                if form_name in ("spaces", "upper", "single_underscore"):
                    core_cases += 1
                for explicit_in_m in (False, True, None):
                    with self.subTest(dataset=ds, form=form_name, explicit_in_m=explicit_in_m):
                        with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                            resolve_dataset_in_m(near_miss, explicit_in_m)
        self.assertEqual(core_cases, 108)

        # A near-miss name is a held name up to case, spaces and underscores, so no made-up genome ID can sit in it.
        # The listed entry here is cut from the upper-case form instead, and the stop prints `redacted` for it; a
        # near-miss name that holds no listed entry still prints.
        held = sorted(m_36)[0]
        near_miss = f" {held.upper()} "
        piece = held.upper()[2:-2]
        self.assertNotIn(piece, held)
        tail = f"is a near-miss of held M dataset {held!r}; held M dataset names must match the committed name exactly"
        for listed, expected in (
            ([piece], f"refused: dataset redacted {tail}"),
            ([], f"refused: dataset {near_miss!r} {tail}"),
        ):
            with self.subTest(near_miss_listed=len(listed)):
                with self.assertRaises(ValueError) as ctx:
                    resolve_dataset_in_m(near_miss, None, listed_ids=listed)
                self.assertEqual(str(ctx.exception), expected)

        # Exact committed names and non-colliding outside-table names still work as specified
        self.assertIs(resolve_dataset_in_m("staphylococcus_aureus__vancomycin", None), True)
        self.assertIs(resolve_dataset_in_m("staphylococcus_aureus__vancomycin", True), True)
        self.assertIs(resolve_dataset_in_m("vibrio_cholerae__meropenem", False), False)
        self.assertIs(resolve_dataset_in_m("vibrio_cholerae__meropenem", True), True)

    def test_ruling174_near_miss_whitespace_quad_underscore_and_non_held_kills_h01_h02_h04(self):
        """Ruling 174 Findings 4, 5, and 20 (kills H01, H02, and H04):
        - H01: tab and no-break space at each end of a near-miss held M dataset name stop with ValueError.
        - H02: 4 underscores in a row in a near-miss held M dataset name stop with ValueError.
        - H04: near-miss of a non-held dataset name goes on cleanly with its explicit bool in_m mark."""
        all_274, m_36 = load_rev14_m_registry()
        non_m_238 = all_274 - m_36
        self.assertEqual(len(m_36), 36)
        self.assertEqual(len(non_m_238), 238)

        # Kills H01 and H02 across all 36 held M datasets
        for ds in sorted(m_36):
            near_misses = [
                ("leading_tab", f"\t{ds}"),
                ("trailing_tab", f"{ds}\t"),
                ("leading_nbsp", f"\u00a0{ds}"),
                ("trailing_nbsp", f"{ds}\u00a0"),
                ("quad_underscore", ds.replace("__", "____")),
            ]
            for form_name, bad_ds in near_misses:
                self.assertNotEqual(bad_ds, ds)
                for explicit_in_m in (False, True, None):
                    with self.subTest(held_m_dataset=ds, form=form_name, explicit_in_m=explicit_in_m):
                        with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                            resolve_dataset_in_m(bad_ds, explicit_in_m)

        # Kills H04: near-miss of a non-held dataset goes on cleanly with explicit bool in_m (False and True)
        for non_held in sorted(non_m_238):
            for form_name, near_non_held in (
                ("spaces", f" {non_held} "),
                ("upper", non_held.upper()),
            ):
                self.assertNotIn(near_non_held, all_274)
                with self.subTest(non_held_dataset=non_held, form=form_name):
                    self.assertIs(resolve_dataset_in_m(near_non_held, False), False)
                    self.assertIs(resolve_dataset_in_m(near_non_held, True), True)
                    with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                        resolve_dataset_in_m(near_non_held, None)

    def test_ruling165_p7_p8_p9_m_registry_cross_checks_and_custom_in_m_parsing(self):
        """Kills P7 (F36 protocol.py:214), P8 (F37 protocol.py:223), and P9 (F38 protocol.py:238):
        - P7: synthetic non-M dataset table naming an unknown extra dataset is refused,
        - P8: synthetic lists.tsv with one M mark flipped to disagree is refused,
        - P9: blank, '0', and non-'1' marks in a custom list do NOT count as M."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            rev14_p = tdir / "rev14.tsv"
            not_m_ok = tdir / "not_m_ok.tsv"
            lists_ok = tdir / "lists_ok.tsv"
            rev14_p.write_text(
                "dataset\nsp_a__drug_1\nsp_a__drug_2\nsp_b__drug_3\n",
                encoding="utf-8",
            )
            not_m_ok.write_text(
                "dataset\nsp_a__drug_1\nsp_b__drug_3\n",
                encoding="utf-8",
            )
            lists_ok.write_text(
                "dataset\tin_M\nsp_a__drug_1\t0\nsp_a__drug_2\t1\n",
                encoding="utf-8",
            )
            # Baseline valid synthetic registry loads cleanly
            all_ds, m_ds = load_rev14_m_registry(
                rev14_tsv=rev14_p, refit_not_m_tsv=not_m_ok, c3_lists_tsv=lists_ok
            )
            self.assertEqual(all_ds, frozenset({"sp_a__drug_1", "sp_a__drug_2", "sp_b__drug_3"}))
            self.assertEqual(m_ds, frozenset({"sp_a__drug_2"}))

            # Kills P7 (F36): refit non-M table naming an unknown extra dataset is refused
            not_m_extra = tdir / "not_m_extra.tsv"
            not_m_extra.write_text(
                "dataset\nsp_a__drug_1\nsp_b__drug_3\nsp_unknown__drug_extra\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(BenchError, "outside rev14 dataset list"):
                load_rev14_m_registry(
                    rev14_tsv=rev14_p, refit_not_m_tsv=not_m_extra, c3_lists_tsv=lists_ok
                )

            # Kills P8 (F37): lists.tsv with one M mark flipped (0->1 and 1->0) is refused
            lists_flip_a = tdir / "lists_flip_a.tsv"
            lists_flip_a.write_text(
                "dataset\tin_M\nsp_a__drug_1\t1\nsp_a__drug_2\t1\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(BenchError, "M-mark mismatch"):
                load_rev14_m_registry(
                    rev14_tsv=rev14_p, refit_not_m_tsv=not_m_ok, c3_lists_tsv=lists_flip_a
                )
            lists_flip_b = tdir / "lists_flip_b.tsv"
            lists_flip_b.write_text(
                "dataset\tin_M\nsp_a__drug_1\t0\nsp_a__drug_2\t0\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(BenchError, "M-mark mismatch"):
                load_rev14_m_registry(
                    rev14_tsv=rev14_p, refit_not_m_tsv=not_m_ok, c3_lists_tsv=lists_flip_b
                )

            # Kills P9 (F38): blank, '0', and other non-'1' marks in custom list do NOT count as M
            custom_lists = tdir / "custom_lists.tsv"
            custom_lists.write_text(
                "dataset\tin_M\n"
                "ds_marked_one\t1\n"
                "ds_marked_zero\t0\n"
                "ds_marked_blank\t\n"
                "ds_marked_two\t2\n"
                "ds_marked_true\ttrue\n"
                "ds_marked_yes\tyes\n"
                "ds_marked_m\tM\n"
                "ds_marked_padded\t 1 \n",
                encoding="utf-8",
            )
            self.assertEqual(load_m_datasets(custom_lists), frozenset({"ds_marked_one"}))

    def test_n03_parse_iso_date_rejects_compact_and_iso_week_formats(self):
        """Kills planted fault N03: strict YYYY-MM-DD regex rejects compact and ISO week dates.
        A stop gives the field name and the value's type and length, never the value, and does not chain the
        parser's own error, which quotes it."""
        parsed = parse_iso_date("sample_date", "2020-01-01")
        self.assertEqual((parsed.year, parsed.month, parsed.day), (2020, 1, 1))
        for bad in ("20200101", "2020-W01-1", "2020-W01-7", "2020-1-1"):
            with self.subTest(bad_date=bad):
                with self.assertRaisesRegex(BenchError, "YYYY-MM-DD"):
                    parse_iso_date("sample_date", bad)

        gid = synthetic_genome_ids(1, seed=4417)[0]
        # Full-width digits pass the date pattern, and the parser's error then quotes the value.
        wide_digits = "".join(chr(0xFF10 + int(ch)) if ch.isdigit() else ch for ch in "2020-01-01")
        for val, expected in (
            (gid, f"sample_date must be YYYY-MM-DD, got str of length {len(gid)}"),
            (f"2020-01-01{gid}", f"sample_date must be YYYY-MM-DD, got str of length {10 + len(gid)}"),
            (7, "sample_date must be YYYY-MM-DD, got int"),
            (None, "sample_date must be YYYY-MM-DD, got NoneType"),
            ("2023-02-29", "sample_date is not a real calendar date: got str of length 10"),
            (wide_digits, "sample_date is not a real calendar date: got str of length 10"),
        ):
            with self.subTest(stop=expected):
                with self.assertRaises(BenchError) as ctx:
                    parse_iso_date("sample_date", val)
                self.assertEqual(str(ctx.exception), expected)
                printed = "".join(traceback.format_exception(ctx.exception))
                self.assertNotIn(str(val) if isinstance(val, str) else gid, printed)
                # The parser's error is neither the stop's cause nor kept as its context, where a logger could
                # still print it.
                self.assertIsNone(ctx.exception.__cause__)
                self.assertIsNone(ctx.exception.__context__)

    def test_time_provenance_label_stops_list_allowed_labels_and_never_print_the_label(self):
        """The prospective-label stop and the unknown-label stop say what was wrong and list the 4 allowed labels,
        never the caller's label, which can hold a genome ID."""
        gid = synthetic_genome_ids(1, seed=4418)[0]
        allowed = sorted(VALID_TIME_PROVENANCES)
        self.assertEqual(len(allowed), 4)
        prospective_stop = (
            "refused: time-split provenance label must be text and must never contain 'prospective'; "
            f"it must be one of {allowed}"
        )
        unknown_stop = f"invalid time_provenance label: it must be one of {allowed}"
        dates = {
            "fold_cutoff_date": "2020-01-01",
            "software_release_date": "2019-01-01",
            "database_release_date": "2019-01-01",
            "weights_release_date": "2019-01-01",
            "training_labels_max_date": "2019-01-01",
            "mode": MODE_PRETRAINED,
        }
        ok = validate_time_provenance(split_scheme="time", declared_label="pins_before_cutoff", **dates)
        self.assertEqual(ok["label"], "pins_before_cutoff")
        for label, expected in (
            (f"prospective_{gid}", prospective_stop),
            (f"{gid}_PROSPECTIVE", prospective_stop),
            (7, prospective_stop),
            (None, prospective_stop),
            (f"retrospective_{gid}", unknown_stop),
            ("retrospective", unknown_stop),
        ):
            with self.subTest(label_type=type(label).__name__, stop=expected[:12]):
                with self.assertRaises(BenchError) as ctx:
                    validate_time_provenance(split_scheme="time", declared_label=label, **dates)  # type: ignore[arg-type]
                self.assertEqual(str(ctx.exception), expected)
                printed = "".join(traceback.format_exception(ctx.exception))
                self.assertNotIn(gid, printed)


class AdapterRegistryTests(unittest.TestCase):
    def test_all_11_adapters_load_zero_made_up_db_digests_and_kover_no_executor(self):
        adapters = load_all_adapters(ADAPTERS_DIR, include_no_executor=True)
        self.assertEqual(set(adapters), set(ALL_ADAPTER_REGISTRIES))
        self.assertEqual(len(adapters), 11)

        # Finding 4: kover is NOT in active runnable ALL_TOOLS and is explicitly marked no executor
        self.assertNotIn("kover", ALL_TOOLS)
        self.assertEqual(NO_EXECUTOR_TOOLS, ("kover",))
        self.assertEqual(len(ALL_TOOLS), 10)
        self.assertIs(adapters["kover"].manifest.get("executor_available"), False)
        # Finding 11: kover manifest explicitly calls its fit planned (no code calls it)
        self.assertTrue(adapters["kover"].manifest["genotype_to_drug_rule"].lower().startswith("planned"))

        # Finding 13: 0 of 11 manifests carry a made-up DB digest
        for tool, spec in adapters.items():
            db_pin = spec.manifest["database_pin"]
            if db_pin is not None:
                self.assertIn("sha256", db_pin, tool)
                self.assertIsNone(db_pin["sha256"], f"{tool} must not carry a made-up database sha256")

        for tool in PRETRAINED_TOOLS:
            spec = adapters[tool]
            self.assertEqual(spec.mode, MODE_PRETRAINED)
            self.assertEqual(spec.comparison_kind, COMPARISON_END_TO_END)
            self.assertIsNotNone(spec.manifest["database_pin"])
            self.assertEqual(len(spec.species_support), 274, tool)

        for tool in TRAINABLE_TOOLS:
            spec = adapters[tool]
            self.assertEqual(spec.mode, MODE_TRAINABLE)
            self.assertEqual(spec.comparison_kind, COMPARISON_FIXED_LEARNER)
            self.assertEqual(len(spec.species_support), 274, tool)

        self.assertEqual(adapters["kover"].mode, MODE_TRAINABLE)
        self.assertEqual(adapters["kover"].comparison_kind, COMPARISON_END_TO_END)
        self.assertEqual(len(adapters["kover"].species_support), 274)

    def test_tbprofiler_matches_committed_rev14_tier_structure(self):
        spec = load_adapter("tbprofiler")
        self.assertEqual(spec.bootstrap_cluster_unit, "lineage")
        mtb = {ab: e for (sp, ab), e in spec.species_support.items() if sp == "mycobacterium_tuberculosis"}
        self.assertEqual(len(mtb), 22)
        prim = sorted(ab for ab, e in mtb.items() if e.support_tier == TIER_SUPPORTED_PRIMARY)
        ungr = sorted(ab for ab, e in mtb.items() if e.support_tier == TIER_SUPPORTED_UNGRADED)
        prox = sorted(ab for ab, e in mtb.items() if e.support_tier == TIER_PROXY_CLASS)
        unsup = sorted(ab for ab, e in mtb.items() if e.support_tier == TIER_UNSUPPORTED)
        self.assertEqual(len(prim), 14)
        self.assertEqual(ungr, ["cycloserine", "para-aminosalicylic acid"])
        self.assertEqual(prox, ["ciprofloxacin", "ofloxacin", "prothionamide", "rifabutin"])
        self.assertEqual(unsup, ["amoxicillin", "nicotinamide"])
        non_mtb = [e for (sp, _), e in spec.species_support.items() if sp != "mycobacterium_tuberculosis"]
        self.assertEqual(len(non_mtb), 252)
        self.assertTrue(all(e.support_tier == TIER_UNSUPPORTED and e.unsupported_reason == "species_not_mtb" for e in non_mtb))

    def test_amrfinderplus_matches_253_published_rule_endpoints(self):
        spec = load_adapter("amrfinderplus")
        self.assertEqual(spec.bootstrap_cluster_unit, "species")
        prim = [e for e in spec.species_support.values() if e.support_tier == TIER_SUPPORTED_PRIMARY]
        prox = [e for e in spec.species_support.values() if e.support_tier == TIER_PROXY_CLASS]
        unsup = [e for e in spec.species_support.values() if e.support_tier == TIER_UNSUPPORTED]
        self.assertEqual(len(prim), 241)
        self.assertEqual(len(prox), 12)
        self.assertEqual(len(unsup), 21)

    def test_mykrobe_declares_explicit_intermediate_handling_and_lineage_bootstrap(self):
        spec = load_adapter("mykrobe")
        self.assertEqual(spec.bootstrap_cluster_unit, "lineage")
        self.assertTrue(spec.manifest["i_handling"]["tool_emits_intermediate"])
        self.assertEqual(spec.manifest["i_handling"]["policy"], "separate_count_never_map_to_s")
        salm = [e for (sp, _), e in spec.species_support.items() if sp == "salmonella_enterica"]
        self.assertTrue(all(e.support_tier == TIER_UNSUPPORTED and e.unsupported_reason == "mykrobe_panel_typhi_only" for e in salm))

    def test_unknown_species_drug_pair_defaults_to_unsupported_never_susceptible(self):
        spec = load_adapter("kleborate")
        entry = spec.support_for("vibrio_cholerae", "meropenem")
        self.assertEqual(entry.support_tier, TIER_UNSUPPORTED)
        self.assertEqual(entry.unsupported_reason, "not_in_precommitted_support_registry")

    def test_corrupted_adapter_registries_and_p03_p04_fault_kills(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "adapters"
            shutil.copytree(ADAPTERS_DIR / "tbprofiler", root / "tbprofiler")

            # 1. Invalid canonical drug in drug_map.tsv
            dm_path = root / "tbprofiler" / "drug_map.tsv"
            orig_dm = dm_path.read_text(encoding="utf-8")
            dm_path.write_text(orig_dm + "fake_drug\trifampicin\texact\tbad spelling\n", encoding="utf-8")
            with self.assertRaises(BenchError):
                load_adapter("tbprofiler", adapters_dir=root)
            dm_path.write_text(orig_dm, encoding="utf-8")

            # 2. Missing unsupported_reason on unsupported row
            sp_path = root / "tbprofiler" / "species_support.tsv"
            orig_sp = sp_path.read_text(encoding="utf-8")
            sp_path.write_text(orig_sp.replace("drug_not_in_tbdb", "-"), encoding="utf-8")
            with self.assertRaises(BenchError):
                load_adapter("tbprofiler", adapters_dir=root)
            sp_path.write_text(orig_sp, encoding="utf-8")

            # 3. Kills P03: unsupported row naming a tool drug instead of '-'
            p03_sp = orig_sp.replace(
                "mycobacterium_tuberculosis\tamoxicillin\tunsupported\t-\tdrug_not_in_tbdb",
                "mycobacterium_tuberculosis\tamoxicillin\tunsupported\trifampicin\tdrug_not_in_tbdb",
            )
            self.assertNotEqual(p03_sp, orig_sp)
            sp_path.write_text(p03_sp, encoding="utf-8")
            with self.assertRaisesRegex(BenchError, "tool_drugs='-'"):
                load_adapter("tbprofiler", adapters_dir=root)
            sp_path.write_text(orig_sp, encoding="utf-8")

            # 4. Kills P04: repeated (species_slug, canonical_drug) row in species_support.tsv
            dup_line = orig_sp.splitlines()[1] + "\n"
            sp_path.write_text(orig_sp + dup_line, encoding="utf-8")
            with self.assertRaisesRegex(BenchError, "duplicate"):
                load_adapter("tbprofiler", adapters_dir=root)
            sp_path.write_text(orig_sp, encoding="utf-8")

            # 5. Bad i_handling policy in manifest.json
            m_path = root / "tbprofiler" / "manifest.json"
            orig_m = m_path.read_text(encoding="utf-8")
            m_doc = json.loads(orig_m)
            m_doc["i_handling"]["policy"] = "map_i_to_s"
            m_path.write_text(json.dumps(m_doc), encoding="utf-8")
            with self.assertRaises(BenchError):
                load_adapter("tbprofiler", adapters_dir=root)

            # 6. Invalid calendar date in manifest software_pin.release_date
            m_doc = json.loads(orig_m)
            m_doc["software_pin"]["release_date"] = "2019-99-99"
            m_path.write_text(json.dumps(m_doc), encoding="utf-8")
            with self.assertRaisesRegex(BenchError, "real calendar date"):
                load_adapter("tbprofiler", adapters_dir=root)

    def test_protocol_p05_p06_p07_p08_p10_fault_kills(self):
        gids = synthetic_genome_ids(6, seed=71)

        # Kills P05: arbitrary call word rejected
        with self.assertRaisesRegex(BenchError, "invalid call"):
            validate_genome_call_record({
                "genome_id": gids[0],
                "species_slug": "escherichia_coli",
                "reading": "tool_default",
                "tool_drug": "CARBAPENEM",
                "call": "maybe_resistant",
            })

        # Kills P06: scores outside [0, 1] rejected (above 1, below 0, NaN, inf)
        for bad_score in (1.01, -0.01, float("nan"), float("inf"), float("-inf"), True):
            with self.subTest(bad_score=bad_score):
                with self.assertRaisesRegex(BenchError, "score"):
                    validate_genome_call_record({
                        "genome_id": gids[0],
                        "species_slug": "escherichia_coli",
                        "reading": "tool_default",
                        "tool_drug": "CARBAPENEM",
                        "call": "R",
                        "score": bad_score,
                    })

        # Unsupported call requires non-empty reason
        with self.assertRaisesRegex(BenchError, "non-empty reason"):
            validate_genome_call_record({
                "genome_id": gids[0],
                "species_slug": "escherichia_coli",
                "reading": "tool_default",
                "tool_drug": "CARBAPENEM",
                "call": "unsupported",
            })

        # Any field of a record can hold a genome ID, so the 4 stops that read a caller's value print a count or the
        # value's type, with its length when it is text; the missing-keys and reason stops keep their words.
        rec_id = synthetic_genome_ids(1, seed=7101, prefix="syn_rc")[0]
        good = {
            "genome_id": gids[0],
            "species_slug": "escherichia_coli",
            "reading": "tool_default",
            "tool_drug": "CARBAPENEM",
            "call": "R",
        }
        call_words = "['I', 'R', 'S', 'failure', 'no_call', 'unsupported']"
        score_stop = "genome_calls.score must be finite float in [0, 1], got"
        for case, record, expected in (
            ("unlisted_keys", dict(good, **{rec_id: 1, f"note_{rec_id}": 2}), "genome_calls record has 2 unlisted key(s)"),
            ("species_slug", dict(good, species_slug=f"sp_{rec_id}"),
             f"invalid species_slug: got str of length {3 + len(rec_id)}"),
            ("call_text", dict(good, call=f"R_{rec_id}"),
             f"invalid call: got str of length {2 + len(rec_id)}; must be one of {call_words}"),
            ("call_number", dict(good, call=7), f"invalid call: got int; must be one of {call_words}"),
            ("score_text", dict(good, score=rec_id), f"{score_stop} str of length {len(rec_id)}"),
            ("score_number", dict(good, score=1.5), f"{score_stop} float"),
            ("missing_keys_kept", {k: v for k, v in good.items() if k != "call"},
             "genome_calls record missing keys: ['call']"),
            ("reason_kept", dict(good, call="no_call"),
             "genome_calls record with call='no_call' must provide a non-empty reason"),
        ):
            with self.subTest(genome_call_record_stop=case):
                with self.assertRaises(BenchError) as ctx:
                    validate_genome_call_record(record)
                self.assertEqual(str(ctx.exception), expected)
                printed = "".join(traceback.format_exception(ctx.exception))
                self.assertNotIn(rec_id, printed)
                self.assertNotIn(gids[0], printed)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # Kills P07: genome listed twice in a fold file
            dup_ff = tdir / "dup.json"
            dup_ff.write_text(json.dumps({
                "format": FOLD_FILE_FORMAT,
                "dataset": "escherichia_coli__ciprofloxacin",
                "scheme": "study-whole",
                "test": [[gids[0], gids[1]]],
                "train": [gids[1], gids[2], gids[3], gids[4]],
                "unused": [gids[5]],
            }), encoding="utf-8")
            with self.assertRaisesRegex(BenchError, "twice"):
                load_fold_file(dup_ff, expected_dataset="escherichia_coli__ciprofloxacin", sample_ids=gids)

            # Kills P08: fold file leaves samples out
            omit_ff = tdir / "omit.json"
            omit_ff.write_text(json.dumps({
                "format": FOLD_FILE_FORMAT,
                "dataset": "escherichia_coli__ciprofloxacin",
                "scheme": "study-whole",
                "test": [[gids[0], gids[1]]],
                "train": [gids[2], gids[3]],
                "unused": [gids[4]],
            }), encoding="utf-8")
            with self.assertRaisesRegex(BenchError, "leaves out"):
                load_fold_file(omit_ff, expected_dataset="escherichia_coli__ciprofloxacin", sample_ids=gids)

            # A stop that names the dataset prints `redacted` for a name that holds a genome ID from the file's
            # lists or from the cohort, and still prints a clean name.
            clean = "escherichia_coli__ciprofloxacin"
            foreign = synthetic_genome_ids(7, seed=71)[6]
            self.assertNotIn(foreign, gids)
            full = {"test": [[gids[0], gids[1]]], "train": [gids[2], gids[3], gids[4]], "unused": [gids[5]]}
            for case, dataset, lists, expected_dataset, cohort, held_id, expected in (
                ("absent_clean", clean, {**full, "unused": []}, clean, gids, None,
                 f"fold file leaves out 1 sample(s) of cohort {clean}"),
                ("absent_cohort_id", f"synthetic_sp__{gids[5]}", {**full, "unused": []}, None, gids, gids[5],
                 "fold file leaves out 1 sample(s) of cohort redacted"),
                ("foreign_file_id", f"synthetic_sp__{foreign}", {**full, "unused": [gids[5], foreign]}, None, gids,
                 foreign, "fold file names 1 genome(s) outside cohort redacted"),
                ("duplicate_cohort", f"synthetic_sp__{gids[1]}", full, None, gids + [gids[0]], gids[1],
                 "redacted: duplicate sample id in cohort"),
                ("mismatch_clean", clean, full, "escherichia_coli__tetracycline", gids, None,
                 f"fold file is for dataset {clean!r}, not 'escherichia_coli__tetracycline'"),
                ("mismatch_file_name", f"synthetic_sp__{gids[2]}", full, clean, gids, gids[2],
                 f"fold file is for dataset redacted, not {clean!r}"),
                ("mismatch_expected_name", clean, full, f"synthetic_sp__{gids[3]}", gids, gids[3],
                 f"fold file is for dataset {clean!r}, not redacted"),
            ):
                with self.subTest(fold_file_stop=case):
                    ff_path = tdir / f"{case}.json"
                    ff_path.write_text(json.dumps({
                        "format": FOLD_FILE_FORMAT, "dataset": dataset, "scheme": "study-whole", **lists,
                    }), encoding="utf-8")
                    with self.assertRaises(BenchError) as ctx:
                        load_fold_file(ff_path, expected_dataset=expected_dataset, sample_ids=cohort)
                    self.assertEqual(str(ctx.exception), expected)
                    if held_id is not None:
                        self.assertNotIn(held_id, "".join(traceback.format_exception(ctx.exception)))

            # The caller's I-record IDs are read for the 4 stops that name a dataset alone: a name that holds one prints
            # `redacted` in each of them, and an I-record ID never counts as a member of the cohort.
            i_id = synthetic_genome_ids(8, seed=71)[7]
            self.assertNotIn(i_id, gids + [foreign])
            i_named = f"synthetic_sp__{i_id}"
            for case, dataset, lists, expected_dataset, cohort, expected in (
                ("mismatch_file_name", i_named, full, clean, gids, f"fold file is for dataset redacted, not {clean!r}"),
                ("mismatch_no_cohort", i_named, full, clean, None, f"fold file is for dataset redacted, not {clean!r}"),
                ("mismatch_expected_name", clean, full, i_named, gids,
                 f"fold file is for dataset {clean!r}, not redacted"),
                ("duplicate_cohort", i_named, full, None, gids + [gids[0]], "redacted: duplicate sample id in cohort"),
                ("foreign", i_named, {**full, "unused": [gids[5], foreign]}, None, gids,
                 "fold file names 1 genome(s) outside cohort redacted"),
                ("absent", i_named, {**full, "unused": []}, None, gids,
                 "fold file leaves out 1 sample(s) of cohort redacted"),
                ("not_a_member", clean, {**full, "unused": [gids[5], i_id]}, clean, gids,
                 f"fold file names 1 genome(s) outside cohort {clean}"),
            ):
                with self.subTest(fold_file_i_record_stop=case):
                    ff_path = tdir / f"i_{case}.json"
                    ff_path.write_text(json.dumps({
                        "format": FOLD_FILE_FORMAT, "dataset": dataset, "scheme": "study-whole", **lists,
                    }), encoding="utf-8")
                    with self.assertRaises(BenchError) as ctx:
                        load_fold_file(ff_path, expected_dataset=expected_dataset, sample_ids=cohort, listed_ids=[i_id])
                    self.assertEqual(str(ctx.exception), expected)
                    self.assertNotIn(i_id, "".join(traceback.format_exception(ctx.exception)))
            with self.subTest(fold_file_i_record_stop="clean_load"):
                ff_path = tdir / "i_clean_load.json"
                ff_path.write_text(json.dumps({
                    "format": FOLD_FILE_FORMAT, "dataset": clean, "scheme": "study-whole", **full,
                }), encoding="utf-8")
                self.assertEqual(
                    load_fold_file(ff_path, expected_dataset=clean, sample_ids=gids, listed_ids=[i_id]),
                    load_fold_file(ff_path, expected_dataset=clean, sample_ids=gids),
                )

            # A stop before the genome lists are read names the file as `fold file`, never its path or text, and
            # gives a count, a field name, or a type and length; it keeps no link to the parser's error. The path
            # and every value below hold a made-up ID. A drawn scheme is a committed name and still prints.
            path_id = synthetic_genome_ids(1, seed=4433)[0]
            id_dir = tdir / f"folds_{path_id}"
            id_dir.mkdir()
            base = {"format": FOLD_FILE_FORMAT, "dataset": clean, "scheme": "study-whole", **full}
            for case, body, expected in (
                ("parse_json", f'{{"format": "{path_id}"'.encode(), "fold file: parse error: JSONDecodeError"),
                ("parse_utf8", b"\xff" + path_id.encode(), "fold file: parse error: UnicodeDecodeError"),
                ("root", json.dumps([path_id]).encode(), "fold file: root must be an object"),
                ("unknown", json.dumps({**base, path_id: 1, f"x_{path_id}": 2}).encode(),
                 "fold file: 2 unknown field(s)"),
                ("missing", json.dumps({k: v for k, v in base.items() if k != "unused"}).encode(),
                 "fold file: missing fields ['unused']"),
                ("format", json.dumps({**base, "format": f"{FOLD_FILE_FORMAT}-{path_id}"}).encode(),
                 f"fold file format must be {FOLD_FILE_FORMAT!r}, got str of length {len(FOLD_FILE_FORMAT) + 1 + len(path_id)}"),
                ("format_number", json.dumps({**base, "format": 1}).encode(),
                 f"fold file format must be {FOLD_FILE_FORMAT!r}, got int"),
                ("scheme", json.dumps({**base, "scheme": path_id}).encode(),
                 f"fold file scheme must be 1 to 48 lowercase letters, digits and hyphens, got str of length {len(path_id)}"),
                ("scheme_list", json.dumps({**base, "scheme": [path_id]}).encode(),
                 "fold file scheme must be 1 to 48 lowercase letters, digits and hyphens, got list"),
                ("scheme_drawn", json.dumps({**base, "scheme": "random"}).encode(),
                 "fold file scheme 'random' conflicts with drawn split name"),
            ):
                with self.subTest(fold_file_early_stop=case):
                    ff_path = id_dir / f"{case}_{path_id}.json"
                    ff_path.write_bytes(body)
                    with self.assertRaises(BenchError) as ctx:
                        load_fold_file(ff_path, expected_dataset=clean, sample_ids=gids)
                    self.assertEqual(str(ctx.exception), expected)
                    self.assertIsNone(ctx.exception.__cause__)
                    self.assertIsNone(ctx.exception.__context__)
                    self.assertNotIn(path_id, "".join(traceback.format_exception(ctx.exception)))

        # Kills P10: non-deduplicated external cohort rejected
        ext_cohort = {
            "format": EXTERNAL_COHORT_FORMAT,
            "cohort_name": "synth_ext",
            "dataset": "escherichia_coli__ciprofloxacin",
            "species_slug": "escherichia_coli",
            "antibiotic": "ciprofloxacin",
            "selection_role": "evaluation_only",
            "deduplicated": False,
            "samples": gids[:4],
            "resistant": [True, False, True, False],
        }
        with self.assertRaisesRegex(BenchError, "deduplicated=true"):
            validate_external_cohort(ext_cohort, allow_selection=False)

        # External cohort_name refuses leading/trailing whitespace with its own message
        valid_ext = dict(ext_cohort, deduplicated=True)
        self.assertEqual(validate_external_cohort(valid_ext, allow_selection=False)["cohort_name"], "synth_ext")
        for bad_name in (
            " synth_ext",
            "synth_ext ",
            " synth_ext ",
            "\tsynth_ext",
            "synth_ext\t",
            "\nsynth_ext",
            "synth_ext\u00a0",
        ):
            with self.subTest(bad_cohort_name=bad_name):
                with self.assertRaisesRegex(BenchError, "leading or trailing whitespace"):
                    validate_external_cohort(dict(valid_ext, cohort_name=bad_name), allow_selection=False)
        for empty_name in ("", "   ", None):
            with self.subTest(empty_cohort_name=empty_name):
                with self.assertRaisesRegex(BenchError, "missing cohort_name"):
                    validate_external_cohort(dict(valid_ext, cohort_name=empty_name), allow_selection=False)

        # The format, role, species and antibiotic stops print `redacted` for a value that holds one of the
        # cohort's samples and still print a clean value; with no samples listed they print the type name alone.
        fmt_text = repr(EXTERNAL_COHORT_FORMAT)
        role_stop = "external validation cohort must declare selection_role='evaluation_only', got"
        tab_id = f"{gids[3]}\t1"
        for case, changes, held_id, expected in (
            ("format_id", {"format": f"{EXTERNAL_COHORT_FORMAT}-{gids[0]}"}, gids[0],
             f"external cohort format redacted != {fmt_text}"),
            ("format_clean", {"format": "grm-external-cohort-v0"}, None,
             f"external cohort format 'grm-external-cohort-v0' != {fmt_text}"),
            ("role_id", {"selection_role": f"evaluation_only_{gids[1]}"}, gids[1], f"{role_stop} redacted"),
            ("role_clean", {"selection_role": "internal_cv"}, None, f"{role_stop} 'internal_cv'"),
            ("species_id", {"species_slug": f"sp_{gids[2]}"}, gids[2], "invalid species_slug redacted"),
            ("species_clean", {"species_slug": "Synthetic_Species"}, None, "invalid species_slug 'Synthetic_Species'"),
            ("antibiotic_id", {"antibiotic": f"drug_{gids[3]}"}, gids[3],
             "external cohort antibiotic redacted not in src/drugs.rs"),
            ("antibiotic_clean", {"antibiotic": "synthetic_drug"}, None,
             "external cohort antibiotic 'synthetic_drug' not in src/drugs.rs"),
            ("antibiotic_tab_id", {"samples": [*gids[:3], tab_id], "antibiotic": f"drug_{gids[3]}\\t1"}, gids[3],
             "external cohort antibiotic redacted not in src/drugs.rs"),
            ("format_no_samples", {"samples": None, "format": f"x_{gids[0]}"}, gids[0],
             f"external cohort format str != {fmt_text}"),
            ("role_empty_samples", {"samples": [], "selection_role": "internal_cv"}, None, f"{role_stop} str"),
            ("species_text_samples", {"samples": gids[2], "species_slug": f"sp_{gids[2]}"}, gids[2],
             "invalid species_slug str"),
        ):
            with self.subTest(external_cohort_stop=case):
                with self.assertRaises(BenchError) as ctx:
                    validate_external_cohort(dict(valid_ext, **changes), allow_selection=False)
                self.assertEqual(str(ctx.exception), expected)
                if held_id is not None:
                    self.assertNotIn(held_id, "".join(traceback.format_exception(ctx.exception)))

        # The I-record helper reads at most 1,000,000 IDs from 1 argument. It draws 1 more to see the cap passed and
        # stops with no ID printed, so an endless argument stops too; a generator that raises passes its own error on.
        cap_ids = synthetic_genome_ids(3, seed=7103, prefix="syn_cap")
        cap_stop = "i_record_genome_ids lists more than 1,000,000 IDs"
        self.assertEqual(MAX_I_RECORD_IDS, 1_000_000)
        with self.subTest(i_record_read="cap_reached"):
            passed, listed = read_i_record_ids(iter([cap_ids[0]] * 1_000_000))
            self.assertEqual((len(passed), len(listed)), (1_000_000, 1_000_000))
        draws = [0]

        def counted(n):
            for _ in range(n):
                draws[0] += 1
                yield cap_ids[0]

        # `iter` with a sentinel the function never gives never ends.
        for case, arg, want_draws in (
            ("cap_passed_by_1", iter([cap_ids[0]] * 1_000_001), None),
            ("draws_stop_past_cap", counted(2_000_000), 1_000_001),
            ("endless", iter(lambda: cap_ids[0], None), None),
        ):
            with self.subTest(i_record_read=case):
                with self.assertRaises(BenchError) as ctx:
                    read_i_record_ids(arg)
                self.assertEqual(str(ctx.exception), cap_stop)
                self.assertNotIn(cap_ids[0], "".join(traceback.format_exception(ctx.exception)))
                if want_draws is not None:
                    self.assertEqual(draws[0], want_draws)

        class CallerStop(Exception):
            pass

        caller_stop = CallerStop("made-up caller stop")

        def raising_generator():
            yield cap_ids[0]
            raise caller_stop

        with self.subTest(i_record_read="raising_generator"):
            with self.assertRaises(CallerStop) as ctx:
                read_i_record_ids(raising_generator())
            self.assertIs(ctx.exception, caller_stop)

        # Bytes and a bytearray pass on as given. Each, as the argument or as an item, lists its UTF-8 text, a byte
        # that is not UTF-8 kept as a surrogate escape, and its printed form, which an f-string writes.
        id_bytes = cap_ids[0].encode()
        for case, arg, want_listed in (
            ("bytes", id_bytes, [cap_ids[0], f"b'{cap_ids[0]}'"]),
            ("bytearray", bytearray(id_bytes), [cap_ids[0], f"bytearray(b'{cap_ids[0]}')"]),
            ("bytes_not_utf8", b"\xff" + id_bytes, ["\udcff" + cap_ids[0], f"b'\\xff{cap_ids[0]}'"]),
        ):
            with self.subTest(i_record_read=case):
                passed, listed = read_i_record_ids(arg)
                self.assertIs(passed, arg)
                self.assertEqual(listed, want_listed)
        with self.subTest(i_record_read="bytes_items"):
            items = [id_bytes, bytearray(cap_ids[1].encode()), cap_ids[2]]
            passed, listed = read_i_record_ids(g for g in items)
            self.assertEqual(passed, items)
            self.assertEqual(
                listed, [cap_ids[0], f"b'{cap_ids[0]}'", cap_ids[1], f"bytearray(b'{cap_ids[1]}')", cap_ids[2]]
            )


if __name__ == "__main__":
    unittest.main()
