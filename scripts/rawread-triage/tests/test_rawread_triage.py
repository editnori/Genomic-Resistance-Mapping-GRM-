"""Comprehensive offline unit tests for GRM v17 raw-read triage & hygiene guards.

Requires Python standard library only: zero network access, zero external
binaries, and deterministic output across hash seeds.
"""

from __future__ import annotations

import contextlib
import io
import json
import pathlib
import sys
import tempfile
import unittest

_PKG_ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(_PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(_PKG_ROOT))

from rawread_triage import (  # noqa: E402
    AssociationFeature,
    PlasmidEvidence,
    PlasmidTriageState,
    RrnaTargetRange,
    RrnaVariantCall,
    ZeroIdViolationError,
    assert_zero_id_payload,
    audit_study_concentration,
    benjamini_hochberg_fdr,
    classify_plasmid_hit,
    default_rrna_targets,
    detect_coding_indels,
    detect_tmp_smx_ratio_mix,
    evaluate_association_scan,
    filter_rrna_calls,
    find_forbidden_ids,
    fisher_exact_greater,
    render_zero_id_markdown,
    sanitize_payload,
    sanitize_text,
)
from rawread_triage.cli import main as cli_main  # noqa: E402


class TestTwoTierPlasmidClassification(unittest.TestCase):
    """1. Two-tier relative-depth & breadth classification."""

    def test_confirmed_dropped_plasmid_meets_both_floors(self) -> None:
        ev = PlasmidEvidence(
            locus="qnrB19",
            coverage_breadth=0.96,
            relative_depth=5.44,
            mapped_reads=512,
        )
        dec = classify_plasmid_hit(ev)
        self.assertEqual(dec.state, PlasmidTriageState.CONFIRMED_DROPPED_PLASMID)
        self.assertTrue(dec.hard_label_flip_eligible)
        self.assertFalse(dec.index_hopping_review_required)

    def test_exact_confirmed_boundary_is_confirmed(self) -> None:
        dec = classify_plasmid_hit(
            PlasmidEvidence(locus="dfrA16", coverage_breadth=0.85, relative_depth=0.25)
        )
        self.assertEqual(dec.state, PlasmidTriageState.CONFIRMED_DROPPED_PLASMID)
        self.assertTrue(dec.hard_label_flip_eligible)

    def test_trace_low_depth_with_integron_scars_triggers_review_not_flip(self) -> None:
        ev = PlasmidEvidence(
            locus="sul2",
            coverage_breadth=0.91,
            relative_depth=0.05,
            mapped_reads=14,
            integron_scar_loci=("qacE", "intI1", "qacE"),
        )
        dec = classify_plasmid_hit(ev)
        self.assertEqual(dec.state, PlasmidTriageState.TRACE_PLASMID_REVIEW_FLAG)
        self.assertFalse(dec.hard_label_flip_eligible)
        self.assertTrue(dec.index_hopping_review_required)
        self.assertEqual(dec.integron_scar_cooccurrence, ("intI1", "qacE"))

    def test_trace_partial_breadth_triggers_review_flag(self) -> None:
        ev = PlasmidEvidence(
            locus="aac(3)-VIa",
            coverage_breadth=0.38,
            relative_depth=0.11,
            mapped_reads=9,
        )
        dec = classify_plasmid_hit(ev)
        self.assertEqual(dec.state, PlasmidTriageState.TRACE_PLASMID_REVIEW_FLAG)
        self.assertFalse(dec.hard_label_flip_eligible)
        self.assertTrue(dec.index_hopping_review_required)

    def test_below_trace_floors_or_already_assembled_is_absent(self) -> None:
        low = classify_plasmid_hit(
            PlasmidEvidence(locus="dfrA17", coverage_breadth=0.05, relative_depth=0.01)
        )
        self.assertEqual(low.state, PlasmidTriageState.ABSENT)
        self.assertFalse(low.hard_label_flip_eligible)
        self.assertFalse(low.index_hopping_review_required)

        assembled = classify_plasmid_hit(
            PlasmidEvidence(
                locus="sul1",
                coverage_breadth=1.0,
                relative_depth=1.8,
                assembly_present=True,
            )
        )
        self.assertEqual(assembled.state, PlasmidTriageState.ABSENT)

        nan_ev = classify_plasmid_hit(
            PlasmidEvidence(locus="tet(O)", coverage_breadth=float("nan"), relative_depth=1.0)
        )
        self.assertEqual(nan_ev.state, PlasmidTriageState.ABSENT)


class TestDrugGatedRrnaFiltering(unittest.TestCase):
    """2. Drug-gated rRNA target range filtering."""

    def setUp(self) -> None:
        self.sample_calls = [
            RrnaVariantCall("23S_rRNA", 2075, "A", "G", allele_fraction=0.31, total_depth=120, alt_reads=37),
            RrnaVariantCall("23S_rRNA", 2080, "A", "G", allele_fraction=0.15, total_depth=40, alt_reads=6),
            RrnaVariantCall("23S_rRNA", 2080, "A", "T", allele_fraction=0.10, total_depth=80, alt_reads=8),
            RrnaVariantCall("23S_rRNA", 620, "C", "T", allele_fraction=0.50, total_depth=100, alt_reads=50),
            RrnaVariantCall("16S_rRNA", 997, "T", "A", allele_fraction=0.80, total_depth=150, alt_reads=120),
        ]

    def test_macrolide_keeps_in_range_high_enough_af_calls_only(self) -> None:
        dec = filter_rrna_calls("azithromycin", self.sample_calls)
        self.assertTrue(dec.drug_is_ribosomal)
        self.assertEqual([c.label for c in dec.eligible_calls], ["A2075G", "A2080G"])
        self.assertEqual(dec.rejected_non_ribosomal_drug, 0)
        self.assertEqual(dec.rejected_out_of_target_range, 2)
        self.assertEqual(dec.rejected_below_af_or_depth, 1)

    def test_non_ribosomal_drugs_never_trigger_rrna_attribution(self) -> None:
        for drug in (
            "trimethoprim-sulfamethoxazole",
            "TMP-SMX",
            "ciprofloxacin",
            "ceftriaxone",
            "ampicillin",
            "meropenem",
            "vancomycin",
        ):
            with self.subTest(drug=drug):
                self.assertEqual(default_rrna_targets(drug), ())
                dec = filter_rrna_calls(drug, self.sample_calls)
                self.assertFalse(dec.drug_is_ribosomal)
                self.assertEqual(dec.eligible_calls, ())
                self.assertEqual(dec.rejected_non_ribosomal_drug, len(self.sample_calls))

    def test_custom_target_override_works_cleanly(self) -> None:
        dec = filter_rrna_calls(
            "custom_macrolide",
            self.sample_calls,
            targets=[RrnaTargetRange("23S_rRNA", 2070, 2078)],
        )
        self.assertTrue(dec.drug_is_ribosomal)
        self.assertEqual([c.label for c in dec.eligible_calls], ["A2075G"])


class TestInFrameCodingIndelDetection(unittest.TestCase):
    """3. In-frame coding indel detection helper (e.g. 3-6 bp insertions in window)."""

    def test_detects_folp_inframe_insertions_inside_codon_window_plus_strand(self) -> None:
        # CDS starts at 1001, ends at 1900 (+ strand): codon 67 starts at 1001 + 66*3 = 1199
        variants = [
            (1199, "A", "AAGG"),       # +3 bp in-frame insertion at codon 67 (inside 67-75)
            (1214, "G", "GTTCCAG"),    # +6 bp in-frame insertion at codon 72 (inside 67-75)
            (1217, "C", "CA"),         # +1 bp frameshift at codon 73 (excluded by in_frame_only)
            (1205, "T", "A"),          # SNP (delta=0, excluded)
            (1400, "A", "AGGG"),       # +3 bp in-frame insertion at codon 134 (outside 67-75)
            (1208, "ACCG", "A"),       # -3 bp deletion at codon 70 (excluded when insertions_only=True)
        ]
        ins_hits = detect_coding_indels(
            "folP",
            cds_start=1001,
            cds_end=1900,
            strand="+",
            variants=variants,
            codon_window=(67, 75),
            min_abs_bp=3,
            max_abs_bp=6,
            in_frame_only=True,
            insertions_only=True,
        )
        self.assertEqual([(h.codon_pos, h.delta_bp, h.label) for h in ins_hits], [
            (67, 3, "inframe_aa67:+3bp"),
            (72, 6, "inframe_aa72:+6bp"),
        ])
        self.assertTrue(all(h.is_in_frame and h.is_insertion and h.in_target_window for h in ins_hits))

    def test_minus_strand_and_frameshift_inclusion(self) -> None:
        # CDS 2001..2900 on "-" strand: codon 1 is at 2900, codon 68 is at 2900 - 67*3 = 2699
        variants = [
            (2699, "T", "TCCA"),   # +3 bp insertion at codon 68
            (2690, "G", "GT"),     # +1 bp frameshift at codon 71
        ]
        all_hits = detect_coding_indels(
            "folP_rev",
            cds_start=2001,
            cds_end=2900,
            strand="-",
            variants=variants,
            codon_window=(67, 75),
            min_abs_bp=1,
            max_abs_bp=9,
            in_frame_only=False,
        )
        self.assertEqual([(h.codon_pos, h.is_in_frame, h.label) for h in all_hits], [
            (71, False, "fs_aa71:+1bp"),
            (68, True, "inframe_aa68:+3bp"),
        ])

    def test_anchored_deletion_computes_codon_from_changed_bases_not_anchor(self) -> None:
        # Plus-strand CDS 1001..1900: codon 67 is 1199..1201.
        # VCF anchored deletion (1198, "ACGT", "A") retains anchor 1198 (codon 66)
        # and deletes 1199..1201 (exactly codon 67), so it MUST be included in (67, 75).
        plus_hits = detect_coding_indels(
            "folP",
            cds_start=1001,
            cds_end=1900,
            strand="+",
            variants=[(1198, "ACGT", "A")],
            codon_window=(67, 75),
            min_abs_bp=3,
            max_abs_bp=6,
            in_frame_only=True,
            insertions_only=False,
        )
        self.assertEqual([(h.codon_pos, h.delta_bp, h.label) for h in plus_hits], [
            (67, -3, "inframe_aa67:-3bp"),
        ])

        # Minus-strand CDS 2001..2900: codon 68 is 2697..2699.
        # Anchored deletion (2696, "ACGT", "A") deletes 2697..2699 (codon 68).
        minus_hits = detect_coding_indels(
            "folP_rev",
            cds_start=2001,
            cds_end=2900,
            strand="-",
            variants=[(2696, "ACGT", "A")],
            codon_window=(67, 75),
            min_abs_bp=3,
            max_abs_bp=6,
            in_frame_only=True,
            insertions_only=False,
        )
        self.assertEqual([(h.codon_pos, h.delta_bp, h.label) for h in minus_hits], [
            (68, -3, "inframe_aa68:-3bp"),
        ])


class TestBenjaminiHochbergAndReverseNullCheck(unittest.TestCase):
    """4. BH FDR + reverse-control null check."""

    def test_bh_fdr_monotonicity_and_exact_values(self) -> None:
        # Sorted p: (0.001, r=1) -> 0.004; (0.03, r=2) -> min(0.05333..., 0.06);
        # (0.04, r=3) -> 0.05333...; (0.50, r=4) -> 0.50
        q = benjamini_hochberg_fdr([0.001, 0.04, 0.03, 0.50])
        self.assertAlmostEqual(q[0], 0.004, places=9)
        self.assertAlmostEqual(q[2], 0.16 / 3.0, places=9)
        self.assertAlmostEqual(q[1], 0.16 / 3.0, places=9)
        self.assertAlmostEqual(q[3], 0.50, places=9)

    def test_fdr_ge_005_is_never_marked_explained(self) -> None:
        # Small-n / weak signal cohort: none clears BH FDR < 0.05
        features = [
            AssociationFeature("gene_weak_1", cases_pos=4, ctrls_pos=1),
            AssociationFeature("gene_weak_2", cases_pos=3, ctrls_pos=1),
            AssociationFeature("gene_null_1", cases_pos=2, ctrls_pos=2),
            AssociationFeature("gene_null_2", cases_pos=1, ctrls_pos=2),
        ]
        res = evaluate_association_scan(features, n_cases=8, n_controls=8, fdr_threshold=0.05)
        self.assertEqual(res.n_forward_fdr_significant, 0)
        self.assertEqual(res.explained_feature_ids, ())
        for hit in res.hits:
            self.assertGreaterEqual(hit.fdr_forward, 0.05)
            self.assertFalse(hit.explained_hit)

    def test_clean_true_signal_with_zero_reverse_nulls_is_explained(self) -> None:
        features = [
            AssociationFeature("23S_A2075G", cases_pos=28, ctrls_pos=0),
            AssociationFeature("bg_1", cases_pos=5, ctrls_pos=5),
            AssociationFeature("bg_2", cases_pos=2, ctrls_pos=3),
            AssociationFeature("bg_3", cases_pos=4, ctrls_pos=4),
        ]
        res = evaluate_association_scan(features, n_cases=30, n_controls=30, fdr_threshold=0.05)
        self.assertEqual(res.n_forward_fdr_significant, 1)
        self.assertEqual(res.n_reverse_ctrl_fdr_significant, 0)
        self.assertFalse(res.reverse_null_inflation_warning)
        self.assertEqual(res.explained_feature_ids, ("23S_A2075G",))

    def test_reverse_control_null_inflation_blocks_spurious_explanation(self) -> None:
        # Mirrors a clade/serovar-skewed scan where reverse-control hits match forward hits
        features = [
            AssociationFeature("clade_fwd_1", cases_pos=20, ctrls_pos=2),
            AssociationFeature("clade_rev_1", cases_pos=1, ctrls_pos=22),
            AssociationFeature("clade_rev_2", cases_pos=2, ctrls_pos=21),
            AssociationFeature("bg_null", cases_pos=4, ctrls_pos=5),
        ]
        res = evaluate_association_scan(features, n_cases=30, n_controls=30, fdr_threshold=0.05)
        self.assertEqual(res.n_forward_fdr_significant, 1)
        self.assertEqual(res.n_reverse_ctrl_fdr_significant, 2)
        self.assertTrue(res.reverse_null_inflation_warning)
        self.assertEqual(res.explained_feature_ids, ())
        self.assertTrue(all(not h.explained_hit for h in res.hits))

    def test_fisher_exact_greater_matches_known_identity(self) -> None:
        # 2x2 table [[3, 0], [0, 3]] -> 1 / C(6, 3) = 1/20 = 0.05
        self.assertAlmostEqual(fisher_exact_greater(3, 3, 0, 3), 0.05, places=12)


class TestZeroIdExportSanitization(unittest.TestCase):
    """5. Zero-ID export sanitization for public JSON/Markdown reports."""

    def setUp(self) -> None:
        # Build synthetic accession strings at runtime for sanitizer testing
        self.biosample = "SAMN" + "01234567"
        self.sra_run = "SRR" + "9876543"
        self.ena_sample = "ERS" + "1122334"
        self.bioproject = "PRJNA" + "000123"
        self.assembly = "GCA_" + "000123456.1"
        self.bvbrc_id = "562" + ".12345"

    def test_find_and_strip_all_forbidden_identifier_shapes(self) -> None:
        raw = (
            f"Isolate {self.biosample} run {self.sra_run} ena {self.ena_sample} "
            f"project {self.bioproject} asm {self.assembly} portal {self.bvbrc_id} "
            "kept_anon=ANON-C01"
        )
        found = find_forbidden_ids(raw)
        found_tokens = {tok for _, tok in found}
        for tok in (
            self.biosample,
            self.sra_run,
            self.ena_sample,
            self.bioproject,
            self.assembly,
            self.bvbrc_id,
        ):
            self.assertIn(tok, found_tokens)

        with self.assertRaises(ZeroIdViolationError):
            assert_zero_id_payload({"note": raw})

        cleaned = sanitize_text(raw)
        self.assertEqual(find_forbidden_ids(cleaned), [])
        self.assertIn("ANON-C01", cleaned)
        assert_zero_id_payload(cleaned)

    def test_recursive_json_and_markdown_sanitization(self) -> None:
        dirty = {
            "cohort": f"Cohort {self.bioproject}",
            "cases": [
                {"anon_id": "SYN-C01", "leak": self.biosample, "run": self.sra_run},
            ],
            "plasmid_triage": [
                {"locus": "sul2", "state": "trace_plasmid_review_flag"},
            ],
        }
        clean = sanitize_payload(dirty)
        assert_zero_id_payload(clean)
        md = render_zero_id_markdown(dirty)
        self.assertEqual(find_forbidden_ids(md), [])
        self.assertNotIn(self.bioproject, md)
        self.assertNotIn(self.biosample, md)

    def test_short_suffix_portal_ids_and_ordinary_decimals(self) -> None:
        short_high_tax = "990001" + ".11"
        short_low_tax = "562" + ".11"

        # 6-digit taxon + 2-digit suffix caught directly in text
        self.assertIn(short_high_tax, {tok for _, tok in find_forbidden_ids(f"portal genome {short_high_tax}")})
        self.assertNotIn(short_high_tax, sanitize_text(f"portal genome {short_high_tax}"))
        with self.assertRaises(ZeroIdViolationError):
            assert_zero_id_payload({"note": f"portal genome {short_high_tax}"})

        # Short-suffix 3-digit taxon ID caught via text context or identifier field name
        self.assertNotIn(short_low_tax, sanitize_text(f"genome_id={short_low_tax}"))
        with self.assertRaises(ZeroIdViolationError):
            assert_zero_id_payload({"genome_id": short_low_tax})
        clean_field = sanitize_payload({"genome_id": short_low_tax, "median_depth": "340.12"})
        self.assertEqual(clean_field["genome_id"], "[REDACTED_ID]")
        self.assertEqual(clean_field["median_depth"], "340.12")

        # Ordinary decimal measurements are NOT false-positived
        measurement_note = "median depth 340.12x, breadth 99.5%, MIC 128.0 mg/L, score 125.25"
        self.assertEqual(find_forbidden_ids(measurement_note), [])
        assert_zero_id_payload({"summary": measurement_note, "median_depth": "340.12"})

    def test_sanitize_payload_rejects_dict_key_collisions(self) -> None:
        id_a = "SAMN" + "11111111"
        id_b = "SAMN" + "22222222"
        with self.assertRaises(ValueError) as ctx:
            sanitize_payload({id_a: {"val": 1}, id_b: {"val": 2}})
        # Must reject collision without leaking raw IDs
        self.assertIn("collision", str(ctx.exception).lower())
        self.assertNotIn(id_a, str(ctx.exception))
        self.assertNotIn(id_b, str(ctx.exception))

    def test_zero_id_error_never_echoes_raw_identifiers_and_validates_decoded_json(self) -> None:
        secret_bs = "SAMN" + "77776666"
        with self.assertRaises(ZeroIdViolationError) as ctx:
            assert_zero_id_payload({"note": secret_bs})
        msg = str(ctx.exception)
        self.assertIn("biosample=1", msg)
        self.assertNotIn(secret_bs, msg)

        # Unicode-escaped JSON string must be caught once decoded by CLI --strict
        escaped_json = '{"note": "\\u0053AMN77776666"}'
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td) / "escaped.json"
            p.write_text(escaped_json, encoding="utf-8")
            err_buf = io.StringIO()
            with contextlib.redirect_stderr(err_buf):
                rc = cli_main(["sanitize", "--input", str(p), "--strict"])
            self.assertEqual(rc, 2)
            self.assertIn("biosample=1", err_buf.getvalue())
            self.assertNotIn(secret_bs, err_buf.getvalue())

    def test_portal_ids_with_trailing_punctuation_spaced_labels_and_numeric_fields(self) -> None:
        low_id = "562" + ".11"
        high_id = "990001" + ".11"
        text_probes = [
            f"portal genome {low_id}.",
            f"portal genome {high_id}.",
            f"Genome ID: {low_id}",
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            for idx, probe in enumerate(text_probes):
                p = tmp / f"probe_{idx}.txt"
                p.write_text(probe + "\n", encoding="utf-8")

                err_buf = io.StringIO()
                with contextlib.redirect_stderr(err_buf):
                    rc_strict = cli_main(["sanitize", "--input", str(p), "--strict"])
                self.assertEqual(rc_strict, 2, msg=f"strict missed: {probe}")
                self.assertNotIn(low_id, err_buf.getvalue())
                self.assertNotIn(high_id, err_buf.getvalue())

                out_buf = io.StringIO()
                with contextlib.redirect_stdout(out_buf):
                    rc_norm = cli_main(["sanitize", "--input", str(p)])
                self.assertEqual(rc_norm, 0, msg=f"normal failed: {probe}")
                self.assertIn("[REDACTED_ID]", out_buf.getvalue())
                self.assertNotIn(low_id, out_buf.getvalue())
                self.assertNotIn(high_id, out_buf.getvalue())

            # Numeric portal ID inside identifier field must be rejected/redacted
            # while ordinary numeric measurements stay intact.
            num_json = tmp / "numeric_portal.json"
            num_json.write_text(
                '{"genome_id": ' + low_id + ', "median_depth": 340.12}\n',
                encoding="utf-8",
            )
            err_buf = io.StringIO()
            with contextlib.redirect_stderr(err_buf):
                rc_num_strict = cli_main(["sanitize", "--input", str(num_json), "--strict"])
            self.assertEqual(rc_num_strict, 2)
            self.assertIn("bvbrc_genome_id=1", err_buf.getvalue())
            self.assertNotIn(low_id, err_buf.getvalue())

            out_buf = io.StringIO()
            with contextlib.redirect_stdout(out_buf):
                rc_num_norm = cli_main(["sanitize", "--input", str(num_json)])
            self.assertEqual(rc_num_norm, 0)
            cleaned = json.loads(out_buf.getvalue())
            self.assertEqual(cleaned["genome_id"], "[REDACTED_ID]")
            self.assertEqual(cleaned["median_depth"], 340.12)

    def test_backticks_camelcase_strain_list_and_utf8_bom_json(self) -> None:
        low_id = "562" + ".11"
        secret_bs = "SAMN" + "77776666"
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)

            # Markdown backtick-wrapped portal IDs
            p_md = tmp / "backtick.md"
            p_md.write_text(f"Genome ID: `{low_id}`\n", encoding="utf-8")
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                self.assertEqual(cli_main(["sanitize", "--input", str(p_md), "--strict"]), 2)
            self.assertNotIn(low_id, err.getvalue())
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                self.assertEqual(cli_main(["sanitize", "--input", str(p_md)]), 0)
            self.assertEqual(out.getvalue(), "Genome ID: `[REDACTED_ID]`\n")

            # Unified field policy across strain_id list and camelCase genomeId
            for fname, payload in [
                ("strain_list.json", '{"strain_id": [' + low_id + '], "medianDepth": 340.12}'),
                ("camel.json", '{"genomeId": ' + low_id + ', "medianDepth": 340.12}'),
            ]:
                p_f = tmp / fname
                p_f.write_text(payload, encoding="utf-8")
                err = io.StringIO()
                with contextlib.redirect_stderr(err):
                    self.assertEqual(cli_main(["sanitize", "--input", str(p_f), "--strict"]), 2)
                self.assertNotIn(low_id, err.getvalue())

                out_p = tmp / f"out_{fname}"
                self.assertEqual(
                    cli_main(["sanitize", "--input", str(p_f), "--out", str(out_p)]), 0
                )
                cleaned = json.loads(out_p.read_text(encoding="utf-8"))
                self.assertEqual(cleaned["medianDepth"], 340.12)
                self.assertNotIn(low_id, out_p.read_text(encoding="utf-8"))
                # Strict check must pass on normal-mode output
                out_strict = io.StringIO()
                with contextlib.redirect_stdout(out_strict):
                    self.assertEqual(
                        cli_main(["sanitize", "--input", str(out_p), "--strict"]), 0
                    )

            # UTF-8 BOM prefixed JSON: escaped top-level string and duplicate keys
            p_bom_str = tmp / "bom_str.json"
            p_bom_str.write_bytes(b'\xef\xbb\xbf"\\u0053AMN77776666"')
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                self.assertEqual(cli_main(["sanitize", "--input", str(p_bom_str), "--strict"]), 2)
            self.assertNotIn(secret_bs, err.getvalue())
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                self.assertEqual(cli_main(["sanitize", "--input", str(p_bom_str)]), 0)
            self.assertEqual(json.loads(out.getvalue()), "[REDACTED_ID]")

            p_bom_dup = tmp / "bom_dup.json"
            p_bom_dup.write_bytes(b'\xef\xbb\xbf{"note":"\\u0053AMN77776666","note":"safe"}')
            for extra in ([], ["--strict"]):
                err = io.StringIO()
                out_f = tmp / f"out_bom_dup_{len(extra)}.json"
                with contextlib.redirect_stderr(err):
                    rc = cli_main(["sanitize", "--input", str(p_bom_dup), "--out", str(out_f), *extra])
                self.assertEqual(rc, 2)
                self.assertNotIn(secret_bs, err.getvalue())
                self.assertFalse(out_f.exists())

    def test_plural_ids_bvbrc_hyphen_markdown_bold_and_multi_id_lists(self) -> None:
        id1 = "562" + ".11"
        id2 = "1280" + ".4"
        id3 = "990001" + ".11"
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)

            # JSON field names with plural IDs and hyphenated BV-BRC
            json_cases = [
                ("genome_IDs.json", '{"genome_IDs":[' + id1 + ']}'),
                ("genomeIDs.json", '{"genomeIDs":[' + id1 + ',"' + id2 + '"]}'),
                ("BVBRCIDs.json", '{"BVBRCIDs":[' + id1 + ']}'),
                ("strainIDs.json", '{"strainIDs":[' + id1 + ']}'),
                ("bvbrc_hyphen.json", '{"BV-BRC ID":' + id1 + ',"median_depth":340.12}'),
            ]
            for fname, body in json_cases:
                p = tmp / fname
                p.write_text(body + "\n", encoding="utf-8")
                err = io.StringIO()
                out_strict = tmp / f"strict_{fname}"
                with contextlib.redirect_stderr(err):
                    rc_s = cli_main(["sanitize", "--input", str(p), "--out", str(out_strict), "--strict"])
                self.assertEqual(rc_s, 2, msg=fname)
                self.assertFalse(out_strict.exists(), msg=fname)
                self.assertNotIn(id1, err.getvalue())
                self.assertNotIn(id2, err.getvalue())

                out_norm = tmp / f"norm_{fname}"
                self.assertEqual(cli_main(["sanitize", "--input", str(p), "--out", str(out_norm)]), 0, msg=fname)
                txt = out_norm.read_text(encoding="utf-8")
                self.assertNotIn(id1, txt, msg=fname)
                self.assertNotIn(id2, txt, msg=fname)
                self.assertIn("[REDACTED_ID]", txt, msg=fname)
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(cli_main(["sanitize", "--input", str(out_norm), "--strict"]), 0, msg=fname)

            # Markdown bold/code labels and multi-ID lists (including mixed long/short/accession)
            md_cases = [
                ("list_brackets.txt", f"Genome ID: [{id1}, {id2}]\n", f"Genome ID: [[REDACTED_ID], [REDACTED_ID]]\n"),
                ("list_backticks.md", f"Genome IDs: `{id1}`, `{id2}`\n", "Genome IDs: `[REDACTED_ID]`, `[REDACTED_ID]`\n"),
                ("bold_colon.md", f"**Genome ID:** `{id1}`\n", "**Genome ID:** `[REDACTED_ID]`\n"),
                ("mixed_list.md", f"**BV-BRC IDs:** [`{id3}`, `{id1}`, `{id2}`]\n", "**BV-BRC IDs:** [`[REDACTED_ID]`, `[REDACTED_ID]`, `[REDACTED_ID]`]\n"),
                ("table_row.md", f"| **Genome ID** | `{id1}` |\n", "| **Genome ID** | `[REDACTED_ID]` |\n"),
            ]
            for fname, body, expected in md_cases:
                p = tmp / fname
                p.write_text(body, encoding="utf-8")
                err = io.StringIO()
                out_strict = tmp / f"strict_{fname}"
                with contextlib.redirect_stderr(err):
                    rc_s = cli_main(["sanitize", "--input", str(p), "--out", str(out_strict), "--strict"])
                self.assertEqual(rc_s, 2, msg=fname)
                self.assertFalse(out_strict.exists(), msg=fname)

                out_norm = tmp / f"norm_{fname}"
                self.assertEqual(cli_main(["sanitize", "--input", str(p), "--out", str(out_norm)]), 0, msg=fname)
                self.assertEqual(out_norm.read_text(encoding="utf-8"), expected, msg=fname)
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(cli_main(["sanitize", "--input", str(out_norm), "--strict"]), 0, msg=fname)

    def test_underscore_markdown_spaced_brackets_oxford_comma_and_lowercase_assembly(self) -> None:
        id1 = "562" + ".11"
        id2 = "1280" + ".4"
        id3 = "990001" + ".11"
        id4 = "562" + ".12"
        low_asm = "gca_" + "123456.1"
        cases = [
            ("italic_u.md", f"_Genome ID:_ `{id1}`\n", "_Genome ID:_ `[REDACTED_ID]`\n"),
            ("bold_u.md", f"__Genome IDs:__ `{id1}`, `{id2}`\n", "__Genome IDs:__ `[REDACTED_ID]`, `[REDACTED_ID]`\n"),
            ("spaced_sq.txt", f"Genome IDs: [ {id1}, {id2} ]\n", "Genome IDs: [ [REDACTED_ID], [REDACTED_ID] ]\n"),
            ("spaced_paren.txt", f"Genome ID: ( {id1} )\n", "Genome ID: ( [REDACTED_ID] )\n"),
            (
                "oxford_plain.txt",
                f"Genome IDs: {id3}, {id1}, and {id2}\n",
                "Genome IDs: [REDACTED_ID], [REDACTED_ID], and [REDACTED_ID]\n",
            ),
            (
                "oxford_bt.md",
                f"Genome IDs: `{id1}`, `{id2}`, and `{id4}`\n",
                "Genome IDs: `[REDACTED_ID]`, `[REDACTED_ID]`, and `[REDACTED_ID]`\n",
            ),
            (
                "lower_asm.txt",
                f"Genome IDs: {low_asm}, {id1}\n",
                "Genome IDs: [REDACTED_ID], [REDACTED_ID]\n",
            ),
            (
                "bullet_list.md",
                f"Genome IDs:\n- `{id1}`\n- `{id2}`\n",
                "Genome IDs:\n- `[REDACTED_ID]`\n- `[REDACTED_ID]`\n",
            ),
            (
                "multiline_array.txt",
                f"Genome IDs: [\n  {id1},\n  {id2}\n]\n",
                "Genome IDs: [\n  [REDACTED_ID],\n  [REDACTED_ID]\n]\n",
            ),
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            for fname, body, expected in cases:
                p = tmp / fname
                p.write_text(body, encoding="utf-8")
                err = io.StringIO()
                out_strict = tmp / f"strict_{fname}"
                with contextlib.redirect_stderr(err):
                    rc_s = cli_main(["sanitize", "--input", str(p), "--out", str(out_strict), "--strict"])
                self.assertEqual(rc_s, 2, msg=fname)
                self.assertFalse(out_strict.exists(), msg=fname)
                for tok in (id1, id2, id3, id4, low_asm):
                    self.assertNotIn(tok, err.getvalue(), msg=fname)

                out_norm = tmp / f"norm_{fname}"
                self.assertEqual(cli_main(["sanitize", "--input", str(p), "--out", str(out_norm)]), 0, msg=fname)
                cleaned = out_norm.read_text(encoding="utf-8")
                self.assertEqual(cleaned, expected, msg=fname)
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(cli_main(["sanitize", "--input", str(out_norm), "--strict"]), 0, msg=fname)

    def test_multiline_markdown_blocks_lists_blockquotes_fences_and_tables(self) -> None:
        id1 = "562" + ".11"
        id2 = "1280" + ".4"
        cases = [
            ("blank_before_bullet.md", f"Genome IDs:\n\n- {id1}\n- {id2}\n", "Genome IDs:\n\n- [REDACTED_ID]\n- [REDACTED_ID]\n"),
            ("blank_between_bullets.md", f"Genome IDs:\n- {id1}\n\n- {id2}\n", "Genome IDs:\n- [REDACTED_ID]\n\n- [REDACTED_ID]\n"),
            ("ordered_dot.md", f"Genome IDs:\n1. {id1}\n2. {id2}\n", "Genome IDs:\n1. [REDACTED_ID]\n2. [REDACTED_ID]\n"),
            ("ordered_paren.md", f"Genome IDs:\n1) {id1}\n2) {id2}\n", "Genome IDs:\n1) [REDACTED_ID]\n2) [REDACTED_ID]\n"),
            ("blank_after_colon.md", f"Genome ID:\n\n{id1}\n", "Genome ID:\n\n[REDACTED_ID]\n"),
            ("unpunct_newline.md", f"Genome ID\n{id1}\n", "Genome ID\n[REDACTED_ID]\n"),
            ("comma_nl_and.md", f"Genome IDs: {id1},\nand {id2}\n", "Genome IDs: [REDACTED_ID],\nand [REDACTED_ID]\n"),
            ("bracket_own_line.md", f"Genome IDs:\n[\n  {id1},\n  {id2}\n]\n", "Genome IDs:\n[\n  [REDACTED_ID],\n  [REDACTED_ID]\n]\n"),
            ("blockquote_bullets.md", f"> Genome IDs:\n> - {id1}\n> - {id2}\n", "> Genome IDs:\n> - [REDACTED_ID]\n> - [REDACTED_ID]\n"),
            ("fenced_block.md", f"Genome IDs:\n```\n{id1}\n{id2}\n```\n", "Genome IDs:\n```\n[REDACTED_ID]\n[REDACTED_ID]\n```\n"),
            ("blockquote_fence.md", f"> Genome IDs:\n> ```text\n> {id1}\n> {id2}\n> ```\n", "> Genome IDs:\n> ```text\n> [REDACTED_ID]\n> [REDACTED_ID]\n> ```\n"),
            ("task_checkbox.md", f"Genome IDs:\n- [ ] {id1}\n- [x] {id2}\n", "Genome IDs:\n- [ ] [REDACTED_ID]\n- [x] [REDACTED_ID]\n"),
            ("heading_list.md", f"### Genome IDs\n\n{id1}\n{id2}\n", "### Genome IDs\n\n[REDACTED_ID]\n[REDACTED_ID]\n"),
            ("setext_heading.md", f"Genome IDs\n----------\n{id1}\n{id2}\n", "Genome IDs\n----------\n[REDACTED_ID]\n[REDACTED_ID]\n"),
            ("def_list.md", f"Genome ID\n: {id1}\n", "Genome ID\n: [REDACTED_ID]\n"),
            ("md_table.md", f"| Genome ID | Mean |\n| --- | --- |\n| {id1} | 340.5 |\n| `{id2}` | {id1} |\n", f"| Genome ID | Mean |\n| --- | --- |\n| [REDACTED_ID] | 340.5 |\n| `[REDACTED_ID]` | {id1} |\n"),
            ("spaced_bt_list.md", f"Genome IDs: ` {id1} `, ` {id2} `\n", "Genome IDs: ` [REDACTED_ID] `, ` [REDACTED_ID] `\n"),
            ("annotated_bullets.md", f"Genome IDs:\n- {id1} (depth 340.5)\n- {id2} (depth 120.2)\n", "Genome IDs:\n- [REDACTED_ID] (depth 340.5)\n- [REDACTED_ID] (depth 120.2)\n"),
            ("partial_redacted.md", f"Genome IDs: [REDACTED_ID], {id1}\n", "Genome IDs: [REDACTED_ID], [REDACTED_ID]\n"),
        ]
        controls = [
            ("ctrl_measurements.md", "Measurement 340.5, version 1.2.3, IP 192.168.0.1, n=120.\n"),
            ("ctrl_mean.md", f"Mean: {id1}, {id2}\n"),
            ("ctrl_isolated_word.md", "The isolated value was 340.5.\n"),
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            for fname, body, expected in cases:
                p = tmp / fname
                p.write_text(body, encoding="utf-8")
                err = io.StringIO()
                out_strict = tmp / f"strict_{fname}"
                with contextlib.redirect_stderr(err):
                    rc_s = cli_main(["sanitize", "--input", str(p), "--out", str(out_strict), "--strict"])
                self.assertEqual(rc_s, 2, msg=fname)
                self.assertFalse(out_strict.exists(), msg=fname)
                self.assertNotIn(id1, err.getvalue(), msg=fname)
                self.assertNotIn(id2, err.getvalue(), msg=fname)

                out_norm = tmp / f"norm_{fname}"
                self.assertEqual(cli_main(["sanitize", "--input", str(p), "--out", str(out_norm)]), 0, msg=fname)
                cleaned = out_norm.read_text(encoding="utf-8")
                self.assertEqual(cleaned, expected, msg=fname)
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(cli_main(["sanitize", "--input", str(out_norm), "--strict"]), 0, msg=fname)

            for fname, body in controls:
                p = tmp / fname
                p.write_text(body, encoding="utf-8")
                out_s = tmp / f"strict_{fname}"
                self.assertEqual(cli_main(["sanitize", "--input", str(p), "--out", str(out_s), "--strict"]), 0, msg=fname)
                self.assertEqual(out_s.read_text(encoding="utf-8"), body, msg=fname)

    def test_indented_tables_colon_headers_multi_definitions_and_inline_links(self) -> None:
        id1 = "562" + ".11"
        id2 = "1280" + ".4"
        cases = [
            ("indented_row.md", f"| Genome ID |\n| --- |\n | {id1} |\n", "| Genome ID |\n| --- |\n | [REDACTED_ID] |\n"),
            ("indented_header.md", f" | Genome ID |\n| --- |\n| {id1} |\n", " | Genome ID |\n| --- |\n| [REDACTED_ID] |\n"),
            ("indented_divider.md", f"| Genome ID |\n | --- |\n| {id1} |\n", "| Genome ID |\n | --- |\n| [REDACTED_ID] |\n"),
            ("indented_table_all.md", f" | Genome ID | Mean |\n | --- | --- |\n | {id1} | 340.5 |\n", " | Genome ID | Mean |\n | --- | --- |\n | [REDACTED_ID] | 340.5 |\n"),
            ("table_colon.md", f"| Genome ID: | Mean |\n| --- | --- |\n| {id1} | 340.5 |\n", "| Genome ID: | Mean |\n| --- | --- |\n| [REDACTED_ID] | 340.5 |\n"),
            ("table_bold_colon_1dash.md", f"| **Genome ID:** | Mean |\n| - | - |\n| {id1} | 340.5 |\n", "| **Genome ID:** | Mean |\n| - | - |\n| [REDACTED_ID] | 340.5 |\n"),
            ("table_link_header.md", f"| [Genome ID](a) | Mean |\n| --- | --- |\n| {id1} | 340.5 |\n", "| [Genome ID](a) | Mean |\n| --- | --- |\n| [REDACTED_ID] | 340.5 |\n"),
            ("table_link_parens_header.md", f"| [Genome ID](a(b)) | Mean |\n| --- | --- |\n| {id1} | 340.5 |\n", "| [Genome ID](a(b)) | Mean |\n| --- | --- |\n| [REDACTED_ID] | 340.5 |\n"),
            ("table_link_nested_parens_header.md", f"| [**Genome ID:**](a(b(c))) |\n| --- |\n| {id1} |\n", "| [**Genome ID:**](a(b(c))) |\n| --- |\n| [REDACTED_ID] |\n"),
            ("multi_def.md", f"Genome IDs\n: {id1}\n: {id2}\n", "Genome IDs\n: [REDACTED_ID]\n: [REDACTED_ID]\n"),
            ("compact_colon_def.md", f"Genome ID\n:{id1}\n", "Genome ID\n:[REDACTED_ID]\n"),
            ("compact_colon_multi.md", f"Genome IDs\n:{id1}\n:{id2}\n", "Genome IDs\n:[REDACTED_ID]\n:[REDACTED_ID]\n"),
            ("multi_def_blank.md", f"Genome IDs\n\n: {id1}\n\n: {id2}\n", "Genome IDs\n\n: [REDACTED_ID]\n\n: [REDACTED_ID]\n"),
            ("multi_def_partial.md", f"Genome IDs\n: [REDACTED_ID]\n: {id2}\n", "Genome IDs\n: [REDACTED_ID]\n: [REDACTED_ID]\n"),
            ("inline_link_first.md", f"Genome IDs: [{id1}](a), {id2}\n", "Genome IDs: [[REDACTED_ID]](a), [REDACTED_ID]\n"),
            ("inline_link_both.md", f"Genome IDs: [{id1}](a), [{id2}](b)\n", "Genome IDs: [[REDACTED_ID]](a), [[REDACTED_ID]](b)\n"),
            ("inline_link_url_id.md", f'Genome IDs: [{id1}](https://example.org/{id1} "mean 340.5"), {id2}\n', 'Genome IDs: [[REDACTED_ID]](https://example.org/[REDACTED_ID] "mean 340.5"), [REDACTED_ID]\n'),
            ("inline_link_leading_space_url.md", f"Genome ID: [{id1}]( https://example.org/{id1})\n", "Genome ID: [[REDACTED_ID]]( https://example.org/[REDACTED_ID])\n"),
            ("inline_link_leading_space_partial.md", f"Genome ID: [[REDACTED_ID]]( https://example.org/{id1})\n", "Genome ID: [[REDACTED_ID]]( https://example.org/[REDACTED_ID])\n"),
            ("inline_link_angle_url_title.md", f'Genome ID: [{id1}]( <https://example.org/{id1}> "mean 340.5")\n', 'Genome ID: [[REDACTED_ID]]( <https://example.org/[REDACTED_ID]> "mean 340.5")\n'),
            ("inline_link_escaped_gt_url.md", f"Genome ID: [{id1}](<https://example.org/a\\>/{id1}>)\n", "Genome ID: [[REDACTED_ID]](<https://example.org/a\\>/[REDACTED_ID]>)\n"),
            ("inline_link_escaped_gt_partial.md", f"Genome ID: [[REDACTED_ID]](<https://example.org/a\\>/{id1}>)\n", "Genome ID: [[REDACTED_ID]](<https://example.org/a\\>/[REDACTED_ID]>)\n"),
            ("inline_link_escaped_gt_title.md", f'Genome ID: [{id1}](<https://example.org/a\\>/{id1}> "mean 340.5")\n', 'Genome ID: [[REDACTED_ID]](<https://example.org/a\\>/[REDACTED_ID]> "mean 340.5")\n'),
            ("inline_link_escaped_bs_gt_title.md", f'Genome ID: [{id1}](<https://example.org/{id1}\\\\> "mean 340.5")\n', 'Genome ID: [[REDACTED_ID]](<https://example.org/[REDACTED_ID]\\\\> "mean 340.5")\n'),
            ("inline_link_ref.md", f"Genome IDs: [{id1}][1], [{id2}][2]\n", "Genome IDs: [[REDACTED_ID]][1], [[REDACTED_ID]][2]\n"),
            ("inline_link_partial.md", f"Genome IDs: [[REDACTED_ID]](a), {id2}\n", "Genome IDs: [[REDACTED_ID]](a), [REDACTED_ID]\n"),
            ("linked_label.md", f"[Genome ID](a): {id1}\n", "[Genome ID](a): [REDACTED_ID]\n"),
            ("linked_label_parens.md", f"[Genome ID](a(b)): {id1}\n", "[Genome ID](a(b)): [REDACTED_ID]\n"),
        ]
        controls = [
            ("ctrl_table_mean_colon.md", f"| Mean: | SD |\n| --- | --- |\n| {id1} | {id2} |\n"),
            ("ctrl_def_mean.md", f"Mean\n: {id1}\n: {id2}\n"),
            ("ctrl_link_mean.md", f"Mean: [{id1}](a), {id2}\n"),
        ]
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            for fname, body, expected in cases:
                p = tmp / fname
                p.write_text(body, encoding="utf-8")
                err = io.StringIO()
                out_strict = tmp / f"strict_{fname}"
                with contextlib.redirect_stderr(err):
                    rc_s = cli_main(["sanitize", "--input", str(p), "--out", str(out_strict), "--strict"])
                self.assertEqual(rc_s, 2, msg=fname)
                self.assertFalse(out_strict.exists(), msg=fname)
                self.assertNotIn(id1, err.getvalue(), msg=fname)
                self.assertNotIn(id2, err.getvalue(), msg=fname)

                out_norm = tmp / f"norm_{fname}"
                self.assertEqual(cli_main(["sanitize", "--input", str(p), "--out", str(out_norm)]), 0, msg=fname)
                self.assertEqual(out_norm.read_text(encoding="utf-8"), expected, msg=fname)
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(cli_main(["sanitize", "--input", str(out_norm), "--strict"]), 0, msg=fname)

            for fname, body in controls:
                p = tmp / fname
                p.write_text(body, encoding="utf-8")
                out_s = tmp / f"strict_{fname}"
                self.assertEqual(cli_main(["sanitize", "--input", str(p), "--out", str(out_s), "--strict"]), 0, msg=fname)
                self.assertEqual(out_s.read_text(encoding="utf-8"), body, msg=fname)

    def test_cli_sanitize_top_level_escaped_json_string_and_duplicate_keys(self) -> None:
        secret_bs = "SAMN" + "77776666"
        top_level_escaped = '"\\u0053AMN77776666"'
        dup_key_json = '{"note": "\\u0053AMN77776666", "note": "safe"}'
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)

            p_str = tmp / "top_level_str.json"
            p_str.write_text(top_level_escaped, encoding="utf-8")

            err_buf = io.StringIO()
            with contextlib.redirect_stderr(err_buf):
                rc_str_strict = cli_main(["sanitize", "--input", str(p_str), "--strict"])
            self.assertEqual(rc_str_strict, 2)
            self.assertIn("biosample=1", err_buf.getvalue())
            self.assertNotIn(secret_bs, err_buf.getvalue())

            out_buf = io.StringIO()
            with contextlib.redirect_stdout(out_buf):
                rc_str_norm = cli_main(["sanitize", "--input", str(p_str)])
            self.assertEqual(rc_str_norm, 0)
            self.assertEqual(json.loads(out_buf.getvalue()), "[REDACTED_ID]")
            self.assertNotIn(secret_bs, out_buf.getvalue())

            p_dup = tmp / "dup_keys.json"
            p_dup.write_text(dup_key_json, encoding="utf-8")
            for extra in ([], ["--strict"]):
                err_buf = io.StringIO()
                out_buf = io.StringIO()
                with contextlib.redirect_stderr(err_buf), contextlib.redirect_stdout(out_buf):
                    rc_dup = cli_main(["sanitize", "--input", str(p_dup), *extra])
                self.assertEqual(rc_dup, 2)
                self.assertIn("duplicate", err_buf.getvalue().lower())
                self.assertNotIn(secret_bs, err_buf.getvalue())
                self.assertEqual(out_buf.getvalue(), "")

            # Key-collision failure in CLI normal mode exits 2 cleanly without echoing IDs
            id_a = "SAMN" + "11111111"
            id_b = "SAMN" + "22222222"
            p_col = tmp / "key_collision.json"
            p_col.write_text(json.dumps({id_a: 1, id_b: 2}), encoding="utf-8")
            err_buf = io.StringIO()
            with contextlib.redirect_stderr(err_buf):
                rc_col = cli_main(["sanitize", "--input", str(p_col)])
            self.assertEqual(rc_col, 2)
            self.assertIn("collision", err_buf.getvalue().lower())
            self.assertNotIn(id_a, err_buf.getvalue())
            self.assertNotIn(id_b, err_buf.getvalue())


class TestHygieneGuardsAndCliRoundTrip(unittest.TestCase):
    """Verify TMP-SMX guard, study concentration guard, and offline CLI commands."""

    def test_tmp_smx_and_study_concentration_guards(self) -> None:
        tmp_res = detect_tmp_smx_ratio_mix(
            "trimethoprim-sulfamethoxazole",
            [
                {"mic": 0.5, "reported_sir": "S"},
                {"mic": 2.0, "reported_sir": "S"},
                {"mic": 4.0, "reported_sir": "R"},
                {"mic": 64.0, "reported_sir": "S"},
                {"mic": 128.0, "reported_sir": "R"},
            ],
        )
        self.assertTrue(tmp_res.detected)
        self.assertTrue(tmp_res.mixed_scale_detected)
        self.assertTrue(tmp_res.high_mic_susceptible_conflict)

        # Censoring semantics: left-censored <=64 S does NOT trigger high-MIC conflict;
        # right-censored >4 does NOT count as low-component.
        censored_ok = detect_tmp_smx_ratio_mix(
            "TMP-SMX",
            [
                {"mic": "<=0.5", "reported_sir": "S"},
                {"mic": "1", "reported_sir": "S"},
                {"mic": "2", "reported_sir": "S"},
                {"mic": "<=64", "reported_sir": "S"},
                {"mic": "<128", "reported_sir": "S"},
            ],
        )
        self.assertFalse(censored_ok.detected)
        self.assertEqual(censored_ok.n_high_combined, 0)
        self.assertEqual(censored_ok.n_high_mic_susceptible, 0)

        right_low_ok = detect_tmp_smx_ratio_mix(
            "TMP-SMX",
            [
                {"mic": ">4", "reported_sir": "R"},
                {"mic": ">=4", "reported_sir": "R"},
                {"mic": "64", "reported_sir": "R"},
                {"mic": "128", "reported_sir": "R"},
                {"mic": ">320", "reported_sir": "R"},
            ],
        )
        self.assertFalse(right_low_ok.detected)
        self.assertEqual(right_low_ok.n_low_component, 0)

        study_recs = (
            [{"is_case": True, "study_id": "STUDY_1", "host": "Gallus gallus"}] * 16
            + [{"is_case": True, "study_id": "STUDY_SHARED", "host": "Gallus gallus"}] * 2
            + [{"is_case": False, "study_id": "STUDY_2", "host": "Canis lupus"}] * 16
            + [{"is_case": False, "study_id": "STUDY_SHARED", "host": "Canis lupus"}] * 2
        )
        st_res = audit_study_concentration(study_recs)
        self.assertTrue(st_res.detected)
        self.assertTrue(st_res.single_study_concentration_warning)
        self.assertTrue(st_res.low_study_overlap_warning)
        self.assertTrue(st_res.host_imbalance_warning)

    def test_tmp_smx_censor_unicode_normalization_and_conflict_rejection(self) -> None:
        # Unicode <= / >= in explicit censor field matches inline signs identically.
        unicode_left = detect_tmp_smx_ratio_mix(
            "TMP-SMX",
            [
                {"mic": "<=0.5", "censor": "≤", "reported_sir": "S"},
                {"mic": "1", "censor": "=", "reported_sir": "S"},
                {"mic": 2.0, "censor": "==", "reported_sir": "S"},
                {"mic": "<=64", "censor": "≤", "reported_sir": "S"},
                {"mic": 64.0, "censor": "≤", "reported_sir": "S"},
            ],
        )
        self.assertFalse(unicode_left.detected)
        self.assertEqual(unicode_left.n_high_combined, 0)
        self.assertEqual(unicode_left.n_high_mic_susceptible, 0)

        unicode_right = detect_tmp_smx_ratio_mix(
            "TMP-SMX",
            [
                {"mic": "≥64", "censor": ">=", "reported_sir": "S"},
                {"mic": 128.0, "censor": "≥", "reported_sir": "R"},
                {"mic": "64", "censor": "exact", "reported_sir": "R"},
                {"mic": ">64", "censor": "above", "reported_sir": "R"},
                {"mic": ">=128", "censor": "≥", "reported_sir": "R"},
            ],
        )
        self.assertTrue(unicode_right.high_mic_susceptible_conflict)
        self.assertEqual(unicode_right.n_high_mic_susceptible, 1)

        # Unrecognized explicit censor fails closed even when MIC is missing, null, or bool.
        for mic_case in ("<=64", None, True):
            rec: dict[str, object] = {"censor": "approx", "reported_sir": "S"}
            if mic_case is not None:
                rec["mic"] = mic_case
            with self.assertRaises(ValueError):
                detect_tmp_smx_ratio_mix("TMP-SMX", [rec])
        with self.assertRaises(ValueError):
            detect_tmp_smx_ratio_mix(
                "TMP-SMX",
                [{"mic": None, "censor": "approx", "reported_sir": "S"}],
            )

        # Conflicting explicit vs inline censor fails closed.
        with self.assertRaises(ValueError):
            detect_tmp_smx_ratio_mix(
                "TMP-SMX",
                [{"mic": "<=64", "censor": "exact", "reported_sir": "S"}],
            )
        with self.assertRaises(ValueError):
            detect_tmp_smx_ratio_mix(
                "TMP-SMX",
                [{"mic": "<=64", "censor": ">=", "reported_sir": "S"}],
            )

    def test_cli_audit_cohort_and_strict_sanitize(self) -> None:
        fake_bs = "SAMN" + "09998888"
        fake_sra = "ERR" + "5554443"
        bundle = {
            "cohort": f"synthetic_cohort_{fake_bs}",
            "drug": "trimethoprim-sulfamethoxazole",
            "mic_records": [
                {"mic": 0.5, "reported_sir": "S"},
                {"mic": 2.0, "reported_sir": "S"},
                {"mic": 4.0, "reported_sir": "R"},
                {"mic": 64.0, "reported_sir": "S"},
                {"mic": 128.0, "reported_sir": "R"},
            ],
            "plasmid_hits": [
                {
                    "locus": "dfrA17",
                    "coverage_breadth": 0.95,
                    "relative_depth": 1.20,
                },
                {
                    "locus": "sul2",
                    "coverage_breadth": 0.88,
                    "relative_depth": 0.04,
                    "integron_scar_loci": ["qacE", "intI1"],
                },
            ],
            "rrna_calls": [
                {
                    "rrna_locus": "16S_rRNA",
                    "position": 997,
                    "ref_base": "T",
                    "alt_base": "A",
                    "allele_fraction": 0.50,
                    "total_depth": 100,
                    "alt_reads": 50,
                }
            ],
            "n_cases": 20,
            "n_controls": 20,
            "association_features": [
                {"feature_id": f"feat_{fake_sra}", "cases_pos": 18, "ctrls_pos": 0},
                {"feature_id": "bg_1", "cases_pos": 2, "ctrls_pos": 3},
            ],
        }
        with tempfile.TemporaryDirectory() as td:
            tmp = pathlib.Path(td)
            in_path = tmp / "cohort.json"
            out_json = tmp / "report.json"
            out_md = tmp / "report.md"
            in_path.write_text(json.dumps(bundle), encoding="utf-8")

            rc = cli_main(
                [
                    "audit-cohort",
                    "--input",
                    str(in_path),
                    "--out-json",
                    str(out_json),
                    "--out-md",
                    str(out_md),
                ]
            )
            self.assertEqual(rc, 0)
            rep_text = out_json.read_text(encoding="utf-8")
            md_text = out_md.read_text(encoding="utf-8")
            self.assertEqual(find_forbidden_ids(rep_text), [])
            self.assertEqual(find_forbidden_ids(md_text), [])

            parsed = json.loads(rep_text)
            self.assertTrue(parsed["tmp_smx_ratio_mix"]["detected"])
            self.assertFalse(parsed["rrna_gate"]["drug_is_ribosomal"])
            self.assertEqual(parsed["rrna_gate"]["eligible_calls"], [])
            self.assertEqual(
                [p["state"] for p in parsed["plasmid_triage"]],
                ["confirmed_dropped_plasmid", "trace_plasmid_review_flag"],
            )

            # Strict sanitize rejects dirty input (exit code 2) without echoing raw IDs
            err_buf = io.StringIO()
            with contextlib.redirect_stderr(err_buf):
                rc_dirty = cli_main(["sanitize", "--input", str(in_path), "--strict"])
            self.assertEqual(rc_dirty, 2)
            self.assertIn("zero-ID export violation", err_buf.getvalue())
            self.assertNotIn(fake_bs, err_buf.getvalue())
            self.assertNotIn(fake_sra, err_buf.getvalue())

            out_buf = io.StringIO()
            with contextlib.redirect_stdout(out_buf):
                rc_clean = cli_main(["sanitize", "--input", str(out_json), "--strict"])
            self.assertEqual(rc_clean, 0)
            self.assertEqual(find_forbidden_ids(out_buf.getvalue()), [])

            # Also test classify-plasmids, filter-rrna, and detect-indels subcommands
            pl_in = tmp / "pl.json"
            pl_in.write_text(json.dumps(bundle["plasmid_hits"]), encoding="utf-8")
            pl_buf = io.StringIO()
            with contextlib.redirect_stdout(pl_buf):
                self.assertEqual(cli_main(["classify-plasmids", "--input", str(pl_in)]), 0)
            self.assertEqual(len(json.loads(pl_buf.getvalue())["decisions"]), 2)

            rr_in = tmp / "rr.json"
            rr_in.write_text(json.dumps(bundle["rrna_calls"]), encoding="utf-8")
            rr_buf = io.StringIO()
            with contextlib.redirect_stdout(rr_buf):
                self.assertEqual(
                    cli_main(["filter-rrna", "--drug", "ciprofloxacin", "--input", str(rr_in)]),
                    0,
                )
            self.assertFalse(json.loads(rr_buf.getvalue())["drug_is_ribosomal"])

            in_in = tmp / "indels.json"
            in_in.write_text(
                json.dumps(
                    {
                        "gene": "folP",
                        "cds_start": 1001,
                        "cds_end": 1900,
                        "strand": "+",
                        "codon_window": [67, 75],
                        "min_abs_bp": 3,
                        "max_abs_bp": 6,
                        "insertions_only": True,
                        "variants": [[1199, "A", "AAGG"]],
                    }
                ),
                encoding="utf-8",
            )
            in_buf = io.StringIO()
            with contextlib.redirect_stdout(in_buf):
                self.assertEqual(cli_main(["detect-indels", "--input", str(in_in)]), 0)
            self.assertEqual(len(json.loads(in_buf.getvalue())["indels"]), 1)


if __name__ == "__main__":
    unittest.main()
