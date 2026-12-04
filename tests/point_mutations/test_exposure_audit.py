"""Unit tests for Track B three-exposure pretraining audit (`exposure_audit.py`).

All audit records, checkpoint identifiers, and corpus fixtures in this module
are made up and constructed at run time; no real genome, gene, variant, or
residue coordinate is used.
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from tests.point_mutations.common import EA, SCRIPTS_DIR, sample_exposure_audit

FIXED_CLOCK = datetime(2026, 12, 1, 12, 0, 0, tzinfo=timezone.utc)


class ExposureAuditTests(unittest.TestCase):
    def test_allowed_prokaryotic_model_families_pass(self):
        for family in ("esm2", "evo2", "prokbert", "bacformer"):
            with self.subTest(family=family):
                rec = sample_exposure_audit(
                    model_family=family,
                    sequence_overlap_status="verified_disjoint",
                    phenotype_annotation_status="none_verified",
                    eval_tuning_status="frozen_preregistered",
                    checked_at_utc="2026-11-27T00:00:00Z",
                )
                out = EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)
                self.assertEqual(out["model_family"], family)
                self.assertEqual(out["derived_claim_ceiling"], "certified_unseen_sequence")
                self.assertEqual(out["effective_claim_ceiling"], "certified_unseen_sequence")
                self.assertEqual(out["claim_ceiling_reasons"], [])

    def test_non_canonical_allowed_family_spelling_is_refused(self):
        for bad_family in ("ESM-2", "esm2".upper(), "Evo-2", "Evo_2", "ProkBERT", "Bacformer"):
            with self.subTest(bad_family=bad_family):
                rec = sample_exposure_audit(model_family=bad_family)
                with self.assertRaisesRegex(EA.AuditError, "unsupported model_family"):
                    EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)

    def test_unknown_sequence_overlap_caps_at_retrospective_only(self):
        rec = sample_exposure_audit(
            sequence_overlap_status="unknown",
            phenotype_annotation_status="none_verified",
            eval_tuning_status="frozen_preregistered",
        )
        out = EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)
        self.assertEqual(out["derived_claim_ceiling"], "retrospective_only")
        self.assertNotEqual(out["derived_claim_ceiling"], "certified_unseen_sequence")
        self.assertTrue(any("unknown" in r for r in out["claim_ceiling_reasons"]))

    def test_partial_and_confirmed_sequence_overlap_cap_at_retrospective_only(self):
        for seq_status in ("partial_overlap", "confirmed_overlap"):
            with self.subTest(seq_status=seq_status):
                rec = sample_exposure_audit(
                    sequence_overlap_status=seq_status,
                    phenotype_annotation_status="none_verified",
                    eval_tuning_status="outer_train_only",
                    checked_at_utc="2026-11-27T00:00:00Z",
                )
                out = EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)
                self.assertEqual(out["derived_claim_ceiling"], "retrospective_only")

    def test_phenotype_or_catalogue_exposure_caps_at_non_independent_retrospective(self):
        for pheno in ("indirect_catalogue", "supervised_phenotype", "unknown"):
            with self.subTest(pheno=pheno):
                rec = sample_exposure_audit(
                    sequence_overlap_status="verified_disjoint",
                    phenotype_annotation_status=pheno,
                    eval_tuning_status="frozen_preregistered",
                    checked_at_utc="2026-11-27T00:00:00Z",
                )
                out = EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)
                self.assertEqual(out["derived_claim_ceiling"], "non_independent_retrospective")

    def test_eval_touched_or_unknown_tuning_caps_at_contaminated_exploratory(self):
        for tune in ("eval_touched", "unknown"):
            with self.subTest(tune=tune):
                rec = sample_exposure_audit(
                    sequence_overlap_status="verified_disjoint",
                    phenotype_annotation_status="none_verified",
                    eval_tuning_status=tune,
                    checked_at_utc="2026-11-27T00:00:00Z",
                )
                out = EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)
                self.assertEqual(out["derived_claim_ceiling"], "contaminated_exploratory")

    def test_overclaiming_equal_and_conservative_ceilings_and_report_summary(self):
        over = sample_exposure_audit(
            sequence_overlap_status="unknown",
            phenotype_annotation_status="none_verified",
            eval_tuning_status="frozen_preregistered",
            claimed_ceiling="certified_unseen_sequence",
        )
        with self.assertRaisesRegex(EA.AuditError, "exceeds derived claim ceiling"):
            EA.validate_exposure_audit(over, now_utc=FIXED_CLOCK)

        # Claim equal to derived ceiling must pass for every ceiling tier.
        equal_cases = (
            ("unknown", "none_verified", "frozen_preregistered", "unverified", "retrospective_only"),
            ("verified_disjoint", "none_verified", "frozen_preregistered", "2026-11-27T00:00:00Z", "certified_unseen_sequence"),
            ("verified_disjoint", "indirect_catalogue", "frozen_preregistered", "2026-11-27T00:00:00Z", "non_independent_retrospective"),
            ("verified_disjoint", "none_verified", "eval_touched", "2026-11-27T00:00:00Z", "contaminated_exploratory"),
        )
        for seq_s, ph_s, tn_s, ts, expected in equal_cases:
            with self.subTest(equal_ceiling=expected):
                rec = sample_exposure_audit(
                    sequence_overlap_status=seq_s,
                    phenotype_annotation_status=ph_s,
                    eval_tuning_status=tn_s,
                    checked_at_utc=ts,
                    claimed_ceiling=expected,
                )
                out = EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)
                self.assertEqual(out["derived_claim_ceiling"], expected)
                self.assertEqual(out["effective_claim_ceiling"], expected)

        conservative = sample_exposure_audit(
            sequence_overlap_status="verified_disjoint",
            phenotype_annotation_status="none_verified",
            eval_tuning_status="frozen_preregistered",
            checked_at_utc="2026-11-27T00:00:00Z",
            claimed_ceiling="retrospective_only",
        )
        out = EA.validate_exposure_audit(conservative, now_utc=FIXED_CLOCK)
        self.assertEqual(out["derived_claim_ceiling"], "certified_unseen_sequence")
        self.assertEqual(out["effective_claim_ceiling"], "retrospective_only")

        # Report summary must preserve the lower claimed ceiling rather than derived ceiling.
        summary = EA.summarize_audit_for_report(out)
        self.assertEqual(summary["derived_claim_ceiling"], "certified_unseen_sequence")
        self.assertEqual(summary["effective_claim_ceiling"], "retrospective_only")

    def test_min_claim_ceiling_takes_strictest_across_combined_arms(self):
        self.assertEqual(
            EA.min_claim_ceiling(["certified_unseen_sequence", "retrospective_only"]),
            "retrospective_only",
        )
        self.assertEqual(
            EA.min_claim_ceiling(["retrospective_only", "non_independent_retrospective"]),
            "non_independent_retrospective",
        )
        self.assertEqual(
            EA.min_claim_ceiling(["certified_unseen_sequence", "contaminated_exploratory", "retrospective_only"]),
            "contaminated_exploratory",
        )

    def test_alphagenome2_is_explicitly_refused_in_family_checkpoint_corpus_and_sources(self):
        for name in ("alphagenome2", "AlphaGenome-2", "AlphaGenome_2", "alphagenome"):
            with self.subTest(field="model_family", name=name):
                rec = sample_exposure_audit(model_family=name)
                with self.assertRaisesRegex(EA.AuditError, "AlphaGenome.*excluded for bacterial"):
                    EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)

        # Excluded model filed under an allowed family (evo2) in checkpoint_id, corpus name, or sources.
        for bad_ckpt in ("org/alphagenome2-base", "AlphaGenome-2-weights", "vendor/alphagenome_v1"):
            with self.subTest(field="checkpoint_id", bad_ckpt=bad_ckpt):
                rec = sample_exposure_audit(model_family="evo2")
                rec["checkpoint_id"] = bad_ckpt
                with self.assertRaisesRegex(EA.AuditError, "checkpoint_id.*AlphaGenome"):
                    EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)

        for bad_corpus in ("AlphaGenome 2 mammalian tracks", "alphagenome2_corpus", "AlphaGenome_ENCODE"):
            with self.subTest(field="training_corpus.name", bad_corpus=bad_corpus):
                rec = sample_exposure_audit(model_family="evo2")
                rec["training_corpus"]["name"] = bad_corpus
                with self.assertRaisesRegex(EA.AuditError, "training_corpus.name.*AlphaGenome"):
                    EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)

        for bad_src in ("AlphaGenome-2-train", "alphagenome2", "AlphaGenome_Tracks"):
            with self.subTest(field="training_corpus.sources", bad_src=bad_src):
                rec = sample_exposure_audit(model_family="evo2")
                rec["training_corpus"]["sources"] = ["RefSeq_Prokaryotes", bad_src]
                with self.assertRaisesRegex(EA.AuditError, r"training_corpus\.sources\[1\].*AlphaGenome"):
                    EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)

    def test_disallowed_taxonomic_scopes_are_normalized_and_refused(self):
        disallowed_variants = (
            "eukaryotic_only",
            "eukaryotic-only",
            "eukaryotic only",
            "EUKARYOTIC_ONLY",
            "Eukaryotic-Only",
            "Eukaryotic Only",
            "mammalian_only",
            "mammalian-only",
            "mammalian only",
            "MAMMALIAN_ONLY",
            "human_only",
            "human-only",
            "human only",
            "HUMAN_ONLY",
        )
        for scope in disallowed_variants:
            with self.subTest(scope=scope):
                rec = sample_exposure_audit()
                rec["training_corpus"]["taxonomic_scope"] = scope
                with self.assertRaisesRegex(EA.AuditError, "incompatible with bacterial"):
                    EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)

    def test_timestamp_calendar_validation_z_suffix_and_clock_ceiling(self):
        # Exact match to injected clock passes.
        at_clock = sample_exposure_audit(
            sequence_overlap_status="verified_disjoint",
            checked_at_utc="2026-12-01T12:00:00Z",
        )
        out = EA.validate_exposure_audit(at_clock, now_utc=FIXED_CLOCK)
        self.assertEqual(out["derived_claim_ceiling"], "certified_unseen_sequence")

        # 1 second after injected clock is refused.
        after_clock = sample_exposure_audit(
            sequence_overlap_status="verified_disjoint",
            checked_at_utc="2026-12-01T12:00:01Z",
        )
        with self.assertRaisesRegex(EA.AuditError, "after the run clock"):
            EA.validate_exposure_audit(after_clock, now_utc=FIXED_CLOCK)

        # Year 2999 is refused even with default wall clock.
        year_2999 = sample_exposure_audit(
            sequence_overlap_status="verified_disjoint",
            checked_at_utc="2999-01-01T00:00:00Z",
        )
        with self.assertRaisesRegex(EA.AuditError, "after the run clock"):
            EA.validate_exposure_audit(year_2999)

        # Missing Z suffix, offset suffix, non-padded date, and impossible calendar dates are refused.
        bad_timestamps = (
            "2026-11-27T00:00:00",
            "2026-11-27T00:00:00+00:00",
            "2026-1-5T00:00:00Z",
            "2026-13-45T25:61:61Z",
            "2026-02-29T00:00:00Z",
            "2026-04-31T12:00:00Z",
        )
        for bad_ts in bad_timestamps:
            with self.subTest(bad_ts=bad_ts):
                rec = sample_exposure_audit(
                    sequence_overlap_status="verified_disjoint",
                    checked_at_utc=bad_ts,
                )
                with self.assertRaises(EA.AuditError):
                    EA.validate_exposure_audit(rec, now_utc=FIXED_CLOCK)

    def test_duplicate_json_keys_are_refused(self):
        base = sample_exposure_audit()
        raw_top = json.dumps(base)
        dup_top = raw_top[:-1] + ', "model_family": "esm2"}'
        dup_nested = raw_top.replace(
            '"taxonomic_scope": "prokaryotic_proteins"',
            '"taxonomic_scope": "eukaryotic_only", "taxonomic_scope": "prokaryotic_proteins"',
        )
        with tempfile.TemporaryDirectory() as td:
            for name, payload in (("dup_top.json", dup_top), ("dup_nested.json", dup_nested)):
                with self.subTest(case=name):
                    path = Path(td) / name
                    path.write_text(payload, encoding="utf-8")
                    with self.assertRaisesRegex(EA.AuditError, "duplicate key"):
                        EA.load_and_validate(path, now_utc=FIXED_CLOCK)

    def test_missing_extra_empty_sources_or_malformed_fields_are_refused(self):
        with self.assertRaises(EA.AuditError):
            EA.validate_exposure_audit(None, now_utc=FIXED_CLOCK)

        missing_key = sample_exposure_audit()
        del missing_key["checkpoint_sha256"]
        with self.assertRaisesRegex(EA.AuditError, "missing required keys"):
            EA.validate_exposure_audit(missing_key, now_utc=FIXED_CLOCK)

        extra_key = sample_exposure_audit()
        extra_key["unexpected"] = True
        with self.assertRaisesRegex(EA.AuditError, "unlisted keys"):
            EA.validate_exposure_audit(extra_key, now_utc=FIXED_CLOCK)

        bad_sha = sample_exposure_audit()
        bad_sha["checkpoint_sha256"] = "not-a-sha256"
        with self.assertRaisesRegex(EA.AuditError, "checkpoint_sha256"):
            EA.validate_exposure_audit(bad_sha, now_utc=FIXED_CLOCK)

        empty_sources = sample_exposure_audit()
        empty_sources["training_corpus"]["sources"] = []
        with self.assertRaisesRegex(EA.AuditError, "sources must be a non-empty list"):
            EA.validate_exposure_audit(empty_sources, now_utc=FIXED_CLOCK)

        unverified_disjoint = sample_exposure_audit(
            sequence_overlap_status="verified_disjoint",
            checked_at_utc="unverified",
        )
        with self.assertRaisesRegex(EA.AuditError, "requires a checked_at_utc timestamp"):
            EA.validate_exposure_audit(unverified_disjoint, now_utc=FIXED_CLOCK)

    def test_cli_validate_passes_valid_and_refuses_invalid(self):
        script = SCRIPTS_DIR / "exposure_audit.py"
        with tempfile.TemporaryDirectory() as td:
            valid_path = Path(td) / "valid.json"
            valid_path.write_text(json.dumps(sample_exposure_audit()), encoding="utf-8")
            done_ok = subprocess.run(
                [sys.executable, "-I", "-B", str(script), "validate", str(valid_path)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done_ok.returncode, 0, done_ok.stderr)
            parsed = json.loads(done_ok.stdout)
            self.assertEqual(parsed["derived_claim_ceiling"], "retrospective_only")

            bad_path = Path(td) / "bad.json"
            bad_path.write_text(json.dumps(sample_exposure_audit(model_family="alphagenome2")), encoding="utf-8")
            done_bad = subprocess.run(
                [sys.executable, "-I", "-B", str(script), "validate", str(bad_path)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done_bad.returncode, 1)
            self.assertIn("AlphaGenome", done_bad.stderr)

            dup_path = Path(td) / "dup.json"
            raw = json.dumps(sample_exposure_audit())
            dup_path.write_text(raw[:-1] + ', "model_family": "esm2"}', encoding="utf-8")
            done_dup = subprocess.run(
                [sys.executable, "-I", "-B", str(script), "validate", str(dup_path)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(done_dup.returncode, 1)
            self.assertIn("duplicate key", done_dup.stderr)


if __name__ == "__main__":
    unittest.main()
