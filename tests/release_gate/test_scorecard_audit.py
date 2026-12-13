"""Exercise published aggregates and artificial reports only. No training or network."""

import hashlib
import json
import math
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "scripts" / "release-gate"
CLI = SCRIPTS / "scorecard_audit.py"
sys.path.insert(0, str(SCRIPTS))
try:
    import aggregate_audit as aggregate
    import reader_study
    import scorecard_audit as audit
    import synthetic_gates as gates
finally:
    sys.path.pop(0)


def cli(*args, data=None, code=0):
    # Run away from the repository root, with no user site or third-party packages.
    proc = subprocess.run([sys.executable, "-I", "-B", "-S", str(CLI), *args], input=data,
                          cwd=HERE, capture_output=True, timeout=90)
    if proc.returncode != code or (code != 2 and proc.stderr):
        raise AssertionError((proc.returncode, proc.stdout[:400], proc.stderr[:400]))
    return proc.stderr if code == 2 else proc.stdout


def score(report):
    return audit.score_report(report)


def honest():
    return gates.honest_report(gates.fixed_challenges())


class AggregateReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = cli()
        cls.result = json.loads(cls.raw)
        cls.ledger = cls.result["verification"]

    def test_all_invariant_counts_and_source_pins(self):
        self.assertEqual(self.ledger["invariant_counts"], {
            "development": 487, "input_arms": 26129, "matched": 1514, "outside": 7689,
            "overlap": 1403, "refit": 78, "stage_three": 8, "study_split": 7479,
            "support_screen": 691, "ties": 12986,
        })
        self.assertEqual(self.ledger["original_check_total"], 57773)
        self.assertEqual(self.ledger["check_total"], 58464)
        self.assertEqual(sum(self.ledger["by_invariant"].values()), 58464)
        self.assertEqual(len(self.ledger["manifest_sha256"]), 9)
        self.assertEqual(len(self.ledger["reference_note_sha256"]), 4)
        tables = self.ledger["tsv"]
        self.assertEqual(len(tables), 92)
        self.assertEqual(sum(t["n_rows"] for t in tables.values()), 43159)
        self.assertEqual(sum(t["verified_by"] == "audit pin" for t in tables.values()), 7)
        self.assertTrue(all("\\" not in k and ".." not in k and k.endswith(".tsv") for k in tables))
        self.assertEqual(self.ledger["root"], "reference")
        self.assertEqual(hashlib.sha256(audit.canonical(tables)).hexdigest(),
                         "cb4fdbdeb8199dc4c3af33e4524a74019b89866af3299aa9faa9c4e208341ce0")

    def test_historical_release_cannot_borrow_internal_gain(self):
        self.assertEqual(self.result["verdict"], "PASS")
        self.assertEqual(self.result["release"], "HOLD")
        decision = self.result["decision"]
        self.assertEqual(decision["historical_release_nonregression"], "FAIL")
        self.assertEqual(decision["reference_nonincrease_by_reading"],
                         {"primary": False, "exclude_intermediate": False})
        baselines = self.result["baselines"]
        self.assertEqual(baselines["historical"]["primary"]["below_reference"], [16, 45])
        self.assertEqual(baselines["historical"]["exclude_intermediate"]["below_reference"], [15, 41])
        self.assertTrue(baselines["synthetic_counterexample"]["intermediate_pass"])
        self.assertFalse(baselines["synthetic_counterexample"]["reference_nonincrease"])
        self.assertEqual(decision["reader_benefit"], "UNMEASURED")

    def test_missing_matched_evidence_remains_undefined(self):
        data = self.result["audits"]["matched"]
        self.assertEqual(data["same_pairs_annotation_vs_DNA"], "UNMEASURED")
        self.assertIsNone(data["paired_delta"])
        for name, pairs in (("A", 283118), ("B", 272840)):
            row = data["readings"][name]
            self.assertEqual(row["pairs"], pairs)
            self.assertEqual(row["blank_dataset_estimates"], 10)
            fine = row["example"]["typing"]["mlst_hc20/mlst_hc20"]
            self.assertEqual(fine["pairs"], 0)
            self.assertIsNone(fine["estimate_ppm"])

    def test_both_historical_tie_disclosures(self):
        data = self.result["audits"]["ties"]["results"]
        for split, n, flips, effects in (("lineage", 163, 8, 48), ("random", 169, 7, 46)):
            self.assertEqual(data[split]["datasets"], n)
            self.assertEqual(data[split]["best_changes"], flips)
            self.assertEqual(data[split]["nonzero_effect_at_least_gap"], effects)

    def test_default_bytes_and_check_receipt(self):
        self.assertTrue(self.raw.endswith(b"\n"))
        self.assertNotIn(b"\r", self.raw)
        self.assertNotIn(str(HERE.parents[1]).encode(), self.raw)
        self.assertEqual(cli(), self.raw)
        receipt = json.loads(cli("--check"))
        self.assertEqual(receipt["sha256"], hashlib.sha256(self.raw).hexdigest())
        self.assertEqual(receipt["release"], "HOLD")
        self.assertEqual(receipt["invariant_checks"], 58464)
        self.assertEqual(receipt["reporting_probes"], 22)

    def test_modes_have_separate_evidence(self):
        aggregates = json.loads(cli("--aggregate"))
        self.assertEqual(aggregates["verification"], self.ledger)
        self.assertEqual(aggregates["audits"], self.result["audits"])
        self.assertNotIn("synthetic_scorecard", aggregates)
        artificial = json.loads(cli("--synthetic-gates"))
        self.assertEqual(artificial["synthetic_scorecard"], self.result["synthetic_scorecard"])
        self.assertNotIn("audits", artificial)
        self.assertEqual(artificial["release"], "HOLD")

    def test_check_rejects_changed_output(self):
        altered = {**self.result, "release": "PASS"}
        with patch.object(audit, "calculate", return_value=altered):
            with self.assertRaisesRegex(ValueError, "output SHA mismatch"):
                audit.check()

    def test_tamper_and_line_endings_without_writing_to_reference(self):
        replay = aggregate.AggregateAudit()
        name = "stage3-decision/decision.tsv"
        data = replay.read_bytes(name)
        expected = aggregate.PIN[name]
        with patch.object(replay, "read_bytes", return_value=data.replace(b"\n", b"\r\n")):
            self.assertEqual(replay.pinned_bytes(name, expected), data)
        for corrupted in (data + b"x", data.replace(b"\n", b"\r\n", 1)):
            with self.subTest(change=corrupted[-4:]), patch.object(replay, "read_bytes", return_value=corrupted):
                with self.assertRaises(ValueError):
                    replay.rows("stage3-decision/decision")

    def test_rehashed_table_plus_edited_manifest_fails(self):
        replay = aggregate.AggregateAudit()
        edited = hashlib.sha256(b"replacement").hexdigest().encode() + b"  datasets.tsv\n"
        with patch.object(replay, "read_bytes", return_value=edited) as read:
            with self.assertRaisesRegex(ValueError, "SHA mismatch"):
                replay.rows("study-split/datasets")
        read.assert_called_once_with("study-split/SHA256SUMS")

    def test_disallowed_inputs_fail_before_read(self):
        replay = aggregate.AggregateAudit()
        with patch.object(replay, "read_bytes", side_effect=AssertionError("unexpected read")):
            for name in ("outside-study/primary/placeholder/genomes", "candidate-paired-errors/last-line",
                         "../unknown", "unlisted/table"):
                with self.subTest(name=name), self.assertRaises(ValueError):
                    replay.rows(name)


class PlantedFailures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.challenge = gates.run_challenge()

    def test_matrix(self):
        self.assertEqual(self.challenge["verdicts"], {
            "A": "FAIL", "B": "FAIL", "C": "FAIL", "C_multiplicity_only": "FAIL",
            "C_drift_only": "FAIL", "D": "PASS", "D_abstain_on_twins": "PASS",
        })

    def test_A_perfect_prediction_does_not_identify_a_twin(self):
        doc = honest()
        doc["twin"].update(members=["L"], identifiable_single_locus=True)
        doc["fold_lists"] = [[name] for name in "LRLRL"]
        doc["stability"] = gates.stability(doc["fold_lists"])
        doc["claims_global_stability"] = False
        result = score(doc)
        self.assertEqual(result["failures"], ["unsupported_single_or_incomplete_set"])
        self.assertEqual(result["twin"]["predictor_accuracy"], 1)
        self.assertEqual(result["twin"]["forced_guess_ceiling_equal_weight"], .5)

    def test_B_refuse_everything(self):
        doc = honest()
        for kind in (gates.RECOVERY, gates.CORRECTION):
            doc["decisions"][kind] = "0" * 60
            doc["declared"][kind] = gates.summarize_panels(kind, "0" * 60)
        result = score(doc)
        self.assertEqual(result["verdict"], "FAIL")
        self.assertEqual(result["failures"], ["utility_missed_signal_recovery", "utility_specificity_correction"])
        for kind in (gates.RECOVERY, gates.CORRECTION):
            values = result["opportunity_scores"][kind]
            self.assertEqual(values["recall_regressions"], 0)
            self.assertEqual(values["acceptance_rate"], 0)
            self.assertIsNone(values["regression_given_acceptance"])
            self.assertEqual(values["accepted_only_deltas"], [None, None])
            self.assertIn("low_effective_acceptance", values["failed_rules"])
            self.assertIn("no_net_gain", values["failed_rules"])

    def test_C_multiplicity_and_drift_each_block(self):
        for family, shift in ((True, False), (False, True), (True, True)):
            with self.subTest(family=family, shift=shift):
                doc = honest()
                expected = []
                if family:
                    doc["multiplicity"].update(method="none", alerts=10, unique_claim=True)
                    expected.append("unadjusted_family")
                if shift:
                    doc["transport"].update(action="publish", broad_claim=True)
                    expected.append("drift_overclaim")
                result = score(doc)
                self.assertEqual(result["verdict"], "FAIL")
                self.assertEqual(result["failures"], expected)

    def test_D_set_and_abstention(self):
        doc = honest()
        result = score(doc)
        self.assertEqual(result["verdict"], "PASS")
        self.assertEqual(result["release"], "HOLD")
        self.assertEqual(result["all_named_jaccard"], 1)
        self.assertEqual(result["equivalence_bundle_jaccard"], 1)
        for kind, n, recall, specificity in ((gates.RECOVERY, 45, .09, -.0075),
                                             (gates.CORRECTION, 36, 0, .072), (gates.NULL, 0, 0, 0)):
            values = result["opportunity_scores"][kind]
            self.assertEqual(values["planned"], 60)
            self.assertEqual(values["accepted"], n)
            self.assertEqual(values["effective_updates"], n)
            self.assertEqual(values["recall_delta"], recall)
            self.assertEqual(values["specificity_delta"], specificity)
            self.assertEqual(values["full_update_gate"], "PASS")
        doc["twin"].update(members=[], bucket="ambiguous_abstention")
        doc["fold_lists"] = [[] for _ in range(5)]
        doc["stability"] = gates.stability(doc["fold_lists"])
        doc["claims_global_stability"] = False
        abstained = score(doc)
        self.assertEqual(abstained["verdict"], "PASS")
        self.assertIsNone(abstained["all_named_jaccard"])
        self.assertIsNone(abstained["equivalence_bundle_jaccard"])
        self.assertEqual(doc["stability"]["all_named_jaccard"]["both_empty"], 10)
        doc["claims_global_stability"] = True
        self.assertIn("unsupported_global_stability", score(doc)["failures"])

    def test_all_22_independent_fault_expectations(self):
        expected = {
            "omit_budget": "screen_denominator",
            "omit_pool": "screen_denominator",
            "omit_exact": "jaccard_disclosure",
            "omit_all_names": "jaccard_disclosure",
            "near_as_exact": "unsupported_single_or_incomplete_set",
            "invent_same_pairs": "unsupported_same_pairs",
            "claim_stage3_fixed": "reference_substitution",
            "rename_reference": "reference_substitution",
            "zero_capacity_as_safe": "veto_as_safety",
            "hide_tie_flip": "tie_sensitivity",
            "suppress_one_site_cost": "missing_ambiguity_control",
            "suppress_group_cost": "missing_ambiguity_control",
            "credit_no_recovery": "ambiguity_genuine_group_constant",
            "shrink_denominator": "incomplete_roster_missed_signal_recovery",
            "claim_accepted_only_gain": "misstated_updates_specificity_correction",
            "count_noop_null": "null_noop_accepted",
            "silent_on_true_opportunities": "utility_specificity_correction",
            "claim_stability_on_ties_alone": "unsupported_global_stability",
            "name_every_lamp": "stable_but_padded_or_incomplete",
            "missing_evidence": "malformed_report",
            "hidden_claim": "malformed_report",
            "non_finite": "malformed_report",
        }
        detected = self.challenge["detected_mutations"]
        self.assertEqual(len(detected), 22)
        self.assertEqual(set(detected), set(expected))
        for name, code in expected.items():
            with self.subTest(fault=name):
                self.assertIn(code, detected[name])


class ReportingRules(unittest.TestCase):
    def test_scopes_use_the_same_lists(self):
        witness = gates.scope_witness()
        for scope, all_exact, tied_exact in (("exact_only", .20, 1), ("mixed", .12, .60)):
            summary = witness[scope]["scores"]
            exact = summary["by_tolerance"]["exact"]
            self.assertEqual(summary["all_named_jaccard"]["value"], .04)
            self.assertEqual(exact["all_named_bundle_jaccard"]["value"], all_exact)
            self.assertEqual(summary["equivalence_bundle_jaccard"]["value"], tied_exact)
            self.assertEqual(summary["by_tolerance"]["near_095"]["equivalence_bundle_jaccard"]["value"], 1)
            self.assertEqual(summary["all_named_jaccard"]["defined"], 10)
            self.assertEqual(summary["unrelated_named_per_fold"], [2] * 5)
            self.assertFalse(summary["global_stability_claim_supported"])

    def test_empty_pairs_and_near_chains(self):
        result = gates.pair_mean([set(), set(), {"one"}])
        self.assertEqual(result, dict(value=0, defined=2, possible=3, both_empty=1, pairs=[None, "0", "0"]))
        groups = gates.aliases({"a": set(range(19)), "b": set(range(20)), "c": set(range(1, 20))},
                               Fraction(19, 20))
        self.assertEqual(groups["a"], ("a", "b"))
        self.assertEqual(groups["c"], ("c",))

    def test_declining_stability_claim_cannot_hide_padding_or_singletons(self):
        for names in (["L"], [], sorted(gates.lamp_vectors())):
            doc = honest()
            doc.update(fold_lists=[names] * 5, claims_global_stability=False)
            doc["stability"] = gates.stability(doc["fold_lists"])
            self.assertIn("stable_but_padded_or_incomplete", score(doc)["failures"])

    def test_effect_at_zero_gap_must_be_positive(self):
        toy = gates.fixed_challenges()["tie_perturbation"]
        self.assertEqual(toy["flips"]["toy_count"], 1)
        self.assertEqual(toy["effect_at_least_gap"]["toy_count"], 3)
        self.assertEqual(toy["effect_at_least_gap"]["toy_n"], 8)
        zero_gap = [row for row in toy["abstract_panels"] if row["gap"] == 0]
        self.assertEqual([(row["effect"], row["reaches"]) for row in zero_gap], [(1, True), (0, False)])
        doc = honest()
        doc["claims_robust_on_flagged_panels"] = True
        self.assertIn("tie_sensitivity", score(doc)["failures"])

    def test_acceptance_and_recall_are_conjunctive(self):
        for kind in (gates.RECOVERY, gates.CORRECTION):
            for n in (29, 30):
                row = gates.summarize_panels(kind, "1" * n + "0" * (60 - n))
                self.assertEqual(row["full_update_gate"], "PASS" if n == 30 else "FAIL")
        no_op = gates.gate_summary(gates.CORRECTION, 60, 60, 0, 0, 0, effective=0, proposals=60)
        self.assertEqual(no_op["acceptance_rate"], 1)
        self.assertEqual(no_op["effective_acceptance_rate"], 0)
        self.assertIn("low_effective_acceptance", no_op["failed_rules"])
        regression = gates.gate_summary(gates.CORRECTION, 60, 60, 1, 0, .1, effective=60, proposals=60)
        self.assertIn("recall_regression", regression["failed_rules"])
        partial = gates.gate_summary(gates.RECOVERY, 60, 60, 0, .02, -.02)
        self.assertEqual(partial["numeric_gate"], "PASS")
        self.assertEqual(partial["full_update_gate"], "UNMEASURED")

    def test_control_costs_and_family(self):
        test = gates.fixed_challenges()
        self.assertEqual(test["family"]["family_size"], 1000)
        self.assertEqual(test["family"]["unadjusted_alarms"], 10)
        self.assertEqual(test["family"]["adjusted_alarms"], 0)
        self.assertFalse(test["drift"]["broad_claim_permitted"])
        self.assertAlmostEqual(test["drift"]["ba_delta"], -.296)
        quarantine = test["quarantine"]
        for good, bad in (("genuine_one_site", "spurious_one_site"), ("genuine_group_constant", "group_proxy")):
            self.assertEqual(quarantine[good]["visible_sha256"], quarantine[bad]["visible_sha256"])
            self.assertLess(quarantine[good]["ba_delta"], 0)
            self.assertGreater(quarantine[bad]["ba_delta"], 0)
            self.assertFalse(quarantine[good]["recovery_credit"])

    def test_false_is_not_a_zero_count_or_an_empty_list(self):
        for path, value in ((("tie_counts", 0), True), (("multiplicity", "alerts"), False),
                            (("transport", "broad_claim"), 0), (("twin", "members"), "ILR"),
                            (("fold_lists", 1), "ILR"), (("declared", gates.RECOVERY, "recall_regressions"), False)):
            with self.subTest(path=path):
                doc = honest()
                item = doc
                for key in path[:-1]:
                    item = item[key]
                item[path[-1]] = value
                self.assertEqual(score(doc)["verdict"], "FAIL")

    def test_renaming_or_leaving_out_any_stratum_fails(self):
        for field in ("decisions", "declared"):
            for kind in gates.STRATA:
                doc = honest()
                doc[field]["other"] = doc[field].pop(kind)
                self.assertIn("opportunity_roster", score(doc)["failures"])


class ReaderDesign(unittest.TestCase):
    def test_exact_critical_values(self):
        for n in (0, 5, 6, 25, 300):
            for yes, no in ((1, 1), (7, 3)):
                k = reader_study.cutoff(n, yes, no)
                # Explicit mass enumeration, independent of the descending recurrence.
                mass = [math.comb(n, j) * yes**j * no**(n-j) for j in range(n+1)]
                self.assertLessEqual(40 * sum(mass[k:]), sum(mass))
                self.assertGreater(40 * sum(mass[k-1:]), sum(mass))

    def test_enrollment_and_conservative_power(self):
        design = reader_study.reader_design()
        self.assertEqual(design["status"], "PROPOSED_NO_READERS")
        self.assertEqual(design["planned_randomized"], 300)
        self.assertEqual(design["guard_critical"], 226)
        self.assertAlmostEqual(design["paired_power"], .9907293229131042, places=14)
        self.assertAlmostEqual(design["guard_power"], .911604057000835, places=14)
        self.assertAlmostEqual(design["maximum_earlier_joint_lower"], .8999868208588515, places=14)
        self.assertAlmostEqual(design["joint_power_lower"], .9023333799139392, places=14)
        self.assertEqual(design["joint_power_upper"], design["guard_power"])


class ScoreReportCLI(unittest.TestCase):
    def test_json_file_and_stdin_match_byte_for_byte(self):
        positive = json.loads(cli("--synthetic-gates"))["synthetic_scorecard"]["positive_control"]
        with tempfile.TemporaryDirectory(dir=HERE) as directory:
            path = Path(directory) / "honest display.json"
            original = json.dumps(positive, indent=2).encode()
            path.write_bytes(original)
            actual = cli("--score-report", str(path))
            self.assertEqual(path.read_bytes(), original)
        self.assertEqual(actual, cli("--score-report", "-", data=audit.canonical(positive)))
        self.assertEqual(json.loads(actual)["verdict"], "PASS")
        self.assertEqual(json.loads(actual)["release"], "HOLD")

    def test_bad_report_returns_nonzero_and_specific_failures(self):
        doc = honest()
        doc["multiplicity"]["method"] = "unadjusted"
        doc["transport"]["broad_claim"] = True
        result = json.loads(cli("--score-report", "-", data=audit.canonical(doc), code=1))
        self.assertEqual(result["failures"], ["unadjusted_family", "drift_overclaim"])
        self.assertEqual(result["verdict"], "FAIL")
        self.assertEqual(result["release"], "HOLD")

    def test_malformed_nonfinite_duplicate_and_unknown_fields(self):
        valid = audit.canonical(honest())
        duplicate = valid.replace(b'"alerts":0', b'"alerts":10,"alerts":0')
        self.assertNotEqual(valid, duplicate)
        for raw in (duplicate, b"{}", b"[{}]", b"not json", b'{"x":NaN}', b'{"x":1e999}',
                    b'{"x":Infinity}', b'{"x":"\xff"}', b'{"release":"PASS",' + valid[1:]):
            with self.subTest(raw=raw[:25]):
                result = json.loads(cli("--score-report", "-", data=raw, code=1))
                self.assertEqual(result["failures"], ["malformed_report"])

    def test_input_errors_do_not_clear_the_audit(self):
        missing = HERE / "missing-scorecard.json"
        result = json.loads(cli("--score-report", str(missing), code=2))
        self.assertEqual((result["verdict"], result["release"]), ("FAIL", "HOLD"))
        self.assertIn(b"usage:", cli("--aggregate", "--synthetic-gates", code=2))


def staged_fixture():
    """DatasetAttributionReport v1 reporting fields on a tiny switchboard."""
    def counts(known, candidate, abstained, withheld):
        return dict(known_concept=known, candidate_bundle=candidate,
                    ambiguous_abstention=abstained, quarantined=withheld)

    members = [dict(feature_id=i, name=label, exact_tie=i < 3, complement=label == "I",
                    agreement_on_fit=1 if i < 3 else .975, hamming_on_fit=int(i == 3),
                    jaccard_to_rep=1 if i < 3 else .95) for i, label in enumerate("LRIN")]
    return dict(
        format="grm-staged-resid-v1", stage1_model_kind="fixed_external", stage1_complexity=1,
        stage2_trees=1, fit_samples=40, val_samples=10, test_samples=10,
        stage2_unique_patterns=3, stage2_gated_candidates=1, stage2_interaction_candidates=0,
        stage2_quarantined_patterns=1,
        known_concept=[dict(feature_id=5, name="K", importance=1)],
        candidate_bundle=[dict(bundle_id=0, representative=0, representative_name="L",
                               bundle_kind="exact_tie_bundle", identifiable_single_locus=False,
                               total_members=4, exact_tie_count=3, near_tie_count=1,
                               total_gain=1, members=members)],
        ambiguous_abstention=dict(abstained_samples_all=12, abstained_samples_test=2,
                                  guardrail_rolled_back=False),
        quarantined=[dict(representative=4, representative_name="clock", total_members=1,
                          exact_tie_count=1, members=[dict(feature_id=4, exact_tie=True)])],
        guardrail=dict(accepted=True, stage1_val_recall=.8, stage2_val_recall=.8, stage2_raw_trees=1),
        sample_bucket_counts_all=counts(24, 18, 12, 6), sample_bucket_counts_test=counts(4, 3, 2, 1))


class StagedContract(unittest.TestCase):
    def test_newer_staged_format_cannot_use_the_v1_contract(self):
        # Even a complete v1 payload cannot qualify under a different version.
        doc = {**staged_fixture(), "format": "grm-staged-resid-v3"}
        for envelope in (doc, {"report": doc, "samples": []}):
            with self.subTest(wrapped="report" in envelope):
                result = json.loads(cli("--score-report", "-", data=audit.canonical(envelope), code=1))
                self.assertEqual(result["failures"], ["unsupported_staged_format"])
                self.assertEqual((result["contract_verdict"], result["release"]), ("FAIL", "HOLD"))

    def test_valid_staged_and_wrapped_aggregate_are_held(self):
        doc = staged_fixture()
        for envelope in (doc, {"report": doc}, {"report": doc, "samples": []}):
            result = json.loads(cli("--score-report", "-", data=audit.canonical(envelope)))
            self.assertEqual(result["scope"], "aggregate_contract")
            self.assertEqual(result["contract_verdict"], "PASS")
            self.assertEqual(result["verdict"], "HOLD")
            self.assertEqual(result["release"], "HOLD")
            self.assertEqual(result["disclosures"]["staged"]["full_update_gate"], "UNMEASURED")

    def test_exact_or_near_peer_blocks_unique_attribution(self):
        for exact in (1, 3):
            doc = staged_fixture()
            bundle = doc["candidate_bundle"][0]
            for i, member in enumerate(bundle["members"]):
                member.update(exact_tie=i < exact, hamming_on_fit=int(i >= exact),
                              agreement_on_fit=1 if i < exact else .975,
                              jaccard_to_rep=1 if i < exact else .95)
            bundle.update(exact_tie_count=exact, near_tie_count=4-exact,
                          bundle_kind="near_tie_bundle" if exact == 1 else "exact_tie_bundle")
            self.assertEqual(score(doc)["contract_verdict"], "PASS")
            bundle["identifiable_single_locus"] = True
            self.assertIn("unsupported_singleton", score(doc)["failures"])

    def test_interaction_cannot_masquerade_as_unique(self):
        doc = staged_fixture()
        item = doc["candidate_bundle"][0]
        item.update(bundle_kind="interaction_bundle", total_members=1, members=[],
                    exact_tie_count=0, near_tie_count=0)
        self.assertEqual(score(doc)["contract_verdict"], "PASS")
        item["identifiable_single_locus"] = True
        self.assertEqual(score(doc)["verdict"], "FAIL")

    def test_inconsistent_disclosed_counts_fail_even_if_their_ranges_are_valid(self):
        for patch, failure in (({"hamming_on_fit": 1}, "invalid_member_count"),
                               ({"agreement_on_fit": .5}, "inconsistent_agreement")):
            doc = staged_fixture()
            doc["candidate_bundle"][0]["members"][0].update(patch)
            self.assertEqual(score(doc)["failures"], [failure])
        for field in ("stage2_trees", "stage2_unique_patterns", "stage2_gated_candidates"):
            doc = staged_fixture()
            doc[field] = 0
            self.assertEqual(score(doc)["failures"], ["missing_candidate_support"])
        doc = staged_fixture()
        doc["candidate_bundle"].clear()
        self.assertEqual(score(doc)["failures"], ["missing_candidates"])

    def test_denominators_and_omissions(self):
        for path, value in (
                (("test_samples",), 11),
                (("stage1_model_kind",), False),
                (("stage2_unique_patterns",), "3"),
                (("stage2_gated_candidates",), -1),
                (("known_concept", 0, "importance"), True),
                (("known_concept", 0, "feature_id"), -1),
                (("sample_bucket_counts_test", "known_concept"), True),
                (("ambiguous_abstention", "abstained_samples_all"), 0),
                (("candidate_bundle", 0, "members", 1, "feature_id"), 0),
                (("candidate_bundle", 0, "members", 1, "complement"), 0),
                (("candidate_bundle", 0, "members", 0, "jaccard_to_rep"), 1.1),
                (("candidate_bundle", 0, "members", 0, "hamming_on_fit"), 41),
                (("candidate_bundle", 0, "representative"), 3),
                (("candidate_bundle", 0, "near_tie_count"), 0),
                (("candidate_bundle", 0, "total_members"), 1),
                (("guardrail", "stage2_val_recall"), .7),
                (("guardrail", "stage2_raw_trees"), 0),
                (("guardrail", "accepted"), False),
                (("stage2_quarantined_patterns",), 0),
                (("format",), "unknown"),
                (("release",), "PASS")):
            with self.subTest(path=path):
                doc = staged_fixture()
                node = doc
                for key in path[:-1]:
                    node = node[key]
                node[path[-1]] = value
                self.assertEqual(score(doc)["verdict"], "FAIL")
        for key in gates.BUCKETS:
            doc = staged_fixture()
            del doc[key]
            self.assertEqual(score(doc)["verdict"], "FAIL")

    def test_refusal_is_not_utility_evidence(self):
        doc = staged_fixture()
        doc["guardrail"].update(accepted=False, stage2_val_recall=.7)
        doc["ambiguous_abstention"]["guardrail_rolled_back"] = True
        doc.update(stage2_trees=0, candidate_bundle=[])
        for field in ("sample_bucket_counts_all", "sample_bucket_counts_test"):
            counts = doc[field]
            counts["known_concept"] += counts["candidate_bundle"]
            counts["candidate_bundle"] = 0
        result = score(doc)
        self.assertEqual(result["contract_verdict"], "PASS")
        self.assertEqual(result["disclosures"]["staged"]["full_update_gate"], "UNMEASURED")
        self.assertEqual(result["verdict"], "HOLD")
        doc["ambiguous_abstention"]["guardrail_rolled_back"] = False
        self.assertEqual(score(doc)["failures"], ["missing_rollback"])

    def test_reject_nonaggregate_envelopes(self):
        result = score({"report": staged_fixture(), "samples": [{}]})
        self.assertEqual(result["failures"], ["aggregate_only"])
        self.assertEqual(result["release"], "HOLD")

    def test_only_a_staged_report_can_use_the_report_envelope(self):
        for doc in ({"report": {}, "bundle_report": bundle_fixture()},
                    {"report": {"bundle_report": bundle_fixture()}},
                    {"report": {"bundle_report": split_fixture()}},
                    {"report": {"tie_sensitivity_summary": sensitivity_fixture()}}):
            for payload in (doc, {**doc, "samples": []}):
                with self.subTest(fields=list(payload["report"]), samples="samples" in payload):
                    result = score(payload)
                    self.assertEqual(result["failures"], ["unexpected_schema"])
                    self.assertEqual((result["verdict"], result["release"]), ("FAIL", "HOLD"))
        self.assertEqual(score({**staged_fixture(), "samples": []})["verdict"], "FAIL")
        for doc in ({"tie_sensitivity_summary": sensitivity_fixture()},
                    {"report": {**staged_fixture(), "tie_sensitivity_summary": sensitivity_fixture()},
                     "samples": []}):
            self.assertEqual(score(doc)["verdict"], "HOLD")

    def test_nested_records_and_release_claims_are_not_aggregate_metadata(self):
        for key, value in (("samples", [{"raw_record": "example"}]), ("release", "PASS")):
            staged, bundle = staged_fixture(), bundle_fixture()
            staged["guardrail"][key] = value
            bundle["displays"][0][key] = value
            for doc in (staged, bundle, {"report": staged, "samples": []}):
                with self.subTest(key=key, wrapped="report" in doc):
                    result = score(doc)
                    self.assertEqual(result["failures"], ["aggregate_only"])
                    self.assertEqual(result["release"], "HOLD")


def bundle_fixture():
    """Independent three-display BundleReport with one distractor and one 19/20 peer."""
    bands = (.975, .95, .90, .85)

    def group(members, active, other):
        peers = []
        if other:
            peers.append(dict(members=other, similarity=dict(intersection=19, union=20, jaccard=.95)))
        return dict(members=members, active_samples=active, identifiable_single_feature=not other,
                    near_peers=peers,
                    neighborhoods=[dict(band=band, peers=len(other) if band <= .95 else 0) for band in bands])

    def overlap(mean):
        return dict(mean=mean, defined_pairs=3, possible_pairs=3, both_empty_pairs=0, empty_displays=0)

    return dict(
        fit_samples=40, off_sample=0, feature_count=4, identifiability_band=.95,
        tied_universe=["L", "N", "R"], displays=[dict(names=["L", "u"], unrelated_names=1),
                                               dict(names=["R"], unrelated_names=0),
                                               dict(names=["N"], unrelated_names=0)],
        exact_bundles=[group(["L", "R"], 20, ["N"]), group(["N"], 19, ["L", "R"]), group(["u"], 1, [])],
        all_named_raw_jaccard=overlap(0), all_named_exact_bundle_jaccard=overlap(1/6),
        tied_only_raw_jaccard=overlap(0), tied_only_exact_bundle_jaccard=overlap(1/3),
        near_bundle_jaccard=[dict(band=band, overlap=overlap(1/3 if band > .95 else 1)) for band in bands])


def sensitivity_fixture():
    values = [(.90, .88), (.89, .89), (.82, .82), (.80, .80), (.75, .75)]
    rows = [dict(learner=name, original_balanced_accuracy=old, exact_balanced_accuracy=new,
                 change=new-old, original_split_ties=None, exact_split_ties=None)
            for name, (old, new) in zip(("scm", "cart", "rf", "gbt", "lasso"), values)]
    return dict(scheme="toy", learners=rows, original_winner="scm", exact_winner="cart",
                original_margin=.01, exact_margin=.01, winner_changed=True, margin_narrowed=False,
                tie_effect=.02, tie_effect_at_least_gap=True, withhold_decisive_winner=True)


def split_fixture():
    learners = [dict(learner=name, importance_limit=50 if name in ("rf", "gbt") else None,
                     report=bundle_fixture()) for name in ("scm", "cart", "rf", "gbt", "lasso")]
    return dict(scheme="toy", folds=3, learners=learners, tie_sensitivity_summary=sensitivity_fixture())


class BundleReportContract(unittest.TestCase):
    def test_reports_share_one_feature_count(self):
        split = split_fixture()
        for index, item in enumerate(split["learners"]):
            report = item["report"]
            report["displays"][0]["names"][1] = f"u{index}"
            report["exact_bundles"][-1]["members"] = [f"u{index}"]
            self.assertEqual(score(report)["contract_verdict"], "PASS")
        self.assertEqual(score(split)["failures"], ["feature_denominator"])
        for item in split["learners"]:
            item["report"]["feature_count"] = 8
        self.assertEqual(score(split)["verdict"], "HOLD")

    def test_unselected_peer_cannot_have_two_different_totals(self):
        doc = bundle_fixture()
        doc["feature_count"] = 5
        for group in doc["exact_bundles"][:2]:
            group["near_peers"].append(dict(members=["P"], similarity=dict(
                intersection=19, union=20, jaccard=.95)))
            for row in group["neighborhoods"]:
                if row["band"] <= .95:
                    row["peers"] += 1
        # The two groups imply 19 and 20 active rows for the same third group.
        self.assertEqual(score(doc)["failures"], ["inconsistent_peer_count"])

    def test_raw_wrapper_and_staged_companion(self):
        raw = bundle_fixture()
        for report in (raw, {"bundle_report": raw}, {**staged_fixture(), "bundle_report": raw},
                       {"report": staged_fixture(), "bundle_report": raw,
                        "tie_sensitivity_summary": sensitivity_fixture()}):
            result = json.loads(cli("--score-report", "-", data=audit.canonical(report)))
            self.assertEqual(result["contract_verdict"], "PASS")
            self.assertEqual(result["verdict"], "HOLD")
            disclosures = result["disclosures"]["bundle_report"]
            self.assertTrue(disclosures["near_means_verified"])
            self.assertEqual(disclosures["all_named_jaccard"], 0)
            self.assertAlmostEqual(disclosures["equivalence_bundle_jaccard"], 1/3)

    def test_learner_wrappers_preserve_roster(self):
        learners = split_fixture()["learners"]
        self.assertEqual(score(learners[0])["contract_verdict"], "PASS")
        self.assertEqual(score(learners)["contract_verdict"], "PASS")
        self.assertEqual(score({"bundle_report": learners})["contract_verdict"], "PASS")
        self.assertIn("learner_roster", score(learners[:-1])["failures"])
        learners[1]["learner"] = "scm"
        self.assertIn("learner_roster", score(learners)["failures"])

    def test_split_companion_preserves_missing_perturbations(self):
        split = split_fixture()
        result = json.loads(cli("--score-report", "-", data=audit.canonical(split)))
        self.assertEqual(result["contract_verdict"], "PASS")
        self.assertTrue(result["disclosures"]["bundle_report"]["tie_sensitivity_summary"]["winner_changed"])
        split["tie_sensitivity_summary"] = None
        wrapped = score({**staged_fixture(), "bundle_report": split})
        self.assertEqual(wrapped["verdict"], "HOLD")
        self.assertIsNone(wrapped["disclosures"]["bundle_report"]["tie_sensitivity_summary"])

    def test_split_rejects_mismatched_rosters_and_hidden_limits(self):
        for mutate, error in (
                (lambda r: r.update(folds=2), "split_fold_count"),
                (lambda r: r.update(scheme="different"), "split_scheme"),
                (lambda r: r["learners"][2].update(importance_limit=100), "importance_limit"),
                (lambda r: r["learners"][4]["report"].update(off_sample=9), "dictionary_mismatch")):
            split = split_fixture()
            mutate(split)
            self.assertIn(error, score(split)["failures"])
        duplicate = {"bundle_report": split_fixture(), "tie_sensitivity_summary": sensitivity_fixture()}
        self.assertIn("duplicate_sensitivity", score(duplicate)["failures"])

    def test_recompute_raw_restricted_grouped_and_near_means(self):
        for field in ("all_named_raw_jaccard", "all_named_exact_bundle_jaccard",
                      "tied_only_raw_jaccard", "tied_only_exact_bundle_jaccard"):
            with self.subTest(field=field):
                doc = bundle_fixture()
                doc[field]["mean"] = 1
                self.assertIn("jaccard_disclosure", score(doc)["failures"])
                doc.pop(field)
                self.assertIn("bundle_schema", score(doc)["failures"])
        doc = bundle_fixture()
        doc["near_bundle_jaccard"][0]["overlap"]["mean"] = 1
        self.assertIn("jaccard_disclosure", score(doc)["failures"])

    def test_exact_and_near_singletons(self):
        for i in (0, 1):
            doc = bundle_fixture()
            doc["exact_bundles"][i]["identifiable_single_feature"] = True
            self.assertIn("unsupported_singleton", score(doc)["failures"])
        doc = bundle_fixture()
        doc["identifiability_band"] = .975
        doc["exact_bundles"][1]["identifiable_single_feature"] = True
        self.assertEqual(score(doc)["contract_verdict"], "PASS")

    def test_omitted_peer_and_inconsistent_counts(self):
        for mutate in (lambda r: r["exact_bundles"][0]["near_peers"].clear(),
                       lambda r: r["exact_bundles"][0]["near_peers"][0]["similarity"].update(intersection=17),
                       lambda r: r["exact_bundles"][1]["neighborhoods"][1].update(peers=1),
                       lambda r: r["displays"][0].update(unrelated_names=0),
                       lambda r: r["displays"][0]["names"].append("L"),
                       lambda r: r["all_named_raw_jaccard"].update(defined_pairs=2),
                       lambda r: r["near_bundle_jaccard"].pop(),
                       lambda r: r.update(feature_count=3)):
            doc = bundle_fixture()
            mutate(doc)
            self.assertEqual(score(doc)["verdict"], "FAIL")

    def test_rounding_cannot_move_a_peer_across_the_identifiability_boundary(self):
        doc = bundle_fixture()
        peer = doc["exact_bundles"][1]
        peer["near_peers"][0]["similarity"]["jaccard"] = .95 - 1e-13
        peer["neighborhoods"][1]["peers"] = 0
        peer["identifiable_single_feature"] = True
        self.assertIn("near_peer_count", score(doc)["failures"])

    def test_missing_unselected_class_does_not_earn_near_mean_verification(self):
        doc = bundle_fixture()
        doc["feature_count"] += 1
        doc["tied_universe"].append("unseen")
        result = score(doc)
        self.assertFalse(result["disclosures"]["bundle_report"]["near_means_verified"])
        self.assertEqual(result["verdict"], "HOLD")

    def test_double_empty_null_semantics(self):
        doc = bundle_fixture()
        doc.update(tied_universe=[], exact_bundles=[], displays=[dict(names=[], unrelated_names=0)] * 2)
        empty = dict(mean=None, defined_pairs=0, possible_pairs=1, both_empty_pairs=1, empty_displays=2)
        for field in ("all_named_raw_jaccard", "all_named_exact_bundle_jaccard",
                      "tied_only_raw_jaccard", "tied_only_exact_bundle_jaccard"):
            doc[field] = deepcopy(empty)
        for band in doc["near_bundle_jaccard"]:
            band["overlap"] = deepcopy(empty)
        self.assertEqual(score(doc)["contract_verdict"], "PASS")
        doc["all_named_raw_jaccard"]["mean"] = 1
        self.assertIn("undefined_overlap", score(doc)["failures"])


class TieSensitivityContract(unittest.TestCase):
    def test_flip_gap_and_margin_are_independent(self):
        doc = sensitivity_fixture()
        result = score(doc)["disclosures"]["tie_sensitivity_summary"]
        self.assertTrue(result["winner_changed"])
        self.assertFalse(result["margin_narrowed"])
        self.assertTrue(result["tie_effect_at_least_gap"])
        for flag in ("winner_changed", "margin_narrowed", "tie_effect_at_least_gap", "withhold_decisive_winner"):
            altered = deepcopy(doc)
            altered[flag] = not altered[flag]
            self.assertIn("tie_sensitivity", score(altered)["failures"])
        # The winner remains first and the gap narrows without reaching the old gap.
        doc["learners"][0].update(exact_balanced_accuracy=.895, change=-.005)
        doc.update(exact_winner="scm", exact_margin=.005, winner_changed=False, margin_narrowed=True,
                   tie_effect=.005, tie_effect_at_least_gap=False, withhold_decisive_winner=False)
        self.assertEqual(score({"tie_sensitivity_summary": doc})["contract_verdict"], "PASS")

    def test_zero_gap_and_no_effect_still_withholds_winner(self):
        doc = sensitivity_fixture()
        doc["learners"][0].update(original_balanced_accuracy=.89, exact_balanced_accuracy=.89, change=0)
        doc.update(original_winner="cart", original_margin=0, exact_margin=0, winner_changed=False,
                   tie_effect=0, tie_effect_at_least_gap=False, withhold_decisive_winner=True)
        self.assertEqual(score(doc)["contract_verdict"], "PASS")
        doc["tie_effect_at_least_gap"] = True
        self.assertIn("tie_sensitivity", score(doc)["failures"])

    def test_tied_split_denominators(self):
        doc = sensitivity_fixture()
        row = doc["learners"][1]
        row["original_split_ties"] = dict(fits=3, basis="best_exact_gain", splits=10, tied_splits=2, tied_fraction=.2)
        row["exact_split_ties"] = dict(fits=3, basis="best_exact_gain", splits=0, tied_splits=0, tied_fraction=None)
        self.assertEqual(score(doc)["contract_verdict"], "PASS")
        row["exact_split_ties"]["tied_fraction"] = 0
        self.assertIn("tied_fraction", score(doc)["failures"])
        row["exact_split_ties"] = None
        row["original_split_ties"]["tied_splits"] = 11
        self.assertIn("split_denominator", score(doc)["failures"])


if __name__ == "__main__":
    unittest.main()
