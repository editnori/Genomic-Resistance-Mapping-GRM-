#!/usr/bin/env python3
"""Verify the pinned aggregate ledger or score a closed, synthetic report.

All modes write deterministic UTF-8 JSON to stdout. PASS applies to the
requested check only. No mode authorizes a release or runs a model.
"""

import argparse
import csv
import json
from pathlib import Path
import sys

# Isolated Python (-I) omits the script directory. Only load our own siblings.
if __name__ == "__main__":
    sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    from aggregate_audit import audit_all
    from reader_study import reader_design
    from report_contract import validate_external
    from scorecard_common import canonical, demand, digest
    from synthetic_gates import baseline_contract, evaluate_report, fixed_challenges, run_challenge
finally:
    sys.path.pop(0)


SCHEMA = "grm-release-scorecard-v1"
# SHA-256 of the complete default stdout, including the final LF.
EXPECTED_SHA256 = "b1d4707392d5f30e3f94459cdf5862dabdcb3fd2c717d77bd6fc6088ced4f84f"


def payload(value):
    return canonical(value) + b"\n"


def calculate(mode="full"):
    """Each mode has a separate evidence boundary. Never promote a toy PASS."""
    demand(mode in {"aggregate", "synthetic-gates", "full"}, "unknown mode")
    result = dict(schema=SCHEMA, mode=mode, verdict="PASS", release="HOLD")
    decision = dict(overall="HOLD", external_transport="BLOCKED", reader_benefit="UNMEASURED",
                    real_update_utility="UNMEASURED", release_repair_claim="BLOCKED")
    if mode != "synthetic-gates":
        data, ledger, headline = audit_all()
        result.update(audits=data, verification=ledger, headline=headline, baselines=baseline_contract(data))
        readings = data["stage_three"]["readings"]
        nonincrease = {name: r["below_reference"][1] <= r["below_reference"][0]
                       for name, r in readings.items()}
        decision.update(aggregate_reproduction="PASS", reference_nonincrease_by_reading=nonincrease,
                        historical_release_nonregression="PASS" if all(nonincrease.values()) else "FAIL",
                        identical_pairs_claim=data["matched"]["same_pairs_annotation_vs_DNA"])
    if mode != "aggregate":
        toy = run_challenge(data["ties"]["results"]["lineage"]) if mode == "full" else run_challenge()
        result.update(synthetic_scorecard=toy, reader_study=reader_design())
        decision.update(synthetic_contract=toy["status"])
    result["decision"] = decision
    return result


def check():
    """Replay all checks and verify the full JSON byte stream against a reviewed pin."""
    result = calculate()
    sha = digest(payload(result))
    demand(sha == EXPECTED_SHA256, "scorecard output SHA mismatch: " + sha)
    ledger, toy, design = result["verification"], result["synthetic_scorecard"], result["reader_study"]
    return dict(schema=SCHEMA, mode="check", verdict="PASS", release=result["release"],
                aggregate_functions=len(result["audits"]), invariant_checks=ledger["check_total"],
                tables=ledger["tables"], data_rows=ledger["data_rows"], verdicts=toy["verdicts"],
                reporting_probes=len(toy["detected_mutations"]), reader_n=design["planned_randomized"],
                reader_joint_power_lower=design["joint_power_lower"], sha256=sha)


def unique_object(pairs):
    result = dict(pairs)
    demand(len(result) == len(pairs), "duplicate JSON key")
    return result


def read_report(source):
    if source == "-":
        raw = sys.stdin.buffer.read()
    elif source.lstrip().startswith(("{", "[")):
        raw = source.encode("utf8")
    else:
        raw = Path(source).read_bytes()
    report = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=unique_object)
    canonical(report)  # Reject NaN, infinity, numeric overflow and invalid Unicode.
    return report


def score_report(report):
    """There is no caller-supplied truth ledger, reference, or decision override."""
    external = {"format", "report", "bundle_report", "exact_bundles", "folds",
                "tie_sensitivity_summary", "original_winner"}
    if (type(report) is dict and report.keys() & external) or (
            type(report) is list and report and type(report[0]) is dict and "learner" in report[0]):
        result = validate_external(report)
    else:
        result = evaluate_report(report, fixed_challenges())
        result["scope"] = "synthetic"
    return dict(schema=SCHEMA, mode="score-report", release="HOLD", **result)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--aggregate", action="store_true", help="replay only the pinned reference tables")
    group.add_argument("--synthetic-gates", action="store_true", help="run only the artificial challenges")
    group.add_argument("--score-report", metavar="JSON", help="score a JSON file, inline object, or - for stdin")
    group.add_argument("--check", action="store_true", help="verify full output SHA-256 and print a short receipt")
    args = parser.parse_args(argv)
    try:
        if args.score_report is not None:
            try:
                result = score_report(read_report(args.score_report))
            except (ValueError, RecursionError):
                result = dict(schema=SCHEMA, mode="score-report", release="HOLD",
                              verdict="FAIL", failures=["malformed_report"])
        elif args.check:
            result = check()
        else:
            mode = "aggregate" if args.aggregate else "synthetic-gates" if args.synthetic_gates else "full"
            result = calculate(mode)
        sys.stdout.buffer.write(payload(result))
        return int(result["verdict"] == "FAIL")
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        sys.stderr.buffer.write(payload(dict(verdict="FAIL", release="HOLD", error=str(exc))))
        return 2


if __name__ == "__main__":
    sys.exit(main())
