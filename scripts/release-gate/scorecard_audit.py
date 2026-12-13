#!/usr/bin/env python3
"""Verify the pinned aggregate ledger or score a closed, synthetic report.

All modes write deterministic UTF-8 JSON to stdout. PASS applies to the
requested check only. No mode authorizes a release or runs a model.
"""

import argparse
import csv
import errno
import json
from pathlib import Path
import re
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
KNOWN_FLAGS = frozenset({"-h/--help", "--aggregate", "--synthetic-gates", "--score-report", "--check"})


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
        if not source or "\x00" in source:
            raise OSError(errno.EINVAL, "invalid path or argument")
        path = Path(source)
        try:
            raw = path.read_bytes()
        except PermissionError:
            try:
                is_dir = path.is_dir()
            except OSError:
                is_dir = False
            if is_dir:
                raise IsADirectoryError(errno.EISDIR, "path is a directory") from None
            raise
        except ValueError:
            raise OSError(errno.EINVAL, "invalid path or argument") from None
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


def sanitize_usage_error(message):
    if message.startswith("unrecognized arguments:"):
        return "unrecognized arguments"
    if ": ignored explicit argument " in message:
        head = message.split(": ignored explicit argument ", 1)[0]
        if head.startswith("argument ") and head[len("argument "):] in KNOWN_FLAGS:
            return f"{head}: does not take an argument"
        return "invalid arguments"
    if ": not allowed with argument " in message:
        left, right = message.split(": not allowed with argument ", 1)
        if left.startswith("argument ") and left[len("argument "):] in KNOWN_FLAGS and right in KNOWN_FLAGS:
            return message
        return "invalid arguments"
    if message == "argument --score-report: expected one argument":
        return message
    return "invalid arguments"


class PrivateArgumentParser(argparse.ArgumentParser):
    """Keep argparse usage errors free of raw caller text and local paths."""

    def error(self, message):
        self.print_usage(sys.stderr)
        self.exit(2, f"{self.prog}: error: {sanitize_usage_error(message)}\n")


def format_os_error(exc, *, report_input=False):
    prefix = "unreadable report" if report_input else "io error"
    if isinstance(exc, FileNotFoundError):
        reason = "file not found"
    elif isinstance(exc, IsADirectoryError):
        reason = "path is a directory"
    elif isinstance(exc, PermissionError):
        reason = "permission denied"
    elif isinstance(exc, NotADirectoryError):
        reason = "invalid directory component"
    elif isinstance(exc, TimeoutError):
        reason = "operation timed out"
    elif isinstance(exc, BrokenPipeError):
        reason = "broken pipe"
    elif exc.errno == errno.ENAMETOOLONG:
        reason = "path too long"
    elif exc.errno == errno.EINVAL:
        reason = "invalid path or argument"
    else:
        reason = "read failed" if report_input else "input/output failed"
    return f"{prefix}: {reason}"


def format_error(exc, *, report_input=False):
    """Return a deterministic UTF-8 error string without paths or caller text."""
    if isinstance(exc, OSError):
        return format_os_error(exc, report_input=report_input)
    if isinstance(exc, UnicodeError):
        return "invalid UTF-8 encoding"
    if isinstance(exc, KeyError):
        return "missing required key"
    if isinstance(exc, csv.Error):
        return "malformed tabular input"
    # Even a short string can contain private input. Only emit fixed diagnostics
    # or the verified shape of the digest computed by check().
    msg = str(exc)
    if re.fullmatch(r"scorecard output SHA mismatch: [0-9a-f]{64}", msg):
        return msg
    if msg.startswith(("could not convert ", "invalid literal for ")):
        return "invalid numeric value"
    for prefix in ("SHA mismatch", "mixed line endings", "malformed manifest", "nonunique manifest",
                   "bad header", "ragged rows", "unsafe source", "Aggregate invariant failed"):
        if msg.startswith(prefix):
            return prefix
    return "audit check failed"


def main(argv=None):
    parser = PrivateArgumentParser(prog="scorecard_audit.py", description=__doc__, allow_abbrev=False)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--aggregate", action="store_true", help="replay only the pinned reference tables")
    group.add_argument("--synthetic-gates", action="store_true", help="run only the artificial challenges")
    group.add_argument("--score-report", metavar="JSON", help="score a JSON file, inline object, or - for stdin")
    group.add_argument("--check", action="store_true", help="verify full output SHA-256 and print a short receipt")
    args = parser.parse_args(argv)
    reading_report = False
    try:
        if args.score_report is not None:
            try:
                reading_report = True
                report = read_report(args.score_report)
                reading_report = False
                result = score_report(report)
            except (ValueError, RecursionError):
                reading_report = False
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
        sys.stderr.buffer.write(payload(dict(verdict="FAIL", release="HOLD",
                                             error=format_error(exc, report_input=reading_report))))
        return 2


if __name__ == "__main__":
    sys.exit(main())
