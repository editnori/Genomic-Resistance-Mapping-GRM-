"""CLI error privacy and stability tests on artificial inputs only."""

import csv
import errno
import io
import json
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
    import scorecard_audit as audit
    import synthetic_gates as gates
finally:
    sys.path.pop(0)


def run_cli(*args, data=None):
    return subprocess.run(
        [sys.executable, "-I", "-B", "-S", str(CLI), *args],
        input=data,
        cwd=HERE,
        capture_output=True,
        timeout=90,
    )


def run_main(argv, stdin_bytes=b""):
    out = io.BytesIO()
    err = io.BytesIO()
    stdin = io.BytesIO(stdin_bytes)

    class Stream:
        def __init__(self, buf):
            self.buffer = buf

        def write(self, text):
            self.buffer.write(text.encode("utf-8"))
            return len(text)

    with patch.object(sys, "stdout", Stream(out)), \
         patch.object(sys, "stderr", Stream(err)), \
         patch.object(sys, "stdin", Stream(stdin)):
        try:
            code = audit.main(argv)
        except SystemExit as exc:
            code = exc.code
    return code, out.getvalue(), err.getvalue()


class ScoreReportErrorPrivacy(unittest.TestCase):
    def test_unreadable_paths_and_raw_caller_text_do_not_leak(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            missing = root / "private_dir_marker" / "secret_missing_991.json"
            cases = [
                ("missing_abs_path", str(missing), "unreadable report: file not found",
                 [str(root), "private_dir_marker", "secret_missing_991.json"]),
                ("directory_path", str(root), "unreadable report: path is a directory",
                 [str(root), root.name]),
                ("empty_arg", "", "unreadable report: invalid path or argument", ["."]),
                ("raw_caller_text", "patient_token=SECRET_991 not json",
                 "unreadable report: file not found", ["patient_token", "SECRET_991"]),
                ("quoted_caller_text", '"raw_secret_scalar_77"',
                 None, ["raw_secret_scalar_77"]),
                ("long_raw_text", "SECRET_SEGMENT_" * 30,
                 None, ["SECRET_SEGMENT_"]),
            ]
            for label, arg, expected_error, forbidden in cases:
                with self.subTest(label=label):
                    proc = run_cli("--score-report", arg)
                    self.assertEqual(proc.returncode, 2)
                    self.assertEqual(proc.stdout, b"")
                    self.assertTrue(proc.stderr.endswith(b"\n"))
                    self.assertNotIn(b"\r", proc.stderr)
                    doc = json.loads(proc.stderr)
                    self.assertEqual((doc["verdict"], doc["release"]), ("FAIL", "HOLD"))
                    self.assertTrue(doc["error"].startswith("unreadable report: "))
                    if expected_error is not None:
                        self.assertEqual(doc["error"], expected_error)
                    for secret in forbidden:
                        self.assertNotIn(secret.encode("utf-8"), proc.stderr)

    def test_unreadable_file_edge_cases_in_process(self):
        code, out, err = run_main(["--score-report", "C:/secret_nul/\x00report.json"])
        self.assertEqual(code, 2)
        self.assertEqual(out, b"")
        doc = json.loads(err)
        self.assertEqual(doc, dict(verdict="FAIL", release="HOLD",
                                   error="unreadable report: invalid path or argument"))
        self.assertNotIn(b"secret_nul", err)

        code, out, err = run_main(["--score-report", "/abs/secret_surrogate/\udcff.json"])
        self.assertEqual(code, 2)
        self.assertEqual(out, b"")
        doc = json.loads(err)
        self.assertEqual((doc["verdict"], doc["release"]), ("FAIL", "HOLD"))
        self.assertTrue(doc["error"].startswith("unreadable report: "))
        self.assertNotIn(b"secret_surrogate", err)

        perm = PermissionError(errno.EACCES, "Permission denied", "/secret/private.json")
        with patch.object(Path, "read_bytes", side_effect=perm), \
             patch.object(Path, "is_dir", return_value=False):
            code, out, err = run_main(["--score-report", "/secret/private.json"])
        self.assertEqual(code, 2)
        self.assertEqual(out, b"")
        self.assertEqual(json.loads(err), dict(verdict="FAIL", release="HOLD",
                                               error="unreadable report: permission denied"))
        self.assertNotIn(b"private.json", err)

        io_err = OSError(errno.EIO, "Input/output error", "/dev/secret_tty")
        with patch.object(audit, "read_report", side_effect=io_err):
            code, out, err = run_main(["--score-report", "-"])
        self.assertEqual(code, 2)
        self.assertEqual(out, b"")
        self.assertEqual(json.loads(err), dict(verdict="FAIL", release="HOLD",
                                               error="unreadable report: read failed"))
        self.assertNotIn(b"secret_tty", err)

    def test_invalid_encodings_and_malformed_reports_fail_closed_without_leakage(self):
        payloads = [
            ("invalid_utf8", b"\xff\xfeSECRET_BYTES"),
            ("utf16_bom", b"\xff\xfe{\x00\"\x00k\x00\"\x00:\x001\x00}\x00"),
            ("latin1", b'{"secret":"caf\xe9"}'),
            ("lone_surrogate_escape", b'{"secret":"\\ud800"}'),
            ("non_json", b"SECRET_CALLER_TEXT_123"),
            ("nan_value", b'{"secret":NaN}'),
            ("deep_nesting", b"[" * 10000 + b"]" * 10000),
            ("oversized_int", b'{"secret":' + b"9" * 5000 + b"}"),
        ]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for label, raw in payloads:
                with self.subTest(source="file", label=label):
                    report_file = root / f"secret_{label}.json"
                    report_file.write_bytes(raw)
                    proc = run_cli("--score-report", str(report_file))
                    self.assertEqual(proc.returncode, 1)
                    self.assertEqual(proc.stderr, b"")
                    doc = json.loads(proc.stdout)
                    self.assertEqual(doc, dict(schema=audit.SCHEMA, mode="score-report",
                                               release="HOLD", verdict="FAIL",
                                               failures=["malformed_report"]))
                    self.assertNotIn(str(root).encode("utf-8"), proc.stdout)
                    self.assertNotIn(b"SECRET", proc.stdout)
                with self.subTest(source="stdin", label=label):
                    proc = run_cli("--score-report", "-", data=raw)
                    self.assertEqual(proc.returncode, 1)
                    self.assertEqual(proc.stderr, b"")
                    doc = json.loads(proc.stdout)
                    self.assertEqual(doc["failures"], ["malformed_report"])
                    self.assertNotIn(b"SECRET", proc.stdout)

        proc = run_cli("--score-report", '{"SECRET_INLINE": bad}')
        self.assertEqual(proc.returncode, 1)
        self.assertEqual(proc.stderr, b"")
        self.assertEqual(json.loads(proc.stdout)["failures"], ["malformed_report"])
        self.assertNotIn(b"SECRET_INLINE", proc.stdout)

        code, out, err = run_main(["--score-report", '{"SECRET_SURROGATE":"\udcff"}'])
        self.assertEqual(code, 1)
        self.assertEqual(err, b"")
        self.assertEqual(json.loads(out)["failures"], ["malformed_report"])
        self.assertNotIn(b"SECRET_SURROGATE", out)


class UsageErrorPrivacy(unittest.TestCase):
    def test_usage_errors_redact_caller_arguments_and_paths(self):
        cases = [
            ("unknown_flag", ["--unknown-flag=C:/fixture/secret_user/token"],
             b"scorecard_audit.py: error: unrecognized arguments", [b"secret_user", b"unknown-flag"]),
            ("extra_positional", ["C:/fixture/secret_user/report.json"],
             b"scorecard_audit.py: error: unrecognized arguments", [b"secret_user", b"report.json"]),
            ("double_dash_positional", ["--", "/abs/secret_dir/report.json"],
             b"scorecard_audit.py: error: unrecognized arguments", [b"secret_dir", b"report.json"]),
            ("explicit_bool_arg", ["--aggregate=C:/fixture/secret_user/token"],
             b"scorecard_audit.py: error: argument --aggregate: does not take an argument",
             [b"secret_user", b"token"]),
            ("explicit_check_arg", ["--check=raw_caller_secret"],
             b"scorecard_audit.py: error: argument --check: does not take an argument",
             [b"raw_caller_secret"]),
            ("explicit_help_arg", ["--help=C:/fixture/secret_user/token"],
             b"scorecard_audit.py: error: argument -h/--help: does not take an argument",
             [b"secret_user", b"token"]),
            ("mutually_exclusive", ["--aggregate", "--synthetic-gates"],
             b"argument --synthetic-gates: not allowed with argument --aggregate", []),
            ("missing_report_value", ["--score-report"],
             b"argument --score-report: expected one argument", []),
        ]
        for label, args, expected_fragment, forbidden in cases:
            with self.subTest(label=label):
                proc = run_cli(*args)
                self.assertEqual(proc.returncode, 2)
                self.assertEqual(proc.stdout, b"")
                self.assertIn(b"usage: scorecard_audit.py", proc.stderr)
                self.assertIn(expected_fragment, proc.stderr)
                for secret in forbidden:
                    self.assertNotIn(secret, proc.stderr)

    def test_argv0_path_does_not_leak_in_usage(self):
        with patch.object(sys, "argv", ["C:/fixture/secret_user/bin/scorecard_audit.py"]):
            code, out, err = run_main(["--unknown=secret"])
        self.assertEqual(code, 2)
        self.assertEqual(out, b"")
        self.assertIn(b"usage: scorecard_audit.py", err)
        self.assertNotIn(b"secret_user", err)
        self.assertNotIn(b"secret", err)


class AuditAndIOErrorPrivacy(unittest.TestCase):
    def test_missing_reference_io_error_hides_absolute_local_path(self):
        fake_root = Path("C:/fixture/secret_user/nonexistent_checkout/reference")
        with patch.object(aggregate, "ROOT", fake_root):
            code, out, err = run_main(["--aggregate"])
        self.assertEqual(code, 2)
        self.assertEqual(out, b"")
        self.assertEqual(json.loads(err), dict(verdict="FAIL", release="HOLD",
                                               error="io error: file not found"))
        self.assertNotIn(b"secret_user", err)
        self.assertNotIn(b"nonexistent_checkout", err)

    def test_encoding_key_csv_and_unsafe_value_errors_are_sanitized(self):
        cases = [
            ("unicode_decode", UnicodeDecodeError("utf-8", b"\xff", 0, 1, "invalid start byte"),
             "invalid UTF-8 encoding", [b"0xff"]),
            ("surrogate_value", ValueError("bad \udcff secret"),
             "audit check failed", [b"secret"]),
            ("plain_text", ValueError("private_token=secret"),
             "audit check failed", [b"secret"]),
            ("relative_name", ValueError("failed at secret/file.tsv"),
             "audit check failed", [b"secret"]),
            ("forged_digest", ValueError("scorecard output SHA mismatch: secret"),
             "audit check failed", [b"secret"]),
            ("key_error", KeyError("secret_column_or_path"),
             "missing required key", [b"secret_column_or_path"]),
            ("csv_error", csv.Error("secret raw csv line"),
             "malformed tabular input", [b"secret raw"]),
            ("float_parse", ValueError("could not convert string to float: 'secret_cell'"),
             "invalid numeric value", [b"secret_cell"]),
            ("windows_abs_path", ValueError("failed at C:\\fixture\\secret_user\\file.tsv"),
             "audit check failed", [b"secret_user"]),
            ("posix_abs_path", ValueError("failed at /fixture/secret_user/file.tsv"),
             "audit check failed", [b"secret_user"]),
            ("unc_path", ValueError("failed at \\\\fileserver\\secret_share\\file.tsv"),
             "audit check failed", [b"secret_share"]),
            ("file_uri", ValueError("failed at file:///fixture/secret_user/file.tsv"),
             "audit check failed", [b"secret_user"]),
        ]
        for label, exc, expected, forbidden in cases:
            with self.subTest(label=label), patch.object(audit, "calculate", side_effect=exc):
                code, out, err = run_main(["--aggregate"])
                self.assertEqual(code, 2)
                self.assertEqual(out, b"")
                doc = json.loads(err)
                self.assertEqual(doc, dict(verdict="FAIL", release="HOLD", error=expected))
                for secret in forbidden:
                    self.assertNotIn(secret, err)

    def test_stable_audit_and_pin_errors_are_preserved(self):
        altered = dict(verdict="PASS", release="HOLD")
        with patch.object(audit, "calculate", return_value=altered):
            code, out, err = run_main(["--check"])
        self.assertEqual(code, 2)
        self.assertEqual(out, b"")
        doc = json.loads(err)
        self.assertEqual((doc["verdict"], doc["release"]), ("FAIL", "HOLD"))
        self.assertTrue(doc["error"].startswith("scorecard output SHA mismatch: "))
        self.assertEqual(len(doc["error"].split(": ", 1)[1]), 64)

        for msg, expected in (("SHA mismatch for private/file.tsv", "SHA mismatch"),
                              ("Aggregate invariant failed at private/coverage", "Aggregate invariant failed"),
                              ("mixed line endings in private/file.tsv", "mixed line endings")):
            with self.subTest(msg=msg), patch.object(audit, "calculate", side_effect=ValueError(msg)):
                code, out, err = run_main(["--aggregate"])
                self.assertEqual(code, 2)
                self.assertEqual(out, b"")
                self.assertEqual(json.loads(err), dict(verdict="FAIL", release="HOLD", error=expected))

    def test_valid_receipt_and_bom_report_still_pass_with_hold(self):
        proc = run_cli("--check")
        self.assertEqual(proc.returncode, 0)
        self.assertEqual(proc.stderr, b"")
        receipt = json.loads(proc.stdout)
        self.assertEqual((receipt["verdict"], receipt["release"]), ("PASS", "HOLD"))
        self.assertEqual(receipt["sha256"], audit.EXPECTED_SHA256)

        positive = gates.honest_report(gates.fixed_challenges())
        with tempfile.TemporaryDirectory() as directory:
            bom_path = Path(directory) / "bom_positive.json"
            bom_path.write_bytes(b"\xef\xbb\xbf" + audit.canonical(positive))
            from_file = run_cli("--score-report", str(bom_path))
        from_stdin = run_cli("--score-report", "-", data=audit.canonical(positive))
        from_inline = run_cli("--score-report", audit.canonical(positive).decode("utf-8"))
        self.assertEqual(from_file.returncode, 0)
        self.assertEqual(from_file.stderr, b"")
        self.assertEqual(from_file.stdout, from_stdin.stdout)
        self.assertEqual(from_file.stdout, from_inline.stdout)
        scored = json.loads(from_file.stdout)
        self.assertEqual((scored["verdict"], scored["release"]), ("PASS", "HOLD"))


if __name__ == "__main__":
    unittest.main()
