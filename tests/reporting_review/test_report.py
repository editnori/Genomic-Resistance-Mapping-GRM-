"""Run the isolated command against the packaged release from outside the repository."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/reporting-review/report.py"


class ReportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.histogram = self.directory / "hidden-marker.csv"

    def invoke(self, *args):
        result = subprocess.run([sys.executable, "-I", "-B", str(SCRIPT), *args],
                                cwd=self.directory, capture_output=True, encoding="utf-8")
        for stream in (result.stdout, result.stderr):
            self.assertNotIn("hidden-marker", stream)
            self.assertNotIn("Traceback", stream)
            self.assertNotIn(str(self.directory), stream)
        return result

    def success(self, *args):
        result = self.invoke(*args)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, "")
        return result.stdout

    def rejected(self, *args):
        result = self.invoke(*args)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertTrue(result.stderr)

    def check_formats(self, *args):
        payload = json.loads(self.success("--format", "json", *args))
        self.assertEqual(set(payload), {"schema_version", "release", "repeats"})
        self.assertIs(type(payload["schema_version"]), int)
        self.assertEqual(payload["schema_version"], 1)
        self.assertEqual(payload["release"], dict(
            revision=14, reports=274, scored=268, nominal=6, passed=0, failed=239,
            undecided=29, without_lineage=6, missed_both=144,
            missed_vme_only=89, missed_me_only=6,
            pairs=1063628, conflicts=3823, record_ceiling=1232660))
        text = self.success(*args)
        for phrase in ("268 of 274", "6 reports met", "0 confirmed passes", "239 failed",
                       "29 undecided", "0.36%", "same population", "independent retests"):
            self.assertIn(phrase, text)
        html = self.success("--format", "html", *args)
        self.assertIn("default-src 'none'", html)
        self.assertNotRegex(html.lower(), r"<(script|form|input|iframe|link|img)|https?:|url\s*\(|@import|\son\w+=")
        self.assertIn("268 of 274", html)
        self.assertIn("0.36%", html)
        for output in (text, html):
            self.assertIn("Reports without a lineage result: 6", output)
            self.assertIn("both 144, VME only 89, ME only 6", output)
            self.assertIn("The other limit may be met or undecided", output)
        return payload["repeats"], text, html

    def test_default(self):
        counts, text, html = self.check_formats()
        self.assertEqual(self.success("--format", "text"), text)
        self.assertEqual(counts["all_pair_rate"], 3823 / 1063628)
        self.assertEqual(counts["repeat_conflict_rate_min"], 3823 / 169032)
        self.assertEqual(counts["repeat_conflict_rate_max"], 1)
        for field in ("repeated_pairs", "retained_records", "repeat_conflict_rate"):
            self.assertIsNone(counts[field])
        for output in (text, html):
            self.assertIn("conditional bounds", output)
            self.assertIn("2.26% to 100.00%", output)

    def test_guide_example_all_formats(self):
        guide = (ROOT / "docs/reporting-review.md").read_text(encoding="utf-8")
        csv = guide.split("```csv\n", 1)[1].split("```", 1)[0]
        self.histogram.write_bytes(csv.replace("\n", "\r\n").encode("ascii"))
        counts, text, html = self.check_formats("--histogram", self.histogram.name)
        self.assertEqual(counts["retained_records"], 1073628)
        self.assertEqual(counts["repeated_pairs"], 10000)
        for suffix in ("", "_min", "_max"):
            self.assertEqual(counts["repeat_conflict_rate" + suffix], 3823 / 10000)
        for output in (text, html):
            self.assertIn("38.23%", output)
            self.assertNotIn("conditional bounds", output)

    def test_redirected_html_is_utf8(self):
        self.histogram.write_bytes(
            b"multiplicity,pair_count,conflicting_pair_count\n1,1053628,0\n2,10000,3823\n")
        launch = ("import runpy, sys; sys.stdout.reconfigure(encoding='cp1252'); "
                  "runpy.run_path(sys.argv.pop(1), run_name='__main__')")
        for extra in ((), ("--histogram", self.histogram.name)):
            with self.subTest(extra=extra):
                args = ("--format", "html", *extra)
                result = subprocess.run(
                    [sys.executable, "-I", "-B", "-c", launch, str(SCRIPT), *args],
                    cwd=self.directory, capture_output=True, check=True)
                self.assertEqual(result.stderr, b"")
                self.assertEqual(result.stdout.decode("utf-8"), self.success(*args))

    def test_invalid_inputs(self):
        self.rejected("--format", "hidden-marker")
        args = ("--histogram", self.histogram.name)
        self.rejected(*args)
        for content in (b"hidden-marker", b"hidden-marker\xff",
                        b"multiplicity,pair_count,conflicting_pair_count\n2,1,1\n"):
            self.histogram.write_bytes(content)
            for mode in ("text", "json", "html"):
                self.rejected("--format", mode, *args)


if __name__ == "__main__":
    unittest.main()
