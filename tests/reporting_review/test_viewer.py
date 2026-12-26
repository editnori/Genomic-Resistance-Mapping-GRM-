"""Synthetic checks for the standalone HTML review."""

from html.parser import HTMLParser
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve()
SOURCE = HERE.parents[2] / "scripts" / "reporting-review"
sys.path.insert(0, str(SOURCE))
from repeat_counts import summarize_repeats
from report import render_text
from viewer import render_html


def fixture(flags=2, ceiling=19, rows=None):
    histogram = None
    if rows is not None:
        histogram = ["multiplicity,pair_count,conflicting_pair_count", *rows]
    release = dict(revision=37, reports=12, scored=10, passed=1, failed=6,
                   undecided=3, nominal=4, pairs=12, conflicts=flags,
                   record_ceiling=ceiling)
    return dict(schema_version=1, release=release,
                repeats=summarize_repeats(12, flags, ceiling, histogram))


class Document(HTMLParser):
    def __init__(self, source):
        super().__init__()
        self.tags = []
        self.attributes = set()
        self.words = []
        self.feed(source)
        self.close()
        self.text = " ".join(" ".join(self.words).split())

    def handle_starttag(self, tag, attrs):
        self.tags.append(tag)
        self.attributes.update(key for key, value in attrs)

    def handle_data(self, data):
        self.words.append(data)


class ViewerTests(unittest.TestCase):
    def test_structure_and_offline(self):
        html = render_html(fixture())
        doc = Document(html)
        self.assertEqual(doc.tags.count("h1"), 1)
        self.assertEqual(doc.tags.count("summary"), 2)
        for tag in ("main", "figure", "dl", "details"):
            self.assertIn(tag, doc.tags)
        self.assertFalse({"script", "link", "iframe", "img"} & set(doc.tags))
        self.assertFalse({"src", "href", "srcset"} & doc.attributes)
        self.assertNotRegex(html.lower(), r"https?:|url\s*\(|@import")
        for value in ("default-src 'none'", "@media print", "viewport"):
            self.assertIn(value, html)

    def test_outcomes_and_point_estimates(self):
        doc = Document(render_html(fixture()))
        for phrase in ("Revision 37", "10 of 12 reports", "Met both 1 10.00%",
                       "Missed at least one 6 60.00%", "Undecided 3 30.00%",
                       "Point estimates alone met both limits in 4 reports",
                       "cannot confirm a pass", "95% intervals"):
            self.assertIn(phrase, doc.text)

    def test_missing_and_zero_breakdowns(self):
        payload = fixture()
        self.assertIn("breakdown of interval misses is unavailable", render_html(payload))
        payload["release"].update(missed_both=2, missed_vme_only=0, missed_me_only=4)
        self.assertIn("both 2, VME only 0, ME only 4", render_html(payload))
        payload["release"]["missed_both"] = "<script>"
        with self.assertRaises(ValueError):
            render_html(payload)

    def test_rounded_rates_preserve_nonzero_and_incomplete_counts(self):
        for flags, expected in ((1, "<0.01%"), (39998, ">99.99%")):
            payload = fixture()
            payload["release"].update(pairs=40000, conflicts=flags, record_ceiling=80000)
            payload["repeats"] = summarize_repeats(40000, flags, 80000)
            self.assertIn(expected, render_text(payload))
            self.assertIn(expected, Document(render_html(payload)).text)

    def test_bounds(self):
        doc = Document(render_html(fixture()))
        for phrase in ("2 of 12 pairs", "16.67%", "2 to 7", "28.57% to 100.00%",
                       "min(12, 19 − 12) = 7", "2 ÷ 7", "2 ÷ 2",
                       "does not establish a lab error"):
            self.assertIn(phrase, doc.text)

    def test_verified_histogram(self):
        doc = Document(render_html(fixture(rows=["1,9,0", "2,2,1", "3,1,1"])))
        for phrase in ("3 repeated pairs", "16 retained records", "16.67%",
                       "supplied histogram", "2 ÷ 3 = 66.67%", "ceiling of 19"):
            self.assertIn(phrase, doc.text)
        self.assertNotIn("conditional bounds", doc.text)

    def test_zero_denominators(self):
        for rows in (None, ["1,12,0"]):
            payload = fixture(0, 12, rows)
            payload["release"].update(reports=0, scored=0, passed=0, failed=0,
                                      undecided=0, nominal=0)
            doc = Document(render_html(payload))
            self.assertIn("No scored reports", doc.text)
            self.assertIn("repeat rate is undefined", doc.text)
            self.assertNotIn("÷ 0", doc.text)
            self.assertIn("repeat rate is undefined", render_text(payload))

    def test_possible_zero_and_fixed_bounds(self):
        self.assertIn("only when at least one pair repeats", render_text(fixture(0)))
        doc = Document(render_html(fixture(0)))
        self.assertIn("0 to 7", doc.text)
        self.assertIn("0 ÷ 1 = 0.00%", doc.text)
        self.assertIn("only when at least one pair repeats", doc.text)
        doc = Document(render_html(fixture(2, 14)))
        self.assertIn("No histogram was supplied", doc.text)
        self.assertIn("100.00%", doc.text)

    def test_missing_all_pair_rate(self):
        payload = fixture()
        payload["repeats"]["all_pair_rate"] = None
        doc = Document(render_html(payload))
        self.assertIn("Across all pairs Undefined", doc.text)

    def test_input_cannot_insert_markup(self):
        for section, key in (("release", "revision"), ("release", "passed"),
                             ("repeats", "all_pair_rate"), ("repeats", "repeated_pairs_min")):
            payload = fixture()
            payload[section][key] = "</style><script>alert(1)</script>"
            with self.assertRaises(ValueError):
                render_html(payload)


if __name__ == "__main__":
    unittest.main()
