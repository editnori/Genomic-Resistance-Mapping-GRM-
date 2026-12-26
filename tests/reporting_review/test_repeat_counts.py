import io
import json
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/reporting-review"))
from repeat_counts import summarize_repeats


HEADER = "multiplicity,pair_count,conflicting_pair_count\n"


def table(rows):
    return io.StringIO(HEADER + rows)


class RepeatCountsTest(unittest.TestCase):
    def test_bounds(self):
        result = summarize_repeats(9, 2, 15)
        self.assertEqual(json.loads(json.dumps(result, allow_nan=False)), {
            "pairs": 9, "conflicts": 2, "record_ceiling": 15,
            "all_pair_rate": 2 / 9,
            "repeated_pairs_min": 2, "repeated_pairs_max": 6,
            "repeated_pairs": None, "retained_records": None,
            "repeat_conflict_rate": None,
            "repeat_conflict_rate_min": 2 / 6, "repeat_conflict_rate_max": 1,
        })
        self.assertEqual(summarize_repeats(9, 2, 100)["repeated_pairs_max"], 9)

    def test_forced_rate_without_table(self):
        result = summarize_repeats(9, 2, 11)
        self.assertEqual(result["repeat_conflict_rate"], 1)
        self.assertIsNone(result["repeated_pairs"])
        self.assertIsNone(result["retained_records"])

    def test_same_total_different_denominators(self):
        for rows, denominator in [("1,4,0\n2,3,1\n4,2,1", 5), ("2,9,2\n", 9)]:
            with self.subTest(rows=rows):
                result = summarize_repeats(9, 2, 20, table(rows))
                self.assertEqual(result["retained_records"], 18)
                for suffix in ("", "_min", "_max"):
                    self.assertEqual(result["repeated_pairs" + suffix], denominator)
                    self.assertEqual(result["repeat_conflict_rate" + suffix], 2 / denominator)

    def test_no_repeats(self):
        for ceiling, source in [(3, None), (6, table("1,3,0\n"))]:
            result = summarize_repeats(3, 0, ceiling, source)
            self.assertEqual(result["repeated_pairs_max"], 0)
            for suffix in ("", "_min", "_max"):
                self.assertIsNone(result["repeat_conflict_rate" + suffix])

    def test_zero_conflicts(self):
        result = summarize_repeats(3, 0, 6)
        self.assertIsNone(result["repeat_conflict_rate"])
        self.assertEqual(result["repeat_conflict_rate_min"], 0)
        self.assertEqual(result["repeat_conflict_rate_max"], 0)
        result = summarize_repeats(3, 0, 6, [HEADER.rstrip(), "2,3,0\r\n"])
        self.assertEqual(result["repeat_conflict_rate"], 0)
        self.assertEqual(result["repeated_pairs"], 3)

    def test_bad_totals(self):
        for values in [(0, 0, 0), (-1, 0, 0), (3, -1, 4), (3, 4, 8),
                       (3, 0, 2), (3, 2, 4), (True, 0, 2), (3, 1.0, 4), (3, 1, "4")]:
            with self.subTest(values=values), self.assertRaises(ValueError):
                summarize_repeats(*values)

    def test_bad_source_or_header(self):
        for source in [[], 42, [HEADER], [HEADER.encode()], [HEADER, None],
                       ["private", "2,3,1"], [HEADER.rstrip() + ",extra", "2,3,1"]]:
            with self.subTest(source=source), self.assertRaises(ValueError) as error:
                summarize_repeats(3, 1, 6, source)
            self.assertNotIn("private", str(error.exception))

    def test_bad_rows(self):
        for rows in [
            "\n", "2,3", "2,3,1,", "2,3,1\n\n", "02,3,1", "2, 3,1",
            '2,"3",1', "2,٣,1", "2,+3,1", "2,3,-1", "2,3,1\nprivate",
            "0,1,0\n2,2,1", "1,0,0\n2,3,1", "1,3,1", "2,1,0\n2,2,1",
            "2,2,1\n1,1,0", "2,2,1", "2,4,1", "2,3,0", "2,3,2", "3,3,1",
        ]:
            with self.subTest(rows=rows), self.assertRaises(ValueError) as error:
                summarize_repeats(3, 1, 6, table(rows))
            self.assertNotIn("private", str(error.exception))
        with self.assertRaises(ValueError):
            summarize_repeats(3, 2, 6, table("1,2,0\n2,1,2"))

    def test_digit_limit(self):
        for digits in (19, 20):
            count = 10 ** (digits - 1)
            source = table(f"{count},1,1")
            if digits == 19:
                result = summarize_repeats(1, 1, count, source)
                self.assertEqual(result["retained_records"], count)
            else:
                with self.assertRaises(ValueError):
                    summarize_repeats(1, 1, count, source)


if __name__ == "__main__":
    unittest.main()
