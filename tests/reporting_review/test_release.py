import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'reporting-review'))
from release import read_release

DIRECTORY = Path("reference/release-summary/rev14-274-20261112")


class ReleaseTests(unittest.TestCase):
    def test_published(self):
        actual = read_release(ROOT)
        self.assertEqual(actual, dict(revision=14, reports=274, scored=268,
                                      passed=0, failed=239, undecided=29, nominal=6,
                                      without_lineage=6, missed_both=144,
                                      missed_vme_only=89, missed_me_only=6,
                                      pairs=1063628, conflicts=3823, record_ceiling=1232660))
        self.assertTrue(all(type(value) is int for value in actual.values()))

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.directory = self.root / DIRECTORY
        self.directory.mkdir(parents=True)
        for name in ("summary.json", "uncertainty.json", "path.json"):
            (self.directory / name).write_bytes((ROOT / DIRECTORY / name).read_bytes())

    def test_disagreeing_report_totals(self):
        for file in self.directory.glob("*.json"):
            data = json.loads(file.read_bytes())
            data["datasets"] += 1
            file.write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaises(ValueError):
            read_release(self.root)

    def test_species_coverage(self):
        file = self.directory / "summary.json"
        original = file.read_bytes()
        for case in ("reports", "scored", "impossible", "missing", "malformed"):
            with self.subTest(case=case):
                data = json.loads(original)
                rows = data["per_species"]
                if case == "reports":
                    rows[0]["datasets"] += 1
                elif case == "scored":
                    rows[0]["with_lineage"] -= 1
                elif case == "impossible":
                    # Preserve both sums but overstate coverage in a full row.
                    rows[0]["with_lineage"] += 1
                    rows[1]["with_lineage"] -= 1
                elif case == "missing":
                    del rows[0]["datasets"]
                else:
                    data["per_species"] = None
                file.write_text(json.dumps(data), encoding="utf-8")
                with self.assertRaises(ValueError):
                    read_release(self.root)

    def test_portable_excerpts(self):
        expected = read_release(self.root)
        for name, keys in (
            ("summary", ("best", "error_bars_best_learner")),
            ("uncertainty", ("error_bars",)),
            ("path", ("funnel", "checks")),
        ):
            file = self.directory / (name + ".json")
            data = json.loads(file.read_bytes())
            excerpt = {k: data[k] for k in ("revision", "datasets", *keys)}
            file.write_text(json.dumps(excerpt), encoding="utf-8")
        self.assertEqual(read_release(self.root), expected)

    def test_small_lineage_excerpt(self):
        point = {"n": 8, "both": 1, "vme_le_1.5": 3, "me_le_3": 4}
        summary = dict(best=dict(n_both=8), error_bars_best_learner=dict(lineage=point))
        row = dict(n=8, point_meets_both=1, point_meets_vme=3, point_meets_me=4,
                   shown_to_meet_both=1, shown_to_miss_one=5, not_decided=2,
                   shown_to_miss_vme=4, shown_to_miss_me=3)
        bars = dict(vme_bar=0.015, me_bar=0.03, rows={"best:lineage": row})
        path = json.loads((self.directory / "path.json").read_bytes())
        for name, data in (("summary", summary), ("uncertainty", dict(error_bars=bars)),
                           ("path", dict(funnel=path["funnel"], checks=path["checks"]))):
            data.update(revision=14, datasets=9)
            (self.directory / (name + ".json")).write_text(json.dumps(data), encoding="utf-8")
        result = read_release(self.root)
        self.assertEqual((result["missed_both"], result["missed_vme_only"],
                          result["missed_me_only"]), (2, 2, 1))
        self.assertEqual((result["without_lineage"], result["undecided"]), (1, 2))

    def test_invalid_counts(self):
        for name, keys, value in (
            ("summary", "revision", 13),
            ("summary", "no_lineage", []),
            ("summary", "species", 23.0),
            ("path", "species_rows", 22),
            ("path", "species datasets_with_report", 273),
            ("uncertainty", "species", 24),
            ("uncertainty", "medians best:lineage n", 267),
            ("path", "revision", 14.0),
            ("uncertainty", "datasets", 273),
            ("summary", "best n_both", "268"),
            ("summary", "error_bars_best_learner lineage both", 5),
            ("uncertainty", "error_bars rows best:lineage shown_to_meet_both", False),
            ("uncertainty", "error_bars rows best:lineage not_decided", 30),
            ("uncertainty", "error_bars rows best:lineage shown_to_miss_vme", 240),
            ("uncertainty", "error_bars rows best:lineage shown_to_miss_me", 5),
            ("uncertainty", "error_bars rows best:lineage shown_to_miss_me", "hidden-marker"),
            ("uncertainty", "error_bars rows best:lineage point_meets_both", None),
            ("path", "checks pairs sum_of_five_kinds", 0),
            ("path", "funnel pair_kinds conflict", 3822),
            ("path", "funnel records_no_call_no_mic", -1),
            ("path", "funnel records", 100),
        ):
            with self.subTest(field=keys):
                file = self.directory / (name + ".json")
                original = file.read_bytes()
                data = obj = json.loads(original)
                *parents, field = keys.split()
                for key in parents:
                    obj = obj[key]
                obj[field] = value
                file.write_text(json.dumps(data), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "^invalid or inconsistent release aggregates$"):
                    read_release(self.root)
                file.write_bytes(original)

    def test_joint_misses(self):
        summary = self.directory / "summary.json"
        uncertainty = self.directory / "uncertainty.json"
        data = json.loads(summary.read_bytes())
        counts = json.loads(uncertainty.read_bytes())
        point = data["error_bars_best_learner"]["lineage"]
        row = counts["error_bars"]["rows"]["best:lineage"]
        point["vme_le_1.5"] = row["point_meets_vme"] = 35
        # Exactly 144 reports must miss both limits. At 95 hits, 144 can.
        for hits in (118, 96, 95):
            with self.subTest(hits=hits):
                point["me_le_3"] = row["point_meets_me"] = hits
                summary.write_text(json.dumps(data), encoding="utf-8")
                uncertainty.write_text(json.dumps(counts), encoding="utf-8")
                if hits == 95:
                    self.assertEqual(read_release(self.root)["scored"], 268)
                else:
                    with self.assertRaises(ValueError):
                        read_release(self.root)

    def test_pair_record_minimum(self):
        file = self.directory / "path.json"
        data = json.loads(file.read_bytes())
        funnel = data["funnel"]
        funnel["records"] -= 1232660 - (1063628 + 3823)
        file.write_text(json.dumps(data), encoding="utf-8")
        self.assertEqual(read_release(self.root)["record_ceiling"], 1067451)
        funnel["records"] -= 1
        file.write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaises(ValueError):
            read_release(self.root)
        funnel["pairs"] = 0
        funnel["pair_kinds"] = dict.fromkeys(funnel["pair_kinds"], 0)
        data["checks"]["pairs"].update(pairs=0, sum_of_five_kinds=0)
        file.write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaises(ValueError):
            read_release(self.root)

    def test_bad_input(self):
        file = self.directory / "path.json"
        original = file.read_bytes()
        file.unlink()
        for content in (None, b'[]', b'private', b'\xff',
                        b'{"extra":{"x":1,"x":1},' + original[1:],
                        b'{"extra":NaN,' + original[1:]):
            if content is not None:
                file.write_bytes(content)
            with self.assertRaises(ValueError) as error:
                read_release(self.root)
            self.assertNotIn(str(self.root), str(error.exception))
            self.assertNotIn("private", str(error.exception))

    def test_derived_ceiling(self):
        file = self.directory / "path.json"
        data = json.loads(file.read_bytes())
        data["funnel"]["records"] += 1
        file.write_text(json.dumps(data), encoding="utf-8")
        self.assertEqual(read_release(self.root)["record_ceiling"], 1232661)


if __name__ == "__main__":
    unittest.main()
