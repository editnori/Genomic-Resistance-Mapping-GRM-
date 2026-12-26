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

    def test_invalid_counts(self):
        for name, keys, value in (
            ("summary", "revision", 13),
            ("path", "revision", 14.0),
            ("uncertainty", "datasets", 273),
            ("summary", "best n_both", "268"),
            ("summary", "error_bars_best_learner lineage both", 5),
            ("uncertainty", "error_bars rows best:lineage shown_to_meet_both", False),
            ("uncertainty", "error_bars rows best:lineage not_decided", 30),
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
                with self.assertRaises(ValueError):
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
