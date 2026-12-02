"""Scores the files grm's MIC writer wrote on a SYNTHETIC cohort, kept in tests/mic_aft/writer.

The cohort is made up: 150 genomes in 30 lineages, 135 with an MIC, in the
made-up dataset fixture__drug_a. src/analysis.rs writes the same files again
in `the_committed_mic_writer_files_hold_every_key_path_the_writer_writes` and
fails when a key path differs, so a key the writer renames, adds or drops in
these 3 results fails a test on the day it changes, here or there. A key none of
them holds, such as one of the 6 per-arm `*_unavailable` keys written only when
an arm cannot fit, fails no test."""

import contextlib
import io
import json
import os
import pathlib
import tempfile
import unittest

try:
    from tests.mic_aft import common
except ModuleNotFoundError:
    import common

score = common.SCORE
WRITER = common.ROOT / "tests" / "mic_aft" / "writer"
LINEAGE_42 = pathlib.Path("results/lineage/fixture__drug_a.lineage-s42.mic.json")


def run(root):
    """score.main on a writer folder: (code, checks, scores_or_None, folds_or_None)."""
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "out")
        args = [str(root / "expect.tsv"), str(root / "results"), str(root / "release"), out]
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            code = score.main(args)
        tables = []
        for name in ("checks.tsv", "scores.tsv", "folds.tsv"):
            path = os.path.join(out, name)
            tables.append(common.read_tsv(path) if os.path.exists(path) else None)
        return code, tables[0][1], tables[1], tables[2]


def copy_tree(src, dst):
    """Copy every file under `src` to the same place under `dst`."""
    for path in sorted(src.rglob("*")):
        if path.is_file():
            target = dst / path.relative_to(src)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(path.read_bytes())


def renamed(obj, path, new):
    """`obj` with the key at `path` renamed to `new`, in its place."""
    if len(path) == 1:
        return {(new if k == path[0] else k): v for k, v in obj.items()}
    return {k: (renamed(v, path[1:], new) if k == path[0] else v) for k, v in obj.items()}


class WriterFilesScore(unittest.TestCase):
    def test_writer_files_pass_every_check_and_blank_the_fold_of_9_genomes(self):
        code, checks, scores, folds = run(WRITER)
        self.assertEqual(code, 0)
        self.assertEqual(
            [(r["plan"], r["fingerprint"], r["plan_and_arms"], r["program_check"], r["ok"]) for r in checks],
            [
                ("lineage-s42", "equal", "ok", "ok", "yes"),
                ("lineage-s43", "seed 43, cohort as at 42", "ok", "ok", "yes"),
                ("study-whole", "equal", "ok", "ok", "yes"),
            ],
        )
        self.assertEqual(len(scores[1]), 3 * len(score.ARMS))
        # The fold file's last test fold holds genomes 140 to 149, 9 with an
        # MIC: each arm's row gives its count and blanks every figure over it.
        _, rows = folds
        small = [r for r in rows if r["plan"] == "study-whole" and r["fold"] == "4"]
        self.assertEqual(sorted(r["arm"] for r in small), sorted(score.ARMS))
        for r in small:
            self.assertEqual(
                (r["test_mic"], r["ea_all_count"], r["ea_all"], r["interval_nll"]), ("9", "", "", ""), r["arm"]
            )
        # The other 4 folds hold 28 or 35 genomes with an MIC and give their figures.
        big = [r for r in rows if r["plan"] == "study-whole" and r["fold"] != "4" and r["arm"] == "aft"]
        self.assertEqual([(r["fold"], r["test_mic"]) for r in big], [("0", "35"), ("1", "28"), ("2", "35"), ("3", "28")])
        for r in big:
            self.assertTrue(r["ea_all"] and r["interval_nll"], r["fold"])

    def test_a_renamed_written_key_fails_its_check(self):
        # The first renames a top-level key, the second puts back the name the
        # version digest had before it was a digest.
        for path, new, column in (
            (("n_exact",), "exact_n", "format"),
            (("program_inputs", "catalog_version_sha256"), "catalog_version", "program_check"),
        ):
            with tempfile.TemporaryDirectory() as tmp:
                root = pathlib.Path(tmp) / "writer"
                copy_tree(WRITER, root)
                file = root / LINEAGE_42
                doc = json.loads(file.read_text(encoding="utf-8"))
                self.assertIn(path[-1], doc if len(path) == 1 else doc[path[0]])
                file.write_text(json.dumps(renamed(doc, path, new)), encoding="utf-8")
                code, checks, scores, folds = run(root)
            self.assertEqual(code, 1, path)
            self.assertEqual((checks[0][column], checks[0]["ok"]), ("differs", "no"), path)
            self.assertEqual((scores, folds), (None, None), path)


if __name__ == "__main__":
    unittest.main()
