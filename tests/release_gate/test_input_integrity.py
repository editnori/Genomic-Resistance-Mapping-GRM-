"""Verify pinned-file line endings, path guards, and manifest/TSV parsing on tiny temp fixtures."""

import csv
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "scripts" / "release-gate"
sys.path.insert(0, str(SCRIPTS))
try:
    import aggregate_audit as aggregate
finally:
    sys.path.pop(0)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


class InputIntegrityFixtures(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name).resolve()

    def tearDown(self):
        self._tmp.cleanup()

    def write(self, rel, data):
        path = self.root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return path

    def run_rows(self, stem, *, pin=None, manifests=None):
        replay = aggregate.AggregateAudit()
        with patch.object(aggregate, "ROOT", self.root), \
                patch.object(aggregate, "PIN", pin if pin is not None else {}), \
                patch.object(aggregate, "MANIFEST_PIN", manifests if manifests is not None else {}):
            return replay.rows(stem), replay

    def run_manifest(self, origin, manifest_bytes):
        self.write(origin, manifest_bytes)
        replay = aggregate.AggregateAudit()
        with patch.object(aggregate, "ROOT", self.root), \
                patch.object(aggregate, "MANIFEST_PIN", {origin: sha256(manifest_bytes)}):
            return replay.manifest(origin)

    def test_lf_and_uniform_crlf_restore_exact_pinned_bytes(self):
        lf_tsv = b"k\tv\nalpha\t1\nbeta\t2\n"
        lf_manifest = f"{sha256(lf_tsv)}  datasets.tsv\n".encode("utf8")
        # Both LF and uniform CRLF manifest + TSV parse identically and record the LF digest.
        for label, m_bytes, t_bytes in (
            ("lf_both", lf_manifest, lf_tsv),
            ("crlf_both", lf_manifest.replace(b"\n", b"\r\n"), lf_tsv.replace(b"\n", b"\r\n")),
            ("crlf_manifest_lf_tsv", lf_manifest.replace(b"\n", b"\r\n"), lf_tsv),
            ("lf_manifest_crlf_tsv", lf_manifest, lf_tsv.replace(b"\n", b"\r\n")),
            ("no_trailing_lf", lf_tsv[:-1], lf_tsv[:-1]),
            ("crlf_no_trailing_lf", lf_tsv[:-1].replace(b"\n", b"\r\n"), lf_tsv[:-1].replace(b"\n", b"\r\n")),
        ):
            with self.subTest(label=label):
                if label in ("no_trailing_lf", "crlf_no_trailing_lf"):
                    self.write("stage3-decision/decision.tsv", t_bytes)
                    rows, replay = self.run_rows(
                        "stage3-decision/decision",
                        pin={"stage3-decision/decision.tsv": sha256(lf_tsv[:-1])},
                    )
                    self.assertEqual(replay.sources["stage3-decision/decision.tsv"]["sha256"], sha256(lf_tsv[:-1]))
                else:
                    self.write("study-split/SHA256SUMS", m_bytes)
                    self.write("study-split/datasets.tsv", t_bytes)
                    rows, replay = self.run_rows(
                        "study-split/datasets",
                        manifests={"study-split/SHA256SUMS": sha256(lf_manifest)},
                    )
                    self.assertEqual(replay.sources["study-split/datasets.tsv"]["sha256"], sha256(lf_tsv))
                self.assertEqual(rows, [{"k": "alpha", "v": "1"}, {"k": "beta", "v": "2"}])

    def test_mixed_and_bare_cr_endings_fail_even_if_pinned(self):
        lf = b"k\tv\nalpha\t1\nbeta\t2\n"
        variants = (
            ("crlf_then_lf", b"k\tv\r\nalpha\t1\nbeta\t2\n"),
            ("lf_then_crlf", b"k\tv\nalpha\t1\r\nbeta\t2\n"),
            ("crlf_and_bare_cr", b"k\tv\r\nalpha\t1\rbeta\t2\r\n"),
            ("crcrlf", b"k\tv\r\r\nalpha\t1\r\n"),
            ("lf_and_bare_cr", b"k\tv\nalpha\t1\r"),
            ("pure_cr", b"k\tv\ralpha\t1\r"),
            ("single_trailing_cr", b"k\tv\r"),
        )
        for label, bad in variants:
            # Fail both against the clean LF pin and against a pin computed on the malformed bytes.
            for expected_kind, expected in (("lf_pin", sha256(lf)), ("self_pin", sha256(bad))):
                with self.subTest(label=label, expected_kind=expected_kind):
                    self.write("stage3-decision/decision.tsv", bad)
                    with self.assertRaisesRegex(ValueError, "mixed line endings"):
                        self.run_rows(
                            "stage3-decision/decision",
                            pin={"stage3-decision/decision.tsv": expected},
                        )

    def test_crlf_pin_bom_and_byte_tamper_fail_sha_mismatch(self):
        lf = b"k\tv\nalpha\t1\n"
        crlf = lf.replace(b"\n", b"\r\n")
        cases = (
            ("pin_computed_on_crlf", crlf, sha256(crlf)),
            ("utf8_bom_prepended", b"\xef\xbb\xbf" + lf, sha256(lf)),
            ("single_byte_tamper", b"k\tv\nalpha\t2\n", sha256(lf)),
        )
        for label, content, expected in cases:
            with self.subTest(label=label):
                self.write("stage3-decision/decision.tsv", content)
                with self.assertRaisesRegex(ValueError, "SHA mismatch"):
                    self.run_rows(
                        "stage3-decision/decision",
                        pin={"stage3-decision/decision.tsv": expected},
                    )

    def test_unsafe_paths_and_traversal_fail_before_read(self):
        replay = aggregate.AggregateAudit()
        with patch.object(replay, "read_bytes", side_effect=AssertionError("unexpected read")):
            for stem in (
                "outside-study/../../etc/groups",
                "input-arms/../stage3-decision/decision",
                "study-split/./datasets",
                "study-split//datasets",
                "study-split\\datasets",
                "/study-split/datasets",
                "outside-study/primary/sp/genomes",
                "candidate-paired-errors/other",
            ):
                with self.subTest(stem=stem), self.assertRaises(ValueError):
                    replay.rows(stem)

        # Direct read_bytes also rejects directories, escapes, absolute/non-canonical paths, and symlinks.
        self.write("stage3-decision/decision.tsv", b"k\tv\n1\t2\n")
        replay = aggregate.AggregateAudit()
        with patch.object(aggregate, "ROOT", self.root):
            for bad in (
                "stage3-decision",
                "../outside.tsv",
                "/etc/passwd",
                "C:/outside.tsv",
                "D:outside.tsv",
                "stage3-decision\\decision.tsv",
                "stage3-decision/./decision.tsv",
                str(self.root / "stage3-decision/decision.tsv"),
            ):
                with self.subTest(read_bytes=bad), self.assertRaisesRegex(ValueError, "unsafe source"):
                    replay.read_bytes(bad)
            with patch.object(Path, "resolve", return_value=self.root / "other.tsv"):
                with self.assertRaisesRegex(ValueError, "unsafe source"):
                    replay.read_bytes("stage3-decision/decision.tsv")

    def test_valid_manifest_markers_and_malformed_manifests(self):
        h1 = sha256(b"one")
        h2 = sha256(b"two")
        good = (
            f"{h1}  datasets.tsv\n"
            f"{h2} *./metrics.tsv\n"
        ).encode("utf8")
        self.assertEqual(
            self.run_manifest("study-split/SHA256SUMS", good),
            {"datasets.tsv": h1, "metrics.tsv": h2},
        )

        malformed = (
            ("empty", b""),
            ("blank_only", b"   \n"),
            ("mid_blank_line", f"{h1}  a.tsv\n\n{h2}  b.tsv\n".encode()),
            ("trailing_blank_line", f"{h1}  a.tsv\n\n".encode()),
            ("missing_path", f"{h1}\n".encode()),
            ("short_digest", b"deadbeef  a.tsv\n"),
            ("uppercase_digest", f"{h1.upper()}  a.tsv\n".encode()),
            ("non_hex_digest", (b"g" * 64) + b"  a.tsv\n"),
            ("single_space_sep", f"{h1} a.tsv\n".encode()),
            ("tab_sep", f"{h1}\ta.tsv\n".encode()),
            ("leading_space", f" {h1}  a.tsv\n".encode()),
            ("two_spaces_then_star", f"{h1}  *a.tsv\n".encode()),
            ("double_star", f"{h1} **a.tsv\n".encode()),
            ("star_only_path", f"{h1} *\n".encode()),
            ("dot_slash_only", f"{h1}  ./\n".encode()),
            ("double_dot_slash", f"{h1}  ././a.tsv\n".encode()),
            ("nested_dot_segment", f"{h1}  sub/./a.tsv\n".encode()),
            ("double_slash", f"{h1}  sub//a.tsv\n".encode()),
            ("parent_escape", f"{h1}  ../a.tsv\n".encode()),
            ("absolute_path", f"{h1}  /a.tsv\n".encode()),
            ("drive_absolute", f"{h1}  C:/a.tsv\n".encode()),
            ("drive_relative", f"{h1}  D:a.tsv\n".encode()),
            ("backslash_path", f"{h1}  sub\\a.tsv\n".encode()),
            ("trailing_space_path", f"{h1}  a.tsv \n".encode()),
            ("formfeed_line_split", f"{h1}  a.tsv\x0c{h2}  b.tsv\n".encode()),
            ("unicode_ls_split", f"{h1}  a.tsv\u2028{h2}  b.tsv\n".encode("utf8")),
        )
        for label, raw in malformed:
            with self.subTest(malformed=label), self.assertRaisesRegex(ValueError, "malformed manifest"):
                self.run_manifest("study-split/SHA256SUMS", raw)

        duplicates = (
            ("exact_dup", f"{h1}  a.tsv\n{h2}  a.tsv\n".encode()),
            ("dot_slash_dup", f"{h1}  a.tsv\n{h2}  ./a.tsv\n".encode()),
            ("binary_star_dup", f"{h1}  a.tsv\n{h2} *a.tsv\n".encode()),
        )
        for label, raw in duplicates:
            with self.subTest(duplicate=label), self.assertRaisesRegex(ValueError, "nonunique manifest"):
                self.run_manifest("study-split/SHA256SUMS", raw)

        with self.assertRaises(UnicodeDecodeError):
            self.run_manifest("study-split/SHA256SUMS", b"\xff\xfe  a.tsv\n")

        replay = aggregate.AggregateAudit()
        with self.assertRaisesRegex(ValueError, "unknown manifest"):
            replay.manifest("unlisted/SHA256SUMS")

    def test_malformed_tsvs_rejected_even_when_pinned(self):
        bad_headers = (
            ("empty_file", b""),
            ("header_only", b"a\tb\n"),
            ("blank_before_header", b"\na\tb\n1\t2\n"),
            ("duplicate_column", b"a\ta\n1\t2\n"),
            ("empty_column_name", b"a\t\tb\n1\t2\t3\n"),
            ("whitespace_column_name", b"a\t \tb\n1\t2\t3\n"),
        )
        for label, raw in bad_headers:
            with self.subTest(bad_header=label):
                self.write("stage3-decision/decision.tsv", raw)
                with self.assertRaisesRegex(ValueError, "bad header"):
                    self.run_rows("stage3-decision/decision", pin={"stage3-decision/decision.tsv": sha256(raw)})

        ragged = (
            ("short_row", b"a\tb\n1\n"),
            ("long_row", b"a\tb\n1\t2\t3\n"),
            ("blank_line_between_rows", b"a\tb\n1\t2\n\n3\t4\n"),
            ("trailing_blank_line", b"a\tb\n1\t2\n\n"),
            ("single_col_blank_line", b"a\n1\n\n2\n"),
        )
        for label, raw in ragged:
            with self.subTest(ragged=label):
                self.write("stage3-decision/decision.tsv", raw)
                with self.assertRaisesRegex(ValueError, "ragged rows"):
                    self.run_rows("stage3-decision/decision", pin={"stage3-decision/decision.tsv": sha256(raw)})

        for label, raw in (
            ("unclosed_quote", b'a\tb\n"1\t2\n'),
            ("garbage_after_quote", b'a\tb\n"1"x\t2\n'),
        ):
            with self.subTest(csv_error=label):
                self.write("stage3-decision/decision.tsv", raw)
                with self.assertRaises(csv.Error):
                    self.run_rows("stage3-decision/decision", pin={"stage3-decision/decision.tsv": sha256(raw)})

        self.write("stage3-decision/decision.tsv", b"a\tb\n\xff\t2\n")
        with self.assertRaises(UnicodeDecodeError):
            self.run_rows("stage3-decision/decision", pin={"stage3-decision/decision.tsv": sha256(b"a\tb\n\xff\t2\n")})

    def test_stage_marker_inputs_tsv_contract(self):
        stem = aggregate.M1 + "/inputs"
        name = stem + ".tsv"
        good = b"input\tsha256\nreports\tabc\nscores opened: no\n"
        self.write(name, good)
        rows, replay = self.run_rows(stem, pin={name: sha256(good)})
        self.assertEqual(rows, [{"input": "reports", "sha256": "abc"}])
        self.assertEqual(replay.sources[name]["n_rows"], 1)

        bad_markers = (
            ("wrong_marker_text", b"input\tsha256\nreports\tabc\nscores opened: yes\n"),
            ("marker_only_no_data", b"input\tsha256\nscores opened: no\n"),
            ("marker_with_extra_col", b"input\tsha256\nreports\tabc\nscores opened: no\textra\n"),
            ("wrong_first_column", b"other\tinput\nreports\tabc\nscores opened: no\n"),
            ("blank_line_after_marker", b"input\tsha256\nreports\tabc\nscores opened: no\n\n"),
        )
        for label, raw in bad_markers:
            with self.subTest(bad_marker=label):
                self.write(name, raw)
                with self.assertRaisesRegex(ValueError, "unexpected stage marker"):
                    self.run_rows(stem, pin={name: sha256(raw)})

        blank_before_marker = b"input\tsha256\nreports\tabc\n\nscores opened: no\n"
        self.write(name, blank_before_marker)
        with self.assertRaisesRegex(ValueError, "ragged rows"):
            self.run_rows(stem, pin={name: sha256(blank_before_marker)})


if __name__ == "__main__":
    unittest.main()
