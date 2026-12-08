"""Synthetic unit tests for external AMR portal metadata normalizers.

All inputs, genome identifiers, and accessions in this module are synthetic/made-up
and generated at runtime from a seeded generator in 12-digit shapes no public
database assigns.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import pathlib
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "dedup" / "portals.py"


def _load_portals():
    spec = importlib.util.spec_from_file_location("dedup_portals_mod", SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


portals = _load_portals()


class _SynGen:
    """Seeded generator of 12-digit synthetic accessions and genome identifiers."""

    def __init__(self, seed: int) -> None:
        self._rng = random.Random(seed)

    def num12(self) -> int:
        return 900_000_000_000 + self._rng.randrange(0, 99_999_999_999)

    def acc(self, prefix: str) -> str:
        return f"{prefix}{self.num12():012d}"

    def asm(self, prefix: str, ver: int = 1) -> str:
        return f"{prefix}_{self.num12():012d}.{ver}"

    def asm_pair(self, ver: int = 1) -> tuple[str, str]:
        core = self.num12()
        return (f"GCA_{core:012d}.{ver}", f"GCF_{core:012d}.{ver}")

    def pmid(self) -> str:
        return f"{self.num12():012d}"

    def syn_id(self, tag: str) -> str:
        return f"syn_{tag}_{self.num12():012d}"


def _run_cli(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-I", "-B", str(SCRIPT), *args],
        capture_output=True,
        text=True,
        check=False,
    )


def _write_portal_tsv(path: pathlib.Path, portal: str, n_rows: int, seed: int, **opts: object) -> None:
    """Writes a synthetic 50-row (or n_rows) portal TSV with optional planted edge cases."""
    g = _SynGen(seed)
    stray_quote = bool(opts.get("stray_quote", False))
    short_row_idx = opts.get("short_row_idx", None)
    long_row_idx = opts.get("long_row_idx", None)
    repeat_first = bool(opts.get("repeat_first", False))
    conflict_first = bool(opts.get("conflict_first", False))
    pubmlst_name_only = bool(opts.get("pubmlst_name_only", False))
    enterobase_name_only = bool(opts.get("enterobase_name_only", False))
    pubmlst_db_col = opts.get("pubmlst_db_col", None)

    rows: list[list[str]] = []
    if portal == "ebi_amr":
        header = [
            "BioSample_ID",
            "secondary_sample_accession",
            "run_accession",
            "assembly_accession",
            "bioproject_accession",
            "secondary_study_accession",
            "species",
            "strain",
        ]
        for i in range(n_rows):
            bio = g.acc("SAMEA")
            ers = g.acc("ERS")
            err = g.acc("ERR")
            gca = g.asm("GCA", 1)
            bp = g.acc("PRJEB")
            st = g.acc("ERP")
            strain = f'SYN"ST-{i}' if (stray_quote and i == 5) else f"SYN-ST-{i}"
            rows.append([bio, ers, err, gca, bp, st, "Escherichia coli", strain])
    elif portal == "cryptic":
        header = [
            "UNIQUEID",
            "SITEID",
            "SUBJID",
            "BIOSAMPLE",
            "ENA_SAMPLE",
            "ENA_RUN",
            "BIOPROJECT",
            "ENA_STUDY",
            "strain",
        ]
        for i in range(n_rows):
            uid = g.syn_id(f"cr{i}")
            bio = g.acc("SAMEA")
            ers = g.acc("ERS")
            err = g.acc("ERR")
            bp = g.acc("PRJEB")
            st = g.acc("ERP")
            strain = f'SYN"CR-{i}' if (stray_quote and i == 5) else f"SYN-CR-{i}"
            rows.append([uid, "02", f"S{i:04d}", bio, ers, err, bp, st, strain])
    elif portal == "ncbi_pd":
        header = [
            "target_acc",
            "biosample_acc",
            "sra_sample",
            "asm_acc",
            "refseq_asm_acc",
            "Run",
            "bioproject_acc",
            "scientific_name",
            "strain",
        ]
        for i in range(n_rows):
            tgt = g.syn_id(f"tgt{i}")
            bio = g.acc("SAMN")
            srs = g.acc("SRS")
            gca, gcf = g.asm_pair(1)
            srr = g.acc("SRR")
            bp = g.acc("PRJNA")
            strain = f'SYN"NP-{i}' if (stray_quote and i == 5) else f"SYN-NP-{i}"
            rows.append([tgt, bio, srs, gca, gcf, srr, bp, "Salmonella enterica", strain])
    elif portal == "enterobase":
        header = [
            "Uberstrain",
            "Name",
            "Sample ID",
            "Secondary Sample Accession",
            "Accession",
            "Assembly Accession",
            "Project ID",
            "Study Accession",
            "Species",
        ]
        for i in range(n_rows):
            ub = "" if enterobase_name_only else g.syn_id(f"ub{i}")
            name = f'SYN"EB-{i}' if (stray_quote and i == 5) else f"SYN-EB-{i}"
            bio = "" if enterobase_name_only else g.acc("SAMN")
            srs = "" if enterobase_name_only else g.acc("SRS")
            srr = "" if enterobase_name_only else g.acc("SRR")
            gca = "" if enterobase_name_only else g.asm("GCA", 1)
            bp = g.acc("PRJNA")
            st = g.acc("SRP")
            rows.append([ub, name, bio, srs, srr, gca, bp, st, "Escherichia coli"])
    elif portal == "pubmlst":
        header = [
            "id",
            "isolate",
            "species",
            "biosample_accession",
            "ena_sample",
            "ena_run_accession",
            "bioproject_accession",
            "ena_study",
        ]
        if pubmlst_db_col is not None:
            header.append("database")
        for i in range(n_rows):
            pid = f"name_only_{i % 10}" if pubmlst_name_only else str(i + 1)
            iso = f'SYN"PM-{i}' if (stray_quote and i == 5) else f"SYN-PM-{i % 10}"
            bio = g.acc("SAMEA")
            ers = g.acc("ERS")
            err = g.acc("ERR")
            bp = g.acc("PRJEB")
            st = g.acc("ERP")
            row = [pid, iso, "Neisseria gonorrhoeae", bio, ers, err, bp, st]
            if pubmlst_db_col is not None:
                row.append(str(pubmlst_db_col))
            rows.append(row)
    else:
        raise ValueError(portal)

    if repeat_first:
        rows.append(list(rows[0]))
    if conflict_first:
        conf = list(rows[0])
        sp_idx = header.index("species") if "species" in header else (
            header.index("Species") if "Species" in header else (
                header.index("scientific_name") if "scientific_name" in header else None
            )
        )
        if sp_idx is not None:
            conf[sp_idx] = "Klebsiella pneumoniae"
        else:
            # cryptic has strain column; alter strain and subject
            conf[-1] = "SYN-CONFLICT-STRAIN"
        rows.append(conf)
    if short_row_idx is not None:
        rows[int(short_row_idx)] = rows[int(short_row_idx)][:-1]
    if long_row_idx is not None:
        rows[int(long_row_idx)] = rows[int(long_row_idx)] + ["extra_col_val"]

    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


class PortalNormalizersTest(unittest.TestCase):
    def test_ebi_amr_merges_multi_row_ast_and_emits_insdc_synonyms(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        g = _SynGen(101)
        samea = g.acc("SAMEA")
        ers = g.acc("ERS")
        err1 = g.acc("ERR")
        err2 = g.acc("ERR")
        gca = g.asm("GCA", 1)
        prjeb = g.acc("PRJEB")
        erp = g.acc("ERP")
        pmid1 = g.pmid()
        pmid2 = g.pmid()
        rows = [
            {
                "BioSample_ID": samea,
                "secondary_sample_accession": ers,
                "run_accession": err1,
                "assembly_accession": gca,
                "bioproject_accession": prjeb,
                "secondary_study_accession": erp,
                "scientific_name": "Escherichia coli str. Syn",
                "strain": "  SYN-01  ",
                "pmid": f"PMID:{pmid1}",
                "antibiotic": "ampicillin",
            },
            {
                "BioSample_ID": samea,
                "secondary_sample_accession": ers,
                "run_accession": err2,
                "assembly_accession": "NA",
                "bioproject_accession": prjeb,
                "secondary_study_accession": erp,
                "scientific_name": "Escherichia coli",
                "strain": "SYN-01",
                "pmid": f"{pmid1};{pmid2}",
                "antibiotic": "ciprofloxacin",
            },
        ]
        recs, syns, stats = portals.normalize_rows_with_stats("cabbage", rows)
        self.assertEqual(len(recs), 1)
        self.assertEqual(stats["rows_in"], 2)
        self.assertEqual(stats["rows_out"], 1)
        self.assertEqual(stats["rows_merged"], 1)
        self.assertEqual(stats["rows_refused"], 0)
        r = recs[0]
        self.assertEqual(r["genome_id"], samea)
        self.assertEqual(r["portal"], "ebi_amr")
        self.assertEqual(r["species"], "Escherichia coli")
        self.assertEqual(r["biosample_accession"], min(ers, samea))
        self.assertEqual(r["biosample_aliases"], [max(ers, samea)])
        self.assertEqual(r["assembly_accession"], gca)
        self.assertEqual(r["sra_accession"], ";".join(sorted([err1, err2])))
        self.assertEqual(r["bioproject_accession"], min(erp, prjeb))
        self.assertEqual(r["bioproject_aliases"], [max(erp, prjeb)])
        self.assertEqual(r["pmid"], ";".join(sorted([pmid1, pmid2])))
        self.assertEqual(r["strain"], "SYN-01")
        self.assertIn(("sample", min(ers, samea), max(ers, samea)), syns)
        self.assertIn(("run_to_sample", err1, samea), syns)
        self.assertIn(("run_to_sample", err2, samea), syns)
        self.assertIn(("study", min(erp, prjeb), max(erp, prjeb)), syns)

    def test_ebi_amr_live_headers_assembly_id_and_publications(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        g = _SynGen(102)
        samea = g.acc("SAMEA")
        gca1, gcf1 = g.asm_pair(1)
        gca2 = g.asm("GCA", 2)
        p1, p2, p3, p4, p5 = [g.pmid() for _ in range(5)]
        rows = [
            {
                "BioSample_ID": samea,
                "assembly_ID": gca1,
                "AMR_associated_publications": f"{p1}, {p2};PMID:{p3}|{p4} {p1}",
                "species": "Klebsiella pneumoniae",
                "antibiotic": "meropenem",
            },
            {
                "BioSample_ID": samea,
                "assembly_ID": gcf1,
                "AMR_associated_publications": p5,
                "species": "Klebsiella pneumoniae",
                "antibiotic": "cefepime",
            },
            {
                "BioSample_ID": "NA",
                "ASSEMBLY_ID": gca2,
                "amr_associated_publications": "not available",
                "species": "Escherichia coli",
            },
        ]
        recs, _ = portals.normalize_rows("ebi_amr", rows)
        by_id = {r["genome_id"]: r for r in recs}
        self.assertEqual(sorted(by_id), sorted([gca2, samea]))
        r1 = by_id[samea]
        self.assertEqual(r1["assembly_accession"], ";".join(sorted([gca1, gcf1])))
        self.assertEqual(r1["pmid"], ";".join(sorted([p1, p2, p3, p4, p5])))
        r2 = by_id[gca2]
        self.assertEqual(r2["assembly_accession"], gca2)
        self.assertNotIn("pmid", r2)

    def test_cryptic_sets_default_mtb_species_and_longitudinal_subject_id(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        g = _SynGen(103)
        u1 = g.syn_id("cr1")
        u2 = g.syn_id("cr2")
        s1, e1, r1 = g.acc("SAMEA"), g.acc("ERS"), g.acc("ERR")
        s2, e2, r2 = g.acc("SAMEA"), g.acc("ERS"), g.acc("ERR")
        bp, st = g.acc("PRJEB"), g.acc("ERP")
        rows = [
            {
                "UNIQUEID": u1,
                "SITEID": "02",
                "SUBJID": "0010",
                "BIOSAMPLE": s1,
                "ENA_SAMPLE": e1,
                "ENA_RUN": r1,
                "BIOPROJECT": bp,
                "ENA_STUDY": st,
            },
            {
                "UNIQUEID": u2,
                "SITEID": "02",
                "SUBJID": "0010",
                "BIOSAMPLE": s2,
                "ENA_SAMPLE": e2,
                "ENA_RUN": r2,
                "BIOPROJECT": bp,
                "ENA_STUDY": st,
            },
        ]
        recs, syns = portals.normalize_rows("cryptic", rows)
        self.assertEqual(len(recs), 2)
        for rec in recs:
            self.assertEqual(rec["species"], "Mycobacterium tuberculosis")
            self.assertEqual(rec["subject_id"], "02:0010")
        self.assertIn(("sample", min(e1, s1), max(e1, s1)), syns)
        self.assertIn(("run_to_sample", r2, s2), syns)
        self.assertIn(("study", min(st, bp), max(st, bp)), syns)

    def test_ncbi_pd_narms_links_genbank_refseq_and_run_to_biosample(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        g = _SynGen(104)
        tgt = g.syn_id("tgt")
        samn = g.acc("SAMN")
        srs = g.acc("SRS")
        gca, gcf = g.asm_pair(1)
        srr = g.acc("SRR")
        prjna = g.acc("PRJNA")
        rows = [
            {
                "target_acc": tgt,
                "biosample_acc": samn,
                "sra_sample": srs,
                "asm_acc": gca,
                "refseq_asm_acc": gcf,
                "Run": srr,
                "bioproject_acc": prjna,
                "scientific_name": "Salmonella enterica subsp. enterica",
                "strain": "SYN-SAL-42",
                "host_subject_id": "Not applicable",
            }
        ]
        recs, syns = portals.normalize_rows("narms", rows)
        self.assertEqual(len(recs), 1)
        r = recs[0]
        self.assertEqual(r["genome_id"], tgt)
        self.assertEqual(r["portal"], "ncbi_pd")
        self.assertEqual(r["species"], "Salmonella enterica")
        self.assertEqual(r["assembly_accession"], ";".join(sorted([gca, gcf])))
        self.assertNotIn("subject_id", r)
        self.assertIn(("sample", min(samn, srs), max(samn, srs)), syns)
        self.assertIn(("run_to_sample", srr, samn), syns)
        self.assertIn(("assembly", min(gca, gcf), max(gca, gcf)), syns)

    def test_enterobase_and_pubmlst_normalizers_with_db_namespace(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        g = _SynGen(105)
        ub = g.syn_id("ub")
        samn, srs, srr = g.acc("SAMN"), g.acc("SRS"), g.acc("SRR")
        gca = g.asm("GCA", 1)
        prjna, srp = g.acc("PRJNA"), g.acc("SRP")
        eb_rows = [
            {
                "Uberstrain": ub,
                "Name": "SYN_EC_01",
                "Sample ID": samn,
                "Secondary Sample Accession": srs,
                "Accession": srr,
                "Assembly Accession": gca,
                "Project ID": prjna,
                "Study Accession": srp,
                "Species": "Escherichia coli",
            }
        ]
        eb_recs, eb_syns = portals.normalize_rows("enterobase", eb_rows)
        self.assertEqual(eb_recs[0]["genome_id"], ub)
        self.assertEqual(eb_recs[0]["strain"], "SYN_EC_01")
        self.assertIn(("sample", min(samn, srs), max(samn, srs)), eb_syns)
        self.assertIn(("study", min(prjna, srp), max(prjna, srp)), eb_syns)

        samea, ers, err = g.acc("SAMEA"), g.acc("ERS"), g.acc("ERR")
        prjeb, erp = g.acc("PRJEB"), g.acc("ERP")
        pmid = g.pmid()
        pm_rows = [
            {
                "id": "4201",
                "database": "pubmlst_neisseria",
                "isolate": "SYN-NG-4201",
                "species": "Neisseria gonorrhoeae",
                "biosample_accession": samea,
                "ena_sample": ers,
                "ena_run_accession": err,
                "bioproject_accession": prjeb,
                "ena_study": erp,
                "patient_id": "SYN-PT-9",
                "pubmed_id": pmid,
            }
        ]
        pm_recs, pm_syns = portals.normalize_rows("pubmlst", pm_rows)
        self.assertEqual(pm_recs[0]["genome_id"], "pubmlst:pubmlst_neisseria:4201")
        self.assertEqual(pm_recs[0]["subject_id"], "SYN-PT-9")
        self.assertEqual(pm_recs[0]["pmid"], pmid)
        self.assertIn(("sample", min(ers, samea), max(ers, samea)), pm_syns)
        self.assertIn(("run_to_sample", err, samea), pm_syns)
        self.assertIn(("study", min(erp, prjeb), max(erp, prjeb)), pm_syns)

    def test_all_twelve_portal_matrix_cases_across_five_portals(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Findings 11, 12, 13, 14, 20, 21 and all 12 reviewer portal cases!
        all_portals = ("ebi_amr", "cryptic", "ncbi_pd", "enterobase", "pubmlst")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)

            # Cases 1, 2, 3, 4, 5, 6, 7, 8, 9 across ALL 5 portals!
            for idx, portal in enumerate(all_portals):
                # Case 1: Good file (50 rows -> 50 out, exit 0)
                good_tsv = tdir / f"{portal}_good.tsv"
                _write_portal_tsv(good_tsv, portal, 50, seed=200 + idx)
                out_good = tdir / f"{portal}_good.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(good_tsv), "--out", str(out_good)])
                self.assertEqual(proc.returncode, 0, f"{portal} good: {proc.stderr}")
                self.assertEqual(len(out_good.read_text(encoding="utf-8").splitlines()), 50)
                self.assertIn("rows_in=50 rows_out=50 rows_merged=0 rows_refused=0", proc.stderr)

                # Cases 2 & 3: Wrong header in ALL 5 portals (including EnteroBase with a Name column!)
                bad_hdr = tdir / f"{portal}_bad_hdr.tsv"
                bad_hdr.write_text("Name\tcol_a\tcol_b\nfoo\t1\t2\n", encoding="utf-8")
                proc = _run_cli(["--portal", portal, "--input", str(bad_hdr), "--out", str(tdir / f"{portal}_bh.jsonl")])
                self.assertEqual(proc.returncode, 2, f"{portal} bad header: {proc.stderr}")
                err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                self.assertEqual(len(err_lines), 1, f"{portal} bad header must be 1 line: {proc.stderr}")
                self.assertNotIn("Traceback", proc.stderr)
                self.assertIn(bad_hdr.name, err_lines[0])
                self.assertIn("row 1", err_lines[0])

                # Case 4: Short row (50 rows -> 49 out, 1 refused, naming row number only)
                short_tsv = tdir / f"{portal}_short.tsv"
                _write_portal_tsv(short_tsv, portal, 50, seed=300 + idx, short_row_idx=10)
                out_short = tdir / f"{portal}_short.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(short_tsv), "--out", str(out_short)])
                self.assertEqual(proc.returncode, 0, f"{portal} short: {proc.stderr}")
                self.assertEqual(len(out_short.read_text(encoding="utf-8").splitlines()), 49)
                self.assertIn("rows_in=50 rows_out=49 rows_merged=0 rows_refused=1", proc.stderr)
                refuse_lines = [ln for ln in proc.stderr.splitlines() if ln.startswith("refused:")]
                self.assertEqual(len(refuse_lines), 1, f"{portal} short refuse line: {proc.stderr}")
                self.assertIn("row 12", refuse_lines[0])
                self.assertNotIn(short_tsv.name, refuse_lines[0])

                # Case 5: Long row (50 rows -> 49 out, 1 refused, naming row number only)
                long_tsv = tdir / f"{portal}_long.tsv"
                _write_portal_tsv(long_tsv, portal, 50, seed=400 + idx, long_row_idx=10)
                out_long = tdir / f"{portal}_long.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(long_tsv), "--out", str(out_long)])
                self.assertEqual(proc.returncode, 0, f"{portal} long: {proc.stderr}")
                self.assertEqual(len(out_long.read_text(encoding="utf-8").splitlines()), 49)
                self.assertIn("rows_in=50 rows_out=49 rows_merged=0 rows_refused=1", proc.stderr)
                refuse_lines = [ln for ln in proc.stderr.splitlines() if ln.startswith("refused:")]
                self.assertEqual(len(refuse_lines), 1, f"{portal} long refuse line: {proc.stderr}")
                self.assertIn("row 12", refuse_lines[0])
                self.assertNotIn(long_tsv.name, refuse_lines[0])

                # Case 6: Repeated compatible row (51 in -> 50 out, 1 merged, 0 refused)
                rep_tsv = tdir / f"{portal}_rep.tsv"
                _write_portal_tsv(rep_tsv, portal, 50, seed=500 + idx, repeat_first=True)
                out_rep = tdir / f"{portal}_rep.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(rep_tsv), "--out", str(out_rep)])
                self.assertEqual(proc.returncode, 0, f"{portal} rep: {proc.stderr}")
                self.assertEqual(len(out_rep.read_text(encoding="utf-8").splitlines()), 50)
                self.assertIn("rows_in=51 rows_out=50 rows_merged=1 rows_refused=0", proc.stderr)

                # Case 7: Conflicting row (51 in -> 49 out, 0 merged, 2 refused; conflicting species/strain never silently lost!)
                conf_tsv = tdir / f"{portal}_conf.tsv"
                _write_portal_tsv(conf_tsv, portal, 50, seed=600 + idx, conflict_first=True)
                out_conf = tdir / f"{portal}_conf.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(conf_tsv), "--out", str(out_conf)])
                self.assertEqual(proc.returncode, 0, f"{portal} conf: {proc.stderr}")
                self.assertEqual(len(out_conf.read_text(encoding="utf-8").splitlines()), 49)
                self.assertIn("rows_in=51 rows_out=49 rows_merged=0 rows_refused=2", proc.stderr)

                # Case 8: Non-UTF-8 bytes -> exit 2, 1 stderr line with file and byte offset, NO traceback
                bad_utf8 = tdir / f"{portal}_bad_utf8.tsv"
                raw_good = good_tsv.read_bytes()
                corrupt_offset = len(raw_good) // 2
                bad_utf8.write_bytes(raw_good[:corrupt_offset] + b"\xff\xfe" + raw_good[corrupt_offset:])
                proc = _run_cli(["--portal", portal, "--input", str(bad_utf8), "--out", str(tdir / f"{portal}_u8.jsonl")])
                self.assertEqual(proc.returncode, 2, f"{portal} utf8: {proc.stderr}")
                err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                self.assertEqual(len(err_lines), 1, f"{portal} utf8 must be 1 line: {proc.stderr}")
                self.assertNotIn("Traceback", proc.stderr)
                self.assertIn(bad_utf8.name, err_lines[0])
                self.assertIn(f"offset {corrupt_offset}", err_lines[0])

                # Case 9: Stray quote in TSV -> 50 rows in -> 50 rows out, 0 dropped!
                quote_tsv = tdir / f"{portal}_quote.tsv"
                _write_portal_tsv(quote_tsv, portal, 50, seed=700 + idx, stray_quote=True)
                out_quote = tdir / f"{portal}_quote.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(quote_tsv), "--out", str(out_quote)])
                self.assertEqual(proc.returncode, 0, f"{portal} quote: {proc.stderr}")
                self.assertEqual(len(out_quote.read_text(encoding="utf-8").splitlines()), 50)
                self.assertIn("rows_in=50 rows_out=50 rows_merged=0 rows_refused=0", proc.stderr)

            # Case 10: PubMLST two databases in one run (same numeric IDs 1..50 in both -> 100 distinct records!)
            pm_a = tdir / "db_alpha.tsv"
            pm_b = tdir / "db_beta.tsv"
            _write_portal_tsv(pm_a, "pubmlst", 50, seed=801)
            _write_portal_tsv(pm_b, "pubmlst", 50, seed=802)
            out_pm2 = tdir / "pm_two_dbs.jsonl"
            proc = _run_cli([
                "--portal", "pubmlst",
                "--input", str(pm_a),
                "--input", str(pm_b),
                "--out", str(out_pm2),
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            pm2_recs = [json.loads(ln) for ln in out_pm2.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(pm2_recs), 100)
            self.assertIn("rows_in=100 rows_out=100 rows_merged=0 rows_refused=0", proc.stderr)
            self.assertTrue(any(r["genome_id"].startswith("pubmlst:db_alpha:") for r in pm2_recs))
            self.assertTrue(any(r["genome_id"].startswith("pubmlst:db_beta:") for r in pm2_recs))

            # Case 11: PubMLST name-only IDs (non-numeric id values -> ALL 50 refused, 0 merged!)
            pm_name = tdir / "pm_name_only.tsv"
            _write_portal_tsv(pm_name, "pubmlst", 50, seed=803, pubmlst_name_only=True)
            out_pm_name = tdir / "pm_name_only.jsonl"
            proc = _run_cli(["--portal", "pubmlst", "--input", str(pm_name), "--out", str(out_pm_name)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(len(out_pm_name.read_text(encoding="utf-8").splitlines()), 0)
            self.assertIn("rows_in=50 rows_out=0 rows_merged=0 rows_refused=50", proc.stderr)

            # Case 12: EnteroBase name-only IDs under a valid EnteroBase header (50 unique names -> 50 out)
            eb_name = tdir / "eb_name_only.tsv"
            _write_portal_tsv(eb_name, "enterobase", 50, seed=804, enterobase_name_only=True)
            out_eb_name = tdir / "eb_name_only.jsonl"
            proc = _run_cli(["--portal", "enterobase", "--input", str(eb_name), "--out", str(out_eb_name)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(len(out_eb_name.read_text(encoding="utf-8").splitlines()), 50)
            self.assertIn("rows_in=50 rows_out=50 rows_merged=0 rows_refused=0", proc.stderr)

    def test_determinism_under_row_reordering_and_gzip_cli_round_trip(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        g = _SynGen(106)
        s1, e1, r1, bp1, st1 = g.acc("SAMEA"), g.acc("ERS"), g.acc("ERR"), g.acc("PRJEB"), g.acc("ERP")
        s2, e2, r2, bp2, st2 = g.acc("SAMEA"), g.acc("ERS"), g.acc("ERR"), g.acc("PRJEB"), g.acc("ERP")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            tsv_gz = tdir / "ebi.tsv.gz"
            header = "BioSample_ID\tsecondary_sample_accession\trun_accession\tspecies\tbioproject_accession\tsecondary_study_accession\n"
            row_a = f"{s2}\t{e2}\t{r2}\tKlebsiella pneumoniae\t{bp2}\t{st2}\n"
            row_b = f"{s1}\t{e1}\t{r1}\tKlebsiella pneumoniae\t{bp1}\t{st1}\n"
            with gzip.open(tsv_gz, "wt", encoding="utf-8", newline="\n") as fh:
                fh.write(header + row_a + row_b)

            tsv_rev = tdir / "ebi_rev.tsv"
            tsv_rev.write_text(header + row_b + row_a, encoding="utf-8")

            out1, syn1 = tdir / "q1.jsonl", tdir / "s1.tsv"
            out2, syn2 = tdir / "q2.jsonl", tdir / "s2.tsv"

            for inp, q_out, s_out in ((tsv_gz, out1, syn1), (tsv_rev, out2, syn2)):
                proc = _run_cli([
                    "--portal", "ebi_amr",
                    "--input", str(inp),
                    "--out", str(q_out),
                    "--synonym-out", str(s_out),
                ])
                self.assertEqual(proc.returncode, 0, proc.stderr)

            self.assertEqual(out1.read_bytes(), out2.read_bytes())
            self.assertEqual(syn1.read_bytes(), syn2.read_bytes())
            lines = [json.loads(line) for line in out1.read_text(encoding="utf-8").splitlines()]
            self.assertEqual([x["genome_id"] for x in lines], sorted([s1, s2]))

            merged_syn = tdir / "merged.tsv"
            proc = _run_cli([
                "--merge-synonyms", str(syn1), str(syn2),
                "--synonym-out", str(merged_syn),
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(merged_syn.read_bytes(), syn1.read_bytes())

    def test_planted_portal_faults_p02_through_p18_are_all_caught(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Explicitly kills P02, P03, P04, P05, P07, P09, P16, P17, and P18!
        g = _SynGen(107)
        samea = g.acc("SAMEA")
        ers = g.acc("ERS")
        err = g.acc("ERR")
        prjeb = g.acc("PRJEB")
        pmid = g.pmid()

        # P02: values must be trimmed.
        self.assertEqual(portals._clean_text("  syn_trimmed  "), "syn_trimmed")
        # P03: placeholder check must be case-insensitive (lowercase "na" and "not available" dropped).
        self.assertIsNone(portals._clean_text("na"))
        self.assertIsNone(portals._clean_text("not available"))
        # P04: accessions must be upper-cased in records and synonyms.
        # P05: strip_prefix must check startswith (BIOPROJECT: and PMID: stripped at start).
        # P07: header names must be trimmed before lookup.
        # P18: _clean_pmids must require digits, rejecting alphabetic words (both placeholder and non-placeholder).
        recs, syns = portals.normalize_rows(
            "ebi_amr",
            [
                {
                    "  BioSample_ID  ": f"  {samea.lower()}  ",
                    " secondary_sample_accession ": ers.lower(),
                    " run_accession ": err.lower(),
                    " bioproject_accession ": f"bioproject:{prjeb.lower()}",
                    " species ": "  Escherichia coli  ",
                    " strain ": "  SYN-TRIM  ",
                    " fasta_path ": "na",
                    " pmid ": f"PMID:{pmid}; unpubnote; pending",
                }
            ],
        )
        self.assertEqual(len(recs), 1)
        r = recs[0]
        self.assertEqual(r["genome_id"], samea)
        self.assertEqual(r["species"], "Escherichia coli")
        self.assertEqual(r["strain"], "SYN-TRIM")
        self.assertNotIn("fasta_path", r)
        self.assertEqual(r["bioproject_accession"], prjeb)
        self.assertEqual(r["sra_accession"], err)
        self.assertEqual(r["pmid"], pmid)
        self.assertIn(("sample", min(ers, samea), max(ers, samea)), syns)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)

            # P09: .csv file must be read with comma delimiter (not tab).
            csv_path = tdir / "ebi_sample.csv"
            csv_path.write_text(
                f"BioSample_ID,species,strain\n{samea},Escherichia coli,SYN-CSV\n",
                encoding="utf-8",
            )
            csv_out = tdir / "csv_out.jsonl"
            proc = _run_cli(["--portal", "ebi_amr", "--input", str(csv_path), "--out", str(csv_out)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            csv_recs = [json.loads(ln) for ln in csv_out.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(csv_recs), 1)
            self.assertEqual(csv_recs[0]["genome_id"], samea)
            self.assertEqual(csv_recs[0]["strain"], "SYN-CSV")

            # P16: write_query_jsonl must emit deterministic sorted keys.
            unsorted_path = tdir / "sorted_keys.jsonl"
            portals.write_query_jsonl(unsorted_path, [{"z_key": 1, "a_key": 2, "m_key": 3}])
            self.assertEqual(
                unsorted_path.read_text(encoding="utf-8"),
                '{"a_key": 2, "m_key": 3, "z_key": 1}\n',
            )

            # P17: merge_synonym_tsvs must upper-case merged accessions.
            syn_in = tdir / "syn_low.tsv"
            syn_in.write_text(
                f"kind\taccession_a\taccession_b\nsample\t{samea.lower()}\t{ers.lower()}\n",
                encoding="utf-8",
            )
            syn_merged = tdir / "syn_merged.tsv"
            n_pairs = portals.merge_synonym_tsvs([syn_in], syn_merged)
            self.assertEqual(n_pairs, 1)
            lines = syn_merged.read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines[1], f"sample\t{min(ers, samea)}\t{max(ers, samea)}")

    def test_conflicting_subject_id_missing_header_and_unknown_portal(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        g = _SynGen(108)
        u1 = g.syn_id("u")
        recs, syns, stats = portals.normalize_rows_with_stats(
            "cryptic",
            [
                {"UNIQUEID": u1, "SUBJID": "SYN_A"},
                {"UNIQUEID": u1, "SUBJID": "SYN_B"},
            ],
        )
        self.assertEqual(recs, [])
        self.assertEqual(syns, [])
        self.assertEqual(stats["rows_in"], 2)
        self.assertEqual(stats["rows_out"], 0)
        self.assertEqual(stats["rows_refused"], 2)
        self.assertEqual(stats["conflicting_keys_refused"], 1)

        with self.assertRaises(portals.PortalInputError):
            portals.normalize_rows("ebi_amr", [{"species": "Escherichia coli"}])
        with self.assertRaises(portals.PortalInputError):
            portals.canonical_portal("not_a_portal")

    def test_repeated_key_biosample_conflict_refused_and_run_or_assembly_merges_all_five_portals(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Finding 3 across all 5 portals: different BioSamples under one key
        # are refused and counted, while rows differing only in runs or assemblies merge.
        g = _SynGen(109)

        def make_pair(portal: str, *, diff_bio: bool = False, diff_run: bool = False, diff_asm: bool = False):
            key = g.syn_id(f"k_{portal}")
            bio1 = g.acc("SAMEA")
            bio2 = g.acc("SAMEA") if diff_bio else bio1
            ers1 = g.acc("ERS")
            err1 = g.acc("ERR")
            err2 = g.acc("ERR") if diff_run else err1
            gca1 = g.asm("GCA", 1)
            gca2 = g.asm("GCA", 2) if diff_asm else gca1

            if portal == "ebi_amr":
                return [
                    {
                        "genome_id": key,
                        "BioSample_ID": bio1,
                        "secondary_sample_accession": ers1,
                        "run_accession": err1,
                        "assembly_accession": gca1,
                        "species": "Escherichia coli",
                    },
                    {
                        "genome_id": key,
                        "BioSample_ID": bio2,
                        "secondary_sample_accession": ers1,
                        "run_accession": err2,
                        "assembly_accession": gca2,
                        "species": "Escherichia coli",
                    },
                ], (err1, err2), (gca1, gca2)
            if portal == "cryptic":
                return [
                    {
                        "UNIQUEID": key,
                        "BIOSAMPLE": bio1,
                        "ENA_SAMPLE": ers1,
                        "ENA_RUN": err1,
                        "assembly_accession": gca1,
                    },
                    {
                        "UNIQUEID": key,
                        "BIOSAMPLE": bio2,
                        "ENA_SAMPLE": ers1,
                        "ENA_RUN": err2,
                        "assembly_accession": gca2,
                    },
                ], (err1, err2), (gca1, gca2)
            if portal == "ncbi_pd":
                return [
                    {
                        "target_acc": key,
                        "biosample_acc": bio1,
                        "sra_sample": ers1,
                        "Run": err1,
                        "asm_acc": gca1,
                        "scientific_name": "Salmonella enterica",
                    },
                    {
                        "target_acc": key,
                        "biosample_acc": bio2,
                        "sra_sample": ers1,
                        "Run": err2,
                        "asm_acc": gca2,
                        "scientific_name": "Salmonella enterica",
                    },
                ], (err1, err2), (gca1, gca2)
            if portal == "enterobase":
                return [
                    {
                        "Uberstrain": key,
                        "Sample ID": bio1,
                        "Secondary Sample Accession": ers1,
                        "Accession": err1,
                        "Assembly Accession": gca1,
                        "Species": "Escherichia coli",
                    },
                    {
                        "Uberstrain": key,
                        "Sample ID": bio2,
                        "Secondary Sample Accession": ers1,
                        "Accession": err2,
                        "Assembly Accession": gca2,
                        "Species": "Escherichia coli",
                    },
                ], (err1, err2), (gca1, gca2)
            if portal == "pubmlst":
                pid = str(g.rng.randrange(100, 9999)) if hasattr(g, "rng") else str(g.num12() % 9000 + 100)
                return [
                    {
                        "id": pid,
                        "database": "syn_db",
                        "biosample_accession": bio1,
                        "ena_sample": ers1,
                        "ena_run_accession": err1,
                        "assembly_accession": gca1,
                        "species": "Neisseria gonorrhoeae",
                    },
                    {
                        "id": pid,
                        "database": "syn_db",
                        "biosample_accession": bio2,
                        "ena_sample": ers1,
                        "ena_run_accession": err2,
                        "assembly_accession": gca2,
                        "species": "Neisseria gonorrhoeae",
                    },
                ], (err1, err2), (gca1, gca2)
            raise ValueError(portal)

        for portal in ("ebi_amr", "cryptic", "ncbi_pd", "enterobase", "pubmlst"):
            # Different BioSample -> both rows refused and counted.
            rows_conflict, _, _ = make_pair(portal, diff_bio=True)
            recs, syns, stats = portals.normalize_rows_with_stats(portal, rows_conflict)
            self.assertEqual(recs, [], f"{portal}: biosample conflict must emit 0 records")
            self.assertEqual(syns, [], f"{portal}: biosample conflict must emit 0 synonyms")
            self.assertEqual(stats["rows_in"], 2, portal)
            self.assertEqual(stats["rows_out"], 0, portal)
            self.assertEqual(stats["rows_merged"], 0, portal)
            self.assertEqual(stats["rows_refused"], 2, portal)
            self.assertEqual(stats["conflicting_keys_refused"], 1, portal)

            # Same BioSample, different runs -> merged cleanly.
            rows_run, (err1, err2), _ = make_pair(portal, diff_run=True)
            recs_r, _, stats_r = portals.normalize_rows_with_stats(portal, rows_run)
            self.assertEqual(len(recs_r), 1, portal)
            self.assertEqual(stats_r["rows_in"], 2, portal)
            self.assertEqual(stats_r["rows_out"], 1, portal)
            self.assertEqual(stats_r["rows_merged"], 1, portal)
            self.assertEqual(stats_r["rows_refused"], 0, portal)
            self.assertEqual(recs_r[0]["sra_accession"], ";".join(sorted([err1, err2])), portal)

            # Same BioSample, different assemblies -> merged cleanly.
            rows_asm, _, (gca1, gca2) = make_pair(portal, diff_asm=True)
            recs_a, _, stats_a = portals.normalize_rows_with_stats(portal, rows_asm)
            self.assertEqual(len(recs_a), 1, portal)
            self.assertEqual(stats_a["rows_in"], 2, portal)
            self.assertEqual(stats_a["rows_out"], 1, portal)
            self.assertEqual(stats_a["rows_merged"], 1, portal)
            self.assertEqual(stats_a["rows_refused"], 0, portal)
            self.assertEqual(recs_a[0]["assembly_accession"], ";".join(sorted([gca1, gca2])), portal)

    def test_wrong_field_count_csv_and_extra_none_key_refused(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Finding 5 on CSV files and direct rows carrying None extra-column key.
        g = _SynGen(110)
        b1, b2, b3 = g.acc("SAMEA"), g.acc("SAMEA"), g.acc("SAMEA")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            csv_path = tdir / "ebi_mixed_width.csv"
            csv_path.write_text(
                f"BioSample_ID,species,strain\n"
                f"{b1},Escherichia coli\n"
                f"{b2},Escherichia coli,SYN-OK\n"
                f"{b3},Escherichia coli,SYN-LONG,extra_val\n",
                encoding="utf-8",
            )
            out_path = tdir / "out.jsonl"
            proc = _run_cli(["--portal", "ebi_amr", "--input", str(csv_path), "--out", str(out_path)])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            recs = [json.loads(ln) for ln in out_path.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(recs), 1)
            self.assertEqual(recs[0]["genome_id"], b2)
            self.assertIn("rows_in=3 rows_out=1 rows_merged=0 rows_refused=2", proc.stderr)
            refuse_lines = [ln for ln in proc.stderr.splitlines() if ln.startswith("refused:")]
            self.assertEqual(len(refuse_lines), 2, proc.stderr)
            self.assertIn("row 2", refuse_lines[0])
            self.assertIn("row 4", refuse_lines[1])
            for ln in refuse_lines:
                self.assertNotIn(csv_path.name, ln)
                self.assertNotIn(b1, ln)
                self.assertNotIn(b3, ln)

        # Direct call carrying None key (as csv.DictReader used to produce) is also refused.
        recs2, _, stats2 = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {"BioSample_ID": b1, "species": "Escherichia coli", None: ["extra"]},
                {"BioSample_ID": b2, "species": "Escherichia coli"},
            ],
        )
        self.assertEqual(len(recs2), 1)
        self.assertEqual(recs2[0]["genome_id"], b2)
        self.assertEqual(stats2["rows_refused"], 1)
        self.assertEqual(stats2["refused_reasons"].get("wrong_field_count"), 1)

    def test_surviving_portal_faults_q01_through_q16_are_all_caught(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Explicitly kills all 9 surviving reviewer portal faults:
        # Q01, Q02, Q04, Q07, Q10, Q11, Q14, Q15, Q16.
        g = _SynGen(111)

        # Q01 (portals.py:243): hyphenated placeholder treated as placeholder, not value.
        self.assertIsNone(portals._clean_text("not-available"))
        self.assertIsNone(portals._clean_text("not-collected"))
        self.assertIsNone(portals._clean_text("no-data"))
        b_q01 = g.acc("SAMEA")
        recs_q01, _ = portals.normalize_rows(
            "ebi_amr",
            [{"BioSample_ID": b_q01, "species": "Escherichia coli", "strain": "not-available"}],
        )
        self.assertEqual(len(recs_q01), 1)
        self.assertNotIn("strain", recs_q01[0])

        # Q02 (portals.py:315): punctuation-only --pubmlst-db falls back to "default".
        self.assertEqual(portals._slugify_db("---!!!"), "default")

        # Q14 (portals.py:1149): normalize_rows_with_stats preserves database argument.
        recs_q14, _, stats_q14 = portals.normalize_rows_with_stats(
            "pubmlst",
            [{"id": "77", "species": "Neisseria gonorrhoeae"}],
            database="syn_custom_db",
        )
        self.assertEqual(stats_q14["rows_out"], 1)
        self.assertEqual(recs_q14[0]["genome_id"], "pubmlst:syn_custom_db:77")

        # Q10 (portals.py:990): key seen 3 times with a conflict drops ALL 3 rows (never keeps 3rd).
        k_q10 = g.syn_id("q10")
        b_q10 = g.acc("SAMEA")
        recs_q10, _, stats_q10 = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {"genome_id": k_q10, "BioSample_ID": b_q10, "species": "Escherichia coli"},
                {"genome_id": k_q10, "BioSample_ID": b_q10, "species": "Klebsiella pneumoniae"},
                {"genome_id": k_q10, "BioSample_ID": b_q10, "species": "Escherichia coli"},
            ],
        )
        self.assertEqual(recs_q10, [])
        self.assertEqual(stats_q10["rows_in"], 3)
        self.assertEqual(stats_q10["rows_out"], 0)
        self.assertEqual(stats_q10["rows_merged"], 0)
        self.assertEqual(stats_q10["rows_refused"], 3)
        self.assertEqual(stats_q10["conflicting_keys_refused"], 1)

        # Q11 (portals.py:1019): repeated key with different fasta_path is refused.
        k_q11 = g.syn_id("q11")
        b_q11 = g.acc("SAMEA")
        recs_q11, _, stats_q11 = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {"genome_id": k_q11, "BioSample_ID": b_q11, "species": "Escherichia coli", "fasta_path": "a.fna"},
                {"genome_id": k_q11, "BioSample_ID": b_q11, "species": "Escherichia coli", "fasta_path": "b.fna"},
            ],
        )
        self.assertEqual(recs_q11, [])
        self.assertEqual(stats_q11["rows_in"], 2)
        self.assertEqual(stats_q11["rows_out"], 0)
        self.assertEqual(stats_q11["rows_refused"], 2)
        self.assertEqual(stats_q11["conflicting_keys_refused"], 1)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)

            # Q02 CLI: --pubmlst-db of punctuation alone falls back to "default".
            pm_punct = tdir / "pm_punct.tsv"
            _write_portal_tsv(pm_punct, "pubmlst", 3, seed=901)
            out_punct = tdir / "pm_punct.jsonl"
            proc = _run_cli([
                "--portal", "pubmlst",
                "--pubmlst-db=---!!!",
                "--input", str(pm_punct),
                "--out", str(out_punct),
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            punct_recs = [json.loads(ln) for ln in out_punct.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(punct_recs), 3)
            self.assertTrue(all(r["genome_id"].startswith("pubmlst:default:") for r in punct_recs))

            # Q04 (portals.py:369): UTF-8 BOM at start of file stripped cleanly in ALL 5 portals!
            # Q07 (portals.py:453): TSV field STARTING with '"' parses cleanly with quoting disabled in ALL 5 portals!
            for idx, portal in enumerate(("ebi_amr", "cryptic", "ncbi_pd", "enterobase", "pubmlst")):
                plain = tdir / f"{portal}_plain.tsv"
                _write_portal_tsv(plain, portal, 10, seed=910 + idx)
                bom_path = tdir / f"{portal}_bom.tsv"
                bom_path.write_bytes(b"\xef\xbb\xbf" + plain.read_bytes())
                out_plain = tdir / f"{portal}_plain.jsonl"
                out_bom = tdir / f"{portal}_bom.jsonl"
                p1 = _run_cli(["--portal", portal, "--input", str(plain), "--out", str(out_plain)])
                p2 = _run_cli(["--portal", portal, "--input", str(bom_path), "--out", str(out_bom)])
                self.assertEqual(p1.returncode, 0, f"{portal} plain: {p1.stderr}")
                self.assertEqual(p2.returncode, 0, f"{portal} bom: {p2.stderr}")
                recs_plain = [json.loads(ln) for ln in out_plain.read_text(encoding="utf-8").splitlines()]
                recs_bom = [json.loads(ln) for ln in out_bom.read_text(encoding="utf-8").splitlines()]
                self.assertEqual(len(recs_bom), 10, portal)
                if portal != "pubmlst":
                    self.assertEqual(recs_bom, recs_plain, f"{portal} BOM output must match plain")
                else:
                    self.assertEqual(
                        [r["genome_id"].rsplit(":", 1)[-1] for r in recs_bom],
                        [r["genome_id"].rsplit(":", 1)[-1] for r in recs_plain],
                    )

                # Q07: field STARTING with '"' on row 3 (strain / Name / isolate column).
                qstart = tdir / f"{portal}_qstart.tsv"
                lines = plain.read_text(encoding="utf-8").splitlines()
                hdr = lines[0].split("\t")
                target_col = next(
                    i for i, col in enumerate(hdr) if col.lower() in ("strain", "name", "isolate")
                )
                row_fields = lines[3].split("\t")
                row_fields[target_col] = '"SYN-LEAD-QUOTE-3'
                lines[3] = "\t".join(row_fields)
                qstart.write_text("\n".join(lines) + "\n", encoding="utf-8")
                out_qs = tdir / f"{portal}_qstart.jsonl"
                pq = _run_cli(["--portal", portal, "--input", str(qstart), "--out", str(out_qs)])
                self.assertEqual(pq.returncode, 0, f"{portal} leading quote: {pq.stderr}")
                qs_recs = [json.loads(ln) for ln in out_qs.read_text(encoding="utf-8").splitlines()]
                self.assertEqual(len(qs_recs), 10, f"{portal} leading quote must keep all 10 rows")
                self.assertTrue(
                    any(r.get("strain") == '"SYN-LEAD-QUOTE-3' for r in qs_recs),
                    f"{portal} leading quote must preserve literal leading quote",
                )

            # Q15 (portals.py:1256): 2 PubMLST files with same stem keep all rows.
            dir_a = tdir / "alpha"
            dir_b = tdir / "beta"
            dir_a.mkdir()
            dir_b.mkdir()
            pm_s1 = dir_a / "isolates.tsv"
            pm_s2 = dir_b / "isolates.tsv"
            _write_portal_tsv(pm_s1, "pubmlst", 10, seed=920)
            _write_portal_tsv(pm_s2, "pubmlst", 10, seed=921)
            out_q15 = tdir / "q15.jsonl"
            p15 = _run_cli([
                "--portal", "pubmlst",
                "--input", str(pm_s1),
                "--input", str(pm_s2),
                "--out", str(out_q15),
            ])
            self.assertEqual(p15.returncode, 0, p15.stderr)
            recs_q15 = [json.loads(ln) for ln in out_q15.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(recs_q15), 20)
            self.assertIn("rows_in=20 rows_out=20 rows_merged=0 rows_refused=0", p15.stderr)

            # Q16 (portals.py:1265): 2 PubMLST files with same stem in folders of SAME name keep all rows.
            sub_a = tdir / "one" / "shared"
            sub_b = tdir / "two" / "shared"
            sub_a.mkdir(parents=True)
            sub_b.mkdir(parents=True)
            pm_d1 = sub_a / "isolates.tsv"
            pm_d2 = sub_b / "isolates.tsv"
            _write_portal_tsv(pm_d1, "pubmlst", 10, seed=922)
            _write_portal_tsv(pm_d2, "pubmlst", 10, seed=923)
            out_q16 = tdir / "q16.jsonl"
            p16 = _run_cli([
                "--portal", "pubmlst",
                "--input", str(pm_d1),
                "--input", str(pm_d2),
                "--out", str(out_q16),
            ])
            self.assertEqual(p16.returncode, 0, p16.stderr)
            recs_q16 = [json.loads(ln) for ln in out_q16.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(recs_q16), 20)
            self.assertIn("rows_in=20 rows_out=20 rows_merged=0 rows_refused=0", p16.stderr)
            self.assertTrue(any(r["genome_id"].startswith("pubmlst:shared_isolates:") for r in recs_q16))
            self.assertTrue(any(r["genome_id"].startswith("pubmlst:shared_isolates_2:") for r in recs_q16))

    def test_blank_line_between_rows_skipped_and_all_rows_written(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Finding 20 (P03 at portals.py:476): a blank line between rows is skipped and
        # every non-empty data row is written.
        g = _SynGen(112)
        b1, b2, b3 = g.acc("SAMEA"), g.acc("SAMEA"), g.acc("SAMEA")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            for ext, sep in (("tsv", "\t"), ("csv", ",")):
                in_path = tdir / f"ebi_blank.{ext}"
                in_path.write_text(
                    f"BioSample_ID{sep}species{sep}strain\n"
                    f"{b1}{sep}Escherichia coli{sep}SYN-B1\n"
                    f"\n"
                    f"{b2}{sep}Escherichia coli{sep}SYN-B2\n"
                    f"\n"
                    f"{b3}{sep}Escherichia coli{sep}SYN-B3\n",
                    encoding="utf-8",
                )
                rows, raw_in = portals.read_table_rows_with_count(in_path, portal="ebi_amr")
                self.assertEqual(raw_in, 3, ext)
                self.assertEqual(len(rows), 3, ext)

                out_path = tdir / f"ebi_blank_{ext}.jsonl"
                proc = _run_cli(["--portal", "ebi_amr", "--input", str(in_path), "--out", str(out_path)])
                self.assertEqual(proc.returncode, 0, f"{ext}: {proc.stderr}")
                self.assertIn("rows_in=3 rows_out=3 rows_merged=0 rows_refused=0", proc.stderr)
                recs = [json.loads(ln) for ln in out_path.read_text(encoding="utf-8").splitlines()]
                self.assertEqual(sorted(r["genome_id"] for r in recs), sorted([b1, b2, b3]))

    def test_conflicting_secondary_samples_under_same_primary_refused(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Finding 21 (P05 at portals.py:986): 2 rows of one key naming the same primary
        # BioSample but different second samples are both refused.
        g = _SynGen(113)
        key_bad = g.syn_id("p05_bad")
        key_ok = g.syn_id("p05_ok")
        samea = g.acc("SAMEA")
        ers1, ers2 = g.acc("ERS"), g.acc("ERS")
        recs, syns, stats = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {
                    "genome_id": key_bad,
                    "BioSample_ID": samea,
                    "secondary_sample_accession": ers1,
                    "species": "Escherichia coli",
                },
                {
                    "genome_id": key_bad,
                    "BioSample_ID": samea,
                    "secondary_sample_accession": ers2,
                    "species": "Escherichia coli",
                },
            ],
        )
        self.assertEqual(recs, [])
        self.assertEqual(syns, [])
        self.assertEqual(stats["rows_in"], 2)
        self.assertEqual(stats["rows_out"], 0)
        self.assertEqual(stats["rows_merged"], 0)
        self.assertEqual(stats["rows_refused"], 2)
        self.assertEqual(stats["conflicting_keys_refused"], 1)

        recs_ok, _, stats_ok = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {
                    "genome_id": key_ok,
                    "BioSample_ID": samea,
                    "secondary_sample_accession": ers1,
                    "species": "Escherichia coli",
                },
                {
                    "genome_id": key_ok,
                    "BioSample_ID": samea,
                    "secondary_sample_accession": ers1,
                    "species": "Escherichia coli",
                },
            ],
        )
        self.assertEqual(len(recs_ok), 1)
        self.assertEqual(stats_ok["rows_out"], 1)
        self.assertEqual(stats_ok["rows_merged"], 1)
        self.assertEqual(stats_ok["rows_refused"], 0)

    def test_disjoint_primary_and_secondary_samples_under_same_key_refused(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Finding 22 (P06 at portals.py:988): 2 rows of one key with no sample in common
        # (one naming only primary, one naming only secondary) are both refused.
        g = _SynGen(114)
        key_bad = g.syn_id("p06_bad")
        key_ok = g.syn_id("p06_ok")
        samea = g.acc("SAMEA")
        ers1, ers2 = g.acc("ERS"), g.acc("ERS")
        recs, syns, stats = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {
                    "genome_id": key_bad,
                    "BioSample_ID": samea,
                    "secondary_sample_accession": "",
                    "species": "Escherichia coli",
                },
                {
                    "genome_id": key_bad,
                    "BioSample_ID": "",
                    "secondary_sample_accession": ers2,
                    "species": "Escherichia coli",
                },
            ],
        )
        self.assertEqual(recs, [])
        self.assertEqual(syns, [])
        self.assertEqual(stats["rows_in"], 2)
        self.assertEqual(stats["rows_out"], 0)
        self.assertEqual(stats["rows_merged"], 0)
        self.assertEqual(stats["rows_refused"], 2)
        self.assertEqual(stats["conflicting_keys_refused"], 1)

        recs_ok, _, stats_ok = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {
                    "genome_id": key_ok,
                    "BioSample_ID": samea,
                    "secondary_sample_accession": "",
                    "species": "Escherichia coli",
                },
                {
                    "genome_id": key_ok,
                    "BioSample_ID": samea,
                    "secondary_sample_accession": ers1,
                    "species": "Escherichia coli",
                },
            ],
        )
        self.assertEqual(len(recs_ok), 1)
        self.assertEqual(stats_ok["rows_out"], 1)
        self.assertEqual(stats_ok["rows_merged"], 1)
        self.assertEqual(stats_ok["rows_refused"], 0)

    def test_python_api_short_row_refusal_reasons_count_wrong_field_count(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Finding 23 (P08 at portals.py:1030): the Python call's refusal reasons count a
        # short row as wrong_field_count.
        g = _SynGen(115)
        b1, b2, b3 = g.acc("SAMEA"), g.acc("SAMEA"), g.acc("SAMEA")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            one_short = tdir / "one_short.tsv"
            one_short.write_text(
                f"BioSample_ID\tspecies\tstrain\n"
                f"{b1}\tEscherichia coli\n"
                f"{b2}\tEscherichia coli\tSYN-OK\n",
                encoding="utf-8",
            )
            rows1, raw1 = portals.read_table_rows_with_count(one_short, portal="ebi_amr")
            recs1, _, stats1 = portals.normalize_row_batches(
                "ebi_amr",
                [(str(one_short), None, rows1, raw1)],
            )
            self.assertEqual(len(recs1), 1)
            self.assertEqual(recs1[0]["genome_id"], b2)
            self.assertEqual(stats1["rows_in"], 2)
            self.assertEqual(stats1["rows_out"], 1)
            self.assertEqual(stats1["rows_refused"], 1)
            self.assertEqual(stats1["refused_reasons"].get("wrong_field_count"), 1)

            two_short = tdir / "two_short.tsv"
            two_short.write_text(
                f"BioSample_ID\tspecies\tstrain\n"
                f"{b1}\tEscherichia coli\n"
                f"{b2}\tEscherichia coli\tSYN-OK\n"
                f"{b3}\tEscherichia coli\n",
                encoding="utf-8",
            )
            rows2, raw2 = portals.read_table_rows_with_count(two_short, portal="ebi_amr")
            recs2, _, stats2 = portals.normalize_row_batches(
                "ebi_amr",
                [(str(two_short), None, rows2, raw2)],
            )
            self.assertEqual(len(recs2), 1)
            self.assertEqual(recs2[0]["genome_id"], b2)
            self.assertEqual(stats2["rows_in"], 3)
            self.assertEqual(stats2["rows_out"], 1)
            self.assertEqual(stats2["rows_refused"], 2)
            self.assertEqual(stats2["refused_reasons"].get("wrong_field_count"), 2)

    def test_three_rows_same_key_third_biosample_conflict_after_merge_refused(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Covers Finding 24 (P10 at portals.py:1122): 3 rows of one key where a primary BioSample
        # is learned or preserved across merge and the third row names a different BioSample are
        # all refused.
        g = _SynGen(116)
        ers = g.acc("ERS")
        samea1, samea2 = g.acc("SAMEA"), g.acc("SAMEA")

        # Row 1 lacks primary, row 2 introduces samea1, row 3 names samea2 -> all 3 refused.
        k1 = g.syn_id("p10_seq1")
        recs1, syns1, stats1 = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {"genome_id": k1, "BioSample_ID": "", "secondary_sample_accession": ers, "species": "Escherichia coli"},
                {"genome_id": k1, "BioSample_ID": samea1, "secondary_sample_accession": ers, "species": "Escherichia coli"},
                {"genome_id": k1, "BioSample_ID": samea2, "secondary_sample_accession": ers, "species": "Escherichia coli"},
            ],
        )
        self.assertEqual(recs1, [])
        self.assertEqual(syns1, [])
        self.assertEqual(stats1["rows_in"], 3)
        self.assertEqual(stats1["rows_out"], 0)
        self.assertEqual(stats1["rows_merged"], 0)
        self.assertEqual(stats1["rows_refused"], 3)
        self.assertEqual(stats1["conflicting_keys_refused"], 1)

        # Row 1 names samea1, row 2 lacks primary, row 3 names samea2 -> all 3 refused.
        k2 = g.syn_id("p10_seq2")
        recs2, syns2, stats2 = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {"genome_id": k2, "BioSample_ID": samea1, "secondary_sample_accession": ers, "species": "Escherichia coli"},
                {"genome_id": k2, "BioSample_ID": "", "secondary_sample_accession": ers, "species": "Escherichia coli"},
                {"genome_id": k2, "BioSample_ID": samea2, "secondary_sample_accession": ers, "species": "Escherichia coli"},
            ],
        )
        self.assertEqual(recs2, [])
        self.assertEqual(syns2, [])
        self.assertEqual(stats2["rows_in"], 3)
        self.assertEqual(stats2["rows_out"], 0)
        self.assertEqual(stats2["rows_merged"], 0)
        self.assertEqual(stats2["rows_refused"], 3)
        self.assertEqual(stats2["conflicting_keys_refused"], 1)

        # Compatible 3-row merge: row 1 lacks primary, rows 2 and 3 both name samea1 -> merges cleanly.
        k3 = g.syn_id("p10_ok")
        recs3, _, stats3 = portals.normalize_rows_with_stats(
            "ebi_amr",
            [
                {"genome_id": k3, "BioSample_ID": "", "secondary_sample_accession": ers, "species": "Escherichia coli"},
                {"genome_id": k3, "BioSample_ID": samea1, "secondary_sample_accession": ers, "species": "Escherichia coli"},
                {"genome_id": k3, "BioSample_ID": samea1, "secondary_sample_accession": ers, "species": "Escherichia coli"},
            ],
        )
        self.assertEqual(len(recs3), 1)
        self.assertEqual(stats3["rows_in"], 3)
        self.assertEqual(stats3["rows_out"], 1)
        self.assertEqual(stats3["rows_merged"], 2)
        self.assertEqual(stats3["rows_refused"], 0)

    def test_csv_quoted_multiline_fields_lf_and_crlf_read_as_single_row(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Valid RFC-4180 quoted CSV fields containing LF or CRLF line breaks (including
        # escaped quotes and embedded blank lines) must read as 1 logical row with exit 0.
        g = _SynGen(117)
        b1, b2, b3 = g.acc("SAMEA"), g.acc("SAMEA"), g.acc("SAMEA")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            for tag, eol in (("lf", "\n"), ("crlf", "\r\n")):
                csv_path = tdir / f"ebi_multiline_{tag}.csv"
                payload = (
                    f"BioSample_ID,species,strain,notes{eol}"
                    f'{b1},Escherichia coli,"SYN-ML{eol}LINE2","note ""q""{eol}{eol}tail"{eol}'
                    f"{eol}"
                    f"{b2},Escherichia coli,SYN-PLAIN,plain{eol}"
                    f'{b3},"Klebsiella{eol}pneumoniae",SYN-K3,"alpha{eol}beta"{eol}'
                )
                csv_path.write_bytes(payload.encode("utf-8"))

                rows, raw_in = portals.read_table_rows_with_count(csv_path, portal="ebi_amr")
                self.assertEqual(raw_in, 3, tag)
                self.assertEqual(len(rows), 3, tag)
                self.assertEqual(rows[0]["strain"], f"SYN-ML{eol}LINE2", tag)
                self.assertEqual(rows[0]["notes"], f'note "q"{eol}{eol}tail', tag)
                self.assertEqual(rows[2]["species"], f"Klebsiella{eol}pneumoniae", tag)

                recs, _, stats = portals.normalize_row_batches(
                    "ebi_amr",
                    [(str(csv_path), None, rows, raw_in)],
                )
                self.assertEqual(len(recs), 3, tag)
                self.assertEqual(stats["rows_in"], 3, tag)
                self.assertEqual(stats["rows_out"], 3, tag)
                self.assertEqual(stats["rows_merged"], 0, tag)
                self.assertEqual(stats["rows_refused"], 0, tag)
                self.assertEqual(stats["rows_multiline"], 2, tag)
                self.assertEqual(stats["per_file"][0]["rows_multiline"], 2, tag)

                out_path = tdir / f"ebi_multiline_{tag}.jsonl"
                proc = _run_cli(["--portal", "ebi_amr", "--input", str(csv_path), "--out", str(out_path)])
                self.assertEqual(proc.returncode, 0, f"{tag}: {proc.stderr}")
                self.assertIn(
                    f"ebi_amr file {csv_path}: rows_in=3 rows_out=3 rows_merged=0 rows_refused=0 rows_multiline=2",
                    proc.stderr,
                )
                self.assertIn(
                    f"ebi_amr: rows_in=3 rows_out=3 rows_merged=0 rows_refused=0 rows_multiline=2 -> {out_path}",
                    proc.stderr,
                )
                cli_recs = {
                    r["genome_id"]: r
                    for r in (json.loads(ln) for ln in out_path.read_text(encoding="utf-8").splitlines())
                }
                self.assertEqual(sorted(cli_recs), sorted([b1, b2, b3]), tag)
                self.assertEqual(cli_recs[b1]["strain"], "SYN-ML LINE2", tag)
                self.assertEqual(cli_recs[b2]["strain"], "SYN-PLAIN", tag)
                self.assertEqual(cli_recs[b3]["species"], "Klebsiella pneumoniae", tag)

    def test_csv_multiline_delimiter_bar_stops_n_minus_1_and_allows_valid_quoted_fields(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # Verifies strict RFC-4180 quote errors, multiline row-width mismatches, and the
        # n - 1 delimiter bar on multiline CSV fields (LF, CRLF, CR-only, and non-comma
        # delimiters), while allowing valid single-line quoted fields with >= n delimiters
        # and multiline quoted fields with fewer than n - 1 delimiters.
        g = _SynGen(118)
        b1, b2, b3 = g.acc("SAMEA"), g.acc("SAMEA"), g.acc("SAMEA")
        bar_msg = ": row 2: multiline CSV field contains at least 2 delimiters"
        bad_cases = (
            (
                "unclosed_eof",
                None,
                ": row 3: CSV parse error: unexpected end of data",
                f"BioSample_ID,species,strain\n"
                f'{b1},Escherichia coli,"SYN-UNCLOSED\n'
                f"{b2},Escherichia coli,SYN-SWALLOWED\n",
            ),
            (
                "mid_row_stray_quote_merging_rows",
                None,
                ": row 3: CSV parse error: ',' expected after '\"'",
                f"BioSample_ID,species,strain\n"
                f'{b1},"Escherichia coli,SYN-BAD\n'
                f'{b2},"Klebsiella pneumoniae",SYN-NEXT\n',
            ),
            (
                "stray_quote_after_closing_quote",
                None,
                ": row 2: CSV parse error: ',' expected after '\"'",
                f"BioSample_ID,species,strain\n"
                f'{b1},Escherichia coli,"SYN-Q"trailing\n'
                f"{b2},Escherichia coli,SYN-OK\n",
            ),
            (
                "unclosed_col1_closed_at_next_row_eol",
                None,
                ": row 2: multiline CSV row has 1 fields, expected 3",
                f"BioSample_ID,species,strain\n"
                f'"{b1},Escherichia coli,SYN-A\n'
                f'{b2},Escherichia coli,SYN-B"\n'
                f"{b3},Escherichia coli,SYN-C\n",
            ),
            (
                "unclosed_col2_closed_at_next_row_eol",
                None,
                ": row 2: multiline CSV row has 2 fields, expected 3",
                f"BioSample_ID,species,strain\n"
                f'{b1},"Escherichia coli,SYN-A\n'
                f'{b2},Escherichia coli,SYN-B"\n',
            ),
            (
                "stray_quote_pair_first_col_same_width",
                None,
                bar_msg,
                f"BioSample_ID,species,strain\n"
                f'"{b1},Escherichia coli,SYN-A\n'
                f'{b2}",Escherichia coli,SYN-B\n'
                f"{b3},Escherichia coli,SYN-C\n",
            ),
            (
                "stray_quote_pair_middle_col_same_width",
                None,
                bar_msg,
                f"BioSample_ID,species,strain\n"
                f'{b1},"Escherichia coli,SYN-A\n'
                f'{b2},Escherichia coli",SYN-B\n'
                f"{b3},Escherichia coli,SYN-C\n",
            ),
            (
                "stray_quote_pair_last_col_same_width",
                None,
                bar_msg,
                f"BioSample_ID,species,strain\n"
                f'{b1},Escherichia coli,"SYN-A\n'
                f'{b2},Escherichia coli,SYN-B"\n'
                f"{b3},Escherichia coli,SYN-C\n",
            ),
            (
                "stray_quote_pair_last_col_same_width_crlf",
                None,
                bar_msg,
                f"BioSample_ID,species,strain\r\n"
                f'{b1},Escherichia coli,"SYN-A\r\n'
                f'{b2},Escherichia coli,SYN-B"\r\n'
                f"{b3},Escherichia coli,SYN-C\r\n",
            ),
            (
                "stray_quote_pair_last_col_same_width_cr_only",
                None,
                bar_msg,
                f"BioSample_ID,species,strain\r"
                f'{b1},Escherichia coli,"SYN-A\r'
                f'{b2},Escherichia coli,SYN-B"\r'
                f"{b3},Escherichia coli,SYN-C\r",
            ),
            (
                "stray_quote_pair_semicolon_delimiter",
                ";",
                bar_msg,
                f"BioSample_ID;species;strain\n"
                f'{b1};Escherichia coli;"SYN-A\n'
                f'{b2};Escherichia coli;SYN-B"\n'
                f"{b3};Escherichia coli;SYN-C\n",
            ),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            for name, delim_override, expected_msg, content in bad_cases:
                if name == "stray_quote_pair_last_col_same_width_cr_only":
                    self.assertNotIn("\n", content)
                if name == "stray_quote_pair_semicolon_delimiter":
                    self.assertNotIn(",", content)
                bad_csv = tdir / f"ebi_{name}.csv"
                bad_csv.write_bytes(content.encode("utf-8"))
                with self.assertRaises(portals.PortalInputError, msg=name) as ctx:
                    portals.read_table_rows_with_count(
                        bad_csv,
                        delimiter=delim_override,
                        portal="ebi_amr",
                    )
                self.assertIsNotNone(expected_msg, name)
                self.assertNotEqual(expected_msg, "", name)
                self.assertIn(": row ", expected_msg, name)
                self.assertIn(expected_msg, str(ctx.exception), name)

                out_path = tdir / f"out_{name}.jsonl"
                cli_args = ["--portal", "ebi_amr", "--input", str(bad_csv), "--out", str(out_path)]
                if delim_override is not None:
                    cli_args.extend(["--delimiter", delim_override])
                proc = _run_cli(cli_args)
                self.assertEqual(proc.returncode, 2, f"{name}: {proc.stderr}")
                err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                self.assertEqual(len(err_lines), 1, f"{name}: expected 1 stderr line, got {proc.stderr}")
                self.assertNotIn("Traceback", proc.stderr)
                self.assertIn(expected_msg, proc.stderr, name)
                self.assertFalse(out_path.exists(), f"{name}: failed run must not write output")

            # A valid one-line quoted CSV field holding len(header) delimiters (3 commas in
            # a 3-column CSV) must read as 1 row with exit 0 and rows_multiline == 0 (kills C04).
            oneline_csv = tdir / "ebi_oneline_n_commas.csv"
            oneline_csv.write_bytes(
                (
                    "BioSample_ID,species,strain\n"
                    f'{b1},Escherichia coli,"SYN-P1, P2, P3, P4"\n'
                ).encode("utf-8")
            )
            ol_rows, ol_in = portals.read_table_rows_with_count(oneline_csv, portal="ebi_amr")
            self.assertEqual(ol_in, 1)
            self.assertEqual(len(ol_rows), 1)
            self.assertEqual(ol_rows[0]["strain"], "SYN-P1, P2, P3, P4")
            ol_recs, _, ol_stats = portals.normalize_row_batches(
                "ebi_amr",
                [(str(oneline_csv), None, ol_rows, ol_in)],
            )
            self.assertEqual(len(ol_recs), 1)
            self.assertEqual(ol_stats["rows_in"], 1)
            self.assertEqual(ol_stats["rows_out"], 1)
            self.assertEqual(ol_stats["rows_refused"], 0)
            self.assertEqual(ol_stats["rows_multiline"], 0)
            self.assertEqual(ol_stats["per_file"][0]["rows_multiline"], 0)

            oneline_out = tdir / "out_oneline_n_commas.jsonl"
            proc_ol = _run_cli(["--portal", "ebi_amr", "--input", str(oneline_csv), "--out", str(oneline_out)])
            self.assertEqual(proc_ol.returncode, 0, proc_ol.stderr)
            self.assertIn(
                f"ebi_amr file {oneline_csv}: rows_in=1 rows_out=1 rows_merged=0 rows_refused=0 rows_multiline=0",
                proc_ol.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=1 rows_out=1 rows_merged=0 rows_refused=0 rows_multiline=0 -> {oneline_out}",
                proc_ol.stderr,
            )
            ol_cli_recs = [json.loads(ln) for ln in oneline_out.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(ol_cli_recs), 1)
            self.assertEqual(ol_cli_recs[0]["genome_id"], b1)
            self.assertEqual(ol_cli_recs[0]["strain"], "SYN-P1, P2, P3, P4")

            # A valid RFC-4180 quoted field that spans lines and holds fewer than
            # len(header) - 1 commas (here 1 comma in a 3-column CSV) must read as 1 row with exit 0.
            good_csv = tdir / "ebi_multiline_one_comma.csv"
            good_csv.write_bytes(
                (
                    "BioSample_ID,species,strain\n"
                    f'{b1},Escherichia coli,"SYN-PART1, PART2\nLINE2"\n'
                ).encode("utf-8")
            )
            rows, raw_in = portals.read_table_rows_with_count(good_csv, portal="ebi_amr")
            self.assertEqual(raw_in, 1)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["strain"], "SYN-PART1, PART2\nLINE2")

            good_out = tdir / "out_multiline_one_comma.jsonl"
            proc_ok = _run_cli(["--portal", "ebi_amr", "--input", str(good_csv), "--out", str(good_out)])
            self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
            self.assertIn(
                f"ebi_amr file {good_csv}: rows_in=1 rows_out=1 rows_merged=0 rows_refused=0 rows_multiline=1",
                proc_ok.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=1 rows_out=1 rows_merged=0 rows_refused=0 rows_multiline=1 -> {good_out}",
                proc_ok.stderr,
            )
            good_recs = [json.loads(ln) for ln in good_out.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(good_recs), 1)
            self.assertEqual(good_recs[0]["genome_id"], b1)
            self.assertEqual(good_recs[0]["strain"], "SYN-PART1, PART2 LINE2")

    def test_csv_rows_multiline_short_row_stray_pair_lf_lone_cr_zero_and_multi_file(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # A 20-record 4-column CSV (with LF or lone CR line breaks) where a stray quote
        # pair over a row 1 field short joins 2 records into 1 row holding n - 2 = 2 commas
        # and a line break reads as 19 rows with exit 0 and rows_multiline == 1 in per-file
        # and summary accounting. A clean file reports rows_multiline == 0, and a 2-file run
        # totals both files.
        g = _SynGen(120)
        ids_20 = [g.acc("SAMEA") for _ in range(20)]
        ids_5 = [g.acc("SAMEA") for _ in range(5)]
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            short_pair_csv = tdir / "ebi_20_short_pair.csv"
            lines_20 = ["BioSample_ID,species,strain,notes"]
            for i in range(20):
                if i == 5:
                    # Row 1 field short (3 fields instead of 4) with a stray opening quote.
                    lines_20.append(f'{ids_20[5]},"Escherichia coli,SYN-R5')
                elif i == 6:
                    # Stray closing quote after 1 comma completes the 4-column joined row
                    # whose multiline field contains n - 2 = 2 commas and 1 newline.
                    lines_20.append(f'{ids_20[6]},Escherichia coli",SYN-R6,ok')
                else:
                    lines_20.append(f"{ids_20[i]},Escherichia coli,SYN-R{i},ok")
            short_pair_csv.write_bytes(("\n".join(lines_20) + "\n").encode("utf-8"))

            rows_sp, raw_sp = portals.read_table_rows_with_count(short_pair_csv, portal="ebi_amr")
            self.assertEqual(raw_sp, 19)
            self.assertEqual(len(rows_sp), 19)
            recs_sp, _, stats_sp = portals.normalize_row_batches(
                "ebi_amr",
                [(str(short_pair_csv), None, rows_sp, raw_sp)],
            )
            self.assertEqual(len(recs_sp), 19)
            self.assertEqual(stats_sp["rows_in"], 19)
            self.assertEqual(stats_sp["rows_out"], 19)
            self.assertEqual(stats_sp["rows_merged"], 0)
            self.assertEqual(stats_sp["rows_refused"], 0)
            self.assertEqual(stats_sp["rows_multiline"], 1)
            self.assertEqual(stats_sp["per_file"][0]["rows_multiline"], 1)

            out_sp = tdir / "out_short_pair.jsonl"
            proc_sp = _run_cli(["--portal", "ebi_amr", "--input", str(short_pair_csv), "--out", str(out_sp)])
            self.assertEqual(proc_sp.returncode, 0, proc_sp.stderr)
            self.assertIn(
                f"ebi_amr file {short_pair_csv}: rows_in=19 rows_out=19 rows_merged=0 rows_refused=0 rows_multiline=1",
                proc_sp.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=19 rows_out=19 rows_merged=0 rows_refused=0 rows_multiline=1 -> {out_sp}",
                proc_sp.stderr,
            )
            self.assertEqual(len(out_sp.read_text(encoding="utf-8").splitlines()), 19)

            # Same 20-record short-row stray-pair CSV with lone CR (\r, no \n) line breaks.
            short_pair_cr_csv = tdir / "ebi_20_short_pair_cr.csv"
            raw_cr_bytes = ("\r".join(lines_20) + "\r").encode("utf-8")
            self.assertNotIn(b"\n", raw_cr_bytes)
            self.assertIn(b"\r", raw_cr_bytes)
            short_pair_cr_csv.write_bytes(raw_cr_bytes)

            rows_sp_cr, raw_sp_cr = portals.read_table_rows_with_count(short_pair_cr_csv, portal="ebi_amr")
            self.assertEqual(raw_sp_cr, 19)
            self.assertEqual(len(rows_sp_cr), 19)
            self.assertIn("\r", str(rows_sp_cr[5]["species"]))
            self.assertNotIn("\n", str(rows_sp_cr[5]["species"]))
            recs_sp_cr, _, stats_sp_cr = portals.normalize_row_batches(
                "ebi_amr",
                [(str(short_pair_cr_csv), None, rows_sp_cr, raw_sp_cr)],
            )
            self.assertEqual(len(recs_sp_cr), 19)
            self.assertEqual(stats_sp_cr["rows_in"], 19)
            self.assertEqual(stats_sp_cr["rows_out"], 19)
            self.assertEqual(stats_sp_cr["rows_merged"], 0)
            self.assertEqual(stats_sp_cr["rows_refused"], 0)
            self.assertEqual(stats_sp_cr["rows_multiline"], 1)
            self.assertEqual(stats_sp_cr["per_file"][0]["rows_multiline"], 1)

            out_sp_cr = tdir / "out_short_pair_cr.jsonl"
            proc_sp_cr = _run_cli(["--portal", "ebi_amr", "--input", str(short_pair_cr_csv), "--out", str(out_sp_cr)])
            self.assertEqual(proc_sp_cr.returncode, 0, proc_sp_cr.stderr)
            self.assertIn(
                f"ebi_amr file {short_pair_cr_csv}: rows_in=19 rows_out=19 rows_merged=0 rows_refused=0 rows_multiline=1",
                proc_sp_cr.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=19 rows_out=19 rows_merged=0 rows_refused=0 rows_multiline=1 -> {out_sp_cr}",
                proc_sp_cr.stderr,
            )
            self.assertEqual(len(out_sp_cr.read_text(encoding="utf-8").splitlines()), 19)

            # File with zero multiline fields reports rows_multiline == 0.
            plain_csv = tdir / "ebi_5_plain.csv"
            lines_5 = ["BioSample_ID,species,strain,notes"]
            for i, acc in enumerate(ids_5):
                lines_5.append(f"{acc},Escherichia coli,SYN-P{i},ok")
            plain_csv.write_bytes(("\n".join(lines_5) + "\n").encode("utf-8"))

            rows_pl, raw_pl = portals.read_table_rows_with_count(plain_csv, portal="ebi_amr")
            recs_pl, _, stats_pl = portals.normalize_row_batches(
                "ebi_amr",
                [(str(plain_csv), None, rows_pl, raw_pl)],
            )
            self.assertEqual(len(recs_pl), 5)
            self.assertEqual(stats_pl["rows_in"], 5)
            self.assertEqual(stats_pl["rows_out"], 5)
            self.assertEqual(stats_pl["rows_refused"], 0)
            self.assertEqual(stats_pl["rows_multiline"], 0)
            self.assertEqual(stats_pl["per_file"][0]["rows_multiline"], 0)

            out_pl = tdir / "out_plain.jsonl"
            proc_pl = _run_cli(["--portal", "ebi_amr", "--input", str(plain_csv), "--out", str(out_pl)])
            self.assertEqual(proc_pl.returncode, 0, proc_pl.stderr)
            self.assertIn(
                f"ebi_amr file {plain_csv}: rows_in=5 rows_out=5 rows_merged=0 rows_refused=0 rows_multiline=0",
                proc_pl.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=5 rows_out=5 rows_merged=0 rows_refused=0 rows_multiline=0 -> {out_pl}",
                proc_pl.stderr,
            )

            # 2-file run (1 multiline row + 0 multiline rows -> per-file 1 and 0, summary 1).
            recs_two, _, stats_two = portals.normalize_row_batches(
                "ebi_amr",
                [
                    (str(short_pair_csv), None, rows_sp, raw_sp),
                    (str(plain_csv), None, rows_pl, raw_pl),
                ],
            )
            self.assertEqual(len(recs_two), 24)
            self.assertEqual(stats_two["rows_in"], 24)
            self.assertEqual(stats_two["rows_out"], 24)
            self.assertEqual(stats_two["rows_merged"], 0)
            self.assertEqual(stats_two["rows_refused"], 0)
            self.assertEqual(stats_two["rows_multiline"], 1)
            self.assertEqual(stats_two["per_file"][0]["rows_multiline"], 1)
            self.assertEqual(stats_two["per_file"][1]["rows_multiline"], 0)

            out_two = tdir / "out_two_files.jsonl"
            proc_two = _run_cli([
                "--portal", "ebi_amr",
                "--input", str(short_pair_csv),
                "--input", str(plain_csv),
                "--out", str(out_two),
            ])
            self.assertEqual(proc_two.returncode, 0, proc_two.stderr)
            self.assertIn(
                f"ebi_amr file {short_pair_csv}: rows_in=19 rows_out=19 rows_merged=0 rows_refused=0 rows_multiline=1",
                proc_two.stderr,
            )
            self.assertIn(
                f"ebi_amr file {plain_csv}: rows_in=5 rows_out=5 rows_merged=0 rows_refused=0 rows_multiline=0",
                proc_two.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=24 rows_out=24 rows_merged=0 rows_refused=0 rows_multiline=1 -> {out_two}",
                proc_two.stderr,
            )
            self.assertEqual(len(out_two.read_text(encoding="utf-8").splitlines()), 24)

    def test_jsonl_rows_multiline_counts_top_level_string_values_not_nested_list_or_dict_values(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # JSONL counts a row as multiline when CR/LF sits in a top-level string value,
        # and not when CR/LF sits only inside a nested list or dict value.
        g = _SynGen(120)
        # Seed 120's first 25 ids belong to the CSV test above; the 3 JSONL ids follow them.
        for _ in range(25):
            g.num12()
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            # JSONL row with CR/LF inside a top-level string counts rows_multiline == 1,
            # while CR/LF nested inside a JSONL list or dict value counts rows_multiline == 0.
            j_top, j_list, j_dict = g.acc("SAMEA"), g.acc("SAMEA"), g.acc("SAMEA")
            jsonl_top = tdir / "ebi_jsonl_top_crlf.jsonl"
            jsonl_top.write_bytes(
                (
                    json.dumps(
                        {
                            "BioSample_ID": j_top,
                            "species": "Escherichia coli",
                            "strain": "SYN-TOP\r\nLINE2",
                        }
                    )
                    + "\n"
                ).encode("utf-8")
            )
            rows_jt, raw_jt = portals.read_table_rows_with_count(jsonl_top, portal="ebi_amr")
            self.assertEqual(raw_jt, 1)
            recs_jt, _, stats_jt = portals.normalize_row_batches(
                "ebi_amr",
                [(str(jsonl_top), None, rows_jt, raw_jt)],
            )
            self.assertEqual(len(recs_jt), 1)
            self.assertEqual(stats_jt["rows_in"], 1)
            self.assertEqual(stats_jt["rows_out"], 1)
            self.assertEqual(stats_jt["rows_refused"], 0)
            self.assertEqual(stats_jt["rows_multiline"], 1)
            self.assertEqual(stats_jt["per_file"][0]["rows_multiline"], 1)

            out_jt = tdir / "out_jsonl_top_crlf.jsonl"
            proc_jt = _run_cli(["--portal", "ebi_amr", "--input", str(jsonl_top), "--out", str(out_jt)])
            self.assertEqual(proc_jt.returncode, 0, proc_jt.stderr)
            self.assertIn(
                f"ebi_amr file {jsonl_top}: rows_in=1 rows_out=1 rows_merged=0 rows_refused=0 rows_multiline=1",
                proc_jt.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=1 rows_out=1 rows_merged=0 rows_refused=0 rows_multiline=1 -> {out_jt}",
                proc_jt.stderr,
            )

            jsonl_nested = tdir / "ebi_jsonl_nested_crlf.jsonl"
            jsonl_nested.write_bytes(
                (
                    "\n".join(
                        [
                            json.dumps(
                                {
                                    "BioSample_ID": j_list,
                                    "species": "Escherichia coli",
                                    "strain": "SYN-LIST",
                                    "notes": ["SYN-L1\nSYN-L2", "SYN-L3\rSYN-L4"],
                                }
                            ),
                            json.dumps(
                                {
                                    "BioSample_ID": j_dict,
                                    "species": "Escherichia coli",
                                    "strain": "SYN-DICT",
                                    "meta": {"note": "SYN-D1\r\nSYN-D2"},
                                }
                            ),
                        ]
                    )
                    + "\n"
                ).encode("utf-8")
            )
            rows_jn, raw_jn = portals.read_table_rows_with_count(jsonl_nested, portal="ebi_amr")
            self.assertEqual(raw_jn, 2)
            recs_jn, _, stats_jn = portals.normalize_row_batches(
                "ebi_amr",
                [(str(jsonl_nested), None, rows_jn, raw_jn)],
            )
            self.assertEqual(len(recs_jn), 2)
            self.assertEqual(stats_jn["rows_in"], 2)
            self.assertEqual(stats_jn["rows_out"], 2)
            self.assertEqual(stats_jn["rows_refused"], 0)
            self.assertEqual(stats_jn["rows_multiline"], 0)
            self.assertEqual(stats_jn["per_file"][0]["rows_multiline"], 0)

            out_jn = tdir / "out_jsonl_nested_crlf.jsonl"
            proc_jn = _run_cli(["--portal", "ebi_amr", "--input", str(jsonl_nested), "--out", str(out_jn)])
            self.assertEqual(proc_jn.returncode, 0, proc_jn.stderr)
            self.assertIn(
                f"ebi_amr file {jsonl_nested}: rows_in=2 rows_out=2 rows_merged=0 rows_refused=0 rows_multiline=0",
                proc_jn.stderr,
            )
            self.assertIn(
                f"ebi_amr: rows_in=2 rows_out=2 rows_merged=0 rows_refused=0 rows_multiline=0 -> {out_jn}",
                proc_jn.stderr,
            )

    def test_tsv_non_crlf_unicode_line_separators_read_cleanly(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # TSV line counting breaks only on CR, LF, and CRLF, so the 8 extra line
        # separators that str.splitlines() splits on must read cleanly inside TSV fields.
        g = _SynGen(119)
        extra_seps = ("\x0b", "\x0c", "\x1c", "\x1d", "\x1e", "\x85", "\u2028", "\u2029")
        ids = [g.acc("SAMEA") for _ in extra_seps]
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            for tag, eol, trailing in (
                ("lf", "\n", True),
                ("crlf", "\r\n", True),
                ("cr", "\r", True),
                ("lf_no_trailing_eol", "\n", False),
            ):
                tsv_path = tdir / f"ebi_sep_{tag}.tsv"
                lines = ["BioSample_ID\tspecies\tstrain"]
                for idx, (acc, ch) in enumerate(zip(ids, extra_seps)):
                    lines.append(f"{acc}\tEscherichia coli\tSYN-LEFT{idx}{ch}RIGHT{idx}")
                payload = eol.join(lines) + (eol if trailing else "")
                tsv_path.write_bytes(payload.encode("utf-8"))

                rows, raw_in = portals.read_table_rows_with_count(tsv_path, portal="ebi_amr")
                self.assertEqual(raw_in, len(extra_seps), tag)
                self.assertEqual(len(rows), len(extra_seps), tag)
                for idx, ch in enumerate(extra_seps):
                    self.assertEqual(rows[idx]["strain"], f"SYN-LEFT{idx}{ch}RIGHT{idx}", f"{tag}:{idx}")

                out_path = tdir / f"out_sep_{tag}.jsonl"
                proc = _run_cli(["--portal", "ebi_amr", "--input", str(tsv_path), "--out", str(out_path)])
                self.assertEqual(proc.returncode, 0, f"{tag}: {proc.stderr}")
                self.assertIn(
                    f"rows_in={len(extra_seps)} rows_out={len(extra_seps)} rows_merged=0 rows_refused=0 rows_multiline=0",
                    proc.stderr,
                    tag,
                )
                cli_recs = [json.loads(ln) for ln in out_path.read_text(encoding="utf-8").splitlines()]
                self.assertEqual(len(cli_recs), len(extra_seps), tag)
                self.assertEqual(sorted(r["genome_id"] for r in cli_recs), sorted(ids), tag)

    def test_jsonl_and_merge_synonyms_preserve_raw_unicode_line_separators_lf_crlf_lone_cr(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # JSONL reading and merge_synonym_tsvs split lines only on CR, LF, and CRLF, so raw
        # U+0085, U+2028, and U+2029 inside JSONL values or synonym TSV fields read cleanly
        # with exit 0 and exact values intact.
        g = _SynGen(121)
        seps = ("\x85", "\u2028", "\u2029")
        ids = [g.acc("SAMEA") for _ in range(4)]
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)

            # (1) JSONL with raw U+0085, U+2028, and U+2029 inside string values.
            for tag, eol, trailing in (
                ("lf", "\n", True),
                ("crlf", "\r\n", True),
                ("cr", "\r", True),
                ("lf_no_trailing_eol", "\n", False),
            ):
                jsonl_path = tdir / f"ebi_unicode_{tag}.jsonl"
                objs = [
                    {
                        "BioSample_ID": ids[0],
                        "species": "Escherichia coli",
                        "strain": f"SYN-NEL{seps[0]}TAIL",
                        "fasta_path": f"asm_{seps[0]}_0.fna",
                    },
                    {
                        "BioSample_ID": ids[1],
                        "species": "Escherichia coli",
                        "strain": f"SYN-LS{seps[1]}TAIL",
                        "fasta_path": f"asm_{seps[1]}_1.fna",
                    },
                    {
                        "BioSample_ID": ids[2],
                        "species": "Escherichia coli",
                        "strain": f"SYN-PS{seps[2]}TAIL",
                        "fasta_path": f"asm_{seps[2]}_2.fna",
                    },
                    {
                        "BioSample_ID": ids[3],
                        "species": "Escherichia coli",
                        "strain": f"SYN-ALL{seps[0]}A{seps[1]}B{seps[2]}C",
                        "fasta_path": f"asm_{seps[0]}{seps[1]}{seps[2]}_3.fna",
                    },
                ]
                raw_lines = [json.dumps(obj, ensure_ascii=False) for obj in objs]
                raw_bytes = (eol.join(raw_lines) + (eol if trailing else "")).encode("utf-8")
                self.assertIn(b"\xc2\x85", raw_bytes)
                self.assertIn(b"\xe2\x80\xa8", raw_bytes)
                self.assertIn(b"\xe2\x80\xa9", raw_bytes)
                jsonl_path.write_bytes(raw_bytes)

                rows, raw_in = portals.read_table_rows_with_count(jsonl_path, portal="ebi_amr")
                self.assertEqual(raw_in, 4, tag)
                self.assertEqual(rows, objs, tag)

                out_path = tdir / f"out_jsonl_{tag}.jsonl"
                proc = _run_cli(["--portal", "ebi_amr", "--input", str(jsonl_path), "--out", str(out_path)])
                self.assertEqual(proc.returncode, 0, f"{tag}: {proc.stderr}")
                self.assertIn(
                    f"ebi_amr file {jsonl_path}: rows_in=4 rows_out=4 rows_merged=0 rows_refused=0 rows_multiline=0",
                    proc.stderr,
                    tag,
                )
                self.assertIn(
                    f"ebi_amr: rows_in=4 rows_out=4 rows_merged=0 rows_refused=0 rows_multiline=0 -> {out_path}",
                    proc.stderr,
                    tag,
                )
                cli_recs = {
                    r["genome_id"]: r
                    for r in (json.loads(ln) for ln in out_path.read_text(encoding="utf-8").splitlines())
                }
                self.assertEqual(sorted(cli_recs), sorted(ids), tag)
                for idx, obj in enumerate(objs):
                    self.assertEqual(cli_recs[ids[idx]]["fasta_path"], obj["fasta_path"], f"{tag}:{idx}")

            # (2) Synonym merge TSVs (LF, CRLF, and lone-CR) with raw U+0085, U+2028, and
            # U+2029 inside and at field edges.
            s1, e1 = g.acc("SAMEA"), g.acc("ERS")
            s2, e2 = g.acc("SAMEA"), g.acc("ERS")
            s3, e3 = g.acc("SAMEA"), g.acc("ERS")
            s4, e4 = g.acc("SAMEA"), g.acc("ERS")
            s5, e5 = g.acc("SAMEA"), g.acc("ERS")
            s6, e6 = g.acc("SAMEA"), g.acc("ERS")
            s7, e7 = g.acc("SAMEA"), g.acc("ERS")
            raw_pairs = [
                ("sample", f"{s1}\x85MID", f"{e1}\x85MID"),
                ("sample", f"{s2}\u2028MID", f"{e2}\u2028MID"),
                ("sample", f"{s3}\u2029MID", f"{e3}\u2029MID"),
                ("run_to_sample", f"{s4}\x85", f"{e4}\u2028"),
                ("run_to_sample", f"\u2029{s1}", "\u2029"),
            ]
            syn_c_pairs = [
                ("sample", f"{s5}\x85CR", f"{e5}\x85CR"),
                ("sample", f"{s6}\u2028CR", f"{e6}\u2028CR"),
                ("run_to_sample", f"{s7}\u2029CR", f"{e7}\u2029CR"),
            ]
            all_raw_pairs = raw_pairs + syn_c_pairs
            syn_a = tdir / "syn_unicode_a.tsv"
            syn_b = tdir / "syn_unicode_b.tsv"
            syn_c = tdir / "syn_unicode_c.tsv"
            syn_a_bytes = (
                "kind\taccession_a\taccession_b\n"
                + "\n".join(f"{k}\t{a}\t{b}" for k, a, b in raw_pairs[:3])
                + "\n"
            ).encode("utf-8")
            syn_b_bytes = (
                "kind\taccession_a\taccession_b\r\n"
                + "\r\n".join(f"{k}\t{a}\t{b}" for k, a, b in raw_pairs[3:])
                + "\r\n"
            ).encode("utf-8")
            syn_c_bytes = (
                "kind\taccession_a\taccession_b\r"
                + "\r".join(f"{k}\t{a}\t{b}" for k, a, b in syn_c_pairs)
                + "\r"
            ).encode("utf-8")
            self.assertIn(b"\xc2\x85", syn_a_bytes)
            self.assertIn(b"\xe2\x80\xa8", syn_a_bytes)
            self.assertIn(b"\xe2\x80\xa9", syn_a_bytes)
            self.assertNotIn(b"\n", syn_c_bytes)
            self.assertIn(b"\r", syn_c_bytes)
            self.assertIn(b"\xc2\x85", syn_c_bytes)
            self.assertIn(b"\xe2\x80\xa8", syn_c_bytes)
            self.assertIn(b"\xe2\x80\xa9", syn_c_bytes)
            syn_a.write_bytes(syn_a_bytes)
            syn_b.write_bytes(syn_b_bytes)
            syn_c.write_bytes(syn_c_bytes)

            expected_rows = []
            for k, a, b in all_raw_pairs:
                k_norm, a_norm, b_norm = k.lower(), a.upper(), b.upper()
                if k_norm in ("sample", "study", "assembly") and b_norm < a_norm:
                    a_norm, b_norm = b_norm, a_norm
                expected_rows.append((k_norm, a_norm, b_norm))
            expected_lines = ["kind\taccession_a\taccession_b"] + [
                f"{k}\t{a}\t{b}" for k, a, b in sorted(set(expected_rows))
            ]

            merged_api = tdir / "syn_merged_api.tsv"
            n_merged = portals.merge_synonym_tsvs([syn_a, syn_b, syn_c], merged_api)
            self.assertEqual(n_merged, len(expected_rows))
            api_lines = portals._split_cr_lf_lines(merged_api.read_text(encoding="utf-8"))
            self.assertEqual(api_lines, expected_lines)

            merged_cli = tdir / "syn_merged_cli.tsv"
            proc_syn = _run_cli([
                "--merge-synonyms", str(syn_a), str(syn_b), str(syn_c),
                "--synonym-out", str(merged_cli),
            ])
            self.assertEqual(proc_syn.returncode, 0, proc_syn.stderr)
            self.assertEqual(merged_cli.read_bytes(), merged_api.read_bytes())

    def test_jsonl_crlf_and_lone_cr_invalid_json_reports_physical_row_number(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # CRLF and lone-CR line breaks in JSONL each count as one line break, so invalid
        # JSON on the 3rd physical line reports row 3 (not row 5 for CRLF and not row 1
        # for lone CR).
        g = _SynGen(122)
        b1, b2 = g.acc("SAMEA"), g.acc("SAMEA")
        line1 = json.dumps({"BioSample_ID": b1, "species": "Escherichia coli"})
        line2 = json.dumps({"BioSample_ID": b2, "species": "Escherichia coli"})
        raw_bytes = f"{line1}\r\n{line2}\r\n{{bad json\r\n".encode("utf-8")
        self.assertIn(b"\r\n", raw_bytes)
        self.assertEqual(raw_bytes.count(b"\r\n"), 3)

        raw_cr_bytes = f"{line1}\r{line2}\r{{bad json\r".encode("utf-8")
        self.assertNotIn(b"\n", raw_cr_bytes)
        self.assertEqual(raw_cr_bytes.count(b"\r"), 3)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            bad_jsonl = tdir / "ebi_crlf_bad_row3.jsonl"
            bad_jsonl.write_bytes(raw_bytes)

            with self.assertRaises(portals.PortalInputError) as ctx:
                portals.read_table_rows_with_count(bad_jsonl, portal="ebi_amr")
            err_msg = str(ctx.exception)
            self.assertIn(": row 3: invalid JSON:", err_msg)
            self.assertNotIn(": row 5:", err_msg)

            out_path = tdir / "out_crlf_bad_row3.jsonl"
            proc = _run_cli(["--portal", "ebi_amr", "--input", str(bad_jsonl), "--out", str(out_path)])
            self.assertEqual(proc.returncode, 2, proc.stderr)
            err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
            self.assertEqual(len(err_lines), 1, f"expected 1 stderr line, got {proc.stderr}")
            self.assertNotIn("Traceback", proc.stderr)
            self.assertIn(": row 3: invalid JSON:", proc.stderr)
            self.assertNotIn(": row 5:", proc.stderr)
            self.assertFalse(out_path.exists(), "failed run must not write output")

            bad_cr_jsonl = tdir / "ebi_cr_bad_row3.jsonl"
            bad_cr_jsonl.write_bytes(raw_cr_bytes)

            with self.assertRaises(portals.PortalInputError) as ctx_cr:
                portals.read_table_rows_with_count(bad_cr_jsonl, portal="ebi_amr")
            err_cr_msg = str(ctx_cr.exception)
            self.assertIn(": row 3: invalid JSON:", err_cr_msg)
            self.assertNotIn(": row 1:", err_cr_msg)

            out_cr_path = tdir / "out_cr_bad_row3.jsonl"
            proc_cr = _run_cli(["--portal", "ebi_amr", "--input", str(bad_cr_jsonl), "--out", str(out_cr_path)])
            self.assertEqual(proc_cr.returncode, 2, proc_cr.stderr)
            err_cr_lines = [ln for ln in proc_cr.stderr.splitlines() if ln.strip()]
            self.assertEqual(len(err_cr_lines), 1, f"expected 1 stderr line, got {proc_cr.stderr}")
            self.assertNotIn("Traceback", proc_cr.stderr)
            self.assertIn(": row 3: invalid JSON:", proc_cr.stderr)
            self.assertNotIn(": row 1:", proc_cr.stderr)
            self.assertFalse(out_cr_path.exists(), "failed run must not write output")

    def test_merge_synonyms_crlf_and_lone_cr_error_reports_physical_row_number(self):
        # All inputs, genome ids, and accessions in this test are synthetic/made-up.
        # CRLF and lone-CR line breaks in synonym TSVs each count as one line break,
        # so an invalid 2-column row on the 6th physical line reports row 6 (not row 11
        # for CRLF and not row 1 for lone CR).
        g = _SynGen(123)
        valid_pairs = [(g.acc("SAMEA"), g.acc("ERS")) for _ in range(4)]
        s_bad = g.acc("SAMEA")
        lines = ["kind\taccession_a\taccession_b"]
        for s, e in valid_pairs:
            lines.append(f"sample\t{s}\t{e}")
        lines.append(f"sample\t{s_bad}")

        raw_crlf = ("\r\n".join(lines) + "\r\n").encode("utf-8")
        self.assertEqual(raw_crlf.count(b"\r\n"), 6)

        raw_cr = ("\r".join(lines) + "\r").encode("utf-8")
        self.assertNotIn(b"\n", raw_cr)
        self.assertEqual(raw_cr.count(b"\r"), 6)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            for tag, raw_bytes, wrong_row in (
                ("crlf", raw_crlf, ": row 11:"),
                ("cr", raw_cr, ": row 1:"),
            ):
                bad_syn = tdir / f"syn_{tag}_bad_row6.tsv"
                bad_syn.write_bytes(raw_bytes)

                out_api = tdir / f"out_{tag}_api.tsv"
                with self.assertRaises(portals.PortalInputError, msg=tag) as ctx:
                    portals.merge_synonym_tsvs([bad_syn], out_api)
                err_msg = str(ctx.exception)
                self.assertIn(": row 6: expected 3 tab-separated columns", err_msg, tag)
                self.assertNotIn(wrong_row, err_msg, tag)
                self.assertFalse(out_api.exists(), f"{tag}: failed API call must not write output")

                out_cli = tdir / f"out_{tag}_cli.tsv"
                proc = _run_cli(["--merge-synonyms", str(bad_syn), "--synonym-out", str(out_cli)])
                self.assertEqual(proc.returncode, 2, f"{tag}: {proc.stderr}")
                err_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
                self.assertEqual(len(err_lines), 1, f"{tag}: expected 1 stderr line, got {proc.stderr}")
                self.assertNotIn("Traceback", proc.stderr, tag)
                self.assertIn(": row 6: expected 3 tab-separated columns", proc.stderr, tag)
                self.assertNotIn(wrong_row, proc.stderr, tag)
                self.assertFalse(out_cli.exists(), f"{tag}: failed CLI run must not write output")


if __name__ == "__main__":
    unittest.main()
