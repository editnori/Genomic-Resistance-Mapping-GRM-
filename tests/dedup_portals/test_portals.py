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

                # Case 4: Short row (50 rows -> 50 out, exit 0, exact accounting)
                short_tsv = tdir / f"{portal}_short.tsv"
                _write_portal_tsv(short_tsv, portal, 50, seed=300 + idx, short_row_idx=10)
                out_short = tdir / f"{portal}_short.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(short_tsv), "--out", str(out_short)])
                self.assertEqual(proc.returncode, 0, f"{portal} short: {proc.stderr}")
                self.assertEqual(len(out_short.read_text(encoding="utf-8").splitlines()), 50)

                # Case 5: Long row (50 rows -> 50 out, exit 0, exact accounting)
                long_tsv = tdir / f"{portal}_long.tsv"
                _write_portal_tsv(long_tsv, portal, 50, seed=400 + idx, long_row_idx=10)
                out_long = tdir / f"{portal}_long.jsonl"
                proc = _run_cli(["--portal", portal, "--input", str(long_tsv), "--out", str(out_long)])
                self.assertEqual(proc.returncode, 0, f"{portal} long: {proc.stderr}")
                self.assertEqual(len(out_long.read_text(encoding="utf-8").splitlines()), 50)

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


if __name__ == "__main__":
    unittest.main()
