"""Synthetic unit tests for pretrained mode: all 51+ parser routes across 7
parsers, all 22+ projection routes, FASTA SHA-256 deduplication (all 5 cases),
genome_calls.jsonl repo-root write refusal, and planted fault kills R03-R16.

All genome IDs, FASTA sequences, determinant tokens, and tool outputs in this
module are synthetic (built by seeded generators in shapes no public database
issues); zero real genomes, genes, variants, or accessions appear here.
"""

from __future__ import annotations

import json
import os
import tempfile
import traceback
import unittest
from pathlib import Path
from unittest import mock

import scripts.bench.pretrained as pretrained_mod
from scripts.bench.pretrained import (
    FinishedRunMark,
    GenomeTask,
    MYKROBE_TOP_STATUS_ALLOWLIST,
    RESFINDER_ENTRY_STATUS_ALLOWLIST,
    RESFINDER_TOP_STATUS_ALLOWLIST,
    TBPROFILER_QC_STATUS_ALLOWLIST,
    TBPROFILER_TOP_STATUS_ALLOWLIST,
    _RESFINDER_ENTRY_NO_CALL_WORDS,
    combine_proxy_calls,
    make_finished_run_mark,
    parse_amrfinderplus_tsv,
    parse_card_rgi_tsv,
    parse_kleborate_tsv,
    parse_mykrobe_json,
    parse_resfinder_json,
    parse_staramr_summary_tsv,
    parse_tbprofiler_json,
    project_onto_external_cohort,
    project_onto_fold_file,
    project_onto_rev14_dataset,
    read_genome_calls_jsonl,
    run_pretrained_unique_genomes,
    write_genome_calls_jsonl,
)
from scripts.bench.protocol import (
    BenchError,
    EXTERNAL_COHORT_FORMAT,
    TIER_PROXY_CLASS,
    TIER_SUPPORTED_PRIMARY,
    TIER_SUPPORTED_UNGRADED,
    TIER_UNSUPPORTED,
    load_adapter,
    load_rev14_m_registry,
    sha256_bytes,
    validate_external_cohort,
    validate_genome_call_record,
)
from scripts.bench.vocab import DRUGS_RS, REPO_ROOT, drug_slug, load_vocabulary
from tests.bench.common import (
    build_synthetic_export,
    build_synthetic_fold_file,
    synthetic_determinants,
    synthetic_genome_ids,
)


class PretrainedParsersTests(unittest.TestCase):
    def test_amrfinderplus_parser_readings_and_r05(self):
        gid = synthetic_genome_ids(1, seed=11)[0]
        toks = synthetic_determinants(5, seed=111)
        tsv = (
            "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"
            f"{toks[0]}\tAMR\tAMR\tcore\tEXACTX\tBETA-LACTAM\tCARBAPENEM\n"
            f"{toks[1]}\tAMR\tPOINT\tcore\tPOINTX\tQUINOLONE\tQUINOLONE\n"
            f"{toks[2]}\tAMR\tAMR\tcore\tPARTIALX\tTETRACYCLINE\tTETRACYCLINE\n"
            f"{toks[3]}\tAMR\tAMR\tplus\tBLASTX\tMACROLIDE\tERYTHROMYCIN\n"
            f"{toks[4]}\tSTRESS\tMETAL\tcore\tEXACTX\tCOLISTIN\tCOLISTIN\n"
        )
        drugs = ["CARBAPENEM", "QUINOLONE", "TETRACYCLINE", "ERYTHROMYCIN", "COLISTIN"]
        mark = make_finished_run_mark(tsv)
        by_def = {
            r["tool_drug"]: r["call"]
            for r in parse_amrfinderplus_tsv(tsv, gid, "escherichia_coli", drugs, "tool_default", finished_mark=mark)
        }
        # Kills R05: non-AMR (STRESS) row for COLISTIN MUST NOT count as R
        self.assertEqual(by_def, {"CARBAPENEM": "R", "QUINOLONE": "R", "TETRACYCLINE": "R", "ERYTHROMYCIN": "S", "COLISTIN": "S"})

        # Under tool_default_intact, PARTIALX becomes no_call (NEVER S!)
        by_intact = {
            r["tool_drug"]: r["call"]
            for r in parse_amrfinderplus_tsv(tsv, gid, "escherichia_coli", drugs, "tool_default_intact", finished_mark=mark)
        }
        self.assertEqual(by_intact["TETRACYCLINE"], "no_call")
        self.assertEqual(by_intact["CARBAPENEM"], "R")

        by_gcore = {
            r["tool_drug"]: r["call"]
            for r in parse_amrfinderplus_tsv(tsv, gid, "escherichia_coli", drugs, "genes_core", finished_mark=mark)
        }
        self.assertEqual(by_gcore["QUINOLONE"], "S")
        self.assertEqual(by_gcore["CARBAPENEM"], "R")

        by_all = {
            r["tool_drug"]: r["call"]
            for r in parse_amrfinderplus_tsv(tsv, gid, "escherichia_coli", drugs, "genes_all_scopes", finished_mark=mark)
        }
        self.assertEqual(by_all["ERYTHROMYCIN"], "R")
        self.assertEqual(by_all["QUINOLONE"], "S")

    def test_resfinder_parser_and_missing_drug_no_call(self):
        gid = synthetic_genome_ids(1, seed=12)[0]
        toks = synthetic_determinants(2, seed=112)
        payload = json.dumps({
            "phenotypes": {
                "ciprofloxacin": {"amr_resistant": True, "seq_regions": [], "point_mutations": [toks[0]]},
                "ampicillin": {"amr_resistant": True, "seq_regions": [toks[1]]},
                "colistin": {"amr_resistant": False, "seq_regions": []},
            }
        })
        mark = make_finished_run_mark(payload)
        recs = {
            r["tool_drug"]: r
            for r in parse_resfinder_json(
                payload, gid, "escherichia_coli", ["ciprofloxacin", "ampicillin", "colistin", "meropenem"],
                "pheno_default", finished_mark=mark,
            )
        }
        self.assertEqual(recs["ciprofloxacin"]["call"], "R")
        self.assertEqual(recs["ampicillin"]["call"], "R")
        self.assertEqual(recs["colistin"]["call"], "S")
        self.assertEqual(recs["meropenem"]["call"], "no_call")

        acq = {
            r["tool_drug"]: r["call"]
            for r in parse_resfinder_json(
                payload, gid, "escherichia_coli", ["ciprofloxacin", "ampicillin"],
                "acquired_only", finished_mark=mark,
            )
        }
        self.assertEqual(acq["ciprofloxacin"], "S")
        self.assertEqual(acq["ampicillin"], "R")

    def test_card_rgi_parser_readings(self):
        gid = synthetic_genome_ids(1, seed=13)[0]
        toks = synthetic_determinants(3, seed=113)
        tsv = (
            "ORF_ID\tCut_Off\tBest_Hit_ARO\tDrug Class\tResistance Mechanism\tAntibiotic\n"
            f"orf1\tPerfect\t{toks[0]}\tcarbapenem\tantibiotic inactivation\tmeropenem\n"
            f"orf2\tStrict\t{toks[1]}\tfluoroquinolone antibiotic\tantibiotic efflux\tciprofloxacin\n"
            f"orf3\tLoose\t{toks[2]}\tpeptide antibiotic\ttarget alteration\tcolistin\n"
        )
        drugs = ["meropenem", "ciprofloxacin", "colistin"]
        mark = make_finished_run_mark(tsv)
        sp = {r["tool_drug"]: r["call"] for r in parse_card_rgi_tsv(tsv, gid, "escherichia_coli", drugs, "strict_perfect", finished_mark=mark)}
        self.assertEqual(sp, {"meropenem": "R", "ciprofloxacin": "R", "colistin": "S"})
        ne = {r["tool_drug"]: r["call"] for r in parse_card_rgi_tsv(tsv, gid, "escherichia_coli", drugs, "strict_perfect_no_efflux", finished_mark=mark)}
        self.assertEqual(ne, {"meropenem": "R", "ciprofloxacin": "S", "colistin": "S"})
        po = {r["tool_drug"]: r["call"] for r in parse_card_rgi_tsv(tsv, gid, "escherichia_coli", drugs, "perfect_only", finished_mark=mark)}
        self.assertEqual(po, {"meropenem": "R", "ciprofloxacin": "S", "colistin": "S"})

    def test_staramr_parser_and_qc_fail_no_call(self):
        gid = synthetic_genome_ids(1, seed=14)[0]
        tsv = f"Isolate ID\tQuality Module\tPredicted Phenotype\n{gid}\tFailed\tampicillin, tetracycline\n"
        mark = make_finished_run_mark(tsv)
        recs = {
            r["tool_drug"]: r
            for r in parse_staramr_summary_tsv(tsv, gid, "salmonella_enterica", ["ampicillin", "ciprofloxacin"], finished_mark=mark)
        }
        self.assertEqual(recs["ampicillin"]["call"], "R")
        self.assertEqual(recs["ciprofloxacin"]["call"], "no_call")

    def test_kleborate_parser_and_r08_and_acquired_only_never_forces_s(self):
        gid = synthetic_genome_ids(1, seed=15)[0]
        toks = synthetic_determinants(2, seed=115)
        tsv = (
            "strain\tspecies\tBla_Carb_acquired\tFlq_mutations\tCol_mutations\tTet_acquired\n"
            f"{gid}\tKlebsiella pneumoniae\t{toks[0]}\t{toks[1]}\t-\tnone\n"
        )
        mark = make_finished_run_mark(tsv)
        recs = {
            r["tool_drug"]: r["call"]
            for r in parse_kleborate_tsv(
                tsv, gid, "klebsiella_pneumoniae",
                ["Bla_Carb_acquired", "Flq_mutations", "Col_mutations", "Tet_acquired", "Fcyn_acquired"],
                "tool_default", finished_mark=mark,
            )
        }
        # Kills R08: 'none' cell counts as S, not R
        self.assertEqual(
            recs,
            {"Bla_Carb_acquired": "R", "Flq_mutations": "R", "Col_mutations": "S", "Tet_acquired": "S", "Fcyn_acquired": "no_call"},
        )
        # Finding 2 (reading forced 1 of 1): acquired_only NEVER forces mutation columns to S!
        acq = {
            r["tool_drug"]: r["call"]
            for r in parse_kleborate_tsv(
                tsv, gid, "klebsiella_pneumoniae",
                ["Bla_Carb_acquired", "Flq_mutations", "Col_mutations"],
                "acquired_only", finished_mark=mark,
            )
        }
        self.assertEqual(acq["Bla_Carb_acquired"], "R")
        self.assertEqual(acq["Flq_mutations"], "no_call")
        self.assertEqual(acq["Col_mutations"], "no_call")

    def test_tbprofiler_parser_grades_r09_50bp_and_r10_coverage(self):
        gid = synthetic_genome_ids(1, seed=16)[0]
        payload = json.dumps({
            "dr_variants": [
                {"type": "missense_variant", "indel_len": 0, "drugs": [{"drug": "rifampicin", "confidence": "Assoc w R"}]},
                {"type": "inframe_deletion", "indel_len": 50, "drugs": [{"drug": "isoniazid", "confidence": "Assoc w R - Interim"}]},
                {"type": "inframe_deletion", "indel_len": 49, "drugs": [{"drug": "streptomycin", "confidence": "Assoc w R"}]},
                {"type": "missense_variant", "indel_len": 0, "drugs": [{"drug": "ethambutol", "confidence": "Uncertain significance"}]},
            ],
            "qc": {
                "status": "pass",
                "target_qc": [
                    {"percent_depth_pass": 85.0, "drugs": ["rifampicin", "pyrazinamide"]},
                    {"percent_depth_pass": 99.9, "drugs": ["kanamycin"]},
                    {"percent_depth_pass": 100.0, "drugs": ["amikacin", "isoniazid", "streptomycin", "ethambutol"]},
                ],
            },
        })
        mark = make_finished_run_mark(payload)
        drugs = ["rifampicin", "isoniazid", "streptomycin", "ethambutol", "pyrazinamide", "kanamycin", "amikacin"]
        wa = {r["tool_drug"]: r["call"] for r in parse_tbprofiler_json(payload, gid, "mycobacterium_tuberculosis", drugs, "who_assoc", finished_mark=mark)}
        # Kills R10: 99.9% coverage -> no_call (NEVER S!), 100.0% -> S, R stands over 85% coverage
        self.assertEqual(
            wa,
            {"rifampicin": "R", "isoniazid": "R", "streptomycin": "R", "ethambutol": "S", "pyrazinamide": "no_call", "kanamycin": "no_call", "amikacin": "S"},
        )

        wao = {r["tool_drug"]: r["call"] for r in parse_tbprofiler_json(payload, gid, "mycobacterium_tuberculosis", drugs, "who_assoc_only", finished_mark=mark)}
        self.assertEqual(wao["isoniazid"], "S")

        td = {r["tool_drug"]: r["call"] for r in parse_tbprofiler_json(payload, gid, "mycobacterium_tuberculosis", drugs, "tool_default", finished_mark=mark)}
        self.assertEqual(td["ethambutol"], "R")

        # Kills R09: 50 bp indel is large (excluded in who_assoc_small), while 49 bp indel stays small (R)
        sm = {r["tool_drug"]: r["call"] for r in parse_tbprofiler_json(payload, gid, "mycobacterium_tuberculosis", drugs, "who_assoc_small", finished_mark=mark)}
        self.assertEqual(sm["isoniazid"], "S")
        self.assertEqual(sm["streptomycin"], "R")

    def test_mykrobe_parser_never_maps_minor_r_or_uncalled_to_s(self):
        gid = synthetic_genome_ids(1, seed=17)[0]
        payload = json.dumps({
            gid: {
                "susceptibility": {
                    "Rifampicin": {"predict": "R"},
                    "Isoniazid": {"predict": "r"},
                    "Ethambutol": {"predict": "N"},
                    "Pyrazinamide": {"predict": "S"},
                }
            }
        })
        mark = make_finished_run_mark(payload)
        recs = {
            r["tool_drug"]: r
            for r in parse_mykrobe_json(
                payload, gid, "mycobacterium_tuberculosis",
                ["Rifampicin", "Isoniazid", "Ethambutol", "Pyrazinamide", "Amikacin"],
                finished_mark=mark,
            )
        }
        self.assertEqual(recs["Rifampicin"]["call"], "R")
        self.assertEqual(recs["Isoniazid"]["call"], "I")
        self.assertEqual(recs["Ethambutol"]["call"], "no_call")
        self.assertEqual(recs["Pyrazinamide"]["call"], "S")
        self.assertEqual(recs["Amikacin"]["call"], "no_call")

    def test_all_51_plus_parser_routes_never_susceptible_without_completed_valid_output(self):
        """Finding 2 (Ruling 161) + Ruling 163 Findings 1 & 2: exhaustively verify 56+
        parser routes across all 7 pretrained parsers using finished-run marks with
        byte count + SHA-256. ZERO routes return 'S'."""
        gid = synthetic_genome_ids(1, seed=99)[0]
        tok = synthetic_determinants(1, seed=199)[0]
        amr_hdr = "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"
        rgi_hdr = "ORF_ID\tCut_Off\tBest_Hit_ARO\tDrug Class\tResistance Mechanism\tAntibiotic\tPercentage Length of Reference Sequence\n"
        star_hdr = "Isolate ID\tQuality Module\tPredicted Phenotype\n"
        kleb_hdr = "strain\tspecies\tBla_Carb_acquired\tFlq_mutations\n"
        ok_tbp_qc = {"status": "pass", "target_qc": [{"percent_depth_pass": 100.0, "drugs": ["rifampicin"]}]}

        def _ok_mark(text: str) -> dict[str, object]:
            return {"finished_mark": make_finished_run_mark(text)}

        # Each entry: (route_name, fn, text, species, drugs, reading, kwargs, expected_call)
        routes = [
            # --- amrfinderplus (8 routes) ---
            ("amr_no_mark", parse_amrfinderplus_tsv, amr_hdr, "escherichia_coli", ["CARBAPENEM"], "tool_default", {}, "failure"),
            ("amr_nonzero_exit", parse_amrfinderplus_tsv, amr_hdr, "escherichia_coli", ["CARBAPENEM"], "tool_default", {"finished_mark": make_finished_run_mark(amr_hdr, exit_code=1)}, "failure"),
            ("amr_empty", parse_amrfinderplus_tsv, "", "escherichia_coli", ["CARBAPENEM"], "tool_default", _ok_mark(""), "failure"),
            ("amr_cut_short", parse_amrfinderplus_tsv, amr_hdr + f"{tok}\tAMR\tAMR\tcore\n", "escherichia_coli", ["CARBAPENEM"], "tool_default", _ok_mark(amr_hdr + f"{tok}\tAMR\tAMR\tcore\n"), "failure"),
            ("amr_error_out", parse_amrfinderplus_tsv, "ERROR: database missing\n", "escherichia_coli", ["CARBAPENEM"], "tool_default", _ok_mark("ERROR: database missing\n"), "failure"),
            ("amr_unsupported", parse_amrfinderplus_tsv, amr_hdr, "mycobacterium_tuberculosis", ["CARBAPENEM"], "tool_default", _ok_mark(amr_hdr), "unsupported"),
            ("amr_partial_no_call", parse_amrfinderplus_tsv, amr_hdr + f"{tok}\tAMR\tAMR\tcore\tPARTIAL_CONTIG_ENDX\tBETA-LACTAM\tCARBAPENEM\n", "escherichia_coli", ["CARBAPENEM"], "tool_default", _ok_mark(amr_hdr + f"{tok}\tAMR\tAMR\tcore\tPARTIAL_CONTIG_ENDX\tBETA-LACTAM\tCARBAPENEM\n"), "no_call"),
            ("amr_intermediate", parse_amrfinderplus_tsv, amr_hdr + f"{tok}\tAMR\tINTERMEDIATE\tcore\tBLASTX\tBETA-LACTAM\tCARBAPENEM\n", "escherichia_coli", ["CARBAPENEM"], "tool_default", _ok_mark(amr_hdr + f"{tok}\tAMR\tINTERMEDIATE\tcore\tBLASTX\tBETA-LACTAM\tCARBAPENEM\n"), "I"),

            # --- card_rgi (8 routes) ---
            ("rgi_no_mark", parse_card_rgi_tsv, rgi_hdr, "escherichia_coli", ["meropenem"], "strict_perfect", {}, "failure"),
            ("rgi_nonzero_exit", parse_card_rgi_tsv, rgi_hdr, "escherichia_coli", ["meropenem"], "strict_perfect", {"finished_mark": make_finished_run_mark(rgi_hdr, exit_code=2)}, "failure"),
            ("rgi_empty", parse_card_rgi_tsv, "", "escherichia_coli", ["meropenem"], "strict_perfect", _ok_mark(""), "failure"),
            ("rgi_cut_short", parse_card_rgi_tsv, rgi_hdr + f"orf1\tStrict\t{tok}\tcarbapenem", "escherichia_coli", ["meropenem"], "strict_perfect", _ok_mark(rgi_hdr + f"orf1\tStrict\t{tok}\tcarbapenem"), "failure"),
            ("rgi_error_out", parse_card_rgi_tsv, rgi_hdr + f"orf1\tError\t{tok}\tcarbapenem\tinactivation\tmeropenem\t100.0\n", "escherichia_coli", ["meropenem"], "strict_perfect", _ok_mark(rgi_hdr + f"orf1\tError\t{tok}\tcarbapenem\tinactivation\tmeropenem\t100.0\n"), "failure"),
            ("rgi_unsupported", parse_card_rgi_tsv, rgi_hdr, "escherichia_coli", ["unknown_drug_token"], "strict_perfect", _ok_mark(rgi_hdr), "unsupported"),
            ("rgi_partial_no_call", parse_card_rgi_tsv, rgi_hdr + f"orf1\tStrict\t{tok}\tcarbapenem\tinactivation\tmeropenem\t55.0\n", "escherichia_coli", ["meropenem"], "strict_perfect", _ok_mark(rgi_hdr + f"orf1\tStrict\t{tok}\tcarbapenem\tinactivation\tmeropenem\t55.0\n"), "no_call"),
            ("rgi_intermediate", parse_card_rgi_tsv, rgi_hdr + f"orf1\tIntermediate\t{tok}\tcarbapenem\tinactivation\tmeropenem\t100.0\n", "escherichia_coli", ["meropenem"], "strict_perfect", _ok_mark(rgi_hdr + f"orf1\tIntermediate\t{tok}\tcarbapenem\tinactivation\tmeropenem\t100.0\n"), "I"),

            # --- staramr (9 routes) ---
            ("star_no_mark", parse_staramr_summary_tsv, star_hdr + f"{gid}\tPassed\tSensitive\n", "salmonella_enterica", ["ampicillin"], "tool_default", {}, "failure"),
            ("star_empty", parse_staramr_summary_tsv, "", "salmonella_enterica", ["ampicillin"], "tool_default", _ok_mark(""), "failure"),
            ("star_header_only", parse_staramr_summary_tsv, star_hdr, "salmonella_enterica", ["ampicillin"], "tool_default", _ok_mark(star_hdr), "failure"),
            ("star_cut_short", parse_staramr_summary_tsv, star_hdr + f"{gid}\tPassed", "salmonella_enterica", ["ampicillin"], "tool_default", _ok_mark(star_hdr + f"{gid}\tPassed"), "failure"),
            ("star_missing_qc", parse_staramr_summary_tsv, star_hdr + f"{gid}\t\tSensitive\n", "salmonella_enterica", ["ampicillin"], "tool_default", _ok_mark(star_hdr + f"{gid}\t\tSensitive\n"), "failure"),
            ("star_empty_pheno", parse_staramr_summary_tsv, star_hdr + f"{gid}\tPassed\t\n", "salmonella_enterica", ["ampicillin"], "tool_default", _ok_mark(star_hdr + f"{gid}\tPassed\t\n"), "failure"),
            ("star_unsupported", parse_staramr_summary_tsv, star_hdr + f"{gid}\tPassed\tSensitive\n", "mycobacterium_tuberculosis", ["ampicillin"], "tool_default", _ok_mark(star_hdr + f"{gid}\tPassed\tSensitive\n"), "unsupported"),
            ("star_qc_no_call", parse_staramr_summary_tsv, star_hdr + f"{gid}\tFailed\tSensitive\n", "salmonella_enterica", ["ampicillin"], "tool_default", _ok_mark(star_hdr + f"{gid}\tFailed\tSensitive\n"), "no_call"),
            ("star_intermediate", parse_staramr_summary_tsv, star_hdr + f"{gid}\tPassed\tampicillin (intermediate)\n", "salmonella_enterica", ["ampicillin"], "tool_default", _ok_mark(star_hdr + f"{gid}\tPassed\tampicillin (intermediate)\n"), "I"),

            # --- kleborate (9 routes) ---
            ("kleb_no_mark", parse_kleborate_tsv, kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t-\t-\n", "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", {}, "failure"),
            ("kleb_empty", parse_kleborate_tsv, "", "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", _ok_mark(""), "failure"),
            ("kleb_header_only", parse_kleborate_tsv, kleb_hdr, "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", _ok_mark(kleb_hdr), "failure"),
            ("kleb_cut_short", parse_kleborate_tsv, kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t-\n", "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", _ok_mark(kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t-\n"), "failure"),
            ("kleb_empty_cell", parse_kleborate_tsv, kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t\t-\n", "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", _ok_mark(kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t\t-\n"), "failure"),
            ("kleb_unsupported", parse_kleborate_tsv, kleb_hdr + f"{gid}\tEscherichia coli\t-\t-\n", "escherichia_coli", ["Bla_Carb_acquired"], "tool_default", _ok_mark(kleb_hdr + f"{gid}\tEscherichia coli\t-\t-\n"), "unsupported"),
            ("kleb_partial_no_call", parse_kleborate_tsv, kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t{tok}?\t-\n", "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", _ok_mark(kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t{tok}?\t-\n"), "no_call"),
            ("kleb_intermediate", parse_kleborate_tsv, kleb_hdr + f"{gid}\tKlebsiella pneumoniae\tintermediate\t-\n", "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", _ok_mark(kleb_hdr + f"{gid}\tKlebsiella pneumoniae\tintermediate\t-\n"), "I"),
            ("kleb_reading_forced", parse_kleborate_tsv, kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t-\t-\n", "klebsiella_pneumoniae", ["Flq_mutations"], "acquired_only", _ok_mark(kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t-\t-\n"), "no_call"),

            # --- resfinder_pointfinder (8 routes) ---
            ("resf_no_mark", parse_resfinder_json, json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False}}}), "escherichia_coli", ["ampicillin"], "pheno_default", {}, "failure"),
            ("resf_empty", parse_resfinder_json, "", "escherichia_coli", ["ampicillin"], "pheno_default", _ok_mark(""), "failure"),
            ("resf_cut_short", parse_resfinder_json, '{"phenotypes": {"ampicillin": ', "escherichia_coli", ["ampicillin"], "pheno_default", _ok_mark('{"phenotypes": {"ampicillin": '), "failure"),
            ("resf_error_json", parse_resfinder_json, json.dumps({"error": "blast failed"}), "escherichia_coli", ["ampicillin"], "pheno_default", _ok_mark(json.dumps({"error": "blast failed"})), "failure"),
            ("resf_empty_phenos", parse_resfinder_json, json.dumps({"phenotypes": {}}), "escherichia_coli", ["ampicillin"], "pheno_default", _ok_mark(json.dumps({"phenotypes": {}})), "failure"),
            ("resf_unsupported", parse_resfinder_json, json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False, "amr_species_relevant": False}}}), "escherichia_coli", ["ampicillin"], "pheno_default", _ok_mark(json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False, "amr_species_relevant": False}}})), "unsupported"),
            ("resf_absent_no_call", parse_resfinder_json, json.dumps({"phenotypes": {"colistin": {"amr_resistant": False}}}), "escherichia_coli", ["ampicillin"], "pheno_default", _ok_mark(json.dumps({"phenotypes": {"colistin": {"amr_resistant": False}}})), "no_call"),
            ("resf_intermediate", parse_resfinder_json, json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False, "status": "intermediate"}}}), "escherichia_coli", ["ampicillin"], "pheno_default", _ok_mark(json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False, "status": "intermediate"}}})), "I"),

            # --- tbprofiler (8 routes) ---
            ("tbp_no_mark", parse_tbprofiler_json, json.dumps({"dr_variants": [], "qc": ok_tbp_qc}), "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", {}, "failure"),
            ("tbp_empty", parse_tbprofiler_json, "", "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", _ok_mark(""), "failure"),
            ("tbp_cut_short", parse_tbprofiler_json, '{"dr_variants": [', "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", _ok_mark('{"dr_variants": ['), "failure"),
            ("tbp_missing_qc", parse_tbprofiler_json, json.dumps({"dr_variants": []}), "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", _ok_mark(json.dumps({"dr_variants": []})), "failure"),
            ("tbp_error_status", parse_tbprofiler_json, json.dumps({"dr_variants": [], "qc": {"status": "failed", "target_qc": ok_tbp_qc["target_qc"]}}), "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", _ok_mark(json.dumps({"dr_variants": [], "qc": {"status": "failed", "target_qc": ok_tbp_qc["target_qc"]}})), "failure"),
            ("tbp_unsupported", parse_tbprofiler_json, json.dumps({"dr_variants": [], "qc": ok_tbp_qc}), "escherichia_coli", ["rifampicin"], "who_assoc", _ok_mark(json.dumps({"dr_variants": [], "qc": ok_tbp_qc})), "unsupported"),
            ("tbp_partial_cov", parse_tbprofiler_json, json.dumps({"dr_variants": [], "qc": {"status": "pass", "target_qc": [{"percent_depth_pass": 90.0, "drugs": ["rifampicin"]}]}}), "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", _ok_mark(json.dumps({"dr_variants": [], "qc": {"status": "pass", "target_qc": [{"percent_depth_pass": 90.0, "drugs": ["rifampicin"]}]}})), "no_call"),
            ("tbp_intermediate", parse_tbprofiler_json, json.dumps({"dr_variants": [{"type": "missense", "indel_len": 0, "drugs": [{"drug": "rifampicin", "confidence": "intermediate"}]}], "qc": ok_tbp_qc}), "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", _ok_mark(json.dumps({"dr_variants": [{"type": "missense", "indel_len": 0, "drugs": [{"drug": "rifampicin", "confidence": "intermediate"}]}], "qc": ok_tbp_qc})), "I"),

            # --- mykrobe (8 routes) ---
            ("myk_no_mark", parse_mykrobe_json, json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "S"}}}}), "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default", {}, "failure"),
            ("myk_empty", parse_mykrobe_json, "", "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default", _ok_mark(""), "failure"),
            ("myk_cut_short", parse_mykrobe_json, '{"' + gid + '": {"susceptibility": {', "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default", _ok_mark('{"' + gid + '": {"susceptibility": {'), "failure"),
            ("myk_empty_susc", parse_mykrobe_json, json.dumps({gid: {"susceptibility": {}}}), "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default", _ok_mark(json.dumps({gid: {"susceptibility": {}}})), "failure"),
            ("myk_unknown_tok", parse_mykrobe_json, json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "X_ERR"}}}}), "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default", _ok_mark(json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "X_ERR"}}}})), "failure"),
            ("myk_unsupported", parse_mykrobe_json, json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "S"}}}}), "salmonella_enterica", ["Rifampicin"], "tool_default", _ok_mark(json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "S"}}}})), "unsupported"),
            ("myk_uncalled_n", parse_mykrobe_json, json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "N"}}}}), "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default", _ok_mark(json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "N"}}}})), "no_call"),
            ("myk_minor_r", parse_mykrobe_json, json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "r"}}}}), "mycobacterium_tuberculosis", ["Rifampicin"], "strict_r_only", _ok_mark(json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "r"}}}})), "I"),
        ]
        self.assertGreaterEqual(len(routes), 56)
        for name, fn, text, sp, drugs, reading, kwargs, expected in routes:
            with self.subTest(route=name):
                recs = fn(text, gid, sp, drugs, reading, **kwargs)
                self.assertEqual(len(recs), 1, name)
                rec = recs[0]
                validate_genome_call_record(rec)
                self.assertNotEqual(rec["call"], "S", f"{name} must NEVER return S")
                self.assertEqual(rec["call"], expected, f"{name}: got {rec['call']!r}, want {expected!r}")
                self.assertTrue(bool(rec.get("reason")), f"{name} missing reason")

    def test_finding1_finished_mark_digest_byte_count_and_row_boundary_cuts(self):
        """Ruling 163 Finding 1: every TSV parser cut at a row boundary just before a
        drug's row (against original finished mark's byte_count + SHA-256) reads failure,
        same-length byte tampering reads failure, and any mark lacking digest/byte_count
        reads failure across all 7 parsers."""
        gid = synthetic_genome_ids(1, seed=18)[0]
        toks = synthetic_determinants(2, seed=118)

        # 1. Row-boundary truncation tests for all 4 TSV parsers
        amr_hdr = "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"
        amr_row1 = f"{toks[0]}\tAMR\tAMR\tcore\tEXACTX\tBETA-LACTAM\tCARBAPENEM\n"
        amr_row2 = f"{toks[1]}\tAMR\tAMR\tcore\tEXACTX\tTETRACYCLINE\tTETRACYCLINE\n"
        amr_full = amr_hdr + amr_row1 + amr_row2
        amr_cut = amr_hdr + amr_row1  # Cut cleanly at row boundary just before TETRACYCLINE row!
        amr_mark = make_finished_run_mark(amr_full)
        amr_recs = {
            r["tool_drug"]: r
            for r in parse_amrfinderplus_tsv(
                amr_cut, gid, "escherichia_coli", ["CARBAPENEM", "TETRACYCLINE"], "tool_default", finished_mark=amr_mark
            )
        }
        self.assertEqual(amr_recs["TETRACYCLINE"]["call"], "failure")
        self.assertEqual(amr_recs["CARBAPENEM"]["call"], "failure")
        self.assertEqual(amr_recs["TETRACYCLINE"]["reason"], "output_byte_count_mismatch")
        # Same byte length, 1 byte altered -> sha256 mismatch -> failure
        amr_tampered = amr_full.replace("EXACTX", "EXACTY", 1)
        self.assertEqual(len(amr_tampered.encode("utf-8")), amr_mark.output_byte_count)
        amr_tamp_recs = parse_amrfinderplus_tsv(
            amr_tampered, gid, "escherichia_coli", ["TETRACYCLINE"], "tool_default", finished_mark=amr_mark
        )
        self.assertEqual(amr_tamp_recs[0]["call"], "failure")
        self.assertEqual(amr_tamp_recs[0]["reason"], "output_sha256_mismatch")

        rgi_hdr = "ORF_ID\tCut_Off\tBest_Hit_ARO\tDrug Class\tResistance Mechanism\tAntibiotic\n"
        rgi_row1 = f"orf1\tPerfect\t{toks[0]}\tcarbapenem\tantibiotic inactivation\tmeropenem\n"
        rgi_row2 = f"orf2\tStrict\t{toks[1]}\tfluoroquinolone antibiotic\ttarget alteration\tciprofloxacin\n"
        rgi_full = rgi_hdr + rgi_row1 + rgi_row2
        rgi_cut = rgi_hdr + rgi_row1  # Cut cleanly at row boundary just before ciprofloxacin row!
        rgi_mark = make_finished_run_mark(rgi_full)
        rgi_recs = {
            r["tool_drug"]: r
            for r in parse_card_rgi_tsv(
                rgi_cut, gid, "escherichia_coli", ["meropenem", "ciprofloxacin"], "strict_perfect", finished_mark=rgi_mark
            )
        }
        self.assertEqual(rgi_recs["ciprofloxacin"]["call"], "failure")
        self.assertEqual(rgi_recs["ciprofloxacin"]["reason"], "output_byte_count_mismatch")

        star_hdr = "Isolate ID\tQuality Module\tPredicted Phenotype\n"
        star_full = star_hdr + f"{gid}\tPassed\tampicillin\n"
        star_cut = star_hdr  # Cut at row boundary right before the isolate's drug row
        star_mark = make_finished_run_mark(star_full)
        star_recs = parse_staramr_summary_tsv(
            star_cut, gid, "salmonella_enterica", ["ampicillin"], "tool_default", finished_mark=star_mark
        )
        self.assertEqual(star_recs[0]["call"], "failure")
        self.assertEqual(star_recs[0]["reason"], "output_byte_count_mismatch")

        kleb_hdr = "strain\tspecies\tBla_Carb_acquired\tFlq_mutations\n"
        kleb_full = kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t{toks[0]}\t-\n"
        kleb_cut = kleb_hdr  # Cut at row boundary right before the isolate's row
        kleb_mark = make_finished_run_mark(kleb_full)
        kleb_recs = parse_kleborate_tsv(
            kleb_cut, gid, "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default", finished_mark=kleb_mark
        )
        self.assertEqual(kleb_recs[0]["call"], "failure")
        self.assertEqual(kleb_recs[0]["reason"], "output_byte_count_mismatch")

        # 2. A finished mark with NO digest or NO byte count reads failure on ALL 7 parsers
        resf_full = json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False}}})
        tbp_full = json.dumps({
            "dr_variants": [],
            "qc": {"status": "pass", "target_qc": [{"percent_depth_pass": 100.0, "drugs": ["rifampicin"]}]},
        })
        myk_full = json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "S"}}}})
        all_7 = [
            ("amrfinderplus", parse_amrfinderplus_tsv, amr_full, "escherichia_coli", ["CARBAPENEM"], "tool_default"),
            ("card_rgi", parse_card_rgi_tsv, rgi_full, "escherichia_coli", ["meropenem"], "strict_perfect"),
            ("staramr", parse_staramr_summary_tsv, star_full, "salmonella_enterica", ["ampicillin"], "tool_default"),
            ("kleborate", parse_kleborate_tsv, kleb_full, "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default"),
            ("resfinder", parse_resfinder_json, resf_full, "escherichia_coli", ["ampicillin"], "pheno_default"),
            ("tbprofiler", parse_tbprofiler_json, tbp_full, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc"),
            ("mykrobe", parse_mykrobe_json, myk_full, "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default"),
        ]
        for tool_name, fn, text, sp, drugs, reading in all_7:
            raw = text.encode("utf-8")
            with self.subTest(tool=tool_name, case="run_completed_no_digest"):
                recs = fn(text, gid, sp, drugs, reading, run_completed=True, exit_code=0)
                self.assertEqual(recs[0]["call"], "failure")
            with self.subTest(tool=tool_name, case="mark_without_sha256"):
                bad_mark = FinishedRunMark(run_completed=True, exit_code=0, output_byte_count=len(raw), output_sha256=None)
                recs = fn(text, gid, sp, drugs, reading, finished_mark=bad_mark)
                self.assertEqual(recs[0]["call"], "failure")
            with self.subTest(tool=tool_name, case="mark_without_byte_count"):
                bad_mark = FinishedRunMark(run_completed=True, exit_code=0, output_byte_count=None, output_sha256=sha256_bytes(raw))
                recs = fn(text, gid, sp, drugs, reading, finished_mark=bad_mark)
                self.assertEqual(recs[0]["call"], "failure")
            with self.subTest(tool=tool_name, case="dict_mark_valid"):
                dict_mark = {"run_completed": True, "exit_code": 0, "byte_count": len(raw), "sha256": sha256_bytes(raw)}
                recs = fn(text, gid, sp, drugs, reading, finished_mark=dict_mark)
                self.assertIn(recs[0]["call"], ("R", "S"))

    def test_finding2_tbprofiler_qc_statuses_blank_missing_target_qc_and_missing_drug_cov_kills_n54(self):
        """Ruling 163 Finding 2 + kills planted fault N54:
        - qc.status in (incomplete, crash, crashed, aborted, error, failed, failure) -> failure
        - blank / whitespace / missing qc.status -> failure
        - missing or empty target_qc -> failure
        - drug with no coverage row in target_qc -> no_call (NEVER S!)"""
        gid = synthetic_genome_ids(1, seed=19)[0]
        base_tqc = [{"percent_depth_pass": 100.0, "drugs": ["rifampicin"]}]

        for bad_status in ("incomplete", "crash", "crashed", "aborted", "error", "failed", "failure", "", "   ", None):
            with self.subTest(qc_status=bad_status):
                qc_obj: dict[str, object] = {"target_qc": base_tqc}
                if bad_status is not None:
                    qc_obj["status"] = bad_status
                payload = json.dumps({"dr_variants": [], "qc": qc_obj})
                recs = parse_tbprofiler_json(
                    payload, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc",
                    finished_mark=make_finished_run_mark(payload),
                )
                self.assertEqual(recs[0]["call"], "failure")

        # Missing target_qc block -> failure
        for bad_qc in ({"status": "pass"}, {"status": "pass", "target_qc": None}, {"status": "pass", "target_qc": []}):
            with self.subTest(qc=bad_qc):
                payload = json.dumps({"dr_variants": [], "qc": bad_qc})
                recs = parse_tbprofiler_json(
                    payload, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc",
                    finished_mark=make_finished_run_mark(payload),
                )
                self.assertEqual(recs[0]["call"], "failure")

        # Drug with NO coverage row in target_qc -> no_call (NEVER S!), while covered drug -> S
        payload_cov = json.dumps({
            "dr_variants": [],
            "qc": {
                "status": "pass",
                "target_qc": [{"percent_depth_pass": 100.0, "drugs": ["amikacin"]}],
            },
        })
        recs_cov = {
            r["tool_drug"]: r
            for r in parse_tbprofiler_json(
                payload_cov, gid, "mycobacterium_tuberculosis", ["rifampicin", "amikacin"], "who_assoc",
                finished_mark=make_finished_run_mark(payload_cov),
            )
        }
        self.assertEqual(recs_cov["rifampicin"]["call"], "no_call")
        self.assertEqual(recs_cov["rifampicin"]["reason"], "missing_target_coverage_row")
        self.assertEqual(recs_cov["amikacin"]["call"], "S")

    def test_new_planted_faults_n13_n15_n16_n17_n18_n52_n53(self):
        """Ruling 163 Finding 16: kills planted faults N13, N15, N16, N17, N18, N52, N53."""
        gid = synthetic_genome_ids(1, seed=20)[0]
        tok = synthetic_determinants(1, seed=120)[0]

        # Kills N13: TSV with complete-column row missing ONLY trailing newline -> failure (NEVER S!)
        amr_no_nl = (
            "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"
            f"{tok}\tAMR\tAMR\tcore\tEXACTX\tBETA-LACTAM\tCARBAPENEM"
        )
        r_n13 = parse_amrfinderplus_tsv(
            amr_no_nl, gid, "escherichia_coli", ["TETRACYCLINE"], "tool_default",
            finished_mark=make_finished_run_mark(amr_no_nl),
        )
        self.assertEqual(r_n13[0]["call"], "failure")
        self.assertEqual(r_n13[0]["reason"], "amrfinderplus_truncated_tsv_no_trailing_newline")

        # Kills N15: duplicate TSV header column -> failure (NEVER R/S!)
        amr_dup_hdr = (
            "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tClass\tSubclass\n"
            f"{tok}\tAMR\tAMR\tcore\tEXACTX\tBETA-LACTAM\tBETA-LACTAM\tCARBAPENEM\n"
        )
        r_n15 = parse_amrfinderplus_tsv(
            amr_dup_hdr, gid, "escherichia_coli", ["CARBAPENEM"], "tool_default",
            finished_mark=make_finished_run_mark(amr_dup_hdr),
        )
        self.assertEqual(r_n15[0]["call"], "failure")
        self.assertEqual(r_n15[0]["reason"], "amrfinderplus_duplicate_tsv_header_column")

        # Kills N16: non-finite NaN constant inside ResFinder JSON -> failure (NEVER S!)
        resf_nan = '{"phenotypes": {"ampicillin": {"amr_resistant": false, "score": NaN}}}'
        r_n16 = parse_resfinder_json(
            resf_nan, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
            finished_mark=make_finished_run_mark(resf_nan),
        )
        self.assertEqual(r_n16[0]["call"], "failure")

        # Kills N17: ResFinder JSON with `errors` key or `traceback` key -> failure (NEVER S!)
        for err_key, err_val in (("errors", ["blast_failed"]), ("traceback", "Traceback: err")):
            with self.subTest(key=err_key):
                payload = json.dumps({err_key: err_val, "phenotypes": {"ampicillin": {"amr_resistant": False}}})
                recs = parse_resfinder_json(
                    payload, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
                    finished_mark=make_finished_run_mark(payload),
                )
                self.assertEqual(recs[0]["call"], "failure")

        # Kills N18: ResFinder JSON with status aborted/incomplete/crash/crashed -> failure (NEVER S!)
        for st in ("aborted", "incomplete", "crash", "crashed"):
            with self.subTest(status=st):
                payload = json.dumps({"status": st, "phenotypes": {"ampicillin": {"amr_resistant": False}}})
                recs = parse_resfinder_json(
                    payload, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
                    finished_mark=make_finished_run_mark(payload),
                )
                self.assertEqual(recs[0]["call"], "failure")

        # Kills N52: StarAMR summary TSV with 2 rows -> failure (NEVER S!)
        star_2rows = (
            "Isolate ID\tQuality Module\tPredicted Phenotype\n"
            f"{gid}\tPassed\tSensitive\n"
            f"{gid}_2\tPassed\tSensitive\n"
        )
        r_n52 = parse_staramr_summary_tsv(
            star_2rows, gid, "salmonella_enterica", ["ampicillin"], "tool_default",
            finished_mark=make_finished_run_mark(star_2rows),
        )
        self.assertEqual(r_n52[0]["call"], "failure")
        self.assertIn("expected_1_row_got_2", r_n52[0]["reason"])

        # Kills N53: Kleborate TSV with 2 rows -> failure (NEVER S!)
        kleb_2rows = (
            "strain\tspecies\tBla_Carb_acquired\n"
            f"{gid}\tKlebsiella pneumoniae\t-\n"
            f"{gid}_2\tKlebsiella pneumoniae\t-\n"
        )
        r_n53 = parse_kleborate_tsv(
            kleb_2rows, gid, "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default",
            finished_mark=make_finished_run_mark(kleb_2rows),
        )
        self.assertEqual(r_n53[0]["call"], "failure")
        self.assertIn("expected_1_row_got_2", r_n53[0]["reason"])

    def test_ruling165_finding2_and_p1_p2_p3_finished_mark_exit_code_completion_and_conflict(self):
        """Ruling 165 Finding 2 + kills P1 (F23), P2 (F24), and P3 (F27):
        - dict mark lacking exit_code (or exit_code=None/bool/str) reads failure on all 7 parsers,
        - make_finished_run_mark(..., run_completed=False) reads failure (kills P1 / F23),
        - dict mark lacking run_completed (or run_completed=None/1) reads failure (kills P2 / F24),
        - mark digest disagreeing with caller's output_sha256 reads failure (kills P3 / F27)."""
        gid = synthetic_genome_ids(1, seed=21)[0]
        tok = synthetic_determinants(1, seed=121)[0]
        amr_full = (
            "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"
            f"{tok}\tAMR\tAMR\tcore\tEXACTX\tBETA-LACTAM\tCARBAPENEM\n"
        )
        rgi_full = (
            "ORF_ID\tCut_Off\tBest_Hit_ARO\tDrug Class\tResistance Mechanism\tAntibiotic\n"
            f"orf1\tPerfect\t{tok}\tcarbapenem\tantibiotic inactivation\tmeropenem\n"
        )
        star_full = f"Isolate ID\tQuality Module\tPredicted Phenotype\n{gid}\tPassed\tSensitive\n"
        kleb_full = f"strain\tspecies\tBla_Carb_acquired\n{gid}\tKlebsiella pneumoniae\t-\n"
        resf_full = json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False}}})
        tbp_full = json.dumps({
            "dr_variants": [],
            "qc": {"status": "pass", "target_qc": [{"percent_depth_pass": 100.0, "drugs": ["rifampicin"]}]},
        })
        myk_full = json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "S"}}}})
        all_7 = [
            ("amrfinderplus", parse_amrfinderplus_tsv, amr_full, "escherichia_coli", ["CARBAPENEM"], "tool_default"),
            ("card_rgi", parse_card_rgi_tsv, rgi_full, "escherichia_coli", ["meropenem"], "strict_perfect"),
            ("staramr", parse_staramr_summary_tsv, star_full, "salmonella_enterica", ["ampicillin"], "tool_default"),
            ("kleborate", parse_kleborate_tsv, kleb_full, "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default"),
            ("resfinder", parse_resfinder_json, resf_full, "escherichia_coli", ["ampicillin"], "pheno_default"),
            ("tbprofiler", parse_tbprofiler_json, tbp_full, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc"),
            ("mykrobe", parse_mykrobe_json, myk_full, "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default"),
        ]
        self.assertEqual(len(all_7), 7)

        for tool_name, fn, text, sp, drugs, reading in all_7:
            raw = text.encode("utf-8")
            digest = sha256_bytes(raw)
            # Finding 2: dict mark lacking exit_code -> failure on ALL 7 parsers
            with self.subTest(tool=tool_name, case="dict_missing_exit_code"):
                recs = fn(
                    text, gid, sp, drugs, reading,
                    finished_mark={"run_completed": True, "byte_count": len(raw), "sha256": digest},
                )
                self.assertEqual(recs[0]["call"], "failure")
                self.assertEqual(recs[0]["reason"], "finished_mark_missing_exit_code")
            # Finding 2: dict mark with exit_code=None / False / "0" -> failure
            for bad_exit in (None, False, "0"):
                with self.subTest(tool=tool_name, case=f"dict_bad_exit_{bad_exit!r}"):
                    recs = fn(
                        text, gid, sp, drugs, reading,
                        finished_mark={"run_completed": True, "exit_code": bad_exit, "byte_count": len(raw), "sha256": digest},
                    )
                    self.assertEqual(recs[0]["call"], "failure")
            # Finding 2: keyword args without exit_code -> failure
            with self.subTest(tool=tool_name, case="kwargs_missing_exit_code"):
                recs = fn(
                    text, gid, sp, drugs, reading,
                    run_completed=True, output_byte_count=len(raw), output_sha256=digest,
                )
                self.assertEqual(recs[0]["call"], "failure")
                self.assertEqual(recs[0]["reason"], "finished_mark_missing_exit_code")
            # Kills P1 (F23): make_finished_run_mark(..., run_completed=False) -> failure
            with self.subTest(tool=tool_name, case="p1_make_mark_not_completed"):
                mark_false = make_finished_run_mark(text, run_completed=False)
                self.assertFalse(mark_false.run_completed)
                recs = fn(text, gid, sp, drugs, reading, finished_mark=mark_false)
                self.assertEqual(recs[0]["call"], "failure")
                self.assertEqual(recs[0]["reason"], "tool_run_not_completed")
            # Kills P2 (F24): dict mark lacking run_completed (or None / 1) -> failure
            for bad_comp_mark in (
                {"exit_code": 0, "byte_count": len(raw), "sha256": digest},
                {"run_completed": None, "exit_code": 0, "byte_count": len(raw), "sha256": digest},
                {"run_completed": 1, "exit_code": 0, "byte_count": len(raw), "sha256": digest},
            ):
                with self.subTest(tool=tool_name, case=f"p2_dict_completed_{bad_comp_mark.get('run_completed')!r}"):
                    recs = fn(text, gid, sp, drugs, reading, finished_mark=bad_comp_mark)
                    self.assertEqual(recs[0]["call"], "failure")
                    self.assertEqual(recs[0]["reason"], "tool_run_not_completed")
            # Kills P3 (F27): finished_mark digest disagreeing with caller's output_sha256 -> failure
            with self.subTest(tool=tool_name, case="p3_conflicting_sha256"):
                bad_sha_mark = FinishedRunMark(
                    run_completed=True, exit_code=0, output_byte_count=len(raw), output_sha256="0" * 64
                )
                recs = fn(text, gid, sp, drugs, reading, finished_mark=bad_sha_mark, output_sha256=digest)
                self.assertEqual(recs[0]["call"], "failure")
                self.assertEqual(recs[0]["reason"], "conflicting_finished_run_mark")
            with self.subTest(tool=tool_name, case="conflicting_byte_count_and_exit"):
                bad_len_mark = FinishedRunMark(
                    run_completed=True, exit_code=0, output_byte_count=len(raw) + 1, output_sha256=digest
                )
                recs_len = fn(text, gid, sp, drugs, reading, finished_mark=bad_len_mark, output_byte_count=len(raw))
                self.assertEqual(recs_len[0]["call"], "failure")
                self.assertEqual(recs_len[0]["reason"], "conflicting_finished_run_mark")
                bad_ex_mark = FinishedRunMark(
                    run_completed=True, exit_code=1, output_byte_count=len(raw), output_sha256=digest
                )
                recs_ex = fn(text, gid, sp, drugs, reading, finished_mark=bad_ex_mark, exit_code=0)
                self.assertEqual(recs_ex[0]["call"], "failure")
                self.assertEqual(recs_ex[0]["reason"], "conflicting_finished_run_mark")

    def test_ruling165_finding3_and_p4_five_status_field_allowlists_100_checks(self):
        """Ruling 165 Finding 3 + kills P4 (F29):
        - Named allow-lists of success words govern all 5 JSON status fields (no deny-list).
        - 20 synthetic failure words x 5 status fields = 100 checks all read failure.
        - Upper/mixed-case failure words (FAILED, Error, ABORTED) read failure, while
          upper/mixed-case success words (OK, Pass, PASSED, Success) read S (kills F29).
        - Blank/non-string status values read failure; absent top-level status keeps today's reading."""
        self.assertFalse(hasattr(pretrained_mod, "_FAILURE_STATUS_WORDS"))
        for allowlist in (
            RESFINDER_TOP_STATUS_ALLOWLIST,
            TBPROFILER_TOP_STATUS_ALLOWLIST,
            MYKROBE_TOP_STATUS_ALLOWLIST,
            RESFINDER_ENTRY_STATUS_ALLOWLIST,
            TBPROFILER_QC_STATUS_ALLOWLIST,
        ):
            self.assertIn("ok", allowlist)
            self.assertIn("pass", allowlist)
            self.assertNotIn("failed", allowlist)
            self.assertNotIn("warning", allowlist)

        gid = synthetic_genome_ids(1, seed=22)[0]
        base_tqc = [{"percent_depth_pass": 100.0, "drugs": ["rifampicin"]}]

        def _run_field(field_name: str, status_val: object) -> list[dict[str, object]]:
            if field_name == "resfinder_top":
                payload = json.dumps({"status": status_val, "phenotypes": {"ampicillin": {"amr_resistant": False}}})
                return parse_resfinder_json(
                    payload, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
                    finished_mark=make_finished_run_mark(payload),
                )
            if field_name == "tbprofiler_top":
                payload = json.dumps({"status": status_val, "dr_variants": [], "qc": {"status": "pass", "target_qc": base_tqc}})
                return parse_tbprofiler_json(
                    payload, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc",
                    finished_mark=make_finished_run_mark(payload),
                )
            if field_name == "mykrobe_top":
                payload = json.dumps({"status": status_val, gid: {"susceptibility": {"Rifampicin": {"predict": "S"}}}})
                return parse_mykrobe_json(
                    payload, gid, "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default",
                    finished_mark=make_finished_run_mark(payload),
                )
            if field_name == "resfinder_entry":
                payload = json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False, "status": status_val}}})
                return parse_resfinder_json(
                    payload, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
                    finished_mark=make_finished_run_mark(payload),
                )
            if field_name == "tbprofiler_qc":
                payload = json.dumps({"dr_variants": [], "qc": {"status": status_val, "target_qc": base_tqc}})
                return parse_tbprofiler_json(
                    payload, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc",
                    finished_mark=make_finished_run_mark(payload),
                )
            raise AssertionError(field_name)

        five_fields = (
            "resfinder_top",
            "tbprofiler_top",
            "mykrobe_top",
            "resfinder_entry",
            "tbprofiler_qc",
        )
        twenty_failure_words = (
            "failed",
            "failure",
            "error",
            "aborted",
            "incomplete",
            "crash",
            "crashed",
            "timeout",
            "timed_out",
            "killed",
            "oom_killed",
            "segfault",
            "terminated",
            "cancelled",
            "interrupted",
            "halted",
            "corrupt",
            "truncated",
            "warning",
            "unknown",
        )
        self.assertEqual(len(five_fields), 5)
        self.assertEqual(len(twenty_failure_words), 20)

        # 5 fields x 20 synthetic failure words = 100 checks -> every single one reads failure
        checks = 0
        for fname in five_fields:
            for word in twenty_failure_words:
                checks += 1
                with self.subTest(field=fname, failure_word=word):
                    recs = _run_field(fname, word)
                    self.assertEqual(recs[0]["call"], "failure")
                    self.assertTrue(bool(recs[0].get("reason")))
        self.assertEqual(checks, 100)

        # Upper/mixed-case failure words + blank/non-string -> failure on all 5 fields
        for fname in five_fields:
            for bad_val in ("FAILED", "Error", "ABORTED", "  Timed_Out  ", "", "   ", None, 123):
                with self.subTest(field=fname, bad_val=bad_val):
                    recs = _run_field(fname, bad_val)
                    self.assertEqual(recs[0]["call"], "failure")

        # Upper/mixed-case SUCCESS words -> S on all 5 fields (directly kills dropping .lower() / .strip()!)
        for fname in five_fields:
            for ok_val in ("OK", "Pass", "PASSED", "Success", "  Completed  "):
                with self.subTest(field=fname, ok_val=ok_val):
                    recs = _run_field(fname, ok_val)
                    self.assertEqual(recs[0]["call"], "S")

        # Absent top-level status keeps today's reading (S) on all 3 JSON parsers
        resf_abs = json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False}}})
        self.assertEqual(
            parse_resfinder_json(resf_abs, gid, "escherichia_coli", ["ampicillin"], "pheno_default", finished_mark=make_finished_run_mark(resf_abs))[0]["call"],
            "S",
        )
        tbp_abs = json.dumps({"dr_variants": [], "qc": {"status": "pass", "target_qc": base_tqc}})
        self.assertEqual(
            parse_tbprofiler_json(tbp_abs, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", finished_mark=make_finished_run_mark(tbp_abs))[0]["call"],
            "S",
        )
        myk_abs = json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "S"}}}})
        self.assertEqual(
            parse_mykrobe_json(myk_abs, gid, "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default", finished_mark=make_finished_run_mark(myk_abs))[0]["call"],
            "S",
        )

        # Optional per-row target_qc.status also enforces TBPROFILER_QC_STATUS_ALLOWLIST
        tbp_row_bad = json.dumps({
            "dr_variants": [],
            "qc": {"status": "pass", "target_qc": [{"status": "timeout", "percent_depth_pass": 100.0, "drugs": ["rifampicin"]}]},
        })
        self.assertEqual(
            parse_tbprofiler_json(tbp_row_bad, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", finished_mark=make_finished_run_mark(tbp_row_bad))[0]["call"],
            "failure",
        )
        tbp_row_ok = json.dumps({
            "dr_variants": [],
            "qc": {"status": "pass", "target_qc": [{"status": "PASS", "percent_depth_pass": 100.0, "drugs": ["rifampicin"]}]},
        })
        self.assertEqual(
            parse_tbprofiler_json(tbp_row_ok, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc", finished_mark=make_finished_run_mark(tbp_row_ok))[0]["call"],
            "S",
        )

    def test_ruling169_mykrobe_exact_genome_id_lookup_9_shapes_kills_x37_x38(self):
        """Ruling 169 Item 1 + kills X37 and X38: Mykrobe requires exact doc[genome_id]
        dict lookup with zero lone-entry fallback. Verifies 3 shapes with genome_id
        read genome_id's exact calls and 6 shapes without genome_id (plus non-dict
        genome_id values) read failure ('mykrobe_missing_sample_entry') on every drug."""
        gid = synthetic_genome_ids(1, seed=23)[0]
        drugs = ["Rifampicin", "Isoniazid", "Pyrazinamide"]
        sample_doc = {
            "susceptibility": {
                "Rifampicin": {"predict": "R"},
                "Isoniazid": {"predict": "S"},
                "Pyrazinamide": {"predict": "r"},
            }
        }
        other_doc = {
            "susceptibility": {
                "Rifampicin": {"predict": "S"},
                "Isoniazid": {"predict": "R"},
                "Pyrazinamide": {"predict": "S"},
            }
        }
        other_doc2 = {
            "susceptibility": {
                "Rifampicin": {"predict": "S"},
                "Isoniazid": {"predict": "S"},
                "Pyrazinamide": {"predict": "S"},
            }
        }

        # 3 shapes WITH genome_id's key -> read genome_id's exact calls (kills X38)
        valid_shapes = [
            ("1_alone", {gid: sample_doc}),
            ("2_status_and_gid", {"status": "ok", gid: sample_doc}),
            ("3_gid_and_other", {gid: sample_doc, "other_sample": other_doc}),
            ("3b_other_first_then_gid", {"other_sample": other_doc, gid: sample_doc}),
        ]
        for shape_name, doc in valid_shapes:
            with self.subTest(shape=shape_name):
                payload = json.dumps(doc)
                recs = {
                    r["tool_drug"]: r
                    for r in parse_mykrobe_json(
                        payload, gid, "mycobacterium_tuberculosis", drugs, "tool_default",
                        finished_mark=make_finished_run_mark(payload),
                    )
                }
                self.assertEqual(recs["Rifampicin"]["call"], "R")
                self.assertEqual(recs["Isoniazid"]["call"], "S")
                self.assertEqual(recs["Pyrazinamide"]["call"], "I")

        # 6 shapes WITHOUT genome_id's key (including another sample beside a list) + non-dict/mismatched-case/space
        # genome_id keys -> failure on EVERY drug (0 mapped to S; kills X37 and H12)
        self.assertNotEqual(gid.upper(), gid)
        missing_shapes = [
            ("4_empty", {}),
            ("5_lone_other", {"other_sample": other_doc}),
            ("6_status_and_lone_other", {"status": "ok", "other_sample": other_doc}),
            ("7_lone_other_and_non_dict_meta", {"other_sample": other_doc, "version": "0.12"}),
            ("8_two_other_samples", {"other_a": other_doc, "other_b": other_doc2}),
            ("9_other_and_object_meta", {"other_sample": other_doc, "meta": {"version": "0.12"}}),
            ("9b_other_and_list_meta", {"other_sample": other_doc, "notes": ["x"]}),
            ("h12_upper_alone", {gid.upper(): sample_doc}),
            ("h12_upper_beside_other", {gid.upper(): sample_doc, "other_sample": other_doc}),
            ("h12_trailing_space_alone", {f"{gid} ": sample_doc}),
            ("h12_trailing_space_beside_other", {f"{gid} ": sample_doc, "other_sample": other_doc}),
            ("nondict_gid_str", {gid: "not_a_dict", "other_sample": other_doc}),
            ("nondict_gid_none", {gid: None, "other_sample": other_doc}),
            ("nondict_gid_list", {gid: ["not_a_dict"]}),
        ]
        for shape_name, doc in missing_shapes:
            with self.subTest(shape=shape_name):
                payload = json.dumps(doc)
                recs = parse_mykrobe_json(
                    payload, gid, "mycobacterium_tuberculosis", drugs, "tool_default",
                    finished_mark=make_finished_run_mark(payload),
                )
                self.assertEqual(len(recs), len(drugs))
                for rec in recs:
                    validate_genome_call_record(rec)
                    self.assertNotEqual(rec["call"], "S")
                    self.assertEqual(rec["call"], "failure")
                    self.assertEqual(rec["reason"], "mykrobe_missing_sample_entry")

    def test_ruling169_non_integer_exit_code_across_all_7_parsers_kills_x40(self):
        """Ruling 169 Item 3 + kills X40: exit_code=0.0 (plus True, False, '0')
        maps every expected drug to failure with a non-integer reason (never
        'tool_nonzero_exit:0.0') across ALL 7 pretrained parsers, while actual
        non-zero integer exit codes keep 'tool_nonzero_exit:<int>'."""
        gid = synthetic_genome_ids(1, seed=24)[0]
        tok = synthetic_determinants(1, seed=124)[0]
        amr_full = (
            "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"
            f"{tok}\tAMR\tAMR\tcore\tEXACTX\tBETA-LACTAM\tCARBAPENEM\n"
        )
        rgi_full = (
            "ORF_ID\tCut_Off\tBest_Hit_ARO\tDrug Class\tResistance Mechanism\tAntibiotic\n"
            f"orf1\tPerfect\t{tok}\tcarbapenem\tantibiotic inactivation\tmeropenem\n"
        )
        star_full = f"Isolate ID\tQuality Module\tPredicted Phenotype\n{gid}\tPassed\tampicillin\n"
        kleb_full = f"strain\tspecies\tBla_Carb_acquired\tFlq_mutations\n{gid}\tKlebsiella pneumoniae\t{tok}\t-\n"
        resf_full = json.dumps({
            "phenotypes": {
                "ampicillin": {"amr_resistant": True},
                "colistin": {"amr_resistant": False},
            }
        })
        tbp_full = json.dumps({
            "dr_variants": [],
            "qc": {"status": "pass", "target_qc": [{"percent_depth_pass": 100.0, "drugs": ["rifampicin", "amikacin"]}]},
        })
        myk_full = json.dumps({
            gid: {
                "susceptibility": {
                    "Rifampicin": {"predict": "R"},
                    "Isoniazid": {"predict": "S"},
                }
            }
        })
        all_7 = [
            ("amrfinderplus", parse_amrfinderplus_tsv, amr_full, "escherichia_coli", ["CARBAPENEM", "TETRACYCLINE"], "tool_default"),
            ("resfinder_pointfinder", parse_resfinder_json, resf_full, "escherichia_coli", ["ampicillin", "colistin"], "pheno_default"),
            ("card_rgi", parse_card_rgi_tsv, rgi_full, "escherichia_coli", ["meropenem", "ciprofloxacin"], "strict_perfect"),
            ("staramr", parse_staramr_summary_tsv, star_full, "salmonella_enterica", ["ampicillin", "ciprofloxacin"], "tool_default"),
            ("kleborate", parse_kleborate_tsv, kleb_full, "klebsiella_pneumoniae", ["Bla_Carb_acquired", "Flq_mutations"], "tool_default"),
            ("tbprofiler", parse_tbprofiler_json, tbp_full, "mycobacterium_tuberculosis", ["rifampicin", "amikacin"], "who_assoc"),
            ("mykrobe", parse_mykrobe_json, myk_full, "mycobacterium_tuberculosis", ["Rifampicin", "Isoniazid"], "tool_default"),
        ]
        self.assertEqual(len(all_7), 7)

        for tool_name, fn, text, sp, drugs, reading in all_7:
            raw = text.encode("utf-8")
            digest = sha256_bytes(raw)
            # Baseline integer exit_code=0 succeeds cleanly (at least one S call)
            ok_recs = fn(text, gid, sp, drugs, reading, finished_mark=make_finished_run_mark(text, exit_code=0))
            self.assertEqual(len(ok_recs), len(drugs))
            self.assertIn("S", [r["call"] for r in ok_recs], tool_name)

            # Non-integer exit codes: 0.0, True, False, "0" -> failure with non_integer reason across all 7 parsers
            for bad_exit in (0.0, True, False, "0"):
                expected_reason = f"tool_non_integer_exit_code:{type(bad_exit).__name__}"
                variants = [
                    ("dict_mark", {"finished_mark": {"run_completed": True, "exit_code": bad_exit, "byte_count": len(raw), "sha256": digest}}),
                    ("helper_mark", {"finished_mark": make_finished_run_mark(text, exit_code=bad_exit)}),  # type: ignore[arg-type]
                    ("kwargs", {"run_completed": True, "exit_code": bad_exit, "output_byte_count": len(raw), "output_sha256": digest}),
                ]
                for mode_name, kwargs in variants:
                    with self.subTest(tool=tool_name, exit_code=bad_exit, mode=mode_name):
                        recs = fn(text, gid, sp, drugs, reading, **kwargs)
                        self.assertEqual(len(recs), len(drugs))
                        for rec in recs:
                            validate_genome_call_record(rec)
                            self.assertEqual(rec["call"], "failure")
                            self.assertIn("non_integer", rec["reason"])
                            self.assertNotIn("tool_nonzero_exit", rec["reason"])
                            self.assertEqual(rec["reason"], expected_reason)

            # Ruling 174 Item 2 + Ruling 180 (Y03/Y06): non-integer finished_mark or caller exit_code
            # cannot be hidden by caller exit_code=0 or misreported as conflicting_finished_run_mark,
            # and non-integer byte_count or output_byte_count returns finished_mark_missing_byte_count
            for bad_exit in (0.0, False, True, "0", 1.5):
                expected_reason = f"tool_non_integer_exit_code:{type(bad_exit).__name__}"
                pair_variants = [
                    (
                        "dict_mark_with_int_kwarg_0",
                        {
                            "finished_mark": {"run_completed": True, "exit_code": bad_exit, "byte_count": len(raw), "sha256": digest},
                            "exit_code": 0,
                        },
                    ),
                    (
                        "helper_mark_with_int_kwarg_0",
                        {
                            "finished_mark": make_finished_run_mark(text, exit_code=bad_exit),  # type: ignore[arg-type]
                            "exit_code": 0,
                        },
                    ),
                    (
                        "int_mark_0_with_bad_kwarg",
                        {
                            "finished_mark": make_finished_run_mark(text, exit_code=0),
                            "exit_code": bad_exit,
                        },
                    ),
                ]
                for mode_name, kwargs in pair_variants:
                    with self.subTest(tool=tool_name, exit_code=bad_exit, mode=mode_name):
                        recs = fn(text, gid, sp, drugs, reading, **kwargs)
                        self.assertEqual(len(recs), len(drugs))
                        for rec in recs:
                            validate_genome_call_record(rec)
                            self.assertEqual(rec["call"], "failure")
                            self.assertIn("non_integer", rec["reason"])
                            self.assertEqual(rec["reason"], expected_reason)

            for bad_bytes in (float(len(raw)), float(len(raw)) + 0.5, False, True, "0"):
                byte_variants = [
                    (
                        "mark_bad_bytes_with_int_kwarg",
                        {
                            "finished_mark": {"run_completed": True, "exit_code": 0, "byte_count": bad_bytes, "sha256": digest},
                            "output_byte_count": len(raw),
                        },
                    ),
                    (
                        "valid_mark_with_bad_kwarg_bytes",
                        {
                            "finished_mark": make_finished_run_mark(text, exit_code=0),
                            "output_byte_count": bad_bytes,
                        },
                    ),
                ]
                for mode_name, kwargs in byte_variants:
                    with self.subTest(tool=tool_name, bad_bytes=bad_bytes, mode=mode_name):
                        recs = fn(text, gid, sp, drugs, reading, **kwargs)
                        self.assertEqual(len(recs), len(drugs))
                        for rec in recs:
                            validate_genome_call_record(rec)
                            self.assertEqual(rec["call"], "failure")
                            self.assertEqual(rec["reason"], "finished_mark_missing_byte_count")

            # Actual non-zero integer exit codes (both +1 and -1, killing H09) produce tool_nonzero_exit:<int>
            for nonzero_exit in (1, -1):
                for mode_name, kwargs in (
                    ("helper_mark", {"finished_mark": make_finished_run_mark(text, exit_code=nonzero_exit)}),
                    (
                        "dict_mark",
                        {"finished_mark": {"run_completed": True, "exit_code": nonzero_exit, "byte_count": len(raw), "sha256": digest}},
                    ),
                    (
                        "kwargs",
                        {"run_completed": True, "exit_code": nonzero_exit, "output_byte_count": len(raw), "output_sha256": digest},
                    ),
                ):
                    with self.subTest(tool=tool_name, exit_code=nonzero_exit, mode=mode_name):
                        recs = fn(text, gid, sp, drugs, reading, **kwargs)
                        self.assertEqual(len(recs), len(drugs))
                        for rec in recs:
                            validate_genome_call_record(rec)
                            self.assertEqual(rec["call"], "failure")
                            self.assertEqual(rec["reason"], f"tool_nonzero_exit:{nonzero_exit}")

    def test_ruling169_resfinder_call_phenotype_and_no_call_words_kills_x25_x26_x27_x28(self):
        """Ruling 169 Item 6: kills X25 (phenotype key unread), X26 (allow-list check
        on call/phenotype removed), X27 (blank/non-text call/phenotype pass), and
        X28 (_RESFINDER_ENTRY_NO_CALL_WORDS branch on entry status emptied)."""
        gid = synthetic_genome_ids(1, seed=25)[0]
        twenty_failure_words = (
            "failed",
            "failure",
            "error",
            "aborted",
            "incomplete",
            "crash",
            "crashed",
            "timeout",
            "timed_out",
            "killed",
            "oom_killed",
            "segfault",
            "terminated",
            "cancelled",
            "interrupted",
            "halted",
            "corrupt",
            "truncated",
            "warning",
            "unknown",
        )
        self.assertEqual(len(twenty_failure_words), 20)
        self.assertEqual(len(set(twenty_failure_words)), 20)

        # Kills X25 and X26: 20 distinct failure words x 2 keys ("call", "phenotype") = 40 cases -> failure
        checks = 0
        for extra_key in ("call", "phenotype"):
            for word in twenty_failure_words:
                checks += 1
                with self.subTest(key=extra_key, failure_word=word):
                    payload = json.dumps({
                        "phenotypes": {
                            "ampicillin": {"amr_resistant": False, extra_key: word},
                        }
                    })
                    recs = parse_resfinder_json(
                        payload, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
                        finished_mark=make_finished_run_mark(payload),
                    )
                    self.assertEqual(recs[0]["call"], "failure")
                    self.assertEqual(recs[0]["reason"], f"resfinder_entry_{extra_key}:{word}")
        self.assertEqual(checks, 40)

        # Kills X27: blank, number, bool, and list values on BOTH "call" and "phenotype" -> failure
        bad_non_text_and_blank = ("", "   ", 0, 1, 2.5, True, False, ["R"], [])
        for extra_key in ("call", "phenotype"):
            for bad_val in bad_non_text_and_blank:
                with self.subTest(key=extra_key, bad_val=bad_val):
                    payload = json.dumps({
                        "phenotypes": {
                            "ampicillin": {"amr_resistant": False, extra_key: bad_val},
                        }
                    })
                    recs = parse_resfinder_json(
                        payload, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
                        finished_mark=make_finished_run_mark(payload),
                    )
                    self.assertEqual(recs[0]["call"], "failure")
                    self.assertEqual(recs[0]["reason"], f"resfinder_entry_blank_or_invalid_{extra_key}")

        # Kills X28: EVERY word in _RESFINDER_ENTRY_NO_CALL_WORDS on entry "status" -> no_call
        self.assertEqual(_RESFINDER_ENTRY_NO_CALL_WORDS, frozenset({"no_call", "uncalled", "partial"}))
        for word in sorted(_RESFINDER_ENTRY_NO_CALL_WORDS):
            for variant in (word, f"  {word.upper()}  "):
                with self.subTest(entry_status_no_call=variant):
                    payload = json.dumps({
                        "phenotypes": {
                            "ampicillin": {"amr_resistant": False, "status": variant},
                        }
                    })
                    recs = parse_resfinder_json(
                        payload, gid, "escherichia_coli", ["ampicillin"], "pheno_default",
                        finished_mark=make_finished_run_mark(payload),
                    )
                    self.assertEqual(recs[0]["call"], "no_call")
                    self.assertEqual(recs[0]["reason"], "resfinder_partial_or_no_call")

    def test_ruling169_tbprofiler_target_qc_blank_null_nontext_status_kills_x35(self):
        """Ruling 169 Item 6 + kills X35: blank, null, number, bool, and list values
        on TB-Profiler target_qc[*].status map to failure both with drugs set and
        with drugs empty (never read as 'pass' -> 'S')."""
        gid = synthetic_genome_ids(1, seed=26)[0]
        bad_statuses = ("", "   ", None, 1, True, ["pass"])
        for bad_st in bad_statuses:
            # 1. With drugs set on the bad target_qc row -> that drug maps to failure, other covered drug stays S
            with self.subTest(mode="drugs_set", bad_status=bad_st):
                payload = json.dumps({
                    "dr_variants": [],
                    "qc": {
                        "status": "pass",
                        "target_qc": [
                            {"status": bad_st, "percent_depth_pass": 100.0, "drugs": ["rifampicin"]},
                            {"status": "pass", "percent_depth_pass": 100.0, "drugs": ["amikacin"]},
                        ],
                    },
                })
                recs = {
                    r["tool_drug"]: r
                    for r in parse_tbprofiler_json(
                        payload, gid, "mycobacterium_tuberculosis", ["rifampicin", "amikacin"], "who_assoc",
                        finished_mark=make_finished_run_mark(payload),
                    )
                }
                self.assertEqual(recs["rifampicin"]["call"], "failure")
                self.assertEqual(recs["rifampicin"]["reason"], "tbprofiler_drug_failure")
                self.assertEqual(recs["amikacin"]["call"], "S")

            # 2. With drugs empty on the bad target_qc row -> whole genome maps to failure
            with self.subTest(mode="drugs_empty", bad_status=bad_st):
                payload = json.dumps({
                    "dr_variants": [],
                    "qc": {
                        "status": "pass",
                        "target_qc": [
                            {"status": bad_st, "percent_depth_pass": 100.0, "drugs": []},
                            {"status": "pass", "percent_depth_pass": 100.0, "drugs": ["rifampicin"]},
                        ],
                    },
                })
                recs = parse_tbprofiler_json(
                    payload, gid, "mycobacterium_tuberculosis", ["rifampicin"], "who_assoc",
                    finished_mark=make_finished_run_mark(payload),
                )
                self.assertEqual(recs[0]["call"], "failure")
                self.assertEqual(recs[0]["reason"], "tbprofiler_blank_target_qc_status")

    def test_ruling174_staramr_and_kleborate_exact_genome_id_matching(self):
        """Ruling 174 Item 1 (kills R174-STARAMR-ID and R174-KLEBORATE-ID):
        StarAMR (`Isolate ID`) and Kleborate (`strain`) require exact equality with
        `genome_id`. An output containing only another isolate's row (with susceptible
        calls), mismatched case, trailing/leading space, or blank ID maps EVERY
        expected drug to `failure` with 0 drugs mapped to `S`."""
        gid, other_gid = synthetic_genome_ids(2, seed=27)
        self.assertNotEqual(gid, other_gid)
        self.assertNotEqual(gid.upper(), gid)

        # --- StarAMR ---
        star_hdr = "Isolate ID\tQuality Module\tPredicted Phenotype\n"
        star_drugs = ["ampicillin", "ciprofloxacin", "tetracycline"]
        star_ok = star_hdr + f"{gid}\tPassed\tSensitive\n"
        ok_star_recs = parse_staramr_summary_tsv(
            star_ok, gid, "salmonella_enterica", star_drugs, "tool_default",
            finished_mark=make_finished_run_mark(star_ok),
        )
        self.assertEqual([r["call"] for r in ok_star_recs], ["S", "S", "S"])

        star_bad_ids = [
            ("other_isolate_susceptible", other_gid, "staramr_isolate_id_mismatch"),
            ("upper_case", gid.upper(), "staramr_isolate_id_mismatch"),
            ("trailing_space", f"{gid} ", "staramr_isolate_id_mismatch"),
            ("leading_space", f" {gid}", "staramr_isolate_id_mismatch"),
            ("empty", "", "staramr_empty_isolate_id"),
            ("whitespace_only", "   ", "staramr_empty_isolate_id"),
        ]
        for case_name, row_id, expected_reason in star_bad_ids:
            with self.subTest(tool="staramr", case=case_name):
                tsv = star_hdr + f"{row_id}\tPassed\tSensitive\n"
                recs = parse_staramr_summary_tsv(
                    tsv, gid, "salmonella_enterica", star_drugs, "tool_default",
                    finished_mark=make_finished_run_mark(tsv),
                )
                self.assertEqual(len(recs), len(star_drugs))
                self.assertEqual(sum(1 for r in recs if r["call"] == "S"), 0)
                for rec in recs:
                    validate_genome_call_record(rec)
                    self.assertEqual(rec["call"], "failure")
                    self.assertEqual(rec["reason"], expected_reason)

        # --- Kleborate ---
        kleb_hdr = "strain\tspecies\tBla_Carb_acquired\tFlq_mutations\tTet_acquired\n"
        kleb_drugs = ["Bla_Carb_acquired", "Flq_mutations", "Tet_acquired"]
        kleb_ok = kleb_hdr + f"{gid}\tKlebsiella pneumoniae\t-\t-\tnone\n"
        ok_kleb_recs = parse_kleborate_tsv(
            kleb_ok, gid, "klebsiella_pneumoniae", kleb_drugs, "tool_default",
            finished_mark=make_finished_run_mark(kleb_ok),
        )
        self.assertEqual([r["call"] for r in ok_kleb_recs], ["S", "S", "S"])

        kleb_bad_ids = [
            ("other_strain_susceptible", other_gid, "kleborate_strain_id_mismatch"),
            ("upper_case", gid.upper(), "kleborate_strain_id_mismatch"),
            ("trailing_space", f"{gid} ", "kleborate_strain_id_mismatch"),
            ("leading_space", f" {gid}", "kleborate_strain_id_mismatch"),
            ("empty", "", "kleborate_empty_strain_id"),
            ("whitespace_only", "   ", "kleborate_empty_strain_id"),
        ]
        for case_name, row_id, expected_reason in kleb_bad_ids:
            with self.subTest(tool="kleborate", case=case_name):
                tsv = kleb_hdr + f"{row_id}\tKlebsiella pneumoniae\t-\t-\tnone\n"
                recs = parse_kleborate_tsv(
                    tsv, gid, "klebsiella_pneumoniae", kleb_drugs, "tool_default",
                    finished_mark=make_finished_run_mark(tsv),
                )
                self.assertEqual(len(recs), len(kleb_drugs))
                self.assertEqual(sum(1 for r in recs if r["call"] == "S"), 0)
                for rec in recs:
                    validate_genome_call_record(rec)
                    self.assertEqual(rec["call"], "failure")
                    self.assertEqual(rec["reason"], expected_reason)

    def test_ruling174_pretrained_fault_kills_q01_to_q20_and_w04(self):
        """Ruling 174 Findings 8-19 and 21-26: kills Q01-Q08, Q10, Q12-Q15, Q17-Q20, and W04."""
        gid = synthetic_genome_ids(1, seed=28)[0]
        tok = synthetic_determinants(1, seed=128)[0]

        # --- AMRFinderPlus: Q01, Q02, Q03, Q04 ---
        amr_hdr = "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"

        # Q01: Element type NOT_SUPPORTED -> unsupported
        amr_q01 = amr_hdr + f"{tok}\tNOT_SUPPORTED\tAMR\tcore\tEXACTX\tBETA-LACTAM\tCARBAPENEM\n"
        rec_q01 = parse_amrfinderplus_tsv(
            amr_q01, gid, "escherichia_coli", ["CARBAPENEM"], "tool_default",
            finished_mark=make_finished_run_mark(amr_q01),
        )[0]
        validate_genome_call_record(rec_q01)
        self.assertEqual(rec_q01["call"], "unsupported")
        self.assertEqual(rec_q01["reason"], "amrfinderplus_row_unsupported")

        # Q02: unknown Scope (neither core nor plus) -> failure
        amr_q02 = amr_hdr + f"{tok}\tAMR\tAMR\texperimental\tEXACTX\tBETA-LACTAM\tCARBAPENEM\n"
        rec_q02 = parse_amrfinderplus_tsv(
            amr_q02, gid, "escherichia_coli", ["CARBAPENEM"], "tool_default",
            finished_mark=make_finished_run_mark(amr_q02),
        )[0]
        validate_genome_call_record(rec_q02)
        self.assertEqual(rec_q02["call"], "failure")
        self.assertEqual(rec_q02["reason"], "amrfinderplus_row_failure")

        # Q03: Class cell joined by "/" -> R on each mapped drug
        amr_q03 = amr_hdr + f"{tok}\tAMR\tAMR\tcore\tEXACTX\tCARBAPENEM/TETRACYCLINE\t\n"
        recs_q03 = {
            r["tool_drug"]: r["call"]
            for r in parse_amrfinderplus_tsv(
                amr_q03, gid, "escherichia_coli", ["CARBAPENEM", "TETRACYCLINE"], "tool_default",
                finished_mark=make_finished_run_mark(amr_q03),
            )
        }
        self.assertEqual(recs_q03, {"CARBAPENEM": "R", "TETRACYCLINE": "R"})

        # Q04: Method INCOMPLETE -> no_call
        amr_q04 = amr_hdr + f"{tok}\tAMR\tAMR\tcore\tINCOMPLETE\tBETA-LACTAM\tCARBAPENEM\n"
        rec_q04 = parse_amrfinderplus_tsv(
            amr_q04, gid, "escherichia_coli", ["CARBAPENEM"], "tool_default",
            finished_mark=make_finished_run_mark(amr_q04),
        )[0]
        validate_genome_call_record(rec_q04)
        self.assertEqual(rec_q04["call"], "no_call")
        self.assertEqual(rec_q04["reason"], "amrfinderplus_partial_or_no_call")

        # --- CARD-RGI: Q05, Q06, Q07, Q08, Q10 ---
        rgi_hdr = (
            "ORF_ID\tCut_Off\tBest_Hit_ARO\tDrug Class\tResistance Mechanism\tAntibiotic\t"
            "Percentage Length of Reference Sequence\n"
        )

        # Q05: Cut_Off "Failed" -> failure (both drug-specific and row-wide)
        rgi_q05 = rgi_hdr + f"orf1\tFailed\t{tok}\tcarbapenem\tantibiotic inactivation\tmeropenem\t100.0\n"
        rec_q05 = parse_card_rgi_tsv(
            rgi_q05, gid, "escherichia_coli", ["meropenem"], "strict_perfect",
            finished_mark=make_finished_run_mark(rgi_q05),
        )[0]
        validate_genome_call_record(rec_q05)
        self.assertEqual(rec_q05["call"], "failure")
        self.assertEqual(rec_q05["reason"], "card_rgi_row_failure")
        rgi_q05_wide = rgi_hdr + f"orf1\tFailed\t{tok}\t\tantibiotic inactivation\t\t100.0\n"
        rec_q05_wide = parse_card_rgi_tsv(
            rgi_q05_wide, gid, "escherichia_coli", ["meropenem"], "strict_perfect",
            finished_mark=make_finished_run_mark(rgi_q05_wide),
        )[0]
        self.assertEqual(rec_q05_wide["call"], "failure")
        self.assertEqual(rec_q05_wide["reason"], "card_rgi_error_row")

        # Q06: Cut_Off "not_supported" -> unsupported
        rgi_q06 = rgi_hdr + f"orf1\tnot_supported\t{tok}\tcarbapenem\tantibiotic inactivation\tmeropenem\t100.0\n"
        rec_q06 = parse_card_rgi_tsv(
            rgi_q06, gid, "escherichia_coli", ["meropenem"], "strict_perfect",
            finished_mark=make_finished_run_mark(rgi_q06),
        )[0]
        validate_genome_call_record(rec_q06)
        self.assertEqual(rec_q06["call"], "unsupported")
        self.assertEqual(rec_q06["reason"], "card_rgi_row_unsupported")

        # Q07: Cut_Off "Nudged" -> no_call
        rgi_q07 = rgi_hdr + f"orf1\tNudged\t{tok}\tcarbapenem\tantibiotic inactivation\tmeropenem\t100.0\n"
        rec_q07 = parse_card_rgi_tsv(
            rgi_q07, gid, "escherichia_coli", ["meropenem"], "strict_perfect",
            finished_mark=make_finished_run_mark(rgi_q07),
        )[0]
        validate_genome_call_record(rec_q07)
        self.assertEqual(rec_q07["call"], "no_call")
        self.assertEqual(rec_q07["reason"], "card_rgi_partial_or_no_call")

        # Q08: coverage nan and inf -> failure
        for bad_cov in ("nan", "inf", "-inf"):
            with self.subTest(rgi_cov=bad_cov):
                rgi_q08 = rgi_hdr + f"orf1\tStrict\t{tok}\tcarbapenem\tantibiotic inactivation\tmeropenem\t{bad_cov}\n"
                rec_q08 = parse_card_rgi_tsv(
                    rgi_q08, gid, "escherichia_coli", ["meropenem"], "strict_perfect",
                    finished_mark=make_finished_run_mark(rgi_q08),
                )[0]
                validate_genome_call_record(rec_q08)
                self.assertEqual(rec_q08["call"], "failure")
                self.assertEqual(rec_q08["reason"], "card_rgi_row_failure")

        # Q10: drug cell joined by ";" -> R on each mapped drug
        rgi_q10 = rgi_hdr + f"orf1\tPerfect\t{tok}\t\tantibiotic inactivation\tmeropenem; ciprofloxacin\t100.0\n"
        recs_q10 = {
            r["tool_drug"]: r["call"]
            for r in parse_card_rgi_tsv(
                rgi_q10, gid, "escherichia_coli", ["meropenem", "ciprofloxacin"], "strict_perfect",
                finished_mark=make_finished_run_mark(rgi_q10),
            )
        }
        self.assertEqual(recs_q10, {"meropenem": "R", "ciprofloxacin": "R"})

        # --- StarAMR: Q12, Q13, Q14 ---
        star_hdr = "Isolate ID\tQuality Module\tPredicted Phenotype\n"

        # Q12: Quality Module "pass" (not "passed") -> failure
        for bad_qc in ("pass", "PASS", "ok", "warning"):
            with self.subTest(star_qc=bad_qc):
                star_q12 = star_hdr + f"{gid}\t{bad_qc}\tSensitive\n"
                rec_q12 = parse_staramr_summary_tsv(
                    star_q12, gid, "salmonella_enterica", ["ampicillin"], "tool_default",
                    finished_mark=make_finished_run_mark(star_q12),
                )[0]
                validate_genome_call_record(rec_q12)
                self.assertEqual(rec_q12["call"], "failure")
                self.assertEqual(rec_q12["reason"], f"staramr_invalid_quality_module:{bad_qc.lower()}")

        # Q13: token ending " (partial)" -> no_call
        star_q13 = star_hdr + f"{gid}\tPassed\tampicillin (partial)\n"
        recs_q13 = {
            r["tool_drug"]: r
            for r in parse_staramr_summary_tsv(
                star_q13, gid, "salmonella_enterica", ["ampicillin", "ciprofloxacin"], "tool_default",
                finished_mark=make_finished_run_mark(star_q13),
            )
        }
        validate_genome_call_record(recs_q13["ampicillin"])
        self.assertEqual(recs_q13["ampicillin"]["call"], "no_call")
        self.assertEqual(recs_q13["ampicillin"]["reason"], "staramr_partial_or_no_call")
        self.assertEqual(recs_q13["ciprofloxacin"]["call"], "S")

        # Q14: token ending " (unsupported)" -> unsupported
        star_q14 = star_hdr + f"{gid}\tPassed\tampicillin (unsupported)\n"
        recs_q14 = {
            r["tool_drug"]: r
            for r in parse_staramr_summary_tsv(
                star_q14, gid, "salmonella_enterica", ["ampicillin", "ciprofloxacin"], "tool_default",
                finished_mark=make_finished_run_mark(star_q14),
            )
        }
        validate_genome_call_record(recs_q14["ampicillin"])
        self.assertEqual(recs_q14["ampicillin"]["call"], "unsupported")
        self.assertEqual(recs_q14["ampicillin"]["reason"], "staramr_phenotype_unsupported")
        self.assertEqual(recs_q14["ciprofloxacin"]["call"], "S")

        # --- Kleborate: Q15, Q17 ---
        kleb_hdr = "strain\tspecies\tBla_Carb_acquired\n"

        # Q15: species cell "error" -> failure
        for bad_sp in ("error", "ERROR", "failed", "failure"):
            with self.subTest(kleb_species=bad_sp):
                kleb_q15 = kleb_hdr + f"{gid}\t{bad_sp}\t-\n"
                rec_q15 = parse_kleborate_tsv(
                    kleb_q15, gid, "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default",
                    finished_mark=make_finished_run_mark(kleb_q15),
                )[0]
                validate_genome_call_record(rec_q15)
                self.assertEqual(rec_q15["call"], "failure")
                self.assertEqual(rec_q15["reason"], "kleborate_invalid_species_cell")

        # Q17: cell "n/a" -> unsupported
        kleb_q17 = kleb_hdr + f"{gid}\tKlebsiella pneumoniae\tn/a\n"
        rec_q17 = parse_kleborate_tsv(
            kleb_q17, gid, "klebsiella_pneumoniae", ["Bla_Carb_acquired"], "tool_default",
            finished_mark=make_finished_run_mark(kleb_q17),
        )[0]
        validate_genome_call_record(rec_q17)
        self.assertEqual(rec_q17["call"], "unsupported")
        self.assertEqual(rec_q17["reason"], "kleborate_cell_unsupported:n/a")

        # --- Mykrobe: Q18, Q19, Q20 ---
        # Q18: drug entry with no "predict" key -> no_call
        for missing_entry in ({}, {"called_by": {}}):
            with self.subTest(mykrobe_missing_predict=missing_entry):
                myk_q18 = json.dumps({gid: {"susceptibility": {"Rifampicin": missing_entry}}})
                rec_q18 = parse_mykrobe_json(
                    myk_q18, gid, "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default",
                    finished_mark=make_finished_run_mark(myk_q18),
                )[0]
                validate_genome_call_record(rec_q18)
                self.assertEqual(rec_q18["call"], "no_call")
                self.assertEqual(rec_q18["reason"], "mykrobe_uncalled_empty")

        # Q19: predict "I" and "intermediate" -> I
        for inter_tok in ("I", "intermediate"):
            with self.subTest(mykrobe_predict=inter_tok):
                myk_q19 = json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": inter_tok}}}})
                rec_q19 = parse_mykrobe_json(
                    myk_q19, gid, "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default",
                    finished_mark=make_finished_run_mark(myk_q19),
                )[0]
                validate_genome_call_record(rec_q19)
                self.assertEqual(rec_q19["call"], "I")
                self.assertEqual(rec_q19["reason"], "mykrobe_minor_allele_r")

        # Q20: predict "unsupported" -> unsupported
        myk_q20 = json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "unsupported"}}}})
        rec_q20 = parse_mykrobe_json(
            myk_q20, gid, "mycobacterium_tuberculosis", ["Rifampicin"], "tool_default",
            finished_mark=make_finished_run_mark(myk_q20),
        )[0]
        validate_genome_call_record(rec_q20)
        self.assertEqual(rec_q20["call"], "unsupported")
        self.assertEqual(rec_q20["reason"], "mykrobe_drug_unsupported")

        # --- W04: top-level JSON list ([] and [{"status": "ok"}]) -> failure on ALL 3 JSON parsers ---
        json_parsers = [
            ("resfinder", parse_resfinder_json, "escherichia_coli", ["ampicillin", "colistin"], "pheno_default"),
            ("tbprofiler", parse_tbprofiler_json, "mycobacterium_tuberculosis", ["rifampicin", "amikacin"], "who_assoc"),
            ("mykrobe", parse_mykrobe_json, "mycobacterium_tuberculosis", ["Rifampicin", "Isoniazid"], "tool_default"),
        ]
        for list_payload in ("[]", '[{"status": "ok"}]'):
            mark = make_finished_run_mark(list_payload)
            for prefix, fn, sp, drugs, reading in json_parsers:
                with self.subTest(json_parser=prefix, payload=list_payload):
                    recs = fn(list_payload, gid, sp, drugs, reading, finished_mark=mark)
                    self.assertEqual(len(recs), len(drugs))
                    self.assertEqual(sum(1 for r in recs if r["call"] == "S"), 0)
                    for rec in recs:
                        validate_genome_call_record(rec)
                        self.assertEqual(rec["call"], "failure")
                        self.assertEqual(rec["reason"], f"{prefix}_json_root_not_object")

    def test_ruling180_parser_fault_table_kills_z01_to_z17(self):
        """Ruling 180: 15-fault parser test table killing Z01-Z07, Z09-Z10, and Z12-Z17
        (testing all 3 spellings at StarAMR line 1130 for Z03)."""
        gid = synthetic_genome_ids(1, seed=29)[0]
        star_hdr = "Isolate ID\tQuality Module\tPredicted Phenotype\n"
        kleb_hdr = "strain\tspecies\tBla_Carb_acquired\tFlq_mutations\n"
        ok_tbp_qc = {
            "status": "pass",
            "target_qc": [{"percent_depth_pass": 100.0, "drugs": ["rifampicin"]}],
        }

        # Each row: (case_id, parser_fn, payload, species, drugs, reading, expected_calls, expected_reasons)
        rows = [
            # Z01: StarAMR "failed" token -> failure
            (
                "Z01_staramr_failed",
                parse_staramr_summary_tsv,
                star_hdr + f"{gid}\tPassed\tfailed\n",
                "salmonella_enterica",
                ["ampicillin", "ciprofloxacin"],
                "tool_default",
                {"ampicillin": "failure", "ciprofloxacin": "failure"},
                {"ampicillin": "staramr_phenotype_failure", "ciprofloxacin": "staramr_phenotype_failure"},
            ),
            # Z02: StarAMR "unknown" token -> no_call
            (
                "Z02_staramr_unknown",
                parse_staramr_summary_tsv,
                star_hdr + f"{gid}\tPassed\tunknown\n",
                "salmonella_enterica",
                ["ampicillin", "ciprofloxacin"],
                "tool_default",
                {"ampicillin": "no_call", "ciprofloxacin": "no_call"},
                {"ampicillin": "staramr_partial_or_no_call", "ciprofloxacin": "staramr_partial_or_no_call"},
            ),
            # Z03: StarAMR all 3 unsupported spellings at line 1130 -> unsupported
            (
                "Z03_staramr_unsupported",
                parse_staramr_summary_tsv,
                star_hdr + f"{gid}\tPassed\tunsupported\n",
                "salmonella_enterica",
                ["ampicillin", "ciprofloxacin"],
                "tool_default",
                {"ampicillin": "unsupported", "ciprofloxacin": "unsupported"},
                {"ampicillin": "staramr_phenotype_unsupported", "ciprofloxacin": "staramr_phenotype_unsupported"},
            ),
            (
                "Z03_staramr_not_supported_space",
                parse_staramr_summary_tsv,
                star_hdr + f"{gid}\tPassed\tnot supported\n",
                "salmonella_enterica",
                ["ampicillin", "ciprofloxacin"],
                "tool_default",
                {"ampicillin": "unsupported", "ciprofloxacin": "unsupported"},
                {"ampicillin": "staramr_phenotype_unsupported", "ciprofloxacin": "staramr_phenotype_unsupported"},
            ),
            (
                "Z03_staramr_not_supported_underscore",
                parse_staramr_summary_tsv,
                star_hdr + f"{gid}\tPassed\tnot_supported\n",
                "salmonella_enterica",
                ["ampicillin", "ciprofloxacin"],
                "tool_default",
                {"ampicillin": "unsupported", "ciprofloxacin": "unsupported"},
                {"ampicillin": "staramr_phenotype_unsupported", "ciprofloxacin": "staramr_phenotype_unsupported"},
            ),
            # Z04: StarAMR <drug>:i token -> I on that drug, S on other drug
            (
                "Z04_staramr_colon_i",
                parse_staramr_summary_tsv,
                star_hdr + f"{gid}\tPassed\tampicillin:i\n",
                "salmonella_enterica",
                ["ampicillin", "ciprofloxacin"],
                "tool_default",
                {"ampicillin": "I", "ciprofloxacin": "S"},
                {"ampicillin": "staramr_intermediate", "ciprofloxacin": None},
            ),
            # Z05: StarAMR bare "intermediate" token -> genome-wide I on every expected drug
            (
                "Z05_staramr_genome_intermediate",
                parse_staramr_summary_tsv,
                star_hdr + f"{gid}\tPassed\tintermediate\n",
                "salmonella_enterica",
                ["ampicillin", "ciprofloxacin"],
                "tool_default",
                {"ampicillin": "I", "ciprofloxacin": "I"},
                {"ampicillin": "staramr_intermediate", "ciprofloxacin": "staramr_intermediate"},
            ),
            # Z06: Kleborate "failed" cell -> failure
            (
                "Z06_kleborate_failed",
                parse_kleborate_tsv,
                kleb_hdr + f"{gid}\tKlebsiella pneumoniae\tfailed\t-\n",
                "klebsiella_pneumoniae",
                ["Bla_Carb_acquired", "Flq_mutations"],
                "tool_default",
                {"Bla_Carb_acquired": "failure", "Flq_mutations": "S"},
                {"Bla_Carb_acquired": "kleborate_cell_failure:failed", "Flq_mutations": None},
            ),
            # Z07: Kleborate "reduced_susceptibility" cell -> I
            (
                "Z07_kleborate_reduced_susceptibility",
                parse_kleborate_tsv,
                kleb_hdr + f"{gid}\tKlebsiella pneumoniae\treduced_susceptibility\t-\n",
                "klebsiella_pneumoniae",
                ["Bla_Carb_acquired", "Flq_mutations"],
                "tool_default",
                {"Bla_Carb_acquired": "I", "Flq_mutations": "S"},
                {"Bla_Carb_acquired": "kleborate_intermediate", "Flq_mutations": None},
            ),
            # Z09: Mykrobe lower-case "s" -> failure (NOT S)
            (
                "Z09_mykrobe_lowercase_s",
                parse_mykrobe_json,
                json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "s"}}}}),
                "mycobacterium_tuberculosis",
                ["Rifampicin"],
                "tool_default",
                {"Rifampicin": "failure"},
                {"Rifampicin": "mykrobe_unknown_token_s"},
            ),
            # Z10: Mykrobe "F" -> no_call
            (
                "Z10_mykrobe_token_f",
                parse_mykrobe_json,
                json.dumps({gid: {"susceptibility": {"Rifampicin": {"predict": "F"}}}}),
                "mycobacterium_tuberculosis",
                ["Rifampicin"],
                "tool_default",
                {"Rifampicin": "no_call"},
                {"Rifampicin": "mykrobe_uncalled_F"},
            ),
            # Z12: ResFinder entry with "errors" -> failure
            (
                "Z12_resfinder_entry_errors",
                parse_resfinder_json,
                json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False, "errors": ["contig_error"]}}}),
                "escherichia_coli",
                ["ampicillin"],
                "pheno_default",
                {"ampicillin": "failure"},
                {"ampicillin": "resfinder_entry_failure"},
            ),
            # Z13: ResFinder entry with partial=True -> no_call
            (
                "Z13_resfinder_entry_partial",
                parse_resfinder_json,
                json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": False, "partial": True}}}),
                "escherichia_coli",
                ["ampicillin"],
                "pheno_default",
                {"ampicillin": "no_call"},
                {"ampicillin": "resfinder_partial_or_no_call"},
            ),
            # Z14: ResFinder acquired_resistant alone -> R under acquired_only
            (
                "Z14_resfinder_acquired_resistant_only",
                parse_resfinder_json,
                json.dumps({"phenotypes": {"ampicillin": {"amr_resistant": True, "acquired_resistant": True}}}),
                "escherichia_coli",
                ["ampicillin"],
                "acquired_only",
                {"ampicillin": "R"},
                {"ampicillin": None},
            ),
            # Z15: TB-Profiler confidence "failed" -> failure
            (
                "Z15_tbprofiler_confidence_failed",
                parse_tbprofiler_json,
                json.dumps({
                    "dr_variants": [
                        {"type": "missense_variant", "indel_len": 0, "drugs": [{"drug": "rifampicin", "confidence": "failed"}]}
                    ],
                    "qc": ok_tbp_qc,
                }),
                "mycobacterium_tuberculosis",
                ["rifampicin"],
                "who_assoc",
                {"rifampicin": "failure"},
                {"rifampicin": "tbprofiler_drug_failure"},
            ),
            # Z16: TB-Profiler confidence "partial" -> no_call
            (
                "Z16_tbprofiler_confidence_partial",
                parse_tbprofiler_json,
                json.dumps({
                    "dr_variants": [
                        {"type": "missense_variant", "indel_len": 0, "drugs": [{"drug": "rifampicin", "confidence": "partial"}]}
                    ],
                    "qc": ok_tbp_qc,
                }),
                "mycobacterium_tuberculosis",
                ["rifampicin"],
                "who_assoc",
                {"rifampicin": "no_call"},
                {"rifampicin": "incomplete_target_coverage"},
            ),
            # Z17: TB-Profiler target_qc percent_depth_pass > 100.0 (150) -> failure
            (
                "Z17_tbprofiler_cov_over_100",
                parse_tbprofiler_json,
                json.dumps({
                    "dr_variants": [],
                    "qc": {"status": "pass", "target_qc": [{"percent_depth_pass": 150, "drugs": ["rifampicin"]}]},
                }),
                "mycobacterium_tuberculosis",
                ["rifampicin"],
                "who_assoc",
                {"rifampicin": "failure"},
                {"rifampicin": "tbprofiler_drug_failure"},
            ),
        ]

        self.assertEqual(len(rows), 17)
        for case_id, fn, payload, sp, drugs, reading, expected_calls, expected_reasons in rows:
            with self.subTest(case=case_id):
                recs = fn(
                    payload,
                    gid,
                    sp,
                    drugs,
                    reading,
                    finished_mark=make_finished_run_mark(payload),
                )
                self.assertEqual(len(recs), len(drugs), case_id)
                by_drug = {r["tool_drug"]: r for r in recs}
                self.assertEqual(set(by_drug.keys()), set(drugs), case_id)
                for td in drugs:
                    rec = by_drug[td]
                    validate_genome_call_record(rec)
                    self.assertEqual(rec["call"], expected_calls[td], f"{case_id}:{td}")
                    self.assertEqual(rec.get("reason"), expected_reasons[td], f"{case_id}:{td}")


class PretrainedExecutionAndProjectionTests(unittest.TestCase):
    def test_proxy_call_combination_precedence(self):
        self.assertEqual(combine_proxy_calls([("R", None), ("no_call", "cov")])[0], "R")
        self.assertEqual(combine_proxy_calls([("R", None), ("failure", "err")])[0], "R")
        self.assertEqual(combine_proxy_calls([("failure", "err"), ("S", None)])[0], "failure")
        self.assertEqual(combine_proxy_calls([("no_call", "cov"), ("S", None)])[0], "no_call")
        self.assertEqual(combine_proxy_calls([("unsupported", "u"), ("S", None)])[0], "unsupported")
        self.assertEqual(combine_proxy_calls([("I", "minor"), ("S", None)])[0], "I")
        self.assertEqual(combine_proxy_calls([("S", None), ("S", None)])[0], "S")

    def test_finding9_all_5_once_a_file_sha256_dedup_cases_and_r03_conflict(self):
        """Finding 9 + R03: verify all 5 'Once a file' cases using FASTA content SHA-256."""
        adapter = load_adapter("tbprofiler")
        gids = synthetic_genome_ids(7, seed=401)
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            f_a = tdir / "a.fa"
            f_b_same_bytes = tdir / "b_copy.fa"
            f_c_diff_bytes = tdir / "c.fa"
            f_a.write_text(">c1\nATCGATCG\n", encoding="utf-8")
            f_b_same_bytes.write_text(">c1\nATCGATCG\n", encoding="utf-8")
            f_c_diff_bytes.write_text(">c1\nGCTAGCTA\n", encoding="utf-8")
            f_link = tdir / "a_link.fa"
            os.symlink(f_a, f_link)

            def make_runner(counter: list[str], fail_gid: str | None = None):
                def _run(spec, task):
                    counter.append(task.genome_id)
                    if fail_gid is not None and task.genome_id == fail_gid:
                        raise RuntimeError("simulated tool crash")
                    return [
                        {"genome_id": task.genome_id, "species_slug": task.species_slug, "reading": "who_assoc", "tool_drug": "rifampicin", "call": "R"},
                        {"genome_id": task.genome_id, "species_slug": task.species_slug, "reading": "who_assoc", "tool_drug": "isoniazid", "call": "S"},
                    ]
                return _run

            # Case 1: One file, one id, 5 datasets -> 1 run
            seen: list[str] = []
            tasks1 = [GenomeTask(gids[0], "mycobacterium_tuberculosis", f_a) for _ in range(5)]
            s1 = run_pretrained_unique_genomes(adapter, tasks1, make_runner(seen), tdir / "c1.jsonl")
            self.assertEqual(len(seen), 1)
            self.assertEqual(s1["unique_fasta_runs"], 1)

            # Case 2: One file, 5 distinct ids -> 1 run, calls mapped to all 5 ids!
            seen.clear()
            tasks2 = [GenomeTask(gids[i], "mycobacterium_tuberculosis", f_a) for i in range(5)]
            s2 = run_pretrained_unique_genomes(adapter, tasks2, make_runner(seen), tdir / "c2.jsonl")
            self.assertEqual(len(seen), 1)
            self.assertEqual(s2["unique_fasta_runs"], 1)
            self.assertEqual(s2["unique_genome_ids"], 5)
            recs2 = read_genome_calls_jsonl(tdir / "c2.jsonl")
            self.assertEqual({r["genome_id"] for r in recs2}, set(gids[:5]))

            # Case 3 (Kills R03): One id on two distinct files with EQUAL bytes -> stops on conflict!
            tasks3 = [
                GenomeTask(gids[0], "mycobacterium_tuberculosis", f_a),
                GenomeTask(gids[0], "mycobacterium_tuberculosis", f_b_same_bytes),
            ]
            with self.assertRaisesRegex(BenchError, "conflicting FASTA"):
                run_pretrained_unique_genomes(adapter, tasks3, make_runner([]), tdir / "c3.jsonl")

            # The conflicting-copy stop and the missing-file stop give counts alone, never a genome ID or a path.
            for case, tasks, expected in (
                ("conflict_1", tasks3, "conflicting FASTA/species for 1 genome ID(s)"),
                ("conflict_2", tasks3 + [
                    GenomeTask(gids[2], "mycobacterium_tuberculosis", f_a),
                    GenomeTask(gids[2], "escherichia_coli", f_a),
                    GenomeTask(gids[0], "mycobacterium_tuberculosis", f_c_diff_bytes),
                ], "conflicting FASTA/species for 2 genome ID(s)"),
                ("missing_1", [
                    GenomeTask(gids[3], "mycobacterium_tuberculosis", f_a),
                    GenomeTask(gids[4], "mycobacterium_tuberculosis", tdir / f"{gids[4]}.fa"),
                ], "missing FASTA for 1 genome ID(s)"),
                ("missing_2", [
                    GenomeTask(gids[5], "mycobacterium_tuberculosis", tdir / f"{gids[5]}.fa"),
                    GenomeTask(gids[5], "mycobacterium_tuberculosis", tdir / f"{gids[5]}.fa"),
                    GenomeTask(gids[6], "mycobacterium_tuberculosis", tdir / f"{gids[6]}.fa"),
                ], "missing FASTA for 2 genome ID(s)"),
            ):
                with self.subTest(run_stage_stop=case):
                    out_path = tdir / f"{case}.jsonl"
                    with self.assertRaises(BenchError) as ctx:
                        run_pretrained_unique_genomes(adapter, tasks, make_runner([]), out_path)
                    self.assertEqual(str(ctx.exception), expected)
                    printed = "".join(traceback.format_exception(ctx.exception))
                    for task in tasks:
                        self.assertNotIn(task.genome_id, printed)
                        self.assertNotIn(str(task.fasta_path), printed)
                    self.assertNotIn(str(tdir), printed)
                    self.assertFalse(out_path.exists())

            # Case 4: One id through symlink -> 1 run
            seen.clear()
            tasks4 = [
                GenomeTask(gids[0], "mycobacterium_tuberculosis", f_a),
                GenomeTask(gids[0], "mycobacterium_tuberculosis", f_link),
            ]
            s4 = run_pretrained_unique_genomes(adapter, tasks4, make_runner(seen), tdir / "c4.jsonl")
            self.assertEqual(len(seen), 1)
            self.assertEqual(s4["unique_fasta_runs"], 1)

            # Case 5: Two distinct ids on two distinct files with EQUAL bytes -> 1 run, mapped to both ids!
            seen.clear()
            tasks5 = [
                GenomeTask(gids[0], "mycobacterium_tuberculosis", f_a),
                GenomeTask(gids[1], "mycobacterium_tuberculosis", f_b_same_bytes),
            ]
            s5 = run_pretrained_unique_genomes(adapter, tasks5, make_runner(seen), tdir / "c5.jsonl")
            self.assertEqual(len(seen), 1)
            self.assertEqual(s5["unique_fasta_runs"], 1)
            recs5 = read_genome_calls_jsonl(tdir / "c5.jsonl")
            self.assertEqual({r["genome_id"] for r in recs5}, {gids[0], gids[1]})

            # Runtime crash on a unique FASTA writes explicit failure records (never S)
            seen.clear()
            tasks6 = [
                GenomeTask(gids[0], "mycobacterium_tuberculosis", f_a),
                GenomeTask(gids[1], "mycobacterium_tuberculosis", f_c_diff_bytes),
            ]
            s6 = run_pretrained_unique_genomes(adapter, tasks6, make_runner(seen, fail_gid=gids[1]), tdir / "c6.jsonl")
            self.assertEqual(s6["unique_fasta_runs"], 2)
            self.assertEqual(s6["failed_genomes"], 1)
            recs6 = read_genome_calls_jsonl(tdir / "c6.jsonl")
            g1_calls = [r for r in recs6 if r["genome_id"] == gids[1]]
            self.assertGreater(len(g1_calls), 0)
            self.assertTrue(all(r["call"] == "failure" and "RuntimeError" in r["reason"] for r in g1_calls))

            # Finding 15: runner emitting a record with mismatched reading MUST be refused!
            out_mismatch = tdir / "mismatch_reading.jsonl"

            def wrong_reading_runner(spec, task):
                return [
                    {
                        "genome_id": task.genome_id,
                        "species_slug": task.species_slug,
                        "reading": "tool_default",
                        "tool_drug": "rifampicin",
                        "call": "R",
                    }
                ]

            with self.assertRaisesRegex(BenchError, "mismatched reading"):
                run_pretrained_unique_genomes(
                    adapter,
                    [GenomeTask(gids[0], "mycobacterium_tuberculosis", f_a)],
                    wrong_reading_runner,
                    out_mismatch,
                    reading="who_assoc",
                )
            self.assertFalse(out_mismatch.exists())

    def test_finding11_write_genome_calls_refuses_path_inside_repo_root(self):
        gid = synthetic_genome_ids(1, seed=402)[0]
        rec = {
            "genome_id": gid,
            "species_slug": "mycobacterium_tuberculosis",
            "reading": "who_assoc",
            "tool_drug": "rifampicin",
            "call": "R",
        }
        with self.assertRaisesRegex(BenchError, "inside the repository root"):
            write_genome_calls_jsonl(REPO_ROOT / "bad_genome_calls.jsonl", [rec])
        with self.assertRaisesRegex(BenchError, "inside the repository root"):
            write_genome_calls_jsonl(REPO_ROOT / "reference" / "bad_genome_calls.jsonl", [rec])

        # The 3 genome-call file stops name a record by its place or its line, and print no key, no line text and no
        # part of the path; the bad-line stop keeps no link to the parser's error, which holds the line.
        gc_ids = synthetic_genome_ids(3, seed=4021, prefix="syn_gc")
        recs = [dict(rec, genome_id=g) for g in gc_ids]
        rows = [json.dumps(r, sort_keys=True, separators=(",", ":")) for r in recs]
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp) / f"calls_{gc_ids[0]}"
            tdir.mkdir()
            written = tdir / f"write_{gc_ids[1]}.jsonl"
            repeated = tdir / f"repeat_{gc_ids[1]}.jsonl"
            repeated.write_text("\n".join([rows[0], rows[1], "", rows[1]]) + "\n", encoding="utf-8")
            bad_line = tdir / f"bad_{gc_ids[1]}.jsonl"
            bad_line.write_text(rows[0] + "\n" + rows[1][:-9] + "\n", encoding="utf-8")
            # A file that is not UTF-8, and an OS error on the file or its folder: the codec's error holds the bytes
            # it read, and an OS error's text names the path. A file the user may not read is made by a stand-in for
            # `open`, since user 0 reads any file.
            not_utf8 = tdir / f"latin_{gc_ids[1]}.jsonl"
            not_utf8.write_bytes(rows[0].encode() + b"\n" + gc_ids[2].encode() + b"\xff\n")
            missing = tdir / f"absent_{gc_ids[2]}.jsonl"
            long_name = tdir / (f"long_{gc_ids[2]}_" + "x" * 300)[:300]
            blocker = tdir / f"file_{gc_ids[2]}"
            blocker.write_text("made-up\n", encoding="utf-8")
            full_dir = tdir / f"dir_{gc_ids[2]}.jsonl"
            full_dir.mkdir()
            (full_dir / "kept.txt").write_text("made-up\n", encoding="utf-8")
            denied = PermissionError(13, "Permission denied", str(missing))

            def read_denied():
                with mock.patch.object(Path, "open", side_effect=denied):
                    read_genome_calls_jsonl(missing)

            unreadable = "genome_calls.jsonl cannot be read"
            unwritable = "genome_calls.jsonl cannot be written"
            for case, call, expected in (
                ("write_repeated_key", lambda: write_genome_calls_jsonl(written, [recs[0], recs[1], dict(recs[0])]),
                 "duplicate genome_calls.jsonl key: record 3 repeats the key of record 1"),
                ("read_repeated_key", lambda: read_genome_calls_jsonl(repeated),
                 "genome_calls.jsonl line 4: duplicate call record, same key as line 2"),
                ("read_bad_line", lambda: read_genome_calls_jsonl(bad_line), "genome_calls.jsonl line 2: invalid JSON"),
                ("read_not_utf8", lambda: read_genome_calls_jsonl(not_utf8), "genome_calls.jsonl is not UTF-8 text"),
                ("read_missing", lambda: read_genome_calls_jsonl(missing),
                 f"{unreadable} (FileNotFoundError: No such file or directory)"),
                ("read_directory", lambda: read_genome_calls_jsonl(tdir),
                 f"{unreadable} (IsADirectoryError: Is a directory)"),
                ("read_long_name", lambda: read_genome_calls_jsonl(long_name),
                 f"{unreadable} (OSError: File name too long)"),
                ("read_denied", read_denied, f"{unreadable} (PermissionError: Permission denied)"),
                ("write_folder_is_file", lambda: write_genome_calls_jsonl(blocker / "calls.jsonl", recs),
                 f"{unwritable} (FileExistsError: File exists)"),
                ("write_long_name", lambda: write_genome_calls_jsonl(long_name, recs),
                 f"{unwritable} (OSError: File name too long)"),
                ("write_over_folder", lambda: write_genome_calls_jsonl(full_dir, recs),
                 f"{unwritable} (IsADirectoryError: Is a directory)"),
            ):
                with self.subTest(genome_calls_file_stop=case):
                    with self.assertRaises(BenchError) as ctx:
                        call()
                    self.assertEqual(str(ctx.exception), expected)
                    self.assertIsNone(ctx.exception.__cause__)
                    self.assertIsNone(ctx.exception.__context__)
                    printed = "".join(traceback.format_exception(ctx.exception))
                    for g in gc_ids:
                        self.assertNotIn(g, printed)
                    self.assertFalse(written.exists())

            # An error that is not an OS error passes on unchanged from the reader and the writer, and a clean file
            # reads the same records with any of the 3 line ends.
            other = LookupError("made-up error")
            for case, target, call in (
                ("read_other_error", "open", lambda: read_genome_calls_jsonl(missing)),
                ("write_other_error", "mkdir", lambda: write_genome_calls_jsonl(written, recs)),
            ):
                with self.subTest(genome_calls_file_stop=case):
                    with mock.patch.object(Path, target, side_effect=other):
                        with self.assertRaises(LookupError) as ctx:
                            call()
                    self.assertIs(ctx.exception, other)
                    self.assertFalse(written.exists())
            with self.subTest(genome_calls_line_ends="lf_crlf_cr"):
                read_back = []
                for tag, end in (("lf", "\n"), ("crlf", "\r\n"), ("cr", "\r")):
                    ends = tdir / f"ends_{tag}.jsonl"
                    ends.write_bytes((end.join(rows) + end).encode())
                    read_back.append(read_genome_calls_jsonl(ends))
                self.assertEqual(read_back, [recs, recs, recs])

    def test_genome_calls_validation_requires_reason_on_non_binary_calls(self):
        gid = synthetic_genome_ids(1, seed=403)[0]
        for bad_call in ("no_call", "I", "failure", "unsupported"):
            with self.subTest(call=bad_call):
                with self.assertRaises(BenchError):
                    validate_genome_call_record({
                        "genome_id": gid,
                        "species_slug": "escherichia_coli",
                        "reading": "tool_default",
                        "tool_drug": "CARBAPENEM",
                        "call": bad_call,
                    })

    def test_projection_22_plus_routes_r14_r15_r16_and_invalid_scores_refused(self):
        adapter = load_adapter("tbprofiler")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            _, meta_rif, _ = build_synthetic_export(tdir, species_slug="mycobacterium_tuberculosis", antibiotic="rifampin", n_samples=60)
            _, meta_cyc, _ = build_synthetic_export(tdir, species_slug="mycobacterium_tuberculosis", antibiotic="cycloserine", n_samples=60)
            _, meta_cip, _ = build_synthetic_export(tdir, species_slug="mycobacterium_tuberculosis", antibiotic="ciprofloxacin", n_samples=60)
            _, meta_amx, _ = build_synthetic_export(tdir, species_slug="mycobacterium_tuberculosis", antibiotic="amoxicillin", n_samples=60)

            records = []
            for idx, gid in enumerate(meta_rif["samples"]):
                # Kills R15: add a conflicting tool_default record for every genome; who_assoc must ignore it!
                records.append({"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "tool_default", "tool_drug": "rifampicin", "call": "R"})
                if idx == 59:
                    # Missing who_assoc record for last genome -> failure (never S, and never contaminated by tool_default!)
                    continue
                if idx == 0:
                    rec_rif = {"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "rifampicin", "call": "no_call", "reason": "incomplete_target_coverage"}
                elif idx == 2:
                    rec_rif = {"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "rifampicin", "call": "I", "reason": "minor_allele"}
                elif idx == 3:
                    rec_rif = {"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "rifampicin", "call": "failure", "reason": "tool_err"}
                elif idx == 4:
                    rec_rif = {"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "rifampicin", "call": "unsupported", "reason": "unsup_drug"}
                else:
                    rec_rif = {"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "rifampicin", "call": "R" if meta_rif["resistant"][idx] else "S"}
                records.append(rec_rif)
                records.append({"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "cycloserine", "call": "S"})
                records.append({"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "levofloxacin", "call": "R" if idx % 3 == 0 else "S"})
                records.append({"genome_id": gid, "species_slug": "mycobacterium_tuberculosis", "reading": "who_assoc", "tool_drug": "moxifloxacin", "call": "no_call" if idx == 1 else "S", **({"reason": "cov"} if idx == 1 else {})})

            jsonl_path = tdir / "calls.jsonl"
            write_genome_calls_jsonl(jsonl_path, records)
            loaded_recs = read_genome_calls_jsonl(jsonl_path)

            # Kills R14: score == 0.5 becomes R, 0.499999 becomes S
            exact_scores = [0.5, 0.499999, 0.500001] + [0.0 if i % 2 else 1.0 for i in range(57)]
            ep_rif = project_onto_rev14_dataset(
                adapter, loaded_recs, meta_rif, "lineage",
                comparator_scores={"scm:lineage": exact_scores},
            )
            self.assertEqual(ep_rif.support_tier, TIER_SUPPORTED_PRIMARY)
            self.assertEqual(ep_rif.calls[0], "no_call")
            self.assertEqual(ep_rif.calls[2], "I")
            self.assertEqual(ep_rif.calls[3], "failure")
            self.assertEqual(ep_rif.calls[4], "unsupported")
            self.assertEqual(ep_rif.calls[59], "failure")  # Kills R15 too (not 'R' from tool_default!)
            self.assertEqual(ep_rif.comparator_calls["scm:lineage"][:3], ("R", "S", "R"))

            # Finding 2 (projection score routes): refuse None, NaN, inf, -inf, < 0, > 1, bool, str (NEVER S!)
            for bad_val in (None, float("nan"), float("inf"), float("-inf"), -1.0, -0.0001, 1.0001, 2.0, True, "0.5"):
                with self.subTest(bad_score=bad_val):
                    bad_scores = [bad_val] + [0.2] * 59
                    with self.assertRaises(ValueError):
                        project_onto_rev14_dataset(adapter, loaded_recs, meta_rif, "lineage", comparator_scores={"scm:lineage": bad_scores})

            # Also verify missing and unknown selection_role on export are refused (Finding 16 + kills N20!)
            no_role_meta = dict(meta_rif)
            no_role_meta.pop("selection_role")
            with self.assertRaisesRegex(BenchError, "selection_role"):
                project_onto_rev14_dataset(adapter, loaded_recs, no_role_meta, "lineage")
            bad_role_meta = dict(meta_rif, selection_role="tuning")
            with self.assertRaisesRegex(BenchError, "invalid selection_role"):
                project_onto_rev14_dataset(adapter, loaded_recs, bad_role_meta, "lineage")

            # Ungraded, proxy, and unsupported projections
            ep_cyc = project_onto_rev14_dataset(adapter, loaded_recs, meta_cyc, "lineage")
            self.assertEqual(ep_cyc.support_tier, TIER_SUPPORTED_UNGRADED)
            self.assertEqual(ep_cyc.calls[59], "failure")

            ep_cip = project_onto_rev14_dataset(adapter, loaded_recs, meta_cip, "lineage")
            self.assertEqual(ep_cip.support_tier, TIER_PROXY_CLASS)
            self.assertEqual(ep_cip.calls[1], "no_call")
            self.assertEqual(ep_cip.calls[0], "R")
            self.assertEqual(ep_cip.calls[59], "failure")

            ep_amx = project_onto_rev14_dataset(adapter, loaded_recs, meta_amx, "lineage")
            self.assertEqual(ep_amx.support_tier, TIER_UNSUPPORTED)
            self.assertEqual(ep_amx.unsupported_reason, "drug_not_in_tbdb")
            self.assertTrue(all(c == "unsupported" for c in ep_amx.calls))

            # Fold-file projection (study-whole and time) + Kills R16 (bad comparator call word)
            ff_study = build_synthetic_fold_file(tdir / "study.json", meta_rif, scheme="study-whole", n_test_folds=2, n_unused=4)
            ep_study = project_onto_fold_file(adapter, loaded_recs, meta_rif, ff_study)
            self.assertEqual(ep_study.split_scheme, "study-whole")
            self.assertEqual(len(ep_study.genome_ids), 56)
            self.assertIsNotNone(ep_study.fold_file_sha256)
            self.assertEqual(ep_study.calls[-1], "failure")

            bad_comp = {"scm:study": {g: ("BOGUS_CALL" if idx == 0 else "R") for idx, g in enumerate(ep_study.genome_ids)}}
            with self.assertRaisesRegex(BenchError, "invalid comparator call"):
                project_onto_fold_file(adapter, loaded_recs, meta_rif, ff_study, comparator_calls_by_genome=bad_comp)

            ff_time = build_synthetic_fold_file(tdir / "time.json", meta_rif, scheme="time", n_test_folds=1, n_unused=4)
            ep_time = project_onto_fold_file(adapter, loaded_recs, meta_rif, ff_time)
            self.assertEqual(ep_time.split_scheme, "time")
            self.assertLess(len(ep_time.genome_ids), 56)

            # External deduplicated cohort projection (evaluation_only) + guards
            ext_cohort = {
                "format": EXTERNAL_COHORT_FORMAT,
                "cohort_name": "synth_ext_mtb",
                "dataset": "mycobacterium_tuberculosis__rifampin",
                "species_slug": "mycobacterium_tuberculosis",
                "antibiotic": "rifampin",
                "selection_role": "evaluation_only",
                "deduplicated": True,
                "samples": meta_rif["samples"][:20],
                "resistant": meta_rif["resistant"][:20],
                "lineage": meta_rif["lineage"][:20],
            }
            ep_ext = project_onto_external_cohort(adapter, loaded_recs, ext_cohort)
            self.assertEqual(ep_ext.selection_role, "evaluation_only")
            self.assertEqual(ep_ext.split_scheme, "external:synth_ext_mtb")
            self.assertEqual(ep_ext.calls[0], "no_call")
            self.assertEqual(ep_ext.calls[2], "I")
            self.assertEqual(ep_ext.calls[3], "failure")
            self.assertEqual(ep_ext.calls[4], "unsupported")

            with self.assertRaises(BenchError):
                validate_external_cohort(ext_cohort, allow_selection=True)
            with self.assertRaises(BenchError):
                project_onto_external_cohort(adapter, loaded_recs, dict(ext_cohort, selection_role="internal_cv"))
            with self.assertRaises(BenchError):
                project_onto_external_cohort(adapter, loaded_recs, dict(ext_cohort, deduplicated=False))
            with self.assertRaises(BenchError):
                project_onto_external_cohort(adapter, loaded_recs, dict(ext_cohort, samples=ext_cohort["samples"][:19] + [ext_cohort["samples"][0]]))
            bad_ext_comp = {"scm:ext": {g: ("INVALID" if idx == 0 else "S") for idx, g in enumerate(ext_cohort["samples"])}}
            with self.assertRaisesRegex(BenchError, "invalid comparator call"):
                project_onto_external_cohort(adapter, loaded_recs, ext_cohort, comparator_calls_by_genome=bad_ext_comp)

            # A dataset outside M takes an I-record ID outside the cohort, and a comparator named after that ID that
            # misses 1 genome stops with `redacted` for its name, with the ID given in any container, bytes included.
            # A name an f-string writes from bytes that are not UTF-8 holds their printed form.
            ext_i_id = synthetic_genome_ids(1, seed=2111, prefix="syn_ei")[0]
            self.assertNotIn(ext_i_id, ext_cohort["samples"])
            not_utf8_id = b"\xff" + ext_i_id.encode()
            for form, i_arg, comp_name in (
                ("list", lambda: [ext_i_id], f"scm_{ext_i_id}"),
                ("generator", lambda: (g for g in [ext_i_id]), f"scm_{ext_i_id}"),
                ("bytes_item", lambda: [ext_i_id.encode()], f"scm_{ext_i_id}"),
                ("bytes", lambda: ext_i_id.encode(), f"scm_{ext_i_id}"),
                ("bytearray", lambda: bytearray(ext_i_id.encode()), f"scm_{ext_i_id}"),
                ("bytes_item_printed", lambda: [not_utf8_id], f"scm_{not_utf8_id}"),
            ):
                short_comp = {comp_name: {g: "S" for g in ext_cohort["samples"][1:]}}
                with self.subTest(external_comparator_name=form):
                    with self.assertRaises(BenchError) as ctx:
                        project_onto_external_cohort(
                            adapter, loaded_recs, ext_cohort, comparator_calls_by_genome=short_comp, in_m=False,
                            i_record_genome_ids=i_arg(),
                        )
                    self.assertEqual(
                        str(ctx.exception), "mycobacterium_tuberculosis__rifampin: comparator redacted missing external genome"
                    )
                    self.assertNotIn(ext_i_id, "".join(traceback.format_exception(ctx.exception)))

    def test_ruling165_finding4_all_36_held_m_datasets_require_i_ids_across_3_projections(self):
        """Ruling 165 Finding 4: all 3 pretrained projections stop when ANY of the 36 held M
        datasets lacks i_record_genome_ids (None/absent) or names an ID outside the cohort;
        empty list ([] / set()) and valid in-cohort IDs pass."""
        adapter = load_adapter("amrfinderplus")
        vocab = load_vocabulary(DRUGS_RS)
        slug_to_ab = {drug_slug(ab): ab for ab in vocab.drugs}
        _, m_36 = load_rev14_m_registry()
        self.assertEqual(len(m_36), 36)
        self.assertIn("staphylococcus_aureus__vancomycin", m_36)

        # Map each of the 36 held M datasets to its (species_slug, canonical_antibiotic)
        gids = synthetic_genome_ids(6, seed=450, prefix="syn_m36")
        truth = [True, False, True, False, True, False]
        lineages = [0, 0, 1, 1, 2, 2]

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            checked = 0
            for idx, ds_id in enumerate(sorted(m_36)):
                sp, ab_slug = ds_id.split("__", 1)
                ab = slug_to_ab.get(ab_slug)
                if ab is None:
                    # Combination drugs stored in species_support.tsv
                    ab = next(
                        cd
                        for (s, cd) in adapter.species_support
                        if s == sp and drug_slug(cd) == ab_slug
                    )
                self.assertTrue(vocab.is_canonical(ab), ds_id)

                support = adapter.support_for(sp, ab)
                recs = [
                    {
                        "genome_id": gid,
                        "species_slug": sp,
                        "reading": adapter.primary_reading,
                        "tool_drug": td,
                        "call": "R" if y else "S",
                    }
                    for gid, y in zip(gids, truth)
                    for td in support.tool_drugs
                ]
                compact_doc = {
                    "id": ds_id,
                    "species_slug": sp,
                    "antibiotic": ab,
                    "sid": list(gids),
                    "y": list(truth),
                    "lineage": list(lineages),
                    "splits": {"random": {"test_fold": [0, 0, 1, 1, 2, 2]}},
                }
                ff_path = tdir / f"ff_{idx:02d}.json"
                ff_path.write_text(
                    json.dumps({
                        "format": "grm-fold-file-v1",
                        "dataset": ds_id,
                        "scheme": "study-whole",
                        "test": [gids[:4]],
                        "train": gids[4:5],
                        "unused": gids[5:6],
                    }),
                    encoding="utf-8",
                )
                ext_doc = {
                    "format": EXTERNAL_COHORT_FORMAT,
                    "cohort_name": f"synth_ext_{idx:02d}",
                    "dataset": ds_id,
                    "species_slug": sp,
                    "antibiotic": ab,
                    "selection_role": "evaluation_only",
                    "deduplicated": True,
                    "samples": list(gids),
                    "resistant": list(truth),
                    "lineage": list(lineages),
                }

                with self.subTest(dataset=ds_id):
                    # 1. Missing / None i_record_genome_ids MUST stop on all 3 projections
                    with self.assertRaisesRegex(BenchError, "i_record_genome_ids"):
                        project_onto_rev14_dataset(adapter, recs, compact_doc, "random")
                    with self.assertRaisesRegex(BenchError, "i_record_genome_ids"):
                        project_onto_fold_file(adapter, recs, compact_doc, ff_path)
                    with self.assertRaisesRegex(BenchError, "i_record_genome_ids"):
                        project_onto_external_cohort(adapter, recs, ext_doc)

                    # 2. Outside-cohort I ID MUST stop on all 3 projections
                    bad_i = [gids[0], "syn_outside_cohort_9999"]
                    with self.assertRaisesRegex(BenchError, "outside cohort"):
                        project_onto_rev14_dataset(adapter, recs, compact_doc, "random", i_record_genome_ids=bad_i)
                    with self.assertRaisesRegex(BenchError, "outside cohort"):
                        project_onto_fold_file(adapter, recs, compact_doc, ff_path, i_record_genome_ids=bad_i)
                    with self.assertRaisesRegex(BenchError, "outside cohort"):
                        project_onto_external_cohort(adapter, recs, ext_doc, i_record_genome_ids=bad_i)

                    # 3. Empty list [] and empty set() PASS on all 3 projections
                    ep_r_empty = project_onto_rev14_dataset(adapter, recs, compact_doc, "random", i_record_genome_ids=[])
                    ep_f_empty = project_onto_fold_file(adapter, recs, compact_doc, ff_path, i_record_genome_ids=set())
                    ep_e_empty = project_onto_external_cohort(adapter, recs, ext_doc, i_record_genome_ids=[])
                    for ep in (ep_r_empty, ep_f_empty, ep_e_empty):
                        self.assertTrue(ep.in_m)
                        self.assertEqual(ep.i_record_genome_ids, ())

                    # 4. Valid in-cohort I IDs PASS (including train/unused ID on fold_file!)
                    ep_r_ok = project_onto_rev14_dataset(adapter, recs, compact_doc, "random", i_record_genome_ids=[gids[0]])
                    ep_f_ok = project_onto_fold_file(adapter, recs, compact_doc, ff_path, i_record_genome_ids=[gids[0], gids[4]])
                    ep_e_ok = project_onto_external_cohort(adapter, recs, ext_doc, i_record_genome_ids={gids[1]})
                    self.assertEqual(ep_r_ok.i_record_genome_ids, (gids[0],))
                    self.assertEqual(ep_f_ok.i_record_genome_ids, tuple(sorted([gids[0], gids[4]])))
                    self.assertEqual(ep_e_ok.i_record_genome_ids, (gids[1],))
                checked += 1
            self.assertEqual(checked, 36)

            # Also verify grm export format + unknown dataset
            _, meta_m, _ = build_synthetic_export(
                tdir / "m_exp", species_slug="escherichia_coli", antibiotic="ciprofloxacin", n_samples=20, seed=42
            )
            with self.assertRaisesRegex(BenchError, "i_record_genome_ids"):
                project_onto_rev14_dataset(adapter, [], meta_m, "lineage")
            ep_exp_ok = project_onto_rev14_dataset(adapter, [], meta_m, "lineage", i_record_genome_ids=[])
            self.assertTrue(ep_exp_ok.in_m)
            self.assertEqual(ep_exp_ok.i_record_genome_ids, ())

            unk_doc = {
                "id": "vibrio_cholerae__meropenem",
                "species_slug": "vibrio_cholerae",
                "antibiotic": "meropenem",
                "sid": list(gids),
                "y": list(truth),
                "lineage": list(lineages),
                "splits": {"random": {"test_fold": [0, 0, 1, 1, 2, 2]}},
            }
            with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                project_onto_rev14_dataset(adapter, [], unk_doc, "random")
            with self.assertRaisesRegex(BenchError, "i_record_genome_ids"):
                project_onto_rev14_dataset(adapter, [], unk_doc, "random", in_m=True)
            ep_unk = project_onto_rev14_dataset(adapter, [], unk_doc, "random", in_m=False)
            self.assertFalse(ep_unk.in_m)

    def test_conflicting_in_m_refused_all_36_held_m_and_non_m_across_3_projections(self):
        """Pre-review fix: all 3 pretrained projections refuse in_m=False on all 36
        held M datasets and refuse in_m=True on committed non-M datasets with
        ValueError, accept matching explicit marks, and still serve outside-table
        datasets with explicit bool in_m."""
        adapter = load_adapter("amrfinderplus")
        vocab = load_vocabulary(DRUGS_RS)
        slug_to_ab = {drug_slug(ab): ab for ab in vocab.drugs}
        all_274, m_36 = load_rev14_m_registry()
        self.assertEqual(len(all_274), 274)
        self.assertEqual(len(m_36), 36)

        gids = synthetic_genome_ids(6, seed=455, prefix="syn_pm")
        truth = [True, False, True, False, True, False]
        lineages = [0, 0, 1, 1, 2, 2]

        def _build_docs(tdir: Path, tag: str, ds_id: str, sp: str, ab: str):
            compact_doc = {
                "id": ds_id,
                "species_slug": sp,
                "antibiotic": ab,
                "sid": list(gids),
                "y": list(truth),
                "lineage": list(lineages),
                "splits": {"random": {"test_fold": [0, 0, 1, 1, 2, 2]}},
            }
            ff_path = tdir / f"ff_{tag}.json"
            ff_path.write_text(
                json.dumps({
                    "format": "grm-fold-file-v1",
                    "dataset": ds_id,
                    "scheme": "study-whole",
                    "test": [gids[:4]],
                    "train": gids[4:5],
                    "unused": gids[5:6],
                }),
                encoding="utf-8",
            )
            ext_doc = {
                "format": EXTERNAL_COHORT_FORMAT,
                "cohort_name": f"synth_ext_{tag}",
                "dataset": ds_id,
                "species_slug": sp,
                "antibiotic": ab,
                "selection_role": "evaluation_only",
                "deduplicated": True,
                "samples": list(gids),
                "resistant": list(truth),
                "lineage": list(lineages),
            }
            return compact_doc, ff_path, ext_doc

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # 1. All 36 held M datasets: in_m=False refused with ValueError across all 3 projections;
            #    matching in_m=True (with i_record_genome_ids=[]) passes across all 3 projections.
            checked_m = 0
            for idx, ds_id in enumerate(sorted(m_36)):
                sp, ab_slug = ds_id.split("__", 1)
                ab = slug_to_ab.get(ab_slug)
                if ab is None:
                    ab = next(
                        cd
                        for (s, cd) in adapter.species_support
                        if s == sp and drug_slug(cd) == ab_slug
                    )
                compact_doc, ff_path, ext_doc = _build_docs(tdir, f"m_{idx:02d}", ds_id, sp, ab)
                with self.subTest(held_m_dataset=ds_id):
                    for i_arg in (None, []):
                        with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=False"):
                            project_onto_rev14_dataset(
                                adapter, [], compact_doc, "random", in_m=False, i_record_genome_ids=i_arg
                            )
                        with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=False"):
                            project_onto_fold_file(
                                adapter, [], compact_doc, ff_path, in_m=False, i_record_genome_ids=i_arg
                            )
                        with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=False"):
                            project_onto_external_cohort(
                                adapter, [], ext_doc, in_m=False, i_record_genome_ids=i_arg
                            )
                    ep_r = project_onto_rev14_dataset(
                        adapter, [], compact_doc, "random", in_m=True, i_record_genome_ids=[]
                    )
                    ep_f = project_onto_fold_file(
                        adapter, [], compact_doc, ff_path, in_m=True, i_record_genome_ids=[]
                    )
                    ep_e = project_onto_external_cohort(
                        adapter, [], ext_doc, in_m=True, i_record_genome_ids=[]
                    )
                    for ep in (ep_r, ep_f, ep_e):
                        self.assertIs(ep.in_m, True)
                        self.assertEqual(ep.i_record_genome_ids, ())
                checked_m += 1
            self.assertEqual(checked_m, 36)

            # 2. Committed non-M datasets (from the 238): in_m=True refused with ValueError across all 3;
            #    matching in_m=False passes across all 3.
            non_m_samples = (
                ("mycobacterium_tuberculosis__rifampin", "mycobacterium_tuberculosis", "rifampin"),
                ("escherichia_coli__tetracycline", "escherichia_coli", "tetracycline"),
                ("staphylococcus_aureus__erythromycin", "staphylococcus_aureus", "erythromycin"),
            )
            for idx, (ds_id, sp, ab) in enumerate(non_m_samples):
                self.assertIn(ds_id, all_274 - m_36)
                compact_doc, ff_path, ext_doc = _build_docs(tdir, f"nm_{idx:02d}", ds_id, sp, ab)
                with self.subTest(non_m_dataset=ds_id):
                    with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=True"):
                        project_onto_rev14_dataset(
                            adapter, [], compact_doc, "random", in_m=True, i_record_genome_ids=[]
                        )
                    with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=True"):
                        project_onto_fold_file(
                            adapter, [], compact_doc, ff_path, in_m=True, i_record_genome_ids=[]
                        )
                    with self.assertRaisesRegex(ValueError, "conflicting with caller in_m=True"):
                        project_onto_external_cohort(
                            adapter, [], ext_doc, in_m=True, i_record_genome_ids=[]
                        )
                    ep_r = project_onto_rev14_dataset(adapter, [], compact_doc, "random", in_m=False)
                    ep_f = project_onto_fold_file(adapter, [], compact_doc, ff_path, in_m=False)
                    ep_e = project_onto_external_cohort(adapter, [], ext_doc, in_m=False)
                    for ep in (ep_r, ep_f, ep_e):
                        self.assertIs(ep.in_m, False)
                        self.assertEqual(ep.i_record_genome_ids, ())

            # 3. Outside-table dataset: in_m=None refused, explicit in_m=True and in_m=False pass on all 3
            unk_ds = "vibrio_cholerae__meropenem"
            self.assertNotIn(unk_ds, all_274)
            u_doc, u_ff, u_ext = _build_docs(tdir, "unk", unk_ds, "vibrio_cholerae", "meropenem")
            with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                project_onto_rev14_dataset(adapter, [], u_doc, "random")
            with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                project_onto_fold_file(adapter, [], u_doc, u_ff)
            with self.assertRaisesRegex(BenchError, "outside the committed rev14 M-mark table"):
                project_onto_external_cohort(adapter, [], u_ext)

            for ep in (
                project_onto_rev14_dataset(adapter, [], u_doc, "random", in_m=True, i_record_genome_ids=[gids[0]]),
                project_onto_fold_file(adapter, [], u_doc, u_ff, in_m=True, i_record_genome_ids=[gids[0]]),
                project_onto_external_cohort(adapter, [], u_ext, in_m=True, i_record_genome_ids=[gids[0]]),
            ):
                self.assertIs(ep.in_m, True)
                self.assertEqual(ep.i_record_genome_ids, (gids[0],))

            for ep in (
                project_onto_rev14_dataset(adapter, [], u_doc, "random", in_m=False),
                project_onto_fold_file(adapter, [], u_doc, u_ff, in_m=False),
                project_onto_external_cohort(adapter, [], u_ext, in_m=False),
            ):
                self.assertIs(ep.in_m, False)
                self.assertEqual(ep.i_record_genome_ids, ())

            # 4. Non-bool in_m refused with ValueError across all 3 projections
            for bad_in_m in (0, 1, "false"):
                with self.assertRaisesRegex(ValueError, "in_m must be bool or None"):
                    project_onto_rev14_dataset(adapter, [], u_doc, "random", in_m=bad_in_m)  # type: ignore[arg-type]
                with self.assertRaisesRegex(ValueError, "in_m must be bool or None"):
                    project_onto_fold_file(adapter, [], u_doc, u_ff, in_m=bad_in_m)  # type: ignore[arg-type]
                with self.assertRaisesRegex(ValueError, "in_m must be bool or None"):
                    project_onto_external_cohort(adapter, [], u_ext, in_m=bad_in_m)  # type: ignore[arg-type]

            # 5. A name holding a cohort sample ID prints `redacted` in the in_m stops and the loader stops of all 3
            #    projections; a clean name still prints, and a document that lists no sample ID prints no value.
            outside_gid = synthetic_genome_ids(7, seed=455, prefix="syn_pm")[6]
            self.assertNotIn(outside_gid, gids)
            named = f"{unk_ds}_{gids[0]}"
            n_doc, n_ff, n_ext = _build_docs(tdir, "named", named, "vibrio_cholerae", "meropenem")
            n_export = {
                "id": named,
                "species_slug": "vibrio_cholerae",
                "antibiotic": "meropenem",
                "samples": list(gids),
                "resistant": list(truth),
                "lineage": list(lineages),
                "evaluation_revision": 14,
                "selection_role": "internal_cv",
                "splits": [{"plan": {"scheme": "random", "outer": [0, 0, 1, 1, 2, 2]}}],
            }
            no_role = {k: v for k, v in n_export.items() if k != "selection_role"}
            tail_out = (
                "is outside the committed rev14 M-mark table (274 datasets); "
                "caller must explicitly state in_m=True or in_m=False"
            )
            all_3 = ("rev14", "fold_file", "external")
            first_2 = ("rev14", "fold_file")
            stops = (
                ("in_m_unset", all_3, {}, {}, BenchError, f"refused: dataset redacted {tail_out}"),
                ("in_m_int", all_3, {}, {"in_m": 0}, ValueError, "redacted: in_m must be bool or None, got int"),
                ("in_m_text_id", all_3, {}, {"in_m": f"yes_{gids[1]}"}, ValueError,
                 "redacted: in_m must be bool or None, got redacted"),
                ("i_ids_absent", all_3, {}, {"in_m": True}, BenchError,
                 "redacted: marked M dataset requires i_record_genome_ids for second reading "
                 "(docs/assumption-plan-corrections.md)"),
                ("i_ids_text", all_3, {}, {"in_m": True, "i_record_genome_ids": gids[0]}, BenchError,
                 "redacted: i_record_genome_ids must be a list, tuple, or set of genome IDs"),
                ("i_ids_outside", all_3, {}, {"in_m": True, "i_record_genome_ids": [outside_gid]}, BenchError,
                 "redacted: i_record_genome_ids contains genome(s) outside cohort"),
                ("antibiotic_id", first_2, {"antibiotic": f"drug_{gids[1]}"}, {}, BenchError,
                 "redacted: antibiotic redacted is not canonical in src/drugs.rs"),
                ("revision_13", first_2, {"evaluation_revision": 13}, {}, BenchError,
                 "redacted: evaluation_revision is not 14"),
                ("role_id", first_2, {"selection_role": f"role_{gids[2]}"}, {}, BenchError,
                 "redacted: invalid selection_role redacted"),
                ("role_int", first_2, {"selection_role": 7}, {}, BenchError, "redacted: invalid selection_role int"),
                ("compact_split_absent", ("rev14_lineage",), {}, {"in_m": False}, BenchError,
                 "redacted: split 'lineage' not present in compact report"),
                ("comparator_id", all_3, {}, {"in_m": False, "comparator": f"comp_{gids[4]}"}, BenchError, None),
            )
            for case, paths, doc_edit, kwargs, exc_type, expected in stops:
                doc = dict(n_doc, **doc_edit)
                ext = dict(n_ext, **doc_edit)
                for path in paths:
                    kw = dict(kwargs)
                    comp = kw.pop("comparator", None)
                    with self.subTest(named_stop=case, path=path):
                        with self.assertRaises(exc_type) as ctx:
                            if path.startswith("rev14"):
                                scores = None if comp is None else {comp: [0.5]}
                                split = "lineage" if path == "rev14_lineage" else "random"
                                project_onto_rev14_dataset(adapter, [], doc, split, comparator_scores=scores, **kw)
                            elif path == "fold_file":
                                calls = None if comp is None else {comp: {}}
                                project_onto_fold_file(adapter, [], doc, n_ff, comparator_calls_by_genome=calls, **kw)
                            else:
                                calls = None if comp is None else {comp: {}}
                                project_onto_external_cohort(adapter, [], ext, comparator_calls_by_genome=calls, **kw)
                        want = expected
                        if want is None:
                            want = {
                                "rev14": "redacted: comparator redacted length mismatch",
                                "fold_file": "redacted: comparator redacted missing test genome",
                                "external": "redacted: comparator redacted missing external genome",
                            }[path]
                        self.assertEqual(str(ctx.exception), want)
                        printed = "".join(traceback.format_exception(ctx.exception))
                        for gid in list(gids) + [outside_gid]:
                            self.assertNotIn(gid, printed)

            export_stops = (
                ("export_role_absent", no_role, "redacted: dataset export missing required selection_role"),
                ("export_split_absent", dict(n_export, splits=[]), "redacted: split 'random' not present in dataset.json"),
                ("export_split_unavailable_id",
                 dict(n_export, splits=[{"plan": {"scheme": "random", "unavailable_reason": f"too few in {gids[3]}"}}]),
                 "redacted: split 'random' is unavailable: redacted"),
                ("export_split_unavailable_clean",
                 dict(n_export, id=unk_ds, splits=[{"plan": {"scheme": "random", "unavailable_reason": "too few"}}]),
                 f"{unk_ds}: split 'random' is unavailable: too few"),
                ("antibiotic_clean", dict(n_export, id=unk_ds, antibiotic="not_a_drug"),
                 f"{unk_ds}: antibiotic 'not_a_drug' is not canonical in src/drugs.rs"),
                ("no_sample_list", {k: v for k, v in n_export.items() if k not in ("samples", "resistant")},
                 "dataset: unrecognized rev14 dataset format"),
                ("no_sample_list_antibiotic",
                 {k: v for k, v in dict(n_export, antibiotic=f"drug_{gids[1]}").items() if k != "samples"},
                 "dataset: antibiotic str is not canonical in src/drugs.rs"),
            )
            for case, doc, expected in export_stops:
                with self.subTest(named_stop=case, path="rev14"):
                    with self.assertRaises(BenchError) as ctx:
                        project_onto_rev14_dataset(adapter, [], doc, "random", in_m=False)
                    self.assertEqual(str(ctx.exception), expected)
                    printed = "".join(traceback.format_exception(ctx.exception))
                    for gid in gids:
                        self.assertNotIn(gid, printed)
            for case, doc, expected in export_stops[:1] + export_stops[4:5]:
                with self.subTest(named_stop=case, path="fold_file"):
                    with self.assertRaises(BenchError) as ctx:
                        project_onto_fold_file(adapter, [], doc, n_ff, in_m=False)
                    self.assertEqual(str(ctx.exception), expected)

            # The stop for an I-record ID outside the cohort prints `redacted` for a name that holds that I-record ID
            # in all 5 projection kinds. The 3 I-record stops still print a clean name, and a text I-record argument
            # stops at the list-type check with that clean name, since its letters are not IDs.
            o_name = f"{unk_ds}_{outside_gid}"
            o_doc, o_ff, o_ext = _build_docs(tdir, "outside_named", o_name, "vibrio_cholerae", "meropenem")
            docs_by_name = {
                o_name: (o_doc, dict(n_export, id=o_name), o_ff, o_ext),
                unk_ds: (u_doc, dict(n_export, id=unk_ds), u_ff, u_ext),
            }
            i_tail = "i_record_genome_ids for second reading (docs/assumption-plan-corrections.md)"
            for case, name, i_arg, expected in (
                ("outside_held_by_name", o_name, [outside_gid],
                 "redacted: i_record_genome_ids contains genome(s) outside cohort"),
                ("outside_clean", unk_ds, (gids[0], outside_gid),
                 f"{unk_ds}: i_record_genome_ids contains genome(s) outside cohort"),
                ("absent_clean", unk_ds, None, f"{unk_ds}: marked M dataset requires {i_tail}"),
                ("text_clean", unk_ds, outside_gid,
                 f"{unk_ds}: i_record_genome_ids must be a list, tuple, or set of genome IDs"),
            ):
                compact, export, ff, ext = docs_by_name[name]
                for kind in ("rev14_compact", "rev14_export", "fold_compact", "fold_export", "external"):
                    with self.subTest(i_record_stop=case, kind=kind):
                        with self.assertRaises(BenchError) as ctx:
                            kw = {"in_m": True, "i_record_genome_ids": i_arg}
                            if kind == "rev14_compact":
                                project_onto_rev14_dataset(adapter, [], compact, "random", **kw)
                            elif kind == "rev14_export":
                                project_onto_rev14_dataset(adapter, [], export, "random", **kw)
                            elif kind == "fold_compact":
                                project_onto_fold_file(adapter, [], compact, ff, **kw)
                            elif kind == "fold_export":
                                project_onto_fold_file(adapter, [], export, ff, **kw)
                            else:
                                project_onto_external_cohort(adapter, [], ext, **kw)
                        self.assertEqual(str(ctx.exception), expected)
                        printed = "".join(traceback.format_exception(ctx.exception))
                        for gid in list(gids) + [outside_gid]:
                            self.assertNotIn(gid, printed)

            # From the first stop that names the dataset, a name that holds an I-record ID outside the cohort prints
            # `redacted`, with the I-record IDs given in any container, in all 5 projection kinds.
            def project(kind, compact, export, ff, ext, comparator=None, **kw):
                if kind == "rev14_compact":
                    scores = None if comparator is None else {comparator: [0.5]}
                    return project_onto_rev14_dataset(adapter, [], compact, "random", comparator_scores=scores, **kw)
                if kind == "rev14_export":
                    scores = None if comparator is None else {comparator: [0.5]}
                    return project_onto_rev14_dataset(adapter, [], export, "random", comparator_scores=scores, **kw)
                calls = None if comparator is None else {comparator: {}}
                if kind == "fold_compact":
                    return project_onto_fold_file(adapter, [], compact, ff, comparator_calls_by_genome=calls, **kw)
                if kind == "fold_export":
                    return project_onto_fold_file(adapter, [], export, ff, comparator_calls_by_genome=calls, **kw)
                return project_onto_external_cohort(adapter, [], ext, comparator_calls_by_genome=calls, **kw)

            all_5 = ("rev14_compact", "rev14_export", "fold_compact", "fold_export", "external")
            first_4 = all_5[:4]
            number_sample = 58213  # a made-up number given as 1 sample ID
            self.assertNotIn(str(number_sample), o_name)
            comparator_tail = {
                "rev14_compact": "length mismatch",
                "rev14_export": "length mismatch",
                "fold_compact": "missing test genome",
                "fold_export": "missing test genome",
                "external": "missing external genome",
            }
            for case, kinds, doc_edit, i_arg, kwargs, exc_type, expected in (
                ("in_m_int_list", all_5, {}, lambda: [outside_gid], {"in_m": 0}, ValueError,
                 "redacted: in_m must be bool or None, got int"),
                ("in_m_unset_dict", all_5, {}, lambda: {outside_gid: 1}, {}, BenchError,
                 f"refused: dataset redacted {tail_out}"),
                ("text_named", all_5, {}, lambda: outside_gid, {"in_m": True}, BenchError,
                 "redacted: i_record_genome_ids must be a list, tuple, or set of genome IDs"),
                ("comparator_not_m_tuple", all_5, {}, lambda: (outside_gid,), {"in_m": False, "comparator": "comp_a"},
                 BenchError, None),
                ("revision_generator", first_4, {"evaluation_revision": 13}, lambda: (g for g in [outside_gid]),
                 {"in_m": True}, BenchError, "redacted: evaluation_revision is not 14"),
                ("antibiotic_keys", first_4, {"antibiotic": "not_a_drug"}, lambda: {outside_gid: 1}.keys(),
                 {"in_m": True}, BenchError, "redacted: antibiotic 'not_a_drug' is not canonical in src/drugs.rs"),
                ("role_frozenset", first_4, {"selection_role": "mystery_role"}, lambda: frozenset({outside_gid}),
                 {"in_m": True}, BenchError, "redacted: invalid selection_role 'mystery_role'"),
                ("number_sample_set", first_4, {"samples": [number_sample, *gids[1:]]}, lambda: {outside_gid},
                 {"in_m": True}, BenchError, "redacted: 1 sample ID(s) are not text"),
            ):
                compact = dict(o_doc, **{("sid" if k == "samples" else k): v for k, v in doc_edit.items()})
                export = dict(n_export, id=o_name, **doc_edit)
                for kind in kinds:
                    with self.subTest(i_record_named_stop=case, kind=kind):
                        with self.assertRaises(exc_type) as ctx:
                            project(kind, compact, export, o_ff, o_ext, i_record_genome_ids=i_arg(), **kwargs)
                        want = expected or f"redacted: comparator comp_a {comparator_tail[kind]}"
                        self.assertEqual(str(ctx.exception), want)
                        printed = "".join(traceback.format_exception(ctx.exception))
                        for gid in list(gids) + [outside_gid]:
                            self.assertNotIn(gid, printed)

            # The fold file's dataset stop reads the same I-record IDs: a name that holds one prints `redacted` on
            # either side of the stop, with the IDs given in any container, bytes included.
            for form, i_arg in (
                ("list", lambda: [outside_gid]),
                ("generator", lambda: (g for g in [outside_gid])),
                ("bytes_item", lambda: [outside_gid.encode()]),
                ("bytes", lambda: outside_gid.encode()),
                ("bytearray_item", lambda: (bytearray(outside_gid.encode()),)),
            ):
                for side, compact, export, ff, expected in (
                    ("export_name", o_doc, dict(n_export, id=o_name), u_ff,
                     f"fold file is for dataset {unk_ds!r}, not redacted"),
                    ("file_name", u_doc, dict(n_export, id=unk_ds), o_ff,
                     f"fold file is for dataset redacted, not {unk_ds!r}"),
                ):
                    for kind in ("fold_compact", "fold_export"):
                        with self.subTest(fold_file_i_record_stop=side, form=form, kind=kind):
                            with self.assertRaises(BenchError) as ctx:
                                project(kind, compact, export, ff, None, in_m=False, i_record_genome_ids=i_arg())
                            self.assertEqual(str(ctx.exception), expected)
                            printed = "".join(traceback.format_exception(ctx.exception))
                            for gid in list(gids) + [outside_gid]:
                                self.assertNotIn(gid, printed)

            # The I-record argument is read once: a generator lists its IDs at the first stop and still gives them to
            # the result, and a value that is not iterable lists nothing and meets the same checks as before. A
            # document with an empty sample list still prints the field name, I-record IDs or not.
            for kind in all_5:
                with self.subTest(i_record_read_once=kind):
                    with self.assertRaises(ValueError) as ctx:
                        project(kind, o_doc, dict(n_export, id=o_name), o_ff, o_ext, in_m=0,
                                i_record_genome_ids=(g for g in [outside_gid]))
                    self.assertEqual(str(ctx.exception), "redacted: in_m must be bool or None, got int")
                    u_export = dict(n_export, id=unk_ds)
                    in_cohort = (g for g in gids[:2])
                    ep = project(kind, u_doc, u_export, u_ff, u_ext, in_m=True, i_record_genome_ids=in_cohort)
                    self.assertEqual(ep.i_record_genome_ids, tuple(sorted(gids[:2])))
                    ep = project(kind, u_doc, u_export, u_ff, u_ext, in_m=False, i_record_genome_ids=7)
                    self.assertEqual(ep.i_record_genome_ids, ())
                    with self.assertRaises(TypeError):
                        project(kind, u_doc, u_export, u_ff, u_ext, in_m=True, i_record_genome_ids=7)
                    if kind != "external":
                        e_compact = dict(u_doc, sid=[], y=[], lineage=[], splits={"random": {"test_fold": []}})
                        e_export = dict(u_export, samples=[], resistant=[], lineage=[],
                                        splits=[{"plan": {"scheme": "random", "outer": []}}])
                        with self.assertRaises(BenchError) as ctx:
                            project(kind, e_compact, e_export, u_ff, u_ext, in_m=True, i_record_genome_ids=outside_gid)
                        self.assertEqual(
                            str(ctx.exception), "dataset: i_record_genome_ids must be a list, tuple, or set of genome IDs"
                        )

            # A dataset given as a number, equal to a number sample ID, prints its type name in the stop for sample
            # IDs that are not text.
            number_id = 58213  # a made-up number used as both the dataset and 1 sample ID
            num_compact = dict(n_doc, id=number_id, sid=[number_id, *gids[1:]])
            num_export = dict(n_export, id=number_id, samples=[number_id, *gids[1:]])
            for kind, call in (
                ("rev14_compact", lambda: project_onto_rev14_dataset(adapter, [], num_compact, "random", in_m=False)),
                ("rev14_export", lambda: project_onto_rev14_dataset(adapter, [], num_export, "random", in_m=False)),
                ("fold_compact", lambda: project_onto_fold_file(adapter, [], num_compact, n_ff, in_m=False)),
                ("fold_export", lambda: project_onto_fold_file(adapter, [], num_export, n_ff, in_m=False)),
            ):
                with self.subTest(number_dataset=kind):
                    with self.assertRaises(BenchError) as ctx:
                        call()
                    self.assertEqual(str(ctx.exception), "int: 1 sample ID(s) are not text")

            # A clean name still prints in the comparator stops.
            with self.assertRaises(BenchError) as ctx:
                project_onto_rev14_dataset(adapter, [], u_doc, "random", in_m=False, comparator_scores={"comp_a": [0.5]})
            self.assertEqual(str(ctx.exception), f"{unk_ds}: comparator comp_a length mismatch")

    def test_ruling169_text_and_bytes_i_record_ids_stopped_across_3_projections_kills_x10(self):
        """Ruling 169 Item 6 + kills X10: empty str '', empty bytes b'', non-empty str 'g1',
        and non-empty bytes b'g1' passed as i_record_genome_ids on a held M dataset are
        refused at all 3 pretrained projections."""
        adapter = load_adapter("amrfinderplus")
        gids = synthetic_genome_ids(6, seed=460, prefix="syn_x10")
        truth = [True, False, True, False, True, False]
        lineages = [0, 0, 1, 1, 2, 2]
        held_m_cases = (
            ("staphylococcus_aureus__vancomycin", "staphylococcus_aureus", "vancomycin"),
            ("escherichia_coli__ciprofloxacin", "escherichia_coli", "ciprofloxacin"),
        )
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            for idx, (ds_id, sp, ab) in enumerate(held_m_cases):
                compact_doc = {
                    "id": ds_id,
                    "species_slug": sp,
                    "antibiotic": ab,
                    "sid": list(gids),
                    "y": list(truth),
                    "lineage": list(lineages),
                    "splits": {"random": {"test_fold": [0, 0, 1, 1, 2, 2]}},
                }
                ff_path = tdir / f"x10_ff_{idx}.json"
                ff_path.write_text(
                    json.dumps({
                        "format": "grm-fold-file-v1",
                        "dataset": ds_id,
                        "scheme": "study-whole",
                        "test": [gids[:4]],
                        "train": gids[4:5],
                        "unused": gids[5:6],
                    }),
                    encoding="utf-8",
                )
                ext_doc = {
                    "format": EXTERNAL_COHORT_FORMAT,
                    "cohort_name": f"synth_x10_{idx}",
                    "dataset": ds_id,
                    "species_slug": sp,
                    "antibiotic": ab,
                    "selection_role": "evaluation_only",
                    "deduplicated": True,
                    "samples": list(gids),
                    "resistant": list(truth),
                    "lineage": list(lineages),
                }
                for bad_i_ids in ("", b"", "g1", b"g1"):
                    with self.subTest(dataset=ds_id, i_record_genome_ids=bad_i_ids):
                        with self.assertRaisesRegex(BenchError, "must be a list, tuple, or set of genome IDs"):
                            project_onto_rev14_dataset(
                                adapter, [], compact_doc, "random", i_record_genome_ids=bad_i_ids  # type: ignore[arg-type]
                            )
                        with self.assertRaisesRegex(BenchError, "must be a list, tuple, or set of genome IDs"):
                            project_onto_fold_file(
                                adapter, [], compact_doc, ff_path, i_record_genome_ids=bad_i_ids  # type: ignore[arg-type]
                            )
                        with self.assertRaisesRegex(BenchError, "must be a list, tuple, or set of genome IDs"):
                            project_onto_external_cohort(
                                adapter, [], ext_doc, i_record_genome_ids=bad_i_ids  # type: ignore[arg-type]
                            )

    def test_ruling169_near_miss_held_m_names_stopped_across_3_pretrained_projections(self):
        """Ruling 169 Item 4: all 3 near-miss forms (spaces, case, underscore runs) across
        all 36 held M datasets (108 cases + expanded underscores) stop with ValueError at
        all 3 pretrained projections even when in_m=False or in_m=True is explicitly given."""
        adapter = load_adapter("amrfinderplus")
        vocab = load_vocabulary(DRUGS_RS)
        slug_to_ab = {drug_slug(ab): ab for ab in vocab.drugs}
        _, m_36 = load_rev14_m_registry()
        self.assertEqual(len(m_36), 36)

        gids = synthetic_genome_ids(6, seed=465, prefix="syn_nm")
        truth = [True, False, True, False, True, False]
        lineages = [0, 0, 1, 1, 2, 2]

        with tempfile.TemporaryDirectory() as tmp:
            ff_path = Path(tmp) / "near_miss_ff.json"
            three_form_cases = 0
            for ds_id in sorted(m_36):
                sp, ab_slug = ds_id.split("__", 1)
                ab = slug_to_ab.get(ab_slug)
                if ab is None:
                    ab = next(
                        cd
                        for (s, cd) in adapter.species_support
                        if s == sp and drug_slug(cd) == ab_slug
                    )
                near_misses = [
                    ("spaces", f" {ds_id} "),
                    ("upper", ds_id.upper()),
                    ("single_underscore", ds_id.replace("__", "_")),
                    ("triple_underscore", ds_id.replace("__", "___")),
                ]
                for form_name, bad_ds in near_misses:
                    if form_name in ("spaces", "upper", "single_underscore"):
                        three_form_cases += 1
                    compact_doc = {
                        "id": bad_ds,
                        "species_slug": sp,
                        "antibiotic": ab,
                        "sid": list(gids),
                        "y": list(truth),
                        "lineage": list(lineages),
                        "splits": {"random": {"test_fold": [0, 0, 1, 1, 2, 2]}},
                    }
                    ff_path.write_text(
                        json.dumps({
                            "format": "grm-fold-file-v1",
                            "dataset": bad_ds,
                            "scheme": "study-whole",
                            "test": [gids[:4]],
                            "train": gids[4:5],
                            "unused": gids[5:6],
                        }),
                        encoding="utf-8",
                    )
                    ext_doc = {
                        "format": EXTERNAL_COHORT_FORMAT,
                        "cohort_name": "synth_nm_ext",
                        "dataset": bad_ds,
                        "species_slug": sp,
                        "antibiotic": ab,
                        "selection_role": "evaluation_only",
                        "deduplicated": True,
                        "samples": list(gids),
                        "resistant": list(truth),
                        "lineage": list(lineages),
                    }
                    for in_m_val in (False, True, None):
                        with self.subTest(dataset=ds_id, form=form_name, in_m=in_m_val):
                            with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                                project_onto_rev14_dataset(
                                    adapter, [], compact_doc, "random", in_m=in_m_val, i_record_genome_ids=[]
                                )
                            with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                                project_onto_fold_file(
                                    adapter, [], compact_doc, ff_path, in_m=in_m_val, i_record_genome_ids=[]
                                )
                            with self.assertRaisesRegex(ValueError, "near-miss of held M dataset"):
                                project_onto_external_cohort(
                                    adapter, [], ext_doc, in_m=in_m_val, i_record_genome_ids=[]
                                )
            self.assertEqual(three_form_cases, 108)

    def test_export_evaluation_revision_checked_on_both_projection_paths(self):
        """Both project_onto_rev14_dataset and project_onto_fold_file stop on any
        grm export whose evaluation_revision is not 14 (without echoing the document's
        value), while revision 14 exports and compact reports with no revision still project
        (kills V1, V2, V3, V4, V5, V6). A compact report that states an evaluation_revision
        other than the integer 14 stops on both paths, and one that states 14 projects."""
        adapter = load_adapter("tbprofiler")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            _, meta_rev14, _ = build_synthetic_export(
                tdir,
                species_slug="mycobacterium_tuberculosis",
                antibiotic="rifampin",
                n_samples=60,
            )
            ds_id = str(meta_rev14["id"])
            expected_stop = f"{ds_id}: evaluation_revision is not 14"
            listed_gid = str(meta_rev14["samples"][0])
            ff_path = build_synthetic_fold_file(
                tdir / "time.json",
                meta_rev14,
                scheme="time",
                n_test_folds=1,
                n_unused=4,
            )
            records = [
                {
                    "genome_id": gid,
                    "species_slug": "mycobacterium_tuberculosis",
                    "reading": "who_assoc",
                    "tool_drug": "rifampicin",
                    "call": "R" if meta_rev14["resistant"][idx] else "S",
                }
                for idx, gid in enumerate(meta_rev14["samples"])
            ]

            class _RaisingEqRev:
                def __eq__(self, other: object) -> bool:
                    raise RuntimeError("eq_boom")

            class _LyingIntRev(int):
                def __eq__(self, other: object) -> bool:
                    return True

            missing_sentinel = object()
            for case_name, rev_val in (
                ("rev_13", 13),
                ("rev_15", 15),
                ("no_rev", missing_sentinel),
                ("str_14", "14"),
                ("listed_genome_id", listed_gid),
                ("float_14", 14.0),
                ("bool_true", True),
                ("raising_eq", _RaisingEqRev()),
                ("lying_int_sub", _LyingIntRev(13)),
            ):
                bad_doc = dict(meta_rev14)
                if rev_val is missing_sentinel:
                    bad_doc.pop("evaluation_revision", None)
                else:
                    bad_doc["evaluation_revision"] = rev_val

                with self.subTest(path="rev14_dataset", case=case_name):
                    with self.assertRaises(BenchError) as cm_rev:
                        project_onto_rev14_dataset(adapter, records, bad_doc, "lineage")
                    msg_rev = str(cm_rev.exception)
                    self.assertEqual(msg_rev, expected_stop)
                    self.assertNotIn(listed_gid, msg_rev)

                with self.subTest(path="fold_file", case=case_name):
                    with self.assertRaises(BenchError) as cm_ff:
                        project_onto_fold_file(adapter, records, bad_doc, ff_path)
                    msg_ff = str(cm_ff.exception)
                    self.assertEqual(msg_ff, expected_stop)
                    self.assertNotIn(listed_gid, msg_ff)

            # Revision check runs before selection_role check on both paths.
            bad_rev_no_role = dict(meta_rev14, evaluation_revision=13)
            bad_rev_no_role.pop("selection_role", None)
            with self.assertRaises(BenchError) as cm_rev_order:
                project_onto_rev14_dataset(adapter, records, bad_rev_no_role, "lineage")
            self.assertEqual(str(cm_rev_order.exception), expected_stop)
            with self.assertRaises(BenchError) as cm_ff_order:
                project_onto_fold_file(adapter, records, bad_rev_no_role, ff_path)
            self.assertEqual(str(cm_ff_order.exception), expected_stop)

            # A document holding both "samples" and "sid" is read as an export on both paths.
            both_keys = dict(
                meta_rev14,
                evaluation_revision=13,
                sid=list(meta_rev14["samples"]),
                y=list(meta_rev14["resistant"]),
            )
            with self.assertRaises(BenchError) as cm_both_rev:
                project_onto_rev14_dataset(adapter, records, both_keys, "lineage")
            self.assertEqual(str(cm_both_rev.exception), expected_stop)
            with self.assertRaises(BenchError) as cm_both_ff:
                project_onto_fold_file(adapter, records, both_keys, ff_path)
            self.assertEqual(str(cm_both_ff.exception), expected_stop)

            # Revision 14 export still projects on both paths.
            ep_rev14_exp = project_onto_rev14_dataset(adapter, records, meta_rev14, "lineage")
            self.assertEqual(ep_rev14_exp.dataset, ds_id)
            self.assertEqual(ep_rev14_exp.split_scheme, "lineage")
            self.assertEqual(ep_rev14_exp.support_tier, TIER_SUPPORTED_PRIMARY)
            self.assertEqual(len(ep_rev14_exp.genome_ids), 60)

            ep_ff_exp = project_onto_fold_file(adapter, records, meta_rev14, ff_path)
            self.assertEqual(ep_ff_exp.dataset, ds_id)
            self.assertEqual(ep_ff_exp.split_scheme, "time")
            self.assertEqual(ep_ff_exp.support_tier, TIER_SUPPORTED_PRIMARY)
            self.assertIsNotNone(ep_ff_exp.fold_file_sha256)

            # Compact report with no evaluation_revision key still projects on both paths (kills V4).
            compact_doc = {
                "id": ds_id,
                "species_slug": "mycobacterium_tuberculosis",
                "antibiotic": "rifampin",
                "sid": list(meta_rev14["samples"]),
                "y": list(meta_rev14["resistant"]),
                "lineage": list(meta_rev14["lineage"]),
                "splits": {"lineage": {"test_fold": [i % 5 for i in range(60)]}},
            }
            self.assertNotIn("evaluation_revision", compact_doc)

            ep_rev14_cmp = project_onto_rev14_dataset(adapter, records, compact_doc, "lineage")
            self.assertEqual(ep_rev14_cmp.dataset, ds_id)
            self.assertEqual(ep_rev14_cmp.split_scheme, "lineage")
            self.assertEqual(ep_rev14_cmp.support_tier, TIER_SUPPORTED_PRIMARY)
            self.assertEqual(len(ep_rev14_cmp.genome_ids), 60)

            ep_ff_cmp = project_onto_fold_file(adapter, records, compact_doc, ff_path)
            self.assertEqual(ep_ff_cmp.dataset, ds_id)
            self.assertEqual(ep_ff_cmp.split_scheme, "time")
            self.assertEqual(ep_ff_cmp.support_tier, TIER_SUPPORTED_PRIMARY)
            self.assertEqual(ep_ff_cmp.genome_ids, ep_ff_exp.genome_ids)
            self.assertEqual(ep_ff_cmp.calls, ep_ff_exp.calls)

            # A compact report that states a revision other than the integer 14 stops on both paths, as an export does.
            for case_name, rev_val in (
                ("rev_13", 13),
                ("rev_15", 15),
                ("str_14", "14"),
                ("listed_genome_id", listed_gid),
                ("float_14", 14.0),
                ("bool_true", True),
                ("raising_eq", _RaisingEqRev()),
                ("lying_int_sub", _LyingIntRev(13)),
            ):
                compact_bad = dict(compact_doc, evaluation_revision=rev_val)
                for path in ("rev14_dataset", "fold_file"):
                    with self.subTest(compact_path=path, case=case_name):
                        with self.assertRaises(BenchError) as cm_cmp:
                            if path == "rev14_dataset":
                                project_onto_rev14_dataset(adapter, records, compact_bad, "lineage")
                            else:
                                project_onto_fold_file(adapter, records, compact_bad, ff_path)
                        self.assertEqual(str(cm_cmp.exception), expected_stop)
                        self.assertNotIn(listed_gid, str(cm_cmp.exception))

            compact_14 = dict(compact_doc, evaluation_revision=14)
            ep_rev14_cmp14 = project_onto_rev14_dataset(adapter, records, compact_14, "lineage")
            self.assertEqual(ep_rev14_cmp14, ep_rev14_cmp)
            ep_ff_cmp14 = project_onto_fold_file(adapter, records, compact_14, ff_path)
            self.assertEqual(ep_ff_cmp14, ep_ff_cmp)

    def test_projections_refuse_duplicate_call_keys(self):
        """All three projections refuse duplicate (species_slug, genome_id, tool_drug)
        keys under the projected reading (including same-call repeats, triple repeats,
        and repeated genome failure records), report only the duplicate count with no
        listed genome ID, and leave other-reading, other-drug, and other-species
        records untouched (kills D1-D8)."""
        adapter = load_adapter("tbprofiler")
        sp = "mycobacterium_tuberculosis"
        ab = "rifampin"
        tool_drug = "rifampicin"
        other_drug = "ethambutol"
        other_sp = "escherichia_coli"
        proj_reading = "who_assoc"
        other_reading = "tool_default"

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            _, meta_rev14, _ = build_synthetic_export(
                tdir,
                species_slug=sp,
                antibiotic=ab,
                n_samples=60,
                seed=470,
            )
            ds_id = str(meta_rev14["id"])
            ff_path = build_synthetic_fold_file(
                tdir / "dup_calls_ff.json",
                meta_rev14,
                scheme="study-whole",
                n_test_folds=2,
                n_unused=4,
            )
            ff_doc = json.loads(ff_path.read_text(encoding="utf-8"))
            test_gids = [g for fold in ff_doc["test"] for g in fold]
            target_gid = test_gids[0]
            second_gid = test_gids[1]

            ext_doc = {
                "format": EXTERNAL_COHORT_FORMAT,
                "cohort_name": "synth_dup_ext",
                "dataset": ds_id,
                "species_slug": sp,
                "antibiotic": ab,
                "selection_role": "evaluation_only",
                "deduplicated": True,
                "samples": list(meta_rev14["samples"]),
                "resistant": list(meta_rev14["resistant"]),
                "lineage": list(meta_rev14["lineage"]),
            }

            base_records = [
                {
                    "genome_id": gid,
                    "species_slug": sp,
                    "reading": proj_reading,
                    "tool_drug": tool_drug,
                    "call": "R" if idx % 2 == 0 else "S",
                }
                for idx, gid in enumerate(meta_rev14["samples"])
            ]
            target_base = next(r for r in base_records if r["genome_id"] == target_gid)
            target_opposing = "S" if target_base["call"] == "R" else "R"
            without_target = [r for r in base_records if r["genome_id"] != target_gid]
            without_two = [
                r for r in base_records if r["genome_id"] not in (target_gid, second_gid)
            ]

            def make_rec(
                gid: str,
                call: str,
                *,
                drug: str = tool_drug,
                reading: str = proj_reading,
                species: str = sp,
                reason: str | None = None,
            ) -> dict[str, object]:
                rec: dict[str, object] = {
                    "genome_id": gid,
                    "species_slug": species,
                    "reading": reading,
                    "tool_drug": drug,
                    "call": call,
                }
                if reason is not None:
                    rec["reason"] = reason
                return rec

            projections = (
                (
                    "rev14_dataset",
                    lambda recs: project_onto_rev14_dataset(
                        adapter, recs, meta_rev14, "lineage", reading=proj_reading
                    ),
                ),
                (
                    "fold_file",
                    lambda recs: project_onto_fold_file(
                        adapter, recs, meta_rev14, ff_path, reading=proj_reading
                    ),
                ),
                (
                    "external_cohort",
                    lambda recs: project_onto_external_cohort(
                        adapter, recs, ext_doc, reading=proj_reading
                    ),
                ),
            )

            for path_name, project_fn in projections:
                ep_base = project_fn(base_records)
                self.assertEqual(ep_base.tool, "tbprofiler")
                self.assertEqual(ep_base.support_tier, TIER_SUPPORTED_PRIMARY)
                target_pos = ep_base.genome_ids.index(target_gid)

                def assert_stops(
                    recs: list[dict[str, object]], expected_count: int, case_name: str
                ) -> None:
                    want = (
                        f"duplicate genome call records: {expected_count} record(s) "
                        "repeat a species, genome and tool drug key"
                    )
                    with self.subTest(path=path_name, case=case_name):
                        with self.assertRaises(BenchError) as cm:
                            project_fn(recs)
                        msg = str(cm.exception)
                        self.assertEqual(msg, want)
                        for gid in meta_rev14["samples"]:
                            self.assertNotIn(gid, msg)
                        self.assertNotIn(sp, msg)
                        self.assertNotIn(tool_drug, msg)
                        self.assertNotIn("__genome__", msg)

                # Opposing calls in both orders stop with count 1 (kills D1, D2, D4, D5).
                assert_stops(
                    without_target
                    + [make_rec(target_gid, "R"), make_rec(target_gid, "S")],
                    1,
                    "opposing_r_then_s",
                )
                assert_stops(
                    without_target
                    + [make_rec(target_gid, "S"), make_rec(target_gid, "R")],
                    1,
                    "opposing_s_then_r",
                )

                # Repeated key with the same call still stops with count 1 (kills D3).
                assert_stops(
                    without_target
                    + [make_rec(target_gid, "R"), make_rec(target_gid, "R")],
                    1,
                    "same_call_r",
                )
                assert_stops(
                    without_target
                    + [make_rec(target_gid, "S"), make_rec(target_gid, "S")],
                    1,
                    "same_call_s",
                )

                # Three records sharing one key report count 2.
                assert_stops(
                    without_target
                    + [
                        make_rec(target_gid, "R"),
                        make_rec(target_gid, "S"),
                        make_rec(target_gid, "R"),
                    ],
                    2,
                    "three_records_one_key",
                )

                # Two distinct keys each repeated once also report count 2.
                assert_stops(
                    without_two
                    + [
                        make_rec(target_gid, "R"),
                        make_rec(target_gid, "S"),
                        make_rec(second_gid, "S"),
                        make_rec(second_gid, "S"),
                    ],
                    2,
                    "two_keys_repeated_once_each",
                )

                # One genome failure record projects as failure; two stop with count 1 (kills D7).
                with self.subTest(path=path_name, case="single_genome_failure_projects"):
                    ep_gfail = project_fn(
                        without_target
                        + [
                            make_rec(
                                target_gid,
                                "failure",
                                drug="__genome__",
                                reason="tool_crash",
                            )
                        ]
                    )
                    self.assertEqual(ep_gfail.calls[target_pos], "failure")

                assert_stops(
                    without_target
                    + [
                        make_rec(
                            target_gid,
                            "failure",
                            drug="__genome__",
                            reason="tool_crash",
                        ),
                        make_rec(
                            target_gid,
                            "failure",
                            drug="__genome__",
                            reason="tool_crash",
                        ),
                    ],
                    1,
                    "duplicate_genome_failure_same_reason",
                )
                assert_stops(
                    without_target
                    + [
                        make_rec(
                            target_gid,
                            "failure",
                            drug="__genome__",
                            reason="tool_crash",
                        ),
                        make_rec(
                            target_gid,
                            "failure",
                            drug="__genome__",
                            reason="timeout",
                        ),
                    ],
                    1,
                    "duplicate_genome_failure_diff_reason",
                )

                # Same key under another reading leaves the result equal (kills D8).
                other_reading_rec = make_rec(
                    target_gid, target_opposing, reading=other_reading
                )
                with self.subTest(path=path_name, case="other_reading_after"):
                    self.assertEqual(
                        project_fn(base_records + [other_reading_rec]), ep_base
                    )
                with self.subTest(path=path_name, case="other_reading_before"):
                    self.assertEqual(
                        project_fn([other_reading_rec] + base_records), ep_base
                    )
                with self.subTest(path=path_name, case="other_reading_duplicate_ignored"):
                    self.assertEqual(
                        project_fn(
                            base_records + [other_reading_rec, dict(other_reading_rec)]
                        ),
                        ep_base,
                    )

                # Another tool_drug for the same genome leaves the result equal (kills D6).
                with self.subTest(path=path_name, case="distinct_tool_drug_same_genome"):
                    self.assertEqual(
                        project_fn(
                            base_records
                            + [make_rec(target_gid, target_opposing, drug=other_drug)]
                        ),
                        ep_base,
                    )

                # Another species_slug for the same genome and tool_drug leaves the result equal.
                with self.subTest(path=path_name, case="distinct_species_same_genome"):
                    self.assertEqual(
                        project_fn(
                            base_records
                            + [make_rec(target_gid, target_opposing, species=other_sp)]
                        ),
                        ep_base,
                    )

                # A key that differs from a read key only by case or a trailing space
                # is another key, so the result stays equal.
                with self.subTest(path=path_name, case="tool_drug_other_case"):
                    self.assertEqual(
                        project_fn(
                            base_records
                            + [make_rec(target_gid, target_opposing, drug=tool_drug.upper())]
                        ),
                        ep_base,
                    )
                with self.subTest(path=path_name, case="genome_id_trailing_space"):
                    self.assertEqual(
                        project_fn(
                            base_records + [make_rec(target_gid + " ", target_opposing)]
                        ),
                        ep_base,
                    )

                # The same record object listed twice stops with count 1.
                same_obj = make_rec(target_gid, "R")
                assert_stops(without_target + [same_obj, same_obj], 1, "same_object_twice")

                # A repeat whose second record has no call still stops with count 1.
                no_call = make_rec(target_gid, "R")
                del no_call["call"]
                assert_stops(
                    without_target + [make_rec(target_gid, "R"), no_call],
                    1,
                    "repeat_without_call",
                )

                # A record of the projected reading that lacks a key field is refused.
                for field in ("species_slug", "genome_id", "tool_drug"):
                    broken = make_rec(target_gid, "R")
                    del broken[field]
                    with self.subTest(path=path_name, case=f"missing_{field}"):
                        with self.assertRaises(KeyError):
                            project_fn(base_records + [broken])

    def test_amrfinderplus_catalog_v2_opt_in_token_folding_and_overrides(self) -> None:
        """Default rev14 AMRFinderPlus parser leaves underscore/space mismatch untouched;
        opt-in catalog_v2 folds spaces/underscores and applies caller-supplied species/symbol overrides."""
        gid = synthetic_genome_ids(1, seed=8081)[0]
        tok_fus, tok_ov = synthetic_determinants(2, seed=8081)
        hdr = "Element symbol\tElement type\tElement subtype\tScope\tMethod\tClass\tSubclass\n"
        tsv_fus = hdr + f"{tok_fus}\tAMR\tPOINT\tcore\tPOINTX\tFUSIDIC_ACID\tFUSIDIC_ACID\n"
        mark_fus = make_finished_run_mark(tsv_fus)

        # Default (catalog_v2=False): FUSIDIC_ACID does NOT match FUSIDIC ACID (rev14 parity).
        rec_rev14 = parse_amrfinderplus_tsv(
            tsv_fus, gid, "staphylococcus_aureus", ["FUSIDIC ACID"], "tool_default",
            finished_mark=mark_fus,
        )[0]
        self.assertEqual(rec_rev14["call"], "S")

        # Opt-in catalog_v2=True: folds underscore/space so FUSIDIC_ACID matches FUSIDIC ACID.
        rec_v2 = parse_amrfinderplus_tsv(
            tsv_fus, gid, "staphylococcus_aureus", ["FUSIDIC ACID"], "tool_default",
            finished_mark=mark_fus,
            catalog_v2=True,
        )[0]
        self.assertEqual(rec_v2["call"], "R")

        # Species/symbol override only fires when catalog_v2=True and species+symbol match.
        tsv_ov = hdr + f"{tok_ov}\tAMR\tAMR\tcore\tEXACTX\tAMINOGLYCOSIDE\tGENTAMICIN\n"
        mark_ov = make_finished_run_mark(tsv_ov)
        overrides = {("escherichia_coli", tok_ov): ("TOBRAMYCIN",)}
        rec_ov_off = parse_amrfinderplus_tsv(
            tsv_ov, gid, "escherichia_coli", ["TOBRAMYCIN"], "tool_default",
            finished_mark=mark_ov,
            catalog_v2=False,
            species_symbol_overrides=overrides,
        )[0]
        self.assertEqual(rec_ov_off["call"], "S")

        rec_ov_on = parse_amrfinderplus_tsv(
            tsv_ov, gid, "escherichia_coli", ["TOBRAMYCIN"], "tool_default",
            finished_mark=mark_ov,
            catalog_v2=True,
            species_symbol_overrides=overrides,
        )[0]
        self.assertEqual(rec_ov_on["call"], "R")

        rec_ov_wrong_sp = parse_amrfinderplus_tsv(
            tsv_ov, gid, "klebsiella_pneumoniae", ["TOBRAMYCIN"], "tool_default",
            finished_mark=mark_ov,
            catalog_v2=True,
            species_symbol_overrides=overrides,
        )[0]
        self.assertEqual(rec_ov_wrong_sp["call"], "S")


if __name__ == "__main__":
    unittest.main()
