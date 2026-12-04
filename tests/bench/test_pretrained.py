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
import unittest
from pathlib import Path

from scripts.bench.pretrained import (
    FinishedRunMark,
    GenomeTask,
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
    sha256_bytes,
    validate_external_cohort,
    validate_genome_call_record,
)
from scripts.bench.vocab import REPO_ROOT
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


if __name__ == "__main__":
    unittest.main()
