"""Counts from public lab tables, for the lab records page.

Every number is a count of rows or isolates in a group. The script prints and writes no isolate id, isolate name
or accession. Each input is optional, and a section is written only when its input is given.

  --gps        the co-trimoxazole columns of the Global Pneumococcal Sequencing project's published isolates table
  --ukmyc      CRyPTIC's plate table, UKMYC_PHENOTYPES.csv.gz
  --reuse      CRyPTIC's summary table, CRyPTIC_reuse_table_*.csv.gz
  --samples    CRyPTIC's SAMPLES.csv.gz
  --sites      CRyPTIC's SITES.csv.gz
  --effects    CRyPTIC's EFFECTS.parquet (needs pyarrow)
  --bvbrc-amr  BV-BRC's lab records as GRM fetches them, bvbrc/genome_amr.jsonl (joined to --ukmyc by isolate name)
  --out        the JSON file to write

An input is named in the output by its file name, size and SHA-256, never by its folder.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path

DLM_WELLS = {
    "UKMYC5": ["<=0.015", "0.03", "0.06", "0.12", "0.25", "0.5", "1.0", ">1"],
    "UKMYC6": ["<=0.008", "0.015", "0.03", "0.06", "0.12", "0.25", "0.5", ">0.5"],
}


def opened(path):
    path = str(path)
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.endswith(".gz") else open(path, encoding="utf-8", newline="")


def source(path):
    digest = hashlib.sha256()
    size = 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
            size += len(chunk)
    return {"file": Path(path).name, "bytes": size, "sha256": digest.hexdigest()}


def number(text):
    return float(text) if re.fullmatch(r"\d+(\.\d+)?", text.strip()) else None


def form(value):
    value = value.strip()
    if value in ("S", "I", "R"):
        return "S, I or R"
    if re.fullmatch(r"(<=|>=|<|>)\s*\d+(\.\d+)?", value):
        return "number with a sign"
    if re.fullmatch(r"\d+(\.\d+)?", value):
        return "number"
    raise ValueError(f"A value of a form this script does not know: {value!r}")


def ordered(counter):
    return dict(sorted(counter.items(), key=lambda kv: (-kv[1], kv[0])))


def gps(path):
    """One column of one table: the co-trimoxazole value of each isolate, with its country, method and year."""
    with opened(path) as f:
        table = list(csv.DictReader(f))
    rows = [r for r in table if r["COT"].strip()]
    method = lambda r: r["AST_method_COT"].strip() or "(none)"
    groups = defaultdict(list)
    for r in rows:
        groups[(r["Country"].strip(), method(r))].append(r)
    out = {
        "isolates_in_the_table": len(table), "values": len(rows), "countries": len({r["Country"].strip() for r in rows}),
        "groups_of_country_and_method": len(groups),
        "by_method": ordered(Counter(method(r) for r in rows)),
        "by_form": ordered(Counter(form(r["COT"]) for r in rows)),
        "dna_based_call": ordered(Counter(r["WGS_COT_SIR"].strip() or "(none)" for r in rows)),
    }
    listed = []
    for (country, how), members in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        by_call = defaultdict(list)
        for r in members:
            x = number(r["COT"])
            if x is not None and r["WGS_COT_SIR"].strip() in ("S", "I", "R"):
                by_call[r["WGS_COT_SIR"].strip()].append(x)
        listed.append({
            "country": country, "method": how, "rows": len(members),
            "values_as_written": ordered(Counter(r["COT"].strip() for r in members)),
            "years": dict(sorted(Counter(r["Year"].strip() or "(none)" for r in members).items())),
            "plain_numbers_by_dna_based_call": {k: {"rows": len(v), "median": statistics.median(v)} for k, v in sorted(by_call.items())},
        })
    out["groups"] = listed
    # Values that fit the two drugs added together: 20 times a trimethoprim step from 0.5 to 16, with or without a sign.
    added = {"10", "20", "40", "80", "160", "320", "<10", "<=10", ">320", ">=320", "<=20", "<20"}
    india = [r for r in rows if r["Country"].strip() == "INDIA"]
    fits = Counter(method(r) for r in india if r["COT"].strip() in added)
    out["india"] = {
        "values": len(india), "by_method": ordered(Counter(method(r) for r in india)),
        "values_that_fit_the_added_scale_by_method": ordered(fits),
        # India's disc diffusion values are zones (20 beside <=15 and >=19), so they are not counted as added values.
        "on_the_added_scale": sum(n for m, n in fits.items() if m != "DISC DIFFUSION"),
    }
    etest = [r for r in rows if method(r) == "ETEST"]
    out["etest_by_country"] = ordered(Counter(r["Country"].strip() for r in etest))
    return out


def cryptic(ukmyc, reuse, samples, sites):
    out = {}
    plate_inh, dlm, grades, described, drugs, labs = {}, defaultdict(Counter), Counter(), defaultdict(Counter), Counter(), set()
    dlm_call, dlm_blank = Counter(), 0
    isolates_by_patient = Counter()
    with opened(ukmyc) as f:
        for r in csv.DictReader(f):
            drugs[r["DRUG"]] += 1
            labs.add(r["SITEID"])
            if r["PHENOTYPE_QUALITY"]:
                grades[r["PHENOTYPE_QUALITY"]] += 1
                described[r["PHENOTYPE_QUALITY"]][r["PHENOTYPE_DESCRIPTION"]] += 1
            if r["DRUG"] == "INH":
                plate_inh[r["UNIQUEID"]] = (r["BINARY_PHENOTYPE"], r["MIC"])
            if r["DRUG"] == "DLM":
                if not r["MIC"]:
                    dlm_blank += 1
                    continue
                if r["MIC"] not in DLM_WELLS[r["PLATEDESIGN"]]:
                    raise ValueError(f"A delamanid reading outside its plate's wells: {r['PLATEDESIGN']} {r['MIC']}")
                dlm[(r["PLATEDESIGN"], r["SITEID"])][r["MIC"]] += 1
                dlm_call[r["BINARY_PHENOTYPE"] or "(none)"] += 1
                m = re.match(r"site\.(.+?)\.subj\.(.+?)\.lab\.", r["UNIQUEID"])
                isolates_by_patient[(m[1], m[2])] += 1
    out["plate_table"] = {
        "rows": sum(drugs.values()), "drugs": len(drugs), "labs": len(labs),
        "rows_by_how_the_plate_was_read": {
            grade: {"rows": grades[grade], "descriptions": ordered(described[grade])} for grade in ("HIGH", "MEDIUM", "LOW")
        },
        "rows_with_a_reading_grade": sum(grades.values()),
    }
    by_lab = {}
    for design, wells in DLM_WELLS.items():
        by_lab[design] = {
            lab: {"readings": sum(c.values()), "readings_by_well": [c[w] for w in wells]}
            for (d, lab), c in sorted(dlm.items()) if d == design
        }
    out["delamanid"] = {
        "readings_with_an_mic": sum(sum(c.values()) for c in dlm.values()), "rows_with_no_mic": dlm_blank,
        "lab_result": ordered(dlm_call), "wells_mg_per_l": DLM_WELLS,
        "readings_by_plate_design": {d: sum(v["readings"] for v in labs_.values()) for d, labs_ in by_lab.items()},
        "by_plate_design_and_lab": by_lab,
        "patients_with_two_or_more_isolates": sum(n > 1 for n in isolates_by_patient.values()),
        "isolates_of_those_patients": sum(n for n in isolates_by_patient.values() if n > 1),
    }
    if reuse:
        summary = {}
        with opened(reuse) as f:
            for r in csv.DictReader(f):
                summary[r["UNIQUEID"]] = r["INH_BINARY_PHENOTYPE"]
        both = [k for k in plate_inh if k in summary and plate_inh[k][0] and summary[k] in ("S", "R")]
        out["isoniazid_in_both_tables"] = {
            "summary_table_isolates": len(summary), "isolates_in_both": len(both),
            "plate_table": ordered(Counter(plate_inh[k][0] for k in both)),
            "summary_table": ordered(Counter(summary[k] for k in both)),
            "plate_table_to_summary_table": ordered(Counter(f"{plate_inh[k][0]} to {summary[k]}" for k in both)),
            "mic_by_plate_table_result": {
                call: ordered(Counter(plate_inh[k][1] for k in both if plate_inh[k][0] == call)) for call in ("S", "I", "R")
            },
        }
    if samples:
        prospective, years = defaultdict(Counter), Counter()
        with opened(samples) as f:
            for r in csv.DictReader(f):
                prospective[r["SITEID"]][r["ISOLATE_COLLECTED_PROSPECTIVELY"]] += 1
                years[r["COLLECTION_DATE"][:4] or "(none)"] += 1
        out["samples"] = {
            "samples": sum(years.values()),
            "collected_prospectively": sum(c["True"] for c in prospective.values()),
            "by_lab": {lab: {"prospectively": c["True"], "not": c["False"]} for lab, c in sorted(prospective.items())},
            "by_collection_year": dict(sorted(years.items())),
        }
    if sites:
        with opened(sites) as f:
            out["labs"] = {r["SITEID"]: {"city": r["CITY"], "country": r["COUNTRY"]} for r in csv.DictReader(f) if r["SITEID"] in labs}
    return out


def effects(path):
    import pyarrow.parquet as pq

    table = pq.read_table(path, columns=["GENE", "CATALOGUE_NAME"])
    genes = sorted(x for x in table.column("GENE").unique().to_pylist() if x)
    catalogues = sorted(x for x in table.column("CATALOGUE_NAME").unique().to_pylist() if x)
    return {"rows": table.num_rows, "genes": genes, "genes_named": len(genes), "catalogues": catalogues}


def bvbrc_join(amr, ukmyc):
    """BV-BRC's delamanid rows for tuberculosis against the plate table, isolate by isolate, joined on the isolate's name."""
    plate, by_lab_id, by_patient, per_patient = {}, defaultdict(dict), defaultdict(dict), Counter()
    with opened(ukmyc) as f:
        for r in csv.DictReader(f):
            if r["DRUG"] != "DLM":
                continue
            plate[r["UNIQUEID"]] = (r["MIC"], r["PLATEDESIGN"], r["SITEID"], r["BINARY_PHENOTYPE"])
            m = re.match(r"site\.(.+?)\.subj\.(.+?)\.lab\.(.+?)\.iso\.(.+)$", r["UNIQUEID"])
            by_lab_id[m[1]][m[3]] = r["UNIQUEID"]
            by_patient[m[1]][m[2]] = r["UNIQUEID"]
            per_patient[(m[1], m[2])] += 1
    rows = defaultdict(list)
    with open(amr, encoding="utf-8") as f:
        for line in f:
            if "elamanid" not in line:
                continue
            r = json.loads(line)
            if str(r.get("antibiotic", "")).lower() != "delamanid":
                continue
            pmid = r.get("pmid")
            pmid = ",".join(map(str, pmid)) if isinstance(pmid, list) else str(pmid or "(none)")
            rows[pmid].append((
                str(r.get("genome_name", "")), str(r.get("measurement_sign") or "="), str(r.get("measurement_value") or ""),
                str(r.get("resistant_phenotype") or "-")[:1],
            ))
    out = {"delamanid_rows": sum(len(v) for v in rows.values()), "by_pubmed_id": {}}
    for pmid, items in sorted(rows.items(), key=lambda kv: -len(kv[1])):
        matched, pairs, labs, designs, results = Counter(), Counter(), Counter(), Counter(), Counter()
        for name, sign, value, result in items:
            results[result] += 1
            tail = name.replace("Mycobacterium tuberculosis", "").replace("strain", "").strip()
            unique, how = None, None
            parts = tail.split("/")
            if len(parts) == 4:
                candidate = f"site.{parts[0]}.subj.{parts[1]}.lab.{parts[2]}.iso.{parts[3]}"
                if candidate in plate:
                    unique, how = candidate, "lab, patient, lab id and isolate number in the name"
            if unique is None and tail in by_lab_id["04"]:
                unique, how = by_lab_id["04"][tail], "lab id of lab 04"
            if unique is None and tail in by_patient["04"] and per_patient[("04", tail)] == 1:
                unique, how = by_patient["04"][tail], "patient id of lab 04"
            if unique is None:
                matched["no match"] += 1
                continue
            matched[how] += 1
            mic, design, lab, call = plate[unique]
            labs[lab] += 1
            designs[design] += 1
            pairs[f"plate table {mic or '(none)'} {call or '-'} | BV-BRC {sign} {value} {result}"] += 1
        out["by_pubmed_id"][pmid] = {
            "rows": len(items), "bvbrc_lab_result": ordered(results), "matched": ordered(matched),
            "labs_of_the_matched": ordered(labs), "plate_designs_of_the_matched": ordered(designs),
            "plate_table_against_bvbrc": ordered(pairs),
        }
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("gps", "ukmyc", "reuse", "samples", "sites", "effects", "bvbrc-amr"):
        p.add_argument(f"--{name}")
    p.add_argument("--out", required=True)
    a = p.parse_args()
    out = {"sources": {}}
    for name in ("gps", "ukmyc", "reuse", "samples", "sites", "effects", "bvbrc_amr"):
        if getattr(a, name):
            out["sources"][name] = source(getattr(a, name))
    if a.gps:
        out["pneumococcus_co_trimoxazole"] = gps(a.gps)
    if a.ukmyc:
        out["tuberculosis"] = cryptic(a.ukmyc, a.reuse, a.samples, a.sites)
    if a.effects:
        out["tuberculosis_dna_table"] = effects(a.effects)
    if a.bvbrc_amr and a.ukmyc:
        out["bvbrc_delamanid_against_the_plate_table"] = bvbrc_join(a.bvbrc_amr, a.ukmyc)
    Path(a.out).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print("sections:", [k for k in out if k != "sources"], "| inputs:", {k: v["file"] for k, v in out["sources"].items()})


if __name__ == "__main__":
    main()
