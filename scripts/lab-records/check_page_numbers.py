"""Check that the counts file holds every raw-table number the draft lab records section prints.

Usage: check_page_numbers.py <lab-records-counts.json>. Exits with an error on the first number that differs.
"""
import json
import re
import sys
from pathlib import Path

text = Path(sys.argv[1]).read_text(encoding="utf-8")
d = json.loads(text)
checked = 0


def same(got, want, what):
    global checked
    if got != want:
        raise SystemExit(f"DIFFERS: {what}: file has {got!r}, the page has {want!r}")
    checked += 1


# No isolate id, accession or private path in the file.
for pattern, what in ((r"site\.\w+\.subj", "an isolate id"), (r"SAMEA\d|ERS\d|ERR\d|SAMN\d", "an accession"), (r"[A-Za-z]:\\\\|/home/|/mnt/|Users", "a folder path")):
    same(len(re.findall(pattern, text)), 0, f"occurrences of {what}")

g = d["pneumococcus_co_trimoxazole"]
groups = {(x["country"], x["method"]): x for x in g["groups"]}
same((g["values"], g["countries"], g["groups_of_country_and_method"]), (13574, 38, 54), "pneumococcus values, countries, groups")
same(g["by_method"], {"BROTH DILUTION": 8277, "DISC DIFFUSION": 2944, "ETEST": 1424, "(none)": 846, "AGAR DILUTION": 46, "OTHER": 37}, "values by method")
same(g["by_form"], {"number": 9956, "S, I or R": 1980, "number with a sign": 1638}, "values by form")
table6 = [
    (("UNITED STATES", "BROTH DILUTION"), 1432, ["0.25", "4", "0.5"]), (("SOUTH AFRICA", "ETEST"), 1227, ["32", "0.25", "0.38"]),
    (("AUSTRALIA", "BROTH DILUTION"), 1467, ["S", "R", "I"]), (("CAMBODIA", "DISC DIFFUSION"), 894, ["<=15", ">=19", "17"]),
    (("ISRAEL", "(none)"), 812, ["1", "21", "22"]), (("NEPAL", "DISC DIFFUSION"), 425, ["5", "20", "22"]),
    (("INDIA", "BROTH DILUTION"), 245, ["160", "<10", "80"]), (("POLAND", "AGAR DILUTION"), 45, ["6", "25", "24"]),
]
for key, rows, top in table6:
    same(groups[key]["rows"], rows, f"rows of {key}")
    same(sorted(groups[key]["values_as_written"].items(), key=lambda kv: -kv[1])[0][0], top[0], f"top value of {key}")
    counts = groups[key]["values_as_written"]
    same(all(counts[top[i]] >= counts[top[i + 1]] for i in range(2)) and all(v <= counts[top[2]] for k, v in counts.items() if k not in top), True, f"top three values of {key}")
same(sum(rows for _, rows, _ in table6), 6547, "rows in the 8 groups of the table")
israel = groups[("ISRAEL", "(none)")]["values_as_written"]
same((sum(israel[k] for k in ("1", "2", "3")), sum(v for k, v in israel.items() if k not in ("1", "2", "3"))), (189, 623), "Israel codes and whole numbers")
same((min(float(k) for k in israel if k not in ("1", "2", "3")), max(float(k) for k in israel)), (6.0, 32.0), "Israel range")
poland = groups[("POLAND", "AGAR DILUTION")]["values_as_written"]
same((poland["6"], min(map(float, poland)), max(map(float, poland)), all(re.fullmatch(r"\d+", k) for k in poland)), (15, 6.0, 36.0, True), "Poland agar dilution")
india = groups[("INDIA", "BROTH DILUTION")]["values_as_written"]
same((india["<10"] + india["<=10"], india["40"], india["80"], india["160"], india[">320"]), (77, 9, 75, 80, 4), "India broth dilution values")
same(g["india"]["values_that_fit_the_added_scale_by_method"], {"BROTH DILUTION": 245, "OTHER": 29, "(none)": 23, "DISC DIFFUSION": 7}, "India rows that fit the added scale")
sa = groups[("SOUTH AFRICA", "ETEST")]
same([sa["values_as_written"][k] for k in ("8", "12", "16", "24", "32")], [45, 44, 10, 7, 273], "South Africa Etest top values")
same(sum(n for k, n in sa["values_as_written"].items() if k[0] in "<>"), 0, "South Africa Etest rows with a sign")
same((g["etest_by_country"]["SOUTH AFRICA"], sum(g["etest_by_country"].values())), (1227, 1424), "Etest rows")
same(sa["years"], {"2005": 296, "2006": 304, "2007": 329, "2008": 298}, "South Africa Etest years")
broth = groups[("SOUTH AFRICA", "BROTH DILUTION")]
same((broth["rows"], sum(n for y, n in broth["years"].items() if y.isdigit() and int(y) >= 2009)), (3581, 3501), "South Africa broth dilution rows and those from 2009 on")
for key, s, r, ns, nr in ((("UNITED STATES", "BROTH DILUTION"), 0.25, 4.0, None, None), (("NEPAL", "DISC DIFFUSION"), 22.0, 5.0, None, None), (("POLAND", "AGAR DILUTION"), 25.0, 6.0, 22, 16)):
    by = groups[key]["plain_numbers_by_dna_based_call"]
    same((by["S"]["median"], by["R"]["median"]), (s, r), f"medians by the DNA-based call, {key}")
    if ns:
        same((by["S"]["rows"], by["R"]["rows"]), (ns, nr), f"rows behind the medians, {key}")

t = d["tuberculosis"]
same((t["plate_table"]["rows_with_a_reading_grade"], [t["plate_table"]["rows_by_how_the_plate_was_read"][k]["rows"] for k in ("HIGH", "MEDIUM", "LOW")]), (228650, [156746, 26427, 45477]), "readings by how the plate was read")
i = t["isoniazid_in_both_tables"]
same((i["isolates_in_both"], i["plate_table"], i["summary_table"]), (12068, {"S": 6161, "R": 5234, "I": 673}, {"S": 6161, "R": 5907}), "isoniazid in both tables")
same(i["plate_table_to_summary_table"]["I to R"], 673, "isoniazid I that is R in the summary table")
same(i["mic_by_plate_table_result"]["I"], {"0.2": 366, "0.4": 307}, "MIC of the 673")
same(min(float(k.lstrip("<>=")) for k in i["mic_by_plate_table_result"]["R"]), 0.8, "lowest MIC of the plate table's R")
m = t["delamanid"]
same((m["readings_with_an_mic"], m["lab_result"]["S"], m["readings_by_plate_design"]["UKMYC6"]), (16412, 16060, 9655), "delamanid readings")
six = m["by_plate_design_and_lab"]["UKMYC6"]
page = {"03": (1544, 1663), "11": (307, 357), "08": (607, 820), "16": (108, 147), "02": (895, 1315), "05": (1158, 2308), "01": (34, 114),
        "10": (211, 869), "06": (235, 1206), "20": (76, 440), "14": (49, 289), "17": (21, 124), "04": (0, 3)}
same({lab: (v["readings_by_well"][0], v["readings"]) for lab, v in six.items()}, page, "delamanid, lowest well by lab")
same((six["03"]["readings_by_well"], six["17"]["readings_by_well"]), ([1544, 89, 5, 10, 2, 1, 4, 8], [21, 67, 28, 7, 0, 0, 0, 1]), "piles of lab 03 and lab 17")
same(d["tuberculosis_dna_table"]["genes_named"], 26, "genes in the DNA table")

b = d["bvbrc_delamanid_against_the_plate_table"]["by_pubmed_id"]
mumbai, second = b["35989319"], b["35944070"]
pairs = mumbai["plate_table_against_bvbrc"]
same((mumbai["rows"], sum(n for k, n in mumbai["matched"].items() if k != "no match")), (2038, 1524), "Mumbai paper rows and matched")
same((pairs["plate table 0.06 S | BV-BRC = 0.06 R"], pairs["plate table 0.12 S | BV-BRC = 0.12 R"]), (271, 100), "same reading, S in the plate table and R in BV-BRC")
agree = ["plate table <=0.015 S | BV-BRC = 0.015 S", "plate table 0.03 S | BV-BRC = 0.03 S", "plate table 0.5 R | BV-BRC = 0.5 R",
         "plate table 0.25 R | BV-BRC = 0.25 R", "plate table >1 R | BV-BRC = 1 R", "plate table 1.0 R | BV-BRC = 1 R"]
same(sum(pairs[k] for k in agree), 1103, "same reading and same lab result")
blank = sum(n for k, n in pairs.items() if k.startswith("plate table (none)"))
same((blank, sum(pairs.values()) - 1103 - 371 - blank), (17, 33), "no reading in the plate table, and a different reading")
low = second["plate_table_against_bvbrc"]
same((second["rows"], second["matched"].get("no match", 0), set(k.split("| BV-BRC ")[1].split()[0] for k in low)), (7562, 0, {"="}), "second paper rows, unmatched, signs")
same([low[f"plate table {w} S | BV-BRC = 0.01 -"] for w in ("<=0.008", "<=0.015", "0.015")], [2249, 3530, 806], "rows written as 0.01")
same(low["plate table >1 R | BV-BRC = 2.00 -"], 35, "readings above the plate written as 2")
print(f"{checked} checks passed: the file holds every raw-table number of the section")
