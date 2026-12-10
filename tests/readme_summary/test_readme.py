"""Checks that the first screens of README.md, its parts 1 to 8, match committed files.

Every number in those parts is rebuilt here from a committed file under reference/ or web/src/data/, or counted
from the README's own rows or from the tree. A line pointer into README.md must still land on its sentence, every
relative link of the README must reach a file of the tree, and docs/INDEX.md must list every page under docs/.
"""

import collections
import csv
import json
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
README = ROOT / "README.md"
DOCS = ROOT / "docs"
INDEX = DOCS / "INDEX.md"
REF = ROOT / "reference"
DATA = ROOT / "web" / "src" / "data"
REV14 = REF / "release-summary" / "rev14-274-20261112"

# Pages the brief bars from every search and every copy of the tree.
BARRED = {"scripts/sampling-audit/README.md", "docs/species-check.md"}

# The headings of parts 1 to 8 and the first heading of part 9.
PARTS = ["Numbers", "Answers", "Compared", "Changes", "Lessons", "Tools", "Open"]
FIRST_WORKING = "Use"

# Each result page backs at least 1 row of parts 3 to 5, one question a row; the release summary backs exactly 4.
RELEASE_PAGE = "docs/release-summary.md"
RELEASE_ROWS = 4
RESULT_PAGES = {
    "Answers": [
        RELEASE_PAGE,
        "docs/input-comparison-runner.md",
        "docs/refit-result.md",
        "docs/learner-overlap-result.md",
        "docs/matched-accuracy.md",
        "docs/mechanism-split-result.md",
        "docs/mechanism-year-result.md",
        "docs/lineage-curve-result.md",
        "docs/catalogue-size-result.md",
        "docs/clindamycin-labels.md",
        "docs/mic-comparison.md",
        "docs/tie-rule.md",
        "docs/hyperopt-selection.md",
        "docs/lasso-stopping.md",
    ],
    "Compared": [
        "docs/kover-comparison.md",
        "docs/amrfinderplus-comparison.md",
        "docs/tbprofiler-comparison.md",
        "docs/dense-network.md",
        "docs/outside-study-results.md",
        "docs/outside-study-results-by-species.md",
        "docs/other-database-test.md",
        "docs/study-split.md",
        "docs/time-split.md",
    ],
    "Changes": [
        "docs/cohort-result.md",
        "docs/cap-arms-result.md",
        "docs/input-arms-result.md",
        "docs/input-arms-m-count.md",
        "docs/screen-arms-result.md",
        "docs/settings-arms-result.md",
        "docs/served-pick-result.md",
        "docs/outside-learners-result.md",
        "docs/input-arms-m-left-out.md",
        "docs/stage3-result.md",
    ],
}

# Plans fixed and not run or read, and tools built with no result page: part 8 links each.
OPEN_PAGES = [
    "docs/combiner-result.md",
    "docs/time-split-stagger.md",
    "docs/assumption-plan-later-records.md",
    "docs/benchmark-harness.md",
    "docs/four-track-plan.md",
    "docs/point-mutation-plan.md",
    "docs/association-plan.md",
    "docs/assumption-plan.md",
    "docs/baselines.md",
    "docs/mic-aft-protocol.md",
    "docs/selective-calling.md",
    "docs/null-fold-refit.md",
]

# Pages of the index's first 3 sections that hold no result of their own, each with its reason. The index's
# sections on method, operations and history hold no result page.
NOT_RESULT = {
    "docs/outside-study-test.md": "the frozen plan whose reading is outside-study-results.md",
    "docs/assumption-plan-corrections.md": "dated corrections to the plan",
    "docs/assumption-refit.md": "the refit whose reading is refit-result.md",
    "docs/cohort-draw.md": "the method whose reading is cohort-result.md",
    "docs/cap-arms.md": "the method whose reading is cap-arms-result.md",
    "docs/input-arms.md": "the method whose reading is input-arms-result.md",
    "docs/screen-arms.md": "the method whose reading is screen-arms-result.md",
    "docs/settings-arms.md": "the method whose reading is settings-arms-result.md",
    "docs/mic-plan.md": "the method whose reading is mic-comparison.md",
    "docs/outside-learners.md": "the method whose reading is outside-learners-result.md",
    "docs/served-pick.md": "the method whose reading is served-pick-result.md",
    "docs/mechanism-split.md": "the method whose reading is mechanism-split-result.md",
    "docs/input-configuration.md": "the default settings whose comparison is input-comparison-runner.md",
    "docs/ablation-runner.md": "the runner of the block arms whose reading is input-comparison-runner.md",
    "docs/ablation-report.md": "the report format of the block arms whose reading is input-comparison-runner.md",
}
METHOD_SECTIONS = ("Methodology, pipeline, and contracts", "Operations and hosting", "Historical snapshots")

# Line pointers into README.md held by other files, each with the sentence it must land on.
POINTERS = {
    "docs/release-summary.md": [
        "Of its 277 curated datasets, 274 have a report and 3 have none, because one class is under the minimum of 25 genomes."
    ],
    "tests/release_summary/test_document.py": [
        "Of its 277 curated datasets, 274 have a report and 3 have none, because one class is under the minimum of 25 genomes."
    ],
}

# Sentences the Givens export quotes from README.md, word for word (scripts/givens-export/spec.json).
SPEC = ROOT / "scripts" / "givens-export" / "spec.json"


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def load_tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def n(x):
    return f"{int(x):,}"


def pct(x):
    return f"{float(x) * 100:.1f}%"


def f3(x):
    return f"{float(x):.3f}"


def key_number(row, key):
    """The threshold a committed key names, such as 5 in drop_over_5pt."""
    if key not in row:
        raise AssertionError(f"missing key {key}")
    return re.search(r"(\d+(?:\.\d+)?)pt", key).group(1)


def f4(x):
    return f"{float(x):.4f}"


def readme_text():
    return README.read_text(encoding="utf-8")


def part(text, heading):
    """The text under '## heading' up to the next '## ' heading."""
    start = text.index(f"\n## {heading}\n")
    end = text.find("\n## ", start + 1)
    return text[start:end if end != -1 else len(text)]


def head(text):
    """Parts 1 to 8: from the end of the wordmark to the first working section."""
    start = text.index("</picture>") + len("</picture>")
    end = text.index(f"\n## {FIRST_WORKING}\n")
    return text[start:end]


def table_rows(section):
    """The body rows of the first table in a section, as lists of cells."""
    lines = [line for line in section.split("\n") if line.startswith("|")]
    return [[c.strip() for c in line.strip().strip("|").split("|")] for line in lines[2:]]


def links(cell):
    return re.findall(r"\]\(([^)]+)\)", cell)


# ---------------------------------------------------------------------------------------------------------------
# Committed figures
# ---------------------------------------------------------------------------------------------------------------


def figures():
    """Every figure the README's parts 1 to 8 show, read from committed files."""
    f = {}
    summary = load_json(REV14 / "summary.json")
    unc = load_json(REV14 / "uncertainty.json")
    cat = load_json(REV14 / "catalog.json")
    guid = load_json(REV14 / "guidance.json")
    path = load_json(REV14 / "path.json")
    f["summary"], f["unc"], f["cat"], f["guid"], f["path"] = summary, unc, cat, guid, path
    f["learners"] = sorted(k.split(":")[0] for k in unc["medians"] if k.endswith(":lineage") and not k.startswith("best"))

    study_first = load_tsv(REF / "study-split" / "first.tsv")
    f["study_ll_worse"] = sum(
        1 for r in study_first if r["contrast"] == "study" and r["measure"] == "log_loss" and r["reading"] == "worse")
    f["study_sp_worse"] = sum(
        1 for r in study_first if r["contrast"] == "study" and r["measure"] == "specificity" and r["reading"] == "worse")
    f["study_rec_worse"] = {
        r["learner"] for r in study_first if r["contrast"] == "study" and r["measure"] == "recall" and r["reading"] == "worse"}
    f["study_sum"] = {r["key"]: r["value"] for r in load_tsv(REF / "study-split" / "summary.tsv")}

    outside = load_json(DATA / "outside-study.json")
    primary = next(p for p in outside["populations"] if p["id"] == "primary")
    f["outside_rev"] = outside["evaluation_revision"]
    f["outside_frozen"] = sum(s["frozen"] for s in primary["species"])
    read_states = {"below", "consistent", "above"}

    def outside_holds(learner):
        rows = [r for r in primary["rows"]
                if r["learner"] == learner and r["sensitivity"] in read_states and r["specificity"] in read_states]
        return sum(1 for r in rows if r["sensitivity"] != "below" and r["specificity"] != "below"), len(rows)

    f["outside_holds"] = {k: outside_holds(k) for k in ("scm", "cart", "lasso")}

    od_species = load_tsv(REF / "other-database" / "species.tsv")
    f["od_genomes"] = sum(int(r["scored"]) for r in od_species)
    f["od_species"] = len(od_species)
    f["od_revision"] = settings_value(REF / "other-database", "evaluation_revision")
    f["od_totals"] = {r["learner"]: r for r in load_tsv(REF / "other-database" / "totals.tsv")}

    inputs = load_json(DATA / "input-comparison.json")
    f["h1_species"] = len(inputs["species"])
    f["h1_arms"] = {a["id"]: a["all"] for a in inputs["arms"]}
    f["h1_answered"] = sum(s["answered"] for s in inputs["species"])

    f["time"] = {r["name"]: r["value"] for r in load_tsv(REF / "time-split" / "summary.tsv")}

    f["kover_version"] = settings_value(REF / "kover-comparison", "kover_version").split()[1]
    f["kover_cohort"] = {r["measure"]: r["chosen"] for r in load_tsv(REF / "kover-comparison" / "cohort.tsv")}
    f["kover_ba"] = next(
        r for r in load_tsv(REF / "kover-comparison" / "summary.tsv") if r["measure"] == "balanced_accuracy")

    f["dense_totals"] = {r["key"]: r["value"] for r in load_tsv(REF / "dense-network" / "totals.tsv")}
    f["dense_best5"] = next(
        r for r in load_tsv(REF / "dense-network" / "summary.tsv")
        if r["split"] == "lineage" and r["comparator"] == "best5" and r["measure"] == "balanced_accuracy")

    amrf_sum = load_tsv(REF / "amrfinderplus-comparison" / "summary.tsv")
    f["amrf_rule"] = next(
        r for r in amrf_sum
        if r["set"] == "primary-new-235" and r["measure"] == "ba" and r["contrast"] == "program_minus_known_gene_rule")
    f["amrf_scm"] = next(
        r for r in amrf_sum
        if r["set"] == "primary-new-235" and r["measure"] == "ba" and r["contrast"] == "learner_minus_program:lineage:scm")
    f["amrf_version"] = settings_value(REF / "amrfinderplus-comparison", "program_version")

    f["tbp_sum"] = {r["name"]: r["value"] for r in load_tsv(REF / "tbprofiler-comparison" / "summary.tsv")}
    f["tbp_scm"] = next(
        r for r in load_tsv(REF / "tbprofiler-comparison" / "comparisons.tsv")
        if r["way"] == "who_assoc" and r["set"] == "graded" and r["caller"] == "scm:lineage")
    f["tbp_version"] = settings_value(REF / "tbprofiler-comparison", "tool_version")

    # Plan block C7, outside learners
    libs = load_tsv(REF / "outside-learners" / "page-libraries.tsv")[0]
    f["c7_libs"] = libs
    f["c7_count"] = {
        r["pair"]: r for r in load_tsv(REF / "outside-learners" / "page-count.tsv")
        if r["decides"] == "1" and r["split"] == "lineage" and r["measure"] == "balanced_accuracy"}
    f["c7_sets"] = datasets_species(REF / "outside-learners")

    # Plan blocks C1 part B, C2, C3, C4, C5 and C9
    f["c1_lines"] = {
        line: sum(1 for r in load_tsv(REF / "cohort-result" / "page-deciding.tsv")
                  if r["line"] == line and r["row"] == "learner" and r["meets"] == "1")
        for line in ("10", "15", "20")}
    f["c1_sets"] = datasets_species(REF / "cohort-result")
    f["c2_sets"] = datasets_species(REF / "cap-arms")
    f["c4_sets"] = datasets_species(REF / "screen-arms")
    f["c5_sets"] = datasets_species(REF / "settings-arms")
    f["c3_entered"] = next(
        r for r in load_tsv(REF / "input-arms" / "page-count.tsv")
        if r["decides"] == "1" and r["split"] == "lineage" and r["pair"] == "program-k31"
        and r["measure"] == "balanced_accuracy")
    f["c3_default"] = re.match(r"K(\d+), the default$", next(
        r["words"] for r in load_tsv(REF / "input-arms" / "page-arms.tsv") if r["arm"] == "k31")).group(1)
    caps = re.search(r"`cap-all` \(the top ([\d,]+) genomes a species .*?`cap-2000` \(the release's ([\d,]+)\)",
                     (REF / "cap-arms" / "README.md").read_text(encoding="utf-8"))
    f["cap_all"], f["cap_release"] = (int(x.replace(",", "")) for x in caps.groups())
    f["c1_line_names"] = sorted({r["line"] for r in load_tsv(REF / "cohort-result" / "page-deciding.tsv")
                                 if r["row"] == "learner"}, key=int)
    f["c1_release_line"] = next(
        r["min_class"] for r in load_tsv(REF / "cohort-result" / "part-a-lines.tsv")
        if r["added_to_the_277"] == "0" and r["removed_from_the_277"] == "0"
        and int(r["datasets"]) == path["species"]["datasets_curated"])
    f["mic"] = page_pin("docs/mic-comparison.md",
                        r"\*\*Lineage pairs\.\*\* The released model minus the training median is better on (\d+) of "
                        r"(\d+) datasets, the same on (\d+) and worse on (\d+)\.")
    f["hyperopt"] = page_pin("docs/hyperopt-selection.md",
                             r"on (\d+) new synthetic cohorts the rule lost ([\d.]+) for SCM on the lineage split "
                             r"\((\d+)% CI ([\d.]+) to ([\d.]+)\) and stayed within ([\d.]+) in the other nine cells")
    f["c3_words"] = {r["arm"]: r for r in load_tsv(REF / "input-arms" / "page-arms.tsv")}
    f["c9_sets"] = datasets_species(REF / "served-pick")
    f["c9"] = next(r for r in load_tsv(REF / "served-pick" / "page-count.tsv")
                   if r["answer"] == "read" and r["split"] == "lineage" and r["measure"] == "balanced_accuracy")

    # Plan readings D0 and C8
    order = load_tsv(REF / "refit-result" / "page-d0-order.tsv")
    f["d0"] = next(r for r in order if r["sets_the_order"] == "yes")
    c8 = [r for r in load_tsv(REF / "refit-result" / "page-c8-summary.tsv")
          if r["scheme"] == "lineage" and r["learner"] in f["learners"]]
    f["c8_lo"] = min(float(r["median"]) for r in c8)
    f["c8_hi"] = max(float(r["median"]) for r in c8)
    f["c8_units"] = int(c8[0]["units"])
    f["c8_defined"] = int(c8[0]["defined"])

    # Learner overlap
    f["overlap"] = next(r for r in load_tsv(REF / "learner-overlap" / "pooled.tsv") if r["scope"] == "all")

    # Matched comparison
    f["matched"] = next(
        r for r in load_tsv(REF / "matched-accuracy" / "stage2-rev14-274-20261112" / "measure.tsv")
        if r["reading"] == "A" and r["level"] == "overall")

    # Mechanism pages
    m1 = load_tsv(REF / "mechanism-split" / "page-m1-datasets.tsv")
    m1_kept = {(r["dataset"], r["species"]) for r in m1
               if r["set"] == "primary" and r["split"] == "lineage" and r["point_only_resistant"]
               and int(r["point_only_resistant"]) >= 10 and int(r["gene_only_resistant"]) >= 10}
    f["m1_datasets"] = len(m1_kept)
    f["m1_species"] = len({s for _, s in m1_kept})
    m2 = [r for r in load_tsv(REF / "mechanism-split" / "page-m2-cells.tsv") if r["decides"] == "1"]
    f["m2_cells"] = len(m2)
    f["m2_pass"] = sum(1 for r in m2 if r["passes"] == "1")
    f["m2_moves"] = sum(1 for r in m2 if r["moves_point"] == "1" or r["moves_tvd"] == "1")
    years = {r["stratum"]: r for r in load_tsv(REF / "mechanism-year" / "totals.tsv")}
    f["year_call"], f["year_no_call"] = years["reader_call"], years["reader_no_call"]
    ends = [r for r in load_tsv(REF / "lineage-curve" / "page-endpoints.tsv") if r["catalogue_variants"] != ""]
    f["curve_reports"] = len(ends)
    f["curve_with"] = sum(1 for r in ends if int(r["catalogue_variants"]) > 0)
    top = max(ends, key=lambda r: int(r["catalogue_variants"]))
    f["curve_top"] = top
    corr = [r for r in load_tsv(REF / "catalogue-size" / "correlations.tsv") if r["set"] == "rule" and r["decides"] == "yes"]
    f["catalogue_n"] = int(corr[0]["n"])
    f["catalogue_rho"] = {r["x"]: float(r["rho"]) for r in corr}

    # Clindamycin labels
    clinda = load_json(DATA / "clindamycin-labels.json")["datasets"]
    f["clinda_n"] = len(clinda)
    f["clinda_caveat"] = sum(1 for d in clinda.values() if d["kind"] != "no_dependence")

    # Tie rule and lasso scan
    tie = {r["key"]: r["value"] for r in load_tsv(REF / "tie-rule" / "summary.tsv")}
    f["tie"] = tie
    scan = load_json(REF / "lasso-scan" / "rev14-20261115" / "results" / "compare.json")
    f["scan_n"] = len(scan)
    f["scan_same"] = sum(1 for d in scan if d["same_as_release"])

    # Sentences the rows read from their pages, and the files that back them
    page_pin("docs/mic-comparison.md", r"(No lineage interval lies wholly above 0)")
    f["m1_sides"] = page_pin(
        "docs/mechanism-split-result.md",
        r"each learner's recall is higher on gene only, by more than [\d.]+, on (\d+) or (\d+) datasets, and higher on "
        r"point only on (\d+) or (\d+)")
    f["m2_years"] = page_pin(
        "docs/mechanism-split-result.md",
        r"M2 compares genomes collected in (\d+) to (\d+) with those collected in (\d+) to (\d+)")
    f["m2_species"] = page_pin(
        "docs/mechanism-split-result.md",
        r"(\d+) of the (\d+) species and class cells pass the vote, all in (\d+) of the (\d+) species")
    if (int(f["m2_species"][0]), int(f["m2_species"][1])) != (f["m2_pass"], f["m2_cells"]):
        raise AssertionError("the page's M2 cells are not the file's")
    if len({r["species"] for r in m2 if r["passes"] == "1"}) != int(f["m2_species"][2]):
        raise AssertionError("the page's M2 species are not the file's")
    f["scan_converged"] = page_pin(
        "docs/lasso-stopping.md", r"- (\d+) of (\d+) datasets pass the registered scan's convergence test")
    if int(f["scan_converged"][1]) != f["scan_n"]:
        raise AssertionError("the page's scan datasets are not the file's")
    if "best = the learner with the highest random-split score" not in unc["selection"]["note"]:
        raise AssertionError("the best learner's definition changed")
    f["tbp_higher"] = {
        r["caller"].split(":")[0]: r["tool_higher"]
        for r in load_tsv(REF / "tbprofiler-comparison" / "comparisons.tsv")
        if r["way"] == "who_assoc" and r["set"] == "graded" and r["caller"].endswith(":lineage")}
    return f


def settings_value(directory, name):
    """A value of a record's settings.tsv, whose first column is key or name."""
    for r in load_tsv(directory / "settings.tsv"):
        if r.get("key", r.get("name")) == name:
            return r["value"]
    raise AssertionError(f"{name} not found in {directory}/settings.tsv")


def datasets_species(directory):
    rows = load_tsv(directory / "page-datasets.tsv")
    return len({r["dataset"] for r in rows}), len({r["species"] for r in rows})


def page_pin(page, pattern):
    """Numbers that only a committed page holds, read from the page's sentence."""
    m = re.search(pattern, (ROOT / page).read_text(encoding="utf-8"))
    if not m:
        raise AssertionError(f"{page} no longer holds the pinned sentence")
    return m.groups()


def say_list(nums):
    """1 to 4; 3 and 4; 3, 4 and 5."""
    nums = sorted(nums)
    if len(nums) > 2 and nums == list(range(nums[0], nums[-1] + 1)):
        return f"{nums[0]} to {nums[-1]}"
    return nums[0] if len(nums) == 1 else ", ".join(map(str, nums[:-1])) + f" and {nums[-1]}"


def arm_reading(directory, arm, column="arm"):
    """The conditions an arm meets and misses by the deciding reading, and the learners at conditions 1 and 2."""
    rows = [r for r in load_tsv(directory / "page-conditions.tsv")
            if r[column] == arm and r["decides"] in ("1", "decides") and r["met"] != ""]
    met, missed, carry = [], [], None
    for r in rows:
        nums = [int(x) for x in re.findall(r"\d+", r["condition"])]
        (met if r["met"] == "1" else missed).extend(nums)
        if r["condition"] == "1 and 2":
            carry = int(r["learners"])
    if not rows:
        raise AssertionError(f"no deciding conditions for {arm} in {directory}")
    return {"met": sorted(met), "missed": sorted(missed), "carry": carry}


# ---------------------------------------------------------------------------------------------------------------
# The blocks of parts 1 to 8 that carry numbers
# ---------------------------------------------------------------------------------------------------------------


def build_opening(f):
    m = f["unc"]["medians"]
    eb = f["unc"]["error_bars"]["rows"]["best:lineage"]
    return (
        f"The answer so far: on the easy test, a random split, the best of {len(f['learners'])} learners reaches a median "
        f"balanced accuracy of {pct(m['best:random']['value'])} over {m['best:random']['n']} datasets. With whole lineages "
        f"held out it reaches {pct(m['best:lineage']['value'])} over {m['best:lineage']['n']}. Holding out whole studies, "
        f"or training on earlier dates alone, also reads worse than a random split. With the best learner, "
        f"{eb['shown_to_meet_both']} of {eb['n']} datasets are shown to meet both error limits, so GRM stays a research tool."
    )


def build_numbers(f, rows):
    """Part 2. rows: the README's own rows, counted by the caller."""
    p = f["path"]
    funnel, species = p["funnel"], p["species"]
    return [
        "| Count | Number |",
        "|---|---|",
        f"| Lab records read | {n(funnel['records'])} |",
        f"| Genomes analyzed | {n(species['genomes_analyzed'])} of the {n(funnel['genomes_with_a_record'])} genomes those records name |",
        f"| Datasets, each 1 species and 1 antibiotic | {n(species['datasets_curated'])} made and "
        f"{n(species['datasets_with_report'])} scored, in {f['summary']['species']} species |",
        f"| Models | {len(f['learners'])} learners on all {f['cat']['datasets']} datasets, and 1 known-gene rule on "
        f"{f['cat']['rule']['with_an_entry']} |",
        f"| Questions with a committed answer | {rows['answers'] + rows['compared'] + rows['changes']}: {rows['answers']} "
        f"answers, {rows['compared']} comparisons and {rows['changes']} changes |",
        f"| Outside tools and learners compared | {rows['published'] + rows['learners']}: {rows['published']} published tools and "
        f"{rows['learners']} other learners |",
        f"| Tools built | The pipeline ({rows['stages']} stages), the site and {rows['standalone']} standalone tools |",
        f"| Checks | {n(rows['rust_tests'])} named Rust tests and {rows['python_suites']} Python suites on every change |",
    ]


def build_answers(f):
    m = f["unc"]["medians"]
    g = f["unc"]["gaps"]
    pl = f["unc"]["paired_lineage"]
    eb = f["unc"]["error_bars"]["rows"]["best:lineage"]
    bars = f["unc"]["error_bars"]
    gb = f["guid"]["rows"]["best:lineage"]
    s = f["summary"]
    c_all = f["cat"]["bands"]["all"]
    band = next(b for b in f["cat"]["bands"] if b.endswith(" and up"))
    c_hi = f["cat"]["bands"][band]
    band_floor = band.split(" ")[0]
    a = f["h1_arms"]
    ov = f["overlap"]
    mt = f["matched"]
    tie = f["tie"]
    yc, yn = f["year_call"], f["year_no_call"]
    rho = f["catalogue_rho"]
    mic, hy = f["mic"], f["hyperopt"]
    side, years, m2s = f["m1_sides"], f["m2_years"], f["m2_species"]
    k = len(f["learners"])
    return [
        "| Asked | Answer | So what | Page |",
        "|---|---|---|---|",
        f"| How well does the best learner do on genomes whose close relatives it never saw? | Median "
        f"{f4(m['best:random']['value'])} on a random split ({m['best:random']['n']} datasets) and "
        f"{f4(m['best:lineage']['value'])} with lineages held out ({m['best:lineage']['n']}); paired median drop "
        f"{f4(g['best:gap']['value'])}; {s['best']['drop_over_5pt']} of {s['best']['n_both']} lose over "
        f"{key_number(s['best'], 'drop_over_5pt')} points "
        f"| Trust the lineage figure; the random one leans on close relatives | [release-summary.md](docs/release-summary.md) |",
        f"| Which learner is best? | On unseen lineages SCM {f4(m['scm:lineage']['value'])}, CART "
        f"{f4(m['cart:lineage']['value'])}, lasso {f4(m['lasso:lineage']['value'])}, GBT {f4(m['gbt:lineage']['value'])}, "
        f"RF {f4(m['rf:lineage']['value'])} ({m['scm:lineage']['n']} datasets each); SCM's paired gap to CART "
        f"({f4(pl['scm-cart:lineage']['value'])}) and to lasso ({f4(pl['scm-lasso:lineage']['value'])}) does not clear zero "
        f"| SCM is not shown ahead of CART or lasso | [release-summary.md](docs/release-summary.md) |",
        f"| Does any dataset meet both research error limits? | For the best learner, {eb['shown_to_meet_both']} of {eb['n']} are "
        f"shown to meet VME ≤{bars['vme_bar'] * 100:.1f}% and ME ≤{bars['me_bar'] * 100:.0f}% by 95% intervals "
        f"({eb['shown_to_miss_one']} shown to miss, {eb['not_decided']} undecided) | Research use only; "
        f"{gb['meets_wording']} of {gb['n']} meet FDA 2009 guidance wording, which is no regulatory test "
        f"| [release-summary.md](docs/release-summary.md) |",
        f"| Does learning beat the known-gene rule? | Rule ahead or within "
        f"{key_number(c_all, 'rule_ahead_or_within_2pt_lineage')} points on "
        f"{c_all['rule_ahead_or_within_2pt_lineage']} of {c_all['with_a_lineage_score']} datasets "
        f"({c_hi['rule_ahead_or_within_2pt_lineage']} of {c_hi['with_a_lineage_score']} where it scores ≥{band_floor}); "
        f"best learner ahead by over {key_number(c_all, 'rule_ahead_or_within_2pt_lineage')} points on "
        f"{c_all['with_a_lineage_score'] - c_all['rule_ahead_or_within_2pt_lineage']} "
        f"of {c_all['with_a_lineage_score']} | Each wins somewhere | [release-summary.md](docs/release-summary.md) |",
        f"| Do other input settings help, in {f['h1_species']} species? | No single change is shown better than the default "
        f"across {f['h1_answered']} answered datasets (cap-4000 better {a['cap-4000']['better']} of "
        f"{a['cap-4000']['datasets']}; cap-1000 worse {a['cap-1000']['worse']} of {a['cap-1000']['datasets']}; budget-1000 "
        f"worse {a['budget-1000']['worse']} of {a['budget-1000']['datasets']}) | The release keeps its settings "
        f"| [input-comparison-runner.md](docs/input-comparison-runner.md) |",
        f"| Where a learner misses and AMRFinderPlus does not, why? | No single {f['c3_default']}-mer row follows the "
        f"program's call on the training genomes for {f['d0']['miss_pairs_in_cause']} of {f['d0']['miss_pairs']} miss pairs "
        f"| Other inputs were tested first | [refit-result.md](docs/refit-result.md) |",
        f"| Does a learner choose the same features from fold to fold? | Across lineage folds a learner's chosen features "
        f"overlap by a median of {f3(f['c8_lo'])} to {f3(f['c8_hi'])} on {f['c8_defined']} of {f['c8_units']} datasets "
        f"| A model's features are not markers | [refit-result.md](docs/refit-result.md) |",
        f"| Do the {k} learners miss the same genomes? | On the lineage split all {k} miss "
        f"{n(ov['miss_all5'])} of {n(ov['resistant'])} resistant genomes on {ov['datasets']} datasets, where independent "
        f"misses would give {round(float(ov['expected_all5']))} | No swap among the {k} learners recovers these genomes "
        f"| [learner-overlap-result.md](docs/learner-overlap-result.md) |",
        f"| Is there signal beyond lineage and study? | Weighting species, datasets and groups equally, the learners' "
        f"mean ranks the resistant genome first {int(mt['estimate_ppm']) / 10000:.1f}% of the time in "
        f"{n(mt['groups'])} matched groups ({n(mt['pairs'])} pairs), ties counting half "
        f"| Signal remains inside matched groups | [matched-accuracy.md](docs/matched-accuracy.md) |",
        f"| Do learners find resistance from acquired genes and from point changes alike? | Across {f['m1_datasets']} "
        f"datasets, each learner's recall is higher on gene-only genomes on {side[0]} or {side[1]} and on point-only "
        f"genomes on {side[2]} or {side[3]}; the plan's test shows no difference "
        f"| A lean to acquired genes that the plan's test does not show "
        f"| [mechanism-split-result.md](docs/mechanism-split-result.md) |",
        f"| Does the mix of resistance calls move between collection years? | From {years[0]} to {years[1]} against "
        f"{years[2]} to {years[3]}, {f['m2_pass']} of {f['m2_cells']} species and drug class cells can be read, all in "
        f"{m2s[2]} of {m2s[3]} species, and {f['m2_moves']} move | No move shown "
        f"| [mechanism-split-result.md](docs/mechanism-split-result.md) |",
        f"| Do learners find the resistance the known-gene rule does not call? | On the lineage split their mean vote "
        f"calls {n(yc['resistant_called_mean5'])} of {n(yc['resistant'])} resistant genomes the rule calls and "
        f"{n(yn['resistant_called_mean5'])} of {n(yn['resistant'])} it does not call "
        f"| Learning finds much of what the rule does not call "
        f"| [mechanism-year-result.md](docs/mechanism-year-result.md) |",
        f"| How fast do *M. tuberculosis* lineages fill the catalogue? | Over {f['curve_reports']} reports, "
        f"{f['curve_with']} antibiotics have a graded variant; {f['curve_top']['antibiotic']} has the most, "
        f"{f['curve_top']['catalogue_variants']}, and {f['curve_top']['one_lineage_main']} of them sit in 1 main lineage "
        f"only | The count describes the deposits of one public database "
        f"| [lineage-curve-result.md](docs/lineage-curve-result.md) |",
        f"| Does the *M. tuberculosis* catalogue's size track the resistant share or the count of resistant genomes? "
        f"| Over {f['catalogue_n']} antibiotics the rank correlations are {f3(rho['resistant_share'])} and "
        f"{f3(rho['resistant'])} | These numbers cannot tell the two apart "
        f"| [catalogue-size-result.md](docs/catalogue-size-result.md) |",
        f"| Do clindamycin labels lean on single studies? | In each of the {f['clinda_n']} clindamycin datasets 1 study "
        f"holds most or a large share of the known-gene rule's disagreements with the reported label; "
        f"{f['clinda_caveat']} of {f['clinda_n']} get a caveat | Read those {f['clinda_caveat']} figures with their caveat "
        f"| [clindamycin-labels.md](docs/clindamycin-labels.md) |",
        f"| Does the MIC model beat the training median on new lineages? | Better on {mic[0]} of {mic[1]} datasets, the "
        f"same on {mic[2]} and worse on {mic[3]}, with no interval above zero "
        f"| Not shown better; the maintainer rules what the site says | [mic-comparison.md](docs/mic-comparison.md) |",
        f"| How much does the tree learners' tie rule move the figures? | On the {tie['datasets.run']} of "
        f"{tie['datasets.release']} datasets run, a metric changes for CART on {tie['cart.either.metrics_changed']}, RF on "
        f"{tie['rf.either.metrics_changed']} and GBT on {tie['gbt.either.metrics_changed']} "
        f"| A sensitivity, not a gain; the release keeps its rule | [tie-rule.md](docs/tie-rule.md) |",
        f"| Do tuned learner settings beat the fixed defaults? | On {hy[0]} synthetic cohorts the tuning rule lost "
        f"{hy[1]} against the default for SCM on the lineage split ({hy[2]}% interval {hy[3]} to {hy[4]}) | The release "
        f"keeps its fixed defaults; the rule stayed within {hy[5]} in the other nine cells "
        f"| [hyperopt-selection.md](docs/hyperopt-selection.md) |",
        f"| Does the lasso converge on the datasets of its large-species scan? | {f['scan_converged'][0]} of "
        f"{f['scan_n']} pass the scan's convergence test, and the release's lasso figures are reproduced bit for bit on "
        f"{f['scan_same']} of {f['scan_n']} | Reproduced on these datasets; this says nothing about accuracy | "
        f"[lasso-stopping.md](docs/lasso-stopping.md) |",
    ]


def build_answers_intro(f):
    """The terms part 3 uses, each with a clause."""
    return (
        "Scores are balanced accuracy, the mean of the correct-call rates on resistant and on susceptible genomes, from "
        "cross-validation on BV-BRC genomes. A lineage split holds out whole lineages, clusters of near-identical genomes. "
        f"The {len(f['learners'])} learners are SCM (a short rule set), CART (one decision tree), lasso (a sparse logistic "
        "regression), GBT (gradient-boosted trees) and RF (a random forest). VME is the share of resistant genomes called "
        "susceptible, ME the reverse. The known-gene rule calls a genome resistant from the genes a catalog lists."
        "\n\n"
        "The best learner of a dataset is the one with the highest random-split score. That same score is reported for "
        "it, so its random-split median is biased upward. Its lineage score is not used to choose it."
    )


def build_changes_intro(f):
    """The terms part 5 uses, each with a clause."""
    program = arm_reading(REF / "input-arms", "program")
    first = next(r["condition"] for r in load_tsv(REF / "input-arms" / "page-conditions.tsv")
                 if r["arm"] == "program" and r["decides"] == "1" and " and " in r["condition"])
    rest = [c for c in program["met"] if str(c) not in first.split(" and ")]
    return (
        f"A learner carries a change when it meets conditions {first}: its lineage gain's interval lies above zero and a "
        f"sign test favours it. Conditions {say_list(rest)} check a twin run, recall and the study split; a change meeting "
        f"conditions {say_list(program['met'])} goes to the maintainer. A learner meets the release row when its error and "
        f"coverage at a smaller class stay within margins of those at {f['c1_release_line']}. \"No difference shown\" "
        f"keeps the release's setting; it does not mean equal. Stage 3 has its own four conditions."
    )


def build_screen(f):
    bars = f["unc"]["error_bars"]
    return (
        f"The VME ≤{bars['vme_bar'] * 100:.1f}% and ME ≤{bars['me_bar'] * 100:.0f}% limits are an adapted research screen. "
        f"They are not an applicable FDA criterion, and meeting them does not make a learner fit for clinical use."
    )


PUBLISHED, LEARNER = "Published tool", "Other learner"


def build_compared(f):
    kc, kb = f["kover_cohort"], f["kover_ba"]
    dt, db = f["dense_totals"], f["dense_best5"]
    ar, asc = f["amrf_rule"], f["amrf_scm"]
    tb, ts = f["tbp_sum"], f["tbp_scm"]
    th = f["tbp_higher"]
    oh = f["outside_holds"]
    od = f["od_totals"]
    t = f["time"]
    ss = f["study_sum"]
    k = len(f["learners"])

    return [
        "| Compared with | Kind | Version | Datasets | Result | So what | Page |",
        "|---|---|---|---|---|---|---|",
        f"| Kover | {PUBLISHED} | {f['kover_version']} | {kc['datasets']}, the smallest eligible of each of "
        f"{kc['species']} species | Kover minus GRM's SCM "
        f"balanced accuracy is {f4(kb['value'])}: lower on {kb['datasets_lower']} of {kc['datasets']}, higher on "
        f"{kb['datasets_higher']} | GRM's SCM scores higher on most; not shown to carry to larger datasets "
        f"| [kover-comparison.md](docs/kover-comparison.md) |",
        f"| AMRFinderPlus | {PUBLISHED} | {f['amrf_version']} | {ar['datasets']} in {ar['species']} species | The full "
        f"program is ahead of GRM's known-gene rule on {ar['ahead']} of {ar['datasets']}, level on {ar['level']} and "
        f"behind on {ar['behind']}; SCM minus program has a median of "
        f"{float(asc['median']):+.4f} (95% species interval {float(asc['median_species_lo']):+.4f} to "
        f"{float(asc['median_species_hi']):+.4f}) | The program is ahead of the rule more often than behind; SCM is not "
        f"shown apart from it | [amrfinderplus-comparison.md](docs/amrfinderplus-comparison.md) |",
        f"| TBProfiler | {PUBLISHED} | {f['tbp_version']} | {tb['graded_endpoints']} graded *M. tuberculosis* drugs "
        f"| TBProfiler scores higher than SCM on {th['scm']} of {ts['endpoints']}, CART on {th['cart']}, lasso on "
        f"{th['lasso']}, GBT on {th['gbt']} and RF on {th['rf']} (SCM minus TBProfiler median "
        f"{f4(ts['median_minus_tool'])}) | The tool leads each learner on more drugs than it trails; SCM is closest "
        f"| [tbprofiler-comparison.md](docs/tbprofiler-comparison.md) |",
        f"| A dense neural network | {LEARNER} | 1 setting | {dt['datasets']} in {dt['species']} species | Median "
        f"{f4(db['difference_median'])} lineage balanced accuracy against the best of {k} learners picked in hindsight "
        f"per dataset, which favours the {k}; higher on {db['positive']} of {dt['datasets']} "
        f"| No gain shown, and none ruled out | [dense-network.md](docs/dense-network.md) |",
        f"| Newly deposited BV-BRC studies | Other data | Revision {f['outside_rev']} models | {n(f['outside_frozen'])} "
        f"genomes | The lineage figure holds on {oh['scm'][0]} of {oh['scm'][1]} datasets for SCM, {oh['cart'][0]} of "
        f"{oh['cart'][1]} for CART and {oh['lasso'][0]} of {oh['lasso'][1]} for lasso | New studies score below the "
        f"lineage figure on most datasets | [outside-study-results.md](docs/outside-study-results.md), "
        f"[by species](docs/outside-study-results-by-species.md) |",
        f"| NCBI | Other data | Revision {f['od_revision']} models | {n(f['od_genomes'])} genomes in {f['od_species']} species "
        f"| SCM meets the plan's rule in {od['scm']['plan_meets']} of {od['scm']['species']} species "
        f"({od['scm']['holds']} of {od['scm']['estimable']} datasets), CART in {od['cart']['plan_meets']} of "
        f"{od['cart']['species']} | Holds in most species, not all | [other-database-test.md](docs/other-database-test.md) |",
        f"| Study | Other split | BioProjects held whole | {ss['datasets']} in {ss['species']} species | Worse than random "
        f"folds for {f['study_ll_worse']} of {k} learners on log loss and specificity "
        f"| Random folds flatter: a held-out study reads worse | [study-split.md](docs/study-split.md) |",
        f"| Date | Other split | Earlier public dates train | {t['datasets']} in {t['species']} species | Worse than a "
        f"size-matched random draw for {t['total_log_loss_worse']} of {t['learners']} learners on log loss and balanced "
        f"accuracy | The same for later genomes | [time-split.md](docs/time-split.md) |",
    ]


OUTSIDE = "Outside learner: "


def build_changes(f):
    l1 = f["c1_lines"]
    c1d, c1s = f["c1_sets"]
    c2d, c2s = f["c2_sets"]
    c4d, c4s = f["c4_sets"]
    c5d, c5s = f["c5_sets"]
    c9d, c9s = f["c9_sets"]
    c7_d, c7_s = f["c7_sets"]
    c9 = f["c9"]
    k = len(f["learners"])
    lines = f["c1_line_names"]
    if len(lines) != 3:
        raise AssertionError(f"C1 lines changed: {lines}")
    e3 = f["c3_entered"]
    min_class = f["c1_release_line"]
    words = f["c3_words"]
    libs = f["c7_libs"]
    c7 = f["c7_count"]

    def verdict(reading, carried=True):
        if not reading["missed"]:
            return "passes conditions " + str(say_list(reading["met"])) + "; the maintainer rules next"
        if reading["carry"] is not None and carried:
            return f"{reading['carry']} of {k} learners carry it: does not pass"
        return f"meets conditions {say_list(reading['met'])}, not {say_list(reading['missed'])}: does not pass"

    rows = [
        "| Change | Datasets | Species | Result by the plan's rule | The release keeps | Page |",
        "|---|---|---|---|---|---|",
    ]
    for line in lines:
        rows.append(
            f"| {line} genomes a class, not {min_class} | {c1d} | {c1s} | {l1[line]} of {k} learners meet the release "
            f"row: not a candidate | {min_class} genomes a class | [cohort-result.md](docs/cohort-result.md) |")
    cap = arm_reading(REF / "cap-arms", "cap-all")
    rows.append(
        f"| The top {n(f['cap_all'])} genomes a species, not {n(f['cap_release'])} | {c2d} | {c2s} | "
        f"{verdict(cap).capitalize()} | {n(f['cap_release'])} genomes a species "
        f"| [cap-arms-result.md](docs/cap-arms-result.md) |")
    for arm in ("unitigs", "k31-counts", "k31-aa", "program", "k31-program"):
        r = arm_reading(REF / "input-arms", arm)
        w = words[arm]
        name = w["words"][0].upper() + w["words"][1:]
        if r["missed"]:
            result = verdict(r).capitalize()
        else:
            result = (f"Carried by {r['carry']} of {k} learners on {e3['entered']} of {e3['datasets']} datasets: "
                      f"{verdict(r)}")
        pages = "[input-arms-result.md](docs/input-arms-result.md)"
        if arm == "program":
            pages += (", [datasets of M](docs/input-arms-m-count.md), "
                      "[datasets left out](docs/input-arms-m-left-out.md)")
        keeps = f"{f['c3_default']}-mer presence" + (", until the maintainer rules" if not r["missed"] else "")
        rows.append(f"| {name}, as the input | {w['datasets']} | {w['species']} | {result} | {keeps} | {pages} |")
    for arm in ("cmh-4000", "cmh-16000", "floor-3"):
        r = arm_reading(REF / "screen-arms", arm)
        size = re.search(r"-(\d+)$", arm).group(1)
        d, sp = c4d, c4s
        if arm.startswith("cmh"):
            name, keeps = f"A screen within lineages, keeping the top {n(int(size))}", "Its screen and budget"
        else:
            name, keeps = f"A candidate floor fixed at {size}", "Its floor"
            floor = {(r["datasets"], r["species"]) for r in load_tsv(REF / "screen-arms" / "page-count.tsv")
                     if r["decides"] == "1" and r["pair"].startswith(arm + "-") and r["split"] == "lineage"}
            if len(floor) != 1:
                raise AssertionError(f"the floor's datasets differ by row: {floor}")
            d, sp = floor.pop()
        rows.append(f"| {name} | {d} | {sp} | {verdict(r).capitalize()} | {keeps} "
                    f"| [screen-arms-result.md](docs/screen-arms-result.md) |")
    for arm, name, keeps in (("search", "Each learner's settings searched inside each training fold", "Its fixed settings"),
                             ("cutoff", "A call cutoff chosen inside each training fold", "Its cutoff")):
        r = arm_reading(REF / "settings-arms", arm)
        rows.append(f"| {name} | {c5d} | {c5s} | {verdict(r).capitalize()} | {keeps} "
                    f"| [settings-arms-result.md](docs/settings-arms-result.md) |")
    rows.append(
        f"| A learner picked inside each training fold | {c9d} | {c9s} | Better on {c9['better']} of {c9['entered']}, "
        f"worse on {c9['worse']}: no difference shown | Its pick | [served-pick-result.md](docs/served-pick-result.md) |")
    for arm, pair, name, ours in (("xgboost", "xgboost-gbt", f"XGBoost {libs['xgboost']}", "boosted trees"),
                                  ("lightgbm", "lightgbm-gbt", f"LightGBM {libs['lightgbm']}", "boosted trees"),
                                  ("elasticnet", "elasticnet-lasso", f"an elastic net, scikit-learn {libs['sklearn']}",
                                   "lasso")):
        r = arm_reading(REF / "outside-learners", arm)
        c = c7[pair]
        keeps = f"GRM's {ours}" + (", until the maintainer rules" if not r["missed"] else "")
        rows.append(
            f"| {OUTSIDE}{name}, in place of GRM's {ours} | {c7_d} | {c7_s} | Better on {c['better']} of {c['entered']} "
            f"datasets and worse on {c['worse']}, median difference {f3(c['median_difference'])}; "
            f"{verdict(r, carried=False)} | {keeps} "
            f"| [outside-learners-result.md](docs/outside-learners-result.md) |")
    stage3 = next(r for r in load_tsv(REF / "stage3-decision" / "decision.tsv") if r["reading"] == "primary")
    before = int(stage3["fewer_resistant_without"])
    after = int(stage3["fewer_resistant_with"])
    if after <= before:
        raise AssertionError("stage 3's fourth condition no longer fails on the primary reading")
    rows.append(
        f"| Stage 3 added to the revision 15 candidate | {stage3['datasets']} | {stage3['species']} | "
        f"Datasets finding fewer resistant observations than the release's best learner rise from {before} to {after}: "
        "does not pass | The revision 15 candidate without stage 3 | [stage3-result.md](docs/stage3-result.md) |")
    return rows


def build_lessons(f, rows):
    c7_reads = [arm_reading(REF / "outside-learners", arm) for arm in ("xgboost", "lightgbm", "elasticnet")]
    c7_pass = [r for r in c7_reads if not r["missed"]]
    program = arm_reading(REF / "input-arms", "program")
    passing = [a for a in ("unitigs", "k31-counts", "k31-aa", "program", "k31-program")
               if not arm_reading(REF / "input-arms", a)["missed"]]
    if passing != ["program"] or not c7_pass or len({tuple(r["met"]) for r in c7_pass}) != 1:
        raise AssertionError(f"the lessons' readings changed: {passing}, {c7_pass}")
    m = f["unc"]["medians"]
    eb = f["unc"]["error_bars"]["rows"]["best:lineage"]
    ov = f["overlap"]
    return [
        f"1. The easy test flatters: {pct(m['best:random']['value'])} on a random split falls to "
        f"{pct(m['best:lineage']['value'])} on unseen lineages; holding out whole studies, or training on earlier dates "
        f"alone, also reads worse than a random split.",
        f"2. The top learners score alike: SCM is not shown ahead of CART or lasso, and {len(c7_pass)} of "
        f"{len(c7_reads)} outside learners meet conditions {say_list(c7_pass[0]['met'])} and wait for the maintainer.",
        f"3. Misses are shared: all {len(f['learners'])} learners miss the same {n(ov['miss_all5'])} resistant genomes, "
        f"and in each of the {f['clinda_n']} clindamycin datasets 1 study holds most or a large share of the known-gene "
        f"rule's disagreements with the reported label.",
        f"4. The input matters: of the changes to GRM's own settings, only one met conditions "
        f"{say_list(program['met'])}, the AMRFinderPlus program's calls as the input.",
        "5. Known genes and learning each win somewhere, so neither replaces the other.",
        f"6. For the best learner, {eb['shown_to_meet_both']} of {eb['n']} datasets are shown to "
        f"meet both research error limits. This screen does not validate use in a clinical lab.",
    ]


def build_tools(rows):
    return [
        "| Tool | Job | Size | Page |",
        "|---|---|---|---|",
        f"| Pipeline, `grm` | Downloads the lab records and genomes, builds the datasets, scores the learners and writes "
        f"the reports | {rows['stages']} stages | [Stages](#stages) |",
        "| Site | Shows each report: scores, gene and panel evidence, and MIC predictions | 1 site "
        "| [genomicresistance.com](https://genomicresistance.com) |",
        f"| Standalone tools | Run on their own inputs, apart from the pipeline | {rows['standalone']} tools "
        f"| [Standalone tools](#standalone-tools) |",
    ]


def tree_counts(text):
    """Counts the README states that are counted from its own rows or from the tree."""
    rows = {
        "answers": len(table_rows(part(text, "Answers"))),
        "compared": len(table_rows(part(text, "Compared"))),
        "changes": len(table_rows(part(text, "Changes"))),
        "stages": len(table_rows(part(text, "Stages"))),
        "standalone": len(table_rows(part(text, "Standalone tools"))),
        "tools": len(table_rows(part(text, "Tools"))),
    }
    kinds = [row[1] for row in table_rows(part(text, "Compared"))]
    rows["published"] = kinds.count(PUBLISHED)
    rows["learners"] = (sum(1 for row in table_rows(part(text, "Compared")) if row[1] == LEARNER)
                        + sum(1 for row in table_rows(part(text, "Changes")) if row[0].startswith(OUTSIDE)))
    names = (ROOT / "tests" / "rust-test-names.txt").read_text(encoding="utf-8").splitlines()
    rows["rust_tests"] = sum(1 for line in names if line and not line.startswith("#"))
    ci_yml = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    rows["python_suites"] = len(re.findall(r"^          - suite: ", ci_yml, re.M))
    return rows


def build_head(text):
    """Every block of parts 1 to 8 that carries a number, rebuilt from committed files."""
    f = figures()
    rows = tree_counts(text)
    return {
        "opening": build_opening(f),
        "Numbers": "\n".join(build_numbers(f, rows)),
        "answers_intro": build_answers_intro(f),
        "Answers": "\n".join(build_answers(f)),
        "screen": build_screen(f),
        "Compared": "\n".join(build_compared(f)),
        "changes_intro": build_changes_intro(f),
        "Changes": "\n".join(build_changes(f)),
        "Lessons": "\n".join(build_lessons(f, rows)),
        "Tools": "\n".join(build_tools(rows)),
    }


def tracked_text_files():
    """Text files of the tree under docs/ and tests/, the barred pages left out."""
    out = []
    for top in ("docs", "tests"):
        for p in sorted((ROOT / top).rglob("*")):
            rel = p.relative_to(ROOT).as_posix()
            if p.is_file() and rel not in BARRED and p.suffix in (".md", ".py", ".txt", ".tsv", ".json"):
                out.append(rel)
    return out


# The pointer's own spelling, built so that this file holds no pointer.
POINTER = re.compile("README" + r"\.md:(\d+)")


class Head(unittest.TestCase):
    """Parts 1 to 8 of README.md."""

    @classmethod
    def setUpClass(cls):
        cls.text = readme_text()
        cls.blocks = build_head(cls.text)

    def test_the_parts_stand_in_order(self):
        at = [self.text.index(f"\n## {h}\n") for h in PARTS + [FIRST_WORKING]]
        self.assertEqual(at, sorted(at))
        self.assertLess(self.text.index("</picture>"), at[0])

    def test_every_block_matches_committed_files(self):
        for name, block in self.blocks.items():
            with self.subTest(block=name):
                where = (head(self.text) if name in ("opening", "screen")
                         else part(self.text, name.split("_")[0].capitalize()) if name.endswith("_intro")
                         else part(self.text, name))
                self.assertIn(block if name == "screen" else block + "\n", where)

    def test_no_number_in_parts_1_to_8_lacks_a_pin(self):
        rest = head(self.text)
        for block in self.blocks.values():
            rest = rest.replace(block, "")
        rest = re.sub(r"\]\([^)]*\)", "]", rest)
        self.assertEqual(re.findall(r".{0,30}\d.{0,30}", rest), [])

    def test_the_three_statements_stand(self):
        text = head(self.text)
        for sentence in (
            "The VME ≤1.5% and ME ≤3% limits are an adapted research screen. They are not an applicable FDA criterion, "
            "and meeting them does not make a learner fit for clinical use.",
            "Every figure is retrospective.",
            "No external or clinical validation has been done.",
        ):
            with self.subTest(sentence=sentence[:40]):
                self.assertIn(sentence, text)

    def test_no_folded_section(self):
        self.assertNotIn("<details", self.text)


class Rows(unittest.TestCase):
    """Each result page has one row in parts 3 to 5, and the counts of part 2 are the README's own."""

    @classmethod
    def setUpClass(cls):
        cls.text = readme_text()

    def pages_of(self, heading):
        got = []
        for row in table_rows(part(self.text, heading)):
            got.extend("docs/" + t.split("docs/", 1)[1] for t in links(row[-1]) if t.startswith("docs/"))
        return got

    def test_each_result_page_backs_its_rows(self):
        seen = collections.Counter()
        for heading, want in RESULT_PAGES.items():
            got = self.pages_of(heading)
            seen.update(got)
            with self.subTest(part=heading):
                self.assertEqual(sorted(set(got)), sorted(want))
        self.assertEqual(seen[RELEASE_PAGE], RELEASE_ROWS)

    def test_every_index_page_has_a_row_an_open_line_or_a_reason(self):
        """Each page docs/INDEX.md lists backs a row of parts 3 to 5, a line of part 8, or holds no result."""
        rowed = {p for pages in RESULT_PAGES.values() for p in pages}
        open_part = set(self.pages_of("Open"))
        self.assertEqual(open_part, set(OPEN_PAGES))
        section, listed = None, []
        for line in INDEX.read_text(encoding="utf-8").split("\n"):
            if line.startswith("## "):
                section = line[3:]
            for target in re.findall(r"^\| \[[^]]+\]\(([^)#]+)\)", line):
                listed.append((section, "docs/" + target))
        for section, page in listed:
            if page in BARRED or section in METHOD_SECTIONS and page not in OPEN_PAGES:
                continue
            with self.subTest(page=page):
                self.assertEqual(sum([page in rowed, page in open_part, page in NOT_RESULT]), 1)

    def test_every_row_has_a_consequence(self):
        for heading in ("Answers", "Compared"):
            for row in table_rows(part(self.text, heading)):
                with self.subTest(row=row[0][:40]):
                    self.assertTrue(row[-2])

    def test_the_counts_are_the_readmes_own(self):
        rows = tree_counts(self.text)
        numbers = part(self.text, "Numbers")
        total = rows["answers"] + rows["compared"] + rows["changes"]
        self.assertIn(f"| Questions with a committed answer | {total}: {rows['answers']} answers, "
                      f"{rows['compared']} comparisons and {rows['changes']} changes |", numbers)
        self.assertIn(f"| Outside tools and learners compared | {rows['published'] + rows['learners']}: {rows['published']} "
                      f"published tools and {rows['learners']} other learners |", numbers)
        self.assertLessEqual(len(table_rows(part(self.text, "Answers"))), 20)
        for row in table_rows(part(self.text, "Changes")):
            with self.subTest(row=row[0][:40]):
                self.assertNotIn(" or ", row[0])

    def test_lessons_are_six_or_fewer(self):
        items = [line for line in part(self.text, "Lessons").split("\n") if re.match(r"\d+\. ", line)]
        self.assertTrue(0 < len(items) <= 6)


class Links(unittest.TestCase):
    """Every relative link of README.md reaches a file of the tree or a heading of the README."""

    def test_every_relative_link_resolves(self):
        text = readme_text()
        anchors = {re.sub(r"[^a-z0-9 -]", "", h.lower()).replace(" ", "-")
                   for h in re.findall(r"^#+ (.+)$", text, re.M)}
        targets = re.findall(r"\]\(([^)\s]+)\)", text) + re.findall(r'(?:src|srcset)="([^"]+)"', text)
        self.assertGreater(len(targets), 30)
        for target in targets:
            if re.match(r"[a-z]+:", target):
                continue
            with self.subTest(target=target):
                file, _, anchor = target.partition("#")
                if file:
                    self.assertTrue((ROOT / file).exists(), f"missing: {file}")
                else:
                    self.assertIn(anchor, anchors)


class Pointers(unittest.TestCase):
    """A line pointer into README.md lands on its sentence, and the Givens quotes stand word for word."""

    def test_every_pointer_lands_on_its_sentence(self):
        lines = readme_text().split("\n")
        found = {}
        for rel in tracked_text_files():
            hits = POINTER.findall((ROOT / rel).read_text(encoding="utf-8", errors="replace"))
            if hits:
                found[rel] = sorted(set(int(h) for h in hits))
        self.assertEqual(sorted(found), sorted(POINTERS))
        for rel, numbers in found.items():
            for number in numbers:
                with self.subTest(pointer=f"{rel} -> {number}"):
                    self.assertTrue(any(q in lines[number - 1] for q in POINTERS[rel]))

    def test_the_givens_quotes_stand(self):
        text = readme_text()
        quotes = set(re.findall(r'"path": "README\.md", "quote": "((?:[^"\\]|\\.)*)"', SPEC.read_text(encoding="utf-8")))
        export = load_json(REF / "givens-export" / "grm.json")

        def walk(x):
            if isinstance(x, dict):
                if x.get("path") == "README.md" or x.get("source") == "README.md" or x.get("document") == "README.md":
                    if "quote" in x:
                        quotes.add(x["quote"])
                for v in x.values():
                    walk(v)
            elif isinstance(x, list):
                for v in x:
                    walk(v)

        walk(export)
        self.assertGreater(len(quotes), 10)
        for quote in sorted(quotes):
            with self.subTest(quote=quote[:40]):
                self.assertIn(json.loads(f'"{quote}"') if "\\" in quote else quote, text)


class DocsIndex(unittest.TestCase):
    def test_docs_index_covers_every_markdown_page_without_broken_links_or_em_dashes(self):
        index_text = INDEX.read_text(encoding="utf-8")
        self.assertNotIn("—", index_text)
        actual = sorted(p.relative_to(DOCS).as_posix() for p in DOCS.rglob("*.md") if p != INDEX)
        linked = sorted(set(re.findall(r"\]\(((?!\.\./|https?://)[^)#]+\.md)\)", index_text)))
        self.assertEqual(linked, actual)
        for rel in linked:
            self.assertTrue((DOCS / rel).is_file(), f"missing target: docs/{rel}")

    def test_historical_snapshots_marked(self):
        index_text = INDEX.read_text(encoding="utf-8")
        self.assertIn("[research/genotype-to-phenotype.md](research/genotype-to-phenotype.md) | **Historical snapshot**", index_text)
        g2p = (DOCS / "research" / "genotype-to-phenotype.md").read_text(encoding="utf-8")
        self.assertIn("> **Historical snapshot (October 2026, evaluation revision 7).**", g2p)


CASES = (Head, Rows, Links, Pointers, DocsIndex)


class Wiring(unittest.TestCase):
    def test_ci_and_docs_wire_this_suite(self):
        ci_yml = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("          - suite: tests/readme_summary\n            top: .\n", ci_yml)
        modules = sorted(p.name for p in pathlib.Path(__file__).parent.glob("test_*.py"))
        self.assertEqual(modules, ["test_readme.py"])
        count = sum(len(unittest.defaultTestLoader.getTestCaseNames(c)) for c in CASES + (Wiring,))
        ci_md = (DOCS / "ci.md").read_text(encoding="utf-8")
        self.assertIn(f"`tests/readme_summary` {count}", ci_md)


if __name__ == "__main__":
    unittest.main()
