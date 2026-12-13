"""Replay the frozen, aggregate-only ledger. No per-record input or model code."""

import csv
import io
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path, PurePosixPath, PureWindowsPath
from statistics import mean, median

from scorecard_common import canonical, demand, digest, exact_sign, near, performance

ROOT = Path(__file__).resolve().parents[2] / "reference"
FOCUS = "streptococcus_pneumoniae__sulfamethoxazole_trimethoprim"
NAME = ("Streptococcus pneumoniae", "sulfamethoxazole/trimethoprim")
LEARNERS = ("scm", "cart", "rf", "gbt", "lasso")
M1 = "matched-accuracy/stage1-rev14-274-20261112"
M2 = "matched-accuracy/stage2-rev14-274-20261112"
PIN = {
    "candidate-paired-errors/development.tsv": "15a45d140b453e3e1d9917d74f89485c1db40d9b5accc9727e4c7bdc2e8ca696",
    "stage3-decision/decision.tsv": "8c9a500290e5137315592fd478c43daa98340ed42f0df78a4ed99eab23b21896",
    "stage3-decision/coverage.tsv": "f338f43990c3a3e1027782a71037ff461830e1deacb01d380bbc5336c737ac1d",
    M1 + "/inputs.tsv": "55b6e4d945841872d6ef82e2c98de85d43d2b31f3e025d1c8c48035f34f8929b",
    M1 + "/counts.tsv": "d686f07a3d3d34985b15a7be86e61c13aeac6c026fb925eba25c53f1496ced3e",
    "outside-study-models/rev12-274-20261105.tsv": "ff50f8eb0717e5621f15de09e13402d3cd069dc05aae0a51aafde20fb8d0e21e",
    "outside-study-models/rev14-274-20261112.tsv": "12b5bae878d7db038f5d4427fac74cf7d3f6c32095551b0d48dc1df518fb96ad",
}
# Round 2 fixes both the manifests and the complete table ledger, including
# row counts. A rehashed replacement TSV plus an edited manifest must fail.
MANIFEST_PIN = {
    "amrfinderplus-comparison/SHA256SUMS": "a0cdfccfd7979b3e6367932c62a85a98aec940bc95fc02fd0c566dce8a63a7db",
    "input-arms/SHA256SUMS": "cc7f2b4c00dbd005877587225752f1fbafafbaaac6c704f20e975b6309839757",
    "learner-overlap/SHA256SUMS": "a23d748e44d53f1aae7c4d20ba3e8cd89cb6368f81bc77992da0b43333c4befc",
    "learner-overlap/second-pass/SHA256SUMS": "2df2be0a9dda5b08156ed5bb1d24d5a57a82b0ce989d8c8793460ffa5aabeb5a",
    M2 + "/SHA256SUMS": "c189d9ac36af0de26b7539508bd46f3e0c108d1eca341496f0f16f459cdb35a7",
    "outside-study/SHA256SUMS": "02eb95035fcf0af5e3ebf1e945b2bb18d18b8d2e1914b248fc25a102f0ba6570",
    "refit-result/SHA256SUMS": "fafdb8221b658f9c79bb60d56033e06fc5f2a6fc28ea69861aef142fb0539c21",
    "study-split/SHA256SUMS": "88847da00af64996713e63b893adb2436b2b955a94d7a9a5d6f4d665413589a8",
    "tie-rule/SHA256SUMS": "26651909039078cc29fa83534acbe0f1ad0ed501929c3d8fcef68e563891aa16"
}
DOCUMENT_PIN = {
    "stage3-decision/README.md": "ddd71cb627cf77699b2499312244c0721637b16898ceaace14fcea894ca0c8a8",
    "matched-accuracy/PROTOCOL-1.0.md": "e4c124466f7b85c649ea4684004831beb80002174e51317ad0ee7476a84401b0",
    "matched-accuracy/AMENDMENT-1.md": "634ffb8db8587a34eba879465a414a518d4d1afdaf730bca69b87b5c782fe27e",
    "tie-rule/README.md": "2884ea60dde3c61308bb220fd7405cd44dd227cf894dce6dfb123aba68fd1af6"
}
SOURCE_LEDGER = "cb4fdbdeb8199dc4c3af33e4524a74019b89866af3299aa9faa9c4e208341ce0"
R1_RESULT = "761c0e01ac143516c4b59a72a2699443bdb57cafa133a4632ee36ae3a12ecfe8"
R1_COUNTS = {
    "development": 487,
    "inputs": 26129,
    "matched": 1514,
    "outside": 7689,
    "overlap": 1403,
    "refit": 78,
    "stage3": 8,
    "study": 7479,
    "ties": 12986
}


def index(data, *fields):
    out = {}
    for r in data:
        k = tuple(r[f] for f in fields) if len(fields) > 1 else r[fields[0]]
        demand(k not in out, "nonunique key " + str(fields))
        out[k] = r
    return out


def by(data, *fields):
    out = defaultdict(list)
    for r in data:
        k = tuple(r[f] for f in fields) if len(fields) > 1 else r[fields[0]]
        out[k].append(r)
    return out


def ints(r, names):
    vals = tuple(int(r[k]) for k in names.split())
    demand(min(vals) >= 0, "negative count")
    return vals


def tally(rs, k):
    return sum(int(r[k]) for r in rs)


def published_performance(r, prefix=""):
    return performance(*ints(r, " ".join(prefix + k for k in ("tp", "fn", "tn", "fp"))))


def count_badges(r):
    return {k: int(r[k]) for k in ("rows", "groups", "pairs", "datasets", "species")}


def support_screen(studies):
    """R and S counts by site. A proposed flag, never proof of independence."""
    demand(studies and all(len(x) == 2 and all(type(i) is int and i >= 0 for i in x)
                           and sum(x) > 0 for x in studies), "invalid study margins")
    r, s = map(sum, zip(*studies))
    demand(r > 0 and s > 0, "no class support")
    balanced = sum(min(x) >= 25 for x in studies)
    folds = sum(min(r - a, s - b) >= 25 for a, b in studies)
    best = sum(max(Fraction(a, r), Fraction(b, s)) for a, b in studies) / 2
    return dict(sites=len(studies), sites_25_each=balanced, valid_deletions=folds,
                max_r_share=max(x[0] for x in studies)/r, max_s_share=max(x[1] for x in studies)/s,
                hindsight_site_ba=float(best),
                pass_balance=(balanced >= 2 and folds == len(studies)
                              and max(x[0] for x in studies)*2 <= r and max(x[1] for x in studies)*2 <= s))


class AggregateAudit:
    """Keep per-run counts and verified manifests isolated from other replays."""

    def __init__(self):
        self.sources = {}
        self.manifests = {}
        self.checks = Counter()
        self.detail = Counter()

    def read_bytes(self, name):
        p = PurePosixPath(name)
        path = ROOT / name
        demand(not p.is_absolute() and not PureWindowsPath(name).drive and "\\" not in name
               and ".." not in p.parts and str(p) == name and path.is_relative_to(ROOT)
               and path.resolve(strict=True) == path and path.is_file(), "unsafe source " + name)
        return path.read_bytes()

    def pinned_bytes(self, name, expected):
        """Accept Git's uniform CRLF checkout only if it restores the exact pinned LF blob."""
        data = self.read_bytes(name)
        if b"\r" in data:
            restored = data.replace(b"\r\n", b"\n")
            demand(b"\r" not in restored and restored.replace(b"\n", b"\r\n") == data,
                   "mixed line endings in " + name)
            data = restored
        demand(digest(data) == expected, "SHA mismatch for " + name)
        return data

    def manifest(self, origin):
        if origin not in self.manifests:
            demand(origin in MANIFEST_PIN, "unknown manifest " + origin)
            text = self.pinned_bytes(origin, MANIFEST_PIN[origin]).decode("utf8")
            lines = text[:-1].split("\n") if text.endswith("\n") else text.split("\n")
            files = {}
            for line in lines:
                demand(len(line) > 66 and line[64:66] in ("  ", " *"), "malformed manifest " + origin)
                sha, rel = line[:64], line[66:].removeprefix("./")
                p = PurePosixPath(rel)
                demand(all(c in "0123456789abcdef" for c in sha) and rel != "." and rel == rel.strip()
                       and rel.isprintable() and not p.is_absolute() and not PureWindowsPath(rel).drive
                       and not rel.startswith("*")
                       and "\\" not in rel and ".." not in p.parts and str(p) == rel,
                       "malformed manifest " + origin)
                demand(rel not in files, "nonunique manifest")
                files[rel] = sha
            self.manifests[origin] = files
        return self.manifests[origin]

    def check(self, ok, category):
        demand(ok, "Aggregate invariant failed at " + category)
        self.checks[category.split("/")[0]] += 1
        self.detail[category] += 1

    def rows(self, stem):
        """Only the explicit aggregate TSVs called below, no record or feature files."""
        name = stem + ".tsv"
        p = PurePosixPath(name)
        demand(not p.is_absolute() and "\\" not in name and ".." not in p.parts and str(p) == name,
               "unsafe source " + name)
        if name.startswith("outside-study/"):
            demand(p.name in {"groups.tsv", "datasets.tsv", "metrics.tsv",
                              "leave_one_study_out.tsv"}, "outside allowlist")
        else:
            demand(p.parts[0] in {
                "input-arms", "stage3-decision", "study-split", "matched-accuracy",
                "learner-overlap", "refit-result", "tie-rule", "outside-study-models",
                "amrfinderplus-comparison", "candidate-paired-errors"
            }, "unexpected source")
        if name.startswith("candidate-paired-errors/"):
            demand(name == "candidate-paired-errors/development.tsv", "development only")
        origin = "audit pin"
        if name in PIN:
            expected = PIN[name]
        else:
            parent = "outside-study" if name.startswith("outside-study/") else str(p.parent)
            if name.startswith("input-arms/"):
                parent = "input-arms"
            origin = parent + "/SHA256SUMS"
            expected = self.manifest(origin)[str(p.relative_to(parent))]
        data = self.pinned_bytes(name, expected)
        raw = list(csv.reader(io.StringIO(data.decode("utf8"), newline=""), delimiter="\t", strict=True))
        demand(len(raw) >= 2 and raw[0] and all(c.strip() for c in raw[0])
               and len(raw[0]) == len(set(raw[0])), "bad header " + name)
        cols, body = raw[0], raw[1:]
        if stem in {M1 + "/inputs", M2 + "/inputs"}:
            marker = "scores opened: " + ("no" if stem.startswith(M1) else "yes")
            demand(cols[0] == "input" and len(body) >= 2 and body[-1] == [marker], "unexpected stage marker")
            body.pop()
        demand(all(len(r) == len(cols) for r in body), "ragged rows in " + name)
        out = [dict(zip(cols, r)) for r in body]
        self.sources[name] = dict(sha256=expected, n_rows=len(out), verified_by=origin)
        return out

    def development(self):
        """Two-by-two *paired* correctness counts. No per-record calls needed."""
        data = self.rows("candidate-paired-errors/development")
        d = index(data, "dataset", "observed_lab_class")
        names = sorted({k[0] for k in d})
        self.check(len(d) == 2 * len(names) == 484, "development/coverage")
        labels = ("resistant", "susceptible")
        parts = "both_correct revision15_corrected revision15_introduced both_wrong"
        for r in data:
            n, expected, missing = ints(r, "class_denominator expected_class_denominator uncovered")
            self.check(sum(ints(r, parts)) == n == expected > 0 and missing == 0 and r["status"] == "complete",
                       "development/paired partition")
        def pair(r, s, new):
            out = []
            for row in [r, s]:
                both, corrected, introduced, neither = ints(row, parts)
                right = both + (corrected if new else introduced)
                out.extend((right, int(row["class_denominator"]) - right))
            return performance(*out)
        cases = [(pair(d[k, labels[0]], d[k, labels[1]], False),
                  pair(d[k, labels[0]], d[k, labels[1]], True)) for k in names]
        totals = {lab: {col: tally([d[k, lab] for k in names], col)
                        for col in (parts + " class_denominator").split()} for lab in labels}
        metrics = {}
        for i, label in enumerate(("rev14_reference", "rev15")):
            pooled = performance(*(sum(a[i][k] for a in cases) for k in ("tp", "fn", "tn", "fp")))
            metrics[label] = dict(pooled=pooled, median_ba=median(a[i]["ba"] for a in cases),
                                  below_half_recall=sum(a[i]["recall"] < .5 for a in cases),
                                  example=cases[names.index(FOCUS)][i])
        # Rational cross-products keep true BA ties exact.
        changes = []
        for a, b in cases:
            dr = b["tp"] - a["tp"]
            ds = b["tn"] - a["tn"]
            changes.append((dr, ds, dr * (a["tn"] + a["fp"]) + ds * (a["tp"] + a["fn"])))
        def profile(c):
            return dict(up=sum(x > 0 for x in c), down=sum(x < 0 for x in c),
                        same=sum(x == 0 for x in c))
        moves = {name: profile(x) for name, x in zip(("recall", "specificity", "ba"), zip(*changes))}
        self.check((totals["resistant"]["class_denominator"], totals["susceptible"]["class_denominator"]) ==
                   (81900, 107955), "development/denominators")
        self.check((moves["recall"]["down"], moves["specificity"]["down"]) == (16, 60), "development/drops")
        return dict(datasets=len(names), species=len({k.split("__")[0] for k in names}),
                    observations=sum(t["class_denominator"] for t in totals.values()),
                    source_reading="Revision 15 relative to reference, labelled Rev 14 per assignment. "
                                   "The table does not identify a learner or prove a release binary.",
                    paired=totals, results=metrics, dataset_changes=moves,
                    ba_up_recall_down=sum(r < 0 and b > 0 for r, s, b in changes),
                    ba_up_false_alarms_up=sum(s < 0 and b > 0 for r, s, b in changes),
                    either_worse=sum(r < 0 or s < 0 for r, s, b in changes),
                    both_worse=sum(r < 0 and s < 0 for r, s, b in changes),
                    comparison_status="FAIL_STRICT_NONREGRESSION")

    def stage_three(self, dev):
        data = index(self.rows("stage3-decision/decision"), "reading")
        cover = self.rows("stage3-decision/coverage")
        excluded = sum(int(r["datasets"]) for r in cover if r["status"] == "excluded")
        self.check(tally(cover, "datasets") == 268 and excluded == 26 and len(data) == 2,
                   "stage3/coverage")
        results = {}
        for label, r in data.items():
            n, species, up, down = ints(r, "datasets species up down")
            lo0, lo1 = ints(r, "low_sensitivity_without low_sensitivity_with")
            b0, b1 = ints(r, "fewer_resistant_without fewer_resistant_with")
            tp0, tp1, total = ints(r, "resistant_correct_without resistant_correct_with resistant_total")
            p = exact_sign(up, down)
            self.check(up + down <= n and max(b0, b1, lo0, lo1) <= n and max(tp0, tp1) <= total,
                       "stage3/counts")
            # Confirm the upper tail independently via its lower-tail complement.
            lower = sum(math.comb(up + down, j) for j in range(up))
            self.check(near(p, r["one_sided_p"], 5.001e-7) and p == 1 - Fraction(lower, 2**(up + down)),
                       "stage3/sign")
            before, after = [float(r["median_ba_" + x]) for x in ("without", "with")]
            # With the two marginal failure counts only, new failures range from
            # max(0, b1-b0) to min(b1, n-b0). No identification of units.
            results[label] = dict(datasets=n, species=species, up=up, down=down,
                                  other=n-up-down, one_sided_p=float(p), exact_fraction=str(p),
                                  low_sensitivity=[lo0, lo1], median_ba=[before, after],
                                  below_reference=[b0, b1], net_more_below=b1-b0,
                                  newly_below_bounds=[max(0, b1-b0), min(b1, n-b0)],
                                  resistant_correct=[tp0, tp1], resistant_total=total,
                                  pooled_recall=[tp0 / total, tp1 / total], net_more_correct=tp1-tp0,
                                  directional_diagnostics=dict(sign_below_005=p < .05,
                                      low_count_nonincrease=lo1 <= lo0, median_ba_up=after > before,
                                      below_reference_nonincrease=b1 <= b0),
                                  false_alarm_change=None, verdict="FAIL_BELOW_REFERENCE" if b1 > b0
                                  else "INSUFFICIENT_EVIDENCE")
        a, base = results["primary"], dev["results"]["rev15"]
        self.check((a["datasets"], a["species"], a["resistant_total"]) ==
                   (dev["datasets"], dev["species"], dev["paired"]["resistant"]["class_denominator"]),
                   "stage3/baseline size")
        self.check((a["resistant_correct"][0], a["low_sensitivity"][0], a["below_reference"][0]) ==
                   (base["pooled"]["tp"], base["below_half_recall"], dev["dataset_changes"]["recall"]["down"])
                   and near(base["median_ba"], a["median_ba"][0], .00005), "stage3/numeric anchor")
        self.check(a["datasets"] + excluded == 268 and a["below_reference"] == [16, 45]
                   and results["exclude_intermediate"]["below_reference"] == [15, 41], "stage3/anchor")
        return dict(excluded_datasets=excluded, candidate_datasets=268, coverage=cover, readings=results,
                    baseline_check="Numerically consistent with Rev 15. No independent roster proof.",
                    limits="Only summary margins. Exact sign arithmetic, no independent dataset replay, "
                           "false-alarm counts, original gate text, plan timing or independence proof.")

    def overlap(self):
        a = index(self.rows("learner-overlap/datasets"), "species", "antibiotic")
        b = index(self.rows("learner-overlap/second-pass/vote"), "species", "antibiotic")
        self.check(a.keys() == b.keys() and len(a) == 268, "overlap/roster")
        expected = []
        for k, r in a.items():
            s = b[k]
            n, pos, neg = ints(r, "genomes resistant susceptible")
            self.check((n, pos, neg) == ints(s, "genomes resistant susceptible") and n == pos + neg,
                       "overlap/support")
            miss = [int(r[f"miss_{j}"]) for j in range(6)]
            wrong = [int(r[f"wrong_{j}"]) for j in range(6)]
            counts = [int(r["miss_" + l]) for l in LEARNERS]
            self.check(r["learners"].split(",") == list(LEARNERS) and sum(miss) == pos and sum(wrong) == neg
                       and sum(i*v for i, v in enumerate(miss)) == sum(counts)
                       and miss[5] == int(r["miss_all5"]), "overlap/histograms")
            expected.append(Fraction(math.prod(counts), pos**4))
            self.check(near(expected[-1], r["expected_all5"], .000500001), "overlap/yardstick")
            for g, hist in (("mean_miss", miss), ("mean_wrong", wrong)):
                all5, split, none = ints(s, " ".join(g + "_by_" + x for x in ["all5", "1to4", "none"]))
                self.check(all5 == hist[5] and split <= sum(hist[1:5]) and none == 0
                           and all5 + split == int(s[g]), "overlap/mean errors")
        for data, path, keys in ((a, "learner-overlap/pooled", "miss_0 miss_5 wrong_0 wrong_5 miss_all5"),
                                 (b, "learner-overlap/second-pass/vote-pooled",
                                  "mean_miss mean_miss_by_1to4 mean_wrong mean_wrong_by_1to4")):
            for z in self.rows(path):
                cohort = [r for (sp, _), r in data.items() if z["scope"] == "all" or z["species"] == sp]
                self.check(len(cohort) == int(z["datasets"]) and all(
                         tally(cohort, k) == int(z[k]) for k in ("genomes resistant susceptible " + keys).split()),
                         "overlap/pooled")
                if data is a and z["scope"] == "all":
                    self.check(near(sum(expected), z["expected_all5"], .000500001), "overlap/pooled yardstick")
        def frozen(records):
            tp = tally(records, "resistant") - tally(records, "mean_miss")
            tn = tally(records, "susceptible") - tally(records, "mean_wrong")
            return performance(tp, tally(records, "mean_miss"), tn, tally(records, "mean_wrong"))
        focal = frozen([b[NAME]])
        panel = {"mean_of_five_scores": focal}
        callers = index([r for r in self.rows("amrfinderplus-comparison/callers") if r["dataset"] == FOCUS], "caller")
        for l in (*LEARNERS, "grm_known_gene_rule", "program:tool_default"):
            x = callers["learner:" + l + ":lineage" if l in LEARNERS else l]
            m = published_performance(x)
            self.check(m["tp"] + m["fn"] == 343 and m["tn"] + m["fp"] == 1434
                       and near(m["ba"], x["balanced_accuracy"], 5.001e-7), "overlap/caller")
            if l in LEARNERS:
                self.check(m["fn"] == int(a[NAME]["miss_" + l]), "overlap/single learner")
            panel[l] = m
        self.check((focal["tp"], focal["fp"]) == (317, 16) and
                   all(panel[l]["tp"] == panel[l]["fp"] == 0 for l in ("grm_known_gene_rule", "program:tool_default")),
                   "overlap/focus")
        return dict(datasets=len(a), frozen_score_mean=frozen(list(b.values())), example=panel,
                    mean_of_five_individual_BAs=mean(panel[l]["ba"] for l in LEARNERS),
                    all_five_miss=tally(a.values(), "miss_all5"),
                    independence_yardstick=float(sum(expected)), example_all_five_miss=int(a[NAME]["miss_5"]),
                    example_disagreement_miss=int(b[NAME]["mean_miss_by_1to4"]),
                    example_disagreement_false_alarm=int(b[NAME]["mean_wrong_by_1to4"]),
                    threshold=.5, unit="Lineage, report rows. Repeated records across datasets are possible.")

    def input_arms(self, ov):
        data = self.rows("input-arms/page-datasets")
        index(data, "dataset", "split", "pair", "learner")
        grouped = by(data, "split", "pair", "learner")
        for r in data:
            draws, a, b = ints(r, "draws arm_draws_scored default_draws_scored")
            self.check(draws == (3 if r["split"] == "lineage" else 1) and max(a, b) <= draws,
                       "inputs/draws")
            for tag, suffix in [("value", "difference"), ("recall", "recall_difference")]:
                cols = (r["arm_" + tag], r["default_" + tag], r[suffix])
                if min(a, b) < draws:
                    self.check(cols == ("", "", ""), "inputs/unscored")
                else:
                    self.check(near(float(cols[0]) - float(cols[1]), cols[2], 1.51e-12), "inputs/delta")
        fields = ("split", "pair", "learner", "measure")
        tab = index([r for r in self.rows("input-arms/page-count") if r["decides"] == "1"], *fields)
        independent = index(self.rows("input-arms/count/count"), *fields)
        self.check(tab.keys() == independent.keys() and len(tab) == 330, "inputs/count roster")
        raw_p = {}
        for key, z in tab.items():
            split, pair, learner, measure = key
            self.check(all(z[c] == v for c, v in independent[key].items()), "inputs/page versus count")
            g = grouped[key[:3]]
            scored = [r for r in g if r["difference"]]
            self.check((len(g), len(scored), len(g)-len(scored)) == ints(z, "datasets entered not_scored"),
                       "inputs/coverage")
            better, worse, same = ints(z, "better worse same")
            self.check(better + worse + same == len(scored), "inputs/partition")
            p = exact_sign(better, worse)
            self.check(near(p, z["sign_p"], 5.01e-13), "inputs/exact p")
            if split == "lineage" and measure == "balanced_accuracy":
                raw_p[key] = p
            if measure == "log_loss":
                continue  # This measure has counts but no per-dataset values here.
            diffs = []
            for r in scored:
                ba, se = float(r["difference"]), float(r["recall_difference"])
                sp = 2*ba - se
                diffs.append(dict(balanced_accuracy=ba, recall=se, specificity=sp, me=-sp, vme=-se)[measure])
            # Exactly two percentage points is in the middle band. Round only
            # for this classification because the sources print 12 decimals.
            vals = [round(d * (1 if measure not in {"me", "vme"} else -1), 10) for d in diffs]
            self.check((better, worse) == (sum(v > .02 for v in vals), sum(v < -.02 for v in vals)),
                       "inputs/two-point bands " + str(key))
            self.check(near(median(diffs), z["median_difference"], 2.1e-12), "inputs/median " + str(key))
        self.check(len(raw_p) == 30, "inputs/Holm family")
        running = Fraction(0)
        for i, key in enumerate(sorted(raw_p, key=raw_p.get)):
            r = tab[key]
            running = min(1, max(running, (len(raw_p) - i) * raw_p[key]))
            self.check(near(running, r["holm_p"], 5.01e-13) and (running < .05) == bool(int(r["meets_2"]))
                       and (float(r["interval_lo"]) > 0) == bool(int(r["meets_1"])), "inputs/Holm")
        conditions = index([r for r in self.rows("input-arms/page-conditions") if r["decides"] == "1"],
                           "arm", "condition")
        def get(pair, l, measure="balanced_accuracy", split="lineage"):
            return tab[split, pair, l, measure]
        twin = max(sum(int(get("twin-k31", l)[f]) for l in LEARNERS) for f in ("meets_1", "meets_2"))
        gates = {}
        for arm in sorted({a for a, _ in conditions}):
            pair = arm + "-k31"
            carry = [l for l in LEARNERS if ints(get(pair, l), "meets_1 meets_2") == (1, 1)]
            safe = sum(float(get(pair, l, "recall")["interval_hi"]) >= -.02 for l in LEARNERS)
            study = sum(float(get(pair, l, split="study")["median_difference"]) > 0 for l in carry)
            actual = {"1 and 2": (len(carry) >= 3, len(carry)), "3": (twin < 3, twin),
                      "4": (safe == 5, safe), "5": (study == len(carry) > 0, study)}
            for gate, (ok, n) in actual.items():
                self.check((int(ok), n) == ints(conditions[arm, gate], "met learners"), "inputs/ruling 15")
            self.check(conditions[arm, "6"]["met"] == "", "inputs/maintainer")
            gates[arm] = dict(carrying=len(carry), safe_intervals=safe, same_study_sign=study,
                              quantitative_pass=all(x[0] for x in actual.values()), maintainer=None)
        subset = index([r for r in data if r["dataset"] == FOCUS and r["pair"] == "program-k31"
                        and r["split"] == "lineage"], "learner")
        self.check(set(subset) == set(LEARNERS), "inputs/example lineup")
        m = ov["example"]["mean_of_five_scores"]
        n = m["tp"] + m["fn"]
        values = {}
        for l, r in subset.items():
            draws = int(r["draws"])
            hits = float(r["arm_recall"]) * n * draws
            self.check(near(hits, round(hits), 1e-7), "inputs/three-draw numerator")
            minimum = math.ceil(round(hits) / draws)
            values[l] = dict(annotation_ba=float(r["arm_value"]), dna_ba=float(r["default_value"]),
                             positive_hits_over_draws=round(hits), minimum_unique_hits=minimum,
                             minimum_shared_hits=max(0, minimum + m["tp"] - n))
        lower = max(v["minimum_shared_hits"] for v in values.values())
        self.check(lower == 260, "inputs/overlap lower bound")
        ann = mean(v["annotation_ba"] for v in values.values())
        dna = mean(v["dna_ba"] for v in values.values())
        return dict(rows=len(data), incomplete_rows=sum(not x["difference"] for x in data),
                    decision_count_rows=len(tab), rows_with_rebuilt_deltas=5*len(grouped),
                    holm_family=len(raw_p), gates=gates,
                    program_coverage={s: list(ints(get("program-k31", "scm", split=s),
                                                    "datasets entered not_scored")) for s in ["lineage", "study"]},
                    example=dict(learners=values, mean_annotation_ba=ann, mean_dna_ba=dna, gap=dna-ann,
                                 overlap_at_least_once_bounds=[lower, m["tp"]]),
                    scope="First-run C3. Published intervals used, not regenerated. "
                          "No per-dataset log loss. Overlap assumes the common resistant roster on each draw.")

    def study_split(self):
        settings = {r["key"]: r["value"] for r in self.rows("study-split/settings")}
        target = {r["key"]: r["value"] for r in self.rows("study-split/summary")}
        guard = (int(settings["min_studies"]), Fraction(settings["min_study_share"]),
                 Fraction(settings["max_group_share"]))
        self.check(guard == (5, Fraction(4, 5), Fraction(1, 2)), "study/settings")
        eligible = index(self.rows("study-split/eligibility"), "dataset")
        est = index(self.rows("study-split/datasets"), "dataset")
        for k, r in eligible.items():
            n, known, groups, big = ints(r, "genomes with_study studies largest_group")
            flags = (groups < guard[0], known < guard[1] * n, big > guard[2] * n)
            self.check(flags == tuple(r[x] == "yes" for x in ["under_studies", "under_share", "over_group"])
                       and (not any(flags)) == (r["passes"] == "yes"), "study/eligibility")
            self.check((k in est) == (r["entered"] == "yes") == (not any(flags) and r["folds"] == "-"),
                       "study/fold exclusion")
        summary = {name: sum(r[col] == "yes" for r in eligible.values())
                   for name, col in [("fail_studies", "under_studies"), ("fail_share", "under_share"),
                                     ("fail_group", "over_group"), ("eligible_counts", "passes"),
                                     ("eligible_entered", "entered")]}
        summary.update(release_datasets=len(eligible), pairs=tally(est.values(), "genomes"),
                       resistant_pairs=tally(est.values(), "resistant"),
                       species=len({r["species"] for r in est.values()}))
        self.check(all(int(target[k]) == x for k, x in summary.items()), "study/totals")
        plans = index(self.rows("study-split/plans"), "dataset", "plan")
        self.check(len(plans) == len(est)*15, "study/plans")
        for (k, label), r in plans.items():
            n, nr = ints(est[k], "genomes resistant")
            folds = [int(r[f"size_{j}"]) for j in range(5)]
            pos = [int(r[f"resistant_{j}"]) for j in range(5)]
            self.check(sum(folds) == n and sum(pos) == nr and all(0 < x < y for x, y in zip(pos, folds)),
                       "study/partitions")
            if r["kind"] == "study":
                self.check(int(r["study_mates"]) == 0, "study/held-out projects")
        fits = index(self.rows("study-split/fits"), "dataset", "plan", "learner")
        self.check(len(fits) == 5 * len(plans), "study/fits")
        for (k, p, l), r in fits.items():
            x = published_performance(r)
            n, nr = ints(est[k], "genomes resistant")
            self.check((k, p) in plans and l in LEARNERS and x["tp"] + x["fn"] == nr
                       and x["tn"] + x["fp"] == n-nr and near(x["recall"], r["recall"])
                       and near(x["specificity"], r["specificity"]) and near(x["ba"], r["balanced_accuracy"]),
                       "study/fit margins")
        # Verify all 275 draw-specific BA comparisons, including fold-shape controls.
        contrasts = self.rows("study-split/contrasts")
        measured = defaultdict(list)
        for r in contrasts:
            if r["experiment"] != "second" or r["measure"] != "balanced_accuracy" or r["instance"] == "mean":
                continue
            family, l = r["family"], r["learner"]
            kind = {"S": "study", "R": "random", "M": "matched"}
            draws = r["instance"].split(",")
            if not draws[0].isdigit():
                continue
            a, b = [kind[t] + "-d" + draws[min(i, len(draws)-1)] for i, t in enumerate(family)]
            # Use exact rational differences for comparisons with zero.
            def ba(k, plan):
                tp, fn, tn, fp = ints(fits[k, plan, l], "tp fn tn fp")
                return (Fraction(tp, tp+fn) + Fraction(tn, tn+fp)) / 2
            diffs = [ba(k, a) - ba(k, b) for k in est]
            m = float(median(diffs))
            self.check(near(m, r["median"]) and
                       (sum(v < 0 for v in diffs), diffs.count(0), sum(v > 0 for v in diffs)) ==
                       ints(r, "worse equal better"), "study/BA contrasts " + family + r["instance"])
            measured[family, l].append(m)
        self.check(sum(map(len, measured.values())) == 275, "study/contrast coverage")
        f = eligible[FOCUS]
        n, identified, studies, big = ints(f, "genomes with_study studies largest_group")
        self.check(f["entered"] == "no" and f["over_group"] == "yes", "study/example")
        return dict(**summary, plans=len(plans), verified_fits=len(fits), verified_BA_contrasts=275,
                    gates=dict(min_studies=5, min_identified_share=.8, max_linked_share=.5),
                    example=dict(rows=n, identified=identified, studies=studies, largest_group=big,
                                 largest_group_share=big/n, eligible=False),
                    comparison_ranges={family: {l: dict(draw_pairs=len(v), negative=sum(x < 0 for x in v),
                                                        min=min(v), max=max(v))
                                                 for (f, l), v in measured.items() if f == family}
                                       for family in ["SR", "SM", "MR"]})

    def outside(self):
        # The runs are earlier than revision 14. Verify the archive's digest bridge.
        r12, r14 = [index(self.rows("outside-study-models/" + s), "dataset", "learner")
                    for s in ("rev12-274-20261105", "rev14-274-20261112")]
        self.check(r12.keys() == r14.keys() and len(r12) == 582, "outside/bridge keys")
        for k, r in r12.items():
            self.check(r["evaluation_revision"] == "12" and r14[k]["evaluation_revision"] == "14" and
                       all(r[v] == r14[k][v] for v in ("input_fingerprint", "model_sha256", "read_features_sha256")),
                       "outside/bridge")
        result = {}
        coverage = set()
        for scope in ("primary", "same-study"):
            datasets, metrics, projects, drops = [], [], [], []
            # Only read aggregate siblings of the dataset tables in the pinned manifest.
            files = self.manifest("outside-study/SHA256SUMS")
            for name in sorted(files):
                if not (name.startswith(scope + "/") and name.endswith("/datasets.tsv")):
                    continue
                prefix = "outside-study/" + name.removesuffix("datasets.tsv")
                datasets.extend(self.rows(prefix + "datasets"))
                metrics.extend(self.rows(prefix + "metrics"))
                projects.extend(r for r in self.rows(prefix + "groups") if r["grouping"] == "bioproject")
                drops.extend(self.rows(prefix + "leave_one_study_out"))
            ds = index(datasets, "dataset")
            coverage.update(ds)
            ms = index(metrics, "dataset", "learner")
            g = by(projects, "dataset", "learner")
            loso = index(drops, "dataset", "learner", "left_out")
            self.check(ms.keys() == g.keys() and len(loso) == len(projects), "outside/group roster")
            screens, example = {}, {}
            cols = "scored_resistant scored_susceptible tp fn tn fp no_call_resistant no_call_susceptible"
            for (k, l), x in ms.items():
                strata = sorted(g[k, l], key=lambda r: (-int(r["scored_resistant"]), -int(r["scored_susceptible"])))
                self.check((k, l) in r14 and len(strata) == int(ds[k]["studies"]) and x["reportable"] == "yes"
                           and ints(x, cols) == tuple(tally(strata, c) for c in cols.split())
                           and ints(ds[k], "scored_resistant scored_susceptible") == ints(x, cols)[:2],
                           "outside/project to pooled")
                levels = [ints(r, "scored_resistant scored_susceptible") for r in strata]
                s = support_screen(levels)
                self.check(s == screens.setdefault(k, s) and s["valid_deletions"] == int(ds[k]["loso_folds_reportable"])
                           and near(s["max_r_share"], ds[k]["top_study_resistant_share"], 5.01e-7)
                           and near(s["max_s_share"], ds[k]["top_study_susceptible_share"], 5.01e-7),
                           "outside/study balance")
                m = published_performance(x)
                self.check(near(m["ba"], x["balanced_accuracy"], 5.01e-7)
                           and near(m["recall"], x["sensitivity"], 5.01e-7)
                           and near(m["specificity"], x["specificity"], 5.01e-7),
                           "outside/pooled rates")
                retained = []
                for z in strata:
                    a, b, tp, fn, tn, fp, u, v = ints(z, cols)
                    self.check(a == tp + fn and b == tn + fp and u == v == 0, "outside/group support")
                    out = loso[k, l, z["group"]]
                    remaining = tuple(i-j for i, j in zip(ints(x, cols), ints(z, cols)))
                    ok = min(remaining[:2]) >= 25
                    self.check(ints(out, cols) == remaining and ok == (out["reportable"] == "yes"),
                               "outside/study deletion")
                    if ok:
                        rem = published_performance(out)
                        rate_columns = (("ba", "balanced_accuracy"), ("recall", "sensitivity"),
                                        ("specificity", "specificity"))
                        self.check(all(near(rem[x1], out[x2], 5.01e-7) for x1, x2 in rate_columns),
                                   "outside/LOSO rates")
                    else:
                        rem = None
                        self.check(all(out[stat] == "" for stat in ["balanced_accuracy", "sensitivity", "specificity"]),
                                   "outside/no rate for inadequate deletion")
                    retained.append(rem)
                if k == FOCUS:
                    example[l] = dict(pooled=m, after_removing_each=retained)
                    focus_levels = levels
            self.check(set(screens) == set(ds), "outside/eligible")
            result[scope] = dict(datasets=len(ds), model_rows=len(ms), project_rows=len(projects),
                                 deletion_rows=len(drops), two_adequate_sites=sum(
                                     x["sites_25_each"] >= 2 for x in screens.values()),
                                 adequate_sites_histogram=dict(sorted(Counter(x["sites_25_each"]
                                                                             for x in screens.values()).items())),
                                 all_deletions_reportable=sum(x["valid_deletions"] == x["sites"]
                                                             for x in screens.values()),
                                 any_class_dominated=sum(max(x["max_r_share"], x["max_s_share"]) > .5
                                                         for x in screens.values()),
                                 passes_numeric_screen=sum(x["pass_balance"] for x in screens.values()),
                                 example=dict(sites_R_S=focus_levels, support=screens[FOCUS], scores=example))
        self.check(coverage == {k[0] for k in r12} and len(coverage) == 97 and
                   result["primary"]["example"]["sites_R_S"] == [(62, 26), (1, 231)] and
                   result["same-study"]["example"]["sites_R_S"] == [(87, 111)], "outside/anchor")
        result["digest_bridge"] = dict(distinct_datasets=len(coverage), rows=len(r12),
                                       limit="Matching published digests only. No ensemble result "
                                             "or proof of independence.")
        return result

    def matched(self):
        c = index(self.rows(M1 + "/counts"), "reading", "level", "name")
        m = index(self.rows(M2 + "/measure"), "reading", "level", "name")
        detail = self.rows(M2 + "/typing")
        no_null = index(self.rows(M2 + "/null_fits"), "reading", "level", "name")
        iv = index(self.rows(M2 + "/interval"), "reading", "read", "match")
        cells = self.rows(M2 + "/cells")
        src1, src2 = (index(self.rows(path + "/inputs"), "input") for path in (M1, M2))
        self.check(src2["count table of stage 1"]["sha256"] == self.sources[M1 + "/counts.tsv"]["sha256"],
                   "matched/count table digest")
        for k in src1.keys() & src2.keys():
            self.check(src1[k]["sha256"] == src2[k]["sha256"] and src1[k]["count"] == src2[k]["count"],
                       "matched/roster digests")
        self.check(m.keys() == {k for k, v in c.items() if int(v["rows"])} == no_null.keys(),
                   "matched/eligible keys")
        for k, r in c.items():
            if k[1] == "dataset" and r["reports_left_out"] == "0":
                removed = sum(int(v) for f, v in r.items() if f.startswith("out_"))
                self.check(removed + int(r["rows"]) == int(r["genome_rows"]), "matched/exclusions")
            if k in m:
                counts = count_badges(r)
                self.check(counts == count_badges(m[k]), "matched/stages")
                self.check(all(int(no_null[k][f]) + int(no_null[k]["lost_" + f]) == v
                               for f, v in counts.items()), "matched/null deletion")
        views = {}
        for reading in "AB":
            main = m[reading, "overall", "all"]
            sp = [r for (z, lvl, _), r in m.items() if z == reading and lvl == "species"]
            ds = [r for (z, lvl, _), r in m.items() if z == reading and lvl == "dataset"]
            for units in [sp, ds]:
                self.check(all(tally(units, k) == int(main[k]) for k in ["rows", "groups", "pairs", "datasets"]),
                           "matched/aggregation")
            self.check(len(sp) == int(main["species"]) and len(ds) == int(main["datasets"])
                       and sum(int(r["pairs"]) for r in cells if r["reading"] == reading) == int(main["pairs"]),
                       "matched/cell denominators")
            # Missing ppm with positive support is never zero. Keep the full [0,1]
            # range for each such summary. Do not solve for small-cell values.
            def compatible(seq, overall):
                known = [int(r["estimate_ppm"]) for r in seq if r["estimate_ppm"]]
                missing = len(seq) - len(known)
                low = sum(known) / len(seq)
                high = low + missing * 1_000_000 / len(seq)
                if overall["estimate_ppm"]:
                    self.check(low-1 <= int(overall["estimate_ppm"]) <= high+1, "matched/rounding bounds")
                return missing
            masked = compatible(sp, main)
            for r in sp:
                children = [x for x in ds if x["name"].split("__")[0] == r["name"]]
                self.check(len(children) == int(r["datasets"]), "matched/species membership")
                compatible(children, r)
            interval = iv[reading, "primary", "primary"]
            lo, hi = ints(interval, "lower_ppm upper_ppm")
            self.check(500000 < lo <= int(main["estimate_ppm"]) <= hi <= 1000000 and
                       int(interval["draws"]) == 10000, "matched/published interval")
            focal = m[reading, "dataset", FOCUS]
            f = count_badges(focal)
            ppm = int(focal["estimate_ppm"])
            n = f["groups"]
            # Integer lower bound allowing half a ppm of print rounding.
            needed = max(0, math.ceil(Fraction(n*(2*ppm-1-1_000_000), 1_000_000)))
            self.check((f["rows"], n, f["pairs"], ppm, needed) == (649, 20, 3121, 837655, 14),
                       "matched/example")
            fine = {}
            for z in detail:
                if z["reading"] != reading or z["name"] != FOCUS or z["level"] != "dataset":
                    continue
                code = z["step"] + "/" + z["match"]
                fine[code] = dict(**count_badges(z), estimate_ppm=int(z["estimate_ppm"]) if z["estimate_ppm"] else None)
                if int(z["pairs"]) == 0:
                    self.check(not z["estimate_ppm"], "matched/empty support")
            self.check(fine["mlst_hc20/mlst_hc20"]["pairs"] == 0 and
                       fine["mlst/mlst"]["rows"] == fine["mlst/primary"]["rows"] == 389,
                       "matched/typing subset")
            views[reading] = dict(**count_badges(main), published_ppm=int(main["estimate_ppm"]),
                                  published_species_interval_ppm=[lo, hi], blank_species_estimates=masked,
                                  blank_dataset_estimates=sum(not x["estimate_ppm"] for x in ds),
                                  eligible_list_hash_matches=True, example=dict(
                                      **f, published_ppm=ppm, groups_strictly_over_half_minimum=needed,
                                      null_fit_excluded_ppm=int(no_null[reading, "dataset", FOCUS]["estimate_ppm"]),
                                      typing=fine))
        return dict(readings=views, published_above_chance_both=True,
                    same_pairs_annotation_vs_DNA="UNMEASURED", paired_delta=None,
                    replay="Verified eligibility and published summaries. Raw group scores and some estimates "
                           "are absent. No independent full rank or bootstrap replay.")

    def refit(self):
        data = self.rows("refit-result/page-c8-datasets")
        index(data, "dataset", "learner", "scheme")
        summary = self.rows("refit-result/page-c8-summary")
        medians = {}
        for r in summary:
            l, split = r["learner"], r["scheme"]
            pool = [x for x in data if x["scheme"] == split and l in (x["learner"], "over_five")]
            g = [x for x in pool if x["defined"] == "yes"]
            self.check((len(pool), len(g)) == ints(r, "units defined") and all(
                     int(x["with_amrfinderplus_catalog_family"]) <= int(x["with_card"]) <= int(x["distinct"])
                     and int(x["pairs"]) <= math.comb(int(x["folds"]), 2) for x in g), "refit/coverage")
            for fld in ("distinct", "with_card", "with_amrfinderplus_catalog_family"):
                self.check(tally(g, fld) == int(r[fld + "_summed"]), "refit/card totals")
            j = median(float(x["median_jaccard"]) for x in g)
            self.check(near(j, r["median"], 1.01e-6), "refit/median")
            pattern = [float(x["median_jaccard_pattern"]) for x in g if x["median_jaccard_pattern"] != "NA"]
            self.check((len(pattern) == int(r["pattern_defined"])
                        and near(median(pattern), r["pattern_median"], 1.01e-6))
                       if pattern else r["pattern_median"] == "NA", "refit/pattern")
            medians[split + "/" + l] = dict(defined=len(g), median_from_printed=j,
                                            pattern_defined=len(pattern),
                                            pattern_median=median(pattern) if pattern else None)
        example = [x for x in data if x["scheme"] == "lineage" and x["dataset"] == FOCUS]
        cards = {k: tally(example, k) for k in ("distinct", "with_card", "with_amrfinderplus_catalog_family")}
        self.check(tuple(cards.values()) == (520, 109, 0), "refit/example")
        d0 = self.rows("refit-result/page-d0-datasets")
        flags = Counter(c for r in d0 for c in r["cause"].split("+"))
        for r in self.rows("refit-result/page-d0-order"):
            self.check((flags[r["cause"]], len(d0)) == ints(r, "miss_pairs_in_cause miss_pairs"), "refit/D0")
        return dict(dataset_learner_split_rows=len(data), medians=medians, example_modelwise_sums=cards,
                    d0_pairs=len(d0), nonexclusive_d0_labels=dict(flags),
                    limit="Descriptive stability only. A shared choice does not identify a cause.")

    def ties(self):
        rec = index(self.rows("tie-rule/reproduction"), "dataset")
        ds = index(self.rows("tie-rule/datasets"), "dataset")
        self.check(set(rec) == {k for k, r in ds.items() if int(r["run"])} and
                   all(all(v == "1" for k, v in r.items() if k != "dataset") for r in rec.values()),
                   "ties/reproduction flags")
        summary = {r["key"]: r["value"] for r in self.rows("tie-rule/summary")}
        traces = self.rows("tie-rule/traces")
        index(traces, "dataset", "kind")
        trace_counts = {}
        for kind, g in sorted(by(traces, "kind").items()):
            keys = ["searched_present", "exact_tied_present", "differ_tie_present",
                    "differ_order_present", "differ_partition_present", "trees_differ"]
            counts = {k: tally(g, k) for k in keys}
            self.check(all(v == int(summary[f"trace.{kind}.{k}"]) for k, v in counts.items())
                       and len(g) == len(rec), "ties/traces")
            trace_counts[kind] = counts
        stats = self.rows("tie-rule/measures")
        index(stats, "dataset", "split", "learner")
        sets = by(stats, "dataset", "split")
        splits = index(self.rows("tie-rule/splits"), "dataset", "split")
        self.check(sets.keys() == splits.keys(), "ties/roster")
        for r in stats:
            for m in ("balanced_accuracy", "recall", "specificity", "log_loss"):
                self.check(near(float(r[m+"_exact"]) - float(r[m+"_present"]), r[m+"_change"]), "ties/changes")
            for mode in ("present", "exact"):
                self.check(near((float(r["recall_"+mode]) + float(r["specificity_"+mode]))/2,
                                r["balanced_accuracy_"+mode]), "ties/BA")
            changes, c0, c1, n = ints(r, "calls_changed correct_present correct_exact genomes")
            self.check(abs(c0-c1) <= changes <= n and (changes-c0+c1) % 2 == 0, "ties/discordance parity")
            if r["learner"] in ("scm", "lasso"):
                self.check(changes == 0 and r["scores_changed"] == "0", "ties/controls")
        for k, g in sets.items():
            self.check({r["learner"] for r in g} == set(LEARNERS), "ties/learner set")
            def order(mode):
                return sorted(((float(r["balanced_accuracy_"+mode]), LEARNERS.index(r["learner"]),
                                r["learner"]) for r in g), reverse=True)
            first, second = order("present")[:2]
            new = order("exact")[0]
            z = splits[k]
            effect = max(abs(float(r["balanced_accuracy_change"])) for r in g)
            gap = first[0] - second[0]
            self.check((first[2], new[2]) == (z["best_present"], z["best_exact"])
                       and int(z["best_changes"]) == (first[2] != new[2]) and near(gap, z["gap_present"])
                       and near(effect, z["tie_effect"]) and
                       (effect > 0 and effect >= gap) == bool(int(z["tie_effect_at_least_gap"])), "ties/ordering")
        totals = {}
        for split, g in by(splits.values(), "split").items():
            changes = tally(g, "best_changes")
            reaches = tally(g, "tie_effect_at_least_gap")
            self.check(changes == int(summary["order."+split+".best_changes"])
                       and reaches == int(summary["order."+split+".tie_effect_at_least_gap"]), "ties/orders")
            totals[split] = dict(datasets=len(g), best_changes=changes, nonzero_effect_at_least_gap=reaches)
        per = by(stats, "split", "learner")
        for (split, l), g in per.items():
            if l in ("scm", "lasso"):
                continue
            n = tally(g, "calls_changed")
            self.check(n == int(summary[f"{l}.{split}.calls_changed"]), "ties/changed calls")
            totals[split][l] = dict(changed_calls=n, affected_datasets=sum(int(r["calls_changed"]) > 0 for r in g),
                                    max_absolute_ba_change=max(abs(float(r["balanced_accuracy_change"])) for r in g))
        for r in self.rows("tie-rule/paired"):
            g = per[r["split"], r["learner"]]
            v = [float(x[r["measure"]+"_change"]) for x in g]
            self.check(near(mean(v), r["mean"]) and (sum(x > 0 for x in v), sum(x < 0 for x in v), v.count(0.0))
                       == ints(r, "higher lower equal"), "ties/paired")
        return dict(reproduction_rows=len(rec), release_datasets=len(ds), trace_sums=trace_counts,
                    measured_rows=len(stats), results=totals,
                    scope="Aggregate perturbation of tie rules. No identity or equivalence-class truth supplied.")

    # The original audit calls support_screen once per model row. Recheck its
    # partition once per distinct (scope, dataset), independently of learner count.
    def audit_support(self, result):
        summaries = {}
        for scope in ("primary", "same-study"):
            unique = {}
            model_count = 0
            for path in sorted(self.sources):
                if not (path.startswith("outside-study/" + scope + "/") and path.endswith("/groups.tsv")):
                    continue
                group_rows = [r for r in self.rows(path[:-4]) if r["grouping"] == "bioproject"]
                for (dataset, _), g in by(group_rows, "dataset", "learner").items():
                    model_count += 1
                    margins = sorted(ints(x, "scored_resistant scored_susceptible") for x in g)
                    self.check(unique.setdefault(dataset, margins) == margins, "support_screen/common margins")
            counts = Counter()
            for margins in unique.values():
                screen = support_screen(margins)
                a, b = map(sum, zip(*margins))
                adequate = sum(x >= 25 and y >= 25 for x, y in margins)
                valid = sum(a-x >= 25 and b-y >= 25 for x, y in margins)
                dominant = any(2*x > a or 2*y > b for x, y in margins)
                qualifies = adequate >= 2 and valid == len(margins) and not dominant
                # max(u,v) = (u+v+abs(u-v))/2. Sum over sites, then divide by two.
                bound = Fraction(1, 2) + sum(abs(x*b - y*a) for x, y in margins) / Fraction(4*a*b)
                self.check((screen["sites"], screen["sites_25_each"], screen["valid_deletions"]) ==
                           (len(margins), adequate, valid), "support_screen/eligibility")
                self.check(screen["pass_balance"] == qualifies and near(bound, screen["hindsight_site_ba"]),
                           "support_screen/concentration and hindsight identity")
                counts.update(dict(datasets=1, two_adequate_sites=int(adequate >= 2),
                                   any_class_dominated=int(dominant), passes_numeric_screen=int(qualifies),
                                   all_deletions_reportable=int(valid == len(margins))))
            self.check(all(result[scope][k] == v for k, v in counts.items())
                       and model_count == result[scope]["model_rows"], "support_screen/distinct summaries")
            summaries[scope] = dict(counts, model_rows=model_count, example=support_screen(unique[FOCUS]))
        return summaries

    def audit_all(self):
        for name, sha in DOCUMENT_PIN.items():
            self.pinned_bytes(name, sha)
        data = {"development": self.development()}
        data["stage_three"] = self.stage_three(data["development"])
        data["overlap"] = self.overlap()
        data["input_arms"] = self.input_arms(data["overlap"])
        data.update(study_split=self.study_split(), outside=self.outside())
        data["support_screen"] = {k: support_screen(data["outside"][k]["example"]["sites_R_S"])
                                  for k in ("primary", "same-study")}
        data.update(matched=self.matched(), refit=self.refit(), ties=self.ties())
        demand(digest(canonical(data)) == R1_RESULT and self.checks == R1_COUNTS,
               "Round 1 replay result or original invariant counts differ")
        data["support_screen"] = self.audit_support(data["outside"])
        demand(digest(canonical(self.sources)) == SOURCE_LEDGER and len(self.sources) == 92
               and set(self.manifests) == set(MANIFEST_PIN), "original TSV source ledger mismatch")
        names = {"stage3": "stage_three", "inputs": "input_arms", "study": "study_split"}
        counts = {names.get(k, k): v for k, v in self.checks.items()}
        demand(set(counts) == set(data) and sum(self.detail.values()) == sum(counts.values()),
               "incomplete audit inventory")
        t = data["ties"]["results"]["lineage"]
        demand((t["datasets"], t["best_changes"], t["nonzero_effect_at_least_gap"]) == (163, 8, 48),
               "lineage reference")
        vals = {l: data["refit"]["medians"]["lineage/" + l]["pattern_median"] for l in LEARNERS}
        observed = [v for v in vals.values() if v is not None]
        demand((len(observed), min(observed), max(observed)) == (3, .082676, .154762),
               "three defined lineage medians only")
        for reading in data["matched"]["readings"].values():
            z = reading["example"]["typing"]["mlst_hc20/mlst_hc20"]
            demand(z["rows"] == z["pairs"] == z["groups"] == 0 and z["estimate_ppm"] is None,
                   "an empty stratum has no estimate")
        headline = dict(lineage_winner_flips=t["best_changes"], lineage_tested=t["datasets"],
                        lineage_nonzero_effect_at_least_gap=t["nonzero_effect_at_least_gap"],
                        lineage_pattern_medians=vals, range_defined_only=[min(observed), max(observed)],
                        example_dataset=FOCUS, example_mlst_hc20_rows_both_readings=0,
                        annotation_only_vs_sequence_same_pairs="UNMEASURED", paired_delta=None)
        provenance = dict(root="reference", sha256_ledger=SOURCE_LEDGER, sha256_round1_result=R1_RESULT,
                          tables=len(self.sources), data_rows=sum(m["n_rows"] for m in self.sources.values()),
                          manifest_sha256=MANIFEST_PIN, reference_note_sha256=DOCUMENT_PIN,
                          tsv=dict(self.sources), original_counts=R1_COUNTS,
                          original_check_total=sum(R1_COUNTS.values()), invariant_counts=counts,
                          check_total=sum(counts.values()), by_invariant=dict(self.detail),
                          count_definition="Successful check() calls. Input guards and harness tests are separate.",
                          scope="Published aggregates only. No records, re-fitting, inference of "
                                "masked cells or new rankings.")
        demand((counts["support_screen"], provenance["check_total"], provenance["data_rows"])
               == (691, 58464, 43159), "aggregate audit coverage")
        return data, provenance, headline


def audit_all():
    """Verify all pins and return the published summaries, ledger, and headline."""
    return AggregateAudit().audit_all()
